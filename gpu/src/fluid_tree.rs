//! Stars on refined grids on the GPU (roadmap 5f, release 0.9): [`GpuFluidTree`] evolves a
//! `numerical_relativity::hydro::fluid_tree::FluidTree` (the cell-centred fluid on every box of a refinement tree, coupled
//! to Z4c on the box's points, or on a fixed spacetime) on the graphics card, equal to the processor bit for bit.
//!
//! **Built from the existing paths.** Each box's spacetime is a [`GpuZ4c`] with the 11 stress-energy fields of
//! [`SourceFields`] after its 22 Z4c fields, as in the one-level coupled star ([`crate::fluid`]); all boxes are
//! siblings on one stream sharing the compiled kernels, as in [`crate::refine_tree`], whose band filling and
//! restriction (`rf_fill_band`, `rf_restrict`) they use unchanged. The fluid's kernels (`fluid_cells.cu`) are
//! compiled after `fluid.cu` and use its device functions (primitive recovery, fluxes, sources) unchanged; what is
//! new is the cells: the metric averaged from the corners, the faces' fluxes kept for the flux registers, the ghost
//! cells prolonged from the parent, the restriction by averages and the refluxing.
//!
//! **Per step, everything on the device**, in the order of `FluidTree::step`: every box's TVD RK3 stages (Z4c
//! right-hand side with the fluid's stress-energy, the fluid's rates, the stage combinations), its band and ghost
//! cells filled from its parent at every stage, the flux registers accumulated, two steps of every child per step of
//! its parent, then the child's spacetime and fluid restricted into the parent and the parent's cells next to the
//! child corrected by the registers. Each value is computed by the same operations in the same order as on the
//! processor: the sums of the restriction (the eight children in the order d = 0..7), of the refluxing (the four
//! fine faces in the order (0,0), (0,1), (1,0), (1,1)) and of the registers (the three stages, two child steps, in
//! time order) are per value, so no thread depends on another's order.
//!
//! **Through the processor**: moving and merging boxes and rebuilding their fluids (download, `FluidTree::follow_to`,
//! upload, as the spacetime's merges in [`crate::refine_tree`]); the stars' centres of rest mass, from the cells' D
//! and ρ downloaded after each step ([`RefinedFluidStepper::download_density`]) and summed by
//! `FluidTree::centre_of_mass` in its fixed order; observers and checkpoints, from a whole download.
//!
//! Memory per box: the state (33 fields), its right-hand side, two Runge–Kutta states, the states before and after
//! the step (boxes with children) and the parent's earlier state (refined boxes); the fluid's u, q, the cells'
//! metric, two Runge–Kutta states, the states before and after the step and two flux registers. The vertex
//! quantities, the cells' stress-energy, the face fluxes and the rates are work arrays shared by all boxes.

use crate::device::{self, CudaFunction, CudaSlice, PushKernelArg};
use crate::fluid::{failed_point, kernel_source, SourceFields, SOURCE_FIELDS};
use crate::refine::REFINE_SRC;
use crate::refine_tree::{band_stencil, fill_band, restrict_into};
use crate::{blocks, to_field_major, to_point_major, Gpu, GpuZ4c, Storage};
use numerical_relativity::hydro::fluid_budget::{FluidBudget, PATHS};
use numerical_relativity::hydro::fluid_tree::{cell_offset, FluidTree};
use numerical_relativity::run::runner::RefinedFluidStepper;
use numerical_relativity::spacetime::z4c::{Z4cParams, Z4C_FIELDS};
use std::sync::Arc;

/// The kernel source of the cells (compiled after `fluid.cu`).
pub const FLUID_CELLS_SRC: &str = include_str!("fluid_cells.cu");
/// The kernel source of the magnetic field (roadmap 0.10; compiled after `fluid_cells.cu`, only for magnetised runs).
pub const MHD_SRC: &str = include_str!("mhd.cu");
/// mhd.cu's VMSZ (the vertex metric per point) and FDSZ (the face data after the flux).
const VMSZ: usize = 11;
const FDSZ: usize = 8;
/// Metric values per cell (fluid.cu's MSZ) and vertex quantities per point (fluid_cells.cu's VSZ).
const MSZ: usize = 53;
const VSZ: usize = 46;
/// Fields of a box's spacetime on the GPU: Z4c and the fluid's stress-energy.
const NF: usize = Z4C_FIELDS + SOURCE_FIELDS;

fn err(e: device::DriverError) -> String {
    format!("{e:?}")
}

/// A box's spacetime on the GPU (none in a Cowling run).
struct Space {
    z: GpuZ4c,
    /// The Runge–Kutta states: at the start of the step, and of the last stage.
    z0: CudaSlice<f64>,
    z1: CudaSlice<f64>,
    /// The state before and after this box's step (boxes with children, for their bands).
    old: Option<CudaSlice<f64>>,
    new: Option<CudaSlice<f64>>,
    /// The parent's state at the previous parent time (refined boxes; sized as the parent), and whether there is one.
    older: Option<CudaSlice<f64>>,
    has_older: bool,
    /// Interpolation stencils of the band in the parent (refined boxes).
    stencil: Option<(CudaSlice<i32>, CudaSlice<f64>)>,
}

/// One box: its fluid on the cells and its spacetime.
struct FBox {
    /// Points per side, cells per side, spacing, global centre, parent index.
    n: usize,
    nc: usize,
    h: f64,
    origin: [f64; 3],
    parent: usize,
    /// The parent cell index of cell 0 per axis, and the parent cells the active cells cover per axis (refined
    /// boxes: `FluidTree`'s `cell_offset` and `covered`).
    off: [usize; 3],
    m: usize,
    /// Ghost cells inside each edge (`CellFluid::ghost`).
    ghost: usize,
    /// The covered cells (`FluidTree::covered_mask`, 1 or 0 per cell).
    cov: CudaSlice<i32>,
    /// The cells on the composite grid (`FluidTree::composite_mask`, 1 or 0 per cell), for the rest-mass budget.
    comp: CudaSlice<i32>,
    /// This box's budget since the last coarse step's end (`CellFluid::budget`), and the lowest zeroed face of its
    /// first box step that had one (`CellFluid`'s `zero_first`).
    acc: FluidBudget,
    zero_first: Option<usize>,
    space: Option<Space>,
    u: CudaSlice<f64>,
    q: CudaSlice<f64>,
    met: CudaSlice<f64>,
    u0: CudaSlice<f64>,
    u1: CudaSlice<f64>,
    /// The fluid before and after this box's step (boxes with children, for their ghost cells).
    u_old: Option<CudaSlice<f64>>,
    u_new: Option<CudaSlice<f64>>,
    /// Flux registers ([axis][cell][5]): of its own step (while its children step), and over its parent's step;
    /// accumulated only while switched on, as `FluidTree`'s `own` and `up` are `Some`.
    own: Option<CudaSlice<f64>>,
    up: Option<CudaSlice<f64>>,
    own_on: bool,
    up_on: bool,
    /// With a tabulated EOS (roadmap 0.10): D Y_e and Y_e, its Runge–Kutta states, before and after the step, and
    /// its flux registers ([axis][cell]); one-value placeholders otherwise.
    dye: CudaSlice<f64>,
    ye: CudaSlice<f64>,
    /// y = ln T of every cell (a table).
    lt: CudaSlice<f64>,
    y0: CudaSlice<f64>,
    y1: CudaSlice<f64>,
    y_old: Option<CudaSlice<f64>>,
    y_new: Option<CudaSlice<f64>>,
    own_ye: Option<CudaSlice<f64>>,
    up_ye: Option<CudaSlice<f64>>,
    /// With neutrino leakage: the optical depths (6 per cell) and the second buffer of the sweeps; one-value
    /// placeholders otherwise.
    tau: CudaSlice<f64>,
    tau2: CudaSlice<f64>,
    /// With M1: the radiation (15 per cell) and χ (3 per cell); before and after the step (boxes with children);
    /// the flux registers ([axis][cell][15]); one-value placeholders otherwise.
    rad: CudaSlice<f64>,
    chi: CudaSlice<f64>,
    rad_old: Option<CudaSlice<f64>>,
    rad_new: Option<CudaSlice<f64>>,
    own_rad: Option<CudaSlice<f64>>,
    up_rad: Option<CudaSlice<f64>>,
    /// The magnetic field (roadmap 0.10; magnetised runs only).
    mag: Option<MagBox>,
}

/// A box's magnetic state on the GPU: [A_x | A_y | A_z | Φ̃] (4 n³), its Runge–Kutta states, the state before and
/// after the step (boxes with children, for their ghost entries), and the metric at the points (`VMetric`).
struct MagBox {
    mag: CudaSlice<f64>,
    m0: CudaSlice<f64>,
    m1: CudaSlice<f64>,
    m_old: Option<CudaSlice<f64>>,
    m_new: Option<CudaSlice<f64>>,
    vm: CudaSlice<f64>,
}

impl FBox {
    fn cells(&self) -> usize {
        self.nc * self.nc * self.nc
    }
    fn points(&self) -> usize {
        self.n * self.n * self.n
    }
}

/// A set of compiled kernels from one list: each field with the name of its kernel. Gives the struct, `NAMES` (the
/// list to compile, in this order) and `load` (each field looked up by its name, [`crate::NamedKernels::get`]; the
/// extra fields given), so that no kernel has a hand-numbered slot to keep in step with a list elsewhere.
macro_rules! kernel_set {
    ($(#[$m:meta])* struct $name:ident { $($(#[$fm:meta])* $field:ident = $kernel:literal,)* } extra { $($(#[$xm:meta])* $xf:ident: $xt:ty,)* }) => {
        $(#[$m])*
        struct $name {
            $($(#[$fm])* $field: CudaFunction,)*
            $($(#[$xm])* $xf: $xt,)*
        }
        impl $name {
            const NAMES: &'static [&'static str] = &[$($kernel),*];
            fn load(f: &crate::NamedKernels, $($xf: $xt),*) -> Result<Self, String> {
                Ok(Self { $($field: f.get($kernel)?,)* $($xf,)* })
            }
        }
    };
}

kernel_set! {
    /// The compiled kernels.
    struct Kernels {
        lin = "fluid_lin",
        vertex = "fc_vertex",
        metric = "fc_metric",
        to_prim = "fc_to_prim",
        update = "fc_update_prim",
        faces = "fc_faces",
        rhs = "fc_rhs",
        acc = "fc_acc",
        stress_cells = "fc_stress_cells",
        stress_points = "fc_stress_points",
        ghosts = "fc_ghosts",
        restrict = "fc_restrict",
        reflux = "fc_reflux",
        density = "fc_density",
        /// `fc_fold_failure`, after each recovery launch.
        fold = "fc_fold_failure",
        /// The rest-mass budget's rows and planes, and the outflow's rows (fluid_budget).
        budget_rows = "fc_budget_rows",
        budget_planes = "fc_budget_planes",
        boundary_rows = "fc_boundary_rows",
        /// eos.cu's setters of the equation of state and its table (called once, at the start).
        eos_set = "eos_set",
        eos_set_table = "eos_set_table",
        /// The leakage's `lk_kappa`, `lk_sweep`, `lk_source` (leakage.cu).
        lk_kappa = "lk_kappa",
        lk_sweep = "lk_sweep",
        lk_source = "lk_source",
        /// The M1 transport's kernels (m1.cu).
        m1_closures = "m1_closures",
        m1_coef = "m1_coef",
        m1_faces = "m1_faces",
        m1_update = "m1_update",
        m1_outflow = "m1_outflow",
        m1_limit_ghosts = "m1_limit_ghosts",
        m1_left = "m1_left",
        m1_stress_add = "m1_stress_add",
    }
    extra {
        /// `rf_fill_band` and `rf_restrict` (not in a Cowling run).
        band: Option<(CudaFunction, CudaFunction)>,
        /// mhd.cu's kernels (magnetised runs).
        mhd: Option<MhdKernels>,
    }
}

kernel_set! {
    /// mhd.cu's kernels.
    struct MhdKernels {
        face_fields = "mh_face_fields",
        cell_fields = "mh_cell_fields",
        vmetric = "mh_vmetric",
        to_prim = "mh_to_prim_cells",
        update = "mh_update_prim",
        faces = "mh_faces",
        rhs = "mh_rhs",
        gauge = "mh_gauge",
        emf = "mh_emf",
        phi = "mh_phi",
        stress_cells = "mh_stress_cells",
        ghosts = "mh_ghosts",
        restrict = "mh_restrict",
        extrapolate = "mh_extrapolate",
    }
    extra {}
}

/// The magnetic work arrays shared by all boxes: the face fields (3 n³), the cell fields (3 per cell), the face
/// data (3 axes × FDSZ per cell), the gauge scalar (n³) and the rates of the magnetic state (4 n³).
struct MhdWork {
    bt: CudaSlice<f64>,
    bc: CudaSlice<f64>,
    fd: CudaSlice<f64>,
    g: CudaSlice<f64>,
    kmag: CudaSlice<f64>,
    xi: f64,
    /// IllinoisGRMHD's limits for the recovery kernels [w_max, p_limits, k_cold] (MhdParams), and the level-0 outer
    /// boundary of the magnetic state (extrapolated or held).
    lim: CudaSlice<f64>,
    outer_extrapolate: bool,
}

/// Work arrays shared by all boxes (sized for the largest), and the fluid's parameters.
struct Work {
    /// The rates of the fluid, the face fluxes, the vertex quantities, the cells' stress-energy, D and ρ.
    k: CudaSlice<f64>,
    faces: CudaSlice<f64>,
    vert: CudaSlice<f64>,
    cs: CudaSlice<f64>,
    dens: CudaSlice<f64>,
    /// fluid_cells.cu's FP_ values: Γ, ρ_atm, excision lapse, radius and centre, the atmosphere's treatment.
    fp: CudaSlice<f64>,
    /// [the step's failing cell (`failed_point`: the lowest of the first recovery launch that failed), excision acted,
    /// covered cells reset, strong-field cells reset, zeroed face fluxes, 3·cells − the lowest zeroed face (0: none),
    /// the current recovery launch's lowest failing cell (folded into the first by `fc_fold_failure`)]
    flag: CudaSlice<i32>,
    /// The rest-mass budget's per-cell path and change of D, its rows and planes (`fluid_budget::reduce_box`) and the
    /// outflow's rows (`fluid_budget::boundary_rows`).
    code: CudaSlice<i32>,
    dm: CudaSlice<f64>,
    rows: CudaSlice<f64>,
    planes: CudaSlice<f64>,
    mhd: Option<MhdWork>,
    /// With a table: d(D Y_e)/dt and the D Y_e face fluxes (one-value placeholders otherwise).
    kye: CudaSlice<f64>,
    faces_ye: CudaSlice<f64>,
    /// With neutrino leakage: the cells' opacities (6 per cell; a placeholder otherwise).
    kap: CudaSlice<f64>,
    /// With M1: the closures (42 per cell), the coefficients (15), the face fluxes (45), the first substep's state
    /// and the second's (15 each).
    mo: CudaSlice<f64>,
    co: CudaSlice<f64>,
    rf: CudaSlice<f64>,
    star: CudaSlice<f64>,
    rad2: CudaSlice<f64>,
}

/// A refined fluid run on the GPU.
pub struct GpuFluidTree {
    gpu: Gpu,
    k: Kernels,
    w: Work,
    boxes: Vec<Vec<FBox>>,
    pub t: f64,
    params: Z4cParams,
    eps_ko: f64,
    cowling: bool,
    reflux: bool,
    gamma: f64,
    rho_atm: f64,
    /// The atmosphere's treatment (`Atmosphere::gpu_params`; fluid_cells.cu's FP_ATM..).
    atm: [f64; 9],
    excision: (f64, f64, [f64; 3]),
    excised: bool,
    /// Failed recoveries in covered cells reset to the atmosphere, as `FluidTree::covered_resets`.
    resets_covered: u64,
    /// Failed recoveries in the strong field near a horizon reset to the atmosphere, as
    /// `FluidTree::strong_field_resets`.
    resets_strong: u64,
    /// `CellFluid::strong_sqrt_gamma` (fluid_cells.cu's FP_STRONG).
    strong_sqrt_gamma: f64,
    /// The scheme at the faces (`Reconstruction::code`, `Riemann::code`, positivity 0/1), shared by every box.
    scheme: (i32, i32, i32),
    /// Whole-state transfers so far: (downloads, uploads), for tests.
    transfers: std::cell::Cell<(usize, usize)>,
    /// The failure ring's depth (0: off), as `FluidTree::ring`, and its device copies of the finest boxes' states
    /// after their last fine steps (oldest first).
    ring_depth: usize,
    ring: std::collections::VecDeque<RingCopy>,

    /// Fine steps of each finest box in the current coarse step (the ring's times).
    ring_steps: Vec<usize>,
    /// Why the ring was switched off (a device allocation failed), for the run's log; taken by `take_note`.
    note: Option<String>,
    /// The rest-mass budget since the start of the run, as `FluidTree::budget`.
    budget: FluidBudget,
    /// Tests: make every copy into the ring fail, as a device out of memory would.
    #[cfg(test)]
    fail_ring_copies: bool,
    /// A tabulated EOS: the fluid carries D Y_e; its table on the device (kept alive for the module).
    tab: bool,
    /// The prolongation of the ghost cells (`fc_ghosts`' mode: 0 minmod, 1 MC; `CellFluid::prolongation`).
    prolong_mode: i32,
    _table: Option<CudaSlice<f64>>,
    /// Neutrino leakage (`FluidTree::leakage`): the sweeps per box step and the rates' constants on the device.
    leak: Option<(usize, CudaSlice<f64>)>,
    /// The M1 transport (`FluidTree::m1`): its constants on the device and whether the closure is Eddington's; the
    /// boundary's budget (`FluidTree::m1_left`) and the counts of fallbacks and failures (`FluidTree::m1_fallbacks`,
    /// `FluidTree::m1_failures`) on the device.
    m1: Option<(CudaSlice<f64>, i32)>,
    m1_left: CudaSlice<f64>,
    m1_fallbacks: CudaSlice<i32>,
}

/// A finest box's state after one of its fine steps, kept on the device for the failure snapshot.
struct RingCopy {
    l: usize,
    i: usize,
    t: f64,
    origin: [f64; 3],
    h: f64,
    n: usize,
    nc: usize,
    /// The spacetime with its source fields, field-major (None: Cowling).
    z: Option<CudaSlice<f64>>,
    u: CudaSlice<f64>,
}

/// The spacetime state with the source fields (zero) after the Z4c fields of every point.
fn with_sources(raw: &[f64]) -> Vec<f64> {
    let mut pm = vec![0.0; raw.len() / Z4C_FIELDS * NF];
    for (p, row) in raw.chunks_exact(Z4C_FIELDS).enumerate() {
        pm[p * NF..p * NF + Z4C_FIELDS].copy_from_slice(row);
    }
    pm
}

/// The Z4c fields of a point-major state with source fields.
fn without_sources(all: &[f64]) -> Vec<f64> {
    all.chunks_exact(NF).flat_map(|c| c[..Z4C_FIELDS].to_vec()).collect()
}

fn flat(v: &[[f64; 5]]) -> Vec<f64> {
    v.iter().flatten().copied().collect()
}

fn chunk(v: &[f64]) -> Vec<[f64; 5]> {
    v.chunks_exact(5).map(|c| [c[0], c[1], c[2], c[3], c[4]]).collect()
}

/// `buf`, allocated (zeroed) with `len` values if it is not there yet.
fn ensure<'a>(s: &Arc<device::CudaStream>, buf: &'a mut Option<CudaSlice<f64>>, len: usize) -> Result<&'a mut CudaSlice<f64>, String> {
    if buf.as_ref().is_none_or(|b| b.len() != len) {
        *buf = Some(s.alloc_zeros::<f64>(len).map_err(err)?);
    }
    Ok(buf.as_mut().unwrap())
}

/// out = a·x + b·y + c·k over `len` values (fluid.cu's `fluid_lin`, the TVD RK3 combinations).
#[allow(clippy::too_many_arguments)]
fn lin(s: &Arc<device::CudaStream>, f: &CudaFunction, out: &mut CudaSlice<f64>, x: &CudaSlice<f64>, a: f64, y: &CudaSlice<f64>, b: f64, k: &CudaSlice<f64>, c: f64, len: usize) -> Result<(), String> {
    let l = len as i64;
    let mut kb = s.launch_builder(f);
    kb.arg(out).arg(x).arg(&a).arg(y).arg(&b).arg(k).arg(&c).arg(&l);
    unsafe { kb.launch(blocks(len)) }.map(|_| ()).map_err(err)
}

/// `fc_fold_failure` after a recovery launch: its lowest failing cell becomes the step's unless an earlier launch
/// failed, so the reported cell does not depend on the order the card runs the threads in.
fn fold_failure(s: &Arc<device::CudaStream>, f: &CudaFunction, flag: &mut CudaSlice<i32>) -> Result<(), String> {
    let mut kb = s.launch_builder(f);
    kb.arg(flag);
    unsafe { kb.launch(blocks(1)) }.map(|_| ()).map_err(err)
}

/// The metric at the points of a box (mhd.cu's VMetric) from the vertex quantities: `CellFluid::vmetric_from`.
fn vertex_metric(s: &Arc<device::CudaStream>, mk: &MhdKernels, vert: &CudaSlice<f64>, n: usize, vm: &mut CudaSlice<f64>) -> Result<(), String> {
    let ni = n as i32;
    let mut b = s.launch_builder(&mk.vmetric);
    b.arg(vert).arg(vm).arg(&ni);
    unsafe { b.launch(blocks(n * n * n)) }.map(|_| ()).map_err(err)
}

/// The face fields of box `b`'s magnetic state into `bt`, then the cell fields into `bc` (`CellFluid::refresh_fields`).
fn fields(s: &Arc<device::CudaStream>, mk: &MhdKernels, b: &FBox, bt: &mut CudaSlice<f64>, bc: &mut CudaSlice<f64>) -> Result<(), String> {
    let (nc, h) = (b.nc as i32, b.h);
    let mut kb = s.launch_builder(&mk.face_fields);
    kb.arg(&b.mag.as_ref().unwrap().mag).arg(&mut *bt).arg(&nc).arg(&h);
    unsafe { kb.launch(blocks(b.points())) }.map_err(err)?;
    let mut kb = s.launch_builder(&mk.cell_fields);
    kb.arg(&*bt).arg(&b.met).arg(bc).arg(&nc);
    unsafe { kb.launch(blocks(b.cells())) }.map(|_| ()).map_err(err)
}

/// The cells' metric of a box from its spacetime `zu` (field-major, n³ points): `CellFluid::metric_from`.
#[allow(clippy::too_many_arguments)]
fn cell_metric(s: &Arc<device::CudaStream>, k: &Kernels, vert: &mut CudaSlice<f64>, zu: &CudaSlice<f64>, n: usize, h: f64, met: &mut CudaSlice<f64>) -> Result<(), String> {
    let (ni, nci) = (n as i32, (n - 1) as i32);
    let mut b = s.launch_builder(&k.vertex);
    b.arg(zu).arg(&mut *vert).arg(&ni).arg(&h);
    unsafe { b.launch(blocks(n * n * n)) }.map_err(err)?;
    let mut b = s.launch_builder(&k.metric);
    b.arg(&*vert).arg(met).arg(&nci);
    unsafe { b.launch(blocks((n - 1).pow(3))) }.map(|_| ()).map_err(err)
}

impl GpuFluidTree {
    /// The state of `ft` (every box's spacetime, time history and fluid, its flags and parameters) on the GPU.
    pub fn new(ft: &FluidTree) -> Result<Self, String> {
        let f0 = &ft.fluids[0][0];
        let g0 = &ft.tree.levels[0][0].grid;
        // the root's spacetime first: the Z4c kernels with the source fields are compiled once, the other boxes are
        // its siblings on its stream
        let (gpu, root_space) = if ft.cowling {
            (Gpu::new()?, None)
        } else {
            let mut z = GpuZ4c::with_matter(g0.n(), g0.h(), &with_sources(g0.raw()), Storage::Rk4, &SourceFields)?;
            z.set_radpower(g0.radpower())?;
            (Gpu { ctx: z.gpu.ctx.clone(), stream: z.gpu.stream.clone() }, Some(z))
        };
        let magnetised = f0.mhd.is_some();
        let (src, all_names): (String, Vec<&str>) = if magnetised {
            (format!("{}\n{FLUID_CELLS_SRC}\n{}\n{}\n{MHD_SRC}", kernel_source(), crate::leakage::LEAKAGE_SRC, crate::m1::M1_SRC), Kernels::NAMES.iter().chain(MhdKernels::NAMES).copied().collect())
        } else {
            (format!("{}\n{FLUID_CELLS_SRC}\n{}\n{}", kernel_source(), crate::leakage::LEAKAGE_SRC, crate::m1::M1_SRC), Kernels::NAMES.to_vec())
        };
        // each kernel by its name in the one list of `kernel_set!` (try/grmhd-m1's merge had collided two
        // hand-numbered slots)
        let f = gpu.load_named(&src, &all_names)?;
        let mhd = if magnetised { Some(MhdKernels::load(&f)?) } else { None };
        // the equation of state's table (roadmap 5e): fluid_cells.cu calls fluid.cu's helpers, which call eos.cu's
        // functions; without the table this module would evaluate the Γ-law
        if ft.fluids.iter().flatten().any(|c| c.eos != f0.eos) {
            return Err("the boxes' fluids have different equations of state".into());
        }
        let band = if ft.cowling {
            None
        } else {
            let r = gpu.load(REFINE_SRC, &["rf_fill_band", "rf_restrict"])?;
            Some((r[0].clone(), r[1].clone()))
        };
        let k = Kernels::load(&f, band, mhd)?;
        crate::eos::set_eos(&gpu, &k.eos_set, &f0.eos)?;
        let table = crate::eos::set_table(&gpu, &k.eos_set_table, &f0.eos)?;
        let s = gpu.stream.clone();
        let w = Work {
            k: s.alloc_zeros::<f64>(1).map_err(err)?,
            faces: s.alloc_zeros::<f64>(1).map_err(err)?,
            vert: s.alloc_zeros::<f64>(1).map_err(err)?,
            cs: s.alloc_zeros::<f64>(1).map_err(err)?,
            dens: s.alloc_zeros::<f64>(1).map_err(err)?,
            fp: s.alloc_zeros::<f64>(17).map_err(err)?,
            flag: s.alloc_zeros::<i32>(7).map_err(err)?,
            code: s.alloc_zeros::<i32>(1).map_err(err)?,
            dm: s.alloc_zeros::<f64>(1).map_err(err)?,
            rows: s.alloc_zeros::<f64>(1).map_err(err)?,
            planes: s.alloc_zeros::<f64>(1).map_err(err)?,
            mhd: match f0.mhd {
                Some(m) => Some(MhdWork {
                    bt: s.alloc_zeros::<f64>(1).map_err(err)?,
                    bc: s.alloc_zeros::<f64>(1).map_err(err)?,
                    fd: s.alloc_zeros::<f64>(1).map_err(err)?,
                    g: s.alloc_zeros::<f64>(1).map_err(err)?,
                    kmag: s.alloc_zeros::<f64>(1).map_err(err)?,
                    xi: m.xi,
                    lim: s.clone_htod(&[m.w_max, if m.p_limits { 1.0 } else { 0.0 }, m.k_cold]).map_err(err)?,
                    outer_extrapolate: m.outer_extrapolate,
                }),
                None => None,
            },
            kye: s.alloc_zeros::<f64>(1).map_err(err)?,
            faces_ye: s.alloc_zeros::<f64>(1).map_err(err)?,
            kap: s.alloc_zeros::<f64>(1).map_err(err)?,
            mo: s.alloc_zeros::<f64>(1).map_err(err)?,
            co: s.alloc_zeros::<f64>(1).map_err(err)?,
            rf: s.alloc_zeros::<f64>(1).map_err(err)?,
            star: s.alloc_zeros::<f64>(1).map_err(err)?,
            rad2: s.alloc_zeros::<f64>(1).map_err(err)?,
        };
        let m1 = match &ft.m1 {
            Some((m, prm)) => Some((crate::m1::upload_params(&gpu, prm)?, (m.closure == numerical_relativity::hydro::m1::ClosureKind::Eddington) as i32)),
            None => None,
        };
        let leak = match &ft.leakage {
            Some((lk, params)) => Some((lk.sweeps, crate::leakage::upload_params(&gpu, params)?)),
            None => None,
        };
        let mut me = Self {
            gpu,
            k,
            w,
            boxes: Vec::new(),
            t: ft.tree.t,
            params: ft.params,
            eps_ko: ft.eps_ko,
            cowling: ft.cowling,
            reflux: ft.reflux,
            gamma: f0.eos.gamma_arg(),
            rho_atm: f0.rho_atm,
            atm: f0.atm.gpu_params(),
            excision: (f0.excision_lapse, f0.excision_radius, f0.excision_centre),
            excised: false,
            resets_covered: 0,
            resets_strong: 0,
            strong_sqrt_gamma: f0.strong_sqrt_gamma,
            scheme: (f0.scheme.reconstruction.code(), f0.scheme.riemann.code(), f0.scheme.positivity as i32),
            transfers: std::cell::Cell::new((0, 0)),
            ring_depth: ft.ring.as_ref().map_or(0, |r| r.depth),
            ring: std::collections::VecDeque::new(),
            ring_steps: Vec::new(),
            note: None,
            budget: FluidBudget::default(),
            #[cfg(test)]
            fail_ring_copies: false,
            tab: f0.eos.is_tabulated(),
            prolong_mode: match f0.prolongation {
                numerical_relativity::hydro::fluid_cells::Prolongation::Minmod => 0,
                numerical_relativity::hydro::fluid_cells::Prolongation::Mc => 1,
            },
            _table: table,
            leak,
            m1,
            m1_left: s.alloc_zeros::<f64>(5).map_err(err)?,
            m1_fallbacks: s.alloc_zeros::<i32>(2).map_err(err)?,
        };
        let root = me.alloc_box(ft, 0, 0, root_space)?;
        me.boxes.push(vec![root]);
        me.upload_from(ft)?;
        Ok(me)
    }

    fn stream(&self) -> Arc<device::CudaStream> {
        self.gpu.stream.clone()
    }

    /// A new box for `ft`'s box (l, i), its buffers allocated (filled by `upload_from`); `space` the root's.
    fn alloc_box(&self, ft: &FluidTree, l: usize, i: usize, space: Option<GpuZ4c>) -> Result<FBox, String> {
        let s = self.stream();
        let nd = &ft.tree.levels[l][i];
        let (n, nc) = (nd.grid.n(), nd.grid.n() - 1);
        let cells = nc * nc * nc;
        let yl = if self.tab { cells } else { 1 };
        let tl = if self.leak.is_some() { 6 * cells } else { 1 };
        let rl = if self.m1.is_some() { cells } else { 1 };
        let space = if self.cowling {
            None
        } else {
            let z = match space {
                Some(z) => z,
                None => self.boxes[0][0].space.as_ref().unwrap().z.sibling(n, nd.grid.h(), &with_sources(nd.grid.raw()), Storage::Rk4)?,
            };
            let len = NF * n * n * n;
            let older = if l > 0 {
                let pn = ft.tree.levels[l - 1][nd.parent].grid.n();
                Some(s.alloc_zeros::<f64>(NF * pn * pn * pn).map_err(err)?)
            } else {
                None
            };
            Some(Space { z, z0: s.alloc_zeros::<f64>(len).map_err(err)?, z1: s.alloc_zeros::<f64>(len).map_err(err)?, old: None, new: None, older, has_older: false, stencil: None })
        };
        Ok(FBox {
            n,
            nc,
            h: nd.grid.h(),
            origin: nd.origin,
            parent: nd.parent,
            off: [0; 3],
            m: 0,
            ghost: ft.fluids[l][i].ghost(),
            cov: s.alloc_zeros::<i32>(cells).map_err(err)?,
            comp: s.alloc_zeros::<i32>(cells).map_err(err)?,
            acc: FluidBudget::default(),
            zero_first: None,
            space,
            u: s.alloc_zeros::<f64>(5 * cells).map_err(err)?,
            q: s.alloc_zeros::<f64>(5 * cells).map_err(err)?,
            met: s.alloc_zeros::<f64>(MSZ * cells).map_err(err)?,
            u0: s.alloc_zeros::<f64>(5 * cells).map_err(err)?,
            u1: s.alloc_zeros::<f64>(5 * cells).map_err(err)?,
            u_old: None,
            u_new: None,
            own: None,
            up: None,
            own_on: false,
            up_on: false,
            mag: if self.k.mhd.is_some() {
                let nv = 4 * n * n * n;
                Some(MagBox {
                    mag: s.alloc_zeros::<f64>(nv).map_err(err)?,
                    m0: s.alloc_zeros::<f64>(nv).map_err(err)?,
                    m1: s.alloc_zeros::<f64>(nv).map_err(err)?,
                    m_old: None,
                    m_new: None,
                    vm: s.alloc_zeros::<f64>(VMSZ * n * n * n).map_err(err)?,
                })
            } else {
                None
            },
            dye: s.alloc_zeros::<f64>(yl).map_err(err)?,
            ye: s.alloc_zeros::<f64>(yl).map_err(err)?,
            lt: s.alloc_zeros::<f64>(yl).map_err(err)?,
            y0: s.alloc_zeros::<f64>(yl).map_err(err)?,
            y1: s.alloc_zeros::<f64>(yl).map_err(err)?,
            y_old: None,
            y_new: None,
            own_ye: None,
            up_ye: None,
            tau: s.alloc_zeros::<f64>(tl).map_err(err)?,
            tau2: s.alloc_zeros::<f64>(tl).map_err(err)?,
            rad: s.alloc_zeros::<f64>(15 * rl).map_err(err)?,
            chi: s.alloc_zeros::<f64>(3 * rl).map_err(err)?,
            rad_old: None,
            rad_new: None,
            own_rad: None,
            up_rad: None,
        })
    }

    /// Replace the GPU state by `ft`'s: every box's spacetime and time history, fluid, the time and the layout
    /// (the boxes of a level whose layout changed are made anew), the excision; the cells' metric from the
    /// spacetime (in a Cowling run the one the processor holds; otherwise it is recomputed before it is used).
    pub fn upload_from(&mut self, ft: &FluidTree) -> Result<(), String> {
        let s = self.stream();
        let root = &ft.tree.levels[0][0];
        if self.boxes[0][0].n != root.grid.n() || ft.tree.levels[0].len() != 1 {
            return Err("the root box differs from the GPU's".into());
        }
        let mut rebuilt = false;
        for l in 1..ft.tree.levels.len() {
            let same = !rebuilt
                && self.boxes.get(l).is_some_and(|lv| lv.len() == ft.tree.levels[l].len() && lv.iter().zip(&ft.tree.levels[l]).all(|(b, nd)| b.n == nd.grid.n() && b.parent == nd.parent));
            if !same {
                rebuilt = true;
                let level = (0..ft.tree.levels[l].len()).map(|i| self.alloc_box(ft, l, i, None)).collect::<Result<Vec<_>, _>>()?;
                if l < self.boxes.len() {
                    self.boxes[l] = level;
                } else {
                    self.boxes.push(level);
                }
            }
        }
        self.boxes.truncate(ft.tree.levels.len());
        let (mut max_pts, mut max_cells, mut max_nc) = (0, 0, 0);
        for l in 0..self.boxes.len() {
            for i in 0..self.boxes[l].len() {
                let nd = &ft.tree.levels[l][i];
                let fl = &ft.fluids[l][i];
                assert_eq!(fl.nc, self.boxes[l][i].nc, "box ({l}, {i}): the fluid's cells differ from the grid's");
                let (off, m) = if l > 0 { (cell_offset(&ft.fluids[l - 1][nd.parent], fl), (fl.nc - 2 * fl.ghost()) / 2) } else { ([0; 3], 0) };
                let stencil = if l > 0 && !self.cowling {
                    let p = &self.boxes[l - 1][nd.parent];
                    Some(band_stencil(&s, nd.grid.n(), nd.grid.h(), nd.origin, p.n, p.h, p.origin, false).map_err(|e| format!("level {l} box {i}: {e}"))?)
                } else {
                    None
                };
                let b = &mut self.boxes[l][i];
                b.origin = nd.origin;
                b.parent = nd.parent;
                b.off = off;
                b.m = m;
                b.ghost = fl.ghost();
                s.memcpy_htod(&flat(&fl.u), &mut b.u).map_err(err)?;
                let mask = ft.covered_mask(l, i);
                let cov: Vec<i32> = if mask.is_empty() { vec![0; b.cells()] } else { mask.iter().map(|&c| c as i32).collect() };
                s.memcpy_htod(&cov, &mut b.cov).map_err(err)?;
                let comp: Vec<i32> = ft.composite_mask(l, i).iter().map(|&c| c as i32).collect();
                s.memcpy_htod(&comp, &mut b.comp).map_err(err)?;
                b.acc = FluidBudget::default();
                b.zero_first = None;
                s.memcpy_htod(&flat(&fl.q), &mut b.q).map_err(err)?;
                if let Some(mb) = b.mag.as_mut() {
                    s.memcpy_htod(&fl.mag, &mut mb.mag).map_err(err)?;
                }
                if self.tab {
                    s.memcpy_htod(&fl.dye, &mut b.dye).map_err(err)?;
                    s.memcpy_htod(&fl.ye, &mut b.ye).map_err(err)?;
                    s.memcpy_htod(&fl.temp, &mut b.lt).map_err(err)?;
                }
                if self.leak.is_some() {
                    if fl.tau.len() != fl.u.len() {
                        return Err(format!("box ({l}, {i}): the fluid has no optical depths (FluidTree::enable_leakage)"));
                    }
                    s.memcpy_htod(&fl.tau.iter().flatten().copied().collect::<Vec<_>>(), &mut b.tau).map_err(err)?;
                }
                if self.m1.is_some() {
                    if fl.rad.len() != fl.u.len() {
                        return Err(format!("box ({l}, {i}): the fluid has no radiation (FluidTree::enable_m1)"));
                    }
                    s.memcpy_htod(&fl.rad.iter().flatten().copied().collect::<Vec<_>>(), &mut b.rad).map_err(err)?;
                    s.memcpy_htod(&fl.chi.iter().flatten().copied().collect::<Vec<_>>(), &mut b.chi).map_err(err)?;
                }
                b.own_on = false;
                b.up_on = false;
                max_pts = max_pts.max(b.points());
                max_cells = max_cells.max(b.cells());
                max_nc = max_nc.max(b.nc);
                match b.space.as_mut() {
                    Some(sp) => {
                        sp.z.upload_state(&with_sources(nd.grid.raw()))?;
                        sp.has_older = false;
                        if let Some(o) = ft.tree.older(l, i) {
                            s.memcpy_htod(&to_field_major(&with_sources(o), NF), sp.older.as_mut().unwrap()).map_err(err)?;
                            sp.has_older = true;
                        }
                        sp.stencil = stencil;
                    }
                    None => {
                        // Cowling: the cells' metric of the fixed spacetime, computed once (as the processor's)
                        let zu = s.clone_htod(&to_field_major(nd.grid.raw(), Z4C_FIELDS)).map_err(err)?;
                        let mut vert = s.alloc_zeros::<f64>(VSZ * b.points()).map_err(err)?;
                        cell_metric(&s, &self.k, &mut vert, &zu, b.n, b.h, &mut b.met)?;
                        if let (Some(mk), Some(mb)) = (self.k.mhd.as_ref(), b.mag.as_mut()) {
                            vertex_metric(&s, mk, &vert, b.n, &mut mb.vm)?;
                        }
                    }
                }
            }
        }
        // the shared work arrays, for the largest box
        let w = &mut self.w;
        let yc = if self.tab { max_cells } else { 1 };
        let kc = if self.leak.is_some() { 6 * max_cells } else { 1 };
        let mc = if self.m1.is_some() { max_cells } else { 1 };
        for (buf, len) in [
            (&mut w.k, 5 * max_cells),
            (&mut w.faces, 15 * max_cells),
            (&mut w.vert, VSZ * max_pts),
            (&mut w.cs, 11 * max_cells),
            (&mut w.dens, 2 * max_cells),
            (&mut w.dm, max_cells),
            (&mut w.rows, 2 * PATHS * max_nc * max_nc),
            (&mut w.planes, 2 * PATHS * max_nc),
            (&mut w.kye, yc),
            (&mut w.faces_ye, 3 * yc),
            (&mut w.kap, kc),
            (&mut w.mo, 42 * mc),
            (&mut w.co, 15 * mc),
            (&mut w.rf, 45 * mc),
            (&mut w.star, 15 * mc),
            (&mut w.rad2, 15 * mc),
        ] {
            if buf.len() < len {
                *buf = s.alloc_zeros::<f64>(len).map_err(err)?;
            }
        }
        if w.code.len() < max_cells {
            w.code = s.alloc_zeros::<i32>(max_cells).map_err(err)?;
        }
        if let Some(mw) = w.mhd.as_mut() {
            for (buf, len) in [(&mut mw.bt, 3 * max_pts), (&mut mw.bc, 3 * max_cells), (&mut mw.fd, 3 * FDSZ * max_cells), (&mut mw.g, max_pts), (&mut mw.kmag, 4 * max_pts)] {
                if buf.len() < len {
                    *buf = s.alloc_zeros::<f64>(len).map_err(err)?;
                }
            }
        }
        self.t = ft.tree.t;
        if self.m1.is_some() {
            s.memcpy_htod(&ft.m1_left, &mut self.m1_left).map_err(err)?;
            s.memcpy_htod(&[ft.m1_fallbacks as i32, ft.m1_failures as i32], &mut self.m1_fallbacks).map_err(err)?;
        }
        let f0 = &ft.fluids[0][0];
        (self.resets_covered, self.resets_strong) = (ft.covered_resets(), ft.strong_field_resets());
        self.strong_sqrt_gamma = f0.strong_sqrt_gamma;
        self.excised |= ft.excised();
        self.resets_covered = ft.covered_resets();
        self.resets_strong = ft.strong_field_resets();
        self.budget = ft.budget.clone();
        self.strong_sqrt_gamma = f0.strong_sqrt_gamma;
        self.set_excision(f0.excision_lapse, f0.excision_radius, f0.excision_centre);
        let (d, u) = self.transfers.get();
        self.transfers.set((d, u + 1));
        Ok(())
    }

    /// Copy the GPU state into `ft` (every box's spacetime and time history, conserved and primitive variables,
    /// the time, the excision flag); `ft` must have the same layout. The cells' metric of `ft` is left as it was
    /// (on the processor it is recomputed from the spacetime before it is next used; Cowling: it does not change),
    /// except with neutrinos or a magnetic field, whose observers on the processor read it: then it is the metric
    /// of the downloaded spacetime.
    pub fn download_into(&self, ft: &mut FluidTree) -> Result<(), String> {
        let s = self.stream();
        for (l, level) in self.boxes.iter().enumerate() {
            for (i, b) in level.iter().enumerate() {
                assert_eq!((ft.tree.levels[l][i].grid.n(), ft.tree.levels[l][i].origin), (b.n, b.origin), "box ({l}, {i}): the layouts differ");
                if let Some(sp) = &b.space {
                    let mut all = vec![0.0; NF * b.points()];
                    sp.z.download_state(&mut all)?;
                    ft.tree.levels[l][i].grid.raw_mut().copy_from_slice(&without_sources(&all));
                    let older = match (&sp.older, sp.has_older) {
                        (Some(o), true) => Some(without_sources(&to_point_major(&s.clone_dtoh(o).map_err(err)?, NF))),
                        _ => None,
                    };
                    ft.tree.set_older(l, i, older);
                } else if l > 0 {
                    // Cowling: the processor drops the time history at every step
                    ft.tree.set_older(l, i, None);
                }
                let f = &mut ft.fluids[l][i];
                f.u = chunk(&s.clone_dtoh(&b.u).map_err(err)?);
                f.q = chunk(&s.clone_dtoh(&b.q).map_err(err)?);
                if self.tab {
                    f.dye = s.clone_dtoh(&b.dye).map_err(err)?;
                    f.ye = s.clone_dtoh(&b.ye).map_err(err)?;
                    f.temp = s.clone_dtoh(&b.lt).map_err(err)?;
                }
                if self.leak.is_some() {
                    f.tau = s.clone_dtoh(&b.tau).map_err(err)?.chunks_exact(6).map(|v| std::array::from_fn(|k| v[k])).collect();
                    // the cells' metric of this state, for the processor's observers of the neutrinos (the
                    // `neutrinos` observer reads it; before 0.10's port it refreshed it itself)
                    if b.space.is_some() {
                        f.refresh_metric(&ft.tree.levels[l][i].grid);
                    }
                }
                if self.m1.is_some() {
                    f.rad = s.clone_dtoh(&b.rad).map_err(err)?.chunks_exact(15).map(|v| std::array::from_fn(|k| v[k])).collect();
                    f.chi = s.clone_dtoh(&b.chi).map_err(err)?.chunks_exact(3).map(|v| std::array::from_fn(|k| v[k])).collect();
                    // the cells' metric of this state (the `neutrinos` observer's spheres and the `fields` observer's
                    // radiation read it)
                    if b.space.is_some() {
                        f.refresh_metric(&ft.tree.levels[l][i].grid);
                    }
                }
                f.excised = self.excised;
                if let Some(mb) = &b.mag {
                    // the magnetic state, and on the processor the cells' metric and field of this state (the
                    // `magnetic` observer reads them; the same operations as the GPU's, so the same bits)
                    f.mag = s.clone_dtoh(&mb.mag).map_err(err)?;
                    if b.space.is_some() {
                        f.refresh_metric(&ft.tree.levels[l][i].grid);
                    }
                    f.refresh_fields();
                }
            }
        }
        if self.m1.is_some() {
            let left = s.clone_dtoh(&self.m1_left).map_err(err)?;
            ft.m1_left = std::array::from_fn(|k| left[k]);
            let counts = s.clone_dtoh(&self.m1_fallbacks).map_err(err)?;
            (ft.m1_fallbacks, ft.m1_failures) = (counts[0] as usize, counts[1] as usize);
        }
        (ft.resets_covered, ft.resets_strong) = (self.resets_covered, self.resets_strong);
        ft.tree.t = self.t;
        ft.resets_covered = self.resets_covered;
        ft.resets_strong = self.resets_strong;
        ft.budget = self.budget.clone();
        let (d, u) = self.transfers.get();
        self.transfers.set((d + 1, u));
        Ok(())
    }

    /// Copy D and ρ of every cell into `ft` (`u[·][0]`, `q[·][0]`; nothing else).
    pub fn download_density(&mut self, ft: &mut FluidTree) -> Result<(), String> {
        let s = self.stream();
        for (l, level) in self.boxes.iter().enumerate() {
            for (i, b) in level.iter().enumerate() {
                let nc = b.cells();
                let n = nc as i64;
                let mut k = s.launch_builder(&self.k.density);
                k.arg(&b.u).arg(&b.q).arg(&mut self.w.dens).arg(&n);
                unsafe { k.launch(blocks(nc)) }.map_err(err)?;
                let v = s.clone_dtoh(&self.w.dens.slice(0..2 * nc)).map_err(err)?;
                let f = &mut ft.fluids[l][i];
                for p in 0..nc {
                    f.u[p][0] = v[2 * p];
                    f.q[p][0] = v[2 * p + 1];
                }
            }
        }
        Ok(())
    }

    /// Whole-state transfers so far: (downloads, uploads; the first upload in `new`).
    pub fn full_transfers(&self) -> (usize, usize) {
        self.transfers.get()
    }

    /// The hydro-excision of every box, as `FluidTree::set_excision`.
    pub fn set_excision(&mut self, lapse: f64, radius: f64, centre: [f64; 3]) {
        self.excision = (lapse, radius, centre);
        let a = self.atm;
        let fp = [self.gamma, self.rho_atm, lapse, radius, centre[0], centre[1], centre[2], a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7], a[8], self.strong_sqrt_gamma];
        self.gpu.stream.memcpy_htod(&fp, &mut self.w.fp).expect("upload of the fluid's parameters");
    }

    /// Keep the finest boxes' states after each of their last `depth` fine steps on the device (0: none), as
    /// `FluidTree::ring`.
    pub fn set_failure_ring(&mut self, depth: usize) {
        self.ring_depth = depth;
        if depth == 0 {
            self.ring.clear();
        }
    }

    /// Box (l, i) of the finest level after a step of `dt`, into the ring (if it is on), as `FluidTree`'s
    /// `keep_in_ring`: device-to-device copies, the buffers of the box's oldest copy reused.
    fn keep_in_ring(&mut self, l: usize, i: usize, dt: f64) -> Result<(), String> {
        if self.ring_depth == 0 || i >= self.ring_steps.len() {
            return Ok(());
        }
        // a copy the card has no memory for switches the ring off (review 1.1: the medium benchmark's ring needs
        // 5.1 GB more when the horizon forms); the run goes on without a failure snapshot's last steps
        if let Err(e) = self.copy_into_ring(l, i, dt) {
            let kept = self.ring.len();
            self.ring_depth = 0;
            self.ring.clear();
            self.note = Some(format!("the failure ring is switched off: a copy of box ({l}, {i}) could not be made on the GPU ({e}); {kept} copies freed, the run goes on without the last fine steps in a failure snapshot"));
        }
        Ok(())
    }

    /// [`Self::keep_in_ring`]'s copy.
    fn copy_into_ring(&mut self, l: usize, i: usize, dt: f64) -> Result<(), String> {
        #[cfg(test)]
        if self.fail_ring_copies {
            return Err("out of memory (test)".into());
        }
        self.ring_steps[i] += 1;
        let t = self.t + self.ring_steps[i] as f64 * dt;
        let s = self.stream();
        let b = &self.boxes[l][i];
        let mine = self.ring.iter().filter(|e| e.l == l && e.i == i).count();
        let reuse = if mine >= self.ring_depth { self.ring.iter().position(|e| e.l == l && e.i == i).and_then(|k| self.ring.remove(k)) } else { None };
        let (mut zbuf, mut ubuf) = match reuse {
            Some(e) => (e.z, Some(e.u)),
            None => (None, None),
        };
        let zc = match &b.space {
            Some(sp) => {
                let buf = ensure(&s, &mut zbuf, sp.z.u.len())?;
                s.memcpy_dtod(&sp.z.u, buf).map_err(err)?;
                zbuf
            }
            None => None,
        };
        s.memcpy_dtod(&b.u, ensure(&s, &mut ubuf, b.u.len())?).map_err(err)?;
        let uc = ubuf.expect("allocated");
        self.ring.push_back(RingCopy { l, i, t, origin: b.origin, h: b.h, n: b.n, nc: b.nc, z: zc, u: uc });
        Ok(())
    }

    /// The ring's states, downloaded (oldest first; the spacetime without the source fields, no primitives).
    pub fn failure_ring(&self) -> Result<Vec<numerical_relativity::hydro::failure::BoxState>, String> {
        let s = self.stream();
        let mut v = Vec::new();
        for e in &self.ring {
            let z = match &e.z {
                Some(z) => without_sources(&to_point_major(&s.clone_dtoh(z).map_err(err)?, NF)),
                None => vec![f64::NAN; Z4C_FIELDS * e.n * e.n * e.n],
            };
            let u = chunk(&s.clone_dtoh(&e.u).map_err(err)?);
            v.push(numerical_relativity::hydro::failure::BoxState { level: e.l, index: e.i, t: e.t, origin: e.origin, h: e.h, n: e.n, z, nc: e.nc, u, q: Vec::new() });
        }
        Ok(v)
    }

    /// Whether the excision has acted, as `FluidTree::excised`.
    pub fn excised(&self) -> bool {
        self.excised
    }

    /// Failed recoveries in covered cells reset to the atmosphere, as `FluidTree::covered_resets`.
    pub fn covered_resets(&self) -> u64 {
        self.resets_covered
    }

    /// The rest-mass budget since the start of the run, as `FluidTree::budget`.
    pub fn budget(&self) -> FluidBudget {
        self.budget.clone()
    }

    /// One step of the coarsest level by `dt` (level l takes 2^l steps), as `FluidTree::step` (a failure in a box
    /// names it: `numerical_relativity::Error::in_box`).
    pub fn step(&mut self, dt: f64) -> numerical_relativity::Result<()> {
        self.ring_steps = vec![0; self.boxes.last().map_or(0, |l| l.len())];
        self.advance(0, 0, dt, 0.0, 0.0)?;
        // the boxes' budgets into the run's, in (level, index) order (FluidTree's collect_budget)
        let t = self.t;
        for b in self.boxes.iter_mut().flatten() {
            let mut acc = std::mem::take(&mut b.acc);
            acc.first_zero_flux = b.zero_first.take().map(|k| {
                let n3 = b.cells();
                let x = numerical_relativity::hydro::fluid_budget::face_centre(b.nc, b.h, b.origin, k / n3, k % n3);
                [t, x[0], x[1], x[2]]
            });
            self.budget.add(&acc);
        }
        self.t += dt;
        Ok(())
    }

    fn children(&self, l: usize, i: usize) -> Vec<usize> {
        match self.boxes.get(l + 1) {
            Some(next) => (0..next.len()).filter(|&c| next[c].parent == i).collect(),
            None => Vec::new(),
        }
    }

    /// The recovery's flags after a step of box (l, i): a failed recovery inside the matter is an error (the first
    /// failing cell named), the excision's flag is kept and the covered cells reset are counted.
    fn check_flag(&mut self, l: usize, i: usize) -> Result<(), String> {
        let s = self.stream();
        let mut f = s.clone_dtoh(&self.w.flag).map_err(err)?;
        self.excised |= f[1] != 0;
        if f[2] != 0 || f[3] != 0 || f[4] != 0 || f[5] != 0 {
            self.resets_covered += f[2] as u64;
            self.resets_strong += f[3] as u64;
            let b = &mut self.boxes[l][i];
            b.acc.zero_fluxes += f[4] as u64;
            if f[5] != 0 && b.zero_first.is_none() {
                b.zero_first = Some(3 * b.cells() - f[5] as usize);
            }
            for v in &mut f[2..6] {
                *v = 0;
            }
            s.memcpy_htod(&f, &mut self.w.flag).map_err(err)?;
        }
        if let Some(p) = failed_point(f[0]) {
            s.memset_zeros(&mut self.w.flag).map_err(err)?;
            let b = &self.boxes[l][i];
            let nc = b.nc;
            let c = [p / (nc * nc), (p / nc) % nc, p % nc];
            let x: [f64; 3] = std::array::from_fn(|a| b.origin[a] + (c[a] as f64 + 0.5 - 0.5 * nc as f64) * b.h);
            let u = s.clone_dtoh(&b.u.slice(5 * p..5 * p + 5)).map_err(err)?;
            let m = s.clone_dtoh(&b.met.slice(MSZ * p..MSZ * p + MSZ)).map_err(err)?;
            return Err(format!(
                "con2prim failed inside the matter in box ({l}, {i}), first at ({:.3}, {:.3}, {:.3}): D = {:.4e}, tau = {:.4e} (densitized; sqrt(gamma) = {:.4}), lapse {:.4}",
                x[0], x[1], x[2], u[0], u[4], m[12], m[19]
            ));
        }
        Ok(())
    }

    /// The stage rates of box (l, i), as `FluidTree`'s `rates`: unless Cowling the cells' metric from the current
    /// spacetime; the primitives (into q), the face fluxes (into the shared `faces`), the fluid's rates (into the
    /// shared `k`); unless Cowling the stress-energy into the source fields and Z4c's right-hand side (into z.r; on
    /// refined boxes the interior only: their band is filled from the parent after the stage). `dt` the box's step
    /// (the positivity limiter's Δt/h).
    fn rates(&mut self, l: usize, i: usize, dt: f64) -> Result<(), String> {
        if self.k.mhd.is_some() {
            return self.rates_mhd(l, i, dt);
        }
        let s = self.stream();
        let (k, w) = (&self.k, &mut self.w);
        let b = &mut self.boxes[l][i];
        let (nc, cells, h, gamma) = (b.nc as i32, b.cells(), b.h, self.gamma);
        let (ghost, (rec, riemann, pp), lambda) = (b.ghost as i32, self.scheme, dt / b.h);
        if let Some(sp) = &b.space {
            cell_metric(&s, k, &mut w.vert, &sp.z.u, b.n, b.h, &mut b.met)?;
        }
        let [ox, oy, oz] = b.origin;
        let tab = self.tab as i32;
        let mut kb = s.launch_builder(&k.to_prim);
        kb.arg(&b.u).arg(&mut b.q).arg(&b.met).arg(&nc).arg(&h).arg(&ox).arg(&oy).arg(&oz).arg(&w.fp).arg(&mut w.flag).arg(&b.cov);
        kb.arg(&b.dye).arg(&mut b.ye).arg(&mut b.lt).arg(&tab);
        unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
        fold_failure(&s, &k.fold, &mut w.flag)?;
        let mut kb = s.launch_builder(&k.faces);
        kb.arg(&b.u).arg(&b.q).arg(&b.met).arg(&mut w.faces).arg(&nc).arg(&gamma).arg(&ghost).arg(&rec).arg(&riemann).arg(&pp).arg(&lambda).arg(&mut w.flag);
        kb.arg(&b.ye).arg(&b.lt).arg(&mut w.faces_ye).arg(&tab);
        unsafe { kb.launch(blocks(3 * cells)) }.map_err(err)?;
        let mut kb = s.launch_builder(&k.rhs);
        kb.arg(&b.u).arg(&b.q).arg(&b.met).arg(&w.faces).arg(&mut w.k).arg(&nc).arg(&h).arg(&gamma).arg(&ghost);
        kb.arg(&b.ye).arg(&b.lt).arg(&w.faces_ye).arg(&mut w.kye).arg(&tab);
        unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
        if let Some(sp) = b.space.as_mut() {
            let mut kb = s.launch_builder(&k.stress_cells);
            kb.arg(&b.q).arg(&b.met).arg(&mut w.cs).arg(&nc).arg(&gamma).arg(&b.ye).arg(&b.lt).arg(&tab);
            unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
            if self.m1.is_some() {
                // the neutrinos' stress-energy (CellFluid::stress_energy_points with M1)
                let mut kb = s.launch_builder(&k.m1_stress_add);
                kb.arg(&b.rad).arg(&b.chi).arg(&b.q).arg(&b.met).arg(&mut w.cs).arg(&nc);
                unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
            }
            let src = Z4C_FIELDS as i32;
            let mut kb = s.launch_builder(&k.stress_points);
            kb.arg(&w.cs).arg(&mut sp.z.u).arg(&nc).arg(&src);
            unsafe { kb.launch(blocks(b.n * b.n * b.n)) }.map_err(err)?;
            if l == 0 {
                sp.z.rhs(&self.params, self.eps_ko)?;
            } else {
                sp.z.rhs_interior(&self.params, self.eps_ko)?;
            }
        }
        Ok(())
    }

    /// `rates` with the magnetic field (roadmap 0.10), as `CellFluid::rhs_mhd`: unless Cowling the cells' and the
    /// points' metric from the current spacetime; the face and cell fields of the stage's magnetic state, the
    /// primitives, the faces with the field (fluxes into `faces`, the rest into the face data), the rates of the
    /// conserved variables (into `k`) and of the magnetic state (into `kmag`: the electric fields at the edges, then
    /// the gauge at the vertices); unless Cowling the stress-energy with the field and Z4c's right-hand side.
    fn rates_mhd(&mut self, l: usize, i: usize, dt: f64) -> Result<(), String> {
        let s = self.stream();
        let (k, w) = (&self.k, &mut self.w);
        let mk = k.mhd.as_ref().unwrap();
        let mw = w.mhd.as_mut().unwrap();
        let b = &mut self.boxes[l][i];
        let (nc, cells, h, gamma) = (b.nc as i32, b.cells(), b.h, self.gamma);
        let (ghost, (rec, _, pp), lambda) = (b.ghost as i32, self.scheme, dt / b.h);
        if let Some(sp) = &b.space {
            cell_metric(&s, k, &mut w.vert, &sp.z.u, b.n, b.h, &mut b.met)?;
            vertex_metric(&s, mk, &w.vert, b.n, &mut b.mag.as_mut().unwrap().vm)?;
        }
        fields(&s, mk, b, &mut mw.bt, &mut mw.bc)?;
        let [ox, oy, oz] = b.origin;
        let tab = self.tab as i32;
        let mut kb = s.launch_builder(&mk.to_prim);
        kb.arg(&b.u).arg(&mut b.q).arg(&b.met).arg(&mw.bc).arg(&nc).arg(&h).arg(&ox).arg(&oy).arg(&oz).arg(&w.fp).arg(&mut w.flag);
        kb.arg(&b.dye).arg(&mut b.ye).arg(&mut b.lt).arg(&tab).arg(&mw.lim).arg(&b.cov);
        unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
        fold_failure(&s, &k.fold, &mut w.flag)?;
        let mut kb = s.launch_builder(&mk.faces);
        kb.arg(&b.u).arg(&b.q).arg(&b.met).arg(&mw.bc).arg(&mw.bt).arg(&mut w.faces).arg(&mut mw.fd).arg(&nc).arg(&gamma).arg(&ghost).arg(&rec).arg(&pp).arg(&lambda);
        kb.arg(&b.ye).arg(&b.lt).arg(&mut w.faces_ye).arg(&tab);
        unsafe { kb.launch(blocks(3 * cells)) }.map_err(err)?;
        let mut kb = s.launch_builder(&mk.rhs);
        kb.arg(&b.u).arg(&b.q).arg(&b.met).arg(&mw.bc).arg(&w.faces).arg(&mut w.k).arg(&nc).arg(&h).arg(&gamma).arg(&ghost);
        kb.arg(&b.ye).arg(&b.lt).arg(&w.faces_ye).arg(&mut w.kye).arg(&tab);
        unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
        let mb = b.mag.as_ref().unwrap();
        let pts = b.points();
        let mut kb = s.launch_builder(&mk.gauge);
        kb.arg(&mb.mag).arg(&mb.vm).arg(&mut mw.g).arg(&nc).arg(&ghost);
        unsafe { kb.launch(blocks(pts)) }.map_err(err)?;
        let mut kb = s.launch_builder(&mk.emf);
        kb.arg(&mw.fd).arg(&mw.bt).arg(&mb.vm).arg(&mw.g).arg(&mut mw.kmag).arg(&nc).arg(&h).arg(&ghost).arg(&rec);
        unsafe { kb.launch(blocks(3 * pts)) }.map_err(err)?;
        let xi = mw.xi;
        let mut kb = s.launch_builder(&mk.phi);
        kb.arg(&mb.mag).arg(&mb.vm).arg(&mut mw.kmag).arg(&nc).arg(&h).arg(&ghost).arg(&xi);
        unsafe { kb.launch(blocks(pts)) }.map_err(err)?;
        if let Some(sp) = b.space.as_mut() {
            let mut kb = s.launch_builder(&mk.stress_cells);
            kb.arg(&b.q).arg(&b.met).arg(&mw.bc).arg(&mut w.cs).arg(&nc).arg(&gamma).arg(&b.ye).arg(&b.lt).arg(&tab);
            unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
            if self.m1.is_some() {
                // the neutrinos' stress-energy on top of the magnetised fluid's (as the hydrodynamic stage)
                let mut kb = s.launch_builder(&k.m1_stress_add);
                kb.arg(&b.rad).arg(&b.chi).arg(&b.q).arg(&b.met).arg(&mut w.cs).arg(&nc);
                unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
            }
            let src = Z4C_FIELDS as i32;
            let mut kb = s.launch_builder(&k.stress_points);
            kb.arg(&w.cs).arg(&mut sp.z.u).arg(&nc).arg(&src);
            unsafe { kb.launch(blocks(b.n * b.n * b.n)) }.map_err(err)?;
            if l == 0 {
                sp.z.rhs(&self.params, self.eps_ko)?;
            } else {
                sp.z.rhs_interior(&self.params, self.eps_ko)?;
            }
        }
        Ok(())
    }

    /// Box (l, i)'s band (unless Cowling) and ghost cells from its parent at parent-step fraction `sp` (its
    /// ghost cells only with `band` false), as `FluidTree`'s `fill` and `fill_ghosts`.
    fn fill(&mut self, l: usize, i: usize, sp: f64, band: bool) -> Result<(), String> {
        let s = self.stream();
        let (lo, hi) = self.boxes.split_at_mut(l);
        let c = &mut hi[0][i];
        let p = &lo[l - 1][c.parent];
        if let (true, Some(cs), Some(ps), Some((f_fill, _))) = (band, c.space.as_mut(), p.space.as_ref(), self.k.band.as_ref()) {
            let older = (cs.older.as_ref().unwrap(), cs.has_older);
            fill_band(f_fill, &mut cs.z, ps.old.as_ref().unwrap(), ps.new.as_ref().unwrap(), older, p.n, cs.stencil.as_ref().unwrap(), sp)?;
        }
        let (w_old, w_new) = (1.0 - sp, sp);
        let (nc, pnc, ghost) = (c.nc as i32, p.nc as i32, c.ghost as i32);
        let off = c.off.map(|v| v as i32);
        let cells = c.cells();
        let nv5 = 5i32;
        let mut kb = s.launch_builder(&self.k.ghosts);
        kb.arg(&mut c.u).arg(&nc).arg(p.u_old.as_ref().unwrap()).arg(p.u_new.as_ref().unwrap()).arg(&pnc);
        kb.arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&w_old).arg(&w_new).arg(&ghost).arg(&nv5).arg(&self.prolong_mode);
        unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
        let pts = c.points();
        if let (Some(mk), Some(cm), Some(pm)) = (self.k.mhd.as_ref(), c.mag.as_mut(), p.mag.as_ref()) {
            let mut kb = s.launch_builder(&mk.ghosts);
            kb.arg(&mut cm.mag).arg(&nc).arg(pm.m_old.as_ref().unwrap()).arg(pm.m_new.as_ref().unwrap()).arg(&pnc);
            kb.arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&w_old).arg(&w_new).arg(&ghost);
            unsafe { kb.launch(blocks(4 * pts)) }.map_err(err)?;
        }
        if self.tab {
            let nv1 = 1i32;
            let mut kb = s.launch_builder(&self.k.ghosts);
            kb.arg(&mut c.dye).arg(&nc).arg(p.y_old.as_ref().unwrap()).arg(p.y_new.as_ref().unwrap()).arg(&pnc);
            kb.arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&w_old).arg(&w_new).arg(&ghost).arg(&nv1).arg(&self.prolong_mode);
            unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
        }
        Ok(())
    }

    /// One TVD RK3 step of box (l, i) covering parent times s0 .. s0 + ds (refined boxes), as `FluidTree`'s
    /// `rk3_box`: band and ghosts filled from the parent after every stage, the face fluxes of every stage added
    /// to the registers that are on, then the cells' metric and the primitives of the new state.
    fn rk3_box(&mut self, l: usize, i: usize, dt: f64, s0: f64, ds: f64) -> Result<(), String> {
        let s = self.stream();
        // the ghosts at the start of the step (the parent may have been corrected since the last fill)
        if l > 0 {
            self.fill(l, i, s0, false)?;
        }
        {
            let b = &mut self.boxes[l][i];
            if let Some(sp) = b.space.as_mut() {
                s.memcpy_dtod(&sp.z.u, &mut sp.z0).map_err(err)?;
            }
            s.memcpy_dtod(&b.u, &mut b.u0).map_err(err)?;
            if let Some(mb) = b.mag.as_mut() {
                s.memcpy_dtod(&mb.mag, &mut mb.m0).map_err(err)?;
            }
            if self.tab {
                s.memcpy_dtod(&b.dye, &mut b.y0).map_err(err)?;
            }
        }
        let tab = self.tab;
        let weights = [dt / 6.0, dt / 6.0, 2.0 / 3.0 * dt];
        // (a, b, c) of u ← a·u0 + b·u_stage + c·dt·rate, and the parent-step fraction of the stage's end
        let stages = [(1.0, 0.0, dt, 1.0), (0.75, 0.25, 0.25 * dt, 0.5), (1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0 * dt, 1.0)];
        for (stage, &(a, bw, c, frac)) in stages.iter().enumerate() {
            self.rates(l, i, dt)?;
            if l == 0 {
                // the rest mass through level 0's outer faces (FluidTree's rk3_box, fluid_budget::boundary_rows)
                let b = &self.boxes[l][i];
                let (nc, ghost, m) = (b.nc as i32, b.ghost as i32, b.nc - 2 * b.ghost);
                let mut kb = s.launch_builder(&self.k.boundary_rows);
                kb.arg(&self.w.faces).arg(&mut self.w.rows).arg(&nc).arg(&ghost);
                unsafe { kb.launch(blocks(6 * m)) }.map_err(err)?;
                let rows = s.clone_dtoh(&self.w.rows.slice(0..6 * m)).map_err(err)?;
                self.budget.outflow += numerical_relativity::hydro::fluid_budget::stage_outflow(&rows, weights[stage], b.h);
            }
            let (k, w) = (&self.k, &self.w);
            let b = &mut self.boxes[l][i];
            let rlen = 15 * b.cells() as i64;
            for (reg, on) in [(&mut b.own, b.own_on), (&mut b.up, b.up_on)] {
                if on {
                    let mut kb = s.launch_builder(&k.acc);
                    kb.arg(reg.as_mut().unwrap()).arg(&w.faces).arg(&weights[stage]).arg(&rlen);
                    unsafe { kb.launch(blocks(rlen as usize)) }.map_err(err)?;
                }
            }
            if tab {
                let ylen = 3 * b.cells() as i64;
                for (reg, on) in [(&mut b.own_ye, b.own_on), (&mut b.up_ye, b.up_on)] {
                    if on {
                        let mut kb = s.launch_builder(&k.acc);
                        kb.arg(reg.as_mut().unwrap()).arg(&w.faces_ye).arg(&weights[stage]).arg(&ylen);
                        unsafe { kb.launch(blocks(ylen as usize)) }.map_err(err)?;
                    }
                }
            }
            if let Some(sp) = b.space.as_mut() {
                let zlen = NF * b.n * b.n * b.n;
                // stage 0 combines u0 with itself (weight 0), as the processor does
                let y = if stage == 0 { &sp.z0 } else { &sp.z1 };
                lin(&s, &k.lin, &mut sp.z.u, &sp.z0, a, y, bw, &sp.z.r, c, zlen)?;
            }
            let flen = 5 * b.cells();
            let y = if stage == 0 { &b.u0 } else { &b.u1 };
            lin(&s, &k.lin, &mut b.u, &b.u0, a, y, bw, &w.k, c, flen)?;
            if let (Some(mb), Some(mw)) = (b.mag.as_mut(), w.mhd.as_ref()) {
                let mlen = 4 * b.n * b.n * b.n;
                let y = if stage == 0 { &mb.m0 } else { &mb.m1 };
                lin(&s, &k.lin, &mut mb.mag, &mb.m0, a, y, bw, &mw.kmag, c, mlen)?;
            }
            if tab {
                let yy = if stage == 0 { &b.y0 } else { &b.y1 };
                let cells = b.cells();
                lin(&s, &k.lin, &mut b.dye, &b.y0, a, yy, bw, &w.kye, c, cells)?;
            }
            if l > 0 {
                self.fill(l, i, s0 + frac * ds, true)?;
            } else if let (Some(mk), Some(mw)) = (self.k.mhd.as_ref(), self.w.mhd.as_ref()) {
                // IllinoisGRMHD's outer boundary for A_i and Φ̃ (fluid_tree::extrapolate_mag): layer by layer, +x, +y,
                // +z, then −x, −y, −z, one launch each (in stream order)
                if mw.outer_extrapolate {
                    let b = &mut self.boxes[l][i];
                    let mb = b.mag.as_mut().unwrap();
                    let (nc, g) = (b.nc as i32, b.ghost as i32);
                    let face = 4 * b.n * b.n;
                    for m in 1..=g {
                        for side in 0..2i32 {
                            for ax in 0..3i32 {
                                let mut kb = s.launch_builder(&mk.extrapolate);
                                kb.arg(&mut mb.mag).arg(&nc).arg(&g).arg(&m).arg(&side).arg(&ax);
                                unsafe { kb.launch(blocks(face)) }.map_err(err)?;
                            }
                        }
                    }
                }
            }
            if stage < 2 {
                let b = &mut self.boxes[l][i];
                s.memcpy_dtod(&b.u, &mut b.u1).map_err(err)?;
                if let Some(mb) = b.mag.as_mut() {
                    s.memcpy_dtod(&mb.mag, &mut mb.m1).map_err(err)?;
                }
                if tab {
                    s.memcpy_dtod(&b.dye, &mut b.y1).map_err(err)?;
                }
                if let Some(sp) = b.space.as_mut() {
                    s.memcpy_dtod(&sp.z.u, &mut sp.z1).map_err(err)?;
                }
            }
        }
        let b = &mut self.boxes[l][i];
        if let Some(sp) = &b.space {
            cell_metric(&s, &self.k, &mut self.w.vert, &sp.z.u, b.n, b.h, &mut b.met)?;
            if let Some(mk) = self.k.mhd.as_ref() {
                vertex_metric(&s, mk, &self.w.vert, b.n, &mut b.mag.as_mut().unwrap().vm)?;
            }
        }
        self.update_primitives(l, i)
    }

    /// `CellFluid::update_primitives` of box (l, i), then the recovery's flags.
    fn update_primitives(&mut self, l: usize, i: usize) -> Result<(), String> {
        let s = self.stream();
        let b = &mut self.boxes[l][i];
        let (nc, h) = (b.nc as i32, b.h);
        let [ox, oy, oz] = b.origin;
        let cells = b.cells();
        let tab = self.tab as i32;
        if let (Some(mk), Some(mw)) = (self.k.mhd.as_ref(), self.w.mhd.as_mut()) {
            fields(&s, mk, b, &mut mw.bt, &mut mw.bc)?;
            let mut kb = s.launch_builder(&mk.update);
            kb.arg(&mut b.u).arg(&mut b.q).arg(&b.met).arg(&mw.bc).arg(&nc).arg(&h).arg(&ox).arg(&oy).arg(&oz).arg(&self.w.fp).arg(&mut self.w.flag);
            kb.arg(&mut b.dye).arg(&mut b.ye).arg(&mut b.lt).arg(&tab).arg(&mw.lim).arg(&b.cov);
            unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
            fold_failure(&s, &self.k.fold, &mut self.w.flag)?;
            // (the magnetised recovery is not counted in the rest-mass budget yet, on the processor neither)
            return self.check_flag(l, i);
        }
        let mut kb = s.launch_builder(&self.k.update);
        kb.arg(&mut b.u).arg(&mut b.q).arg(&b.met).arg(&nc).arg(&h).arg(&ox).arg(&oy).arg(&oz).arg(&self.w.fp).arg(&mut self.w.flag).arg(&b.cov);
        kb.arg(&mut self.w.code).arg(&mut self.w.dm);
        kb.arg(&mut b.dye).arg(&mut b.ye).arg(&mut b.lt).arg(&tab);
        unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
        fold_failure(&s, &self.k.fold, &mut self.w.flag)?;
        // the budget of this recovery: rows, planes, then the box on the processor (fluid_budget::reduce_box)
        let bnc = b.nc;
        let mut kb = s.launch_builder(&self.k.budget_rows);
        kb.arg(&self.w.code).arg(&self.w.dm).arg(&b.comp).arg(&mut self.w.rows).arg(&nc);
        unsafe { kb.launch(blocks(PATHS * bnc * bnc)) }.map_err(err)?;
        let mut kb = s.launch_builder(&self.k.budget_planes);
        kb.arg(&self.w.rows).arg(&mut self.w.planes).arg(&nc);
        unsafe { kb.launch(blocks(PATHS * bnc)) }.map_err(err)?;
        let planes = s.clone_dtoh(&self.w.planes.slice(0..2 * PATHS * bnc)).map_err(err)?;
        for k in 0..PATHS {
            let (mut bm, mut bc) = (0.0, 0u64);
            for i in 0..bnc {
                bm += planes[2 * (k * bnc + i)];
                bc += planes[2 * (k * bnc + i) + 1] as u64;
            }
            b.acc.cells[k] += bc;
            b.acc.mass[k] += bm * (b.h * b.h * b.h);
        }
        self.check_flag(l, i)
    }

    /// The leakage of box (l, i) at the start of its step of `dt`, as `FluidTree`'s `leak_box`: the ghost cells'
    /// optical depths from the parent (`fc_ghosts` with six values, the parent's depths as they are), the cells'
    /// metric from the spacetime (unless Cowling), the sweeps
    /// (`lk_kappa`, `lk_sweep` into the second buffer, then the buffers swapped), the sources (`lk_source`).
    fn leak_box(&mut self, l: usize, i: usize, dt: f64) -> Result<(), String> {
        let Some((sweeps, lp)) = &self.leak else { return Ok(()) };
        let s = self.stream();
        if l > 0 {
            let (lo, hi) = self.boxes.split_at_mut(l);
            let c = &mut hi[0][i];
            let p = &lo[l - 1][c.parent];
            let (nc, pnc, ghost) = (c.nc as i32, p.nc as i32, c.ghost as i32);
            let off = c.off.map(|v| v as i32);
            let (w_old, w_new, nv6) = (1.0f64, 0.0f64, 6i32);
            let cells = c.cells();
            let mut kb = s.launch_builder(&self.k.ghosts);
            kb.arg(&mut c.tau).arg(&nc).arg(&p.tau).arg(&p.tau).arg(&pnc);
            kb.arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&w_old).arg(&w_new).arg(&ghost).arg(&nv6).arg(&self.prolong_mode);
            unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
        }
        let b = &mut self.boxes[l][i];
        if let Some(sp) = &b.space {
            cell_metric(&s, &self.k, &mut self.w.vert, &sp.z.u, b.n, b.h, &mut b.met)?;
        }
        let (nc, h, ghost, cells) = (b.nc as i32, b.h, b.ghost as i32, b.cells());
        for _ in 0..*sweeps {
            let mut kb = s.launch_builder(&self.k.lk_kappa);
            kb.arg(&b.q).arg(&b.ye).arg(&b.lt).arg(&b.tau).arg(&mut self.w.kap).arg(&nc).arg(lp);
            unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
            let mut kb = s.launch_builder(&self.k.lk_sweep);
            kb.arg(&b.tau).arg(&self.w.kap).arg(&b.met).arg(&mut b.tau2).arg(&nc).arg(&h).arg(&ghost);
            unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
            std::mem::swap(&mut b.tau, &mut b.tau2);
        }
        // with a field the cells' field on the metric just taken (`FluidTree`'s leak_box: `refresh_fields`), for the
        // fluid's part of τ in the cooling's limit (review 4.5)
        let mag = match (&self.k.mhd, &mut self.w.mhd) {
            (Some(mk), Some(mw)) => {
                fields(&s, mk, b, &mut mw.bt, &mut mw.bc)?;
                1i32
            }
            _ => 0i32,
        };
        let bc = self.w.mhd.as_ref().map_or(&self.w.kap, |mw| &mw.bc);
        let [ox, oy, oz] = b.origin;
        let mut kb = s.launch_builder(&self.k.lk_source);
        kb.arg(&mut b.u).arg(&mut b.dye).arg(&b.q).arg(&b.ye).arg(&b.lt).arg(&b.tau).arg(&b.met).arg(&nc).arg(&h);
        kb.arg(&ox).arg(&oy).arg(&oz).arg(&self.w.fp).arg(lp).arg(&dt).arg(&ghost).arg(bc).arg(&mag);
        unsafe { kb.launch(blocks(cells)) }.map(|_| ()).map_err(err)
    }

    /// The ghost cells of box (l, i)'s radiation in `which` (its own state, or the shared substep state) at the
    /// fraction `frac` of its step, as `FluidTree`'s `fill` of `m1_box`: on level 0 the outer boundary
    /// (`m1_outflow`); on a refined box from the parent's radiation before and after its step, linear in time at
    /// s0 + frac·ds (`fc_ghosts` with 15 values), then the limits (`m1_limit_ghosts`).
    fn fill_rad(&mut self, l: usize, i: usize, star: bool, frac: f64, s0: f64, ds: f64) -> Result<(), String> {
        let s = self.stream();
        let (lo, hi) = self.boxes.split_at_mut(l);
        let c = &mut hi[0][i];
        let (nc, ghost, cells, parent) = (c.nc as i32, c.ghost as i32, c.cells(), c.parent);
        let off = c.off.map(|v| v as i32);
        let buf = if star { &mut self.w.star } else { &mut c.rad };
        if l == 0 {
            let mut kb = s.launch_builder(&self.k.m1_outflow);
            kb.arg(buf).arg(&nc).arg(&ghost);
            return unsafe { kb.launch(blocks(cells)) }.map(|_| ()).map_err(err);
        }
        let p = &lo[l - 1][parent];
        let sp = s0 + frac * ds;
        let (w_old, w_new) = (1.0 - sp, sp);
        let pnc = p.nc as i32;
        let nv = 15i32;
        let mut kb = s.launch_builder(&self.k.ghosts);
        kb.arg(&mut *buf).arg(&nc).arg(p.rad_old.as_ref().unwrap()).arg(p.rad_new.as_ref().unwrap()).arg(&pnc);
        kb.arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&w_old).arg(&w_new).arg(&ghost).arg(&nv).arg(&self.prolong_mode);
        unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
        let mut kb = s.launch_builder(&self.k.m1_limit_ghosts);
        kb.arg(buf).arg(&c.met).arg(&nc).arg(&ghost);
        unsafe { kb.launch(blocks(cells)) }.map(|_| ()).map_err(err)
    }

    /// The radiation's step of box (l, i) over `dt` and the exchange with its fluid, as `FluidTree`'s `m1_box` and
    /// `m1::step`: the cells' metric (unless Cowling); ghosts at 0, the closures, the coefficients, the faces, the
    /// first substep into the shared state, its ghosts at ½, its closures and faces, the second substep (the
    /// exchange applied to the fluid), the new state's ghosts at 1 and χ; the fluxes into the registers that are on
    /// and, on level 0, the boundary's budget.
    fn m1_box(&mut self, l: usize, i: usize, dt: f64, s0: f64, ds: f64) -> Result<(), String> {
        let Some(m1) = self.m1.take() else { return Ok(()) };
        let r = self.m1_box_with(l, i, dt, s0, ds, &m1.0, m1.1);
        self.m1 = Some(m1);
        r
    }

    #[allow(clippy::too_many_arguments)]
    fn m1_box_with(&mut self, l: usize, i: usize, dt: f64, s0: f64, ds: f64, prm: &CudaSlice<f64>, edd: i32) -> Result<(), String> {
        let s = self.stream();
        let mag = {
            let b = &mut self.boxes[l][i];
            if let Some(sp) = &b.space {
                cell_metric(&s, &self.k, &mut self.w.vert, &sp.z.u, b.n, b.h, &mut b.met)?;
            }
            // with a field the cells' field on that metric (`FluidTree`'s m1_box: `refresh_fields`), for the fluid's
            // part of τ in the exchange's limit (review 4.5); mw.bc is not touched again before m1_update
            match (&self.k.mhd, &mut self.w.mhd) {
                (Some(mk), Some(mw)) => {
                    fields(&s, mk, b, &mut mw.bt, &mut mw.bc)?;
                    1i32
                }
                _ => 0i32,
            }
        };
        self.fill_rad(l, i, false, 0.0, s0, ds)?;
        let (k, w) = (&self.k, &mut self.w);
        let b = &mut self.boxes[l][i];
        let (nc, ghost, h, cells) = (b.nc as i32, b.ghost as i32, b.h, b.cells());
        let [ox, oy, oz] = b.origin;
        let (one, zero) = (1i32, 0i32);
        let mut kb = s.launch_builder(&k.m1_closures);
        kb.arg(&b.rad).arg(&b.q).arg(&b.met).arg(&mut w.mo).arg(&mut b.chi).arg(&nc).arg(&edd).arg(&one).arg(&zero);
        unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
        let mut kb = s.launch_builder(&k.m1_coef);
        kb.arg(&b.rad).arg(&w.mo).arg(&b.q).arg(&b.ye).arg(&b.lt).arg(&b.met).arg(&mut w.co).arg(&nc).arg(&h).arg(&ox).arg(&oy).arg(&oz).arg(&w.fp).arg(prm).arg(&dt);
        unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
        let mut kb = s.launch_builder(&k.m1_faces);
        kb.arg(&b.rad).arg(&w.mo).arg(&w.co).arg(&b.q).arg(&b.met).arg(&mut w.rf).arg(&nc).arg(&ghost).arg(&h);
        unsafe { kb.launch(blocks(3 * cells)) }.map_err(err)?;
        let half = 0.5 * dt;
        let mut kb = s.launch_builder(&k.m1_update);
        kb.arg(&b.rad).arg(&b.rad).arg(&w.mo).arg(&w.rf).arg(&w.co).arg(&b.q).arg(&b.met).arg(&mut w.star).arg(&nc).arg(&ghost).arg(&h).arg(&half).arg(prm).arg(&zero);
        kb.arg(&mut b.u).arg(&mut b.dye).arg(&mut self.m1_fallbacks);
        kb.arg(w.mhd.as_ref().map_or(&w.kap, |mw| &mw.bc)).arg(&mag);
        unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
        self.fill_rad(l, i, true, 0.5, s0, ds)?;
        let (k, w) = (&self.k, &mut self.w);
        let b = &mut self.boxes[l][i];
        let mut kb = s.launch_builder(&k.m1_closures);
        kb.arg(&w.star).arg(&b.q).arg(&b.met).arg(&mut w.mo).arg(&mut b.chi).arg(&nc).arg(&edd).arg(&one).arg(&zero);
        unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
        let mut kb = s.launch_builder(&k.m1_faces);
        kb.arg(&w.star).arg(&w.mo).arg(&w.co).arg(&b.q).arg(&b.met).arg(&mut w.rf).arg(&nc).arg(&ghost).arg(&h);
        unsafe { kb.launch(blocks(3 * cells)) }.map_err(err)?;
        // the second substep into the shared second state, then into the box's radiation
        let mut kb = s.launch_builder(&k.m1_update);
        kb.arg(&b.rad).arg(&w.star).arg(&w.mo).arg(&w.rf).arg(&w.co).arg(&b.q).arg(&b.met);
        kb.arg(&mut w.rad2).arg(&nc).arg(&ghost).arg(&h).arg(&dt).arg(prm).arg(&one);
        kb.arg(&mut b.u).arg(&mut b.dye).arg(&mut self.m1_fallbacks);
        kb.arg(w.mhd.as_ref().map_or(&w.kap, |mw| &mw.bc)).arg(&mag);
        unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
        s.memcpy_dtod(&w.rad2.slice(0..15 * cells), &mut b.rad).map_err(err)?;
        self.fill_rad(l, i, false, 1.0, s0, ds)?;
        let (k, w) = (&self.k, &mut self.w);
        let b = &mut self.boxes[l][i];
        let mut kb = s.launch_builder(&k.m1_closures);
        kb.arg(&b.rad).arg(&b.q).arg(&b.met).arg(&mut w.mo).arg(&mut b.chi).arg(&nc).arg(&edd).arg(&zero).arg(&one);
        unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
        let rlen = 45 * cells as i64;
        for (reg, on) in [(&mut b.own_rad, b.own_on), (&mut b.up_rad, b.up_on)] {
            if on {
                let mut kb = s.launch_builder(&k.acc);
                kb.arg(reg.as_mut().unwrap()).arg(&w.rf).arg(&dt).arg(&rlen);
                unsafe { kb.launch(blocks(rlen as usize)) }.map_err(err)?;
            }
        }
        if l == 0 {
            let mut kb = s.launch_builder(&k.m1_left);
            kb.arg(&w.rf).arg(&nc).arg(&ghost).arg(&h).arg(&dt).arg(&mut self.m1_left);
            unsafe { kb.launch(blocks(1)) }.map_err(err)?;
        }
        Ok(())
    }

    /// Advance box (l, i) and its subtree by `dt`, as `FluidTree`'s `advance`: its step, its children's two
    /// steps each, then per child (in index order) the time history, the restriction of spacetime and fluid,
    /// and the refluxing; then the box's primitives.
    fn advance(&mut self, l: usize, i: usize, dt: f64, s0: f64, ds: f64) -> numerical_relativity::Result<()> {
        let s = self.stream();
        if self.leak.is_some() {
            self.leak_box(l, i, dt).map_err(|e| numerical_relativity::Error::numerics_in(l, i, format!("box ({l}, {i}), leakage: {e}")))?;
        }
        let kids = self.children(l, i);
        let has_kids = !kids.is_empty();
        if self.m1.is_some() {
            {
                let b = &mut self.boxes[l][i];
                let cells = b.cells();
                if has_kids {
                    s.memcpy_dtod(&b.rad, ensure(&s, &mut b.rad_old, 15 * cells)?).map_err(err)?;
                }
                // the radiation's own register is on while the fluid's is (the fluid's is switched on below)
                b.own_on = self.reflux && has_kids;
                if b.own_on {
                    let own = ensure(&s, &mut b.own_rad, 45 * cells)?;
                    s.memset_zeros(own).map_err(err)?;
                }
            }
            self.m1_box(l, i, dt, s0, ds).map_err(|e| numerical_relativity::Error::numerics_in(l, i, format!("box ({l}, {i}), M1: {e}")))?;
        }
        {
            let b = &mut self.boxes[l][i];
            let cells = b.cells();
            b.own_on = self.reflux && has_kids;
            if b.own_on {
                let own = ensure(&s, &mut b.own, 15 * cells)?;
                s.memset_zeros(own).map_err(err)?;
                if self.tab {
                    let own = ensure(&s, &mut b.own_ye, 3 * cells)?;
                    s.memset_zeros(own).map_err(err)?;
                }
            }
            if has_kids {
                if let Some(sp) = b.space.as_mut() {
                    let len = sp.z.u.len();
                    s.memcpy_dtod(&sp.z.u, ensure(&s, &mut sp.old, len)?).map_err(err)?;
                }
                s.memcpy_dtod(&b.u, ensure(&s, &mut b.u_old, 5 * cells)?).map_err(err)?;
                if let Some(mb) = b.mag.as_mut() {
                    let len = mb.mag.len();
                    s.memcpy_dtod(&mb.mag, ensure(&s, &mut mb.m_old, len)?).map_err(err)?;
                }
                if self.tab {
                    s.memcpy_dtod(&b.dye, ensure(&s, &mut b.y_old, cells)?).map_err(err)?;
                }
            }
        }
        self.rk3_box(l, i, dt, s0, ds).map_err(|e| numerical_relativity::Error::in_box(l, i, e))?;
        if l + 1 == self.boxes.len() {
            self.keep_in_ring(l, i, dt)?;
        }
        if !has_kids {
            return Ok(());
        }
        {
            let b = &mut self.boxes[l][i];
            if let Some(sp) = b.space.as_mut() {
                let len = sp.z.u.len();
                s.memcpy_dtod(&sp.z.u, ensure(&s, &mut sp.new, len)?).map_err(err)?;
            }
            let cells = b.cells();
            s.memcpy_dtod(&b.u, ensure(&s, &mut b.u_new, 5 * cells)?).map_err(err)?;
            if let Some(mb) = b.mag.as_mut() {
                let len = mb.mag.len();
                s.memcpy_dtod(&mb.mag, ensure(&s, &mut mb.m_new, len)?).map_err(err)?;
            }
            if self.tab {
                s.memcpy_dtod(&b.dye, ensure(&s, &mut b.y_new, cells)?).map_err(err)?;
            }
            if self.m1.is_some() {
                s.memcpy_dtod(&b.rad, ensure(&s, &mut b.rad_new, 15 * cells)?).map_err(err)?;
            }
        }
        for c in kids {
            {
                let ch = &mut self.boxes[l + 1][c];
                ch.up_on = self.reflux;
                if ch.up_on {
                    let cells = ch.cells();
                    let up = ensure(&s, &mut ch.up, 15 * cells)?;
                    s.memset_zeros(up).map_err(err)?;
                    if self.tab {
                        let up = ensure(&s, &mut ch.up_ye, 3 * cells)?;
                        s.memset_zeros(up).map_err(err)?;
                    }
                    if self.m1.is_some() {
                        let up = ensure(&s, &mut ch.up_rad, 45 * cells)?;
                        s.memset_zeros(up).map_err(err)?;
                    }
                }
            }
            for half in 0..2 {
                self.advance(l + 1, c, 0.5 * dt, 0.5 * half as f64, 0.5)?;
            }
            let (lo, hi) = self.boxes.split_at_mut(l + 1);
            let (p, ch) = (&mut lo[l][i], &mut hi[0][c]);
            if let (Some(ps), Some(cs), Some((_, f_restrict))) = (p.space.as_mut(), ch.space.as_mut(), self.k.band.as_ref()) {
                s.memcpy_dtod(ps.old.as_ref().unwrap(), cs.older.as_mut().unwrap()).map_err(err)?;
                cs.has_older = true;
                restrict_into(f_restrict, &mut ps.z, p.origin, &cs.z, ch.origin)?;
            }
            let (pnc, cnc, m, ghost) = (p.nc as i32, ch.nc as i32, ch.m as i32, ch.ghost as i32);
            let off = ch.off.map(|v| v as i32);
            let (nv5, nv1) = (5i32, 1i32);
            let mut kb = s.launch_builder(&self.k.restrict);
            kb.arg(&mut p.u).arg(&ch.u).arg(&pnc).arg(&cnc).arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&m).arg(&ghost).arg(&nv5);
            unsafe { kb.launch(blocks(ch.m.pow(3))) }.map_err(err)?;
            if let (Some(mk), Some(pm), Some(cm)) = (self.k.mhd.as_ref(), p.mag.as_mut(), ch.mag.as_ref()) {
                let mut kb = s.launch_builder(&mk.restrict);
                kb.arg(&mut pm.mag).arg(&cm.mag).arg(&pnc).arg(&cnc).arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&m).arg(&ghost);
                unsafe { kb.launch(blocks((ch.m + 1).pow(3))) }.map_err(err)?;
            }
            if self.tab {
                let mut kb = s.launch_builder(&self.k.restrict);
                kb.arg(&mut p.dye).arg(&ch.dye).arg(&pnc).arg(&cnc).arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&m).arg(&ghost).arg(&nv1);
                unsafe { kb.launch(blocks(ch.m.pow(3))) }.map_err(err)?;
            }
            if self.leak.is_some() {
                let nv6 = 6i32;
                let mut kb = s.launch_builder(&self.k.restrict);
                kb.arg(&mut p.tau).arg(&ch.tau).arg(&pnc).arg(&cnc).arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&m).arg(&ghost).arg(&nv6);
                unsafe { kb.launch(blocks(ch.m.pow(3))) }.map_err(err)?;
            }
            if self.m1.is_some() {
                for (pb, cb, nv) in [(&mut p.rad, &ch.rad, 15i32), (&mut p.chi, &ch.chi, 3i32)] {
                    let mut kb = s.launch_builder(&self.k.restrict);
                    kb.arg(pb).arg(cb).arg(&pnc).arg(&cnc).arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&m).arg(&ghost).arg(&nv);
                    unsafe { kb.launch(blocks(ch.m.pow(3))) }.map_err(err)?;
                }
            }
            if self.reflux {
                let hp = p.h;
                let mut kb = s.launch_builder(&self.k.reflux);
                kb.arg(&mut p.u).arg(p.own.as_ref().unwrap()).arg(ch.up.as_ref().unwrap()).arg(&pnc).arg(&cnc);
                kb.arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&m).arg(&hp).arg(&ghost).arg(&nv5);
                unsafe { kb.launch(blocks(6 * ch.m * ch.m)) }.map_err(err)?;
                if self.tab {
                    let mut kb = s.launch_builder(&self.k.reflux);
                    kb.arg(&mut p.dye).arg(p.own_ye.as_ref().unwrap()).arg(ch.up_ye.as_ref().unwrap()).arg(&pnc).arg(&cnc);
                    kb.arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&m).arg(&hp).arg(&ghost).arg(&nv1);
                    unsafe { kb.launch(blocks(6 * ch.m * ch.m)) }.map_err(err)?;
                }
                if self.m1.is_some() {
                    let nv15 = 15i32;
                    let mut kb = s.launch_builder(&self.k.reflux);
                    kb.arg(&mut p.rad).arg(p.own_rad.as_ref().unwrap()).arg(ch.up_rad.as_ref().unwrap()).arg(&pnc).arg(&cnc);
                    kb.arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&m).arg(&hp).arg(&ghost).arg(&nv15);
                    unsafe { kb.launch(blocks(6 * ch.m * ch.m)) }.map_err(err)?;
                }
            }
            ch.up_on = false;
        }
        self.boxes[l][i].own_on = false;
        self.update_primitives(l, i).map_err(|e| numerical_relativity::Error::in_box(l, i, e))
    }
}

impl RefinedFluidStepper for GpuFluidTree {
    fn step(&mut self, dt: f64) -> numerical_relativity::Result<()> {
        GpuFluidTree::step(self, dt)
    }
    fn download_into(&mut self, ft: &mut FluidTree) -> numerical_relativity::Result<()> {
        GpuFluidTree::download_into(self, ft).map_err(Into::into)
    }
    fn download_density(&mut self, ft: &mut FluidTree) -> numerical_relativity::Result<()> {
        GpuFluidTree::download_density(self, ft).map_err(Into::into)
    }
    fn upload_from(&mut self, ft: &FluidTree) -> numerical_relativity::Result<()> {
        GpuFluidTree::upload_from(self, ft).map_err(Into::into)
    }
    fn excised(&self) -> bool {
        self.excised
    }
    fn covered_resets(&self) -> u64 {
        self.resets_covered
    }
    fn strong_field_resets(&self) -> u64 {
        self.resets_strong
    }
    fn budget(&self) -> FluidBudget {
        self.budget.clone()
    }
    fn take_note(&mut self) -> Option<String> {
        self.note.take()
    }
    fn set_excision(&mut self, lapse: f64, radius: f64, centre: [f64; 3]) {
        GpuFluidTree::set_excision(self, lapse, radius, centre)
    }
    fn set_failure_ring(&mut self, depth: usize) {
        GpuFluidTree::set_failure_ring(self, depth)
    }
    fn failure_ring(&mut self) -> numerical_relativity::Result<Vec<numerical_relativity::hydro::failure::BoxState>> {
        GpuFluidTree::failure_ring(self).map_err(Into::into)
    }
}

/// The GPU stepper of the run-file runner for stars on refined levels (`[device] kind = "gpu"` with
/// `kind = "tov"` and levels > 1, or `kind = "stars"`; [`crate::GpuBackend`]).
pub(crate) fn fluid_tree_stepper(ft: &FluidTree) -> Result<Box<dyn RefinedFluidStepper>, String> {
    Ok(Box::new(GpuFluidTree::new(ft)?))
}

#[cfg(test)]
mod tests;
