//! Stars on refined grids on the GPU (roadmap 5f, release 0.9): [`GpuFluidTree`] evolves a
//! `numerical_relativity::fluid_tree::FluidTree` (the cell-centred fluid on every box of a refinement tree, coupled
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
//!
//! **Out of core** ([`crate::tiers`], roadmap 0.10): with `[evolution] out_of_core = "auto"` a tree larger than the
//! card keeps its coarse boxes in pinned host memory; each part of a step brings onto the card what it uses (the box's
//! own step: its spacetime, fluid and time history, its parent's states before and after its step for the band and
//! ghost cells; per child the restriction and refluxing into it) and gives it back after. The Runge–Kutta work arrays,
//! the states before and after a step, the registers and the evolving spacetime's cell metric are lent from a pool
//! shared by all boxes for as long as they are used. Same kernels, same order: the same results bit for bit.

use crate::device::{self, CudaFunction, CudaSlice, PushKernelArg};
use crate::fluid::{kernel_source, SourceFields, SOURCE_FIELDS};
use crate::refine::REFINE_SRC;
use crate::refine_tree::{band_stencil, fill_band, restrict_into, tier_report};
use crate::tiers::{self, Access, Kind, Slot, TierStats, Tiers};
use crate::{blocks, to_field_major, to_point_major, Gpu, GpuZ4c, Storage};
use numerical_relativity::fluid_tree::{cell_offset, FluidTree};
use numerical_relativity::residency::{self, BoxBytes, GpuMemory};
use numerical_relativity::runner::RefinedFluidStepper;
use Access::{Read, ReadWrite, Write};
use numerical_relativity::z4c::{Z4cParams, Z4C_FIELDS};
use std::sync::Arc;

/// The kernel source of the cells (compiled after `fluid.cu`).
pub const FLUID_CELLS_SRC: &str = include_str!("fluid_cells.cu");
/// Metric values per cell (fluid.cu's MSZ) and vertex quantities per point (fluid_cells.cu's VSZ).
const MSZ: usize = 53;
const VSZ: usize = 46;
/// Fields of a box's spacetime on the GPU: Z4c and the fluid's stress-energy.
const NF: usize = Z4C_FIELDS + SOURCE_FIELDS;

fn err(e: device::DriverError) -> String {
    format!("{e:?}")
}

/// The slots of a box (`FBox::field`): its spacetime, the parent's earlier spacetime, its spacetime before and after
/// its step; its fluid's conserved and primitive variables, the cells' metric, the fluid before and after its step,
/// the flux registers of its own step and over its parent's step.
const ZU: usize = 0;
const ZOLDER: usize = 1;
const ZOLD: usize = 2;
const ZNEW: usize = 3;
const FU: usize = 4;
const FQ: usize = 5;
const MET: usize = 6;
const UOLD: usize = 7;
const UNEW: usize = 8;
const OWN: usize = 9;
const UP: usize = 10;
const SLOTS: usize = 11;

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
    /// Where the slots' buffers are (in-core: on the card), and out of core whether the box stays on the card.
    slots: Vec<Slot>,
    resident: bool,
}

impl FBox {
    /// Slot k's field and state (a slot of the spacetime only when there is one).
    fn field(&mut self, k: usize) -> (&mut CudaSlice<f64>, &mut Slot) {
        let f = match k {
            ZU => &mut self.space.as_mut().expect("a spacetime").z.u,
            ZOLDER => self.space.as_mut().and_then(|sp| sp.older.as_mut()).expect("a refined box's time history"),
            ZOLD => self.space.as_mut().and_then(|sp| sp.old.as_mut()).expect("out of core: a placeholder"),
            ZNEW => self.space.as_mut().and_then(|sp| sp.new.as_mut()).expect("out of core: a placeholder"),
            FU => &mut self.u,
            FQ => &mut self.q,
            MET => &mut self.met,
            UOLD => self.u_old.as_mut().expect("out of core: a placeholder"),
            UNEW => self.u_new.as_mut().expect("out of core: a placeholder"),
            OWN => self.own.as_mut().expect("out of core: a placeholder"),
            _ => self.up.as_mut().expect("out of core: a placeholder"),
        };
        (f, &mut self.slots[k])
    }

    /// Slot k's values from the card or the host tier (field-major for the spacetime, cell-major for the fluid).
    fn read(&self, gpu: &Gpu, k: usize) -> Result<Vec<f64>, String> {
        let f = match k {
            ZU => &self.space.as_ref().unwrap().z.u,
            ZOLDER => self.space.as_ref().unwrap().older.as_ref().unwrap(),
            FU => &self.u,
            FQ => &self.q,
            _ => unreachable!("only the persistent slots are read back"),
        };
        self.slots[k].read(gpu, f)
    }

    fn cells(&self) -> usize {
        self.nc * self.nc * self.nc
    }
    fn points(&self) -> usize {
        self.n * self.n * self.n
    }
}

/// The compiled kernels.
struct Kernels {
    lin: CudaFunction,
    vertex: CudaFunction,
    metric: CudaFunction,
    to_prim: CudaFunction,
    update: CudaFunction,
    faces: CudaFunction,
    rhs: CudaFunction,
    acc: CudaFunction,
    stress_cells: CudaFunction,
    stress_points: CudaFunction,
    ghosts: CudaFunction,
    restrict: CudaFunction,
    reflux: CudaFunction,
    density: CudaFunction,
    /// `rf_fill_band` and `rf_restrict` (not in a Cowling run).
    band: Option<(CudaFunction, CudaFunction)>,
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
    /// [first failing cell + 1, excision acted]
    flag: CudaSlice<i32>,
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
    atm: [f64; 6],
    excision: (f64, f64, [f64; 3]),
    excised: bool,
    /// The scheme at the faces (`Reconstruction::code`, `Riemann::code`, positivity 0/1), shared by every box.
    scheme: (i32, i32, i32),
    /// Whole-state transfers so far: (downloads, uploads), for tests.
    transfers: std::cell::Cell<(usize, usize)>,
    /// The tiers when the tree is out of core.
    tiers: Option<Tiers>,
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
    /// The state of `ft` (every box's spacetime, time history and fluid, its flags and parameters) on the GPU, in-core.
    pub fn new(ft: &FluidTree) -> Result<Self, String> {
        Self::with_memory(ft, GpuMemory::default())
    }

    /// The bytes of `ft`'s boxes on the card (`residency::fluid_box`) and of the shared work arrays.
    fn bytes(ft: &FluidTree) -> (Vec<Vec<BoxBytes>>, u64) {
        let lv = &ft.tree.levels;
        let boxes = (0..lv.len())
            .map(|l| {
                (0..lv[l].len())
                    .map(|i| {
                        let parent = (l > 0).then(|| lv[l - 1][lv[l][i].parent].grid.n());
                        let kids = lv.get(l + 1).is_some_and(|next| next.iter().any(|c| c.parent == i));
                        residency::fluid_box(lv[l][i].grid.n(), parent, ft.cowling, ft.reflux, kids)
                    })
                    .collect()
            })
            .collect();
        let n = lv.iter().flatten().map(|nd| nd.grid.n()).max().unwrap_or(2);
        (boxes, residency::fluid_shared(n * n * n, (n - 1).pow(3)))
    }

    /// The state of `ft` on the GPU, out of core when `mem` asks for it and the tree does not fit the budget.
    pub fn with_memory(ft: &FluidTree, mem: GpuMemory) -> Result<Self, String> {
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
        let names = [
            "fluid_lin",
            "fc_vertex",
            "fc_metric",
            "fc_to_prim",
            "fc_update_prim",
            "fc_faces",
            "fc_rhs",
            "fc_acc",
            "fc_stress_cells",
            "fc_stress_points",
            "fc_ghosts",
            "fc_restrict",
            "fc_reflux",
            "fc_density",
            "eos_set",
        ];
        let f = gpu.load(&format!("{}\n{FLUID_CELLS_SRC}", kernel_source()), &names)?;
        // the equation of state's table (roadmap 5e): fluid_cells.cu calls fluid.cu's helpers, which call eos.cu's
        // functions; without the table this module would evaluate the Γ-law
        if ft.fluids.iter().flatten().any(|c| c.eos != f0.eos) {
            return Err("the boxes' fluids have different equations of state".into());
        }
        crate::eos::set_eos(&gpu, &f[14], &f0.eos)?;
        let band = if ft.cowling {
            None
        } else {
            let r = gpu.load(REFINE_SRC, &["rf_fill_band", "rf_restrict"])?;
            Some((r[0].clone(), r[1].clone()))
        };
        let k = Kernels {
            lin: f[0].clone(),
            vertex: f[1].clone(),
            metric: f[2].clone(),
            to_prim: f[3].clone(),
            update: f[4].clone(),
            faces: f[5].clone(),
            rhs: f[6].clone(),
            acc: f[7].clone(),
            stress_cells: f[8].clone(),
            stress_points: f[9].clone(),
            ghosts: f[10].clone(),
            restrict: f[11].clone(),
            reflux: f[12].clone(),
            density: f[13].clone(),
            band,
        };
        let s = gpu.stream.clone();
        let w = Work {
            k: s.alloc_zeros::<f64>(1).map_err(err)?,
            faces: s.alloc_zeros::<f64>(1).map_err(err)?,
            vert: s.alloc_zeros::<f64>(1).map_err(err)?,
            cs: s.alloc_zeros::<f64>(1).map_err(err)?,
            dens: s.alloc_zeros::<f64>(1).map_err(err)?,
            fp: s.alloc_zeros::<f64>(13).map_err(err)?,
            flag: s.alloc_zeros::<i32>(2).map_err(err)?,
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
            scheme: (f0.scheme.reconstruction.code(), f0.scheme.riemann.code(), f0.scheme.positivity as i32),
            transfers: std::cell::Cell::new((0, 0)),
            tiers: None,
        };
        let (bytes, shared) = Self::bytes(ft);
        me.tiers = tiers::decide(&me.gpu, &mem, &bytes, shared)?;
        let root = me.alloc_box(ft, 0, 0, root_space)?;
        me.boxes.push(vec![root]);
        me.adopt(0, 0)?;
        me.upload_from(ft)?;
        Ok(me)
    }

    /// What the tiers did so far (None in-core).
    pub fn tier_stats(&self) -> Option<TierStats> {
        self.tiers.as_ref().map(|t| t.stats)
    }

    /// The out-of-core plan (None in-core).
    pub fn plan(&self) -> Option<&residency::Plan> {
        self.tiers.as_ref().map(|t| &t.plan)
    }

    /// Out of core: a box just made hands its buffers to the pool's accounting; its work arrays go back to the pool
    /// (lent again for its steps), the window's fields get placeholders, and slots made as placeholders are marked off
    /// the card (the plan then decides which persistent ones come onto it, `apply_plan`).
    fn adopt(&mut self, l: usize, i: usize) -> Result<(), String> {
        let Some(t) = self.tiers.as_mut() else { return Ok(()) };
        let b = &mut self.boxes[l][i];
        if let Some(sp) = b.space.as_mut() {
            for f in [&mut sp.z.r, &mut sp.z0, &mut sp.z1] {
                t.adopt(f.len());
                t.take_back(f)?;
            }
            sp.old = Some(t.placeholder()?);
            sp.new = Some(t.placeholder()?);
        }
        for f in [&mut b.u0, &mut b.u1] {
            t.adopt(f.len());
            t.take_back(f)?;
        }
        for f in [&mut b.u_old, &mut b.u_new, &mut b.own, &mut b.up] {
            *f = Some(t.placeholder()?);
        }
        for k in 0..SLOTS {
            if b.slots[k].len == 0 {
                continue;
            }
            let window = matches!(k, ZOLD | ZNEW | UOLD | UNEW | OWN | UP);
            let (f, s) = b.field(k);
            if !window {
                t.adopt(f.len());
            }
            if f.len() != s.len {
                s.on_device = false;
                s.forget();
            } else {
                // persistent buffers go back to the pool too: the plan brings them back for a box on the card, and
                // the upload that follows writes them (so the boxes made in a row never hold the card at once)
                t.discard(f, s, false)?;
            }
        }
        t.trim(8 * b.slots[ZU].len.max(b.slots[FU].len) as u64);
        Ok(())
    }

    /// Out of core: bring the slots of box (l, i) onto the card for the accesses listed.
    fn bring(&mut self, l: usize, i: usize, list: &[(usize, Access)]) -> Result<(), String> {
        let Some(t) = self.tiers.as_mut() else { return Ok(()) };
        let b = &mut self.boxes[l][i];
        for &(k, a) in list {
            if b.slots[k].len > 0 {
                let (f, s) = b.field(k);
                t.bring(f, s, a)?;
            }
        }
        Ok(())
    }

    /// Out of core: after an operation, a box off the card gives its slots back (changed values to the host).
    fn release(&mut self, l: usize, i: usize) -> Result<(), String> {
        let Some(t) = self.tiers.as_mut() else { return Ok(()) };
        let b = &mut self.boxes[l][i];
        let resident = b.resident;
        for k in 0..SLOTS {
            if b.slots[k].len > 0 && b.slots[k].on_device {
                let (f, s) = b.field(k);
                t.park(f, s, resident)?;
            }
        }
        Ok(())
    }

    /// Out of core: the end of the life of slots `ks` of box (l, i) (a window closes).
    fn discard(&mut self, l: usize, i: usize, ks: &[usize]) -> Result<(), String> {
        let Some(t) = self.tiers.as_mut() else { return Ok(()) };
        let b = &mut self.boxes[l][i];
        let resident = b.resident;
        for &k in ks {
            if b.slots[k].len > 0 {
                let (f, s) = b.field(k);
                t.discard(f, s, resident)?;
            }
        }
        Ok(())
    }

    /// Out of core: the Runge–Kutta work arrays of box (l, i) lent from the pool for its step.
    fn lend_scratch(&mut self, l: usize, i: usize) -> Result<(), String> {
        let Some(t) = self.tiers.as_mut() else { return Ok(()) };
        let b = &mut self.boxes[l][i];
        let flen = 5 * b.cells();
        if let Some(sp) = b.space.as_mut() {
            let len = sp.z.nf * sp.z.n * sp.z.n * sp.z.n;
            t.lend(&mut sp.z.r, len)?;
            t.lend(&mut sp.z0, len)?;
            t.lend(&mut sp.z1, len)?;
        }
        t.lend(&mut b.u0, flen)?;
        t.lend(&mut b.u1, flen)
    }

    fn take_back_scratch(&mut self, l: usize, i: usize) -> Result<(), String> {
        let Some(t) = self.tiers.as_mut() else { return Ok(()) };
        let b = &mut self.boxes[l][i];
        if let Some(sp) = b.space.as_mut() {
            t.take_back(&mut sp.z.r)?;
            t.take_back(&mut sp.z0)?;
            t.take_back(&mut sp.z1)?;
        }
        t.take_back(&mut b.u0)?;
        t.take_back(&mut b.u1)
    }

    /// Out of core: the plan for the current layout; boxes that change tier give their persistent buffers back or
    /// take new ones (their values are replaced by the upload that follows).
    fn apply_plan(&mut self, ft: &FluidTree) -> Result<(), String> {
        let Some(t) = self.tiers.as_mut() else { return Ok(()) };
        let (bytes, shared) = Self::bytes(ft);
        let plan = residency::plan(&bytes, shared, t.plan.budget);
        t.replan(plan, tiers::fixed_bytes(&bytes, shared));
        for l in 0..self.boxes.len() {
            for i in 0..self.boxes[l].len() {
                let resident = t.resident(l, i);
                let b = &mut self.boxes[l][i];
                b.resident = resident;
                for k in 0..SLOTS {
                    if b.slots[k].len == 0 || b.slots[k].kind != Kind::Persistent {
                        continue;
                    }
                    let (f, s) = b.field(k);
                    t.discard(f, s, resident)?;
                    if resident {
                        t.bring(f, s, Write)?;
                        s.forget();
                    }
                }
            }
        }
        Ok(())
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
        // out of core: the work arrays, the window and the time history only placeholders of one value (lent or
        // brought when used)
        let small = self.tiers.is_some();
        let alloc = |len: usize| s.alloc_zeros::<f64>(if small { 1 } else { len }).map_err(err);
        let (zlen, olen) = if self.cowling {
            (0, 0)
        } else {
            let pn = if l > 0 { ft.tree.levels[l - 1][nd.parent].grid.n() } else { 0 };
            (NF * n * n * n, NF * pn * pn * pn)
        };
        let space = if self.cowling {
            None
        } else {
            let storage = if small { Storage::StateOnly } else { Storage::Rk4 };
            let z = match space {
                Some(z) => z,
                None => self.boxes[0][0].space.as_ref().unwrap().z.sibling(n, nd.grid.h(), &with_sources(nd.grid.raw()), storage)?,
            };
            let older = if l > 0 { Some(alloc(olen)?) } else { None };
            Some(Space { z, z0: alloc(zlen)?, z1: alloc(zlen)?, old: None, new: None, older, has_older: false, stencil: None })
        };
        let (met_kind, refined) = (if self.cowling { Kind::Persistent } else { Kind::Window }, l > 0);
        let p = Kind::Persistent;
        let w = Kind::Window;
        let slots = vec![
            Slot::on_card(zlen, p),
            Slot::on_card(olen, p),
            Slot::on_card(zlen, w),
            Slot::on_card(zlen, w),
            Slot::on_card(5 * cells, p),
            Slot::on_card(5 * cells, p),
            Slot::on_card(MSZ * cells, met_kind),
            Slot::on_card(5 * cells, w),
            Slot::on_card(5 * cells, w),
            Slot::on_card(if self.reflux { 15 * cells } else { 0 }, w),
            Slot::on_card(if self.reflux && refined { 15 * cells } else { 0 }, w),
        ];
        Ok(FBox {
            n,
            nc,
            h: nd.grid.h(),
            origin: nd.origin,
            parent: nd.parent,
            off: [0; 3],
            m: 0,
            ghost: ft.fluids[l][i].ghost(),
            space,
            u: s.alloc_zeros::<f64>(5 * cells).map_err(err)?,
            q: s.alloc_zeros::<f64>(5 * cells).map_err(err)?,
            met: if self.cowling { s.alloc_zeros::<f64>(MSZ * cells).map_err(err)? } else { alloc(MSZ * cells)? },
            u0: alloc(5 * cells)?,
            u1: alloc(5 * cells)?,
            u_old: None,
            u_new: None,
            own: None,
            up: None,
            own_on: false,
            up_on: false,
            slots,
            resident: true,
        })
    }

    /// Replace the GPU state by `ft`'s: every box's spacetime and time history, fluid, the time and the layout
    /// (the boxes of a level whose layout changed are made anew), the excision; the cells' metric from the
    /// spacetime (in a Cowling run the one the processor holds; otherwise it is recomputed before it is used).
    pub fn upload_from(&mut self, ft: &FluidTree) -> Result<(), String> {
        // boxes about to be rebuilt may own homes that a copy still uses (pinned copies are asynchronous)
        self.gpu.stream.synchronize().map_err(|e| format!("{e:?}"))?;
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
                // the old boxes go first (out of core their buffers back to the pool), so both are never on the card
                if l < self.boxes.len() {
                    self.drop_level(l)?;
                }
                if let Some(t) = self.tiers.as_mut() {
                    // room for the new boxes' states first
                    let n = ft.tree.levels[l].iter().map(|nd| nd.grid.n()).max().unwrap_or(0);
                    t.trim(8 * (NF * n * n * n) as u64);
                }
                let level = (0..ft.tree.levels[l].len()).map(|i| self.alloc_box(ft, l, i, None)).collect::<Result<Vec<_>, _>>()?;
                if l < self.boxes.len() {
                    self.boxes[l] = level;
                } else {
                    self.boxes.push(level);
                }
                for i in 0..self.boxes[l].len() {
                    self.adopt(l, i)?;
                }
            }
        }
        for l in ft.tree.levels.len()..self.boxes.len() {
            self.drop_level(l)?;
        }
        self.boxes.truncate(ft.tree.levels.len());
        self.apply_plan(ft)?;
        let mut uploaded = 0;
        let (mut max_pts, mut max_cells) = (0, 0);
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
                let gpu = Gpu { ctx: self.gpu.ctx.clone(), stream: s.clone() };
                let b = &mut self.boxes[l][i];
                b.origin = nd.origin;
                b.parent = nd.parent;
                b.off = off;
                b.m = m;
                b.ghost = fl.ghost();
                let (f, sl) = b.field(FU);
                uploaded += sl.write(&gpu, f, &flat(&fl.u))?;
                let (f, sl) = b.field(FQ);
                uploaded += sl.write(&gpu, f, &flat(&fl.q))?;
                b.own_on = false;
                b.up_on = false;
                max_pts = max_pts.max(b.points());
                max_cells = max_cells.max(b.cells());
                match b.space.is_some() {
                    true => {
                        let (f, sl) = b.field(ZU);
                        uploaded += sl.write(&gpu, f, &to_field_major(&with_sources(nd.grid.raw()), NF))?;
                        let sp = b.space.as_mut().unwrap();
                        sp.has_older = false;
                        sp.stencil = stencil;
                        if let Some(o) = ft.tree.older(l, i) {
                            let (f, sl) = b.field(ZOLDER);
                            uploaded += sl.write(&gpu, f, &to_field_major(&with_sources(o), NF))?;
                            b.space.as_mut().unwrap().has_older = true;
                        } else if l > 0 {
                            b.slots[ZOLDER].forget();
                        }
                    }
                    false => {
                        // Cowling: the cells' metric of the fixed spacetime, computed once (as the processor's)
                        let zu = s.clone_htod(&to_field_major(nd.grid.raw(), Z4C_FIELDS)).map_err(err)?;
                        let mut vert = s.alloc_zeros::<f64>(VSZ * b.points()).map_err(err)?;
                        if let Some(t) = self.tiers.as_mut() {
                            let (f, sl) = b.field(MET);
                            t.bring(f, sl, Write)?;
                        }
                        cell_metric(&s, &self.k, &mut vert, &zu, b.n, b.h, &mut b.met)?;
                        if let Some(t) = self.tiers.as_mut() {
                            let resident = b.resident;
                            let (f, sl) = b.field(MET);
                            let before = t.stats.to_host;
                            t.park(f, sl, resident)?;
                            // written from the processor's data: counted as uploaded, not as streamed
                            uploaded += t.stats.to_host - before;
                            t.stats.to_host = before;
                        }
                    }
                }
            }
        }
        if let Some(t) = self.tiers.as_mut() {
            t.stats.uploaded += uploaded;
        }
        // the shared work arrays, for the largest box
        let w = &mut self.w;
        for (buf, len) in [(&mut w.k, 5 * max_cells), (&mut w.faces, 15 * max_cells), (&mut w.vert, VSZ * max_pts), (&mut w.cs, 11 * max_cells), (&mut w.dens, 2 * max_cells)] {
            if buf.len() < len {
                *buf = s.alloc_zeros::<f64>(len).map_err(err)?;
            }
        }
        self.t = ft.tree.t;
        let f0 = &ft.fluids[0][0];
        self.excised |= ft.excised();
        self.set_excision(f0.excision_lapse, f0.excision_radius, f0.excision_centre);
        let (d, u) = self.transfers.get();
        self.transfers.set((d, u + 1));
        Ok(())
    }

    /// Out of core: the boxes of level l give their buffers back to the pool's accounting (they are about to go).
    fn drop_level(&mut self, l: usize) -> Result<(), String> {
        let Some(t) = self.tiers.as_mut() else { return Ok(()) };
        for b in self.boxes[l].iter_mut() {
            for k in 0..SLOTS {
                if b.slots[k].len > 0 && b.slots[k].on_device {
                    let (f, s) = b.field(k);
                    t.discard(f, s, false)?;
                }
            }
        }
        Ok(())
    }

    /// Copy the GPU state into `ft` (every box's spacetime and time history, conserved and primitive variables,
    /// the time, the excision flag); `ft` must have the same layout. The cells' metric of `ft` is left as it was:
    /// on the processor it is recomputed from the spacetime before it is next used (Cowling: it does not change).
    pub fn download_into(&self, ft: &mut FluidTree) -> Result<(), String> {
        for (l, level) in self.boxes.iter().enumerate() {
            for (i, b) in level.iter().enumerate() {
                assert_eq!((ft.tree.levels[l][i].grid.n(), ft.tree.levels[l][i].origin), (b.n, b.origin), "box ({l}, {i}): the layouts differ");
                if let Some(sp) = &b.space {
                    let mut all = vec![0.0; NF * b.points()];
                    if b.slots[ZU].on_device {
                        sp.z.download_state(&mut all)?;
                    } else {
                        all = to_point_major(&b.read(&self.gpu, ZU)?, NF);
                    }
                    ft.tree.levels[l][i].grid.raw_mut().copy_from_slice(&without_sources(&all));
                    let older = match (&sp.older, sp.has_older) {
                        (Some(_), true) => Some(without_sources(&to_point_major(&b.read(&self.gpu, ZOLDER)?, NF))),
                        _ => None,
                    };
                    ft.tree.set_older(l, i, older);
                } else if l > 0 {
                    // Cowling: the processor drops the time history at every step
                    ft.tree.set_older(l, i, None);
                }
                let f = &mut ft.fluids[l][i];
                f.u = chunk(&b.read(&self.gpu, FU)?);
                f.q = chunk(&b.read(&self.gpu, FQ)?);
                f.excised = self.excised;
            }
        }
        ft.tree.t = self.t;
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
                if !b.slots[FU].on_device {
                    // a box in host memory: D and ρ straight from there
                    let (u, q) = (b.read(&self.gpu, FU)?, b.read(&self.gpu, FQ)?);
                    let f = &mut ft.fluids[l][i];
                    for p in 0..nc {
                        f.u[p][0] = u[5 * p];
                        f.q[p][0] = q[5 * p];
                    }
                    continue;
                }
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
        let fp = [self.gamma, self.rho_atm, lapse, radius, centre[0], centre[1], centre[2], a[0], a[1], a[2], a[3], a[4], a[5]];
        self.gpu.stream.memcpy_htod(&fp, &mut self.w.fp).expect("upload of the fluid's parameters");
    }

    /// Whether the excision has acted, as `FluidTree::excised`.
    pub fn excised(&self) -> bool {
        self.excised
    }

    /// One step of the coarsest level by `dt` (level l takes 2^l steps), as `FluidTree::step`.
    pub fn step(&mut self, dt: f64) -> Result<(), String> {
        self.advance(0, 0, dt, 0.0, 0.0)?;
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
    /// failing cell named), and the excision's flag is kept.
    fn check_flag(&mut self, l: usize, i: usize) -> Result<(), String> {
        let s = self.stream();
        let f = s.clone_dtoh(&self.w.flag).map_err(err)?;
        self.excised |= f[1] != 0;
        if f[0] != 0 {
            s.memset_zeros(&mut self.w.flag).map_err(err)?;
            let b = &self.boxes[l][i];
            let (p, nc) = ((f[0] - 1) as usize, b.nc);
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
        let s = self.stream();
        let (k, w) = (&self.k, &mut self.w);
        let b = &mut self.boxes[l][i];
        let (nc, cells, h, gamma) = (b.nc as i32, b.cells(), b.h, self.gamma);
        let (ghost, (rec, riemann, pp), lambda) = (b.ghost as i32, self.scheme, dt / b.h);
        if let Some(sp) = &b.space {
            cell_metric(&s, k, &mut w.vert, &sp.z.u, b.n, b.h, &mut b.met)?;
        }
        let [ox, oy, oz] = b.origin;
        let mut kb = s.launch_builder(&k.to_prim);
        kb.arg(&b.u).arg(&mut b.q).arg(&b.met).arg(&nc).arg(&h).arg(&ox).arg(&oy).arg(&oz).arg(&w.fp).arg(&mut w.flag);
        unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
        let mut kb = s.launch_builder(&k.faces);
        kb.arg(&b.u).arg(&b.q).arg(&b.met).arg(&mut w.faces).arg(&nc).arg(&gamma).arg(&ghost).arg(&rec).arg(&riemann).arg(&pp).arg(&lambda);
        unsafe { kb.launch(blocks(3 * cells)) }.map_err(err)?;
        let mut kb = s.launch_builder(&k.rhs);
        kb.arg(&b.u).arg(&b.q).arg(&b.met).arg(&w.faces).arg(&mut w.k).arg(&nc).arg(&h).arg(&gamma).arg(&ghost);
        unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
        if let Some(sp) = b.space.as_mut() {
            let mut kb = s.launch_builder(&k.stress_cells);
            kb.arg(&b.q).arg(&b.met).arg(&mut w.cs).arg(&nc).arg(&gamma);
            unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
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
        let mut kb = s.launch_builder(&self.k.ghosts);
        kb.arg(&mut c.u).arg(&nc).arg(p.u_old.as_ref().unwrap()).arg(p.u_new.as_ref().unwrap()).arg(&pnc);
        kb.arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&w_old).arg(&w_new).arg(&ghost);
        unsafe { kb.launch(blocks(cells)) }.map(|_| ()).map_err(err)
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
        }
        let weights = [dt / 6.0, dt / 6.0, 2.0 / 3.0 * dt];
        // (a, b, c) of u ← a·u0 + b·u_stage + c·dt·rate, and the parent-step fraction of the stage's end
        let stages = [(1.0, 0.0, dt, 1.0), (0.75, 0.25, 0.25 * dt, 0.5), (1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0 * dt, 1.0)];
        for (stage, &(a, bw, c, frac)) in stages.iter().enumerate() {
            self.rates(l, i, dt)?;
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
            if let Some(sp) = b.space.as_mut() {
                let zlen = NF * b.n * b.n * b.n;
                // stage 0 combines u0 with itself (weight 0), as the processor does
                let y = if stage == 0 { &sp.z0 } else { &sp.z1 };
                lin(&s, &k.lin, &mut sp.z.u, &sp.z0, a, y, bw, &sp.z.r, c, zlen)?;
            }
            let flen = 5 * b.cells();
            let y = if stage == 0 { &b.u0 } else { &b.u1 };
            lin(&s, &k.lin, &mut b.u, &b.u0, a, y, bw, &w.k, c, flen)?;
            if l > 0 {
                self.fill(l, i, s0 + frac * ds, true)?;
            }
            if stage < 2 {
                let b = &mut self.boxes[l][i];
                s.memcpy_dtod(&b.u, &mut b.u1).map_err(err)?;
                if let Some(sp) = b.space.as_mut() {
                    s.memcpy_dtod(&sp.z.u, &mut sp.z1).map_err(err)?;
                }
            }
        }
        let b = &mut self.boxes[l][i];
        if let Some(sp) = &b.space {
            cell_metric(&s, &self.k, &mut self.w.vert, &sp.z.u, b.n, b.h, &mut b.met)?;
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
        let mut kb = s.launch_builder(&self.k.update);
        kb.arg(&mut b.u).arg(&mut b.q).arg(&b.met).arg(&nc).arg(&h).arg(&ox).arg(&oy).arg(&oz).arg(&self.w.fp).arg(&mut self.w.flag);
        unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
        self.check_flag(l, i)
    }

    /// Advance box (l, i) and its subtree by `dt`, as `FluidTree`'s `advance`: its step, its children's two
    /// steps each, then per child (in index order) the time history, the restriction of spacetime and fluid,
    /// and the refluxing; then the box's primitives. Out of core, each part brings what it uses onto the card and
    /// gives it back after.
    fn advance(&mut self, l: usize, i: usize, dt: f64, s0: f64, ds: f64) -> Result<(), String> {
        let s = self.stream();
        let kids = self.children(l, i);
        let has_kids = !kids.is_empty();
        // the box's own step: its spacetime, fluid, cell metric and time history, the register over its parent's
        // step, and with children its states before and after the step and its own register; its parent's states
        // before and after its step for the band and ghost cells
        let mut own = vec![(ZU, ReadWrite), (FU, ReadWrite), (FQ, ReadWrite), (MET, if self.cowling { Read } else { Write })];
        let b = &self.boxes[l][i];
        if b.space.as_ref().is_some_and(|sp| sp.has_older) {
            own.push((ZOLDER, Read));
        }
        if b.up_on {
            own.push((UP, ReadWrite));
        }
        if has_kids {
            own.extend([(ZOLD, Write), (ZNEW, Write), (UOLD, Write), (UNEW, Write), (OWN, Write)]);
        }
        let pi = b.parent;
        self.bring(l, i, &own)?;
        if l > 0 {
            self.bring(l - 1, pi, &[(ZOLD, Read), (ZNEW, Read), (UOLD, Read), (UNEW, Read)])?;
        }
        self.lend_scratch(l, i)?;
        {
            let b = &mut self.boxes[l][i];
            let cells = b.cells();
            b.own_on = self.reflux && has_kids;
            if b.own_on {
                let own = ensure(&s, &mut b.own, 15 * cells)?;
                s.memset_zeros(own).map_err(err)?;
            }
            if has_kids {
                if let Some(sp) = b.space.as_mut() {
                    let len = sp.z.u.len();
                    s.memcpy_dtod(&sp.z.u, ensure(&s, &mut sp.old, len)?).map_err(err)?;
                }
                s.memcpy_dtod(&b.u, ensure(&s, &mut b.u_old, 5 * cells)?).map_err(err)?;
            }
        }
        self.rk3_box(l, i, dt, s0, ds).map_err(|e| format!("box ({l}, {i}): {e}"))?;
        if has_kids {
            let b = &mut self.boxes[l][i];
            if let Some(sp) = b.space.as_mut() {
                let len = sp.z.u.len();
                s.memcpy_dtod(&sp.z.u, ensure(&s, &mut sp.new, len)?).map_err(err)?;
            }
            let cells = b.cells();
            s.memcpy_dtod(&b.u, ensure(&s, &mut b.u_new, 5 * cells)?).map_err(err)?;
        }
        self.take_back_scratch(l, i)?;
        if l > 0 {
            self.release(l - 1, pi)?;
        }
        // the evolving spacetime's cell metric lives until the box's primitives are updated: without children that
        // was the end of its step (so it is not written to the host), with children after them
        let met = if self.cowling { None } else { Some(MET) };
        if !has_kids {
            self.discard(l, i, &met.into_iter().collect::<Vec<_>>())?;
            return self.release(l, i);
        }
        self.release(l, i)?;
        for c in kids {
            {
                let up_on = self.reflux;
                self.boxes[l + 1][c].up_on = up_on;
                if up_on {
                    // the child's register over this step: on the card until its steps give it back
                    self.bring(l + 1, c, &[(UP, Write)])?;
                    let ch = &mut self.boxes[l + 1][c];
                    let cells = ch.cells();
                    let up = ensure(&s, &mut ch.up, 15 * cells)?;
                    s.memset_zeros(up).map_err(err)?;
                }
            }
            for half in 0..2 {
                self.advance(l + 1, c, 0.5 * dt, 0.5 * half as f64, 0.5)?;
            }
            self.bring(l, i, &[(ZOLD, Read), (ZU, ReadWrite), (FU, ReadWrite), (OWN, Read)])?;
            self.bring(l + 1, c, &[(ZOLDER, Write), (ZU, Read), (FU, Read), (UP, Read)])?;
            {
                let (lo, hi) = self.boxes.split_at_mut(l + 1);
                let (p, ch) = (&mut lo[l][i], &mut hi[0][c]);
                if let (Some(ps), Some(cs), Some((_, f_restrict))) = (p.space.as_mut(), ch.space.as_mut(), self.k.band.as_ref()) {
                    s.memcpy_dtod(ps.old.as_ref().unwrap(), cs.older.as_mut().unwrap()).map_err(err)?;
                    cs.has_older = true;
                    restrict_into(f_restrict, &mut ps.z, p.origin, &cs.z, ch.origin)?;
                }
                let (pnc, cnc, m, ghost) = (p.nc as i32, ch.nc as i32, ch.m as i32, ch.ghost as i32);
                let off = ch.off.map(|v| v as i32);
                let mut kb = s.launch_builder(&self.k.restrict);
                kb.arg(&mut p.u).arg(&ch.u).arg(&pnc).arg(&cnc).arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&m).arg(&ghost);
                unsafe { kb.launch(blocks(ch.m.pow(3))) }.map_err(err)?;
                if self.reflux {
                    let hp = p.h;
                    let mut kb = s.launch_builder(&self.k.reflux);
                    kb.arg(&mut p.u).arg(p.own.as_ref().unwrap()).arg(ch.up.as_ref().unwrap()).arg(&pnc).arg(&cnc);
                    kb.arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&m).arg(&hp).arg(&ghost);
                    unsafe { kb.launch(blocks(6 * ch.m * ch.m)) }.map_err(err)?;
                }
                ch.up_on = false;
            }
            self.discard(l + 1, c, &[UP])?;
            self.release(l + 1, c)?;
            self.release(l, i)?;
        }
        self.boxes[l][i].own_on = false;
        self.bring(l, i, &[(FU, ReadWrite), (FQ, ReadWrite), (MET, Read)])?;
        self.update_primitives(l, i).map_err(|e| format!("box ({l}, {i}): {e}"))?;
        self.release(l, i)?;
        // the window closes
        let mut ks = vec![ZOLD, ZNEW, UOLD, UNEW, OWN];
        ks.extend(met);
        self.discard(l, i, &ks)
    }
}

impl Drop for GpuFluidTree {
    /// Out of core: copies into the boxes' homes in pinned memory may still be in flight; they finish before the homes
    /// are freed.
    fn drop(&mut self) {
        if self.tiers.is_some() {
            let _ = self.gpu.stream.synchronize();
        }
    }
}

impl RefinedFluidStepper for GpuFluidTree {
    fn step(&mut self, dt: f64) -> Result<(), String> {
        GpuFluidTree::step(self, dt)
    }
    fn download_into(&mut self, ft: &mut FluidTree) -> Result<(), String> {
        GpuFluidTree::download_into(self, ft)
    }
    fn download_density(&mut self, ft: &mut FluidTree) -> Result<(), String> {
        GpuFluidTree::download_density(self, ft)
    }
    fn upload_from(&mut self, ft: &FluidTree) -> Result<(), String> {
        GpuFluidTree::upload_from(self, ft)
    }
    fn excised(&self) -> bool {
        self.excised
    }
    fn set_excision(&mut self, lapse: f64, radius: f64, centre: [f64; 3]) {
        GpuFluidTree::set_excision(self, lapse, radius, centre)
    }
    fn memory_report(&self) -> Option<String> {
        self.tiers.as_ref().map(|t| tier_report(&t.plan, &t.stats))
    }
}

/// The GPU stepper of the run-file runner for stars on refined levels (`[evolution] device = "gpu"` with
/// `kind = "tov"` and levels > 1, or `kind = "stars"`), out of core when `mem` asks for it. Pass it as
/// `RunOptions::refined_fluid_gpu`.
pub fn fluid_tree_stepper(ft: &FluidTree, mem: &GpuMemory) -> Result<Box<dyn RefinedFluidStepper>, String> {
    Ok(Box::new(GpuFluidTree::with_memory(ft, *mem)?))
}

#[cfg(test)]
mod tests;
