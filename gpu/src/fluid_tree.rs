//! Stars on refined grids on the GPU: [`GpuFluidTree`] evolves a
//! `roemer_core::hydro::fluid_tree::FluidTree` (the cell-centred fluid on every box of a refinement tree, coupled
//! to Z4c on the box's points, or on a fixed spacetime) on the graphics card, computationally equivalent to the processor (identical to the last bit).
//!
//! **Built from the existing paths.** Each box's spacetime is a [`GpuZ4c`] whose kernels read the fluid's stress-energy
//! from an array of its own, as in the one-level coupled star ([`crate::fluid`]); all boxes are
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
//! Memory per box: the state (22 fields), the fluid's u and q, and the cells' metric. A refined box also keeps, of its parent's
//! states before and after the parent's step and of the spacetime before the step before that, the cube that its band and ghost cells read
//! (`Cut`), and the sums of the fluxes at its faces, its parent's and its own. The whole of that earlier spacetime waits in the computer's memory at the end of a coarse step (`FBox::before`), for the processor's tree. The vertex quantities, the stress-energy at cells and points, the face fluxes, the rates
//! and the values at the start of a step are work arrays that all boxes share: one set, as large as the largest box needs, since
//! the boxes step one after the other.
//!
//! **With RAM expansion** ([`crate::tiers`]): with `[device] ram_expansion = true` the Runge–Kutta work
//! arrays, the states before and after a step, the flux registers and the evolving spacetime's cell metric are lent
//! from a pool shared by all boxes for as long as they are used, and a tree larger than the card keeps its coarse
//! boxes in pinned host memory. Each part of a step brings onto the card what it uses (the box's own step: its
//! spacetime, fluid, magnetic field, Y_e, radiation, and what it keeps of its parent for the band and ghost cells; per child the restriction and refluxing into it; the box's primitives) and gives it
//! back after. Same kernels, same order: computationally equivalent results.

use roemer_core::mesh::step::{matter, Plan};
use crate::device::{self, CudaFunction, CudaSlice, PushKernelArg};
use crate::fluid::{failed_point, kernel_source, STRESS};
use crate::refine::{band_points, REFINE_SRC};
use crate::refine_tree::{fill_band, restrict_into, stencil_values, RESTRICT_FROM};
use crate::tiers::{self, Access, Kind, Slot, TierStats, Tiers};
use crate::{blocks, to_field_major, to_point_major, Gpu, GpuZ4c, Pinned, Storage};
use roemer_core::hydro::fluid_budget::{FluidBudget, PATHS};
use roemer_core::hydro::fluid_cells::{Coupling, Kept};
use roemer_core::hydro::fluid_tree::{cell_offset, FluidTree};
use roemer_core::run::residency::{self, FluidPhysics, GpuMemory};
use Access::{Read, ReadWrite, Write};
use roemer_core::run::runner::RefinedFluidStepper;
use roemer_core::spacetime::z4c::{Z4cParams, Z4C_FIELDS};
use std::sync::Arc;

/// The kernel source of the cells (compiled after `fluid.cu`).
pub(crate) const FLUID_CELLS_SRC: &str = concat!(include_str!("band.cu"), include_str!("fluid_cells.cu"));
/// The kernel that counts the prolongation's fall-back (compiled after `fluid_cells.cu`).
const FALLEN_SRC: &str = include_str!("fluid_fallen.cu");
/// The kernels of its own that a star on refinement levels has on one card (compiled after `fluid_cells.cu`).
const TREE_SRC: &str = include_str!("fluid_tree.cu");
/// The kernel source of the magnetic field (compiled after `fluid_cells.cu`, only for magnetised runs).
pub(crate) const MHD_SRC: &str = include_str!("mhd.cu");

/// The metric at the points, for the magnetic field and for the faces with [`Coupling::FourthOrder`].
pub(crate) const POINTS_SRC: &str = include_str!("points.cu");

/// The fluid's kernels in `source` for a run with `coupling`. With [`Coupling::FourthOrder`] the weights of the cubics stand before them, and
/// the kernels of the faces take the points' metric as their last argument (written into the text: the emulated card reads the arguments
/// before the macros).
pub(crate) fn coupled_source(source: String, coupling: Coupling) -> String {
    use roemer_core::hydro::fluid_cells::{COUPLING_EDGE as edge, COUPLING_MID as mid};
    let list = |w: [f64; 4]| w.map(|v| format!("{v:?}")).join(", ");
    match coupling {
        Coupling::Mean => source,
        Coupling::FourthOrder => {
            let source = source.replace("int tab) { // FOURTH_ORDER: and vm", "int tab, const double* __restrict__ vm) {");
            format!("#define FOURTH_ORDER\n#define FC_MID {{{}}}\n#define FC_EDGE {{{}}}\n{source}", list(mid), list(edge))
        }
    }
}

/// The kernel program of a fluid tree, with the magnetic field's kernels if it has one, and those of its coupling.
pub(crate) fn tree_source(magnetised: bool, coupling: Coupling) -> String {
    let points = if magnetised || coupling == Coupling::FourthOrder { POINTS_SRC } else { "" };
    let s = format!("{}\n{FLUID_CELLS_SRC}\n{points}\n{FALLEN_SRC}\n{TREE_SRC}\n{}\n{}", kernel_source(), crate::leakage::LEAKAGE_SRC, crate::m1::M1_SRC);
    coupled_source(if magnetised { format!("{s}\n{MHD_SRC}") } else { s }, coupling)
}
/// fluid_cells.cu's VMSZ (the metric per point) and mhd.cu's FDSZ (the face data after the flux).
pub(crate) const VMSZ: usize = 11;
pub(crate) const FDSZ: usize = 8;
/// Metric values per cell (fluid.cu's MSZ) and vertex quantities per point (fluid_cells.cu's VSZ).
pub(crate) const MSZ: usize = 53;
pub(crate) const VSZ: usize = 46;

fn err(e: device::DriverError) -> String {
    format!("{e:?}")
}

/// The slots of a box with RAM expansion (`FBox::field`): first the persistent ones (from one step of the box to the next),
/// then the windows (from its step to the end of its children's). Slots of physics the run does not have are empty.
const ZU: usize = 0;
const ZOLDER: usize = 1;
const FU: usize = 2;
const FQ: usize = 3;
/// The cells' metric and the points' metric of the field: persistent in a Cowling run, windows otherwise.
const MET: usize = 4;
const VM: usize = 5;
const MAG: usize = 6;
const DYE: usize = 7;
const YE: usize = 8;
const LT: usize = 9;
const TAU: usize = 10;
const RAD: usize = 11;
const CHI: usize = 12;
/// Where an array of the fluid's state lies.
const fn slot_of(k: Kept) -> usize {
    match k {
        Kept::U => FU,
        Kept::Q => FQ,
        Kept::Mag => MAG,
        Kept::Dye => DYE,
        Kept::Ye => YE,
        Kept::Temp => LT,
        Kept::Tau => TAU,
        Kept::Rad => RAD,
        Kept::Chi => CHI,
    }
}
const ZOLD: usize = 13;
const ZNEW: usize = 14;
const UOLD: usize = 15;
const UNEW: usize = 16;
const MOLD: usize = 17;
const MNEW: usize = 18;
const YOLD: usize = 19;
const YNEW: usize = 20;
const RADOLD: usize = 21;
const RADNEW: usize = 22;
const OWN: usize = 23;
const OWNYE: usize = 24;
const OWNRAD: usize = 25;
const UP: usize = 26;
const UPYE: usize = 27;
const UPRAD: usize = 28;
const SLOTS: usize = 29;
/// The persistent slots read and changed by a box's own step.
const OWN_STEP: [usize; 10] = [ZU, FU, FQ, MAG, DYE, YE, LT, TAU, RAD, CHI];
/// What a box has of its parent's states before and after the parent's step: written in that step, read in the box's own.
const WINDOWS: [usize; 10] = [ZOLD, ZNEW, UOLD, UNEW, MOLD, MNEW, YOLD, YNEW, RADOLD, RADNEW];
const OWN_REGS: [usize; 3] = [OWN, OWNYE, OWNRAD];
const UP_REGS: [usize; 3] = [UP, UPYE, UPRAD];
/// The sums of the fluxes at a refined box's faces: over its parent's step the parent's own ([`FBox::own`]) and the box's ([`FBox::up`]), with the
/// values per face.
const SUMS: [(usize, usize, usize); 3] = [(OWN, UP, 5), (OWNYE, UPYE, 1), (OWNRAD, UPRAD, 15)];
/// The parts of a box's state that the restriction of a child changes (the parent) or reads (the child).
const RESTRICTED: [usize; 6] = [ZU, FU, MAG, DYE, TAU, RAD];

/// What a box's step leaves to its children, from which slot into which of theirs: of the values before it, of the radiation before it, of the
/// values after it.
const HELD: [(usize, usize); 4] = [(ZU, ZOLD), (FU, UOLD), (MAG, MOLD), (DYE, YOLD)];
const HELD_RADIATION: [(usize, usize); 1] = [(RAD, RADOLD)];
const KEPT: [(usize, usize); 5] = [(ZU, ZNEW), (FU, UNEW), (MAG, MNEW), (DYE, YNEW), (RAD, RADNEW)];

/// The cube a refined box keeps of its parent's states: the parent's points, cells and cells' corners that its band and its ghost cells read
/// ([`residency::cut_points`], `cut_cells`).
#[derive(Clone, Copy, Debug, Default)]
struct Cut {
    /// The first point per axis, and the points per side.
    point: [usize; 3],
    points: usize,
    /// The first cell per axis (also the first corner), and the cells per side (corners: one more).
    cell: [usize; 3],
    cells: usize,
}

/// A box's cell 0 (and corner 0) in the cube it keeps of its parent, which begins one before it.
const PLACE_IN_CUT: [i32; 3] = [1; 3];

impl Cut {
    /// Of a box of `n` points per side whose cell 0 lies in the parent's cell `off`.
    fn new(n: usize, off: [usize; 3]) -> Self {
        Self { point: [0; 3], points: residency::cut_points(n), cell: off.map(|o| o - 1), cells: residency::cut_cells(n) }
    }

    /// The stencils of the band (`base`: the first of four points per axis and index, in a parent of `pn` points per side) counted from the
    /// cube's first point, which is where the first stencil begins.
    fn shift(&mut self, base: &mut [i32], pn: usize) -> Result<(), String> {
        let n = base.len() / 3;
        for (a, base) in base.chunks_mut(n).enumerate() {
            let first = (base[0] as usize).min(pn.checked_sub(self.points).ok_or("the box's parent is too small")?);
            if base[n - 1] as usize + 4 > first + self.points {
                return Err("the band's stencils reach out of what is kept of the parent".into());
            }
            self.point[a] = first;
            // (an index inside the box, which no band reads, may have no stencil: 0)
            base.iter_mut().for_each(|b| *b = (*b - first as i32).max(0));
        }
        Ok(())
    }

    /// The parent's values `v` (point by point, `nf` at each, `pn` points per side) in the cube, field by field.
    fn of_points(&self, v: &[f64], nf: usize, pn: usize) -> Vec<f64> {
        let (m, [x, y, z]) = (self.points, self.point);
        let mut out = Vec::with_capacity(nf * m * m * m);
        for f in 0..nf {
            for p in 0..m * m * m {
                let (i, j, k) = (x + p / (m * m), y + p / m % m, z + p % m);
                out.push(v[((i * pn + j) * pn + k) * nf + f]);
            }
        }
        out
    }

    /// Of slot `k` of a box with `n` points per side, the parent: its places per side, the cube's places per side and its first, and the
    /// fields and values per place.
    fn of_slot(&self, k: usize, n: usize) -> (usize, usize, [usize; 3], usize, usize) {
        match k {
            ZU => (n, self.points, self.point, Z4C_FIELDS, 1),
            MAG => (n, self.cells + 1, self.cell, 4, 1),
            FU => (n - 1, self.cells, self.cell, 1, 5),
            RAD => (n - 1, self.cells, self.cell, 1, 15),
            _ => (n - 1, self.cells, self.cell, 1, 1),
        }
    }
}

/// A box's spacetime on the GPU (none in a Cowling run).
struct Space {
    z: GpuZ4c,
    /// Its values at the start of the step.
    z0: CudaSlice<f64>,
    /// Of refined boxes, for their bands, the parent in the cube [`Cut`]: before and after its step, and before its step before (and whether
    /// there is that).
    old: Option<CudaSlice<f64>>,
    new: Option<CudaSlice<f64>>,
    older: Option<CudaSlice<f64>>,
    has_older: bool,
    /// Interpolation stencils of the band in that cube (refined boxes).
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
    /// What it keeps of its parent (refined boxes).
    cut: Cut,
    /// With children, on an evolving spacetime: its spacetime before the last step that it takes in a coarse step, whole, in the computer's
    /// memory. At the end of the coarse step this is its children's earlier state ([`Space::older`] is a part of it), for the processor's tree:
    /// a checkpoint, or boxes that move. `before_on`: it is there; `held`: the box's steps so far in this coarse step.
    before: Pinned,
    before_on: bool,
    held: usize,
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
    /// The parent's fluid before and after its step, in the cube [`Cut`] (refined boxes, for their ghost cells).
    u_old: Option<CudaSlice<f64>>,
    u_new: Option<CudaSlice<f64>>,
    /// Of refined boxes, the sums of the fluxes over the parent's step at the faces where the two meet ([axis][side][face][5], `fc_add_faces`):
    /// the parent's own, and the box's. They are added to only while switched on: `own_on` for what the box's own step leaves to its children,
    /// `up_on` for what it adds itself.
    own: Option<CudaSlice<f64>>,
    up: Option<CudaSlice<f64>>,
    own_on: bool,
    up_on: bool,
    /// With a tabulated EOS: D Y_e and Y_e, D Y_e at the start of the step, the parent's before and after its step (as [`FBox::u_old`]), and
    /// the sums of its fluxes ([axis][side][face]); one-value placeholders otherwise.
    dye: CudaSlice<f64>,
    ye: CudaSlice<f64>,
    /// y = ln T of every cell (a table).
    lt: CudaSlice<f64>,
    y0: CudaSlice<f64>,
    y_old: Option<CudaSlice<f64>>,
    y_new: Option<CudaSlice<f64>>,
    own_ye: Option<CudaSlice<f64>>,
    up_ye: Option<CudaSlice<f64>>,
    /// With neutrino leakage: the optical depths (6 per cell) and the second buffer of the sweeps; one-value
    /// placeholders otherwise.
    tau: CudaSlice<f64>,
    tau2: CudaSlice<f64>,
    /// With M1: the radiation (15 per cell) and χ (3 per cell); the parent's before and after its step (as [`FBox::u_old`]);
    /// the sums of its fluxes ([axis][side][face][15]); one-value placeholders otherwise.
    rad: CudaSlice<f64>,
    chi: CudaSlice<f64>,
    rad_old: Option<CudaSlice<f64>>,
    rad_new: Option<CudaSlice<f64>>,
    own_rad: Option<CudaSlice<f64>>,
    up_rad: Option<CudaSlice<f64>>,
    /// The magnetic field (magnetised runs only).
    mag: Option<MagBox>,
    /// The metric at the points (`VMetric`), for the magnetic field and for the faces with [`Coupling::FourthOrder`].
    vm: Option<CudaSlice<f64>>,
    /// With RAM expansion: where the slots' buffers are (empty without RAM expansion), and whether the box stays on the card.
    slots: Vec<Slot>,
    resident: bool,
}

/// A box's magnetic state on the GPU: [A_x | A_y | A_z | Φ̃] (4 n³), at the start of the step, the parent's state before
/// and after its step in the cube [`Cut`] (refined boxes, for their ghost entries).
struct MagBox {
    mag: CudaSlice<f64>,
    m0: CudaSlice<f64>,
    m_old: Option<CudaSlice<f64>>,
    m_new: Option<CudaSlice<f64>>,
}

/// The field of slot `$k` of box `$b`, by `as_mut` and `&mut` or `as_ref` and `&` (`FBox::field`, `field_ref`).
macro_rules! slot_field {
    ($b:expr, $k:expr, $as:ident, $($r:tt)+) => {{
        const P: &str = "with RAM expansion: a buffer or a placeholder";
        match $k {
            ZU => $($r)+ $b.space.$as().expect("a spacetime").z.u,
            ZOLDER => $b.space.$as().and_then(|sp| sp.older.$as()).expect(P),
            FU => $($r)+ $b.u,
            FQ => $($r)+ $b.q,
            MET => $($r)+ $b.met,
            VM => $b.vm.$as().expect("the metric at the points"),
            MAG => $($r)+ $b.mag.$as().expect("a magnetic field").mag,
            DYE => $($r)+ $b.dye,
            YE => $($r)+ $b.ye,
            LT => $($r)+ $b.lt,
            TAU => $($r)+ $b.tau,
            RAD => $($r)+ $b.rad,
            CHI => $($r)+ $b.chi,
            ZOLD => $b.space.$as().and_then(|sp| sp.old.$as()).expect(P),
            ZNEW => $b.space.$as().and_then(|sp| sp.new.$as()).expect(P),
            UOLD => $b.u_old.$as().expect(P),
            UNEW => $b.u_new.$as().expect(P),
            MOLD => $b.mag.$as().and_then(|m| m.m_old.$as()).expect(P),
            MNEW => $b.mag.$as().and_then(|m| m.m_new.$as()).expect(P),
            YOLD => $b.y_old.$as().expect(P),
            YNEW => $b.y_new.$as().expect(P),
            RADOLD => $b.rad_old.$as().expect(P),
            RADNEW => $b.rad_new.$as().expect(P),
            OWN => $b.own.$as().expect(P),
            OWNYE => $b.own_ye.$as().expect(P),
            OWNRAD => $b.own_rad.$as().expect(P),
            UP => $b.up.$as().expect(P),
            UPYE => $b.up_ye.$as().expect(P),
            _ => $b.up_rad.$as().expect(P),
        }
    }};
}

impl FBox {
    /// The arrays that mean something only while the box steps, placeholders otherwise: its spacetime's rates and its values at the start of the
    /// step, and those of the fluid, the magnetic field and D Y_e, as [`work_lengths`] has them.
    fn work(&mut self) -> [Option<&mut CudaSlice<f64>>; LENT] {
        let (r, z0) = self.space.as_mut().map(|sp| (&mut sp.z.r, &mut sp.z0)).unzip();
        [r, z0, Some(&mut self.u0), self.mag.as_mut().map(|m| &mut m.m0), Some(&mut self.y0)]
    }

    /// Slot k's field (with RAM expansion; the Option fields hold a buffer or a placeholder of one value).
    fn field(&mut self, k: usize) -> &mut CudaSlice<f64> {
        slot_field!(self, k, as_mut, &mut)
    }

    /// Slot k's field, to read.
    fn field_ref(&self, k: usize) -> &CudaSlice<f64> {
        slot_field!(self, k, as_ref, &)
    }

    /// The Option fields of the windows, which with RAM expansion always hold a buffer or a placeholder.
    fn window_fields(&mut self) -> Vec<&mut Option<CudaSlice<f64>>> {
        let mut v = vec![&mut self.u_old, &mut self.u_new, &mut self.y_old, &mut self.y_new, &mut self.rad_old, &mut self.rad_new, &mut self.own, &mut self.own_ye, &mut self.own_rad, &mut self.up, &mut self.up_ye, &mut self.up_rad];
        if let Some(sp) = self.space.as_mut() {
            v.extend([&mut sp.old, &mut sp.new]);
            if sp.older.is_some() {
                v.push(&mut sp.older);
            }
        }
        if let Some(mb) = self.mag.as_mut() {
            v.extend([&mut mb.m_old, &mut mb.m_new]);
        }
        v
    }

    /// Slot k's values, from the card or the host tier (without RAM expansion: from the card).
    fn read(&self, gpu: &Gpu, k: usize) -> Result<Vec<f64>, String> {
        match self.slots.get(k) {
            Some(s) => s.read(gpu, self.field_ref(k)),
            None => gpu.stream.clone_dtoh(self.field_ref(k)).map_err(err),
        }
    }

    /// The room for [`FBox::before`].
    fn room_before(&mut self, gpu: &Gpu) -> Result<&mut [f64], String> {
        let len = Z4C_FIELDS * self.points();
        if self.before.len() != len {
            self.before = Pinned::new(gpu, len)?;
        }
        Ok(self.before.as_mut())
    }

    fn cells(&self) -> usize {
        self.nc * self.nc * self.nc
    }
    fn points(&self) -> usize {
        self.n * self.n * self.n
    }
    /// The number of ghost cells: the threads of the kernels that fill or check them (`fc_ghost_cell`).
    fn ghosts(&self) -> usize {
        band_points([self.nc; 3], self.ghost)
    }
}

/// A set of compiled kernels from one list: each field with the name of its kernel. Gives the struct, `NAMES` (the
/// list to compile, in this order) and `load` (each field looked up by its name, [`crate::NamedKernels::get`]; the
/// extra fields given), so that no kernel has a hand-numbered slot to keep in step with a list elsewhere.
macro_rules! kernel_set {
    ($(#[$m:meta])* $vis:vis struct $name:ident { $($(#[$fm:meta])* $field:ident = $kernel:literal,)* } extra { $($(#[$xm:meta])* $xf:ident: $xt:ty,)* }) => {
        $(#[$m])*
        $vis struct $name {
            $($(#[$fm])* $vis $field: CudaFunction,)*
            $($(#[$xm])* $vis $xf: $xt,)*
        }
        impl $name {
            $vis const NAMES: &'static [&'static str] = &[$($kernel),*];
            $vis fn load(f: &crate::NamedKernels, $($xf: $xt),*) -> Result<Self, String> {
                Ok(Self { $($field: f.get($kernel)?,)* $($xf,)* })
            }
        }
    };
}

pub(crate) use kernel_set;

kernel_set! {
    /// The compiled kernels.
    struct Kernels {
        combine = "fc_combine",
        cut = "fc_cut",
        vertex = "fc_vertex",
        metric = "fc_metric",
        to_prim = "fc_to_prim",
        update = "fc_update_prim",
        faces = "fc_faces",
        rhs = "fc_rhs",
        add_faces = "fc_add_faces",
        stress_cells = "fc_stress_cells",
        stress_points = "fc_stress_points",
        ghosts = "fc_ghosts",
        ghost_check = "fc_ghost_check",
        count_fallen = "fc_count_fallen",
        restrict = "fc_restrict",
        correct = "fc_correct",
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
        /// The metric at the points (magnetised runs and those with the coupling to fourth order).
        points: Option<CudaFunction>,
        fourth: Option<FourthKernels>,
    }
}

kernel_set! {
    /// The coupling to fourth order ([`Coupling::FourthOrder`]): what follows the means.
    pub(crate) struct FourthKernels {
        metric = "fc_metric_fourth",
        stress = "fc_stress_points_fourth",
    }
    extra {}
}

kernel_set! {
    /// mhd.cu's kernels.
    struct MhdKernels {
        face_fields = "mh_face_fields",
        cell_fields = "mh_cell_fields",
        to_prim = "mh_to_prim_cells",
        update = "mh_update_prim",
        faces = "mh_faces",
        rhs = "mh_rhs",
        gauge = "mh_gauge",
        emf = "mh_emf",
        phi = "mh_phi",
        stress_cells = "mh_stress_cells",
        ghosts = "mh_ghosts",
        ghost_check = "mh_ghost_check",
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
    outer: roemer_core::hydro::mhd::OuterPotential,
}

/// Arrays that a box needs only while it steps ([`FBox::work`]).
const LENT: usize = 5;

/// What box of `points` and `cells` needs of each of [`FBox::work`] (1: nothing).
fn work_lengths(points: usize, cells: usize, evolving: bool, field: bool, table: bool) -> [usize; LENT] {
    let on = |b: bool, len: usize| if b { len } else { 1 };
    let (z, u, m, y) = (on(evolving, Z4C_FIELDS * points), 5 * cells, on(field, 4 * points), on(table, cells));
    [z, z, u, m, y]
}

/// Work arrays shared by all boxes (sized for the largest), and the fluid's parameters.
struct Work {
    /// The rates of the fluid, the face fluxes, the vertex quantities, the stress-energy of the cells and of the points (one value on a fixed
    /// spacetime), D and ρ.
    k: CudaSlice<f64>,
    faces: CudaSlice<f64>,
    vert: CudaSlice<f64>,
    cs: CudaSlice<f64>,
    stress: CudaSlice<f64>,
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
    /// Lent to the box that steps ([`FBox::work`]), and that box; with RAM expansion the pool lends instead and these stay placeholders.
    lent: [CudaSlice<f64>; LENT],
    lent_to: Option<(usize, usize)>,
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
    /// The cells of the current coarse step that fell back in the prolongation, and those of them with the parent's value
    /// (`FluidBudget::fell_back`, `parents_value`).
    fallen: CudaSlice<i32>,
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
    /// With RAM expansion (`[device] ram_expansion = true`): the tiers and the pool (None without RAM expansion).
    tiers: Option<Tiers>,
    /// The list of its step, as long as the boxes and the physics stay.
    list: Option<Plan>,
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
    /// The spacetime, field-major (None: Cowling).
    z: Option<CudaSlice<f64>>,
    u: CudaSlice<f64>,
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

/// v = a·x + b·v + c·k over `v`'s values (`fc_combine`, the TVD RK3 combinations): [`matter::mean`] of the values before the step (x), those of the
/// stage (v) and its rates (k).
fn combine(s: &Arc<device::CudaStream>, f: &CudaFunction, v: &mut CudaSlice<f64>, x: &CudaSlice<f64>, k: &CudaSlice<f64>, (a, b, c): (f64, f64, f64), len: usize) -> Result<(), String> {
    let l = len as i64;
    let mut kb = s.launch_builder(f);
    kb.arg(v).arg(x).arg(&a).arg(&b).arg(k).arg(&c).arg(&l);
    unsafe { kb.launch(blocks(len)) }.map(|_| ()).map_err(err)
}

/// The cube of `m` places per side from `first` on out of `from` (`n` per side), `nf` fields of `nv` values per place (`fc_cut`).
#[allow(clippy::too_many_arguments)]
fn take_cut(s: &Arc<device::CudaStream>, f: &CudaFunction, out: &mut CudaSlice<f64>, from: &CudaSlice<f64>, (n, m, first, nf, nv): (usize, usize, [usize; 3], usize, usize)) -> Result<(), String> {
    let threads = nf * nv * m * m * m;
    let ([x, y, z], [n, m, nf, nv]) = (first.map(|v| v as i32), [n, m, nf, nv].map(|v| v as i32));
    let mut kb = s.launch_builder(f);
    kb.arg(out).arg(from).arg(&n).arg(&m).arg(&x).arg(&y).arg(&z).arg(&nf).arg(&nv);
    unsafe { kb.launch(blocks(threads)) }.map(|_| ()).map_err(err)
}

/// `fc_fold_failure` after a recovery launch: its lowest failing cell becomes the step's unless an earlier launch
/// failed, so the reported cell does not depend on the order the card runs the threads in.
fn fold_failure(s: &Arc<device::CudaStream>, f: &CudaFunction, flag: &mut CudaSlice<i32>) -> Result<(), String> {
    let mut kb = s.launch_builder(f);
    kb.arg(flag);
    unsafe { kb.launch(blocks(1)) }.map(|_| ()).map_err(err)
}

/// The metric at the points of a box (`VMetric`) from the vertex quantities: `CellFluid::vmetric_from`.
fn vertex_metric(s: &Arc<device::CudaStream>, f: &CudaFunction, vert: &CudaSlice<f64>, n: usize, vm: &mut CudaSlice<f64>) -> Result<(), String> {
    let ni = n as i32;
    let mut b = s.launch_builder(f);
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
    b.arg(&*vert).arg(&mut *met).arg(&nci);
    unsafe { b.launch(blocks((n - 1).pow(3))) }.map_err(err)?;
    if let Some(fk) = &k.fourth {
        let mut b = s.launch_builder(&fk.metric);
        b.arg(&*vert).arg(met).arg(&nci);
        unsafe { b.launch(blocks((n - 1).pow(3))) }.map_err(err)?;
    }
    Ok(())
}

/// The stress-energy at the points of box `b` (into `stress`) from that of its cells (`cs`): `CellFluid::cells_to_points`.
fn stress_at_points(s: &Arc<device::CudaStream>, k: &Kernels, b: &FBox, cs: &CudaSlice<f64>, stress: &mut CudaSlice<f64>, fp: &CudaSlice<f64>) -> Result<(), String> {
    let (nc, h, [ox, oy, oz]) = (b.nc as i32, b.h, b.origin);
    let mut kb = s.launch_builder(&k.stress_points);
    kb.arg(cs).arg(&mut *stress).arg(&nc);
    unsafe { kb.launch(blocks(b.points())) }.map_err(err)?;
    if let Some(fk) = &k.fourth {
        let mut kb = s.launch_builder(&fk.stress);
        kb.arg(cs).arg(stress).arg(&b.q).arg(&nc).arg(&h).arg(&ox).arg(&oy).arg(&oz).arg(fp);
        unsafe { kb.launch(blocks(b.points())) }.map_err(err)?;
    }
    Ok(())
}

impl GpuFluidTree {
    /// The state of `ft` (every box's spacetime, time history and fluid, its flags and parameters) on the GPU, without RAM expansion.
    pub fn new(ft: &FluidTree) -> roemer_core::Result<Self> {
        Self::new_s(ft).map_err(roemer_core::Error::device)
    }

    fn new_s(ft: &FluidTree) -> Result<Self, String> {
        Self::with_memory(ft, GpuMemory::default())
    }

    /// What `ft` evolves, for its memory ([`residency::fluid_box`]).
    fn physics(ft: &FluidTree) -> FluidPhysics {
        let f0 = &ft.fluids[0][0];
        FluidPhysics { cowling: ft.cowling, reflux: ft.reflux, mhd: f0.mhd.is_some(), table: f0.eos.is_tabulated(), leakage: ft.leakage.is_some(), m1: ft.m1.is_some(), fourth: f0.coupling == Coupling::FourthOrder }
    }

    /// The layout of `ft` for its memory (per box its points per side and its parent).
    fn layout(ft: &FluidTree) -> residency::Layout {
        ft.tree.levels.iter().map(|lv| lv.iter().map(|nd| (nd.grid.n(), nd.parent)).collect()).collect()
    }

    /// The state of `ft` on the GPU, with RAM expansion when `mem` asks for it ([`crate::tiers`]): the work arrays pooled, and
    /// the coarse boxes in pinned host memory when the tree does not fit the budget.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn with_memory(ft: &FluidTree, mem: GpuMemory) -> Result<Self, String> {
        let f0 = &ft.fluids[0][0];
        let g0 = &ft.tree.levels[0][0].grid;
        // the root's spacetime first: the Z4c kernels are compiled once, the other boxes are
        // its siblings on its stream
        let (gpu, root_space) = if ft.cowling {
            (Gpu::new()?, None)
        } else {
            let mut z = GpuZ4c::of_star(g0.n(), g0.h(), g0.raw(), Storage::StateOnly)?;
            z.set_radpower(g0.radpower())?;
            (Gpu { ctx: z.gpu.ctx.clone(), stream: z.gpu.stream.clone() }, Some(z))
        };
        let magnetised = f0.mhd.is_some();
        let fourth = f0.coupling == Coupling::FourthOrder;
        let src = tree_source(magnetised, f0.coupling);
        let mhd_names: &[&str] = if magnetised { MhdKernels::NAMES } else { &[] };
        let fourth_names: &[&str] = if fourth { FourthKernels::NAMES } else { &[] };
        let points: &[&str] = if magnetised || fourth { &["mh_vmetric"] } else { &[] };
        let all_names: Vec<&str> = Kernels::NAMES.iter().chain(mhd_names).chain(fourth_names).chain(points).copied().collect();
        // each kernel by its name in the one list of `kernel_set!` (try/grmhd-m1's merge had collided two
        // hand-numbered slots)
        let f = gpu.load_named(&src, &all_names)?;
        let mhd = if magnetised { Some(MhdKernels::load(&f)?) } else { None };
        let fourth = if fourth { Some(FourthKernels::load(&f)?) } else { None };
        let points = if points.is_empty() { None } else { Some(f.get(points[0])?) };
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
        let k = Kernels::load(&f, band, mhd, points, fourth)?;
        crate::eos::set_eos(&gpu, &k.eos_set, &f0.eos)?;
        let table = crate::eos::set_table(&gpu, &k.eos_set_table, &f0.eos)?;
        let s = gpu.stream.clone();
        let w = Work {
            k: s.alloc_zeros::<f64>(1).map_err(err)?,
            faces: s.alloc_zeros::<f64>(1).map_err(err)?,
            vert: s.alloc_zeros::<f64>(1).map_err(err)?,
            cs: s.alloc_zeros::<f64>(1).map_err(err)?,
            stress: s.alloc_zeros::<f64>(1).map_err(err)?,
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
                    outer: m.outer,
                }),
                None => None,
            },
            lent: (0..LENT).map(|_| s.alloc_zeros::<f64>(1).map_err(err)).collect::<Result<Vec<_>, _>>()?.try_into().ok().expect("as many as asked for"),
            lent_to: None,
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
            Some((m, prm)) => Some((crate::m1::upload_params(&gpu, prm)?, (m.closure == roemer_core::hydro::m1::ClosureKind::Eddington) as i32)),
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
            fallen: s.alloc_zeros::<i32>(2).map_err(err)?,
            #[cfg(test)]
            fail_ring_copies: false,
            tab: f0.eos.is_tabulated(),
            prolong_mode: match f0.prolongation {
                roemer_core::hydro::fluid_cells::Prolongation::Minmod => 0,
                roemer_core::hydro::fluid_cells::Prolongation::Mc => 1,
            },
            _table: table,
            leak,
            m1,
            m1_left: s.alloc_zeros::<f64>(5).map_err(err)?,
            m1_fallbacks: s.alloc_zeros::<i32>(2).map_err(err)?,
            tiers: None,
            list: None,
        };
        let (bytes, shared) = residency::fluid_bytes(&Self::layout(ft), &Self::physics(ft));
        me.tiers = tiers::decide(&me.gpu, &mem, &bytes, shared)?;
        let root = me.alloc_box(ft, 0, 0, root_space)?;
        me.boxes.push(vec![root]);
        me.adopt(0, 0)?;
        me.upload_from(ft)?;
        Ok(me)
    }

    /// What the tiers did so far (None without RAM expansion).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn tier_stats(&self) -> Option<TierStats> {
        self.tiers.as_ref().map(|t| t.stats)
    }

    /// The plan of RAM expansion for the current layout (None without RAM expansion).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn plan(&self) -> Option<&residency::Plan> {
        self.tiers.as_ref().map(|t| &t.plan)
    }

    /// For the run's log: the plan, and with `traffic` what was streamed so far (None without RAM expansion).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn memory_report(&self, traffic: bool) -> Option<String> {
        let t = self.tiers.as_ref()?;
        let gb = |b: u64| b as f64 / 1e9;
        let mut s = t.plan.describe();
        if traffic {
            let st = &t.stats;
            s += &format!(
                "; streamed {:.2} GB to the card and {:.2} GB back, {:.2} GB written to host memory in all; the pool's peak {:.2} GB of its limit {:.2} GB",
                gb(st.to_device),
                gb(st.to_host),
                gb(st.host_writes()),
                gb(st.peak),
                gb(st.limit)
            );
        }
        Some(s)
    }

    /// With RAM expansion: a box just made hands its buffers to the pool's accounting. Its work arrays go back to the pool
    /// (lent again for its steps) with placeholders in their place, its windows get placeholders, and its persistent
    /// slots go back to the pool too (the plan then brings them onto the card for a box that stays there, `apply_plan`,
    /// and the upload that follows writes them), so the boxes made in a row never hold the card at once.
    fn adopt(&mut self, l: usize, i: usize) -> Result<(), String> {
        let Some(t) = self.tiers.as_mut() else { return Ok(()) };
        let b = &mut self.boxes[l][i];
        for f in b.window_fields() {
            if f.is_none() {
                *f = Some(t.placeholder()?);
            }
        }
        for k in 0..SLOTS {
            if b.slots[k].len == 0 {
                continue;
            }
            let mut s = std::mem::replace(&mut b.slots[k], Slot::on_card(0, Kind::Window));
            let f = b.field(k);
            let r = if f.len() == s.len {
                // a buffer made for the whole run (the spacetime of a sibling): to the pool
                t.adopt(s.len);
                t.discard(f, &mut s, false)
            } else {
                s.on_device = false;
                s.forget();
                Ok(())
            };
            b.slots[k] = s;
            r?;
        }
        // the buffers given back beyond the pool's limit are freed now, before the next box is made
        t.trim(0);
        Ok(())
    }

    /// With RAM expansion: bring the slots of box (l, i) onto the card for the accesses listed (empty slots skipped).
    fn bring(&mut self, l: usize, i: usize, list: &[(usize, Access)]) -> Result<(), String> {
        let Some(t) = self.tiers.as_mut() else { return Ok(()) };
        let b = &mut self.boxes[l][i];
        for &(k, a) in list {
            if b.slots[k].len > 0 {
                let mut s = std::mem::replace(&mut b.slots[k], Slot::on_card(0, Kind::Window));
                let r = t.bring(b.field(k), &mut s, a);
                b.slots[k] = s;
                r?;
            }
        }
        Ok(())
    }

    /// With RAM expansion: after an operation, a box off the card gives its slots back (changed values to the host).
    fn release(&mut self, l: usize, i: usize) -> Result<(), String> {
        let Some(t) = self.tiers.as_mut() else { return Ok(()) };
        let b = &mut self.boxes[l][i];
        let resident = b.resident;
        for k in 0..SLOTS {
            if b.slots[k].len > 0 && b.slots[k].on_device {
                let mut s = std::mem::replace(&mut b.slots[k], Slot::on_card(0, Kind::Window));
                let r = t.park(b.field(k), &mut s, resident);
                b.slots[k] = s;
                r?;
            }
        }
        Ok(())
    }

    /// With RAM expansion: the end of the life of slots `ks` of box (l, i) (a window closes; values about to be replaced).
    fn discard(&mut self, l: usize, i: usize, ks: &[usize]) -> Result<(), String> {
        let Some(t) = self.tiers.as_mut() else { return Ok(()) };
        let b = &mut self.boxes[l][i];
        let resident = b.resident;
        for &k in ks {
            if b.slots[k].len > 0 {
                let mut s = std::mem::replace(&mut b.slots[k], Slot::on_card(0, Kind::Window));
                let r = t.discard(b.field(k), &mut s, resident);
                b.slots[k] = s;
                r?;
            }
        }
        Ok(())
    }

    /// The work arrays of box (l, i)'s step: from the pool with RAM expansion, else the one set there is, by an exchange of handles.
    fn lend_work(&mut self, l: usize, i: usize) -> Result<(), String> {
        let b = &mut self.boxes[l][i];
        let Some(t) = self.tiers.as_mut() else {
            // (after a step that stopped halfway another box may still have them)
            self.take_back_work();
            self.exchange_work(l, i);
            self.w.lent_to = Some((l, i));
            return Ok(());
        };
        let (points, cells) = (b.points(), b.cells());
        let lengths = work_lengths(points, cells, b.space.is_some(), b.mag.is_some(), self.tab);
        for (f, len) in b.work().into_iter().zip(lengths).filter(|(_, len)| *len > 1) {
            t.lend(f.expect("an array of the run's physics"), len)?;
        }
        if self.leak.is_some() {
            t.lend(&mut b.tau2, 6 * cells)?;
        }
        Ok(())
    }

    /// The work arrays of box (l, i)'s step go back.
    fn return_work(&mut self, l: usize, i: usize) -> Result<(), String> {
        let Some(t) = self.tiers.as_mut() else {
            self.take_back_work();
            return Ok(());
        };
        let b = &mut self.boxes[l][i];
        for f in b.work().into_iter().flatten().filter(|f| f.len() > 1) {
            t.take_back(f)?;
        }
        if self.leak.is_some() {
            t.take_back(&mut b.tau2)?;
        }
        Ok(())
    }

    /// The one set of work arrays back from the box that has it, if any.
    fn take_back_work(&mut self) {
        if let Some((l, i)) = self.w.lent_to.take() {
            self.exchange_work(l, i);
        }
    }

    fn exchange_work(&mut self, l: usize, i: usize) {
        for (f, own) in self.boxes[l][i].work().into_iter().zip(&mut self.w.lent) {
            if let Some(f) = f {
                std::mem::swap(f, own);
            }
        }
    }

    /// With RAM expansion: the plan for `ft`'s layout. Every persistent slot goes back to the pool and comes onto the card
    /// again for a box that stays there (its values are replaced by the upload that follows).
    fn apply_plan(&mut self, ft: &FluidTree) -> Result<(), String> {
        let Some(t) = self.tiers.as_mut() else { return Ok(()) };
        let (bytes, shared) = residency::fluid_bytes(&Self::layout(ft), &Self::physics(ft));
        let plan = residency::plan(&bytes, shared, t.plan.budget);
        t.replan(plan, tiers::fixed_bytes(&bytes, shared));
        // the boxes leaving the card first, so that those coming onto it find room
        for pass in [false, true] {
            for l in 0..self.boxes.len() {
                for i in 0..self.boxes[l].len() {
                    let resident = t.resident(l, i);
                    if resident != pass {
                        continue;
                    }
                    let b = &mut self.boxes[l][i];
                    b.resident = resident;
                    for k in 0..SLOTS {
                        if b.slots[k].len == 0 || b.slots[k].kind != Kind::Persistent {
                            continue;
                        }
                        let mut s = std::mem::replace(&mut b.slots[k], Slot::on_card(0, Kind::Window));
                        let f = b.field(k);
                        let r = t.discard(f, &mut s, false).and_then(|_| if resident { t.bring(f, &mut s, Write).map(|_| s.forget()) } else { Ok(()) });
                        b.slots[k] = s;
                        r?;
                    }
                }
            }
        }
        Ok(())
    }

    /// With RAM expansion: the boxes of level l give their buffers back to the pool (they are about to go).
    fn drop_level(&mut self, l: usize) -> Result<(), String> {
        let Some(t) = self.tiers.as_mut() else { return Ok(()) };
        for b in self.boxes[l].iter_mut() {
            for k in 0..SLOTS {
                if b.slots[k].len > 0 && b.slots[k].on_device {
                    let mut s = std::mem::replace(&mut b.slots[k], Slot::on_card(0, Kind::Window));
                    let r = t.discard(b.field(k), &mut s, false);
                    b.slots[k] = s;
                    r?;
                }
            }
        }
        Ok(())
    }

    /// Replace slot k of box (l, i) by `data` (on the card or in host memory); returns the bytes written to the host.
    fn write_slot(&mut self, l: usize, i: usize, k: usize, data: &[f64]) -> Result<u64, String> {
        let gpu = Gpu { ctx: self.gpu.ctx.clone(), stream: self.gpu.stream.clone() };
        let b = &mut self.boxes[l][i];
        if b.slots.is_empty() {
            gpu.stream.memcpy_htod(data, b.field(k)).map_err(err)?;
            return Ok(0);
        }
        let mut s = std::mem::replace(&mut b.slots[k], Slot::on_card(0, Kind::Window));
        let r = s.write(&gpu, b.field(k), data);
        b.slots[k] = s;
        r
    }

    /// The arrays of the fluid's state in this run.
    fn kept(&self) -> Vec<Kept> {
        FluidPhysics { mhd: self.k.mhd.is_some(), table: self.tab, leakage: self.leak.is_some(), m1: self.m1.is_some(), ..Default::default() }.kept()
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
        // with RAM expansion: every slot's buffer and the work arrays only placeholders of one value (brought, lent or
        // written when used; `adopt`)
        let small = self.tiers.is_some();
        let alloc = |len: usize| s.alloc_zeros::<f64>(if small { 1 } else { len }).map_err(err);
        // (what a box has only while it steps)
        let lent = || s.alloc_zeros::<f64>(1).map_err(err);
        // what it keeps of its parent, each before and after the parent's step
        let (cp, cc, cn) = (residency::cut_points(n).pow(3), residency::cut_cells(n).pow(3), (residency::cut_cells(n) + 1).pow(3));
        // and the sums of the fluxes at its faces: the parent's own, and its own
        let (own, up) = residency::sums_of_faces(n);
        let of_parent = |on: bool, len: usize| if on && l > 0 { alloc(len).map(Some) } else { Ok(None) };
        let space = if self.cowling {
            None
        } else {
            let z = match space {
                Some(z) => z,
                None => self.boxes[0][0].space.as_ref().unwrap().z.sibling(n, nd.grid.h(), nd.grid.raw(), Storage::StateOnly)?,
            };
            let of = || of_parent(true, Z4C_FIELDS * cp);
            Some(Space { z, z0: lent()?, old: of()?, new: of()?, older: of()?, has_older: false, stencil: None })
        };
        let slots = if small {
            let (sp, mhd, tab, m1) = (!self.cowling, self.k.mhd.is_some(), self.tab, self.m1.is_some());
            let (refined, reflux) = (l > 0, self.reflux);
            let (p, c) = (n * n * n, cells);
            let on = |b: bool, len: usize| if b { len } else { 0 };
            let metric = if self.cowling { Kind::Persistent } else { Kind::Window };
            let mut lens = [0usize; SLOTS];
            lens[ZU] = on(sp, Z4C_FIELDS * p);
            lens[ZOLDER] = on(sp && refined, Z4C_FIELDS * cp);
            for k in self.kept() {
                lens[slot_of(k)] = k.values(n);
            }
            lens[MET] = MSZ * c;
            lens[VM] = on(self.k.points.is_some(), VMSZ * p);
            for (old, new, len) in [(ZOLD, ZNEW, on(sp, Z4C_FIELDS * cp)), (UOLD, UNEW, 5 * cc), (MOLD, MNEW, on(mhd, 4 * cn)), (YOLD, YNEW, on(tab, cc)), (RADOLD, RADNEW, on(m1, 15 * cc))] {
                (lens[old], lens[new]) = (on(refined, len), on(refined, len));
            }
            for ((k_own, k_up, nv), there) in SUMS.into_iter().zip([true, tab, m1]) {
                (lens[k_own], lens[k_up]) = (on(reflux && refined && there, nv * own), on(reflux && refined && there, nv * up));
            }
            (0..SLOTS).map(|k| Slot::on_card(lens[k], if k < ZOLD && !matches!(k, MET | VM) { Kind::Persistent } else if matches!(k, MET | VM) { metric } else { Kind::Window })).collect()
        } else {
            Vec::new()
        };
        Ok(FBox {
            n,
            nc,
            h: nd.grid.h(),
            origin: nd.origin,
            parent: nd.parent,
            off: [0; 3],
            m: 0,
            cut: Cut::default(),
            before: Pinned::empty(),
            before_on: false,
            held: 0,
            ghost: ft.fluids[l][i].ghost(),
            cov: s.alloc_zeros::<i32>(cells).map_err(err)?,
            comp: s.alloc_zeros::<i32>(cells).map_err(err)?,
            acc: FluidBudget::default(),
            zero_first: None,
            space,
            u: alloc(5 * cells)?,
            q: alloc(5 * cells)?,
            met: alloc(MSZ * cells)?,
            u0: lent()?,
            u_old: of_parent(true, 5 * cc)?,
            u_new: of_parent(true, 5 * cc)?,
            own: of_parent(self.reflux, 5 * own)?,
            up: of_parent(self.reflux, 5 * up)?,
            own_on: false,
            up_on: false,
            mag: if self.k.mhd.is_some() {
                let nv = 4 * n * n * n;
                Some(MagBox { mag: alloc(nv)?, m0: lent()?, m_old: of_parent(true, 4 * cn)?, m_new: of_parent(true, 4 * cn)? })
            } else {
                None
            },
            vm: if self.k.points.is_some() { Some(alloc(VMSZ * n * n * n)?) } else { None },
            dye: alloc(yl)?,
            ye: alloc(yl)?,
            lt: alloc(yl)?,
            y0: lent()?,
            y_old: of_parent(self.tab, cc)?,
            y_new: of_parent(self.tab, cc)?,
            own_ye: of_parent(self.reflux && self.tab, own)?,
            up_ye: of_parent(self.reflux && self.tab, up)?,
            tau: alloc(tl)?,
            tau2: alloc(tl)?,
            rad: alloc(15 * rl)?,
            chi: alloc(3 * rl)?,
            rad_old: of_parent(self.m1.is_some(), 15 * cc)?,
            rad_new: of_parent(self.m1.is_some(), 15 * cc)?,
            own_rad: of_parent(self.reflux && self.m1.is_some(), 15 * own)?,
            up_rad: of_parent(self.reflux && self.m1.is_some(), 15 * up)?,
            slots,
            resident: true,
        })
    }

    /// Replace the GPU state by `ft`'s: every box's spacetime and time history, fluid, the time and the layout
    /// (the boxes of a level whose layout changed are made anew), the excision; the cells' metric from the
    /// spacetime (in a Cowling run the one the processor holds; otherwise it is recomputed before it is used).
    pub fn upload_from(&mut self, ft: &FluidTree) -> roemer_core::Result<()> {
        self.upload_from_s(ft).map_err(roemer_core::Error::device)
    }

    fn upload_from_s(&mut self, ft: &FluidTree) -> Result<(), String> {
        // boxes about to be rebuilt may own host copies that a copy still uses (pinned copies are asynchronous)
        self.gpu.stream.synchronize().map_err(err)?;
        self.take_back_work();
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
                // with RAM expansion the old boxes go first (their buffers back to the pool), so both are never on the card
                if l < self.boxes.len() {
                    self.drop_level(l)?;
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
        let (mut max_pts, mut max_cells, mut max_nc) = (0, 0, 0);
        for l in 0..self.boxes.len() {
            for i in 0..self.boxes[l].len() {
                let nd = &ft.tree.levels[l][i];
                let fl = &ft.fluids[l][i];
                assert_eq!(fl.nc, self.boxes[l][i].nc, "box ({l}, {i}): the fluid's cells differ from the grid's");
                let (off, m) = if l > 0 { (cell_offset(&ft.fluids[l - 1][nd.parent], fl), (fl.nc - 2 * fl.ghost()) / 2) } else { ([0; 3], 0) };
                let mut cut = if l > 0 { Cut::new(nd.grid.n(), off) } else { Cut::default() };
                let stencil = if l > 0 && !self.cowling {
                    let p = &self.boxes[l - 1][nd.parent];
                    let whose = |e: String| format!("level {l} box {i}: {e}");
                    let (mut base, weights) = stencil_values(nd.grid.n(), nd.grid.h(), nd.origin, p.n, p.h, p.origin, false, Default::default()).map_err(whose)?;
                    cut.shift(&mut base, p.n).map_err(whose)?;
                    Some((s.clone_htod(&base).map_err(err)?, s.clone_htod(&weights).map_err(err)?))
                } else {
                    None
                };
                let b = &mut self.boxes[l][i];
                b.origin = nd.origin;
                b.parent = nd.parent;
                b.off = off;
                b.m = m;
                b.cut = cut;
                b.before_on = false;
                b.ghost = fl.ghost();
                if let Some(sp) = b.space.as_mut() {
                    sp.stencil = stencil;
                }
                let b = &mut self.boxes[l][i];
                let mask = ft.covered_mask(l, i);
                let cov: Vec<i32> = if mask.is_empty() { vec![0; b.cells()] } else { mask.iter().map(|&c| c as i32).collect() };
                s.memcpy_htod(&cov, &mut b.cov).map_err(err)?;
                let comp: Vec<i32> = ft.composite_mask(l, i).iter().map(|&c| c as i32).collect();
                s.memcpy_htod(&comp, &mut b.comp).map_err(err)?;
                b.acc = FluidBudget::default();
                b.zero_first = None;
                for k in self.kept() {
                    let v = fl.kept(k);
                    if v.len() != k.values(nd.grid.n()) {
                        return Err(format!("box ({l}, {i}): the fluid has no {} (FluidTree::enable_leakage, enable_m1)", k.section()));
                    }
                    uploaded += self.write_slot(l, i, slot_of(k), v)?;
                }
                let b = &mut self.boxes[l][i];
                b.own_on = false;
                b.up_on = false;
                max_pts = max_pts.max(b.points());
                max_cells = max_cells.max(b.cells());
                max_nc = max_nc.max(b.nc);
                match b.space.is_some() {
                    true => {
                        if self.tiers.is_none() {
                            b.space.as_mut().unwrap().z.upload_state(nd.grid.raw())?;
                        } else {
                            uploaded += self.write_slot(l, i, ZU, &to_field_major(nd.grid.raw(), Z4C_FIELDS))?;
                        }
                        let older = ft.tree.older(l, i);
                        if let Some(o) = older {
                            // the part that its band reads onto the card; the whole, once for all its parent's boxes, for the next download
                            let gpu = Gpu { ctx: self.gpu.ctx.clone(), stream: s.clone() };
                            let p = &mut self.boxes[l - 1][nd.parent];
                            if !p.before_on {
                                p.room_before(&gpu)?.copy_from_slice(&to_field_major(o, Z4C_FIELDS));
                                p.before_on = true;
                            }
                            let part = cut.of_points(o, Z4C_FIELDS, p.n);
                            uploaded += self.write_slot(l, i, ZOLDER, &part)?;
                        } else if let Some(slot) = self.boxes[l][i].slots.get_mut(ZOLDER) {
                            slot.forget();
                        }
                        self.boxes[l][i].space.as_mut().unwrap().has_older = older.is_some();
                    }
                    false => {
                        // Cowling: the cells' metric of the fixed spacetime, computed once (as the processor's)
                        self.bring(l, i, &[(MET, Write), (VM, Write)])?;
                        let b = &mut self.boxes[l][i];
                        let zu = s.clone_htod(&to_field_major(nd.grid.raw(), Z4C_FIELDS)).map_err(err)?;
                        let mut vert = s.alloc_zeros::<f64>(VSZ * b.points()).map_err(err)?;
                        cell_metric(&s, &self.k, &mut vert, &zu, b.n, b.h, &mut b.met)?;
                        if let (Some(f), Some(vm)) = (self.k.points.as_ref(), b.vm.as_mut()) {
                            vertex_metric(&s, f, &vert, b.n, vm)?;
                        }
                        if let Some(t) = self.tiers.as_ref() {
                            // computed from the processor's data: counted as uploaded, not as streamed
                            let before = t.stats.to_host;
                            self.release(l, i)?;
                            let t = self.tiers.as_mut().unwrap();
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
        let yc = if self.tab { max_cells } else { 1 };
        let kc = if self.leak.is_some() { 6 * max_cells } else { 1 };
        let mc = if self.m1.is_some() { max_cells } else { 1 };
        let lengths = match self.tiers {
            Some(_) => [1; LENT],
            None => work_lengths(max_pts, max_cells, !self.cowling, w.mhd.is_some(), self.tab),
        };
        for (buf, len) in [
            (&mut w.k, 5 * max_cells),
            (&mut w.faces, 15 * max_cells),
            (&mut w.vert, VSZ * max_pts),
            (&mut w.cs, STRESS * max_cells),
            (&mut w.stress, if self.cowling { 1 } else { STRESS * max_pts }),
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
        ]
        .into_iter()
        .chain(w.lent.iter_mut().zip(lengths))
        {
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
    pub fn download_into(&self, ft: &mut FluidTree) -> roemer_core::Result<()> {
        self.download_into_s(ft).map_err(roemer_core::Error::device)
    }

    fn download_into_s(&self, ft: &mut FluidTree) -> Result<(), String> {
        let s = self.stream();
        // (the states of `FBox::before` may still be on their way)
        s.synchronize().map_err(err)?;
        for (l, level) in self.boxes.iter().enumerate() {
            for (i, b) in level.iter().enumerate() {
                assert_eq!((ft.tree.levels[l][i].grid.n(), ft.tree.levels[l][i].origin), (b.n, b.origin), "box ({l}, {i}): the layouts differ");
                if let Some(sp) = &b.space {
                    let raw = ft.tree.levels[l][i].grid.raw_mut();
                    if b.slots.is_empty() {
                        sp.z.download_state(raw)?;
                    } else {
                        raw.copy_from_slice(&to_point_major(&b.read(&self.gpu, ZU)?, Z4C_FIELDS));
                    }
                    // (after a step that stopped halfway there is none)
                    let parent = (l > 0 && sp.has_older).then(|| &self.boxes[l - 1][b.parent]).filter(|p| p.before_on);
                    let older = parent.map(|p| to_point_major(p.before.as_ref(), Z4C_FIELDS));
                    ft.tree.set_older(l, i, older);
                } else if l > 0 {
                    // Cowling: the processor drops the time history at every step
                    ft.tree.set_older(l, i, None);
                }
                let f = &mut ft.fluids[l][i];
                for k in self.kept() {
                    f.make_room(k);
                    f.kept_mut(k).copy_from_slice(&b.read(&self.gpu, slot_of(k))?);
                }
                f.excised = self.excised;
                // the cells' metric and field of this state, for the processor's observers of the neutrinos and of the
                // magnetic field (the same operations as the GPU's, so the same bits)
                if (self.leak.is_some() || self.m1.is_some() || b.mag.is_some()) && b.space.is_some() {
                    f.refresh_metric(&ft.tree.levels[l][i].grid);
                }
                if b.mag.is_some() {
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
    pub fn download_density(&mut self, ft: &mut FluidTree) -> roemer_core::Result<()> {
        self.download_density_s(ft).map_err(roemer_core::Error::device)
    }

    fn download_density_s(&mut self, ft: &mut FluidTree) -> Result<(), String> {
        let s = self.stream();
        for (l, level) in self.boxes.iter().enumerate() {
            for (i, b) in level.iter().enumerate() {
                let nc = b.cells();
                if b.slots.get(FU).is_some_and(|sl| !sl.on_device) {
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
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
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

    /// The ring's states, downloaded (oldest first; no primitives).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn failure_ring(&self) -> Result<Vec<roemer_core::hydro::failure::BoxState>, String> {
        let s = self.stream();
        let mut v = Vec::new();
        for e in &self.ring {
            let z = match &e.z {
                Some(z) => to_point_major(&s.clone_dtoh(z).map_err(err)?, Z4C_FIELDS),
                None => vec![f64::NAN; Z4C_FIELDS * e.n * e.n * e.n],
            };
            let u = chunk(&s.clone_dtoh(&e.u).map_err(err)?);
            v.push(roemer_core::hydro::failure::BoxState { level: e.l, index: e.i, t: e.t, origin: e.origin, h: e.h, n: e.n, z, nc: e.nc, u, q: Vec::new() });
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
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn budget(&self) -> FluidBudget {
        self.budget.clone()
    }

    /// One step of the coarsest level by `dt` (level l takes 2^l steps), as `FluidTree::step` (a failure in a box
    /// names it: `roemer_core::Error::in_box`).
    pub fn step(&mut self, dt: f64) -> roemer_core::Result<()> {
        self.ring_steps = vec![0; self.boxes.last().map_or(0, |l| l.len())];
        self.boxes.iter_mut().flatten().for_each(|b| (b.held, b.before_on) = (0, false));
        self.step_by_list(dt)?;
        // the boxes' budgets into the run's, in (level, index) order (FluidTree's collect_budget)
        let t = self.t;
        for b in self.boxes.iter_mut().flatten() {
            let mut acc = std::mem::take(&mut b.acc);
            acc.first_zero_flux = b.zero_first.take().map(|k| {
                let n3 = b.cells();
                let x = roemer_core::hydro::fluid_budget::face_centre(b.nc, b.h, b.origin, k / n3, k % n3);
                [t, x[0], x[1], x[2]]
            });
            self.budget.add(&acc);
        }
        if self.prolong_mode == 1 {
            let n = self.stream().clone_dtoh(&self.fallen).map_err(err)?;
            if n[0] != 0 {
                self.budget.fell_back += n[0] as u32 as u64;
                self.budget.parents_value += n[1] as u32 as u64;
                self.stream().memset_zeros(&mut self.fallen).map_err(err)?;
            }
        }
        self.t += dt;
        Ok(())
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
            let u = s.clone_dtoh(&b.u.slice(5 * p..5 * p + 5)).map_err(err)?;
            let m = s.clone_dtoh(&b.met.slice(MSZ * p..MSZ * p + MSZ)).map_err(err)?;
            return Err(failure(l, i, c, nc, b.h, b.origin, &u, &m));
        }
        Ok(())
    }

    /// The stage rates of box (l, i), as `FluidTree`'s `rates`, on the cells' metric as it is: the primitives (into q), the face fluxes (into the shared `faces`), the fluid's rates (into the
    /// shared `k`); unless Cowling the stress-energy (into the shared `stress`) and Z4c's right-hand side (into z.r; on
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
        if let Some(vm) = b.vm.as_ref().filter(|_| k.fourth.is_some()) {
            kb.arg(vm);
        }
        unsafe { kb.launch(blocks(3 * cells)) }.map_err(err)?;
        let mut kb = s.launch_builder(&k.rhs);
        kb.arg(&b.u).arg(&b.q).arg(&b.met).arg(&w.faces).arg(&mut w.k).arg(&nc).arg(&h).arg(&gamma).arg(&ghost);
        kb.arg(&b.ye).arg(&b.lt).arg(&w.faces_ye).arg(&mut w.kye).arg(&tab);
        unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
        if b.space.is_some() {
            let mut kb = s.launch_builder(&k.stress_cells);
            kb.arg(&b.q).arg(&b.met).arg(&mut w.cs).arg(&nc).arg(&gamma).arg(&b.ye).arg(&b.lt).arg(&tab);
            unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
            if self.m1.is_some() {
                // the neutrinos' stress-energy (CellFluid::stress_energy_points with M1)
                let mut kb = s.launch_builder(&k.m1_stress_add);
                kb.arg(&b.rad).arg(&b.chi).arg(&b.q).arg(&b.met).arg(&mut w.cs).arg(&nc);
                unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
            }
            stress_at_points(&s, k, b, &w.cs, &mut w.stress, &w.fp)?;
            let sp = b.space.as_mut().unwrap();
            if l == 0 {
                sp.z.rhs_of_star(&self.params, self.eps_ko, &w.stress)?;
            } else {
                sp.z.rhs_interior_of_star(&self.params, self.eps_ko, &w.stress)?;
            }
        }
        Ok(())
    }

    /// `rates` with the magnetic field, as `CellFluid::rhs_mhd`, on the cells' and the points' metric as they are: the face and cell fields of the stage's magnetic state, the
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
        if let Some(vm) = b.vm.as_ref().filter(|_| k.fourth.is_some()) {
            kb.arg(vm);
        }
        unsafe { kb.launch(blocks(3 * cells)) }.map_err(err)?;
        let mut kb = s.launch_builder(&mk.rhs);
        kb.arg(&b.u).arg(&b.q).arg(&b.met).arg(&mw.bc).arg(&w.faces).arg(&mut w.k).arg(&nc).arg(&h).arg(&gamma).arg(&ghost);
        kb.arg(&b.ye).arg(&b.lt).arg(&w.faces_ye).arg(&mut w.kye).arg(&tab);
        unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
        let (mb, vm) = (b.mag.as_ref().unwrap(), b.vm.as_ref().unwrap());
        let pts = b.points();
        let mut kb = s.launch_builder(&mk.gauge);
        kb.arg(&mb.mag).arg(vm).arg(&mut mw.g).arg(&nc).arg(&ghost);
        unsafe { kb.launch(blocks(pts)) }.map_err(err)?;
        let mut kb = s.launch_builder(&mk.emf);
        kb.arg(&mw.fd).arg(&mw.bt).arg(vm).arg(&mw.g).arg(&mut mw.kmag).arg(&nc).arg(&h).arg(&ghost).arg(&rec);
        unsafe { kb.launch(blocks(3 * pts)) }.map_err(err)?;
        let xi = mw.xi;
        let mut kb = s.launch_builder(&mk.phi);
        kb.arg(&mb.mag).arg(vm).arg(&mut mw.kmag).arg(&nc).arg(&h).arg(&ghost).arg(&xi);
        unsafe { kb.launch(blocks(pts)) }.map_err(err)?;
        if b.space.is_some() {
            let mut kb = s.launch_builder(&mk.stress_cells);
            kb.arg(&b.q).arg(&b.met).arg(&mw.bc).arg(&mut w.cs).arg(&nc).arg(&gamma).arg(&b.ye).arg(&b.lt).arg(&tab);
            unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
            if self.m1.is_some() {
                // the neutrinos' stress-energy on top of the magnetised fluid's (as the hydrodynamic stage)
                let mut kb = s.launch_builder(&k.m1_stress_add);
                kb.arg(&b.rad).arg(&b.chi).arg(&b.q).arg(&b.met).arg(&mut w.cs).arg(&nc);
                unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
            }
            stress_at_points(&s, k, b, &w.cs, &mut w.stress, &w.fp)?;
            let sp = b.space.as_mut().unwrap();
            if l == 0 {
                sp.z.rhs_of_star(&self.params, self.eps_ko, &w.stress)?;
            } else {
                sp.z.rhs_interior_of_star(&self.params, self.eps_ko, &w.stress)?;
            }
        }
        Ok(())
    }

    /// The metric of box (l, i)'s cells, and of its points where it is needed, from its spacetime as it is.
    fn take_metric(&mut self, l: usize, i: usize) -> Result<(), String> {
        let s = self.stream();
        let b = &mut self.boxes[l][i];
        if let Some(sp) = b.space.as_ref() {
            cell_metric(&s, &self.k, &mut self.w.vert, &sp.z.u, b.n, b.h, &mut b.met)?;
            if let (Some(f), Some(vm)) = (self.k.points.as_ref(), b.vm.as_mut()) {
                vertex_metric(&s, f, &self.w.vert, b.n, vm)?;
            }
        }
        Ok(())
    }

    /// The band of box (l, i)'s spacetime from its parent at the fraction `sp` of the parent's step.
    fn band(&mut self, l: usize, i: usize, sp: f64) -> Result<(), String> {
        let c = &mut self.boxes[l][i];
        if let (Some(cs), Some((f_fill, _))) = (c.space.as_mut(), self.k.band.as_ref()) {
            let older = (cs.older.as_ref().unwrap(), cs.has_older);
            fill_band(f_fill, &mut cs.z, cs.old.as_ref().unwrap(), cs.new.as_ref().unwrap(), older, c.cut.points, cs.stencil.as_ref().unwrap(), sp)?;
        }
        Ok(())
    }

    /// What follows the last stage in box (l, i)'s spacetime.
    fn end_spacetime(&mut self, l: usize, i: usize) -> Result<(), String> {
        match self.boxes[l][i].space.as_mut() {
            Some(sp) => sp.z.end_step(&self.params),
            None => Ok(()),
        }
    }

    /// Box (l, i)'s ghost cells from its parent at the fraction `sp` of the parent's step, as `FluidTree`'s `fill_ghosts`; the MC
    /// prolongation takes the cells' metric as it is.
    fn fill_cells(&mut self, l: usize, i: usize, sp: f64) -> Result<(), String> {
        let s = self.stream();
        let c = &mut self.boxes[l][i];
        let (w_old, w_new) = (1.0 - sp, sp);
        let (nc, pnc, ghost) = (c.nc as i32, c.cut.cells as i32, c.ghost as i32);
        let off = PLACE_IN_CUT;
        let ghosts = c.ghosts();
        let nv5 = 5i32;
        let mut kb = s.launch_builder(&self.k.ghosts);
        kb.arg(&mut c.u).arg(&nc).arg(c.u_old.as_ref().unwrap()).arg(c.u_new.as_ref().unwrap()).arg(&pnc);
        kb.arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&w_old).arg(&w_new).arg(&ghost).arg(&nv5).arg(&self.prolong_mode).arg(&self.w.code).arg(&0i32);
        unsafe { kb.launch(blocks(ghosts)) }.map_err(err)?;
        if let (Some(mk), Some(cm)) = (self.k.mhd.as_ref(), c.mag.as_mut()) {
            // (the inactive entries of the three A_a on the edges, and of Φ̃ on the vertices)
            let entries = 3 * band_points([c.nc, c.n, c.n], c.ghost) + band_points([c.n; 3], c.ghost);
            let mut kb = s.launch_builder(&mk.ghosts);
            kb.arg(&mut cm.mag).arg(&nc).arg(cm.m_old.as_ref().unwrap()).arg(cm.m_new.as_ref().unwrap()).arg(&pnc);
            kb.arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&w_old).arg(&w_new).arg(&ghost);
            unsafe { kb.launch(blocks(entries)) }.map_err(err)?;
        }
        if self.tab {
            let nv1 = 1i32;
            let mut kb = s.launch_builder(&self.k.ghosts);
            kb.arg(&mut c.dye).arg(&nc).arg(c.y_old.as_ref().unwrap()).arg(c.y_new.as_ref().unwrap()).arg(&pnc);
            kb.arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&w_old).arg(&w_new).arg(&ghost).arg(&nv1).arg(&self.prolong_mode).arg(&self.w.code).arg(&0i32);
            unsafe { kb.launch(blocks(ghosts)) }.map_err(err)?;
        }
        if self.prolong_mode == 1 {
            // where a child has no primitives, its parent's children fall back to the minmod slopes (mode 0), then to
            // the parent's value (mode 2), and where that has none either to minmod again: solver::prolong_fallback
            let [ox, oy, oz] = c.origin;
            let (h, tab) = (c.h, self.tab as i32);
            if let (Some(mk), Some(mw)) = (self.k.mhd.as_ref(), self.w.mhd.as_mut()) {
                fields(&s, mk, c, &mut mw.bt, &mut mw.bc)?;
            }
            s.memset_zeros(&mut self.w.code).map_err(err)?;
            for (bit, mode) in [(1i32, 0i32), (2, 2), (4, 0)] {
                if let (Some(mk), Some(mw)) = (self.k.mhd.as_ref(), self.w.mhd.as_ref()) {
                    let mut kb = s.launch_builder(&mk.ghost_check);
                    kb.arg(&c.u).arg(&c.q).arg(&c.met).arg(&mw.bc).arg(&nc).arg(&h).arg(&ox).arg(&oy).arg(&oz).arg(&self.w.fp).arg(&ghost).arg(&c.dye).arg(&tab).arg(&mut self.w.code).arg(&bit);
                    unsafe { kb.launch(blocks(ghosts)) }.map_err(err)?;
                } else {
                    let mut kb = s.launch_builder(&self.k.ghost_check);
                    kb.arg(&c.u).arg(&c.q).arg(&c.met).arg(&nc).arg(&h).arg(&ox).arg(&oy).arg(&oz).arg(&self.w.fp).arg(&ghost).arg(&c.dye).arg(&tab).arg(&mut self.w.code).arg(&bit);
                    unsafe { kb.launch(blocks(ghosts)) }.map_err(err)?;
                }
                let mut kb = s.launch_builder(&self.k.ghosts);
                kb.arg(&mut c.u).arg(&nc).arg(c.u_old.as_ref().unwrap()).arg(c.u_new.as_ref().unwrap()).arg(&pnc);
                kb.arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&w_old).arg(&w_new).arg(&ghost).arg(&nv5).arg(&mode).arg(&self.w.code).arg(&bit);
                unsafe { kb.launch(blocks(ghosts)) }.map_err(err)?;
                if self.tab {
                    let mut kb = s.launch_builder(&self.k.ghosts);
                    kb.arg(&mut c.dye).arg(&nc).arg(c.y_old.as_ref().unwrap()).arg(c.y_new.as_ref().unwrap()).arg(&pnc);
                    kb.arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&w_old).arg(&w_new).arg(&ghost).arg(&1i32).arg(&mode).arg(&self.w.code).arg(&bit);
                    unsafe { kb.launch(blocks(ghosts)) }.map_err(err)?;
                }
            }
            let mut kb = s.launch_builder(&self.k.count_fallen);
            kb.arg(&self.w.code).arg(&nc).arg(&ghost).arg(&mut self.fallen);
            unsafe { kb.launch(blocks(c.cells() / 8)) }.map_err(err)?;
        }
        Ok(())
    }

    /// Remember box (l, i)'s values at the start of the stages.
    fn begin(&mut self, l: usize, i: usize) -> Result<(), String> {
        let s = self.stream();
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
        Ok(())
    }

    /// The fluxes of a stage of box (l, i) into the registers that are on, with `weight`, and from the coarsest box what flows out.
    fn add_fluxes(&mut self, l: usize, i: usize, weight: f64) -> Result<(), String> {
        let s = self.stream();
        if l == 0 {
            // the rest mass through level 0's outer faces (fluid_budget::boundary_rows)
            let b = &self.boxes[l][i];
            let (nc, ghost, m) = (b.nc as i32, b.ghost as i32, b.nc - 2 * b.ghost);
            let mut kb = s.launch_builder(&self.k.boundary_rows);
            kb.arg(&self.w.faces).arg(&mut self.w.rows).arg(&nc).arg(&ghost);
            unsafe { kb.launch(blocks(6 * m)) }.map_err(err)?;
            let rows = s.clone_dtoh(&self.w.rows.slice(0..6 * m)).map_err(err)?;
            self.budget.outflow += roemer_core::hydro::fluid_budget::stage_outflow(&rows, weight, b.h);
        }
        self.add_to_sums(l, i, &SUMS[..1 + self.tab as usize], weight)
    }

    /// The fluxes of box (l, i) that lie in the shared arrays, for `sums`, with `weight`: at its own faces, and at those of its children.
    fn add_to_sums(&mut self, l: usize, i: usize, sums: &[(usize, usize, usize)], weight: f64) -> Result<(), String> {
        let s = self.stream();
        let (k, w) = (&self.k, &self.w);
        let (up, down) = self.boxes.split_at_mut(l + 1);
        let b = &mut up[l][i];
        let nc = b.nc as i32;
        let add = |sum: &mut CudaSlice<f64>, slot: usize, first: [usize; 3], m: usize, nv: usize| {
            let flux = match slot {
                UP => &w.faces,
                UPYE => &w.faces_ye,
                _ => &w.rf,
            };
            let ([x, y, z], side, values) = (first.map(|v| v as i32), m as i32, nv as i32);
            let mut kb = s.launch_builder(&k.add_faces);
            kb.arg(sum).arg(flux).arg(&weight).arg(&nc).arg(&x).arg(&y).arg(&z).arg(&side).arg(&values);
            unsafe { kb.launch(blocks(6 * m * m * nv)) }.map(|_| ()).map_err(err)
        };
        for &(k_own, k_up, nv) in sums {
            if b.up_on {
                let (first, m) = ([b.ghost; 3], 2 * b.m);
                add(b.field(k_up), k_up, first, m, nv)?;
            }
            if b.own_on {
                for c in down.first_mut().into_iter().flatten().filter(|c| c.parent == i) {
                    let (first, m) = (c.off.map(|o| o + c.ghost / 2), c.m);
                    add(c.field(k_own), k_up, first, m, nv)?;
                }
            }
        }
        Ok(())
    }

    /// Box (l, i)'s values after `stage` of a step of `dt`: a·(those before the step) + b·(the stage's) + c·(its rates).
    fn combine(&mut self, l: usize, i: usize, stage: usize, dt: f64) -> Result<(), String> {
        let s = self.stream();
        // (the values are still the stage's own: its rates have only read them)
        let mean = matter::mean(stage, dt);
        let (k, w) = (&self.k, &self.w);
        let b = &mut self.boxes[l][i];
        let (points, cells) = (b.points(), b.cells());
        if let Some(sp) = b.space.as_mut() {
            combine(&s, &k.combine, &mut sp.z.u, &sp.z0, &sp.z.r, mean, Z4C_FIELDS * points)?;
        }
        combine(&s, &k.combine, &mut b.u, &b.u0, &w.k, mean, 5 * cells)?;
        if let (Some(mb), Some(mw)) = (b.mag.as_mut(), w.mhd.as_ref()) {
            combine(&s, &k.combine, &mut mb.mag, &mb.m0, &mw.kmag, mean, 4 * points)?;
        }
        if self.tab {
            combine(&s, &k.combine, &mut b.dye, &b.y0, &w.kye, mean, cells)?;
        }
        Ok(())
    }

    /// The outer boundary of the coarsest box's magnetic state.
    fn outer_field(&mut self) -> Result<(), String> {
        let s = self.stream();
        let (l, i) = (0, 0);
        if let (Some(mk), Some(mw)) = (self.k.mhd.as_ref(), self.w.mhd.as_ref()) {
            // IllinoisGRMHD's outer boundary for A_i and Φ̃ (fluid_tree::extrapolate_mag): layer by layer, +x, +y,
            // +z, then −x, −y, −z, one launch each (in stream order)
            if mw.outer != roemer_core::hydro::mhd::OuterPotential::Fixed {
                let gradient = (mw.outer == roemer_core::hydro::mhd::OuterPotential::Gradient) as i32;
                let b = &mut self.boxes[l][i];
                let mb = b.mag.as_mut().unwrap();
                let (nc, g) = (b.nc as i32, b.ghost as i32);
                let face = 4 * b.n * b.n;
                for m in 1..=g {
                    for side in 0..2i32 {
                        for ax in 0..3i32 {
                            let mut kb = s.launch_builder(&mk.extrapolate);
                            kb.arg(&mut mb.mag).arg(&nc).arg(&g).arg(&m).arg(&side).arg(&ax).arg(&gradient);
                            unsafe { kb.launch(blocks(face)) }.map_err(err)?;
                        }
                    }
                }
            }
        }
        Ok(())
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

    /// The optical depths in box (l, i)'s ghost cells from the parent's as they are (`fc_ghosts` with six values).
    fn fill_depths(&mut self, l: usize, i: usize) -> Result<(), String> {
        let s = self.stream();
        {
            let (lo, hi) = self.boxes.split_at_mut(l);
            let c = &mut hi[0][i];
            let p = &lo[l - 1][c.parent];
            let (nc, pnc, ghost) = (c.nc as i32, p.nc as i32, c.ghost as i32);
            let off = c.off.map(|v| v as i32);
            let (w_old, w_new, nv6) = (1.0f64, 0.0f64, 6i32);
            let ghosts = c.ghosts();
            let mut kb = s.launch_builder(&self.k.ghosts);
            kb.arg(&mut c.tau).arg(&nc).arg(&p.tau).arg(&p.tau).arg(&pnc);
            kb.arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&w_old).arg(&w_new).arg(&ghost).arg(&nv6).arg(&self.prolong_mode).arg(&self.w.code).arg(&0i32);
            unsafe { kb.launch(blocks(ghosts)) }.map(|_| ()).map_err(err)
        }
    }

    /// The leakage of box (l, i) at the start of its step of `dt`, as `FluidTree`'s `leak_box`, on the cells' metric as it is: the sweeps
    /// (`lk_kappa`, `lk_sweep` into the second buffer, then the buffers swapped), the sources (`lk_source`).
    fn leak_box(&mut self, l: usize, i: usize, dt: f64) -> Result<(), String> {
        let Some((sweeps, lp)) = &self.leak else { return Ok(()) };
        let s = self.stream();
        let b = &mut self.boxes[l][i];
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
    /// fraction `sp` of the parent's step, as `FluidTree`'s `radiation_ghosts`: on level 0 the outer boundary
    /// (`m1_outflow`); on a refined box from the parent's radiation before and after its step, linear in time
    /// (`fc_ghosts` with 15 values), then the limits (`m1_limit_ghosts`).
    fn fill_rad(&mut self, l: usize, i: usize, star: bool, sp: f64) -> Result<(), String> {
        let s = self.stream();
        let c = &mut self.boxes[l][i];
        let (nc, ghost, cells, ghosts) = (c.nc as i32, c.ghost as i32, c.cells(), c.ghosts());
        let off = PLACE_IN_CUT;
        let buf = if star { &mut self.w.star } else { &mut c.rad };
        if l == 0 {
            let mut kb = s.launch_builder(&self.k.m1_outflow);
            kb.arg(buf).arg(&nc).arg(&ghost);
            return unsafe { kb.launch(blocks(cells)) }.map(|_| ()).map_err(err);
        }
        let (w_old, w_new) = (1.0 - sp, sp);
        let pnc = c.cut.cells as i32;
        let nv = 15i32;
        let mut kb = s.launch_builder(&self.k.ghosts);
        kb.arg(&mut *buf).arg(&nc).arg(c.rad_old.as_ref().unwrap()).arg(c.rad_new.as_ref().unwrap()).arg(&pnc);
        kb.arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&w_old).arg(&w_new).arg(&ghost).arg(&nv).arg(&self.prolong_mode).arg(&self.w.code).arg(&0i32);
        unsafe { kb.launch(blocks(ghosts)) }.map_err(err)?;
        let mut kb = s.launch_builder(&self.k.m1_limit_ghosts);
        kb.arg(buf).arg(&c.met).arg(&nc).arg(&ghost);
        unsafe { kb.launch(blocks(ghosts)) }.map(|_| ()).map_err(err)
    }

    /// The first substep of the radiation of box (l, i) in its step of `dt`, as `m1::Transport::first`, on the cells' metric as it is and from
    /// radiation whose ghost cells are filled: the closures, the coefficients, the faces, the update into the shared state.
    fn first_substep(&mut self, l: usize, i: usize, dt: f64) -> Result<(), String> {
        let s = self.stream();
        let Some((prm, edd)) = self.m1.as_ref() else { return Ok(()) };
        let (k, w) = (&self.k, &mut self.w);
        let b = &mut self.boxes[l][i];
        // with a field the cells' field on that metric (`FluidTree`'s `refresh_field`), for the fluid's part of τ in the exchange's limit
        // (review 4.5); mw.bc is not touched again before the second m1_update
        if let (Some(mk), Some(mw)) = (&k.mhd, &mut w.mhd) {
            fields(&s, mk, b, &mut mw.bt, &mut mw.bc)?;
        }
        let mag = k.mhd.is_some() as i32;
        let (nc, ghost, h, cells) = (b.nc as i32, b.ghost as i32, b.h, b.cells());
        let [ox, oy, oz] = b.origin;
        let (one, zero) = (1i32, 0i32);
        let mut kb = s.launch_builder(&k.m1_closures);
        kb.arg(&b.rad).arg(&b.q).arg(&b.met).arg(&mut w.mo).arg(&mut b.chi).arg(&nc).arg(edd).arg(&one).arg(&zero);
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
        Ok(())
    }

    /// The second substep, as `m1::Transport::second`: the shared state's closures and faces, the update (the exchange applied to the fluid)
    /// into the second shared state, then into the box's radiation.
    fn second_substep(&mut self, l: usize, i: usize, dt: f64) -> Result<(), String> {
        let s = self.stream();
        let Some((prm, edd)) = self.m1.as_ref() else { return Ok(()) };
        let (k, w) = (&self.k, &mut self.w);
        let b = &mut self.boxes[l][i];
        let mag = k.mhd.is_some() as i32;
        let (nc, ghost, h, cells) = (b.nc as i32, b.ghost as i32, b.h, b.cells());
        let (one, zero) = (1i32, 0i32);
        let mut kb = s.launch_builder(&k.m1_closures);
        kb.arg(&w.star).arg(&b.q).arg(&b.met).arg(&mut w.mo).arg(&mut b.chi).arg(&nc).arg(edd).arg(&one).arg(&zero);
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
        Ok(())
    }

    /// χ of the new radiation, its ghost cells filled; the fluxes into the registers that are on and, on level 0, the boundary's budget.
    fn close_radiation(&mut self, l: usize, i: usize, dt: f64) -> Result<(), String> {
        let s = self.stream();
        let Some((_, edd)) = self.m1.as_ref() else { return Ok(()) };
        let (k, w) = (&self.k, &mut self.w);
        let b = &mut self.boxes[l][i];
        let (nc, ghost, h, cells) = (b.nc as i32, b.ghost as i32, b.h, b.cells());
        let (one, zero) = (1i32, 0i32);
        let mut kb = s.launch_builder(&k.m1_closures);
        kb.arg(&b.rad).arg(&b.q).arg(&b.met).arg(&mut w.mo).arg(&mut b.chi).arg(&nc).arg(edd).arg(&zero).arg(&one);
        unsafe { kb.launch(blocks(cells)) }.map_err(err)?;
        if l == 0 {
            let mut kb = s.launch_builder(&k.m1_left);
            kb.arg(&w.rf).arg(&nc).arg(&ghost).arg(&h).arg(&dt).arg(&mut self.m1_left);
            unsafe { kb.launch(blocks(1)) }.map_err(err)?;
        }
        self.add_to_sums(l, i, &SUMS[2..], dt)
    }
}

/// The message of a recovery that failed in cell `c` of box (l, i) (`nc` cells per side), with its conserved variables and metric.
#[allow(clippy::too_many_arguments)]
pub(crate) fn failure(l: usize, i: usize, c: [usize; 3], nc: usize, h: f64, origin: [f64; 3], u: &[f64], m: &[f64]) -> String {
    let x: [f64; 3] = std::array::from_fn(|a| origin[a] + (c[a] as f64 + 0.5 - 0.5 * nc as f64) * h);
    format!(
        "con2prim failed inside the matter in box ({l}, {i}), first at ({:.3}, {:.3}, {:.3}): D = {:.4e}, tau = {:.4e} (densitized; sqrt(gamma) = {:.4}), lapse {:.4}",
        x[0], x[1], x[2], u[0], u[4], m[12], m[19]
    )
}

impl RefinedFluidStepper for GpuFluidTree {
    fn step(&mut self, dt: f64) -> roemer_core::Result<()> {
        GpuFluidTree::step(self, dt)
    }
    fn download_into(&mut self, ft: &mut FluidTree) -> roemer_core::Result<()> {
        GpuFluidTree::download_into(self, ft).map_err(Into::into)
    }
    fn download_density(&mut self, ft: &mut FluidTree) -> roemer_core::Result<()> {
        GpuFluidTree::download_density(self, ft).map_err(Into::into)
    }
    fn upload_from(&mut self, ft: &FluidTree) -> roemer_core::Result<()> {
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
    fn counts_fall_back(&self) -> bool {
        true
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
    fn failure_ring(&mut self) -> roemer_core::Result<Vec<roemer_core::hydro::failure::BoxState>> {
        GpuFluidTree::failure_ring(self).map_err(Into::into)
    }
    fn memory_report(&self, traffic: bool) -> Option<String> {
        GpuFluidTree::memory_report(self, traffic)
    }
}

impl Drop for GpuFluidTree {
    fn drop(&mut self) {
        // copies to and from the boxes' pinned host copies may still be in flight
        let _ = self.gpu.stream.synchronize();
    }
}

/// The GPU stepper of the run-file runner for stars on refined levels (`[device] kind = "gpu"` with
/// `kind = "tov"` and levels > 1, or `kind = "stars"`; [`crate::GpuBackend`]), with RAM expansion as `mem` says
/// (`[device] ram_expansion`).
pub(crate) fn fluid_tree_stepper(ft: &FluidTree, mem: &GpuMemory) -> Result<Box<dyn RefinedFluidStepper>, String> {
    Ok(Box::new(GpuFluidTree::with_memory(ft, *mem)?))
}

#[cfg(test)]
pub(crate) mod coupling_tests;
#[cfg(test)]
pub(crate) mod tests;

mod step;
