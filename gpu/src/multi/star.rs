//! [`BlockedFluidTree`]: a star (the cell-centred fluid, coupled to Z4c or on a fixed spacetime, [`FluidTree`]) in blocks on several
//! cards, on one level or on a refinement tree.
//!
//! Boxes are cut along x and y at even points; along z they stay whole, so that every row of the rest-mass budget lies in one
//! block. A block owns the points [lo, hi) and the cells with the same indices (cell i lies between points i and i + 1). It
//! stores 3 points more on all sides, and a 4th above for the higher-order reconstructions, of which only the metric and the
//! lapse travel (the recovery in the outermost halo cell reads them); and every cell whose corners it stores.
//!
//! A stage computes in every block what [`crate::fluid_tree::GpuFluidTree`] computes in the box: the recovery also in the halo
//! cells, a face between two blocks twice. Only u and the spacetime travel. What is counted is counted by the owner; the
//! budget's and the outflow's sums are put together on the processor in the one-card order.
//!
//! The boxes of a level step together, each level on every card. A refined level takes its band and ghost cells from patches of
//! its parents, before and after their step; its corrections of the parents (the restriction, the refluxing) are formed where the
//! children are and applied where the parents are.

use super::cuts::{Brick, HALO};
use super::here::Here;
use super::layout::{BoxAt, Interpolation, Options, Spot};
use super::link::{Tag, What};
use super::machine::{Layer, Machine};
use super::route::{self, Copy, List, Mail, Post, Slots};
use super::tree::{spoil, FromParent};
use super::{err, measure, planner, run, stage, Card, Copies, Copying, LeftOut};
use crate::device::{CudaFunction, CudaSlice};
use crate::fluid::{failed_point, kernel_source, STRESS};
use crate::fluid_tree::{coupled_source, kernel_set, FourthKernels, FDSZ, FLUID_CELLS_SRC, MHD_SRC, MSZ, POINTS_SRC, VMSZ, VSZ};
use crate::leakage::LEAKAGE_SRC;
use crate::m1::M1_SRC;
use crate::{newrad_weights, Gpu};
use launch::{at, On, Stage, MC};
use roemer_core::hydro::fluid_budget::{face_centre, stage_outflow, FluidBudget, PATHS};
use roemer_core::hydro::fluid_cells::{CellFluid, Coupling, Kept, Prolongation};
use roemer_core::hydro::fluid_tree::{cell_offset, FluidTree};
use roemer_core::hydro::m1::ClosureKind;
use roemer_core::hydro::mhd::MhdParams;
use roemer_core::run::residency::FluidPhysics;
use roemer_core::spacetime::z4c::Z4C_FIELDS;
use parts::{part, part_mut, Exchange, Part};
use plan::{cells, Halo, Matter, StarPlan, Upward};
use ring::Ring;

mod launch;
mod memory;
mod neutrinos;
mod parts;
mod plan;
mod ring;
mod stepper;

pub(super) use memory::{bytes, Physics};

/// Values per cell of the conserved and of the primitive variables.
const FLUID: usize = 5;
/// Values per point of the magnetic field: A_x, A_y, A_z, Φ̃.
const FIELD: usize = 4;
/// Values per cell of the neutrinos: the optical depths of the leakage; the radiation of the M1 transport, its χ (one per species), and
/// what m1.cu's closures and coefficients take.
const DEPTHS: usize = 6;
const RADIATION: usize = 15;
const SPECIES: usize = 3;
const MOMENTS: usize = 42;
const COEFFICIENTS: usize = 15;
/// The quantities in cells that a child gives its parent: u, D Y_e, the radiation, the optical depths, χ; the first three with fluxes.
const QUANTITIES: usize = 5;
const FLOWING: usize = 3;
/// The states of a block: a step's start, and two between its stages; the last stage ends in the second. Between steps the first
/// is the state and the second the one before the step.
const STATES: usize = 3;
const BEFORE: usize = 1;
/// Which state stage k reads and which it writes.
const READ: [usize; 3] = [0, 1, 2];
const WRITE: [usize; 3] = [1, 2, 1];
/// The integers a recovery launch and the faces after it report ([`crate::fluid_tree`]'s `flag`), and the recovery launches of
/// a box's step: one per stage and one at its end (after the children's corrections: once more).
const FLAGS: usize = 7;
const RECOVERIES: usize = 4;

/// A brick of a box as `fluid_cells.cu` takes it ([`launch::at`]).
type At = [i32; 12];

/// One block: its spacetime (and magnetic field) field-major on the stored points, its fluid cell-major on the stored cells.
struct Block {
    spot: Spot,
    /// The stored and the owned cells.
    cells: Brick,
    own: Brick,
    /// The points a stage computes: its own, without the box's band on a refined level.
    region: Brick,
    at_cells: At,
    at_points: At,
    at_region: At,
    z: [CudaSlice<f64>; STATES],
    u: [CudaSlice<f64>; STATES],
    q: CudaSlice<f64>,
    met: CudaSlice<f64>,
    /// With a tabulated equation of state: D Y_e in the three states, Y_e and ln T (else one value each).
    dye: [CudaSlice<f64>; STATES],
    ye: CudaSlice<f64>,
    lt: CudaSlice<f64>,
    /// With a magnetic field: A and Φ̃ in the three states (else one value each).
    mag: [CudaSlice<f64>; STATES],
    /// The metric at the points ([`Problem::at_points`]).
    vm: CudaSlice<f64>,
    neutrinos: Neutrinos,
    /// `FluidTree::covered_mask` and `FluidTree::composite_mask`.
    cov: CudaSlice<i32>,
    comp: CudaSlice<i32>,
    /// NewRad weights of the own points (one value without NewRad).
    w: CudaSlice<f64>,
    /// Its outer faces of the active region of level 0: their places among its face fluxes and in the card's [`Work::outer`].
    outer: Option<List>,
    /// Where its rows of the budget start in [`Work::rows`].
    rows: usize,
    /// The fluxes of its faces over the box's own step (with children), and over its parent's (on a refined level).
    own_flux: Option<Fluxes>,
    up_flux: Option<Fluxes>,
    band: Option<Band>,
    ghosts: Option<Ghosts>,
    field_ghosts: Option<FieldGhosts>,
    /// For the parent's block: the means of eight children, the sums of four fine faces.
    means: Option<Sums>,
    sums: Option<Sums>,
    corrected: Option<Corrected>,
    /// For the parent's block too: each component of its magnetic field.
    field_means: [Option<FieldMeans>; FIELD],
}

/// The block's part of the band, and the parent's spacetime on the patch it is interpolated from: before the parent's last step
/// but one, before its step and after it.
struct Band {
    from: FromParent,
    older: CudaSlice<f64>,
    old: CudaSlice<f64>,
    new: CudaSlice<f64>,
}

/// The parent's cells round the block's ghost cells, before and after the parent's step (u, D Y_e); `off`: the parent's cell that
/// holds the box's first.
struct Ghosts {
    patch: Brick,
    off: [usize; 3],
    old: [CudaSlice<f64>; 2],
    new: [CudaSlice<f64>; 2],
    /// The parent's radiation then, and its optical depths after its leakage (one value each without them).
    rad: [CudaSlice<f64>; 2],
    tau: CudaSlice<f64>,
}

/// Of a block with neutrinos (one value each without): the optical depths and the second buffer of the sweeps; the radiation, its state
/// at the half step, its χ and the step's coefficients.
struct Neutrinos {
    tau: [CudaSlice<f64>; 2],
    rad: [CudaSlice<f64>; 2],
    chi: CudaSlice<f64>,
    co: CudaSlice<f64>,
}

/// The same for the block's inactive entries of the magnetic field: the parent's points.
struct FieldGhosts {
    patch: Brick,
    off: [usize; 3],
    old: CudaSlice<f64>,
    new: CudaSlice<f64>,
}

/// `count` entries of one component for the parent, made from those at these places.
struct FieldMeans {
    at: CudaSlice<i32>,
    count: usize,
    out: CudaSlice<f64>,
}

/// The fluxes of every stored face of a block, summed over a step: of u, of D Y_e and of the radiation.
struct Fluxes([CudaSlice<f64>; FLOWING]);

/// `count` sums of a block (per quantity; one value of those there are not), which start at these places.
struct Sums {
    at: CudaSlice<i32>,
    count: usize,
    out: Vec<CudaSlice<f64>>,
}

/// The cells a block corrects at a face beside its children, those faces, and the children's sums.
struct Corrected {
    cell: CudaSlice<i32>,
    face: CudaSlice<i32>,
    count: usize,
    sums: Vec<CudaSlice<f64>>,
}

impl Block {
    /// Where an array of the fluid's state lies.
    fn kept(&self, k: Kept) -> &CudaSlice<f64> {
        match k {
            Kept::U => &self.u[0],
            Kept::Q => &self.q,
            Kept::Mag => &self.mag[0],
            Kept::Dye => &self.dye[0],
            Kept::Ye => &self.ye,
            Kept::Temp => &self.lt,
            Kept::Tau => &self.neutrinos.tau[0],
            Kept::Rad => &self.neutrinos.rad[0],
            Kept::Chi => &self.neutrinos.chi,
        }
    }

    fn points(&self) -> usize {
        self.spot.stored.points()
    }
}

/// What the blocks of a card share: work arrays as large as its largest block needs, and what the processor reads after a step.
struct Work {
    vert: CudaSlice<f64>,
    faces: CudaSlice<f64>,
    k: CudaSlice<f64>,
    /// The fluxes and the rate of D Y_e (one value each without a table).
    faces_ye: CudaSlice<f64>,
    k_ye: CudaSlice<f64>,
    cs: CudaSlice<f64>,
    /// The stress-energy at the points of the block that calculates, at the places of its spacetime.
    stress: CudaSlice<f64>,
    code: CudaSlice<i32>,
    dm: CudaSlice<f64>,
    /// `fluid_cells.cu`'s FP_ values.
    fp: CudaSlice<f64>,
    /// The budget's rows of every block of the level that steps.
    rows: CudaSlice<f64>,
    /// The rest-mass flux through the outer faces on this card, stage after stage, and which faces those are.
    outer: CudaSlice<f64>,
    outer_at: Vec<usize>,
    /// With a magnetic field.
    field: Option<FieldWork>,
    neutrinos: Option<NeutrinoWork>,
    /// [`FLAGS`] integers for each of the [`RECOVERIES`] of each box.
    flags: CudaSlice<i32>,
}

/// The work arrays of `mhd.cu` ([`crate::fluid_tree`]'s `MhdWork`), and the limits of its recovery.
struct FieldWork {
    bt: CudaSlice<f64>,
    bc: CudaSlice<f64>,
    fd: CudaSlice<f64>,
    g: CudaSlice<f64>,
    k: CudaSlice<f64>,
    lim: CudaSlice<f64>,
}

/// The work arrays of `leakage.cu` and `m1.cu` (one value each for the scheme that is not used), and the constants of their rates.
struct NeutrinoWork {
    kap: CudaSlice<f64>,
    mo: CudaSlice<f64>,
    faces: CudaSlice<f64>,
    new: CudaSlice<f64>,
    constants: CudaSlice<f64>,
    /// The radiation's fluxes through the outer faces ([`Work::outer_at`]), and the fall-backs and failures of a step.
    left: CudaSlice<f64>,
    counts: CudaSlice<i32>,
}

/// How large they must be.
#[derive(Clone, Copy, Default)]
struct Room {
    points: usize,
    cells: usize,
    rows: usize,
    boxes: usize,
}

kernel_set! {
    /// A card's kernels of the fluid.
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
        ghost_check = "fc_ghost_check",
        means = "star_means",
        face_sums = "star_face_sums",
        reflux = "star_reflux",
        budget_rows = "fc_budget_rows",
        density = "fc_density",
        eos_set = "eos_set",
        eos_set_table = "eos_set_table",
    }
    extra {
        field: Option<FieldKernels>,
        neutrinos: Option<NeutrinoKernels>,
        /// The metric at the points, for the magnetic field and for the coupling to fourth order; what that coupling does after the means.
        points: Option<CudaFunction>,
        fourth: Option<FourthKernels>,
    }
}

kernel_set! {
    /// Those of the neutrinos.
    struct NeutrinoKernels {
        kappa = "lk_kappa",
        sweep = "lk_sweep",
        source = "lk_source",
        closures = "m1_closures",
        coefficients = "m1_coef",
        faces = "m1_faces",
        update = "m1_update",
        outflow = "m1_outflow",
        limit_ghosts = "m1_limit_ghosts",
        stress_add = "m1_stress_add",
    }
    extra {}
}

kernel_set! {
    /// Those of the magnetic field.
    struct FieldKernels {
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
        extrapolate = "mh_extrapolate",
        means = "star_edge_means",
    }
    extra {}
}

/// What every block needs to know of the run.
struct Problem {
    ghost: usize,
    gamma: f64,
    /// The equation of state is a table.
    table: bool,
    /// Reconstruction, Riemann solver, positivity, as [`crate::fluid_tree::GpuFluidTree`]'s `scheme`.
    scheme: (i32, i32, i32),
    /// How the points and the cells are coupled.
    coupling: Coupling,
    /// `fc_ghosts`' mode.
    prolongation: i32,
    /// The magnetic field's treatment, if there is a field.
    field: Option<MhdParams>,
    /// The leakage's sweeps per step; whether the M1 transport has Eddington's closure; the constants of either.
    leakage: Option<usize>,
    m1: Option<bool>,
    constants: Vec<f64>,
    equations: stage::Equations,
    newrad: bool,
    /// The spacetime does not evolve (Cowling).
    fixed: bool,
    reflux: bool,
    rho_atm: f64,
    atm: [f64; 9],
    strong_sqrt_gamma: f64,
}

impl Problem {
    /// As the kernels take it.
    fn tab(&self) -> i32 {
        self.table as i32
    }

    /// Values of an array of D Y_e, Y_e or ln T that would have `cells`.
    fn ye(&self, cells: usize) -> usize {
        if self.table { cells } else { 1 }
    }

    /// The arrays of the fluid's state in this run.
    fn kept(&self) -> Vec<Kept> {
        FluidPhysics { mhd: self.field.is_some(), table: self.table, leakage: self.leakage.is_some(), m1: self.m1.is_some(), ..Default::default() }.kept()
    }

    fn neutrinos(&self) -> bool {
        self.leakage.is_some() || self.m1.is_some()
    }

    /// Values of the leakage's and of M1's arrays that would have `len`.
    fn with_depths(&self, len: usize) -> usize {
        if self.leakage.is_some() { len } else { 1 }
    }

    fn with_radiation(&self, len: usize) -> usize {
        if self.m1.is_some() { len } else { 1 }
    }

    /// Values of each of the quantities ([`QUANTITIES`]) in `count` cells or faces.
    fn quantities(&self, count: usize) -> [usize; QUANTITIES] {
        [FLUID * count, self.ye(count), self.with_radiation(RADIATION * count), self.with_depths(DEPTHS * count), self.with_radiation(SPECIES * count)]
    }

    /// Values of the metric at so many points: for the magnetic field, and for the faces with [`Coupling::FourthOrder`].
    fn at_points(&self, points: usize) -> usize {
        if self.field.is_some() || self.coupling == Coupling::FourthOrder { VMSZ * points } else { 1 }
    }

    /// Values of an array of the magnetic field that would have `len`.
    fn with_field(&self, len: usize) -> usize {
        if self.field.is_some() { len } else { 1 }
    }
}

/// A level: its blocks, and what travels.
struct Level {
    plan: StarPlan,
    blocks: Vec<Block>,
    /// Per box: it has children; its time history means something; what its recoveries did in this step of level 0, and the first
    /// face with a zeroed flux.
    has_children: Vec<bool>,
    has_older: Vec<bool>,
    budget: Vec<FluidBudget>,
    zeroed: Vec<Option<usize>>,
    /// Between its blocks; on a refined level, from the parents and to them.
    halos: Exchange,
    patches: Option<Exchange>,
    upward: Option<Exchange>,
}

/// A recovery that failed: when one card would have met it (its place in the order in which boxes step one after another), and the
/// error.
struct Failure {
    when: Vec<usize>,
    error: roemer_core::Error,
    /// No box that one card steps before the one that failed can still fail: the step stops here, as on one card.
    first: bool,
}

/// A star in blocks on several cards; it steps as [`crate::fluid_tree::GpuFluidTree`], computationally equivalent to it and to
/// `FluidTree::step`. Its boxes move through the processor ([`BlockedFluidTree::upload_from`]).
pub struct BlockedFluidTree {
    pub t: f64,
    problem: Problem,
    options: Options,
    /// The numbers the blocks are shared with.
    machine: Machine,
    /// As [`MATTER`].
    matter: f64,
    cards: Here<Card>,
    kernels: Vec<Kernels>,
    /// The equation of state's table on each card, which the kernels read.
    _tables: Vec<Option<CudaSlice<f64>>>,
    levels: Vec<Level>,
    work: Vec<Work>,
    mail: Mail,
    excised: bool,
    resets: [u64; 2],
    budget: FluidBudget,
    /// `FluidTree::m1_left`, `m1_fallbacks` and `m1_failures`.
    left: [f64; 5],
    fallbacks: [usize; 2],
    /// The first in the one-card order that this step has met.
    failure: Option<Failure>,
    ring: Ring,
    left_out: LeftOut,
}

/// The spacetime's kernels of a star, for [`super::blocks_source`].
pub(crate) fn z4c_source() -> String {
    format!("{}\n{}", crate::star_z4c_source(), include_str!("star.cu"))
}

/// The work of a cell with matter beyond that of a point, in points, by which the cards' shares are cut. 0: not measured on a real card
/// yet, so every card gets the same number of points.
const MATTER: f64 = 0.0;

/// The place of cell or point `i` in a box of `n` per side.
fn whole(i: [usize; 3], n: usize) -> usize {
    (i[0] * n + i[1]) * n + i[2]
}

/// The magnetic field of a box (n points per side) on a brick.
fn field_on_brick(mag: &[f64], n: usize, brick: &Brick) -> Vec<f64> {
    (0..FIELD).flat_map(|k| brick.iter().map(move |i| mag[k * n.pow(3) + whole(i, n)])).collect()
}

/// A state of the spacetime of a box (its raw values, n points per side) on a brick, field-major with `nf` fields; NaN in those it
/// does not have.
fn on_brick(raw: &[f64], n: usize, brick: &Brick, nf: usize) -> Vec<f64> {
    let points = brick.points();
    let mut z = vec![f64::NAN; nf * points];
    for (q, i) in brick.iter().enumerate() {
        (0..Z4C_FIELDS).for_each(|v| z[v * points + q] = raw[whole(i, n) * Z4C_FIELDS + v]);
    }
    z
}

const WHAT: &str = "the star";

impl BlockedFluidTree {
    /// The state of `ft` on `cards`.
    pub fn new(ft: &FluidTree, cards: Vec<Gpu>, options: Options) -> Result<Self, String> {
        Self::on_cards(ft, cards, options, None)
    }

    /// On cards that are taken to be alike, as the tests of values and bytes need them.
    #[cfg(test)]
    fn on(ft: &FluidTree, cards: Vec<Gpu>, options: Options, left_out: LeftOut) -> Result<Self, String> {
        let alike = Self::alike(cards.len());
        Self::with_shares(ft, cards, options, alike, left_out, MATTER)
    }

    #[cfg(test)]
    fn alike(cards: usize) -> Option<Layer> {
        (cards > 0).then(|| Layer::new("cards alike", Machine::of_saved(Z4C_FIELDS, cards).as_set()))
    }

    /// The same with some numbers of the machine `given` (the others are measured).
    pub(super) fn on_cards(ft: &FluidTree, cards: Vec<Gpu>, options: Options, given: Option<Layer>) -> Result<Self, String> {
        Self::with_shares(ft, cards, options, given, LeftOut::Nothing, MATTER)
    }

    fn with_shares(ft: &FluidTree, cards: Vec<Gpu>, options: Options, given: Option<Layer>, left_out: LeftOut, matter: f64) -> Result<Self, String> {
        if cards.is_empty() {
            return Err("no card given".into());
        }
        let (f, grid) = (&ft.fluids[0][0], &ft.tree.levels[0][0].grid);
        let z4c = z4c_source();
        let (mut all, mut kernels, mut tables) = (Vec::new(), Vec::new(), Vec::new());
        let neutrinos = ft.leakage.is_some() || ft.m1.is_some();
        let fourth = f.coupling == Coupling::FourthOrder;
        let points: &[&str] = if fourth || f.mhd.is_some() { &["mh_vmetric"] } else { &[] };
        let names = [Kernels::NAMES, if f.mhd.is_some() { FieldKernels::NAMES } else { &[] }, if neutrinos { NeutrinoKernels::NAMES } else { &[] }, points, if fourth { FourthKernels::NAMES } else { &[] }].concat();
        for gpu in cards {
            let card = Card::new(gpu, &z4c)?;
            let of_fluid = card.gpu.load_named(&fluid_source(left_out, f.mhd.is_some(), neutrinos, f.coupling), &names)?;
            let field = f.mhd.map(|_| FieldKernels::load(&of_fluid)).transpose()?;
            let at_points = points.first().map(|name| of_fluid.get(name)).transpose()?;
            let fourth = fourth.then(|| FourthKernels::load(&of_fluid)).transpose()?;
            let k = Kernels::load(&of_fluid, field, neutrinos.then(|| NeutrinoKernels::load(&of_fluid)).transpose()?, at_points, fourth)?;
            crate::eos::set_eos(&card.gpu, &k.eos_set, &f.eos)?;
            tables.push(crate::eos::set_table(&card.gpu, &k.eos_set_table, &f.eos)?);
            all.push(card);
            kernels.push(k);
        }
        let names: Vec<_> = all.iter().map(|c| (c.number, c.name.clone())).collect();
        let cards = Card::together(0, all, Copies::asked()?);
        let machine = measure::machine(&cards, &names, Z4C_FIELDS, &stage::Equations::new(&ft.params, ft.eps_ko), given, None)?;
        let problem = Problem {
            ghost: f.ghost(),
            gamma: f.eos.gamma_arg(),
            table: f.eos.is_tabulated(),
            scheme: (f.scheme.reconstruction.code(), f.scheme.riemann.code(), f.scheme.positivity as i32),
            coupling: f.coupling,
            prolongation: (f.prolongation == Prolongation::Mc) as i32,
            field: f.mhd,
            leakage: ft.leakage.as_ref().map(|(leakage, _)| leakage.sweeps),
            m1: ft.m1.as_ref().map(|(m1, _)| m1.closure == ClosureKind::Eddington),
            constants: ft.m1.as_ref().map(|(_, constants)| constants.clone()).or(ft.leakage.as_ref().map(|(_, constants)| constants.to_vec())).unwrap_or_default(),
            equations: stage::Equations::new(&ft.params, ft.eps_ko),
            newrad: grid.radpower().is_some(),
            fixed: ft.cowling,
            reflux: ft.reflux,
            rho_atm: f.rho_atm,
            atm: f.atm.gpu_params(),
            strong_sqrt_gamma: f.strong_sqrt_gamma,
        };
        let mail = Mail::new(&cards, 1, None)?;
        let mut me = Self {
            t: ft.tree.t,
            problem,
            options,
            machine,
            matter,
            cards,
            kernels,
            _tables: tables,
            levels: Vec::new(),
            work: Vec::new(),
            mail,
            excised: false,
            resets: [0; 2],
            budget: FluidBudget::default(),
            left: [0.0; 5],
            fallbacks: [0; 2],
            failure: None,
            ring: Ring::default(),
            left_out,
        };
        me.upload_from(ft)?;
        Ok(me)
    }

    /// The layers of points round a block's own in which it has the fluid, and the coupling that may need more.
    fn halo(&self) -> (Halo, Coupling) {
        (Halo::of(self.problem.ghost), self.problem.coupling)
    }

    /// The blocks of these levels, whose shares follow the matter of `ft` as [`MATTER`] says.
    fn plans(&self, ft: &FluidTree, levels: &[Vec<BoxAt>], matter: f64) -> Result<Vec<StarPlan>, String> {
        let (halo, options, speeds) = (self.halo(), &self.options, &self.machine.speeds()[..]);
        let mut plans = Vec::new();
        for (l, boxes) in levels.iter().enumerate() {
            let boxes = boxes.clone();
            let plan = match self.left_out {
                LeftOut::CutAlongZ => StarPlan::cut(boxes, halo, |_| [1, 1, speeds.len()], 0, options, speeds),
                LeftOut::OddCut => StarPlan::cut(boxes, halo, |_| [2, 1, 1], 1, options, speeds),
                _ => StarPlan::following(boxes, halo, options, speeds, &matter_of(ft, l, matter)),
            };
            if self.left_out != LeftOut::OddCut {
                plan.check()?;
            }
            if self.problem.neutrinos() && plans.is_empty() {
                plan.check_outflow(self.problem.ghost)?;
            }
            plans.push(plan);
        }
        Ok(plans)
    }

    /// Whether every card has the memory for these plans (the inner error: which has not). The table is on the cards already.
    fn fit(&self, plans: &[StarPlan], levels: &[Vec<BoxAt>]) -> Result<Result<(), String>, String> {
        let p = &self.problem;
        let run = Physics { ghost: p.ghost, table: p.table.then_some(0), fixed: p.fixed, field: p.field.is_some(), leakage: p.leakage.is_some(), m1: p.m1.is_some(), coupling: p.coupling, reflux: p.reflux, newrad: p.newrad };
        let bytes = memory::bytes_of(plans, levels, run, self.cards.numbers().len())?.1;
        Ok(planner::check_cards(&bytes, &self.machine))
    }

    /// Replace the state by that of `ft`, whose boxes may have moved, merged or come anew: the blocks are planned and made again.
    pub fn upload_from(&mut self, ft: &FluidTree) -> Result<(), String> {
        if let Some(f) = ft.fluids.iter().flatten().find(|f| 3 * f.nc.pow(3) > i32::MAX as usize) {
            return Err(format!("a box of {} points per side is too large: its faces are numbered with 32 bits", f.nc + 1));
        }
        let levels: Vec<Vec<BoxAt>> = ft.tree.levels.iter().map(|l| l.iter().map(|b| BoxAt { join: Default::default(), n: b.grid.n(), h: b.grid.h(), origin: b.origin, parent: b.parent }).collect()).collect();
        let mut plans = self.plans(ft, &levels, self.matter)?;
        // shares that follow the matter are taken only where they fit, so a run needs no more memory than even ones do
        if self.matter > 0.0 && self.fit(&plans, &levels)?.is_err() {
            plans = self.plans(ft, &levels, 0.0)?;
        }
        if self.levels.is_empty() {
            self.fit(&plans, &levels)??;
        }
        // the old blocks go first: both are never on the cards. Their mail must have been copied
        self.synchronize()?;
        let moved = !self.levels.is_empty();
        self.levels.clear();
        self.work.clear();
        self.upload(ft, plans)?;
        if moved && self.left_out == LeftOut::OldPrimitives {
            self.each_block(|on, b| on.card.gpu.stream.memset_zeros(&mut b.q).map_err(err))?;
        }
        let f = &ft.fluids[0][0];
        self.t = ft.tree.t;
        self.excised |= ft.excised();
        self.resets = [ft.covered_resets(), ft.strong_field_resets()];
        self.budget = ft.budget.clone();
        (self.left, self.fallbacks) = (ft.m1_left, [ft.m1_fallbacks, ft.m1_failures]);
        self.problem.strong_sqrt_gamma = f.strong_sqrt_gamma;
        self.set_excision(f.excision_lapse, f.excision_radius, f.excision_centre)
    }

    /// The copies between the cards of this computer while `f` steps the run, each exchange waited for: for measurements, `f` is slower.
    pub fn copying(&mut self, f: impl FnOnce(&mut Self) -> Result<(), String>) -> Result<Copying, String> {
        self.mail.timed(true);
        let done = f(self);
        let copying = self.mail.timed(false);
        done.map(|_| copying)
    }

    /// Wait until every card has finished.
    pub fn synchronize(&self) -> Result<(), String> {
        self.cards.iter().try_for_each(|c| c.synchronize())
    }

    /// The blocks of these plans with the state of `ft` (halos too), the work arrays of every card, and the mail.
    fn upload(&mut self, ft: &FluidTree, plans: Vec<StarPlan>) -> Result<(), String> {
        let mut room = vec![Room { points: 1, cells: 1, rows: 1, boxes: 1 }; self.cards.numbers().end];
        let mut outer_at = vec![Vec::new(); room.len()];
        for (l, plan) in plans.iter().enumerate() {
            let boxes = ft.fluids[l].len();
            let kids = |i: usize| ft.tree.levels.get(l + 1).into_iter().flatten().enumerate().filter(move |c| c.1.parent == i).map(|c| c.0);
            let mut rows = vec![0; room.len()];
            let mut made = Vec::new();
            for spot in plan.spots() {
                let block = self.block(ft, l, plan, spot, kids(spot.bx).next().is_some(), rows[spot.card], &mut outer_at[spot.card])?;
                let r = &mut room[spot.card];
                rows[spot.card] += row_values(&block.own);
                *r = Room { points: r.points.max(block.points()), cells: r.cells.max(block.cells.points()), rows: r.rows.max(rows[spot.card]), boxes: r.boxes.max(boxes) };
                made.push(block);
            }
            let level = Level {
                blocks: made,
                has_children: (0..boxes).map(|i| kids(i).next().is_some()).collect(),
                has_older: (0..boxes).map(|i| !self.problem.fixed && ft.tree.older(l, i).is_some()).collect(),
                budget: vec![FluidBudget::default(); boxes],
                zeroed: vec![None; boxes],
                halos: self.halos(plan)?,
                patches: None,
                upward: None,
                plan: plan.clone(),
            };
            self.levels.push(level);
            if l > 0 {
                self.join_parents(ft, l)?;
            }
        }
        let share = |c: usize| {
            let (card, r, outer_at) = (&self.cards[c], room[c], std::mem::take(&mut outer_at[c]));
            let zeros = |len: usize| card.zeros(len.max(1), WHAT);
            let outer_faces = outer_at.len();
            Ok(Work {
                vert: zeros(VSZ * r.points)?,
                faces: zeros(3 * FLUID * r.cells)?,
                k: zeros(FLUID * r.cells)?,
                faces_ye: zeros(self.problem.ye(3 * r.cells))?,
                k_ye: zeros(self.problem.ye(r.cells))?,
                cs: zeros(STRESS * r.cells)?,
                stress: zeros(if self.problem.fixed { 1 } else { STRESS * r.points })?,
                code: card.indices(&vec![0; r.cells], WHAT)?,
                dm: zeros(r.cells)?,
                fp: zeros(17)?,
                rows: zeros(r.rows)?,
                outer: zeros(STATES * outer_at.len())?,
                outer_at,
                field: match &self.problem.field {
                    None => None,
                    Some(m) => Some(FieldWork {
                        bt: zeros(3 * r.points)?,
                        bc: zeros(3 * r.cells)?,
                        fd: zeros(3 * FDSZ * r.cells)?,
                        g: zeros(r.points)?,
                        k: zeros(FIELD * r.points)?,
                        lim: card.numbers(&vec![m.w_max, m.p_limits as i32 as f64, m.k_cold], WHAT)?,
                    }),
                },
                neutrinos: match self.problem.neutrinos() {
                    false => None,
                    true => Some(NeutrinoWork {
                        kap: zeros(self.problem.with_depths(DEPTHS * r.cells))?,
                        mo: zeros(self.problem.with_radiation(MOMENTS * r.cells))?,
                        faces: zeros(self.problem.with_radiation(3 * RADIATION * r.cells))?,
                        new: zeros(self.problem.with_radiation(RADIATION * r.cells))?,
                        constants: card.numbers(&self.problem.constants, WHAT)?,
                        left: zeros(self.problem.with_radiation(RADIATION * outer_faces))?,
                        counts: card.indices(&vec![0; 2], WHAT)?,
                    }),
                },
                flags: card.indices(&vec![0; FLAGS * RECOVERIES * r.boxes], WHAT)?,
            })
        };
        self.work = self.cards.numbers().map(share).collect::<Result<_, String>>()?;
        for l in 0..self.levels.len() {
            let level = &self.levels[l];
            for exchange in [Some(&level.halos), level.patches.as_ref(), level.upward.as_ref()].into_iter().flatten() {
                self.mail.fit(&self.cards, route::Room::Halos, &exchange.parcel.slots)?;
            }
            if self.problem.fixed {
                // the metric, once
                self.each(l, |on, b| on.metric(b, 0))?;
            }
        }
        Ok(())
    }

    /// Block `spot` of level `l` with its state; `rows`: the card's rows of the budget before its own.
    #[allow(clippy::too_many_arguments)]
    fn block(&self, ft: &FluidTree, l: usize, plan: &StarPlan, spot: &Spot, has_children: bool, rows: usize, outer_at: &mut Vec<usize>) -> Result<Block, String> {
        let (p, card, stored, own) = (&self.problem, &self.cards[spot.card], cells(&spot.stored), plan.own_cells(spot));
        let (f, node) = (&ft.fluids[l][spot.bx], &ft.tree.levels[l][spot.bx]);
        let (n, nc, points, ncells) = (node.grid.n(), f.nc, spot.stored.points(), stored.points());
        // an array of the fluid's state on the block's cells (points); one value for physics the run does not have
        let given = |k: Kept| {
            let v = match (p.kept().contains(&k), k) {
                (false, _) => vec![0.0],
                (true, Kept::Mag) => field_on_brick(f.kept(k), n, &spot.stored),
                (true, _) => {
                    let (v, per_cell) = (f.kept(k), k.values(n) / nc.pow(3));
                    stored.iter().flat_map(|i| &v[per_cell * whole(i, nc)..][..per_cell]).copied().collect()
                }
            };
            card.numbers(&v, WHAT)
        };
        let mask = |m: &[bool]| stored.iter().map(|i| (!m.is_empty() && m[whole(i, nc)]) as i32).collect::<Vec<i32>>();
        let mut list = Slots::default();
        for (face, axis, i) in outer_faces(nc, p.ghost).filter(|x| l == 0 && own.contains(x.2)) {
            list.at.push((axis * ncells + stored.index(i)) as i32);
            list.slot.push(outer_at.len() as i32);
            outer_at.push(face);
        }
        let later = |len: usize| card.zeros(if p.fixed { 1 } else { len }, WHAT);
        let before = if has_children && !p.fixed { history(ft, l, spot.bx)?.map(|raw| on_brick(raw, n, &spot.stored, Z4C_FIELDS)) } else { None };
        let before = match before {
            Some(z) => card.numbers(&z, WHAT)?,
            None => later(Z4C_FIELDS * points)?,
        };
        let weights = node.grid.radpower().filter(|_| l == 0).map(|power| newrad_weights(n, node.grid.h(), power));
        let register = |on: bool| (on && p.reflux).then(|| Ok::<_, String>(Fluxes([card.zeros(3 * FLUID * ncells, WHAT)?, card.zeros(p.ye(3 * ncells), WHAT)?, card.zeros(p.with_radiation(3 * RADIATION * ncells), WHAT)?]))).transpose();
        let region = plan.points.region(spot, l > 0);
        Ok(Block {
            spot: *spot,
            cells: stored,
            own,
            region,
            at_cells: at(&stored, &own),
            at_points: at(&spot.stored, &spot.own),
            at_region: at(&spot.stored, &region),
            z: [card.numbers(&on_brick(node.grid.raw(), n, &spot.stored, Z4C_FIELDS), WHAT)?, before, later(Z4C_FIELDS * points)?],
            u: [given(Kept::U)?, card.zeros(FLUID * ncells, WHAT)?, card.zeros(FLUID * ncells, WHAT)?],
            q: given(Kept::Q)?,
            met: card.zeros(MSZ * ncells, WHAT)?,
            dye: [given(Kept::Dye)?, card.zeros(p.ye(ncells), WHAT)?, card.zeros(p.ye(ncells), WHAT)?],
            ye: given(Kept::Ye)?,
            lt: given(Kept::Temp)?,
            mag: [given(Kept::Mag)?, card.zeros(p.with_field(FIELD * points), WHAT)?, card.zeros(p.with_field(FIELD * points), WHAT)?],
            vm: card.zeros(p.at_points(points), WHAT)?,
            cov: card.indices(&mask(&ft.covered_mask(l, spot.bx)), WHAT)?,
            comp: card.indices(&mask(&ft.composite_mask(l, spot.bx)), WHAT)?,
            w: card.numbers(&weights.map_or(vec![0.0], |w| spot.own.iter().map(|i| w[whole(i, n)]).collect()), WHAT)?,
            outer: List::new(card, &list, WHAT)?,
            rows,
            own_flux: register(has_children)?,
            up_flux: register(l > 0)?,
            band: None,
            neutrinos: Neutrinos {
                tau: [given(Kept::Tau)?, card.zeros(p.with_depths(DEPTHS * ncells), WHAT)?],
                rad: [given(Kept::Rad)?, card.zeros(p.with_radiation(RADIATION * ncells), WHAT)?],
                chi: given(Kept::Chi)?,
                co: card.zeros(p.with_radiation(COEFFICIENTS * ncells), WHAT)?,
            },
            ghosts: None,
            field_ghosts: None,
            means: None,
            sums: None,
            corrected: None,
            field_means: [const { None }; FIELD],
        })
    }

    /// `copies` of `nf` values each, from blocks of `from` to blocks of `to`.
    fn post(&self, copies: &[Copy], from: &StarPlan, to: &StarPlan, nf: usize) -> Result<Post, String> {
        Post::new(&self.cards, self.cards.numbers().end, copies, &from.points.cards(), &to.points.cards(), nf, WHAT)
    }

    /// The exchange within a level: the fluid in the halo cells; the spacetime in the halo points, and of the layers beyond the 3rd χ and the
    /// conformal metric, the lapse, and with the coupling to fourth order the shift.
    fn halos(&self, plan: &StarPlan) -> Result<Exchange, String> {
        let post = |copies: &[Copy], part: Part| Ok::<_, String>((part, self.post(copies, plan, plan, part.values())?));
        let of_cells = plan.halo_cells();
        let mut routes = vec![post(&of_cells, Part::Fluid)?];
        if self.problem.table {
            routes.push(post(&of_cells, Part::Electrons)?);
        }
        if !self.problem.fixed {
            let mut near = plan.halo_points(false);
            if self.left_out == LeftOut::ThirdLayer {
                near.retain(|c| {
                    let s = &plan.spots()[c.to];
                    let i = s.stored.point(c.to_at);
                    (0..3).all(|a| i[a] + HALO > s.own.lo[a] && i[a] < s.own.hi[a] + HALO - 1)
                });
            }
            routes.push(post(&near, Part::Spacetime)?);
            let mut far = plan.halo_points(true);
            if let LeftOut::CouplingLayer { above } = self.left_out {
                // (the outermost layer below, or above, that a block stores)
                far.retain(|c| {
                    let s = &plan.spots()[c.to];
                    let i = s.stored.point(c.to_at);
                    !(0..3).any(|a| if above { i[a] + 1 == s.stored.hi[a] && s.stored.hi[a] > s.own.hi[a] } else { i[a] == s.stored.lo[a] && s.stored.lo[a] < s.own.lo[a] })
                });
            }
            if (self.halo().0.above > HALO || self.problem.coupling == Coupling::FourthOrder) && self.left_out != LeftOut::FourthLayer {
                routes.extend([post(&far, Part::Metric)?, post(&far, Part::Lapse)?]);
                if self.problem.coupling == Coupling::FourthOrder && self.left_out != LeftOut::CouplingShift {
                    routes.push(post(&far, Part::Shift)?);
                }
            }
        }
        if self.problem.field.is_some() {
            // (of the 4th layer only A: the field in the outermost halo cells)
            let (mut near, mut fourth) = (plan.halo_points(false), plan.far_corners());
            if self.left_out == LeftOut::FieldEdges {
                for copies in [&mut near, &mut fourth] {
                    copies.retain(|c| {
                        let s = &plan.spots()[c.to];
                        let i = s.stored.point(c.to_at);
                        (0..3).filter(|&a| i[a] < s.own.lo[a] || i[a] >= s.own.hi[a]).count() < 2
                    });
                }
            }
            routes.push(post(&near, Part::Field)?);
            if self.halo().0.above > HALO && self.left_out != LeftOut::FieldFourthLayer {
                routes.push(post(&fourth, Part::Potential)?);
            }
        }
        // (the sweeps read the next cell, the radiation's faces two)
        if self.problem.leakage.is_some() {
            routes.push(post(&plan.halo_cells_within(1), Part::Depths)?);
        }
        if self.problem.m1.is_some() {
            routes.push(post(&plan.halo_cells_within(2), Part::Radiation)?);
        }
        let left_out = match self.left_out {
            LeftOut::ElectronHalo => Some(Part::Electrons),
            LeftOut::FieldHalo => Some(Part::Field),
            _ => None,
        };
        Ok(Exchange::new(routes, left_out))
    }

    /// What the blocks of level `l` take from their parents and give to them.
    fn join_parents(&mut self, ft: &FluidTree, l: usize) -> Result<(), String> {
        let (above, below) = self.levels.split_at_mut(l);
        let (up, level) = (&mut above[l - 1], &mut below[0]);
        let (plan, p) = (&level.plan, &self.problem);
        let offs: Vec<[usize; 3]> = plan.points.boxes.iter().zip(&ft.fluids[l]).map(|(b, f)| cell_offset(&ft.fluids[l - 1][b.parent], f)).collect();
        let (mut of_cells, mut of_points, mut of_field) = (Vec::new(), Vec::new(), Vec::new());
        for (b, block) in level.blocks.iter_mut().enumerate() {
            let (spot, card) = (block.spot, &self.cards[block.spot.card]);
            let bx = &plan.points.boxes[spot.bx];
            if let Some(from) = plan.ghosts(&spot, offs[spot.bx], p.ghost) {
                of_cells.extend(from.needed.iter().map(|&i| up.plan.copy_cell(bx.parent, i, b, from.patch.index(i))));
                let patch = || Ok::<_, String>([card.zeros(FLUID * from.patch.points(), WHAT)?, card.zeros(p.ye(from.patch.points()), WHAT)?]);
                let cells = from.patch.points();
                let rad = || card.zeros(p.with_radiation(RADIATION * cells), WHAT);
                block.ghosts = Some(Ghosts { patch: from.patch, off: offs[spot.bx], old: patch()?, new: patch()?, rad: [rad()?, rad()?], tau: card.zeros(p.with_depths(DEPTHS * cells), WHAT)? });
            }
            let pn = up.plan.points.boxes[bx.parent].n;
            if let Some(from) = plan.field_ghosts(&spot, offs[spot.bx], p.ghost, pn).filter(|_| p.field.is_some()) {
                of_field.extend(from.needed.iter().map(|&i| up.plan.points.copy(bx.parent, i, b, from.patch.index(i))));
                let patch = || card.zeros(FIELD * from.patch.points(), WHAT);
                block.field_ghosts = Some(FieldGhosts { patch: from.patch, off: offs[spot.bx], old: patch()?, new: patch()? });
            }
            if p.fixed {
                continue;
            }
            let interior = bx.interior();
            let found = Interpolation::new(&plan.points, &up.plan.points, &spot, false, |i| !interior.contains(i));
            if let Some(ip) = found.map_err(|e| format!("box at {:?}: {e}", bx.origin))? {
                of_points.extend(ip.copies(&up.plan.points, bx.parent, b));
                let patch = || card.zeros(Z4C_FIELDS * ip.patch.points(), WHAT);
                // (it becomes the older one when the parent's next step begins)
                let old = match ft.tree.older(l, spot.bx) {
                    Some(raw) => card.numbers(&on_brick(raw, up.plan.points.boxes[bx.parent].n, &ip.patch, Z4C_FIELDS), WHAT)?,
                    None => patch()?,
                };
                block.band = Some(Band { from: FromParent::new(card, &ip, WHAT)?, older: patch()?, old, new: patch()? });
            }
        }
        if p.leakage.is_some() {
            plan.check_depths(&offs, p.ghost)?;
        }
        let Upward { children, fine, cell, face, means, sums } = plan.upward(&up.plan, &offs, p.ghost)?;
        let on = |spot: &Spot| &self.cards[spot.card];
        let room = |spot: &Spot, count: usize, quantities: usize| p.quantities(count).into_iter().take(quantities).map(|len| on(spot).zeros(len, WHAT)).collect::<Result<Vec<_>, String>>();
        let sums_of = |spot: &Spot, places: Vec<i32>, quantities: usize| -> Result<Option<Sums>, String> {
            let count = places.len();
            (count > 0).then(|| Ok(Sums { at: on(spot).indices(&places, WHAT)?, count, out: room(spot, count, quantities)? })).transpose()
        };
        for ((block, children), fine) in level.blocks.iter_mut().zip(children).zip(fine) {
            block.means = sums_of(&block.spot, children, QUANTITIES)?;
            if p.reflux {
                block.sums = sums_of(&block.spot, fine, FLOWING)?;
            }
        }
        for ((block, cell), face) in up.blocks.iter_mut().zip(cell).zip(face).filter(|((_, cell), _)| p.reflux && !cell.is_empty()) {
            let (card, count) = (on(&block.spot), cell.len());
            block.corrected = Some(Corrected { cell: card.indices(&cell, WHAT)?, face: card.indices(&face, WHAT)?, count, sums: room(&block.spot, count, FLOWING)? });
        }
        let mut of_entries = Vec::new();
        if p.field.is_some() {
            for (k, (places, copies)) in plan.field_upward(&up.plan, &offs, p.ghost).into_iter().enumerate() {
                for (block, at) in level.blocks.iter_mut().zip(places).filter(|(_, at)| !at.is_empty()) {
                    let card = on(&block.spot);
                    block.field_means[k] = Some(FieldMeans { at: card.indices(&at, WHAT)?, count: at.len(), out: card.zeros(at.len(), WHAT)? });
                }
                of_entries.push(copies);
            }
        }
        let (up, plan) = (above[l - 1].plan.clone(), below[0].plan.clone());
        let (table, fixed) = (self.problem.table, self.problem.fixed);
        let below = |copies: &[Copy], part: Part| Ok::<_, String>((part, self.post(copies, &up, &plan, part.values())?));
        let back = |copies: &[Copy], part: Part| Ok::<_, String>((part, self.post(copies, &plan, &up, part.values())?));
        let (mut patches, mut upward) = (vec![below(&of_cells, Part::Fluid)?], vec![back(&means, Part::Fluid)?]);
        if table {
            patches.push(below(&of_cells, Part::Electrons)?);
            upward.push(back(&means, Part::Electrons)?);
        }
        if !fixed {
            patches.push(below(&of_points, Part::Spacetime)?);
            upward.push(back(&plan.points.restriction(&up.points), Part::Spacetime)?);
        }
        if self.problem.field.is_some() {
            patches.push(below(&of_field, Part::Field)?);
        }
        for (k, copies) in of_entries.iter().enumerate() {
            upward.push(back(copies, Part::Entry(k))?);
        }
        // (before the parent's M1 step only these two travel, after its step all but the depths)
        if self.problem.m1.is_some() {
            patches.push(below(&of_cells, Part::Radiation)?);
            upward.extend([back(&means, Part::Radiation)?, back(&means, Part::Chi)?]);
        }
        if self.problem.leakage.is_some() {
            patches.push(below(&of_cells, Part::Depths)?);
            upward.push(back(&means, Part::Depths)?);
        }
        if self.problem.reflux {
            upward.push(back(&sums, Part::FluidFaces)?);
            if table {
                upward.push(back(&sums, Part::ElectronFaces)?);
            }
            if self.problem.m1.is_some() {
                upward.push(back(&sums, Part::RadiationFaces)?);
            }
        }
        let left_out = match self.left_out {
            LeftOut::Means => Some(Part::Fluid),
            LeftOut::FaceSums => Some(Part::FluidFaces),
            LeftOut::ElectronFaces => Some(Part::ElectronFaces),
            LeftOut::FieldMeans => Some(Part::Entry(2)),
            LeftOut::RadiationMeans => Some(Part::Radiation),
            LeftOut::RadiationFaces => Some(Part::RadiationFaces),
            _ => None,
        };
        (self.levels[l].patches, self.levels[l].upward) = (Some(Exchange::new(patches, None)), Some(Exchange::new(upward, left_out)));
        Ok(())
    }

    /// The hydro-excision, as `FluidTree::set_excision`.
    pub fn set_excision(&mut self, lapse: f64, radius: f64, centre: [f64; 3]) -> Result<(), String> {
        let p = &self.problem;
        let fp = [&[p.gamma, p.rho_atm, lapse, radius], &centre[..], &p.atm, &[p.strong_sqrt_gamma]].concat();
        self.cards.iter().zip(&mut self.work).try_for_each(|(card, w)| card.gpu.stream.memcpy_htod(&fp, &mut w.fp).map_err(err))
    }

    /// `f` for block `b` of level `l`.
    fn with(&mut self, l: usize, b: usize, f: impl FnOnce(&mut On, &mut Block) -> Result<(), String>) -> Result<(), String> {
        let (above, below) = self.levels.split_at_mut(l);
        let Level { plan, blocks, .. } = &mut below[0];
        let block = &mut blocks[b];
        let (c, bx) = (block.spot.card, &plan.points.boxes[block.spot.bx]);
        let parent = above.last().map_or(0, |up| up.plan.points.boxes[bx.parent].n);
        let mut on = On { card: &self.cards[c], f: &self.kernels[c], p: &self.problem, bx, refined: l > 0, parent, w: &mut self.work[c] };
        f(&mut on, block)
    }

    /// `f` for every block of level `l`.
    fn each(&mut self, l: usize, mut f: impl FnMut(&mut On, &mut Block) -> Result<(), String>) -> Result<(), String> {
        (0..self.levels[l].blocks.len()).try_for_each(|b| self.with(l, b, &mut f))
    }

    /// `f` for every block.
    fn each_block(&mut self, mut f: impl FnMut(&mut On, &mut Block) -> Result<(), String>) -> Result<(), String> {
        (0..self.levels.len()).try_for_each(|l| self.each(l, &mut f))
    }

    /// Whether a failure ends the step here.
    fn over(&self) -> bool {
        self.failure.as_ref().is_some_and(|f| f.first)
    }

    /// One step of the coarsest level by `dt`, as `FluidTree::step`. A failed recovery stops the step at once if no box that one card steps
    /// earlier can still fail; else the step is completed and the failure that one card meets first is reported (what the blocks then
    /// hold is not what one card holds, whose other boxes have not stepped on).
    pub fn step(&mut self, dt: f64) -> roemer_core::Result<()> {
        self.failure = None;
        self.ring.next_step();
        self.advance(0, dt, 0.0, 0.0, &mut Vec::new())?;
        self.collect_fallbacks()?;
        if let Some(failure) = self.failure.take() {
            self.ring.stopped(&failure.when);
            return Err(failure.error);
        }
        // the boxes' budgets into the run's, in (level, index) order
        for level in &mut self.levels {
            for (i, bx) in level.plan.points.boxes.iter().enumerate() {
                let nc = bx.n - 1;
                let mut of_box = std::mem::take(&mut level.budget[i]);
                of_box.first_zero_flux = level.zeroed[i].take().map(|face| {
                    let x = face_centre(nc, bx.h, bx.origin, face / nc.pow(3), face % nc.pow(3));
                    [self.t, x[0], x[1], x[2]]
                });
                self.budget.add(&of_box);
            }
        }
        self.t += dt;
        Ok(())
    }

    /// `FluidTree`'s `advance` for every box of level l at once: one step by dt from the fraction s0 of the parent's step, ds of it
    /// long, then the finer levels' two half steps and their corrections. `halves`: which half step of its parent's each refined
    /// level is in.
    fn advance(&mut self, l: usize, dt: f64, s0: f64, ds: f64, halves: &mut Vec<usize>) -> Result<(), String> {
        let has_finer = l + 1 < self.levels.len();
        if has_finer {
            self.each(l, |on, b| on.clear(&mut b.own_flux))?;
        }
        if self.problem.neutrinos() {
            self.neutrinos(l, dt, s0, ds)?;
        }
        if has_finer {
            self.take_from_parents(l + 1, false, |p| !p.of_neutrinos())?;
        }
        if l > 0 {
            // the parent may have been corrected since the ghost cells were last filled
            self.fill(l, None, s0)?;
        }
        // (a, b, c) of u <- a*u0 + b*u_stage + c*rate, the weight of its fluxes, and the fraction of the step it reaches
        let stages = [((1.0, 0.0, dt), dt / 6.0, 1.0), ((0.75, 0.25, 0.25 * dt), dt / 6.0, 0.5), ((1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0 * dt), 2.0 / 3.0 * dt, 1.0)];
        for (k, (sum, weight, frac)) in stages.into_iter().enumerate() {
            self.each(l, |on, b| on.stage(b, Stage { k, sum, weight, lambda: dt / on.bx.h }))?;
            if l > 0 {
                self.fill(l, Some(k), s0 + frac * ds)?;
            } else {
                if k + 1 == READ.len() {
                    self.each(l, |on, b| on.end_step(b, WRITE[k]))?;
                }
                self.exchange(l, |p| !p.of_neutrinos(), WRITE[k])?;
            }
        }
        let left_out = self.left_out;
        self.each(l, |on, b| on.recover(b, false, left_out))?;
        if l == 0 {
            self.collect_left(dt)?;
        }
        self.collect(l, dt, false, halves)?;
        if self.over() {
            return Ok(());
        }
        if !has_finer {
            self.keep_in_ring(l, dt, halves);
        }
        if has_finer {
            self.take_from_parents(l + 1, true, |p| p != Part::Depths)?;
            self.each(l + 1, |on, b| on.clear(&mut b.up_flux))?;
            for half in 0..2 {
                halves.push(half);
                self.advance(l + 1, 0.5 * dt, 0.5 * half as f64, 0.5, halves)?;
                halves.pop();
                if self.over() {
                    return Ok(());
                }
            }
            self.give_to_parents(l + 1)?;
            self.exchange(l, |p| !p.of_neutrinos(), 0)?;
            let has_children = self.levels[l].has_children.clone();
            self.each(l, |on, b| if has_children[b.spot.bx] { on.recover(b, true, left_out) } else { Ok(()) })?;
            self.collect(l, dt, true, halves)?;
        }
        Ok(())
    }

    /// The states before a step of level l − 1, or `after` it, into the patches of level l: the parts that are `wanted`, which lie side
    /// by side.
    fn take_from_parents(&mut self, l: usize, after: bool, wanted: impl Fn(Part) -> bool) -> Result<(), String> {
        let (above, below) = self.levels.split_at_mut(l);
        let Level { blocks, patches, .. } = &mut below[0];
        let patches = patches.as_ref().expect("a refined level");
        if !after && wanted(Part::Spacetime) {
            blocks.iter_mut().filter_map(|b| b.band.as_mut()).for_each(|band| std::mem::swap(&mut band.older, &mut band.old));
        }
        let sources = |p: Part| above[l - 1].blocks.iter().map(move |b| part(p, b, 0));
        patches.send(&self.cards, &mut self.mail, &wanted, sources, Tag::new(What::Patches, l, after as usize), self.left_out)?;
        for (i, b) in blocks.iter_mut().enumerate() {
            let card = &self.cards[b.spot.card];
            for (r, p) in patches.routes(&wanted) {
                let of_ghosts = b.ghosts.as_mut().map(|g| if after { &mut g.new } else { &mut g.old });
                let patch = match p {
                    Part::Fluid => of_ghosts.map(|[u, _]| u),
                    Part::Electrons => of_ghosts.map(|[_, ye]| ye),
                    Part::Radiation => b.ghosts.as_mut().map(|g| &mut g.rad[after as usize]),
                    Part::Depths => b.ghosts.as_mut().map(|g| &mut g.tau),
                    Part::Field => b.field_ghosts.as_mut().map(|g| if after { &mut g.new } else { &mut g.old }),
                    _ => b.band.as_mut().map(|b| if after { &mut b.new } else { &mut b.old }),
                };
                let Some(patch) = patch else { continue };
                spoil(card, &mut patch.as_view_mut());
                patches.parcel.deliver(&self.cards, &mut self.mail, r, i, &mut patch.as_view_mut(), self.left_out)?;
            }
        }
        Ok(())
    }

    /// The band (after stage k) and the ghost cells of level l at the fraction `s` of the parents' step, then the halos: the points
    /// first, because the ghost cells' fall-back needs the metric there. Without a stage: at the start of a step.
    fn fill(&mut self, l: usize, stage: Option<usize>, s: f64) -> Result<(), String> {
        let (state, left_out) = (stage.map_or(0, |k| WRITE[k]), self.left_out);
        // (the stage or the recovery after this takes the metric computed here)
        let metric = !self.problem.fixed && self.problem.prolongation == MC;
        let early = metric && left_out == LeftOut::MetricEarly;
        let (band, field) = (!self.problem.fixed && stage.is_some(), self.problem.field.is_some() && (stage.is_some() || left_out != LeftOut::FieldAtStart));
        if band {
            let has_older = self.levels[l].has_older.clone();
            self.each(l, |on, b| on.band(b, state, has_older[b.spot.bx], s))?;
            if stage == Some(READ.len() - 1) {
                self.each(l, |on, b| on.end_step(b, state))?;
            }
            if early {
                self.each(l, |on, b| on.metric(b, state))?;
            }
        }
        if self.problem.field.is_some() {
            self.each(l, |on, b| on.field_ghosts(b, state, s, left_out))?;
        }
        // (the parts that do not change stay where they are)
        self.exchange(l, |p| if p.of_field() { field } else { band && !p.of_cells() && !p.of_neutrinos() }, state)?;
        if left_out == LeftOut::GhostsLate {
            self.exchange(l, Part::of_cells, state)?;
        }
        self.each(l, |on, b| {
            if metric && !(early && stage.is_some()) {
                on.metric(b, state)?;
            }
            on.ghosts(b, state, s, left_out)?;
            if early {
                on.metric(b, state)?;
            }
            Ok(())
        })?;
        if left_out == LeftOut::GhostsLate {
            return Ok(());
        }
        self.exchange(l, Part::of_cells, state)
    }

    /// The restriction and the refluxing of level l into its parents.
    fn give_to_parents(&mut self, l: usize) -> Result<(), String> {
        self.each(l, |on, b| on.gather(b))?;
        let (above, below) = self.levels.split_at_mut(l);
        let Level { blocks, upward, has_older, .. } = &mut below[0];
        let upward = upward.as_ref().expect("a refined level");
        // (a block without such sums packs nothing)
        let sources = |p: Part| {
            blocks.iter().map(move |b| {
                let sums = if p.of_faces() { &b.sums } else { &b.means };
                match (p, p.quantity().zip(sums.as_ref())) {
                    (Part::Entry(k), _) => b.field_means[k].as_ref().map_or_else(|| part(p, b, 0), |m| m.out.as_view()),
                    (_, Some((v, sums))) => sums.out[v].as_view(),
                    (_, None) => part(p, b, 0),
                }
            })
        };
        upward.send(&self.cards, &mut self.mail, |_| true, sources, Tag::new(What::Restriction, l, 0), self.left_out)?;
        for (i, b) in above[l - 1].blocks.iter_mut().enumerate() {
            for (r, p) in upward.routes(|_| true) {
                let mut to = match (p.of_faces(), &mut b.corrected) {
                    (false, _) => part_mut(p, b, 0),
                    (true, Some(c)) => c.sums[p.quantity().expect("of faces")].as_view_mut(),
                    (true, None) => continue,
                };
                upward.parcel.deliver(&self.cards, &mut self.mail, r, i, &mut to, self.left_out)?;
            }
        }
        if !self.problem.fixed {
            has_older.fill(true);
        }
        self.each(l - 1, |on, b| on.reflux(b))
    }

    /// The parts that are `wanted` of the exchange within level l, of state `k`, from the blocks that own the values.
    fn exchange(&mut self, l: usize, wanted: impl Fn(Part) -> bool, k: usize) -> Result<(), String> {
        let Self { cards, levels, mail, left_out, .. } = self;
        let Level { blocks, halos, .. } = &mut levels[l];
        let sources = |p: Part| blocks.iter().map(move |b| part(p, b, k));
        halos.send(cards, mail, &wanted, sources, Tag::new(What::Halos, l, k), *left_out)?;
        for (i, b) in blocks.iter_mut().enumerate() {
            for (r, p) in halos.routes(&wanted) {
                halos.parcel.deliver(cards, mail, r, i, &mut part_mut(p, b, k), *left_out)?;
            }
        }
        Ok(())
    }

    /// What the cards report of level l's step by `dt` (`closing`: of the recovery after the children's corrections): the outflow
    /// of level 0, the interventions, a failed recovery. The sums run in the order of `fluid_budget::reduce_box` and
    /// `fluid_budget::boundary_rows`.
    fn collect(&mut self, l: usize, dt: f64, closing: bool, halves: &[usize]) -> Result<(), String> {
        let Level { plan, blocks, has_children, .. } = &self.levels[l];
        let boxes = &plan.points.boxes;
        let stepped: Vec<bool> = has_children.iter().map(|&children| children || !closing).collect();
        let outflow = l == 0 && !closing;
        let m = boxes[0].n - 1 - 2 * self.problem.ghost;
        let mut flux = vec![0.0; if outflow { STATES * 6 * m * m } else { 0 }];
        // (the recovery with a magnetic field is not counted in the budget, on one card neither)
        let counted = self.problem.field.is_none();
        let mut rows: Vec<Vec<[f64; 2]>> = boxes.iter().zip(&stepped).map(|(b, &on)| vec![[0.0; 2]; if on && counted { PATHS * (b.n - 1).pow(2) } else { 0 }]).collect();
        let mut flags = vec![[[0i32; FLAGS]; RECOVERIES]; boxes.len()];
        for (c, w) in self.work.iter_mut().enumerate() {
            let s = &self.cards[c].gpu.stream;
            if outflow {
                for (i, v) in s.clone_dtoh(&w.outer).map_err(err)?.chunks_exact(w.outer_at.len().max(1)).enumerate() {
                    w.outer_at.iter().zip(v).for_each(|(face, v)| flux[i * 6 * m * m + face] = *v);
                }
            }
            let mine = || blocks.iter().filter(|b| b.spot.card == c && stepped[b.spot.bx] && counted);
            let len = mine().map(|b| b.rows + row_values(&b.own)).max().unwrap_or(0);
            let theirs = if len > 0 { s.clone_dtoh(&w.rows.slice(0..len)).map_err(err)? } else { Vec::new() };
            for b in mine() {
                let (lo, size, nc) = (b.own.lo, b.own.size(), boxes[b.spot.bx].n - 1);
                for (t, v) in theirs[b.rows..b.rows + row_values(&b.own)].chunks_exact(2).enumerate() {
                    let (path, i, j) = (t / (size[0] * size[1]), t / size[1] % size[0], t % size[1]);
                    let row = &mut rows[b.spot.bx][(path * nc + lo[0] + i) * nc + lo[1] + j];
                    (row[0], row[1]) = (row[0] + v[0], row[1] + v[1]);
                }
            }
            for (all, one) in flags.iter_mut().flatten().zip(s.clone_dtoh(&w.flags).map_err(err)?.chunks_exact(FLAGS)) {
                (1..5).for_each(|k| all[k] += one[k]);
                (5..FLAGS).for_each(|k| all[k] = all[k].max(one[k]));
            }
            s.memset_zeros(&mut w.flags).map_err(err)?;
        }
        if outflow {
            for (stage, weight) in [dt / 6.0, dt / 6.0, 2.0 / 3.0 * dt].into_iter().enumerate() {
                let sums: Vec<f64> = flux[stage * 6 * m * m..][..6 * m * m].chunks_exact(m).map(row_sum).collect();
                self.budget.outflow += stage_outflow(&sums, weight, boxes[0].h);
            }
        }
        for i in (0..stepped.len()).filter(|&i| stepped[i]) {
            self.count(l, i, &rows[i], &flags[i], closing, halves)?;
            if self.over() {
                break;
            }
        }
        Ok(())
    }

    /// What box (l, i) reports, from its rows of the budget and the flags of its recoveries.
    fn count(&mut self, l: usize, i: usize, rows: &[[f64; 2]], flags: &[[i32; FLAGS]; RECOVERIES], closing: bool, halves: &[usize]) -> Result<(), String> {
        let count = |k: usize| flags.iter().map(|f| f[k] as u64).sum::<u64>();
        self.excised |= count(1) != 0;
        self.resets = [self.resets[0] + count(2), self.resets[1] + count(3)];
        if let Some(cell) = flags.iter().find_map(|f| failed_point(f[FLAGS - 1])) {
            let when = self.when(l, i, closing, halves);
            if self.failure.as_ref().is_none_or(|f| when < f.when) {
                self.failure = Some(Failure { when, error: roemer_core::Error::in_box(l, i, self.message(l, i, cell)?), first: self.is_first(l, i) });
            }
        }
        let level = &mut self.levels[l];
        let (h, nc, budget) = (level.plan.points.boxes[i].h, level.plan.points.boxes[i].n - 1, &mut level.budget[i]);
        for (path, rows) in rows.chunks_exact(nc * nc).enumerate() {
            let (mut mass, mut cells) = (0.0, 0);
            for plane in rows.chunks_exact(nc) {
                let (mut plane_mass, mut plane_count) = (0.0, 0.0);
                for [a, b] in plane {
                    plane_mass += a;
                    plane_count += b;
                }
                mass += plane_mass;
                cells += plane_count as u64;
            }
            budget.cells[path] += cells;
            budget.mass[path] += mass * (h * h * h);
        }
        budget.zero_fluxes += count(4);
        if let Some(first) = flags.iter().map(|f| f[5] as usize).max().filter(|f| *f != 0) {
            level.zeroed[i].get_or_insert(3 * nc.pow(3) - first);
        }
        Ok(())
    }

    /// The place of a box's step, or of its `closing` recovery, among all those of a step of level 0 on one card: a box steps, then
    /// its children one after another, two half steps each, then its closing recovery.
    fn when(&self, l: usize, i: usize, closing: bool, halves: &[usize]) -> Vec<usize> {
        let mut path = vec![i; l + 1];
        for k in (0..l).rev() {
            path[k] = self.levels[k + 1].plan.points.boxes[path[k + 1]].parent;
        }
        let mut when: Vec<usize> = path[1..].iter().zip(halves).flat_map(|(&bx, &half)| [1, bx, half]).collect();
        when.push(if closing { 2 } else { 0 });
        when
    }

    /// Whether no box on the way from the root to box (l, i) has a sibling that one card steps before it.
    fn is_first(&self, l: usize, i: usize) -> bool {
        let mut bx = i;
        (1..=l).rev().all(|k| {
            let boxes = &self.levels[k].plan.points.boxes;
            let parent = boxes[bx].parent;
            let first = boxes[..bx].iter().all(|b| b.parent != parent);
            bx = parent;
            first
        })
    }

    /// The message of a recovery that failed in this cell of box (l, i).
    fn message(&self, l: usize, i: usize, cell: usize) -> Result<String, String> {
        let level = &self.levels[l];
        let bx = &level.plan.points.boxes[i];
        let nc = bx.n - 1;
        let c = [cell / (nc * nc), cell / nc % nc, cell % nc];
        let b = level.blocks.iter().find(|b| b.spot.bx == i && b.own.contains(c)).expect("every cell has an owner");
        let (s, p) = (&self.cards[b.spot.card].gpu.stream, b.cells.index(c));
        let u = s.clone_dtoh(&b.u[0].slice(FLUID * p..FLUID * (p + 1))).map_err(err)?;
        let met = s.clone_dtoh(&b.met.slice(MSZ * p..MSZ * (p + 1))).map_err(err)?;
        Ok(crate::fluid_tree::failure(l, i, c, nc, bx.h, bx.origin, &u, &met))
    }

    /// State `k` of the spacetime of box (l, i), as `Z4cGrid::raw`.
    fn spacetime(&self, l: usize, i: usize, k: usize) -> Result<Vec<f64>, String> {
        let level = &self.levels[l];
        let mut raw = vec![0.0; Z4C_FIELDS * level.plan.points.boxes[i].n.pow(3)];
        for b in level.blocks.iter().filter(|b| b.spot.bx == i) {
            self.points_of(&b.spot, &b.z[k], &mut raw)?;
        }
        Ok(raw)
    }

    /// The own points of a block's array `z` of the spacetime into its box's raw values.
    fn points_of(&self, spot: &Spot, z: &CudaSlice<f64>, raw: &mut [f64]) -> Result<(), String> {
        let z = self.cards[spot.card].gpu.stream.clone_dtoh(z).map_err(err)?;
        let (n, points) = ((raw.len() / Z4C_FIELDS) as f64, spot.stored.points());
        let n = n.cbrt().round() as usize;
        for i in spot.own.iter() {
            let (p, q) = (whole(i, n), spot.stored.index(i));
            (0..Z4C_FIELDS).for_each(|v| raw[p * Z4C_FIELDS + v] = z[v * points + q]);
        }
        Ok(())
    }

    /// Copy the state into `ft`, which has the same boxes, as [`crate::fluid_tree::GpuFluidTree::download_into`].
    pub fn download_into(&self, ft: &mut FluidTree) -> Result<(), String> {
        for (l, level) in self.levels.iter().enumerate() {
            for (i, bx) in level.plan.points.boxes.iter().enumerate() {
                assert_eq!((ft.tree.levels[l][i].grid.n(), ft.tree.levels[l][i].origin), (bx.n, bx.origin), "box ({l}, {i}): the layouts differ");
                if !self.problem.fixed {
                    ft.tree.levels[l][i].grid.raw_mut().copy_from_slice(&self.spacetime(l, i, 0)?);
                }
                let older = if level.has_older[i] { Some(self.spacetime(l - 1, bx.parent, BEFORE)?) } else { None };
                ft.tree.set_older(l, i, older);
                ft.fluids[l][i].excised = self.excised;
            }
            for b in &level.blocks {
                let read = |v: &CudaSlice<f64>| self.cards[b.spot.card].gpu.stream.clone_dtoh(v).map_err(err);
                let f = &mut ft.fluids[l][b.spot.bx];
                for k in self.problem.kept() {
                    let (from, n) = (read(b.kept(k))?, f.nc + 1);
                    if k == Kept::Mag {
                        for i in b.spot.own.iter() {
                            let (p, at) = (whole(i, n), b.spot.stored.index(i));
                            (0..FIELD).for_each(|c| f.mag[c * n.pow(3) + p] = from[c * b.points() + at]);
                        }
                    } else {
                        let (nc, per_cell) = (f.nc, k.values(n) / f.nc.pow(3));
                        let to = f.kept_mut(k);
                        for i in b.own.iter() {
                            to[per_cell * whole(i, nc)..][..per_cell].copy_from_slice(&from[per_cell * b.cells.index(i)..][..per_cell]);
                        }
                    }
                }
            }
            if self.problem.neutrinos() || self.problem.field.is_some() {
                // (the observers of the neutrinos and of the magnetic field read the cells' metric and field of this state)
                for (f, node) in ft.fluids[l].iter_mut().zip(&ft.tree.levels[l]) {
                    if !self.problem.fixed {
                        f.refresh_metric(&node.grid);
                    }
                    if self.problem.field.is_some() {
                        f.refresh_fields();
                    }
                }
            }
        }
        ft.tree.t = self.t;
        [ft.resets_covered, ft.resets_strong] = self.resets;
        ft.budget = self.budget.clone();
        ft.m1_left = self.left;
        [ft.m1_fallbacks, ft.m1_failures] = self.fallbacks;
        Ok(())
    }

    /// Whether the excision has acted, as `FluidTree::excised`.
    pub fn excised(&self) -> bool {
        self.excised
    }

    /// The rest-mass budget since the start of the run, as `FluidTree::budget`.
    pub fn budget(&self) -> FluidBudget {
        self.budget.clone()
    }

    /// The cards and the blocks on them, for the run's log; then the numbers they were shared with.
    pub fn describe(&self) -> String {
        let blocks = run::describe(self.cards.iter().map(|c| (c.number, &c.name[..], true)), self.levels.iter().map(|l| l.plan.spots()));
        std::iter::once(blocks).chain(self.machine.describe()).collect::<Vec<_>>().join("\n")
    }
}

impl Drop for BlockedFluidTree {
    /// A card may still be copying from another card's mail.
    fn drop(&mut self) {
        let _ = self.synchronize();
    }
}

/// The kernel program of a star's fluid in blocks.
#[cfg(test)]
pub(crate) fn fluid_program(field: bool, neutrinos: bool, coupling: Coupling) -> String {
    fluid_source(LeftOut::Nothing, field, neutrinos, coupling)
}

/// `fluid_cells.cu` for blocks: where a kernel takes a brick, its numbers follow the box's size.
fn fluid_source(left_out: LeftOut, field: bool, neutrinos: bool, coupling: Coupling) -> String {
    let brick = "sx sy sz mx my mz lx ly lz px py pz".replace(' ', ", int ");
    let points = if field || coupling == Coupling::FourthOrder { POINTS_SRC } else { "" };
    let cells = [FLUID_CELLS_SRC, points, if neutrinos { LEAKAGE_SRC } else { "" }, if neutrinos { M1_SRC } else { "" }, if field { MHD_SRC } else { "" }].join("\n");
    let cells = cells.replace("BRICK int nc", &format!("int nc, int {brick}")).replace("BRICK int n,", &format!("int n, int {brick},"));
    let cells = cells.replace("BRICK int n)", &format!("int n, int {brick})"));
    let patch = "int qx, int qy, int qz, int rx, int ry, int rz";
    let cells = cells.replace("PATCH int pnc", patch).replace("PATCH_IN int pnc", &format!("{patch}, int pnc"));
    // (the mistakes of the tests)
    let cells = match left_out {
        LeftOut::HalosCounted => cells.replace("&& FC_OWNED(p)", ""),
        LeftOut::HaloRecovery => cells.replace("#define FC_RECOVERED(p) true", "#define FC_RECOVERED(p) FC_OWNED(p)"),
        LeftOut::CouplingChi => cells.replace("#define FC_STRESS_REACH 2", "#define FC_STRESS_REACH 1"),
        _ => cells,
    };
    coupled_source(format!("#define FLUID_BLOCKS\n{}\n{cells}\n{}", kernel_source(), include_str!("star_fluid.cu")), coupling)
}

/// The state of box (l, i) before its last step, which its children keep as their time history; None if they have none.
fn history(ft: &FluidTree, l: usize, i: usize) -> Result<Option<&[f64]>, String> {
    let mut all = (0..ft.tree.levels[l + 1].len()).filter(|&c| ft.tree.levels[l + 1][c].parent == i).filter_map(|c| ft.tree.older(l + 1, c));
    let first = all.next();
    match all.any(|o| first.is_some_and(|f| f.iter().zip(o).any(|(a, b)| a.to_bits() != b.to_bits()))) {
        true => Err(format!("level {}: children of box {i} with different time histories", l + 1)),
        false => Ok(first),
    }
}

/// The cells of level l where the density is above the atmosphere's; none are looked for if they are no `extra` work.
fn matter_of(ft: &FluidTree, l: usize, extra: f64) -> Matter {
    let cells = |f: &CellFluid| f.q.iter().map(|q| q[0] > f.rho_atm).collect();
    Matter { extra, cells: if extra > 0.0 { ft.fluids[l].iter().map(cells).collect() } else { Vec::new() } }
}

/// Values of a block's rows of the budget: two for every path and column of its cells.
fn row_values(own: &Brick) -> usize {
    let s = own.size();
    2 * PATHS * s[0] * s[1]
}

/// The outer faces of the active cells of a box: the face's place in the order of `fluid_budget::boundary_rows`, its axis, and
/// the cell above it.
fn outer_faces(nc: usize, ghost: usize) -> impl Iterator<Item = (usize, usize, [usize; 3])> {
    let m = nc - 2 * ghost;
    (0..6 * m * m).map(move |face| {
        let (axis, side, i, j) = (face / (2 * m * m), face / (m * m) % 2, face / m % m, face % m);
        let mut c = [0; 3];
        c[axis] = if side == 0 { ghost } else { nc - ghost };
        c[(axis + 1) % 3] = ghost + i;
        c[(axis + 2) % 3] = ghost + j;
        (face, axis, c)
    })
}

/// The sum from +0.0, one after another.
fn row_sum(v: &[f64]) -> f64 {
    v.iter().fold(0.0, |s, x| s + x)
}

#[cfg(test)]
mod tests;
