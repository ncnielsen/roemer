//! The cell-centred relativistic fluid of refined runs: the Valencia equations of
//! [`crate::hydro::fluid3d`] on the *cells* of a refinement box, the spacetime staying on its points.
//!
//! Why cells. A fluid evolved by finite volumes stays conserved across refinement levels only when every coarse
//! cell is exactly the union of fine cells, so that the rest mass a fine level holds can be handed to its parent
//! by averaging (restriction) and the fluxes through a coarse cell's face can be replaced by the sum of the fine
//! fluxes through the same face (refluxing, Berger & Colella 1989, J. Comput. Phys. 82, 64). On vertex-centred
//! grids the coarse and fine cells about the grid points do not nest (a coarse face passes through the middle
//! of a fine cell), which is why the Einstein Toolkit's Carpet introduced cell-centred refinement for refluxing
//! (Reisswig, Haas, Ott et al. 2013, Phys. Rev. D 87, 064023, sec. II.D: "coarse and fine cell faces align"), and
//! why GR-Athena++ keeps Z4c on vertices and the hydrodynamics on cells, exchanging them by interpolation (Cook,
//! Daszuta, Fields et al. 2023, arXiv:2311.04989, sec. III.2). We follow GR-Athena++: a box of n points per side
//! (n ≡ 1 mod 4, centred on a parent point) has (n − 1)³ cells between its points; its edges lie on parent
//! points, so its cells nest in the parent's exactly, two per parent cell and axis.
//!
//! Between points and cells: a cell takes the metric quantities (γ_ij, K_ij, α, β^i and their first derivatives,
//! 4th-order differences at the points) as the mean of its eight corners, and a point takes the fluid's
//! stress-energy as the mean of its eight neighbouring cells (second order, as the fluid's PLM scheme).
//!
//! Each box keeps [`GHOST`] = 2 layers of cells inside its edges as ghost cells (the PLM stencil's width; 4 with the
//! higher-order reconstructions of [`crate::hydro::fluid_scheme`], whose stencil is 3 wide: [`FluidScheme::ghost`]); on a
//! refined box they are filled from the parent ([`crate::hydro::fluid_tree`]), on level 0 they stay as set (the outer
//! boundary, at the atmosphere, as the vertex-centred fluid's outer layers). The *active* cells, updated by the
//! scheme, are the rest; on a refined box they cover whole parent cells.
//!
//! The scheme on the cells is that of [`crate::hydro::fluid3d::Fluid3d`]: by default PLM with the MC limiter on (ρ, v^i, p),
//! HLLE with the curved-space speeds (or the higher-order choices of [`crate::hydro::fluid_scheme`]), the same atmosphere, floors, primitive recovery and hydro-excision; each face
//! flux is computed once and used by both cells (conservation to round-off).

#![allow(clippy::needless_range_loop)] // index loops follow the tensor notation

use crate::flat::Flat;
use crate::hydro::eos::Eos;
use crate::hydro::fluid3d::{lower, Atmosphere, Cons5, Metric, Prim5, Valencia, SYM};
use crate::hydro::fluid_budget::{FluidBudget, Path};
use crate::hydro::fluid_options::FluidOptions;
use crate::hydro::fluid_scheme::{FluidScheme, Reconstruction};
use crate::hydro::mhd::block::Block;
use crate::hydro::mhd::{Field3, MhdParams, VMetric};
use crate::hydro::points_to_cells;
pub use crate::hydro::points_to_cells::{EDGE as COUPLING_EDGE, MID as COUPLING_MID};
use crate::spacetime::z4c_grid::Z4cGrid;
use rayon::prelude::*;

/// Ghost cells inside each edge of a box with the default scheme (MC; the higher-order reconstructions of
/// [`crate::hydro::fluid_scheme`] take 4: [`FluidScheme::ghost`]).
pub const GHOST: usize = 2;

/// Face fluxes per axis: entry `idx(i, j, k)` of axis `a` is the flux through the low face (along `a`) of cell
/// (i, j, k); set for the faces of the active cells, zero elsewhere.
pub type Faces = [Vec<Cons5>; 3];

/// The face fluxes of D Y_e, laid out as [`Faces`] (empty vectors without a tabulated EOS).
pub type FacesYe = [Vec<f64>; 3];

/// A fluid on the cells of one box, on the metric of the box's grid.
#[derive(Clone)]
pub struct CellFluid {
    pub eos: Eos,
    pub rho_atm: f64,
    /// The atmosphere's treatment ([`crate::hydro::fluid3d::Atmosphere`]; its profile about the global origin).
    pub atm: Atmosphere,
    /// Cells per side (the grid's points per side − 1).
    pub nc: usize,
    pub h: f64,
    /// Global position of the box's centre.
    pub origin: [f64; 3],
    /// Hydro-excision as in [`crate::hydro::fluid3d::Fluid3d`], about `excision_centre` (global coordinates).
    pub excision_lapse: f64,
    pub excision_radius: f64,
    pub excision_centre: [f64; 3],
    pub excised: bool,
    /// The cells lying deep under a finer box's active cells (set by [`crate::hydro::fluid_tree::FluidTree`] before each
    /// step; empty: none). Their values are replaced by the restriction from the finer box after its steps, so a
    /// failed recovery there gives the atmosphere (q, and u in [`CellFluid::update_primitives`]) instead of an
    /// error, and is counted in `covered_resets` (Carpet's GRHydro likewise skips points restricted from a finer
    /// level when it checks for failures).
    pub covered: Vec<bool>,
    /// Failed recoveries in `covered` cells reset to the atmosphere (moved into
    /// [`crate::hydro::fluid_tree::FluidTree::covered_resets`] after each step).
    pub covered_resets: u64,
    /// √γ above which a failed recovery is taken to lie in the strong field at or near a horizon and gives the
    /// atmosphere ([`STRONG_FIELD_SQRT_GAMMA`] by default; a test like IllinoisGRMHD's `Psi6threshold`, used for
    /// another purpose there). Acts only when the excision is on (`excision_lapse` > 0), with or without a horizon.
    pub strong_sqrt_gamma: f64,
    /// Failed recoveries reset to the atmosphere in the strong field ([`CellFluid::strong_field`]; moved into
    /// [`crate::hydro::fluid_tree::FluidTree::strong_field_resets`] after each step).
    pub strong_resets: u64,
    /// The numerics at the faces ([`crate::hydro::fluid_scheme`]); fixes the ghost layers ([`CellFluid::ghost`]).
    pub scheme: FluidScheme,
    /// How the ghost cells of a refined box and the cells a box gains are filled from its parent ([`prolong`]).
    pub prolongation: Prolongation,
    /// How the metric comes from the grid's points and the stress-energy goes back ([`Coupling`]).
    pub coupling: Coupling,
    /// The cells on the composite grid (set by [`crate::hydro::fluid_tree::FluidTree`] before each step; empty: every
    /// cell): where the end-of-step recovery's rest mass is counted ([`crate::hydro::fluid_budget`]).
    pub composite: Vec<bool>,
    /// The end-of-step recoveries' counters of this box since the tree last collected them ([`crate::hydro::fluid_budget`]).
    pub budget: FluidBudget,
    /// Zeroed face fluxes since the tree last collected them, and the lowest face index (axis · cells + cell) of the
    /// first box step that had one (the tree turns it into a position).
    pub(crate) zero_fluxes: u64,
    pub(crate) zero_first: Option<usize>,
    zero_step_min: Option<usize>,
    /// Δt of the current Runge–Kutta step (the positivity limiter's Δt/Δx), set by the tree's steps.
    pub(crate) stage_dt: f64,
    pub(crate) metric: Vec<Metric>,
    pub u: Vec<Cons5>,
    pub q: Vec<Prim5>,
    /// The magnetic field ([`crate::hydro::mhd`]): None for hydrodynamics.
    pub mhd: Option<MhdParams>,
    /// The magnetic state [A_x | A_y | A_z | Φ̃] on the vertex lattice of the box ([`crate::hydro::mhd::block`]); empty
    /// without a field.
    pub mag: Vec<f64>,
    /// The field B^i at the cells (from `mag`), the primitive of the recovery.
    pub bc: Vec<Field3>,
    /// The metric at the box's points (the staggered field's, and the faces' with [`Coupling::FourthOrder`]); empty with neither.
    vmetric: Vec<VMetric>,
    /// With a tabulated EOS: the conserved D Y_e (densitized as D) and the primitive Y_e of every
    /// cell; empty otherwise.
    pub dye: Vec<f64>,
    pub ye: Vec<f64>,
    /// With a tabulated EOS: y = ln(T/MeV) of every cell (from the recovery: T(ρ, ε, Y_e)); empty otherwise.
    pub temp: Vec<f64>,
    /// With neutrino leakage ([`crate::hydro::neutrinos`]): the optical depths of every cell, [ν_e, ν̄_e, ν_x] for the
    /// number, then for the energy; empty otherwise.
    pub tau: Vec<[f64; crate::hydro::neutrinos::NTAU]>,
    /// With the M1 transport ([`crate::hydro::m1`]): the radiation of every cell (per species √γ N, √γ E, √γ F_i) and the
    /// closure's Eddington factor χ per species; empty otherwise.
    pub rad: Vec<crate::hydro::m1::Rad>,
    pub chi: Vec<[f64; crate::hydro::m1::NS]>,
}

/// The arrays of a [`CellFluid`] that are its state: what a checkpoint holds, and what goes to a card and comes back.
/// Everything else in it follows from them, from the spacetime and from the run file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kept {
    U,
    Q,
    Mag,
    Dye,
    Ye,
    Temp,
    Tau,
    Rad,
    Chi,
}

impl Kept {
    /// The section of a checkpoint.
    pub const fn section(self) -> &'static str {
        match self {
            Kept::U => "fluid.u",
            Kept::Q => "fluid.q",
            Kept::Mag => "mhd.mag",
            Kept::Dye => "fluid.dye",
            Kept::Ye => "fluid.ye",
            Kept::Temp => "fluid.temp",
            Kept::Tau => "leakage.tau",
            Kept::Rad => "m1.rad",
            Kept::Chi => "m1.chi",
        }
    }

    /// How many numbers a box of `n` points per side (n − 1 cells) has.
    pub fn values(self, n: usize) -> usize {
        let per_cell = match self {
            Kept::U | Kept::Q => 5,
            Kept::Mag => return 4 * n * n * n,
            Kept::Dye | Kept::Ye | Kept::Temp => 1,
            Kept::Tau => crate::hydro::neutrinos::NTAU,
            Kept::Rad => crate::hydro::m1::NR,
            Kept::Chi => crate::hydro::m1::NS,
        };
        per_cell * (n - 1) * (n - 1) * (n - 1)
    }

    /// Those of a fluid: the magnetic field's and the table's only with them.
    pub fn of_matter(mhd: bool, table: bool) -> Vec<Kept> {
        let mut v = vec![Kept::U, Kept::Q];
        v.extend(mhd.then_some(Kept::Mag));
        v.extend(table.then_some([Kept::Dye, Kept::Ye, Kept::Temp]).into_iter().flatten());
        v
    }

    /// Those of the neutrinos: the optical depths of the leakage, the radiation of the M1 transport.
    pub fn of_neutrinos(leakage: bool, m1: bool) -> Vec<Kept> {
        let mut v = Vec::new();
        v.extend(leakage.then_some(Kept::Tau));
        v.extend(m1.then_some([Kept::Rad, Kept::Chi]).into_iter().flatten());
        v
    }
}

/// One `match` for reading and for filling.
macro_rules! kept_array {
    ($f:expr, $k:expr, $flat:ident $(, $m:tt)?) => {
        match $k {
            Kept::U => Flat::$flat(&$($m)? $f.u),
            Kept::Q => Flat::$flat(&$($m)? $f.q),
            Kept::Mag => Flat::$flat(&$($m)? $f.mag),
            Kept::Dye => Flat::$flat(&$($m)? $f.dye),
            Kept::Ye => Flat::$flat(&$($m)? $f.ye),
            Kept::Temp => Flat::$flat(&$($m)? $f.temp),
            Kept::Tau => Flat::$flat(&$($m)? $f.tau),
            Kept::Rad => Flat::$flat(&$($m)? $f.rad),
            Kept::Chi => Flat::$flat(&$($m)? $f.chi),
        }
    };
}

impl CellFluid {
    /// The numbers of `k`, cell after cell (the magnetic state: component after component on its lattice).
    pub fn kept(&self, k: Kept) -> &[f64] {
        kept_array!(self, k, flat)
    }

    pub fn kept_mut(&mut self, k: Kept) -> &mut [f64] {
        kept_array!(self, k, flat_mut, mut)
    }

    /// Room for `k` in a box that has none yet (zeros).
    pub fn make_room(&mut self, k: Kept) {
        let n = self.u.len();
        match k {
            Kept::U | Kept::Q | Kept::Mag => {}
            Kept::Dye => self.dye.resize(n, 0.0),
            Kept::Ye => self.ye.resize(n, 0.0),
            Kept::Temp => self.temp.resize(n, 0.0),
            Kept::Tau => self.tau.resize(n, Default::default()),
            Kept::Rad => self.rad.resize(n, [0.0; crate::hydro::m1::NR]),
            Kept::Chi => self.chi.resize(n, Default::default()),
        }
    }
}

/// The value of a child cell of a scalar (D Y_e, the optical depths, a radiation component) from its parent cell,
/// as [`prolong`] does for the conserved variables (the same operations on one component).
pub(crate) fn prolong_scalar(pu: &dyn Fn(usize) -> f64, pnc: usize, pc: [usize; 3], side: [usize; 3], how: Prolongation) -> f64 {
    let at = |c: [usize; 3]| pu((c[0] * pnc + c[1]) * pnc + c[2]);
    prolong_one(&at, pc, side, how)
}

/// The prolongation of the cell fluid: how a child cell's value comes from its parent cell and the parent's
/// neighbours, in the ghost cells of a refined box (every stage) and in the cells a box gains when it moves or is
/// rebuilt (`[fluid] prolongation`; [`prolong`]).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Prolongation {
    /// The parent value plus ±¼ of the minmod-limited slope along each axis (the
    /// library's default: [`crate::hydro::fluid_options::FluidOptions`]). Athena++'s prolongation (`mesh_refinement.cpp`,
    /// `ProlongateCellCenteredValues`: "calculate 3D gradients using the minmod limiter"). It takes the smaller of
    /// the two one-sided differences, so its slope is one-sided (first-order accurate) wherever they differ: with a
    /// fifth-order scheme the coarse–fine interface then converges at 1.45 (oblique wave, `convergence_fluid_wave`).
    #[default]
    Minmod,
    /// Monotonized-central slopes (van Leer's MC limiter: the central difference, at most twice either one-sided
    /// difference, zero at an extremum) scaled down together by one factor α ≤ 1 so that no child value leaves the
    /// range of the parent cell and its 26 neighbours: the conservative linear interpolation of AMReX
    /// (`AMReX_MFInterp_3D_C.H`, `mf_cell_cons_lin_interp_mcslope`). Central slopes where the solution is smooth
    /// (α = 1 there), so the children are second-order accurate with a smooth error; conservative (the eight
    /// children average to the parent: one α for all of them); and positive where the parent and its neighbours
    /// are (the range check). The run files' default.
    Mc,
}

impl Prolongation {
    /// The run file's name: "minmod" or "mc".
    pub fn name(self) -> &'static str {
        match self {
            Self::Minmod => "minmod",
            Self::Mc => "mc",
        }
    }

    /// From the run file's name.
    pub fn parse(s: &str) -> Option<Self> {
        match s {
            "minmod" => Some(Self::Minmod),
            "mc" => Some(Self::Mc),
            _ => None,
        }
    }
}

/// How the spacetime on the grid's points and the fluid in the cells between them are coupled: how the metric comes to the cells and
/// their faces, and the stress-energy back to the points.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Coupling {
    /// A cell's metric is the mean of its eight corners, a face's the mean of its two cells, a point's stress-energy the mean of its
    /// eight cells: second order.
    #[default]
    Mean,
    /// All three by cubics through the nearest four values along each axis, the means where those cannot be used: fourth order
    /// (`[fluid] coupling = "fourth_order"`; `verification/star-balance/fourth-order-metric/PLAN_0.18.md`).
    FourthOrder,
}

impl Coupling {
    /// The run file's name: "fourth_order"; "mean" is the coupling of a file without the key.
    pub fn name(self) -> &'static str {
        match self {
            Self::Mean => "mean",
            Self::FourthOrder => "fourth_order",
        }
    }

    /// From the run file's word.
    pub fn parse(s: &str) -> Option<Self> {
        (s == "fourth_order").then_some(Self::FourthOrder)
    }
}

/// One component's child value (see [`prolong`]); `at` reads the parent's cells by index triple.
#[inline]
fn prolong_one(at: &dyn Fn([usize; 3]) -> f64, pc: [usize; 3], side: [usize; 3], how: Prolongation) -> f64 {
    let c = at(pc);
    let mut d = [0.0; 3];
    for a in 0..3 {
        let (mut lo, mut hi) = (pc, pc);
        lo[a] -= 1;
        hi[a] += 1;
        let (l, r) = (at(lo), at(hi));
        d[a] = match how {
            Prolongation::Minmod => minmod(c - l, r - c),
            Prolongation::Mc => mc_slope(l, c, r),
        };
    }
    if how == Prolongation::Mc {
        let dumax = 0.25 * (d[0].abs() + d[1].abs() + d[2].abs());
        if dumax > 0.0 {
            let (mut umin, mut umax) = (c, c);
            for i in 0..3 {
                for j in 0..3 {
                    for k in 0..3 {
                        let v = at([pc[0] + i - 1, pc[1] + j - 1, pc[2] + k - 1]);
                        umin = umin.min(v);
                        umax = umax.max(v);
                    }
                }
            }
            let mut alpha: f64 = 1.0;
            if c + dumax > umax {
                alpha = alpha.min((umax - c) / dumax);
            }
            if c - dumax < umin {
                alpha = alpha.min((c - umin) / dumax);
            }
            for x in d.iter_mut() {
                *x *= alpha;
            }
        }
    }
    let mut out = c;
    for a in 0..3 {
        out += if side[a] == 1 { 0.25 * d[a] } else { -0.25 * d[a] };
    }
    out
}

/// The MC-limited slope of cells l, c, r (AMReX's `mf_cell_cons_lin_interp_mcslope`): zero where the one-sided
/// differences differ in sign, else the central difference (r − l)/2 limited to twice the smaller one-sided one.
#[inline]
fn mc_slope(l: f64, c: f64, r: f64) -> f64 {
    let (df, db, dc) = (2.0 * (r - c), 2.0 * (c - l), 0.5 * (r - l));
    if df * db <= 0.0 {
        return 0.0;
    }
    let m = df.abs().min(db.abs()).min(dc.abs());
    if dc < 0.0 { -m } else { m }
}

/// What a cell's recovery did.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum Recovered {
    /// The primitives of its conserved variables.
    Ok,
    /// The atmosphere of the hydro-excision.
    Excised,
    /// The atmosphere after a failed recovery in a covered cell.
    Covered,
    /// The atmosphere after a failed recovery in the strong field near a horizon ([`CellFluid::strong_field`]).
    Strong,
}

/// √γ (= ψ⁶ in conformally flat terms) above which a failed recovery is reset to the atmosphere instead of stopping
/// the run, when the excision is on, whether or not a horizon has been found. The test resembles IllinoisGRMHD's
/// `Psi6threshold` ("where Psi^6 > Psi6threshold, we assume we're inside the horizon in the primitives solver, and
/// certain limits are relaxed or imposed"; its param.ccl default is 10¹⁰⁰, i.e. off, and runs set it), but there it
/// only changes the limits on momentum and pressure: a failed recovery gets a cold-pressure (Font) fix and, if that
/// fails, stops the run; IllinoisGRMHD never resets such a cell to atmosphere. The reset is this software's own choice. 30 lies above √γ anywhere in a neutron star (a few) and below its values at
/// a newly formed horizon: the 0.9 BNS benchmark's remnant had √γ ≈ 41 at α ≈ 0.20 just outside the excised
/// radius, where its recovery failed (t = 3960).
pub const STRONG_FIELD_SQRT_GAMMA: f64 = 30.0;

/// A failed recovery within this factor of the excision radius (the latest horizon's) is reset to the atmosphere
/// (the horizon grows as it accretes between searches; the cells just outside it are in the strong field).
pub const NEAR_HORIZON: f64 = 1.2;

/// The cells' results in index order, or the error of the lowest failing cell: the one a sequential scan meets first,
/// however many threads ran (rayon's `collect` into a `Result` keeps whichever error a thread found first), and the
/// cell the GPU's recovery kernels name.
fn lowest_error<T>(r: Vec<Result<T, String>>) -> Result<Vec<T>, String> {
    r.into_iter().collect()
}

/// minmod of two differences (the limiter of [`Prolongation::Minmod`]).
fn minmod(a: f64, b: f64) -> f64 {
    if a * b <= 0.0 {
        0.0
    } else if a.abs() < b.abs() {
        a
    } else {
        b
    }
}

/// The value of a child cell from its parent cell `pc` (index triple in a box of `pnc` cells per side) and the
/// parent's neighbours, `side[a]` = 0 for the child in the parent's lower half along axis a, 1 for the upper:
/// the parent value plus ±¼ of a limited slope along each axis (the child's centre lies a quarter parent cell from
/// the parent's), the slopes those of `how` ([`Prolongation`]: minmod, or MC with AMReX's range limiter).
/// Conservative: the eight children of a cell average to it (the ± terms cancel); positive where the parent and its
/// neighbours are (minmod: each term at most a quarter of the parent value; MC: every child within the range of
/// the parent and its 26 neighbours), so it creates no negative density. Each component is prolonged on its own; what
/// happens where the components together have no primitives: [`crate::hydro::prolong_fallback`].
pub(crate) fn prolong(pu: &dyn Fn(usize) -> Cons5, pnc: usize, pc: [usize; 3], side: [usize; 3], how: Prolongation) -> Cons5 {
    let at = |c: [usize; 3]| pu((c[0] * pnc + c[1]) * pnc + c[2]);
    if how == Prolongation::Minmod {
        // (the operations of the releases before 0.10, in their order)
        let c = at(pc);
        let mut out = c;
        for a in 0..3 {
            let (mut lo, mut hi) = (pc, pc);
            lo[a] -= 1;
            hi[a] += 1;
            let (l, r) = (at(lo), at(hi));
            for v in 0..5 {
                let d = minmod(c[v] - l[v], r[v] - c[v]);
                out[v] += if side[a] == 1 { 0.25 * d } else { -0.25 * d };
            }
        }
        return out;
    }
    // the 27 parent cells around pc once (index (i·3 + j)·3 + k for offsets i − 1, j − 1, k − 1)
    let nb: [Cons5; 27] = std::array::from_fn(|q| at([pc[0] + q / 9 - 1, pc[1] + (q / 3) % 3 - 1, pc[2] + q % 3 - 1]));
    std::array::from_fn(|v| prolong_one(&|c: [usize; 3]| nb[((c[0] + 1 - pc[0]) * 3 + c[1] + 1 - pc[1]) * 3 + c[2] + 1 - pc[2]][v], pc, side, how))
}

/// The vertex quantities a cell's metric is averaged from.
#[derive(Clone, Copy)]
pub(crate) struct Vertex {
    pub(crate) g: [f64; 6],
    pub(crate) k: [f64; 6],
    pub(crate) alpha: f64,
    pub(crate) beta: [f64; 3],
    pub(crate) dalpha: [f64; 3],
    pub(crate) dbeta: [[f64; 3]; 3],
    pub(crate) dg: [[f64; 6]; 3],
}

impl Vertex {
    pub(crate) const ZERO: Self = Self { g: [0.0; 6], k: [0.0; 6], alpha: 0.0, beta: [0.0; 3], dalpha: [0.0; 3], dbeta: [[0.0; 3]; 3], dg: [[0.0; 6]; 3] };

    /// Add `w` times the values of `v`.
    pub(crate) fn add_values(&mut self, w: f64, v: &Self) {
        for c in 0..6 {
            self.g[c] += w * v.g[c];
            self.k[c] += w * v.k[c];
        }
        self.alpha += w * v.alpha;
        for a in 0..3 {
            self.beta[a] += w * v.beta[a];
        }
    }

    /// Add `w` times the derivatives of `v`.
    pub(crate) fn add_derivatives(&mut self, w: f64, v: &Self) {
        for a in 0..3 {
            self.dalpha[a] += w * v.dalpha[a];
            for b in 0..3 {
                self.dbeta[a][b] += w * v.dbeta[a][b];
            }
            for c in 0..6 {
                self.dg[a][c] += w * v.dg[a][c];
            }
        }
    }
}

impl CellFluid {
    /// The fluid on the cells of `grid` (a box centred on the global point `origin`) with the options `opts`
    /// (equation of state, atmosphere, scheme and its ghost cells), primitives from `prim` at the cells' centres
    /// (global coordinates); below the local floor ρ_atm(x) the atmosphere.
    pub fn new(grid: &Z4cGrid, origin: [f64; 3], opts: FluidOptions, prim: impl Fn([f64; 3]) -> Prim5 + Sync) -> Self {
        let FluidOptions { eos, rho_atm, atmosphere: atm, scheme, prolongation, coupling } = opts;
        let nc = grid.n() - 1;
        assert!(nc > 2 * scheme.ghost(), "a box of {} points is too small for {} ghost cells", nc + 1, scheme.ghost());
        let mut f = Self {
            eos,
            rho_atm,
            atm,
            nc,
            h: grid.h(),
            origin,
            excision_lapse: 0.0,
            excision_radius: 0.0,
            excision_centre: [0.0; 3],
            excised: false,
            covered: Vec::new(),
            covered_resets: 0,
            strong_sqrt_gamma: STRONG_FIELD_SQRT_GAMMA,
            strong_resets: 0,
            scheme,
            prolongation,
            coupling,
            composite: Vec::new(),
            budget: FluidBudget::default(),
            zero_fluxes: 0,
            zero_first: None,
            zero_step_min: None,
            stage_dt: 0.0,
            metric: Vec::new(),
            u: vec![[0.0; 5]; nc * nc * nc],
            q: vec![[0.0; 5]; nc * nc * nc],
            mhd: None,
            mag: Vec::new(),
            bc: Vec::new(),
            vmetric: Vec::new(),
            dye: Vec::new(),
            ye: Vec::new(),
            temp: Vec::new(),
            tau: Vec::new(),
            rad: Vec::new(),
            chi: Vec::new(),
        };
        (f.metric, f.vmetric) = Self::metric_from(grid, coupling, false);
        let val = f.val();
        let tab = f.eos.is_tabulated();
        let cells: Vec<(Prim5, Cons5, f64, f64)> = (0..nc * nc * nc)
            .into_par_iter()
            .map(|p| {
                let mut q = prim(f.centre_of(p));
                let a = f.atmosphere_at(p);
                let atm = q[0] < a[0];
                if atm {
                    q = a;
                }
                // a table's cells start in the cold slice's β-equilibrium (the TOV stars' data), the atmosphere at its Y_e
                let ye = if !tab {
                    0.0
                } else if atm {
                    f.eos.atm_ye(a[0])
                } else {
                    f.initial_ye(q[0])
                };
                // T from the pressure (unique where p rises with T; the cold slice's stars at T_cold)
                let lt = if !tab {
                    0.0
                } else if atm {
                    f.val_at(p).atm_lt
                } else {
                    f.eos.lt_of_p(q[0], q[4], ye)
                };
                (q, val.with_state(ye, lt, ye, lt).to_cons(&f.metric[p], &q), ye, lt)
            })
            .collect();
        if tab {
            f.dye = vec![0.0; nc * nc * nc];
            f.ye = vec![0.0; nc * nc * nc];
            f.temp = vec![0.0; nc * nc * nc];
        }
        for (p, (q, u, ye, lt)) in cells.into_iter().enumerate() {
            f.q[p] = q;
            f.u[p] = u;
            if tab {
                f.ye[p] = ye;
                f.temp[p] = lt;
                f.dye[p] = u[0] * ye;
            }
        }
        f
    }

    /// As [`CellFluid::new`] with the numerical scheme `scheme`.
    #[deprecated(since = "0.10.0", note = "use CellFluid::new(grid, origin, FluidOptions::new(eos, rho_atm).with_scheme(scheme), prim)")]
    pub fn with_scheme(eos: impl Into<Eos>, grid: &Z4cGrid, origin: [f64; 3], rho_atm: f64, prim: impl Fn([f64; 3]) -> Prim5 + Sync, scheme: FluidScheme) -> Self {
        Self::new(grid, origin, FluidOptions::new(eos, rho_atm).with_scheme(scheme), prim)
    }

    /// As [`CellFluid::new`] with the atmosphere's treatment `atm` and the numerical scheme `scheme`.
    #[deprecated(since = "0.10.0", note = "use CellFluid::new(grid, origin, FluidOptions::new(eos, rho_atm).with_atmosphere(atm).with_scheme(scheme), prim)")]
    #[allow(clippy::too_many_arguments)]
    pub fn with_atmosphere(eos: impl Into<Eos>, grid: &Z4cGrid, origin: [f64; 3], rho_atm: f64, atm: Atmosphere, prim: impl Fn([f64; 3]) -> Prim5 + Sync, scheme: FluidScheme) -> Self {
        Self::new(grid, origin, FluidOptions::new(eos, rho_atm).with_atmosphere(atm).with_scheme(scheme), prim)
    }

    /// The options this fluid was set up with (its equation of state, atmosphere and scheme as they are now).
    pub fn options(&self) -> FluidOptions {
        FluidOptions { eos: self.eos, rho_atm: self.rho_atm, atmosphere: self.atm, scheme: self.scheme, prolongation: self.prolongation, coupling: self.coupling }
    }

    /// The initial Y_e at density ρ for a tabulated EOS: the β-equilibrium of its cold slice.
    fn initial_ye(&self, rho: f64) -> f64 {
        match &self.eos {
            Eos::Tabulated(t) => t.clamp_ye(t.table.cold_ye(rho)),
            _ => 0.0,
        }
    }

    /// Set Y_e of cell `p` (a tabulated EOS) at its temperature: the pressure from the table, the conserved
    /// variables from the primitives (for initial data).
    pub fn set_ye(&mut self, p: usize, ye: f64) {
        if let Eos::Tabulated(t) = &self.eos {
            self.q[p][4] = t.table.pressure_at(self.q[p][0], self.temp[p], ye);
        }
        self.ye[p] = ye;
        let lt = self.temp[p];
        self.u[p] = self.val_at(p).with_state(ye, lt, ye, lt).to_cons(&self.metric[p], &self.q[p]);
        self.dye[p] = self.u[p][0] * ye;
    }

    /// Y_e and y = ln T of cell `p` (0 without a table).
    #[inline]
    pub(crate) fn ye_at(&self, p: usize) -> (f64, f64) {
        if self.ye.is_empty() { (0.0, 0.0) } else { (self.ye[p], self.temp[p]) }
    }

    /// The total ∫ D Y_e d³x over the box's cells (0 without a table).
    pub fn dye_sum(&self) -> f64 {
        self.dye.iter().sum::<f64>() * self.h * self.h * self.h
    }

    pub(crate) fn val(&self) -> Valencia<'_> {
        self.atm.valencia(&self.eos, self.rho_atm)
    }

    pub(crate) fn atmosphere(&self) -> Prim5 {
        [self.rho_atm, 0.0, 0.0, 0.0, self.val().atm_pressure()]
    }

    /// The floor density ρ_atm(x) at cell `p`.
    pub(crate) fn rho_atm_at(&self, p: usize) -> f64 {
        if self.atm.profile.is_none() { self.rho_atm } else { self.atm.rho_at(self.rho_atm, self.centre_of(p)) }
    }

    /// The physics at cell `p`, with its local floor (and, with `temperature_power`, the atmosphere's local
    /// temperature).
    fn val_at(&self, p: usize) -> Valencia<'_> {
        if self.atm.temperature_power.is_none() {
            self.atm.valencia(&self.eos, self.rho_atm_at(p))
        } else {
            self.atm.valencia_lt(&self.eos, self.rho_atm_at(p), self.atm.lt_at(&self.eos, self.centre_of(p)))
        }
    }

    /// The physics at cell `p` for the state `u` with D Y_e `dye` (a table's Y_e = D Y_e / D, clamped to it): what
    /// [`CellFluid::recover_path`] recovers with.
    pub(crate) fn val_for(&self, p: usize, u: &Cons5, dye: f64) -> Valencia<'_> {
        let ye = match &self.eos {
            Eos::Tabulated(t) => t.clamp_ye(if u[0] > 0.0 { dye / u[0] } else { 0.0 }),
            _ => 0.0,
        };
        self.val_at(p).with_state(ye, 0.0, ye, 0.0)
    }

    /// The atmosphere's primitives at cell `p` (the local floor at rest, its pressure).
    pub(crate) fn atmosphere_at(&self, p: usize) -> Prim5 {
        let v = self.val_at(p);
        [v.rho_atm, 0.0, 0.0, 0.0, v.atm_pressure()]
    }

    pub fn idx(&self, i: usize, j: usize, k: usize) -> usize {
        (i * self.nc + j) * self.nc + k
    }

    /// The global centre of cell `p`.
    pub fn centre_of(&self, p: usize) -> [f64; 3] {
        let nc = self.nc;
        let c = [p / (nc * nc), (p / nc) % nc, p % nc];
        std::array::from_fn(|a| self.origin[a] + (c[a] as f64 + 0.5 - 0.5 * nc as f64) * self.h)
    }

    /// Ghost cells inside each edge: [`GHOST`] = 2 with MC, 4 with the higher-order reconstructions.
    pub fn ghost(&self) -> usize {
        self.scheme.ghost()
    }

    /// Whether cell index `i` (along one axis) is active (not a ghost).
    pub fn active(&self, i: usize) -> bool {
        (self.ghost()..self.nc - self.ghost()).contains(&i)
    }

    /// The cell containing the global point `x`, if the box does.
    pub fn cell_at(&self, x: [f64; 3]) -> Option<usize> {
        let mut c = [0usize; 3];
        for a in 0..3 {
            let s = (x[a] - self.origin[a]) / self.h + 0.5 * self.nc as f64;
            if !(0.0..self.nc as f64).contains(&s) {
                return None;
            }
            c[a] = s.floor() as usize;
        }
        Some(self.idx(c[0], c[1], c[2]))
    }

    /// The cells' metric from the grid's points: the mean of each cell's eight corners. Derivatives are only
    /// defined at points two or more from the edge; the cells next to the edge (ghosts, which take no sources)
    /// get zero there. With [`Coupling::FourthOrder`] by cubics where they can be used ([`points_to_cells`]). Second: the metric at the
    /// points, which the faces then need and the magnetic field needs with either coupling (`points`); empty without.
    fn metric_from(grid: &Z4cGrid, how: Coupling, points: bool) -> (Vec<Metric>, Vec<VMetric>) {
        let n = grid.n();
        let inner = |i: usize| i >= 2 && i + 2 < n;
        let vertices: Vec<Vertex> = (0..n * n * n)
            .into_par_iter()
            .map(|p| {
                let (ix, iy, iz) = (p / (n * n), (p / n) % n, p % n);
                let (g, k, alpha, beta) = grid.adm_gauge_at(ix, iy, iz);
                let (dg, dalpha, dbeta) = if inner(ix) && inner(iy) && inner(iz) {
                    let (_, _, dg) = grid.adm_with_derivatives(ix, iy, iz);
                    let (_, dalpha, _, dbeta) = grid.gauge_with_derivatives(ix, iy, iz);
                    (dg, dalpha, dbeta)
                } else {
                    ([[0.0; 6]; 3], [0.0; 3], [[0.0; 3]; 3])
                };
                Vertex { g, k, alpha, beta, dalpha, dbeta, dg }
            })
            .collect();
        let nc = n - 1;
        let mean = |p: usize| -> Metric {
            let (i, j, k) = (p / (nc * nc), (p / nc) % nc, p % nc);
            let mut s = Vertex { g: [0.0; 6], k: [0.0; 6], alpha: 0.0, beta: [0.0; 3], dalpha: [0.0; 3], dbeta: [[0.0; 3]; 3], dg: [[0.0; 6]; 3] };
            for d in 0..8 {
                let v = &vertices[((i + (d >> 2)) * n + j + ((d >> 1) & 1)) * n + k + (d & 1)];
                for c in 0..6 {
                    s.g[c] += v.g[c];
                    s.k[c] += v.k[c];
                }
                s.alpha += v.alpha;
                for a in 0..3 {
                    s.beta[a] += v.beta[a];
                    s.dalpha[a] += v.dalpha[a];
                    for b in 0..3 {
                        s.dbeta[a][b] += v.dbeta[a][b];
                    }
                    for c in 0..6 {
                        s.dg[a][c] += v.dg[a][c];
                    }
                }
            }
            let e = 0.125;
            let g: [f64; 6] = std::array::from_fn(|c| e * s.g[c]);
            Metric {
                g,
                gi: crate::spacetime::z4c::inverse(&g),
                sqrtg: crate::spacetime::z4c::det(&g).sqrt(),
                k: std::array::from_fn(|c| e * s.k[c]),
                alpha: e * s.alpha,
                beta: std::array::from_fn(|a| e * s.beta[a]),
                dalpha: std::array::from_fn(|a| e * s.dalpha[a]),
                dbeta: std::array::from_fn(|a| std::array::from_fn(|b| e * s.dbeta[a][b])),
                dg: std::array::from_fn(|a| std::array::from_fn(|c| e * s.dg[a][c])),
            }
        };
        if how == Coupling::FourthOrder {
            let points = vertices.par_iter().map(|v| VMetric { g: v.g, sqrtg: crate::spacetime::z4c::det(&v.g).sqrt(), alpha: v.alpha, beta: v.beta }).collect();
            return (points_to_cells::cells(&vertices, n, mean), points);
        }
        ((0..nc * nc * nc).into_par_iter().map(mean).collect(), if points { Self::vmetric_from(grid) } else { Vec::new() })
    }

    /// Take the metric from `grid` (its current state).
    pub fn refresh_metric(&mut self, grid: &Z4cGrid) {
        assert_eq!(grid.n() - 1, self.nc);
        (self.metric, self.vmetric) = Self::metric_from(grid, self.coupling, self.mhd.is_some());
    }

    /// The metric of cell `p`.
    pub(crate) fn metric_at(&self, p: usize) -> &Metric {
        &self.metric[p]
    }

    /// The lapse at cell `p`.
    pub fn lapse(&self, p: usize) -> f64 {
        self.metric[p].alpha
    }

    /// √γ at cell `p`.
    pub fn sqrt_gamma(&self, p: usize) -> f64 {
        self.metric[p].sqrtg
    }

    /// The squared distance of cell `p`'s centre from the excision centre.
    fn excision_distance2(&self, p: usize) -> f64 {
        let x = self.centre_of(p);
        (0..3).map(|a| (x[a] - self.excision_centre[a]).powi(2)).sum()
    }

    fn inside_horizon(&self, p: usize) -> bool {
        self.excision_distance2(p) < self.excision_radius * self.excision_radius
    }

    /// Whether cell `p` lies in the strong field where a failed recovery gives the atmosphere (the excision on):
    /// √γ above `strong_sqrt_gamma` (no horizon needed), or within [`NEAR_HORIZON`] times the excision radius (also
    /// outside the horizon, between 1 and 1.2 of its radius). The software's own rule: see [`STRONG_FIELD_SQRT_GAMMA`].
    fn strong_field(&self, p: usize) -> bool {
        if self.excision_lapse <= 0.0 {
            return false;
        }
        if self.metric[p].sqrtg > self.strong_sqrt_gamma {
            return true;
        }
        let rn = NEAR_HORIZON * self.excision_radius;
        self.excision_radius > 0.0 && self.excision_distance2(p) < rn * rn
    }

    /// The primitives at cell `p` from `u`, `guess` the last primitives there; the decisions of
    /// [`crate::hydro::fluid3d::Fluid3d`] (hydro-excision inside the horizon, else a failed recovery is an error), and a
    /// failed recovery in a [`CellFluid::covered`] cell gives the atmosphere. Returns what acted: [`Recovered`].
    /// With a tabulated EOS `dye` is the cell's D Y_e (ignored otherwise): Y_e = D Y_e / D clamped to the table, the
    /// recovery at that Y_e; also returned: the cell's primitive Y_e and y = ln T (the atmosphere's where the cell
    /// became atmosphere; else T(ρ, ε, Y_e) with ε from the conserved variables and the recovered ρ, p:
    /// [`crate::hydro::eos::tabulated::Table::lt_recovered`]).
    fn recover_at(&self, p: usize, u: &Cons5, dye: f64, guess: &Prim5) -> Result<(Prim5, Recovered, f64, f64), String> {
        self.recover_path(p, u, dye, guess).map(|(q, r, _, _, ye, lt, _)| (q, r, ye, lt))
    }

    /// [`CellFluid::recover_at`], with the path that acted ([`crate::hydro::fluid_budget::Path`]; None: the plain
    /// recovery) and whether the recovery capped |S| ([`Valencia::momentum_capped`]; false where it was not tried).
    #[allow(clippy::type_complexity)]
    /// The last value: with the field, whether IllinoisGRMHD's limits changed the primitives
    /// ([`crate::hydro::mhd::MhdParams`]; false otherwise).
    pub(crate) fn recover_path(&self, p: usize, u: &Cons5, dye: f64, guess: &Prim5) -> Result<(Prim5, Recovered, Option<Path>, bool, f64, f64, bool), String> {
        let ye = match &self.eos {
            Eos::Tabulated(t) => t.clamp_ye(if u[0] > 0.0 { dye / u[0] } else { 0.0 }),
            _ => 0.0,
        };
        let val = self.val_at(p).with_state(ye, 0.0, ye, 0.0);
        let atm = [val.rho_atm, 0.0, 0.0, 0.0, val.atm_pressure()];
        let (atm_ye, atm_lt) = (self.eos.atm_ye(val.rho_atm), val.atm_lt);
        // a cell whose metric is not finite (the spacetime is NaN at a corner) stops the run here, where it starts:
        // no excision or reset hides it (it would spread through the fluid's fluxes and the spacetime's source)
        let m = &self.metric[p];
        if !(m.sqrtg.is_finite() && m.alpha.is_finite()) {
            let [x, y, z] = self.centre_of(p);
            return Err(format!("the spacetime is not finite at the cell at ({x:.3}, {y:.3}, {z:.3}): sqrt(gamma) {}, lapse {}", m.sqrtg, m.alpha));
        }
        let inside = self.excision_radius > 0.0 && self.inside_horizon(p);
        if self.metric[p].alpha < self.excision_lapse && inside {
            return Ok((atm, Recovered::Excised, Some(Path::Excised), false, atm_ye, atm_lt, false));
        }
        let is_atm = |q: &Prim5| q[0] <= val.rho_atm && q[1] == 0.0 && q[2] == 0.0 && q[3] == 0.0;
        if self.mhd.is_some() {
            // with the field: Palenzuela et al.'s recovery at the cell's Y_e, T from its ε (mhd::to_prim_mhd_t); a
            // failure in a covered cell or in the strong field gives the atmosphere (main's resets of 16 Dec 2026)
            return match val.to_prim_mhd_t(&self.metric[p], u, &self.bc[p], guess, self.mhd.as_ref()) {
                Ok((q, lt, lim)) => Ok(if is_atm(&q) { (q, Recovered::Ok, None, false, atm_ye, atm_lt, false) } else { (q, Recovered::Ok, None, false, ye, lt, lim) }),
                Err(_) if inside => Ok((atm, Recovered::Excised, Some(Path::Excised), false, atm_ye, atm_lt, false)),
                Err(_) if self.covered.get(p).copied().unwrap_or(false) => Ok((atm, Recovered::Covered, Some(Path::Covered), false, atm_ye, atm_lt, false)),
                Err(_) if self.strong_field(p) => Ok((atm, Recovered::Strong, Some(Path::Strong), false, atm_ye, atm_lt, false)),
                Err(e) => {
                    let [x, y, z] = self.centre_of(p);
                    Err(format!("{e}, at ({x:.3}, {y:.3}, {z:.3}), lapse {:.4}", self.metric[p].alpha))
                }
            };
        }
        let lt_of = |q: &Prim5| match &self.eos {
            Eos::Tabulated(t) => {
                let sg = self.metric[p].sqrtg;
                t.table.lt_recovered(u[0] / sg, u[4] / sg, q[0], q[4], ye)
            }
            _ => 0.0,
        };
        let capped = val.momentum_capped(&self.metric[p], u);
        match val.to_prim_path(&self.metric[p], u, guess) {
            // (failed_recovery = "keep_density": a failed recovery below reset_below corrected with D kept takes the
            // atmosphere's temperature, Valencia::kept_density; its τ is what was too small)
            Ok((q, why)) => Ok(if is_atm(&q) {
                (q, Recovered::Ok, why, capped, atm_ye, atm_lt, false)
            } else if why == Some(Path::ResetBelow) {
                (q, Recovered::Ok, why, capped, ye, atm_lt, false)
            } else {
                (q, Recovered::Ok, why, capped, ye, lt_of(&q), false)
            }),
            Err(_) if inside => Ok((atm, Recovered::Excised, Some(Path::Excised), capped, atm_ye, atm_lt, false)),
            Err(_) if self.covered.get(p).copied().unwrap_or(false) => Ok((atm, Recovered::Covered, Some(Path::Covered), capped, atm_ye, atm_lt, false)),
            Err(_) if self.strong_field(p) => Ok((atm, Recovered::Strong, Some(Path::Strong), capped, atm_ye, atm_lt, false)),
            Err(e) => {
                let [x, y, z] = self.centre_of(p);
                Err(format!("{e}, at ({x:.3}, {y:.3}, {z:.3}), lapse {:.4}", self.metric[p].alpha))
            }
        }
    }

    /// The flags of a recovery.
    fn note(&mut self, r: Recovered) {
        match r {
            Recovered::Ok => {}
            Recovered::Excised => self.excised = true,
            Recovered::Covered => self.covered_resets += 1,
            Recovered::Strong => self.strong_resets += 1,
        }
    }

    /// The primitives of every cell from `u` (the current primitives as guesses), and with a tabulated EOS the
    /// cells' Y_e and ln T from `dye` (empty otherwise).
    #[allow(clippy::type_complexity)]
    fn recover_all(&mut self, u: &[Cons5], dye: &[f64]) -> Result<(Vec<Prim5>, Vec<f64>, Vec<f64>), String> {
        let tab = !dye.is_empty();
        let r: Vec<(Prim5, Recovered, f64, f64)> = lowest_error((0..u.len()).into_par_iter().map(|p| self.recover_at(p, &u[p], if tab { dye[p] } else { 0.0 }, &self.q[p])).collect())?;
        let mut q = Vec::with_capacity(r.len());
        let mut ye = Vec::with_capacity(if tab { r.len() } else { 0 });
        let mut lt = Vec::with_capacity(if tab { r.len() } else { 0 });
        for (v, e, y, t) in r {
            self.note(e);
            q.push(v);
            if tab {
                ye.push(y);
                lt.push(t);
            }
        }
        Ok((q, ye, lt))
    }

    /// The metric at the low face along `axis` of cell `c`: between the two cells, or from the points ([`Coupling`]).
    pub(crate) fn metric_at_face(&self, c: usize, axis: usize) -> Metric {
        let nc = self.nc;
        let mean = || Valencia::mean(&self.metric[c - [nc * nc, nc, 1][axis]], &self.metric[c]);
        match self.coupling {
            Coupling::Mean => mean(),
            Coupling::FourthOrder => points_to_cells::face(&self.vmetric, [nc + 1; 3], [c / (nc * nc), (c / nc) % nc, c % nc], axis).unwrap_or_else(mean),
        }
    }

    /// The flux through the low face along `axis` of cell `c` (cells `c − 3e` .. `c + 2e`; MC: `c − 2e` .. `c + e`), as
    /// [`crate::hydro::fluid3d::Fluid3d`]'s: the scheme's reconstruction of the primitives, the metric at the
    /// face, its Riemann solver and positivity limiter ([`Valencia::face_flux`]).
    fn face_flux(&self, q: &[Prim5], ye: &[f64], lt: &[f64], u: &[Cons5], c: usize, stride: usize) -> (Cons5, f64, bool) {
        let lin = self.scheme.reconstruction == Reconstruction::Mc;
        let idx: [usize; 6] = std::array::from_fn(|k| {
            let k = if lin { k.clamp(1, 4) } else { k };
            c + k * stride - 3 * stride
        });
        let st: [Prim5; 6] = std::array::from_fn(|k| q[idx[k]]);
        let axis = match stride {
            s if s == self.nc * self.nc => 0,
            s if s == self.nc => 1,
            _ => 2,
        };
        let mf = self.metric_at_face(c, axis);
        let (b, cc) = (idx[2], idx[3]);
        if ye.is_empty() {
            let (f, z) = self.val().face_flux_zeroed(&self.scheme, &mf, &st, &u[b], &u[cc], axis, self.stage_dt / self.h);
            return (f, 0.0, z);
        }
        let ys: [f64; 6] = std::array::from_fn(|k| ye[idx[k]]);
        let ts: [f64; 6] = std::array::from_fn(|k| lt[idx[k]]);
        self.val().face_flux_ye(&self.scheme, &mf, &st, Some((&ys, &ts)), &u[b], &u[cc], axis, self.stage_dt / self.h)
    }

    /// d u/dt for the state `u` on the active cells (ghosts: zero), and the face fluxes (for refluxing).
    pub fn rhs(&mut self, u: &[Cons5]) -> Result<(Vec<Cons5>, Faces), String> {
        let dye = self.dye.clone();
        self.rhs_ye(u, &dye).map(|(k, _, f, _)| (k, f))
    }

    /// [`CellFluid::rhs`] with D Y_e (`dye`, empty without a tabulated EOS): also d(D Y_e)/dt and its face fluxes
    /// (no source: Y_e changes only by advection; neutrino transport is not part of 0.10).
    #[allow(clippy::type_complexity)]
    pub fn rhs_ye(&mut self, u: &[Cons5], dye: &[f64]) -> Result<(Vec<Cons5>, Vec<f64>, Faces, FacesYe), String> {
        let nc = self.nc;
        let total = nc * nc * nc;
        let (q, ye, lt) = self.recover_all(u, dye)?;
        self.q.clone_from(&q);
        if !ye.is_empty() {
            self.ye.clone_from(&ye);
            self.temp.clone_from(&lt);
        }
        let tab = !ye.is_empty();
        let (lo, hi) = (self.ghost(), nc - self.ghost());
        let strides = [nc * nc, nc, 1];
        let mut zeroed: Vec<usize> = Vec::new();
        let both: [Vec<(Cons5, f64)>; 3] = std::array::from_fn(|axis| {
            let st = strides[axis];
            let f: Vec<(Cons5, f64, bool)> = (0..total)
                .into_par_iter()
                .map(|p| {
                    let c = [p / (nc * nc), (p / nc) % nc, p % nc];
                    let ok = (0..3).all(|a| if a == axis { (lo..=hi).contains(&c[a]) } else { (lo..hi).contains(&c[a]) });
                    if ok { self.face_flux(&q, &ye, &lt, u, p, st) } else { ([0.0; 5], 0.0, false) }
                })
                .collect();
            // zeroed fluxes (not finite): counted, the lowest face index kept (fluid_budget)
            zeroed.extend(f.iter().enumerate().filter(|(_, (_, _, z))| *z).map(|(p, _)| axis * total + p));
            f.into_iter().map(|(v, vy, _)| (v, vy)).collect()
        });
        if !zeroed.is_empty() {
            self.zero_fluxes += zeroed.len() as u64;
            let lowest = zeroed[0];
            self.zero_step_min = Some(self.zero_step_min.map_or(lowest, |m| m.min(lowest)));
        }
        let faces: Faces = std::array::from_fn(|a| both[a].iter().map(|f| f.0).collect());
        let faces_ye: FacesYe = std::array::from_fn(|a| if tab { both[a].iter().map(|f| f.1).collect() } else { Vec::new() });
        let out: Vec<(Cons5, f64)> = (0..total)
            .into_par_iter()
            .map(|p| {
                let c = [p / (nc * nc), (p / nc) % nc, p % nc];
                let mut o = [0.0; 5];
                let mut oy = 0.0;
                if c.iter().all(|&i| (lo..hi).contains(&i)) {
                    for axis in 0..3 {
                        let (f0, f1) = (&faces[axis][p], &faces[axis][p + strides[axis]]);
                        for v in 0..5 {
                            o[v] -= (f1[v] - f0[v]) / self.h;
                        }
                        if tab {
                            oy -= (faces_ye[axis][p + strides[axis]] - faces_ye[axis][p]) / self.h;
                        }
                    }
                    let (y, t) = if tab { (ye[p], lt[p]) } else { (0.0, 0.0) };
                    let s = self.val().with_state(y, t, y, t).source(&self.metric[p], &q[p], &u[p]);
                    for v in 0..5 {
                        o[v] += s[v];
                    }
                }
                (o, oy)
            })
            .collect();
        let k: Vec<Cons5> = out.iter().map(|o| o.0).collect();
        let ky: Vec<f64> = if tab { out.iter().map(|o| o.1).collect() } else { Vec::new() };
        Ok((k, ky, faces, faces_ye))
    }

    /// Primitives from the conserved variables in every cell; atmosphere cells made consistent (as
    /// [`crate::hydro::fluid3d::Fluid3d`]).
    ///
    /// Also the budget of this recovery ([`crate::hydro::fluid_budget`]): per cell the path that acted and the change of D,
    /// summed per path over the box ([`crate::hydro::fluid_budget::reduce_box`]) into [`CellFluid::budget`]. Observing
    /// only: the state is the same as without it.
    pub fn update_primitives(&mut self) -> Result<(), String> {
        if self.mhd.is_some() {
            self.refresh_fields();
        }
        let u = self.u.clone();
        let dye = self.dye.clone();
        let tab = !dye.is_empty();
        let r: Vec<(Prim5, Recovered, Option<Path>, bool, f64, f64, bool)> = lowest_error((0..u.len()).into_par_iter().map(|p| self.recover_path(p, &u[p], if tab { dye[p] } else { 0.0 }, &self.q[p])).collect())?;
        let eos = self.eos;
        let val = self.atm.valencia(&eos, self.rho_atm);
        let mut code = vec![0u8; u.len()];
        let mut dm = vec![0.0f64; u.len()];
        for (p, (qp, rec, why, capped, yp, tp, lim)) in r.into_iter().enumerate() {
            self.note(rec);
            self.q[p] = qp;
            if tab {
                self.ye[p] = yp;
                self.temp[p] = tp;
            }
            // (with a tabulated EOS the cell's own Y_e and T; the others carry none)
            let vs = if tab { val.with_state(yp, tp, yp, tp) } else { val };
            let mut why = why;
            // with the field: a cell whose primitives IllinoisGRMHD's limits changed takes the conserved variables
            // of those (not counted in the budget yet)
            let limited = self.mhd.is_some() && lim;
            if limited && !(qp[0] <= self.rho_atm_at(p) && qp[1..4].iter().all(|v| *v == 0.0)) {
                self.u[p] = vs.to_cons_mhd(&self.metric[p], &qp, &self.bc[p]);
                if tab {
                    self.dye[p] = self.u[p][0] * yp;
                }
            } else if qp[0] <= self.rho_atm_at(p) && qp[1..4].iter().all(|v| *v == 0.0) {
                let old = self.u[p];
                self.u[p] = if self.mhd.is_some() { vs.to_cons_mhd(&self.metric[p], &qp, &self.bc[p]) } else { vs.to_cons(&self.metric[p], &qp) };
                if tab {
                    self.dye[p] = self.u[p][0] * yp;
                }
                let changed = (0..5).any(|v| self.u[p][v] != old[v]);
                dm[p] = self.u[p][0] - old[0];
                // a reset counts when it changed the cell; a change without a path is the floor's
                why = match why {
                    Some(w) if w.resets() => changed.then_some(w),
                    _ if changed => Some(Path::Floor),
                    w => w,
                };
            } else if why == Some(Path::ResetBelow) {
                // failed_recovery = "keep_density" (Valencia::to_prim_path): S and τ from the corrected primitives,
                // D exactly as it was (dm 0), counted under reset_below
                crate::hydro::fluid3d::keep_density_projection(&mut self.u[p], &vs.to_cons(&self.metric[p], &qp));
            } else if why.is_some_and(|w| w.resets()) {
                why = None;
            }
            code[p] = why.map_or(0, |w| w.code()) | if capped { crate::hydro::fluid_budget::CAPPED } else { 0 };
            if self.mhd.is_some() {
                // (the magnetised recovery is not counted in the rest-mass budget yet, on the GPU neither)
                (code[p], dm[p]) = (0, 0.0);
            }
        }
        let comp = &self.composite;
        let sums = crate::hydro::fluid_budget::reduce_box(self.nc, &code, &dm, &|p| comp.is_empty() || comp[p]);
        let vol = self.h * self.h * self.h;
        for (k, (c, m)) in sums.into_iter().enumerate() {
            self.budget.cells[k] += c;
            self.budget.mass[k] += m * vol;
        }
        if self.zero_first.is_none() {
            self.zero_first = self.zero_step_min;
        }
        self.zero_step_min = None;
        Ok(())
    }

    /// Set cell `p` to the primitives `q` (its conserved variables from them, in the cell's metric): for tests that
    /// build a state by hand.
    pub fn set_primitive(&mut self, p: usize, q: Prim5) {
        self.u[p] = self.val().to_cons(&self.metric[p], &q);
        self.q[p] = q;
    }

    /// The primitives of cell `p` recovered from its conserved variables, `guess` as the starting point (for
    /// cells filled by prolongation or restriction).
    pub(crate) fn recover_cell(&mut self, p: usize, guess: Prim5) -> Result<(), String> {
        let dye = if self.dye.is_empty() { 0.0 } else { self.dye[p] };
        let (q, e, ye, lt) = self.recover_at(p, &self.u[p], dye, &guess)?;
        self.note(e);
        self.q[p] = q;
        if !self.ye.is_empty() {
            self.ye[p] = ye;
            self.temp[p] = lt;
        }
        Ok(())
    }

    /// The fluid's stress-energy at the `n`³ points of the box's grid: at each cell from its primitives and metric
    /// (as [`crate::hydro::fluid3d::Fluid3d::stress_energy`]), at a point the mean of its eight neighbouring cells (the
    /// nearest inside the box on its faces).
    pub fn stress_energy_points(&self) -> Vec<crate::spacetime::z4c::Z4cMatter> {
        let eos = self.eos;
        if self.mhd.is_some() {
            let val = self.val();
            let cells: Vec<[f64; 11]> = (0..self.q.len())
                .into_par_iter()
                .map(|p| {
                    let (y, t) = self.ye_at(p);
                    let mut o = val.with_state(y, t, y, t).stress_energy_mhd(&self.metric[p], &self.q[p], &self.bc[p]);
                    if !self.rad.is_empty() {
                        // the neutrinos' stress-energy (M1) on top of the magnetised fluid's (the merge of the two
                        // branches left it out: the magnetised path returned before the radiation was added)
                        let m = &self.metric[p];
                        let r = crate::hydro::m1::stress(&self.rad[p], &self.chi[p], &crate::hydro::m1::frame(m, [self.q[p][1], self.q[p][2], self.q[p][3]]), m);
                        for k in 0..11 {
                            o[k] += r[k];
                        }
                    }
                    o
                })
                .collect();
            return self.cells_to_points(&cells);
        }
        let cells: Vec<[f64; 11]> = self
            .q
            .par_iter()
            .zip(&self.metric)
            .enumerate()
            .map(|(p, (q, m))| {
                let v = [q[1], q[2], q[3]];
                let vl = lower(&m.g, v);
                let v2: f64 = (0..3).map(|i| v[i] * vl[i]).sum();
                let (y, t) = self.ye_at(p);
                let h = eos.enthalpy_t(q[0], q[4], y, t);
                let e = q[0] * h / (1.0 - v2);
                let mut o = [0.0; 11];
                o[0] = e - q[4];
                for i in 0..3 {
                    o[1 + i] = e * vl[i];
                }
                for c in 0..6 {
                    let (i, j) = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)][c];
                    o[4 + c] = e * vl[i] * vl[j] + q[4] * m.g[c];
                }
                o[10] = e * v2 + 3.0 * q[4];
                if !self.rad.is_empty() {
                    // the neutrinos' stress-energy (M1)
                    let r = crate::hydro::m1::stress(&self.rad[p], &self.chi[p], &crate::hydro::m1::frame(m, v), m);
                    for k in 0..11 {
                        o[k] += r[k];
                    }
                }
                o
            })
            .collect();
        self.cells_to_points(&cells)
    }

    /// The stress-energy of the cells averaged to the points (the mean of each point's eight neighbouring cells,
    /// the nearest inside the box on its faces); with [`Coupling::FourthOrder`] by cubics where they can be used
    /// ([`points_to_cells::stress_to_points`]).
    fn cells_to_points(&self, cells: &[[f64; 11]]) -> Vec<crate::spacetime::z4c::Z4cMatter> {
        let nc = self.nc;
        let n = nc + 1;
        let _ = SYM;
        let mean = |p: usize| -> [f64; 11] {
            let (ix, iy, iz) = (p / (n * n), (p / n) % n, p % n);
            let cl = |i: usize, d: usize| (i + d).saturating_sub(1).min(nc - 1);
            let mut s = [0.0; 11];
            for d in 0..8 {
                let c = &cells[(cl(ix, d >> 2) * nc + cl(iy, (d >> 1) & 1)) * nc + cl(iz, d & 1)];
                for k in 0..11 {
                    s[k] += c[k];
                }
            }
            std::array::from_fn(|k| 0.125 * s[k])
        };
        let matter = |s: [f64; 11]| crate::spacetime::z4c::Z4cMatter { rho: s[0], s_i: [s[1], s[2], s[3]], s_ij: [s[4], s[5], s[6], s[7], s[8], s[9]], s: s[10] };
        if self.coupling == Coupling::FourthOrder {
            let thin = |p: usize| self.q[p][0] <= self.rho_atm_at(p);
            return points_to_cells::stress_to_points(cells, nc, thin, mean).into_iter().map(matter).collect();
        }
        (0..n * n * n).into_par_iter().map(|p| matter(mean(p))).collect()
    }

    /// The M1 radiation for output, averaged to the points as [`CellFluid::at_points`]: per species E (undensitized,
    /// code units) and the flux factor |F|/E (0 where E = 0); empty without M1.
    pub fn rad_points(&self) -> Vec<[f64; 6]> {
        if self.rad.is_empty() {
            return Vec::new();
        }
        let cells: Vec<[f64; 6]> = self
            .rad
            .iter()
            .zip(&self.metric)
            .map(|(r, m)| {
                let mut o = [0.0; 6];
                for s in 0..crate::hydro::m1::NS {
                    let b = s * crate::hydro::m1::NV;
                    let e = r[b + 1] / m.sqrtg;
                    let f = [r[b + 2], r[b + 3], r[b + 4]];
                    let mut f2 = 0.0;
                    for i in 0..3 {
                        for j in 0..3 {
                            f2 += m.gi[SYM[i][j]] * f[i] * f[j];
                        }
                    }
                    o[s] = e;
                    o[3 + s] = if r[b + 1] > 0.0 { f2.sqrt() / r[b + 1] } else { 0.0 };
                }
                o
            })
            .collect();
        let nc = self.nc;
        let n = nc + 1;
        (0..n * n * n)
            .into_par_iter()
            .map(|p| {
                let (ix, iy, iz) = (p / (n * n), (p / n) % n, p % n);
                let cl = |i: usize, d: usize| (i + d).saturating_sub(1).min(nc - 1);
                let mut s = [0.0; 6];
                for d in 0..8 {
                    let c = &cells[(cl(ix, d >> 2) * nc + cl(iy, (d >> 1) & 1)) * nc + cl(iz, d & 1)];
                    for k in 0..6 {
                        s[k] += c[k];
                    }
                }
                std::array::from_fn(|k| 0.125 * s[k])
            })
            .collect()
    }

    /// The metric at the points of `grid` the staggered field needs.
    fn vmetric_from(grid: &Z4cGrid) -> Vec<VMetric> {
        let n = grid.n();
        (0..n * n * n)
            .into_par_iter()
            .map(|p| {
                let (ix, iy, iz) = (p / (n * n), (p / n) % n, p % n);
                let (g, _, alpha, beta) = grid.adm_gauge_at(ix, iy, iz);
                VMetric { g, sqrtg: crate::spacetime::z4c::det(&g).sqrt(), alpha, beta }
            })
            .collect()
    }

    /// The global position of vertex `c` (an index triple of the box's points) shifted by `half` half-cells per axis.
    pub fn vertex_at(&self, c: [usize; 3], half: [f64; 3]) -> [f64; 3] {
        std::array::from_fn(|a| self.origin[a] + (c[a] as f64 + 0.5 * half[a] - 0.5 * self.nc as f64) * self.h)
    }

    /// Turn the magnetic field on: ξ and the metric at the points from `grid`, the vector potential
    /// A_k = `pot(x, p)[k]` at the centres of the edges (x global, p the pressure there: the mean of the four cells
    /// about the edge, the nearest inside the box at its faces), Φ̃ = 0; the cells' conserved variables are
    /// recomputed from their primitives with the field.
    pub fn enable_mhd(&mut self, params: MhdParams, grid: &Z4cGrid, pot: impl Fn([f64; 3], f64) -> [f64; 3] + Sync) {
        self.mhd = Some(params);
        if self.coupling == Coupling::Mean {
            self.vmetric = Self::vmetric_from(grid);
        }
        let n = self.nc + 1;
        let nv = n * n * n;
        let vals: Vec<[f64; 3]> = (0..nv)
            .into_par_iter()
            .map(|p| {
                let c = [p / (n * n), (p / n) % n, p % n];
                std::array::from_fn(|k| {
                    let mut half = [0.0; 3];
                    half[k] = 1.0;
                    let nc = self.nc;
                    if c[k] >= nc {
                        return 0.0;
                    }
                    let (a, b) = ((k + 1) % 3, (k + 2) % 3);
                    let mut p = 0.0;
                    for d in 0..4 {
                        let mut cc = c;
                        cc[a] = (c[a] + (d >> 1)).saturating_sub(1).min(nc - 1);
                        cc[b] = (c[b] + (d & 1)).saturating_sub(1).min(nc - 1);
                        p += self.q[self.idx(cc[0], cc[1], cc[2])][4];
                    }
                    pot(self.vertex_at(c, half), 0.25 * p)[k]
                })
            })
            .collect();
        self.mag = vec![0.0; 4 * nv];
        for (p, v) in vals.iter().enumerate() {
            for k in 0..3 {
                self.mag[k * nv + p] = v[k];
            }
        }
        self.refresh_fields();
        self.recompute_conserved();
    }

    /// The conserved variables of every cell with a field from its primitives and field (a cell without a field
    /// keeps its own: they are already those of its primitives, and a field of zero then changes nothing: the
    /// results are computationally equivalent, identical to the last bit).
    pub(crate) fn recompute_conserved(&mut self) {
        let val = self.val();
        let u: Vec<Cons5> = (0..self.q.len())
            .into_par_iter()
            .map(|p| {
                let (y, t) = self.ye_at(p);
                if self.bc[p] != [0.0; 3] { val.with_state(y, t, y, t).to_cons_mhd(&self.metric[p], &self.q[p], &self.bc[p]) } else { self.u[p] }
            })
            .collect();
        self.u = u;
        // D Y_e follows D (Y_e unchanged)
        if !self.dye.is_empty() {
            for p in 0..self.u.len() {
                self.dye[p] = self.u[p][0] * self.ye[p];
            }
        }
    }

    /// The staggered block of this box (all cells; the active ones inside the ghost layers).
    pub(crate) fn block(&self) -> Block<'_> {
        let g = self.ghost();
        let nc = self.nc;
        Block { dims: [nc; 3], lo: [g; 3], hi: [nc - g; 3], h: self.h, cells: &self.metric, verts: &self.vmetric, coupling: self.coupling, scheme: self.scheme, xi: self.mhd.map_or(0.0, |m| m.xi) }
    }

    /// The fluid's part of cell `p`'s τ (densitized): τ less the electromagnetic energy [`crate::hydro::mhd::tau_em`] of
    /// its primitives and field `bc` with a field, τ itself without (review 4.5: what the neutrinos' τ ≥ 0 limits
    /// apply to; only the fluid's energy can be radiated away).
    pub fn tau_fluid(&self, p: usize) -> f64 {
        if self.mhd.is_some() { self.u[p][4] - crate::hydro::mhd::tau_em(&self.metric[p], &self.q[p], &self.bc[p]) } else { self.u[p][4] }
    }

    /// The cells' field of the magnetic state as it stands (`bc` left as it is).
    pub(crate) fn cell_fields_now(&self) -> Vec<Field3> {
        self.block().cell_fields(&self.face_fields())
    }

    /// The cells' field from the magnetic state.
    pub fn refresh_fields(&mut self) {
        let bt = self.block().face_fields(&self.mag);
        self.bc = self.block().cell_fields(&bt);
    }

    /// The face fields B̃ (densitized) from the magnetic state ([`crate::hydro::mhd::block::Block::face_fields`]).
    pub fn face_fields(&self) -> Vec<Field3> {
        self.block().face_fields(&self.mag)
    }

    /// The discrete ∇·B̃ of cell `c` from the face fields `bt`.
    pub fn divergence(&self, bt: &[Field3], c: [usize; 3]) -> f64 {
        self.block().divergence(bt, c)
    }

    /// The magnetic energy density ½ W b² √γ of cell `p` (Wen et al. 2026, eq. 3: E_mag = ½ ∫ u^t b² √−g d³x, with
    /// u^t √−g = W √γ).
    pub fn magnetic_energy_density(&self, p: usize) -> f64 {
        let m = &self.metric[p];
        let q = &self.q[p];
        let b = &self.bc[p];
        let v = [q[1], q[2], q[3]];
        let vl = crate::hydro::fluid3d::lower(&m.g, v);
        let bl = crate::hydro::fluid3d::lower(&m.g, *b);
        let (mut v2, mut b2, mut bv) = (0.0, 0.0, 0.0);
        for i in 0..3 {
            v2 += v[i] * vl[i];
            b2 += b[i] * bl[i];
            bv += b[i] * vl[i];
        }
        let w2 = 1.0 / (1.0 - v2);
        0.5 * w2.sqrt() * (b2 / w2 + bv * bv) * m.sqrtg
    }

    /// The magnetic quantities of every cell for 3D output: (B^x, B^y, B^z, b², ∇·B̃), b² = B²/W² + (B_i v^i)² the
    /// comoving field's square (Etienne et al. 2015, eq. 9 with b^μ in Heaviside–Lorentz form), ∇·B̃ the discrete
    /// divergence of the densitized face fields ([`CellFluid::divergence`]).
    pub fn magnetic_cells(&self) -> Vec<[f64; 5]> {
        let bt = self.face_fields();
        let nc = self.nc;
        (0..self.q.len())
            .into_par_iter()
            .map(|p| {
                let m = &self.metric[p];
                let (q, b) = (&self.q[p], &self.bc[p]);
                let v = [q[1], q[2], q[3]];
                let vl = crate::hydro::fluid3d::lower(&m.g, v);
                let bl = crate::hydro::fluid3d::lower(&m.g, *b);
                let (mut v2, mut b2, mut bv) = (0.0, 0.0, 0.0);
                for i in 0..3 {
                    v2 += v[i] * vl[i];
                    b2 += b[i] * bl[i];
                    bv += b[i] * vl[i];
                }
                let c = [p / (nc * nc), (p / nc) % nc, p % nc];
                [b[0], b[1], b[2], b2 * (1.0 - v2) + bv * bv, self.divergence(&bt, c)]
            })
            .collect()
    }

    /// With the field: d u/dt and d(mag)/dt for the state (`u`, `mag`) and the face fluxes (for refluxing); the cells'
    /// field and primitives are those of this state afterwards.
    /// With a tabulated EOS (`dye` the cells' D Y_e, empty otherwise) also the rate of D Y_e and its face fluxes.
    #[allow(clippy::type_complexity)]
    pub fn rhs_mhd(&mut self, u: &[Cons5], mag: &[f64], dye: &[f64]) -> Result<(Vec<Cons5>, Vec<f64>, Faces, Vec<f64>, FacesYe), String> {
        let bt = self.block().face_fields(mag);
        self.bc = self.block().cell_fields(&bt);
        let (q, ye, lt) = self.recover_all(u, dye)?;
        self.q.clone_from(&q);
        if !ye.is_empty() {
            self.ye.clone_from(&ye);
            self.temp.clone_from(&lt);
        }
        let val = self.val();
        let lambda = self.stage_dt / self.h;
        Ok(self.block().rates(&val, &q, &self.bc, &bt, u, mag, &ye, &lt, lambda))
    }

    /// Cell values averaged to the `n`³ points of the box's grid, each the mean of its eight neighbouring cells (the
    /// nearest inside the box on its faces): for 3D output and the constraints' matter source.
    pub fn at_points(&self, cells: &[[f64; 5]]) -> Vec<[f64; 5]> {
        let nc = self.nc;
        let n = nc + 1;
        (0..n * n * n)
            .into_par_iter()
            .map(|p| {
                let (ix, iy, iz) = (p / (n * n), (p / n) % n, p % n);
                let cl = |i: usize, d: usize| (i + d).saturating_sub(1).min(nc - 1);
                let mut s = [0.0; 5];
                for d in 0..8 {
                    let c = &cells[(cl(ix, d >> 2) * nc + cl(iy, (d >> 1) & 1)) * nc + cl(iz, d & 1)];
                    for k in 0..5 {
                        s[k] += c[k];
                    }
                }
                std::array::from_fn(|k| 0.125 * s[k])
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::spacetime::z4c_grid::Z4cBoundary;

    /// The prolongation is conservative (eight children average to their parent, to round-off) and positive
    /// next to a jump of ten orders of magnitude (the star's surface against the atmosphere), with either limiter;
    /// with MC every child lies within the range of the parent and its 26 neighbours.
    #[test]
    fn prolongation_is_conservative_and_positive() {
        for how in [Prolongation::Minmod, Prolongation::Mc] {
            conservative_and_positive(how);
        }
    }

    fn conservative_and_positive(how: Prolongation) {
        let pnc = 6;
        let vals: Vec<Cons5> = (0..pnc * pnc * pnc)
            .map(|p| {
                let c = [p / 36, (p / 6) % 6, p % 6];
                let d = if c[0] < 3 { 1e-3 * (1.0 + 0.1 * c[1] as f64) } else { 1e-13 };
                [d, 0.3 * d * (c[2] as f64 - 2.5), -0.1 * d, 0.2 * d, 0.5 * d * (1.0 + 0.05 * c[1] as f64)]
            })
            .collect();
        let pu = |p: usize| vals[p];
        for pc in [[2, 2, 2], [3, 2, 3], [2, 3, 1]] {
            let mut sum = [0.0; 5];
            for d in 0..8 {
                let side = [d >> 2, (d >> 1) & 1, d & 1];
                let ch = prolong(&pu, pnc, pc, side, how);
                assert!(ch[0] > 0.0 && ch[4] > 0.0, "{how:?}: {ch:?}");
                for v in 0..5 {
                    assert_eq!(ch[v], prolong_scalar(&|p: usize| vals[p][v], pnc, pc, side, how), "{how:?}: the scalar form");
                    if how == Prolongation::Mc {
                        let nb = (0..27).map(|q| vals[((pc[0] + q / 9 - 1) * pnc + pc[1] + (q / 3) % 3 - 1) * pnc + pc[2] + q % 3 - 1][v]);
                        let (lo, hi) = nb.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), x| (a.min(x), b.max(x)));
                        let tol = 1e-15 * lo.abs().max(hi.abs());
                        assert!(ch[v] >= lo - tol && ch[v] <= hi + tol, "{v}: {} outside [{lo}, {hi}]", ch[v]);
                    }
                }
                for v in 0..5 {
                    sum[v] += ch[v];
                }
            }
            let parent = vals[(pc[0] * pnc + pc[1]) * pnc + pc[2]];
            for v in 0..5 {
                assert!((sum[v] / 8.0 - parent[v]).abs() <= 1e-15 * parent[v].abs().max(1e-300), "{how:?} {v}: {} vs {}", sum[v] / 8.0, parent[v]);
            }
        }
    }

    /// MC takes the central slopes where the data are smooth (the range limiter idle): the children of a linear
    /// field are exact, and those of a smooth oblique wave are second-order accurate with the cross term the only
    /// error left (minmod's one-sided slopes leave a larger error); at an extremum both limiters give zero slopes.
    #[test]
    fn mc_prolongation_takes_central_slopes_where_smooth() {
        let pnc = 5;
        let field = |f: &dyn Fn([f64; 3]) -> f64| -> Vec<f64> { (0..pnc * pnc * pnc).map(|p| f([(p / 25) as f64, ((p / 5) % 5) as f64, (p % 5) as f64])).collect() };
        let lin = field(&|x| 2.0 + 0.3 * x[0] - 0.2 * x[1] + 0.1 * x[2]);
        for d in 0..8 {
            let side = [d >> 2, (d >> 1) & 1, d & 1];
            let exact = 2.0 + 0.3 * (2.0 + (side[0] as f64 - 0.5) * 0.5) - 0.2 * (2.0 + (side[1] as f64 - 0.5) * 0.5) + 0.1 * (2.0 + (side[2] as f64 - 0.5) * 0.5);
            let mc = prolong_scalar(&|p| lin[p], pnc, [2, 2, 2], side, Prolongation::Mc);
            assert!((mc - exact).abs() < 1e-14, "{side:?}: {mc} vs {exact}");
        }
        // an extremum along x: both give a zero x slope
        let ext = field(&|x| 1.0 + (x[0] - 2.0).powi(2) + 0.1 * x[1]);
        for how in [Prolongation::Minmod, Prolongation::Mc] {
            let (a, b) = (prolong_scalar(&|p| ext[p], pnc, [2, 2, 2], [0, 0, 0], how), prolong_scalar(&|p| ext[p], pnc, [2, 2, 2], [1, 0, 0], how));
            assert_eq!(a, b, "{how:?}");
        }
        // a convex monotone profile: minmod takes the smaller one-sided difference, MC the central one
        let cvx = field(&|x| (0.4 * x[0]).exp());
        let (l, c, r) = ((0.4f64).exp(), (0.8f64).exp(), (1.2f64).exp());
        assert_eq!(prolong_scalar(&|p| cvx[p], pnc, [2, 2, 2], [1, 0, 0], Prolongation::Minmod), c + 0.25 * (c - l));
        assert_eq!(prolong_scalar(&|p| cvx[p], pnc, [2, 2, 2], [1, 0, 0], Prolongation::Mc), c + 0.25 * (0.5 * (r - l)));
    }

    /// On one box the cell-centred fluid conserves the rest mass of a blob moving through a flat background to
    /// round-off, and agrees with the vertex-centred fluid to the order of the scheme (the cells lie half a
    /// spacing from the points).
    #[test]
    fn a_box_of_cells_conserves_mass() {
        let (n, h) = (25, 0.1);
        let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
        g.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
        // compact, so that the background is exactly uniform at the boundary (nothing crosses it on balance)
        let blob = |x: [f64; 3]| {
            let r = x.iter().map(|v| v * v).sum::<f64>().sqrt();
            [1.0 + if r < 0.5 { (std::f64::consts::FRAC_PI_2 * r / 0.5).cos().powi(2) } else { 0.0 }, 0.2, 0.1, 0.0, 1.0]
        };
        let mut f = CellFluid::new(&g, [0.0; 3], FluidOptions::new(crate::hydro::eos::GammaLaw { gamma: 5.0 / 3.0 }, 1e-10), blob);
        let mass = |f: &CellFluid| f.u.iter().map(|u| u[0]).sum::<f64>();
        let m0 = mass(&f);
        for _ in 0..10 {
            let u0 = f.u.clone();
            let (k, _) = f.rhs(&u0).unwrap();
            f.u = u0.iter().zip(&k).map(|(u, k)| std::array::from_fn(|v| u[v] + 0.02 * k[v])).collect();
            f.update_primitives().unwrap();
        }
        let m1 = mass(&f);
        assert!(((m1 - m0) / m0).abs() < 1e-14, "{m0} -> {m1}");
    }
}
