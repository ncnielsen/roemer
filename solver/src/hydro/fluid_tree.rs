//! Fluids with mesh refinement: the cell-centred fluid of [`crate::hydro::fluid_cells`] on every box of a
//! [`RefinedTree`], coupled to the spacetime on that box as on one level, with Berger–Oliger sub-cycling.
//!
//! **Stepping.** Every box takes one step of the coupled system (Z4c on its points, the fluid on its cells) by
//! the TVD Runge–Kutta scheme of order 3 that [`crate::hydro::fluid3d::FluidZ4c`] uses on one level; a box of level l + 1
//! takes two steps per step of its parent (Berger & Oliger 1984, J. Comput. Phys. 53, 484). At every stage its
//! boundary band of points is filled from the parent as in [`RefinedTree`] (4th-order Lagrange in space, quadratic
//! in time), and its ghost cells ([`crate::hydro::fluid_cells::GHOST`] layers inside its edges, 4 with the higher-order
//! schemes of [`crate::hydro::fluid_scheme`]) from the parent's cells: linear in time
//! between the parent's states before and after its step, then the limited linear, conservative prolongation of
//! [`crate::hydro::fluid_cells`] in space (time interpolation as in Berger & Colella 1989, J. Comput. Phys. 82, 64,
//! sec. 3). With `[evolution] cowling = true` the spacetime stays as set and only the fluid steps.
//!
//! **Restriction.** After the children's two steps the parent cells their active cells cover take the mean of
//! their eight children (volume averaging: the rest mass of the fine cells handed to the coarse one, Berger &
//! Colella sec. 3; Reisswig et al. 2013, sec. II.D.b, "hydrodynamics quantities are averaged"); the spacetime by
//! injection as in [`RefinedTree`].
//!
//! **Refluxing** (Berger & Colella 1989, sec. 3, "conservative fix-up"; Carpet's refluxing, Reisswig et al. 2013,
//! sec. II.D.c). A coarse cell next to a fine box's active region was updated with the coarse flux through their
//! common face, the fine side with the fluxes of four fine faces over two fine steps; the two differ, so rest
//! mass, momentum and energy would leak at every interface. Both sides keep *flux registers*: the time integral
//! of the face fluxes over a step, i.e. the Runge–Kutta weighted sum Δt (F⁽⁰⁾/6 + F⁽¹⁾/6 + 2F⁽²⁾/3) (the TVD RK3
//! update written as u_{n+1} = u_n + Δt Σ_k b_k L(u⁽ᵏ⁾), b = (1/6, 1/6, 2/3)), summed over the two fine steps. After
//! the restriction the coarse cell outside the fine region is corrected by (Φ_coarse − ¼ Σ Φ_fine)/H with the sign
//! of its side, so that it sees exactly the flux the fine cells saw. Then D, S_i and τ summed over the composite
//! grid (every box's active cells not covered by a finer box) change only by what crosses the outer boundary and
//! by the sources: without gravity (flat space) they are conserved to round-off (test). All sums run in a fixed
//! order (axes, sides, faces in index order, the fine faces of a coarse face (0,0), (0,1), (1,0), (1,1)).
//!
//! **Moving boxes.** After the boxes follow their targets (stars: the centre of rest mass of each, see
//! [`FluidTree::centre_of_mass`]) or merge ([`RefinedTree::follow_to`]), or are rebuilt by adaptive refinement,
//! each box's fluid is rebuilt: a cell that was active in a box of the same level before keeps its values, every
//! other cell is prolonged from its (new) parent. The rest mass is unchanged by this to round-off: the cells
//! leaving a box are already held by the parent (restriction), the cells entering one are the conservative
//! prolongation of the parent cells they cover.
//!
//! **Floors and excision.** Every box applies the atmosphere, floors and hydro-excision of the one-level fluid
//! (`[fluid] excision_lapse` inside an apparent horizon, the radius and centre set by the runner); cells filled by
//! prolongation or restriction recover their primitives with the same rules. The atmosphere resets change the rest
//! mass by atmosphere amounts, as on one level.
//!
//! **Covered cells.** Berger–Oliger evolves a parent's cells under a child too, and the restriction then replaces
//! them. When a star collapses, a coarse box sees the shrinking core as a cell or two, and its own step of those
//! cells can fail to recover primitives (or give NaN) although the finer boxes are well; their values are
//! discarded anyway. So a failed recovery in a cell at least [`COVERED_MARGIN`] cells inside a child's active
//! region ([`CellFluid::covered`]) gives the atmosphere instead of stopping the run, and is counted
//! ([`FluidTree::covered_resets`]); a failure anywhere else still stops it. The Einstein Toolkit's GRHydro does the
//! same: its check of failed recoveries skips the points Carpet restricts from a finer level ("Even with mesh
//! refinement, this point is not restricted from a finer level, so this is really an error",
//! `check_GRHydro_C2P_failed` with the evolution mask; Mösta et al. 2014, Class. Quantum Grav. 31, 015005);
//! Athena++-based codes (GR-Athena++, AthenaK) evolve only the finest block at each place, so they have no covered
//! cells at all (Stone et al. 2020, ApJS 249, 4).

#![allow(clippy::needless_range_loop)] // index loops over the five conserved variables and the stages

use crate::hydro::eos::Eos;
use crate::hydro::fluid3d::{Atmosphere, Cons5, Prim5};
use crate::hydro::fluid_budget::FluidBudget;
use crate::hydro::fluid_options::FluidOptions;
use crate::hydro::prolong_fallback::ParentCells;
use crate::hydro::fluid_cells::{prolong, prolong_scalar, CellFluid, Faces, FacesYe, Prolongation};
use crate::hydro::fluid_scheme::FluidScheme;
use crate::hydro::mhd::OuterPotential;
use crate::mesh::refinement::Refined;
use crate::mesh::refinement_tree::{FollowTarget, RefinedTree};
use crate::spacetime::z4c::Z4cParams;

/// Parent cells left out of [`CellFluid::covered`] inside the edge of a child's active region: one for the
/// prolongation of the child's ghost cells (its limited slope reads the neighbouring parent cell) and three for the
/// widest reconstruction (WENO-Z, cells c − 3 .. c + 2), so that an atmosphere reset in a covered cell changes no
/// parent value the child reads in the stage it happens.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const COVERED_MARGIN: usize = 4;

/// The fluid on every box of a refinement tree, with the tree's spacetime.
pub struct FluidTree {
    pub tree: RefinedTree,
    /// One fluid per box, `fluids[l][i]` on `tree.levels[l][i]`.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fluids: Vec<Vec<CellFluid>>,
    pub params: Z4cParams,
    pub eps_ko: f64,
    /// The spacetime stays fixed (Cowling): only the fluid steps.
    pub cowling: bool,
    /// Flux correction at the coarse–fine interfaces (on; off only to show what it does).
    pub reflux: bool,
    /// Per box: the flux integral of its own step (boxes with children).
    own: Vec<Vec<Option<Faces>>>,
    /// Per box of level ≥ 1: the flux integral over its parent's step (its two steps).
    up: Vec<Vec<Option<Faces>>>,
    /// Failed recoveries in covered cells reset to the atmosphere in the steps so far (of this object: not kept in
    /// checkpoints), [`FluidTree::covered_resets`].
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub resets_covered: u64,
    /// Failed recoveries in the strong field near a horizon reset to the atmosphere in the steps so far (not kept
    /// in checkpoints), [`FluidTree::strong_field_resets`].
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub resets_strong: u64,
    /// The finest boxes' states after each of their last fine steps, for the failure snapshot
    /// ([`crate::hydro::failure`]); None (the default): not kept. Not in checkpoints.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub ring: Option<crate::hydro::failure::FailureRing>,
    /// Fine steps of each finest box in the current coarse step (the ring's times).
    ring_steps: Vec<usize>,
    /// The rest-mass budget since the start of the run ([`crate::hydro::fluid_budget`]): the interventions per path, the
    /// outflow, the regrids. Observing only. Kept in checkpoints through the output (`fluid_budget_pending`).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub budget: FluidBudget,
    /// The same for the flux of D Y_e (a tabulated EOS).
    own_ye: Vec<Vec<Option<FacesYe>>>,
    up_ye: Vec<Vec<Option<FacesYe>>>,
    /// Neutrino leakage ([`crate::hydro::neutrinos`]; set by [`FluidTree::enable_leakage`]): its settings and constants.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub leakage: Option<(crate::hydro::neutrinos::Leakage, [f64; crate::hydro::neutrinos::NP])>,
    /// The M1 transport ([`crate::hydro::m1`]; set by [`FluidTree::enable_m1`]): its settings and constants.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub m1: Option<(crate::hydro::m1::M1, Vec<f64>)>,
    /// The flux registers of the radiation (as `own`, `up`).
    own_rad: Vec<Vec<Option<crate::hydro::m1::RadFaces>>>,
    up_rad: Vec<Vec<Option<crate::hydro::m1::RadFaces>>>,
    /// Cell-species where the implicit solve fell back to χ = 1/3 (a count over the run).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub m1_fallbacks: usize,
    /// Cell updates where the implicit solve failed with χ = 1/3 too and took the fluid-frame estimate
    /// ([`crate::hydro::m1::FAILED`]; a count over the run: in the M1 `neutrinos` series and, through the output's attribute
    /// `m1_failures`, in checkpoints).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub m1_failures: usize,
    /// The radiation that left through level 0's outer boundary since M1 was switched on (code units): energy Σ E,
    /// momentum Σ F_i, lepton number N_νe − N_ν̄e.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub m1_left: [f64; 5],
    /// Tests only: the fluid's own step skipped (the matter changes only by the neutrinos' exchange), so that the
    /// coupling's budget can be checked without the fluid's flow through the outer boundary.
    #[doc(hidden)]
    pub radiation_only: bool,
}

/// What a box needs from its parent while it steps.
struct Parent<'a> {
    z_old: &'a [f64],
    z_new: &'a [f64],
    z_older: Option<&'a [f64]>,
    pn: usize,
    ph: f64,
    u_old: &'a [Cons5],
    u_new: &'a [Cons5],
    /// The parent's magnetic state before and after its step (empty without a field).
    m_old: &'a [f64],
    m_new: &'a [f64],
    /// D Y_e of the parent before and after its step (empty without a table).
    dye_old: &'a [f64],
    dye_new: &'a [f64],
    /// The radiation of the parent before and after its step (empty without M1).
    rad_old: &'a [crate::hydro::m1::Rad],
    rad_new: &'a [crate::hydro::m1::Rad],
    pnc: usize,
    /// The parent cell index of the child's cell 0, per axis.
    off: [usize; 3],
    /// This step covers parent times s0 .. s0 + ds (fractions of the parent step).
    s0: f64,
    ds: f64,
}

/// The parent cell index of box `c`'s cell 0 (per axis), `c` lying in `p` with edges on `p`'s points.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn cell_offset(p: &CellFluid, c: &CellFluid) -> [usize; 3] {
    std::array::from_fn(|a| {
        let lo_c = c.origin[a] - 0.5 * c.nc as f64 * c.h;
        let lo_p = p.origin[a] - 0.5 * p.nc as f64 * p.h;
        ((lo_c - lo_p) / p.h).round() as usize
    })
}

/// Whether entry `c` of the vertex lattice holds component `k` of the magnetic state (0–2: A_k, 3: Φ̃) in a box of
/// `nc` cells per side, and whether it is active (updated by the box: [`crate::hydro::mhd::block`]) with `g` ghost layers.
fn mag_entry(nc: usize, g: usize, c: [usize; 3], k: usize) -> (bool, bool) {
    let exists = (0..3).all(|a| if a == k { c[a] < nc } else { c[a] <= nc });
    let active = (0..3).all(|a| if a == k { (g..nc - g).contains(&c[a]) } else { (g..=nc - g).contains(&c[a]) });
    (exists, active)
}

/// The one-dimensional weights of [`prolong_mag`] along one axis: (parent index, weight) pairs and their number, for
/// the child index `ci` with parent base index `base` (`off + ci/2`); `staggered` along A_k's own axis (cell
/// centres), else along vertices (`n` of them in the parent).
///
/// IllinoisGRMHD's operators (Etienne et al. 2015, Class. Quantum Grav. 32, 175009, sec. 2, step iii: "Third-order,
/// line-averaged Lagrange prolongation/restriction is performed on A_i and √γΦ"):
/// - along A_k's axis the edge values are taken as line averages over their edges: the two child edges along a
///   parent edge take A(base) ∓ ⅛ (A(base + 1) − A(base − 1)), the averages over the two halves of the parabola
///   through the three parent line averages (exact for quadratics: third order), and their mean is the parent's
///   value, so the line integral of A along a parent edge (and with it the flux of B̃ through every parent face the
///   child's faces tile, Stokes) is kept;
/// - on vertices a child vertex that is a parent vertex takes its value (even `ci`); a child vertex halfway between
///   parent vertices i and i + 1 the cubic Lagrange polynomial through i − 1 … i + 2, weights (−1, 9, 9, −1)/16
///   (linear, (½, ½), where the four points would leave the parent).
fn mag_weights(ci: usize, base: usize, staggered: bool, n: usize) -> ([(usize, f64); 4], usize) {
    let mut w = [(0usize, 0.0f64); 4];
    if staggered {
        let sgn = if ci % 2 == 1 { 0.125 } else { -0.125 };
        w[0] = (base, 1.0);
        w[1] = (base + 1, sgn);
        w[2] = (base - 1, -sgn);
        return (w, 3);
    }
    if ci.is_multiple_of(2) {
        w[0] = (base, 1.0);
        return (w, 1);
    }
    if base >= 1 && base + 2 < n {
        w = [(base - 1, -1.0 / 16.0), (base, 9.0 / 16.0), (base + 1, 9.0 / 16.0), (base + 2, -1.0 / 16.0)];
        return (w, 4);
    }
    w[0] = (base, 0.5);
    w[1] = (base + 1, 0.5);
    (w, 2)
}

/// The value of component `k` of the magnetic state at entry `c` of a child box from its parent's (`pm` the
/// parent's component by vertex-lattice index, `pn` its vertices per side, `off` the parent vertex of the child's
/// vertex 0): the tensor product of the one-dimensional weights of [`mag_weights`]. Any
/// interpolation of A keeps ∇·B̃ = 0 on the child to round-off, B̃ being the discrete curl of A (Etienne et al. 2015,
/// sec. 3.2: "evolving the vector potential enables us to use any interpolation scheme at AMR refinement boundaries
/// without introducing nonzero divergence"). The prolonged entries are ghosts: the flux of B̃ through the parent
/// faces the child's active region tiles is set by the restriction ([`FluidTree::restrict`]), not by these weights.
fn prolong_mag(pm: &[f64], pn: usize, off: [usize; 3], c: [usize; 3], k: usize) -> f64 {
    let mut w = [[(0usize, 0.0f64); 4]; 3];
    let mut len = [0usize; 3];
    for a in 0..3 {
        let base = off[a] + c[a] / 2;
        (w[a], len[a]) = mag_weights(c[a], base, a == k, pn);
    }
    let mut s = 0.0;
    for x in 0..len[0] {
        for y in 0..len[1] {
            for z in 0..len[2] {
                let (i, wi) = w[0][x];
                let (j, wj) = w[1][y];
                let (l, wl) = w[2][z];
                s += wi * wj * wl * pm[(i * pn + j) * pn + l];
            }
        }
    }
    s
}

/// IllinoisGRMHD's outer boundary for the magnetic state (Etienne et al. 2015, sec. 3.5, eqs. 39–40) on a level-0
/// box: every component's ghost layers extrapolated linearly from inside, E_{i+1} = 2E_i − E_{i−1}, the innermost
/// ghost layer first in +x, +y, +z, then −x, −y, −z, then the next layer outward, each over the whole face of the
/// lattice (so that edges and corners take the values just set). Along A_k's own axis the entries are the edge
/// centres (`nc` of them), along the others the vertices (`nc + 1`). With `gradient` A's component along the normal is
/// constant instead ([`OuterPotential::Gradient`]).
pub(crate) fn extrapolate_mag(mag: &mut [f64], nc: usize, g: usize, gradient: bool) {
    let n = nc + 1;
    let nv = n * n * n;
    for m in 1..=g {
        for side in 0..2 {
            for a in 0..3 {
                let (b, c) = ((a + 1) % 3, (a + 2) % 3);
                for k in 0..4 {
                    let len = |x: usize| if x == k { nc } else { n };
                    // the entry set and its two inner neighbours along a
                    let (dst, i1, i2) = if side == 0 {
                        let last = len(a) - 1 - g; // the last active entry along a
                        (last + m, last + m - 1, last + m - 2)
                    } else {
                        (g - m, g - m + 1, g - m + 2)
                    };
                    for jb in 0..len(b) {
                        for jc in 0..len(c) {
                            let at = |ia: usize| {
                                let mut x = [0usize; 3];
                                x[a] = ia;
                                x[b] = jb;
                                x[c] = jc;
                                k * nv + (x[0] * n + x[1]) * n + x[2]
                            };
                            mag[at(dst)] = if gradient && k == a { mag[at(i1)] } else { 2.0 * mag[at(i1)] - mag[at(i2)] };
                        }
                    }
                }
            }
        }
    }
}

fn zero_faces(n: usize) -> Faces {
    std::array::from_fn(|_| vec![[0.0; 5]; n])
}

fn zero_faces_ye(n: usize) -> FacesYe {
    std::array::from_fn(|_| vec![0.0; n])
}

fn zero_rad_faces(n: usize) -> crate::hydro::m1::RadFaces {
    std::array::from_fn(|_| vec![[0.0; crate::hydro::m1::NR]; n])
}

/// acc += F for the radiation's registers (F already the time integral).
fn accumulate_rad(acc: &mut Option<crate::hydro::m1::RadFaces>, f: &crate::hydro::m1::RadFaces) {
    if let Some(acc) = acc {
        for a in 0..3 {
            for (x, y) in acc[a].iter_mut().zip(&f[a]) {
                for v in 0..crate::hydro::m1::NR {
                    x[v] += y[v];
                }
            }
        }
    }
}

/// acc += c F for the D Y_e fluxes.
fn accumulate_ye(acc: &mut Option<FacesYe>, f: &FacesYe, c: f64) {
    if let Some(acc) = acc {
        for a in 0..3 {
            for (x, y) in acc[a].iter_mut().zip(&f[a]) {
                *x += c * y;
            }
        }
    }
}

/// acc += c F (every face).
fn accumulate(acc: &mut Option<Faces>, f: &Faces, c: f64) {
    if let Some(acc) = acc {
        for a in 0..3 {
            for (x, y) in acc[a].iter_mut().zip(&f[a]) {
                for v in 0..5 {
                    x[v] += c * y[v];
                }
            }
        }
    }
}

impl FluidTree {
    /// The fluid on every box of `tree` (whose spacetime is set) with the options `opts` (equation of state,
    /// atmosphere, scheme and its ghost layers), primitives from `prim` (global coordinates) at the cells' centres; the
    /// coarse cells under finer boxes then take their children's mean, so that the levels agree from the start. The
    /// spacetime evolves with the Z4c parameters `params` and the dissipation `eps_ko`, or stays fixed (`cowling`).
    pub fn new(tree: RefinedTree, opts: FluidOptions, prim: impl Fn([f64; 3]) -> Prim5 + Sync, params: Z4cParams, eps_ko: f64, cowling: bool) -> crate::Result<Self> {
        Self::new_s(tree, opts, prim, params, eps_ko, cowling).map_err(crate::Error::initial_data)
    }

    fn new_s(tree: RefinedTree, opts: FluidOptions, prim: impl Fn([f64; 3]) -> Prim5 + Sync, params: Z4cParams, eps_ko: f64, cowling: bool) -> Result<Self, String> {
        let scheme = opts.scheme;
        let g = scheme.ghost();
        for (l, lv) in tree.levels.iter().enumerate() {
            for nd in lv {
                let nc = nd.grid.n() - 1;
                if l > 0 && nc <= 2 * g {
                    return Err(format!("a level-{l} box of {} points is too small for the {} ghost cells of the {} reconstruction", nd.grid.n(), g, scheme.reconstruction.name()));
                }
            }
        }
        let fluids: Vec<Vec<CellFluid>> = tree.levels.iter().map(|lv| lv.iter().map(|nd| CellFluid::new(&nd.grid, nd.origin, opts, &prim)).collect()).collect();
        let mut ft = Self { tree, fluids, params, eps_ko, cowling, reflux: true, own: Vec::new(), up: Vec::new(), own_ye: Vec::new(), up_ye: Vec::new(), leakage: None, m1: None, own_rad: Vec::new(), up_rad: Vec::new(), m1_fallbacks: 0, m1_failures: 0, m1_left: [0.0; 5], radiation_only: false, resets_covered: 0, resets_strong: 0, ring: None, ring_steps: Vec::new(), budget: FluidBudget::default() };
        ft.reset_registers();
        for l in (1..ft.fluids.len()).rev() {
            for c in 0..ft.fluids[l].len() {
                ft.restrict(l, c)?;
            }
            for i in 0..ft.fluids[l - 1].len() {
                ft.fluids[l - 1][i].update_primitives()?;
            }
        }
        // the budget counts from the first step
        for f in ft.fluids.iter_mut().flatten() {
            f.budget = FluidBudget::default();
            f.zero_fluxes = 0;
            f.zero_first = None;
        }
        Ok(ft)
    }

    /// As [`FluidTree::new`] with the numerical scheme `scheme`.
    #[deprecated(since = "0.10.0", note = "use FluidTree::new(tree, FluidOptions::new(eos, rho_atm).with_scheme(scheme), prim, params, eps_ko, cowling)")]
    #[allow(clippy::too_many_arguments)]
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn with_scheme(tree: RefinedTree, eos: impl Into<Eos>, rho_atm: f64, prim: impl Fn([f64; 3]) -> Prim5 + Sync, params: Z4cParams, eps_ko: f64, cowling: bool, scheme: FluidScheme) -> Result<Self, String> {
        Self::new(tree, FluidOptions::new(eos, rho_atm).with_scheme(scheme), prim, params, eps_ko, cowling).map_err(Into::into)
    }

    /// As [`FluidTree::new`] with the atmosphere's treatment `atm` and the numerical scheme `scheme`.
    #[deprecated(since = "0.10.0", note = "use FluidTree::new(tree, FluidOptions::new(eos, rho_atm).with_atmosphere(atm).with_scheme(scheme), prim, params, eps_ko, cowling)")]
    #[allow(clippy::too_many_arguments)]
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn with_atmosphere(tree: RefinedTree, eos: impl Into<Eos>, rho_atm: f64, atm: Atmosphere, prim: impl Fn([f64; 3]) -> Prim5 + Sync, params: Z4cParams, eps_ko: f64, cowling: bool, scheme: FluidScheme) -> Result<Self, String> {
        Self::new(tree, FluidOptions::new(eos, rho_atm).with_atmosphere(atm).with_scheme(scheme), prim, params, eps_ko, cowling).map_err(Into::into)
    }

    /// The fluid's options (those of its coarsest box; every box has the same).
    pub fn options(&self) -> FluidOptions {
        self.fluids[0][0].options()
    }

    fn reset_registers(&mut self) {
        self.own = self.fluids.iter().map(|l| vec![None; l.len()]).collect();
        self.up = self.fluids.iter().map(|l| vec![None; l.len()]).collect();
        self.own_ye = self.fluids.iter().map(|l| vec![None; l.len()]).collect();
        self.up_ye = self.fluids.iter().map(|l| vec![None; l.len()]).collect();
        self.own_rad = self.fluids.iter().map(|l| vec![None; l.len()]).collect();
        self.up_rad = self.fluids.iter().map(|l| vec![None; l.len()]).collect();
    }

    /// Set Y_e of every cell from `ye(x)` (global cell centres; a tabulated EOS), the conserved variables from the
    /// primitives, then the coarse cells under finer boxes from their children, as at the start: for initial data
    /// whose Y_e is not the cold slice's β-equilibrium (tests).
    pub fn set_ye(&mut self, ye: impl Fn([f64; 3]) -> f64) -> crate::Result<()> {
        self.set_ye_s(ye).map_err(crate::Error::initial_data)
    }

    fn set_ye_s(&mut self, ye: impl Fn([f64; 3]) -> f64) -> Result<(), String> {
        self.set_ye_with(|x, _, _| ye(x))
    }

    /// [`FluidTree::set_ye`] with Y_e from `ye(x, ρ, y = ln T)` of each cell.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn set_ye_with(&mut self, ye: impl Fn([f64; 3], f64, f64) -> f64) -> Result<(), String> {
        if !self.has_ye() {
            return Err("Y_e needs a tabulated equation of state".into());
        }
        for f in self.fluids.iter_mut().flatten() {
            for p in 0..f.u.len() {
                let rho_atm = f.rho_atm_at(p);
                if f.q[p][0] > rho_atm {
                    let y = ye(f.centre_of(p), f.q[p][0], f.temp[p]);
                    f.set_ye(p, y);
                }
            }
        }
        for l in (1..self.fluids.len()).rev() {
            for c in 0..self.fluids[l].len() {
                self.restrict(l, c)?;
            }
            for i in 0..self.fluids[l - 1].len() {
                self.fluids[l - 1][i].update_primitives()?;
            }
        }
        Ok(())
    }

    /// Whether the fluids carry D Y_e (a tabulated EOS).
    pub fn has_ye(&self) -> bool {
        self.fluids[0][0].eos.is_tabulated()
    }

    /// Set the hydro-excision of every box (as [`crate::hydro::fluid3d::Fluid3d`]'s, about the global `centre`).
    pub fn set_excision(&mut self, lapse: f64, radius: f64, centre: [f64; 3]) {
        for f in self.fluids.iter_mut().flatten() {
            f.excision_lapse = lapse;
            f.excision_radius = radius;
            f.excision_centre = centre;
        }
    }

    /// Whether the excision has acted on any box.
    pub fn excised(&self) -> bool {
        self.fluids.iter().flatten().any(|f| f.excised)
    }

    fn children(&self, l: usize, i: usize) -> Vec<usize> {
        match self.tree.levels.get(l + 1) {
            Some(next) => (0..next.len()).filter(|&c| next[c].parent == i).collect(),
            None => Vec::new(),
        }
    }

    /// The parent cells box (l, c)'s active cells cover, per axis: `base + 1 .. base + 1 + m`, returned as (base, m):
    /// base = off + g/2 − 1 with `off` the parent cell of the box's cell 0 and g its ghost layers (g/2 parent cells).
    fn covered(&self, l: usize, c: usize) -> ([usize; 3], usize) {
        let (p, ch) = (&self.fluids[l - 1][self.tree.levels[l][c].parent], &self.fluids[l][c]);
        let g = ch.ghost();
        (cell_offset(p, ch).map(|o| o + g / 2 - 1), (ch.nc - 2 * g) / 2)
    }

    /// The cells of box (l, i) that lie at least [`COVERED_MARGIN`] cells inside the parent cells covered by a
    /// child's active cells ([`CellFluid::covered`]; empty when there are none).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn covered_mask(&self, l: usize, i: usize) -> Vec<bool> {
        let kids = self.children(l, i);
        let nc = self.fluids[l][i].nc;
        let inner: Vec<([usize; 3], usize)> = kids.iter().map(|&c| self.covered(l + 1, c)).filter(|&(_, m)| m > 2 * COVERED_MARGIN).collect();
        if inner.is_empty() {
            return Vec::new();
        }
        let mut mask = vec![false; nc * nc * nc];
        for (off, m) in inner {
            // parent cells off + 1 .. off + m per axis are covered; the outer COVERED_MARGIN layers are left out
            let (lo, hi) = (COVERED_MARGIN + 1, m - COVERED_MARGIN);
            for i in lo..=hi {
                for j in lo..=hi {
                    for k in lo..=hi {
                        mask[((off[0] + i) * nc + off[1] + j) * nc + off[2] + k] = true;
                    }
                }
            }
        }
        mask
    }

    /// Set every box's [`CellFluid::covered`] and [`CellFluid::composite`] for the current layout.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn refresh_covered(&mut self) {
        for l in 0..self.fluids.len() {
            for i in 0..self.fluids[l].len() {
                let mask = self.covered_mask(l, i);
                self.fluids[l][i].covered = mask;
                let comp = self.composite_mask(l, i);
                self.fluids[l][i].composite = comp;
            }
        }
    }

    /// The cells of box (l, i) on the composite grid ([`FluidTree::composite_sum`]'s): on level 0 every cell, on
    /// finer levels the active ones; without the cells under a child's active cells.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn composite_mask(&self, l: usize, i: usize) -> Vec<bool> {
        let fl = &self.fluids[l][i];
        let nc = fl.nc;
        let cover: Vec<([usize; 3], usize)> = self.children(l, i).iter().map(|&c| self.covered(l + 1, c)).collect();
        (0..nc * nc * nc)
            .map(|q| {
                let c = [q / (nc * nc), (q / nc) % nc, q % nc];
                (l == 0 || (0..3).all(|a| fl.active(c[a]))) && !cover.iter().any(|(off, m)| (0..3).all(|a| c[a] > off[a] && c[a] <= off[a] + m))
            })
            .collect()
    }

    /// Collect every box's counters into [`FluidTree::budget`], in (level, index) order (the end of a coarse step
    /// that started at `t`).
    fn collect_budget(&mut self, t: f64) {
        for f in self.fluids.iter_mut().flatten() {
            let mut b = std::mem::take(&mut f.budget);
            b.zero_fluxes = std::mem::take(&mut f.zero_fluxes);
            b.first_zero_flux = f.zero_first.take().map(|k| {
                let n3 = f.nc * f.nc * f.nc;
                let x = crate::hydro::fluid_budget::face_centre(f.nc, f.h, f.origin, k / n3, k % n3);
                [t, x[0], x[1], x[2]]
            });
            self.budget.add(&b);
        }
    }

    /// Failed recoveries in covered cells reset to the atmosphere ([`CellFluid::covered`]) in the steps so far.
    pub fn covered_resets(&self) -> u64 {
        self.resets_covered
    }

    /// Failed recoveries in the strong field near a horizon reset to the atmosphere
    /// ([`CellFluid::strong_sqrt_gamma`], [`crate::hydro::fluid_cells::NEAR_HORIZON`]) in the steps so far.
    pub fn strong_field_resets(&self) -> u64 {
        self.resets_strong
    }

    /// One step of the coarsest level by `dt` (level l takes 2^l steps). A failure in a box names it
    /// ([`crate::Error::in_box`]).
    pub fn step(&mut self, dt: f64) -> crate::Result<()> {
        if self.own.len() != self.fluids.len() || self.own.iter().zip(&self.fluids).any(|(a, b)| a.len() != b.len()) {
            self.reset_registers();
        }
        self.refresh_covered();
        self.ring_steps = vec![0; self.fluids.last().map_or(0, |l| l.len())];
        self.advance(0, 0, dt, None)?;
        for f in self.fluids.iter_mut().flatten() {
            self.resets_covered += std::mem::take(&mut f.covered_resets);
            self.resets_strong += std::mem::take(&mut f.strong_resets);
        }
        self.collect_budget(self.tree.t);
        self.tree.t += dt;
        Ok(())
    }

    /// The stage rates of box (l, i): the fluid's on its cells (with its face fluxes) and, unless Cowling, Z4c's
    /// with the fluid's stress-energy as the source (as [`crate::hydro::fluid3d::FluidZ4c`]).
    #[allow(clippy::type_complexity)] // (Z4c's rates, the fluid's, the magnetic state's, the face fluxes, D Y_e's rates and fluxes)
    fn rates(&mut self, l: usize, i: usize) -> Result<(Vec<f64>, Vec<Cons5>, Vec<f64>, Faces, Vec<f64>, FacesYe), String> {
        let grid = &mut self.tree.levels[l][i].grid;
        let fluid = &mut self.fluids[l][i];
        if !self.cowling && !Self::fill_takes_metric(l, fluid) {
            fluid.refresh_metric(grid);
        }
        let u = fluid.u.clone();
        let dye = fluid.dye.clone();
        let (kf, km, faces, ky, faces_ye) = if fluid.mhd.is_some() {
            let m = fluid.mag.clone();
            fluid.rhs_mhd(&u, &m, &dye)?
        } else {
            let (kf, ky, faces, faces_ye) = fluid.rhs_ye(&u, &dye)?;
            (kf, Vec::new(), faces, ky, faces_ye)
        };
        let kz = if self.cowling {
            Vec::new()
        } else {
            grid.set_source(Some(std::sync::Arc::new(fluid.stress_energy_points())));
            grid.rhs(&self.params, self.eps_ko)
        };
        Ok((kz, kf, km, faces, ky, faces_ye))
    }

    /// Whether the ghost filling of a box of level `l` refreshes its cells' metric: with the MC prolongation, whose
    /// fall-back tries the children in it ([`crate::hydro::prolong_fallback`]). The stage or the recovery after it has
    /// the same spacetime and takes that metric.
    fn fill_takes_metric(l: usize, f: &CellFluid) -> bool {
        l > 0 && f.prolongation == Prolongation::Mc
    }

    /// The cells' metric of box (l, i) from its current spacetime, where the ghost filling takes it.
    fn metric_for_fill(&mut self, l: usize, i: usize) {
        if !self.cowling && Self::fill_takes_metric(l, &self.fluids[l][i]) {
            self.fluids[l][i].refresh_metric(&self.tree.levels[l][i].grid);
        }
    }

    /// Fill box (l, i)'s ghost cells from the parent at parent-step fraction `s`.
    fn fill_ghosts(fluid: &mut CellFluid, p: &Parent, s: f64) -> Result<(), String> {
        let (w_old, w_new) = (1.0 - s, s);
        let pu = |q: usize| -> Cons5 { std::array::from_fn(|v| w_old * p.u_old[q][v] + w_new * p.u_new[q][v]) };
        let (nc, how) = (fluid.nc, fluid.prolongation);
        let mut filled = Vec::new();
        for i in 0..nc {
            for j in 0..nc {
                for k in 0..nc {
                    if fluid.active(i) && fluid.active(j) && fluid.active(k) {
                        continue;
                    }
                    let c = [i, j, k];
                    let pc: [usize; 3] = std::array::from_fn(|a| p.off[a] + c[a] / 2);
                    let side: [usize; 3] = std::array::from_fn(|a| c[a] % 2);
                    let idx = fluid.idx(i, j, k);
                    filled.push(idx);
                    fluid.u[idx] = prolong(&pu, p.pnc, pc, side, how);
                    if !p.dye_old.is_empty() {
                        let py = |q: usize| -> f64 { w_old * p.dye_old[q] + w_new * p.dye_new[q] };
                        fluid.dye[idx] = prolong_scalar(&py, p.pnc, pc, side, how);
                    }
                }
            }
        }
        if fluid.mhd.is_some() {
            let (n, pn) = (nc + 1, p.pnc + 1);
            let (nv, pnv) = (n * n * n, pn * pn * pn);
            let g = fluid.ghost();
            let pm: Vec<f64> = p.m_old.iter().zip(p.m_new).map(|(a, b)| w_old * a + w_new * b).collect();
            for k in 0..4 {
                for q in 0..nv {
                    let c = [q / (n * n), (q / n) % n, q % n];
                    let (exists, active) = mag_entry(nc, g, c, k);
                    if exists && !active {
                        fluid.mag[k * nv + q] = prolong_mag(&pm[k * pnv..(k + 1) * pnv], pn, p.off, c, k);
                    }
                }
            }
        }
        if how == Prolongation::Mc {
            // where a child has no primitives, its parent's children fall back (crate::hydro::prolong_fallback)
            let bc = fluid.mhd.is_some().then(|| fluid.cell_fields_now());
            let py = |q: usize| -> f64 { w_old * p.dye_old[q] + w_new * p.dye_new[q] };
            let cells = ParentCells { u: &pu, dye: (!p.dye_old.is_empty()).then_some(&py), nc: p.pnc, off: p.off };
            let (fell, parent) = fluid.fall_back(&filled, &cells, bc.as_deref(), |f, q| f.q[q][4]);
            fluid.budget.fell_back += fell as u64;
            fluid.budget.parents_value += parent as u64;
        }
        Ok(())
    }

    /// One TVD RK3 step of box (l, i), band and ghosts filled from the parent at every stage, the face fluxes
    /// integrated into its registers.
    fn rk3_box(&mut self, l: usize, i: usize, dt: f64, parent: Option<&Parent>) -> Result<(), String> {
        let offset: [f64; 3] = if l > 0 {
            let p = &self.tree.levels[l - 1][self.tree.levels[l][i].parent];
            std::array::from_fn(|a| self.tree.levels[l][i].origin[a] - p.origin[a])
        } else {
            [0.0; 3]
        };
        let cowling = self.cowling;
        // `ends`: the box's step ends here (its spacetime then: Z4cGrid::end_step, before the matter takes the metric)
        let fill = |ft: &mut Self, frac: f64, ends: bool| -> Result<(), String> {
            if let Some(p) = parent {
                let s = p.s0 + frac * p.ds;
                if !cowling {
                    Refined::fill_band(&mut ft.tree.levels[l][i].grid, p.pn, p.ph, offset, p.z_old, p.z_new, p.z_older, s, crate::mesh::join::JoinOrder::Four);
                    if ends {
                        ft.tree.levels[l][i].grid.end_step(&ft.params);
                    }
                }
                ft.metric_for_fill(l, i);
                Self::fill_ghosts(&mut ft.fluids[l][i], p, s)?;
            } else {
                if ends && !cowling {
                    ft.tree.levels[l][i].grid.end_step(&ft.params);
                }
                if let Some(outer) = ft.fluids[l][i].mhd.map(|m| m.outer).filter(|&o| o != OuterPotential::Fixed) {
                    let f = &mut ft.fluids[l][i];
                    let (nc, g) = (f.nc, f.ghost());
                    extrapolate_mag(&mut f.mag, nc, g, outer == OuterPotential::Gradient);
                }
            }
            Ok(())
        };
        // the ghosts at the start of the step (the parent may have been corrected since the last fill)
        if let Some(p) = parent {
            self.metric_for_fill(l, i);
            Self::fill_ghosts(&mut self.fluids[l][i], p, p.s0)?;
        }
        let comb = |a: f64, x: &[f64], b: f64, y: &[f64], c: f64, k: &[f64], out: &mut [f64]| {
            for i in 0..out.len() {
                out[i] = a * x[i] + b * y[i] + c * k[i];
            }
        };
        let combf = |a: f64, x: &[Cons5], b: f64, y: &[Cons5], c: f64, k: &[Cons5]| -> Vec<Cons5> {
            x.iter().zip(y).zip(k).map(|((x, y), k)| std::array::from_fn(|v| a * x[v] + b * y[v] + c * k[v])).collect()
        };
        let z0 = if cowling { Vec::new() } else { self.tree.levels[l][i].grid.raw().to_vec() };
        self.fluids[l][i].stage_dt = dt;
        let u0 = self.fluids[l][i].u.clone();
        let m0 = self.fluids[l][i].mag.clone();
        let combm = |a: f64, x: &[f64], b: f64, y: &[f64], c: f64, k: &[f64]| -> Vec<f64> { x.iter().zip(y).zip(k).map(|((x, y), k)| a * x + b * y + c * k).collect() };
        let mut m1 = Vec::new();
        let mut m2 = Vec::new();
        let y0 = self.fluids[l][i].dye.clone();
        let tab = !y0.is_empty();
        let weights = [dt / 6.0, dt / 6.0, 2.0 / 3.0 * dt];
        let (mut z1, mut u1, mut y1) = (Vec::new(), Vec::new(), Vec::new());
        let (mut z2, mut u2, mut y2) = (Vec::new(), Vec::new(), Vec::new());
        for stage in 0..3 {
            let (kz, kf, km, faces, ky, faces_ye) = self.rates(l, i)?;
            if l == 0 {
                // the rest mass through level 0's outer faces (fluid_budget)
                let f = &self.fluids[l][i];
                let rows = crate::hydro::fluid_budget::boundary_rows(&faces, f.nc, f.ghost());
                self.budget.outflow += crate::hydro::fluid_budget::stage_outflow(&rows, weights[stage], f.h);
            }
            accumulate(&mut self.own[l][i], &faces, weights[stage]);
            accumulate(&mut self.up[l][i], &faces, weights[stage]);
            if tab {
                accumulate_ye(&mut self.own_ye[l][i], &faces_ye, weights[stage]);
                accumulate_ye(&mut self.up_ye[l][i], &faces_ye, weights[stage]);
            }
            let g = &mut self.tree.levels[l][i].grid;
            let f = &mut self.fluids[l][i];
            match stage {
                0 => {
                    if !cowling {
                        comb(1.0, &z0, 0.0, &z0, dt, &kz, g.raw_mut());
                    }
                    f.u = combf(1.0, &u0, 0.0, &u0, dt, &kf);
                    if f.mhd.is_some() {
                        f.mag = combm(1.0, &m0, 0.0, &m0, dt, &km);
                    }
                    if tab {
                        comb(1.0, &y0, 0.0, &y0, dt, &ky, &mut f.dye);
                    }
                    fill(self, 1.0, false)?;
                    u1 = self.fluids[l][i].u.clone();
                    m1 = self.fluids[l][i].mag.clone();
                    y1 = self.fluids[l][i].dye.clone();
                    if !cowling {
                        z1 = self.tree.levels[l][i].grid.raw().to_vec();
                    }
                }
                1 => {
                    if !cowling {
                        comb(0.75, &z0, 0.25, &z1, 0.25 * dt, &kz, g.raw_mut());
                    }
                    f.u = combf(0.75, &u0, 0.25, &u1, 0.25 * dt, &kf);
                    if f.mhd.is_some() {
                        f.mag = combm(0.75, &m0, 0.25, &m1, 0.25 * dt, &km);
                    }
                    if tab {
                        comb(0.75, &y0, 0.25, &y1, 0.25 * dt, &ky, &mut f.dye);
                    }
                    fill(self, 0.5, false)?;
                    u2 = self.fluids[l][i].u.clone();
                    m2 = self.fluids[l][i].mag.clone();
                    y2 = self.fluids[l][i].dye.clone();
                    if !cowling {
                        z2 = self.tree.levels[l][i].grid.raw().to_vec();
                    }
                }
                _ => {
                    if !cowling {
                        comb(1.0 / 3.0, &z0, 2.0 / 3.0, &z2, 2.0 / 3.0 * dt, &kz, g.raw_mut());
                    }
                    f.u = combf(1.0 / 3.0, &u0, 2.0 / 3.0, &u2, 2.0 / 3.0 * dt, &kf);
                    if f.mhd.is_some() {
                        f.mag = combm(1.0 / 3.0, &m0, 2.0 / 3.0, &m2, 2.0 / 3.0 * dt, &km);
                    }
                    if tab {
                        comb(1.0 / 3.0, &y0, 2.0 / 3.0, &y2, 2.0 / 3.0 * dt, &ky, &mut f.dye);
                    }
                    fill(self, 1.0, true)?;
                }
            }
        }
        if !cowling && !Self::fill_takes_metric(l, &self.fluids[l][i]) {
            let (g, f) = (&self.tree.levels[l][i].grid, &mut self.fluids[l][i]);
            f.refresh_metric(g);
        }
        self.fluids[l][i].update_primitives()
    }

    /// Advance box (l, i) and its subtree by `dt`.
    fn advance(&mut self, l: usize, i: usize, dt: f64, parent: Option<&Parent>) -> crate::Result<()> {
        let kids = self.children(l, i);
        let nc3 = self.fluids[l][i].u.len();
        self.own[l][i] = (self.reflux && !kids.is_empty()).then(|| zero_faces(nc3));
        let tab = self.has_ye();
        self.own_ye[l][i] = (tab && self.reflux && !kids.is_empty()).then(|| zero_faces_ye(nc3));
        // neutrinos, operator split at the start of the box's step: leakage (crate::hydro::neutrinos) or M1 (crate::hydro::m1)
        if self.leakage.is_some() {
            self.leak_box(l, i, dt);
        }
        let rad_old = self.fluids[l][i].rad.clone();
        if self.m1.is_some() {
            self.own_rad[l][i] = (self.reflux && !kids.is_empty()).then(|| zero_rad_faces(nc3));
            self.m1_box(l, i, dt, parent)?;
        }
        let z_old = if self.cowling { Vec::new() } else { self.tree.levels[l][i].grid.raw().to_vec() };
        let u_old = self.fluids[l][i].u.clone();
        let m_old = self.fluids[l][i].mag.clone();
        let dye_old = self.fluids[l][i].dye.clone();
        if self.radiation_only {
            self.fluids[l][i].update_primitives()?;
        } else {
            self.rk3_box(l, i, dt, parent).map_err(|e| crate::Error::in_box(l, i, e))?;
        }
        if l + 1 == self.fluids.len() {
            self.keep_in_ring(l, i, dt);
        }
        if kids.is_empty() {
            return Ok(());
        }
        let z_new = if self.cowling { Vec::new() } else { self.tree.levels[l][i].grid.raw().to_vec() };
        let u_new = self.fluids[l][i].u.clone();
        let m_new = self.fluids[l][i].mag.clone();
        let dye_new = self.fluids[l][i].dye.clone();
        let rad_new = self.fluids[l][i].rad.clone();
        let (pn, ph, pnc) = (self.tree.levels[l][i].grid.n(), self.tree.levels[l][i].grid.h(), self.fluids[l][i].nc);
        for &c in &kids {
            let off = cell_offset(&self.fluids[l][i], &self.fluids[l + 1][c]);
            let n3 = self.fluids[l + 1][c].u.len();
            self.up[l + 1][c] = self.reflux.then(|| zero_faces(n3));
            self.up_ye[l + 1][c] = (tab && self.reflux).then(|| zero_faces_ye(n3));
            self.up_rad[l + 1][c] = (self.m1.is_some() && self.reflux).then(|| zero_rad_faces(n3));
            let older = self.tree.older(l + 1, c).map(|v| v.to_vec());
            self.tree.set_older(l + 1, c, None);
            for half in 0..2 {
                let p = Parent { z_old: &z_old, z_new: &z_new, z_older: older.as_deref(), pn, ph, u_old: &u_old, u_new: &u_new, m_old: &m_old, m_new: &m_new, dye_old: &dye_old, dye_new: &dye_new, rad_old: &rad_old, rad_new: &rad_new, pnc, off, s0: 0.5 * half as f64, ds: 0.5 };
                self.advance(l + 1, c, 0.5 * dt, Some(&p))?;
            }
            if !self.cowling {
                self.tree.set_older(l + 1, c, Some(z_old.clone()));
                let offset: [f64; 3] = std::array::from_fn(|a| self.tree.levels[l + 1][c].origin[a] - self.tree.levels[l][i].origin[a]);
                let (lo, hi) = self.tree.levels.split_at_mut(l + 1);
                Refined::restrict(&mut lo[l][i].grid, &hi[0][c].grid, offset);
            }
            self.restrict(l + 1, c)?;
            if self.reflux {
                self.reflux_into_parent(l + 1, c);
            }
            self.up[l + 1][c] = None;
            self.up_ye[l + 1][c] = None;
            self.up_rad[l + 1][c] = None;
        }
        self.own[l][i] = None;
        self.own_ye[l][i] = None;
        self.own_rad[l][i] = None;
        self.fluids[l][i].update_primitives().map_err(|e| crate::Error::in_box(l, i, e))
    }

    /// Box (l, i) of the finest level after a step of `dt`, into the ring (if it is on).
    fn keep_in_ring(&mut self, l: usize, i: usize, dt: f64) {
        if self.ring.is_none() || i >= self.ring_steps.len() {
            return;
        }
        self.ring_steps[i] += 1;
        let t = self.tree.t + self.ring_steps[i] as f64 * dt;
        let mut s = crate::hydro::failure::BoxState::of(self, l, i, t);
        s.q = Vec::new();
        self.ring.as_mut().expect("on").push(s);
    }

    /// The parent cells under box (l, c)'s active cells take the mean of their eight children (conserved variables).
    fn restrict(&mut self, l: usize, c: usize) -> Result<(), String> {
        let (off, m) = self.covered(l, c);
        let p = self.tree.levels[l][c].parent;
        let (lo, hi) = self.fluids.split_at_mut(l);
        let (pf, cf) = (&mut lo[l - 1][p], &hi[0][c]);
        let g = cf.ghost();
        for i in 0..m {
            for j in 0..m {
                for k in 0..m {
                    let mut s = [0.0; 5];
                    for d in 0..8 {
                        let q = cf.idx(g + 2 * i + (d >> 2), g + 2 * j + ((d >> 1) & 1), g + 2 * k + (d & 1));
                        for v in 0..5 {
                            s[v] += cf.u[q][v];
                        }
                    }
                    let pi = pf.idx(off[0] + 1 + i, off[1] + 1 + j, off[2] + 1 + k);
                    pf.u[pi] = std::array::from_fn(|v| 0.125 * s[v]);
                    if !cf.dye.is_empty() {
                        let mut sy = 0.0;
                        for d in 0..8 {
                            sy += cf.dye[cf.idx(g + 2 * i + (d >> 2), g + 2 * j + ((d >> 1) & 1), g + 2 * k + (d & 1))];
                        }
                        pf.dye[pi] = 0.125 * sy;
                    }
                    if !cf.tau.is_empty() {
                        let mut st = [0.0; crate::hydro::neutrinos::NTAU];
                        for d in 0..8 {
                            let q = cf.idx(g + 2 * i + (d >> 2), g + 2 * j + ((d >> 1) & 1), g + 2 * k + (d & 1));
                            for v in 0..crate::hydro::neutrinos::NTAU {
                                st[v] += cf.tau[q][v];
                            }
                        }
                        pf.tau[pi] = std::array::from_fn(|v| 0.125 * st[v]);
                    }
                    if !cf.rad.is_empty() {
                        let mut sr = [0.0; crate::hydro::m1::NR];
                        let mut sc = [0.0; crate::hydro::m1::NS];
                        for d in 0..8 {
                            let q = cf.idx(g + 2 * i + (d >> 2), g + 2 * j + ((d >> 1) & 1), g + 2 * k + (d & 1));
                            for v in 0..crate::hydro::m1::NR {
                                sr[v] += cf.rad[q][v];
                            }
                            for v in 0..crate::hydro::m1::NS {
                                sc[v] += cf.chi[q][v];
                            }
                        }
                        pf.rad[pi] = std::array::from_fn(|v| 0.125 * sr[v]);
                        pf.chi[pi] = std::array::from_fn(|v| 0.125 * sc[v]);
                    }
                }
            }
        }
        if cf.mhd.is_some() {
            // the magnetic state on the parent's edges and vertices the child's active region covers (its boundary
            // included): Φ̃ by injection (a parent vertex is a child vertex), A_k by the mean of the two child edges
            // along the parent edge (the line integral of A, so that the flux of B̃ through a parent face is the sum
            // over the child faces tiling it, Stokes). The child evolved its boundary edges with its own electric
            // fields, so this restriction is the refluxing of the induction equation: the parent's boundary edges
            // take the time integral of the fine electric fields, as the corrected EMFs of constrained-transport
            // refinement do (Balsara 2001, J. Comput. Phys. 174, 614; for the vector potential Etienne et al. 2012).
            let (n, pn) = (cf.nc + 1, pf.nc + 1);
            let (nv, pnv) = (n * n * n, pn * pn * pn);
            let cv = |c: [usize; 3]| (c[0] * n + c[1]) * n + c[2];
            let pv = |c: [usize; 3]| (c[0] * pn + c[1]) * pn + c[2];
            for i in 0..=m {
                for j in 0..=m {
                    for k in 0..=m {
                        let ci = [g + 2 * i, g + 2 * j, g + 2 * k];
                        let pc = [off[0] + 1 + i, off[1] + 1 + j, off[2] + 1 + k];
                        pf.mag[3 * pnv + pv(pc)] = cf.mag[3 * nv + cv(ci)];
                        for a in 0..3 {
                            if [i, j, k][a] == m {
                                continue;
                            }
                            let mut c2 = ci;
                            c2[a] += 1;
                            pf.mag[a * pnv + pv(pc)] = 0.5 * (cf.mag[a * nv + cv(ci)] + cf.mag[a * nv + cv(c2)]);
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// Correct the parent cells next to box (l, c)'s active region by the difference of the coarse and the fine
    /// flux integrals through their common faces (Berger & Colella's refluxing).
    fn reflux_into_parent(&mut self, l: usize, c: usize) {
        let (off, m) = self.covered(l, c);
        let p = self.tree.levels[l][c].parent;
        let (Some(fine), Some(coarse)) = (self.up[l][c].take(), self.own[l - 1][p].as_ref()) else { return };
        let fine_ye = self.up_ye[l][c].take();
        let coarse_ye = self.own_ye[l - 1][p].as_ref();
        let mut corrections_ye: Vec<(usize, f64)> = Vec::new();
        let cf = &self.fluids[l][c];
        let (nf, pnc, hp, g) = (cf.nc, self.fluids[l - 1][p].nc, self.fluids[l - 1][p].h, cf.ghost());
        let fidx = |c: [usize; 3]| (c[0] * nf + c[1]) * nf + c[2];
        let pidx = |c: [usize; 3]| (c[0] * pnc + c[1]) * pnc + c[2];
        let mut corrections: Vec<(usize, Cons5)> = Vec::new();
        for a in 0..3 {
            let (b, d) = ((a + 1) % 3, (a + 2) % 3);
            for side in 0..2 {
                // the coarse face: the low face of the cell inside (low side) or of the cell outside (high side)
                let (pa_face, pa_out, fa) = if side == 0 { (off[a] + 1, off[a], g) } else { (off[a] + 1 + m, off[a] + 1 + m, nf - g) };
                for i in 0..m {
                    for j in 0..m {
                        let mut pc = [0usize; 3];
                        pc[a] = pa_face;
                        pc[b] = off[b] + 1 + i;
                        pc[d] = off[d] + 1 + j;
                        let phi_c = coarse[a][pidx(pc)];
                        let mut s = [0.0; 5];
                        for e in 0..4 {
                            let mut fc = [0usize; 3];
                            fc[a] = fa;
                            fc[b] = g + 2 * i + (e >> 1);
                            fc[d] = g + 2 * j + (e & 1);
                            let f = fine[a][fidx(fc)];
                            for v in 0..5 {
                                s[v] += f[v];
                            }
                        }
                        let mut out = pc;
                        out[a] = pa_out;
                        let sign = if side == 0 { 1.0 } else { -1.0 };
                        let delta: Cons5 = std::array::from_fn(|v| sign * (phi_c[v] - 0.25 * s[v]) / hp);
                        corrections.push((pidx(out), delta));
                        if let (Some(fy), Some(cy)) = (&fine_ye, coarse_ye) {
                            let mut sy = 0.0;
                            for e in 0..4 {
                                let mut fc = [0usize; 3];
                                fc[a] = fa;
                                fc[b] = g + 2 * i + (e >> 1);
                                fc[d] = g + 2 * j + (e & 1);
                                sy += fy[a][fidx(fc)];
                            }
                            corrections_ye.push((pidx(out), sign * (cy[a][pidx(pc)] - 0.25 * sy) / hp));
                        }
                    }
                }
            }
        }
        let pf = &mut self.fluids[l - 1][p];
        for (q, d) in corrections {
            for v in 0..5 {
                pf.u[q][v] += d[v];
            }
        }
        for (q, d) in corrections_ye {
            pf.dye[q] += d;
        }
        self.reflux_rad_into_parent(l, c);
    }

    /// The refluxing of the radiation's fluxes (as [`FluidTree::reflux_into_parent`], 15 values per cell).
    fn reflux_rad_into_parent(&mut self, l: usize, c: usize) {
        use crate::hydro::m1::NR;
        let (off, m) = self.covered(l, c);
        let p = self.tree.levels[l][c].parent;
        let (Some(fine), Some(coarse)) = (self.up_rad[l][c].take(), self.own_rad[l - 1][p].as_ref()) else { return };
        let cf = &self.fluids[l][c];
        let (nf, pnc, hp, g) = (cf.nc, self.fluids[l - 1][p].nc, self.fluids[l - 1][p].h, cf.ghost());
        let fidx = |c: [usize; 3]| (c[0] * nf + c[1]) * nf + c[2];
        let pidx = |c: [usize; 3]| (c[0] * pnc + c[1]) * pnc + c[2];
        let mut corrections: Vec<(usize, [f64; NR])> = Vec::new();
        for a in 0..3 {
            let (b, d) = ((a + 1) % 3, (a + 2) % 3);
            for side in 0..2 {
                let (pa_face, pa_out, fa) = if side == 0 { (off[a] + 1, off[a], g) } else { (off[a] + 1 + m, off[a] + 1 + m, nf - g) };
                for i in 0..m {
                    for j in 0..m {
                        let mut pc = [0usize; 3];
                        pc[a] = pa_face;
                        pc[b] = off[b] + 1 + i;
                        pc[d] = off[d] + 1 + j;
                        let phi_c = coarse[a][pidx(pc)];
                        let mut s = [0.0; NR];
                        for e in 0..4 {
                            let mut fc = [0usize; 3];
                            fc[a] = fa;
                            fc[b] = g + 2 * i + (e >> 1);
                            fc[d] = g + 2 * j + (e & 1);
                            let f = fine[a][fidx(fc)];
                            for v in 0..NR {
                                s[v] += f[v];
                            }
                        }
                        let mut out = pc;
                        out[a] = pa_out;
                        let sign = if side == 0 { 1.0 } else { -1.0 };
                        corrections.push((pidx(out), std::array::from_fn(|v| sign * (phi_c[v] - 0.25 * s[v]) / hp)));
                    }
                }
            }
        }
        let pf = &mut self.fluids[l - 1][p];
        for (q, d) in corrections {
            for v in 0..NR {
                pf.rad[q][v] += d[v];
            }
        }
    }

    /// Whether cell `q` of box (l, i) lies under a child's active cells.
    fn is_covered(&self, l: usize, i: usize, q: usize) -> bool {
        let nc = self.fluids[l][i].nc;
        let c = [q / (nc * nc), (q / nc) % nc, q % nc];
        self.children(l, i).into_iter().any(|ch| {
            let (off, m) = self.covered(l + 1, ch);
            (0..3).all(|a| c[a] > off[a] && c[a] <= off[a] + m)
        })
    }

    /// Sum of `f(cell values, cell volume, global centre)` over the composite grid: every cell of level 0 (its ghost
    /// layers included, as the one-level fluid's rest mass includes its outer layers) and the active cells of the
    /// finer boxes, without the cells under a finer box. In a fixed order (levels, boxes, cells).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn composite_sum(&self, f: impl Fn(&CellFluid, usize, f64) -> f64) -> f64 {
        self.composite_sum_at(|l, i, q, vol| f(&self.fluids[l][i], q, vol))
    }

    /// [`FluidTree::composite_sum`] with the box's level and index: `f(l, i, cell, volume)`.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn composite_sum_at(&self, f: impl Fn(usize, usize, usize, f64) -> f64) -> f64 {
        let mut total = 0.0;
        for l in 0..self.fluids.len() {
            for i in 0..self.fluids[l].len() {
                let fl = &self.fluids[l][i];
                let vol = fl.h * fl.h * fl.h;
                let kids = self.children(l, i);
                let cover: Vec<([usize; 3], usize)> = kids.iter().map(|&c| self.covered(l + 1, c)).collect();
                let nc = fl.nc;
                let mut s = 0.0;
                for q in 0..fl.u.len() {
                    let c = [q / (nc * nc), (q / nc) % nc, q % nc];
                    if l > 0 && !(0..3).all(|a| fl.active(c[a])) {
                        continue;
                    }
                    if cover.iter().any(|(off, m)| (0..3).all(|a| c[a] > off[a] && c[a] <= off[a] + m)) {
                        continue;
                    }
                    s += f(l, i, q, vol);
                }
                total += s;
            }
        }
        total
    }

    /// Total rest mass ∫ D d³x over the composite grid.
    pub fn rest_mass(&self) -> f64 {
        self.composite_sum(|f, q, vol| f.u[q][0] * vol)
    }

    /// ∫ D Y_e d³x over the composite grid (0 without a tabulated EOS).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn total_ye(&self) -> f64 {
        if !self.has_ye() {
            return 0.0;
        }
        self.composite_sum(|f, q, vol| f.dye[q] * vol)
    }

    /// Component `v` (0: D, 1–3: S_i, 4: τ) of the conserved variables integrated over the composite grid.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn total(&self, v: usize) -> f64 {
        self.composite_sum(|f, q, vol| f.u[q][v] * vol)
    }

    /// The composite rest mass outside the coordinate sphere of radius `r` about `centre`.
    pub fn rest_mass_outside(&self, centre: [f64; 3], r: f64) -> f64 {
        self.composite_sum(|f, q, vol| {
            let x = f.centre_of(q);
            let d: f64 = (0..3).map(|a| (x[a] - centre[a]).powi(2)).sum();
            if d > r * r { f.u[q][0] * vol } else { 0.0 }
        })
    }

    /// The largest rest-mass density on the composite grid.
    pub fn max_density(&self) -> f64 {
        let mut m = 0.0f64;
        for (l, lv) in self.fluids.iter().enumerate() {
            for (i, f) in lv.iter().enumerate() {
                let nc = f.nc;
                for q in 0..f.q.len() {
                    let c = [q / (nc * nc), (q / nc) % nc, q % nc];
                    if (l == 0 || (0..3).all(|a| f.active(c[a]))) && !self.is_covered(l, i, q) {
                        m = m.max(f.q[q][0]);
                    }
                }
            }
        }
        m
    }

    /// The finest box containing the global point `x`: (level, index).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn finest_at(&self, x: [f64; 3]) -> (usize, usize) {
        self.tree.finest_at(x)
    }

    /// The rest-mass density at the global point `x`: of the cell containing it on the finest box there (at a
    /// point shared by cells, the one above it along every axis).
    pub fn density_at(&self, x: [f64; 3]) -> f64 {
        let (l, i) = self.finest_at(x);
        let f = &self.fluids[l][i];
        f.cell_at(x).map_or(f64::NAN, |q| f.q[q][0])
    }

    /// The lapse at the global point `x` (finest box; the grid point nearest to it).
    pub fn lapse_at(&self, x: [f64; 3]) -> f64 {
        let (l, i) = self.finest_at(x);
        let nd = &self.tree.levels[l][i];
        let (n, h) = (nd.grid.n(), nd.grid.h());
        let ix: Vec<usize> = (0..3).map(|a| (((x[a] - nd.origin[a]) / h + (n - 1) as f64 / 2.0).round().max(0.0) as usize).min(n - 1)).collect();
        nd.grid.get(ix[0], ix[1], ix[2], crate::spacetime::z4c::Z_ALPHA)
    }

    /// The centre of rest mass (∫ D x d³x / ∫ D d³x) of the matter within `radius` of `near` whose density exceeds
    /// `rho_min`, on the composite grid: where a star is (its boxes follow it). None when no such matter is there.
    pub fn centre_of_mass(&self, near: [f64; 3], radius: f64, rho_min: f64) -> Option<[f64; 3]> {
        let sel = |f: &CellFluid, q: usize| {
            let x = f.centre_of(q);
            let d: f64 = (0..3).map(|a| (x[a] - near[a]).powi(2)).sum();
            d < radius * radius && f.q[q][0] > rho_min
        };
        let m = self.composite_sum(|f, q, vol| if sel(f, q) { f.u[q][0] * vol } else { 0.0 });
        (m > 0.0).then(|| std::array::from_fn(|a| self.composite_sum(|f, q, vol| if sel(f, q) { f.u[q][0] * vol * f.centre_of(q)[a] } else { 0.0 }) / m))
    }

    /// Move the boxes of levels `from`.. toward `target` ([`RefinedTree::follow_to`]: whole parent cells, merged
    /// when they meet) and rebuild the fluids of the boxes that changed. Returns whether anything moved.
    pub fn follow_to(&mut self, from: usize, target: FollowTarget) -> crate::Result<bool> {
        self.follow_to_s(from, target).map_err(crate::Error::numerics)
    }

    fn follow_to_s(&mut self, from: usize, target: FollowTarget) -> Result<bool, String> {
        if !self.tree.needs_follow_to(from, target) {
            return Ok(false);
        }
        let old = self.snapshot();
        let m0 = self.rest_mass();
        let changed = self.tree.follow_to(from, target)?;
        self.rebuild(old)?;
        // what the move changed of the rest mass (fluid_budget's regrid term)
        self.budget.regrid += self.rest_mass() - m0;
        Ok(changed)
    }

    /// Switch on neutrino leakage ([`crate::hydro::neutrinos`]; a tabulated EOS): every cell gets optical depths, found by
    /// sweeps over all levels (coarsest first, then the restrictions) until their relative change is below the
    /// settings' `initial_tolerance` or `initial_sweeps` are done. Returns the sweeps done and the last change.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn enable_leakage(&mut self, lk: crate::hydro::neutrinos::Leakage) -> Result<(usize, f64), String> {
        use crate::hydro::neutrinos::{opacities, sweep, NTAU};
        if !self.has_ye() {
            return Err("[neutrinos] leakage needs a tabulated equation of state ([fluid.eos] kind = \"tabulated\")".into());
        }
        let params = lk.params();
        self.leakage = Some((lk, params));
        for f in self.fluids.iter_mut().flatten() {
            f.tau = vec![[0.0; NTAU]; f.u.len()];
        }
        let mut change = 0.0;
        for it in 0..lk.initial_sweeps {
            let old: Vec<Vec<Vec<[f64; NTAU]>>> = self.fluids.iter().map(|lv| lv.iter().map(|f| f.tau.clone()).collect()).collect();
            for l in 0..self.fluids.len() {
                for i in 0..self.fluids[l].len() {
                    if l > 0 {
                        self.fill_tau_ghosts(l, i);
                    }
                    let f = &self.fluids[l][i];
                    let k = opacities(f, &params);
                    let t = sweep(f, &k);
                    self.fluids[l][i].tau = t;
                }
            }
            for l in (1..self.fluids.len()).rev() {
                for c in 0..self.fluids[l].len() {
                    self.restrict_tau(l, c);
                }
            }
            let mut e = 0.0;
            for (l, lv) in self.fluids.iter().enumerate() {
                for (i, f) in lv.iter().enumerate() {
                    for (a, b) in f.tau.iter().zip(&old[l][i]) {
                        for j in 0..NTAU {
                            if a[j] > 0.0 {
                                let r = (a[j] - b[j]) / a[j];
                                e += r * r;
                            }
                        }
                    }
                }
            }
            change = e.sqrt();
            if change < lk.initial_tolerance {
                return Ok((it + 1, change));
            }
        }
        Ok((lk.initial_sweeps, change))
    }

    /// The optical depths of box (l, i)'s ghost cells from its parent's (the limited linear prolongation of the
    /// fluid's ghost cells, per component; `fc_ghosts` with six values per cell on the GPU).
    fn fill_tau_ghosts(&mut self, l: usize, i: usize) {
        let p = self.tree.levels[l][i].parent;
        let (lo, hi) = self.fluids.split_at_mut(l);
        let (pf, f) = (&lo[l - 1][p], &mut hi[0][i]);
        let off = cell_offset(pf, f);
        let nc = f.nc;
        for q in 0..f.u.len() {
            let c = [q / (nc * nc), (q / nc) % nc, q % nc];
            if (0..3).all(|a| f.active(c[a])) {
                continue;
            }
            let pc: [usize; 3] = std::array::from_fn(|a| off[a] + c[a] / 2);
            let side: [usize; 3] = std::array::from_fn(|a| c[a] % 2);
            f.tau[q] = std::array::from_fn(|v| prolong_scalar(&|r: usize| pf.tau[r][v], pf.nc, pc, side, f.prolongation));
        }
    }

    /// The parent cells under box (l, c)'s active cells take the mean optical depths of their eight children.
    fn restrict_tau(&mut self, l: usize, c: usize) {
        let (off, m) = self.covered(l, c);
        let p = self.tree.levels[l][c].parent;
        let (lo, hi) = self.fluids.split_at_mut(l);
        let (pf, cf) = (&mut lo[l - 1][p], &hi[0][c]);
        let g = cf.ghost();
        for i in 0..m {
            for j in 0..m {
                for k in 0..m {
                    let mut st = [0.0; crate::hydro::neutrinos::NTAU];
                    for d in 0..8 {
                        let q = cf.idx(g + 2 * i + (d >> 2), g + 2 * j + ((d >> 1) & 1), g + 2 * k + (d & 1));
                        for v in 0..crate::hydro::neutrinos::NTAU {
                            st[v] += cf.tau[q][v];
                        }
                    }
                    let pi = pf.idx(off[0] + 1 + i, off[1] + 1 + j, off[2] + 1 + k);
                    pf.tau[pi] = std::array::from_fn(|v| 0.125 * st[v]);
                }
            }
        }
    }

    /// The leakage of box (l, i) at the start of its step of `dt`: its ghost cells' optical depths from the parent,
    /// the cells' metric from the spacetime (unless Cowling), the sweeps, then the sources ([`crate::hydro::neutrinos::apply_sources`]).
    fn leak_box(&mut self, l: usize, i: usize, dt: f64) {
        let Some((lk, params)) = self.leakage else { return };
        if l > 0 {
            self.fill_tau_ghosts(l, i);
        }
        // the cells' metric of the current spacetime (the box's own may have been restricted from its children)
        if !self.cowling {
            self.fluids[l][i].refresh_metric(&self.tree.levels[l][i].grid);
        }
        let f = &mut self.fluids[l][i];
        if f.mhd.is_some() {
            // the cells' field on the metric just taken: the field's part of τ stays out of the cooling's limit
            f.refresh_fields();
        }
        for _ in 0..lk.sweeps {
            let k = crate::hydro::neutrinos::opacities(f, &params);
            f.tau = crate::hydro::neutrinos::sweep(f, &k);
        }
        crate::hydro::neutrinos::apply_sources(f, &params, dt);
    }

    /// The neutrino luminosities over the composite grid: [L_νe, L_ν̄e, L_νx, N_νe, N_ν̄e, N_νx], the energy (erg/s)
    /// and the number (1/s) the matter emits per coordinate time, ν_x the four heavy species together
    /// ([`crate::hydro::neutrinos::emission`]); zero without leakage. With `refresh` (a run evolved on the GPU, whose cells'
    /// metric the processor has not kept) the cells' metric is first taken from the spacetime.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn luminosities(&mut self, refresh: bool) -> [f64; 6] {
        if self.leakage.is_none() {
            return [0.0; 6];
        }
        if refresh && !self.cowling {
            for (l, lv) in self.fluids.iter_mut().enumerate() {
                for (i, f) in lv.iter_mut().enumerate() {
                    f.refresh_metric(&self.tree.levels[l][i].grid);
                }
            }
        }
        self.emitted()
    }

    /// [`FluidTree::luminosities`] with the cells' metric as it is (the `neutrinos` observer: a run on the GPU
    /// refreshes it when the state is downloaded).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn emitted(&self) -> [f64; 6] {
        let Some((_, params)) = self.leakage else { return [0.0; 6] };
        let em: Vec<Vec<Vec<[f64; 6]>>> = self.fluids.iter().map(|lv| lv.iter().map(|f| crate::hydro::neutrinos::emission(f, &params)).collect()).collect();
        std::array::from_fn(|k| self.composite_sum_at(|l, i, q, vol| em[l][i][q][k] * vol))
    }

    /// Turn the magnetic field on in every box ([`crate::hydro::mhd`]): the vector potential `pot(x, p)` (x
    /// global, p the pressure at the edge, [`CellFluid::enable_mhd`]) at every box's edges, Φ̃ = 0, the conserved variables recomputed with the field; then, finest
    /// level first, the parents take their children's values where these cover them (as [`FluidTree::new`] does).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn enable_mhd(&mut self, params: crate::hydro::mhd::MhdParams, pot: impl Fn([f64; 3], f64) -> [f64; 3] + Sync) -> Result<(), String> {
        if let Some(what) = self.fluids[0][0].options().processor_only() {
            return Err(format!("{what} is not available with the magnetic field yet: leave it out"));
        }
        for l in 0..self.fluids.len() {
            for i in 0..self.fluids[l].len() {
                let grid = &self.tree.levels[l][i].grid;
                self.fluids[l][i].enable_mhd(params, grid, &pot);
            }
        }
        for l in (1..self.fluids.len()).rev() {
            for c in 0..self.fluids[l].len() {
                self.restrict(l, c)?;
            }
            for i in 0..self.fluids[l - 1].len() {
                self.fluids[l - 1][i].update_primitives()?;
            }
        }
        Ok(())
    }

    /// Whether the fluid carries a magnetic field.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn mhd(&self) -> bool {
        self.fluids[0][0].mhd.is_some()
    }

    /// The magnetic diagnostics over the composite grid: (E_mag = ½ ∫ W b² √γ d³x, max |∇·B̃|, its L2 norm
    /// √(Σ (∇·B̃)² h³), max |B| = √(B_i B^i)) — the active cells of every box not covered by a finer one (level 0
    /// without its ghost layers).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn magnetic_diagnostics(&self) -> (f64, f64, f64, f64) {
        let (mut e, mut dmax, mut d2, mut bmax) = (0.0, 0.0f64, 0.0, 0.0f64);
        for l in 0..self.fluids.len() {
            for i in 0..self.fluids[l].len() {
                let f = &self.fluids[l][i];
                if f.mhd.is_none() {
                    continue;
                }
                let bt = f.face_fields();
                let vol = f.h * f.h * f.h;
                let nc = f.nc;
                let cover: Vec<([usize; 3], usize)> = self.children(l, i).iter().map(|&c| self.covered(l + 1, c)).collect();
                for q in 0..f.u.len() {
                    let c = [q / (nc * nc), (q / nc) % nc, q % nc];
                    if !(0..3).all(|a| f.active(c[a])) || cover.iter().any(|(off, m)| (0..3).all(|a| c[a] > off[a] && c[a] <= off[a] + m)) {
                        continue;
                    }
                    e += f.magnetic_energy_density(q) * vol;
                    let d = f.divergence(&bt, c);
                    dmax = dmax.max(d.abs());
                    d2 += d * d * vol;
                    let b = f.bc[q];
                    let bl = crate::hydro::fluid3d::lower(&f.metric_at(q).g, b);
                    bmax = bmax.max((b[0] * bl[0] + b[1] * bl[1] + b[2] * bl[2]).sqrt());
                }
            }
        }
        (e, dmax, d2.sqrt(), bmax)
    }

    /// The fluids' state with their boxes' positions, before the boxes change.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn snapshot(&self) -> Vec<Vec<CellFluid>> {
        self.fluids.clone()
    }

    /// Rebuild the fluids after the tree's boxes changed (followed, merged or regridded), `old` the fluids before:
    /// coarsest level first, a box unchanged in place keeps its fluid, other cells take the values of a box of the
    /// same level whose active cells held them, else the prolongation of the new parent.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn rebuild(&mut self, old: Vec<Vec<CellFluid>>) -> Result<(), String> {
        let template = &old[0][0];
        let opts = template.options();
        let rho_atm = opts.rho_atm;
        let (ex_l, ex_r, ex_c, strong) = (template.excision_lapse, template.excision_radius, template.excision_centre, template.strong_sqrt_gamma);
        let mut fluids: Vec<Vec<CellFluid>> = vec![old[0].clone()];
        for l in 1..self.tree.levels.len() {
            let mut level = Vec::new();
            for i in 0..self.tree.levels[l].len() {
                let nd = &self.tree.levels[l][i];
                if let Some(f) = old.get(l).and_then(|lv| lv.iter().find(|f| f.origin == nd.origin && f.nc + 1 == nd.grid.n())) {
                    let mut f = f.clone();
                    if self.cowling {
                        f.refresh_metric(&nd.grid);
                    }
                    level.push(f);
                    continue;
                }
                let fill = |_: [f64; 3]| [rho_atm, 0.0, 0.0, 0.0, 0.0];
                let mut f = CellFluid::new(&nd.grid, nd.origin, opts, fill);
                if self.leakage.is_some() {
                    f.tau = vec![[0.0; crate::hydro::neutrinos::NTAU]; f.u.len()];
                }
                if self.m1.is_some() {
                    f.rad = vec![[0.0; crate::hydro::m1::NR]; f.u.len()];
                    f.chi = vec![[1.0 / 3.0; crate::hydro::m1::NS]; f.u.len()];
                }
                f.excision_lapse = ex_l;
                f.excision_radius = ex_r;
                f.excision_centre = ex_c;
                f.strong_sqrt_gamma = strong;
                let pf = &fluids[l - 1][nd.parent];
                let off = cell_offset(pf, &f);
                let pu = |q: usize| pf.u[q];
                let nc = f.nc;
                // the magnetic state first (the recovery of the prolonged cells needs their field): an entry held
                // actively by an old box of this level keeps its value, the others are prolonged from the new parent
                if let Some(params) = template.mhd {
                    f.enable_mhd(params, &nd.grid, |_, _| [0.0; 3]);
                    let (n, pn) = (nc + 1, pf.nc + 1);
                    let (nv, pnv) = (n * n * n, pn * pn * pn);
                    let g = f.ghost();
                    for k in 0..4 {
                        let half: [f64; 3] = std::array::from_fn(|a| if a == k { 1.0 } else { 0.0 });
                        for q in 0..nv {
                            let c = [q / (n * n), (q / n) % n, q % n];
                            if !mag_entry(nc, g, c, k).0 {
                                continue;
                            }
                            let x = f.vertex_at(c, half);
                            let kept = old.get(l).and_then(|lv| {
                                lv.iter().find_map(|o| {
                                    let oc: [f64; 3] = std::array::from_fn(|a| (x[a] - o.origin[a]) / o.h + 0.5 * o.nc as f64 - 0.5 * half[a]);
                                    let oi: [usize; 3] = std::array::from_fn(|a| oc[a].round().max(0.0) as usize);
                                    let on = (0..3).all(|a| (oc[a] - oi[a] as f64).abs() < 1e-6 && oc[a] >= -1e-6);
                                    (on && mag_entry(o.nc, o.ghost(), oi, k).1).then(|| {
                                        let m = o.nc + 1;
                                        o.mag[k * m * m * m + (oi[0] * m + oi[1]) * m + oi[2]]
                                    })
                                })
                            });
                            f.mag[k * nv + q] = kept.unwrap_or_else(|| prolong_mag(&pf.mag[k * pnv..(k + 1) * pnv], pn, off, c, k));
                        }
                    }
                    f.refresh_fields();
                }
                let mut gained = Vec::new();
                for q in 0..f.u.len() {
                    let c = [q / (nc * nc), (q / nc) % nc, q % nc];
                    let x = f.centre_of(q);
                    let kept = old.get(l).and_then(|lv| {
                        lv.iter().find_map(|o| {
                            let oq = o.cell_at(x)?;
                            let oc = [oq / (o.nc * o.nc), (oq / o.nc) % o.nc, oq % o.nc];
                            (0..3).all(|a| o.active(oc[a])).then(|| (o.u[oq], o.q[oq], if o.dye.is_empty() { (0.0, 0.0, 0.0) } else { (o.dye[oq], o.ye[oq], o.temp[oq]) }, o.tau.get(oq).copied(), o.rad.get(oq).copied().zip(o.chi.get(oq).copied())))
                        })
                    });
                    match kept {
                        Some((u, qv, (dy, y, t), tau, rad)) => {
                            if let Some((r, c)) = rad {
                                f.rad[q] = r;
                                f.chi[q] = c;
                            }
                            f.u[q] = u;
                            f.q[q] = qv;
                            if !f.dye.is_empty() {
                                f.dye[q] = dy;
                                f.ye[q] = y;
                                f.temp[q] = t;
                            }
                            if let Some(tau) = tau {
                                f.tau[q] = tau;
                            }
                        }
                        None => {
                            let pc: [usize; 3] = std::array::from_fn(|a| off[a] + c[a] / 2);
                            let side: [usize; 3] = std::array::from_fn(|a| c[a] % 2);
                            let how = f.prolongation;
                            f.u[q] = prolong(&pu, pf.nc, pc, side, how);
                            if !f.dye.is_empty() {
                                let py = |q: usize| pf.dye[q];
                                f.dye[q] = prolong_scalar(&py, pf.nc, pc, side, how);
                            }
                            if !pf.tau.is_empty() {
                                f.tau[q] = std::array::from_fn(|v| prolong_scalar(&|r: usize| pf.tau[r][v], pf.nc, pc, side, how));
                            }
                            if !pf.rad.is_empty() {
                                transport::prolong_radiation(pf, &mut f, q, pc, side);
                            }
                            gained.push(q);
                        }
                    }
                }
                // the cells the box gained: the fall-back where one has no primitives (crate::hydro::prolong_fallback),
                // then their primitives
                let guess = |q: usize| pf.q[pf.idx(off[0] + q / (nc * nc) / 2, off[1] + (q / nc) % nc / 2, off[2] + q % nc / 2)];
                let bc = f.mhd.is_some().then(|| f.bc.clone());
                let py = |q: usize| pf.dye[q];
                let cells = ParentCells { u: &pu, dye: (!f.dye.is_empty()).then_some(&py), nc: pf.nc, off };
                let (fell, parent) = f.fall_back(&gained, &cells, bc.as_deref(), |_, q| guess(q)[4]);
                self.budget.fell_back += fell as u64;
                self.budget.parents_value += parent as u64;
                for q in gained {
                    f.recover_cell(q, guess(q))?;
                }
                level.push(f);
            }
            fluids.push(level);
        }
        self.fluids = fluids;
        self.reset_registers();
        Ok(())
    }
}

mod centres;
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub mod stars;
mod transport;

#[cfg(test)]
mod tests;

#[cfg(test)]
mod mhd_tests;
#[cfg(test)]
mod outer_boundary_tests;
