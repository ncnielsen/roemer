//! Run files, format 3 (api_design §10; format 2 is read through [`upgrade`]): any evolution the library can do,
//! described in TOML.
//!
//! ```toml
//! format = 3
//! [grid]
//! spacing = 0.5            # coarsest spacing
//! points = 49              # per side (n ≡ 1 mod 4 when levels > 1)
//! levels = 3               # nested boxes, spacing halved each, centred on `centre`
//! centre = [0.0, 0.0, 0.0]
//! follow = 1               # optional: levels follow_from.. follow puncture 1 (or "mean": the punctures' mean)
//! follow_from = 1          # the coarsest level that moves
//! boundary = "radiative"   # or "periodic"
//! [grid.chains]            # optional: levels from.. hold one box per puncture, following it (merged when they meet)
//! from = 3
//! points = 33              # points per side of those boxes (default: [grid] points)
//! common_points = 81       # optional, with from ≥ 2: points per side of the last single box (level from), the
//!                          # common region that holds the chains and where they merge (default: [grid] points)
//! [grid.adaptive]          # optional: rebuild the boxes of levels from.. from an error criterion and tags
//! every = 4                # coarse steps between regrids
//! criterion = "chi_gradient"   # "chi_gradient", "lapse_gradient", "chi_second", "lapse_second", "none"
//! threshold = 0.02         # undivided difference above which a point is tagged for the next finer level
//! from = 1                 # the coarsest level rebuilt (default: [grid.chains] from, else 1)
//! buffer = 2               # parent cells added around every cluster of tags
//! min_box = 9              # fewest points per side of a box (≡ 1 mod 4)
//! max_box = 0              # most points per side of a cluster before it is cut (0: no limit)
//! max_boxes = 8            # most boxes per level
//! efficiency = 0.7         # Berger–Rigoutsos: least fraction of tagged cells in a box
//! puncture_points = 17     # each puncture also tags a box of this many points around it (default: the chains' points, else 0)
//! [initial_data]
//! kind = "punctures"       # "flat", "punctures", "tov", "stars", "xcts", "lorene", "boson_star", "proca_star", or a kind an extension provides (its keys kept as a table)
//! # solver = "spectral"    # punctures with momenta/spins: "spectral" (one or two; the default there) or "finite-difference" (any number; the default for three or more)
//! # n_a = 40, n_b = 40, n_phi = 16   # spectral only: collocation points (two_punctures)
//! [[initial_data.puncture]]
//! mass = 1.25             # 10 cells of the finest spacing; a hole needs at least 10 per mass, or it can start to move by itself
//! position = [0.0625, 0.0625, 0.0625]   # the middle of the grid, but not on a grid point of any level
//! momentum = [0.0, 0.0, 0.0]
//! spin = [0.0, 0.0, 0.0]
//! [gauge]
//! lapse = "1+log"          # "1+log", "harmonic", "frozen"
//! shift = "gamma-driver"   # "gamma-driver", "harmonic", "frozen"
//! eta = 2.0
//! initial = "pre-collapsed"   # or "one"; "from-data" (the default of xcts, lorene, fuka, fuka_hole): the data's lapse and shift
//! [evolution]
//! t_end = 40.0
//! courant = 0.25
//! dissipation = 0.1
//! formulation = "z4c"      # "z4c", "ccz4", "z4cc", "bssn"
//! # outer_edge = "sommerfeld"     # open boxes: the Sommerfeld condition alone ("interior-rate" when not given: with the interior's own rate)
//! # join_order = 6                 # without a fluid, two levels or more: 6 points per axis fill a finer box from its parent (4 when not given)
//! # ricci_gamma = "from-metric"  # z4c only: the published form of one term of the Ricci tensor ("evolved" when not given)
//! [evolution.damping]      # the Z4 formulations' constraint damping (not with bssn)
//! kappa1 = 0.02
//! kappa2 = 0.0
//! divide_by_lapse = false    # true: κ₁/α in the place of κ₁
//! [device]                 # where the run is computed: not part of the checkpoint identity
//! kind = "cpu"             # "gpu": evolve on the graphics card (through roemer), computationally equivalent
//! # ram_expansion = "auto"   # RAM expansion (gpu, stars on refinement trees): work arrays pooled, coarse boxes in host memory if needed
//! # memory_budget_gb = 16  # ... planning the tree for this much of the card instead of its free memory less 1 GB
//! # gpus = 2               # black holes, boson and Proca stars, light, universes: the first two cards; "all"; or a list, [0, 1]; default 1
//! # computers = ["192.168.1.2:4040"] # ... and the cards of another computer, where `roemer assist` listens
//! # block_points = 48      # ... in blocks of about this many points per side (default: chosen)
//! # machine = "ours.toml"  # ... numbers of the cards given instead of measured ([`crate::run::machine`])
//! [checkpoint]             # optional; not part of the checkpoint identity
//! keep_last = false        # true: a completed run keeps a checkpoint at t_end, which a run file with a later
//!                          # t_end continues (`roemer run --from`); false (default): the checkpoints are removed
//! [[observe]]
//! kind = "constraints"     # "constraints", "adm", "horizon", "track", "psi4", "waves", "fluid", "fields", "tracers", "magnetic", "noether", "cce_worldtube"
//! every = 1.0
//! [[observe]]
//! kind = "fields"          # 3D output for ParaView/VisIt (XDMF + HDF5), crate::analysis::fields_output
//! every = 5.0
//! fields = ["alpha", "chi", "K", "H"]
//! levels = "all"           # or a list, e.g. [1, 3]
//! stride = 1               # every stride-th point
//! plane = "xy"             # optional: only the plane z = [grid] centre (or plane_at)
//! ```
//!
//! A neutron star (one level, radiative boundary):
//! ```toml
//! [initial_data]
//! kind = "tov"             # a polytropic TOV star p = K ρ^Γ, evolved as a Γ-law perfect fluid
//! k = 100.0
//! gamma = 2.0
//! rho_c = 1.28e-3
//! pressure_factor = 1.0    # the initial pressure times this (e.g. 0.995: a perturbation that starts a collapse)
//! radial_velocity = 0.0    # a radial velocity a·r/R inside the star (R its isotropic radius); a < 0 inward
//! [evolution]
//! cowling = false          # true: the spacetime stays fixed, only the fluid evolves
//! [fluid]                  # optional, for every fluid run (tov, stars, lorene, the XCTS star)
//! eos = "polytrope"        # the default: the polytrope of k and gamma, evolved as a Γ-law gas; or a piecewise
//!                          # polytrope with a thermal part ([`crate::hydro::eos`]): a built-in name ("sly", …, fits of
//!                          # Read et al. 2009), or [fluid.eos] kind = "piecewise", k0, gammas, densities; then
//!                          # leave k and gamma out
//! gamma_th = 1.75          # the thermal index of a piecewise polytrope
//! reconstruction = "mc"    # "mc" (default), "wenoz", "ppm" or "mp5" (crate::hydro::fluid_scheme)
//! riemann = "hlle"         # "hlle" (default) or "hllc"
//! positivity = false       # true: the positivity-preserving flux limiter for the rest-mass density
//! prolongation = "mc"      # refined fluids: "mc" (default) or "minmod", crate::hydro::fluid_cells::Prolongation
//! excision_lapse = 0.2     # inside an apparent horizon, the fluid where α < this is held at the atmosphere
//! [fluid.atmosphere]       # optional ([`crate::hydro::fluid3d::Atmosphere`])
//! rho_atm = 1e-10          # the atmosphere's density, of every star (tov, stars, xcts, lorene, fuka)
//! threshold = 100          # D at or below this × rho_atm(x) is reset to the atmosphere
//! reset_below = 1e-6       # a failed recovery with D below this becomes atmosphere (default 1e4 rho_atm)
//! cold_below = 1e-4        # ... below this takes the cold recovery (default 1e6 rho_atm)
//! pressure_floor = 1e-22   # the recovery's lowest pressure (default 1e-16)
//! failed_recovery = "keep_density" # below reset_below: "keep_density" (D kept; default) or "atmosphere"
//! profile = { r0 = 60.0, power = 3 }   # rho_atm(r) = rho_atm (r0/r)^power beyond r0 (default: none)
//! ```
//! A tabulated nuclear equation of state is one more kind of `[fluid.eos]` (`kind = "tabulated"`, `table`,
//! `cold_temperature`, …), and the magnetic field's keys are in `[fluid]` itself (`mhd = true`, `b_max`, …).
//!
//! Stars on refined levels (a `tov` star with `levels > 1`, or several moving stars; [`crate::hydro::fluid_tree`]):
//! ```toml
//! [grid]
//! levels = 3
//! [grid.chains]
//! from = 1                 # one chain of boxes per star, following its centre of rest mass (or [grid] follow = 1)
//! [initial_data]
//! kind = "stars"
//! gamma = 2.0              # shared by all stars
//! [[initial_data.star]]
//! k = 100.0
//! rho_c = 1.28e-3
//! position = [-10.0, 0.0, 0.0]
//! velocity = [0.0, 0.1, 0.0]   # a Lorentz-boosted star; several are superposed
//! ```
//!
//! Initial data from the extended conformal thin-sandwich equations (black holes as punctures, or a star):
//! ```toml
//! [initial_data]
//! kind = "xcts"
//! omega = [0.0, 0.0, 0.0]  # angular velocity of the frame: the shift → Ω × r far away (corotation)
//! lapse_at_puncture = 0.0  # α at the punctures, 0 to 1
//! tolerance = 1e-10        # Newton: largest update
//! [[initial_data.puncture]]    # the black holes ([gauge] initial = "from-data", the default: α and β from the solve)
//! mass = 0.5               # finest [grid] spacing at most 0.05: 10 cells per mass
//! position = [3.0, 0.03, 0.03]   # not on a grid point of any level
//! momentum = [0.0, 0.1, 0.0]
//! spin = [0.0, 0.0, 0.0]
//! # or, instead of black holes, a TOV star as the matter source (one level):
//! # [initial_data.star]
//! # k = 100.0, gamma = 2.0, rho_c = 1.28e-3   (the atmosphere: [fluid.atmosphere] rho_atm)
//! ```
//!
//! A binary neutron star imported from LORENE (one level, or refined with fixed boxes or boxes that
//! follow the stars; see [`crate::initial_data::lorene`] for the three steps):
//! ```toml
//! [initial_data]
//! kind = "lorene"
//! file = "bns_45km.values"  # written by lorene-export at the points of `roemer lorene-points` (relative to where roemer runs)
//! # the stars' centres, for boxes that follow them ([grid.chains], follow) and the track observer: as
//! # `lorene-export --centres RESU.d` prints them; checked against the data set's when the run starts
//! [[initial_data.star_centre]]
//! position = [-15.23681, 0.0, 0.0]
//! [[initial_data.star_centre]]
//! position = [15.23681, 0.0, 0.0]
//! ```
//! The equation of state is the data set's polytrope (Γ and K from the file), evolved as a Γ-law gas. The lapse and
//! shift are the data set's (`[gauge] initial = "from-data"`, the default; `"one"` or `"pre-collapsed"`: those, with zero
//! shift), the atmosphere's density `[fluid.atmosphere] rho_atm`.
//!
//! A binary neutron star imported from FUKA (see [`crate::initial_data::fuka`]): the same keys with `kind = "fuka"`,
//! the values of `fuka-export` at the points of `roemer fuka-points`, and the evolution's
//! equation of state, which the data must match (`eos_tolerance`, default 0.01, on the pressure). The kind is a
//! registry entry with a build function (kept as [`InitialDataSpec::Other`], read by [`InitialDataSpec::imported`]):
//! ```toml
//! [initial_data]
//! kind = "fuka"
//! file = "bns.values"
//! eos_tolerance = 0.01
//! [fluid]                   # FUKA's Cold_PWPoly; or gamma = 2.0 in [initial_data] (a Γ-law)
//! eos = "sly"
//! gamma_th = 1.8
//! ```
//!
//! Boson stars ([`crate::initial_data::boson_star`], the field [`crate::fields::complex_scalar`]) and Proca stars (
//! [`crate::fields::proca::star`], the field [`crate::fields::proca`]) are entries of the registry with build functions
//! ([`crate::run::registry::builtin`]): their tables are kept as [`InitialDataSpec::Other`] and read by
//! [`crate::initial_data::boson_star::BosonStarSpec::from_table`] and [`crate::fields::proca::star::ProcaStarSpec::from_table`]; every box
//! carries the field. The observer `noether` (t, the Noether charge, the largest amplitude) goes with either.
//! ```toml
//! [initial_data]
//! kind = "boson_star"
//! potential = "solitonic"  # "mini", "self-interacting" (lambda), "solitonic" (sigma0)
//! sigma0 = 0.2
//! superposition = "adjusted"   # two stars: Helfer et al. 2021 eq. 45 (default) or "plain"
//! [[initial_data.star]]
//! central_amplitude = 0.17
//! position = [-16.0, 0.0, 0.0]
//! velocity = [0.1, 0.0, 0.0]
//! phase = 0.0
//! ```
//! ```toml
//! [initial_data]
//! kind = "proca_star"
//! kappa = 1.0              # damping of the Gauss constraint (default 1)
//! [[initial_data.star]]
//! frequency = 0.9          # or central_potential = |Φ_c| (physical units)
//! position = [0.0, 0.0, 0.0]
//! ```
//!
//! Format 2 files are read through their upgrade to format 3 ([`upgrade`]: the same parsed file, the same checkpoint
//! identities); `roemer upgrade` rewrites them. Files of formats 0 and 1 belong to older versions and are
//! not read any more.
//! Refinement boxes are centred on `centre`; with `follow` they move with the punctures (whole cells
//! of their parent at a time).

use crate::error::ResultExt;
use std::collections::BTreeMap;
use std::path::Path;

/// The format this reader writes and reads as it is (format 2 is upgraded to it as it is read: [`upgrade`]).
pub const FORMAT: i64 = 3;

pub(crate) mod checks;
#[cfg(test)]
mod every_key;
mod no_effect;
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub mod upgrade;

/// The `[grid]` section. Its `Debug` form is part of a run's checkpoint identity, so it is written by hand:
/// without `adaptive` it prints as before 3d.
#[derive(Clone, PartialEq)]
#[non_exhaustive]
pub struct GridSpec {
    pub spacing: f64,
    pub points: usize,
    pub levels: usize,
    pub centre: [f64; 3],
    pub periodic: bool,
    /// Refined levels from `follow_from` on move with this target (whole parent cells at a time).
    pub follow: Option<Follow>,
    pub follow_from: usize,
    /// Levels from this one on hold one box per puncture (of `chain_points` per side), each following its
    /// puncture, merged when they meet (`refinement_tree`); the coarser levels are single boxes.
    pub chains_from: Option<usize>,
    pub chain_points: usize,
    /// With `chains_from`: the points per side of the last single box (level `chains_from − 1`, counted from 0),
    /// the common region that holds the chains and in which they merge; the coarser single boxes have `points`.
    pub common_points: usize,
    /// Adaptive refinement (`adaptive = true`): the boxes of the finer levels are rebuilt from an error
    /// criterion and tags ([`crate::mesh::refinement_tree::adaptive`]).
    pub adaptive: Option<AdaptiveSpec>,
}

impl GridSpec {
    /// The points per side of the single box of level `l` (counted from 0; not a level of chains).
    pub fn points_of_level(&self, l: usize) -> usize {
        match self.chains_from {
            Some(c) if l + 1 == c => self.common_points,
            _ => self.points,
        }
    }
}

impl std::fmt::Debug for GridSpec {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let mut d = f.debug_struct("GridSpec");
        d.field("spacing", &self.spacing)
            .field("points", &self.points)
            .field("levels", &self.levels)
            .field("centre", &self.centre)
            .field("periodic", &self.periodic)
            .field("follow", &self.follow)
            .field("follow_from", &self.follow_from)
            .field("chains_from", &self.chains_from)
            .field("chain_points", &self.chain_points);
        // (only when it differs from `points`: the checkpoints of earlier runs stay valid)
        if self.common_points != self.points {
            d.field("common_points", &self.common_points);
        }
        if let Some(a) = &self.adaptive {
            d.field("adaptive", a);
        }
        d.finish()
    }
}

/// `[grid.adaptive]`: every `every` coarse steps the boxes of levels `settings.from`.. are
/// rebuilt ([`crate::mesh::refinement_tree::RefinedTree::regrid`]).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct AdaptiveSpec {
    pub regrid_every: usize,
    pub settings: crate::mesh::refinement_tree::RegridSettings,
    /// Each puncture tags a box of this many points per side around it on every level rebuilt (0: none).
    pub puncture_points: usize,
}

/// What moving refinement boxes follow.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum Follow {
    /// Puncture number k (1-based), as tracked along −β.
    Puncture(usize),
    /// The mean position of the tracked punctures.
    Mean,
}

/// One puncture of `kind = "punctures"`.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct PunctureSpec {
    pub mass: f64,
    pub position: [f64; 3],
    pub momentum: [f64; 3],
    pub spin: [f64; 3],
}

/// How Bowen–York puncture data (any momentum or spin) are solved; Brill–Lindquist data need no solve. A run file that does not say takes
/// [`Self::Spectral`] for one or two punctures and [`Self::FiniteDifference`] for more. This type's own default is the latter.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
#[non_exhaustive]
pub enum PunctureSolver {
    /// 4th-order finite differences on every box of every level ([`crate::initial_data::punctures::BowenYorkData`]).
    #[default]
    FiniteDifference,
    /// Once, spectrally, on all of space, to round-off ([`crate::initial_data::two_punctures::TwoPunctures`]), then
    /// evaluated on every box.
    Spectral(crate::initial_data::two_punctures::SpectralResolution),
}

/// A TOV star as the matter of `kind = "xcts"` (polytrope p = K ρ^Γ, or the equation of state `eos`, at the centre).
/// Its `Debug` form is part of a run's checkpoint identity, so it is written by hand: without `eos` it prints
/// as the polytrope alone.
#[derive(Clone, PartialEq)]
#[non_exhaustive]
pub struct XctsStarSpec {
    pub k: f64,
    pub gamma: f64,
    pub rho_c: f64,
    pub rho_atm: f64,
    pub eos: Option<EosSpec>,
}

impl std::fmt::Debug for XctsStarSpec {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let mut d = f.debug_struct("XctsStarSpec");
        d.field("k", &self.k).field("gamma", &self.gamma).field("rho_c", &self.rho_c).field("rho_atm", &self.rho_atm);
        if let Some(e) = &self.eos {
            d.field("eos", e);
        }
        d.finish()
    }
}

/// A star's equation of state other than the single polytrope: `[fluid] eos = "sly"` (a built-in table,
/// [`crate::hydro::eos::builtin_names`]) or `[fluid.eos] kind = "piecewise", k0 = …, gammas = […], densities = […]` (explicit
/// pieces, G = c = M_sun = 1), with the thermal index `[fluid] gamma_th` (default 1.75). Left out (or
/// `eos = "polytrope"`): the polytrope
/// p = K ρ^Γ evolved as a Γ-law ideal gas.
///
/// A tabulated nuclear EOS is given in its own section, `[fluid.eos]` with `kind = "tabulated"`
/// ([`TableSpec`]); it is then this spec with the name "tabulated".
#[derive(Clone, PartialEq)]
#[non_exhaustive]
pub struct EosSpec {
    /// A built-in name, or empty for explicit pieces, or "tabulated" (then `table` is set).
    pub name: String,
    pub k0: f64,
    pub gammas: Vec<f64>,
    pub densities: Vec<f64>,
    pub gamma_th: f64,
    pub table: Option<TableSpec>,
}

/// `[fluid.eos]` with `kind = "tabulated"`: a stellarcollapse.org table ([`crate::hydro::eos::tabulated`]).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct TableSpec {
    /// The HDF5 file (relative to where nr-run runs).
    pub path: String,
    /// The temperature of the cold, β-equilibrated slice of the initial data, MeV (default 0.01, as Wen et al. 2026).
    pub cold_temperature: f64,
    /// The atmosphere's temperature, MeV (default 0.01).
    pub atm_temperature: f64,
    /// The atmosphere's Y_e; None: β-equilibrium of the cold slice at the floor density.
    pub atm_ye: Option<f64>,
}

/// The `Debug` form is part of a run's checkpoint identity: without a table it prints as the derived form before
/// 0.10 did.
impl std::fmt::Debug for EosSpec {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let mut d = f.debug_struct("EosSpec");
        d.field("name", &self.name).field("k0", &self.k0).field("gammas", &self.gammas).field("densities", &self.densities).field("gamma_th", &self.gamma_th);
        if let Some(t) = &self.table {
            d.field("table", t);
        }
        d.finish()
    }
}

impl EosSpec {
    /// The fluid's equation of state (a table is read once per program run and kept). An error is a
    /// [`crate::Error::Eos`].
    pub fn build(&self) -> crate::Result<crate::hydro::eos::Eos> {
        self.build_s().map_err(crate::Error::eos)
    }

    fn build_s(&self) -> Result<crate::hydro::eos::Eos, String> {
        if let Some(t) = &self.table {
            let table = crate::hydro::eos::tabulated::load(Path::new(&t.path), t.cold_temperature)?;
            return Ok(crate::hydro::eos::Eos::Tabulated(crate::hydro::eos::Tabulated::new(table, t.atm_temperature, t.atm_ye.unwrap_or(-1.0))));
        }
        let cold = if self.name.is_empty() { crate::hydro::eos::PiecewisePolytrope::new(self.k0, &self.gammas, &self.densities)? } else { crate::hydro::eos::PiecewisePolytrope::builtin(&self.name)? };
        Ok(crate::hydro::eos::Eos::Hybrid(crate::hydro::eos::Hybrid { cold, gamma_th: self.gamma_th }))
    }
}

/// The fluid's equation of state: the Γ-law of `gamma` without `eos`, else the piecewise polytrope with its thermal
/// part (validated when the run file was read).
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn star_eos(gamma: f64, eos: &Option<EosSpec>) -> crate::hydro::eos::Eos {
    match eos {
        None => crate::hydro::eos::Eos::GammaLaw(crate::hydro::eos::GammaLaw { gamma }),
        Some(e) => e.build().expect("an equation of state checked when the run file was read"),
    }
}

impl InitialDataSpec {
    /// The fluid's equation of state of a star (`tov`, `stars`, `xcts` with a star); None for other kinds.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn fluid_eos(&self) -> Option<crate::hydro::eos::Eos> {
        match self {
            Self::Tov { gamma, eos, .. } | Self::Stars { gamma, eos, .. } => Some(star_eos(*gamma, eos)),
            Self::Xcts(x) => x.star.as_ref().map(|s| star_eos(s.gamma, &s.eos)),
            _ => None,
        }
    }
}

/// `[device] ram_expansion` and `memory_budget_gb` ([`crate::run::residency::GpuMemory`]): `"auto"` (or false, the default)
/// and a positive number of GB, only with `kind = "gpu"`.
fn gpu_memory(d: Option<&toml::Table>, device: &str) -> Result<crate::run::residency::GpuMemory, String> {
    let Some(d) = d else { return Ok(Default::default()) };
    let ram_expansion = match d.get("ram_expansion") {
        None | Some(toml::Value::Boolean(false)) => false,
        Some(toml::Value::String(v)) if v == "auto" => true,
        Some(_) => return Err("[device] ram_expansion: \"auto\" (the work arrays pooled, and the coarse boxes of a refinement tree in host memory when the tree does not fit the card) or false".into()),
    };
    let budget = match d.get("memory_budget_gb") {
        None => None,
        Some(_) => {
            let gb = num(d, "device", "memory_budget_gb", None)?;
            if gb.is_nan() || gb <= 0.0 {
                return Err(format!("[device] memory_budget_gb = {gb}: use a positive number of GB"));
            }
            if !ram_expansion {
                return Err("[device] memory_budget_gb needs ram_expansion = \"auto\"".into());
            }
            Some((gb * 1e9) as u64)
        }
    };
    if ram_expansion && device != "gpu" {
        return Err("[device] ram_expansion needs kind = \"gpu\"".into());
    }
    Ok(crate::run::residency::GpuMemory { ram_expansion, budget })
}

/// `[fluid] eos` and `gamma_th`: the stars' equation of state (None: the polytrope of `k`, `gamma` in
/// `[initial_data]`). `eos` is a name (a built-in table, or "polytrope") or a table `[fluid.eos]` with a `kind`:
/// "piecewise" (`k0`, `gammas`, `densities`). Each further kind is one more arm here (0.10: "tabulated").
fn fluid_eos(fl: &toml::Table) -> Result<Option<EosSpec>, String> {
    let mut spec = match fl.get("eos") {
        None => None,
        Some(toml::Value::String(s)) if s == "polytrope" => None,
        Some(toml::Value::String(s)) => Some(EosSpec { name: s.clone(), k0: 0.0, gammas: Vec::new(), densities: Vec::new(), gamma_th: 0.0, table: None }),
        Some(toml::Value::Table(p)) => match text(p, "fluid.eos", "kind", "")? {
            "piecewise" => {
                check_keys(p, "fluid.eos", &["kind", "k0", "gammas", "densities"])?;
                let list = |key: &str| -> Result<Vec<f64>, String> {
                    match p.get(key) {
                        None if key == "densities" => Ok(Vec::new()),
                        Some(toml::Value::Array(a)) => a.iter().map(|v| v.as_float().or(v.as_integer().map(|i| i as f64)).ok_or(format!("[fluid.eos] {key} must be numbers"))).collect(),
                        _ => Err(format!("[fluid.eos] {key} must be a list of numbers")),
                    }
                };
                Some(EosSpec { name: String::new(), k0: num(p, "fluid.eos", "k0", None)?, gammas: list("gammas")?, densities: list("densities")?, gamma_th: 0.0, table: None })
            }
            "tabulated" => return table_eos(fl, p).map(Some),
            "" => return Err("[fluid.eos] kind is required: \"piecewise\" (with k0, gammas, densities) or \"tabulated\" (with table); a built-in table is named directly, [fluid] eos = \"sly\"".into()),
            k => return Err(format!("[fluid.eos] kind = \"{k}\": use \"piecewise\" (with k0, gammas, densities) or \"tabulated\" (with table); a built-in table is named directly, [fluid] eos = \"sly\"")),
        },
        Some(_) => return Err("[fluid] eos must be a name (\"sly\", …, \"polytrope\") or a table [fluid.eos] with kind = \"piecewise\" or \"tabulated\"".into()),
    };
    match &mut spec {
        None => {
            if fl.contains_key("gamma_th") {
                return Err("[fluid] gamma_th applies to a piecewise-polytropic eos only (the polytrope is evolved as an ideal gas with its own gamma)".into());
            }
        }
        Some(e) => {
            e.gamma_th = num(fl, "fluid", "gamma_th", Some(1.75))?;
            if !(e.gamma_th > 1.0 && e.gamma_th < 3.0) {
                return Err(format!("[fluid] gamma_th = {}: use 1 < gamma_th < 3", e.gamma_th));
            }
            e.build().map_err(|m| format!("[fluid] eos: {m}"))?;
        }
    }
    Ok(spec)
}

/// `kind = "lorene"` or `"fuka"` (`kind`): the keys of imported binary-neutron-star data (LORENE's; FUKA's add the
/// evolution's equation of state: `[fluid] eos` and `gamma_th`, which the parser copies into the kept `[initial_data]`
/// table, or `gamma`; and `eos_tolerance`).
pub(crate) fn imported_spec(id: &toml::Table, kind: &str) -> Result<LoreneSpec, String> {
    let fuka = kind == crate::initial_data::fuka::KIND;
    if fuka {
        check_keys(id, "initial_data", &["kind", "file", "rho_atm", "initial_gauge", "star_centre", "eos", "gamma", "gamma_th", "eos_tolerance"])?;
    } else {
        check_keys(id, "initial_data", &["kind", "file", "rho_atm", "initial_gauge", "star_centre"])?;
    }
    let file = text(id, "initial_data", "file", "")?;
    if file.is_empty() {
        return Err(format!("[initial_data] kind = \"{kind}\" needs file = \"…\" (the values of {kind}-export)"));
    }
    let rho_atm = num(id, "initial_data", "rho_atm", Some(1e-10))?;
    if rho_atm <= 0.0 {
        return Err(format!("[fluid.atmosphere] rho_atm = {rho_atm}: use a positive density"));
    }
    let gauge_from_data = match text(id, "initial_data", "initial_gauge", kind)? {
        g if g == kind => true,
        "standard" => false,
        g => return Err(format!("initial_gauge = \"{g}\": use \"{kind}\" (lapse and shift from the data set) or \"standard\" ([gauge] initial = \"one\" or \"pre-collapsed\", zero shift)")),
    };
    let mut star_centres = Vec::new();
    match id.get("star_centre") {
        None => {}
        Some(toml::Value::Array(a)) => {
            for (i, v) in a.iter().enumerate() {
                let sec = format!("initial_data.star_centre {}", i + 1);
                let t = v.as_table().ok_or(format!("[[{sec}]] must be a table"))?;
                check_keys(t, &sec, &["position"])?;
                star_centres.push(vec3(t, &sec, "position")?);
            }
        }
        Some(_) => return Err("[initial_data] star_centre must be [[initial_data.star_centre]] tables".into()),
    }
    if !(star_centres.is_empty() || star_centres.len() == 2) {
        return Err(format!("[[initial_data.star_centre]]: {} given; a {} binary has two stars", star_centres.len(), if fuka { "FUKA" } else { "LORENE" }));
    }
    let fuka = if fuka {
        // the evolution's equation of state: a piecewise polytrope ([fluid] eos, gamma_th, copied here by the
        // parser), or the Γ-law of `gamma`
        let eos = fluid_eos(id)?;
        if eos.is_some() && id.contains_key("gamma") {
            return Err("[initial_data] gamma describes the single polytrope: leave gamma out with [fluid] eos".into());
        }
        let gamma = num(id, "initial_data", "gamma", Some(0.0))?;
        if eos.is_none() && gamma == 0.0 {
            return Err("[initial_data] kind = \"fuka\" needs the evolution's equation of state, which FUKA's must match: [fluid] eos = \"…\" or [fluid.eos] kind = \"piecewise\" (a piecewise polytrope, as FUKA's Cold_PWPoly), or gamma in [initial_data] (a single polytrope as a Γ-law gas)".into());
        }
        if eos.is_none() && !(gamma > 1.0 && gamma < 3.0) {
            return Err(format!("[initial_data] gamma = {gamma}: use 1 < gamma < 3"));
        }
        let eos_tolerance = num(id, "initial_data", "eos_tolerance", Some(0.01))?;
        if !(eos_tolerance > 0.0 && eos_tolerance < 1.0) {
            return Err(format!("[initial_data] eos_tolerance = {eos_tolerance}: use 0 < eos_tolerance < 1 (a relative difference of the pressures)"));
        }
        Some(FukaSpec { eos, gamma, eos_tolerance })
    } else {
        None
    };
    Ok(LoreneSpec { file: file.to_string(), rho_atm, gauge_from_data, star_centres, fuka })
}

/// With `[fluid] eos`, the single polytrope's `keys` of the star section `t` are refused.
fn no_polytrope_keys(t: &toml::Table, sec: &str, keys: &[&str], eos: &Option<EosSpec>) -> Result<(), String> {
    if let (Some(e), Some(k)) = (eos, keys.iter().find(|k| t.contains_key(**k))) {
        let given = if e.name.is_empty() || e.table.is_some() { "[fluid.eos]".to_string() } else { format!("[fluid] eos = \"{}\"", e.name) };
        return Err(format!("[{sec}] {k} describes the single polytrope: leave it out with {given}"));
    }
    Ok(())
}

/// `kind = "xcts"`: initial data from the extended conformal thin-sandwich equations ([`crate::initial_data::xcts`]) with
/// a flat conformal metric, K = 0, ∂_tK = 0, ∂_tγ̄_ij = 0, for black holes (punctures with Bowen–York momenta
/// and spins) or a star.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct XctsSpec {
    pub black_holes: Vec<PunctureSpec>,
    pub star: Option<XctsStarSpec>,
    /// Angular velocity of the frame: β → Ω × r far away.
    pub omega: [f64; 3],
    /// α at the punctures (0 to 1).
    pub lapse_at_puncture: f64,
    /// Newton tolerance (largest update).
    pub tolerance: f64,
    /// The initial lapse and shift: from the solve (true, `[gauge] initial = "from-data"`), or `[gauge] initial` one or
    /// pre-collapsed and zero shift (false).
    pub solved_gauge: bool,
}

/// One star of `kind = "stars"`: a polytrope p = K ρ^Γ (Γ shared by all stars) with central density `rho_c`, at
/// `position`, moving with `velocity` (a Lorentz-boosted TOV star, [`crate::hydro::fluid_tree::stars`]).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct StarSpec {
    pub k: f64,
    pub rho_c: f64,
    pub position: [f64; 3],
    pub velocity: [f64; 3],
}

/// `kind = "lorene"`: a binary neutron star imported from LORENE ([`crate::initial_data::lorene`]); also the parsed form of
/// `kind = "fuka"` ([`crate::initial_data::fuka`]: the same three steps with FUKA's exporter, `fuka` set), which the run file keeps
/// as the registry's [`InitialDataSpec::Other`] and [`InitialDataSpec::imported`] reads.
#[derive(Clone, PartialEq)]
#[non_exhaustive]
pub struct LoreneSpec {
    /// The values file of `lorene-export` (or `fuka-export`).
    pub file: String,
    pub rho_atm: f64,
    /// The initial lapse and shift: from the data set (true, `[gauge] initial = "from-data"`), or `[gauge] initial` one
    /// or pre-collapsed and zero shift (false).
    pub gauge_from_data: bool,
    /// The stars' centres (`[[initial_data.star_centre]] position`), needed before the values are evaluated by
    /// boxes that follow the stars and by the `track` observer; empty when not given.
    pub star_centres: Vec<[f64; 3]>,
    /// `kind = "fuka"`: the evolution's equation of state and how closely the data must agree with it; None for
    /// LORENE (whose polytrope comes from the data set).
    pub fuka: Option<FukaSpec>,
}

impl LoreneSpec {
    /// The run file's kind: "lorene" or "fuka".
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn kind(&self) -> &'static str {
        if self.fuka.is_some() { crate::initial_data::fuka::KIND } else { "lorene" }
    }

    /// The command that prints the stars' centres, for messages.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn centres_command(&self) -> &'static str {
        if self.fuka.is_some() { "fuka-export --centres ID.info" } else { "lorene-export --centres RESU.d" }
    }
}

/// A LORENE spec prints its `fuka` field only when it has one (the form is part of the checkpoint identity).
impl std::fmt::Debug for LoreneSpec {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let mut d = f.debug_struct("LoreneSpec");
        d.field("file", &self.file).field("rho_atm", &self.rho_atm).field("gauge_from_data", &self.gauge_from_data).field("star_centres", &self.star_centres);
        if let Some(x) = &self.fuka {
            d.field("fuka", x);
        }
        d.finish()
    }
}

/// `kind = "fuka"`: the fluid's equation of state, which FUKA's data must agree with. FUKA states
/// its own (a polytrope, a cold 1D table, or a stellarcollapse table through GRHayL) only by name; the run file
/// gives the evolution's: a piecewise polytrope (`[fluid] eos`, `gamma_th`), or a single polytrope evolved as the
/// Γ-law gas of `[initial_data] gamma` (with the tabulated EOS, ported separately: `[fluid.eos] kind = "tabulated"`).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct FukaSpec {
    /// The evolution's EOS from `[fluid]`; None: the Γ-law of `gamma`.
    pub eos: Option<EosSpec>,
    pub gamma: f64,
    /// The largest relative difference between the data's pressure and the evolution EOS's (cold, β-equilibrated)
    /// pressure at the data's density allowed (over the points above 10⁻³ of the largest density).
    pub eos_tolerance: f64,
}

/// The `[initial_data]` section. Its `Debug` form is part of a run's checkpoint identity
/// (`format!("{rf:?}")` in [`crate::run::runner`]), so it is written by hand: the default solver prints
/// as before 2l (`Punctures([..])`) and checkpoints of existing runs stay valid.
#[derive(Clone, PartialEq)]
#[non_exhaustive]
pub enum InitialDataSpec {
    Flat,
    /// The punctures and, for Bowen–York data, how the puncture equation is solved.
    Punctures(Vec<PunctureSpec>, PunctureSolver),
    /// A polytropic TOV star (p = K ρ^Γ) at the centre, evolved as a Γ-law perfect fluid.
    Tov { k: f64, gamma: f64, rho_c: f64, rho_atm: f64, pressure_factor: f64, velocity: f64, eos: Option<EosSpec> },
    /// Extended conformal thin-sandwich data for black holes or a star.
    Xcts(XctsSpec),
    /// One or more TOV stars, each at a position and moving (boosted), superposed; evolved as a Γ-law fluid on
    /// every level ([`crate::hydro::fluid_tree`]).
    Stars { gamma: f64, rho_atm: f64, stars: Vec<StarSpec>, eos: Option<EosSpec> },
    /// A binary neutron star imported from LORENE.
    Lorene(LoreneSpec),
    /// A kind with a registry build function: an extension's, or the built-in `boson_star` and `proca_star`
    /// ([`crate::run::registry::builtin`]); its name and the section's other keys, unparsed (checked when read).
    Other { kind: String, table: toml::Table },
}

impl InitialDataSpec {
    /// The positions of the punctures (black holes of `punctures` or `xcts`), in order; none for other kinds.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn puncture_positions(&self) -> Vec<[f64; 3]> {
        match self {
            Self::Punctures(ps, _) => ps.iter().map(|p| p.position).collect(),
            Self::Xcts(x) => x.black_holes.iter().map(|p| p.position).collect(),
            _ => Vec::new(),
        }
    }

    /// The sum of the punctures' (bare) masses; zero for other kinds.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn puncture_mass(&self) -> f64 {
        match self {
            Self::Punctures(ps, _) => ps.iter().map(|p| p.mass).sum(),
            Self::Xcts(x) => x.black_holes.iter().map(|p| p.mass).sum(),
            _ => 0.0,
        }
    }

    /// A star whose fluid is evolved (`tov`, `stars`, `lorene`, `fuka`, or `xcts` with a star).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn is_star(&self) -> bool {
        matches!(self, Self::Tov { .. } | Self::Stars { .. } | Self::Lorene(_)) || matches!(self, Self::Xcts(x) if x.star.is_some()) || self.is_fuka()
    }

    /// `kind = "fuka"` (kept as the registry's [`Self::Other`]).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn is_fuka(&self) -> bool {
        matches!(self, Self::Other { kind, .. } if kind == crate::initial_data::fuka::KIND)
    }

    /// Imported binary-neutron-star data: `kind = "lorene"`, or `kind = "fuka"` read from its table (checked when
    /// the run file was read) with the `fuka` part set; None for other kinds.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn imported(&self) -> Option<LoreneSpec> {
        match self {
            Self::Lorene(l) => Some(l.clone()),
            Self::Other { kind, table } if kind == crate::initial_data::fuka::KIND => imported_spec(table, crate::initial_data::fuka::KIND).ok(),
            _ => None,
        }
    }

    /// The stars' initial positions (`tov`: the origin; `stars`: each star's; `lorene`: the centres given in the
    /// run file), none for other kinds.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn star_positions(&self) -> Vec<[f64; 3]> {
        match self {
            Self::Tov { .. } => vec![[0.0; 3]],
            Self::Stars { stars, .. } => stars.iter().map(|s| s.position).collect(),
            Self::Lorene(x) => x.star_centres.clone(),
            Self::Other { .. } => self.imported().map_or_else(Vec::new, |x| x.star_centres),
            _ => Vec::new(),
        }
    }

    /// What refinement boxes follow (`[grid] follow`, `chains_from`): the punctures, else the stars.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn follow_positions(&self) -> Vec<[f64; 3]> {
        let p = self.puncture_positions();
        if p.is_empty() { self.star_positions() } else { p }
    }
}

impl std::fmt::Debug for InitialDataSpec {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Flat => write!(f, "Flat"),
            Self::Punctures(ps, PunctureSolver::FiniteDifference) => f.debug_tuple("Punctures").field(ps).finish(),
            Self::Punctures(ps, s) => f.debug_tuple("Punctures").field(ps).field(s).finish(),
            Self::Tov { k, gamma, rho_c, rho_atm, pressure_factor, velocity, eos } => {
                let mut d = f.debug_struct("Tov");
                d.field("k", k).field("gamma", gamma).field("rho_c", rho_c).field("rho_atm", rho_atm).field("pressure_factor", pressure_factor).field("velocity", velocity);
                if let Some(e) = eos {
                    d.field("eos", e);
                }
                d.finish()
            }
            Self::Xcts(x) => f.debug_tuple("Xcts").field(x).finish(),
            Self::Stars { gamma, rho_atm, stars, eos } => {
                let mut d = f.debug_struct("Stars");
                d.field("gamma", gamma).field("rho_atm", rho_atm).field("stars", stars);
                if let Some(e) = eos {
                    d.field("eos", e);
                }
                d.finish()
            }
            Self::Lorene(x) => f.debug_tuple("Lorene").field(x).finish(),
            Self::Other { kind, table } => f.debug_struct("Other").field("kind", kind).field("table", table).finish(),
        }
    }
}

/// The `[gauge]` section.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct GaugeSpec {
    /// Formulation, damping, gauge (and the shift weight of `[evolution] dissipation_shift_weight`).
    pub params: crate::spacetime::z4c::Z4cParams,
    pub pre_collapsed_lapse: bool,
    /// `eta` given with a shift that has none (harmonic, frozen): not used by the evolution, kept only because the
    /// checkpoint identities (v1 and v2) print η for every shift, so that those of such runs stay as they were.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub unused_eta: Option<f64>,
}

impl RunFile {
    /// What a user should know before running the file: a constraint damping too strong for the time step, with the largest
    /// lapse the run is expected to reach (1 around isolated bodies, the homogeneous universe's in a cosmological run).
    /// The run itself compares again with the lapse it finds. And a universe whose time step does not follow its expansion, or that grows until the floor of χ acts,
    /// and a black hole that may start to move by itself (the run says it too), a `horizon` observer whose `level` is too coarse or whose box is too small, and
    /// `waves` and `psi4` observers given fewer rings than they need.
    pub fn warnings(&self) -> Vec<String> {
        use crate::spacetime::damping::{DampingLimit, DampingLoad};
        let e = &self.evolution;
        if e.cowling {
            return Vec::new();
        }
        let load = if crate::spacetime::cosmology::run::is_cosmological(self) {
            crate::spacetime::cosmology::run::expected_damping_load(self)
        } else {
            let limit = if self.initial_data.is_star() { DampingLimit::Rk3 } else { DampingLimit::Rk4 };
            DampingLoad::of(self.gauge.params.damping, e.courant * self.grid.spacing, limit, || 1.0)
        };
        load.and_then(|l| l.warning()).into_iter().chain(crate::spacetime::cosmology::run::expected_background_error(self).map(|(w, _)| w)).chain(crate::run::coarse_holes::warnings(self)).chain(crate::run::horizon_marks::expected(self)).chain(crate::run::horizon_marks::small_boxes(self)).chain(crate::run::wave_marks::expected(self)).collect()
    }
}

impl GaugeSpec {
    /// The η the checkpoint identities print: the Gamma driver's, else the `eta` given, else the default.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn identity_eta(&self) -> f64 {
        self.params.gauge.shift.eta().or(self.unused_eta).unwrap_or(crate::spacetime::z4c::DEFAULT_ETA)
    }
}

/// Where a run is computed.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum DeviceKind {
    /// The processor.
    #[default]
    Cpu,
    /// Graphics cards, through a program that supplies the GPU steppers (`roemer`; see [`crate::run::runner::RunOptions`]).
    Gpu,
}

impl DeviceKind {
    /// The name in run files: "cpu" or "gpu".
    pub fn name(self) -> &'static str {
        match self {
            DeviceKind::Cpu => "cpu",
            DeviceKind::Gpu => "gpu",
        }
    }
}

impl std::fmt::Display for DeviceKind {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}

/// The `[device]` section: where the run is computed, not what it computes. No part of the checkpoint identity: the results are
/// computationally equivalent (identical to the last bit) on every device, so a run may resume on another one.
#[derive(Clone, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct DeviceSpec {
    pub kind: DeviceKind,
    /// The graphics cards of the run (`gpus`, `block_points`, `computers`, `machine`; [`crate::run::cards`]).
    pub cards: crate::run::cards::Cards,
    /// GPU runs of stars on refinement trees (`ram_expansion = "auto"`, `memory_budget_gb`): the work arrays pooled and the coarse
    /// boxes in host memory when the tree does not fit the card ([`crate::run::residency`]).
    pub memory: crate::run::residency::GpuMemory,
}

impl DeviceSpec {
    /// Whether the run is computed on graphics cards.
    pub fn is_gpu(&self) -> bool {
        self.kind == DeviceKind::Gpu
    }
}

/// The `[evolution]` section. Its `Debug` form is part of a run's checkpoint identity, so it is written by
/// hand: `fluid_excision_lapse` prints only when given, and checkpoints of earlier runs stay valid.
#[derive(Clone, PartialEq)]
#[non_exhaustive]
pub struct EvolutionSpec {
    pub t_end: f64,
    pub courant: f64,
    pub dissipation: f64,
    /// Fluids only: keep the spacetime fixed (Cowling approximation).
    pub cowling: bool,
    /// The condition at the outer edge of an open box (`outer_edge`; [`crate::spacetime::z4c_grid::OuterEdge`]): the Sommerfeld condition with
    /// the interior's own rate of change (the default) or alone. It is given to the coarsest grid, from which every stepper takes it.
    pub outer_edge: crate::spacetime::z4c_grid::OuterEdge,
    /// Points per axis of the interpolation in space that fills a finer box from its parent (`join_order`; [`crate::mesh::join::JoinOrder`]), in
    /// runs without a fluid.
    pub join_order: crate::mesh::join::JoinOrder,
    /// Fluids only (`[fluid] excision_lapse`, or its older name `[evolution] fluid_excision_lapse`): where the lapse
    /// is below this, the fluid is held at the atmosphere (inside a black hole formed by collapse;
    /// [`crate::hydro::fluid3d::Fluid3d::excision_lapse`]). `None`: not given, i.e.
    /// [`crate::hydro::fluid3d::DEFAULT_EXCISION_LAPSE`]; 0 turns it off.
    pub fluid_excision_lapse: Option<f64>,
    /// Fluids only: the reconstruction, Riemann solver and positivity limiter (`[fluid] reconstruction`,
    /// `riemann`, `positivity`; [`crate::hydro::fluid_scheme`]). The default: MC–HLLE, no positivity limiter.
    pub fluid_scheme: crate::hydro::fluid_scheme::FluidScheme,
    /// Fluids only: the atmosphere's treatment (`[fluid.atmosphere]`: `threshold`, `reset_below`, `cold_below`,
    /// `profile`, `pressure_floor`; [`crate::hydro::fluid3d::Atmosphere`]). The default: [`crate::hydro::fluid3d::Atmosphere::default`].
    pub atmosphere: crate::hydro::fluid3d::Atmosphere,
    /// Whether the run file gives `[fluid.atmosphere] failed_recovery`: without it a fluid run takes
    /// `"keep_density"` (`"atmosphere"` with the magnetic field), and a resume of a checkpoint started with
    /// `"atmosphere"` (one of roemer 0.9, or one whose identity names `"atmosphere"`) continues with the treatment it
    /// was started with ([`crate::run::resume::as_started`]). The checkpoint identity of version 1 and this type's
    /// `Debug` read the file as roemer 0.9 does ([`EvolutionSpec::atmosphere_0_9`]).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub failed_recovery_given: bool,
    /// Fluids only: the magnetic field (`[fluid] mhd = true` and its keys; [`crate::hydro::mhd`]). None: hydrodynamics.
    pub mhd: Option<crate::hydro::mhd::MhdSpec>,
    /// Refined fluids only: the prolongation into the ghost cells of a refined box and the cells a box gains
    /// (`[fluid] prolongation`: "mc", the default, or "minmod";
    /// [`crate::hydro::fluid_cells::Prolongation`]).
    pub prolongation: crate::hydro::fluid_cells::Prolongation,
    /// Whether the run file gives `[fluid] prolongation`: without it a refined fluid run takes "mc", and a
    /// resume of a checkpoint started with "minmod" (one of roemer 0.9, or one whose identity has no `prolongation`)
    /// continues with "minmod" ([`crate::run::resume::as_started`]). The checkpoint identity of version 1 and this
    /// type's `Debug` read the file as roemer 0.9 does (without the key: minmod).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub prolongation_given: bool,
    /// `[checkpoint] keep_last`: a completed run keeps a checkpoint of its last step (at `t_end`), which a run file
    /// with a later `t_end` continues (`roemer run --from`; [`crate::run::drive::CkSpec::keep_last`]). Default false:
    /// the checkpoints are removed at the end. Not part of the checkpoint identity (nor of this type's `Debug`): the
    /// results are computationally equivalent either way.
    pub keep_last_checkpoint: bool,
}

impl EvolutionSpec {
    /// The fluid's options of this run: the equation of state `eos` and the atmosphere's density `rho_atm` (of
    /// `[initial_data]` and `[fluid]`), the atmosphere's treatment of `[fluid.atmosphere]` and the scheme of `[fluid]`.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn fluid_options(&self, eos: impl Into<crate::hydro::eos::Eos>, rho_atm: f64) -> crate::hydro::fluid_options::FluidOptions {
        crate::hydro::fluid_options::FluidOptions::new(eos, rho_atm).with_atmosphere(self.atmosphere).with_scheme(self.fluid_scheme).with_prolongation(self.prolongation)
    }

    /// The prolongation as roemer 0.9 reads the run file: minmod unless the file names "mc" (what the checkpoint
    /// identity of version 1 and this type's `Debug` print).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn prolongation_0_9(&self) -> crate::hydro::fluid_cells::Prolongation {
        if self.prolongation_given { self.prolongation } else { crate::hydro::fluid_cells::Prolongation::Minmod }
    }

    /// The atmosphere's treatment as roemer 0.9 reads the run file: without `failed_recovery`, `"atmosphere"`. What
    /// the checkpoint identity of version 1 and this type's `Debug` print, so that every run file's identity string
    /// is that of roemer 0.9.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn atmosphere_0_9(&self) -> crate::hydro::fluid3d::Atmosphere {
        if self.failed_recovery_given { self.atmosphere } else { crate::hydro::fluid3d::Atmosphere { failed_recovery: crate::hydro::fluid3d::FailedRecovery::Atmosphere, ..self.atmosphere } }
    }
}

impl std::fmt::Debug for EvolutionSpec {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.debug(None, f)
    }
}

/// `[evolution]` as a run file's `Debug` form prints it: with the device's kind among its fields, as before `[device]` had a type of
/// its own.
struct EvolutionAndDevice<'a>(&'a EvolutionSpec, DeviceKind);

impl std::fmt::Debug for EvolutionAndDevice<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.0.debug(Some(self.1), f)
    }
}

impl EvolutionSpec {
    fn debug(&self, device: Option<DeviceKind>, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let mut d = f.debug_struct("EvolutionSpec");
        d.field("t_end", &self.t_end).field("courant", &self.courant).field("dissipation", &self.dissipation).field("cowling", &self.cowling);
        if let Some(k) = device {
            d.field("device", &k.name());
        }
        if let Some(a) = self.fluid_excision_lapse {
            d.field("fluid_excision_lapse", &a);
        }
        // printed only when not the default, so that checkpoints of earlier runs stay valid
        if !self.fluid_scheme.is_default() {
            d.field("fluid_scheme", &self.fluid_scheme);
        }
        let atmosphere = self.atmosphere_0_9();
        if !atmosphere.is_default() {
            d.field("atmosphere", &atmosphere);
        }
        if let Some(m) = &self.mhd {
            d.field("mhd", m);
        }
        // (0.10; as 0.9 read the file, printed only when "mc" is named)
        if self.prolongation_0_9() != crate::hydro::fluid_cells::Prolongation::Minmod {
            d.field("prolongation", &self.prolongation_0_9());
        }
        if self.outer_edge != Default::default() {
            d.field("outer_edge", &self.outer_edge);
        }
        if self.join_order != Default::default() {
            d.field("join_order", &self.join_order);
        }
        d.finish()
    }
}

/// One `[[observe]]` entry: its kind, output interval and kind-specific keys.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct ObserveSpec {
    pub kind: String,
    pub every: f64,
    pub keys: BTreeMap<String, toml::Value>,
}

/// A parsed run file (format 3, or format 2 read through its upgrade).
#[derive(Clone, PartialEq)]
#[non_exhaustive]
pub struct RunFile {
    pub grid: GridSpec,
    pub initial_data: InitialDataSpec,
    pub gauge: GaugeSpec,
    pub evolution: EvolutionSpec,
    pub device: DeviceSpec,
    pub observe: Vec<ObserveSpec>,
    /// The extensions' top-level tables ([`crate::run::registry::SectionEntry`]), by name, unparsed (checked when the
    /// file was read; built by [`crate::run::registry::Registry::physics_of`]). Empty without extensions.
    pub sections: BTreeMap<String, toml::Table>,
    /// The file gives `[initial_data] solver` (`kind = "punctures"`). Not part of the identity or of the `Debug` form: a run file that leaves
    /// it out goes on with the solver its checkpoint was begun with ([`crate::run::resume::as_started`]).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub puncture_solver_given: bool,
}

/// Written by hand so that `sections` prints only when there are any: the `Debug` form of files without extension
/// tables is that of 0.9.
impl std::fmt::Debug for RunFile {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let mut d = f.debug_struct("RunFile");
        d.field("grid", &self.grid).field("initial_data", &self.initial_data).field("gauge", &self.gauge).field("evolution", &EvolutionAndDevice(&self.evolution, self.device.kind)).field("observe", &self.observe);
        if !self.sections.is_empty() {
            d.field("sections", &self.sections);
        }
        d.finish()
    }
}

#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const OBSERVER_KINDS: [&str; 10] = ["constraints", "adm", "horizon", "track", "psi4", "waves", "fluid", "fields", "tracers", "magnetic"];

/// The type of a run-file key ([`crate::run::registry::KeyType`], re-exported here).
pub use crate::run::registry::KeyType;

/// The keys each observer kind takes besides `kind` and `every`, with their types (the same order as
/// [`OBSERVER_KINDS`]). A key not listed, or of another type, is refused when the run file is read.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const OBSERVER_KEYS: [(&str, &[(&str, KeyType)]); 10] = {
    use KeyType::*;
    [
        ("constraints", &[("level", Integer), ("r_in", Number), ("r_out", Number)]),
        ("adm", &[("radius", Number), ("n_theta", Integer)]),
        ("horizon", &[("level", Integer), ("puncture", Integer), ("r0", Number), ("l_max", Integer), ("max_separation", Number), ("retry_shrink", Number), ("centre", Vec3), ("fast_below_lapse", Number), ("fast_every", Number)]),
        ("track", &[]),
        ("psi4", &[("radius", Number), ("n_theta", Integer)]),
        ("waves", &[("radii", Numbers), ("l_max", Integer), ("n_theta", Integer)]),
        ("fluid", &[]),
        ("fields", &[("fields", Texts), ("levels", AllOrIntegers), ("stride", Integer), ("precision", Text), ("plane", Text), ("plane_at", Number)]),
        (
            "tracers",
            &[
                ("placement", Text),
                ("count", Integer),
                ("rho_min", Number),
                ("box_min", Vec3),
                ("box_max", Vec3),
                ("points", IntegerOrVec3),
                ("positions", Vec3s),
                ("integrate_every", Integer),
                ("unbound", Text),
            ],
        ),
        ("magnetic", &[]),
    ]
};

/// Check an observer's keys against the built-in registry's entries ([`OBSERVER_KEYS`]; see
/// [`crate::run::registry::Registry::check_observer`] for a program's registry): `sec` names it in errors (e.g. "observe 2").
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn check_observer(o: &ObserveSpec, sec: &str) -> crate::Result<()> {
    crate::run::registry::Registry::builtin().check_observer(o, sec)
}

impl ObserveSpec {
    /// A number key (checked when the run file was read: [`check_observer`]); None when not given.
    pub fn number(&self, key: &str) -> Option<f64> {
        self.keys.get(key).map(|v| v.as_float().or(v.as_integer().map(|i| i as f64)).unwrap_or_else(|| panic!("[[observe]] {}: {key} is not a number (unchecked observer)", self.kind)))
    }

    /// A whole-number key (checked when the run file was read: [`check_observer`]); None when not given.
    pub fn integer(&self, key: &str) -> Option<usize> {
        self.keys.get(key).map(|v| v.as_integer().filter(|i| *i >= 0).unwrap_or_else(|| panic!("[[observe]] {}: {key} is not a whole number ≥ 0 (unchecked observer)", self.kind)) as usize)
    }
}

fn table<'a>(root: &'a toml::Table, name: &str) -> Result<&'a toml::Table, String> {
    match root.get(name) {
        Some(toml::Value::Table(t)) => Ok(t),
        Some(_) => Err(format!("[{name}] must be a table")),
        None => Err(format!("[{name}] is missing")),
    }
}

pub(crate) fn check_keys(t: &toml::Table, section: &str, allowed: &[&str]) -> Result<(), String> {
    for k in t.keys() {
        if !allowed.contains(&k.as_str()) {
            return Err(format!("[{section}]: unknown key '{k}' (allowed: {}){}", allowed.join(", "), upgrade::hint(section, k)));
        }
    }
    Ok(())
}

pub(crate) fn num(t: &toml::Table, section: &str, key: &str, default: Option<f64>) -> Result<f64, String> {
    match t.get(key) {
        Some(toml::Value::Float(v)) => Ok(*v),
        Some(toml::Value::Integer(v)) => Ok(*v as f64),
        Some(_) => Err(format!("[{section}] {key} must be a number")),
        None => default.ok_or(format!("[{section}] {key} is required")),
    }
}

/// `[evolution] dissipation_shift_weight`: c_p of σ_a = σ₀ + c_p |β^a| (arXiv:2612.25040, Eq. 45), a number or the
/// text "8/3" (the value matching the sixth-order dissipation of fourth-order operators); 0 when not given (off).
fn dissipation_shift_weight(ev: &toml::Table) -> Result<f64, String> {
    let w = match ev.get("dissipation_shift_weight") {
        Some(toml::Value::String(s)) if s.trim() == "8/3" => 8.0 / 3.0,
        Some(toml::Value::String(s)) => return Err(format!("[evolution] dissipation_shift_weight = \"{s}\": a number, or \"8/3\" (the value for fourth-order operators)")),
        _ => num(ev, "evolution", "dissipation_shift_weight", Some(0.0))?,
    };
    if !(0.0..=10.0).contains(&w) {
        return Err(format!("[evolution] dissipation_shift_weight = {w}: use 0 ≤ dissipation_shift_weight ≤ 10 (8/3 is the value for fourth-order operators; 0 turns it off)"));
    }
    Ok(w)
}

fn int(t: &toml::Table, section: &str, key: &str, default: Option<usize>) -> Result<usize, String> {
    match t.get(key) {
        Some(toml::Value::Integer(v)) if *v >= 0 => Ok(*v as usize),
        Some(_) => Err(format!("[{section}] {key} must be a non-negative integer")),
        None => default.ok_or(format!("[{section}] {key} is required")),
    }
}

pub(crate) fn text<'a>(t: &'a toml::Table, section: &str, key: &str, default: &'a str) -> Result<&'a str, String> {
    match t.get(key) {
        Some(toml::Value::String(s)) => Ok(s),
        Some(_) => Err(format!("[{section}] {key} must be a string")),
        None => Ok(default),
    }
}

pub(crate) fn vec3(t: &toml::Table, section: &str, key: &str) -> Result<[f64; 3], String> {
    match t.get(key) {
        None => Ok([0.0; 3]),
        Some(toml::Value::Array(a)) if a.len() == 3 => {
            let mut v = [0.0; 3];
            for (i, x) in a.iter().enumerate() {
                v[i] = match x {
                    toml::Value::Float(f) => *f,
                    toml::Value::Integer(n) => *n as f64,
                    _ => return Err(format!("[{section}] {key} must hold three numbers")),
                };
            }
            Ok(v)
        }
        Some(_) => Err(format!("[{section}] {key} must be an array of three numbers")),
    }
}

/// The `[[initial_data.<name>]]` entries: mass, position, momentum, spin.
fn puncture_list(list: &[toml::Value], name: &str) -> Result<Vec<PunctureSpec>, String> {
    let mut ps = Vec::new();
    for (i, p) in list.iter().enumerate() {
        let sec = format!("initial_data.{name} {}", i + 1);
        let t = p.as_table().ok_or(format!("[{sec}] must be a table"))?;
        check_keys(t, &sec, &["mass", "position", "momentum", "spin"])?;
        let m = num(t, &sec, "mass", None)?;
        if m <= 0.0 {
            return Err(format!("[{sec}] mass must be positive"));
        }
        ps.push(PunctureSpec { mass: m, position: vec3(t, &sec, "position")?, momentum: vec3(t, &sec, "momentum")?, spin: vec3(t, &sec, "spin")? });
    }
    checks::bodies(list, name)?;
    Ok(ps)
}

/// The keys of `[fluid]`, the magnetic field's (`mhd`, `a_b`, …) included; the tabulated equation of state is a kind
/// of `[fluid.eos]` ([`table_eos`]).
const FLUID_KEYS: [&str; 18] = ["eos", "gamma_th", "reconstruction", "riemann", "positivity", "prolongation", "excision_lapse", "atmosphere", "mhd", "a_b", "b_max", "e_mag", "p_cut", "n_s", "xi", "w_max", "p_limits", "a_outer"];

/// `[fluid.atmosphere]`: `threshold`, `reset_below`, `cold_below`, `pressure_floor`, `profile = { r0, power }`,
/// `failed_recovery` ([`crate::hydro::fluid3d::Atmosphere`]); left out, the defaults of [`crate::hydro::fluid3d::Atmosphere`], except
/// `failed_recovery`, whose default here is `"keep_density"`. Also whether `failed_recovery` was
/// given ([`EvolutionSpec::failed_recovery_given`]).
fn fluid_atmosphere(fl: &toml::Table) -> Result<(crate::hydro::fluid3d::Atmosphere, bool), String> {
    const SEC: &str = "fluid.atmosphere";
    let empty = toml::Table::new();
    let at = match fl.get("atmosphere") {
        None => &empty,
        Some(toml::Value::Table(t)) => t,
        Some(_) => return Err("[fluid.atmosphere] must be a table".into()),
    };
    check_keys(at, SEC, &["rho_atm", "threshold", "reset_below", "cold_below", "pressure_floor", "profile", "failed_recovery", "rho_floor", "temperature_power"])?;
    let d = crate::hydro::fluid3d::Atmosphere::default();
    let threshold = num(at, SEC, "threshold", Some(d.threshold))?;
    if threshold.is_nan() || threshold < 1.0 {
        return Err(format!("[{SEC}] threshold = {threshold}: use 1 or more (a cell with D at or below threshold × rho_atm is reset)"));
    }
    let density = |key: &str| -> Result<Option<f64>, String> {
        match at.get(key) {
            None => Ok(None),
            Some(_) => {
                let v = num(at, SEC, key, None)?;
                if v.is_nan() || v <= 0.0 {
                    return Err(format!("[{SEC}] {key} = {v}: use a positive value"));
                }
                Ok(Some(v))
            }
        }
    };
    let (reset_below, cold_below) = (density("reset_below")?, density("cold_below")?);
    if let (Some(r), Some(c)) = (reset_below, cold_below)
        && r > c
    {
        return Err(format!("[{SEC}] reset_below = {r} is above cold_below = {c}"));
    }
    let profile = match at.get("profile") {
        None => None,
        Some(v) => {
            let t = v.as_table().ok_or(format!("[{SEC}] profile: a table {{ r0 = …, power = … }}"))?;
            let sec = format!("{SEC}.profile");
            check_keys(t, &sec, &["r0", "power"])?;
            let (r0, power) = (num(t, &sec, "r0", None)?, num(t, &sec, "power", None)?);
            if !(r0 > 0.0 && power >= 0.0) {
                return Err(format!("[{SEC}] profile: need r0 > 0 and power ≥ 0 (got r0 = {r0}, power = {power})"));
            }
            Some((r0, power))
        }
    };
    let pressure_floor = density("pressure_floor")?;
    let failed_recovery = match at.get("failed_recovery") {
        None => crate::hydro::fluid3d::FailedRecovery::KeepDensity,
        Some(v) => v.as_str().and_then(crate::hydro::fluid3d::FailedRecovery::parse).ok_or(format!("[{SEC}] failed_recovery: \"atmosphere\" or \"keep_density\""))?,
    };
    // 0.10: the profile's lower bound (a density, or "table": the table's lowest, set by atmosphere_bounds) and the
    // temperature's fall-off
    let rho_floor = match at.get("rho_floor") {
        Some(toml::Value::String(t)) if t == "table" => Some(f64::NAN),
        Some(toml::Value::String(t)) => return Err(format!("[{SEC}] rho_floor = \"{t}\": a density, or \"table\" (the table's lowest density)")),
        _ => density("rho_floor")?,
    };
    let temperature_power = match at.get("temperature_power") {
        None => None,
        Some(_) => {
            let n = num(at, SEC, "temperature_power", None)?;
            if !(n > 0.0) {
                return Err(format!("[{SEC}] temperature_power = {n}: use a positive power (T_atm (r0/r)^temperature_power beyond r0)"));
            }
            Some(n)
        }
    };
    if profile.is_none() && (rho_floor.is_some() || temperature_power.is_some()) {
        return Err(format!("[{SEC}] rho_floor and temperature_power bound and extend the radial profile: they need profile = {{ r0 = …, power = … }}"));
    }
    Ok((crate::hydro::fluid3d::Atmosphere { threshold, reset_below, cold_below, profile, pressure_floor, failed_recovery, rho_floor, temperature_power }, at.contains_key("failed_recovery")))
}

/// The atmosphere's bounds with the equation of state: `rho_floor = "table"` (parsed as NaN by
/// [`fluid_atmosphere`]) becomes the table's lowest density; a density floor below the table, `temperature_power`
/// without a table, and with a table a profile that falls below the table's lowest density within level 0 (its
/// corner farthest from the origin) without `rho_floor`, are refused.
fn atmosphere_bounds(a: &mut crate::hydro::fluid3d::Atmosphere, eos: &Option<EosSpec>, initial_data: &InitialDataSpec, grid: &GridSpec) -> Result<(), String> {
    const SEC: &str = "fluid.atmosphere";
    let table = match eos.as_ref().filter(|e| e.table.is_some()) {
        Some(es) => match es.build()? {
            crate::hydro::eos::Eos::Tabulated(t) => Some(t.table),
            _ => None,
        },
        None => None,
    };
    let lowest = table.map(|t| t.ranges()[0].0);
    match (a.rho_floor, lowest) {
        (Some(f), Some(r0)) if f.is_nan() => a.rho_floor = Some(r0),
        (Some(f), None) if f.is_nan() => return Err(format!("[{SEC}] rho_floor = \"table\" needs a tabulated equation of state ([fluid.eos] kind = \"tabulated\")")),
        (Some(f), Some(r0)) if f < r0 * (1.0 - 1e-12) => {
            return Err(format!("[{SEC}] rho_floor = {f:e} lies below the table's lowest density {r0:.4e}: use rho_floor = \"table\""));
        }
        _ => {}
    }
    if a.temperature_power.is_some() && table.is_none() {
        return Err(format!("[{SEC}] temperature_power applies to a tabulated equation of state ([fluid.eos] kind = \"tabulated\")"));
    }
    if let (Some(r_min), Some((r0, power)), None) = (lowest, a.profile, a.rho_floor) {
        let rho_atm = match initial_data {
            InitialDataSpec::Tov { rho_atm, .. } | InitialDataSpec::Stars { rho_atm, .. } => Some(*rho_atm),
            d => d.imported().map(|x| x.rho_atm),
        };
        let hw = (grid.points - 1) as f64 / 2.0 * grid.spacing;
        let corner = grid.centre.iter().map(|c| (c.abs() + hw).powi(2)).sum::<f64>().sqrt();
        if let Some(rho_atm) = rho_atm
            && corner > r0
            && rho_atm * crate::hydro::eos::pow(r0 / corner, power) < r_min * (1.0 - 1e-12)
        {
            return Err(format!(
                "[{SEC}] profile: rho_atm (r0/r)^{power} falls below the table's lowest density {r_min:.4e} within the grid (at r = {corner:.1}, {:.3e}): bound it with rho_floor = \"table\" (as Wen et al. 2026, eq. 4)",
                rho_atm * crate::hydro::eos::pow(r0 / corner, power)
            ));
        }
    }
    Ok(())
}

/// The magnetic field's keys of `[fluid]`.
const MHD_KEYS: [&str; 10] = ["mhd", "a_b", "b_max", "e_mag", "p_cut", "n_s", "xi", "w_max", "p_limits", "a_outer"];

/// `[fluid]`'s magnetic field: `mhd = true` turns it on ([`crate::hydro::mhd`]), with the initial field
/// `a_b`, `b_max` or `e_mag` (none: B = 0), `p_cut` (fraction of the central pressure, default 0.04), `n_s` (default
/// 2), the gauge damping `xi` (default 1.5/Δt of the coarsest level), the recovery's Lorentz-factor cap `w_max`
/// (default 10; 0: none), `p_limits` (IllinoisGRMHD's pressure limits, default true) and `a_outer` (the vector
/// potential's outer boundary, "extrapolate", "gradient" or "fixed").
fn fluid_mhd(t: &toml::Table) -> Result<Option<crate::hydro::mhd::MhdSpec>, String> {
    use crate::hydro::mhd::OuterPotential;
    let mhd = match t.get("mhd") {
        None => false,
        Some(v) => v.as_bool().ok_or("[fluid] mhd: true or false")?,
    };
    if !mhd {
        if t.keys().any(|k| MHD_KEYS.contains(&k.as_str()) && k != "mhd") {
            return Err("[fluid] a_b, b_max, e_mag, p_cut, n_s, xi, w_max, p_limits and a_outer need mhd = true".into());
        }
        return Ok(None);
    }
    let opt = |k: &str| -> Result<Option<f64>, String> { if t.contains_key(k) { Ok(Some(num(t, "fluid", k, None)?)) } else { Ok(None) } };
    let (a_b, b_max, e_mag) = (opt("a_b")?, opt("b_max")?, opt("e_mag")?);
    if [a_b, b_max, e_mag].iter().filter(|v| v.is_some()).count() > 1 {
        return Err("[fluid] give one of a_b, b_max and e_mag".into());
    }
    if e_mag.is_some_and(|e| e.is_nan() || e < 0.0) {
        return Err("[fluid] e_mag: the initial magnetic energy (code units, M_sun c² = 1.787e54 erg) must be 0 or more".into());
    }
    if b_max.is_some_and(|b| b.is_nan() || b < 0.0) {
        return Err("[fluid] b_max: the largest field (code units, B_i B^i under the square root) must be 0 or more".into());
    }
    let p_cut = num(t, "fluid", "p_cut", Some(0.04))?;
    if !(0.0..1.0).contains(&p_cut) {
        return Err(format!("[fluid] p_cut = {p_cut}: a fraction of the central pressure, from 0 to below 1"));
    }
    let n_s = num(t, "fluid", "n_s", Some(2.0))?;
    if n_s.is_nan() || n_s < 1.0 {
        return Err(format!("[fluid] n_s = {n_s}: 1 or more (A_phi ∝ max(P − P_cut, 0)^n_s)"));
    }
    let w_max = num(t, "fluid", "w_max", Some(10.0))?;
    if w_max.is_nan() || (w_max != 0.0 && w_max <= 1.0) {
        return Err(format!("[fluid] w_max = {w_max}: the largest Lorentz factor, above 1 (0: no cap)"));
    }
    let p_limits = match t.get("p_limits") {
        None => true,
        Some(v) => v.as_bool().ok_or("[fluid] p_limits: true or false")?,
    };
    let outer = match t.get("a_outer") {
        None => OuterPotential::Extrapolate,
        Some(v) => v.as_str().and_then(OuterPotential::parse).ok_or(
            "[fluid] a_outer: \"extrapolate\" (linear, as IllinoisGRMHD), \"gradient\" (the same, but A's component along the normal constant) or \"fixed\" (the initial values)",
        )?,
    };
    Ok(Some(crate::hydro::mhd::MhdSpec { field: crate::hydro::mhd::InitialField { a_b, b_max, e_mag, p_cut, n_s }, xi: opt("xi")?, w_max, p_limits, outer }))
}

/// Notes on a run file that parses (each a line for the user): a format-2 file is read as its upgrade to format 3,
/// and what the upgrade leaves out (see [`upgrade`]).
pub fn notes(text_in: &str) -> Vec<String> {
    let mut n = Vec::new();
    if format_of(text_in) != Some(2) {
        return n;
    }
    n.push("format 2 is read as its upgrade to format 3 (the same run, the same checkpoint identity); `roemer upgrade FILE` rewrites the file in format 3, with its comments".into());
    if let Ok(up) = upgrade::upgrade_2_to_3(text_in) {
        n.extend(up.notes);
        // keys that a format-3 file is refused for (a file with an extension's pieces is not read here)
        if let Ok(root) = up.text.parse::<toml::Table>()
            && let Ok(rf) = parse_table(&root, crate::run::registry::Registry::builtin(), &up.compat)
        {
            n.extend(no_effect::find(&root, &rf).into_iter().map(|m| format!("{m} (format 3 refuses it)")));
        }
    }
    n
}

/// `[fluid.eos]` with `kind = "tabulated"`: `table` (path), and optionally `cold_temperature`,
/// `atm_temperature` (MeV) and `atm_ye`; given to the stars of `tov` and `stars` in place of `k`/`gamma` (refused
/// alongside them, [`no_polytrope_keys`]). The table is read here, so that `roemer check` finds a wrong file and
/// temperatures outside it; the stars' densities are checked against it with the initial data ([`table_densities`]).
fn table_eos(fl: &toml::Table, e: &toml::Table) -> Result<EosSpec, String> {

    check_keys(e, "fluid.eos", &["kind", "table", "cold_temperature", "atm_temperature", "atm_ye"])?;
    if fl.contains_key("gamma_th") {
        return Err("[fluid] gamma_th applies to a piecewise-polytropic eos only (a table has its own thermal part)".into());
    }
    let path = text(e, "fluid.eos", "table", "")?;
    if path.is_empty() {
        return Err("[fluid.eos] table = \"path/to/table.h5\" is required (a stellarcollapse.org table)".into());
    }
    let spec = TableSpec {
        path: path.to_string(),
        cold_temperature: num(e, "fluid.eos", "cold_temperature", Some(0.01))?,
        atm_temperature: num(e, "fluid.eos", "atm_temperature", Some(0.01))?,
        atm_ye: match e.get("atm_ye") {
            None => None,
            Some(_) => Some(num(e, "fluid.eos", "atm_ye", None)?),
        },
    };
    if !(spec.cold_temperature > 0.0 && spec.atm_temperature > 0.0) {
        return Err("[fluid.eos] cold_temperature and atm_temperature must be positive (MeV)".into());
    }
    let es = EosSpec { name: "tabulated".into(), k0: 0.0, gammas: Vec::new(), densities: Vec::new(), gamma_th: 0.0, table: Some(spec.clone()) };
    let eos = es.build().map_err(|m| format!("[fluid.eos] {m}"))?;
    let crate::hydro::eos::Eos::Tabulated(tab) = eos else { unreachable!() };
    let [_, (t0, t1), (y0, y1)] = tab.table.ranges();
    for (what, t) in [("cold_temperature", spec.cold_temperature), ("atm_temperature", spec.atm_temperature)] {
        if !(t >= t0 * (1.0 - 1e-12) && t <= t1 * (1.0 + 1e-12)) {
            return Err(format!("[fluid.eos] {what} = {t} MeV lies outside the table ({t0:.4e} to {t1:.4e} MeV)"));
        }
    }
    if let Some(y) = spec.atm_ye.filter(|y| !(*y >= y0 && *y <= y1)) {
        return Err(format!("[fluid.eos] atm_ye = {y} lies outside the table ({y0} to {y1})"));
    }
    Ok(es)
}

/// With a tabulated `[fluid.eos]`: the stars of `tov` and `stars` from the table's cold, β-equilibrated slice, their
/// densities (and the atmosphere's) inside the table; other kinds are refused.
fn table_densities(eos: &Option<EosSpec>, initial_data: &InitialDataSpec) -> Result<(), String> {
    let Some(es) = eos.as_ref().filter(|e| e.table.is_some()) else { return Ok(()) };
    let crate::hydro::eos::Eos::Tabulated(tab) = es.build()? else { unreachable!() };
    let [(r0, r1), _, _] = tab.table.ranges();
    let u = crate::hydro::eos::DENSITY_UNIT_CGS;
    let check_rho = |rho_atm: f64, rho_c: &[f64]| -> Result<(), String> {
        if rho_atm < r0 * (1.0 - 1e-12) {
            return Err(format!("[fluid.atmosphere] rho_atm = {rho_atm:e} lies below the table's lowest density {r0:.4e} ({:.4e} g/cm^3)", r0 * u));
        }
        if let Some(c) = rho_c.iter().find(|c| **c > r1) {
            return Err(format!("[initial_data] rho_c = {c:e} lies above the table's highest density {r1:.4e} ({:.4e} g/cm^3)", r1 * u));
        }
        Ok(())
    };
    match initial_data {
        InitialDataSpec::Tov { rho_c, rho_atm, .. } => check_rho(*rho_atm, &[*rho_c]),
        InitialDataSpec::Stars { rho_atm, stars, .. } => check_rho(*rho_atm, &stars.iter().map(|s| s.rho_c).collect::<Vec<_>>()),
        // FUKA data with a table: the data's densities are checked against it when they are read (fuka::adopt_eos)
        d if d.is_fuka() => Ok(()),
        _ => Err("[fluid.eos] a tabulated equation of state is available for kind = \"tov\" and \"stars\" (the stars from the table's cold, β-equilibrated slice); imported FUKA data are read with one too; imported LORENE data and the XCTS star are not supported with a table".into()),
    }
}

/// Parse a run file (format 3, or format 2 upgraded as it is read) with the built-in pieces
/// ([`crate::run::registry::Registry::builtin`]).
/// An error is a [`crate::Error::RunFile`].
pub fn parse(text_in: &str) -> crate::Result<RunFile> {
    parse_with(text_in, crate::run::registry::Registry::builtin())
}

/// Parse a run file with the pieces of `reg`: the built-in ones and those of a program's extensions (initial-data
/// kinds, top-level tables, observers; [`crate::run::registry`]). A file without an extension's pieces reads the same as
/// with [`parse`]. Format 3 is read as it is; format 2 is first upgraded to format 3 ([`upgrade::upgrade_2_to_3`]),
/// and gives the same parsed file, and so the same checkpoint identities, as before.
/// An error is a [`crate::Error::RunFile`], or of the kind that an extension's function named.
pub fn parse_with(text_in: &str, reg: &crate::run::registry::Registry) -> crate::Result<RunFile> {
    parse_with_s(text_in, reg).or_kind(crate::Error::run_file)
}

fn parse_with_s(text_in: &str, reg: &crate::run::registry::Registry) -> crate::Result<RunFile> {
    let root: toml::Table = text_in.parse().map_err(|e| format!("TOML: {e}"))?;
    match root.get("format") {
        Some(toml::Value::Integer(3)) => {
            upgrade::former_name(&root)?;
            let rf = parse_table(&root, reg, &upgrade::Compat::default())?;
            no_effect::refuse(&root, &rf)?;
            Ok(rf)
        }
        Some(toml::Value::Integer(2)) => {
            let up = upgrade::upgrade_2_to_3(text_in)?;
            let root: toml::Table = up.text.parse().map_err(|e| format!("TOML (format 2 upgraded to 3): {e}"))?;
            parse_table(&root, reg, &up.compat)
        }
        Some(v) => Err(format!("format = {v}: this reader handles format 3 and format 2 (upgraded as it is read)").into()),
        None => Err(format!("format = {FORMAT} is missing").into()),
    }
}

/// The format of a run file's text (`format = …`), if it is TOML and says.
pub fn format_of(text_in: &str) -> Option<i64> {
    text_in.parse::<toml::Table>().ok().and_then(|t| t.get("format").and_then(|v| v.as_integer()))
}

/// A format-3 file's table, read (`compat`: what its format-2 original said that format 3 cannot).
fn parse_table(root: &toml::Table, reg: &crate::run::registry::Registry, compat: &upgrade::Compat) -> crate::Result<RunFile> {
    // the extensions' tables: checked against their keys and built (checks only), kept unparsed
    let mut sections = BTreeMap::new();
    for (k, v) in root {
        if ["format", "grid", "initial_data", "gauge", "evolution", "device", "checkpoint", "fluid", "observe"].contains(&k.as_str()) {
            continue;
        }
        match reg.section_entry(k).and_then(|e| e.build.map(|b| (e, b))) {
            Some((e, build)) => {
                let t = v.as_table().ok_or_else(|| format!("[{k}] must be a table"))?;
                crate::run::registry::check_keys(t, k, "", e.keys, &[])?;
                build(t).map_err(|e| e.map_message(|m| format!("[{k}] {m}")))?;
                sections.insert(k.clone(), t.clone());
            }
            None => return Err(reg.unknown_section(k).into()),
        }
    }
    // the fluid (read first: its equation of state goes into the stars of [initial_data])
    let no_fluid = toml::Table::new();
    let fl = match root.get("fluid") {
        Some(toml::Value::Table(t)) => t,
        Some(_) => return Err("[fluid] must be a table".into()),
        None => &no_fluid,
    };
    check_keys(fl, "fluid", &FLUID_KEYS)?;
    let eos = fluid_eos(fl)?;
    // grid
    // the atmosphere's density (of every star) and the initial gauge, which the initial data take
    let rho_atm = match fl.get("atmosphere").and_then(|a| a.as_table()) {
        Some(at) if at.contains_key("rho_atm") => Some(num(at, "fluid.atmosphere", "rho_atm", None)?),
        _ => None,
    };
    let empty = toml::Table::new();
    let ga = match root.get("gauge") {
        Some(toml::Value::Table(t)) => t,
        Some(_) => return Err("[gauge] must be a table".into()),
        None => &empty,
    };
    let g = table(root, "grid")?;
    check_keys(g, "grid", &["spacing", "points", "levels", "centre", "boundary", "follow", "follow_from", "chains", "adaptive"])?;
    let sub = |name: &str| -> Result<Option<&toml::Table>, String> {
        match g.get(name) {
            None => Ok(None),
            Some(toml::Value::Table(t)) => Ok(Some(t)),
            Some(_) => Err(format!("[grid] {name}: a table [grid.{name}] (its presence turns {} on)", if name == "adaptive" { "adaptive refinement" } else { "the chains of boxes" })),
        }
    };
    let (chains, adaptive) = (sub("chains")?, sub("adaptive")?);
    if let Some(c) = chains {
        check_keys(c, "grid.chains", &["from", "points", "common_points"])?;
    }
    let follow = match g.get("follow") {
        None => None,
        Some(v) => match (v.as_integer(), v.as_str()) {
            (Some(k), _) if k >= 1 => Some(Follow::Puncture(k as usize)),
            (_, Some("mean")) => Some(Follow::Mean),
            _ => return Err("[grid] follow: a puncture number (1, 2, …) or \"mean\"".into()),
        },
    };
    let boundary = text(g, "grid", "boundary", "radiative")?;
    let periodic = match boundary {
        "radiative" => false,
        "periodic" => true,
        b => return Err(format!("[grid] boundary: '{b}' (radiative or periodic)").into()),
    };
    let grid = GridSpec {
        spacing: num(g, "grid", "spacing", None)?,
        points: int(g, "grid", "points", None)?,
        levels: int(g, "grid", "levels", Some(1))?,
        centre: vec3(g, "grid", "centre")?,
        periodic,
        follow,
        follow_from: int(g, "grid", "follow_from", Some(1))?,
        chains_from: match chains {
            None => None,
            Some(c) => Some(int(c, "grid.chains", "from", None)?),
        },
        chain_points: 0,
        common_points: 0,
        adaptive: None,
    };
    let mut grid = grid;
    grid.chain_points = match chains {
        Some(c) => int(c, "grid.chains", "points", Some(grid.points))?,
        // a format-2 file's chain_points without chains_from (no effect; part of the identity)
        None => compat.chain_points.unwrap_or(grid.points),
    };
    grid.common_points = match chains {
        Some(c) => int(c, "grid.chains", "common_points", Some(grid.points))?,
        None => grid.points,
    };
    if chains.is_some_and(|c| c.contains_key("common_points")) {
        match grid.chains_from {
            Some(c) if c >= 2 => {}
            _ => return Err("[grid.chains] common_points applies to from ≥ 2 (the last single box above the chains; with from = 1 that is level 1: use [grid] points)".into()),
        }
        if grid.common_points < 9 || grid.common_points % 4 != 1 {
            return Err(format!("[grid.chains] common_points = {}: use at least 9 and ≡ 1 (mod 4)", grid.common_points).into());
        }
    }
    if let Some(c) = grid.chains_from {
        if grid.follow.is_some() {
            return Err("[grid.chains]: the chains follow their punctures; leave out [grid] follow".into());
        }
        if c < 1 || c >= grid.levels {
            return Err(format!("[grid.chains] from = {c}: use 1 ≤ from < levels (levels = {})", grid.levels).into());
        }
        if grid.chain_points < 9 || grid.chain_points % 4 != 1 {
            return Err(format!("[grid.chains] points = {}: use at least 9 and ≡ 1 (mod 4)", grid.chain_points).into());
        }
    }
    if let Some(a) = adaptive {
        const SEC: &str = "grid.adaptive";
        check_keys(a, SEC, &["every", "criterion", "threshold", "from", "buffer", "min_box", "max_box", "max_boxes", "efficiency", "puncture_points"])?;
        if grid.levels < 2 {
            return Err("[grid.adaptive] needs [grid] levels ≥ 2".into());
        }
        if grid.follow.is_some() {
            return Err("[grid.adaptive]: the boxes are rebuilt around what is tagged; leave out [grid] follow".into());
        }
        let from = int(a, SEC, "from", Some(grid.chains_from.unwrap_or(1)))?;
        if from < 1 || from >= grid.levels {
            return Err(format!("[grid.adaptive] from = {from}: use 1 ≤ from < levels (levels = {})", grid.levels).into());
        }
        let criterion = crate::mesh::refinement_tree::RefineCriterion::parse(text(a, SEC, "criterion", "chi_gradient")?).map_err(|e| format!("[grid.adaptive] {e}"))?;
        let settings = crate::mesh::refinement_tree::RegridSettings {
            from,
            criterion,
            threshold: num(a, SEC, "threshold", Some(0.02))?,
            buffer: int(a, SEC, "buffer", Some(2))?,
            min_box: int(a, SEC, "min_box", Some(9))?,
            max_box: int(a, SEC, "max_box", Some(0))?,
            max_boxes: int(a, SEC, "max_boxes", Some(8))?,
            efficiency: num(a, SEC, "efficiency", Some(0.7))?,
        };
        let spec = AdaptiveSpec {
            regrid_every: int(a, SEC, "every", Some(4))?,
            settings,
            puncture_points: int(a, SEC, "puncture_points", Some(if grid.chains_from.is_some() { grid.chain_points } else { 0 }))?,
        };
        let s = &spec.settings;
        if spec.regrid_every == 0 || s.max_boxes == 0 {
            return Err("[grid.adaptive] every and max_boxes must be at least 1".into());
        }
        if s.threshold <= 0.0 || !(s.efficiency > 0.0 && s.efficiency <= 1.0) {
            return Err("[grid.adaptive] needs threshold > 0 and 0 < efficiency ≤ 1".into());
        }
        for (k, v) in [("min_box", s.min_box), ("puncture_points", spec.puncture_points)] {
            if (k == "min_box" || v > 0) && (v < 9 || v % 4 != 1) {
                return Err(format!("[grid.adaptive] {k} = {v}: use at least 9 and ≡ 1 (mod 4)").into());
            }
        }
        if s.max_box > 0 && s.max_box < s.min_box {
            return Err(format!("[grid.adaptive] max_box = {} is below min_box = {}", s.max_box, s.min_box).into());
        }
        grid.adaptive = Some(spec);
    }
    if grid.follow.is_some() && (grid.levels < 2 || grid.follow_from < 1 || grid.follow_from >= grid.levels) {
        return Err(format!("[grid] follow needs refined levels and 1 ≤ follow_from < levels (levels = {}, follow_from = {})", grid.levels, grid.follow_from).into());
    }
    if grid.spacing <= 0.0 || grid.points < 9 || grid.levels == 0 {
        return Err("[grid] needs spacing > 0, points ≥ 9 and levels ≥ 1".into());
    }
    if grid.levels > 1 && grid.points % 4 != 1 {
        return Err(format!("[grid] points = {}: refined levels need points ≡ 1 (mod 4)", grid.points).into());
    }
    if grid.levels > 1 && periodic {
        return Err("[grid] refinement needs the radiative boundary".into());
    }
    // initial data
    let id = table(root, "initial_data")?;
    let kind = text(id, "initial_data", "kind", "")?;
    // keys of format 2 that format 3 moved out of [initial_data] (the built-in kinds' and FUKA's)
    if reg.initial_data_entry(kind).is_some_and(|e| e.build.is_none()) || kind == crate::initial_data::fuka::KIND {
        for k in ["rho_atm", "initial_gauge"].into_iter().chain((kind == "tov").then_some("velocity")).chain((kind == "xcts").then_some("black_hole")) {
            if id.contains_key(k) {
                return Err(format!("[initial_data] kind = \"{kind}\": unknown key '{k}'{}", upgrade::hint("initial_data", k)).into());
            }
        }
    }
    // the one initial-gauge key, [gauge] initial: the data's lapse and shift (kinds that have them: the default), or
    // the lapse one or pre-collapsed with zero shift
    let data_gauge = matches!(kind, "xcts" | "lorene" | crate::initial_data::fuka::KIND | crate::initial_data::fuka_hole::FUKA_HOLE);
    let (gauge_from_data, pre_collapsed) = match text(ga, "gauge", "initial", "")? {
        "" => (data_gauge, false),
        "from-data" if data_gauge => (true, false),
        "from-data" => return Err(format!("[gauge] initial = \"from-data\": the initial data of kind = \"{kind}\" have no lapse and shift of their own; use \"one\" or \"pre-collapsed\"").into()),
        "one" => (false, false),
        "pre-collapsed" => (false, true),
        v => return Err(format!("[gauge] initial: '{v}' (\"one\", \"pre-collapsed\"{})", if data_gauge { ", or \"from-data\": the data's lapse and shift, the default here" } else { "" }).into()),
    };
    // a format-2 file's initial_lapse = "pre-collapsed" with the data's gauge (no effect; part of the identity)
    let pre_collapsed = pre_collapsed || compat.pre_collapsed_with_data_gauge;
    let atm = rho_atm.unwrap_or(1e-10);
    // imported data (lorene, fuka) are read from their table with the keys of format 2 (FUKA's table, kept, is part of
    // the identity: the keys go in only as the file gives them)
    let imported_table = |id: &toml::Table| -> toml::Table {
        let mut t = id.clone();
        // the value as written (an integer stays one: the kept table is part of FUKA's identity)
        if let Some(r) = fl.get("atmosphere").and_then(|a| a.get("rho_atm")) {
            t.insert("rho_atm".into(), r.clone());
        }
        if ga.contains_key("initial") {
            t.insert("initial_gauge".into(), toml::Value::String(if gauge_from_data { kind.to_string() } else { "standard".into() }));
        }
        t
    };
    let initial_data = match kind {
        "flat" => {
            check_keys(id, "initial_data", &["kind"])?;
            InitialDataSpec::Flat
        }
        "punctures" => {
            check_keys(id, "initial_data", &["kind", "puncture", "solver", "n_a", "n_b", "n_phi"])?;
            let list = match id.get("puncture") {
                Some(toml::Value::Array(a)) if !a.is_empty() => a,
                _ => return Err("[initial_data] kind = \"punctures\" needs at least one [[initial_data.puncture]]".into()),
            };
            let ps = puncture_list(list, "puncture")?;
            // holes at rest are known in closed form: nothing is solved, and the name in the identity stays as it was
            let solved = ps.iter().any(|p| p.momentum != [0.0; 3] || p.spin != [0.0; 3]);
            let default = if solved && ps.len() <= 2 { "spectral" } else { "finite-difference" };
            let solver = match text(id, "initial_data", "solver", default)? {
                "finite-difference" => {
                    if let Some(k) = ["n_a", "n_b", "n_phi"].iter().find(|k| id.contains_key(**k)) {
                        return Err(format!("[initial_data] {k} applies to solver = \"spectral\" only").into());
                    }
                    PunctureSolver::FiniteDifference
                }
                "spectral" => {
                    let d = crate::initial_data::two_punctures::SpectralResolution::default();
                    let r = crate::initial_data::two_punctures::SpectralResolution {
                        n_a: int(id, "initial_data", "n_a", Some(d.n_a))?,
                        n_b: int(id, "initial_data", "n_b", Some(d.n_b))?,
                        n_phi: int(id, "initial_data", "n_phi", Some(d.n_phi))?,
                    };
                    r.check().map_err(|e| format!("[initial_data] {e}"))?;
                    PunctureSolver::Spectral(r)
                }
                other => return Err(format!("[initial_data] solver = \"{other}\": use \"finite-difference\" or \"spectral\"").into()),
            };
            if matches!(solver, PunctureSolver::Spectral(_)) && ps.len() > 2 {
                return Err(format!("[initial_data] solver = \"spectral\" takes one or two punctures, not {}", ps.len()).into());
            }
            InitialDataSpec::Punctures(ps, solver)
        }
        "tov" => {
            check_keys(id, "initial_data", &["kind", "k", "gamma", "rho_c", "pressure_factor", "radial_velocity"])?;
            no_polytrope_keys(id, "initial_data", &["k", "gamma"], &eos)?;
            let t = InitialDataSpec::Tov {
                k: num(id, "initial_data", "k", Some(100.0))?,
                gamma: num(id, "initial_data", "gamma", Some(2.0))?,
                rho_c: num(id, "initial_data", "rho_c", None)?,
                rho_atm: atm,
                pressure_factor: num(id, "initial_data", "pressure_factor", Some(1.0))?,
                velocity: num(id, "initial_data", "radial_velocity", Some(0.0))?,
                eos: eos.clone(),
            };
            if let InitialDataSpec::Tov { k, gamma, rho_c, rho_atm, pressure_factor, velocity, .. } = t {
                if velocity.abs() >= 0.5 {
                    return Err(format!("[initial_data] tov: radial_velocity = {velocity}: use |radial_velocity| < 0.5").into());
                }
                if !(pressure_factor > 0.5 && pressure_factor < 1.5) {
                    return Err(format!("[initial_data] tov: pressure_factor = {pressure_factor}: use a value near 1 (0.5 to 1.5)").into());
                }
                if !(k > 0.0 && gamma > 1.0 && rho_c > 0.0 && rho_atm > 0.0 && rho_atm < rho_c) {
                    return Err(format!("[initial_data] tov: need k > 0, gamma > 1, 0 < rho_atm < rho_c (got k = {k}, gamma = {gamma}, rho_c = {rho_c}, [fluid.atmosphere] rho_atm = {rho_atm})").into());
                }
            }
            t
        }
        "stars" => {
            check_keys(id, "initial_data", &["kind", "gamma", "star"])?;
            no_polytrope_keys(id, "initial_data", &["gamma"], &eos)?;
            let gamma = num(id, "initial_data", "gamma", Some(2.0))?;
            let rho_atm = atm;
            let list = match id.get("star") {
                Some(toml::Value::Array(a)) if !a.is_empty() => a,
                _ => return Err("[initial_data] kind = \"stars\" needs at least one [[initial_data.star]]".into()),
            };
            let mut stars = Vec::new();
            for (i, v) in list.iter().enumerate() {
                let sec = format!("initial_data.star {}", i + 1);
                let t = v.as_table().ok_or(format!("[[{sec}]] must be a table"))?;
                check_keys(t, &sec, &["k", "rho_c", "position", "velocity"])?;
                no_polytrope_keys(t, &sec, &["k"], &eos)?;
                let st = StarSpec {
                    k: num(t, &sec, "k", Some(100.0))?,
                    rho_c: num(t, &sec, "rho_c", None)?,
                    position: if t.contains_key("position") { vec3(t, &sec, "position")? } else { [0.0; 3] },
                    velocity: if t.contains_key("velocity") { vec3(t, &sec, "velocity")? } else { [0.0; 3] },
                };
                if !(st.k > 0.0 && st.rho_c > rho_atm) {
                    return Err(format!("[[{sec}]] need k > 0 and rho_c > rho_atm (got k = {}, rho_c = {})", st.k, st.rho_c).into());
                }
                let v2: f64 = st.velocity.iter().map(|v| v * v).sum();
                if v2 >= 0.81 {
                    return Err(format!("[[{sec}]] velocity {:?}: use a speed below 0.9", st.velocity).into());
                }
                stars.push(st);
            }
            checks::bodies(list, "star")?;
            if !(gamma > 1.0 && rho_atm > 0.0) {
                return Err(format!("[initial_data] stars: need gamma > 1 and [fluid.atmosphere] rho_atm > 0 (got gamma = {gamma}, rho_atm = {rho_atm})").into());
            }
            InitialDataSpec::Stars { gamma, rho_atm, stars, eos: eos.clone() }
        }
        "xcts" => {
            check_keys(id, "initial_data", &["kind", "puncture", "star", "omega", "lapse_at_puncture", "tolerance"])?;
            let black_holes = match id.get("puncture") {
                None => Vec::new(),
                Some(toml::Value::Array(a)) => puncture_list(a, "puncture")?,
                Some(_) => return Err("[initial_data] puncture must be [[initial_data.puncture]] tables".into()),
            };
            let star = match id.get("star") {
                None => None,
                Some(toml::Value::Table(t)) => {
                    if t.contains_key("rho_atm") {
                        return Err(format!("[initial_data.star]: unknown key 'rho_atm'{}", upgrade::hint("initial_data.star", "rho_atm")).into());
                    }
                    check_keys(t, "initial_data.star", &["k", "gamma", "rho_c"])?;
                    no_polytrope_keys(t, "initial_data.star", &["k", "gamma"], &eos)?;
                    let st = XctsStarSpec {
                        eos: eos.clone(),
                        k: num(t, "initial_data.star", "k", Some(100.0))?,
                        gamma: num(t, "initial_data.star", "gamma", Some(2.0))?,
                        rho_c: num(t, "initial_data.star", "rho_c", None)?,
                        rho_atm: atm,
                    };
                    if !(st.k > 0.0 && st.gamma > 1.0 && st.rho_c > 0.0 && st.rho_atm > 0.0 && st.rho_atm < st.rho_c) {
                        return Err(format!("[initial_data.star] need k > 0, gamma > 1, 0 < rho_atm < rho_c (got k = {}, gamma = {}, rho_c = {}, [fluid.atmosphere] rho_atm = {})", st.k, st.gamma, st.rho_c, st.rho_atm).into());
                    }
                    Some(st)
                }
                Some(_) => return Err("[initial_data.star] must be a table".into()),
            };
            match (black_holes.is_empty(), star.is_some()) {
                (true, false) => return Err("[initial_data] kind = \"xcts\" needs [[initial_data.puncture]] entries (black holes) or an [initial_data.star]".into()),
                (false, true) => return Err("[initial_data] kind = \"xcts\": black holes and a star together are not available yet".into()),
                _ => {}
            }
            let lapse_at_puncture = num(id, "initial_data", "lapse_at_puncture", Some(0.0))?;
            if !(0.0..=1.0).contains(&lapse_at_puncture) {
                return Err(format!("[initial_data] lapse_at_puncture = {lapse_at_puncture}: use 0 to 1").into());
            }
            let tolerance = num(id, "initial_data", "tolerance", Some(1e-10))?;
            if !(tolerance > 0.0 && tolerance < 1e-3) {
                return Err(format!("[initial_data] tolerance = {tolerance}: use 0 < tolerance < 1e-3").into());
            }
            InitialDataSpec::Xcts(XctsSpec { black_holes, star, omega: vec3(id, "initial_data", "omega")?, lapse_at_puncture, tolerance, solved_gauge: gauge_from_data })
        }
        "lorene" => InitialDataSpec::Lorene(imported_spec(&imported_table(id), "lorene")?),
        "" => return Err("[initial_data] kind is required".into()),
        // an extension's kind: its keys checked against its entry, then built (checks only); kept unparsed
        other => {
            let (e, build) = reg.initial_data_entry(other).and_then(|e| e.build.map(|b| (e, b))).ok_or_else(|| reg.unknown_initial_data(other))?;
            crate::run::registry::check_keys(id, "initial_data", other, e.keys, &["kind"])?;
            let mut t = if matches!(other, crate::initial_data::fuka::KIND | crate::initial_data::fuka_hole::FUKA_HOLE) { imported_table(id) } else { id.clone() };
            t.remove("kind");
            // FUKA's data are checked against the evolution's equation of state, which `[fluid]` gives: kept with
            // the data's table (so its parsed form, and the checkpoint identity, hold it)
            if other == crate::initial_data::fuka::KIND && eos.is_some() {
                for k in ["eos", "gamma_th"] {
                    if let Some(v) = fl.get(k) {
                        t.insert(k.into(), v.clone());
                    }
                }
            }
            build(&t).map_err(|e| e.prefixed(format!("[initial_data] {other}")))?;
            InitialDataSpec::Other { kind: other.to_string(), table: t }
        }
    };
    // gauge, and the formulation of [evolution]
    check_keys(ga, "gauge", &["lapse", "shift", "eta", "initial"])?;
    let ev = table(root, "evolution")?;
    check_keys(ev, "evolution", &["t_end", "courant", "dissipation", "dissipation_shift_weight", "cowling", "formulation", "damping", "impose_algebraic_constraints", "ricci_gamma", "dissipation_weight", "outer_edge", "join_order"])?;
    use crate::spacetime::z4c::{Damping, Formulation, Gauge, Lapse, RicciGamma, Shift, Z4cParams, DEFAULT_ETA};
    let lapse = text(ga, "gauge", "lapse", "1+log")?;
    let lapse = Lapse::parse(lapse).ok_or_else(|| format!("[gauge] lapse: '{lapse}' (1+log, harmonic, frozen)"))?;
    let shift = match text(ga, "gauge", "shift", "gamma-driver")? {
        "gamma-driver" => Shift::gamma_driver(DEFAULT_ETA),
        "harmonic" => Shift::Harmonic,
        "frozen" => Shift::Frozen,
        s => return Err(format!("[gauge] shift: '{s}' (gamma-driver, harmonic, frozen)").into()),
    };
    let pre = pre_collapsed;
    let formulation = text(ev, "evolution", "formulation", "z4c")?;
    let formulation = Formulation::parse(formulation).ok_or_else(|| format!("[evolution] formulation: '{formulation}' (z4c, ccz4, z4cc, bssn)"))?;
    let dt = match ev.get("damping") {
        None => &empty,
        Some(toml::Value::Table(t)) => t,
        Some(_) => return Err("[evolution.damping] must be a table (kappa1, kappa2, divide_by_lapse)".into()),
    };
    check_keys(dt, "evolution.damping", &["kappa1", "kappa2", "divide_by_lapse"])?;
    let damping = if formulation.has_damping() {
        let d = Damping::default();
        let divide_by_lapse = match dt.get("divide_by_lapse") {
            None => d.divide_by_lapse,
            Some(v) => v.as_bool().ok_or("[evolution.damping] divide_by_lapse: true or false")?,
        };
        Damping { kappa1: num(dt, "evolution.damping", "kappa1", Some(d.kappa1))?, kappa2: num(dt, "evolution.damping", "kappa2", Some(d.kappa2))?, divide_by_lapse }
    } else {
        // BSSN has no Θ and so no constraint damping: a κ would be silently ignored
        if let Some(k) = ["kappa1", "kappa2", "divide_by_lapse"].into_iter().find(|k| dt.contains_key(*k)) {
            return Err(format!("[evolution.damping] {k}: BSSN (formulation = \"bssn\") has no constraint damping").into());
        }
        Damping::NONE
    };
    let eta = num(ga, "gauge", "eta", Some(DEFAULT_ETA))?;
    let (shift, unused_eta) = match shift {
        Shift::GammaDriver { coefficient, .. } => (Shift::GammaDriver { eta, coefficient }, None),
        other => (other, ga.contains_key("eta").then_some(eta)),
    };
    let mut gauge = GaugeSpec {
        params: Z4cParams { formulation, damping, gauge: Gauge { lapse, shift }, ..Z4cParams::default() },
        pre_collapsed_lapse: pre,
        unused_eta,
    };
    // evolution
    // the shift-weighted dissipation σ_a = σ₀ + c_p |β^a| (arXiv:2612.25040); it lives in the gauge parameters, which
    // every right-hand side receives, so the steppers need no new argument
    gauge.params.ko_shift_weight = dissipation_shift_weight(ev)?;
    // det γ̃ = 1 and tr Ã = 0 after every step (spacetime::algebraic), beside it for the same reason
    gauge.params.impose_algebraic_constraints = match ev.get("impose_algebraic_constraints") {
        None => false,
        Some(v) => v.as_bool().ok_or("[evolution] impose_algebraic_constraints: true or false")?,
    };
    // Γ^k in the undifferentiated term of Z4c's Ricci tensor; the other formulations have no such choice
    if let Some(v) = ev.get("ricci_gamma") {
        if let Some(why) = RicciGamma::refused_with(formulation) {
            return Err(format!("[evolution] ricci_gamma is a choice of formulation = \"z4c\" only ({why}): leave it out").into());
        }
        gauge.params.ricci_gamma = v.as_str().and_then(RicciGamma::parse).ok_or("[evolution] ricci_gamma: \"evolved\" or \"from-metric\"")?;
    }
    // the strength of the dissipation times √χ (spacetime::dissipation_weight), beside them too
    let weight = text(ev, "evolution", "dissipation_weight", "one")?;
    gauge.params.dissipation_weight =
        crate::spacetime::dissipation_weight::DissipationWeight::parse(weight).ok_or_else(|| format!("[evolution] dissipation_weight: '{weight}' (one, sqrt-chi)"))?;
    let fluid_scheme = {
        use crate::hydro::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
        let reconstruction = match fl.get("reconstruction") {
            None => Reconstruction::default(),
            Some(v) => v.as_str().and_then(Reconstruction::parse).ok_or("[fluid] reconstruction: \"mc\", \"wenoz\", \"ppm\" or \"mp5\"")?,
        };
        let riemann = match fl.get("riemann") {
            None => Riemann::default(),
            Some(v) => v.as_str().and_then(Riemann::parse).ok_or("[fluid] riemann: \"hlle\" or \"hllc\"")?,
        };
        let positivity = match fl.get("positivity") {
            None => false,
            Some(v) => v.as_bool().ok_or("[fluid] positivity: true or false")?,
        };
        FluidScheme { reconstruction, riemann, positivity }
    };
    // the refined fluid's prolongation: MC by default since 0.10 (Breaking), minmod before
    let (prolongation, prolongation_given) = match fl.get("prolongation") {
        None => (crate::hydro::fluid_cells::Prolongation::Mc, false),
        Some(v) => (v.as_str().and_then(crate::hydro::fluid_cells::Prolongation::parse).ok_or("[fluid] prolongation: \"mc\" or \"minmod\"")?, true),
    };
    let (mut atmosphere, failed_recovery_given) = fluid_atmosphere(fl)?;
    atmosphere_bounds(&mut atmosphere, &eos, &initial_data, &grid)?;
    let mhd = fluid_mhd(fl)?;
    if mhd.is_some() || !initial_data.is_star() {
        // the magnetised recovery has no keep-density correction (yet): with the field a failed recovery below
        // reset_below is reset to the atmosphere, so that is its default, and keep_density is refused; without a
        // fluid the default treatment (no [fluid] table is accepted then)
        if failed_recovery_given && atmosphere.failed_recovery == crate::hydro::fluid3d::FailedRecovery::KeepDensity {
            return Err("[fluid.atmosphere] failed_recovery = \"keep_density\" is not available with the magnetic field ([fluid] mhd = true) yet: a failed recovery below reset_below is reset to the atmosphere; use \"atmosphere\" or leave the key out".into());
        }
        atmosphere.failed_recovery = crate::hydro::fluid3d::FailedRecovery::Atmosphere;
    }
    let excision_lapse = match fl.contains_key("excision_lapse") {
        true => Some(num(fl, "fluid", "excision_lapse", None)?),
        false => None,
    };
    // [device]: where the run is computed, not what it computes (outside the checkpoint identity: a checkpoint resumes
    // on either device)
    let device = match root.get("device") {
        None => DeviceKind::Cpu,
        Some(toml::Value::Table(d)) => {
            check_keys(d, "device", &["kind", "ram_expansion", "memory_budget_gb", "gpus", "block_points", "computers", "machine"])?;
            match d.get("kind") {
                None => DeviceKind::Cpu,
                Some(v) => match v.as_str() {
                    Some("cpu") => DeviceKind::Cpu,
                    Some("gpu") => DeviceKind::Gpu,
                    _ => return Err("[device] kind: \"cpu\" or \"gpu\"".into()),
                },
            }
        }
        Some(_) => return Err("[device] must be a table (kind = \"cpu\" or \"gpu\")".into()),
    };
    let memory = gpu_memory(root.get("device").and_then(|d| d.as_table()), device.name())?;
    let cards = crate::run::cards::Cards::parse(root.get("device").and_then(|d| d.as_table()), device.name())?;
    // [checkpoint]: what happens to the checkpoints, not what the run computes (outside the checkpoint identity)
    let keep_last_checkpoint = match root.get("checkpoint") {
        None => false,
        Some(toml::Value::Table(c)) => {
            check_keys(c, "checkpoint", &["keep_last"])?;
            match c.get("keep_last") {
                None => false,
                Some(v) => v.as_bool().ok_or("[checkpoint] keep_last: true or false")?,
            }
        }
        Some(_) => return Err("[checkpoint] must be a table (keep_last = true or false)".into()),
    };
    let cowling = match ev.get("cowling") {
        None => false,
        Some(v) => v.as_bool().ok_or("[evolution] cowling: true or false")?,
    };
    let edge = text(ev, "evolution", "outer_edge", "interior-rate")?;
    let outer_edge = crate::spacetime::z4c_grid::OuterEdge::parse(edge).ok_or_else(|| format!("[evolution] outer_edge: '{edge}' (interior-rate, sommerfeld)"))?;
    let join_order = int(ev, "evolution", "join_order", Some(4))?;
    let join_order = crate::mesh::join::JoinOrder::of(join_order).ok_or_else(|| format!("[evolution] join_order = {join_order}: 4 or 6"))?;
    let evolution = EvolutionSpec {
        t_end: num(ev, "evolution", "t_end", None)?,
        courant: num(ev, "evolution", "courant", Some(0.25))?,
        dissipation: num(ev, "evolution", "dissipation", Some(0.1))?,
        cowling,
        outer_edge,
        join_order,
        fluid_excision_lapse: excision_lapse,
        fluid_scheme,
        atmosphere,
        failed_recovery_given,
        mhd,
        prolongation,
        prolongation_given,
        keep_last_checkpoint,
    };
    // the Gamma driver's damping −η β^i is stiff: with the explicit Runge–Kutta schemes (third order for fluids on
    // refined grids, fourth order otherwise; stable on the negative real axis to about −2.5 and −2.8) η times the
    // coarsest step must stay below that, or β grows by a large factor every coarse step (a binary-neutron-star
    // run with η = 2 and a coarsest step of 6 failed at its second step, 15 Dec 2026)
    if let Some(eta) = gauge.params.gauge.shift.eta().filter(|eta| eta * evolution.courant * grid.spacing > 2.0) {
        return Err(format!(
            "[gauge] eta = {} with a coarsest time step of {} (courant × spacing): η·Δt = {:.2} makes the Gamma driver's damping unstable on the coarsest level; keep η·Δt ≤ 2 (eta ≤ {:.3} here)",
            eta,
            evolution.courant * grid.spacing,
            eta * evolution.courant * grid.spacing,
            2.0 / (evolution.courant * grid.spacing)
        ).into());
    }
    if !initial_data.is_star() {
        if let Some(k) = fl.keys().next() {
            return Err(format!("[fluid] {k}: the [fluid] table applies to fluids (initial_data kind = \"tov\", \"stars\", \"lorene\", or \"xcts\" with a star) only").into());
        }
    }
    if let Some(m) = &evolution.mhd {
        if !(matches!(initial_data, InitialDataSpec::Tov { .. } | InitialDataSpec::Stars { .. } | InitialDataSpec::Lorene(_)) || initial_data.is_fuka()) {
            return Err("[fluid] mhd = true needs stars evolved with the cell-centred fluid: initial_data kind = \"tov\", \"stars\", \"lorene\" or \"fuka\"".into());
        }
        if evolution.fluid_scheme.riemann != crate::hydro::fluid_scheme::Riemann::Hlle {
            return Err("[fluid] mhd = true takes the HLLE Riemann solver (as IllinoisGRMHD, Etienne et al. 2015, eq. 25): remove [fluid] riemann = \"hllc\" (HLLC is for hydrodynamics)".into());
        }
        if m.xi.is_some_and(|x| x.is_nan() || x < 0.0) {
            return Err("[fluid] xi: the gauge damping (1/length) must be 0 or more".into());
        }
    }
    if eos.as_ref().is_some_and(|e| e.table.is_none()) && matches!(initial_data, InitialDataSpec::Lorene(_)) {
        return Err("[fluid] eos: kind = \"lorene\" evolves the data set's polytrope; leave eos out".into());
    }
    table_densities(&eos, &initial_data)?;
    if let Some(f) = grid.follow {
        let n = match &initial_data {
            InitialDataSpec::Punctures(p, _) => p.len(),
            InitialDataSpec::Xcts(x) if !x.black_holes.is_empty() => x.black_holes.len(),
            InitialDataSpec::Tov { .. } | InitialDataSpec::Stars { .. } => initial_data.star_positions().len(),
            _ if initial_data.imported().is_some() => {
                let x = initial_data.imported().expect("imported data");
                if x.star_centres.is_empty() {
                    return Err(format!("[grid] follow with kind = \"{}\" needs the stars' centres: two [[initial_data.star_centre]] entries ({} prints them)", x.kind(), x.centres_command()).into());
                }
                x.star_centres.len()
            }
            _ => return Err("[grid] follow needs initial_data kind = \"punctures\" (or \"xcts\" with black holes) or stars (\"tov\", \"stars\", \"lorene\", \"fuka\")".into()),
        };
        if let Follow::Puncture(k) = f {
            if k > n {
                let what = if initial_data.is_star() { "stars" } else { "punctures" };
                return Err(format!("[grid] follow = {k}, but there are {n} {what}").into());
            }
        }
    }
    if let Some(a) = &grid.adaptive {
        if a.puncture_points > 0 && initial_data.puncture_positions().is_empty() {
            return Err("[grid.adaptive] puncture_points needs punctures (initial_data kind = \"punctures\", or \"xcts\" with black holes)".into());
        }
        if a.settings.criterion == crate::mesh::refinement_tree::RefineCriterion::None && a.puncture_points == 0 {
            return Err("[grid.adaptive] criterion = \"none\" needs puncture_points (or nothing would be tagged)".into());
        }
    }
    if cowling && !initial_data.is_star() {
        return Err("[evolution] cowling applies to fluids (initial_data kind = \"tov\" or \"lorene\", or \"xcts\" with a star) only".into());
    }
    if let Some(a) = evolution.fluid_excision_lapse
        && !(0.0..1.0).contains(&a)
    {
        return Err(format!("[fluid] excision_lapse = {a}: use 0 (off) up to below 1 (0.2 is the usual choice)").into());
    }
    if initial_data.is_star() && grid.levels != 1 {
        if matches!(initial_data, InitialDataSpec::Xcts(_)) {
            return Err(format!("[grid] levels = {}: an XCTS star runs on one level (its solve is on one grid); kind = \"tov\" or \"stars\" run on refined levels", grid.levels).into());
        }
        if grid.adaptive.is_some() {
            return Err("[grid.adaptive]: adaptive refinement is not available with fluids; use fixed or moving boxes ([grid] follow, [grid.chains])".into());
        }
    }
    checks::courant(evolution.courant, 0.5)?;
    check_evolution(&evolution)?;
    // observers
    let mut observe = Vec::new();
    match root.get("observe") {
        None => {}
        Some(toml::Value::Array(a)) => {
            for (i, o) in a.iter().enumerate() {
                let sec = format!("observe {}", i + 1);
                let t = o.as_table().ok_or(format!("[[{sec}]] must be a table"))?;
                let kind = text(t, &sec, "kind", "")?;
                if reg.observer_entry(kind).is_none() {
                    let kinds = reg.observer_kinds();
                    return Err(format!("[[{sec}]] kind: '{kind}'{} (one of {})", crate::run::registry::suggestion(kind, kinds.iter().copied()), kinds.join(", ")).into());
                }
                let every = num(t, &sec, "every", Some(1.0))?;
                let keys = t.iter().filter(|(k, _)| k.as_str() != "kind" && k.as_str() != "every").map(|(k, v)| (k.clone(), v.clone())).collect();
                let o = ObserveSpec { kind: kind.to_string(), every, keys };
                reg.check_observer(&o, &sec)?;
                observe.push(o);
            }
        }
        Some(_) => return Err("observe must be [[observe]] tables".into()),
    }
    let rf = RunFile { grid, initial_data, gauge, evolution, device: DeviceSpec { kind: device, cards, memory }, observe, sections, puncture_solver_given: kind == "punctures" && id.contains_key("solver") };
    if let Some(e) = crate::run::cards::refusal(&rf) {
        return Err(e.into());
    }
    reg.check_pieces(&rf)?;
    Ok(rf)
}

/// The evolution's numbers that make no sense: `t_end` must be positive; `dissipation` (the Kreiss–Oliger factor ε
/// of ε/(64h)·Σ h⁶∂⁶) between 0 and 1. Negative ε amplifies the shortest waves instead of damping them; the usual
/// choices are 0.1 to 0.5, and at ε = 1 the shortest wave on the grid is already damped at a rate of 3/h. (Above
/// about 0.93/courant the fourth-order Runge–Kutta step itself is unstable for that wave, 0.84/courant with the
/// third-order one of refined fluids.)
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn check_evolution(e: &EvolutionSpec) -> crate::Result<()> {
    check_evolution_s(e).map_err(crate::Error::run_file)
}

fn check_evolution_s(e: &EvolutionSpec) -> Result<(), String> {
    checks::t_end(e.t_end)?;
    if !(0.0..=1.0).contains(&e.dissipation) {
        return Err(format!(
            "[evolution] dissipation = {}: use 0 ≤ dissipation ≤ 1 (the Kreiss–Oliger factor; 0.1 to 0.5 is usual: below 0 it amplifies the shortest waves, above 1 it damps resolved ones strongly, and above about {:.2} with courant = {} the time step itself is unstable)",
            e.dissipation,
            checks::unstable_dissipation(e.courant),
            e.courant
        ));
    }
    Ok(())
}

/// Whether `text` is a run file of this reader's formats, 3 or 2 (so callers can dispatch another format to an extension's
/// reader).
pub fn is_run_file(text_in: &str) -> bool {
    matches!(format_of(text_in), Some(2 | 3))
}

/// Use [`is_run_file`] (which also accepts format 3).
#[deprecated(since = "0.10.0", note = "use is_run_file: format 3 and format 2")]
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn is_format_2(text_in: &str) -> bool {
    is_run_file(text_in)
}

#[cfg(test)]
mod tests {
    use super::*;

    const EXAMPLE: &str = r#"
format = 2
[grid]
spacing = 0.5
points = 49
levels = 3
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
mass = 0.5
position = [0.0, 0.0, 1.0]
[[initial_data.puncture]]
mass = 0.5
position = [0.0, 0.0, -1.0]
[gauge]
initial_lapse = "pre-collapsed"
[evolution]
t_end = 60.0
[[observe]]
kind = "horizon"
every = 1.0
level = 3
[[observe]]
kind = "psi4"
radius = 9.0
"#;

    /// `[device] ram_expansion = "auto"` and `memory_budget_gb` (roadmap 0.10): parsed, checked, and left out of the
    /// checkpoint identity and of `EvolutionSpec`'s `Debug` (the results are the same either way, so a run may resume
    /// with or without them).
    #[test]
    fn ram_expansion_keys() {
        let f3 = upgrade::upgrade_2_to_3(EXAMPLE).unwrap().text;
        let with = |keys: &str| parse(&format!("{f3}\n[device]\n{keys}\n"));
        let r = with("kind = \"gpu\"\nram_expansion = \"auto\"\nmemory_budget_gb = 1.5").unwrap();
        assert_eq!(r.device.memory, crate::run::residency::GpuMemory { ram_expansion: true, budget: Some(1_500_000_000) });
        let plain = with("kind = \"gpu\"").unwrap();
        assert_eq!(plain.device.memory, Default::default());
        assert_eq!(format!("{:?}", r.evolution), format!("{:?}", plain.evolution));
        assert_eq!(crate::run::checkpoint::identity::Identity::without_inputs(&r), crate::run::checkpoint::identity::Identity::without_inputs(&plain));
        assert_eq!(with("kind = \"gpu\"\nram_expansion = false").unwrap().device.memory, Default::default());
        assert!(with("kind = \"gpu\"\nram_expansion = true").unwrap_err().contains("ram_expansion: \"auto\""));
        assert!(with("ram_expansion = \"auto\"").unwrap_err().contains("needs kind = \"gpu\""));
        assert!(with("kind = \"gpu\"\nmemory_budget_gb = 2").unwrap_err().contains("needs ram_expansion"));
        assert!(with("kind = \"gpu\"\nram_expansion = \"auto\"\nmemory_budget_gb = 0").unwrap_err().contains("positive"));
        // the key's former name is refused with the new one
        for old in ["kind = \"gpu\"\nout_of_core = \"auto\"", "out_of_core = false"] {
            let e = with(old).unwrap_err().to_string();
            assert!(e.contains("[device] out_of_core is now called ram_expansion"), "{e}");
        }
    }

    /// `[device] gpus` and `block_points` change neither the checkpoint identities (v1 and v2) nor `EvolutionSpec`'s `Debug`.
    #[test]
    fn cards_are_not_part_of_the_identity() {
        let f3 = upgrade::upgrade_2_to_3(EXAMPLE).unwrap().text;
        let with = |keys: &str| parse(&format!("{f3}\n[device]\nkind = \"gpu\"\n{keys}\n")).unwrap();
        let (plain, two) = (with(""), with("gpus = 2\nblock_points = 16\nmachine = \"a.toml\""));
        assert!(plain.device.cards.first_card_only() && !two.device.cards.first_card_only());
        assert_eq!(format!("{:?}", plain.evolution), format!("{:?}", two.evolution));
        assert_eq!(crate::run::checkpoint::identity::Identity::without_inputs(&plain), crate::run::checkpoint::identity::Identity::without_inputs(&two));
        assert_eq!(crate::run::checkpoint::identity_v1::forms(&plain), crate::run::checkpoint::identity_v1::forms(&two));
    }

    /// `[checkpoint] keep_last`: parsed (default false), checked, and left out of the checkpoint identities (v1 and
    /// v2) and of `EvolutionSpec`'s `Debug`: a key at its default, or given at all, changes no identity.
    #[test]
    fn keep_last_checkpoint() {
        let f3 = upgrade::upgrade_2_to_3(EXAMPLE).unwrap().text;
        let with = |keys: &str| parse(&format!("{f3}\n[checkpoint]\n{keys}\n"));
        let plain = parse(&f3).unwrap();
        assert!(!plain.evolution.keep_last_checkpoint);
        assert!(!with("").unwrap().evolution.keep_last_checkpoint);
        assert!(!with("keep_last = false").unwrap().evolution.keep_last_checkpoint);
        let kept = with("keep_last = true").unwrap();
        assert!(kept.evolution.keep_last_checkpoint);
        assert_eq!(format!("{kept:?}"), format!("{plain:?}"));
        assert_eq!(crate::run::checkpoint::identity::Identity::without_inputs(&kept), crate::run::checkpoint::identity::Identity::without_inputs(&plain));
        assert_eq!(crate::run::checkpoint::identity_v1::forms(&kept), crate::run::checkpoint::identity_v1::forms(&plain));
        assert!(with("keep_last = 1").unwrap_err().contains("keep_last: true or false"));
        assert!(with("keep = true").unwrap_err().contains("unknown key 'keep'"));
        assert!(parse(&format!("checkpoint = true\n{f3}")).unwrap_err().contains("[checkpoint] must be a table"));
    }

    #[test]
    fn parses_the_example() {
        let r = parse(EXAMPLE).unwrap();
        assert_eq!(r.grid.levels, 3);
        assert!(!r.grid.periodic);
        match &r.initial_data {
            InitialDataSpec::Punctures(p, solver) => {
                assert_eq!(*solver, PunctureSolver::FiniteDifference);
                assert_eq!(p.len(), 2);
                assert_eq!(p[1].position, [0.0, 0.0, -1.0]);
                assert_eq!(p[0].momentum, [0.0; 3]);
            }
            other => panic!("{other:?}"),
        }
        assert!(r.gauge.pre_collapsed_lapse && r.gauge.params == crate::spacetime::z4c::Z4cParams::default());
        assert_eq!(r.evolution.courant, 0.25);
        assert_eq!(r.observe.len(), 2);
        assert_eq!(r.observe[1].every, 1.0);
        assert_eq!(r.observe[0].keys.get("level").and_then(|v| v.as_integer()), Some(3));
        assert!(is_run_file(EXAMPLE));
    }

    /// Values that make no sense are refused when the file is read (review 5.4): t_end ≤ 0, every ≤ 0, dissipation
    /// outside [0, 1]; the limits themselves are accepted.
    #[test]
    fn nonsense_values_are_refused() {
        let bad = |from: &str, to: &str| parse(&EXAMPLE.replacen(from, to, 1)).unwrap_err();
        assert!(bad("t_end = 60.0", "t_end = -5.0").contains("t_end = -5"));
        assert!(bad("t_end = 60.0", "t_end = 0.0").contains("must end at a positive time"));
        assert!(bad("every = 1.0", "every = -1.0").contains("every = -1: the time between outputs must be positive"));
        assert!(bad("t_end = 60.0", "t_end = 60.0\ndissipation = 50.0").contains("use 0 ≤ dissipation ≤ 1"));
        assert!(bad("t_end = 60.0", "t_end = 60.0\ndissipation = -0.1").contains("dissipation = -0.1"));
        for d in ["0.0", "1.0", "0.5"] {
            parse(&EXAMPLE.replacen("t_end = 60.0", &format!("t_end = 60.0\ndissipation = {d}"), 1)).unwrap();
        }
    }

    /// `[evolution] dissipation_shift_weight` (arXiv:2612.25040): off (0) when not given, a number or "8/3", in
    /// [0, 10]; it goes to the gauge parameters' `ko_shift_weight`, which every right-hand side receives, and the
    /// checkpoint identities of a file without it are unchanged.
    #[test]
    fn dissipation_shift_weight_is_read() {
        let with = |v: &str| parse(&EXAMPLE.replacen("t_end = 60.0", &format!("t_end = 60.0\ndissipation_shift_weight = {v}"), 1));
        let base = parse(EXAMPLE).unwrap();
        assert_eq!(base.gauge.params.ko_shift_weight, 0.0);
        assert!(!crate::run::checkpoint::identity_v1::run_file(&base).contains("ko_shift_weight"));
        assert!(!crate::run::checkpoint::identity::numerics(&base).contains("shift_weight"));
        assert_eq!(with("\"8/3\"").unwrap().gauge.params.ko_shift_weight, 8.0 / 3.0);
        assert_eq!(with("2").unwrap().gauge.params.ko_shift_weight, 2.0);
        assert_eq!(with("0.0").unwrap(), base);
        let r = with("1.5").unwrap();
        assert!(format!("{:?}", r).contains("ko_shift_weight: 1.5"));
        assert!(with("-1.0").unwrap_err().contains("use 0 ≤ dissipation_shift_weight ≤ 10"));
        assert!(with("\"third\"").unwrap_err().contains("a number, or \"8/3\""));
    }

    /// `[evolution.damping] divide_by_lapse`: off when not given; a file without it keeps its checkpoint identities, one with
    /// it has others; refused by name with BSSN, with kappa1 = 0, and when it is not true or false.
    #[test]
    fn damping_divided_by_the_lapse_is_read() {
        let v3 = upgrade::upgrade_2_to_3(EXAMPLE).unwrap().text;
        let with = |formulation: &str, keys: &str| {
            let mut t: toml::Table = v3.parse().unwrap();
            let ev = t["evolution"].as_table_mut().unwrap();
            ev.insert("formulation".into(), formulation.into());
            ev.insert("damping".into(), toml::Value::Table(keys.parse().unwrap()));
            parse(&t.to_string())
        };
        let base = with("z4c", "kappa1 = 0.05").unwrap();
        assert!(!base.gauge.params.damping.divide_by_lapse && !format!("{base:?}").contains("divide_by_lapse"));
        assert_eq!(with("z4c", "kappa1 = 0.05\ndivide_by_lapse = false").unwrap(), base);
        use crate::run::checkpoint::{identity, identity_v1};
        for f in ["z4c", "ccz4", "z4cc"] {
            let (off, on) = (with(f, "kappa1 = 0.05").unwrap(), with(f, "kappa1 = 0.05\ndivide_by_lapse = true").unwrap());
            assert!(on.gauge.params.damping.divide_by_lapse && on.gauge.params.damping.kappa1 == 0.05);
            assert_eq!(identity::numerics(&on), identity::numerics(&off).replace("kappa2 = 0.0\n", "kappa2 = 0.0\ndivide_by_lapse = true\n"));
            assert_ne!(identity_v1::run_file(&on), identity_v1::run_file(&off));
            let (on, off) = (identity::Identity::without_inputs(&on), identity::Identity::without_inputs(&off));
            for e in [on.may_resume(&off).unwrap_err(), off.may_resume(&on).unwrap_err()] {
                assert!(e.contains("the numerics differ (") && e.contains(" divide_by_lapse)") && !e.contains("kappa") && !e.contains("eta"), "{e}");
            }
            on.may_branch(&off).unwrap();
        }
        assert!(with("bssn", "divide_by_lapse = true").unwrap_err().contains("[evolution.damping] divide_by_lapse: BSSN"));
        assert!(with("z4c", "kappa1 = 0.0\ndivide_by_lapse = true").unwrap_err().contains("divide_by_lapse has no effect with kappa1 = 0"));
        assert!(with("z4c", "divide_by_lapse = 1").unwrap_err().contains("divide_by_lapse: true or false"));
    }

    /// `[evolution] outer_edge`: the interior's rate when not given; a file without it, or with the default, keeps its checkpoint
    /// identities; "sommerfeld" has others, and does not resume the default's checkpoints nor the other way round.
    #[test]
    fn the_outer_edge_is_read() {
        use crate::run::checkpoint::{identity, identity_v1};
        use crate::spacetime::z4c_grid::OuterEdge;
        let with = |v: &str| parse(&EXAMPLE.replacen("t_end = 60.0", &format!("t_end = 60.0\n{v}"), 1));
        let base = parse(EXAMPLE).unwrap();
        assert_eq!((base.evolution.outer_edge, base.evolution.outer_edge.radpower()), (OuterEdge::InteriorRate, Some(1.0)));
        assert!([format!("{base:?}"), identity::numerics(&base), identity::state(&base), identity_v1::run_file(&base)].iter().all(|t| !t.contains("outer_edge")));
        assert_eq!(with("outer_edge = \"interior-rate\"").unwrap(), base);
        let on = with("outer_edge = \"sommerfeld\"").unwrap();
        assert_eq!((on.evolution.outer_edge, on.evolution.outer_edge.radpower()), (OuterEdge::Sommerfeld, None));
        assert_eq!(identity::numerics(&on).replace("outer_edge = \"sommerfeld\"\n", ""), identity::numerics(&base));
        assert_eq!(identity::state(&on), identity::state(&base));
        assert_eq!(identity_v1::run_file(&on).replace(", outer_edge: Sommerfeld", ""), identity_v1::run_file(&base));
        assert_ne!(identity_v1::run_file(&on), identity_v1::run_file(&base));
        let (on, off) = (identity::Identity::without_inputs(&on), identity::Identity::without_inputs(&base));
        for e in [on.may_resume(&off).unwrap_err(), off.may_resume(&on).unwrap_err()] {
            assert!(e.contains("the numerics differ (") && e.contains("outer_edge"), "{e}");
        }
        on.may_branch(&off).unwrap();
        for wrong in ["outer_edge = \"radiative\"", "outer_edge = \"Sommerfeld\"", "outer_edge = 1.0", "outer_edge = false"] {
            assert!(with(wrong).unwrap_err().contains("[evolution] outer_edge"), "{wrong}");
        }
    }

    /// `[evolution] join_order`: 4 when not given; a file without it, or with 4, keeps its checkpoint identities; 6 has others, does not
    /// resume the default's checkpoints nor the other way round, and may branch from them.
    #[test]
    fn the_join_order_is_read() {
        use crate::mesh::join::JoinOrder;
        use crate::run::checkpoint::{identity, identity_v1};
        let with = |v: &str| parse(&EXAMPLE.replacen("t_end = 60.0", &format!("t_end = 60.0\n{v}"), 1));
        let base = parse(EXAMPLE).unwrap();
        assert_eq!(base.evolution.join_order, JoinOrder::Four);
        assert!([format!("{base:?}"), identity::numerics(&base), identity::state(&base), identity_v1::run_file(&base)].iter().all(|t| !t.contains("join_order")));
        assert_eq!(with("join_order = 4").unwrap(), base);
        let on = with("join_order = 6").unwrap();
        assert_eq!(on.evolution.join_order, JoinOrder::Six);
        assert_eq!(identity::numerics(&on).replace("join_order = 6\n", ""), identity::numerics(&base));
        assert_eq!(identity::state(&on), identity::state(&base));
        assert_eq!(identity_v1::run_file(&on).replace(", join_order: Six", ""), identity_v1::run_file(&base));
        assert_ne!(identity_v1::run_file(&on), identity_v1::run_file(&base));
        let (on, off) = (identity::Identity::without_inputs(&on), identity::Identity::without_inputs(&base));
        for e in [on.may_resume(&off).unwrap_err(), off.may_resume(&on).unwrap_err()] {
            assert!(e.contains("the numerics differ (") && e.contains("join_order"), "{e}");
        }
        on.may_branch(&off).unwrap();
        for wrong in ["join_order = 5", "join_order = 6.0", "join_order = \"6\"", "join_order = true"] {
            assert!(with(wrong).unwrap_err().contains("[evolution] join_order"), "{wrong}");
        }
    }

    /// `[evolution] ricci_gamma`: the evolved one when not given; a file without it, or with the default, keeps its checkpoint
    /// identities; "from-metric" has others; refused by name with every formulation but Z4c.
    #[test]
    fn the_gamma_of_the_ricci_tensor_is_read() {
        use crate::run::checkpoint::{identity, identity_v1};
        use crate::spacetime::z4c::RicciGamma;
        let v3 = upgrade::upgrade_2_to_3(EXAMPLE).unwrap().text;
        let with = |formulation: &str, value: Option<toml::Value>| {
            let mut t: toml::Table = v3.parse().unwrap();
            let ev = t["evolution"].as_table_mut().unwrap();
            ev.insert("formulation".into(), formulation.into());
            value.map(|v| ev.insert("ricci_gamma".into(), v));
            parse(&t.to_string())
        };
        let base = with("z4c", None).unwrap();
        assert!(base.gauge.params.ricci_gamma == RicciGamma::Evolved && !format!("{base:?}").contains("ricci_gamma"));
        assert_eq!(with("z4c", Some("evolved".into())).unwrap(), base);
        let on = with("z4c", Some("from-metric".into())).unwrap();
        assert_eq!(on.gauge.params.ricci_gamma, RicciGamma::FromMetric);
        assert!(!identity::numerics(&base).contains("ricci_gamma") && !identity_v1::run_file(&base).contains("ricci_gamma"));
        assert_eq!(identity::numerics(&on).replace("ricci_gamma = \"from-metric\"\n", ""), identity::numerics(&base));
        assert_ne!(identity_v1::run_file(&on), identity_v1::run_file(&base));
        let (on, off) = (identity::Identity::without_inputs(&on), identity::Identity::without_inputs(&base));
        for e in [on.may_resume(&off).unwrap_err(), off.may_resume(&on).unwrap_err()] {
            assert!(e.contains("the numerics differ (") && e.contains("ricci_gamma"), "{e}");
        }
        on.may_branch(&off).unwrap();
        for f in ["bssn", "ccz4", "z4cc"] {
            for v in ["evolved", "from-metric"] {
                let e = with(f, Some(v.into())).unwrap_err();
                assert!(e.contains("[evolution] ricci_gamma is a choice of formulation = \"z4c\" only"), "{f}: {e}");
            }
        }
        for v in [toml::Value::from("metric"), true.into()] {
            assert!(with("z4c", Some(v)).unwrap_err().contains("ricci_gamma: \"evolved\" or \"from-metric\""));
        }
    }

    #[test]
    fn errors_name_the_section() {
        let bad = |from: &str, to: &str| parse(&EXAMPLE.replacen(from, to, 1)).unwrap_err();
        assert!(bad("points = 49", "points = 50").contains("[grid] points = 50"));
        assert!(bad("t_end = 60.0", "t_end = 60.0\nfoo = 1").contains("[evolution]: unknown key 'foo'"));
        assert!(bad("kind = \"horizon\"", "kind = \"hrizon\"").contains("[[observe 1]] kind"));
        assert!(bad("mass = 0.5", "mass = -0.5").contains("[initial_data.puncture 1] mass"));
        assert!(bad("[gauge]", "[gauge]\nlapse = \"maximal\"").contains("[gauge] lapse"));
        assert!(parse("format = 1").unwrap_err().contains("format 2"));
        assert!(bad("kind = \"punctures\"", "kind = \"punctures\"\nsolver = \"multigrid\"").contains("[initial_data] solver"));
        assert!(bad("kind = \"punctures\"", "kind = \"punctures\"\nn_a = 30").contains("spectral\" only"));
        assert!(bad("kind = \"punctures\"", "kind = \"punctures\"\nsolver = \"spectral\"\nn_b = 2").contains("n_b = 2"));
    }

    /// The solver of a file that names none: spectral for one or two punctures with a momentum or a spin, finite differences for three or
    /// more; holes at rest need no solve and keep their identity. Either can be named.
    #[test]
    fn the_puncture_solver_follows_the_data() {
        let spectral = PunctureSolver::Spectral(crate::initial_data::two_punctures::SpectralResolution::default());
        let of = |t: &str| match parse(t).unwrap() {
            RunFile { initial_data: InitialDataSpec::Punctures(_, s), puncture_solver_given, .. } => (s, puncture_solver_given),
            other => panic!("{other:?}"),
        };
        let moving = EXAMPLE.replacen("mass = 0.5", "mass = 0.5\nmomentum = [0.0, 0.1, 0.0]", 1);
        let spinning = EXAMPLE.replacen("mass = 0.5", "mass = 0.5\nspin = [0.0, 0.0, 0.1]", 1);
        let third = |t: &str| t.replacen("[gauge]", "[[initial_data.puncture]]\nmass = 0.5\nposition = [3.0, 0.03, 0.03]\n[gauge]", 1);
        let named = |t: &str, s: &str| t.replacen("kind = \"punctures\"", &format!("kind = \"punctures\"\nsolver = \"{s}\""), 1);
        assert_eq!(of(EXAMPLE), (PunctureSolver::FiniteDifference, false));
        assert_eq!(of(&moving), (spectral, false));
        assert_eq!(of(&spinning), (spectral, false));
        assert_eq!(of(&third(&moving)), (PunctureSolver::FiniteDifference, false));
        assert_eq!(of(&named(&moving, "finite-difference")), (PunctureSolver::FiniteDifference, true));
        assert_eq!(of(&named(EXAMPLE, "spectral")), (spectral, true));
        // the resolution keys need no name where spectral is the default
        let n_a = |t: &str| t.replacen("kind = \"punctures\"", "kind = \"punctures\"\nn_a = 30", 1);
        assert!(matches!(of(&n_a(&moving)), (PunctureSolver::Spectral(r), false) if r.n_a == 30));
        assert!(parse(&n_a(&third(&moving))).unwrap_err().contains("spectral\" only"));
    }

    /// `solver = "spectral"` with its resolution keys (defaults where omitted); the default solver keeps
    /// the checkpoint identity of runs from before 2l.
    #[test]
    fn spectral_puncture_solver() {
        let fd = parse(EXAMPLE).unwrap();
        let id = format!("{:?}", fd.initial_data);
        assert!(id.starts_with("Punctures([PunctureSpec {") && id.ends_with("}])"), "{id}");
        let r = parse(&EXAMPLE.replacen("kind = \"punctures\"", "kind = \"punctures\"\nsolver = \"spectral\"\nn_a = 30\nn_phi = 12", 1)).unwrap();
        assert!(format!("{:?}", r.initial_data).ends_with("}], Spectral(SpectralResolution { n_a: 30, n_b: 40, n_phi: 12 }))"));
        let d = crate::initial_data::two_punctures::SpectralResolution::default();
        match r.initial_data {
            InitialDataSpec::Punctures(_, PunctureSolver::Spectral(res)) => {
                assert_eq!(res, crate::initial_data::two_punctures::SpectralResolution { n_a: 30, n_b: d.n_b, n_phi: 12 });
            }
            other => panic!("{other:?}"),
        }
    }

    /// `[fluid] excision_lapse` (and its older name `[evolution] fluid_excision_lapse`, 0.7): absent by default (the
    /// runner uses fluid3d::DEFAULT_EXCISION_LAPSE) and then not part of the checkpoint identity, so checkpoints of
    /// earlier runs stay valid; both names give the same run; for fluids only, in [0, 1).
    #[test]
    fn fluid_excision_lapse() {
        let star = "format = 2\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\n[evolution]\nt_end = 1.0\n";
        let r = parse(star).unwrap();
        assert_eq!(r.evolution.fluid_excision_lapse, None);
        assert_eq!(format!("{:?}", r.evolution), "EvolutionSpec { t_end: 1.0, courant: 0.25, dissipation: 0.1, cowling: false }");
        // a format-2 file has the note that it is read as its upgrade; format 3 none
        assert_eq!(notes(star).len(), 1);
        assert!(notes(star)[0].contains("roemer upgrade"));
        assert!(notes(&star.replace("format = 2", "format = 3")).is_empty());
        let r = parse(&format!("{star}[fluid]\nexcision_lapse = 0.1\n")).unwrap();
        assert_eq!(r.evolution.fluid_excision_lapse, Some(0.1));
        assert!(format!("{:?}", r.evolution).ends_with("fluid_excision_lapse: 0.1 }"));
        let old = format!("{star}fluid_excision_lapse = 0.1\n");
        assert_eq!(format!("{:?}", parse(&old).unwrap()), format!("{r:?}"));
        // format 3 has the key in [fluid] only
        let e = parse(&old.replace("format = 2", "format = 3")).unwrap_err();
        assert!(e.contains("unknown key 'fluid_excision_lapse'") && e.contains("[fluid] excision_lapse"), "{e}");
        assert_eq!(parse(&format!("{star}[fluid]\nexcision_lapse = 0\n")).unwrap().evolution.fluid_excision_lapse, Some(0.0));
        assert!(parse(&format!("{star}[fluid]\nexcision_lapse = 1.5\n")).unwrap_err().contains("excision_lapse = 1.5"));
        assert!(parse(&format!("{star}fluid_excision_lapse = 0.2\n[fluid]\nexcision_lapse = 0.2\n")).unwrap_err().contains("format 3 has it as [fluid] excision_lapse"));
        assert!(parse(&EXAMPLE.replacen("t_end = 60.0", "t_end = 60.0\nfluid_excision_lapse = 0.2", 1)).unwrap_err().contains("applies to fluids"));
        assert!(parse(&format!("{EXAMPLE}[fluid]\nexcision_lapse = 0.2\n")).unwrap_err().contains("applies to fluids"));
    }

    /// The equation of state of stars (roadmap 5e), `[fluid] eos` and `gamma_th`: absent, the polytrope as before 0.9
    /// (and the checkpoint identity unchanged); `eos = "sly"` with `gamma_th`, or explicit pieces in `[fluid.eos]`, for
    /// `tov`, `stars` and the XCTS star; k and gamma are refused alongside, gamma_th without a piecewise eos, and an
    /// eos with LORENE data.
    #[test]
    fn star_equation_of_state() {
        let star = "format = 2\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\n[evolution]\nt_end = 1.0\n";
        let r = parse(star).unwrap();
        assert_eq!(format!("{:?}", r.initial_data), "Tov { k: 100.0, gamma: 2.0, rho_c: 0.00128, rho_atm: 1e-10, pressure_factor: 1.0, velocity: 0.0 }");
        assert_eq!(r.initial_data.fluid_eos(), Some(crate::hydro::eos::Eos::GammaLaw(crate::hydro::eos::GammaLaw { gamma: 2.0 })));
        assert_eq!(parse(&format!("{star}[fluid]\neos = \"polytrope\"\n")).unwrap(), r);
        let sly = parse(&format!("{}[fluid]\neos = \"sly\"\ngamma_th = 1.8\n", star.replace("1.28e-3", "1.45e-3"))).unwrap();
        match &sly.initial_data {
            InitialDataSpec::Tov { eos: Some(e), .. } => {
                assert_eq!((e.name.as_str(), e.gamma_th), ("sly", 1.8))
            }
            other => panic!("{other:?}"),
        }
        assert!(format!("{:?}", sly.initial_data).contains("eos: EosSpec { name: \"sly\""));
        let d = crate::run::runner::describe(&sly);
        assert!(d.contains("equation of state: piecewise polytrope with 7 piece(s)") && d.contains("Gamma_th = 1.8"), "{d}");
        let pieces = parse(&format!("{star}[fluid.eos]\nkind = \"piecewise\"\nk0 = 100.0\ngammas = [2.0, 2.5]\ndensities = [1e-3]\n")).unwrap();
        match pieces.initial_data.fluid_eos() {
            Some(crate::hydro::eos::Eos::Hybrid(h)) => {
                assert_eq!((h.cold.n, h.gamma_th, h.cold.k[0]), (2, 1.75, 100.0))
            }
            other => panic!("{other:?}"),
        }
        // the inline form is the same table
        assert_eq!(parse(&format!("{star}[fluid]\neos = {{ kind = \"piecewise\", k0 = 100.0, gammas = [2.0, 2.5], densities = [1e-3] }}\n")).unwrap(), pieces);
        for (bad, msg) in [
            ("[fluid]\neos = \"nonesuch\"", "unknown equation of state 'nonesuch'"),
            ("[fluid]\ngamma_th = 1.75", "gamma_th applies to a piecewise-polytropic eos only"),
            ("[fluid]\neos = \"sly\"\ngamma_th = 0.9", "gamma_th = 0.9"),
            ("[fluid]\neos = 2", "eos must be a name"),
            ("[fluid.eos]\nk0 = 100.0\ngammas = [2.0]", "kind is required"),
            ("[fluid.eos]\nkind = \"tabular\"", "kind = \"tabular\""),
            ("[fluid.eos]\nkind = \"piecewise\"\nk0 = 100.0\ngammas = [2.0]\ntable = \"x.h5\"", "unknown key 'table'"),
            ("[fluid.eos]\nkind = \"piecewise\"\nk0 = 100.0\ngammas = [2.0, 2.5]\ndensities = []", "one dividing density fewer"),
            ("[fluid]\ncolour = 1", "unknown key 'colour'"),
        ] {
            let e = parse(&format!("{star}{bad}\n")).unwrap_err();
            assert!(e.contains(msg), "{bad}: {e}");
        }
        let e = parse(&format!("{}[fluid]\neos = \"sly\"\n", star.replace("rho_c", "k = 100.0\nrho_c"))).unwrap_err();
        assert!(e.contains("[initial_data] k describes the single polytrope: leave it out with [fluid] eos = \"sly\""), "{e}");
        let stars = "format = 2\n[grid]\nspacing = 0.5\npoints = 41\nlevels = 2\n[initial_data]\nkind = \"stars\"\n[[initial_data.star]]\nrho_c = 1.4e-3\n[evolution]\nt_end = 1.0\n[fluid]\neos = \"apr4\"\n";
        assert!(matches!(parse(stars).unwrap().initial_data.fluid_eos(), Some(crate::hydro::eos::Eos::Hybrid(_))));
        assert!(parse(&stars.replace("rho_c = 1.4e-3", "rho_c = 1.4e-3\nk = 100.0")).unwrap_err().contains("k describes the single polytrope"));
        assert!(parse(&stars.replace("kind = \"stars\"", "kind = \"stars\"\ngamma = 2.0")).unwrap_err().contains("gamma describes the single polytrope"));
        let xcts = "format = 2\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"xcts\"\n[initial_data.star]\nrho_c = 1.45e-3\n[evolution]\nt_end = 1.0\n";
        let x = parse(&format!("{xcts}[fluid]\neos = \"sly\"\n")).unwrap();
        assert!(matches!(x.initial_data.fluid_eos(), Some(crate::hydro::eos::Eos::Hybrid(_))));
        let plain = parse(xcts).unwrap();
        assert!(format!("{:?}", plain.initial_data).contains("star: Some(XctsStarSpec { k: 100.0, gamma: 2.0, rho_c: 0.00145, rho_atm: 1e-10 })"), "{:?}", plain.initial_data);
        let lorene = "format = 2\n[grid]\nspacing = 1.0\npoints = 61\n[evolution]\nt_end = 1.0\n[initial_data]\nkind = \"lorene\"\nfile = \"b\"\n";
        assert!(parse(&format!("{lorene}[fluid]\neos = \"sly\"\n")).unwrap_err().contains("leave eos out"));
        assert!(parse(&format!("{lorene}[fluid]\nreconstruction = \"wenoz\"\n")).is_ok());
    }

    /// `kind = "lorene"`: its keys, defaults and refusals.
    #[test]
    fn lorene_initial_data() {
        let base = "format = 2\n[grid]\nspacing = 1.0\npoints = 61\n[evolution]\nt_end = 1.0\n[initial_data]\nkind = \"lorene\"\n";
        let rf = parse(&format!("{base}file = \"bns.values\"\n")).unwrap();
        assert_eq!(rf.initial_data, InitialDataSpec::Lorene(LoreneSpec { file: "bns.values".into(), rho_atm: 1e-10, gauge_from_data: true, star_centres: Vec::new(), fuka: None }));
        assert!(rf.initial_data.is_star());
        let rf = parse(&format!("{base}file = \"b\"\nrho_atm = 1e-9\ninitial_gauge = \"standard\"\n")).unwrap();
        assert!(matches!(rf.initial_data, InitialDataSpec::Lorene(LoreneSpec { rho_atm: 1e-9, gauge_from_data: false, .. })));
        assert!(parse(base).unwrap_err().contains("needs file"));
        assert!(parse(&format!("{base}file = \"b\"\ninitial_gauge = \"xcts\"\n")).unwrap_err().contains("initial_gauge"));
        assert!(parse(&format!("{base}file = \"b\"\nk = 100.0\n")).unwrap_err().contains("unknown key 'k'"));
        assert!(parse(&base.replace("t_end = 1.0", "t_end = 1.0\ncowling = true").replace("kind = \"lorene\"\n", "kind = \"lorene\"\nfile = \"b\"\n")).is_ok());
        // the stars' centres: two, each a position; they are the stars' positions for the layout
        let two = format!("{base}file = \"b\"\n[[initial_data.star_centre]]\nposition = [-15.0, 0.0, 0.0]\n[[initial_data.star_centre]]\nposition = [15.0, 0.5, 0.0]\n");
        let rf = parse(&two).unwrap();
        assert_eq!(rf.initial_data.star_positions(), vec![[-15.0, 0.0, 0.0], [15.0, 0.5, 0.0]]);
        assert_eq!(rf.initial_data.follow_positions().len(), 2);
        let one = format!("{base}file = \"b\"\n[[initial_data.star_centre]]\nposition = [-15.0, 0.0, 0.0]\n");
        assert!(parse(&one).unwrap_err().contains("two stars"));
        assert!(parse(&two.replacen("position", "centre", 1)).unwrap_err().contains("unknown key 'centre'"));
    }

    /// The Gamma driver's damping η times the coarsest step must stay at or below 2 (explicit Runge–Kutta on the stiff
    /// term −η β^i): η = 2 with Δt = 6 is refused, η = 0.3 accepted, and a frozen or harmonic shift is not checked.
    #[test]
    fn gamma_driver_damping_must_be_stable_on_the_coarsest_level() {
        let base = "format = 2\n[grid]\nspacing = 24.0\npoints = 21\n[initial_data]\nkind = \"flat\"\n[evolution]\nt_end = 1.0\n";
        let e = parse(base).unwrap_err();
        assert!(e.contains("η·Δt = 12.00") && e.contains("eta ≤ 0.333"), "{e}");
        assert!(parse(&format!("{base}[gauge]\neta = 0.3\n")).is_ok());
        assert!(parse(&format!("{base}[gauge]\nshift = \"frozen\"\n")).is_ok());
        assert!(parse(&base.replace("spacing = 24.0", "spacing = 4.0")).is_ok());
    }

    /// `[fluid] reconstruction`, `riemann`, `positivity` (roadmap 5d): the default scheme when absent (and then not
    /// in the checkpoint identity, so earlier runs' checkpoints stay valid); the names parsed, others rejected;
    /// fluids only.
    #[test]
    fn fluid_scheme_keys() {
        use crate::hydro::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
        let star = "format = 2\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\n[evolution]\nt_end = 1.0\n[fluid]\n";
        let r = parse(star).unwrap();
        assert!(r.evolution.fluid_scheme.is_default());
        assert!(!format!("{:?}", r.evolution).contains("fluid_scheme"));
        let r = parse(&format!("{star}reconstruction = \"wenoz\"\nriemann = \"hllc\"\npositivity = true\n")).unwrap();
        assert_eq!(r.evolution.fluid_scheme, FluidScheme { reconstruction: Reconstruction::WenoZ, riemann: Riemann::Hllc, positivity: true });
        assert!(format!("{:?}", r.evolution).contains("fluid_scheme: FluidScheme { reconstruction: WenoZ, riemann: Hllc, positivity: true }"));
        for (k, rec) in [("mc", Reconstruction::Mc), ("ppm", Reconstruction::Ppm), ("mp5", Reconstruction::Mp5)] {
            assert_eq!(parse(&format!("{star}reconstruction = \"{k}\"\n")).unwrap().evolution.fluid_scheme.reconstruction, rec);
        }
        // naming the default explicitly is the default (the same checkpoint identity)
        let r = parse(&format!("{star}reconstruction = \"mc\"\nriemann = \"hlle\"\npositivity = false\n")).unwrap();
        assert!(!format!("{:?}", r.evolution).contains("fluid_scheme"));
        assert!(parse(&format!("{star}reconstruction = \"weno7\"\n")).unwrap_err().contains("[fluid] reconstruction"));
        assert!(parse(&format!("{star}riemann = \"roe\"\n")).unwrap_err().contains("[fluid] riemann"));
        assert!(parse(&format!("{star}positivity = 1\n")).unwrap_err().contains("[fluid] positivity"));
        // the 0.9 release candidate's names under [evolution] are gone (never released)
        assert!(parse(&star.replace("[fluid]\n", "fluid_riemann = \"hllc\"\n")).unwrap_err().contains("unknown key 'fluid_riemann'"));
        assert!(parse(&format!("{EXAMPLE}[fluid]\nriemann = \"hllc\"\n")).unwrap_err().contains("applies to fluids"));
    }

    /// `[fluid]` (roadmap 0.10): `mhd = true` with its keys parses into the magnetic field's spec (printed in the
    /// checkpoint identity only when given, on the processor and the GPU); wrong values, keys without `mhd = true`, HLLC
    /// and non-fluid runs are refused.
    #[test]
    fn fluid_section_with_the_magnetic_field() {
        let star = "format = 2\n[grid]\nspacing = 1.0\npoints = 25\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\n[evolution]\nt_end = 1.0\n";
        assert!(parse(star).unwrap().evolution.mhd.is_none());
        assert!(!format!("{:?}", parse(star).unwrap().evolution).contains("mhd"));
        let r = parse(&format!("{star}[fluid]\nmhd = true\nb_max = 1e-4\nn_s = 1\np_cut = 0.4\nxi = 3.0\n")).unwrap();
        let m = r.evolution.mhd.unwrap();
        assert_eq!((m.field.b_max, m.field.a_b, m.field.n_s, m.field.p_cut, m.xi), (Some(1e-4), None, 1.0, 0.4, Some(3.0)));
        let d = parse(&format!("{star}[fluid]\nmhd = true\n")).unwrap().evolution.mhd.unwrap();
        assert_eq!((d.field.a_b, d.field.b_max, d.field.n_s, d.field.p_cut, d.xi), (None, None, 2.0, 0.04, None));
        assert!(parse(&format!("{star}[fluid]\nmhd = false\n")).unwrap().evolution.mhd.is_none());
        for (bad, msg) in [
            ("mhd = true\na_b = 1.0\nb_max = 1.0", "one of a_b, b_max and e_mag"),
            ("mhd = true\ne_mag = 1e-5\nb_max = 1.0", "one of a_b, b_max and e_mag"),
            ("mhd = true\ne_mag = -1.0", "e_mag"),
            ("mhd = true\nw_max = 0.5", "w_max"),
            ("mhd = true\np_limits = 1", "true or false"),
            ("mhd = true\na_outer = \"copy\"", "a_outer"),
            ("mhd = true\np_cut = 1.5", "p_cut"),
            ("mhd = true\nn_s = 0.5", "n_s"),
            ("mhd = true\nxi = -1.0", "xi"),
            ("mhd = true\nbeta = 1.0", "unknown key"),
            ("a_b = 1.0", "need mhd = true"),
            ("mhd = 1", "true or false"),
        ] {
            let e = parse(&format!("{star}[fluid]\n{bad}\n")).unwrap_err();
            assert!(e.contains(msg), "{bad}: {e}");
        }
        assert!(parse(&format!("{star}[fluid]\nmhd = true\nriemann = \"hllc\"\n")).unwrap_err().contains("HLLE"));
        assert!(parse(&format!("{star}device = \"gpu\"\n[fluid]\nmhd = true\n")).unwrap().evolution.mhd.is_some());
        assert!(parse(&format!("{EXAMPLE}\n[fluid]\nmhd = true\n")).unwrap_err().contains("applies to fluids"));
    }

    /// `[fluid] prolongation` (0.10): "mc" by default (Breaking), "minmod" the releases' before; the fluid's
    /// options take it; the version-2 identity names "mc" of a refined fluid run only (the identities of the runs
    /// before, all minmod, unchanged; one level has no prolongation); the version-1 identity and the `Debug` form
    /// read the file as 0.9 did (without the key: minmod); bad values refused.
    #[test]
    fn prolongation_key() {
        use crate::run::checkpoint::{identity, identity_v1};
        use crate::hydro::fluid_cells::Prolongation;
        let one = "format = 2\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\n[evolution]\nt_end = 1.0\n";
        let refined = one.replace("points = 41\n", "points = 41\nlevels = 2\n");
        let with = |text: &str, v: &str| parse(&format!("{text}[fluid]\nprolongation = \"{v}\"\n")).unwrap();
        let (unnamed, minmod, mc) = (parse(&refined).unwrap(), with(&refined, "minmod"), with(&refined, "mc"));
        assert_eq!((unnamed.evolution.prolongation, unnamed.evolution.prolongation_given), (Prolongation::Mc, false));
        assert_eq!((minmod.evolution.prolongation, minmod.evolution.prolongation_given), (Prolongation::Minmod, true));
        assert_eq!(mc.evolution.fluid_options(crate::hydro::eos::GammaLaw::new(2.0), 1e-10).prolongation, Prolongation::Mc);
        // version 2: "mc" named or by default in the identity, minmod not (the identity of the runs before 0.10)
        assert!(identity::numerics(&unnamed).contains("prolongation = \"mc\""));
        assert_eq!(identity::numerics(&unnamed), identity::numerics(&mc));
        assert!(!identity::numerics(&minmod).contains("prolongation"));
        let mut before = unnamed.clone();
        before.evolution.prolongation = Prolongation::Minmod;
        assert_eq!(identity::numerics(&minmod), identity::numerics(&before));
        // one level: the key changes nothing there, and no identity names it
        assert_eq!(identity::numerics(&parse(one).unwrap()), identity::numerics(&with(one, "minmod")));
        assert!(!identity::numerics(&parse(one).unwrap()).contains("prolongation"));
        // version 1 and Debug: as 0.9 read the file (minmod without the key); "mc" named shows
        assert_eq!(identity_v1::forms(&unnamed), identity_v1::forms(&minmod));
        assert_ne!(identity_v1::forms(&unnamed), identity_v1::forms(&mc));
        assert!(!format!("{:?}", unnamed.evolution).contains("prolongation") && format!("{:?}", mc.evolution).contains("prolongation: Mc"));
        let e = parse(&format!("{refined}[fluid]\nprolongation = \"weno\"\n")).unwrap_err();
        assert!(e.contains("\"mc\" or \"minmod\""), "{e}");
    }

    /// `[fluid.atmosphere]`: `threshold`, `reset_below`, `cold_below`, `profile`, `pressure_floor`: the default
    /// treatment when absent (and then not in the checkpoint identity); the values parsed, bad ones refused; fluids
    /// only.
    #[test]
    fn atmosphere_keys() {
        use crate::hydro::fluid3d::Atmosphere;
        let star = "format = 2\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\n[evolution]\nt_end = 1.0\n[fluid.atmosphere]\n";
        let r = parse(star).unwrap();
        // (failed_recovery left out: keep_density since 0.10, Breaking; the Debug form reads the file as 0.9 did)
        assert_eq!(r.evolution.atmosphere, Atmosphere { failed_recovery: crate::hydro::fluid3d::FailedRecovery::KeepDensity, ..Atmosphere::default() });
        assert!(!r.evolution.failed_recovery_given && r.evolution.atmosphere_0_9().is_default() && !format!("{:?}", r.evolution).contains("atmosphere"));
        // naming the default threshold is the default
        assert!(!format!("{:?}", parse(&format!("{star}threshold = 100\n")).unwrap().evolution).contains("atmosphere"));
        let r = parse(&format!("{star}threshold = 1\nreset_below = 1e-6\ncold_below = 1e-4\nprofile = {{ r0 = 60.0, power = 3 }}\npressure_floor = 1e-22\n")).unwrap();
        let want = Atmosphere { threshold: 1.0, reset_below: Some(1e-6), cold_below: Some(1e-4), profile: Some((60.0, 3.0)), pressure_floor: Some(1e-22), failed_recovery: crate::hydro::fluid3d::FailedRecovery::KeepDensity, rho_floor: None, temperature_power: None };
        assert_eq!(r.evolution.atmosphere, want);
        assert!(format!("{:?}", r.evolution).contains("atmosphere: Atmosphere { threshold: 1.0"));
        // failed_recovery (0.9.3; default keep_density since 0.10): "atmosphere" named has 0.9's form (its old
        // default) and the old treatment; keep_density named is in the 0.9 form, left out it is not (0.9 read the file
        // without the key as "atmosphere"), and the version-2 identity names the treatment either way
        let named = parse(&format!("{star}threshold = 1\nreset_below = 1e-6\ncold_below = 1e-4\nprofile = {{ r0 = 60.0, power = 3 }}\npressure_floor = 1e-22\nfailed_recovery = \"atmosphere\"\n")).unwrap();
        assert_eq!(named.evolution.atmosphere, Atmosphere { failed_recovery: crate::hydro::fluid3d::FailedRecovery::Atmosphere, ..want });
        assert!(named.evolution.failed_recovery_given);
        assert_eq!(format!("{named:?}"), format!("{r:?}"));
        assert!(!format!("{r:?}").contains("failed_recovery"));
        assert_eq!(crate::run::checkpoint::identity_v1::forms(&named), crate::run::checkpoint::identity_v1::forms(&r));
        assert!(crate::run::checkpoint::identity::numerics(&named).contains("failed_recovery = \"atmosphere\"") && crate::run::checkpoint::identity::numerics(&r).contains("failed_recovery = \"keep_density\""));
        let keep = parse(&format!("{star}failed_recovery = \"keep_density\"\n")).unwrap();
        assert_eq!(keep.evolution.atmosphere, Atmosphere { failed_recovery: crate::hydro::fluid3d::FailedRecovery::KeepDensity, ..Atmosphere::default() });
        assert!(format!("{:?}", keep.evolution).contains("pressure_floor: None, failed_recovery: KeepDensity }"));
        let unnamed = parse(star).unwrap();
        assert_eq!(keep.evolution.atmosphere, unnamed.evolution.atmosphere);
        assert_ne!(crate::run::checkpoint::identity_v1::forms(&keep), crate::run::checkpoint::identity_v1::forms(&unnamed));
        assert_eq!(crate::run::checkpoint::identity::numerics(&keep), crate::run::checkpoint::identity::numerics(&unnamed));
        // with a table (0.10: no longer refused) and with the magnetic field (its default "atmosphere"; keep_density
        // refused: the magnetised recovery has no such correction yet)
        let mhd = format!("{star}[fluid]\nmhd = true\n").replace("[fluid.atmosphere]\n[fluid]\n", "[fluid]\n");
        let m = parse(&mhd).unwrap_or_else(|e| panic!("{e}"));
        assert_eq!(m.evolution.atmosphere.failed_recovery, crate::hydro::fluid3d::FailedRecovery::Atmosphere);
        assert!(parse(&format!("{mhd}[fluid.atmosphere]\nfailed_recovery = \"keep_density\"\n")).unwrap_err().contains("not available with the magnetic field"));
        assert_eq!(parse(&format!("{mhd}[fluid.atmosphere]\nfailed_recovery = \"atmosphere\"\n")).unwrap().evolution.atmosphere.failed_recovery, crate::hydro::fluid3d::FailedRecovery::Atmosphere);
        // the profile as a table of its own
        assert_eq!(parse(&format!("{star}threshold = 1\nreset_below = 1e-6\ncold_below = 1e-4\npressure_floor = 1e-22\n[fluid.atmosphere.profile]\nr0 = 60.0\npower = 3\n")).unwrap(), r);
        for (bad, msg) in [
            ("threshold = 0.5", "threshold = 0.5"),
            ("reset_below = 0", "reset_below = 0"),
            ("reset_below = 1e-4\ncold_below = 1e-6", "is above cold_below"),
            ("profile = { r0 = 60.0 }", "power is required"),
            ("profile = { r0 = -1.0, power = 3 }", "need r0 > 0"),
            ("profile = { r0 = 1.0, power = 3, centre = 0 }", "unknown key 'centre'"),
            ("pressure_floor = -1e-20", "pressure_floor"),
            ("floor = 1e-20", "[fluid.atmosphere]: unknown key 'floor'"),
            ("failed_recovery = \"cold\"", "failed_recovery: \"atmosphere\" or \"keep_density\""),
            ("failed_recovery = 1", "failed_recovery: \"atmosphere\" or \"keep_density\""),
        ] {
            let e = parse(&format!("{star}{bad}\n")).unwrap_err();
            assert!(e.contains(msg), "{bad}: {e}");
        }
        assert!(parse(&star.replace("[fluid.atmosphere]\n", "[fluid]\natmosphere = 1\n")).unwrap_err().contains("must be a table"));
        assert!(parse(&format!("{EXAMPLE}[fluid.atmosphere]\nthreshold = 1\n")).unwrap_err().contains("applies to fluids"));
    }

    /// `[[observe]]` keys (interface review A2): every kind's keys and their types are checked when the file is read;
    /// an unknown or mistyped key is refused naming the observer, the key and the allowed keys (before, it fell back
    /// to the default silently).
    #[test]
    fn observer_keys_are_checked() {
        let obs = |extra: &str| parse(&format!("{EXAMPLE}[[observe]]\n{extra}\n"));
        assert!(obs("kind = \"horizon\"\nr0 = 1\nl_max = 4\npuncture = 2\nlevel = 3\nmax_separation = 3.0\nretry_shrink = 0.9\ncentre = [0, 0, 0.5]").is_ok());
        assert!(obs("kind = \"waves\"\nradii = [10, 12.5]\nl_max = 4\nn_theta = 12").is_ok());
        let e = obs("kind = \"horizon\"\nradius = 1.0").unwrap_err();
        assert!(e.contains("[[observe 3]] horizon: unknown key 'radius' (allowed: kind, every, level, puncture, r0"), "{e}");
        let e = obs("kind = \"adm\"\nradius = \"far\"").unwrap_err();
        assert_eq!(e, "[[observe 3]] adm: radius must be a number (got \"far\")");
        for (bad, msg) in [
            ("kind = \"constraints\"\nlevel = 1.5", "level must be a whole number ≥ 0"),
            ("kind = \"constraints\"\nlevel = -1", "level must be a whole number ≥ 0"),
            ("kind = \"track\"\nlevel = 1", "track: unknown key 'level' (allowed: kind, every)"),
            ("kind = \"waves\"\nradii = 10.0", "radii must be a list of numbers"),
            ("kind = \"waves\"\nradii = [10.0, \"x\"]", "radii must be a list of numbers"),
            ("kind = \"horizon\"\ncentre = [0, 0]", "centre must be three numbers"),
            ("kind = \"fields\"\nfields = \"alpha\"", "fields must be a list of strings"),
            ("kind = \"fields\"\nlevels = \"some\"", "levels must be \"all\" or a list of whole numbers"),
            ("kind = \"psi4\"\nr = 10.0", "psi4: unknown key 'r'"),
        ] {
            let e = obs(bad).unwrap_err();
            assert!(e.contains(msg), "{bad}: {e}");
        }
        // every kind has its entry, and the table and the kinds agree
        assert_eq!(OBSERVER_KEYS.map(|(k, _)| k), OBSERVER_KINDS);
        // an observer built in code is checked by the runner's validate as well
        let mut rf = parse(EXAMPLE).unwrap();
        rf.observe[0].keys.insert("r0".into(), toml::Value::String("1".into()));
        assert!(crate::run::runner::validate(&rf).unwrap_err().contains("[[observe 1]] horizon: r0 must be a number"));
    }

    /// Interface review A1: the `[fluid]` table changed the reader only. Each new-layout file gives, byte for byte, the
    /// `Debug` form (the checkpoint identity) that the 0.9 release candidate (cdc59ff) printed for the same physics
    /// in its earlier keys (`[evolution] fluid_*`, `atm_*`, the star sections' `eos`, `gamma_th`): recorded from that
    /// build, for a SLy star with every fluid key, two stars with explicit pieces, an XCTS star and LORENE data.
    #[test]
    fn fluid_table_keeps_the_checkpoint_identity() {
        let tov = r#"format = 2
[grid]
spacing = 0.5
points = 41
[initial_data]
kind = "tov"
rho_c = 1.45e-3
[evolution]
t_end = 1.0
device = "gpu"
[fluid]
eos = "sly"
gamma_th = 1.8
reconstruction = "wenoz"
riemann = "hllc"
positivity = true
excision_lapse = 0.3
[fluid.atmosphere]
threshold = 1
reset_below = 1e-6
cold_below = 1e-4
pressure_floor = 1e-22
profile = { r0 = 60.0, power = 3 }
[[observe]]
kind = "fluid"
every = 0.5
"#;
        assert_eq!(format!("{:?}", parse(tov).unwrap()), r#"RunFile { grid: GridSpec { spacing: 0.5, points: 41, levels: 1, centre: [0.0, 0.0, 0.0], periodic: false, follow: None, follow_from: 1, chains_from: None, chain_points: 41 }, initial_data: Tov { k: 100.0, gamma: 2.0, rho_c: 0.00145, rho_atm: 1e-10, pressure_factor: 1.0, velocity: 0.0, eos: EosSpec { name: "sly", k0: 0.0, gammas: [], densities: [], gamma_th: 1.8 } }, gauge: GaugeSpec { params: Z4cParams { formulation: Z4c, damping: Damping { kappa1: 0.02, kappa2: 0.0 }, gauge: Gauge { lapse: OnePlusLog, shift: GammaDriver { eta: 2.0, coefficient: ThreeQuarters } }, ko_shift_weight: 0.0 }, pre_collapsed_lapse: false, unused_eta: None }, evolution: EvolutionSpec { t_end: 1.0, courant: 0.25, dissipation: 0.1, cowling: false, device: "gpu", fluid_excision_lapse: 0.3, fluid_scheme: FluidScheme { reconstruction: WenoZ, riemann: Hllc, positivity: true }, atmosphere: Atmosphere { threshold: 1.0, reset_below: Some(1e-6), cold_below: Some(0.0001), profile: Some((60.0, 3.0)), pressure_floor: Some(1e-22) } }, observe: [ObserveSpec { kind: "fluid", every: 0.5, keys: {} }] }"#);
        let stars = r#"format = 2
[grid]
spacing = 0.5
points = 41
levels = 2
[initial_data]
kind = "stars"
[[initial_data.star]]
rho_c = 1.28e-3
position = [-5.0, 0.0, 0.0]
[[initial_data.star]]
rho_c = 1.28e-3
position = [5.0, 0.0, 0.0]
[evolution]
t_end = 1.0
[fluid]
riemann = "hllc"
[fluid.eos]
kind = "piecewise"
k0 = 100.0
gammas = [2.0, 2.5]
densities = [1e-3]
[fluid.atmosphere]
cold_below = 1e-4
"#;
        assert_eq!(format!("{:?}", parse(stars).unwrap()), r#"RunFile { grid: GridSpec { spacing: 0.5, points: 41, levels: 2, centre: [0.0, 0.0, 0.0], periodic: false, follow: None, follow_from: 1, chains_from: None, chain_points: 41 }, initial_data: Stars { gamma: 2.0, rho_atm: 1e-10, stars: [StarSpec { k: 100.0, rho_c: 0.00128, position: [-5.0, 0.0, 0.0], velocity: [0.0, 0.0, 0.0] }, StarSpec { k: 100.0, rho_c: 0.00128, position: [5.0, 0.0, 0.0], velocity: [0.0, 0.0, 0.0] }], eos: EosSpec { name: "", k0: 100.0, gammas: [2.0, 2.5], densities: [0.001], gamma_th: 1.75 } }, gauge: GaugeSpec { params: Z4cParams { formulation: Z4c, damping: Damping { kappa1: 0.02, kappa2: 0.0 }, gauge: Gauge { lapse: OnePlusLog, shift: GammaDriver { eta: 2.0, coefficient: ThreeQuarters } }, ko_shift_weight: 0.0 }, pre_collapsed_lapse: false, unused_eta: None }, evolution: EvolutionSpec { t_end: 1.0, courant: 0.25, dissipation: 0.1, cowling: false, device: "cpu", fluid_scheme: FluidScheme { reconstruction: Mc, riemann: Hllc, positivity: false }, atmosphere: Atmosphere { threshold: 100.0, reset_below: None, cold_below: Some(0.0001), profile: None, pressure_floor: None } }, observe: [] }"#);
        let xcts = r#"format = 2
[grid]
spacing = 0.5
points = 41
[initial_data]
kind = "xcts"
[initial_data.star]
rho_c = 1.45e-3
[evolution]
t_end = 1.0
[fluid]
eos = "apr4"
positivity = true
"#;
        assert_eq!(format!("{:?}", parse(xcts).unwrap()), r#"RunFile { grid: GridSpec { spacing: 0.5, points: 41, levels: 1, centre: [0.0, 0.0, 0.0], periodic: false, follow: None, follow_from: 1, chains_from: None, chain_points: 41 }, initial_data: Xcts(XctsSpec { black_holes: [], star: Some(XctsStarSpec { k: 100.0, gamma: 2.0, rho_c: 0.00145, rho_atm: 1e-10, eos: EosSpec { name: "apr4", k0: 0.0, gammas: [], densities: [], gamma_th: 1.75 } }), omega: [0.0, 0.0, 0.0], lapse_at_puncture: 0.0, tolerance: 1e-10, solved_gauge: true }), gauge: GaugeSpec { params: Z4cParams { formulation: Z4c, damping: Damping { kappa1: 0.02, kappa2: 0.0 }, gauge: Gauge { lapse: OnePlusLog, shift: GammaDriver { eta: 2.0, coefficient: ThreeQuarters } }, ko_shift_weight: 0.0 }, pre_collapsed_lapse: false, unused_eta: None }, evolution: EvolutionSpec { t_end: 1.0, courant: 0.25, dissipation: 0.1, cowling: false, device: "cpu", fluid_scheme: FluidScheme { reconstruction: Mc, riemann: Hlle, positivity: true } }, observe: [] }"#);
        let lorene = r#"format = 2
[grid]
spacing = 1.0
points = 61
[initial_data]
kind = "lorene"
file = "b.values"
[evolution]
t_end = 1.0
[fluid]
excision_lapse = 0.2
reconstruction = "mp5"
[fluid.atmosphere]
threshold = 10
"#;
        assert_eq!(format!("{:?}", parse(lorene).unwrap()), r#"RunFile { grid: GridSpec { spacing: 1.0, points: 61, levels: 1, centre: [0.0, 0.0, 0.0], periodic: false, follow: None, follow_from: 1, chains_from: None, chain_points: 61 }, initial_data: Lorene(LoreneSpec { file: "b.values", rho_atm: 1e-10, gauge_from_data: true, star_centres: [] }), gauge: GaugeSpec { params: Z4cParams { formulation: Z4c, damping: Damping { kappa1: 0.02, kappa2: 0.0 }, gauge: Gauge { lapse: OnePlusLog, shift: GammaDriver { eta: 2.0, coefficient: ThreeQuarters } }, ko_shift_weight: 0.0 }, pre_collapsed_lapse: false, unused_eta: None }, evolution: EvolutionSpec { t_end: 1.0, courant: 0.25, dissipation: 0.1, cowling: false, device: "cpu", fluid_excision_lapse: 0.2, fluid_scheme: FluidScheme { reconstruction: Mp5, riemann: Hlle, positivity: false }, atmosphere: Atmosphere { threshold: 10.0, reset_below: None, cold_below: None, profile: None, pressure_floor: None } }, observe: [] }"#);
        // the older name of excision_lapse reads as the new one
        let alias = lorene.replace("[fluid]\nexcision_lapse = 0.2\n", "fluid_excision_lapse = 0.2\n[fluid]\n");
        assert_eq!(parse(&alias).unwrap(), parse(lorene).unwrap());
    }

    /// An extension's kind is checked against its entry and kept unparsed for the extension to build.
    #[test]
    fn study_kinds_are_passed_through() {
        let t = EXAMPLE.replace("kind = \"punctures\"", "kind = \"my-kind\"\namplitude = 0.04\n#").replace("[[initial_data.puncture]]", "#").replace("mass = 0.5", "#").replace("position = [0.0, 0.0, 1.0]", "#").replace("position = [0.0, 0.0, -1.0]", "#");
        assert!(parse(&t).unwrap_err().contains("kind = \"my-kind\": not a kind this program knows"));
        match parse_with(&t, &crate::run::registry::for_tests()).unwrap().initial_data {
            InitialDataSpec::Other { kind, table } => {
                assert_eq!(kind, "my-kind");
                assert_eq!(table.get("amplitude").and_then(|v| v.as_float()), Some(0.04));
            }
            other => panic!("{other:?}"),
        }
    }

    /// Format policy (roadmap 6x-f): every run file of the package's formats in the repository is in the current
    /// format (3) and parses with the current reader, so a format change cannot silently break the repository's own
    /// runs. Skipped outside the repository
    /// (e.g. in the crate published on crates.io).
    #[test]
    fn every_repository_run_file_parses() {
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
        let dirs = ["benchmarks/runs", "research", "verification"];
        if !dirs.iter().all(|d| root.join(d).is_dir()) {
            return;
        }
        fn walk(d: &std::path::Path, out: &mut Vec<std::path::PathBuf>) {
            for e in std::fs::read_dir(d).unwrap().flatten() {
                let p = e.path();
                if p.is_dir() {
                    if !p.ends_with("results") {
                        walk(&p, out);
                    }
                } else if p.extension().is_some_and(|x| x == "toml") {
                    out.push(p);
                }
            }
        }
        let mut files = Vec::new();
        for d in dirs {
            walk(&root.join(d), &mut files);
        }
        let mut n = 0;
        let mut bad = Vec::new();
        for f in &files {
            let text = std::fs::read_to_string(f).unwrap();
            if is_run_file(&text) {
                n += 1;
                // generalized harmonic and scalar–Gauss–Bonnet run files have parsers of their own
                let own = if crate::spacetime::sgb::runfile::is_sgb(&text) {
                    Some(crate::spacetime::sgb::runfile::parse(&text).map(|_| ()))
                } else if crate::spacetime::gh::runfile::is_gh(&text) {
                    Some(crate::spacetime::gh::runfile::parse(&text).map(|_| ()))
                } else {
                    None
                };
                if let Some(r) = own {
                    if let Err(e) = r {
                        bad.push(format!("{}: {e}", f.display()));
                    }
                }
                // (a file whose external data, e.g. a table under the reproduction's data/, are not in the repository is
                // read only as far as them: as identity_v2_golden skips it)
                // (one that says it is read by a program of its own, whose start `roemer` does not know: only that may be amiss)
                else if let Err(e) = parse(&text)
                    && !e.contains("No such file or directory")
                    && !(text.contains("\n# Read by gpu/examples/stationary_trumpet.rs, not by `roemer`.\n") && e.contains("kind = \"stationary_trumpet\": not a kind"))
                {
                    bad.push(format!("{}: {e}", f.display()));
                }
                // the repository moves first: its run files are in the current format (`roemer upgrade`)
                if format_of(&text) != Some(FORMAT) {
                    bad.push(format!("{}: format {:?}, not {FORMAT} (roemer upgrade converts it)", f.display(), format_of(&text)));
                }
            }
        }
        assert!(n > 0, "no run files found");
        assert!(bad.is_empty(), "run files that no longer parse:\n{}", bad.join("\n"));
    }

    /// The 0.9 BNS benchmark's three run files keep their checkpoint identities (`checkpoint_identities`, the
    /// RunFile's Debug string), so that the running benchmarks resume from their checkpoints: FNV-1a hashes of the
    /// identities as of release-0.9-rc a59290c (before the strong-field resets).
    #[test]
    fn the_bns_benchmark_identities_are_unchanged() {
        fn fnv(s: &str) -> u64 {
            s.bytes().fold(0xcbf29ce484222325u64, |h, b| (h ^ b as u64).wrapping_mul(0x100000001b3))
        }
        let files = [
            ("n64", include_str!("../../../verification/neutron-star-merger/runs/bns_g2_45km_n64.toml"), EXPECTED_N64),
            ("n96", include_str!("../../../verification/neutron-star-merger/runs/bns_g2_45km_n96.toml"), EXPECTED_N96),
            ("n128", include_str!("../../../verification/neutron-star-merger/runs/bns_g2_45km_n128.toml"), EXPECTED_N128),
        ];
        let mut changed = Vec::new();
        for (name, text, expected) in files {
            let id = crate::run::runner::checkpoint_identities(&parse(text).unwrap());
            let got = [fnv(&id[0]), fnv(&id[1])];
            println!("{name}: [{:#018x}, {:#018x}]", got[0], got[1]);
            if got != expected {
                changed.push(format!("{name}: {}", id[1]));
            }
        }
        assert!(changed.is_empty(), "identities changed:\n{}", changed.join("\n"));
    }
    // 17 Dec 2026: the run files set `[fluid.atmosphere] failed_recovery = "keep_density"` (owner's decision), an
    // intended change of the identity; checkpoints written before it continue with `roemer run --from`, which accepts
    // a changed `[fluid.atmosphere]`. Before: n64 [0x8c89d2e72333e050, 0x81bcbf798547921c], n96 [0x48ae403aa45fda64,
    // 0xe701689ec525f088], n128 [0xf20e62ac753cc97f, 0xdaa15892d39be99b].
    // 0.13 (D52): the data path moved from studies/ to verification/neutron-star-merger/data/, an intended change of
    // the identity (only the path differs); checkpoints written before it do not resume. Before: n64
    // [0xdfd809b00a1b0eea, 0x6b0f2c29369b2a66], n96 [0xd59f6a1e1e35baaa, 0x3be74133ed64b44e], n128 [0x16b5a0cb592c8079,
    // 0x7215c94ca8b15595].
    const EXPECTED_N64: [u64; 2] = [0xbde041160c207518, 0xb81b5162a75acf54];
    const EXPECTED_N96: [u64; 2] = [0xd603b97fc66ee358, 0x2caef6bc0acf8db4];
    const EXPECTED_N128: [u64; 2] = [0xaaa0142a903e2f19, 0x8837277373eca535];
}
