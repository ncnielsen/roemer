//! Run files, format 2 (api_design §10): any evolution the library can do, described in TOML.
//!
//! ```toml
//! format = 2
//! [grid]
//! spacing = 0.5            # coarsest spacing
//! points = 49              # per side (n ≡ 1 mod 4 when levels > 1)
//! levels = 3               # nested boxes, spacing halved each, centred on `centre`
//! centre = [0.0, 0.0, 0.0]
//! follow = 1               # optional: levels follow_from.. follow puncture 1 (or "mean": the punctures' mean)
//! follow_from = 1          # the coarsest level that moves
//! chains_from = 3          # optional: levels 3.. hold one box per puncture, following it (merged when they meet)
//! chain_points = 33        # points per side of those boxes (default: points)
//! common_points = 81       # optional, with chains_from ≥ 2: points per side of the last single box (level chains_from), the
//!                          # common region that holds the chains and where they merge (default: points)
//! adaptive = true          # optional: rebuild the boxes of levels regrid_from.. from an error criterion and tags
//! regrid_every = 4         # coarse steps between regrids
//! criterion = "chi_gradient"   # "chi_gradient", "lapse_gradient", "chi_second", "lapse_second", "none"
//! threshold = 0.02         # undivided difference above which a point is tagged for the next finer level
//! regrid_from = 1          # the coarsest level rebuilt (default: chains_from, else 1)
//! buffer = 2               # parent cells added around every cluster of tags
//! min_box = 9              # fewest points per side of a box (≡ 1 mod 4)
//! max_box = 0              # most points per side of a cluster before it is cut (0: no limit)
//! max_boxes = 8            # most boxes per level
//! efficiency = 0.7         # Berger–Rigoutsos: least fraction of tagged cells in a box
//! puncture_points = 17     # each puncture also tags a box of this many points around it (default: chain_points with chains_from, else 0)
//! boundary = "radiative"   # or "periodic"
//! [initial_data]
//! kind = "punctures"       # "flat", "punctures", "tov", "stars", "xcts", "lorene", or a kind a study provides (its keys kept as a table)
//! solver = "finite-difference"   # punctures with momenta/spins: "finite-difference" (default) or "spectral"
//! # n_a = 40, n_b = 40, n_phi = 16   # spectral only: collocation points (two_punctures)
//! [[initial_data.puncture]]
//! mass = 0.5
//! position = [0.0, 0.0, 1.0]
//! momentum = [0.0, 0.0, 0.0]
//! spin = [0.0, 0.0, 0.0]
//! [gauge]
//! lapse = "1+log"          # "1+log", "harmonic", "frozen"
//! shift = "gamma-driver"   # "gamma-driver", "harmonic", "frozen"
//! eta = 2.0
//! kappa1 = 0.02
//! initial_lapse = "pre-collapsed"   # or "one"
//! [evolution]
//! t_end = 40.0
//! courant = 0.25
//! dissipation = 0.1
//! [[observe]]
//! kind = "constraints"     # "constraints", "adm", "horizon", "track", "psi4", "waves", "fluid", "fields", "tracers", "magnetic"
//! every = 1.0
//! [[observe]]
//! kind = "fields"          # 3D output for ParaView/VisIt (XDMF + HDF5), crate::fields_output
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
//! rho_atm = 1e-10          # the atmosphere's density
//! pressure_factor = 1.0    # the initial pressure times this (e.g. 0.995: a perturbation that starts a collapse)
//! velocity = 0.0           # a radial velocity a·r/R inside the star (R its isotropic radius); a < 0 inward
//! # or, instead of k and gamma, a piecewise polytrope with a thermal part ([`crate::eos`]; also for "stars" and the
//! # XCTS star): eos = "sly" (built-in fits of Read et al. 2009) or eos = { k0, gammas, densities }; gamma_th = 1.75
//! [evolution]
//! cowling = false          # true: the spacetime stays fixed, only the fluid evolves
//! device = "cpu"           # "gpu": evolve on the graphics card (through nr-run), bit for bit
//! fluid_excision_lapse = 0.2   # inside an apparent horizon, the fluid where α < this is held at the atmosphere
//! fluid_reconstruction = "mc"  # "mc" (default), "wenoz", "ppm" or "mp5" (crate::fluid_scheme)
//! fluid_riemann = "hlle"       # "hlle" (default) or "hllc"
//! fluid_positivity = false     # true: the positivity-preserving flux limiter for the rest-mass density
//! atm_threshold = 100          # D at or below this × rho_atm(x) is reset to the atmosphere ([`crate::fluid3d::Atmosphere`])
//! atm_reset_below = 1e-6       # a failed recovery with D below this becomes atmosphere (default 1e4 rho_atm)
//! atm_cold_below = 1e-4        # ... below this takes the cold recovery (default 1e6 rho_atm)
//! atm_pressure_floor = 1e-22   # the recovery's lowest pressure (default 1e-16)
//! atm_profile = { r0 = 60.0, power = 3 }   # rho_atm(r) = rho_atm (r0/r)^power beyond r0 (default: none)
//! [fluid]                  # optional: the magnetic field (ideal GRMHD, crate::mhd; tov, stars, lorene; HLLE)
//! mhd = true
//! b_max = 1e-4             # the initial field's largest |B| (code units), or a_b; neither: B = 0
//! n_s = 2                  # A_phi = A_b varpi^2 max(P - P_cut, 0)^n_s about each star
//! p_cut = 0.04             # P_cut / the star's central pressure
//! xi = 6.0                 # the generalized Lorenz gauge's damping (default 1.5/dt of the coarsest level)
//! ```
//!
//! Stars on refined levels (a `tov` star with `levels > 1`, or several moving stars; [`crate::fluid_tree`]):
//! ```toml
//! [grid]
//! levels = 3
//! chains_from = 1          # one chain of boxes per star, following its centre of rest mass (or follow = 1)
//! [initial_data]
//! kind = "stars"
//! gamma = 2.0              # shared by all stars
//! rho_atm = 1e-10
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
//! initial_gauge = "xcts"   # lapse and shift from the solve; "standard": [gauge] initial_lapse, zero shift
//! [[initial_data.black_hole]]
//! mass = 0.5
//! position = [3.0, 0.0, 0.0]
//! momentum = [0.0, 0.1, 0.0]
//! spin = [0.0, 0.0, 0.0]
//! # or, instead of black holes, a TOV star as the matter source (one level):
//! # [initial_data.star]
//! # k = 100.0, gamma = 2.0, rho_c = 1.28e-3, rho_atm = 1e-10
//! ```
//!
//! A binary neutron star imported from LORENE (roadmap 5g; one level, or refined with fixed boxes or boxes that
//! follow the stars; see [`crate::lorene`] for the three steps):
//! ```toml
//! [initial_data]
//! kind = "lorene"
//! file = "bns_45km.values"  # written by lorene-export at the points of `nr-run lorene-points` (relative to where nr-run runs)
//! rho_atm = 1e-10           # the atmosphere's density
//! initial_gauge = "lorene"  # lapse and shift from the data set; "standard": [gauge] initial_lapse, zero shift
//! # the stars' centres, for boxes that follow them (chains_from, follow) and the track observer: as
//! # `lorene-export --centres RESU.d` prints them; checked against the data set's when the run starts
//! [[initial_data.star_centre]]
//! position = [-15.23681, 0.0, 0.0]
//! [[initial_data.star_centre]]
//! position = [15.23681, 0.0, 0.0]
//! ```
//! The equation of state is the data set's polytrope (Γ and K from the file), evolved as a Γ-law gas.
//!
//! Format 1 files (the spacetime-pumping study's) are read by that study's crate and keep working.
//! Refinement boxes are centred on `centre`; with `follow` they move with the punctures (whole cells
//! of their parent at a time).

use std::collections::BTreeMap;
use std::path::Path;

pub const FORMAT: i64 = 2;

/// The `[grid]` section. Its `Debug` form is part of a run's checkpoint identity, so it is written by hand:
/// without `adaptive` it prints as before 3d.
#[derive(Clone, PartialEq)]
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
    /// criterion and tags ([`crate::refinement_tree::adaptive`]).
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

/// `[grid] adaptive = true`: every `regrid_every` coarse steps the boxes of levels `settings.from`.. are
/// rebuilt ([`crate::refinement_tree::RefinedTree::regrid`]).
#[derive(Clone, Debug, PartialEq)]
pub struct AdaptiveSpec {
    pub regrid_every: usize,
    pub settings: crate::refinement_tree::RegridSettings,
    /// Each puncture tags a box of this many points per side around it on every level rebuilt (0: none).
    pub puncture_points: usize,
}

/// What moving refinement boxes follow.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Follow {
    /// Puncture number k (1-based), as tracked along −β.
    Puncture(usize),
    /// The mean position of the tracked punctures.
    Mean,
}

/// One puncture of `kind = "punctures"`.
#[derive(Clone, Debug, PartialEq)]
pub struct PunctureSpec {
    pub mass: f64,
    pub position: [f64; 3],
    pub momentum: [f64; 3],
    pub spin: [f64; 3],
}

/// How Bowen–York puncture data (any momentum or spin) are solved; Brill–Lindquist data need no solve.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum PunctureSolver {
    /// 4th-order finite differences on every box of every level ([`crate::punctures::BowenYorkData`]).
    #[default]
    FiniteDifference,
    /// Once, spectrally, on all of space, to round-off ([`crate::two_punctures::TwoPunctures`]), then
    /// evaluated on every box.
    Spectral(crate::two_punctures::SpectralResolution),
}

/// A TOV star as the matter of `kind = "xcts"` (polytrope p = K ρ^Γ, or the equation of state `eos`, at the centre).
/// Its `Debug` form is part of a run's checkpoint identity, so it is written by hand: without `eos` it prints as
/// before 0.9.
#[derive(Clone, PartialEq)]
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

/// A star's equation of state other than the single polytrope (roadmap 5e): `eos = "sly"` (a built-in table,
/// [`crate::eos::builtin_names`]) or `eos = { k0 = …, gammas = […], densities = […] }` (explicit pieces, G = c = M_sun
/// = 1), with the thermal index `gamma_th` (default 1.75). Left out (or `eos = "polytrope"`): the polytrope
/// p = K ρ^Γ evolved as a Γ-law ideal gas, as before 0.9.
///
/// A tabulated nuclear EOS (roadmap 0.10) is given in its own section, `[fluid.eos]` with `kind = "tabulated"`
/// ([`TableSpec`]); it is then this spec with the name "tabulated".
#[derive(Clone, PartialEq)]
pub struct EosSpec {
    /// A built-in name, or empty for explicit pieces, or "tabulated" (then `table` is set).
    pub name: String,
    pub k0: f64,
    pub gammas: Vec<f64>,
    pub densities: Vec<f64>,
    pub gamma_th: f64,
    pub table: Option<TableSpec>,
}

/// `[fluid.eos]` with `kind = "tabulated"`: a stellarcollapse.org table ([`crate::eos::tabulated`]).
#[derive(Clone, Debug, PartialEq)]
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
    /// The fluid's equation of state (a table is read once per program run and kept).
    pub fn build(&self) -> Result<crate::eos::Eos, String> {
        if let Some(t) = &self.table {
            let table = crate::eos::tabulated::load(Path::new(&t.path), t.cold_temperature)?;
            return Ok(crate::eos::Eos::Tabulated(crate::eos::Tabulated::new(table, t.atm_temperature, t.atm_ye.unwrap_or(-1.0))));
        }
        let cold = if self.name.is_empty() { crate::eos::PiecewisePolytrope::new(self.k0, &self.gammas, &self.densities)? } else { crate::eos::PiecewisePolytrope::builtin(&self.name)? };
        Ok(crate::eos::Eos::Hybrid(crate::eos::Hybrid { cold, gamma_th: self.gamma_th }))
    }
}

/// The fluid's equation of state: the Γ-law of `gamma` without `eos`, else the piecewise polytrope with its thermal
/// part (validated when the run file was read).
pub fn star_eos(gamma: f64, eos: &Option<EosSpec>) -> crate::eos::Eos {
    match eos {
        None => crate::eos::Eos::GammaLaw(crate::fluid::GammaLaw { gamma }),
        Some(e) => e.build().expect("an equation of state checked when the run file was read"),
    }
}

impl InitialDataSpec {
    /// The fluid's equation of state of a star (`tov`, `stars`, `xcts` with a star); None for other kinds.
    pub fn fluid_eos(&self) -> Option<crate::eos::Eos> {
        match self {
            Self::Tov { gamma, eos, .. } | Self::Stars { gamma, eos, .. } => Some(star_eos(*gamma, eos)),
            Self::Xcts(x) => x.star.as_ref().map(|s| star_eos(s.gamma, &s.eos)),
            _ => None,
        }
    }
}

/// The equation of state of a star section: `eos` and `gamma_th` (None: the polytrope of `k`, `gamma`).
fn eos_spec(t: &toml::Table, sec: &str) -> Result<Option<EosSpec>, String> {
    let mut spec = match t.get("eos") {
        None => None,
        Some(toml::Value::String(s)) if s == "polytrope" => None,
        Some(toml::Value::String(s)) => Some(EosSpec { name: s.clone(), k0: 0.0, gammas: Vec::new(), densities: Vec::new(), gamma_th: 0.0, table: None }),
        Some(toml::Value::Table(p)) => {
            check_keys(p, &format!("{sec}.eos"), &["k0", "gammas", "densities"])?;
            let list = |key: &str| -> Result<Vec<f64>, String> {
                match p.get(key) {
                    None if key == "densities" => Ok(Vec::new()),
                    Some(toml::Value::Array(a)) => a.iter().map(|v| v.as_float().or(v.as_integer().map(|i| i as f64)).ok_or(format!("[{sec}] eos.{key} must be numbers"))).collect(),
                    _ => Err(format!("[{sec}] eos.{key} must be a list of numbers")),
                }
            };
            Some(EosSpec { name: String::new(), k0: num(p, &format!("{sec}.eos"), "k0", None)?, gammas: list("gammas")?, densities: list("densities")?, gamma_th: 0.0, table: None })
        }
        Some(_) => return Err(format!("[{sec}] eos must be a name (\"sly\", …, \"polytrope\") or a table of pieces {{ k0, gammas, densities }}")),
    };
    match &mut spec {
        None => {
            if t.contains_key("gamma_th") {
                return Err(format!("[{sec}] gamma_th applies to a piecewise-polytropic eos only (the polytrope is evolved as an ideal gas with its own gamma)"));
            }
        }
        Some(e) => {
            if let Some(k) = ["k", "gamma"].iter().find(|k| t.contains_key(**k)) {
                return Err(format!("[{sec}] {k} describes the single polytrope: leave it out with eos = {}", if e.name.is_empty() { "{ … }".to_string() } else { format!("\"{}\"", e.name) }));
            }
            e.gamma_th = num(t, sec, "gamma_th", Some(1.75))?;
            if !(e.gamma_th > 1.0 && e.gamma_th < 3.0) {
                return Err(format!("[{sec}] gamma_th = {}: use 1 < gamma_th < 3", e.gamma_th));
            }
            e.build().map_err(|m| format!("[{sec}] eos: {m}"))?;
        }
    }
    Ok(spec)
}

/// `kind = "xcts"`: initial data from the extended conformal thin-sandwich equations ([`crate::xcts`]) with
/// a flat conformal metric, K = 0, ∂_tK = 0, ∂_tγ̄_ij = 0, for black holes (punctures with Bowen–York momenta
/// and spins) or a star.
#[derive(Clone, Debug, PartialEq)]
pub struct XctsSpec {
    pub black_holes: Vec<PunctureSpec>,
    pub star: Option<XctsStarSpec>,
    /// Angular velocity of the frame: β → Ω × r far away.
    pub omega: [f64; 3],
    /// α at the punctures (0 to 1).
    pub lapse_at_puncture: f64,
    /// Newton tolerance (largest update).
    pub tolerance: f64,
    /// The initial lapse and shift: from the solve (true), or `[gauge] initial_lapse` and zero shift (false).
    pub solved_gauge: bool,
}

/// One star of `kind = "stars"`: a polytrope p = K ρ^Γ (Γ shared by all stars) with central density `rho_c`, at
/// `position`, moving with `velocity` (a Lorentz-boosted TOV star, [`crate::fluid_tree::stars`]).
#[derive(Clone, Debug, PartialEq)]
pub struct StarSpec {
    pub k: f64,
    pub rho_c: f64,
    pub position: [f64; 3],
    pub velocity: [f64; 3],
}

/// `kind = "lorene"`: a binary neutron star imported from LORENE ([`crate::lorene`]).
#[derive(Clone, Debug, PartialEq)]
pub struct LoreneSpec {
    /// The values file of `lorene-export`.
    pub file: String,
    pub rho_atm: f64,
    /// The initial lapse and shift: from the data set (true), or `[gauge] initial_lapse` and zero shift (false).
    pub gauge_from_data: bool,
    /// The stars' centres (`[[initial_data.star_centre]] position`), needed before the values are evaluated by
    /// boxes that follow the stars and by the `track` observer; empty when not given.
    pub star_centres: Vec<[f64; 3]>,
}

/// The `[initial_data]` section. Its `Debug` form is part of a run's checkpoint identity
/// (`format!("{rf:?}")` in [`crate::runner`]), so it is written by hand: the default solver prints
/// as before 2l (`Punctures([..])`) and checkpoints of existing runs stay valid.
#[derive(Clone, PartialEq)]
pub enum InitialDataSpec {
    Flat,
    /// The punctures and, for Bowen–York data, how the puncture equation is solved.
    Punctures(Vec<PunctureSpec>, PunctureSolver),
    /// A polytropic TOV star (p = K ρ^Γ) at the centre, evolved as a Γ-law perfect fluid.
    Tov { k: f64, gamma: f64, rho_c: f64, rho_atm: f64, pressure_factor: f64, velocity: f64, eos: Option<EosSpec> },
    /// Extended conformal thin-sandwich data for black holes or a star.
    Xcts(XctsSpec),
    /// One or more TOV stars, each at a position and moving (boosted), superposed; evolved as a Γ-law fluid on
    /// every level ([`crate::fluid_tree`]).
    Stars { gamma: f64, rho_atm: f64, stars: Vec<StarSpec>, eos: Option<EosSpec> },
    /// A binary neutron star imported from LORENE.
    Lorene(LoreneSpec),
    /// A kind provided by a study crate: its name and the section's other keys, unparsed.
    Other { kind: String, table: toml::Table },
}

impl InitialDataSpec {
    /// The positions of the punctures (black holes of `punctures` or `xcts`), in order; none for other kinds.
    pub fn puncture_positions(&self) -> Vec<[f64; 3]> {
        match self {
            Self::Punctures(ps, _) => ps.iter().map(|p| p.position).collect(),
            Self::Xcts(x) => x.black_holes.iter().map(|p| p.position).collect(),
            _ => Vec::new(),
        }
    }

    /// The sum of the punctures' (bare) masses; zero for other kinds.
    pub fn puncture_mass(&self) -> f64 {
        match self {
            Self::Punctures(ps, _) => ps.iter().map(|p| p.mass).sum(),
            Self::Xcts(x) => x.black_holes.iter().map(|p| p.mass).sum(),
            _ => 0.0,
        }
    }

    /// A star whose fluid is evolved (`tov`, `stars`, or `xcts` with a star).
    pub fn is_star(&self) -> bool {
        matches!(self, Self::Tov { .. } | Self::Stars { .. } | Self::Lorene(_)) || matches!(self, Self::Xcts(x) if x.star.is_some())
    }

    /// The stars' initial positions (`tov`: the origin; `stars`: each star's; `lorene`: the centres given in the
    /// run file), none for other kinds.
    pub fn star_positions(&self) -> Vec<[f64; 3]> {
        match self {
            Self::Tov { .. } => vec![[0.0; 3]],
            Self::Stars { stars, .. } => stars.iter().map(|s| s.position).collect(),
            Self::Lorene(x) => x.star_centres.clone(),
            _ => Vec::new(),
        }
    }

    /// What refinement boxes follow (`[grid] follow`, `chains_from`): the punctures, else the stars.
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
pub struct GaugeSpec {
    pub params: crate::z4c::Z4cParams,
    pub pre_collapsed_lapse: bool,
}

/// The `[evolution]` section. Its `Debug` form is part of a run's checkpoint identity, so it is written by
/// hand: `fluid_excision_lapse` prints only when given, and checkpoints of earlier runs stay valid.
#[derive(Clone, PartialEq)]
pub struct EvolutionSpec {
    pub t_end: f64,
    pub courant: f64,
    pub dissipation: f64,
    /// Fluids only: keep the spacetime fixed (Cowling approximation).
    pub cowling: bool,
    /// "cpu" (default) or "gpu", through a program that supplies the GPU steppers (`nr-run`; see
    /// [`crate::runner::RunOptions`]).
    pub device: String,
    /// Fluids only: where the lapse is below this, the fluid is held at the atmosphere (inside a black hole
    /// formed by collapse; [`crate::fluid3d::Fluid3d::excision_lapse`]). `None`: not given, i.e.
    /// [`crate::fluid3d::DEFAULT_EXCISION_LAPSE`]; 0 turns it off.
    pub fluid_excision_lapse: Option<f64>,
    /// Fluids only: the reconstruction, Riemann solver and positivity limiter (`fluid_reconstruction`,
    /// `fluid_riemann`, `fluid_positivity`; [`crate::fluid_scheme`]). The default is the scheme of earlier releases.
    pub fluid_scheme: crate::fluid_scheme::FluidScheme,
    /// Fluids only: the atmosphere's treatment (`atm_threshold`, `atm_reset_below`, `atm_cold_below`,
    /// `atm_profile`, `atm_pressure_floor`; [`crate::fluid3d::Atmosphere`]). The default is that of earlier releases.
    pub atmosphere: crate::fluid3d::Atmosphere,
    /// Fluids with a tabulated EOS: neutrino leakage or M1 transport (`[neutrinos]` with `scheme = "leakage"` or
    /// `"m1"`; [`crate::neutrinos`], [`crate::m1`]); `None`: no neutrinos.
    pub neutrinos: Option<NeutrinoSpec>,
    /// Fluids only: the magnetic field (`[fluid] mhd = true` and its keys; [`crate::mhd`]). None: hydrodynamics.
    pub mhd: Option<crate::mhd::MhdSpec>,
}

impl std::fmt::Debug for EvolutionSpec {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let mut d = f.debug_struct("EvolutionSpec");
        d.field("t_end", &self.t_end).field("courant", &self.courant).field("dissipation", &self.dissipation).field("cowling", &self.cowling).field("device", &self.device);
        if let Some(a) = self.fluid_excision_lapse {
            d.field("fluid_excision_lapse", &a);
        }
        // printed only when not the default, so that checkpoints of earlier runs stay valid
        if !self.fluid_scheme.is_default() {
            d.field("fluid_scheme", &self.fluid_scheme);
        }
        if !self.atmosphere.is_default() {
            d.field("atmosphere", &self.atmosphere);
        }
        if let Some(n) = &self.neutrinos {
            d.field("neutrinos", n);
        }
        if let Some(m) = &self.mhd {
            d.field("mhd", m);
        }
        d.finish()
    }
}

/// One `[[observe]]` entry: its kind, output interval and kind-specific keys.
#[derive(Clone, Debug, PartialEq)]
pub struct ObserveSpec {
    pub kind: String,
    pub every: f64,
    pub keys: BTreeMap<String, toml::Value>,
}

/// A parsed format-2 run file.
#[derive(Clone, Debug, PartialEq)]
pub struct RunFile {
    pub grid: GridSpec,
    pub initial_data: InitialDataSpec,
    pub gauge: GaugeSpec,
    pub evolution: EvolutionSpec,
    pub observe: Vec<ObserveSpec>,
}

pub const OBSERVER_KINDS: [&str; 11] = ["constraints", "adm", "horizon", "track", "psi4", "waves", "fluid", "fields", "tracers", "neutrinos", "magnetic"];

fn table<'a>(root: &'a toml::Table, name: &str) -> Result<&'a toml::Table, String> {
    match root.get(name) {
        Some(toml::Value::Table(t)) => Ok(t),
        Some(_) => Err(format!("[{name}] must be a table")),
        None => Err(format!("[{name}] is missing")),
    }
}

fn check_keys(t: &toml::Table, section: &str, allowed: &[&str]) -> Result<(), String> {
    for k in t.keys() {
        if !allowed.contains(&k.as_str()) {
            return Err(format!("[{section}]: unknown key '{k}' (allowed: {})", allowed.join(", ")));
        }
    }
    Ok(())
}

fn num(t: &toml::Table, section: &str, key: &str, default: Option<f64>) -> Result<f64, String> {
    match t.get(key) {
        Some(toml::Value::Float(v)) => Ok(*v),
        Some(toml::Value::Integer(v)) => Ok(*v as f64),
        Some(_) => Err(format!("[{section}] {key} must be a number")),
        None => default.ok_or(format!("[{section}] {key} is required")),
    }
}

fn int(t: &toml::Table, section: &str, key: &str, default: Option<usize>) -> Result<usize, String> {
    match t.get(key) {
        Some(toml::Value::Integer(v)) if *v >= 0 => Ok(*v as usize),
        Some(_) => Err(format!("[{section}] {key} must be a non-negative integer")),
        None => default.ok_or(format!("[{section}] {key} is required")),
    }
}

fn text<'a>(t: &'a toml::Table, section: &str, key: &str, default: &'a str) -> Result<&'a str, String> {
    match t.get(key) {
        Some(toml::Value::String(s)) => Ok(s),
        Some(_) => Err(format!("[{section}] {key} must be a string")),
        None => Ok(default),
    }
}

fn vec3(t: &toml::Table, section: &str, key: &str) -> Result<[f64; 3], String> {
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
    Ok(ps)
}

/// The `[fluid]` section (roadmap 0.10): `[fluid.eos]` with `kind = "tabulated"`, `table` (path), and optionally
/// `cold_temperature`, `atm_temperature` (MeV) and `atm_ye`; given to the stars of `tov` and `stars` in place of
/// `k`/`gamma`/`eos` (refused alongside them). The table is read here, so that `nr-run check` finds a wrong file and
/// densities outside it.
fn fluid_section(root: &toml::Table, id: &toml::Table, initial_data: InitialDataSpec) -> Result<InitialDataSpec, String> {
    let Some(fl) = root.get("fluid") else { return Ok(initial_data) };
    let fl = fl.as_table().ok_or("[fluid] must be a table")?;
    // the magnetic field's keys are checked by parse_fluid
    check_keys(fl, "fluid", &["eos", "mhd", "a_b", "b_max", "e_mag", "p_cut", "n_s", "xi", "w_max", "p_limits", "a_outer"])?;
    let Some(e) = fl.get("eos") else { return Ok(initial_data) };
    let e = e.as_table().ok_or("[fluid.eos] must be a table")?;
    check_keys(e, "fluid.eos", &["kind", "table", "cold_temperature", "atm_temperature", "atm_ye"])?;
    match text(e, "fluid.eos", "kind", "")? {
        "tabulated" => {}
        "" => return Err("[fluid.eos] kind is required (\"tabulated\")".into()),
        k => return Err(format!("[fluid.eos] kind = \"{k}\": only \"tabulated\" (the analytic equations of state are given in [initial_data]: gamma, or eos = \"sly\", …)")),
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
    let crate::eos::Eos::Tabulated(tab) = eos else { unreachable!() };
    let [(r0, r1), (t0, t1), (y0, y1)] = tab.table.ranges();
    let u = crate::eos::DENSITY_UNIT_CGS;
    for (what, t) in [("cold_temperature", spec.cold_temperature), ("atm_temperature", spec.atm_temperature)] {
        if !(t >= t0 * (1.0 - 1e-12) && t <= t1 * (1.0 + 1e-12)) {
            return Err(format!("[fluid.eos] {what} = {t} MeV lies outside the table ({t0:.4e} to {t1:.4e} MeV)"));
        }
    }
    if let Some(y) = spec.atm_ye.filter(|y| !(*y >= y0 && *y <= y1)) {
        return Err(format!("[fluid.eos] atm_ye = {y} lies outside the table ({y0} to {y1})"));
    }
    if let Some(k) = ["k", "gamma", "eos", "gamma_th"].iter().find(|k| id.contains_key(**k)) {
        return Err(format!("[initial_data] {k}: the equation of state is the table of [fluid.eos]; leave {k} out"));
    }
    let check_rho = |rho_atm: f64, rho_c: &[f64]| -> Result<(), String> {
        if rho_atm < r0 * (1.0 - 1e-12) {
            return Err(format!("[initial_data] rho_atm = {rho_atm:e} lies below the table's lowest density {r0:.4e} ({:.4e} g/cm^3)", r0 * u));
        }
        if let Some(c) = rho_c.iter().find(|c| **c > r1) {
            return Err(format!("[initial_data] rho_c = {c:e} lies above the table's highest density {r1:.4e} ({:.4e} g/cm^3)", r1 * u));
        }
        Ok(())
    };
    match initial_data {
        InitialDataSpec::Tov { k, gamma, rho_c, rho_atm, pressure_factor, velocity, .. } => {
            check_rho(rho_atm, &[rho_c])?;
            Ok(InitialDataSpec::Tov { k, gamma, rho_c, rho_atm, pressure_factor, velocity, eos: Some(es) })
        }
        InitialDataSpec::Stars { gamma, rho_atm, stars, .. } => {
            if let Some(toml::Value::Array(a)) = id.get("star")
                && a.iter().any(|s| s.as_table().is_some_and(|t| t.contains_key("k")))
            {
                return Err("[[initial_data.star]] k: the equation of state is the table of [fluid.eos]; leave k out".into());
            }
            check_rho(rho_atm, &stars.iter().map(|s| s.rho_c).collect::<Vec<_>>())?;
            Ok(InitialDataSpec::Stars { gamma, rho_atm, stars, eos: Some(es) })
        }
        _ => Err("[fluid.eos] a tabulated equation of state is available for kind = \"tov\" and \"stars\" (the stars from the table's cold, β-equilibrated slice); imported LORENE data and the XCTS star with a table are not yet".into()),
    }
}

/// Parse a format-2 run file.
pub fn parse(text_in: &str) -> Result<RunFile, String> {
    let root: toml::Table = text_in.parse().map_err(|e| format!("TOML: {e}"))?;
    match root.get("format") {
        Some(toml::Value::Integer(2)) => {}
        Some(v) => return Err(format!("format = {v}: this reader handles format 2")),
        None => return Err("format = 2 is missing".into()),
    }
    for k in root.keys() {
        if !["format", "grid", "initial_data", "gauge", "evolution", "observe", "fluid", "neutrinos"].contains(&k.as_str()) {
            return Err(format!("unknown section or key '{k}'"));
        }
    }
    // grid
    let g = table(&root, "grid")?;
    const ADAPTIVE_KEYS: [&str; 10] = ["regrid_every", "criterion", "threshold", "regrid_from", "buffer", "min_box", "max_box", "max_boxes", "efficiency", "puncture_points"];
    let mut grid_keys = vec!["spacing", "points", "levels", "centre", "boundary", "follow", "follow_from", "chains_from", "chain_points", "common_points", "adaptive"];
    grid_keys.extend(ADAPTIVE_KEYS);
    check_keys(g, "grid", &grid_keys)?;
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
        b => return Err(format!("[grid] boundary: '{b}' (radiative or periodic)")),
    };
    let grid = GridSpec {
        spacing: num(g, "grid", "spacing", None)?,
        points: int(g, "grid", "points", None)?,
        levels: int(g, "grid", "levels", Some(1))?,
        centre: vec3(g, "grid", "centre")?,
        periodic,
        follow,
        follow_from: int(g, "grid", "follow_from", Some(1))?,
        chains_from: match g.get("chains_from") {
            None => None,
            Some(_) => Some(int(g, "grid", "chains_from", None)?),
        },
        chain_points: 0,
        common_points: 0,
        adaptive: None,
    };
    let mut grid = grid;
    grid.chain_points = int(g, "grid", "chain_points", Some(grid.points))?;
    grid.common_points = int(g, "grid", "common_points", Some(grid.points))?;
    if g.contains_key("common_points") {
        match grid.chains_from {
            Some(c) if c >= 2 => {}
            _ => return Err("[grid] common_points applies to chains_from ≥ 2 (the last single box above the chains; with chains_from = 1 that is level 1: use points)".into()),
        }
        if grid.common_points < 9 || grid.common_points % 4 != 1 {
            return Err(format!("[grid] common_points = {}: use at least 9 and ≡ 1 (mod 4)", grid.common_points));
        }
    }
    if let Some(c) = grid.chains_from {
        if grid.follow.is_some() {
            return Err("[grid] chains_from: the chains follow their punctures; leave out follow".into());
        }
        if c < 1 || c >= grid.levels {
            return Err(format!("[grid] chains_from = {c}: use 1 ≤ chains_from < levels (levels = {})", grid.levels));
        }
        if grid.chain_points < 9 || grid.chain_points % 4 != 1 {
            return Err(format!("[grid] chain_points = {}: use at least 9 and ≡ 1 (mod 4)", grid.chain_points));
        }
    }
    let adaptive = match g.get("adaptive") {
        None => false,
        Some(v) => v.as_bool().ok_or("[grid] adaptive: true or false")?,
    };
    if !adaptive {
        if let Some(k) = ADAPTIVE_KEYS.iter().find(|k| g.contains_key(**k)) {
            return Err(format!("[grid] {k} applies to adaptive = true only"));
        }
    } else {
        if grid.levels < 2 {
            return Err("[grid] adaptive needs levels ≥ 2".into());
        }
        if grid.follow.is_some() {
            return Err("[grid] adaptive: the boxes are rebuilt around what is tagged; leave out follow".into());
        }
        let from = int(g, "grid", "regrid_from", Some(grid.chains_from.unwrap_or(1)))?;
        if from < 1 || from >= grid.levels {
            return Err(format!("[grid] regrid_from = {from}: use 1 ≤ regrid_from < levels (levels = {})", grid.levels));
        }
        let criterion = crate::refinement_tree::Criterion::parse(text(g, "grid", "criterion", "chi_gradient")?).map_err(|e| format!("[grid] {e}"))?;
        let settings = crate::refinement_tree::RegridSettings {
            from,
            criterion,
            threshold: num(g, "grid", "threshold", Some(0.02))?,
            buffer: int(g, "grid", "buffer", Some(2))?,
            min_box: int(g, "grid", "min_box", Some(9))?,
            max_box: int(g, "grid", "max_box", Some(0))?,
            max_boxes: int(g, "grid", "max_boxes", Some(8))?,
            efficiency: num(g, "grid", "efficiency", Some(0.7))?,
        };
        let spec = AdaptiveSpec {
            regrid_every: int(g, "grid", "regrid_every", Some(4))?,
            settings,
            puncture_points: int(g, "grid", "puncture_points", Some(if grid.chains_from.is_some() { grid.chain_points } else { 0 }))?,
        };
        let s = &spec.settings;
        if spec.regrid_every == 0 || s.max_boxes == 0 {
            return Err("[grid] regrid_every and max_boxes must be at least 1".into());
        }
        if s.threshold <= 0.0 || !(s.efficiency > 0.0 && s.efficiency <= 1.0) {
            return Err("[grid] adaptive needs threshold > 0 and 0 < efficiency ≤ 1".into());
        }
        for (k, v) in [("min_box", s.min_box), ("puncture_points", spec.puncture_points)] {
            if (k == "min_box" || v > 0) && (v < 9 || v % 4 != 1) {
                return Err(format!("[grid] {k} = {v}: use at least 9 and ≡ 1 (mod 4)"));
            }
        }
        if s.max_box > 0 && s.max_box < s.min_box {
            return Err(format!("[grid] max_box = {} is below min_box = {}", s.max_box, s.min_box));
        }
        grid.adaptive = Some(spec);
    }
    if grid.follow.is_some() && (grid.levels < 2 || grid.follow_from < 1 || grid.follow_from >= grid.levels) {
        return Err(format!("[grid] follow needs refined levels and 1 ≤ follow_from < levels (levels = {}, follow_from = {})", grid.levels, grid.follow_from));
    }
    if grid.spacing <= 0.0 || grid.points < 9 || grid.levels == 0 {
        return Err("[grid] needs spacing > 0, points ≥ 9 and levels ≥ 1".into());
    }
    if grid.levels > 1 && grid.points % 4 != 1 {
        return Err(format!("[grid] points = {}: refined levels need points ≡ 1 (mod 4)", grid.points));
    }
    if grid.levels > 1 && periodic {
        return Err("[grid] refinement needs the radiative boundary".into());
    }
    // initial data
    let id = table(&root, "initial_data")?;
    let kind = text(id, "initial_data", "kind", "")?;
    let initial_data = match kind {
        "flat" => {
            check_keys(id, "initial_data", &["kind"])?;
            InitialDataSpec::Flat
        }
        "punctures" => {
            check_keys(id, "initial_data", &["kind", "puncture", "solver", "n_a", "n_b", "n_phi"])?;
            let solver = match text(id, "initial_data", "solver", "finite-difference")? {
                "finite-difference" => {
                    if let Some(k) = ["n_a", "n_b", "n_phi"].iter().find(|k| id.contains_key(**k)) {
                        return Err(format!("[initial_data] {k} applies to solver = \"spectral\" only"));
                    }
                    PunctureSolver::FiniteDifference
                }
                "spectral" => {
                    let d = crate::two_punctures::SpectralResolution::default();
                    let r = crate::two_punctures::SpectralResolution {
                        n_a: int(id, "initial_data", "n_a", Some(d.n_a))?,
                        n_b: int(id, "initial_data", "n_b", Some(d.n_b))?,
                        n_phi: int(id, "initial_data", "n_phi", Some(d.n_phi))?,
                    };
                    r.check().map_err(|e| format!("[initial_data] {e}"))?;
                    PunctureSolver::Spectral(r)
                }
                other => return Err(format!("[initial_data] solver = \"{other}\": use \"finite-difference\" or \"spectral\"")),
            };
            let list = match id.get("puncture") {
                Some(toml::Value::Array(a)) if !a.is_empty() => a,
                _ => return Err("[initial_data] kind = \"punctures\" needs at least one [[initial_data.puncture]]".into()),
            };
            let ps = puncture_list(list, "puncture")?;
            if matches!(solver, PunctureSolver::Spectral(_)) && ps.len() > 2 {
                return Err(format!("[initial_data] solver = \"spectral\" takes one or two punctures, not {}", ps.len()));
            }
            InitialDataSpec::Punctures(ps, solver)
        }
        "tov" => {
            check_keys(id, "initial_data", &["kind", "k", "gamma", "rho_c", "rho_atm", "pressure_factor", "velocity", "eos", "gamma_th"])?;
            let eos = eos_spec(id, "initial_data")?;
            let t = InitialDataSpec::Tov {
                k: num(id, "initial_data", "k", Some(100.0))?,
                gamma: num(id, "initial_data", "gamma", Some(2.0))?,
                rho_c: num(id, "initial_data", "rho_c", None)?,
                rho_atm: num(id, "initial_data", "rho_atm", Some(1e-10))?,
                pressure_factor: num(id, "initial_data", "pressure_factor", Some(1.0))?,
                velocity: num(id, "initial_data", "velocity", Some(0.0))?,
                eos,
            };
            if let InitialDataSpec::Tov { k, gamma, rho_c, rho_atm, pressure_factor, velocity, .. } = t {
                if velocity.abs() >= 0.5 {
                    return Err(format!("[initial_data] tov: velocity = {velocity}: use |velocity| < 0.5"));
                }
                if !(pressure_factor > 0.5 && pressure_factor < 1.5) {
                    return Err(format!("[initial_data] tov: pressure_factor = {pressure_factor}: use a value near 1 (0.5 to 1.5)"));
                }
                if !(k > 0.0 && gamma > 1.0 && rho_c > 0.0 && rho_atm > 0.0 && rho_atm < rho_c) {
                    return Err(format!("[initial_data] tov: need k > 0, gamma > 1, 0 < rho_atm < rho_c (got k = {k}, gamma = {gamma}, rho_c = {rho_c}, rho_atm = {rho_atm})"));
                }
            }
            t
        }
        "stars" => {
            check_keys(id, "initial_data", &["kind", "gamma", "rho_atm", "star", "eos", "gamma_th"])?;
            let eos = eos_spec(id, "initial_data")?;
            let gamma = num(id, "initial_data", "gamma", Some(2.0))?;
            let rho_atm = num(id, "initial_data", "rho_atm", Some(1e-10))?;
            let list = match id.get("star") {
                Some(toml::Value::Array(a)) if !a.is_empty() => a,
                _ => return Err("[initial_data] kind = \"stars\" needs at least one [[initial_data.star]]".into()),
            };
            let mut stars = Vec::new();
            for (i, v) in list.iter().enumerate() {
                let sec = format!("initial_data.star {}", i + 1);
                let t = v.as_table().ok_or(format!("[[{sec}]] must be a table"))?;
                check_keys(t, &sec, &["k", "rho_c", "position", "velocity"])?;
                if eos.is_some() && t.contains_key("k") {
                    return Err(format!("[[{sec}]] k describes the single polytrope: leave it out with [initial_data] eos"));
                }
                let st = StarSpec {
                    k: num(t, &sec, "k", Some(100.0))?,
                    rho_c: num(t, &sec, "rho_c", None)?,
                    position: if t.contains_key("position") { vec3(t, &sec, "position")? } else { [0.0; 3] },
                    velocity: if t.contains_key("velocity") { vec3(t, &sec, "velocity")? } else { [0.0; 3] },
                };
                if !(st.k > 0.0 && st.rho_c > rho_atm) {
                    return Err(format!("[[{sec}]] need k > 0 and rho_c > rho_atm (got k = {}, rho_c = {})", st.k, st.rho_c));
                }
                let v2: f64 = st.velocity.iter().map(|v| v * v).sum();
                if v2 >= 0.81 {
                    return Err(format!("[[{sec}]] velocity {:?}: use a speed below 0.9", st.velocity));
                }
                stars.push(st);
            }
            if !(gamma > 1.0 && rho_atm > 0.0) {
                return Err(format!("[initial_data] stars: need gamma > 1 and rho_atm > 0 (got gamma = {gamma}, rho_atm = {rho_atm})"));
            }
            InitialDataSpec::Stars { gamma, rho_atm, stars, eos }
        }
        "xcts" => {
            check_keys(id, "initial_data", &["kind", "black_hole", "star", "omega", "lapse_at_puncture", "tolerance", "initial_gauge"])?;
            let black_holes = match id.get("black_hole") {
                None => Vec::new(),
                Some(toml::Value::Array(a)) => puncture_list(a, "black_hole")?,
                Some(_) => return Err("[initial_data] black_hole must be [[initial_data.black_hole]] tables".into()),
            };
            let star = match id.get("star") {
                None => None,
                Some(toml::Value::Table(t)) => {
                    check_keys(t, "initial_data.star", &["k", "gamma", "rho_c", "rho_atm", "eos", "gamma_th"])?;
                    let st = XctsStarSpec {
                        eos: eos_spec(t, "initial_data.star")?,
                        k: num(t, "initial_data.star", "k", Some(100.0))?,
                        gamma: num(t, "initial_data.star", "gamma", Some(2.0))?,
                        rho_c: num(t, "initial_data.star", "rho_c", None)?,
                        rho_atm: num(t, "initial_data.star", "rho_atm", Some(1e-10))?,
                    };
                    if !(st.k > 0.0 && st.gamma > 1.0 && st.rho_c > 0.0 && st.rho_atm > 0.0 && st.rho_atm < st.rho_c) {
                        return Err(format!("[initial_data.star] need k > 0, gamma > 1, 0 < rho_atm < rho_c (got k = {}, gamma = {}, rho_c = {}, rho_atm = {})", st.k, st.gamma, st.rho_c, st.rho_atm));
                    }
                    Some(st)
                }
                Some(_) => return Err("[initial_data.star] must be a table".into()),
            };
            match (black_holes.is_empty(), star.is_some()) {
                (true, false) => return Err("[initial_data] kind = \"xcts\" needs [[initial_data.black_hole]] entries or an [initial_data.star]".into()),
                (false, true) => return Err("[initial_data] kind = \"xcts\": black holes and a star together are not available yet".into()),
                _ => {}
            }
            let lapse_at_puncture = num(id, "initial_data", "lapse_at_puncture", Some(0.0))?;
            if !(0.0..=1.0).contains(&lapse_at_puncture) {
                return Err(format!("[initial_data] lapse_at_puncture = {lapse_at_puncture}: use 0 to 1"));
            }
            let tolerance = num(id, "initial_data", "tolerance", Some(1e-10))?;
            if !(tolerance > 0.0 && tolerance < 1e-3) {
                return Err(format!("[initial_data] tolerance = {tolerance}: use 0 < tolerance < 1e-3"));
            }
            let solved_gauge = match text(id, "initial_data", "initial_gauge", "xcts")? {
                "xcts" => true,
                "standard" => false,
                g => return Err(format!("[initial_data] initial_gauge = \"{g}\": use \"xcts\" (lapse and shift from the solve) or \"standard\" ([gauge] initial_lapse, zero shift)")),
            };
            InitialDataSpec::Xcts(XctsSpec { black_holes, star, omega: vec3(id, "initial_data", "omega")?, lapse_at_puncture, tolerance, solved_gauge })
        }
        "lorene" => {
            check_keys(id, "initial_data", &["kind", "file", "rho_atm", "initial_gauge", "star_centre"])?;
            let file = text(id, "initial_data", "file", "")?;
            if file.is_empty() {
                return Err("[initial_data] kind = \"lorene\" needs file = \"…\" (the values of lorene-export)".into());
            }
            let rho_atm = num(id, "initial_data", "rho_atm", Some(1e-10))?;
            if rho_atm <= 0.0 {
                return Err(format!("[initial_data] rho_atm = {rho_atm}: use a positive density"));
            }
            let gauge_from_data = match text(id, "initial_data", "initial_gauge", "lorene")? {
                "lorene" => true,
                "standard" => false,
                g => return Err(format!("[initial_data] initial_gauge = \"{g}\": use \"lorene\" (lapse and shift from the data set) or \"standard\" ([gauge] initial_lapse, zero shift)")),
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
                return Err(format!("[[initial_data.star_centre]]: {} given; a LORENE binary has two stars", star_centres.len()));
            }
            InitialDataSpec::Lorene(LoreneSpec { file: file.to_string(), rho_atm, gauge_from_data, star_centres })
        }
        "" => return Err("[initial_data] kind is required".into()),
        other => {
            let mut t = id.clone();
            t.remove("kind");
            InitialDataSpec::Other { kind: other.to_string(), table: t }
        }
    };
    let initial_data = fluid_section(&root, id, initial_data)?;
    // gauge
    let empty = toml::Table::new();
    let ga = match root.get("gauge") {
        Some(toml::Value::Table(t)) => t,
        Some(_) => return Err("[gauge] must be a table".into()),
        None => &empty,
    };
    check_keys(ga, "gauge", &["lapse", "shift", "eta", "kappa1", "kappa2", "initial_lapse", "scheme"])?;
    let lapse = text(ga, "gauge", "lapse", "1+log")?;
    let shift = text(ga, "gauge", "shift", "gamma-driver")?;
    let (evolve_lapse, harmonic) = match lapse {
        "1+log" => (true, false),
        "harmonic" => (true, true),
        "frozen" => (false, false),
        l => return Err(format!("[gauge] lapse: '{l}' (1+log, harmonic, frozen)")),
    };
    let (evolve_shift, harmonic_shift) = match shift {
        "gamma-driver" => (true, false),
        "harmonic" => (true, true),
        "frozen" => (false, false),
        s => return Err(format!("[gauge] shift: '{s}' (gamma-driver, harmonic, frozen)")),
    };
    let pre = match text(ga, "gauge", "initial_lapse", "one")? {
        "one" => false,
        "pre-collapsed" => true,
        v => return Err(format!("[gauge] initial_lapse: '{v}' (one, pre-collapsed)")),
    };
    let scheme = match text(ga, "gauge", "scheme", "z4c")? {
        "z4c" => crate::z4c::Scheme::Z4c,
        "ccz4" => crate::z4c::Scheme::Ccz4,
        "z4cc" => crate::z4c::Scheme::Z4cc,
        "bssn" => crate::z4c::Scheme::Bssn,
        v => return Err(format!("[gauge] scheme: '{v}' (z4c, ccz4, z4cc, bssn)")),
    };
    let bssn = scheme == crate::z4c::Scheme::Bssn;
    if bssn {
        // BSSN has no Θ and so no constraint damping: a κ would be silently ignored
        if let Some(k) = ["kappa1", "kappa2"].into_iter().find(|k| ga.contains_key(*k)) {
            return Err(format!("[gauge] {k}: BSSN (scheme = \"bssn\") has no constraint damping"));
        }
    }
    let d = crate::z4c::Z4cParams::default();
    let gauge = GaugeSpec {
        params: crate::z4c::Z4cParams {
            kappa1: if bssn { 0.0 } else { num(ga, "gauge", "kappa1", Some(d.kappa1))? },
            kappa2: if bssn { 0.0 } else { num(ga, "gauge", "kappa2", Some(d.kappa2))? },
            eta: num(ga, "gauge", "eta", Some(d.eta))?,
            evolve_lapse,
            harmonic,
            evolve_shift,
            harmonic_shift,
            driver_unit: false,
            scheme,
        },
        pre_collapsed_lapse: pre,
    };
    // evolution
    let ev = table(&root, "evolution")?;
    check_keys(ev, "evolution", &["t_end", "courant", "dissipation", "cowling", "device", "fluid_excision_lapse", "fluid_reconstruction", "fluid_riemann", "fluid_positivity", "atm_threshold", "atm_reset_below", "atm_cold_below", "atm_profile", "atm_pressure_floor"])?;
    let fluid_scheme = {
        use crate::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
        let reconstruction = match ev.get("fluid_reconstruction") {
            None => Reconstruction::default(),
            Some(v) => v.as_str().and_then(Reconstruction::parse).ok_or("[evolution] fluid_reconstruction: \"mc\", \"wenoz\", \"ppm\" or \"mp5\"")?,
        };
        let riemann = match ev.get("fluid_riemann") {
            None => Riemann::default(),
            Some(v) => v.as_str().and_then(Riemann::parse).ok_or("[evolution] fluid_riemann: \"hlle\" or \"hllc\"")?,
        };
        let positivity = match ev.get("fluid_positivity") {
            None => false,
            Some(v) => v.as_bool().ok_or("[evolution] fluid_positivity: true or false")?,
        };
        FluidScheme { reconstruction, riemann, positivity }
    };
    let scheme_given = ["fluid_reconstruction", "fluid_riemann", "fluid_positivity"].iter().any(|k| ev.contains_key(*k));
    let atmosphere = {
        let d = crate::fluid3d::Atmosphere::default();
        let threshold = num(ev, "evolution", "atm_threshold", Some(d.threshold))?;
        if threshold.is_nan() || threshold < 1.0 {
            return Err(format!("[evolution] atm_threshold = {threshold}: use 1 or more (a cell with D at or below threshold × rho_atm is reset)"));
        }
        let density = |key: &str| -> Result<Option<f64>, String> {
            match ev.get(key) {
                None => Ok(None),
                Some(_) => {
                    let v = num(ev, "evolution", key, None)?;
                    if v.is_nan() || v <= 0.0 {
                        return Err(format!("[evolution] {key} = {v}: use a positive value"));
                    }
                    Ok(Some(v))
                }
            }
        };
        let (reset_below, cold_below) = (density("atm_reset_below")?, density("atm_cold_below")?);
        if let (Some(r), Some(c)) = (reset_below, cold_below)
            && r > c
        {
            return Err(format!("[evolution] atm_reset_below = {r} is above atm_cold_below = {c}"));
        }
        let profile = match ev.get("atm_profile") {
            None => None,
            Some(v) => {
                let t = v.as_table().ok_or("[evolution] atm_profile: a table { r0 = …, power = … }")?;
                check_keys(t, "evolution.atm_profile", &["r0", "power"])?;
                let (r0, power) = (num(t, "evolution.atm_profile", "r0", None)?, num(t, "evolution.atm_profile", "power", None)?);
                if !(r0 > 0.0 && power >= 0.0) {
                    return Err(format!("[evolution] atm_profile: need r0 > 0 and power ≥ 0 (got r0 = {r0}, power = {power})"));
                }
                Some((r0, power))
            }
        };
        let pressure_floor = density("atm_pressure_floor")?;
        crate::fluid3d::Atmosphere { threshold, reset_below, cold_below, profile, pressure_floor }
    };
    let atm_given = ["atm_threshold", "atm_reset_below", "atm_cold_below", "atm_profile", "atm_pressure_floor"].iter().any(|k| ev.contains_key(*k));
    let device = match ev.get("device") {
        None => "cpu".to_string(),
        Some(v) => match v.as_str() {
            Some(d @ ("cpu" | "gpu")) => d.to_string(),
            _ => return Err("[evolution] device: \"cpu\" or \"gpu\"".into()),
        },
    };
    let cowling = match ev.get("cowling") {
        None => false,
        Some(v) => v.as_bool().ok_or("[evolution] cowling: true or false")?,
    };
    let evolution = EvolutionSpec {
        t_end: num(ev, "evolution", "t_end", None)?,
        courant: num(ev, "evolution", "courant", Some(0.25))?,
        dissipation: num(ev, "evolution", "dissipation", Some(0.1))?,
        cowling,
        device,
        fluid_excision_lapse: match ev.get("fluid_excision_lapse") {
            None => None,
            Some(_) => Some(num(ev, "evolution", "fluid_excision_lapse", None)?),
        },
        fluid_scheme,
        atmosphere,
        neutrinos: neutrinos_section(&root, &initial_data)?,
        mhd: parse_fluid(&root)?,
    };
    // the Gamma driver's damping −η β^i is stiff: with the explicit Runge–Kutta schemes (third order for fluids on
    // refined grids, fourth order otherwise; stable on the negative real axis to about −2.5 and −2.8) η times the
    // coarsest step must stay below that, or β grows by a large factor every coarse step (a binary-neutron-star
    // run with η = 2 and a coarsest step of 6 failed at its second step, 15 Dec 2026)
    let p = &gauge.params;
    if p.evolve_shift && !p.harmonic_shift && p.eta * evolution.courant * grid.spacing > 2.0 {
        return Err(format!(
            "[gauge] eta = {} with a coarsest time step of {} (courant × spacing): η·Δt = {:.2} makes the Gamma driver's damping unstable on the coarsest level; keep η·Δt ≤ 2 (eta ≤ {:.3} here)",
            p.eta,
            evolution.courant * grid.spacing,
            p.eta * evolution.courant * grid.spacing,
            2.0 / (evolution.courant * grid.spacing)
        ));
    }
    if atm_given && !initial_data.is_star() {
        return Err("[evolution] atm_threshold, atm_reset_below, atm_cold_below, atm_profile and atm_pressure_floor apply to fluids only".into());
    }
    if let Some(m) = &evolution.mhd {
        if !matches!(initial_data, InitialDataSpec::Tov { .. } | InitialDataSpec::Stars { .. } | InitialDataSpec::Lorene(_)) {
            return Err("[fluid] mhd = true needs stars evolved with the cell-centred fluid: initial_data kind = \"tov\", \"stars\" or \"lorene\"".into());
        }
        if evolution.fluid_scheme.riemann != crate::fluid_scheme::Riemann::Hlle {
            return Err("[fluid] mhd = true takes the HLLE Riemann solver (as IllinoisGRMHD, Etienne et al. 2015, eq. 25): remove [evolution] fluid_riemann = \"hllc\" (HLLC is for hydrodynamics)".into());
        }
        if m.xi.is_some_and(|x| x.is_nan() || x < 0.0) {
            return Err("[fluid] xi: the gauge damping (1/length) must be 0 or more".into());
        }
    }
    if scheme_given && !initial_data.is_star() {
        return Err("[evolution] fluid_reconstruction, fluid_riemann and fluid_positivity apply to fluids (initial_data kind = \"tov\", \"stars\", or \"xcts\" with a star) only".into());
    }
    if let Some(f) = grid.follow {
        let n = match &initial_data {
            InitialDataSpec::Punctures(p, _) => p.len(),
            InitialDataSpec::Xcts(x) if !x.black_holes.is_empty() => x.black_holes.len(),
            InitialDataSpec::Tov { .. } | InitialDataSpec::Stars { .. } => initial_data.star_positions().len(),
            InitialDataSpec::Lorene(x) if !x.star_centres.is_empty() => x.star_centres.len(),
            InitialDataSpec::Lorene(_) => return Err("[grid] follow with kind = \"lorene\" needs the stars' centres: two [[initial_data.star_centre]] entries (lorene-export --centres RESU.d prints them)".into()),
            _ => return Err("[grid] follow needs initial_data kind = \"punctures\" (or \"xcts\" with black holes) or stars (\"tov\", \"stars\", \"lorene\")".into()),
        };
        if let Follow::Puncture(k) = f {
            if k > n {
                let what = if initial_data.is_star() { "stars" } else { "punctures" };
                return Err(format!("[grid] follow = {k}, but there are {n} {what}"));
            }
        }
    }
    if let Some(a) = &grid.adaptive {
        if a.puncture_points > 0 && initial_data.puncture_positions().is_empty() {
            return Err("[grid] puncture_points needs punctures (initial_data kind = \"punctures\", or \"xcts\" with black holes)".into());
        }
        if a.settings.criterion == crate::refinement_tree::Criterion::None && a.puncture_points == 0 {
            return Err("[grid] adaptive with criterion = \"none\" needs puncture_points (or nothing would be tagged)".into());
        }
    }
    if evolution.device == "gpu" && matches!(initial_data, InitialDataSpec::Other { .. }) {
        return Err("[evolution] device = \"gpu\" is available for the package's kinds (flat, punctures, tov), not for a study's".into());
    }
    if cowling && !initial_data.is_star() {
        return Err("[evolution] cowling applies to fluids (initial_data kind = \"tov\" or \"lorene\", or \"xcts\" with a star) only".into());
    }
    if let Some(a) = evolution.fluid_excision_lapse {
        if !initial_data.is_star() {
            return Err("[evolution] fluid_excision_lapse applies to fluids (initial_data kind = \"tov\" or \"lorene\", or \"xcts\" with a star) only".into());
        }
        if !(0.0..1.0).contains(&a) {
            return Err(format!("[evolution] fluid_excision_lapse = {a}: use 0 (off) up to below 1 (0.2 is the usual choice)"));
        }
    }
    if initial_data.is_star() && grid.levels != 1 {
        if matches!(initial_data, InitialDataSpec::Xcts(_)) {
            return Err(format!("[grid] levels = {}: an XCTS star runs on one level (its solve is on one grid); kind = \"tov\" or \"stars\" run on refined levels", grid.levels));
        }
        if grid.adaptive.is_some() {
            return Err("[grid] adaptive: adaptive refinement with fluids is planned; use fixed or moving boxes (follow, chains_from)".into());
        }
    }
    if !(evolution.courant > 0.0 && evolution.courant <= 0.5) {
        return Err(format!("[evolution] courant = {}: use 0 < courant ≤ 0.5", evolution.courant));
    }
    // observers
    let mut observe = Vec::new();
    match root.get("observe") {
        None => {}
        Some(toml::Value::Array(a)) => {
            for (i, o) in a.iter().enumerate() {
                let sec = format!("observe {}", i + 1);
                let t = o.as_table().ok_or(format!("[[{sec}]] must be a table"))?;
                let kind = text(t, &sec, "kind", "")?;
                if !OBSERVER_KINDS.contains(&kind) {
                    return Err(format!("[[{sec}]] kind: '{kind}' (one of {})", OBSERVER_KINDS.join(", ")));
                }
                let every = num(t, &sec, "every", Some(1.0))?;
                let keys = t.iter().filter(|(k, _)| k.as_str() != "kind" && k.as_str() != "every").map(|(k, v)| (k.clone(), v.clone())).collect();
                observe.push(ObserveSpec { kind: kind.to_string(), every, keys });
            }
        }
        Some(_) => return Err("observe must be [[observe]] tables".into()),
    }
    if let Some(i) = observe.iter().position(|o| o.kind == "neutrinos")
        && evolution.neutrinos.is_none()
    {
        return Err(format!("[[observe {}]] kind = \"neutrinos\" needs [neutrinos] scheme = \"leakage\" or \"m1\"", i + 1));
    }
    Ok(RunFile { grid, initial_data, gauge, evolution, observe })
}

/// The neutrino scheme of a run (`[neutrinos]`, roadmap 0.10).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum NeutrinoSpec {
    /// Leakage ([`crate::neutrinos`]).
    Leakage(crate::neutrinos::Leakage),
    /// Two-moment transport ([`crate::m1`]).
    M1(crate::m1::M1),
}

impl NeutrinoSpec {
    /// The rates' processes (both schemes use the leakage's rates).
    pub fn rates(&self) -> &crate::neutrinos::Leakage {
        match self {
            Self::Leakage(l) => l,
            Self::M1(m) => &m.rates,
        }
    }
}

/// The `[neutrinos]` section (roadmap 0.10): `scheme = "leakage"`, `"m1"` (or `"none"`), and optionally
/// `processes` (a list of "beta", "pair", "plasmon", "bremsstrahlung"; all by default); for leakage `sweeps`
/// (optical-depth sweeps per box step, 1), `initial_sweeps` (2048) and `initial_tolerance` (10⁻⁸) for the depths at
/// the start, `diffusion_factor` (6); for M1 `closure` ("minerbo" or "eddington"), `opacity_correction` (true),
/// `correction_max` (100), `tolerance` (10⁻¹⁰) and `iterations` (30) of the implicit sources' Newton solve, `initial`
/// ("zero" or "equilibrium"), `weak_equilibrium` (true: R22's second blackbody). Needs a tabulated EOS ([fluid.eos]).
fn neutrinos_section(root: &toml::Table, initial_data: &InitialDataSpec) -> Result<Option<NeutrinoSpec>, String> {
    let Some(n) = root.get("neutrinos") else { return Ok(None) };
    let n = n.as_table().ok_or("[neutrinos] must be a table")?;
    let scheme = match text(n, "neutrinos", "scheme", "")? {
        "none" => {
            if n.len() > 1 {
                return Err("[neutrinos] scheme = \"none\" takes no other keys".into());
            }
            return Ok(None);
        }
        "" => return Err("[neutrinos] scheme is required (\"leakage\", \"m1\" or \"none\")".into()),
        k @ ("leakage" | "m1") => k,
        k => return Err(format!("[neutrinos] scheme = \"{k}\": \"leakage\", \"m1\" or \"none\"")),
    };
    if scheme == "leakage" {
        check_keys(n, "neutrinos", &["scheme", "sweeps", "initial_sweeps", "initial_tolerance", "diffusion_factor", "processes"])?;
    } else {
        check_keys(n, "neutrinos", &["scheme", "processes", "closure", "opacity_correction", "correction_max", "tolerance", "iterations", "initial", "weak_equilibrium"])?;
    }
    let tabulated = match initial_data {
        InitialDataSpec::Tov { eos: Some(e), .. } | InitialDataSpec::Stars { eos: Some(e), .. } => e.table.is_some(),
        _ => false,
    };
    if !tabulated {
        return Err(format!("[neutrinos] {scheme} needs a tabulated equation of state: [fluid.eos] kind = \"tabulated\" (with initial_data kind = \"tov\" or \"stars\")"));
    }
    let d = crate::neutrinos::Leakage::default();
    let mut lk = if scheme == "leakage" {
        crate::neutrinos::Leakage {
            sweeps: int(n, "neutrinos", "sweeps", Some(d.sweeps))?,
            initial_sweeps: int(n, "neutrinos", "initial_sweeps", Some(d.initial_sweeps))?,
            initial_tolerance: num(n, "neutrinos", "initial_tolerance", Some(d.initial_tolerance))?,
            diffusion: num(n, "neutrinos", "diffusion_factor", Some(d.diffusion))?,
            ..d
        }
    } else {
        d
    };
    if lk.sweeps == 0 {
        return Err("[neutrinos] sweeps must be at least 1".into());
    }
    if lk.initial_tolerance.is_nan() || lk.diffusion.is_nan() || lk.initial_tolerance <= 0.0 || lk.diffusion <= 0.0 {
        return Err("[neutrinos] initial_tolerance and diffusion_factor must be positive".into());
    }
    if let Some(v) = n.get("processes") {
        let a = v.as_array().ok_or("[neutrinos] processes: a list of \"beta\", \"pair\", \"plasmon\", \"bremsstrahlung\"")?;
        lk.beta = false;
        lk.pair = false;
        lk.plasmon = false;
        lk.bremsstrahlung = false;
        for p in a {
            match p.as_str() {
                Some("beta") => lk.beta = true,
                Some("pair") => lk.pair = true,
                Some("plasmon") => lk.plasmon = true,
                Some("bremsstrahlung") => lk.bremsstrahlung = true,
                _ => return Err(format!("[neutrinos] processes: '{p}' (one of \"beta\", \"pair\", \"plasmon\", \"bremsstrahlung\")")),
            }
        }
    }
    if scheme == "leakage" {
        return Ok(Some(NeutrinoSpec::Leakage(lk)));
    }
    let dm = crate::m1::M1::default();
    let closure = match text(n, "neutrinos", "closure", "minerbo")? {
        "minerbo" => crate::m1::ClosureKind::Minerbo,
        "eddington" => crate::m1::ClosureKind::Eddington,
        k => return Err(format!("[neutrinos] closure = \"{k}\": \"minerbo\" or \"eddington\"")),
    };
    let initial = match text(n, "neutrinos", "initial", "zero")? {
        "zero" => crate::m1::Initial::Zero,
        "equilibrium" => crate::m1::Initial::Equilibrium,
        k => return Err(format!("[neutrinos] initial = \"{k}\": \"zero\" or \"equilibrium\"")),
    };
    let opacity_correction = match n.get("opacity_correction") {
        None => dm.opacity_correction,
        Some(toml::Value::Boolean(b)) => *b,
        Some(_) => return Err("[neutrinos] opacity_correction must be true or false".into()),
    };
    let weak_equilibrium = match n.get("weak_equilibrium") {
        None => dm.weak_equilibrium,
        Some(toml::Value::Boolean(b)) => *b,
        Some(_) => return Err("[neutrinos] weak_equilibrium must be true or false".into()),
    };
    let m = crate::m1::M1 {
        rates: lk,
        closure,
        opacity_correction,
        correction_max: num(n, "neutrinos", "correction_max", Some(dm.correction_max))?,
        tolerance: num(n, "neutrinos", "tolerance", Some(dm.tolerance))?,
        iterations: int(n, "neutrinos", "iterations", Some(dm.iterations))?,
        initial,
        weak_equilibrium,
    };
    if m.correction_max.is_nan() || m.correction_max < 1.0 {
        return Err("[neutrinos] correction_max must be at least 1".into());
    }
    if !(m.tolerance > 0.0 && m.tolerance < 1e-2) || m.iterations == 0 {
        return Err("[neutrinos] tolerance must lie in (0, 0.01) and iterations be at least 1".into());
    }
    Ok(Some(NeutrinoSpec::M1(m)))
}

/// The `[fluid]` section (roadmap 0.10): `mhd = true` turns the magnetic field on ([`crate::mhd`]), with the initial
/// field `a_b`, `b_max` or `e_mag` (none: B = 0), `p_cut` (fraction of the central pressure, default 0.04), `n_s`
/// (default 2) and the gauge damping `xi` (default 1.5/Δt of the coarsest level).
fn parse_fluid(root: &toml::Table) -> Result<Option<crate::mhd::MhdSpec>, String> {
    let Some(v) = root.get("fluid") else { return Ok(None) };
    let t = v.as_table().ok_or("[fluid] must be a table")?;
    check_keys(t, "fluid", &["eos", "mhd", "a_b", "b_max", "e_mag", "p_cut", "n_s", "xi", "w_max", "p_limits", "a_outer"])?;
    let mhd = match t.get("mhd") {
        None => false,
        Some(v) => v.as_bool().ok_or("[fluid] mhd: true or false")?,
    };
    if !mhd {
        if t.keys().any(|k| k != "mhd" && k != "eos") {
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
    let outer_extrapolate = match t.get("a_outer").map(|v| v.as_str()) {
        None | Some(Some("extrapolate")) => true,
        Some(Some("fixed")) => false,
        _ => return Err("[fluid] a_outer: \"extrapolate\" (linear, as IllinoisGRMHD) or \"fixed\" (the initial values)".into()),
    };
    Ok(Some(crate::mhd::MhdSpec { field: crate::mhd::InitialField { a_b, b_max, e_mag, p_cut, n_s }, xi: opt("xi")?, w_max, p_limits, outer_extrapolate }))
}

/// Whether `text` is a format-2 file (so callers can dispatch format 1 to a study's reader).
pub fn is_format_2(text_in: &str) -> bool {
    text_in.parse::<toml::Table>().ok().and_then(|t| t.get("format").and_then(|v| v.as_integer())) == Some(FORMAT)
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
radius = 10.0
"#;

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
        assert!(r.gauge.pre_collapsed_lapse && r.gauge.params == crate::z4c::Z4cParams::default());
        assert_eq!(r.evolution.courant, 0.25);
        assert_eq!(r.observe.len(), 2);
        assert_eq!(r.observe[1].every, 1.0);
        assert_eq!(r.observe[0].keys.get("level").and_then(|v| v.as_integer()), Some(3));
        assert!(is_format_2(EXAMPLE));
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

    /// `solver = "spectral"` with its resolution keys (defaults where omitted); the default solver keeps
    /// the checkpoint identity of runs from before 2l.
    #[test]
    fn spectral_puncture_solver() {
        let fd = parse(EXAMPLE).unwrap();
        let id = format!("{:?}", fd.initial_data);
        assert!(id.starts_with("Punctures([PunctureSpec {") && id.ends_with("}])"), "{id}");
        let r = parse(&EXAMPLE.replacen("kind = \"punctures\"", "kind = \"punctures\"\nsolver = \"spectral\"\nn_a = 30\nn_phi = 12", 1)).unwrap();
        assert!(format!("{:?}", r.initial_data).ends_with("}], Spectral(SpectralResolution { n_a: 30, n_b: 40, n_phi: 12 }))"));
        let d = crate::two_punctures::SpectralResolution::default();
        match r.initial_data {
            InitialDataSpec::Punctures(_, PunctureSolver::Spectral(res)) => {
                assert_eq!(res, crate::two_punctures::SpectralResolution { n_a: 30, n_b: d.n_b, n_phi: 12 });
            }
            other => panic!("{other:?}"),
        }
    }

    /// `[evolution] fluid_excision_lapse`: absent by default (the runner uses fluid3d::DEFAULT_EXCISION_LAPSE) and
    /// then not part of the checkpoint identity, so checkpoints of earlier runs stay valid; for fluids only, in
    /// [0, 1).
    #[test]
    fn fluid_excision_lapse() {
        let star = "format = 2\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\n[evolution]\nt_end = 1.0\n";
        let r = parse(star).unwrap();
        assert_eq!(r.evolution.fluid_excision_lapse, None);
        assert_eq!(format!("{:?}", r.evolution), "EvolutionSpec { t_end: 1.0, courant: 0.25, dissipation: 0.1, cowling: false, device: \"cpu\" }");
        let r = parse(&format!("{star}fluid_excision_lapse = 0.1\n")).unwrap();
        assert_eq!(r.evolution.fluid_excision_lapse, Some(0.1));
        assert!(format!("{:?}", r.evolution).ends_with("fluid_excision_lapse: 0.1 }"));
        assert_eq!(parse(&format!("{star}fluid_excision_lapse = 0\n")).unwrap().evolution.fluid_excision_lapse, Some(0.0));
        assert!(parse(&format!("{star}fluid_excision_lapse = 1.5\n")).unwrap_err().contains("fluid_excision_lapse = 1.5"));
        assert!(parse(&EXAMPLE.replacen("t_end = 60.0", "t_end = 60.0\nfluid_excision_lapse = 0.2", 1)).unwrap_err().contains("applies to fluids"));
    }

    /// The equation of state of stars (roadmap 5e): absent, the polytrope as before 0.9 (and the checkpoint identity
    /// unchanged); `eos = "sly"` with `gamma_th`, or explicit pieces, for `tov`, `stars` and the XCTS star; k and
    /// gamma are refused alongside, and gamma_th without a piecewise eos.
    #[test]
    fn star_equation_of_state() {
        let star = "format = 2\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\n[evolution]\nt_end = 1.0\n";
        let r = parse(star).unwrap();
        assert_eq!(format!("{:?}", r.initial_data), "Tov { k: 100.0, gamma: 2.0, rho_c: 0.00128, rho_atm: 1e-10, pressure_factor: 1.0, velocity: 0.0 }");
        assert_eq!(r.initial_data.fluid_eos(), Some(crate::eos::Eos::GammaLaw(crate::fluid::GammaLaw { gamma: 2.0 })));
        assert_eq!(parse(&star.replace("rho_c = 1.28e-3", "rho_c = 1.28e-3\neos = \"polytrope\"")).unwrap().initial_data, r.initial_data);
        let sly = parse(&star.replace("rho_c = 1.28e-3", "rho_c = 1.45e-3\neos = \"sly\"\ngamma_th = 1.8")).unwrap();
        match &sly.initial_data {
            InitialDataSpec::Tov { eos: Some(e), .. } => {
                assert_eq!((e.name.as_str(), e.gamma_th), ("sly", 1.8))
            }
            other => panic!("{other:?}"),
        }
        assert!(format!("{:?}", sly.initial_data).contains("eos: EosSpec { name: \"sly\""));
        let d = crate::runner::describe(&sly);
        assert!(d.contains("equation of state: piecewise polytrope with 7 piece(s)") && d.contains("Gamma_th = 1.8"), "{d}");
        let pieces = parse(&star.replace("rho_c = 1.28e-3", "rho_c = 1.28e-3\neos = { k0 = 100.0, gammas = [2.0, 2.5], densities = [1e-3] }")).unwrap();
        match pieces.initial_data.fluid_eos() {
            Some(crate::eos::Eos::Hybrid(h)) => {
                assert_eq!((h.cold.n, h.gamma_th, h.cold.k[0]), (2, 1.75, 100.0))
            }
            other => panic!("{other:?}"),
        }
        for (bad, msg) in [
            ("eos = \"sly\"\nk = 100.0", "k describes the single polytrope"),
            ("eos = \"nonesuch\"", "unknown equation of state 'nonesuch'"),
            ("gamma_th = 1.75", "gamma_th applies to a piecewise-polytropic eos only"),
            ("eos = \"sly\"\ngamma_th = 0.9", "gamma_th = 0.9"),
            ("eos = { k0 = 100.0, gammas = [2.0, 2.5], densities = [] }", "one dividing density fewer"),
        ] {
            let e = parse(&star.replace("rho_c = 1.28e-3", &format!("rho_c = 1.28e-3\n{bad}"))).unwrap_err();
            assert!(e.contains(msg), "{bad}: {e}");
        }
        let stars = "format = 2\n[grid]\nspacing = 0.5\npoints = 41\nlevels = 2\n[initial_data]\nkind = \"stars\"\neos = \"apr4\"\n[[initial_data.star]]\nrho_c = 1.4e-3\n[evolution]\nt_end = 1.0\n";
        assert!(matches!(parse(stars).unwrap().initial_data.fluid_eos(), Some(crate::eos::Eos::Hybrid(_))));
        assert!(parse(&stars.replace("rho_c = 1.4e-3", "rho_c = 1.4e-3\nk = 100.0")).unwrap_err().contains("k describes the single polytrope"));
        let xcts = "format = 2\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"xcts\"\n[initial_data.star]\nrho_c = 1.45e-3\neos = \"sly\"\n[evolution]\nt_end = 1.0\n";
        let x = parse(xcts).unwrap();
        assert!(matches!(x.initial_data.fluid_eos(), Some(crate::eos::Eos::Hybrid(_))));
        let plain = parse(&xcts.replace("eos = \"sly\"\n", "")).unwrap();
        assert!(format!("{:?}", plain.initial_data).contains("star: Some(XctsStarSpec { k: 100.0, gamma: 2.0, rho_c: 0.00145, rho_atm: 1e-10 })"), "{:?}", plain.initial_data);
    }

    /// `kind = "lorene"`: its keys, defaults and refusals.
    #[test]
    fn lorene_initial_data() {
        let base = "format = 2\n[grid]\nspacing = 1.0\npoints = 61\n[evolution]\nt_end = 1.0\n[initial_data]\nkind = \"lorene\"\n";
        let rf = parse(&format!("{base}file = \"bns.values\"\n")).unwrap();
        assert_eq!(rf.initial_data, InitialDataSpec::Lorene(LoreneSpec { file: "bns.values".into(), rho_atm: 1e-10, gauge_from_data: true, star_centres: Vec::new() }));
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

    /// `[evolution] fluid_reconstruction`, `fluid_riemann`, `fluid_positivity` (roadmap 5d): the default scheme when
    /// absent (and then not in the checkpoint identity, so earlier runs' checkpoints stay valid); the names parsed,
    /// others rejected; fluids only.
    #[test]
    fn fluid_scheme_keys() {
        use crate::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
        let star = "format = 2\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\n[evolution]\nt_end = 1.0\n";
        let r = parse(star).unwrap();
        assert!(r.evolution.fluid_scheme.is_default());
        assert!(!format!("{:?}", r.evolution).contains("fluid_scheme"));
        let r = parse(&format!("{star}fluid_reconstruction = \"wenoz\"\nfluid_riemann = \"hllc\"\nfluid_positivity = true\n")).unwrap();
        assert_eq!(r.evolution.fluid_scheme, FluidScheme { reconstruction: Reconstruction::WenoZ, riemann: Riemann::Hllc, positivity: true });
        assert!(format!("{:?}", r.evolution).contains("fluid_scheme: FluidScheme { reconstruction: WenoZ, riemann: Hllc, positivity: true }"));
        for (k, rec) in [("mc", Reconstruction::Mc), ("ppm", Reconstruction::Ppm), ("mp5", Reconstruction::Mp5)] {
            assert_eq!(parse(&format!("{star}fluid_reconstruction = \"{k}\"\n")).unwrap().evolution.fluid_scheme.reconstruction, rec);
        }
        // naming the default explicitly is the default (the same checkpoint identity)
        let r = parse(&format!("{star}fluid_reconstruction = \"mc\"\nfluid_riemann = \"hlle\"\nfluid_positivity = false\n")).unwrap();
        assert!(!format!("{:?}", r.evolution).contains("fluid_scheme"));
        assert!(parse(&format!("{star}fluid_reconstruction = \"weno7\"\n")).unwrap_err().contains("fluid_reconstruction"));
        assert!(parse(&format!("{star}fluid_riemann = \"roe\"\n")).unwrap_err().contains("fluid_riemann"));
        assert!(parse(&format!("{star}fluid_positivity = 1\n")).unwrap_err().contains("fluid_positivity"));
        assert!(parse(&EXAMPLE.replacen("t_end = 60.0", "t_end = 60.0\nfluid_riemann = \"hllc\"", 1)).unwrap_err().contains("apply to fluids"));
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
        assert!(parse(&format!("{star}fluid_riemann = \"hllc\"\n[fluid]\nmhd = true\n")).unwrap_err().contains("HLLE"));
        assert!(parse(&format!("{star}device = \"gpu\"\n[fluid]\nmhd = true\n")).unwrap().evolution.mhd.is_some());
        assert!(parse(&format!("{EXAMPLE}\n[fluid]\nmhd = true\n")).unwrap_err().contains("needs stars"));
    }

    /// `[evolution] atm_threshold`, `atm_reset_below`, `atm_cold_below`, `atm_profile`, `atm_pressure_floor`: the
    /// default treatment when absent (and then not in the checkpoint identity); the values parsed, bad ones refused;
    /// fluids only.
    #[test]
    fn atmosphere_keys() {
        use crate::fluid3d::Atmosphere;
        let star = "format = 2\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\n[evolution]\nt_end = 1.0\n";
        let r = parse(star).unwrap();
        assert!(r.evolution.atmosphere.is_default() && !format!("{:?}", r.evolution).contains("atmosphere"));
        // naming the default threshold is the default
        assert!(!format!("{:?}", parse(&format!("{star}atm_threshold = 100\n")).unwrap().evolution).contains("atmosphere"));
        let r = parse(&format!("{star}atm_threshold = 1\natm_reset_below = 1e-6\natm_cold_below = 1e-4\natm_profile = {{ r0 = 60.0, power = 3 }}\natm_pressure_floor = 1e-22\n")).unwrap();
        let want = Atmosphere { threshold: 1.0, reset_below: Some(1e-6), cold_below: Some(1e-4), profile: Some((60.0, 3.0)), pressure_floor: Some(1e-22) };
        assert_eq!(r.evolution.atmosphere, want);
        assert!(format!("{:?}", r.evolution).contains("atmosphere: Atmosphere { threshold: 1.0"));
        for (bad, msg) in [
            ("atm_threshold = 0.5", "atm_threshold = 0.5"),
            ("atm_reset_below = 0", "atm_reset_below = 0"),
            ("atm_reset_below = 1e-4\natm_cold_below = 1e-6", "is above atm_cold_below"),
            ("atm_profile = { r0 = 60.0 }", "power is required"),
            ("atm_profile = { r0 = -1.0, power = 3 }", "need r0 > 0"),
            ("atm_profile = { r0 = 1.0, power = 3, centre = 0 }", "unknown key 'centre'"),
            ("atm_pressure_floor = -1e-20", "atm_pressure_floor"),
        ] {
            let e = parse(&format!("{star}{bad}\n")).unwrap_err();
            assert!(e.contains(msg), "{bad}: {e}");
        }
        assert!(parse(&EXAMPLE.replacen("t_end = 60.0", "t_end = 60.0\natm_threshold = 1", 1)).unwrap_err().contains("apply to fluids"));
    }

    /// A kind the package does not know is kept for a study's crate to interpret.
    #[test]
    fn study_kinds_are_passed_through() {
        let t = EXAMPLE.replace("kind = \"punctures\"", "kind = \"pump-train\"\namplitude = 0.04\n#").replace("[[initial_data.puncture]]", "#").replace("mass = 0.5", "#").replace("position = [0.0, 0.0, 1.0]", "#").replace("position = [0.0, 0.0, -1.0]", "#");
        match parse(&t).unwrap().initial_data {
            InitialDataSpec::Other { kind, table } => {
                assert_eq!(kind, "pump-train");
                assert_eq!(table.get("amplitude").and_then(|v| v.as_float()), Some(0.04));
            }
            other => panic!("{other:?}"),
        }
    }

    /// Format policy (roadmap 6x-f): every format-2 run file in the repository parses with the current reader,
    /// so a format change cannot silently break the repository's own runs. Skipped outside the repository
    /// (e.g. in the crate published on crates.io).
    #[test]
    fn every_repository_run_file_parses() {
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
        let dirs = ["benchmarks/runs", "studies"];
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
            if is_format_2(&text) {
                n += 1;
                if let Err(e) = parse(&text) {
                    bad.push(format!("{}: {e}", f.display()));
                }
            }
        }
        assert!(n > 0, "no format-2 run files found");
        assert!(bad.is_empty(), "run files that no longer parse:\n{}", bad.join("\n"));
    }
}
