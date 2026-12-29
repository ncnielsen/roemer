//! Run files (format 4): any evolution the library can do, described in TOML. Three lines come first: `format`, the version of the
//! program whose `defaults` hold, and the `system` that is evolved. Then the blocks.
//!
//! ```toml
//! format = 4
//! defaults = "0.17"
//! system = "vacuum"
//! [grid]
//! spacing = 0.5            # of level 1, the coarsest
//! points = 49              # per side of every box
//! levels = 3               # nested boxes, the spacing halved from each to the next
//! [initial_data]
//! kind = "punctures"
//! [[initial_data.puncture]]
//! bare_mass = 1.25
//! position = [0.0625, 0.0625, 0.0625]
//! [gauge]
//! initial = "pre_collapsed"
//! eta = 1.6
//! [evolution]
//! t_end = 40.0
//! [evolution.damping]
//! kappa1 = 0.016
//! [[observe]]
//! kind = "constraints"
//! every = 1.0
//! ```
//!
//! Every key, with its values, its default and when it counts, is a row of the table of keys ([`crate::run::registry::KeySpec`]); the guide's
//! chapters "Run files" and "Every key of a run file" tell and list them. [`parse_in`] reads a file against the rows of a
//! [`crate::run::registry::Registry`] and gives a [`RunFile`], the settings of a run; everything that is wrong with the file is in its error.
//! The generalized harmonic formulation and scalar–Gauss–Bonnet gravity have settings of their own ([`crate::spacetime::gh::runfile`],
//! [`crate::spacetime::sgb::runfile`]), read from the same format through tables of their own.
//!
//! Levels are counted from 1 in a file, the coarsest; the types here count the levels *above* it, as the trees of boxes do.

use crate::error::ResultExt;
use crate::run::checkpoint::identity::Identity;
use crate::run::registry::keys::{one_message, File, Keys, Version};
use crate::run::registry::{table as rows, Registry, Start};
use std::collections::BTreeMap;
use std::path::Path;

/// The format of run files.
pub const FORMAT: i64 = 4;

pub(crate) mod checks;
#[cfg(test)]
mod every_key;
mod no_effect;

/// The `[grid]` section.
#[derive(Clone, Debug, PartialEq)]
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
    /// Adaptive refinement (`[grid.adaptive]`): the boxes of the finer levels are rebuilt from an error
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
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct XctsStarSpec {
    pub k: f64,
    pub gamma: f64,
    pub rho_c: f64,
    pub rho_atm: f64,
    pub eos: Option<EosSpec>,
}

/// A star's equation of state other than the single polytrope: `[fluid.eos] name = "sly"` (built in,
/// [`crate::hydro::eos::builtin_names`]) or `[fluid.eos] kind = "piecewise", k0 = …, gammas = […], densities = […]` (explicit
/// pieces, G = c = M_sun = 1), with the thermal index `[fluid.eos] gamma_th` (default 1.75). Left out (or
/// `eos = "polytrope"`): the polytrope
/// p = K ρ^Γ evolved as a Γ-law ideal gas.
///
/// A tabulated nuclear EOS is given in its own section, `[fluid.eos]` with `kind = "tabulated"`
/// ([`TableSpec`]); it is then this spec with the name "tabulated".
#[derive(Clone, Debug, PartialEq)]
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

impl EosSpec {
    /// The table's file is on this computer (true without a table).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn is_here(&self) -> bool {
        self.table.as_ref().is_none_or(|t| Path::new(&t.path).exists())
    }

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
    /// The table of the stars' equation of state is on this computer (true without a table): `roemer check` leaves out what needs it.
    pub(crate) fn eos_is_here(&self) -> bool {
        let eos = match self {
            Self::Tov { eos, .. } | Self::Stars { eos, .. } => eos.as_ref(),
            Self::Xcts(x) => x.star.as_ref().and_then(|s| s.eos.as_ref()),
            _ => None,
        };
        eos.is_none_or(|e| e.is_here())
    }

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

/// `[fluid.eos]`.
enum FluidEos {
    /// A gas with this Γ.
    GammaLaw(f64),
    /// A piecewise polytrope or a table.
    Other(EosSpec),
    FromData,
}

impl FluidEos {
    fn read(e: &Keys) -> Result<Self, String> {
        let pieces = |name: &str| EosSpec { name: name.into(), k0: e.opt_num("k0").unwrap_or(0.0), gammas: e.numbers("gammas"), densities: e.numbers("densities"), gamma_th: e.num("gamma_th"), table: None };
        let spec = match e.word("kind") {
            "gamma_law" => return Ok(Self::GammaLaw(e.num("gamma"))),
            "from_data" => return Ok(Self::FromData),
            "tabulated" => return table_eos(e).map(Self::Other),
            _ => pieces(e.opt_word("name").unwrap_or_default()),
        };
        spec.build().map_err(|m| format!("[fluid.eos] {m}"))?;
        Ok(Self::Other(spec))
    }

    /// Γ of the gas; 0 with another equation of state, which has none.
    fn gamma(&self) -> f64 {
        if let Self::GammaLaw(gamma) = self { *gamma } else { 0.0 }
    }

    fn other(&self) -> Option<EosSpec> {
        if let Self::Other(e) = self { Some(e.clone()) } else { None }
    }
}

/// `kind = "lorene"` or `"fuka"` (`kind`): imported binary-neutron-star data from the `[initial_data]` table `t`, in which the reader has
/// put `rho_atm`, `gauge_from_data` and `eos`, the table `[fluid.eos]` ([`with_the_fluids`]).
pub(crate) fn imported_spec(t: &toml::Table, kind: &str) -> Result<LoreneSpec, String> {
    let fuka = kind == crate::initial_data::fuka::KIND;
    let mut own = t.clone();
    let [rho_atm, gauge, eos] = ["rho_atm", "gauge_from_data", "eos"].map(|k| own.remove(k));
    let id = Keys::read(&own, "initial_data", if fuka { crate::initial_data::fuka::KEYS } else { rows::LORENE })?;
    let star_centres: Vec<_> = id.list("star_centre").iter().map(|c| c.vec3("position")).collect();
    if !(star_centres.is_empty() || star_centres.len() == 2) {
        return Err(format!("[[initial_data.star_centre]]: {} given; a {} binary has two stars", star_centres.len(), if fuka { "FUKA" } else { "LORENE" }));
    }
    let (Some(rho_atm), Some(eos)) = (rho_atm.and_then(|r| r.as_float()), eos.as_ref().and_then(|e| e.as_table())) else {
        return Err("the atmosphere's density and the equation of state of [fluid] are missing".into());
    };
    let fuka = if fuka {
        // the evolution's equation of state, which FUKA's must match
        match FluidEos::read(&Keys::read(eos, "fluid.eos", rows::EOS)?)? {
            FluidEos::FromData => return Err("[fluid.eos] kind = \"from_data\" with kind = \"fuka\": give the evolution's equation of state, which FUKA's must match: \"piecewise\" (as FUKA's Cold_PWPoly), \"tabulated\", or \"gamma_law\" for a single polytrope".into()),
            FluidEos::GammaLaw(gamma) if gamma >= 3.0 => return Err(format!("[fluid.eos] gamma = {gamma} with kind = \"fuka\": use a number below 3")),
            eos => Some(FukaSpec { gamma: eos.gamma(), eos: eos.other(), eos_tolerance: id.num("eos_tolerance") }),
        }
    } else {
        None
    };
    Ok(LoreneSpec { file: id.word("file").into(), rho_atm, gauge_from_data: gauge.and_then(|g| g.as_bool()).unwrap_or(true), star_centres, fuka })
}

/// The table of imported data as it is kept: with the atmosphere's density, the equation of state, and whether the run starts with the
/// data's lapse and shift.
fn with_the_fluids(mut t: toml::Table, fluid: Option<(f64, toml::Table)>, gauge_from_data: bool) -> toml::Table {
    if let Some((rho_atm, eos)) = fluid {
        t.insert("rho_atm".into(), rho_atm.into());
        t.insert("eos".into(), eos.into());
    }
    t.insert("gauge_from_data".into(), gauge_from_data.into());
    t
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
    /// The initial lapse and shift: from the solve (true, `[gauge] initial = "from_data"`), or `[gauge] initial` one or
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
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct LoreneSpec {
    /// The values file of `lorene-export` (or `fuka-export`).
    pub file: String,
    pub rho_atm: f64,
    /// The initial lapse and shift: from the data set (true, `[gauge] initial = "from_data"`), or `[gauge] initial` one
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

/// `kind = "fuka"`: the fluid's equation of state, which FUKA's data must agree with. FUKA states
/// its own (a polytrope, a cold 1D table, or a stellarcollapse table through GRHayL) only by name; the run file
/// gives the evolution's: a piecewise polytrope (`[fluid.eos]`), or a single polytrope evolved as the
/// Γ-law gas of `[fluid.eos] gamma` (with the tabulated EOS, ported separately: `[fluid.eos] kind = "tabulated"`).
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

/// The `[initial_data]` section.
#[derive(Clone, Debug, PartialEq)]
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

    /// What refinement boxes follow (`[grid.follow]`, `[grid.chains]`): the punctures, else the stars.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn follow_positions(&self) -> Vec<[f64; 3]> {
        let p = self.puncture_positions();
        if p.is_empty() { self.star_positions() } else { p }
    }
}

/// The `[gauge]` section.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct GaugeSpec {
    /// Formulation, damping, gauge (and the shift weight of `[evolution] dissipation_shift_weight`).
    pub params: crate::spacetime::z4c::Z4cParams,
    pub pre_collapsed_lapse: bool,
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
    /// GPU runs of stars on refinement trees (`ram_expansion = true`, `memory_budget_gb`): the work arrays pooled and the coarse
    /// boxes in host memory when the tree does not fit the card ([`crate::run::residency`]).
    pub memory: crate::run::residency::GpuMemory,
}

impl DeviceSpec {
    /// Whether the run is computed on graphics cards.
    pub fn is_gpu(&self) -> bool {
        self.kind == DeviceKind::Gpu
    }
}

/// The `[evolution]` section, with the numerics of `[fluid]` and the outer edge.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct EvolutionSpec {
    pub t_end: f64,
    pub courant: f64,
    pub dissipation: f64,
    /// Fluids only: keep the spacetime fixed (Cowling approximation).
    pub cowling: bool,
    /// The condition at the outer edge of an open box (`[boundary] kind`; [`crate::spacetime::z4c_grid::OuterEdge`]): the Sommerfeld condition with
    /// the interior's own rate of change (the default) or alone. It is given to the coarsest grid, from which every stepper takes it.
    pub outer_edge: crate::spacetime::z4c_grid::OuterEdge,
    /// The power of (r_i/r) by which the interior's rate of change falls off in the outer band (`[boundary] fall_off`; 1).
    pub outer_edge_fall_off: f64,
    /// Points per axis of the interpolation in space that fills a finer box from its parent (`join_order`; [`crate::mesh::join::JoinOrder`]), in
    /// runs without a fluid.
    pub join_order: crate::mesh::join::JoinOrder,
    /// Fluids only (`[fluid] excision_lapse`): where the lapse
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
    /// Fluids only: the magnetic field (`[fluid.magnetic]`; [`crate::hydro::mhd`]). None: hydrodynamics.
    pub mhd: Option<crate::hydro::mhd::MhdSpec>,
    /// Refined fluids only: the prolongation into the ghost cells of a refined box and the cells a box gains
    /// (`[fluid] prolongation`: "mc", the default, or "minmod";
    /// [`crate::hydro::fluid_cells::Prolongation`]).
    pub prolongation: crate::hydro::fluid_cells::Prolongation,
    /// `[checkpoint] keep_last`: a completed run keeps a checkpoint of its last step (at `t_end`), which a run file
    /// with a later `t_end` continues (`roemer run --from`; [`crate::run::drive::CkSpec::keep_last`]). Default false:
    /// the checkpoints are removed at the end. Not part of the checkpoint identity: the results are computationally equivalent either way.
    pub keep_last_checkpoint: bool,
    /// `[checkpoint] minutes`: the time between two checkpoints (15). Not part of the checkpoint identity.
    pub checkpoint_minutes: f64,
}

impl EvolutionSpec {
    /// What the coarsest grid is given for its outer edge ([`crate::spacetime::z4c_grid::Z4cGrid::set_radpower`]).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn radpower(&self) -> Option<f64> {
        self.outer_edge.radpower().map(|_| self.outer_edge_fall_off)
    }
}

impl EvolutionSpec {
    /// The fluid's options of this run: the equation of state `eos` and the atmosphere's density `rho_atm` (of
    /// `[initial_data]` and `[fluid]`), the atmosphere's treatment of `[fluid.atmosphere]` and the scheme of `[fluid]`.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn fluid_options(&self, eos: impl Into<crate::hydro::eos::Eos>, rho_atm: f64) -> crate::hydro::fluid_options::FluidOptions {
        crate::hydro::fluid_options::FluidOptions::new(eos, rho_atm).with_atmosphere(self.atmosphere).with_scheme(self.fluid_scheme).with_prolongation(self.prolongation)
    }

}

/// One `[[observe]]` entry: its kind, the name of its series, output interval and kind-specific keys (with their defaults).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct ObserveSpec {
    pub kind: String,
    /// Its series in the output: `name`, or the kind.
    pub name: String,
    pub every: f64,
    pub keys: BTreeMap<String, toml::Value>,
}

/// A file that a run reads: where the run file names it, and its path from the working folder.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Input {
    /// `"[initial_data] file"`.
    pub key: String,
    pub path: String,
}

/// The settings of a run, read from a run file.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct RunFile {
    pub grid: GridSpec,
    pub initial_data: InitialDataSpec,
    pub gauge: GaugeSpec,
    pub evolution: EvolutionSpec,
    pub device: DeviceSpec,
    pub observe: Vec<ObserveSpec>,
    /// The tables with a build function, `[neutrinos]` and the extensions' ([`crate::run::registry::SectionEntry`]), by name, with their defaults (checked when the
    /// file was read; built by [`crate::run::registry::Registry::physics_of`]). Empty without such a table.
    pub sections: BTreeMap<String, toml::Table>,
    /// The background's gauge and time step, and the exterior, of a cosmological run; None for every other.
    pub cosmology: Option<crate::spacetime::cosmology::run::CosmoTable>,
    /// The files that the run reads.
    pub inputs: Vec<Input>,
    /// The settings as the file gives them, for its checkpoints (without the contents of the input files).
    pub identity: Identity,
    /// The file with every default written out, for its output.
    pub full_text: String,
}

/// The type of a run-file key ([`crate::run::registry::KeyType`], re-exported here).
pub use crate::run::registry::KeyType;

impl ObserveSpec {
    /// The puncture or star that the observer is about (`body`), counted from 1; None when it is not given, or `"common"`.
    pub fn body(&self) -> Option<usize> {
        self.keys.get("body").and_then(|v| v.as_integer()).map(|i| i as usize)
    }

    /// A number key (checked when the run file was read); None when not given.
    pub fn number(&self, key: &str) -> Option<f64> {
        self.keys.get(key).map(|v| v.as_float().or(v.as_integer().map(|i| i as f64)).unwrap_or_else(|| panic!("[[observe]] {}: {key} is not a number (unchecked observer)", self.kind)))
    }

    /// A whole-number key (checked when the run file was read); None when not given.
    pub fn integer(&self, key: &str) -> Option<usize> {
        self.keys.get(key).map(|v| v.as_integer().filter(|i| *i >= 0).unwrap_or_else(|| panic!("[[observe]] {}: {key} is not a whole number ≥ 0 (unchecked observer)", self.kind)) as usize)
    }

    /// The default of `key`, as a file's own value would be read.
    fn preset(&self, key: &str) -> Self {
        let row = crate::run::registry::Registry::builtin().observer_entry(&self.kind).and_then(|e| e.keys.iter().find(|r| r.name == key));
        let v = row.and_then(|r| r.preset_value(crate::run::registry::keys::Version::NEWEST)).unwrap_or_else(|| panic!("[[observe]] {}: {key} has no default", self.kind));
        Self { kind: self.kind.clone(), name: self.name.clone(), every: self.every, keys: [(key.to_string(), v)].into() }
    }
    /// [`Self::number`], or the key's default (a built-in observer's).
    pub(crate) fn number_or_default(&self, key: &str) -> f64 {
        self.number(key).or_else(|| self.preset(key).number(key)).expect("a value")
    }
    /// [`Self::integer`], or the key's default (a built-in observer's).
    pub(crate) fn integer_or_default(&self, key: &str) -> usize {
        self.integer(key).or_else(|| self.preset(key).integer(key)).expect("a value")
    }
}

/// The `[[initial_data.puncture]]` entries.
fn puncture_list(id: &Keys) -> Result<Vec<PunctureSpec>, String> {
    let list = id.list("puncture");
    checks::bodies(&list)?;
    Ok(list.iter().map(|t| PunctureSpec { mass: t.num("bare_mass"), position: t.vec3("position"), momentum: t.vec3("momentum"), spin: t.vec3("spin") }).collect())
}

/// `[fluid.atmosphere]`; `field`: with a magnetic field.
fn fluid_atmosphere(at: &Keys, field: bool) -> Result<crate::hydro::fluid3d::Atmosphere, String> {
    use crate::hydro::fluid3d::FailedRecovery;
    let (reset_below, cold_below) = (at.opt_num("reset_below"), at.opt_num("cold_below"));
    if let (Some(r), Some(c)) = (reset_below, cold_below)
        && r > c
    {
        return Err(at.say(format!("reset_below = {r} is above cold_below = {c}")));
    }
    // (the magnetised recovery has no keep-density correction yet)
    let failed_recovery = match at.given("failed_recovery") {
        true => at.choice("failed_recovery", FailedRecovery::parse),
        false if field => FailedRecovery::Atmosphere,
        false => FailedRecovery::KeepDensity,
    };
    if field && failed_recovery == FailedRecovery::KeepDensity {
        return Err("[fluid.atmosphere] failed_recovery = \"keep_density\" is not available with a magnetic field ([fluid.magnetic]) yet: a failed recovery below reset_below is reset to the atmosphere; use \"atmosphere\" or leave the key out".into());
    }
    Ok(crate::hydro::fluid3d::Atmosphere {
        threshold: at.num("threshold"),
        reset_below,
        cold_below,
        profile: at.sub("profile").map(|p| (p.num("r0"), p.num("power"))),
        // (without the key None: the recovery's floor is then the row's default)
        pressure_floor: at.opt_num("pressure_floor"),
        failed_recovery,
        // ("table": the table's lowest density, set by atmosphere_bounds)
        rho_floor: at.opt_num("rho_floor").or(at.opt_word("rho_floor").map(|_| f64::NAN)),
        temperature_power: at.opt_num("temperature_power"),
    })
}

/// The atmosphere's bounds with the equation of state: `rho_floor = "table"` (parsed as NaN by
/// [`fluid_atmosphere`]) becomes the table's lowest density; a density floor below the table, `temperature_power`
/// without a table, and with a table a profile that falls below the table's lowest density within level 0 (its
/// corner farthest from the origin) without `rho_floor`, are refused.
fn atmosphere_bounds(a: &mut crate::hydro::fluid3d::Atmosphere, eos: &Option<EosSpec>, initial_data: &InitialDataSpec, grid: &GridSpec) -> Result<(), String> {
    const SEC: &str = "fluid.atmosphere";
    let table = match eos.as_ref().filter(|e| e.table.is_some()) {
        // (a file that is not here: checked where the run reads it)
        Some(es) if !es.is_here() => return Ok(()),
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

/// `[fluid.magnetic]` ([`crate::hydro::mhd`]).
fn fluid_mhd(t: &Keys) -> Result<crate::hydro::mhd::MhdSpec, String> {
    let (a_b, b_max, e_mag) = (t.opt_num("a_b"), t.opt_num("b_max"), t.opt_num("e_mag"));
    if [a_b, b_max, e_mag].iter().filter(|v| v.is_some()).count() > 1 {
        return Err("[fluid.magnetic] give one of a_b, b_max and e_mag".into());
    }
    Ok(crate::hydro::mhd::MhdSpec {
        field: crate::hydro::mhd::InitialField { a_b, b_max, e_mag, p_cut: t.num("p_cut"), n_s: t.num("n_s") },
        xi: t.opt_num("xi"),
        w_max: t.num("w_max"),
        p_limits: t.flag("p_limits"),
        outer: t.choice("outer_boundary", crate::hydro::mhd::OuterPotential::parse),
    })
}

/// `[fluid.eos]` with `kind = "tabulated"`, for the stars of `tov` and `stars` in place of `k` and `gamma`. The table is read here, so
/// that `roemer check` finds a wrong file and temperatures outside it (a file that is not on this computer is not checked); the stars' densities are checked against it with the initial data
/// ([`table_densities`]).
fn table_eos(e: &Keys) -> Result<EosSpec, String> {
    let spec = TableSpec { path: e.file("table"), cold_temperature: e.num("cold_temperature_mev"), atm_temperature: e.num("atm_temperature_mev"), atm_ye: e.opt_num("atm_ye") };
    let es = EosSpec { name: "tabulated".into(), k0: 0.0, gammas: Vec::new(), densities: Vec::new(), gamma_th: 0.0, table: Some(spec.clone()) };
    if !es.is_here() {
        return Ok(es);
    }
    let eos = es.build().map_err(|m| format!("[fluid.eos] {m}"))?;
    let crate::hydro::eos::Eos::Tabulated(tab) = eos else { unreachable!() };
    let [_, (t0, t1), (y0, y1)] = tab.table.ranges();
    for (what, t) in [("cold_temperature_mev", spec.cold_temperature), ("atm_temperature_mev", spec.atm_temperature)] {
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
    let Some(es) = eos.as_ref().filter(|e| e.table.is_some() && e.is_here()) else { return Ok(()) };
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

/// [`parse_in`] with the built-in pieces ([`Registry::builtin`]), for a text without a folder: its paths count from the working folder.
/// An error is a [`crate::Error::RunFile`].
pub fn parse(text: &str) -> crate::Result<RunFile> {
    parse_with(text, Registry::builtin())
}

/// [`parse_in`] for a text without a folder: its paths count from the working folder.
/// An error is a [`crate::Error::RunFile`], or of the kind that an extension's function named.
pub fn parse_with(text: &str, reg: &Registry) -> crate::Result<RunFile> {
    parse_in(text, Path::new(""), reg)
}

/// Read a run file with the pieces of `reg`: the built-in ones and those of a program's extensions (kinds of initial data, tables,
/// observers; [`crate::run::registry`]). `folder`: that of the file, from which the paths in it count.
/// An error is a [`crate::Error::RunFile`], or of the kind that an extension's function named; it names everything that is wrong with the
/// file's keys and values.
pub fn parse_in(text: &str, folder: &Path, reg: &Registry) -> crate::Result<RunFile> {
    let root = root(text).map_err(crate::Error::run_file)?;
    if let Some(module) = other_reader(&root) {
        return Err(crate::Error::run_file(format!("a run file of the {module}: its reader is spacetime::{}::runfile", if module.starts_with("gen") { "gh" } else { "sgb" })));
    }
    parse_table(&root, folder, reg).or_kind(crate::Error::run_file)
}

/// The equations with a reader of their own, if the file is one of theirs.
fn other_reader(root: &toml::Table) -> Option<&'static str> {
    match (word(root, "system"), root.get("evolution").and_then(|e| e.as_table()).and_then(|e| word(e, "formulation"))) {
        (Some("scalar_gauss_bonnet"), _) => Some("scalar–Gauss–Bonnet system"),
        (_, Some("gh")) => Some("generalized harmonic system"),
        _ => None,
    }
}

fn word<'a>(t: &'a toml::Table, key: &str) -> Option<&'a str> {
    t.get(key).and_then(|v| v.as_str())
}

/// Whether `text` has `[evolution] formulation = "gh"`.
pub(crate) fn is_gh(text: &str) -> bool {
    text.parse().ok().and_then(|t: toml::Table| other_reader(&t)).is_some_and(|m| m.starts_with("gen"))
}

/// Whether `text` has `system = "scalar_gauss_bonnet"`.
pub(crate) fn is_sgb(text: &str) -> bool {
    text.parse().ok().and_then(|t: toml::Table| other_reader(&t)).is_some_and(|m| m.starts_with("scalar"))
}

/// The tables of a run file of the present format; any other is refused.
pub(crate) fn root(text: &str) -> Result<toml::Table, String> {
    let root: toml::Table = text.parse().map_err(|e| format!("not TOML: {e}"))?;
    match root.get("format") {
        Some(toml::Value::Integer(FORMAT)) => Ok(root),
        Some(toml::Value::Integer(v @ (2 | 3))) => Err(format!("format = {v}: this program reads run files of format {FORMAT}; those of formats 2 and 3 are read by roemer 0.16")),
        Some(v) => Err(format!("format = {v}: this program reads run files of format {FORMAT}")),
        None => Err(format!("format = {FORMAT} is missing: the first lines of a run file are format, defaults and system")),
    }
}

/// The format of a run file's text (`format = …`), if it is TOML and says.
pub fn format_of(text: &str) -> Option<i64> {
    text.parse::<toml::Table>().ok().and_then(|t| t.get("format").and_then(|v| v.as_integer()))
}

/// Whether `text` is a run file of this program's format (another is an extension's, or older).
pub fn is_run_file(text: &str) -> bool {
    format_of(text) == Some(FORMAT)
}

/// The rows for the file's equations.
fn registry_of<'a>(root: &toml::Table, reg: &'a Registry) -> &'a Registry {
    use crate::run::registry::builtin;
    match other_reader(root) {
        None => reg,
        Some(m) if m.starts_with("gen") => builtin::gh(),
        Some(_) => builtin::sgb(),
    }
}

/// The run file `text` (of any system) with every default written out: a run file of the same run.
pub fn full_text(text: &str, reg: &Registry) -> crate::Result<String> {
    let of = || -> Result<String, String> {
        let root = root(text)?;
        Ok(File::read(&root, Path::new(""), registry_of(&root, reg))?.full_text())
    };
    of().map_err(crate::Error::run_file)
}

/// What a user may want to know of a run file (of any system) that is read, one line each: which defaults have changed since the version it
/// names, which faults have been repaired since then that change its numbers, and which of its files are not on this computer.
pub fn notes(text: &str, folder: &Path, reg: &Registry) -> Vec<String> {
    let Ok(root) = root(text) else { return Vec::new() };
    let Ok(file) = File::read(&root, folder, registry_of(&root, reg)) else { return Vec::new() };
    let absent = file.inputs().into_iter().filter(|(_, path)| !Path::new(path).exists()).map(|(key, path)| format!("{key} = {path}: not here, not checked"));
    file.later_defaults().into_iter().chain(file.repairs(crate::run::registry::keys::REPAIRS)).chain(absent).collect()
}

/// The entries `[[observe]]`.
pub(crate) fn observers(file: &File) -> Vec<ObserveSpec> {
    let mut all = Vec::new();
    for o in file.list("observe") {
        let mut keys: BTreeMap<_, _> = file.filled(&o).into_iter().collect();
        ["kind", "name", "every"].iter().for_each(|k| drop(keys.remove(*k)));
        all.push(ObserveSpec { kind: o.word("kind").into(), name: o.opt_word("name").unwrap_or(o.word("kind")).into(), every: o.num("every"), keys });
    }
    all
}

/// `[grid]`.
fn grid_spec(g: &Keys, periodic: bool) -> Result<GridSpec, String> {
    let (follow, chains, adaptive) = (g.sub("follow"), g.sub("chains"), g.sub("adaptive"));
    // (a file counts the coarsest level as 1, the program as 0)
    let above = |t: &Keys| t.int("first_level") - 1;
    let points = g.int("points");
    let mut grid = GridSpec {
        spacing: g.num("spacing"),
        points,
        levels: g.int("levels"),
        centre: g.vec3("centre"),
        periodic,
        follow: follow.as_ref().map(|f| f.opt_int("body").map_or(Follow::Mean, Follow::Puncture)),
        follow_from: follow.as_ref().map_or(1, above),
        chains_from: chains.as_ref().map(above),
        chain_points: chains.as_ref().and_then(|c| c.opt_int("points")).unwrap_or(points),
        common_points: chains.as_ref().and_then(|c| c.opt_int("common_points")).unwrap_or(points),
        adaptive: None,
    };
    let within = |from: usize, block: &str| {
        if from < grid.levels { Ok(()) } else { Err(format!("[grid.{block}] first_level = {}: use a level from 2 to {} ([grid] levels)", from + 1, grid.levels)) }
    };
    if let Some(from) = grid.chains_from {
        if grid.follow.is_some() {
            return Err("[grid.follow] and [grid.chains]: the chains follow their bodies already; leave [grid.follow] out".into());
        }
        within(from, "chains")?;
        if grid.chain_points % 4 != 1 {
            return Err(format!("[grid.chains] points = {} (that of [grid]): the chains need points of the form 4k + 1", grid.chain_points));
        }
    }
    if let Some(a) = &adaptive {
        if grid.levels < 2 {
            return Err("[grid.adaptive] needs [grid] levels ≥ 2".into());
        }
        if grid.follow.is_some() {
            return Err("[grid.follow] and [grid.adaptive]: the boxes are rebuilt around what is tagged; leave [grid.follow] out".into());
        }
        let from = a.opt_int("first_level").map_or(grid.chains_from.unwrap_or(1), |l| l - 1);
        within(from, "adaptive")?;
        let settings = crate::mesh::refinement_tree::RegridSettings {
            from,
            criterion: a.choice("criterion", |c| crate::mesh::refinement_tree::RefineCriterion::parse(c).ok()),
            threshold: a.num("threshold"),
            buffer: a.int("buffer"),
            min_box: a.int("min_box"),
            max_box: a.int("max_box"),
            max_boxes: a.int("max_boxes"),
            efficiency: a.num("efficiency"),
        };
        if settings.max_box > 0 && settings.max_box < settings.min_box {
            return Err(format!("[grid.adaptive] max_box = {} is below min_box = {}", settings.max_box, settings.min_box));
        }
        let puncture_points = a.opt_int("puncture_points").unwrap_or(if grid.chains_from.is_some() { grid.chain_points } else { 0 });
        grid.adaptive = Some(AdaptiveSpec { regrid_every: a.int("every_steps"), settings, puncture_points });
    }
    if grid.follow.is_some() {
        within(grid.follow_from, "follow")?;
    }
    if grid.levels > 1 && points % 4 != 1 {
        return Err(format!("[grid] points = {points}: refined levels need points of the form 4k + 1"));
    }
    if grid.levels > 1 && periodic {
        return Err("[grid] levels: refinement needs an open outer edge, and [boundary] kind = \"periodic\"".into());
    }
    Ok(grid)
}

/// `[initial_data]` of a kind that has no build function; `gauge_from_data`: with the data's lapse and shift.
fn initial_data_spec(id: &Keys, kind: &str, fluid: Option<&(f64, FluidEos)>, gauge_from_data: bool) -> Result<InitialDataSpec, String> {
    let star = || fluid.ok_or("[fluid] is missing");
    let below_centre = |t: &Keys| -> Result<(), String> {
        let (rho_c, rho_atm) = (t.num("rho_c"), star()?.0);
        if rho_atm < rho_c { Ok(()) } else { Err(t.say(format!("rho_c = {rho_c} must be above the atmosphere's density, [fluid.atmosphere] rho_atm = {rho_atm}"))) }
    };
    // (K of the gas; another equation of state has none)
    let k = |t: &Keys| t.opt_num("k").unwrap_or(0.0);
    Ok(match kind {
        "flat" => InitialDataSpec::Flat,
        "punctures" => {
            let ps = puncture_list(id)?;
            if ps.is_empty() {
                return Err("[initial_data] kind = \"punctures\" needs at least one [[initial_data.puncture]]".into());
            }
            // (holes at rest are known in closed form: nothing is solved)
            let spectral = id.solved_spectrally();
            if spectral && ps.len() > 2 {
                return Err(format!("[initial_data] solver = \"spectral\" takes one or two punctures, not {}", ps.len()));
            }
            let resolution = crate::initial_data::two_punctures::SpectralResolution { n_a: id.int("n_a"), n_b: id.int("n_b"), n_phi: id.int("n_phi") };
            InitialDataSpec::Punctures(ps, if spectral { PunctureSolver::Spectral(resolution) } else { PunctureSolver::FiniteDifference })
        }
        "tov" => {
            below_centre(id)?;
            let (rho_atm, eos) = star()?;
            InitialDataSpec::Tov {
                k: k(id),
                gamma: eos.gamma(),
                rho_c: id.num("rho_c"),
                rho_atm: *rho_atm,
                pressure_factor: id.num("pressure_factor"),
                velocity: id.num("radial_velocity"),
                eos: eos.other(),
            }
        }
        "stars" => {
            let list = id.list("star");
            if list.is_empty() {
                return Err("[initial_data] kind = \"stars\" needs at least one [[initial_data.star]]".into());
            }
            list.iter().try_for_each(below_centre)?;
            checks::bodies(&list)?;
            checks::speeds(&list)?;
            let stars = list.iter().map(|t| StarSpec { k: k(t), rho_c: t.num("rho_c"), position: t.vec3("position"), velocity: t.vec3("velocity") }).collect();
            let (rho_atm, eos) = star()?;
            InitialDataSpec::Stars { gamma: eos.gamma(), rho_atm: *rho_atm, stars, eos: eos.other() }
        }
        _ => {
            let (black_holes, stars) = (puncture_list(id)?, id.list("star"));
            match (black_holes.is_empty(), stars.len()) {
                (true, 0) => return Err("[initial_data] kind = \"xcts\" needs [[initial_data.puncture]] entries (black holes) or an [[initial_data.star]]".into()),
                (false, 1..) => return Err("[initial_data] kind = \"xcts\": black holes and a star together are not available yet".into()),
                (_, 2..) => return Err(format!("[initial_data] kind = \"xcts\" takes one [[initial_data.star]], not {}", stars.len())),
                _ => {}
            }
            stars.iter().try_for_each(below_centre)?;
            let star = match stars.first() {
                Some(t) => {
                    let (rho_atm, eos) = star()?;
                    Some(XctsStarSpec { eos: eos.other(), k: k(t), gamma: eos.gamma(), rho_c: t.num("rho_c"), rho_atm: *rho_atm })
                }
                None => None,
            };
            InitialDataSpec::Xcts(XctsSpec { black_holes, star, omega: id.vec3("omega"), lapse_at_puncture: id.num("lapse_at_puncture"), tolerance: id.num("tolerance"), solved_gauge: gauge_from_data })
        }
    })
}

/// `[gauge]` with the formulation, the damping and the options of `[evolution]` that every right-hand side receives.
fn z4c_params(ga: &Keys, ev: &Keys) -> crate::spacetime::z4c::Z4cParams {
    use crate::spacetime::z4c::{Damping, Formulation, Gauge, Lapse, RicciGamma, Shift, Z4cParams};
    let formulation = ev.choice("formulation", Formulation::parse);
    let dt = ev.sub_or_empty("damping");
    let mut params = Z4cParams { formulation, ..Z4cParams::default() };
    // (kappa1 and eta are not asked for where they do not act: the spacetime that is not evolved, a universe's own lapse)
    params.damping = match dt.opt_num("kappa1") {
        Some(kappa1) if formulation.has_damping() => Damping { kappa1, kappa2: dt.num("kappa2"), divide_by_lapse: dt.flag("divide_by_lapse") },
        _ if formulation.has_damping() => params.damping,
        _ => Damping::NONE,
    };
    let shift = match (ga.word("shift"), ga.opt_num("eta")) {
        ("harmonic", _) => Shift::Harmonic,
        ("frozen", _) => Shift::Frozen,
        (_, Some(eta)) => Shift::gamma_driver(eta),
        _ => Gauge::default().shift,
    };
    params.gauge = Gauge { lapse: ga.choice("lapse", Lapse::parse), shift };
    // the shift-weighted dissipation σ_a = σ₀ + c_p |β^a| (arXiv:2612.25040)
    params.ko_shift_weight = ev.num("dissipation_shift_weight");
    // det γ̃ = 1 and tr Ã = 0 after every step (spacetime::algebraic)
    params.impose_algebraic_constraints = ev.flag("impose_algebraic_constraints");
    // Γ^k in the undifferentiated term of Z4c's Ricci tensor
    params.ricci_gamma = ev.choice("ricci_gamma", RicciGamma::parse);
    // the strength of the dissipation times √χ (spacetime::dissipation_weight)
    params.dissipation_weight = ev.choice("dissipation_weight", crate::spacetime::dissipation_weight::DissipationWeight::parse);
    params
}

/// What `[grid.follow]` follows is there.
fn check_follow(follow: Follow, initial_data: &InitialDataSpec) -> Result<(), String> {
    let n = match initial_data {
        InitialDataSpec::Punctures(p, _) => p.len(),
        InitialDataSpec::Xcts(x) if !x.black_holes.is_empty() => x.black_holes.len(),
        InitialDataSpec::Tov { .. } | InitialDataSpec::Stars { .. } => initial_data.star_positions().len(),
        _ => match initial_data.imported() {
            Some(x) if x.star_centres.is_empty() => {
                return Err(format!("[grid.follow] with kind = \"{}\" needs the stars' centres: two [[initial_data.star_centre]] entries ({} prints them)", x.kind(), x.centres_command()));
            }
            Some(x) => x.star_centres.len(),
            None => return Err("[grid.follow] needs [initial_data] kind = \"punctures\" (or \"xcts\" with black holes) or stars (\"tov\", \"stars\", \"lorene\", \"fuka\")".into()),
        },
    };
    match follow {
        Follow::Puncture(k) if k > n => Err(format!("[grid.follow] body = {k}, but there {} {n} {}{}", if n == 1 { "is" } else { "are" }, if initial_data.is_star() { "star" } else { "puncture" }, if n == 1 { "" } else { "s" })),
        _ => Ok(()),
    }
}

/// A run file's table, read.
fn parse_table(root: &toml::Table, folder: &Path, reg: &Registry) -> crate::Result<RunFile> {
    let file = File::read(root, folder, reg)?;
    let (system, kind) = (file.system(), file.kind());
    // the tables with a build function: built (checks only), kept with their defaults
    let mut sections = BTreeMap::new();
    for name in reg.section_tables() {
        if let Some(entry) = reg.section_entry(name).filter(|e| e.is_built())
            && file.has(name)
        {
            let t = file.filled(&file.section(name));
            let Some(built) = entry.built(&t) else { continue };
            built.map_err(|e| e.map_message(|m| if m.starts_with('[') { m.to_string() } else { format!("[{name}] {m}") }))?;
            sections.insert(name.to_string(), t);
        }
    }
    let [fl, ga, id, ev, dev, ck] = ["fluid", "gauge", "initial_data", "evolution", "device", "checkpoint"].map(|t| file.section(t));
    // the outer edge
    let boundary = file.section("boundary").word("kind");
    if (boundary == "flrw") && system != "cosmology" {
        return Err("[boundary] kind = \"flrw\" belongs to system = \"cosmology\"".into());
    }
    let cosmology = (system == "cosmology").then(|| crate::spacetime::cosmology::run::CosmoTable {
        mu_l: ga.num("mu_l"),
        hubble_courant: ev.num("hubble_courant"),
        exterior: (boundary == "flrw").then_some(crate::spacetime::cosmology::FlrwShell::STENCIL),
    });
    let grid = grid_spec(&file.section("grid"), matches!(boundary, "periodic" | "flrw"))?;
    // the fluid: its equation of state and the atmosphere's density go into the stars of [initial_data]
    let (atmosphere_keys, magnetic) = (fl.sub_or_empty("atmosphere"), fl.sub("magnetic"));
    let fluid = match (system, fl.sub("eos")) {
        ("fluid", Some(e)) => Some((atmosphere_keys.num("rho_atm"), FluidEos::read(&e)?)),
        _ => None,
    };
    let lorene = kind == "lorene";
    if let Some((_, eos)) = &fluid
        && matches!(eos, FluidEos::FromData) != lorene
    {
        return Err(if lorene { "[fluid.eos] with kind = \"lorene\" is kind = \"from_data\": the data set's polytrope is evolved" } else { "[fluid.eos] kind = \"from_data\" is for the initial data of kind = \"lorene\", which bring their equation of state" }.into());
    }
    let eos = fluid.as_ref().and_then(|(_, e)| e.other());
    // the lapse and shift at the start: the data's, or the lapse one or pre-collapsed with zero shift
    let entry = reg.initial_data_entry(kind).ok_or_else(|| reg.unknown_initial_data(kind))?;
    let (gauge_from_data, pre_collapsed) = match (ga.opt_word("initial"), entry.start) {
        (None | Some("from_data"), Start::Data) => (true, false),
        (Some("from_data"), _) => return Err(format!("[gauge] initial = \"from_data\": the initial data of kind = \"{kind}\" have no lapse and shift of their own; use \"one\" or \"pre_collapsed\"").into()),
        (Some(lapse), _) => (false, lapse == "pre_collapsed"),
        // (punctures from 0.17 on, `[gauge] initial` in the table of keys)
        (None, _) => (false, kind == "punctures" && file.reading.defaults >= Version(0, 17)),
    };
    let own_table = || {
        let mut t = file.filled(&id);
        t.remove("kind");
        t
    };
    let imported = || with_the_fluids(own_table(), fluid.as_ref().map(|(r, _)| (*r, fl.sub_or_empty("eos").filled())), gauge_from_data);
    let initial_data = match entry.build {
        None if lorene => InitialDataSpec::Lorene(imported_spec(&imported(), kind)?),
        None => initial_data_spec(&id, kind, fluid.as_ref(), gauge_from_data)?,
        // built (checks only), kept as a table
        Some(build) => {
            let table = if entry.start == Start::Data {
                imported()
            } else {
                let mut t = own_table();
                match system {
                    "complex_scalar" => t.extend(file.filled(&file.section("complex_scalar"))),
                    "proca" => t.extend([("gauss".to_string(), ev.sub_or_empty("damping").num("gauss").into())]),
                    _ => {}
                }
                t
            };
            build(&table).map_err(|e| e.prefixed(format!("[initial_data] {kind}")))?;
            InitialDataSpec::Other { kind: kind.to_string(), table }
        }
    };
    let gauge = GaugeSpec { params: z4c_params(&ga, &ev), pre_collapsed_lapse: pre_collapsed };
    // evolution
    let fluid_scheme = {
        use crate::hydro::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
        FluidScheme { reconstruction: fl.choice("reconstruction", Reconstruction::parse), riemann: fl.choice("riemann", Riemann::parse), positivity: fl.flag("positivity") }
    };
    let atmosphere = if fluid.is_some() {
        let mut a = fluid_atmosphere(&atmosphere_keys, magnetic.is_some())?;
        atmosphere_bounds(&mut a, &eos, &initial_data, &grid)?;
        a
    } else {
        Default::default()
    };
    // [device]: where the run is computed, not what it computes (outside the checkpoint identity: a checkpoint resumes
    // on either device)
    let device = DeviceSpec {
        kind: if dev.word("kind") == "gpu" { DeviceKind::Gpu } else { DeviceKind::Cpu },
        cards: crate::run::cards::Cards::parse(&dev)?,
        memory: crate::run::residency::GpuMemory { ram_expansion: dev.flag("ram_expansion"), budget: dev.opt_num("memory_budget_gb").map(|gb| (gb * 1e9) as u64) },
    };
    let evolution = EvolutionSpec {
        t_end: ev.num("t_end"),
        courant: ev.num("courant"),
        dissipation: ev.num("dissipation"),
        cowling: ev.flag("cowling"),
        outer_edge: crate::spacetime::z4c_grid::OuterEdge::parse(boundary).unwrap_or_default(),
        outer_edge_fall_off: file.section("boundary").num("fall_off"),
        join_order: crate::mesh::join::JoinOrder::of(ev.int("join_order")).ok_or_else(|| format!("[evolution] join_order = {}: 4 or 6", ev.int("join_order")))?,
        fluid_excision_lapse: fl.opt_num("excision_lapse"),
        fluid_scheme,
        atmosphere,
        mhd: magnetic.as_ref().map(fluid_mhd).transpose()?,
        prolongation: fl.choice("prolongation", crate::hydro::fluid_cells::Prolongation::parse),
        keep_last_checkpoint: ck.flag("keep_last"),
        checkpoint_minutes: ck.num("minutes"),
    };
    // the Gamma driver's damping −η β^i is stiff: with the explicit Runge–Kutta schemes (third order for fluids on
    // refined grids, fourth order otherwise; stable on the negative real axis to about −2.5 and −2.8) η times the
    // coarsest step must stay below that, or β grows by a large factor every coarse step (a binary-neutron-star
    // run with η = 2 and a coarsest step of 6 failed at its second step, 15 Dec 2026)
    if let Some(eta) = gauge.params.gauge.shift.eta().filter(|eta| ga.given("eta") && eta * evolution.courant * grid.spacing > 2.0) {
        return Err(format!(
            "[gauge] eta = {} with a coarsest time step of {} (courant × spacing): η·Δt = {:.2} makes the Gamma driver's damping unstable on the coarsest level; keep η·Δt ≤ 2 (eta ≤ {:.3} here)",
            eta,
            evolution.courant * grid.spacing,
            eta * evolution.courant * grid.spacing,
            2.0 / (evolution.courant * grid.spacing)
        )
        .into());
    }
    if evolution.mhd.is_some() {
        if matches!(initial_data, InitialDataSpec::Xcts(_)) {
            return Err("[fluid.magnetic] needs stars evolved with the cell-centred fluid: [initial_data] kind = \"tov\", \"stars\", \"lorene\" or \"fuka\"".into());
        }
        if evolution.fluid_scheme.riemann != crate::hydro::fluid_scheme::Riemann::Hlle {
            return Err("[fluid.magnetic] takes the HLLE Riemann solver (as IllinoisGRMHD, Etienne et al. 2015, eq. 25): remove [fluid] riemann = \"hllc\" (HLLC is for hydrodynamics)".into());
        }
    }
    table_densities(&eos, &initial_data)?;
    if let Some(f) = grid.follow {
        check_follow(f, &initial_data)?;
    }
    if let Some(a) = &grid.adaptive {
        if a.puncture_points > 0 && initial_data.puncture_positions().is_empty() {
            return Err("[grid.adaptive] puncture_points needs punctures ([initial_data] kind = \"punctures\", or \"xcts\" with black holes)".into());
        }
        if a.settings.criterion == crate::mesh::refinement_tree::RefineCriterion::None && a.puncture_points == 0 {
            return Err("[grid.adaptive] criterion = \"none\" needs puncture_points (or nothing would be tagged)".into());
        }
    }
    if initial_data.is_star() && grid.levels != 1 {
        if matches!(initial_data, InitialDataSpec::Xcts(_)) {
            return Err(format!("[grid] levels = {}: an XCTS star runs on one level (its solve is on one grid); kind = \"tov\" or \"stars\" run on refined levels", grid.levels).into());
        }
        if grid.adaptive.is_some() {
            return Err("[grid.adaptive]: adaptive refinement is not available with fluids; use fixed or moving boxes ([grid.follow], [grid.chains])".into());
        }
    }
    let inputs = file.inputs().into_iter().map(|(key, path)| Input { key, path }).collect();
    let rf = RunFile { grid, initial_data, gauge, evolution, device, observe: observers(&file), sections, cosmology, inputs, identity: file.identity(), full_text: file.full_text() };
    if let Some(e) = crate::run::cards::refusal(&rf) {
        return Err(e.into());
    }
    reg.check_pieces(&rf)?;
    match one_message(no_effect::find(&rf)) {
        Some(e) => Err(e.into()),
        None => Ok(rf),
    }
}

#[cfg(test)]
mod tests;
