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
use crate::run::registry::keys::{one_message, File, Keys};
use crate::run::registry::{table as rows, Registry, Start};
use std::collections::BTreeMap;
use std::path::Path;

/// The format of run files.
pub const FORMAT: i64 = 4;

pub(crate) mod checks;
#[cfg(test)]
mod every_key;
mod no_effect;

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

/// A star's equation of state other than the single polytrope: `[fluid.eos] name = "sly"` (built in,
/// [`crate::hydro::eos::builtin_names`]) or `[fluid.eos] kind = "piecewise", k0 = …, gammas = […], densities = […]` (explicit
/// pieces, G = c = M_sun = 1), with the thermal index `[fluid.eos] gamma_th` (default 1.75). Left out (or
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
#[derive(Clone, PartialEq)]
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
/// gives the evolution's: a piecewise polytrope (`[fluid.eos]`), or a single polytrope evolved as the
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

    /// What refinement boxes follow (`[grid.follow]`, `[grid.chains]`): the punctures, else the stars.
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
            // holes at rest are known in closed form: nothing is solved
            let solved = ps.iter().any(|p| p.momentum != [0.0; 3] || p.spin != [0.0; 3]);
            let spectral = id.opt_word("solver").map_or(solved && ps.len() <= 2, |s| s == "spectral");
            if spectral && ps.len() > 2 {
                return Err(format!("[initial_data] solver = \"spectral\" takes one or two punctures, not {}", ps.len()));
            }
            let resolution = crate::initial_data::two_punctures::SpectralResolution { n_a: id.int("n_a"), n_b: id.int("n_b"), n_phi: id.int("n_phi") };
            if let Some(k) = ["n_a", "n_b", "n_phi"].iter().find(|k| !spectral && id.given(k)) {
                return Err(format!("[initial_data] {k} applies to solver = \"spectral\" only"));
            }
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
        if let Some(build) = reg.section_entry(name).and_then(|e| e.build)
            && file.has(name)
        {
            let t = file.filled(&file.section(name));
            build(&t).map_err(|e| e.map_message(|m| if m.starts_with('[') { m.to_string() } else { format!("[{name}] {m}") }))?;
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
        (lapse, _) => (false, lapse == Some("pre_collapsed")),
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
        outer_edge: if boundary == "sommerfeld" { crate::spacetime::z4c_grid::OuterEdge::Sommerfeld } else { Default::default() },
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
        assert!(with("kind = \"gpu\"\nram_expansion = true").unwrap_err().contains("ram_expansion must be \"auto\" or false"));
        assert!(with("ram_expansion = \"auto\"").unwrap_err().contains("needs kind = \"gpu\""));
        assert!(with("kind = \"gpu\"\nmemory_budget_gb = 2").unwrap_err().contains("needs ram_expansion"));
        assert!(with("kind = \"gpu\"\nram_expansion = \"auto\"\nmemory_budget_gb = 0").unwrap_err().contains("use a number > 0"));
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
        assert!(with("keep_last = 1").unwrap_err().contains("keep_last must be true or false"));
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
        assert!(bad("every = 1.0", "every = -1.0").contains("every = -1.0: use a number > 0 (the time between outputs must be positive)"));
        assert!(bad("t_end = 60.0", "t_end = 60.0\ndissipation = 50.0").contains("dissipation = 50.0: use a number from 0 to 1"));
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
        assert!(with("-1.0").unwrap_err().contains("use a number from 0 to 10, or \"8/3\""));
        assert!(with("\"third\"").unwrap_err().contains("or \"8/3\""));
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
        assert!(with("bssn", "divide_by_lapse = true").unwrap_err().contains("[evolution.damping] divide_by_lapse is for the Z4 formulations: BSSN"));
        assert!(with("z4c", "kappa1 = 0.0\ndivide_by_lapse = true").unwrap_err().contains("divide_by_lapse has no effect with kappa1 = 0"));
        assert!(with("z4c", "divide_by_lapse = 1").unwrap_err().contains("divide_by_lapse must be true or false"));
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
            let e = with("z4c", Some(v)).unwrap_err();
            assert!(e.contains("[evolution] ricci_gamma") && e.contains("\"evolved\" or \"from-metric\""), "{e}");
        }
    }

    #[test]
    fn errors_name_the_section() {
        let bad = |from: &str, to: &str| parse(&EXAMPLE.replacen(from, to, 1)).unwrap_err();
        assert!(bad("points = 49", "points = 50").contains("[grid] points = 50"));
        assert!(bad("t_end = 60.0", "t_end = 60.0\nfoo = 1").contains("[evolution] unknown key 'foo'"));
        assert!(bad("kind = \"horizon\"", "kind = \"hrizon\"").contains("[[observe 1]] kind"));
        assert!(bad("mass = 0.5", "mass = -0.5").contains("[[initial_data.puncture 1]] mass"));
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
            ("[fluid]\neos = \"nonesuch\"", "[fluid] eos = \"nonesuch\": use \"polytrope\""),
            ("[fluid]\ngamma_th = 1.75", "gamma_th applies to a piecewise-polytropic eos only"),
            ("[fluid]\neos = \"sly\"\ngamma_th = 0.9", "gamma_th = 0.9"),
            ("[fluid]\neos = 2", "eos must be \"polytrope\""),
            ("[fluid.eos]\nk0 = 100.0\ngammas = [2.0]", "kind is required"),
            ("[fluid.eos]\nkind = \"tabular\"", "kind = \"tabular\""),
            ("[fluid.eos]\nkind = \"piecewise\"\nk0 = 100.0\ngammas = [2.0]\ntable = \"x.h5\"", "table belongs to kind = \"tabulated\" only"),
            ("[fluid.eos]\nkind = \"piecewise\"\nk0 = 100.0\ngammas = [2.0, 2.5]\ndensities = []", "one dividing density fewer"),
            ("[fluid]\ncolour = 1", "unknown key 'colour'"),
        ] {
            let e = parse(&format!("{star}{bad}\n")).unwrap_err();
            assert!(e.contains(msg), "{bad}: {e}");
        }
        let e = parse(&format!("{}[fluid]\neos = \"sly\"\n", star.replace("rho_c", "k = 100.0\nrho_c"))).unwrap_err();
        assert!(e.contains("[initial_data] k describes the single polytrope: leave it out with [fluid] eos"), "{e}");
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
        assert!(parse(base).unwrap_err().contains("file is required"));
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
            ("a_b = 1.0", "a_b needs mhd = true"),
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
            ("profile = { r0 = -1.0, power = 3 }", "r0 = -1.0: use a number > 0"),
            ("profile = { r0 = 1.0, power = 3, centre = 0 }", "unknown key 'centre'"),
            ("pressure_floor = -1e-20", "pressure_floor"),
            ("floor = 1e-20", "[fluid.atmosphere] unknown key 'floor'"),
            ("failed_recovery = \"cold\"", "failed_recovery = \"cold\": use \"keep_density\" or \"atmosphere\""),
            ("failed_recovery = 1", "failed_recovery must be \"keep_density\" or \"atmosphere\""),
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
