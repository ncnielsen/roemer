//! Run files of the GH system: format 3 with `[evolution] formulation = "gh"`.
//!
//! ```toml
//! format = 3
//! [grid]
//! spacing = 0.8            # level 0
//! points = 41              # per side of every box (n ≡ 1 mod 4 for levels ≥ 1)
//! levels = 3               # nested boxes, each with half the spacing
//! centre = [0.0, 0.0, 0.0]
//! boundary = "fixed"       # level 0's band keeps its initial values (the default for a black hole at rest); or "radiative" (the
//!                          # default otherwise): an outgoing-wave rule on every field, which spoils a black hole at rest
//! follow = true            # the boxes of levels ≥ 1 follow the black hole (the excision's centre)
//! [initial_data]
//! kind = "kerr_schild"     # or "flat", "gauge_wave" (amplitude), "linear_wave" (amplitude)
//! mass = 1.0
//! spin = 0.0               # along z
//! position = [0.0, 0.0, 0.0]
//! velocity = [0.0, 0.0, 0.0]
//! [evolution]
//! formulation = "gh"
//! t_end = 100.0
//! courant = 0.25
//! dissipation = 0.1
//! [evolution.gh]
//! gamma0 = 1.0             # constraint damping γ₀ (≈ 1/M)
//! gauge_source = "initial" # "initial": H_a of the data, frozen (advected with the data's velocity); "harmonic": 0
//! mu_l = 0.0               # damped-wave gauge (Lindblom & Szilágyi 2009) added to the source
//! mu_s = 0.0
//! exponent = 0.5
//! shift_term = true        # against the growth of the shortest waves inside the horizon (GhGrid::set_shift_term); the default with
//!                          # [excision] scheme = "copy", otherwise false
//! [excision]
//! radius = 1.5             # the excised sphere about the black hole
//! from_horizon = false     # true: radius = buffer × the horizon's mean radius, centre its centroid, at each search
//! buffer = 0.75
//! scheme = "copy"         # simple excision (Alcubierre & Brügmann 2001); "one_sided": one-sided differences
//! [device]
//! kind = "cpu"             # or "gpu"
//! [[observe]]
//! kind = "constraints"     # GH constraint and Hamiltonian/momentum constraints outside the horizon
//! every = 1.0
//! [[observe]]
//! kind = "horizon"         # the apparent horizon (finder of crate::analysis::horizon on the finest box)
//! every = 2.0
//! ```

use crate::run::registry::keys::{File, Keys};
use crate::run::runfile::checks;
use super::data::{self, GaugeWave, KerrSchild, LinearWave, Spacetime};
use super::equations::GhParams;
use super::grid::GhBoundary;

/// The initial data.
#[derive(Clone, Debug, PartialEq)]
pub enum GhData {
    Flat,
    KerrSchild(KerrSchild),
    GaugeWave { amplitude: f64 },
    LinearWave { amplitude: f64 },
}

impl GhData {
    pub fn spacetime(&self) -> Box<dyn Spacetime> {
        match self {
            GhData::Flat => Box::new(data::Flat),
            GhData::KerrSchild(k) => Box::new(*k),
            GhData::GaugeWave { amplitude } => Box::new(GaugeWave { amplitude: *amplitude }),
            GhData::LinearWave { amplitude } => Box::new(LinearWave { amplitude: *amplitude }),
        }
    }
    /// The black hole, if any.
    pub fn black_hole(&self) -> Option<KerrSchild> {
        match self {
            GhData::KerrSchild(k) => Some(*k),
            _ => None,
        }
    }
}

/// The `[excision]` table.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ExcisionSpec {
    pub radius: f64,
    /// Simple excision (copied time derivatives, the default) or one-sided differences (`scheme = "one_sided"`).
    pub copy: bool,
    pub from_horizon: bool,
    pub buffer: f64,
}

/// An `[[observe]]` entry.
#[derive(Clone, Debug, PartialEq)]
pub struct GhObserve {
    pub kind: String,
    pub every: f64,
}

/// A GH run file.
#[derive(Clone, Debug, PartialEq)]
pub struct GhRunFile {
    pub spacing: f64,
    pub points: usize,
    pub levels: usize,
    pub centre: [f64; 3],
    pub boundary: GhBoundary,
    pub follow: bool,
    pub data: GhData,
    pub t_end: f64,
    pub courant: f64,
    pub dissipation: f64,
    pub params: GhParams,
    /// "initial" or "harmonic".
    pub gauge_source: String,
    /// [`super::grid::GhGrid::set_shift_term`], with a copy reach of 3. Not given in the file: on with simple excision, off without excision or
    /// with one-sided differences.
    pub shift_term: bool,
    pub excision: Option<ExcisionSpec>,
    pub device: String,
    pub observe: Vec<GhObserve>,
}

impl GhRunFile {
    /// Where the run ends when `t_end` is not a whole number of steps ([`crate::run::clock::end_beside`]).
    pub fn ends_beside(&self) -> Option<String> {
        crate::run::clock::end_beside(self.t_end, 0.0, self.courant * self.spacing)
    }
    /// What a user should know before running the file: excision is supported for holes at rest only.
    pub fn warnings(&self) -> Vec<String> {
        match self.data.black_hole() {
            Some(k) if self.excision.is_some() && k.velocity != [0.0; 3] => vec![format!(
                "warning: excision of a moving black hole (velocity = {:?}) is not supported yet: at a spacing of 0.2 M and finer such runs have stopped with non-finite \
                 values (v = 0.1 at 0.1 M: at t = 15 M), and they converge at first to second order; see \"Moving black holes are open\" in the guide's chapter on the \
                 generalized harmonic formulation",
                k.velocity
            )],
            _ => Vec::new(),
        }
    }
}

/// Whether `text` is a GH run file (`[evolution] formulation = "gh"`): such files are read here, not by
/// [`crate::run::runfile::parse`].
pub fn is_gh(text: &str) -> bool {
    text.parse::<toml::Table>().ok().and_then(|t| t.get("evolution").and_then(|e| e.get("formulation")).and_then(|f| f.as_str().map(|s| s == "gh"))).unwrap_or(false)
}

/// `t_end`, `courant` and `dissipation` of the table `[evolution]`.
pub(crate) fn evolution_numbers(ev: &Keys) -> Result<(f64, f64, f64), String> {
    let courant = ev.num("courant");
    Ok((ev.num("t_end"), courant, checks::dissipation_gh(ev.num("dissipation"), courant)?))
}

/// The hole of `kind = "kerr_schild"`: its spin is below its mass.
pub(crate) fn hole(id: &Keys) -> Result<KerrSchild, String> {
    let (mass, spin) = (id.num("mass"), id.num("spin"));
    if spin.abs() < mass { Ok(KerrSchild { spin, ..KerrSchild::schwarzschild(mass) }) } else { Err(format!("[initial_data] mass = {mass}, spin = {spin}: kerr_schild needs |spin| < mass")) }
}

/// `[device] kind`; these runs (`what`) use one card.
pub(crate) fn device(d: &Keys, what: &str) -> Result<String, String> {
    match crate::run::cards::Cards::parse(d)?.refused_for(what) {
        Some(e) => Err(e),
        None => Ok(d.word("kind").into()),
    }
}

/// The tables of `text_in`, a run file of format 3.
pub(crate) fn root(text_in: &str) -> Result<toml::Table, String> {
    let root: toml::Table = text_in.parse().map_err(|e| format!("not TOML: {e}"))?;
    if root.get("format").and_then(|v| v.as_integer()) == Some(3) { Ok(root) } else { Err("run files of this formulation need format = 3".into()) }
}

/// Read a GH run file.
pub fn parse(text_in: &str) -> Result<GhRunFile, String> {
    let root = root(text_in)?;
    let file = File::read(&root, crate::run::registry::builtin::gh())?;
    let [grid, id, ev, exc] = ["grid", "initial_data", "evolution", "excision"].map(|t| file.section(t));
    let data = match file.kind() {
        "kerr_schild" => {
            let ks = KerrSchild { position: id.vec3("position"), velocity: id.vec3("velocity"), ..hole(&id)? };
            if ks.velocity.iter().map(|v| v * v).sum::<f64>() >= 1.0 {
                return Err(format!("[initial_data] velocity = {:?}: use |velocity| < 1", ks.velocity));
            }
            GhData::KerrSchild(ks)
        }
        "gauge_wave" => GhData::GaugeWave { amplitude: id.num("amplitude") },
        "linear_wave" => GhData::LinearWave { amplitude: id.num("amplitude") },
        _ => GhData::Flat,
    };
    // a black hole at rest is stationary: its values at the edge are exact. The outgoing-wave rule moves the stored gauge source, which falls
    // like 1/r², and with spin the metric too, and spoils the hole within some tens of M
    let at_rest = data.black_hole().is_some_and(|k| k.velocity == [0.0; 3]);
    let fixed = grid.opt_word("boundary").map_or(at_rest, |b| b == "fixed");
    let g = ev.sub_or_empty("gh");
    let mut params = GhParams { gamma0: g.num("gamma0"), mu_l: g.num("mu_l"), mu_s: g.num("mu_s"), exponent: g.num("exponent"), ..GhParams::default() };
    let gauge_source = g.word("gauge_source").to_string();
    if gauge_source == "initial"
        && let GhData::KerrSchild(k) = &data
    {
        params.velocity = k.velocity;
    }
    let shift_term = g.opt_flag("shift_term");
    let excision = root.contains_key("excision").then(|| ExcisionSpec { radius: exc.num("radius"), copy: exc.word("scheme") == "copy", from_horizon: exc.flag("from_horizon"), buffer: exc.num("buffer") });
    match (&excision, data.black_hole()) {
        (Some(e), _) if shift_term == Some(true) && !e.copy => {
            return Err("[evolution.gh] shift_term needs [excision] scheme = \"copy\": the two have not been tested together, and one-sided differences grow on Kerr–Schild slices without it".into());
        }
        (Some(_), None) => return Err("[excision] needs a black hole (initial_data kind = \"kerr_schild\")".into()),
        (None, Some(_)) => return Err("a Kerr–Schild black hole needs an [excision] table (the singularity is on the grid)".into()),
        _ => {}
    }
    if let Some(e) = file.without_effect(None).into_iter().next() {
        return Err(e);
    }
    let (t_end, courant, dissipation) = evolution_numbers(&ev)?;
    Ok(GhRunFile {
        spacing: grid.num("spacing"),
        points: grid.int("points"),
        levels: grid.int("levels"),
        centre: grid.vec3("centre"),
        boundary: if fixed { GhBoundary::Fixed } else { GhBoundary::Radiative },
        follow: grid.flag("follow"),
        data,
        t_end,
        courant,
        dissipation,
        params,
        gauge_source,
        shift_term: shift_term.unwrap_or(excision.as_ref().is_some_and(|e| e.copy)),
        excision,
        device: device(&file.section("device"), "generalized harmonic runs")?,
        observe: file.observers().iter().map(|o| GhObserve { kind: o.word("kind").into(), every: o.num("every") }).collect(),
    })
}
