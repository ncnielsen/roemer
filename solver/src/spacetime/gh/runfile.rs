//! Run files of the generalized harmonic system: `system = "vacuum"` with `[evolution] formulation = "gh"`.
//!
//! ```toml
//! format = 4
//! defaults = "0.17"
//! system = "vacuum"
//! [grid]
//! spacing = 0.8            # of level 1, the coarsest
//! points = 41              # per side of every box
//! levels = 3               # nested boxes, each with half the spacing
//! [grid.follow]
//! body = 1                 # the boxes from level 2 on follow the black hole
//! [boundary]
//! kind = "fixed"           # the edge keeps its first values (the default for a black hole at rest); "sommerfeld" (the default
//!                          # otherwise): an outgoing-wave rule on every field, which spoils a black hole at rest
//! [initial_data]
//! kind = "kerr_schild"     # or "flat", "gauge_wave", "linear_wave"
//! mass = 1.0
//! kerr_a = 0.0             # the spin parameter a = J/M, along z
//! [gauge]
//! source = "initial"       # H_a of the data, kept (carried along with the data's velocity); "harmonic": 0
//! [evolution]
//! formulation = "gh"
//! t_end = 100.0
//! [evolution.damping]
//! gamma0 = 1.0             # the constraint damping: 1/mass is the default; without a black hole it is required
//! [[excision]]
//! body = 1
//! radius = 1.5             # the excised sphere about the black hole
//! [[observe]]
//! kind = "constraints"     # of the system, and Hamiltonian and momentum constraints, outside the horizon
//! every = 1.0
//! ```

use crate::run::checkpoint::identity::Identity;
use crate::run::registry::keys::{File, Keys};
use crate::run::runfile::{checks, observers, root, ObserveSpec};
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

/// The `[[excision]]` entry.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ExcisionSpec {
    pub radius: f64,
    /// Simple excision (copied time derivatives, the default) or one-sided differences (`scheme = "one_sided"`).
    pub copy: bool,
    pub from_horizon: bool,
    pub buffer: f64,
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
    pub observe: Vec<ObserveSpec>,
    pub checkpoint: Checkpoints,
    /// Its settings, as its checkpoints hold them.
    pub identity: Identity,
    /// The file with every default written out, for its output.
    pub full_text: String,
}

impl GhRunFile {
    /// Where the run ends when `t_end` is not a whole number of steps ([`crate::run::clock::end_beside`]).
    pub fn ends_beside(&self) -> Option<String> {
        crate::run::clock::end_beside(self.t_end, 0.0, self.courant * self.spacing)
    }
    /// What a user should know before running the file: excision is supported for holes at rest only, and a hole at rest needs an edge that
    /// keeps its values.
    pub fn warnings(&self) -> Vec<String> {
        let Some(k) = self.data.black_hole() else { return Vec::new() };
        let mut found = Vec::new();
        if self.excision.is_some() && k.velocity != [0.0; 3] {
            found.push(format!(
                "warning: excision of a moving black hole (velocity = {:?}) is not supported yet: at a spacing of 0.2 M and finer such runs have stopped with non-finite \
                 values (v = 0.1 at 0.1 M: at t = 15 M), and they converge at first to second order; see \"Moving black holes are open\" in the guide's chapter on the \
                 generalized harmonic formulation",
                k.velocity
            ));
        }
        // (numbers: CHANGELOG.md, 0.16.0; 33 points at a spacing of 0.4 M)
        if self.boundary == GhBoundary::Radiative && k.velocity == [0.0; 3] {
            found.push(
                "warning: [boundary] kind = \"sommerfeld\" with a black hole at rest: this condition disturbs the hole's own field at the edge, and the disturbance travels inward. \
                 In our test, with the edge at 6.4 M, the irreducible mass was 2 % too small after a time of 15 M; with \"fixed\" it kept its value to 0.01 %. Use kind = \"fixed\""
                    .into(),
            );
        }
        found
    }
}

/// `[checkpoint]`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Checkpoints {
    pub minutes: f64,
    pub keep_last: bool,
}

impl Checkpoints {
    pub(crate) fn of(file: &File) -> Self {
        let c = file.section("checkpoint");
        Self { minutes: c.num("minutes"), keep_last: c.flag("keep_last") }
    }
}

/// Whether `text` is a GH run file (`[evolution] formulation = "gh"`): such files are read here, not by
/// [`crate::run::runfile::parse`].
pub fn is_gh(text: &str) -> bool {
    crate::run::runfile::is_gh(text)
}

/// `t_end`, `courant` and `dissipation` of the table `[evolution]`.
pub(crate) fn evolution_numbers(ev: &Keys) -> Result<(f64, f64, f64), String> {
    let courant = ev.num("courant");
    Ok((ev.num("t_end"), courant, checks::dissipation_gh(ev.num("dissipation"), courant)?))
}

/// The hole of `kind = "kerr_schild"`: its spin is below its mass.
pub(crate) fn hole(id: &Keys) -> Result<KerrSchild, String> {
    let (mass, spin) = (id.num("mass"), id.num("kerr_a"));
    if spin.abs() < mass { Ok(KerrSchild { spin, ..KerrSchild::schwarzschild(mass) }) } else { Err(format!("[initial_data] mass = {mass}, kerr_a = {spin}: kerr_schild needs |kerr_a| < mass")) }
}

/// `[device] kind`; these runs (`what`) use one card.
pub(crate) fn device(d: &Keys, what: &str) -> Result<String, String> {
    match crate::run::cards::Cards::parse(d)?.refused_for(what) {
        Some(e) => Err(e),
        None => Ok(d.word("kind").into()),
    }
}

/// The one `[[excision]]` entry: that of the one black hole. None without an entry.
pub(crate) fn excision<'a>(file: &File<'a>) -> Result<Option<Keys<'a>>, String> {
    let mut all = file.list("excision");
    if all.len() > 1 {
        return Err(format!("[[excision]] is given {} times, and there is one black hole", all.len()));
    }
    Ok(all.pop())
}

/// Read a GH run file.
pub fn parse(text: &str) -> Result<GhRunFile, String> {
    let root = root(text)?;
    let file = File::read(&root, std::path::Path::new(""), crate::run::registry::builtin::gh())?;
    let [grid, id, ga, ev] = ["grid", "initial_data", "gauge", "evolution"].map(|t| file.section(t));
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
    let fixed = file.section("boundary").opt_word("kind").map_or(at_rest, |b| b == "fixed");
    let mut params = GhParams { gamma0: ev.sub_or_empty("damping").num_or("gamma0", || data.black_hole().map_or(0.0, |k| 1.0 / k.mass)), mu_l: ga.num("mu_l"), mu_s: ga.num("mu_s"), exponent: ga.num("exponent"), ..GhParams::default() };
    let gauge_source = ga.word("source").to_string();
    if gauge_source == "initial"
        && let GhData::KerrSchild(k) = &data
    {
        params.velocity = k.velocity;
    }
    let shift_term = ev.opt_flag("shift_term");
    let excision = excision(&file)?.map(|e| ExcisionSpec { radius: e.num("radius"), copy: e.word("scheme") == "copy", from_horizon: e.flag("from_horizon"), buffer: e.num("buffer") });
    match (&excision, data.black_hole()) {
        (Some(e), _) if shift_term == Some(true) && !e.copy => {
            return Err("[evolution] shift_term needs [[excision]] scheme = \"copy\": the two have not been tested together, and one-sided differences grow on Kerr–Schild slices without it".into());
        }
        (Some(_), None) => return Err("[[excision]] needs a black hole ([initial_data] kind = \"kerr_schild\")".into()),
        (None, Some(_)) => return Err("a Kerr–Schild black hole needs an [[excision]] entry (the singularity is on the grid)".into()),
        _ => {}
    }
    let (t_end, courant, dissipation) = evolution_numbers(&ev)?;
    Ok(GhRunFile {
        spacing: grid.num("spacing"),
        points: grid.int("points"),
        levels: grid.int("levels"),
        centre: grid.vec3("centre"),
        boundary: if fixed { GhBoundary::Fixed } else { GhBoundary::Radiative },
        follow: grid.sub("follow").is_some(),
        data,
        t_end,
        courant,
        dissipation,
        params,
        gauge_source,
        shift_term: shift_term.unwrap_or(excision.as_ref().is_some_and(|e| e.copy)),
        excision,
        device: device(&file.section("device"), "generalized harmonic runs")?,
        observe: observers(&file),
        checkpoint: Checkpoints::of(&file),
        identity: file.identity(),
        full_text: file.full_text(),
    })
}
