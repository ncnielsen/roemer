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
//!                          # otherwise): an outgoing-wave rule on every field, which spoils a black hole at rest; "constraint_preserving":
//!                          # with damping and a small shift at the edge; it needs shorter steps
//! [initial_data]
//! kind = "kerr_schild"     # or "harmonic_schwarzschild", "flat", "gauge_wave", "linear_wave"
//! mass = 1.0
//! kerr_a = 0.0             # the spin parameter a = J/M, along z
//! [gauge]
//! source = "initial"       # H_a of the data, kept (carried along with the data's velocity); "harmonic": 0
//! # fit_start = true       # with "harmonic", mu_l or mu_s: the start's ∂_t of lapse and shift are set so that C_a = 0
//! [evolution]
//! formulation = "gh"
//! t_end = 100.0
//! # difference_order = 6   # differences of sixth order, for a hole at rest without spin, on the processor; 4 when not given
//! # join_order = 6         # points per axis by which a finer box takes its edge from its parent, for a hole at rest without spin; 4 when not given
//! [evolution.damping]
//! gamma0 = 1.0             # the constraint damping: 1/mass is the default; without a black hole it is required
//! [[excision]]
//! body = 1
//! radius = 1.5             # the excised sphere about the black hole
//! [[observe]]
//! kind = "constraints"     # of the system, and Hamiltonian and momentum constraints, outside the horizon
//! every = 1.0
//! ```

use crate::mesh::join::JoinOrder;
use crate::run::checkpoint::identity::Identity;
use crate::run::registry::keys::{File, Keys};
use crate::run::runfile::{checks, observers, root, ObserveSpec};
use super::data::{self, GaugeWave, HarmonicSchwarzschild, KerrSchild, LinearWave, Spacetime};
use super::equations::GhParams;
use super::grid::GhBoundary;

/// The initial data.
#[derive(Clone, Debug, PartialEq)]
pub enum GhData {
    Flat,
    KerrSchild(KerrSchild),
    HarmonicSchwarzschild(HarmonicSchwarzschild),
    GaugeWave { amplitude: f64 },
    LinearWave { amplitude: f64 },
}

impl GhData {
    pub fn spacetime(&self) -> Box<dyn Spacetime> {
        match self {
            GhData::Flat => Box::new(data::Flat),
            GhData::KerrSchild(k) => Box::new(*k),
            GhData::HarmonicSchwarzschild(k) => Box::new(*k),
            GhData::GaugeWave { amplitude } => Box::new(GaugeWave { amplitude: *amplitude }),
            GhData::LinearWave { amplitude } => Box::new(LinearWave { amplitude: *amplitude }),
        }
    }
    /// The black hole, if any: its mass, spin, place and motion. (Of a hole in harmonic coordinates these alone are meant, not the metric.)
    pub fn black_hole(&self) -> Option<KerrSchild> {
        match self {
            GhData::KerrSchild(k) => Some(*k),
            GhData::HarmonicSchwarzschild(k) => Some(KerrSchild { mass: k.mass, spin: 0.0, position: k.position, velocity: k.velocity }),
            _ => None,
        }
    }
    /// The radius of the black hole's horizon at rest in the coordinates of the data, without spin: 2M, or M in harmonic coordinates.
    pub fn horizon_radius(&self) -> Option<f64> {
        match self {
            GhData::KerrSchild(k) => Some(2.0 * k.mass),
            GhData::HarmonicSchwarzschild(k) => Some(k.mass),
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
    /// The time derivatives of lapse and shift at the start are set so that C_a = 0 for the source ([`super::equations::fit_start`]).
    pub fit_start: bool,
    /// [`super::grid::GhGrid::set_shift_term`], with a copy reach of 3. Not given in the file: on with simple excision, off without excision or
    /// with one-sided differences.
    pub shift_term: bool,
    /// Differences of sixth order in space (`difference_order = 6`; [`super::tree::GhTree::set_sixth_order`]), not fourth.
    pub sixth_order: bool,
    /// Points per axis of the interpolation in space that fills a finer box from its parent (`join_order`).
    pub join_order: JoinOrder,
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
        let mut found = Vec::new();
        if self.sixth_order && self.levels > 1 && self.join_order == JoinOrder::Four {
            found.push(format!("warning: {SIXTH} with join_order = 4: the edges of the finer boxes are filled at fourth order, which limits the whole run to that. Use join_order = 6 with it"));
        }
        let Some(k) = self.data.black_hole() else { return found };
        if self.sixth_order && leaves_its_coordinates(&self.data, &self.params, &self.gauge_source) {
            found.push(format!(
                "warning: {SIXTH} with a [gauge] that leaves the coordinates of the hole's data: the metric then changes with time, and the time derivatives copied next to the excised sphere are wrong \
                 at first order in the spacing, whatever the order of the differences. The tests were made in the coordinates of the data. Use source = \"initial\" without mu_l and mu_s"
            ));
        }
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

/// The shell of a `metric_error` observer, about the black hole's exact centre.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Shell {
    pub r_min: f64,
    pub r_max: f64,
}

impl Shell {
    pub(super) fn of(o: &ObserveSpec) -> Self {
        let num = |k: &str| o.keys.get(k).and_then(|v| v.as_float().or(v.as_integer().map(|i| i as f64))).expect("a required number");
        Self { r_min: num("r_min"), r_max: num("r_max") }
    }
    /// It is a shell, and stays among the evolved points of the coarsest box.
    fn check(&self, grid: &Keys, band: usize, data: &GhData, t_end: f64) -> Result<(), String> {
        let said = format!("[[observe]] kind = \"metric_error\": r_min = {}, r_max = {}", self.r_min, self.r_max);
        if self.r_min >= self.r_max {
            return Err(format!("{said}: r_max must be above r_min"));
        }
        let Some(hole) = data.black_hole() else { return Err(format!("{said}: it needs a black hole")) };
        let reach = (0.5 * (grid.int("points") as f64 - 1.0) - band as f64) * grid.num("spacing");
        let centre = grid.vec3("centre");
        let far = [0.0, t_end].iter().flat_map(|&t| (0..3).map(move |a| (hole.centre(t)[a] - centre[a]).abs())).fold(0.0, f64::max);
        if far + self.r_max > reach {
            return Err(format!("{said}: the shell leaves the grid, whose evolved points reach {reach} from its centre"));
        }
        Ok(())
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

/// The velocity of a hole, if it is below light's.
fn below_light(velocity: [f64; 3]) -> Result<[f64; 3], String> {
    if velocity.iter().map(|v| v * v).sum::<f64>() >= 1.0 {
        return Err(format!("[initial_data] velocity = {velocity:?}: use |velocity| < 1"));
    }
    Ok(velocity)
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

/// The excised sphere of a hole in Kerr–Schild coordinates lies inside its horizon, and the ring singularity, of radius |spin| at any speed, inside
/// the sphere. (A radius that an observer's horizon sets while the run goes is not looked at.)
pub(crate) fn sphere_inside(radius: f64, hole: &KerrSchild) -> Result<(), String> {
    let (ring, horizon) = (hole.spin.abs(), hole.nearest_horizon());
    if ring < radius && radius < horizon {
        return Ok(());
    }
    let said = format!("[[excision]] radius = {radius}");
    let near = if hole.velocity == [0.0; 3] { "the horizon" } else { "the nearest point of the moving hole's horizon" };
    if ring >= horizon {
        return Err(format!("{said}: no sphere fits between the ring singularity ({ring}) and {near} ({horizon:.4}): use a smaller kerr_a or velocity"));
    }
    let inner = if ring == 0.0 { "the singularity (0)".to_string() } else { format!("the ring singularity ({ring})") };
    Err(format!("{said}: it must lie between {inner} and {near} ({horizon:.4}): use a value above {ring} and below {horizon:.4}"))
}

/// The least γ₀ M of a black hole with the constraint-preserving edge: the weakest damping that was tested.
const LEAST_DAMPING: f64 = 0.5;

/// Whether the constraint-preserving edge can be used: it needs constraint damping and short steps, and a black hole's own values at the edge
/// must be a solution at rest, in the coordinates that the run keeps. (The shift is looked at on the grid: [`super::edge::refuse_shift`].)
fn preserving_edge(data: &GhData, p: &GhParams, gauge_source: &str, (courant, spacing): (f64, f64)) -> Result<(), String> {
    use super::edge::{largest_courant, DAMPING_LIMIT, NAME};
    if p.gamma0.is_nan() || p.gamma0 <= 0.0 {
        return Err(format!("{NAME} needs [evolution.damping] gamma0 above 0 (it is {}): this edge throws violations of the constraints back, and only the damping removes them", p.gamma0));
    }
    if p.gamma0 * spacing > DAMPING_LIMIT * (1.0 + 1e-12) {
        return Err(format!(
            "{NAME} needs gamma0 × spacing of at most {DAMPING_LIMIT} on level 1 (it is {:.3}): errors grow at this edge when the damping is not resolved. Use a gamma0 of at most {:.3}, or a spacing of at most {:.3}",
            p.gamma0 * spacing,
            (DAMPING_LIMIT / spacing * 1000.0).floor() / 1000.0,
            (DAMPING_LIMIT / p.gamma0 * 1000.0).floor() / 1000.0
        ));
    }
    let most = largest_courant(p.gamma0, spacing);
    if courant > most {
        return Err(format!("{NAME} needs [evolution] courant of at most {:.3} with gamma0 = {} and a spacing of {spacing} (it is {courant}): longer steps are unstable at this edge", (most * 1000.0).floor() / 1000.0, p.gamma0));
    }
    let Some(hole) = data.black_hole() else { return Ok(()) };
    if hole.velocity != [0.0; 3] {
        return Err(format!("{NAME} needs a black hole at rest (velocity = {:?}): the edge keeps what comes in as it was at the start", hole.velocity));
    }
    if leaves_its_coordinates(data, p, gauge_source) {
        return Err(format!("{NAME} with a black hole: with this [gauge] the run leaves the coordinates of its data, whose values at the edge are the given solution"));
    }
    if p.gamma0 * hole.mass < LEAST_DAMPING {
        return Err(format!("{NAME} with a black hole: gamma0 = {} is below {LEAST_DAMPING}/mass = {}, the weakest damping that was tested", p.gamma0, LEAST_DAMPING / hole.mass));
    }
    Ok(())
}

/// How messages name the option.
const SIXTH: &str = "[evolution] difference_order = 6";

/// Whether the run leaves the coordinates of a black hole's data, in which it stands still.
fn leaves_its_coordinates(data: &GhData, p: &GhParams, gauge_source: &str) -> bool {
    (matches!(data, GhData::KerrSchild(_)) && gauge_source == "harmonic") || p.mu_l != 0.0 || p.mu_s != 0.0
}

/// How messages name the joins of sixth order.
const SIX_POINTS: &str = "[evolution] join_order = 6 with formulation = \"gh\"";

/// Why sixth order is not for data that change with time on several levels.
const WAVES_AT_JOINS: &str = "the joins between the boxes are of third order in time, and a moving wave did not get more accurate at every output";

/// The joins of sixth order are for a black hole at rest without spin.
fn joins_of_sixth_order(data: &GhData, device: &str) -> Result<(), String> {
    let why = match data.black_hole() {
        Some(hole) if hole.velocity == [0.0; 3] && hole.spin == 0.0 => None,
        Some(hole) if hole.velocity == [0.0; 3] => Some(format!("they have not been tested with a spinning one (kerr_a = {})", hole.spin)),
        _ => Some(WAVES_AT_JOINS.into()),
    };
    if let Some(why) = why {
        return Err(format!("{SIX_POINTS} is for a black hole at rest without spin only: {why}. Leave the key out"));
    }
    if device == "gpu" {
        return Err(format!("{SIX_POINTS} runs on the processor only: [device] kind = \"cpu\""));
    }
    Ok(())
}

/// What differences of sixth order cannot be used with. (The layer of copied time derivatives and the boxes' room are looked at on the grid:
/// [`super::run::build`].)
fn sixth_order(data: &GhData, levels: usize, excision: Option<&ExcisionSpec>, boundary: GhBoundary, device: &str) -> Result<(), String> {
    if let Some(hole) = data.black_hole() {
        if hole.velocity != [0.0; 3] {
            return Err(format!("{SIXTH} needs a black hole at rest (velocity = {:?}): the time derivatives copied next to the excised sphere are wrong at first order in the spacing when the hole moves", hole.velocity));
        }
        if hole.spin != 0.0 {
            return Err(format!("{SIXTH} needs a black hole without spin (kerr_a = {}): it has not been tested with a spinning one", hole.spin));
        }
    } else {
        let why = if levels > 1 { WAVES_AT_JOINS } else { "with an outer edge, which every run file of this formulation has, one level was tested with such a hole only" };
        return Err(format!("{SIXTH} is for a black hole at rest without spin only: {why}. Leave the key out"));
    }
    if excision.is_some_and(|e| !e.copy) {
        return Err(format!("{SIXTH} needs [[excision]] scheme = \"copy\": the one-sided differences are of fourth order"));
    }
    match boundary {
        GhBoundary::Radiative => return Err(format!("{SIXTH} needs [boundary] kind = \"fixed\": the outgoing-wave edge, kind = \"sommerfeld\", is of fourth order")),
        GhBoundary::ConstraintPreserving => return Err(format!("{SIXTH} needs [boundary] kind = \"fixed\": kind = \"constraint_preserving\" has differences of its own next to the edge, made for fourth order inside")),
        _ => {}
    }
    if device == "gpu" {
        return Err(format!("{SIXTH} runs on the processor only: [device] kind = \"cpu\""));
    }
    Ok(())
}

/// Read a GH run file.
pub fn parse(text: &str) -> Result<GhRunFile, String> {
    let root = root(text)?;
    let file = File::read(&root, std::path::Path::new(""), crate::run::registry::builtin::gh())?;
    let [grid, id, ga, ev] = ["grid", "initial_data", "gauge", "evolution"].map(|t| file.section(t));
    let data = match file.kind() {
        "kerr_schild" => {
            let ks = KerrSchild { position: id.vec3("position"), velocity: id.vec3("velocity"), ..hole(&id)? };
            GhData::KerrSchild(KerrSchild { velocity: below_light(ks.velocity)?, ..ks })
        }
        "harmonic_schwarzschild" => {
            let hole = HarmonicSchwarzschild { mass: id.num("mass"), position: id.vec3("position"), velocity: below_light(id.vec3("velocity"))? };
            GhData::HarmonicSchwarzschild(hole)
        }
        "gauge_wave" => GhData::GaugeWave { amplitude: id.num("amplitude") },
        "linear_wave" => GhData::LinearWave { amplitude: id.num("amplitude") },
        _ => GhData::Flat,
    };
    // a black hole at rest is stationary: its values at the edge are exact. The outgoing-wave rule moves the stored gauge source, which falls
    // like 1/r², and with spin the metric too, and spoils the hole within some tens of M
    let at_rest = data.black_hole().is_some_and(|k| k.velocity == [0.0; 3]);
    let boundary = match file.section("boundary").opt_word("kind") {
        Some("constraint_preserving") => GhBoundary::ConstraintPreserving,
        Some("fixed") => GhBoundary::Fixed,
        None if at_rest => GhBoundary::Fixed,
        _ => GhBoundary::Radiative,
    };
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
        (Some(_), None) => return Err("[[excision]] needs a black hole ([initial_data] kind = \"kerr_schild\" or \"harmonic_schwarzschild\")".into()),
        (None, Some(_)) => return Err("a black hole needs an [[excision]] entry (the singularity is on the grid)".into()),
        _ => {}
    }
    // (a moving hole's horizon is flattened along its motion)
    if let (Some(e), GhData::HarmonicSchwarzschild(k)) = (&excision, &data) {
        let nearest = k.mass * (1.0 - k.velocity.iter().map(|v| v * v).sum::<f64>()).sqrt();
        if e.radius >= nearest {
            return Err(format!("[[excision]] radius = {}: the horizon of kind = \"harmonic_schwarzschild\" comes as near as {nearest} to the centre (in harmonic coordinates its radius is the mass); cut inside it, at 0.75 of that or so", e.radius));
        }
    }
    if let (Some(e), GhData::KerrSchild(k)) = (&excision, &data) {
        sphere_inside(e.radius, k)?;
    }
    let (t_end, courant, dissipation) = evolution_numbers(&ev)?;
    let observe = observers(&file);
    let device = device(&file.section("device"), "generalized harmonic runs")?;
    if boundary == GhBoundary::ConstraintPreserving {
        preserving_edge(&data, &params, &gauge_source, (courant, grid.num("spacing")))?;
        if device == "gpu" {
            return Err("[boundary] kind = \"constraint_preserving\" runs on the processor only: [device] kind = \"cpu\"".into());
        }
    }
    let sixth = match ev.int("difference_order") {
        4 => false,
        6 => true,
        n => return Err(format!("[evolution] difference_order = {n}: 4 or 6")),
    };
    if sixth {
        sixth_order(&data, grid.int("levels"), excision.as_ref(), boundary, &device)?;
    }
    let join_order = JoinOrder::of(ev.int("join_order")).ok_or_else(|| format!("[evolution] join_order = {}: 4 or 6", ev.int("join_order")))?;
    // (one level refuses the key)
    if join_order != JoinOrder::Four {
        joins_of_sixth_order(&data, &device)?;
    }
    if let Some(o) = observe.iter().find(|o| o.kind == "metric_error") {
        let shell = Shell::of(o);
        shell.check(&grid, super::grid::BAND + sixth as usize, &data, t_end)?;
        if leaves_its_coordinates(&data, &params, &gauge_source) {
            return Err("[[observe]] kind = \"metric_error\": with this [gauge] the run leaves the coordinates of its data, in which the exact solution is known".into());
        }
    }
    Ok(GhRunFile {
        spacing: grid.num("spacing"),
        points: grid.int("points"),
        levels: grid.int("levels"),
        centre: grid.vec3("centre"),
        boundary,
        follow: grid.sub("follow").is_some(),
        data,
        t_end,
        courant,
        dissipation,
        params,
        gauge_source,
        fit_start: ga.flag("fit_start"),
        shift_term: shift_term.unwrap_or(excision.as_ref().is_some_and(|e| e.copy)),
        sixth_order: sixth,
        join_order,
        excision,
        device,
        observe,
        checkpoint: Checkpoints::of(&file),
        identity: file.identity(),
        full_text: file.full_text(),
    })
}
