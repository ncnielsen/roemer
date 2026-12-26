//! Checkpoint identity, version 1, read so that checkpoints of 0.9 resume: the run file's `Debug` form as it stands in
//! those checkpoints (NRCKPT02–05, NRCKFL01, NRCKFT01), frozen here as hand-written printers.
//!
//! Each printer writes exactly what `#[derive(Debug)]` (or the hand-written `Debug` of [`crate::run::runfile`]) printed
//! for its type at 0.9, field by field, so that changes of the run-file types cannot change
//! the identity of an existing checkpoint. Only the formatting of the primitive values (`f64`, integers, `bool`,
//! strings) is taken from the standard library's `Debug`, which is what wrote them; TOML date-times (not used by any
//! run-file key) keep the `toml` crate's `Debug`.
//!
//! The golden-strings test (`solver/tests/identity_v1_golden.rs`) checks every run file of the repository against
//! the strings recorded at 0.9. The identity written into checkpoints is [`super::identity`] (version 2).
//!
//! The branch check (`roemer run --from`) reads a version-1 identity field by field ([`check_branch`]).

use crate::hydro::fluid3d::{Atmosphere, FailedRecovery};
use crate::hydro::fluid_scheme::{FaceMetric, FluidScheme, Reconstruction, Riemann};
use crate::mesh::refinement_tree::{RefineCriterion, RegridSettings};
use crate::run::runfile::{AdaptiveSpec, DeviceKind, EosSpec, EvolutionSpec, Follow, GaugeSpec, GridSpec, InitialDataSpec, LoreneSpec, ObserveSpec, PunctureSolver, PunctureSpec, RunFile, StarSpec, XctsSpec, XctsStarSpec};
use crate::spacetime::z4c::{DriverCoefficient, Formulation, Gauge, Lapse, Shift, Z4cParams};

/// A run's version-1 identities: the run file's form with `[evolution] device = "cpu"` (written, and accepted on
/// either device: the processor and the GPU give computationally equivalent (identical to the last bit) results) and
/// the form with "gpu" that GPU runs of roemer 0.8 and earlier wrote (accepted). What roemer 0.9's
/// `runner::checkpoint_identities` returns.
pub fn forms(rf: &RunFile) -> [String; 2] {
    let mut r = rf.clone();
    r.device.kind = DeviceKind::Cpu;
    let cpu = run_file(&r);
    r.device.kind = DeviceKind::Gpu;
    [cpu, run_file(&r)]
}

/// Whether a saved version-1 identity is one of `rf`'s ([`forms`]).
pub fn matches(saved: &[u8], rf: &RunFile) -> bool {
    forms(rf).iter().any(|i| i.as_bytes() == saved)
}

/// The run file's version-1 form (0.9's `format!("{rf:?}")`), device as it is.
pub fn run_file(rf: &RunFile) -> String {
    Struct::new("RunFile")
        .field("grid", grid(&rf.grid))
        .field("initial_data", initial_data(&rf.initial_data))
        .field("gauge", gauge(&rf.gauge))
        .field("evolution", evolution(&rf.evolution, rf.device.kind))
        .field("observe", list(rf.observe.iter().map(observe)))
        .finish()
}

/// One observer's version-1 form (0.9's `format!("{o:?}")`).
pub fn observe(o: &ObserveSpec) -> String {
    let keys = map(o.keys.iter().map(|(k, v)| (string(k), toml_value(v))));
    Struct::new("ObserveSpec").field("kind", string(&o.kind)).field("every", f(o.every)).field("keys", keys).finish()
}

// ------------------------------------------------------------------------------------------------------------
// the 0.9 types, one printer each

fn grid(g: &GridSpec) -> String {
    let mut s = Struct::new("GridSpec")
        .field("spacing", f(g.spacing))
        .field("points", u(g.points))
        .field("levels", u(g.levels))
        .field("centre", array3(&g.centre))
        .field("periodic", b(g.periodic))
        .field("follow", option(g.follow.as_ref().map(follow)))
        .field("follow_from", u(g.follow_from))
        .field("chains_from", option(g.chains_from.map(u)))
        .field("chain_points", u(g.chain_points));
    // (only when it differs from `points`, as the hand-written Debug of 0.6)
    if g.common_points != g.points {
        s = s.field("common_points", u(g.common_points));
    }
    if let Some(a) = &g.adaptive {
        s = s.field("adaptive", adaptive(a));
    }
    s.finish()
}

fn follow(x: &Follow) -> String {
    match x {
        Follow::Puncture(k) => format!("Puncture({})", u(*k)),
        Follow::Mean => "Mean".into(),
    }
}

fn adaptive(a: &AdaptiveSpec) -> String {
    Struct::new("AdaptiveSpec").field("regrid_every", u(a.regrid_every)).field("settings", regrid(&a.settings)).field("puncture_points", u(a.puncture_points)).finish()
}

fn regrid(r: &RegridSettings) -> String {
    let criterion = match r.criterion {
        RefineCriterion::None => "None",
        RefineCriterion::ChiGradient => "ChiGradient",
        RefineCriterion::LapseGradient => "LapseGradient",
        RefineCriterion::ChiSecond => "ChiSecond",
        RefineCriterion::LapseSecond => "LapseSecond",
    };
    Struct::new("RegridSettings")
        .field("from", u(r.from))
        .field("criterion", criterion.into())
        .field("threshold", f(r.threshold))
        .field("buffer", u(r.buffer))
        .field("min_box", u(r.min_box))
        .field("max_box", u(r.max_box))
        .field("max_boxes", u(r.max_boxes))
        .field("efficiency", f(r.efficiency))
        .finish()
}

fn puncture(p: &PunctureSpec) -> String {
    Struct::new("PunctureSpec").field("mass", f(p.mass)).field("position", array3(&p.position)).field("momentum", array3(&p.momentum)).field("spin", array3(&p.spin)).finish()
}

fn eos(e: &EosSpec) -> String {
    Struct::new("EosSpec")
        .field("name", string(&e.name))
        .field("k0", f(e.k0))
        .field("gammas", list(e.gammas.iter().map(|x| f(*x))))
        .field("densities", list(e.densities.iter().map(|x| f(*x))))
        .field("gamma_th", f(e.gamma_th))
        .finish()
}

fn xcts_star(s: &XctsStarSpec) -> String {
    let mut d = Struct::new("XctsStarSpec").field("k", f(s.k)).field("gamma", f(s.gamma)).field("rho_c", f(s.rho_c)).field("rho_atm", f(s.rho_atm));
    if let Some(e) = &s.eos {
        d = d.field("eos", eos(e));
    }
    d.finish()
}

fn xcts(x: &XctsSpec) -> String {
    Struct::new("XctsSpec")
        .field("black_holes", list(x.black_holes.iter().map(puncture)))
        .field("star", option(x.star.as_ref().map(xcts_star)))
        .field("omega", array3(&x.omega))
        .field("lapse_at_puncture", f(x.lapse_at_puncture))
        .field("tolerance", f(x.tolerance))
        .field("solved_gauge", b(x.solved_gauge))
        .finish()
}

fn star(s: &StarSpec) -> String {
    Struct::new("StarSpec").field("k", f(s.k)).field("rho_c", f(s.rho_c)).field("position", array3(&s.position)).field("velocity", array3(&s.velocity)).finish()
}

fn lorene(l: &LoreneSpec) -> String {
    Struct::new("LoreneSpec")
        .field("file", string(&l.file))
        .field("rho_atm", f(l.rho_atm))
        .field("gauge_from_data", b(l.gauge_from_data))
        .field("star_centres", list(l.star_centres.iter().map(array3)))
        .finish()
}

fn initial_data(d: &InitialDataSpec) -> String {
    match d {
        InitialDataSpec::Flat => "Flat".into(),
        InitialDataSpec::Punctures(ps, PunctureSolver::FiniteDifference) => format!("Punctures({})", list(ps.iter().map(puncture))),
        InitialDataSpec::Punctures(ps, PunctureSolver::Spectral(r)) => {
            let res = Struct::new("SpectralResolution").field("n_a", u(r.n_a)).field("n_b", u(r.n_b)).field("n_phi", u(r.n_phi)).finish();
            format!("Punctures({}, Spectral({res}))", list(ps.iter().map(puncture)))
        }
        InitialDataSpec::Tov { k, gamma, rho_c, rho_atm, pressure_factor, velocity, eos: e } => {
            let mut s = Struct::new("Tov").field("k", f(*k)).field("gamma", f(*gamma)).field("rho_c", f(*rho_c)).field("rho_atm", f(*rho_atm)).field("pressure_factor", f(*pressure_factor)).field("velocity", f(*velocity));
            if let Some(e) = e {
                s = s.field("eos", eos(e));
            }
            s.finish()
        }
        InitialDataSpec::Xcts(x) => format!("Xcts({})", xcts(x)),
        InitialDataSpec::Stars { gamma, rho_atm, stars, eos: e } => {
            let mut s = Struct::new("Stars").field("gamma", f(*gamma)).field("rho_atm", f(*rho_atm)).field("stars", list(stars.iter().map(star)));
            if let Some(e) = e {
                s = s.field("eos", eos(e));
            }
            s.finish()
        }
        InitialDataSpec::Lorene(l) => format!("Lorene({})", lorene(l)),
        InitialDataSpec::Other { kind, table } => Struct::new("Other").field("kind", string(kind)).field("table", toml_table(table)).finish(),
    }
}

fn scheme(s: Formulation) -> String {
    match s {
        Formulation::Z4c => "Z4c",
        Formulation::Ccz4 => "Ccz4",
        Formulation::Z4cc => "Z4cc",
        Formulation::Bssn => "Bssn",
    }
    .into()
}

/// The gauge ([`Gauge`]) as the five booleans of roemer 0.9's parameters: evolve_lapse, harmonic, evolve_shift,
/// harmonic_shift, driver_unit. Identity v2 prints them too.
pub(crate) fn gauge_flags(g: &Gauge) -> [bool; 5] {
    let shift_flags = match g.shift {
        Shift::GammaDriver { coefficient: DriverCoefficient::ThreeQuarters, .. } => [true, false, false],
        Shift::GammaDriver { coefficient: DriverCoefficient::One, .. } => [true, false, true],
        Shift::Harmonic => [true, true, false],
        Shift::Frozen => [false, false, false],
    };
    [g.lapse != Lapse::Frozen, g.lapse == Lapse::Harmonic, shift_flags[0], shift_flags[1], shift_flags[2]]
}

/// The parameters' `Debug` form of roemer 0.9, with η printed as `eta` (for a run file [`GaugeSpec::identity_eta`]). The
/// identities of version-3 checkpoints of `Simulation` print their parameters with it too.
pub fn z4c_params_form(p: &Z4cParams, eta: f64) -> String {
    let [evolve_lapse, harmonic, evolve_shift, harmonic_shift, driver_unit] = gauge_flags(&p.gauge);
    let mut s = Struct::new("Z4cParams")
        .field("kappa1", f(p.damping.kappa1))
        .field("kappa2", f(p.damping.kappa2))
        .field("eta", f(eta))
        .field("evolve_lapse", b(evolve_lapse))
        .field("harmonic", b(harmonic))
        .field("evolve_shift", b(evolve_shift))
        .field("harmonic_shift", b(harmonic_shift))
        .field("driver_unit", b(driver_unit))
        .field("scheme", scheme(p.formulation));
    // (only when not 0, as the hand-written Debug of 0.10; earlier releases had no such field)
    if p.ko_shift_weight != 0.0 {
        s = s.field("ko_shift_weight", f(p.ko_shift_weight));
    }
    if p.damping.divide_by_lapse {
        s = s.field("divide_by_lapse", b(true));
    }
    // (the same: only when on)
    if p.impose_algebraic_constraints {
        s = s.field("impose_algebraic_constraints", b(true));
    }
    if p.ricci_gamma != crate::spacetime::z4c::RicciGamma::Evolved {
        s = s.field("ricci_gamma", format!("{:?}", p.ricci_gamma));
    }
    if p.dissipation_weight != Default::default() {
        s = s.field("dissipation_weight", format!("{:?}", p.dissipation_weight));
    }
    s.finish()
}

fn gauge(g: &GaugeSpec) -> String {
    Struct::new("GaugeSpec").field("params", z4c_params_form(&g.params, g.identity_eta())).field("pre_collapsed_lapse", b(g.pre_collapsed_lapse)).finish()
}

fn fluid_scheme(s: &FluidScheme) -> String {
    let rec = match s.reconstruction {
        Reconstruction::Mc => "Mc",
        Reconstruction::WenoZ => "WenoZ",
        Reconstruction::Ppm => "Ppm",
        Reconstruction::Mp5 => "Mp5",
    };
    let riemann = match s.riemann {
        Riemann::Hlle => "Hlle",
        Riemann::Hllc => "Hllc",
    };
    let mut t = Struct::new("FluidScheme").field("reconstruction", rec.into()).field("riemann", riemann.into()).field("positivity", b(s.positivity));
    // (as the hand-written Debug)
    match s.face_metric {
        FaceMetric::Mean => {}
        FaceMetric::FourPoint => t = t.field("face_metric", "FourPoint".into()),
        FaceMetric::FromPoints => t = t.field("face_metric", "FromPoints".into()),
    }
    t.finish()
}

fn atmosphere(a: &Atmosphere) -> String {
    let mut s = Struct::new("Atmosphere")
        .field("threshold", f(a.threshold))
        .field("reset_below", option(a.reset_below.map(f)))
        .field("cold_below", option(a.cold_below.map(f)))
        .field("profile", option(a.profile.map(|(r0, n)| format!("({}, {})", f(r0), f(n)))))
        .field("pressure_floor", option(a.pressure_floor.map(f)));
    // (only when not the default, as the hand-written Debug of 0.9.3)
    if a.failed_recovery != FailedRecovery::Atmosphere {
        let name = match a.failed_recovery {
            FailedRecovery::Atmosphere => "Atmosphere",
            FailedRecovery::KeepDensity => "KeepDensity",
        };
        s = s.field("failed_recovery", name.into());
    }
    // (0.10's bounds of the profile, only when given, as the hand-written Debug)
    if let Some(r) = a.rho_floor {
        s = s.field("rho_floor", f(r));
    }
    if let Some(n) = a.temperature_power {
        s = s.field("temperature_power", f(n));
    }
    s.finish()
}

fn evolution(e: &EvolutionSpec, device: DeviceKind) -> String {
    let mut s = Struct::new("EvolutionSpec").field("t_end", f(e.t_end)).field("courant", f(e.courant)).field("dissipation", f(e.dissipation)).field("cowling", b(e.cowling)).field("device", string(device.name()));
    if let Some(a) = e.fluid_excision_lapse {
        s = s.field("fluid_excision_lapse", f(a));
    }
    // (each printed only when not the default, as the hand-written Debug of 0.9)
    if !e.fluid_scheme.is_default() {
        s = s.field("fluid_scheme", fluid_scheme(&e.fluid_scheme));
    }
    // (as 0.9 read the file: without failed_recovery, "atmosphere", EvolutionSpec::atmosphere_0_9)
    let a = e.atmosphere_0_9();
    if !a.is_default() {
        s = s.field("atmosphere", atmosphere(&a));
    }
    // (0.10's prolongation, as the hand-written Debug: only when "mc" is named; 0.9 had minmod only)
    if e.prolongation_0_9() == crate::hydro::fluid_cells::Prolongation::Mc {
        s = s.field("prolongation", "Mc".into());
    }
    // (only when not the default; earlier releases had no such key)
    if e.outer_edge != Default::default() {
        s = s.field("outer_edge", format!("{:?}", e.outer_edge));
    }
    if e.join_order != Default::default() {
        s = s.field("join_order", format!("{:?}", e.join_order));
    }
    s.finish()
}

fn toml_value(v: &toml::Value) -> String {
    match v {
        toml::Value::String(s) => format!("String({})", string(s)),
        toml::Value::Integer(i) => format!("Integer({i:?})"),
        toml::Value::Float(x) => format!("Float({})", f(*x)),
        toml::Value::Boolean(x) => format!("Boolean({})", b(*x)),
        toml::Value::Datetime(d) => format!("Datetime({d:?})"),
        toml::Value::Array(a) => format!("Array({})", list(a.iter().map(toml_value))),
        toml::Value::Table(t) => format!("Table({})", toml_table(t)),
    }
}

fn toml_table(t: &toml::Table) -> String {
    map(t.iter().map(|(k, v)| (string(k), toml_value(v))))
}

// ------------------------------------------------------------------------------------------------------------
// the shapes of the standard library's non-alternate `Debug` (`{:?}`)

fn f(x: f64) -> String {
    format!("{x:?}")
}
fn u(x: usize) -> String {
    format!("{x:?}")
}
fn b(x: bool) -> String {
    format!("{x:?}")
}
fn string(s: &str) -> String {
    format!("{s:?}")
}
fn array3(a: &[f64; 3]) -> String {
    list(a.iter().map(|x| f(*x)))
}
fn option(x: Option<String>) -> String {
    match x {
        Some(v) => format!("Some({v})"),
        None => "None".into(),
    }
}
/// `[a, b]`, `[]` when empty.
fn list(items: impl Iterator<Item = String>) -> String {
    format!("[{}]", items.collect::<Vec<_>>().join(", "))
}
/// `{k: v, k: v}`, `{}` when empty.
fn map(items: impl Iterator<Item = (String, String)>) -> String {
    format!("{{{}}}", items.map(|(k, v)| format!("{k}: {v}")).collect::<Vec<_>>().join(", "))
}

/// `Name { a: x, b: y }`; `Name` without fields (as `debug_struct`).
struct Struct {
    name: &'static str,
    fields: Vec<(&'static str, String)>,
}

impl Struct {
    fn new(name: &'static str) -> Self {
        Self { name, fields: Vec::new() }
    }
    fn field(mut self, k: &'static str, v: String) -> Self {
        self.fields.push((k, v));
        self
    }
    fn finish(self) -> String {
        if self.fields.is_empty() {
            return self.name.into();
        }
        format!("{} {{ {} }}", self.name, self.fields.iter().map(|(k, v)| format!("{k}: {v}")).collect::<Vec<_>>().join(", "))
    }
}

// ------------------------------------------------------------------------------------------------------------
// the 0.9 branch check, reading a version-1 identity field by field (moved from runner/branch.rs, unchanged)

/// Split `s` at the commas at nesting depth 0 (outside brackets and strings).
fn split_top(s: &str) -> Vec<&str> {
    let (mut depth, mut in_str, mut esc, mut start) = (0i32, false, false, 0usize);
    let mut parts = Vec::new();
    for (i, ch) in s.char_indices() {
        if in_str {
            match (esc, ch) {
                (true, _) => esc = false,
                (false, '\\') => esc = true,
                (false, '"') => in_str = false,
                _ => {}
            }
            continue;
        }
        match ch {
            '"' => in_str = true,
            '{' | '[' | '(' => depth += 1,
            '}' | ']' | ')' => depth -= 1,
            ',' if depth == 0 => {
                parts.push(s[start..i].trim());
                start = i + 1;
            }
            _ => {}
        }
    }
    let last = s[start..].trim();
    if !last.is_empty() {
        parts.push(last);
    }
    parts
}

/// The fields of a `Debug` struct `Name { a: x, b: y }` as (name, value); None if `s` is not of that form.
pub(crate) fn fields(s: &str) -> Option<Vec<(&str, &str)>> {
    let s = s.trim();
    let open = s.find('{')?;
    let body = s.strip_suffix('}')?[open + 1..].trim();
    split_top(body).into_iter().map(|f| f.split_once(':').map(|(k, v)| (k.trim(), v.trim()))).collect()
}

/// The elements of a `Debug` list `[a, b]`.
fn items(s: &str) -> Option<Vec<&str>> {
    Some(split_top(s.trim().strip_prefix('[')?.strip_suffix(']')?))
}

fn field<'a>(f: &[(&'a str, &'a str)], k: &str) -> Option<&'a str> {
    f.iter().find(|(n, _)| *n == k).map(|(_, v)| *v)
}

/// The names of the fields of two `Debug` structs that differ (all of them if either is not a struct).
fn differing(a: &str, b: &str) -> Vec<String> {
    match (fields(a), fields(b)) {
        (Some(fa), Some(fb)) => {
            let mut names: Vec<&str> = fa.iter().chain(&fb).map(|(n, _)| *n).collect();
            names.dedup();
            let mut seen = Vec::new();
            for n in names {
                if !seen.contains(&n.to_string()) && field(&fa, n) != field(&fb, n) {
                    seen.push(n.to_string());
                }
            }
            seen
        }
        _ => vec!["(the whole section)".into()],
    }
}

/// What a branch takes from the original run file.
#[derive(Debug)]
pub struct Original {
    /// `[evolution] courant` of the original run: its time step is courant × spacing.
    pub courant: f64,
    /// Each of the original observers' version-1 form, in order.
    pub observe: Vec<String>,
}

/// Whether the checkpoint of identity `original` has a periodic box that went from `[grid] centre` on, where the same run
/// file now lays it about the centre.
pub(crate) fn box_moved(original: &str, rf: &RunFile) -> bool {
    original.contains("periodic: true") && rf.grid.periodic && !crate::spacetime::cosmology::run::is_cosmological(rf)
}

impl Original {
    /// Whether observer `i` of the branch is the original's observer `i`, unchanged.
    pub fn same_observer(&self, i: usize, o: &ObserveSpec) -> bool {
        self.observe.get(i).is_some_and(|s| *s == observe(o))
    }

    /// The number of the original's tracer observers (each has a state in the checkpoint).
    pub fn tracer_observers(&self) -> usize {
        self.observe.iter().filter(|o| fields(o).and_then(|f| field(&f, "kind").map(|k| k == "\"tracers\"")).unwrap_or(false)).count()
    }
}

/// Check that `rf` may branch from a checkpoint whose run file's version-1 identity is `original`: everything that
/// defines the state and its layout is the same (`[grid]`, `[initial_data]`, the formulation `[gauge] scheme`,
/// `[evolution] cowling` and the fluid's ghost cells, 2 for MC and 4 for the other reconstructions); the numerics
/// may differ. The error names the sections and keys that differ.
pub fn check_branch(original: &str, rf: &RunFile) -> Result<Original, String> {
    if box_moved(original, rf) {
        return Err(format!("cannot branch from this checkpoint: {}", super::identity::BOX_MOVED));
    }
    let bad = || "the checkpoint's run-file identity could not be read".to_string();
    let mine = run_file(rf);
    let (fo, fm) = (fields(original).ok_or_else(bad)?, fields(&mine).ok_or_else(bad)?);
    let get = |f: &[(&str, &str)], k: &str| field(f, k).ok_or_else(bad).map(str::to_string);
    let mut problems = Vec::new();
    for (sec, key) in [("[grid]", "grid"), ("[initial_data]", "initial_data")] {
        let (a, b) = (get(&fo, key)?, get(&fm, key)?);
        if a != b {
            problems.push(format!("{sec} differs ({})", differing(&a, &b).join(", ")));
        }
    }
    let scheme = |g: &str| fields(g).and_then(|f| field(&f, "params").map(str::to_string)).and_then(|p| fields(&p).and_then(|f| field(&f, "scheme").map(str::to_string)));
    let (so, sm) = (scheme(&get(&fo, "gauge")?), scheme(&get(&fm, "gauge")?));
    if so != sm {
        problems.push(format!("[gauge] scheme differs ({} in the checkpoint, {} here)", so.unwrap_or_default(), sm.unwrap_or_default()));
    }
    let eo_s = get(&fo, "evolution")?;
    let eo = fields(&eo_s).ok_or_else(bad)?;
    let cowling = field(&eo, "cowling").ok_or_else(bad)?;
    if cowling != b(rf.evolution.cowling) {
        problems.push(format!("[evolution] cowling differs ({cowling} in the checkpoint): the spacetime is evolved in one and not in the other"));
    }
    // the fluid's ghost cells decide which cells are active: 2 for MC (the default), 4 for the others
    let ghost_o = match field(&eo, "fluid_scheme").and_then(fields).and_then(|f| field(&f, "reconstruction").map(str::to_string)) {
        Some(r) if r != "Mc" => 4,
        _ => FluidScheme::default().ghost(),
    };
    if ghost_o != rf.evolution.fluid_scheme.ghost() {
        problems.push(format!(
            "[fluid] reconstruction changes the fluid's ghost cells ({ghost_o} in the checkpoint, {} here): MC and the higher-order reconstructions (wenoz, ppm, mp5) cannot be exchanged",
            rf.evolution.fluid_scheme.ghost()
        ));
    }
    if !problems.is_empty() {
        return Err(format!(
            "cannot branch from this checkpoint: {}. Only the numerics may differ ([evolution] dissipation, courant, t_end, device; [fluid] reconstruction, riemann, positivity, excision_lapse and [fluid.atmosphere]; the gauge's parameters; the observers)",
            problems.join("; ")
        ));
    }
    let courant = field(&eo, "courant").and_then(|v| v.parse::<f64>().ok()).ok_or_else(bad)?;
    let observe = items(&get(&fo, "observe")?).ok_or_else(bad)?.into_iter().map(str::to_string).collect();
    Ok(Original { courant, observe })
}

#[cfg(test)]
mod tests;
