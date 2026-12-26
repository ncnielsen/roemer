//! Checkpoint identity, version 2, the one written into checkpoints:
//! explicit canonical text per part of the run file, written by functions of this module rather than by `Debug`
//! so that a type's `Debug` can change without invalidating checkpoints.
//!
//! The parts, each a list of `key = value` lines in a fixed order under `[section]` headings:
//! - **state**: what defines the evolved state and its layout: `[grid]`, `[initial_data]`, the formulation (`[gauge]
//!   scheme` and the initial lapse), `cowling`, the fluid's ghost cells, and which physics is present (the fluid
//!   and its equation of state). Resume and branch both need it equal.
//! - **numerics**: `[evolution]` t_end, courant, dissipation (dissipation_shift_weight, impose_algebraic_constraints, ricci_gamma, dissipation_weight, outer_edge and join_order when given); the fluid's numerics (reconstruction, Riemann solver,
//!   positivity, excision lapse, atmosphere); the gauge's parameters. Resume needs it equal; a branch may change it.
//! - **observers**: one line per `[[observe]]` (kind, every, its keys sorted, typed). Resume needs them equal; a
//!   branch carries observers over by their text.
//! - **inputs**: every external file the run reads (LORENE's or FUKA's values) with its path, size and SHA-256, and for LORENE
//!   the data set's Γ and K: a changed file refuses resume and branch, naming it.
//!
//! The device is not part of the identity: a checkpoint resumes on either.
//!
//! Numbers are written with Rust's shortest exact form (`{:?}` of an f64, which reads back to the same bits), text
//! values quoted with escapes, so the text is canonical: equal run files give equal text, and different values
//! different text.

use super::sha256::{hex, sha256_file};
use crate::run::runfile::{EosSpec, InitialDataSpec, ObserveSpec, PunctureSolver, PunctureSpec, RunFile};
use std::fmt::Write as _;

/// The version written in the header's `[identity] version`.
pub const VERSION: i64 = 2;

/// An external file a run reads, as it was when the identity was taken.
#[derive(Clone, Debug, PartialEq)]
pub struct Input {
    /// The path as the run file names it.
    pub path: String,
    /// Its size in bytes.
    pub bytes: u64,
    /// Its SHA-256 (hexadecimal).
    pub sha256: String,
    /// LORENE values: the data set's polytrope Γ and K.
    pub lorene_gamma_k: Option<(f64, f64)>,
}

/// A run's version-2 identity.
#[derive(Clone, Debug, PartialEq)]
pub struct Identity {
    pub state: String,
    pub numerics: String,
    pub observers: Vec<String>,
    pub inputs: Vec<Input>,
}

impl Identity {
    /// The identity of `rf` with its input files read (their sizes, hashes and LORENE's Γ and K).
    pub fn of(rf: &RunFile) -> Result<Self, String> {
        Ok(Self { inputs: inputs(rf)?, ..Self::without_inputs(rf) })
    }

    /// The identity of `rf` without reading its input files (`inputs` empty).
    pub fn without_inputs(rf: &RunFile) -> Self {
        Self { state: state(rf), numerics: numerics(rf), observers: rf.observe.iter().map(observer).collect(), inputs: Vec::new() }
    }

    /// Whether a run with identity `self` may resume from a checkpoint with identity `saved`: everything equal.
    /// The error names what differs.
    pub fn may_resume(&self, saved: &Identity) -> Result<(), String> {
        let mut problems = Vec::new();
        if box_moved(&saved.state, &self.state) {
            problems.push(BOX_MOVED.into());
        } else if self.state != saved.state {
            problems.push(format!("the state differs ({})", differing_lines(&saved.state, &self.state)));
        }
        if self.numerics != saved.numerics {
            problems.push(format!("the numerics differ ({})", differing_lines(&saved.numerics, &self.numerics)));
        }
        if self.observers != saved.observers {
            problems.push("the observers differ".into());
        }
        problems.extend(changed_inputs(saved, self));
        if problems.is_empty() { Ok(()) } else { Err(format!("written by a different run file: {}; remove it to start again", problems.join("; "))) }
    }

    /// Whether a run with identity `self` may branch from a checkpoint with identity `saved`: the state and the
    /// input files equal (the numerics and the observers may differ).
    pub fn may_branch(&self, saved: &Identity) -> Result<(), String> {
        let mut problems = Vec::new();
        if box_moved(&saved.state, &self.state) {
            problems.push(BOX_MOVED.into());
        } else if self.state != saved.state {
            let keys = differing_lines(&saved.state, &self.state);
            // per section first, as the version-1 check words it ("[grid] differs (points)"), then each key
            problems.push(format!("{}; the state differs ({keys})", by_section(&keys)));
        }
        problems.extend(changed_inputs(saved, self));
        if problems.is_empty() {
            Ok(())
        } else {
            Err(format!(
                "cannot branch from this checkpoint: {}. Only the numerics may differ ([evolution] dissipation, courant, t_end, device; [fluid] reconstruction within the same ghost cells, riemann, positivity, excision_lapse and [fluid.atmosphere]; the gauge's parameters; the observers)",
                problems.join("; ")
            ))
        }
    }

    /// The header tables: `[identity]` (version, state, numerics, observers) and `[inputs]` (one table per file:
    /// path, bytes, sha256 and, for LORENE values, gamma and k as text of the exact f64).
    pub fn to_header(&self) -> (toml::Table, toml::Table) {
        let mut id = toml::Table::new();
        id.insert("version".into(), toml::Value::Integer(VERSION));
        id.insert("state".into(), toml::Value::String(self.state.clone()));
        id.insert("numerics".into(), toml::Value::String(self.numerics.clone()));
        id.insert("observers".into(), toml::Value::Array(self.observers.iter().map(|o| toml::Value::String(o.clone())).collect()));
        let mut inp = toml::Table::new();
        let files = self
            .inputs
            .iter()
            .map(|i| {
                let mut t = toml::Table::new();
                t.insert("path".into(), toml::Value::String(i.path.clone()));
                t.insert("bytes".into(), toml::Value::Integer(i.bytes as i64));
                t.insert("sha256".into(), toml::Value::String(i.sha256.clone()));
                if let Some((g, k)) = i.lorene_gamma_k {
                    t.insert("lorene_gamma".into(), toml::Value::String(f(g)));
                    t.insert("lorene_k".into(), toml::Value::String(f(k)));
                }
                toml::Value::Table(t)
            })
            .collect();
        inp.insert("files".into(), toml::Value::Array(files));
        (id, inp)
    }

    /// Read the tables [`to_header`](Self::to_header) wrote.
    pub fn from_header(id: &toml::Table, inp: Option<&toml::Table>) -> Result<Self, String> {
        let bad = |m: &str| format!("checkpoint identity: {m}");
        match id.get("version").and_then(|v| v.as_integer()) {
            Some(VERSION) => {}
            Some(v) => return Err(bad(&format!("version {v}, this program reads version {VERSION} (and 1 through identity_v1)"))),
            None => return Err(bad("no version")),
        }
        let text = |k: &str| id.get(k).and_then(|v| v.as_str()).map(str::to_string).ok_or_else(|| bad(&format!("no {k}")));
        let observers = id.get("observers").and_then(|v| v.as_array()).ok_or_else(|| bad("no observers"))?.iter().map(|v| v.as_str().map(str::to_string).ok_or_else(|| bad("an observer is not text"))).collect::<Result<_, _>>()?;
        let mut inputs = Vec::new();
        if let Some(files) = inp.and_then(|t| t.get("files")).and_then(|v| v.as_array()) {
            for v in files {
                let t = v.as_table().ok_or_else(|| bad("an input is not a table"))?;
                let s = |k: &str| t.get(k).and_then(|v| v.as_str()).map(str::to_string).ok_or_else(|| bad(&format!("an input has no {k}")));
                let num = |k: &str| -> Result<Option<f64>, String> { t.get(k).map(|v| v.as_str().and_then(|x| x.parse::<f64>().ok()).ok_or_else(|| bad(&format!("input {k} is not a number")))).transpose() };
                let gk = match (num("lorene_gamma")?, num("lorene_k")?) {
                    (Some(g), Some(k)) => Some((g, k)),
                    (None, None) => None,
                    _ => return Err(bad("an input has only one of lorene_gamma and lorene_k")),
                };
                let bytes = t.get("bytes").and_then(|v| v.as_integer()).filter(|b| *b >= 0).ok_or_else(|| bad("an input has no bytes"))? as u64;
                inputs.push(Input { path: s("path")?, bytes, sha256: s("sha256")?, lorene_gamma_k: gk });
            }
        }
        Ok(Self { state: text("state")?, numerics: text("numerics")?, observers, inputs })
    }
}

/// The input files whose contents changed between `saved` and `now` (or that one of them lacks), each named.
fn changed_inputs(saved: &Identity, now: &Identity) -> Vec<String> {
    let mut out = Vec::new();
    for s in &saved.inputs {
        match now.inputs.iter().find(|n| n.path == s.path) {
            None => out.push(format!("input {} is not read by this run file", s.path)),
            Some(n) if n.sha256 != s.sha256 || n.bytes != s.bytes => out.push(format!("input {} changed since the checkpoint ({} bytes, SHA-256 {} then; {} bytes, {} now)", s.path, s.bytes, s.sha256, n.bytes, n.sha256)),
            Some(n) if n.lorene_gamma_k != s.lorene_gamma_k => out.push(format!("input {}: LORENE's Γ and K changed since the checkpoint", s.path)),
            _ => {}
        }
    }
    for n in &now.inputs {
        if !saved.inputs.iter().any(|s| s.path == n.path) {
            out.push(format!("input {} was not read by the checkpoint's run", n.path));
        }
    }
    out
}

/// `[section] key, [section] key2, [other] key3` as `[section] differs (key, key2); [other] differs (key3)`.
fn by_section(keys: &str) -> String {
    let mut groups: Vec<(String, Vec<String>)> = Vec::new();
    for k in keys.split(", ").filter(|k| !k.is_empty()) {
        let (sec, key) = match k.split_once("] ") {
            Some((s, key)) => (format!("{s}]"), key.to_string()),
            None => (k.to_string(), String::new()),
        };
        match groups.iter_mut().find(|(s, _)| *s == sec) {
            Some((_, v)) => v.push(key),
            None => groups.push((sec, vec![key])),
        }
    }
    groups.iter().map(|(s, v)| format!("{s} differs ({})", v.join(", "))).collect::<Vec<_>>().join("; ")
}

/// The `key` parts of the lines that only `a` or only `b` has, each with its section (for messages). A key that one of them does
/// not have at all names itself, not the lines after it.
fn differing_lines(a: &str, b: &str) -> String {
    let lines = |text: &str| -> Vec<(String, String)> {
        let mut section = "";
        let mut out = Vec::new();
        for l in text.lines() {
            if l.starts_with('[') {
                section = l;
            }
            out.push((section.to_string(), l.to_string()));
        }
        out
    };
    let (mut only_a, mut only_b) = (Vec::new(), lines(b));
    for l in lines(a) {
        match only_b.iter().position(|q| *q == l) {
            Some(i) => {
                only_b.remove(i);
            }
            None => only_a.push(l),
        }
    }
    let mut keys: Vec<String> = Vec::new();
    for (section, l) in only_a.into_iter().chain(only_b) {
        let k = format!("{section} {}", l.split(" = ").next().unwrap_or(&l));
        if !keys.contains(&k) {
            keys.push(k);
        }
    }
    keys.join(", ")
}

/// The input files of `rf` (LORENE's or FUKA's values, an EOS table), read: size, SHA-256 and, for LORENE, the data
/// set's Γ and K (FUKA's data state no polytrope: the evolution's EOS is the run file's, in the state).
pub fn inputs(rf: &RunFile) -> Result<Vec<Input>, String> {
    let mut out = Vec::new();
    if let Some(l) = rf.initial_data.imported() {
        let path = std::path::Path::new(&l.file);
        let (digest, bytes) = sha256_file(path).map_err(|e| format!("{}: {e}", l.file))?;
        let gamma_k = match l.fuka {
            None => {
                let data = crate::initial_data::lorene::LoreneData::read(path)?;
                Some((data.info.gamma, data.info.k))
            }
            Some(_) => None,
        };
        out.push(Input { path: l.file.clone(), bytes, sha256: hex(&digest), lorene_gamma_k: gamma_k });
    }
    if let Some(h) = crate::initial_data::fuka_hole::HoleSpec::of(rf) {
        let (digest, bytes) = sha256_file(std::path::Path::new(&h.file)).map_err(|e| format!("{}: {e}", h.file))?;
        out.push(Input { path: h.file, bytes, sha256: hex(&digest), lorene_gamma_k: None });
    }
    // a tabulated equation of state (0.10): its table
    let fuka_eos = rf.initial_data.imported().and_then(|l| l.fuka).and_then(|f| f.eos);
    let eos = match &rf.initial_data {
        InitialDataSpec::Tov { eos, .. } | InitialDataSpec::Stars { eos, .. } => eos.as_ref(),
        _ => fuka_eos.as_ref(),
    };
    if let Some(EosSpec { table: Some(tb), .. }) = eos {
        let (digest, bytes) = sha256_file(std::path::Path::new(&tb.path)).map_err(|e| format!("{}: {e}", tb.path))?;
        out.push(Input { path: tb.path.clone(), bytes, sha256: hex(&digest), lorene_gamma_k: None });
    }
    Ok(out)
}

// ------------------------------------------------------------------------------------------------------------
// the canonical text

fn f(x: f64) -> String {
    format!("{x:?}")
}
fn f64_text(x: f64) -> String {
    f(x)
}
fn v3(a: &[f64; 3]) -> String {
    format!("[{}, {}, {}]", f(a[0]), f(a[1]), f(a[2]))
}
fn list(v: &[f64]) -> String {
    format!("[{}]", v.iter().map(|x| f(*x)).collect::<Vec<_>>().join(", "))
}
fn q(s: &str) -> String {
    format!("{s:?}")
}

/// Text built line by line.
struct Text(String);

impl Text {
    fn section(&mut self, name: &str) {
        let _ = writeln!(self.0, "[{name}]");
    }
    fn kv(&mut self, k: &str, v: impl std::fmt::Display) {
        let _ = writeln!(self.0, "{k} = {v}");
    }
}

/// The value of `periodic` for a periodic box without cosmology.
const ABOUT_CENTRE: &str = "about centre";

/// Why a checkpoint of a periodic box from before 0.15 does not go on.
pub(crate) const BOX_MOVED: &str = "a periodic box now lies about [grid] centre, and the checkpoint's went from it on";

/// Whether `saved` and `now` differ in the place of a periodic box.
fn box_moved(saved: &str, now: &str) -> bool {
    saved.contains("\nperiodic = true\n") && now.contains(&format!("\nperiodic = {}\n", q(ABOUT_CENTRE)))
}

/// The state part (see the module's description).
pub fn state(rf: &RunFile) -> String {
    let mut t = Text(String::new());
    let g = &rf.grid;
    t.section("grid");
    t.kv("spacing", f(g.spacing));
    t.kv("points", g.points);
    t.kv("levels", g.levels);
    t.kv("centre", v3(&g.centre));
    // (a periodic box without cosmology lies about `centre`; it went from `centre` on until 0.14, and a checkpoint of
    // then, with `periodic = true`, has its data in another place)
    match g.periodic && !crate::spacetime::cosmology::run::is_cosmological(rf) {
        true => t.kv("periodic", q(ABOUT_CENTRE)),
        false => t.kv("periodic", g.periodic),
    }
    t.kv(
        "follow",
        match g.follow {
            None => q("none"),
            Some(crate::run::runfile::Follow::Puncture(k)) => format!("{{ puncture = {k} }}"),
            Some(crate::run::runfile::Follow::Mean) => q("mean"),
        },
    );
    t.kv("follow_from", g.follow_from);
    t.kv("chains_from", g.chains_from.map_or(q("none"), |c| c.to_string()));
    t.kv("chain_points", g.chain_points);
    t.kv("common_points", g.common_points);
    match &g.adaptive {
        None => t.kv("adaptive", false),
        Some(a) => {
            t.kv("adaptive", true);
            t.kv("regrid_every", a.regrid_every);
            let s = &a.settings;
            t.kv("regrid_from", s.from);
            t.kv("criterion", q(criterion(s.criterion)));
            t.kv("threshold", f(s.threshold));
            t.kv("buffer", s.buffer);
            t.kv("min_box", s.min_box);
            t.kv("max_box", s.max_box);
            t.kv("max_boxes", s.max_boxes);
            t.kv("efficiency", f(s.efficiency));
            t.kv("puncture_points", a.puncture_points);
        }
    }
    initial_data(&mut t, &rf.initial_data);
    t.section("formulation");
    t.kv("scheme", q(scheme(rf.gauge.params.formulation)));
    t.kv("initial_lapse", q(if rf.gauge.pre_collapsed_lapse { "pre-collapsed" } else { "one" }));
    t.kv("cowling", rf.evolution.cowling);
    t.section("physics");
    let star = rf.initial_data.is_star();
    t.kv("fluid", star);
    if star {
        t.kv("fluid_ghost_cells", rf.evolution.fluid_scheme.ghost());
    }
    // the magnetic field's initial data (0.10; only when on, so that other identities are unchanged)
    if let Some(m) = &rf.evolution.mhd {
        let f = &m.field;
        let opt = |x: Option<f64>| x.map_or(q("none"), f64_text);
        t.section("physics.mhd");
        t.kv("a_b", opt(f.a_b));
        t.kv("b_max", opt(f.b_max));
        t.kv("e_mag", opt(f.e_mag));
        t.kv("p_cut", f64_text(f.p_cut));
        t.kv("n_s", f64_text(f.n_s));
    }
    // the extensions' tables, whole (only when there are any, so that other identities are unchanged)
    for (name, table) in &rf.sections {
        t.section(&format!("extension.{name}"));
        for (k, v) in table {
            t.kv(&q(k), value(v));
        }
    }
    t.0
}

fn criterion(c: crate::mesh::refinement_tree::RefineCriterion) -> &'static str {
    use crate::mesh::refinement_tree::RefineCriterion::*;
    match c {
        None => "none",
        ChiGradient => "chi_gradient",
        LapseGradient => "lapse_gradient",
        ChiSecond => "chi_second",
        LapseSecond => "lapse_second",
    }
}

fn scheme(s: crate::spacetime::z4c::Formulation) -> &'static str {
    s.name()
}

fn punctures(t: &mut Text, name: &str, ps: &[PunctureSpec]) {
    for (i, p) in ps.iter().enumerate() {
        t.section(&format!("initial_data.{name}.{}", i + 1));
        t.kv("mass", f(p.mass));
        t.kv("position", v3(&p.position));
        t.kv("momentum", v3(&p.momentum));
        t.kv("spin", v3(&p.spin));
    }
}

fn eos(t: &mut Text, sec: &str, e: &Option<EosSpec>) {
    t.section(sec);
    match e {
        None => t.kv("kind", q("polytrope")),
        Some(EosSpec { table: Some(tb), .. }) => {
            // a tabulated EOS (0.10): the file's contents are in [inputs] (size and SHA-256)
            t.kv("kind", q("tabulated"));
            t.kv("table", q(&tb.path));
            t.kv("cold_temperature", f(tb.cold_temperature));
            t.kv("atm_temperature", f(tb.atm_temperature));
            t.kv("atm_ye", tb.atm_ye.map_or(q("beta-equilibrium"), f));
        }
        Some(e) if !e.name.is_empty() => {
            t.kv("kind", q("builtin"));
            t.kv("name", q(&e.name));
            t.kv("gamma_th", f(e.gamma_th));
        }
        Some(e) => {
            t.kv("kind", q("piecewise"));
            t.kv("k0", f(e.k0));
            t.kv("gammas", list(&e.gammas));
            t.kv("densities", list(&e.densities));
            t.kv("gamma_th", f(e.gamma_th));
        }
    }
}

fn initial_data(t: &mut Text, d: &InitialDataSpec) {
    t.section("initial_data");
    match d {
        InitialDataSpec::Flat => t.kv("kind", q("flat")),
        InitialDataSpec::Punctures(ps, solver) => {
            t.kv("kind", q("punctures"));
            match solver {
                PunctureSolver::FiniteDifference => t.kv("solver", q("finite_difference")),
                PunctureSolver::Spectral(r) => {
                    t.kv("solver", q("spectral"));
                    t.kv("n_a", r.n_a);
                    t.kv("n_b", r.n_b);
                    t.kv("n_phi", r.n_phi);
                }
            }
            punctures(t, "puncture", ps);
        }
        InitialDataSpec::Tov { k, gamma, rho_c, rho_atm, pressure_factor, velocity, eos: e } => {
            t.kv("kind", q("tov"));
            t.kv("k", f(*k));
            t.kv("gamma", f(*gamma));
            t.kv("rho_c", f(*rho_c));
            t.kv("rho_atm", f(*rho_atm));
            t.kv("pressure_factor", f(*pressure_factor));
            t.kv("velocity", f(*velocity));
            eos(t, "initial_data.eos", e);
        }
        InitialDataSpec::Xcts(x) => {
            t.kv("kind", q("xcts"));
            t.kv("omega", v3(&x.omega));
            t.kv("lapse_at_puncture", f(x.lapse_at_puncture));
            t.kv("tolerance", f(x.tolerance));
            t.kv("solved_gauge", x.solved_gauge);
            punctures(t, "black_hole", &x.black_holes);
            if let Some(s) = &x.star {
                t.section("initial_data.star");
                t.kv("k", f(s.k));
                t.kv("gamma", f(s.gamma));
                t.kv("rho_c", f(s.rho_c));
                t.kv("rho_atm", f(s.rho_atm));
                eos(t, "initial_data.star.eos", &s.eos);
            }
        }
        InitialDataSpec::Stars { gamma, rho_atm, stars, eos: e } => {
            t.kv("kind", q("stars"));
            t.kv("gamma", f(*gamma));
            t.kv("rho_atm", f(*rho_atm));
            for (i, s) in stars.iter().enumerate() {
                t.section(&format!("initial_data.star.{}", i + 1));
                t.kv("k", f(s.k));
                t.kv("rho_c", f(s.rho_c));
                t.kv("position", v3(&s.position));
                t.kv("velocity", v3(&s.velocity));
            }
            eos(t, "initial_data.eos", e);
        }
        InitialDataSpec::Lorene(l) => {
            t.kv("kind", q("lorene"));
            t.kv("file", q(&l.file));
            t.kv("rho_atm", f(l.rho_atm));
            t.kv("gauge_from_data", l.gauge_from_data);
            for (i, c) in l.star_centres.iter().enumerate() {
                t.kv(&format!("star_centre.{}", i + 1), v3(c));
            }
        }
        InitialDataSpec::Other { kind, table } => {
            t.kv("kind", q(kind));
            for (k, v) in table {
                t.kv(&q(k), value(v));
            }
        }
    }
}

/// A TOML value as canonical text: numbers exact (`{:?}`), strings quoted, lists and tables in order (tables sorted
/// by key, as `toml::Table` keeps them).
fn value(v: &toml::Value) -> String {
    match v {
        toml::Value::String(s) => q(s),
        toml::Value::Integer(i) => format!("{i}"),
        toml::Value::Float(x) => f(*x),
        toml::Value::Boolean(b) => format!("{b}"),
        toml::Value::Datetime(d) => format!("{d}"),
        toml::Value::Array(a) => format!("[{}]", a.iter().map(value).collect::<Vec<_>>().join(", ")),
        toml::Value::Table(t) => format!("{{ {} }}", t.iter().map(|(k, v)| format!("{} = {}", q(k), value(v))).collect::<Vec<_>>().join(", ")),
    }
}

/// The numerics part (see the module's description).
pub fn numerics(rf: &RunFile) -> String {
    let mut t = Text(String::new());
    let e = &rf.evolution;
    t.section("evolution");
    t.kv("t_end", f(e.t_end));
    t.kv("courant", f(e.courant));
    t.kv("dissipation", f(e.dissipation));
    // only when given, so that identities of runs without it are unchanged
    if rf.gauge.params.ko_shift_weight != 0.0 {
        t.kv("dissipation_shift_weight", f(rf.gauge.params.ko_shift_weight));
    }
    if rf.gauge.params.impose_algebraic_constraints {
        t.kv("impose_algebraic_constraints", true);
    }
    if rf.gauge.params.ricci_gamma != crate::spacetime::z4c::RicciGamma::Evolved {
        t.kv("ricci_gamma", format!("{:?}", rf.gauge.params.ricci_gamma.name()));
    }
    if rf.gauge.params.dissipation_weight != Default::default() {
        t.kv("dissipation_weight", q(rf.gauge.params.dissipation_weight.name()));
    }
    if e.outer_edge != Default::default() {
        t.kv("outer_edge", q(e.outer_edge.name()));
    }
    if e.join_order != Default::default() {
        t.kv("join_order", e.join_order.points());
    }
    t.section("gauge");
    // the gauge as the booleans of 0.9 (cleanup B6 changed the types, not the identity)
    let p = &rf.gauge.params;
    let [evolve_lapse, harmonic, evolve_shift, harmonic_shift, driver_unit] = crate::run::checkpoint::identity_v1::gauge_flags(&p.gauge);
    t.kv("kappa1", f(p.damping.kappa1));
    t.kv("kappa2", f(p.damping.kappa2));
    // only when on, so that identities of runs without it are unchanged
    if p.damping.divide_by_lapse {
        t.kv("divide_by_lapse", true);
    }
    t.kv("eta", f(rf.gauge.identity_eta()));
    t.kv("evolve_lapse", evolve_lapse);
    t.kv("harmonic", harmonic);
    t.kv("evolve_shift", evolve_shift);
    t.kv("harmonic_shift", harmonic_shift);
    t.kv("driver_unit", driver_unit);
    if rf.initial_data.is_star() {
        t.section("fluid");
        let s = &e.fluid_scheme;
        t.kv("reconstruction", q(s.reconstruction.name()));
        t.kv("riemann", q(s.riemann.name()));
        t.kv("positivity", s.positivity);
        // (only when it is not the default, as those below)
        if s.face_metric != crate::hydro::fluid_scheme::FaceMetric::Mean {
            t.kv("face_metric", q(s.face_metric.name()));
        }
        t.kv("excision_lapse", e.fluid_excision_lapse.map_or(q("default"), f));
        // (0.10: the refined fluid's prolongation, only when it is MC, so that the identities of the runs before,
        // all minmod, are unchanged; a fluid on one level has no prolongation)
        if e.prolongation == crate::hydro::fluid_cells::Prolongation::Mc && crate::run::runner::refined_fluid_run(rf) {
            t.kv("prolongation", q(e.prolongation.name()));
        }
        t.section("fluid.atmosphere");
        let a = &e.atmosphere;
        let opt = |x: Option<f64>| x.map_or(q("default"), f);
        t.kv("threshold", f(a.threshold));
        t.kv("reset_below", opt(a.reset_below));
        t.kv("cold_below", opt(a.cold_below));
        t.kv("profile", a.profile.map_or(q("none"), |(r0, n)| format!("[{}, {}]", f(r0), f(n))));
        t.kv("pressure_floor", opt(a.pressure_floor));
        t.kv("failed_recovery", q(a.failed_recovery.name()));
        // (0.10's bounds of the profile: only when given, so that the identities of files without them are unchanged)
        if let Some(r) = a.rho_floor {
            t.kv("rho_floor", f(r));
        }
        if let Some(n) = a.temperature_power {
            t.kv("temperature_power", f(n));
        }
        // the magnetic field's numerics (0.10; only when on)
        if let Some(m) = &e.mhd {
            t.section("fluid.mhd");
            t.kv("xi", m.xi.map_or(q("default"), f));
            t.kv("w_max", f(m.w_max));
            t.kv("p_limits", m.p_limits);
            t.kv("a_outer", q(m.outer.name()));
        }
    }
    t.0
}

/// One observer's line: `kind = "…", every = …, <key> = <value>, …` (keys sorted).
pub fn observer(o: &ObserveSpec) -> String {
    let mut s = format!("kind = {}, every = {}", q(&o.kind), f(o.every));
    for (k, v) in &o.keys {
        let _ = write!(s, ", {} = {}", q(k), value(v));
    }
    s
}

#[cfg(test)]
mod tests;
