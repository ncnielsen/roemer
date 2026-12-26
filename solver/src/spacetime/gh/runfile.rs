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

pub(crate) type Table = toml::Table;

pub(crate) fn table<'a>(root: &'a Table, name: &str) -> Result<Option<&'a Table>, String> {
    match root.get(name) {
        None => Ok(None),
        Some(toml::Value::Table(t)) => Ok(Some(t)),
        Some(_) => Err(format!("[{name}] must be a table")),
    }
}

pub(crate) fn check_keys(t: &Table, name: &str, allowed: &[&str]) -> Result<(), String> {
    for k in t.keys() {
        if !allowed.contains(&k.as_str()) {
            return Err(format!("[{name}] {k}: unknown key (known: {})", allowed.join(", ")));
        }
    }
    Ok(())
}

/// A finite number.
pub(crate) fn num(t: &Table, name: &str, k: &str, default: Option<f64>) -> Result<f64, String> {
    match t.get(k) {
        Some(toml::Value::Float(v)) if !v.is_finite() => Err(format!("[{name}] {k} = {v}: use a finite number")),
        Some(toml::Value::Float(v)) => Ok(*v),
        Some(toml::Value::Integer(v)) => Ok(*v as f64),
        Some(_) => Err(format!("[{name}] {k} must be a number")),
        None => default.ok_or(format!("[{name}] {k} is missing")),
    }
}

pub(crate) fn vec3(t: &Table, name: &str, k: &str) -> Result<[f64; 3], String> {
    match t.get(k) {
        None => Ok([0.0; 3]),
        Some(toml::Value::Array(a)) if a.len() == 3 => {
            let mut v = [0.0; 3];
            for (i, x) in a.iter().enumerate() {
                v[i] = x.as_float().or(x.as_integer().map(|i| i as f64)).ok_or(format!("[{name}] {k} must hold three numbers"))?;
            }
            if v.iter().any(|x| !x.is_finite()) {
                return Err(format!("[{name}] {k} = {v:?}: use three finite numbers"));
            }
            Ok(v)
        }
        Some(_) => Err(format!("[{name}] {k} must hold three numbers")),
    }
}

pub(crate) fn text<'a>(t: &'a Table, name: &str, k: &str, default: &'a str) -> Result<&'a str, String> {
    match t.get(k) {
        None => Ok(default),
        Some(toml::Value::String(s)) => Ok(s),
        Some(_) => Err(format!("[{name}] {k} must be text")),
    }
}

pub(crate) fn boolean(t: &Table, name: &str, k: &str, default: bool) -> Result<bool, String> {
    match t.get(k) {
        None => Ok(default),
        Some(toml::Value::Boolean(b)) => Ok(*b),
        Some(_) => Err(format!("[{name}] {k} must be true or false")),
    }
}

/// The largest `points` and `levels` read (more fit no computer, and spacings below 2⁻⁵⁹ no `f64` coordinate).
pub(crate) const POINTS_MAX: usize = 100_000;
pub(crate) const LEVELS_MAX: usize = 60;

/// `[grid] spacing`: positive.
pub(crate) fn spacing(grid: &Table) -> Result<f64, String> {
    let h = num(grid, "grid", "spacing", None)?;
    if h > 0.0 { Ok(h) } else { Err(format!("[grid] spacing = {h}: use a positive spacing")) }
}

/// `t_end`, `courant` (default 0.25) and `dissipation` of the table `[evolution]`, checked.
pub(crate) fn evolution_numbers(ev: &Table, default_dissipation: f64) -> Result<(f64, f64, f64), String> {
    let t_end = checks::t_end(num(ev, "evolution", "t_end", None)?)?;
    let courant = checks::courant(num(ev, "evolution", "courant", Some(0.25))?, checks::COURANT_MAX_GH)?;
    let dissipation = checks::dissipation_gh(num(ev, "evolution", "dissipation", Some(default_dissipation))?, courant)?;
    Ok((t_end, courant, dissipation))
}

/// Read a GH run file.
pub fn parse(text_in: &str) -> Result<GhRunFile, String> {
    let root: Table = text_in.parse().map_err(|e| format!("not TOML: {e}"))?;
    check_keys(&root, "run file", &["format", "grid", "initial_data", "evolution", "excision", "device", "observe"])?;
    match root.get("format").and_then(|v| v.as_integer()) {
        Some(3) => {}
        _ => return Err("a GH run file needs format = 3".into()),
    }
    let grid = table(&root, "grid")?.ok_or("[grid] is missing")?;
    check_keys(grid, "grid", &["spacing", "points", "levels", "centre", "boundary", "follow"])?;
    let spacing = spacing(grid)?;
    let points = checks::whole(num(grid, "grid", "points", None)?, "grid", "points", 2 * super::grid::BAND + 5, POINTS_MAX)?;
    let levels = checks::whole(num(grid, "grid", "levels", Some(1.0))?, "grid", "levels", 1, LEVELS_MAX)?;
    let id = table(&root, "initial_data")?.ok_or("[initial_data] is missing")?;
    let kind = text(id, "initial_data", "kind", "")?;
    let data = match kind {
        "flat" => {
            check_keys(id, "initial_data", &["kind"])?;
            GhData::Flat
        }
        "kerr_schild" => {
            check_keys(id, "initial_data", &["kind", "mass", "spin", "position", "velocity"])?;
            let ks = KerrSchild { mass: num(id, "initial_data", "mass", None)?, spin: num(id, "initial_data", "spin", Some(0.0))?, position: vec3(id, "initial_data", "position")?, velocity: vec3(id, "initial_data", "velocity")? };
            if ks.velocity.iter().map(|v| v * v).sum::<f64>() >= 1.0 || ks.spin.abs() >= ks.mass || ks.mass <= 0.0 {
                return Err(format!("[initial_data] mass = {}, spin = {}, velocity = {:?}: kerr_schild needs mass > 0, |spin| < mass and |velocity| < 1", ks.mass, ks.spin, ks.velocity));
            }
            GhData::KerrSchild(ks)
        }
        "gauge_wave" | "linear_wave" => {
            check_keys(id, "initial_data", &["kind", "amplitude"])?;
            let amplitude = num(id, "initial_data", "amplitude", None)?;
            if amplitude.abs() >= 1.0 {
                return Err(format!("[initial_data] amplitude = {amplitude}: use |amplitude| < 1 (from 1 on the wave's metric is singular)"));
            }
            if kind == "gauge_wave" { GhData::GaugeWave { amplitude } } else { GhData::LinearWave { amplitude } }
        }
        k => return Err(format!("[initial_data] kind: '{k}' (flat, kerr_schild, gauge_wave, linear_wave for formulation = \"gh\")")),
    };
    // a black hole at rest is stationary: its values at the edge are exact. The outgoing-wave rule moves the stored gauge source, which falls
    // like 1/r², and with spin the metric too, and spoils the hole within some tens of M
    let default = match data.black_hole() {
        Some(k) if k.velocity == [0.0; 3] => "fixed",
        _ => "radiative",
    };
    let boundary = match text(grid, "grid", "boundary", default)? {
        "radiative" => GhBoundary::Radiative,
        "fixed" => GhBoundary::Fixed,
        b => return Err(format!("[grid] boundary: '{b}' (radiative, fixed)")),
    };
    let ev = table(&root, "evolution")?.ok_or("[evolution] is missing")?;
    check_keys(ev, "evolution", &["formulation", "t_end", "courant", "dissipation", "gh"])?;
    let mut params = GhParams::default();
    let mut gauge_source = "initial".to_string();
    let mut shift_term: Option<bool> = None;
    if let Some(g) = table(ev, "gh")? {
        check_keys(g, "evolution.gh", &["gamma0", "gauge_source", "mu_l", "mu_s", "exponent", "shift_term"])?;
        if g.contains_key("shift_term") {
            shift_term = Some(boolean(g, "evolution.gh", "shift_term", false)?);
        }
        params.gamma0 = num(g, "evolution.gh", "gamma0", Some(0.0))?;
        params.mu_l = num(g, "evolution.gh", "mu_l", Some(0.0))?;
        params.mu_s = num(g, "evolution.gh", "mu_s", Some(0.0))?;
        params.exponent = num(g, "evolution.gh", "exponent", Some(0.5))?;
        gauge_source = text(g, "evolution.gh", "gauge_source", "initial")?.to_string();
        if !["initial", "harmonic"].contains(&gauge_source.as_str()) {
            return Err(format!("[evolution.gh] gauge_source: '{gauge_source}' (initial, harmonic)"));
        }
        if params.gamma0 < 0.0 {
            return Err(format!("[evolution.gh] gamma0 = {}: use gamma0 ≥ 0 (it damps the constraints)", params.gamma0));
        }
    }
    if gauge_source == "initial" {
        if let GhData::KerrSchild(k) = &data {
            params.velocity = k.velocity;
        }
    }
    let excision = match table(&root, "excision")? {
        None => None,
        Some(e) => {
            check_keys(e, "excision", &["radius", "from_horizon", "buffer", "scheme"])?;
            let copy = match text(e, "excision", "scheme", "copy")? {
                "copy" => true,
                "one_sided" => false,
                s => return Err(format!("[excision] scheme: '{s}' (copy, one_sided)")),
            };
            let spec = ExcisionSpec { radius: num(e, "excision", "radius", None)?, copy, from_horizon: boolean(e, "excision", "from_horizon", false)?, buffer: num(e, "excision", "buffer", Some(0.75))? };
            if shift_term == Some(true) && !copy {
                return Err("[evolution.gh] shift_term needs [excision] scheme = \"copy\": the two have not been tested together, and one-sided differences grow on Kerr–Schild slices without it".into());
            }
            if data.black_hole().is_none() {
                return Err("[excision] needs a black hole (initial_data kind = \"kerr_schild\")".into());
            }
            if !(0.0 < spec.buffer && spec.buffer < 1.0) || spec.radius <= 0.0 {
                return Err(format!("[excision] radius = {}, buffer = {}: use radius > 0 and 0 < buffer < 1", spec.radius, spec.buffer));
            }
            Some(spec)
        }
    };
    if data.black_hole().is_some() && excision.is_none() {
        return Err("a Kerr–Schild black hole needs an [excision] table (the singularity is on the grid)".into());
    }
    let shift_term = shift_term.unwrap_or(excision.as_ref().is_some_and(|e| e.copy));
    let device = match table(&root, "device")? {
        None => "cpu".to_string(),
        Some(d) => {
            check_keys(d, "device", &["kind", "gpus", "block_points", "computers", "machine"])?;
            let k = text(d, "device", "kind", "cpu")?;
            if k != "cpu" && k != "gpu" {
                return Err(format!("[device] kind: '{k}' (cpu, gpu)"));
            }
            if let Some(e) = crate::run::cards::Cards::parse(Some(d), k)?.refused_for("generalized harmonic runs") {
                return Err(e);
            }
            k.to_string()
        }
    };
    let mut observe = Vec::new();
    if let Some(v) = root.get("observe") {
        let arr = v.as_array().ok_or("[[observe]] must be an array of tables")?;
        for o in arr {
            let o = o.as_table().ok_or("[[observe]] must be an array of tables")?;
            check_keys(o, "observe", &["kind", "every"])?;
            let kind = text(o, "observe", "kind", "")?.to_string();
            if !["constraints", "horizon"].contains(&kind.as_str()) {
                return Err(format!("[[observe]] kind: '{kind}' (constraints, horizon for formulation = \"gh\")"));
            }
            let every = checks::every(num(o, "observe", "every", None)?, &format!("[[observe]] {kind}"))?;
            observe.push(GhObserve { kind, every });
        }
    }
    // keys that would change nothing in the run
    let follow = boolean(grid, "grid", "follow", false)?;
    let given = |t: Option<&Table>, k: &str| t.is_some_and(|t| t.contains_key(k));
    if follow && (levels < 2 || data.black_hole().is_none()) {
        return Err("[grid] follow has no effect here: the boxes of levels ≥ 2 follow a black hole (levels ≥ 2 and kind = \"kerr_schild\")".into());
    }
    if given(table(ev, "gh")?, "exponent") && params.mu_l == 0.0 {
        return Err("[evolution.gh] exponent has no effect without mu_l (it is the power of det γ in μ_L's term): give mu_l, or leave it out".into());
    }
    if let Some(e) = &excision {
        if given(table(&root, "excision")?, "buffer") && !e.from_horizon {
            return Err("[excision] buffer has no effect without from_horizon = true: give it, or leave buffer out".into());
        }
        if e.from_horizon && !observe.iter().any(|o| o.kind == "horizon") {
            return Err("[excision] from_horizon has no effect without an [[observe]] of kind = \"horizon\" (the radius is set from the horizons it finds)".into());
        }
    }
    let (t_end, courant, dissipation) = evolution_numbers(ev, 0.1)?;
    Ok(GhRunFile {
        spacing,
        points,
        levels,
        centre: vec3(grid, "grid", "centre")?,
        boundary,
        follow,
        data,
        t_end,
        courant,
        dissipation,
        params,
        gauge_source,
        shift_term,
        excision,
        device,
        observe,
    })
}
