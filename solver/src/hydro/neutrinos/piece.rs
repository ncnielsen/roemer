//! `[neutrinos]` on the extension registry: the table is a built-in [`SectionEntry`] with a build function, the `neutrinos` observer a
//! built-in [`ObserverEntry`] with one. The run loop, the runner and the run-file reader have no neutrino lines: the
//! table is read here ([`parse`]), checked against the rest of the file ([`Physics::check`]: a tabulated equation of
//! state), switched on in the fluid tree after the initial data ([`Physics::setup_fluid`]: the leakage's initial
//! sweeps, their note in the output's attribute `neutrinos`), and its state goes into checkpoints as named sections
//! ([`Physics::save_fluid`], [`Physics::restore_fluid`]): `leakage.tau` (the optical depths of every cell, box by
//! box); with M1 `m1.rad` (N, E, F_i of the three species in every cell), `m1.chi` (the closure's Eddington factors),
//! `m1.boundary` (the radiation that left through level 0's outer boundary) and `m1.counters` (the implicit solves
//! that fell back and failed, also written to the output's attributes `m1_fallbacks` and `m1_failures`).
//!
//! The physics itself stays where it was ([`crate::hydro::neutrinos`], [`crate::hydro::fluid_tree`] and the GPU crate's
//! `leakage.cu`): the operator-split sources act inside [`crate::hydro::fluid_tree::FluidTree::step`] and the GPU's
//! fluid-tree stepper, which is why the entries are built in (the GPU crate knows these device functions) rather
//! than an extension. A source plug-in with processor and GPU halves is a 1.0 item (design section 4).

use super::{Leakage, MEV_ERG, NTAU};
use crate::run::checkpoint::{Checkpoint, Section};
use crate::hydro::fluid_tree::FluidTree;
use crate::run::registry::{BuiltObserver, KeySpec, KeyType, ObserverArgs, ObserverEntry, Physics, Registry, SectionEntry, SystemKind};
use crate::run::{ObserveCx, Observer, SystemView};
use crate::run::runfile::{InitialDataSpec, RunFile};

const fn k(name: &'static str, ty: KeyType, doc: &'static str) -> KeySpec {
    KeySpec { name, ty, doc }
}

/// The keys of `[neutrinos]` (each scheme takes its own, checked by [`parse`]).
pub const KEYS: &[KeySpec] = &[
    k("scheme", KeyType::Text, "\"leakage\", \"m1\" or \"none\""),
    k("processes", KeyType::Texts, "of \"beta\", \"pair\", \"plasmon\", \"bremsstrahlung\" (all by default)"),
    k("sweeps", KeyType::Any, "leakage: optical-depth sweeps per box step (1)"),
    k("initial_sweeps", KeyType::Any, "leakage: at most this many sweeps at the start (2048)"),
    k("initial_tolerance", KeyType::Any, "leakage: the start's sweeps until the relative change is below this (1e-8)"),
    k("diffusion_factor", KeyType::Any, "leakage: D in t_diff = D tau^2/(c kappa) (6)"),
    k("closure", KeyType::Any, "m1: \"minerbo\" (default) or \"eddington\""),
    k("opacity_correction", KeyType::Any, "m1: R22's opacity correction (true)"),
    k("correction_max", KeyType::Any, "m1: its cap (100)"),
    k("tolerance", KeyType::Any, "m1: the implicit sources' Newton tolerance (1e-10)"),
    k("iterations", KeyType::Any, "m1: its iterations (30)"),
    k("initial", KeyType::Any, "m1: the radiation at the start, \"zero\" (default) or \"equilibrium\""),
    k("weak_equilibrium", KeyType::Any, "m1: R22's second blackbody (true)"),
];

/// The neutrino scheme of a run.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum NeutrinoSpec {
    /// Leakage ([`crate::hydro::neutrinos`]).
    Leakage(Leakage),
    /// Two-moment transport ([`crate::hydro::m1`]).
    M1(crate::hydro::m1::M1),
}

impl NeutrinoSpec {
    /// The rates' processes.
    pub fn rates(&self) -> &Leakage {
        match self {
            Self::Leakage(l) => l,
            Self::M1(m) => &m.rates,
        }
    }
}

fn int(t: &toml::Table, key: &str, default: usize) -> Result<usize, String> {
    match t.get(key) {
        None => Ok(default),
        Some(v) => v.as_integer().filter(|i| *i >= 0).map(|i| i as usize).ok_or(format!("[neutrinos] {key} must be a whole number ≥ 0")),
    }
}

fn num(t: &toml::Table, key: &str, default: f64) -> Result<f64, String> {
    match t.get(key) {
        None => Ok(default),
        Some(v) => v.as_float().or(v.as_integer().map(|i| i as f64)).ok_or(format!("[neutrinos] {key} must be a number")),
    }
}

/// Check the keys of `n` against `allowed` (an unknown key named, as the run-file reader does).
fn keys(n: &toml::Table, allowed: &[&str]) -> Result<(), String> {
    for key in n.keys() {
        if !allowed.contains(&key.as_str()) {
            return Err(format!("[neutrinos] unknown key '{key}'{} (allowed: {})", crate::run::registry::suggestion(key, allowed.iter().copied()), allowed.join(", ")));
        }
    }
    Ok(())
}

/// The `[neutrinos]` table: `scheme = "leakage"`, `"m1"` (or `"none"`: no neutrinos), and optionally `processes` (a
/// list of "beta", "pair", "plasmon", "bremsstrahlung"; all by default); for leakage `sweeps` (optical-depth sweeps
/// per box step, 1), `initial_sweeps` (2048) and `initial_tolerance` (10⁻⁸) for the depths at the start,
/// `diffusion_factor` (6); for M1 `closure` ("minerbo" or "eddington"), `opacity_correction` (true),
/// `correction_max` (100), `tolerance` (10⁻¹⁰) and `iterations` (30) of the implicit sources' Newton solve, `initial`
/// ("zero" or "equilibrium"), `weak_equilibrium` (true: R22's second blackbody).
pub fn parse(n: &toml::Table) -> Result<Option<NeutrinoSpec>, String> {
    let scheme = match n.get("scheme").map(|v| v.as_str()) {
        Some(Some("none")) => {
            if n.len() > 1 {
                return Err("[neutrinos] scheme = \"none\" takes no other keys".into());
            }
            return Ok(None);
        }
        None | Some(Some("")) => return Err("[neutrinos] scheme is required (\"leakage\", \"m1\" or \"none\")".into()),
        Some(Some(k @ ("leakage" | "m1"))) => k,
        Some(Some(k)) => return Err(format!("[neutrinos] scheme = \"{k}\": \"leakage\", \"m1\" or \"none\"")),
        Some(None) => return Err("[neutrinos] scheme must be a string".into()),
    };
    if scheme == "leakage" {
        keys(n, &["scheme", "sweeps", "initial_sweeps", "initial_tolerance", "diffusion_factor", "processes"])?;
    } else {
        keys(n, &["scheme", "processes", "closure", "opacity_correction", "correction_max", "tolerance", "iterations", "initial", "weak_equilibrium"])?;
    }
    let d = Leakage::default();
    let mut lk = if scheme == "leakage" {
        Leakage {
            sweeps: int(n, "sweeps", d.sweeps)?,
            initial_sweeps: int(n, "initial_sweeps", d.initial_sweeps)?,
            initial_tolerance: num(n, "initial_tolerance", d.initial_tolerance)?,
            diffusion: num(n, "diffusion_factor", d.diffusion)?,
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
    processes(n, &mut lk)?;
    if scheme == "leakage" {
        return Ok(Some(NeutrinoSpec::Leakage(lk)));
    }
    let dm = crate::hydro::m1::M1::default();
    let text = |key: &str, default: &'static str| -> Result<String, String> {
        match n.get(key) {
            None => Ok(default.to_string()),
            Some(v) => v.as_str().map(str::to_string).ok_or(format!("[neutrinos] {key} must be a string")),
        }
    };
    let closure = match text("closure", "minerbo")?.as_str() {
        "minerbo" => crate::hydro::m1::ClosureKind::Minerbo,
        "eddington" => crate::hydro::m1::ClosureKind::Eddington,
        k => return Err(format!("[neutrinos] closure = \"{k}\": \"minerbo\" or \"eddington\"")),
    };
    let initial = match text("initial", "zero")?.as_str() {
        "zero" => crate::hydro::m1::Initial::Zero,
        "equilibrium" => crate::hydro::m1::Initial::Equilibrium,
        k => return Err(format!("[neutrinos] initial = \"{k}\": \"zero\" or \"equilibrium\"")),
    };
    let flag = |key: &str, default: bool| -> Result<bool, String> {
        match n.get(key) {
            None => Ok(default),
            Some(toml::Value::Boolean(b)) => Ok(*b),
            Some(_) => Err(format!("[neutrinos] {key} must be true or false")),
        }
    };
    let m = crate::hydro::m1::M1 {
        rates: lk,
        closure,
        opacity_correction: flag("opacity_correction", dm.opacity_correction)?,
        correction_max: num(n, "correction_max", dm.correction_max)?,
        tolerance: num(n, "tolerance", dm.tolerance)?,
        iterations: int(n, "iterations", dm.iterations)?,
        initial,
        weak_equilibrium: flag("weak_equilibrium", dm.weak_equilibrium)?,
    };
    if !m.opacity_correction && n.contains_key("correction_max") {
        return Err("[neutrinos] correction_max has no effect with opacity_correction = false: leave one of the two out".into());
    }
    if m.correction_max.is_nan() || m.correction_max < 1.0 {
        return Err("[neutrinos] correction_max must be at least 1".into());
    }
    if !(m.tolerance > 0.0 && m.tolerance < 1e-2) || m.iterations == 0 {
        return Err("[neutrinos] tolerance must lie in (0, 0.01) and iterations be at least 1".into());
    }
    Ok(Some(NeutrinoSpec::M1(m)))
}

/// `processes`: the rates' processes switched on (all by default).
fn processes(n: &toml::Table, lk: &mut Leakage) -> Result<(), String> {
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
    Ok(())
}

/// The neutrino scheme of `rf` (its `[neutrinos]` table; None without one, or with `scheme = "none"`).
pub fn of(rf: &RunFile) -> Result<Option<NeutrinoSpec>, String> {
    rf.sections.get("neutrinos").map_or(Ok(None), parse)
}

/// `[neutrinos]` built: the scheme (None: `scheme = "none"`).
pub struct Neutrinos {
    pub spec: Option<NeutrinoSpec>,
}

impl Physics for Neutrinos {
    fn describe(&self) -> String {
        let Some(spec) = &self.spec else { return "no neutrinos (scheme = \"none\")".into() };
        let n = spec.rates();
        let procs: Vec<&str> = [(n.beta, "beta"), (n.pair, "pair"), (n.plasmon, "plasmon"), (n.bremsstrahlung, "bremsstrahlung")].iter().filter(|p| p.0).map(|p| p.1).collect();
        let procs = if procs.is_empty() { "none (zero rates)".to_string() } else { procs.join(", ") };
        match spec {
            NeutrinoSpec::Leakage(n) => format!(
                "neutrinos: leakage (Ruffert et al. 1996 rates as NRPyLeakage, nu_e, anti-nu_e, nu_x; processes: {procs}; diffusion factor {}; optical depths by path of least resistance, {} sweep(s) per box step, at the start up to {} to {:e}), operator split; 6 optical depths per cell",
                n.diffusion, n.sweeps, n.initial_sweeps, n.initial_tolerance
            ),
            NeutrinoSpec::M1(m) => format!(
                "neutrinos: M1 transport after THC_M1 (Radice et al. 2022; gray, nu_e, anti-nu_e, nu_x with N, E, F_i; {} closure; opacities from the leakage's Ruffert et al. rates, processes: {procs}; Kirchhoff's law{}; implicit sources by Newton to {:e} in {} iterations; radiation {} at the start), operator split; 18 values per cell (and 15 more in the step's work)",
                if m.closure == crate::hydro::m1::ClosureKind::Minerbo { "Minerbo" } else { "Eddington" },
                if m.opacity_correction { format!(", opacities corrected by (mean energy / equilibrium's)^2 within a factor {}", m.correction_max) } else { String::new() },
                m.tolerance,
                m.iterations,
                if m.initial == crate::hydro::m1::Initial::Zero { "zero" } else { "in equilibrium with the matter" }
            ),
        }
    }
    fn check(&self, rf: &RunFile) -> crate::Result<()> {
        let Some(spec) = &self.spec else { return Ok(()) };
        // the stars of `tov` and `stars` from the table, or imported data whose evolution EOS is the table (FUKA's,
        // checked against it when read: Y_e of the cold slice's β-equilibrium, T = cold_temperature; the cells start
        // there as the TOV stars' do, CellFluid::new)
        let tabulated = match &rf.initial_data {
            InitialDataSpec::Tov { eos: Some(e), .. } | InitialDataSpec::Stars { eos: Some(e), .. } => e.table.is_some(),
            d => d.imported().and_then(|x| x.fuka).and_then(|f| f.eos).is_some_and(|e| e.table.is_some()),
        };
        if !tabulated {
            let scheme = match spec {
                NeutrinoSpec::Leakage(_) => "leakage",
                NeutrinoSpec::M1(_) => "m1",
            };
            return Err(format!("[neutrinos] {scheme} needs a tabulated equation of state: [fluid.eos] kind = \"tabulated\" (with initial_data kind = \"tov\", \"stars\" or \"fuka\")").into());
        }
        // the observer's keys: spheres are M1's, and must lie in the grid (its points outside would add nothing)
        let half = (rf.grid.points - 1) as f64 / 2.0 * rf.grid.spacing;
        for (i, o) in rf.observe.iter().enumerate().filter(|(_, o)| o.kind == "neutrinos") {
            if let (NeutrinoSpec::Leakage(_), Some(k)) = (spec, ["radii", "n_theta"].into_iter().find(|k| o.keys.contains_key(*k))) {
                return Err(format!("[[observe {}]] neutrinos: {k} has no effect with [neutrinos] scheme = \"leakage\" (it reports what the matter emits, not what crosses a sphere): leave it out", i + 1).into());
            }
            let radii = o.keys.get("radii").and_then(|v| v.as_array()).map(|a| a.iter().map(|v| v.as_float().or(v.as_integer().map(|x| x as f64)).unwrap_or(f64::NAN)).collect::<Vec<_>>());
            if let Some(r) = radii.unwrap_or_default().iter().find(|r| !(**r > 0.0 && **r <= half)) {
                return Err(format!("[[observe {}]] neutrinos: the sphere of radius {r} does not lie inside the coarsest level (half-width {half})", i + 1).into());
            }
        }
        Ok(())
    }
    fn memory_doubles_per_point(&self) -> f64 {
        match self.spec {
            None => 0.0,
            Some(NeutrinoSpec::Leakage(_)) => 12.0,
            Some(NeutrinoSpec::M1(_)) => 33.0,
        }
    }
    fn setup_fluid(&self, ft: &mut FluidTree, _rf: &RunFile) -> crate::Result<Option<String>> {
        match self.spec {
            None => Ok(None),
            Some(NeutrinoSpec::Leakage(lk)) => {
                let (its, change) = ft.enable_leakage(lk)?;
                let open = if change < lk.initial_tolerance { String::new() } else { format!(": warning: not converged, the change is above initial_tolerance = {:e}", lk.initial_tolerance) };
                Ok(Some(format!("neutrino leakage (crate::hydro::neutrinos): initial optical depths after {its} sweeps, relative change {change:.1e}{open}")))
            }
            Some(NeutrinoSpec::M1(m)) => {
                ft.enable_m1(m)?;
                Ok(Some(format!("M1 transport (crate::hydro::m1): radiation {} at the start", if m.initial == crate::hydro::m1::Initial::Zero { "zero" } else { "in equilibrium with the matter" })))
            }
        }
    }
    fn save_fluid(&self, ft: &FluidTree) -> Vec<Section> {
        match self.spec {
            Some(NeutrinoSpec::Leakage(_)) => vec![Section::f64("leakage.tau", 1, ft.fluids.iter().flatten().flat_map(|f| f.tau.iter().flatten().copied()).collect())],
            Some(NeutrinoSpec::M1(_)) => vec![
                Section::f64("m1.rad", 1, ft.fluids.iter().flatten().flat_map(|f| f.rad.iter().flatten().copied()).collect()),
                Section::f64("m1.chi", 1, ft.fluids.iter().flatten().flat_map(|f| f.chi.iter().flatten().copied()).collect()),
                Section::f64("m1.boundary", 1, ft.m1_left.to_vec()),
                // (counts, exact as f64 below 2^53)
                Section::f64("m1.counters", 1, vec![ft.m1_fallbacks as f64, ft.m1_failures as f64]),
            ],
            None => Vec::new(),
        }
    }
    fn restore_fluid(&self, ft: &mut FluidTree, ck: &Checkpoint) -> crate::Result<()> {
        if let Some(NeutrinoSpec::Leakage(_)) = self.spec {
            let tau = ck.section("leakage.tau").and_then(|s| s.as_f64()).ok_or("checkpoint: no section leakage.tau")?;
            let mut at = 0;
            for f in ft.fluids.iter_mut().flatten() {
                let n = NTAU * f.u.len();
                let part = tau.get(at..at + n).ok_or("checkpoint: leakage.tau: box sizes differ")?;
                f.tau = part.chunks(NTAU).map(|v| std::array::from_fn(|k| v[k])).collect();
                at += n;
            }
            if at != tau.len() {
                return Err("checkpoint: leakage.tau: box sizes differ".into());
            }
        }
        if let Some(NeutrinoSpec::M1(_)) = self.spec {
            use crate::hydro::m1::{NR, NS};
            let get = |n: &str| ck.section(n).and_then(|s| s.as_f64()).ok_or(format!("checkpoint: no section {n}"));
            let (rad, chi) = (get("m1.rad")?, get("m1.chi")?);
            let (mut ar, mut ac) = (0, 0);
            for f in ft.fluids.iter_mut().flatten() {
                let (nr, nc) = (NR * f.u.len(), NS * f.u.len());
                let (r, c) = (rad.get(ar..ar + nr).ok_or("checkpoint: m1.rad: box sizes differ")?, chi.get(ac..ac + nc).ok_or("checkpoint: m1.chi: box sizes differ")?);
                f.rad = r.chunks(NR).map(|v| std::array::from_fn(|k| v[k])).collect();
                f.chi = c.chunks(NS).map(|v| std::array::from_fn(|k| v[k])).collect();
                (ar, ac) = (ar + nr, ac + nc);
            }
            if ar != rad.len() || ac != chi.len() {
                return Err("checkpoint: m1.rad: box sizes differ".into());
            }
            let left = get("m1.boundary")?;
            if left.len() != ft.m1_left.len() {
                return Err("checkpoint: m1.boundary is damaged".into());
            }
            ft.m1_left = std::array::from_fn(|k| left[k]);
            let n = get("m1.counters")?;
            let [fallbacks, failures] = n else { return Err("checkpoint: m1.counters is damaged".into()) };
            (ft.m1_fallbacks, ft.m1_failures) = (*fallbacks as usize, *failures as usize);
        }
        Ok(())
    }
    fn note_fluid(&self, ft: &FluidTree, out: &mut crate::run::output::RunOutput) {
        // M1's counts of the implicit solves that fell back to χ = 1/3 and of those that failed (also in the
        // `neutrinos` series)
        if let Some(NeutrinoSpec::M1(_)) = self.spec {
            out.set_attr("m1_fallbacks", &ft.m1_fallbacks.to_string());
            out.set_attr("m1_failures", &ft.m1_failures.to_string());
        }
    }
    fn fields(&self) -> &'static [&'static str] {
        match self.spec {
            Some(NeutrinoSpec::M1(_)) => &["nu_E", "nu_flux_factor"],
            _ => &[],
        }
    }
    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }
}

/// The `neutrinos` observer: with leakage t, then the luminosities L_nue, L_anue, L_nux (erg/s, emitted by the
/// matter), the number rates N_nue, N_anue, N_nux (1/s) and the mean energies E_nue, E_anue, E_nux (MeV); ν_x the
/// four heavy species together. With M1 the same nine per extraction radius r (what crosses the sphere about the grid
/// centre, `r<r>_L_nue` …), then the run's counts so far of the implicit solves that fell back to χ = 1/3 and of
/// those that failed.
enum Luminosities {
    Leakage,
    M1 { radii: Vec<f64>, n_theta: usize },
}

impl Observer for Luminosities {
    fn observe(&mut self, cx: &mut ObserveCx) -> crate::Result<Option<Vec<f64>>> {
        let SystemView::FluidTree(v) = cx.view else { return Err("neutrinos observes stars on refinement boxes".into()) };
        let row = |t: f64, l: [f64; 6]| {
            let e = |k: usize| if l[3 + k] > 0.0 { l[k] / l[3 + k] / MEV_ERG } else { 0.0 };
            [t, l[0], l[1], l[2], l[3], l[4], l[5], e(0), e(1), e(2)]
        };
        Ok(Some(match self {
            Self::Leakage => row(cx.t, v.ft.emitted()).to_vec(),
            Self::M1 { radii, n_theta } => {
                let mut r = vec![cx.t];
                for rad in radii.iter() {
                    r.extend_from_slice(&row(cx.t, v.ft.m1_crossing(v.centre, *rad, *n_theta))[1..]);
                }
                r.extend([v.ft.m1_fallbacks as f64, v.ft.m1_failures as f64]);
                r
            }
        }))
    }
}

const COLUMNS: [&str; 9] = ["L_nue", "L_anue", "L_nux", "N_nue", "N_anue", "N_nux", "E_nue", "E_anue", "E_nux"];

fn observer(a: &ObserverArgs) -> crate::Result<BuiltObserver> {
    match of(a.rf)? {
        Some(NeutrinoSpec::Leakage(_)) => {
            Ok(BuiltObserver { columns: std::iter::once("t").chain(COLUMNS).map(String::from).collect(), observer: Box::new(Luminosities::Leakage) })
        }
        Some(NeutrinoSpec::M1(_)) => {
            // `radii` (default 0.8 of the coarsest half-width, as the `waves` observer's), `n_theta` (16)
            let g = &a.rf.grid;
            let radii = match a.spec.keys.get("radii").and_then(|v| v.as_array()) {
                Some(v) => v.iter().map(|x| x.as_float().or(x.as_integer().map(|i| i as f64)).expect("radii: numbers, checked when the run file was read")).collect(),
                None => vec![0.8 * ((g.points - 1) as f64 / 2.0 * g.spacing)],
            };
            let n_theta = a.spec.integer("n_theta").map_or(16, |n| n as usize);
            let mut columns = vec!["t".to_string()];
            for r in &radii {
                columns.extend(COLUMNS.iter().map(|c| format!("r{r}_{c}")));
            }
            columns.extend(["m1_fallbacks".to_string(), "m1_failures".to_string()]);
            Ok(BuiltObserver { columns, observer: Box::new(Luminosities::M1 { radii, n_theta }) })
        }
        None => Err("needs [neutrinos] scheme = \"leakage\" or \"m1\"".into()),
    }
}

/// The keys of the `neutrinos` observer.
const OBSERVER_KEYS: &[KeySpec] = &[k("radii", KeyType::Numbers, "m1: extraction radii (0.8 of the coarsest half-width)"), k("n_theta", KeyType::Integer, "m1: the spheres' resolution (16)")];

const FLUID_TREE: &[SystemKind] = &[SystemKind::FluidTree];

/// Register `[neutrinos]` and the `neutrinos` observer (built in: [`crate::run::registry::builtin`]).
pub fn register(r: &mut Registry) -> Result<(), String> {
    r.section(SectionEntry {
        table: "neutrinos",
        keys: KEYS,
        systems: FLUID_TREE,
        gpu: true,
        doc: "neutrinos: leakage or M1 transport (a tabulated equation of state)",
        build: Some(|t| Ok(Box::new(Neutrinos { spec: parse(t)? }))),
    })?;
    Ok(r.observer(ObserverEntry {
        kind: "neutrinos",
        keys: OBSERVER_KEYS,
        systems: FLUID_TREE,
        requires: &["[neutrinos]"],
        doc: "the neutrino luminosities, number rates and mean energies",
        build: Some(observer),
    })?)
}
