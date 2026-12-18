//! `[neutrinos]` on the extension registry (0.10 step 2; design `design_0.10_step1.md`, section 4: "the branch moved
//! to it as the test"): the table is a built-in [`SectionEntry`] with a build function, the `neutrinos` observer a
//! built-in [`ObserverEntry`] with one. The run loop, the runner and the run-file reader have no neutrino lines: the
//! table is read here ([`parse`]), checked against the rest of the file ([`Physics::check`]: a tabulated equation of
//! state), switched on in the fluid tree after the initial data ([`Physics::setup_fluid`]: the leakage's initial
//! sweeps, their note in the output's attribute `neutrinos`), and its state goes into checkpoints as named sections
//! ([`Physics::save_fluid`], [`Physics::restore_fluid`]): `leakage.tau` (the optical depths of every cell, box by
//! box).
//!
//! The physics itself stays where it was ([`crate::neutrinos`], [`crate::fluid_tree`] and the GPU crate's
//! `leakage.cu`): the operator-split sources act inside [`crate::fluid_tree::FluidTree::step`] and the GPU's
//! fluid-tree stepper, which is why the entries are built in (the GPU crate knows these device functions) rather
//! than an extension. A source plug-in with processor and GPU halves is a 1.0 item (design section 4).

use super::{Leakage, MEV_ERG, NTAU};
use crate::checkpoint::{Checkpoint, Section};
use crate::fluid_tree::FluidTree;
use crate::registry::{BuiltObserver, KeySpec, KeyType, ObserverArgs, ObserverEntry, Physics, Registry, SectionEntry, SystemKind};
use crate::run::{ObserveCx, Observer, SystemView};
use crate::runfile::{InitialDataSpec, RunFile};

const fn k(name: &'static str, ty: KeyType, doc: &'static str) -> KeySpec {
    KeySpec { name, ty, doc }
}

/// The keys of `[neutrinos]` (each scheme takes its own, checked by [`parse`]).
pub const KEYS: &[KeySpec] = &[
    k("scheme", KeyType::Text, "\"leakage\" or \"none\""),
    k("processes", KeyType::Texts, "of \"beta\", \"pair\", \"plasmon\", \"bremsstrahlung\" (all by default)"),
    k("sweeps", KeyType::Any, "leakage: optical-depth sweeps per box step (1)"),
    k("initial_sweeps", KeyType::Any, "leakage: at most this many sweeps at the start (2048)"),
    k("initial_tolerance", KeyType::Any, "leakage: the start's sweeps until the relative change is below this (1e-8)"),
    k("diffusion_factor", KeyType::Any, "leakage: D in t_diff = D tau^2/(c kappa) (6)"),
];

/// The neutrino scheme of a run.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum NeutrinoSpec {
    /// Leakage ([`crate::neutrinos`]).
    Leakage(Leakage),
}

impl NeutrinoSpec {
    /// The rates' processes.
    pub fn rates(&self) -> &Leakage {
        match self {
            Self::Leakage(l) => l,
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
            return Err(format!("[neutrinos] unknown key '{key}'{} (allowed: {})", crate::registry::suggestion(key, allowed.iter().copied()), allowed.join(", ")));
        }
    }
    Ok(())
}

/// The `[neutrinos]` table: `scheme = "leakage"` (or `"none"`: no neutrinos), and optionally `processes` (a list of
/// "beta", "pair", "plasmon", "bremsstrahlung"; all by default), `sweeps` (optical-depth sweeps per box step, 1),
/// `initial_sweeps` (2048) and `initial_tolerance` (10⁻⁸) for the depths at the start, `diffusion_factor` (6).
pub fn parse(n: &toml::Table) -> Result<Option<NeutrinoSpec>, String> {
    let scheme = match n.get("scheme").map(|v| v.as_str()) {
        Some(Some("none")) => {
            if n.len() > 1 {
                return Err("[neutrinos] scheme = \"none\" takes no other keys".into());
            }
            return Ok(None);
        }
        None | Some(Some("")) => return Err("[neutrinos] scheme is required (\"leakage\" or \"none\")".into()),
        Some(Some("leakage")) => "leakage",
        Some(Some("m1")) => return Err("[neutrinos] scheme = \"m1\": the M1 transport is planned (roadmap 0.10); \"leakage\" is available".into()),
        Some(Some(k)) => return Err(format!("[neutrinos] scheme = \"{k}\": \"leakage\" or \"none\"")),
        Some(None) => return Err("[neutrinos] scheme must be a string".into()),
    };
    let _ = scheme;
    keys(n, &["scheme", "sweeps", "initial_sweeps", "initial_tolerance", "diffusion_factor", "processes"])?;
    let d = Leakage::default();
    let mut lk = Leakage {
        sweeps: int(n, "sweeps", d.sweeps)?,
        initial_sweeps: int(n, "initial_sweeps", d.initial_sweeps)?,
        initial_tolerance: num(n, "initial_tolerance", d.initial_tolerance)?,
        diffusion: num(n, "diffusion_factor", d.diffusion)?,
        ..d
    };
    if lk.sweeps == 0 {
        return Err("[neutrinos] sweeps must be at least 1".into());
    }
    if lk.initial_tolerance.is_nan() || lk.diffusion.is_nan() || lk.initial_tolerance <= 0.0 || lk.diffusion <= 0.0 {
        return Err("[neutrinos] initial_tolerance and diffusion_factor must be positive".into());
    }
    processes(n, &mut lk)?;
    Ok(Some(NeutrinoSpec::Leakage(lk)))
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
        }
    }
    fn check(&self, rf: &RunFile) -> Result<(), String> {
        let Some(spec) = &self.spec else { return Ok(()) };
        let tabulated = match &rf.initial_data {
            InitialDataSpec::Tov { eos: Some(e), .. } | InitialDataSpec::Stars { eos: Some(e), .. } => e.table.is_some(),
            _ => false,
        };
        if !tabulated {
            let scheme = match spec {
                NeutrinoSpec::Leakage(_) => "leakage",
            };
            return Err(format!("[neutrinos] {scheme} needs a tabulated equation of state: [fluid.eos] kind = \"tabulated\" (with initial_data kind = \"tov\" or \"stars\")"));
        }
        Ok(())
    }
    fn memory_doubles_per_point(&self) -> f64 {
        match self.spec {
            None => 0.0,
            Some(NeutrinoSpec::Leakage(_)) => 12.0,
        }
    }
    fn setup_fluid(&self, ft: &mut FluidTree, _rf: &RunFile) -> Result<Option<String>, String> {
        match self.spec {
            None => Ok(None),
            Some(NeutrinoSpec::Leakage(lk)) => {
                let (its, change) = ft.enable_leakage(lk)?;
                Ok(Some(format!("neutrino leakage (crate::neutrinos): initial optical depths after {its} sweeps, relative change {change:.1e}")))
            }
        }
    }
    fn save_fluid(&self, ft: &FluidTree) -> Vec<Section> {
        match self.spec {
            Some(NeutrinoSpec::Leakage(_)) => vec![Section::f64("leakage.tau", 1, ft.fluids.iter().flatten().flat_map(|f| f.tau.iter().flatten().copied()).collect())],
            None => Vec::new(),
        }
    }
    fn restore_fluid(&self, ft: &mut FluidTree, ck: &Checkpoint) -> Result<(), String> {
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
        Ok(())
    }
    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }
}

/// The `neutrinos` observer: with leakage t, then the luminosities L_nue, L_anue, L_nux (erg/s, emitted by the
/// matter), the number rates N_nue, N_anue, N_nux (1/s) and the mean energies E_nue, E_anue, E_nux (MeV); ν_x the
/// four heavy species together.
struct Luminosities;

impl Observer for Luminosities {
    fn observe(&mut self, cx: &mut ObserveCx) -> Result<Option<Vec<f64>>, String> {
        let SystemView::FluidTree(v) = cx.view else { return Err("neutrinos observes stars on refinement boxes".into()) };
        let l = v.ft.emitted();
        let e = |k: usize| if l[3 + k] > 0.0 { l[k] / l[3 + k] / MEV_ERG } else { 0.0 };
        Ok(Some(vec![cx.t, l[0], l[1], l[2], l[3], l[4], l[5], e(0), e(1), e(2)]))
    }
}

fn observer(a: &ObserverArgs) -> Result<BuiltObserver, String> {
    match of(a.rf)? {
        Some(NeutrinoSpec::Leakage(_)) => {
            Ok(BuiltObserver { columns: ["t", "L_nue", "L_anue", "L_nux", "N_nue", "N_anue", "N_nux", "E_nue", "E_anue", "E_nux"].map(String::from).to_vec(), observer: Box::new(Luminosities) })
        }
        None => Err("needs [neutrinos] scheme = \"leakage\"".into()),
    }
}

const FLUID_TREE: &[SystemKind] = &[SystemKind::FluidTree];

/// Register `[neutrinos]` and the `neutrinos` observer (built in: [`crate::registry::builtin`]).
pub fn register(r: &mut Registry) -> Result<(), String> {
    r.section(SectionEntry {
        table: "neutrinos",
        keys: KEYS,
        systems: FLUID_TREE,
        gpu: true,
        doc: "neutrino leakage (a tabulated equation of state)",
        build: Some(|t| Ok(Box::new(Neutrinos { spec: parse(t)? }))),
    })?;
    r.observer(ObserverEntry {
        kind: "neutrinos",
        keys: &[],
        systems: FLUID_TREE,
        requires: &["[neutrinos]"],
        doc: "the neutrino luminosities, number rates and mean energies",
        build: Some(observer),
    })
}
