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
use crate::run::registry::keys::{need, Keys, When};
use crate::run::registry::{BuiltObserver, KeySpec, KeyType, ObserverArgs, ObserverEntry, Physics, Registry, SectionEntry, SystemKind};
use crate::run::{ObserveCx, Observer, SystemView};
use crate::run::runfile::{InitialDataSpec, RunFile};

const fn k(name: &'static str, ty: KeyType, doc: &'static str) -> KeySpec {
    KeySpec::new(name, ty).doc(doc)
}

const LEAKAGE: &[&str] = &["leakage"];
const M1: &[&str] = &["m1"];

/// The keys of `[neutrinos]`; each scheme takes its own.
pub const KEYS: &[KeySpec] = &[
    k("scheme", KeyType::Text, "leakage, the two-moment transport (M1), or no neutrinos").required().words(&["leakage", "m1", "none"]),
    k("processes", KeyType::Texts, "the reactions counted").or_computed("all four").words(&["beta", "pair", "plasmon", "bremsstrahlung"]).only("scheme", &["leakage", "m1"]),
    k("sweeps", KeyType::Integer, "optical-depth sweeps per box step").or_whole(1).from(1.0).only("scheme", LEAKAGE),
    k("initial_sweeps", KeyType::Integer, "at most this many sweeps at the start").or_whole(2048).only("scheme", LEAKAGE),
    k("initial_tolerance", KeyType::Number, "the sweeps at the start end when the relative change is below this").or(1e-8).above(0.0).only("scheme", LEAKAGE),
    k("diffusion_factor", KeyType::Number, "D in t_diff = D τ²/(c κ)").or(6.0).above(0.0).only("scheme", LEAKAGE),
    k("closure", KeyType::Text, "the closure of the moments (\"eddington\": χ = 1/3)").or_word("minerbo").words(&["minerbo", "eddington"]).only("scheme", M1),
    k("opacity_correction", KeyType::Bool, "κ times (mean energy / equilibrium mean energy)²").or_flag(true).only("scheme", M1),
    k("correction_max", KeyType::Number, "... within [1/this, this]")
        .or(100.0)
        .from(1.0)
        .only("scheme", M1)
        .needs(&[need(When::On("neutrinos.opacity_correction"), "has no effect with opacity_correction = false: leave one of the two out")]),
    k("tolerance", KeyType::Number, "Newton's method for the implicit sources: its relative tolerance").or(1e-10).above(0.0).below(1e-2).only("scheme", M1),
    k("iterations", KeyType::Integer, "... and at most this many iterations, then χ = 1/3").or_whole(30).from(1.0).only("scheme", M1),
    k("initial", KeyType::Text, "the radiation at the start (\"equilibrium\": trapped, with the matter)").or_word("zero").words(&["zero", "equilibrium"]).only("scheme", M1),
    k("weak_equilibrium", KeyType::Bool, "where equilibration is faster than the step, the blackbody at the weak equilibrium of matter and trapped neutrinos (Radice et al. 2022)")
        .or_flag(true)
        .only("scheme", M1),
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

/// The scheme of a `[neutrinos]` table ([`KEYS`]); None: `scheme = "none"`.
pub fn parse(n: &toml::Table) -> Result<Option<NeutrinoSpec>, String> {
    use crate::hydro::m1::{ClosureKind, Initial};
    let n = Keys::read(n, "neutrinos", KEYS)?;
    let mut rates = Leakage::default();
    if let Some(p) = n.words("processes") {
        let has = |name| p.contains(&name);
        (rates.beta, rates.pair, rates.plasmon, rates.bremsstrahlung) = (has("beta"), has("pair"), has("plasmon"), has("bremsstrahlung"));
    }
    Ok(match n.word("scheme") {
        "leakage" => Some(NeutrinoSpec::Leakage(Leakage {
            sweeps: n.int("sweeps"),
            initial_sweeps: n.int("initial_sweeps"),
            initial_tolerance: n.num("initial_tolerance"),
            diffusion: n.num("diffusion_factor"),
            ..rates
        })),
        "m1" => Some(NeutrinoSpec::M1(crate::hydro::m1::M1 {
            rates,
            closure: if n.word("closure") == "minerbo" { ClosureKind::Minerbo } else { ClosureKind::Eddington },
            opacity_correction: n.flag("opacity_correction"),
            correction_max: n.num("correction_max"),
            tolerance: n.num("tolerance"),
            iterations: n.int("iterations"),
            initial: if n.word("initial") == "zero" { Initial::Zero } else { Initial::Equilibrium },
            weak_equilibrium: n.flag("weak_equilibrium"),
        })),
        _ => None,
    })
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
            let n_theta = a.spec.integer_or_default("n_theta");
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
const OBSERVER_KEYS: &[KeySpec] = &[
    k("radii", KeyType::Numbers, "m1: radii of the spheres, inside the coarsest level").or_computed("0.8 × the coarsest half-width").unit("L"),
    k("n_theta", KeyType::Integer, "m1: rings of a sphere, 2 n_theta points on each").or_whole(16),
];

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
