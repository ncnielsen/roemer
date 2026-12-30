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

use super::{Leakage, MEV_ERG};
use crate::hydro::fluid_cells::Kept;
use crate::run::checkpoint::{Checkpoint, Payload, Section};
use crate::run::state::{self, values_of, Saved};
use crate::hydro::fluid_tree::FluidTree;
use crate::run::registry::keys::{need, Keys, Need, When};
use crate::run::registry::{BuiltObserver, KeySpec, KeyType, ObserverArgs, ObserverEntry, Physics, Registry, SectionEntry, SystemKind};
use crate::run::{ObserveCx, StepObserver, SystemView};
use crate::run::runfile::{InitialDataSpec, RunFile};

const fn k(name: &'static str, ty: KeyType, doc: &'static str) -> KeySpec {
    KeySpec::new(name, ty).doc(doc)
}

const LEAKAGE: &[&str] = &["leakage"];
const M1: &[&str] = &["m1"];

/// The keys of `[neutrinos]`; each scheme takes its own.
pub const KEYS: &[KeySpec] = &[
    k("scheme", KeyType::Text, "leakage, or the two-moment transport (M1)").required().words(&["leakage", "m1"]),
    k("processes", KeyType::Texts, "the reactions counted").or_computed("all four").words(&["beta", "pair", "plasmon", "bremsstrahlung"]).only("scheme", &["leakage", "m1"]),
    k("nucleon_blocking", KeyType::Text, "the beta processes are slowed by the final states of one nucleon, or of both, as Ruffert et al. 1996 have it (A13, A14)")
        .or_word("one")
        .words(&["one", "both"])
        .only("scheme", &["leakage", "m1"]),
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

/// The scheme of a `[neutrinos]` table ([`KEYS`]).
pub fn parse(n: &toml::Table) -> Result<NeutrinoSpec, String> {
    use crate::hydro::m1::{ClosureKind, Initial};
    let n = Keys::read(n, "neutrinos", KEYS)?;
    let mut rates = Leakage::default();
    if let Some(p) = n.words("processes") {
        let has = |name| p.contains(&name);
        (rates.beta, rates.pair, rates.plasmon, rates.bremsstrahlung) = (has("beta"), has("pair"), has("plasmon"), has("bremsstrahlung"));
    }
    if n.given("nucleon_blocking") && !rates.beta {
        return Err(n.say("nucleon_blocking has no effect without \"beta\" among the processes: leave it out"));
    }
    rates.both_nucleons = n.word("nucleon_blocking") == "both";
    Ok(match n.word("scheme") {
        "leakage" => NeutrinoSpec::Leakage(Leakage {
            sweeps: n.int("sweeps"),
            initial_sweeps: n.int("initial_sweeps"),
            initial_tolerance: n.num("initial_tolerance"),
            diffusion: n.num("diffusion_factor"),
            ..rates
        }),
        _ => NeutrinoSpec::M1(crate::hydro::m1::M1 {
            rates,
            closure: if n.word("closure") == "minerbo" { ClosureKind::Minerbo } else { ClosureKind::Eddington },
            opacity_correction: n.flag("opacity_correction"),
            correction_max: n.num("correction_max"),
            tolerance: n.num("tolerance"),
            iterations: n.int("iterations"),
            initial: if n.word("initial") == "zero" { Initial::Zero } else { Initial::Equilibrium },
            weak_equilibrium: n.flag("weak_equilibrium"),
        }),
    })
}

/// The neutrino scheme of `rf` (its `[neutrinos]` table; None without one).
pub fn of(rf: &RunFile) -> Result<Option<NeutrinoSpec>, String> {
    rf.sections.get("neutrinos").map(parse).transpose()
}

/// `[neutrinos]` built: the scheme (None: `scheme = "none"`).
pub struct Neutrinos {
    pub spec: NeutrinoSpec,
}

impl Neutrinos {
    /// The arrays of every box.
    fn kept(&self) -> Vec<Kept> {
        Kept::of_neutrinos(matches!(self.spec, NeutrinoSpec::Leakage(_)), matches!(self.spec, NeutrinoSpec::M1(_)))
    }

    /// What a checkpoint holds: the arrays; of the M1 transport also what left the domain and the counts of its solver.
    fn saved(&self) -> Vec<Saved<FluidTree>> {
        let mut all = crate::run::systems::fluid_tree::saved_arrays(self.kept());
        if let NeutrinoSpec::M1(_) = self.spec {
            all.push(values_of!("m1.boundary", FluidTree, |t| m1_left flat));
            all.push(Saved::note(
                "m1.counters",
                // (counts, exact as f64 below 2^53)
                |t: &FluidTree| Some(Payload::F64(vec![t.m1_fallbacks as f64, t.m1_failures as f64])),
                |t, p| {
                    let Some(Payload::F64(n)) = p else { return Err("checkpoint: no section m1.counters".into()) };
                    let [fallbacks, failures] = n[..] else { return Err("checkpoint: m1.counters is damaged".into()) };
                    (t.m1_fallbacks, t.m1_failures) = (fallbacks as usize, failures as usize);
                    Ok(())
                },
            ));
        }
        all
    }
}

impl Physics for Neutrinos {
    fn describe(&self) -> String {
        let n = self.spec.rates();
        let procs: Vec<&str> = [(n.beta, "beta"), (n.pair, "pair"), (n.plasmon, "plasmon"), (n.bremsstrahlung, "bremsstrahlung")].iter().filter(|p| p.0).map(|p| p.1).collect();
        let procs = if procs.is_empty() { "none (zero rates)".to_string() } else { procs.join(", ") };
        let procs = if n.both_nucleons { format!("{procs}, both nucleons' final states blocked") } else { procs };
        match &self.spec {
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
        // the stars of `tov` and `stars` from the table, or imported data whose evolution EOS is the table (FUKA's,
        // checked against it when read: Y_e of the cold slice's β-equilibrium, T = cold_temperature_mev; the cells start
        // there as the TOV stars' do, CellFluid::new)
        let tabulated = match &rf.initial_data {
            InitialDataSpec::Tov { eos: Some(e), .. } | InitialDataSpec::Stars { eos: Some(e), .. } => e.table.is_some(),
            d => d.imported().and_then(|x| x.fuka).and_then(|f| f.eos).is_some_and(|e| e.table.is_some()),
        };
        if !tabulated {
            let scheme = match self.spec {
                NeutrinoSpec::Leakage(_) => "leakage",
                NeutrinoSpec::M1(_) => "m1",
            };
            return Err(format!("[neutrinos] {scheme} needs a tabulated equation of state: [fluid.eos] kind = \"tabulated\" (with initial_data kind = \"tov\", \"stars\" or \"fuka\")").into());
        }
        // the observer's keys: spheres are M1's, and must lie in the grid (its points outside would add nothing)
        let half = (rf.grid.points - 1) as f64 / 2.0 * rf.grid.spacing;
        for (i, o) in rf.observe.iter().enumerate().filter(|(_, o)| o.kind == "neutrinos") {
            let radii = o.keys.get("radii").and_then(|v| v.as_array()).map(|a| a.iter().map(|v| v.as_float().or(v.as_integer().map(|x| x as f64)).unwrap_or(f64::NAN)).collect::<Vec<_>>());
            if let Some(r) = radii.unwrap_or_default().iter().find(|r| !(**r > 0.0 && **r <= half)) {
                return Err(format!("[[observe {}]] neutrinos: the sphere of radius {r} does not lie inside the coarsest level (half-width {half})", i + 1).into());
            }
        }
        Ok(())
    }
    fn memory_doubles_per_point(&self) -> f64 {
        match self.spec {
            NeutrinoSpec::Leakage(_) => 12.0,
            NeutrinoSpec::M1(_) => 33.0,
        }
    }
    fn setup_fluid(&self, ft: &mut FluidTree, _rf: &RunFile) -> crate::Result<Option<String>> {
        match self.spec {
            NeutrinoSpec::Leakage(lk) => {
                let (its, change) = ft.enable_leakage(lk)?;
                let open = if change < lk.initial_tolerance { String::new() } else { format!(": warning: not converged, the change is above initial_tolerance = {:e}", lk.initial_tolerance) };
                Ok(Some(format!("neutrino leakage (crate::hydro::neutrinos): initial optical depths after {its} sweeps, relative change {change:.1e}{open}")))
            }
            NeutrinoSpec::M1(m) => {
                ft.enable_m1(m)?;
                Ok(Some(format!("M1 transport (crate::hydro::m1): radiation {} at the start", if m.initial == crate::hydro::m1::Initial::Zero { "zero" } else { "in equilibrium with the matter" })))
            }
        }
    }
    fn save_fluid(&self, ft: &FluidTree) -> Vec<Section> {
        state::save(ft, &self.saved())
    }
    fn restore_fluid(&self, ft: &mut FluidTree, ck: &Checkpoint) -> crate::Result<()> {
        for k in self.kept() {
            ft.fluids.iter_mut().flatten().for_each(|f| f.make_room(k));
        }
        Ok(state::restore(ft, &self.saved(), ck)?)
    }
    fn note_fluid(&self, ft: &FluidTree, out: &mut crate::run::output::RunOutput) {
        // M1's counts of the implicit solves that fell back to χ = 1/3 and of those that failed (also in the
        // `neutrinos` series)
        if let NeutrinoSpec::M1(_) = self.spec {
            out.set_attr("m1_fallbacks", &ft.m1_fallbacks.to_string());
            out.set_attr("m1_failures", &ft.m1_failures.to_string());
        }
    }
    fn fields(&self) -> &'static [&'static str] {
        match self.spec {
            NeutrinoSpec::M1(_) => &["nu_E", "nu_flux_factor"],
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

impl StepObserver for Luminosities {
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

const WITH_M1: &[Need] = &[need(When::Is("neutrinos.scheme", &["m1"]), "has no effect with [neutrinos] scheme = \"leakage\" (it reports what the matter emits, not what crosses a sphere): leave it out")];
/// The keys of the `neutrinos` observer.
const OBSERVER_KEYS: &[KeySpec] = &[
    k("radii", KeyType::Numbers, "radii of the spheres, inside the coarsest level").or_computed("0.8 × the coarsest half-width").unit("L").idle(WITH_M1),
    k("n_theta", KeyType::Integer, "rings of a sphere, 2 n_theta points on each").or_whole(16).idle(WITH_M1),
];

const FLUID_TREE: &[SystemKind] = &[SystemKind::FluidTree];

/// Register `[neutrinos]` and the `neutrinos` observer (built in: [`crate::run::registry::builtin`]).
pub fn register(r: &mut Registry) -> Result<(), String> {
    r.section(SectionEntry {
        table: "neutrinos",
        keys: KEYS,
        systems: FLUID_TREE,
        doc: "neutrinos: leakage or M1 transport (a tabulated equation of state)",
        build: Some(|t| Ok(Box::new(Neutrinos { spec: parse(t)? }))),
        matter: None,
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
