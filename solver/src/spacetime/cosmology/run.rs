//! Cosmological run files: `[initial_data] kind = "curvature_perturbation"` (the papers'
//! Gaussian ζ) or `"flrw"` (the homogeneous universe), evolved by the system `cosmology` of the one run loop
//! ([`crate::run::drive`]).
//!
//! ```toml
//! format = 3
//! [grid]
//! points = 256                       # N per side of the periodic cube
//! spacing = 0.02454369260617026      # Δx; the side is L = N Δx (here 2π)
//! boundary = "periodic"              # required: a cosmological run is one uniform periodic grid
//! [initial_data]
//! kind = "curvature_perturbation"    # or "flrw" (then only h0)
//! h0 = 100.0                         # H₀, the Hubble rate at τ_ini = 1/H₀ (a_ref = 1 there)
//! a_zeta = 1e-6                      # A_ζ (Letter Eq. 1)
//! sigma = 0.05                       # σ_ζ (default 0.05)
//! k_star = 20.0                      # k⋆
//! seed = 1                           # the realization (default 1)
//! [cosmology]                        # optional: the background's gauge and time step
//! mu_l = 4.0                         # μ_L of ∂_τα = ℋ_ref α − μ_L a_ref α (K − K_ref) (default 4)
//! hubble_courant = 0.01              # C_H of Δτ = min(C_CFL Δx, C_H/ℋ_ref) (default 0.01)
//! [evolution]
//! t_end = 6.283185307179586          # the final coordinate (conformal) time τ; the run starts at τ_ini = 1/H₀
//! courant = 0.25                     # C_CFL
//! dissipation = 0.0                  # Kreiss–Oliger on the spacetime (the papers: none; the reader's default 0.1)
//! formulation = "bssn"               # the papers' choice; "z4c", "ccz4", "z4cc" with [evolution.damping]
//! [device]
//! kind = "gpu"                       # or "cpu"
//! [[observe]]
//! kind = "gw_spectrum"               # Ω_GW(k), the metric estimator and the Ã_ij variant; also "flrw", "constraints"
//! every = 0.5                        # in τ
//! ```
//!
//! The lapse and the shift are the cosmological ones (the conformal-time 1+log lapse of [`super::CosmoGauge`], zero
//! shift): `[gauge]` takes no `lapse`, `shift` or `eta`, and `initial = "pre-collapsed"` is refused. There is no
//! `[fluid]` table: the matter is the radiation fluid p = ρ/3 with WENO-Z5 and HLLE ([`super::fluid`]).

use super::initial::{build, Bump, CurvatureSpec};
use super::random_field::Lognormal;
use super::{gw, CosmoEvolver, CosmoGauge, CosmoStepper, COSMO_FIELDS};
use crate::run::checkpoint::{Checkpoint, Section};
use crate::run::registry::{BuiltObserver, FillCx, InitialData, ObserverArgs, Physics};
use crate::run::system::{NanAtCheckpoint, Policy, Progress};
use crate::run::{Env, Need, ObserveCx, Observer, ObserverSlot, Restore, SlotLayout, StepFailure, System, SystemKind, SystemView};
use crate::run::runfile::{InitialDataSpec, RunFile};
use crate::spacetime::chi_floor::FloorCount;
use crate::spacetime::damping::{DampingLimit, DampingLoad};
use super::background::{good_hubble_courant, BackgroundError, BACKGROUND_ATTR};
use std::path::Path;

/// The initial-data kinds of a cosmological run.
pub const KINDS: [&str; 3] = ["curvature_perturbation", "curvature_bump", "flrw"];
/// The observers of a cosmological run (`constraints` and `fields` are the built-in kinds, measured here on the
/// periodic grid; the latter's fields in [`super::fields`]).
pub const OBSERVERS: [&str; 4] = ["constraints", "fields", "flrw", "gw_spectrum"];
/// The top-level table of a cosmological run.
pub const TABLE: &str = "cosmology";

/// Whether `rf` is a cosmological run (its `[initial_data] kind` one of [`KINDS`]).
pub fn is_cosmological(rf: &RunFile) -> bool {
    matches!(&rf.initial_data, InitialDataSpec::Other { kind, .. } if KINDS.contains(&kind.as_str()))
}

fn num(t: &toml::Table, sec: &str, key: &str, default: Option<f64>) -> Result<f64, String> {
    match t.get(key) {
        Some(toml::Value::Float(v)) => Ok(*v),
        Some(toml::Value::Integer(v)) => Ok(*v as f64),
        Some(_) => Err(format!("[{sec}] {key} must be a number")),
        None => default.ok_or(format!("[{sec}] {key} is required")),
    }
}

/// The `[initial_data]` of a cosmological run (the registry's [`InitialData`]): H₀ and, for
/// `kind = "curvature_perturbation"`, the spectrum and the seed, for `kind = "curvature_bump"` the compact ζ.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CosmoData {
    pub h0: f64,
    /// The Gaussian random ζ (`curvature_perturbation`).
    pub curvature: Option<CurvatureSpec>,
    /// The compact ζ (`curvature_bump`).
    pub bump: Option<Bump>,
}

impl CosmoData {
    /// Read the table of `kind` (without `kind`; its keys are checked by the registry first).
    pub fn from_table(t: &toml::Table, kind: &str) -> Result<Self, String> {
        let h0 = num(t, "initial_data", "h0", None)?;
        if !(h0 > 0.0 && h0.is_finite()) {
            return Err("h0 must be positive".into());
        }
        match kind {
            "flrw" => return Ok(Self { h0, curvature: None, bump: None }),
            "curvature_bump" => {
                let b = Bump { amplitude: num(t, "initial_data", "amplitude", None)?, width: num(t, "initial_data", "width", None)? };
                if !(b.amplitude.is_finite() && b.width > 0.0 && b.width.is_finite()) {
                    return Err("needs a finite amplitude and width > 0".into());
                }
                return Ok(Self { h0, curvature: None, bump: Some(b) });
            }
            _ => {}
        }
        let spectrum = Lognormal { amplitude: num(t, "initial_data", "a_zeta", None)?, width: num(t, "initial_data", "sigma", Some(0.05))?, k_star: num(t, "initial_data", "k_star", None)? };
        if !(spectrum.amplitude >= 0.0 && spectrum.width > 0.0 && spectrum.k_star > 0.0) {
            return Err("needs a_zeta ≥ 0, sigma > 0 and k_star > 0".into());
        }
        let seed = match t.get("seed") {
            None => 1,
            Some(v) => v.as_integer().filter(|s| *s >= 0).ok_or("seed: a whole number ≥ 0")? as u64,
        };
        Ok(Self { h0, curvature: Some(CurvatureSpec { spectrum, seed }), bump: None })
    }
}

impl InitialData for CosmoData {
    fn describe(&self) -> String {
        match (&self.curvature, &self.bump) {
            (None, None) => format!("homogeneous radiation universe, H₀ = {}", self.h0),
            (_, Some(b)) => format!("compact ζ = A exp(−r²/2w²), A = {:e}, w = {}, H₀ = {}", b.amplitude, b.width, self.h0),
            (Some(c), None) => format!("Gaussian ζ, A_ζ = {:e}, σ = {}, k⋆ = {}, seed {}, H₀ = {}", c.spectrum.amplitude, c.spectrum.width, c.spectrum.k_star, c.seed, self.h0),
        }
    }
    fn matter(&self) -> Option<std::sync::Arc<dyn crate::spacetime::matter::Matter>> {
        Some(std::sync::Arc::new(super::fluid::Radiation))
    }
    /// The initial state on the one periodic box (for `roemer check --data` and [`crate::run::runner::build`]; the run
    /// itself evolves a [`CosmoEvolver`]).
    fn fill_tree(&self, r: &mut crate::mesh::refinement_tree::RefinedTree, cx: &FillCx) -> crate::Result<()> {
        let spec = CosmologySpec::of(cx.rf)?;
        let ev = initial_state(cx.rf, &spec);
        let one = r.levels.len() == 1;
        let node = r.levels.first_mut().and_then(|l| l.first_mut()).ok_or("a cosmological run needs its periodic box")?;
        if !one || node.grid.dims() != ev.grid.dims() || node.grid.raw().len() != ev.grid.raw().len() {
            return Err("a cosmological run is one periodic box of the radiation universe".into());
        }
        node.grid.raw_mut().copy_from_slice(ev.grid.raw());
        Ok(())
    }
    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }
}

/// The `[cosmology]` table (the registry's [`Physics`]): μ_L and C_H.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CosmoTable {
    pub mu_l: f64,
    pub hubble_courant: f64,
    /// `exterior = "flrw"`: the box's outer layers held at the background ([`super::FlrwShell`]); `None`
    /// (`"periodic"`, the default): the periodic box.
    pub exterior: Option<super::FlrwShell>,
}

impl CosmoTable {
    pub fn from_table(t: &toml::Table) -> Result<Self, String> {
        let mu_l = num(t, TABLE, "mu_l", Some(4.0))?;
        let hubble_courant = num(t, TABLE, "hubble_courant", Some(0.01))?;
        if !(mu_l >= 0.0 && mu_l.is_finite()) {
            return Err("mu_l must be ≥ 0".into());
        }
        if !(hubble_courant > 0.0 && hubble_courant.is_finite()) {
            return Err("hubble_courant must be positive".into());
        }
        let exterior = match t.get("exterior").map(|v| v.as_str()) {
            None | Some(Some("periodic")) => None,
            Some(Some("flrw")) => Some(super::FlrwShell::STENCIL),
            _ => return Err("exterior: \"periodic\" (the default) or \"flrw\" (the outer three layers held at the FLRW background)".into()),
        };
        Ok(Self { mu_l, hubble_courant, exterior })
    }
}

impl Physics for CosmoTable {
    fn describe(&self) -> String {
        format!("cosmological lapse with μ_L = {}, C_H = {}{}", self.mu_l, self.hubble_courant, if self.exterior.is_some() { ", FLRW exterior" } else { "" })
    }
    fn check(&self, rf: &RunFile) -> crate::Result<()> {
        if !is_cosmological(rf) {
            return Err(format!("applies to [initial_data] kind = {}", KINDS.map(|k| format!("\"{k}\"")).join(" or ")).into());
        }
        Ok(())
    }
    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }
}

/// Everything a cosmological run adds to the run file's common sections, gathered.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CosmologySpec {
    /// The random curvature perturbation (`kind = "curvature_perturbation"`).
    pub curvature: Option<CurvatureSpec>,
    /// The compact one (`kind = "curvature_bump"`).
    pub bump: Option<Bump>,
    /// The FLRW exterior (`[cosmology] exterior = "flrw"`).
    pub exterior: Option<super::FlrwShell>,
    pub gauge: CosmoGauge,
    /// C_H of the time step.
    pub hubble_courant: f64,
    /// The box side L = N Δx.
    pub length: f64,
}

impl CosmologySpec {
    /// Gather the spec of a cosmological run file.
    pub fn of(rf: &RunFile) -> Result<Self, String> {
        let InitialDataSpec::Other { kind, table } = &rf.initial_data else { return Err("not a cosmological run".into()) };
        if !KINDS.contains(&kind.as_str()) {
            return Err("not a cosmological run".into());
        }
        let d = CosmoData::from_table(table, kind).map_err(|e| format!("[initial_data] {e}"))?;
        let t = match rf.sections.get(TABLE) {
            Some(t) => CosmoTable::from_table(t).map_err(|e| format!("[{TABLE}] {e}"))?,
            None => CosmoTable::from_table(&toml::Table::new())?,
        };
        Ok(Self { curvature: d.curvature, bump: d.bump, exterior: t.exterior, gauge: CosmoGauge { h0: d.h0, mu_l: t.mu_l }, hubble_courant: t.hubble_courant, length: rf.grid.points as f64 * rf.grid.spacing })
    }
}

/// The checks of a cosmological run file beyond its keys (from [`crate::run::registry::Registry::check_pieces`]): one
/// periodic level, the cosmological gauge, a final time after τ_ini, the cosmological observers.
pub fn check(rf: &RunFile) -> Result<(), String> {
    let spec = CosmologySpec::of(rf)?;
    let g = &rf.grid;
    if !g.periodic {
        return Err("[grid] boundary = \"periodic\": a cosmological run is one periodic box (for a box surrounded by the homogeneous universe: [cosmology] exterior = \"flrw\")".into());
    }
    if g.levels != 1 || g.chains_from.is_some() || g.adaptive.is_some() || g.follow.is_some() {
        return Err("[grid] a cosmological run is one uniform periodic grid: no levels, chains, adaptive boxes or follow".into());
    }
    let p = &rf.gauge.params;
    if p.gauge != crate::spacetime::z4c::Gauge::default() || rf.gauge.unused_eta.is_some() {
        return Err("[gauge] lapse, shift, eta: a cosmological run evolves the conformal-time 1+log lapse of [cosmology] with zero shift; leave them out".into());
    }
    if rf.gauge.pre_collapsed_lapse {
        return Err("[gauge] initial = \"pre-collapsed\": a cosmological run starts with the lapse of its initial data (a_ref = 1 at τ_ini)".into());
    }
    if p.ko_shift_weight != 0.0 {
        return Err("[evolution] dissipation_shift_weight: the shift of a cosmological run is zero".into());
    }
    if spec.exterior.is_some() {
        if rf.device.is_gpu() {
            return Err("[cosmology] exterior = \"flrw\" runs on the processor (the GPU's kernels have no FLRW exterior yet): [device] kind = \"cpu\"".into());
        }
        if g.points < 16 {
            return Err("[cosmology] exterior = \"flrw\": use at least 16 points (three layers on each face are the exterior)".into());
        }
    }
    if rf.evolution.t_end <= spec.gauge.tau_ini() {
        return Err(format!("[evolution] t_end = {}: the final conformal time must be after τ_ini = 1/h0 = {}", rf.evolution.t_end, spec.gauge.tau_ini()));
    }
    // the spectrum's peak must be among the grid's waves: from one per box side to one per two points (without it the box
    // would start without the perturbation it asks for)
    if let Some(c) = spec.curvature.filter(|c| c.spectrum.amplitude > 0.0) {
        let (waves, most) = (c.spectrum.k_star * spec.length / (2.0 * std::f64::consts::PI), (g.points - 1) / 2);
        if !(waves > 1.0 - 1e-6 && waves < most as f64 + 1e-6) {
            return Err(format!("[initial_data] k_star = {}: that is {waves:.3} waves per box side, and this grid holds 1 to {most}: change k_star, points or spacing", c.spectrum.k_star));
        }
    }
    for (i, o) in rf.observe.iter().enumerate() {
        if !OBSERVERS.contains(&o.kind.as_str()) {
            return Err(format!("[[observe {}]] {}: a cosmological run is observed by {}", i + 1, o.kind, OBSERVERS.join(", ")));
        }
        if o.kind == "constraints" && !o.keys.is_empty() {
            return Err(format!("[[observe {}]] constraints: a cosmological run's constraints take no keys (the whole periodic box)", i + 1));
        }
        if o.kind == "fields" {
            let f = super::fields::parse(o).map_err(|e| format!("[[observe {}]] {e}", i + 1))?;
            if let Some((_, Some(at))) = f.plane
                && !(at >= -0.5 * g.spacing && at < (g.points as f64 - 0.5) * g.spacing)
            {
                return Err(format!("[[observe {}]] fields observer: plane_at = {at} lies outside the box (0 to {}): no point would be written", i + 1, spec.length));
            }
        }
    }
    Ok(())
}

/// The time steps of a run: τ_s from τ_ini, Δτ_s = min(C_CFL Δx, C_H/ℋ_ref(τ_s)), the last cut at `t_end`
/// (SM Eq. S16), with the arithmetic of [`CosmoEvolver::time_step`] and [`CosmoEvolver::step`].
pub fn schedule(gauge: &CosmoGauge, h: f64, courant: f64, hubble_courant: f64, t_end: f64) -> (Vec<f64>, Vec<f64>) {
    let mut taus = vec![gauge.tau_ini()];
    let mut dts = Vec::new();
    loop {
        let tau = *taus.last().expect("one");
        if tau >= t_end - 1e-12 * t_end.abs().max(1.0) || dts.len() >= 100_000_000 {
            break;
        }
        let dt = gauge.time_step(courant, h, hubble_courant, tau);
        let dt = if tau + dt > t_end { t_end - tau } else { dt };
        dts.push(dt);
        taus.push(tau + dt);
    }
    (taus, dts)
}

/// The largest load of the constraint damping over a run's steps, with the lapse of the homogeneous universe (a_ref).
pub fn expected_damping_load(rf: &RunFile) -> Option<DampingLoad> {
    let spec = CosmologySpec::of(rf).ok()?;
    let (taus, dts) = schedule(&spec.gauge, spec.length / rf.grid.points as f64, rf.evolution.courant, spec.hubble_courant, rf.evolution.t_end);
    let loads = taus.iter().zip(&dts).filter_map(|(tau, dt)| DampingLoad::of(rf.gauge.params.damping, *dt, DampingLimit::Rk4, || spec.gauge.a_ref(*tau)));
    loads.max_by(|a, b| a.number().total_cmp(&b.number()))
}

/// The Z4c parameters a cosmological run file evolves with.
fn params_of(rf: &RunFile) -> crate::spacetime::z4c::Z4cParams {
    let p = rf.gauge.params;
    super::cosmo_params(p.formulation, p.damping.kappa1, p.damping.kappa2)
        .with_damping_divided_by_lapse(p.damping.divide_by_lapse)
        .with_impose_algebraic_constraints(p.impose_algebraic_constraints)
        .with_ricci_gamma(p.ricci_gamma)
        .with_dissipation_weight(p.dissipation_weight)
}

/// The warning (of `roemer check`, and of the run at its start) that the run's time steps do not follow the expansion of a
/// homogeneous universe ([`super::background`]), with a `hubble_courant` that does; and the text of the output's attribute.
pub fn expected_background_error(rf: &RunFile) -> Option<(String, String)> {
    if !is_cosmological(rf) {
        return None;
    }
    // (a constraint damping too strong for the step upsets the one point too: it has its own warning, with its own cure)
    if expected_damping_load(rf).is_some_and(|l| l.unstable()) {
        return None;
    }
    let spec = CosmologySpec::of(rf).ok()?;
    let steps = |c: f64| schedule(&spec.gauge, spec.length / rf.grid.points as f64, rf.evolution.courant, c, rf.evolution.t_end).1;
    let params = params_of(rf);
    let text = BackgroundError::of(params, spec.gauge, &steps(spec.hubble_courant)).text()?;
    let cure = match good_hubble_courant(params, spec.gauge, spec.hubble_courant, steps) {
        Some(c) => format!("use [cosmology] hubble_courant = {c} or less"),
        None => "use a much smaller [cosmology] hubble_courant".into(),
    };
    Some((format!("warning: the time step is too long for the expansion: {text}; {cure}"), text))
}

/// `roemer check`'s line for a cosmological run: the box, the physics, the steps, the memory.
pub fn describe(rf: &RunFile) -> String {
    let spec = match CosmologySpec::of(rf) {
        Ok(s) => s,
        Err(e) => return e,
    };
    let n = rf.grid.points;
    let g = &spec.gauge;
    let (_, dts) = schedule(g, spec.length / n as f64, rf.evolution.courant, spec.hubble_courant, rf.evolution.t_end);
    let what = match (&spec.curvature, &spec.bump) {
        (None, None) => "homogeneous FLRW".to_string(),
        (_, Some(b)) => format!("compact ζ, A = {:e}, w = {}{}", b.amplitude, b.width, if spec.exterior.is_some() { ", FLRW exterior (3 layers)" } else { "" }),
        (Some(c), None) => format!("Gaussian ζ, A_ζ = {:e}, σ = {}, k⋆ = {}, seed {}", c.spectrum.amplitude, c.spectrum.width, c.spectrum.k_star, c.seed),
    };
    let np = (n + 6) as f64;
    let mut s = format!(
        "cosmology: periodic {n}³ box of side {:.6} (k⋆L/2π = {:.2}), radiation fluid, {what}; H₀ = {}, μ_L = {}, τ = {:.4} → {:.4} (a_ref 1 → {:.2}), {} RK4 steps; about {:.2} GB on the processor, {:.2} GB on the GPU (872 bytes per point of the box padded by 3 ghost layers)",
        spec.length,
        spec.curvature.map_or(0.0, |c| c.spectrum.k_star * spec.length / (2.0 * std::f64::consts::PI)),
        g.h0,
        g.mu_l,
        g.tau_ini(),
        rf.evolution.t_end,
        g.a_ref(rf.evolution.t_end),
        dts.len(),
        memory_gb(rf),
        np * np * np * 872.0 / 1e9
    );
    for (i, o) in rf.observe.iter().enumerate().filter(|(_, o)| o.kind == "fields") {
        if let Ok(f) = super::fields::parse(o) {
            let (bytes, outputs) = crate::analysis::fields_output::disk_estimate(&f, &[(0, n)], o.every, rf.evolution.t_end - g.tau_ini());
            s += &format!("; field output (observer {}): about {:.1} MB per output × {outputs} outputs = {:.2} GB", i + 1, bytes / 1e6, bytes * outputs as f64 / 1e9);
        }
    }
    s
}

/// The processor memory of a cosmological run, GB: the state and RK4's five copies, with room for the observers' FFTs.
pub fn memory_gb(rf: &RunFile) -> f64 {
    (rf.grid.points as f64).powi(3) * COSMO_FIELDS as f64 * 8.0 * 7.0 / 1e9
}

/// The evolver a cosmological run file starts from.
pub fn initial_state(rf: &RunFile, spec: &CosmologySpec) -> CosmoEvolver {
    let params = params_of(rf);
    let mut ev = match &spec.bump {
        Some(b) => super::initial::bump(rf.grid.points, spec.length, b, params, rf.evolution.dissipation, spec.gauge),
        None => build(rf.grid.points, spec.length, spec.curvature.as_ref(), params, rf.evolution.dissipation, spec.gauge),
    };
    if let Some(e) = spec.exterior {
        ev.exterior = Some(e);
        let (n, tau) = (rf.grid.points, ev.tau);
        e.impose(ev.grid.raw_mut(), n, &spec.gauge, tau);
    }
    ev
}

/// The constraint norms of SM Eq. S32: ‖H‖₂ = (⟨H²⟩_c)^½, ‖M‖₂ = (⟨δ^ij M_i M_j⟩_c)^½ (coordinate averages).
pub fn constraint_norms(ev: &CosmoEvolver) -> (f64, f64) {
    let c = ev.grid.periodic_constraint_vectors();
    let (mut h2, mut m2) = (0.0, 0.0);
    for (h, m) in &c {
        h2 += h * h;
        m2 += m[0] * m[0] + m[1] * m[1] + m[2] * m[2];
    }
    let k = c.len() as f64;
    ((h2 / k).sqrt(), (m2 / k).sqrt())
}

/// The radiation universe as a [`System`] of the run loop: the evolver, its time steps and, on the GPU, its stepper.
pub struct CosmoSystem {
    pub ev: CosmoEvolver,
    pub spec: CosmologySpec,
    /// τ of every step and the step sizes ([`schedule`]).
    pub taus: Vec<f64>,
    pub dts: Vec<f64>,
    gpu: Option<Box<dyn CosmoStepper>>,
    make_gpu: Option<(std::sync::Arc<dyn crate::run::runner::Backend>, RunFile)>,
    /// The warning and the attribute's text of [`expected_background_error`].
    background: Option<(String, String)>,
}

impl CosmoSystem {
    /// The system of `rf` at its initial state.
    pub fn new(rf: &RunFile) -> Result<Self, String> {
        let spec = CosmologySpec::of(rf)?;
        let ev = initial_state(rf, &spec);
        let (taus, dts) = schedule(&spec.gauge, ev.grid.h(), rf.evolution.courant, spec.hubble_courant, rf.evolution.t_end);
        Ok(Self { ev, spec, taus, dts, gpu: None, make_gpu: None, background: expected_background_error(rf) })
    }

    /// The final step.
    pub fn steps(&self) -> usize {
        self.dts.len()
    }

    fn set_step(&mut self, s: usize) {
        self.ev.tau = self.taus[s];
        self.ev.steps = s;
    }
}

const STATE: &str = "cosmology.state";

impl System for CosmoSystem {
    fn kind(&self) -> SystemKind {
        SystemKind::Cosmology
    }
    fn policy(&self) -> Policy {
        Policy { nan_at_checkpoint: NanAtCheckpoint::Skip, progress: Progress::Runner(10), timing: true, scan_observers: false, finish: true, closing_lines: true }
    }
    fn time_at(&self, s: usize) -> Option<f64> {
        self.taus.get(s).copied()
    }
    fn on_device(&self) -> bool {
        self.gpu.is_some()
    }
    fn start(&mut self, env: &mut Env) -> Result<(), String> {
        // (a resumed run has the attribute from its checkpoint and has said it before)
        if let Some((warning, text)) = &self.background
            && env.out.attr(BACKGROUND_ATTR).is_none()
        {
            env.log(&format!("{}: {warning}", env.name));
            env.out.set_attr(BACKGROUND_ATTR, text);
        }
        if let Some((b, rf)) = self.make_gpu.take() {
            env.log(&format!("{}: evolving on the GPU", env.name));
            let stepper = b.cosmology(&self.ev, &rf)?;
            if let Some(d) = stepper.describe() {
                env.log(&format!("{}: {d}", env.name));
            }
            self.gpu = Some(stepper);
        }
        Ok(())
    }
    fn sync(&mut self, s: usize, fresh: bool, _need: Need) -> Result<(), String> {
        if fresh && let Some(g) = self.gpu.as_mut() {
            g.download_into(&mut self.ev)?;
        }
        self.set_step(s);
        Ok(())
    }
    fn quick_finite(&self) -> bool {
        self.ev.tau.is_finite() && self.ev.grid.raw().iter().all(|v| v.is_finite())
    }
    fn damping_load(&self, dt: f64) -> Option<DampingLoad> {
        let step = self.dts.get(self.ev.steps).copied().unwrap_or(dt);
        DampingLoad::of(self.ev.params.damping, step, DampingLimit::Rk4, || self.ev.grid.largest_lapse())
    }
    fn chi_floor(&self) -> Option<FloorCount> {
        Some(self.ev.grid.chi_floor_of(self.ev.gauge.chi_floor(self.ev.tau)))
    }
    fn non_finite(&self) -> Option<String> {
        (!self.quick_finite()).then(String::new)
    }
    fn on_non_finite(&mut self, env: &mut Env) -> crate::Error {
        crate::Error::numerics(format!("the evolution failed at step {} (τ = {})", env.s, env.t))
    }
    fn save(&mut self) -> Result<Vec<Section>, String> {
        Ok(vec![Section::f64(STATE, 1, self.ev.grid.raw().to_vec())])
    }
    fn restore(&mut self, ck: &Checkpoint, _mode: Restore) -> crate::Result<()> {
        let v = ck.section(STATE).and_then(|s| s.as_f64()).ok_or("no cosmology.state section")?;
        if v.len() != self.ev.grid.raw().len() {
            return Err("the cosmological state has another size than the run file's grid".into());
        }
        self.ev.grid.raw_mut().copy_from_slice(v);
        Ok(())
    }
    fn view(&self) -> SystemView<'_> {
        SystemView::Cosmology(self)
    }
    fn step(&mut self, env: &mut Env) -> Result<(), StepFailure> {
        let s = env.s;
        let dt = self.dts[s];
        match self.gpu.as_mut() {
            Some(g) => {
                g.step(dt, self.taus[s])?;
                self.ev.tau = self.taus[s] + dt;
                self.ev.steps = s + 1;
            }
            None => {
                self.set_step(s);
                self.ev.step(dt);
            }
        }
        Ok(())
    }
}

fn system<'a>(cx: &ObserveCx<'a>) -> Result<&'a CosmoSystem, String> {
    match cx.view {
        SystemView::Cosmology(c) => Ok(c),
        _ => Err("observes cosmological runs only".into()),
    }
}

/// Whether `t` is the run's last time (every cosmological observer observes there too, as the 0.11 branch did).
fn at_end(t: f64, t_end: f64) -> bool {
    (t - t_end).abs() <= 1e-12 * t_end.abs().max(1.0)
}

/// The step's work of a cosmological observer: when due or at the end.
pub(super) fn at_step_or_end(o: &mut dyn Observer, t_end: f64, next: &mut f64, every: f64, cx: &mut ObserveCx) -> Result<bool, String> {
    let due = cx.t + 1e-9 >= *next;
    if !due && !at_end(cx.t, t_end) {
        return Ok(false);
    }
    if due {
        *next += every;
    }
    if let Some(row) = o.observe(cx)? {
        cx.out.push(cx.series, &row);
    }
    Ok(true)
}

/// `constraints`: ‖H‖₂ and ‖M‖₂ over the periodic box.
struct Constraints {
    t_end: f64,
}

impl Observer for Constraints {
    fn observe(&mut self, cx: &mut ObserveCx) -> crate::Result<Option<Vec<f64>>> {
        let (h, m) = constraint_norms(&system(cx)?.ev);
        Ok(Some(vec![cx.t, h, m]))
    }
    fn at_step(&mut self, next: &mut f64, every: f64, cx: &mut ObserveCx) -> crate::Result<bool> {
        let t_end = self.t_end;
        at_step_or_end(self, t_end, next, every, cx).map_err(Into::into)
    }
}

/// `flrw`: the proper-volume measures against the reference.
struct Flrw {
    gauge: CosmoGauge,
    t_end: f64,
}

impl Observer for Flrw {
    fn observe(&mut self, cx: &mut ObserveCx) -> crate::Result<Option<Vec<f64>>> {
        let m = gw::volume_measures(&system(cx)?.ev);
        let (g, t) = (&self.gauge, cx.t);
        Ok(Some(vec![t, m.a_v, m.hubble_v, m.alpha_v, m.rho_v, g.a_ref(t), g.hubble(t), g.rho_ref(t)]))
    }
    fn at_step(&mut self, next: &mut f64, every: f64, cx: &mut ObserveCx) -> crate::Result<bool> {
        let t_end = self.t_end;
        at_step_or_end(self, t_end, next, every, cx).map_err(Into::into)
    }
}

/// `gw_spectrum`: Ω_GW(k) of the metric estimator in its series, the Ã_ij variant in `<series>_at`, the bins' k in
/// `<series>_k` (one row).
struct GwSpectrum {
    columns: Vec<String>,
    length: f64,
    n: usize,
    t_end: f64,
}

impl Observer for GwSpectrum {
    fn observe(&mut self, cx: &mut ObserveCx) -> crate::Result<Option<Vec<f64>>> {
        let at = format!("{}_at", cx.series);
        let kname = format!("{}_k", cx.series);
        if cx.out.series(&kname).is_none() {
            let cols: Vec<&str> = self.columns.iter().map(|c| c.as_str()).collect();
            cx.out.declare(&at, &cols);
            let kc: Vec<String> = (1..=self.n / 2).map(|b| format!("k_{b}")).collect();
            cx.out.declare(&kname, &kc.iter().map(|c| c.as_str()).collect::<Vec<_>>());
            let ks: Vec<f64> = (1..=self.n / 2).map(|b| 2.0 * std::f64::consts::PI / self.length * b as f64).collect();
            cx.out.push(&kname, &ks);
        }
        let (s_met, s_at, m) = gw::gr_spectra(&system(cx)?.ev);
        let row = |s: &[gw::SpectrumBin]| -> Vec<f64> { [cx.t, m.a_v, m.hubble_v].into_iter().chain(s.iter().map(|b| b.omega)).collect() };
        let (r_met, r_at) = (row(&s_met), row(&s_at));
        cx.out.push(&at, &r_at);
        Ok(Some(r_met))
    }
    fn at_step(&mut self, next: &mut f64, every: f64, cx: &mut ObserveCx) -> crate::Result<bool> {
        let t_end = self.t_end;
        at_step_or_end(self, t_end, next, every, cx).map_err(Into::into)
    }
}

/// The columns of a `gw_spectrum` series: t, a_V, H_V and Ω of the bins 1 … N/2.
fn gw_columns(n: usize) -> Vec<String> {
    ["t", "a_V", "H_V"].iter().map(|c| c.to_string()).chain((1..=n / 2).map(|b| format!("omega_{b}"))).collect()
}

/// The registry's build function of `[[observe]] kind = "flrw"`.
pub fn build_flrw(a: &ObserverArgs) -> crate::Result<BuiltObserver> {
    let spec = CosmologySpec::of(a.rf)?;
    let columns = ["t", "a_V", "H_V", "alpha_V", "rho_V", "a_ref", "H_ref", "rho_ref"].iter().map(|c| c.to_string()).collect();
    Ok(BuiltObserver { columns, observer: Box::new(Flrw { gauge: spec.gauge, t_end: a.rf.evolution.t_end }) })
}

/// The registry's build function of `[[observe]] kind = "gw_spectrum"`.
pub fn build_gw_spectrum(a: &ObserverArgs) -> crate::Result<BuiltObserver> {
    let spec = CosmologySpec::of(a.rf)?;
    let n = a.rf.grid.points;
    let columns = gw_columns(n);
    Ok(BuiltObserver { columns: columns.clone(), observer: Box::new(GwSpectrum { columns, length: spec.length, n, t_end: a.rf.evolution.t_end }) })
}

/// Run a cosmological run file (from [`crate::run::runner::run_with`]) through the run loop: writes `out_dir/<name>.h5`,
/// checkpoints in `out_dir/checkpoints/` (resumed from when present, removed at the end).
pub fn run(rf: &RunFile, name: &str, out_dir: &Path, attrs: &[(&str, &str)], opts: &crate::run::runner::RunOptions, log: &mut dyn FnMut(&str)) -> crate::Result<()> {
    use crate::run::resume;
    use crate::run::{CkSpec, Clock, DriveSpec};
    let reg = opts.pieces();
    reg.check_pieces(rf)?;
    if opts.branch_from.is_some() {
        return Err("roemer run --from: branching is not available for cosmological runs; start a new run from the run file".into());
    }
    let mut sys = CosmoSystem::new(rf)?;
    std::fs::create_dir_all(out_dir).map_err(|e| format!("{}: {e}", out_dir.display()))?;
    let path = out_dir.join(format!("{name}.h5"));
    let ck_dir = out_dir.join("checkpoints");
    std::fs::create_dir_all(&ck_dir).map_err(|e| format!("{}: {e}", ck_dir.display()))?;
    let ck_path = ck_dir.join(format!("{name}.ckpt"));
    let identity = crate::run::checkpoint::identity::Identity::of(rf)?;
    let mut out = crate::run::output::RunOutput::new();
    for (k, v) in attrs {
        out.set_attr(k, v);
    }
    // the observers: the registry's (flrw, gw_spectrum) and the built-in constraints, measured here
    let names = crate::run::observer::series_names(&rf.observe);
    let ext = reg.ext_observers(rf, SystemKind::Cosmology, name, out_dir, None)?;
    let t_end = rf.evolution.t_end;
    let tau0 = sys.taus[0];
    let mut slots: Vec<ObserverSlot> = Vec::new();
    for ((o, series), x) in rf.observe.iter().zip(names).zip(ext) {
        let (columns, obs): (Vec<String>, Box<dyn Observer>) = match (o.kind.as_str(), x) {
            (_, Some(b)) => (b.columns, b.observer),
            ("constraints", None) => (vec!["t".into(), "H_l2".into(), "M_l2".into()], Box::new(Constraints { t_end })),
            ("fields", None) => {
                let f = super::fields::Fields::new(o, &series, name, out_dir, rf)?;
                f.declare(&mut out);
                slots.push(ObserverSlot { kind: o.kind.clone(), series, every: o.every, next: tau0, layout: SlotLayout::Next, obs: Box::new(f) });
                continue;
            }
            (k, None) => return Err(format!("[[observe]] {k}: not an observer of cosmological runs ({})", OBSERVERS.join(", ")).into()),
        };
        out.declare(&series, &columns.iter().map(|c| c.as_str()).collect::<Vec<_>>());
        slots.push(ObserverSlot { kind: o.kind.clone(), series, every: o.every, next: tau0, layout: SlotLayout::Next, obs });
    }
    let steps = sys.steps();
    let clock = Clock { t0: tau0, dt: rf.evolution.courant * sys.ev.grid.h(), first: 0, steps };
    let mut env = Env::new(name, Some(out_dir.to_path_buf()), clock, log);
    env.out = out;
    let mut ctrls: Vec<Box<dyn crate::run::Controller<CosmoSystem>>> = Vec::new();
    let mut lineage = resume::started(attrs);
    if let Some(op) = resume::open(&ck_path, Some(rf), false, env.logger())? {
        op.check_system(SystemKind::Cosmology)?;
        resume::check_resume(&op, rf, &identity)?;
        resume::restore_all(&op, &mut sys, &mut slots, &mut ctrls, &mut env, Restore::Resume)?;
        let first = op.clock.step;
        if first > steps {
            return Err(format!("{}: step {first} is beyond the run's {steps} steps", ck_path.display()).into());
        }
        sys.set_step(first);
        env.out = op.output()?;
        let t = sys.taus[first];
        crate::run::note_resume(&mut env.out, attrs, t);
        env.log(&format!("{name}: resuming at step {first} (τ = {t})"));
        env.clock.first = first;
        lineage = resume::resumed(&op, attrs, t);
    }
    if rf.device.is_gpu() {
        opts.gpu()?;
        sys.make_gpu = opts.backend.clone().map(|b| (b, rf.clone()));
    }
    let spec = DriveSpec {
        checkpoint: Some(CkSpec { path: ck_path, minutes: opts.checkpoint_minutes, header: resume::run_file_header(SystemKind::Cosmology, &identity, None, lineage, attrs), keep_last: rf.evolution.keep_last_checkpoint }),
        stop_after: opts.stop_after_steps,
        output: Some(path),
        t_end,
    };
    crate::run::drive::launch(&mut sys, &mut slots, &mut ctrls, &mut env, &spec)?;
    Ok(())
}
