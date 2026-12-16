//! Cosmological run files (roadmap 7g): `[initial_data] kind = "curvature_perturbation"` (the papers' Gaussian ζ) or
//! `"flrw"` (the homogeneous universe), read here and run by [`run`].
//!
//! ```toml
//! format = 2
//! [grid]
//! points = 256                 # N per side; a periodic cube
//! length = 6.283185307179586   # its side L (or spacing = L/N)
//! boundary = "periodic"        # the only boundary (the default here)
//! [initial_data]
//! kind = "curvature_perturbation"
//! a_zeta = 1e-6                # A_ζ (Letter Eq. 1)
//! sigma = 0.05                 # σ_ζ
//! k_star = 20.0                # k⋆
//! h0 = 100.0                   # H₀, the Hubble rate at τ_ini = 1/H₀ (a_ref = 1 there)
//! seed = 1                     # the realization (random_field: each mode drawn from seed and its wave vector)
//! [gauge]
//! lapse = "cosmological"       # ∂_τα = ℋ_ref α − μ_L a_ref α (K − K_ref) (the only lapse here; the default)
//! mu_l = 4.0                   # μ_L
//! shift = "frozen"             # zero shift (the only one)
//! scheme = "bssn"              # the papers' formulation (the default here); "z4c", "ccz4", "z4cc" with kappa1, kappa2
//! [fluid]
//! eos = "radiation"            # p = ρ/3 (the only one here; the default)
//! reconstruction = "wenoz"     # WENO-Z5 with p = 2, ε = 1e-12 (the only one)
//! riemann = "hlle"             # (the only one)
//! [evolution]
//! t_end = 6.283185307179586    # the final coordinate (conformal) time τ; the run starts at τ_ini = 1/H₀
//! courant = 0.25               # C_CFL of Δτ = min(C_CFL Δx, C_H/ℋ_ref)
//! hubble_courant = 0.01        # C_H
//! dissipation = 0.0            # Kreiss–Oliger on the spacetime (the default here: none, as the papers)
//! device = "cpu"               # or "gpu" (through roemer)
//! [[observe]]
//! kind = "gw_spectrum"         # Ω_GW(k), the metric estimator and the Ã_ij variant; also "flrw", "constraints"
//! every = 0.5                  # in τ
//! ```

use super::initial::{build, CurvatureSpec};
use super::random_field::Lognormal;
use super::{gw, CosmoEvolver, CosmoGauge, CosmoStepper, COSMO_FIELDS};
use crate::output::RunOutput;
use crate::runfile::{EvolutionSpec, GaugeSpec, GridSpec, InitialDataSpec, ObserveSpec, RunFile};
use std::path::Path;

/// The initial-data kinds read here.
pub const KINDS: [&str; 2] = ["curvature_perturbation", "flrw"];
/// The observers of a cosmological run.
pub const OBSERVERS: [&str; 3] = ["constraints", "flrw", "gw_spectrum"];

/// What a cosmological run file adds to the format-2 sections (`InitialDataSpec::Cosmology`).
#[derive(Clone, Debug, PartialEq)]
pub struct CosmologySpec {
    /// The curvature perturbation (None: `kind = "flrw"`).
    pub curvature: Option<CurvatureSpec>,
    pub gauge: CosmoGauge,
    /// C_H of the time step.
    pub hubble_courant: f64,
    /// The box side L.
    pub length: f64,
}

/// Whether a parsed TOML run file is a cosmological one (`[initial_data] kind` one of [`KINDS`]).
pub fn claims(root: &toml::Table) -> bool {
    root.get("initial_data").and_then(|v| v.get("kind")).and_then(|v| v.as_str()).is_some_and(|k| KINDS.contains(&k))
}

fn sub<'a>(root: &'a toml::Table, name: &str, required: bool) -> Result<std::borrow::Cow<'a, toml::Table>, String> {
    match root.get(name) {
        Some(toml::Value::Table(t)) => Ok(std::borrow::Cow::Borrowed(t)),
        Some(_) => Err(format!("[{name}] must be a table")),
        None if required => Err(format!("[{name}] is missing")),
        None => Ok(std::borrow::Cow::Owned(toml::Table::new())),
    }
}

fn keys(t: &toml::Table, sec: &str, allowed: &[&str]) -> Result<(), String> {
    match t.keys().find(|k| !allowed.contains(&k.as_str())) {
        Some(k) => Err(format!("[{sec}]: unknown key '{k}' in a cosmological run (allowed: {})", allowed.join(", "))),
        None => Ok(()),
    }
}

fn num(t: &toml::Table, sec: &str, key: &str, default: Option<f64>) -> Result<f64, String> {
    match t.get(key) {
        Some(toml::Value::Float(v)) => Ok(*v),
        Some(toml::Value::Integer(v)) => Ok(*v as f64),
        Some(_) => Err(format!("[{sec}] {key} must be a number")),
        None => default.ok_or(format!("[{sec}] {key} is required")),
    }
}

fn word<'a>(t: &'a toml::Table, sec: &str, key: &str, default: &'a str, allowed: &[&str]) -> Result<&'a str, String> {
    let v = match t.get(key) {
        Some(toml::Value::String(s)) => s.as_str(),
        Some(_) => return Err(format!("[{sec}] {key} must be a string")),
        None => default,
    };
    if allowed.contains(&v) { Ok(v) } else { Err(format!("[{sec}] {key} = \"{v}\": a cosmological run takes {}", allowed.join(", "))) }
}

/// Read a cosmological run file (the root table of a format-2 file whose kind [`claims`] holds).
pub fn parse(root: &toml::Table) -> Result<RunFile, String> {
    // grid
    let g = sub(root, "grid", true)?;
    keys(&g, "grid", &["points", "spacing", "length", "boundary", "levels"])?;
    let n = match g.get("points") {
        Some(toml::Value::Integer(v)) if *v >= 8 => *v as usize,
        _ => return Err("[grid] points: a whole number ≥ 8 (the points per side of the periodic cube)".into()),
    };
    let length = match (g.get("length"), g.get("spacing")) {
        (Some(_), Some(_)) => return Err("[grid] give length or spacing, not both".into()),
        (Some(_), None) => num(&g, "grid", "length", None)?,
        (None, Some(_)) => num(&g, "grid", "spacing", None)? * n as f64,
        (None, None) => return Err("[grid] length (the box side L) or spacing (L/points) is required".into()),
    };
    if length.is_nan() || length <= 0.0 {
        return Err("[grid] the box side must be positive".into());
    }
    word(&g, "grid", "boundary", "periodic", &["periodic"])?;
    if num(&g, "grid", "levels", Some(1.0))? != 1.0 {
        return Err("[grid] levels: a cosmological run is one uniform periodic grid".into());
    }
    // initial data
    let id = sub(root, "initial_data", true)?;
    let kind = id.get("kind").and_then(|v| v.as_str()).unwrap_or("");
    let h0 = num(&id, "initial_data", "h0", None)?;
    if h0.is_nan() || h0 <= 0.0 {
        return Err("[initial_data] h0 must be positive".into());
    }
    let curvature = if kind == "flrw" {
        keys(&id, "initial_data", &["kind", "h0"])?;
        None
    } else {
        keys(&id, "initial_data", &["kind", "h0", "a_zeta", "sigma", "k_star", "seed"])?;
        let spectrum = Lognormal { amplitude: num(&id, "initial_data", "a_zeta", None)?, width: num(&id, "initial_data", "sigma", Some(0.05))?, k_star: num(&id, "initial_data", "k_star", None)? };
        if !(spectrum.amplitude >= 0.0 && spectrum.width > 0.0 && spectrum.k_star > 0.0) {
            return Err("[initial_data] needs a_zeta ≥ 0, sigma > 0 and k_star > 0".into());
        }
        let seed = match id.get("seed") {
            None => 1,
            Some(toml::Value::Integer(s)) if *s >= 0 => *s as u64,
            Some(_) => return Err("[initial_data] seed: a whole number ≥ 0".into()),
        };
        Some(CurvatureSpec { spectrum, seed })
    };
    // gauge
    let ga = sub(root, "gauge", false)?;
    keys(&ga, "gauge", &["lapse", "mu_l", "shift", "scheme", "kappa1", "kappa2"])?;
    word(&ga, "gauge", "lapse", "cosmological", &["cosmological"])?;
    word(&ga, "gauge", "shift", "frozen", &["frozen"])?;
    let scheme = match word(&ga, "gauge", "scheme", "bssn", &["bssn", "z4c", "ccz4", "z4cc"])? {
        "z4c" => crate::z4c::Scheme::Z4c,
        "ccz4" => crate::z4c::Scheme::Ccz4,
        "z4cc" => crate::z4c::Scheme::Z4cc,
        _ => crate::z4c::Scheme::Bssn,
    };
    let bssn = scheme == crate::z4c::Scheme::Bssn;
    if bssn && (ga.contains_key("kappa1") || ga.contains_key("kappa2")) {
        return Err("[gauge] kappa1, kappa2: BSSN has no constraint damping".into());
    }
    let (k1, k2) = if bssn { (0.0, 0.0) } else { (num(&ga, "gauge", "kappa1", Some(0.02))?, num(&ga, "gauge", "kappa2", Some(0.0))?) };
    let mu_l = num(&ga, "gauge", "mu_l", Some(4.0))?;
    if mu_l.is_nan() || mu_l < 0.0 {
        return Err("[gauge] mu_l must be ≥ 0".into());
    }
    // fluid
    let fl = sub(root, "fluid", false)?;
    keys(&fl, "fluid", &["eos", "reconstruction", "riemann"])?;
    word(&fl, "fluid", "eos", "radiation", &["radiation"])?;
    word(&fl, "fluid", "reconstruction", "wenoz", &["wenoz"])?;
    word(&fl, "fluid", "riemann", "hlle", &["hlle"])?;
    // evolution
    let ev = sub(root, "evolution", true)?;
    keys(&ev, "evolution", &["t_end", "courant", "hubble_courant", "dissipation", "device"])?;
    let gauge = CosmoGauge { h0, mu_l };
    let t_end = num(&ev, "evolution", "t_end", None)?;
    if t_end.is_nan() || t_end <= gauge.tau_ini() {
        return Err(format!("[evolution] t_end = {t_end}: the final conformal time must be after τ_ini = 1/h0 = {}", gauge.tau_ini()));
    }
    let courant = num(&ev, "evolution", "courant", Some(0.25))?;
    let hubble_courant = num(&ev, "evolution", "hubble_courant", Some(0.01))?;
    if !(courant > 0.0 && courant <= 0.5 && hubble_courant > 0.0) {
        return Err("[evolution] needs 0 < courant ≤ 0.5 and hubble_courant > 0".into());
    }
    let dissipation = num(&ev, "evolution", "dissipation", Some(0.0))?;
    let device = word(&ev, "evolution", "device", "cpu", &["cpu", "gpu"])?.to_string();
    // observers
    let mut observe = Vec::new();
    match root.get("observe") {
        None => {}
        Some(toml::Value::Array(a)) => {
            for (i, o) in a.iter().enumerate() {
                let sec = format!("observe {}", i + 1);
                let t = o.as_table().ok_or(format!("[[{sec}]] must be a table"))?;
                keys(t, &sec, &["kind", "every"])?;
                let kind = word(t, &sec, "kind", "", &OBSERVERS)?;
                let every = num(t, &sec, "every", Some(0.1 * (t_end - gauge.tau_ini())))?;
                if every.is_nan() || every <= 0.0 {
                    return Err(format!("[[{sec}]] every must be positive"));
                }
                observe.push(ObserveSpec { kind: kind.to_string(), every, keys: Default::default() });
            }
        }
        Some(_) => return Err("observe must be [[observe]] tables".into()),
    }
    let spacing = length / n as f64;
    let grid = GridSpec {
        spacing,
        points: n,
        levels: 1,
        centre: [0.0; 3],
        periodic: true,
        follow: None,
        follow_from: 1,
        chains_from: None,
        chain_points: n,
        common_points: n,
        adaptive: None,
    };
    let spec = CosmologySpec { curvature, gauge, hubble_courant, length };
    Ok(RunFile {
        grid,
        initial_data: InitialDataSpec::Cosmology(Box::new(spec)),
        gauge: GaugeSpec { params: super::cosmo_params(scheme, k1, k2), pre_collapsed_lapse: false },
        evolution: EvolutionSpec {
            t_end,
            courant,
            dissipation,
            cowling: false,
            device,
            fluid_excision_lapse: None,
            fluid_scheme: crate::fluid_scheme::FluidScheme { reconstruction: crate::fluid_scheme::Reconstruction::WenoZ, riemann: crate::fluid_scheme::Riemann::Hlle, positivity: false },
            atmosphere: Default::default(),
        },
        observe,
    })
}

/// `roemer check`'s line for a cosmological run: the box, the physics, the steps, the memory.
pub fn describe(rf: &RunFile, spec: &CosmologySpec) -> String {
    let n = rf.grid.points;
    let g = &spec.gauge;
    let (mut tau, mut steps) = (g.tau_ini(), 0usize);
    while tau < rf.evolution.t_end - 1e-12 && steps < 100_000_000 {
        tau += g.time_step(rf.evolution.courant, rf.grid.spacing, spec.hubble_courant, tau).min(rf.evolution.t_end - tau);
        steps += 1;
    }
    let what = match &spec.curvature {
        None => "homogeneous FLRW".to_string(),
        Some(c) => format!("Gaussian ζ, A_ζ = {:e}, σ = {}, k⋆ = {}, seed {}", c.spectrum.amplitude, c.spectrum.width, c.spectrum.k_star, c.seed),
    };
    let np = (n + 6) as f64;
    format!(
        "cosmology: periodic {n}³ box of side {:.6} (k⋆L/2π = {:.2}), radiation fluid, {what}; H₀ = {}, μ_L = {}, τ = {:.4} → {:.4} (a_ref 1 → {:.2}), about {steps} RK4 steps; about {:.2} GB on the processor, {:.2} GB on the GPU (872 bytes per point of the box padded by 3 ghost layers)",
        spec.length,
        spec.curvature.map_or(0.0, |c| c.spectrum.k_star * spec.length / (2.0 * std::f64::consts::PI)),
        g.h0,
        g.mu_l,
        g.tau_ini(),
        rf.evolution.t_end,
        g.a_ref(rf.evolution.t_end),
        (n * n * n) as f64 * COSMO_FIELDS as f64 * 8.0 * 7.0 / 1e9,
        np * np * np * 872.0 / 1e9
    )
}

/// The evolver a cosmological run file starts from.
pub fn initial_state(rf: &RunFile, spec: &CosmologySpec) -> CosmoEvolver {
    build(rf.grid.points, spec.length, spec.curvature.as_ref(), rf.gauge.params, rf.evolution.dissipation, spec.gauge)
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

const CK_MAGIC: &[u8; 8] = b"RMCOSMO1";

fn save_checkpoint(path: &Path, identity: &str, ev: &CosmoEvolver, next: &[f64], out: &RunOutput) -> Result<(), String> {
    let mut b: Vec<u8> = CK_MAGIC.to_vec();
    let put = |b: &mut Vec<u8>, v: u64| b.extend_from_slice(&v.to_le_bytes());
    put(&mut b, identity.len() as u64);
    b.extend_from_slice(identity.as_bytes());
    put(&mut b, ev.steps as u64);
    put(&mut b, ev.tau.to_bits());
    put(&mut b, next.len() as u64);
    for v in next {
        put(&mut b, v.to_bits());
    }
    put(&mut b, ev.grid.raw().len() as u64);
    for v in ev.grid.raw() {
        put(&mut b, v.to_bits());
    }
    let o = out.to_bytes()?;
    put(&mut b, o.len() as u64);
    b.extend_from_slice(&o);
    let tmp = path.with_extension("ckpt.tmp");
    std::fs::write(&tmp, &b).map_err(|e| format!("{}: {e}", tmp.display()))?;
    if path.exists() {
        std::fs::rename(path, path.with_extension("ckpt.prev")).map_err(|e| format!("{}: {e}", path.display()))?;
    }
    std::fs::rename(&tmp, path).map_err(|e| format!("{}: {e}", path.display()))
}

struct Rd<'a> {
    b: &'a [u8],
    pos: usize,
}

impl Rd<'_> {
    fn take(&mut self, k: usize) -> Option<&[u8]> {
        let v = self.b.get(self.pos..self.pos + k)?;
        self.pos += k;
        Some(v)
    }
    fn u64(&mut self) -> Option<u64> {
        self.take(8).map(|v| u64::from_le_bytes(v.try_into().unwrap()))
    }
}

fn load_checkpoint(path: &Path, identity: &str, ev: &mut CosmoEvolver, next: &mut [f64]) -> Result<Option<RunOutput>, String> {
    let Ok(bytes) = std::fs::read(path) else { return Ok(None) };
    let bad = || format!("{}: not a checkpoint of this cosmological run", path.display());
    let mut r = Rd { b: &bytes, pos: 0 };
    if r.take(8) != Some(&CK_MAGIC[..]) {
        return Err(bad());
    }
    let il = r.u64().ok_or_else(bad)? as usize;
    if r.take(il) != Some(identity.as_bytes()) {
        return Err(format!("{}: written by a different run file; remove it to start again", path.display()));
    }
    let steps = r.u64().ok_or_else(bad)? as usize;
    let tau = f64::from_bits(r.u64().ok_or_else(bad)?);
    if r.u64().ok_or_else(bad)? as usize != next.len() {
        return Err(bad());
    }
    for v in next.iter_mut() {
        *v = f64::from_bits(r.u64().ok_or_else(bad)?);
    }
    if r.u64().ok_or_else(bad)? as usize != ev.grid.raw().len() {
        return Err(bad());
    }
    for v in ev.grid.raw_mut().iter_mut() {
        *v = f64::from_bits(r.u64().ok_or_else(bad)?);
    }
    let ol = r.u64().ok_or_else(bad)? as usize;
    let o = r.take(ol).ok_or_else(bad)?.to_vec();
    ev.tau = tau;
    ev.steps = steps;
    Ok(Some(RunOutput::from_bytes(o)?))
}

/// Run a cosmological run file (called by [`crate::runner::run_with`]): writes `out_dir/<name>.h5`, checkpoints in
/// `out_dir/checkpoints/` (resumed from when present, removed at the end).
pub fn run(rf: &RunFile, spec: &CosmologySpec, name: &str, out_dir: &Path, attrs: &[(&str, &str)], opts: &crate::runner::RunOptions, mut log: impl FnMut(&str)) -> Result<(), String> {
    std::fs::create_dir_all(out_dir.join("checkpoints")).map_err(|e| format!("{}: {e}", out_dir.display()))?;
    let path = out_dir.join(format!("{name}.h5"));
    let ck_path = out_dir.join("checkpoints").join(format!("{name}.ckpt"));
    let identity = crate::runner::checkpoint_identities(rf)[0].clone();
    let n = rf.grid.points;
    let mut out = RunOutput::new();
    for (k, v) in attrs {
        out.set_attr(k, v);
    }
    let names: Vec<String> = rf
        .observe
        .iter()
        .enumerate()
        .map(|(i, o)| if rf.observe.iter().filter(|p| p.kind == o.kind).count() > 1 { format!("{}_{}", o.kind, i + 1) } else { o.kind.clone() })
        .collect();
    let nb = n / 2;
    let kcols: Vec<String> = (1..=nb).map(|b| format!("omega_{b}")).collect();
    for (o, nm) in rf.observe.iter().zip(&names) {
        match o.kind.as_str() {
            "constraints" => out.declare(nm, &["t", "H_l2", "M_l2"]),
            "flrw" => out.declare(nm, &["t", "a_V", "H_V", "alpha_V", "rho_V", "a_ref", "H_ref", "rho_ref"]),
            _ => {
                let mut cols = vec!["t", "a_V", "H_V"];
                cols.extend(kcols.iter().map(|c| c.as_str()));
                out.declare(nm, &cols);
                out.declare(&format!("{nm}_at"), &cols);
                let kc: Vec<String> = (1..=nb).map(|b| format!("k_{b}")).collect();
                let kr: Vec<&str> = kc.iter().map(|c| c.as_str()).collect();
                out.declare(&format!("{nm}_k"), &kr);
            }
        }
    }
    let mut ev = initial_state(rf, spec);
    let mut next: Vec<f64> = vec![ev.tau; rf.observe.len()];
    if let Some(saved) = load_checkpoint(&ck_path, &identity, &mut ev, &mut next)? {
        log(&format!("{name}: resuming at step {} (τ = {})", ev.steps, ev.tau));
        out = saved;
    } else {
        let ks: Vec<f64> = (1..=nb).map(|b| 2.0 * std::f64::consts::PI / spec.length * b as f64).collect();
        for (o, nm) in rf.observe.iter().zip(&names) {
            if o.kind == "gw_spectrum" {
                out.push(&format!("{nm}_k"), &ks);
            }
        }
    }
    let mut gpu: Option<Box<dyn CosmoStepper>> = match rf.evolution.device.as_str() {
        "gpu" => {
            let make = opts.cosmology_gpu.ok_or("[evolution] device = \"gpu\": this program has no GPU stepper (use roemer)")?;
            log(&format!("{name}: evolving on the GPU"));
            Some(make(&ev)?)
        }
        _ => None,
    };
    let t_end = rf.evolution.t_end;
    let first = ev.steps;
    let start = std::time::Instant::now();
    let (mut last_write, mut last_ck) = (std::time::Instant::now(), std::time::Instant::now());
    loop {
        let done = ev.tau >= t_end - 1e-12 * t_end.abs().max(1.0);
        let stop_now = opts.stop_after_steps.is_some_and(|k| ev.steps == k && ev.steps > first);
        let ck_due = ev.steps > first && (stop_now || last_ck.elapsed().as_secs_f64() > 60.0 * opts.checkpoint_minutes);
        let obs_due: Vec<bool> = next.iter().map(|t| done || ev.tau >= t - 1e-9 * t.abs().max(1.0)).collect();
        if let Some(g) = gpu.as_mut()
            && (ck_due || obs_due.iter().any(|d| *d))
        {
            g.download_into(&mut ev)?;
        }
        if ck_due && !done {
            save_checkpoint(&ck_path, &identity, &ev, &next, &out)?;
            out.write(&path)?;
            last_ck = std::time::Instant::now();
            if stop_now {
                log(&format!("{name}: stopped at step {} (τ = {}), checkpoint written", ev.steps, ev.tau));
                return Ok(());
            }
        }
        for (i, o) in rf.observe.iter().enumerate() {
            if !obs_due[i] {
                continue;
            }
            let nm = &names[i];
            match o.kind.as_str() {
                "constraints" => {
                    let (h, m) = constraint_norms(&ev);
                    out.push(nm, &[ev.tau, h, m]);
                }
                "flrw" => {
                    let m = gw::volume_measures(&ev);
                    let g = &spec.gauge;
                    out.push(nm, &[ev.tau, m.a_v, m.hubble_v, m.alpha_v, m.rho_v, g.a_ref(ev.tau), g.hubble(ev.tau), g.rho_ref(ev.tau)]);
                }
                _ => {
                    let (s_met, s_at, m) = gw::gr_spectra(&ev);
                    let row = |s: &[gw::SpectrumBin]| -> Vec<f64> { [ev.tau, m.a_v, m.hubble_v].into_iter().chain(s.iter().map(|b| b.omega)).collect() };
                    out.push(nm, &row(&s_met));
                    out.push(&format!("{nm}_at"), &row(&s_at));
                }
            }
            while next[i] <= ev.tau + 1e-9 * ev.tau.abs().max(1.0) {
                next[i] += o.every;
            }
        }
        if done {
            break;
        }
        let dt = ev.time_step(rf.evolution.courant, spec.hubble_courant, t_end);
        match gpu.as_mut() {
            Some(g) => {
                g.step(dt, ev.tau)?;
                ev.tau += dt;
                ev.steps += 1;
            }
            None => ev.step(dt),
        }
        if !ev.tau.is_finite() || (gpu.is_none() && ev.grid.raw().iter().take(COSMO_FIELDS).any(|v| !v.is_finite())) {
            return Err(format!("{name}: the evolution failed at step {} (τ = {})", ev.steps, ev.tau));
        }
        if last_write.elapsed().as_secs() > 300 {
            out.write(&path)?;
            last_write = std::time::Instant::now();
            log(&format!("{name}: step {}, τ = {:.6}, {:.0} s", ev.steps, ev.tau, start.elapsed().as_secs_f64()));
        }
    }
    out.write(&path)?;
    for p in [ck_path.clone(), ck_path.with_extension("ckpt.prev")] {
        let _ = std::fs::remove_file(p);
    }
    log(&format!("{name}: done, {} steps to τ = {} in {:.1} s", ev.steps, ev.tau, start.elapsed().as_secs_f64()));
    Ok(())
}
