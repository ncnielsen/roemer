//! The study's observers (plan items S3, S4 and S5), on runs of refinement boxes (`vacuum_tree`, any matter):
//!
//! - `light_budget`: the energy and angular momentum of the light inside spheres and on the whole grid, and what
//!   has flowed out through each sphere (accumulated at every step, trapezoidal in time) (plan section 7);
//! - `light_centre`: at the centre the energy density, E² − B², the lapse and the proper time (accumulated at every
//!   step), and over all boxes the largest energy density and the smallest lapse (the dispersal rule of section 3);
//! - `trapped`: the direct test for trapped surfaces (the outgoing expansion on spheres about a box's centre);
//! - `em_constraints`: div E and div B in the ball r < 12 against |E|/σ (item S4: at most 10⁻²), each point on the
//!   finest box that holds its stencil;
//! - `negative_lapse`: at every step, a lapse below zero outside every horizon ends the run with a message (S5).
//!
//! Each keeps what it accumulates in the run's checkpoints, so a resumed run gives the same rows bit for bit; on the
//! GPU the per-step work reads the boxes the loop copies back at every step ([`Need::All`]).

use crate::pulse::{summary_of, LightPulseData};
use crate::tree::{ball_weight, box_for, integrate, light_at, values_at, Light};
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::run::registry::{BuiltObserver, KeySpec, KeyType, ObserverArgs};
use numerical_relativity::run::{Need, ObserveCx, Observer, Restore, SystemView};
use numerical_relativity::analysis::sphere::SphereQuadrature;
use numerical_relativity::spacetime::z4c::Z_ALPHA;
use rayon::prelude::*;

fn tree<'a>(cx: &ObserveCx<'a>) -> Result<&'a RefinedTree, String> {
    match cx.view {
        SystemView::Tree(v) => Ok(&v.r),
        _ => Err("observes refinement boxes (vacuum_tree runs) only".into()),
    }
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

/// The `[[observe]]` keys as numbers, with defaults.
fn num(a: &ObserverArgs, k: &str, d: f64) -> f64 {
    a.spec.number(k).unwrap_or(d)
}
fn vec3(a: &ObserverArgs, k: &str) -> [f64; 3] {
    a.spec.keys.get(k).and_then(|v| v.as_array()).map_or([0.0; 3], |v| std::array::from_fn(|i| v[i].as_float().or(v[i].as_integer().map(|x| x as f64)).unwrap_or(0.0)))
}
/// `level` (1 = the coarsest, as the built-in observers count) as an index from 0.
fn level(a: &ObserverArgs) -> Result<Option<usize>, String> {
    match a.spec.integer("level") {
        None => Ok(None),
        Some(0) => Err("level counts from 1 (the coarsest)".into()),
        Some(l) if l > a.rf.grid.levels => Err(format!("level = {l}: the run has {} levels", a.rf.grid.levels)),
        Some(l) => Ok(Some(l - 1)),
    }
}

/// The light pulse of the run, if its initial data are one.
fn pulse_of<'a>(a: &ObserverArgs<'a>) -> Option<&'a LightPulseData> {
    a.initial_data.and_then(|d| d.as_any()).and_then(|x| x.downcast_ref::<LightPulseData>())
}

/// The horizons the run's `horizon` observers have found (their last radius and centre), kept by the observer
/// itself so that a resumed run uses the same ones (the loop's shared values are not in checkpoints).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Horizons(pub Vec<(f64, [f64; 3])>);

impl Horizons {
    /// Take over the horizons found so far.
    pub fn update(&mut self, cx: &ObserveCx) {
        let found: Vec<(f64, [f64; 3])> = cx.shared.horizon_r.iter().zip(&cx.shared.horizon_centre).filter(|(r, _)| **r > 0.0).map(|(r, c)| (*r, *c)).collect();
        if !found.is_empty() {
            self.0 = found;
        }
    }
    /// Whether `x` lies within `margin` times a horizon's mean radius of its centre.
    pub fn inside(&self, x: [f64; 3], margin: f64) -> bool {
        self.0.iter().any(|(r, c)| dist(x, *c) < margin * r)
    }
    fn encode(&self) -> Vec<f64> {
        let mut v = vec![self.0.len() as f64];
        for (r, c) in &self.0 {
            v.extend([*r, c[0], c[1], c[2]]);
        }
        v
    }
    /// Read from the front of `v`; returns the values used.
    fn decode(v: &[f64]) -> Result<(Self, usize), String> {
        let k = *v.first().ok_or("no horizons")? as usize;
        if v.len() < 1 + 4 * k {
            return Err("the horizons' state is too short".into());
        }
        Ok((Self((0..k).map(|i| (v[1 + 4 * i], [v[2 + 4 * i], v[3 + 4 * i], v[4 + 4 * i]])).collect()), 1 + 4 * k))
    }
}

/// The attribute `light_pulse`: the pulse's flat energy and angular momentum and what its solves gave.
fn note_pulse(cx: &mut ObserveCx, pulse: &Option<crate::pulse::LightPulse>) {
    let Some(p) = pulse else { return };
    if cx.out.attr("light_pulse").is_some() {
        return;
    }
    let (u, j) = p.packet.energy_and_spin();
    let mut s = format!("U = {u:.6}, J = {j:.6} (flat)");
    if let Some(m) = summary_of(p) {
        s += &format!("; M = {:.6} (fine solve)", m.mass);
        if let Some(mc) = m.mass_coarse {
            s += &format!(", {mc:.6} (coarse solve)");
        }
        s += &format!("; J by the surface integral {:.6}; {} iterations", m.spin_surface, m.iterations);
    }
    cx.out.set_attr("light_pulse", &s);
}

// --------------------------------------------------------------------------------------------------------------
// light_budget

pub const BUDGET_KEYS: &[KeySpec] = &[
    KeySpec { name: "radii", ty: KeyType::Numbers, doc: "the spheres (default [6, 10, 12])" },
    KeySpec { name: "n_theta", ty: KeyType::Integer, doc: "Gauss–Legendre points in θ on each sphere (2·n_theta in φ; default 16)" },
    KeySpec { name: "centre", ty: KeyType::Vec3, doc: "the spheres' centre and the axis of J_z (default [0, 0, 0])" },
    KeySpec { name: "level", ty: KeyType::Integer, doc: "sample the spheres on this level (1 = coarsest; default: each point on the finest box that holds it)" },
    KeySpec { name: "excise", ty: KeyType::Bool, doc: "leave out the inside of the horizons found (default true)" },
];

/// The light's budget.
pub struct Budget {
    radii: Vec<f64>,
    spheres: Vec<SphereQuadrature>,
    centre: [f64; 3],
    level: Option<usize>,
    excise: bool,
    /// Per sphere: the energy and J that have flowed out, and the last step's flux.
    out: Vec<[f64; 2]>,
    last: Option<Vec<[f64; 2]>>,
    horizons: Horizons,
    pulse: Option<crate::pulse::LightPulse>,
}

impl Budget {
    pub fn columns(radii: &[f64]) -> Vec<String> {
        let mut c = vec!["t".to_string(), "E_total".into(), "J_total".into()];
        for r in radii {
            c.extend([format!("E_in_{r}"), format!("J_in_{r}"), format!("E_out_{r}"), format!("J_out_{r}")]);
        }
        c
    }

    /// The outward fluxes of energy and J through each sphere now.
    fn fluxes(&self, r: &RefinedTree) -> Result<Vec<[f64; 2]>, String> {
        self.spheres
            .iter()
            .map(|q| {
                let mut f = [0.0; 2];
                for node in &q.nodes {
                    let x = [self.centre[0] + node.x[0], self.centre[1] + node.x[1], self.centre[2] + node.x[2]];
                    let n = node.x.map(|v| v / q.radius);
                    let (l, _) = light_at(r, x, self.level).map_err(|e| format!("sphere r = {}: {e}", q.radius))?;
                    let w = node.weight * q.radius * q.radius;
                    f[0] += w * l.energy_flux(n);
                    f[1] += w * l.spin_flux(x, self.centre, n);
                }
                Ok(f)
            })
            .collect()
    }
}

impl Observer for Budget {
    fn needs(&self) -> Need {
        Need::All
    }
    fn has_every_step(&self) -> bool {
        true
    }
    fn every_step(&mut self, cx: &mut ObserveCx) -> Result<(), String> {
        let f = self.fluxes(tree(cx)?)?;
        if let Some(last) = &self.last {
            for ((o, a), b) in self.out.iter_mut().zip(last).zip(&f) {
                for k in 0..2 {
                    o[k] += 0.5 * cx.dt * (a[k] + b[k]);
                }
            }
        }
        self.last = Some(f);
        Ok(())
    }
    fn observe(&mut self, cx: &mut ObserveCx) -> Result<Option<Vec<f64>>, String> {
        note_pulse(cx, &self.pulse);
        self.horizons.update(cx);
        let r = tree(cx)?;
        let (c, radii, excise, hz) = (self.centre, &self.radii, self.excise, &self.horizons);
        let k = 2 + 2 * radii.len();
        let sums = integrate(r, k, &|x, h, l: &Light| {
            if excise && hz.inside(x, 1.0) {
                return vec![0.0; k];
            }
            let (e, j) = (l.energy_density(), l.spin_density(x, c));
            let d = dist(x, c);
            let mut v = vec![e, j];
            for &rad in radii {
                let w = ball_weight(d, rad, h);
                v.extend([w * e, w * j]);
            }
            v
        });
        let mut row = vec![cx.t, sums[0], sums[1]];
        for (i, o) in self.out.iter().enumerate() {
            row.extend([sums[2 + 2 * i], sums[3 + 2 * i], o[0], o[1]]);
        }
        Ok(Some(row))
    }
    fn save(&self) -> Vec<f64> {
        let mut v = vec![self.out.len() as f64, f64::from(u8::from(self.last.is_some()))];
        for (i, o) in self.out.iter().enumerate() {
            let l = self.last.as_ref().map_or([0.0; 2], |l| l[i]);
            v.extend([o[0], o[1], l[0], l[1]]);
        }
        v.extend(self.horizons.encode());
        v
    }
    fn restore(&mut self, v: &[f64], _mode: Restore) -> Result<(), String> {
        let k = self.radii.len();
        if v.len() < 2 + 4 * k || v[0] as usize != k {
            return Err(format!("light_budget: the checkpoint's state is for {} spheres, the run file has {k}", v.first().copied().unwrap_or(0.0)));
        }
        let have_last = v[1] != 0.0;
        self.out = (0..k).map(|i| [v[2 + 4 * i], v[3 + 4 * i]]).collect();
        self.last = have_last.then(|| (0..k).map(|i| [v[4 + 4 * i], v[5 + 4 * i]]).collect());
        self.horizons = Horizons::decode(&v[2 + 4 * k..])?.0;
        Ok(())
    }
}

pub fn build_budget(a: &ObserverArgs) -> Result<BuiltObserver, String> {
    let radii: Vec<f64> = match a.spec.keys.get("radii").and_then(|v| v.as_array()) {
        Some(v) => v.iter().filter_map(|x| x.as_float().or(x.as_integer().map(|i| i as f64))).collect(),
        None => vec![6.0, 10.0, 12.0],
    };
    if radii.is_empty() || radii.iter().any(|r| !(*r > 0.0)) {
        return Err("radii: one or more positive radii".into());
    }
    let n_theta = a.spec.integer("n_theta").unwrap_or(16);
    if n_theta < 2 {
        return Err("n_theta: at least 2".into());
    }
    let spheres = radii.iter().map(|&r| SphereQuadrature::new(r, n_theta)).collect();
    let b = Budget {
        spheres,
        centre: vec3(a, "centre"),
        level: level(a)?,
        excise: a.spec.keys.get("excise").and_then(|v| v.as_bool()).unwrap_or(true),
        out: vec![[0.0; 2]; radii.len()],
        last: None,
        horizons: Horizons::default(),
        pulse: pulse_of(a).map(|p| p.pulse.clone()),
        radii,
    };
    Ok(BuiltObserver { columns: Budget::columns(&b.radii), observer: Box::new(b) })
}

// --------------------------------------------------------------------------------------------------------------
// light_centre

pub const CENTRE_KEYS: &[KeySpec] = &[KeySpec { name: "centre", ty: KeyType::Vec3, doc: "the point (default [0, 0, 0])" }];

pub const CENTRE_COLUMNS: [&str; 7] = ["t", "rho_centre", "e2_minus_b2", "alpha_centre", "proper_time", "rho_max", "alpha_min"];

/// The centre and the extremes.
pub struct Centre {
    centre: [f64; 3],
    /// ∫ α dt at the centre so far, and the last step's α.
    tau: f64,
    last: Option<f64>,
    pulse: Option<crate::pulse::LightPulse>,
}

impl Observer for Centre {
    fn needs(&self) -> Need {
        Need::All
    }
    fn has_every_step(&self) -> bool {
        true
    }
    fn every_step(&mut self, cx: &mut ObserveCx) -> Result<(), String> {
        let (l, _) = light_at(tree(cx)?, self.centre, None)?;
        if let Some(a) = self.last {
            self.tau += 0.5 * cx.dt * (a + l.alpha);
        }
        self.last = Some(l.alpha);
        Ok(())
    }
    fn observe(&mut self, cx: &mut ObserveCx) -> Result<Option<Vec<f64>>, String> {
        note_pulse(cx, &self.pulse);
        let r = tree(cx)?;
        let (l, _) = light_at(r, self.centre, None)?;
        let (mut rho_max, mut alpha_min) = (0.0f64, f64::INFINITY);
        for node in r.levels.iter().flatten() {
            let n = node.grid.n();
            let (rm, am) = (0..n * n * n)
                .into_par_iter()
                .map(|p| {
                    let v = values_at(node, p);
                    (Light::from_values(&v).rho, v[7])
                })
                .reduce(|| (0.0, f64::INFINITY), |a, b| (a.0.max(b.0), a.1.min(b.1)));
            rho_max = rho_max.max(rm);
            alpha_min = alpha_min.min(am);
        }
        Ok(Some(vec![cx.t, l.rho, l.e2_minus_b2, l.alpha, self.tau, rho_max, alpha_min]))
    }
    fn save(&self) -> Vec<f64> {
        vec![self.tau, f64::from(u8::from(self.last.is_some())), self.last.unwrap_or(0.0)]
    }
    fn restore(&mut self, v: &[f64], _mode: Restore) -> Result<(), String> {
        if v.len() < 3 {
            return Err("light_centre: the checkpoint's state is too short".into());
        }
        self.tau = v[0];
        self.last = (v[1] != 0.0).then_some(v[2]);
        Ok(())
    }
}

pub fn build_centre(a: &ObserverArgs) -> Result<BuiltObserver, String> {
    Ok(BuiltObserver {
        columns: CENTRE_COLUMNS.map(String::from).to_vec(),
        observer: Box::new(Centre { centre: vec3(a, "centre"), tau: 0.0, last: None, pulse: pulse_of(a).map(|p| p.pulse.clone()) }),
    })
}

// --------------------------------------------------------------------------------------------------------------
// trapped

pub const TRAPPED_KEYS: &[KeySpec] = &[
    KeySpec { name: "level", ty: KeyType::Integer, doc: "the box's level (1 = coarsest; default the finest)" },
    KeySpec { name: "q", ty: KeyType::Number, doc: "the spheroids ρ² = x² + y² + (z/q)² (default 1: spheres)" },
    KeySpec { name: "rho_max", ty: KeyType::Number, doc: "the largest ρ (default 0.8 of the box's half-width)" },
];

pub const TRAPPED_COLUMNS: [&str; 5] = ["t", "level", "r_trapped", "r_mean_negative", "theta_mean_min"];

/// The direct test on the box at the centre of a level.
pub struct Trapped {
    level: Option<usize>,
    q: f64,
    rho_max: Option<f64>,
}

impl Observer for Trapped {
    fn observe(&mut self, cx: &mut ObserveCx) -> Result<Option<Vec<f64>>, String> {
        let r = tree(cx)?;
        let l = self.level.unwrap_or(r.levels.len() - 1).min(r.levels.len() - 1);
        let node = &r.levels[l][0];
        let rho_max = self.rho_max.unwrap_or(0.8 * node.half_width()).min(0.95 * node.half_width());
        let shells = crate::trapped::expansion(&node.grid, self.q, rho_max);
        let trapped = shells.iter().filter(|b| b.1 < 0.0).map(|b| b.0).fold(0.0, f64::max);
        let mean_neg = shells.iter().filter(|b| b.2 < 0.0).map(|b| b.0).fold(0.0, f64::max);
        let min_mean = shells.iter().map(|b| b.2).fold(f64::INFINITY, f64::min);
        Ok(Some(vec![cx.t, (l + 1) as f64, trapped, mean_neg, min_mean]))
    }
}

pub fn build_trapped(a: &ObserverArgs) -> Result<BuiltObserver, String> {
    let q = num(a, "q", 1.0);
    if !(q > 0.0) {
        return Err(format!("q = {q}: use q > 0"));
    }
    Ok(BuiltObserver { columns: TRAPPED_COLUMNS.map(String::from).to_vec(), observer: Box::new(Trapped { level: level(a)?, q, rho_max: a.spec.number("rho_max") }) })
}

// --------------------------------------------------------------------------------------------------------------
// em_constraints

pub const EM_KEYS: &[KeySpec] = &[
    KeySpec { name: "radius", ty: KeyType::Number, doc: "the ball (default 12)" },
    KeySpec { name: "centre", ty: KeyType::Vec3, doc: "its centre (default [0, 0, 0])" },
    KeySpec { name: "sigma", ty: KeyType::Number, doc: "the length σ of the measure (default: the light pulse's)" },
    KeySpec { name: "limit", ty: KeyType::Number, doc: "the largest divergence allowed, relative to |E|/σ (default 1e-2)" },
    KeySpec { name: "stop", ty: KeyType::Bool, doc: "end the run when the limit is exceeded (default false: the first excess is recorded)" },
];

pub const EM_COLUMNS: [&str; 8] = ["t", "div_e_rms", "div_e_max", "div_b_rms", "div_b_max", "e_max", "relative", "level"];

/// div E and div B in a ball, each point measured once, on the finest box that holds its stencil (the Author's
/// decision of 18 Dec 2026: a coarser box's own stencil error where a finer box resolves the field is not a
/// constraint violation).
pub struct EmWatch {
    radius: f64,
    centre: [f64; 3],
    sigma: f64,
    limit: f64,
    stop: bool,
    /// The first time the limit was exceeded.
    exceeded: Option<(f64, f64)>,
    stop_now: Option<String>,
}

impl EmWatch {
    /// The measure on `r`: the constraints over the ball, each point on the finest box that measures it, and the
    /// coarsest level with points counted. A box measures its points at least two of its spacings inside its faces
    /// (the divergence's stencil); a point a finer box measures is left out on the coarser ones (as the volume
    /// integrals of [`crate::tree::integrate`] leave out what a finer box covers, here with the stencil's margin, so
    /// that the finer box's two outer layers are measured on its parent).
    pub fn measure(r: &RefinedTree, centre: [f64; 3], radius: f64) -> (numerical_relativity::fields::maxwell::EmConstraints, usize) {
        use numerical_relativity::fields::maxwell::{em_constraints_where, EmConstraints};
        let mut all = EmConstraints::default();
        let (mut se, mut sb) = (0.0, 0.0);
        let mut l0 = None;
        for l in 0..r.levels.len() {
            // the regions the finer boxes measure: centre, and half-width less their stencil's two spacings
            let finer: Vec<([f64; 3], f64, f64)> = r.levels[l + 1..].iter().flatten().map(|c| (c.origin, c.half_width() - 2.0 * c.grid.h(), 1e-6 * c.grid.h())).collect();
            for n in &r.levels[l] {
                let local = std::array::from_fn(|a| centre[a] - n.origin[a]);
                let o = n.origin;
                let keep = |x: [f64; 3]| !finer.iter().any(|(c, w, tol)| (0..3).all(|a| (x[a] + o[a] - c[a]).abs() <= w + tol));
                let c = em_constraints_where(&n.grid, local, radius, &keep);
                if c.points == 0 {
                    continue;
                }
                l0.get_or_insert(l);
                let k = c.points as f64;
                se += k * c.div_e_rms * c.div_e_rms;
                sb += k * c.div_b_rms * c.div_b_rms;
                all.points += c.points;
                all.div_e_max = all.div_e_max.max(c.div_e_max);
                all.div_b_max = all.div_b_max.max(c.div_b_max);
                all.e_max = all.e_max.max(c.e_max);
                all.b_max = all.b_max.max(c.b_max);
            }
        }
        if all.points > 0 {
            all.div_e_rms = (se / all.points as f64).sqrt();
            all.div_b_rms = (sb / all.points as f64).sqrt();
        }
        (all, l0.unwrap_or(0))
    }
}

impl Observer for EmWatch {
    fn observe(&mut self, cx: &mut ObserveCx) -> Result<Option<Vec<f64>>, String> {
        let (c, l0) = Self::measure(tree(cx)?, self.centre, self.radius);
        let rel = c.relative_to(self.sigma);
        if rel > self.limit && self.exceeded.is_none() {
            self.exceeded = Some((cx.t, rel));
            let why = format!("max(|div E|, |div B|) = {rel:.3e} |E|/σ in r < {} exceeds the limit {:e} at t = {}", self.radius, self.limit, cx.t);
            cx.out.set_attr(cx.series, &why);
            if self.stop {
                self.stop_now = Some(why);
            }
        }
        Ok(Some(vec![cx.t, c.div_e_rms, c.div_e_max, c.div_b_rms, c.div_b_max, c.e_max, rel, (l0 + 1) as f64]))
    }
    fn stop_request(&mut self) -> Option<String> {
        self.stop_now.take()
    }
    fn save(&self) -> Vec<f64> {
        match self.exceeded {
            None => vec![0.0, 0.0, 0.0],
            Some((t, r)) => vec![1.0, t, r],
        }
    }
    fn restore(&mut self, v: &[f64], _mode: Restore) -> Result<(), String> {
        if v.len() < 3 {
            return Err("em_constraints: the checkpoint's state is too short".into());
        }
        self.exceeded = (v[0] != 0.0).then_some((v[1], v[2]));
        Ok(())
    }
}

pub fn build_em(a: &ObserverArgs) -> Result<BuiltObserver, String> {
    let sigma = match (a.spec.number("sigma"), pulse_of(a)) {
        (Some(s), _) => s,
        (None, Some(p)) => p.pulse.packet.sigma,
        (None, None) => return Err("sigma: the pulse's length (the initial data are not a light_pulse)".into()),
    };
    let (radius, limit) = (num(a, "radius", 12.0), num(a, "limit", 1e-2));
    if !(sigma > 0.0 && radius > 0.0 && limit > 0.0) {
        return Err(format!("sigma = {sigma}, radius = {radius}, limit = {limit}: all must be positive"));
    }
    let w = EmWatch { radius, centre: vec3(a, "centre"), sigma, limit, stop: a.spec.keys.get("stop").and_then(|v| v.as_bool()).unwrap_or(false), exceeded: None, stop_now: None };
    Ok(BuiltObserver { columns: EM_COLUMNS.map(String::from).to_vec(), observer: Box::new(w) })
}

// --------------------------------------------------------------------------------------------------------------
// negative_lapse

pub const LAPSE_KEYS: &[KeySpec] = &[
    KeySpec { name: "below", ty: KeyType::Number, doc: "the lapse that counts as collapsed through zero (default 0)" },
    KeySpec { name: "margin", ty: KeyType::Number, doc: "a point within margin × a horizon's mean radius of its centre is inside it (default 1)" },
    KeySpec { name: "centre", ty: KeyType::Vec3, doc: "the centre of the direct test for trapped spheres (default [0, 0, 0])" },
];

pub const LAPSE_COLUMNS: [&str; 3] = ["t", "alpha_min", "alpha_min_outside"];

/// The stop condition of item S5.
pub struct NegativeLapse {
    below: f64,
    margin: f64,
    centre: [f64; 3],
    horizons: Horizons,
    stop_now: Option<String>,
    /// The last check: the smallest lapse, and the smallest outside the known horizons.
    last: (f64, f64),
}

impl NegativeLapse {
    /// Check the boxes: the points with α < `below` outside the known horizons and not enclosed by a trapped
    /// sphere of the direct test. Returns the smallest lapse, the smallest outside the horizons, and the reason to
    /// stop, if any.
    pub fn check(&self, r: &RefinedTree) -> (f64, f64, Option<String>) {
        let (mut alpha_min, mut alpha_out) = (f64::INFINITY, f64::INFINITY);
        // (α, x, level) of the farthest point below the limit outside the horizons, and its distance from the centre
        let mut worst: Option<(f64, [f64; 3], usize)> = None;
        let mut far = 0.0f64;
        for (l, level) in r.levels.iter().enumerate() {
            for node in level {
                let (n, h, o) = (node.grid.n(), node.grid.h(), node.origin);
                let st = crate::tree::stride(node);
                let raw = node.grid.raw();
                let coord = |i: usize| (i as f64 - 0.5 * (n as f64 - 1.0)) * h;
                // per x-slab: the smallest lapse, the smallest outside the horizons, the points below the limit
                // outside them (collected in order, so the result does not depend on the threads)
                let parts: Vec<(f64, f64, Vec<(f64, [f64; 3])>)> = (0..n)
                    .into_par_iter()
                    .map(|ix| {
                        let (mut m, mut mo, mut low) = (f64::INFINITY, f64::INFINITY, Vec::new());
                        for p in ix * n * n..(ix + 1) * n * n {
                            let a = raw[p * st + Z_ALPHA];
                            m = m.min(a);
                            let x = [coord(ix) + o[0], coord((p / n) % n) + o[1], coord(p % n) + o[2]];
                            if self.horizons.inside(x, self.margin) {
                                continue;
                            }
                            mo = mo.min(a);
                            if a < self.below {
                                low.push((a, x));
                            }
                        }
                        (m, mo, low)
                    })
                    .collect();
                for (m, mo, low) in parts {
                    alpha_min = alpha_min.min(m);
                    alpha_out = alpha_out.min(mo);
                    for (a, x) in low {
                        let d = dist(x, self.centre);
                        if worst.is_none() || d > far {
                            far = d;
                            worst = Some((a, x, l));
                        }
                    }
                }
            }
        }
        let Some((a, x, l)) = worst else { return (alpha_min, alpha_out, None) };
        // the direct test: a trapped sphere about the centre (a shell of points, all with Θ < 0, at a radius ≥ the
        // farthest such point) that encloses every such point
        if let Some((bl, bi)) = box_for(r, [self.centre[0] + far, self.centre[1], self.centre[2]], None) {
            let node = &r.levels[bl][bi];
            let rho_max = (far + 3.0 * node.grid.h()).min(0.95 * node.half_width());
            if dist(node.origin, self.centre) < 1e-9 && rho_max > far {
                let shells = crate::trapped::expansion(&node.grid, 1.0, rho_max);
                if shells.iter().any(|s| s.0 >= far && s.1 < 0.0) {
                    return (alpha_min, alpha_out, None);
                }
            }
        }
        let why = format!(
            "the lapse is {a:.6} < {} at ({:.4}, {:.4}, {:.4}) (level {}, the farthest such point from the centre), outside every horizon found{} and no trapped sphere about the centre encloses it",
            self.below,
            x[0],
            x[1],
            x[2],
            l + 1,
            if self.horizons.0.is_empty() { " (none yet)".to_string() } else { format!(" (mean radii {:?})", self.horizons.0.iter().map(|h| h.0).collect::<Vec<_>>()) }
        );
        (alpha_min, alpha_out, Some(why))
    }
}

impl Observer for NegativeLapse {
    fn needs(&self) -> Need {
        Need::All
    }
    fn has_every_step(&self) -> bool {
        true
    }
    /// The check runs at every step, after the observers before it in the run file (so a horizon found at this step
    /// counts); a row at its times.
    fn at_step(&mut self, next: &mut f64, every: f64, cx: &mut ObserveCx) -> Result<bool, String> {
        self.horizons.update(cx);
        let (amin, aout, why) = self.check(tree(cx)?);
        self.last = (amin, aout);
        if why.is_some() {
            self.stop_now = why;
        }
        if cx.t + 1e-9 < *next {
            return Ok(false);
        }
        *next += every;
        cx.out.push(cx.series, &[cx.t, amin, aout]);
        Ok(true)
    }
    fn observe(&mut self, cx: &mut ObserveCx) -> Result<Option<Vec<f64>>, String> {
        Ok(Some(vec![cx.t, self.last.0, self.last.1]))
    }
    fn stop_request(&mut self) -> Option<String> {
        self.stop_now.take()
    }
    fn save(&self) -> Vec<f64> {
        self.horizons.encode()
    }
    fn restore(&mut self, v: &[f64], _mode: Restore) -> Result<(), String> {
        self.horizons = Horizons::decode(v)?.0;
        Ok(())
    }
}

pub fn build_lapse(a: &ObserverArgs) -> Result<BuiltObserver, String> {
    let margin = num(a, "margin", 1.0);
    if !(margin > 0.0) {
        return Err(format!("margin = {margin}: use a positive factor"));
    }
    let o = NegativeLapse { below: num(a, "below", 0.0), margin, centre: vec3(a, "centre"), horizons: Horizons::default(), stop_now: None, last: (f64::NAN, f64::NAN) };
    Ok(BuiltObserver { columns: LAPSE_COLUMNS.map(String::from).to_vec(), observer: Box::new(o) })
}
