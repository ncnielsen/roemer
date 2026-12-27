//! Tests of the M1 transport's core (R22 = Radice et al. 2022, arXiv:2111.14858, sec. 4): the closure's limits, the
//! source Jacobian, equilibration, the diffusion limit (static and moving), the optically thin beam through a
//! velocity jump, the shadow of an absorbing cylinder, the homogeneous sphere, and transport without matter.

#![allow(clippy::type_complexity)]

use super::*;

/// Flat space.
pub(crate) fn flat_metric() -> Metric {
    let g = [1.0, 0.0, 0.0, 1.0, 0.0, 1.0];
    Metric { g, gi: g, sqrtg: 1.0, k: [0.0; 6], alpha: 1.0, beta: [0.0; 3], dalpha: [0.0; 3], dbeta: [[0.0; 3]; 3], dg: [[0.0; 6]; 3] }
}

/// A box of cells in flat space, centred on the origin, with the fluid's velocity `vel(x)`.
struct Slab {
    dims: [usize; 3],
    h: f64,
    metric: Vec<Metric>,
    vel: Vec<[f64; 3]>,
    rad: Vec<Rad>,
    chi: Vec<[f64; NS]>,
}

impl Slab {
    fn new(dims: [usize; 3], h: f64, vel: impl Fn([f64; 3]) -> [f64; 3]) -> Self {
        let n = dims[0] * dims[1] * dims[2];
        let mut s = Self { dims, h, metric: vec![flat_metric(); n], vel: vec![[0.0; 3]; n], rad: vec![[0.0; NR]; n], chi: vec![[1.0 / 3.0; NS]; n] };
        for p in 0..n {
            s.vel[p] = vel(s.x(p));
        }
        s
    }
    fn len(&self) -> usize {
        self.dims[0] * self.dims[1] * self.dims[2]
    }
    fn coords(&self, p: usize) -> [usize; 3] {
        [p / (self.dims[1] * self.dims[2]), (p / self.dims[2]) % self.dims[1], p % self.dims[2]]
    }
    /// The centre of cell `p`.
    fn x(&self, p: usize) -> [f64; 3] {
        let c = self.coords(p);
        std::array::from_fn(|a| (c[a] as f64 + 0.5 - 0.5 * self.dims[a] as f64) * self.h)
    }
    fn cells(&self) -> Cells<'_> {
        Cells { dims: self.dims, h: self.h, ghost: 2, metric: &self.metric, vel: &self.vel }
    }
    /// `steps` steps of `dt`, coefficients `coef(x)` (fixed), ghosts by `fill` (outflow when None).
    fn run(&mut self, prm: &[f64], coef: &(dyn Fn([f64; 3]) -> Coef + Sync), dt: f64, steps: usize, fill: Option<&dyn Fn(&Cells, &mut [Rad], [f64; 3], usize)>) -> usize {
        let xs: Vec<[f64; 3]> = (0..self.len()).map(|p| self.x(p)).collect();
        let co: Vec<Coef> = xs.iter().map(|x| coef(*x)).collect();
        let mut fallbacks = 0;
        for _ in 0..steps {
            let (mut rad, mut chi) = (std::mem::take(&mut self.rad), std::mem::take(&mut self.chi));
            let g = self.cells();
            let mut f = |u: &mut [Rad], _frac: f64| {
                outflow(&g, u);
                if let Some(fl) = fill {
                    for p in 0..u.len() {
                        if !g.active(p) {
                            fl(&g, u, xs[p], p);
                        }
                    }
                }
            };
            let r = step(prm, &g, &mut rad, &mut chi, &|p, _, _, _| co[p], None, dt, &mut f);
            fallbacks += r.fallbacks;
            self.rad = rad;
            self.chi = chi;
        }
        fallbacks
    }
    /// E of species 0 along the x axis (the active cells of the middle row).
    fn profile(&self) -> Vec<(f64, f64)> {
        let [nx, ny, nz] = self.dims;
        (2..nx - 2).map(|i| (i * ny + ny / 2) * nz + nz / 2).map(|p| (self.x(p)[0], self.rad[p][1])).collect()
    }
}

/// Only species 0 interacts: η, κ_a, κ_s (and the same for the number).
fn coef1(eta: f64, ka: f64, ks: f64) -> Coef {
    let mut c = [0.0; NCOEF];
    c[K_ETA] = eta;
    c[K_KA] = ka;
    c[K_KS] = ks;
    c[K_ETA0] = eta;
    c[K_KA0] = ka;
    c
}

/// The closure's limits: radiation at rest and isotropic (F = 0) has χ = 1/3; free streaming (|F| = E) χ = 1;
/// trapped radiation in a moving fluid (J = B, H = 0: E = (4W² − 1)B/3, F_i = (4/3)BW²v_i) has ξ = 0 although
/// |F|/E = 4Wv²... ≠ 0 (why R22 computes ξ from the fluid frame), and a beam streaming through a moving fluid χ = 1.
#[test]
fn closure_limits() {
    let m = flat_metric();
    let rest = frame(&m, [0.0; 3]);
    let iso = closure(1.0, &[0.0; 3], &rest, &m, false);
    assert!((iso.chi - 1.0 / 3.0).abs() < 1e-15 && (iso.j - 1.0).abs() < 1e-15, "{iso:?}");
    let beam = closure(1.0, &[0.0, 1.0, 0.0], &rest, &m, false);
    assert!((beam.chi - 1.0).abs() < 1e-12, "{beam:?}");
    // P^yy = E for the beam
    assert!((beam.p[3] - 1.0).abs() < 1e-12);
    let mv = frame(&m, [0.6, 0.0, 0.0]);
    let w2 = mv.w * mv.w;
    let trapped = closure((4.0 * w2 - 1.0) / 3.0, &[4.0 / 3.0 * w2 * 0.6, 0.0, 0.0], &mv, &m, false);
    assert!((trapped.chi - 1.0 / 3.0).abs() < 1e-10 && (trapped.j - 1.0).abs() < 1e-12, "{trapped:?}");
    // a beam along y seen from a fluid moving along x: still free streaming in the fluid frame
    let b2 = closure(1.0, &[0.0, 1.0, 0.0], &mv, &m, false);
    assert!((b2.chi - 1.0).abs() < 1e-10, "{b2:?}");
    // in between: |F|/E = 0.5 at rest gives ξ = 0.5, χ = 1/3 + 0.25 (6 − 1 + 1.5)/15
    let mid = closure(1.0, &[0.5, 0.0, 0.0], &rest, &m, false);
    assert!((mid.chi - (1.0 / 3.0 + 0.25 * 6.5 / 15.0)).abs() < 1e-12, "{mid:?}");
    // a moving fluid and partly free radiation: the root satisfies ξ_c(ξ) = ξ
    let x = closure(1.0, &[0.3, 0.4, -0.2], &frame(&m, [0.3, -0.2, 0.1]), &m, false);
    let xi = ((x.chi - 1.0 / 3.0) * 15.0).max(0.0); // not inverted; check self-consistency instead
    let _ = xi;
    let h2 = x.h[0] * x.h[0] + x.h[1] * x.h[1] + x.h[2] * x.h[2] - x.hn * x.hn;
    let z = h2.sqrt() / x.j;
    assert!((dthin_of(z) - x.dthin).abs() < 1e-12, "ξ = {z}, d_thin {} vs {}", dthin_of(z), x.dthin);
    println!("closure: at rest chi = {:.6} (F = 0), {:.6} (|F| = E), {:.6} (|F|/E = 0.5); trapped radiation moving with v = 0.6: chi = {:.3e} + 1/3", iso.chi, beam.chi, mid.chi, trapped.chi - 1.0 / 3.0);
}

/// The source Jacobian of R22 eqs. 33–48 against centred differences of the sources with d_thin held fixed.
#[test]
fn jacobian_matches_differences() {
    let m = flat_metric();
    let mut worst = 0.0f64;
    for (v, x, dthin) in [([0.0, 0.0, 0.0], [1.0, 0.2, -0.1, 0.3], 0.3), ([0.3, -0.2, 0.1], [1.0, 0.3, 0.4, -0.2], 0.6), ([0.5, 0.0, 0.0], [2.0, 0.5, 0.0, 0.1], 0.0), ([0.1, 0.2, 0.3], [1.0, -0.5, 0.2, 0.6], 1.0)] {
        let fr = frame(&m, v);
        let (eta, ka, ks) = (0.7, 1.3, 2.1);
        let s = |x: [f64; 4]| {
            let f = [x[1], x[2], x[3]];
            let (thin, thick, fv) = limits(x[0], &f, &fr, &m.gi);
            let p: [f64; 6] = std::array::from_fn(|c| dthin * thin[c] + (1.0 - dthin) * thick[c]);
            let (j, h, hn, _) = fluid_frame(x[0], &f, fv, &fr, &m, &p);
            sources(x[0], fv, &Moments { j, h, hn, ..Default::default() }, &fr, 1.0, eta, ka, ks)
        };
        let jm = jacobian(x[0], &[x[1], x[2], x[3]], &fr, &m, dthin, 1.0, ka, ks);
        for l in 0..4 {
            let e = 1e-6;
            let (mut a, mut b) = (x, x);
            a[l] += e;
            b[l] -= e;
            let (sa, sb) = (s(a), s(b));
            for k in 0..4 {
                let fd = (sa[k] - sb[k]) / (2.0 * e);
                worst = worst.max((fd - jm[k][l]).abs());
                assert!((fd - jm[k][l]).abs() < 1e-6 * (1.0 + fd.abs()), "v {v:?}, x {x:?}, d_thin {dthin}: dS{k}/dU{l} = {} (R22) vs {fd} (differences)", jm[k][l]);
            }
        }
    }
    println!("source Jacobian (R22 eqs. 33-48) against centred differences: largest difference {worst:.1e}");
}

/// Equilibration in a homogeneous medium (one cell, no transport): at rest E → B with the backward-Euler factor
/// of the implicit step, E_{n+1} = (E_n + Δt κ_a B)/(1 + Δt κ_a), to round-off, close to B + (E₀ − B)e^{−κ_a t}; in
/// a moving fluid (v = 0.6) to the trapped state J = B, H = 0 (E = (4W² − 1)B/3, F_x = (4/3)BW²v).
#[test]
fn homogeneous_medium_equilibrates() {
    let prm = plain_params(ClosureKind::Minerbo);
    let (ka, b, dt) = (2.0, 1.0, 0.1);
    let mut s = Slab::new([5, 5, 5], 0.1, |_| [0.0; 3]);
    let mut e = 0.0;
    let mut worst = 0.0f64;
    for n in 1..=50 {
        s.run(&prm, &|_| coef1(ka * b, ka, 0.5), dt, 1, None);
        e = (e + dt * ka * b) / (1.0 + dt * ka);
        let got = s.rad[62][1];
        worst = worst.max((got - e).abs());
        let exact = b * (1.0 - (-ka * n as f64 * dt).exp());
        assert!((got - exact).abs() < 0.04, "step {n}: {got} vs {exact}");
    }
    assert!(worst < 1e-14, "{worst}");
    assert!(s.rad[62][2].abs() < 1e-15 && s.rad[62][0] > 0.99);
    // moving: the nonlinear sources bring (E, F) to the trapped state of the moving fluid
    let v = 0.6;
    let mut s = Slab::new([5, 5, 5], 0.1, |_| [v, 0.0, 0.0]);
    // a homogeneous medium: every ghost cell the copy of the one active cell (the outflow boundary would zero the
    // flux pointing into the box)
    let copy = |_: &Cells, u: &mut [Rad], _: [f64; 3], p: usize| u[p] = u[62];
    let fb = s.run(&prm, &|_| coef1(ka * b, ka, 5.0), dt, 200, Some(&copy));
    let w2 = 1.0 / (1.0 - v * v);
    let (ee, fe) = ((4.0 * w2 - 1.0) / 3.0 * b, 4.0 / 3.0 * b * w2 * v);
    let (eg, fg) = (s.rad[62][1], s.rad[62][2]);
    println!("equilibration: at rest E equals the backward-Euler sequence to {worst:.1e}; moving (v = 0.6): E = {eg:.12} (trapped {ee:.12}), F_x = {fg:.12} ({fe:.12}), {fb} fallbacks");
    assert!((eg - ee).abs() < 1e-9 && (fg - fe).abs() < 1e-9);
}

/// Review 4.3 (16 Dec 2026): where Newton fails with the Minerbo closure and with χ = 1/3, the cell must still
/// exchange with the matter, and the failure must be counted apart from the harmless fallback to χ = 1/3. Newton is
/// made to fail (no iterations allowed) in an opaque cell (κ_a Δt = 100) with no radiation and the matter emitting:
/// before, the cell kept its explicit state (E = 0, no exchange) and only the fallback flag was set; now it takes the
/// fluid-frame estimate of R22 sec. 3.2.4 — at rest the backward-Euler value (Δt η)/(1 + Δt κ_a), which the full
/// solve gives too — and reports [`FAILED`].
#[test]
fn a_failed_implicit_solve_still_exchanges_and_is_counted() {
    let mut prm = plain_params(ClosureKind::Minerbo);
    let (ka, b, dt) = (1000.0, 1.0, 0.1);
    let co = coef1(ka * b, ka, 0.5);
    let m = flat_metric();
    let fr = frame(&m, [0.0; 3]);
    let zero = [0.0; NR];
    let (good, _, f0) = update_cell(&prm, &zero, &zero, dt, &co, &fr, &m);
    assert_eq!(f0, 0);
    prm[Q_ITER] = 0.0;
    let (x, delta, flags) = update_cell(&prm, &zero, &zero, dt, &co, &fr, &m);
    let want = dt * ka * b / (1.0 + dt * ka);
    println!("failed implicit solve (kappa_a dt = 100): flags {flags}, E = {:.12} (backward Euler {want:.12}, converged {:.12}), exchange {:.6}", x[1], good[1], delta[1]);
    assert_eq!(flags, FELL_BACK | FAILED);
    assert!((x[1] - want).abs() < 1e-14 && (good[1] - want).abs() < 1e-12, "{} {} {want}", x[1], good[1]);
    assert!(delta[1] > 0.99 * want && exchange_of(&delta)[0] < 0.0);
    // moving (v = 0.6): still close to the trapped state the full solve reaches (the estimate is exact only to
    // leading order in v), and far from no exchange
    let fr = frame(&m, [0.6, 0.0, 0.0]);
    let (good, _, _) = update_cell(&plain_params(ClosureKind::Minerbo), &zero, &zero, dt, &co, &fr, &m);
    let (x, _, flags) = update_cell(&prm, &zero, &zero, dt, &co, &fr, &m);
    println!("moving (v = 0.6): E = {:.6} with the estimate, {:.6} converged", x[1], good[1]);
    assert_eq!(flags, FELL_BACK | FAILED);
    assert!((x[1] / good[1] - 1.0).abs() < 0.2 && x[1] > 0.5 * good[1]);
}

/// The diffusion limit (R22 sec. 4.2 with a Gaussian): a pulse E = e^{−9x²} in a purely scattering medium at rest,
/// κ_s = 10³, CFL 0.625, to t = 10, at Δx = 0.04 and 0.02 (κ_s Δx = 40, 20): the diffusion equation
/// ∂_t E = ∂²_x E/(3κ_s) gives E = (σ₀²/σ²)^½ e^{−x²/2σ²}, σ² = σ₀² + 2t/(3κ_s), σ₀² = 1/18. R22 find first-order
/// convergence (the limiter switches to the low-order flux at the extremum, where A = 1/(κΔx) leaves a numerical
/// diffusion c/(2κ) comparable with the physical 1/(3κ) in a region that shrinks with Δx).
#[test]
fn diffusion_limit() {
    let prm = plain_params(ClosureKind::Minerbo);
    let ks = 1e3;
    let t = 10.0;
    let s2: f64 = 1.0 / 18.0 + 2.0 * t / (3.0 * ks);
    let exact = |x: f64| ((1.0 / 18.0) / s2).sqrt() * (-x * x / (2.0 * s2)).exp();
    let mut errs = Vec::new();
    for (h, n) in [(0.04, 104), (0.02, 204)] {
        let mut s = Slab::new([n, 5, 5], h, |_| [0.0; 3]);
        for p in 0..s.len() {
            let x = s.x(p)[0];
            s.rad[p][1] = (-9.0 * x * x).exp();
            s.rad[p][0] = s.rad[p][1];
        }
        let dt = 0.625 * h;
        let fb = s.run(&prm, &|_| coef1(0.0, 0.0, ks), dt, (t / dt).round() as usize, None);
        let (mut l1, mut n1, mut worst) = (0.0, 0.0, 0.0f64);
        for (x, e) in s.profile() {
            l1 += (e - exact(x)).abs();
            n1 += exact(x);
            worst = worst.max((e - exact(x)).abs());
        }
        let peak = s.profile().iter().map(|p| p.1).fold(0.0, f64::max);
        println!("diffusion limit (kappa_s dx = {:.0}, t = 10): peak {peak:.5} (diffusion equation {:.5}, no diffusion 1), relative L1 error {:.2e}, largest error {worst:.2e}, {fb} fallbacks", ks * h, exact(0.0), l1 / n1);
        errs.push(l1 / n1);
    }
    let order = (errs[0] / errs[1]).log2();
    println!("diffusion limit: convergence order {order:.2} (R22: first order)");
    assert!(errs[1] < 0.012 && order > 0.8);
}

/// The diffusion limit in a moving medium (R22 sec. 4.3): a trapped Gaussian (J = 3E/(4W² − 1), F = (4/3)JW²v)
/// in a scattering medium (κ_s = 10³) moving with v = 0.5, Δx = 0.02, CFL 0.625, to t = 1: the pulse moves with the
/// fluid (its centre of energy at 0.5) and spreads as the diffusion equation in the fluid's frame says.
#[test]
fn diffusion_in_a_moving_medium() {
    let prm = plain_params(ClosureKind::Minerbo);
    let (v, ks, h) = (0.5, 1e3, 0.02);
    let mut s = Slab::new([254, 5, 5], h, |_| [v, 0.0, 0.0]);
    let w2 = 1.0 / (1.0 - v * v);
    let shift = 0.25 * 254.0 * h - 1.0; // the box spans [-2.54, 2.54]; put the pulse at x = 0 near the left
    let _ = shift;
    for p in 0..s.len() {
        let x = s.x(p)[0] + 1.0;
        let e = (-9.0 * x * x).exp();
        let j = 3.0 * e / (4.0 * w2 - 1.0);
        s.rad[p][1] = e;
        s.rad[p][2] = 4.0 / 3.0 * j * w2 * v;
        s.rad[p][0] = j * w2.sqrt();
    }
    let centre = |s: &Slab| {
        let pr = s.profile();
        pr.iter().map(|(x, e)| (x + 1.0) * e).sum::<f64>() / pr.iter().map(|(_, e)| e).sum::<f64>()
    };
    let total = |s: &Slab| s.profile().iter().map(|(_, e)| e * h).sum::<f64>();
    let (c0, e0) = (centre(&s), total(&s));
    let (dt, t) = (0.625 * h, 1.0);
    let fb = s.run(&prm, &|_| coef1(0.0, 0.0, ks), dt, (t / dt).round() as usize, None);
    let (c1, e1) = (centre(&s), total(&s));
    let peak = s.profile().iter().map(|p| p.1).fold(0.0, f64::max);
    println!("diffusion in a moving medium (v = 0.5, kappa_s dx = 20, t = 1): centre of energy moved {:.4} (fluid: 0.5), energy {e0:.5} -> {e1:.5}, peak {peak:.4}, {fb} fallbacks", c1 - c0);
    assert!(((c1 - c0) - 0.5).abs() < 0.02);
}

/// Optically thin advection through a velocity jump (R22 sec. 4.1): E = H(x + ½), F^x = E, a transparent fluid
/// moving with v = 0.87 for x < 0 and −0.87 for x > 0 (relative Lorentz factor 7), Δx = 0.01, CFL 0.5, to t = 1: the
/// front reaches x = 0.5 without oscillations.
#[test]
fn thin_beam_through_a_velocity_jump() {
    let prm = plain_params(ClosureKind::Minerbo);
    let h = 0.01;
    let mut s = Slab::new([204, 5, 5], h, |x| [if x[0] < 0.0 { 0.87 } else { -0.87 }, 0.0, 0.0]);
    for p in 0..s.len() {
        if s.x(p)[0] < -0.5 {
            s.rad[p][1] = 1.0;
            s.rad[p][2] = 1.0;
        }
    }
    let beam = |_: &Cells, u: &mut [Rad], x: [f64; 3], p: usize| {
        if x[0] < -1.0 {
            u[p][1] = 1.0;
            u[p][2] = 1.0;
        }
    };
    let fb = s.run(&prm, &|_| [0.0; NCOEF], 0.5 * h, 200, Some(&beam));
    let pr = s.profile();
    let (lo, hi) = pr.iter().fold((f64::MAX, f64::MIN), |(a, b), p| (a.min(p.1), b.max(p.1)));
    let front = pr.windows(2).find(|w| w[0].1 >= 0.5 && w[1].1 < 0.5).map(|w| w[0].0 + (w[0].1 - 0.5) / (w[0].1 - w[1].1) * (w[1].0 - w[0].0)).unwrap();
    let behind = pr.iter().filter(|p| p.0 < 0.3).map(|p| (p.1 - 1.0).abs()).fold(0.0, f64::max);
    println!("thin beam through the velocity jump (+-0.87 c): front (E = 0.5) at x = {front:.4} (exact 0.5), E in [{lo:.2e}, {hi:.6}], |E - 1| behind the front {behind:.1e}, {fb} fallbacks");
    assert!((front - 0.5).abs() < 0.02 && lo >= 0.0 && hi <= 1.0 + 1e-9 && behind < 1e-3);
}

/// The shadow test (R22 sec. 4.4): a beam (E = F^x = 1) enters from the left and meets a cylinder (radius 1, axis z)
/// with κ_a = 1, no emission, no scattering; Δx = 0.1, CFL 0.4, to t = 6 (steady): behind the cylinder at x = 2 the
/// energy is e^{−2√(1−y²)} for |y| < 1 (the straight rays' attenuation), 1 outside.
#[test]
fn shadow_of_an_absorbing_cylinder() {
    let prm = plain_params(ClosureKind::Minerbo);
    let h = 0.1;
    let mut s = Slab::new([54, 44, 5], h, |_| [0.0; 3]);
    let beam = |_: &Cells, u: &mut [Rad], x: [f64; 3], p: usize| {
        if x[0] < -2.5 {
            u[p][1] = 1.0;
            u[p][2] = 1.0;
        }
    };
    s.run(&prm, &|x| if x[0] * x[0] + x[1] * x[1] < 1.0 { coef1(0.0, 1.0, 0.0) } else { [0.0; NCOEF] }, 0.4 * h, 150, Some(&beam));
    let [nx, ny, nz] = s.dims;
    let i = (0..nx).find(|&i| s.x((i * ny) * nz)[0] > 2.0).unwrap();
    let mut rows = Vec::new();
    for j in 2..ny - 2 {
        let p = (i * ny + j) * nz + nz / 2;
        let y: f64 = s.x(p)[1];
        let exact = if y.abs() < 1.0 { (-2.0 * (1.0 - y * y).sqrt()).exp() } else { 1.0 };
        rows.push((y, s.rad[p][1], exact));
    }
    let centre = rows.iter().min_by(|a, b| a.0.abs().partial_cmp(&b.0.abs()).unwrap()).unwrap();
    let outside = rows.iter().filter(|r| r.0.abs() > 1.6).map(|r| (r.1 - 1.0).abs()).fold(0.0, f64::max);
    let line: Vec<String> = rows.iter().step_by(4).map(|r| format!("y {:+.2}: {:.3} ({:.3})", r.0, r.1, r.2)).collect();
    println!("shadow test at x = {:.2}: {}", s.x((i * ny) * nz)[0], line.join(", "));
    println!("shadow test: E behind the centre {:.3} (straight rays {:.3}), |E - 1| beside the shadow {outside:.1e}", centre.1, centre.2);
    assert!(centre.1 < 0.3 && outside < 0.05);
}

/// The homogeneous sphere (R22 sec. 4.5; Smit et al. 1997): radius 1, η = κ_a = 10 (B = 1), no scattering, in 3D on
/// a box of Δx = 0.1, CFL 0.3 (R22's; 0.4 is unstable in 3D), to t = 4 (steady): E(r) against the exact solution of the transport equation,
/// E/B = ½ ∫ (1 − e^{−κ_a s(r, μ)}) dμ, s the length of the ray through the sphere behind the point.
#[test]
fn homogeneous_sphere() {
    let prm = plain_params(ClosureKind::Minerbo);
    let h = 0.1;
    let mut s = Slab::new([44, 44, 44], h, |_| [0.0; 3]);
    let k = 10.0;
    s.run(&prm, &|x| if x[0] * x[0] + x[1] * x[1] + x[2] * x[2] < 1.0 { coef1(k, k, 0.0) } else { [0.0; NCOEF] }, 0.3 * h, 134, None);
    let exact = |r: f64| {
        let n = 20000;
        let mut sum = 0.0;
        for i in 0..n {
            let mu = -1.0 + (i as f64 + 0.5) * 2.0 / n as f64;
            let d = 1.0 - r * r * (1.0 - mu * mu);
            let len = if r < 1.0 {
                r * mu + d.sqrt()
            } else if d > 0.0 && mu > 0.0 {
                2.0 * d.sqrt()
            } else {
                0.0
            };
            sum += 1.0 - (-k * len).exp();
        }
        0.5 * sum * 2.0 / n as f64
    };
    // shell averages
    let mut bins = vec![(0.0, 0.0); 22];
    for p in 0..s.len() {
        if !s.cells().active(p) {
            continue;
        }
        let x = s.x(p);
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        let b = (r / h).floor() as usize;
        if b < bins.len() {
            bins[b].0 += s.rad[p][1];
            bins[b].1 += 1.0;
        }
    }
    let mut line = Vec::new();
    let mut worst_out = 0.0f64;
    for (b, (sum, n)) in bins.iter().enumerate() {
        if *n == 0.0 {
            continue;
        }
        let r = (b as f64 + 0.5) * h;
        let (e, ex) = (sum / n, exact(r));
        if b % 3 == 0 {
            line.push(format!("r {r:.2}: {e:.4} ({ex:.4})"));
        }
        if (1.2..=2.0).contains(&r) {
            worst_out = worst_out.max((e / ex - 1.0).abs());
        }
    }
    println!("homogeneous sphere, E (exact): {}", line.join(", "));
    println!("homogeneous sphere: largest relative deviation for 1.2 <= r <= 2: {worst_out:.3}");
    let c = s.rad[(22 * 44 + 22) * 44 + 22][1];
    assert!((c - exact(0.05)).abs() < 0.01, "centre {c}");
    assert!(worst_out < 0.3);
}

/// Transport without matter: zero coefficients take the passive path (no Newton), a beam in vacuum moves at the
/// speed of light, and the radiation's integral changes only by what crosses the boundary (here nothing).
#[test]
fn transport_without_matter() {
    let prm = plain_params(ClosureKind::Minerbo);
    let h = 0.02;
    let mut s = Slab::new([104, 5, 5], h, |_| [0.0; 3]);
    for p in 0..s.len() {
        let x = s.x(p)[0] + 0.5;
        let e = (-100.0 * x * x).exp();
        s.rad[p][1] = e;
        s.rad[p][2] = e;
        s.rad[p][0] = e;
    }
    let tot = |s: &Slab| s.profile().iter().map(|p| p.1).sum::<f64>();
    let cen = |s: &Slab| s.profile().iter().map(|p| p.0 * p.1).sum::<f64>() / tot(s);
    let (t0, c0) = (tot(&s), cen(&s));
    let fb = s.run(&prm, &|_| [0.0; NCOEF], 0.5 * h, 50, None);
    let (t1, c1) = (tot(&s), cen(&s));
    println!("beam in vacuum: centre moved {:.5} in t = 0.5 (c = 1), integral {t0:.15} -> {t1:.15}", c1 - c0);
    assert_eq!(fb, 0);
    assert!(((c1 - c0) - 0.5).abs() < 0.01);
    // the Gaussian's tail (e^{-29} at the left edge) leaves through the boundary
    assert!(((t1 - t0) / t0).abs() < 1e-10);
}


// ---------------------------------------------------------------------------------------------------------------
// On the boxes of a FluidTree: the coupling to the fluid, refined grids
// ---------------------------------------------------------------------------------------------------------------

use crate::hydro::fluid3d::Prim5;
use crate::hydro::fluid_tree::FluidTree;
use crate::hydro::neutrinos::tests::{flat_tree, leak_eos, leak_table, pressure};
use crate::spacetime::z4c::Z4cParams;
use crate::hydro::fluid_options::FluidOptions;

/// Hot matter filling a flat box (ρ = 10⁻⁴, about 6 × 10¹³ g/cm³; T = 5 MeV with a hot spot of 10 MeV about the
/// origin; Y_e in β-equilibrium of the composition), on one level (h = 0.1) or two (a box of h = 0.05 at
/// (0.2, 0, 0)); no surface, so the fluid alone is conservative (no atmosphere resets).
fn hot_box(levels: usize, cowling: bool, m1: Option<M1>) -> FluidTree {
    let prim = |x: [f64; 3]| -> Prim5 {
        let r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
        let t = 5.0 + 5.0 * (-r2 / 0.09).exp();
        [1e-4, 0.0, 0.0, 0.0, pressure(1e-4, t)]
    };
    let boxes = if levels == 1 { vec![vec![(33, 0.1, [0.0; 3])]] } else { vec![vec![(33, 0.1, [0.0; 3])], vec![(25, 0.05, [0.2, 0.0, 0.0])]] };
    let mut ft = FluidTree::new(flat_tree(&boxes), FluidOptions::new(leak_eos(), 1e-10), prim, Z4cParams::default(), 0.1, cowling).unwrap();
    ft.set_ye_with(|_, rho, lt| crate::hydro::neutrinos::model_beta_ye(rho, lt.exp())).unwrap();
    let _ = leak_table();
    if let Some(m) = m1 {
        ft.enable_m1(m).unwrap();
    }
    ft
}

/// Conservation to round-off (flat space, Cowling, two levels with refluxing): the energy τ + Σ E, the momentum
/// S_i + Σ F_i and the lepton number D Y_e + N_νe − N_ν̄e of matter and radiation together, summed over the composite
/// grid, plus what the radiation carried out through the outer boundary ([`FluidTree::m1_left`]), stay constant to
/// round-off while the hot matter fills itself with neutrinos (6 coarse steps), from zero radiation and from
/// radiation in equilibrium. The matter's own flow is switched off here (`radiation_only`): the neutrinos' exchange
/// changes the matter in the outermost active cells against its fixed ghost cells, and the fluid's flux through the
/// outer boundary that follows is not counted by the budget; with the flow on, that is shown for the record. The
/// bound, 10⁻¹² of the totals, is the round-off of the sums themselves (some 4 × 10⁴ cells, ~10⁻¹⁸ per sum here).
#[test]
fn coupling_conserves_energy_momentum_and_lepton_number() {
    coupling_conserves(crate::hydro::neutrinos::Leakage::default());
}

fn coupling_conserves(rates: crate::hydro::neutrinos::Leakage) {
    for (initial, frozen) in [(Initial::Zero, true), (Initial::Equilibrium, true), (Initial::Zero, false)] {
        let mut ft = hot_box(2, true, Some(M1 { rates, initial, ..Default::default() }));
        ft.radiation_only = frozen;
        let c0 = ft.conserved_with_radiation();
        for _ in 0..6 {
            ft.step(0.025).unwrap();
        }
        let c1 = ft.conserved_with_radiation();
        let d: [f64; 5] = std::array::from_fn(|k| c1[k] + ft.m1_left[k] - c0[k]);
        let rel = |k: usize, scale: f64| d[k].abs() / scale;
        let e1 = ft.radiation_total(1) + ft.radiation_total(6) + ft.radiation_total(11);
        println!(
            "coupling on two levels ({initial:?} radiation at the start, the matter's flow {}), 6 coarse steps: radiation energy {e1:.6e}, left through the boundary {:.3e}; changes of the totals relative to the energy and lepton number: energy {:.1e}, momentum {:.1e} {:.1e} {:.1e}, lepton number {:.1e} (the energy's change {:.1e} of the radiation's energy); {} fallbacks",
            if frozen { "off" } else { "on" },
            ft.m1_left[0],
            rel(0, c0[0]),
            rel(1, c0[0]),
            rel(2, c0[0]),
            rel(3, c0[0]),
            rel(4, c0[4]),
            d[0].abs() / e1,
            ft.m1_fallbacks
        );
        assert!(e1 > 1e-6 * c0[0], "the matter emitted {e1:e}");
        if frozen {
            assert!(rel(0, c0[0]) < 1e-12 && rel(4, c0[4]) < 1e-12);
            for k in 1..4 {
                assert!(rel(k, c0[0]) < 1e-12);
            }
        }
    }
}

/// Zero rates: with M1 switched on but every process off (no emission, no absorption; scattering on an empty
/// radiation field does nothing), matter coupled to Z4c on two levels evolves exactly as without neutrinos, every
/// value, computationally equivalent, identical to the last bit (the radiation's machinery, ghosts, restriction,
/// refluxing and stress-energy leave the fluid and the spacetime alone).
#[test]
fn m1_with_zero_rates_gives_the_run_without_neutrinos() {
    let off = M1 { rates: crate::hydro::neutrinos::Leakage { beta: false, pair: false, plasmon: false, bremsstrahlung: false, ..Default::default() }, ..Default::default() };
    let (mut a, mut b) = (hot_box(2, false, Some(off)), hot_box(2, false, None));
    for _ in 0..3 {
        a.step(0.025).unwrap();
        b.step(0.025).unwrap();
    }
    let (mut diff, mut total) = (0, 0);
    for (fa, fb) in a.fluids.iter().flatten().zip(b.fluids.iter().flatten()) {
        for (x, y) in fa.u.iter().flatten().chain(&fa.dye).chain(&fa.temp).zip(fb.u.iter().flatten().chain(&fb.dye).chain(&fb.temp)) {
            total += 1;
            diff += (x.to_bits() != y.to_bits()) as usize;
        }
    }
    for (ga, gb) in a.tree.levels.iter().flatten().zip(b.tree.levels.iter().flatten()) {
        for (x, y) in ga.grid.raw().iter().zip(gb.grid.raw()) {
            total += 1;
            diff += (x.to_bits() != y.to_bits()) as usize;
        }
    }
    let rad = a.radiation_total(1).abs() + a.radiation_total(0).abs();
    println!("M1 with zero rates, coupled to Z4c on two levels, 3 coarse steps: {diff} of {total} values differ from the run without neutrinos; radiation {rad:e}");
    assert_eq!(diff, 0);
    assert_eq!(rad, 0.0);
}

/// Transport across a refined box's edge (no matter: atmosphere, so no coefficients): a pulse of mostly streaming
/// radiation (|F| = 0.9 E) crosses the edge of a box of half the spacing; with refluxing the radiation's energy,
/// momentum and number over the composite grid stay constant to round-off, without it they do not. (Few steps: the
/// scheme's stencil, two cells per substep, carries the Gaussian's far tail to the outer boundary at the 10⁻⁸
/// level after some eight steps.)
#[test]
fn transport_across_a_refined_box_conserves_with_refluxing() {
    let mut out = Vec::new();
    for reflux in [true, false] {
        let mut ft = FluidTree::new(flat_tree(&[vec![(33, 0.1, [0.0; 3])], vec![(17, 0.05, [0.4, 0.0, 0.0])]]), FluidOptions::new(leak_eos(), 1e-10), |_| [1e-11, 0.0, 0.0, 0.0, 0.0], Z4cParams::default(), 0.1, true).unwrap();
        ft.reflux = reflux;
        ft.enable_m1(M1::default()).unwrap();
        for f in ft.fluids.iter_mut().flatten() {
            for q in 0..f.u.len() {
                let x = f.centre_of(q);
                let r2 = (x[0] + 0.1) * (x[0] + 0.1) + x[1] * x[1] + x[2] * x[2];
                let e = (-r2 / 0.02).exp();
                f.rad[q][1] = e;
                f.rad[q][2] = 0.9 * e;
                f.rad[q][0] = e;
            }
        }
        for l in (1..ft.fluids.len()).rev() {
            let _ = l;
        }
        let e0 = ft.radiation_total(1);
        let (p0, n0) = (ft.radiation_total(2), ft.radiation_total(0));
        for _ in 0..5 {
            ft.step(0.025).unwrap();
        }
        let (e1, p1, n1) = (ft.radiation_total(1), ft.radiation_total(2), ft.radiation_total(0));
        out.push(((e1 / e0 - 1.0).abs(), (p1 / p0 - 1.0).abs(), (n1 / n0 - 1.0).abs()));
        println!("a radiation pulse through a refined box's edge, 5 coarse steps, refluxing {reflux}: relative change of E {:.1e}, F_x {:.1e}, N {:.1e}", out.last().unwrap().0, out.last().unwrap().1, out.last().unwrap().2);
    }
    assert!(out[0].0 < 1e-13 && out[0].1 < 1e-13 && out[0].2 < 1e-13);
    assert!(out[1].0 > 1e-8);
}





/// Matter at the table's edge of Y_e (the regression test of the LS220 star's surface mode): hot dense matter
/// (ρ = 1.6 × 10⁻⁴, about 10¹⁴ g/cm³, T = 5–10 MeV) at Y_e = 0.01, the synthetic table's lowest, on two levels, the
/// fluid frozen; the radiation from equilibrium, then ν_e's E and N halved (so the matter would emit ν_e and lower its
/// Y_e below the table) and every species given a flux F_x = 0.9 E. The lepton number cannot go to the matter, so
/// ν_e's N changes are limited (θ_N = 0); its energy and momentum exchange are not: after 4 coarse steps the flux in
/// the optically thick cells (κ_as Δx ≥ 20, 2.3, 2.2 for ν_e, ν̄_e, ν_x) is damped (|F|/E 0.002, 0.11, 0.05; bound
/// 0.2) and ν_e's E is back at equilibrium (within 2 %; bound 5 %), while the matter's Y_e stays in the table and the
/// totals are conserved to round-off. (With one θ for all of a cell's changes, as before, the opacities were off
/// there: |F|/E 1.00, 1.00, 0.99 and ν_e's |E/B − 1| up to 0.64 after the 4 steps; in the LS220 star that mode
/// grew at the surface, next to a refined box, until the primitive recovery failed near t ≈ 50.)
#[test]
fn matter_at_the_tables_edge_of_ye_keeps_its_opacities() {
    let prim = |x: [f64; 3]| -> Prim5 {
        let r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
        let t = 5.0 + 5.0 * (-r2 / 0.09).exp();
        [1.6e-4, 0.0, 0.0, 0.0, pressure(1.6e-4, t)]
    };
    let boxes = vec![vec![(33, 0.1, [0.0; 3])], vec![(25, 0.05, [0.2, 0.0, 0.0])]];
    let mut ft = FluidTree::new(flat_tree(&boxes), FluidOptions::new(leak_eos(), 1e-10), prim, Z4cParams::default(), 0.1, true).unwrap();
    let ye_min = 0.01;
    ft.set_ye_with(|_, _, _| ye_min).unwrap();
    ft.radiation_only = true;
    ft.enable_m1(M1 { initial: Initial::Equilibrium, ..Default::default() }).unwrap();
    let prm = ft.m1.as_ref().unwrap().1.clone();
    for f in ft.fluids.iter_mut().flatten() {
        for r in f.rad.iter_mut() {
            r[0] *= 0.5;
            r[1] *= 0.5;
            for s in 0..NS {
                r[s * NV + 2] = 0.9 * r[s * NV + 1];
            }
        }
    }
    let c0 = ft.conserved_with_radiation();
    for _ in 0..4 {
        ft.step(0.025).unwrap();
    }
    let c1 = ft.conserved_with_radiation();
    let (mut worst_f, mut worst_e, mut min_ye, mut min_kh, mut cells) = ([0.0f64; NS], 0.0f64, 1.0f64, [f64::INFINITY; NS], 0);
    for f in ft.fluids.iter().flatten() {
        let crate::hydro::eos::Eos::Tabulated(t) = &f.eos else { unreachable!() };
        let nc = f.nc;
        let g = f.ghost() + 2;
        for q in 0..f.u.len() {
            let c = [q / (nc * nc), (q / nc) % nc, q % nc];
            // the active cells away from the outer boundary's ghosts and the refined box's edge
            if !(0..3).all(|a| c[a] >= g && c[a] < nc - g) {
                continue;
            }
            cells += 1;
            let m = &f.metric[q];
            let comp = t.table.composition_at(f.q[q][0], f.temp[q], f.ye[q]);
            let eq = equilibrium(&prm, f.temp[q], &comp);
            let fr = frame(m, [f.q[q][1], f.q[q][2], f.q[q][3]]);
            let u = &f.rad[q];
            let mo: [Moments; NS] = std::array::from_fn(|s| closure(u[s * NV + 1] / m.sqrtg, &[u[s * NV + 2] / m.sqrtg, u[s * NV + 3] / m.sqrtg, u[s * NV + 4] / m.sqrtg], &fr, m, false));
            let co = coefficients(&prm, f.q[q][0], f.temp[q], f.ye[q], &comp, &number_and_energy(u, &mo, m.sqrtg), 0.0, None);
            for s in 0..NS {
                min_kh[s] = min_kh[s].min((co[s * NK + K_KA] + co[s * NK + K_KS]) * f.h);
                let fm = (u[s * NV + 2].powi(2) + u[s * NV + 3].powi(2) + u[s * NV + 4].powi(2)).sqrt();
                worst_f[s] = worst_f[s].max(fm / u[s * NV + 1]);
            }
            worst_e = worst_e.max((u[1] / m.sqrtg / eq[0][0] - 1.0).abs());
            min_ye = min_ye.min(f.ye[q]);
        }
    }
    let rel = |k: usize| (c1[k] + ft.m1_left[k] - c0[k]).abs() / c0[0].abs();
    println!(
        "matter at Y_e = {ye_min} (the table's edge), two levels, 4 coarse steps over {cells} cells (κ_as Δx ≥ {min_kh:.1?} for ν_e, ν̄_e, ν_x): max |F|/E {:.2e}, {:.2e}, {:.2e}, ν_e max |E/B − 1| {worst_e:.2e}, min Y_e {min_ye}; conservation: energy {:.1e}, momentum {:.1e}, lepton number {:.1e}",
        worst_f[0],
        worst_f[1],
        worst_f[2],
        rel(0),
        rel(1),
        (c1[4] + ft.m1_left[4] - c0[4]).abs() / c0[4].abs()
    );
    for k in 0..NS {
        assert!(min_kh[k] > 2.0, "the test needs optically thick matter: species {k}, κΔx = {}", min_kh[k]);
        assert!(worst_f[k] < 0.2, "species {k}: flux not damped, |F|/E = {}", worst_f[k]);
    }
    assert!(worst_e < 0.05, "ν_e not thermalized: |E/B − 1| = {worst_e}");
    assert!(min_ye >= ye_min * (1.0 - 1e-12), "Y_e left the table: {min_ye}");
    assert!(rel(0) < 1e-12 && rel(1) < 1e-12 && (c1[4] + ft.m1_left[4] - c0[4]).abs() / c0[4].abs() < 1e-12);
}

/// With a real table (`NR_EOS_TABLE=/path/LS220_….h5 cargo test --release -p numerical-relativity --lib
/// m1_hot_star_with_a_real_table -- --ignored --nocapture`): the hot neutron star of the leakage's test (the 1.5 M_☉
/// star of the cold slice, 8 × 10¹⁴ g/cm³, heated to T = 10 MeV above 10¹⁰ g/cm³, Y_e of the cold slice), Cowling, M1
/// from equilibrium radiation, on one level (h = 0.6) and on two (h = 0.6, 0.3), to t = 60 (0.30 ms): the
/// luminosities and mean energies through spheres of radius 10 and 14 (15 and 21 km) against the leakage's at the
/// start. Checks: the runs reach t = 60 (on two levels they failed near t = 50 while the limit of the exchange at the
/// table's edge of Y_e switched the cells' opacities off, see [`matter_at_the_tables_edge_of_ye_keeps_its_opacities`]),
/// finite, positive luminosities. The comparison is reported, not asserted (the guide explains the differences).
#[test]
#[ignore = "needs a stellarcollapse.org table: NR_EOS_TABLE=path"]
fn m1_hot_star_with_a_real_table() {
    use crate::hydro::eos::{Eos, DENSITY_UNIT_CGS};
    use crate::hydro::neutrinos::MEV_ERG;
    use crate::mesh::refinement_tree::RefinedTree;
    use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
    let Ok(path) = std::env::var("NR_EOS_TABLE") else { return };
    let t = crate::hydro::eos::tabulated::load(std::path::Path::new(&path), 0.01).unwrap();
    let eos = Eos::Tabulated(crate::hydro::eos::Tabulated::new(t, 0.01, -1.0));
    let tov = crate::hydro::fluid3d::Tov::solve_eos(&eos, 0.0, 8e14 / DENSITY_UNIT_CGS);
    let build = |levels: usize| {
        let boxes: Vec<Vec<(usize, f64, [f64; 3])>> = if levels == 1 { vec![vec![(41, 0.6, [0.0; 3])]] } else { vec![vec![(41, 0.6, [0.0; 3])], vec![(41, 0.3, [0.0; 3])]] };
        let mut tree = RefinedTree::new(boxes.iter().map(|lv| lv.iter().map(|&(n, h, o)| (Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), o)).collect()).collect()).unwrap();
        tree.fill_from_adm(|x| tov.at(x).0);
        let mut ft = FluidTree::new(tree, FluidOptions::new(eos, 1e-10), |x| tov.at(x).1, Z4cParams::default(), 0.1, true).unwrap();
        let hot = crate::hydro::eos::ln(10.0);
        for f in ft.fluids.iter_mut().flatten() {
            for q in 0..f.u.len() {
                if f.q[q][0] > 1e10 / DENSITY_UNIT_CGS {
                    f.temp[q] = hot;
                }
            }
        }
        ft.set_ye_with(|_, rho, _| t.cold_ye(rho)).unwrap();
        ft
    };
    let mut lk = build(2);
    lk.enable_leakage(crate::hydro::neutrinos::Leakage::default()).unwrap();
    let l = lk.luminosities(false);
    println!(
        "LS220 hot star (M = {:.3}, R = {:.2}): leakage L = {:.3e} {:.3e} {:.3e} erg/s, mean energies {:.2} {:.2} {:.2} MeV",
        tov.mass,
        tov.radius,
        l[0],
        l[1],
        l[2],
        l[0] / l[3] / MEV_ERG,
        l[1] / l[4] / MEV_ERG,
        l[2] / l[5] / MEV_ERG
    );
    for levels in [1, 2] {
        let mut ft = build(levels);
        ft.enable_m1(M1 { initial: Initial::Equilibrium, ..Default::default() }).unwrap();
        let t0 = std::time::Instant::now();
        let mut last = [0.0; 6];
        for step in 1..=400 {
            ft.step(0.15).unwrap();
            if step % 100 == 0 {
                for r in [10.0, 14.0] {
                    let m = ft.m1_luminosities([0.0; 3], r, 16, false);
                    println!(
                        "M1, {levels} level(s), t = {:.1} ({:.0} s): through r = {r}: L = {:.3e} {:.3e} {:.3e} erg/s, mean energies {:.2} {:.2} {:.2} MeV; {} fallbacks",
                        step as f64 * 0.15,
                        t0.elapsed().as_secs_f64(),
                        m[0],
                        m[1],
                        m[2],
                        m[0] / m[3] / MEV_ERG,
                        m[1] / m[4] / MEV_ERG,
                        m[2] / m[5] / MEV_ERG,
                        ft.m1_fallbacks
                    );
                    if r == 10.0 {
                        last = m;
                    }
                }
            }
        }
        for k in 0..3 {
            assert!(last[k] > 0.0 && last[k].is_finite(), "{levels} level(s), species {k}: {}", last[k]);
        }
    }
}


/// Review 4.4 (16 Dec 2026), R22 sec. 3.2.2 ii–iii: matter and trapped neutrinos in weak equilibrium. (1) The solve
/// conserves the cell's lepton fraction and energy (eqs. 90–91) and has the matter's own state as a fixed point when
/// matter and radiation are already in equilibrium. (2) One step far longer than the equilibration time, from hot
/// dense matter out of β-equilibrium and no radiation: the matter's Y_e and T after the exchange land on the weak
/// equilibrium (up to the implicit step's 1/(1 + κ_aΔt)) with the second blackbody, and overshoot it without — the
/// radiation then fills to the blackbody of the matter's initial state and takes too much lepton number and energy.
#[test]
fn trapped_neutrinos_reach_the_weak_equilibrium_in_one_long_step() {
    use crate::hydro::eos::tabulated::Table;
    let table: &Table = leak_table();
    let on = M1::default().params((table.data[crate::hydro::eos::tabulated::H_Z0], table.data[crate::hydro::eos::tabulated::H_ZL]));
    let mut off = on.clone();
    off[Q_WEQ] = 0.0;
    let rho = 1e14 / crate::hydro::eos::DENSITY_UNIT_CGS;
    let (y, ye) = (crate::hydro::eos::ln(10.0), 0.3);
    let none = [[0.0; 2]; NS];
    // (1) conservation, and the fixed point
    let (y2, ye2) = weak_equilibrium(&on, table, rho, y, ye, &none).expect("the weak equilibrium converges");
    let eq2 = equilibrium(&on, y2, &table.composition_at(rho, y2, ye2));
    let dl = ye2 + (eq2[0][1] - eq2[1][1]) / rho - ye;
    let de = (rho * table.eps_at(rho, y2, ye2) + eq2[0][0] + eq2[1][0] + eq2[2][0] - rho * table.eps_at(rho, y, ye)) / (rho * table.eps_at(rho, y, ye));
    let nj2: [[f64; 2]; NS] = std::array::from_fn(|s| [eq2[s][1], eq2[s][0]]);
    let (y3, ye3) = weak_equilibrium(&on, table, rho, y2, ye2, &nj2).unwrap();
    let c2 = table.composition_at(rho, y2, ye2);
    let mu_nu = c2[crate::hydro::eos::tabulated::C_MU_E] - c2[crate::hydro::eos::tabulated::C_MU_N] + c2[crate::hydro::eos::tabulated::C_MU_P];
    println!(
        "weak equilibrium at 1e14 g/cm^3 from T = 10 MeV, Ye = 0.3 and no neutrinos: T = {:.4} MeV, Ye = {ye2:.5}, trapped Y_nue - Y_anue = {:.5}, mu_nue = {mu_nu:.3} MeV; lepton fraction kept to {dl:.1e}, energy to {de:.1e}; from there (radiation at equilibrium) it moves by {:.1e} in ln T, {:.1e} in Ye",
        y2.exp(),
        (eq2[0][1] - eq2[1][1]) / rho,
        (y3 - y2).abs(),
        (ye3 - ye2).abs()
    );
    assert!(dl.abs() < 1e-9 && de.abs() < 1e-8, "{dl:e} {de:e}");
    assert!((y3 - y2).abs() < 1e-8 && (ye3 - ye2).abs() < 1e-9);
    assert!(ye2 < ye - 0.01, "the matter's Ye must drop: {ye2}");
    // (2) one long implicit step at rest, from no radiation; the matter takes what the radiation gained
    let m = flat_metric();
    let fr = frame(&m, [0.0; 3]);
    let zero = [0.0; NR];
    let comp = table.composition_at(rho, y, ye);
    let after = |prm: &[f64], dt: f64| {
        let co = coefficients(prm, rho, y, ye, &comp, &none, dt, Some(table));
        let (_, delta, _) = update_cell(prm, &zero, &zero, dt, &co, &fr, &m);
        let ex = exchange_of(&delta);
        let ye_a = ye + ex[4] / rho;
        let eps_a = table.eps_at(rho, y, ye) + ex[0] / rho;
        (ye_a, table.y_of_eps(rho, eps_a, ye_a), co[K_KA] * dt)
    };
    let dt = 0.2;
    let (ye_on, y_on, kdt) = after(&on, dt);
    let (ye_off, y_off, _) = after(&off, dt);
    println!(
        "one step of kappa_a dt = {kdt:.0}: Ye {ye_on:.5} with the second blackbody, {ye_off:.5} without (weak equilibrium {ye2:.5}); T {:.4} and {:.4} MeV ({:.4})",
        y_on.exp(),
        y_off.exp(),
        y2.exp()
    );
    assert!(kdt > 100.0);
    assert!((ye_on - ye2).abs() < 2.0 / kdt * (ye - ye2) + 1e-6, "{ye_on} vs {ye2}");
    assert!((ye_off - ye2).abs() > 5.0 * (ye_on - ye2).abs(), "without: {ye_off}");
    assert!((y_on - y2).abs() < 0.2 * (y_off - y2).abs() + 1e-6);
    // a long equilibration time (dilute matter, short step): the matter's own blackbody, unchanged bit for bit
    let rho_t = 1e8 / crate::hydro::eos::DENSITY_UNIT_CGS;
    let ct = table.composition_at(rho_t, y, ye);
    assert_eq!(coefficients(&on, rho_t, y, ye, &ct, &none, 1e-6, Some(table)), coefficients(&off, rho_t, y, ye, &ct, &none, 1e-6, Some(table)));
}

/// Both nucleons' final states in the beta processes (`verification/neutrino-blocking/PLAN.md`, criterion 12 and the M1 part of
/// 7): the totals are kept; matter and trapped radiation in weak equilibrium stay there, whichever factors the rates have;
/// ν_e and ν̄_e are emitted at κ_a B; and how much Y_e changes in the hot box, for the record.
#[test]
fn m1_with_both_nucleons_blocked() {
    use crate::hydro::eos::tabulated::{H_Z0, H_ZL};
    use crate::hydro::neutrinos::Leakage;
    let both = Leakage { both_nucleons: true, ..Default::default() };
    coupling_conserves(both);
    let table = leak_table();
    let range = (table.data[H_Z0], table.data[H_ZL]);
    let m = flat_metric();
    let fr = frame(&m, [0.0; 3]);
    let zero = [0.0; NR];
    for rho_cgs in [1e13, 3e13, 1e14] {
        let rho = rho_cgs / crate::hydro::eos::DENSITY_UNIT_CGS;
        let mut absorption = Vec::new();
        for rates in [Leakage::default(), both] {
            let prm = M1 { rates, ..Default::default() }.params(range);
            let (y, ye) = weak_equilibrium(&prm, table, rho, crate::hydro::eos::ln(10.0), 0.3, &[[0.0; 2]; NS]).unwrap();
            let comp = table.composition_at(rho, y, ye);
            let eq = equilibrium(&prm, y, &comp);
            let start = equilibrium_state(&eq, &fr, 1.0);
            let nj: [[f64; 2]; NS] = std::array::from_fn(|s| [eq[s][1], eq[s][0]]);
            for dt in [1e-4, 0.2] {
                let co = coefficients(&prm, rho, y, ye, &comp, &nj, dt, Some(table));
                let (_, delta, _) = update_cell(&prm, &start, &zero, dt, &co, &fr, &m);
                let ex = exchange_of(&delta);
                assert!((ex[4] / rho).abs() < 1e-9 && (ex[0] / (rho * table.eps_at(rho, y, ye))).abs() < 1e-8, "{rho_cgs:e}, dt {dt}: {ex:?}");
                if dt < 0.1 {
                    // (short beside the equilibration time or not, B is here the matter's own to rounding; at the last bit without the second blackbody)
                    let mut plain = prm.clone();
                    plain[Q_WEQ] = 0.0;
                    let co = coefficients(&plain, rho, y, ye, &comp, &nj, dt, Some(table));
                    for s in 0..2 {
                        assert_eq!(co[s * NK + K_ETA].to_bits(), (co[s * NK + K_KA] * eq[s][0]).to_bits());
                        assert_eq!(co[s * NK + K_ETA0].to_bits(), (co[s * NK + K_KA0] * eq[s][1]).to_bits());
                    }
                    absorption.push([co[K_KA], co[NK + K_KA]]);
                }
            }
        }
        println!("M1 at {rho_cgs:.0e} g/cm^3 in weak equilibrium: absorption opacity with both nucleons blocked over that with one: nu_e {:.4}, anti-nu_e {:.4}", absorption[1][0] / absorption[0][0], absorption[1][1] / absorption[0][1]);
    }
    let change = |rates: Leakage| {
        let mut ft = hot_box(2, true, Some(M1 { rates, ..Default::default() }));
        let y0 = ft.total_ye();
        for _ in 0..6 {
            ft.step(0.025).unwrap();
        }
        (ft.total_ye() - y0) / y0
    };
    println!("hot box with M1 from no radiation, to t = 0.15: relative change of the matter's lepton number {:.4e} with one nucleon blocked, {:.4e} with both", change(Leakage::default()), change(both));
}
