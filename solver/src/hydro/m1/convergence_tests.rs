//! Convergence of the M1 transport on problems with known answers (D30; convergence audit of 19 Dec 2026, gap 8):
//!
//! - the homogeneous sphere (Smit, van den Horn & Bludman 2000, the test of Radice et al. 2022 sec. 4.5, Weih et al.
//!   2020 and Foucart's M1 papers): radius 1, η = κ_a = κ (B = 1), no scattering, in 3D at Δx = 0.2, 0.1, 0.05 to
//!   steady state, with κ = 10 (their value) and κ = 2. The exact solution of the *transport* equation, E/B = ½ ∫ (1 − e^{−κ_a s(r, μ)}) dμ, is not the
//!   M1 system's solution (the closure is approximate, most visibly outside the sphere), so the order is measured as
//!   self-convergence on the nested cell-centred grids; the error against the exact solution is reported inside the
//!   sphere at κ = 10, where the radiation is nearly isotropic and the closure nearly exact. Expected ≈ 1: the source
//!   jumps at the sphere's surface. The radiation leaves the sphere from a layer of thickness 1/κ, which the grids must
//!   resolve for the order to show: at κ = 10 (0.1) Δx = 0.2 and 0.1 do not, and the self-convergence order is 0.70
//!   (0.57 with the boundary moving with Δx, as these tests first had it); at κ = 2 (0.5) it is 0.92.
//! - a free-streaming pulse in vacuum: E a Gaussian, F = E n, which the M1 equations advect exactly at the speed of
//!   light (χ = 1, P = E n n); against the exact solution in L1, along a grid axis at N = 64 … 512 and oblique, n =
//!   (1, 1, 0)/√2, at N = 64, 128 in 2D. Expected 2 asymptotically; the scheme's limiter takes the first-order flux at
//!   the extremum, so the measured order approaches 2 slowly (1.5 at 3–6 cells per width, 1.8 at 25–50).
//!
//! `cargo test --release -p numerical-relativity --lib m1::convergence_tests -- --nocapture`

use super::tests::flat_metric;
use super::*;

/// A box of cells in flat space, centred on the origin, the fluid at rest (a copy of `tests::Slab`, without its
/// helpers this file does not use).
struct Box3 {
    dims: [usize; 3],
    h: f64,
    metric: Vec<Metric>,
    vel: Vec<[f64; 3]>,
    rad: Vec<Rad>,
    chi: Vec<[f64; NS]>,
}

impl Box3 {
    fn new(dims: [usize; 3], h: f64) -> Self {
        let n = dims[0] * dims[1] * dims[2];
        Self { dims, h, metric: vec![flat_metric(); n], vel: vec![[0.0; 3]; n], rad: vec![[0.0; NR]; n], chi: vec![[1.0 / 3.0; NS]; n] }
    }
    fn len(&self) -> usize {
        self.dims[0] * self.dims[1] * self.dims[2]
    }
    fn coords(&self, p: usize) -> [usize; 3] {
        [p / (self.dims[1] * self.dims[2]), (p / self.dims[2]) % self.dims[1], p % self.dims[2]]
    }
    fn x(&self, p: usize) -> [f64; 3] {
        let c = self.coords(p);
        std::array::from_fn(|a| (c[a] as f64 + 0.5 - 0.5 * self.dims[a] as f64) * self.h)
    }
    fn cells(&self) -> Cells<'_> {
        Cells { dims: self.dims, h: self.h, ghost: 2, metric: &self.metric, vel: &self.vel }
    }
    /// `steps` steps of `dt` with the coefficients `coef(x)`, outflow boundaries.
    fn run(&mut self, prm: &[f64], coef: &(dyn Fn([f64; 3]) -> Coef + Sync), dt: f64, steps: usize) -> usize {
        let co: Vec<Coef> = (0..self.len()).map(|p| coef(self.x(p))).collect();
        let mut fallbacks = 0;
        for _ in 0..steps {
            let (mut rad, mut chi) = (std::mem::take(&mut self.rad), std::mem::take(&mut self.chi));
            let g = self.cells();
            let mut f = |u: &mut [Rad], _frac: f64| outflow(&g, u);
            fallbacks += step(prm, &g, &mut rad, &mut chi, &|p, _, _, _| co[p], None, dt, &mut f).fallbacks;
            self.rad = rad;
            self.chi = chi;
        }
        fallbacks
    }
}

/// η, κ_a of species 0 (energy and number), no scattering.
fn emitter(k: f64) -> Coef {
    let mut c = [0.0; NCOEF];
    c[K_ETA] = k;
    c[K_KA] = k;
    c[K_ETA0] = k;
    c[K_KA0] = k;
    c
}

/// The exact transport solution of the homogeneous sphere (radius 1, κ_a = η = k), E/B at radius r.
fn sphere_exact(k: f64, r: f64) -> f64 {
    let n = 4000;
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
    sum / n as f64
}

/// The homogeneous sphere, η = κ_a = `k`, at spacing h, to t = 4 (steady), CFL 0.25 (a whole number of steps at every h
/// used). The evolved box is [−2.2, 2.2]³ at every spacing, with the two ghost layers outside it, so that the outflow
/// boundary stays in place.
fn sphere(h: f64, k: f64) -> Box3 {
    let prm = plain_params(ClosureKind::Minerbo);
    let n = (4.4 / h).round() as usize + 4;
    let mut s = Box3::new([n, n, n], h);
    let dt = 0.25 * h;
    // η and κ_a times the fraction of the cell inside the sphere (B = η/κ_a = 1 stays): a cell counted inside when
    // its centre is would make the discrete sphere's volume jump with the spacing and the error erratic
    s.run(&prm, &|x| inside_fraction(x, h).map_or([0.0; NCOEF], emitter_scaled(k)), dt, (4.0 / dt).round() as usize);
    s
}

/// The fraction of the cell of centre `x` and side `h` inside the unit sphere (8³ samples), None when 0.
fn inside_fraction(x: [f64; 3], h: f64) -> Option<f64> {
    let m = 8;
    let mut inside = 0;
    for i in 0..m {
        for j in 0..m {
            for l in 0..m {
                let y = [i, j, l].map(|q| (q as f64 + 0.5) / m as f64 - 0.5);
                let p: f64 = (0..3).map(|a| (x[a] + y[a] * h).powi(2)).sum();
                inside += (p < 1.0) as usize;
            }
        }
    }
    (inside > 0).then(|| inside as f64 / (m * m * m) as f64)
}

fn emitter_scaled(k: f64) -> impl Fn(f64) -> Coef {
    move |f| emitter(k * f)
}

/// The fine box's E restricted to the coarse box's evolved cells (the average of the 2 × 2 × 2 fine cells in each; 0 in
/// its ghost cells); the evolved cells nest because both span [−2.2, 2.2].
fn restrict(fine: &Box3, coarse: &Box3) -> Vec<f64> {
    let [_, ny, nz] = fine.dims;
    (0..coarse.len())
        .map(|p| {
            if !coarse.cells().active(p) {
                return 0.0;
            }
            let c = coarse.coords(p).map(|i| i - 1); // 2 (i − 2) + 2 = 2 (i − 1)
            let mut s = 0.0;
            for d in 0..8 {
                let f = [2 * c[0] + (d & 1), 2 * c[1] + ((d >> 1) & 1), 2 * c[2] + ((d >> 2) & 1)];
                s += fine.rad[(f[0] * ny + f[1]) * nz + f[2]][1];
            }
            s / 8.0
        })
        .collect()
}

/// The L1 norm (per volume) over the coarse box's active cells with r < r_max of E_coarse − R(E_fine).
fn self_difference(coarse: &Box3, fine: &Box3, r_max: f64) -> f64 {
    let rf = restrict(fine, coarse);
    let g = coarse.cells();
    let (mut sum, mut vol) = (0.0, 0.0);
    for p in 0..coarse.len() {
        let x = coarse.x(p);
        if !g.active(p) || (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt() > r_max {
            continue;
        }
        sum += (coarse.rad[p][1] - rf[p]).abs();
        vol += 1.0;
    }
    sum / vol
}

/// The L1 error (per volume) against the exact transport solution over the active cells with r in [r_min, r_max].
fn exact_error(s: &Box3, r_min: f64, r_max: f64) -> f64 {
    let g = s.cells();
    let (mut sum, mut vol) = (0.0, 0.0);
    for p in 0..s.len() {
        let x = s.x(p);
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        if !g.active(p) || r < r_min || r > r_max {
            continue;
        }
        sum += (s.rad[p][1] - sphere_exact(10.0, r)).abs();
        vol += 1.0;
    }
    sum / vol
}

/// The self-convergence order of the sphere on three nested grids (L1, r < 2), and the grids.
fn sphere_self_order(hs: [f64; 3], k: f64) -> (f64, Vec<Box3>) {
    let t = std::time::Instant::now();
    let b: Vec<Box3> = hs.iter().map(|&h| sphere(h, k)).collect();
    let (d01, d12) = (self_difference(&b[0], &b[1], 2.0), self_difference(&b[1], &b[2], 2.0));
    let order = (d01 / d12).log2();
    println!("homogeneous sphere, kappa = {k}, dx = {hs:?}: self-convergence |E_h - E_h/2| (L1, r < 2) {d01:.3e} -> {d12:.3e}, order {order:.2} (expected ~1 once dx resolves 1/kappa); {:.1} s", t.elapsed().as_secs_f64());
    (order, b)
}

/// The homogeneous sphere at Δx = 0.2, 0.1 (under a minute on 4 threads): the error against the exact solution
/// inside the sphere (r < 0.8) falls at first order.
#[test]
fn homogeneous_sphere_converges_at_first_order() {
    let t = std::time::Instant::now();
    let b: Vec<Box3> = [0.2, 0.1].iter().map(|&h| sphere(h, 10.0)).collect();
    let inside: Vec<f64> = b.iter().map(|s| exact_error(s, 0.0, 0.8)).collect();
    let outside: Vec<f64> = b.iter().map(|s| exact_error(s, 1.2, 2.0)).collect();
    let order = (inside[0] / inside[1]).log2();
    println!(
        "homogeneous sphere, dx = 0.2/0.1: error vs the exact transport solution for r < 0.8 {:.3e} -> {:.3e} (order {order:.2}, expected ~1); for 1.2 < r < 2 {:.3e} -> {:.3e}; {:.1} s",
        inside[0], inside[1], outside[0], outside[1], t.elapsed().as_secs_f64()
    );
    assert!(order > 0.8, "order of the error inside the sphere {order:.2}");
}

/// The homogeneous sphere at Δx = 0.2, 0.1, 0.05 (a few minutes on 8 threads): first-order self-convergence at κ = 2,
/// where every grid resolves the surface layer; at κ = 10 the error against the exact solution inside the sphere at first
/// order or better (the self-convergence order there, not asymptotic on these grids, is printed).
#[test]
#[ignore = "several minutes on 8 threads; run with --ignored"]
fn homogeneous_sphere_converges_at_first_order_on_three_grids() {
    let hs = [0.2, 0.1, 0.05];
    let (so, _) = sphere_self_order(hs, 2.0);
    let (_, b) = sphere_self_order(hs, 10.0);
    let inside: Vec<f64> = b.iter().map(|s| exact_error(s, 0.0, 0.8)).collect();
    let eo = [(inside[0] / inside[1]).log2(), (inside[1] / inside[2]).log2()];
    println!("kappa = 10, error vs the exact transport solution for r < 0.8: {:.3e}, {:.3e}, {:.3e}, orders {eo:.2?}", inside[0], inside[1], inside[2]);
    assert!(so > 0.8 && so < 1.3, "self-convergence order {so:.2} at kappa = 2");
    assert!(eo.iter().all(|&o| o > 0.8), "orders of the error inside the sphere {eo:.2?}");
}

/// A free-streaming pulse at N cells across [−1, 1] along x (and along y for an oblique `dir`; one active cell along
/// z), CFL 0.4, to t = 0.4: a Gaussian of width σ = 0.2 from 0.2 behind the origin along `dir`, so that it stays 4σ
/// from the outflow boundaries (whose ghost cells admit no radiation, unlike the exact solution); the L1 error of E
/// against the exact solution E₀(x − n t), relative to the L1 norm of E.
fn pulse_error(n: usize, dir: [f64; 3]) -> f64 {
    let prm = plain_params(ClosureKind::Minerbo);
    let h = 2.0 / n as f64;
    let oblique = dir[1] != 0.0;
    let mut s = Box3::new([n + 4, if oblique { n + 4 } else { 5 }, 5], h);
    let sigma = 0.2;
    let x0 = [-0.2 * dir[0], -0.2 * dir[1]];
    let e0 = move |x: [f64; 3], t: f64| {
        let (dx, dy) = (x[0] - x0[0] - dir[0] * t, if oblique { x[1] - x0[1] - dir[1] * t } else { 0.0 });
        (-(dx * dx + dy * dy) / (sigma * sigma)).exp()
    };
    for p in 0..s.len() {
        let e = e0(s.x(p), 0.0);
        s.rad[p][0] = e;
        s.rad[p][1] = e;
        s.rad[p][2] = e * dir[0];
        s.rad[p][3] = e * dir[1];
    }
    let dt = 0.4 * h;
    let steps = (0.4 / dt).round() as usize;
    let fb = s.run(&prm, &|_| [0.0; NCOEF], dt, steps);
    assert_eq!(fb, 0, "fallbacks in vacuum");
    let t = steps as f64 * dt;
    let g = s.cells();
    let (mut err, mut norm) = (0.0, 0.0);
    for p in 0..s.len() {
        if g.active(p) {
            let ex = e0(s.x(p), t);
            err += (s.rad[p][1] - ex).abs();
            norm += ex;
        }
    }
    err / norm
}

fn orders(e: &[f64]) -> Vec<f64> {
    e.windows(2).map(|w| (w[0] / w[1]).log2()).collect()
}

/// The free-streaming pulse along a grid axis, N = 64 … 512 (seconds): the order rises towards 2 as the pulse is
/// resolved. The scheme (R22 eqs. 24–30) blends the central flux with the dissipative one by a minmod-type
/// limiter, which takes the first-order flux at the extremum, so the L1 order approaches 2 slowly: 1.5 at 3–6
/// cells per σ, 1.8 at 25–50 (measured 19 Dec 2026). Asserted: the finest order > 1.7.
#[test]
fn free_streaming_pulse_converges_towards_second_order() {
    let ns = [64, 128, 256, 512];
    let e: Vec<f64> = ns.iter().map(|&n| pulse_error(n, [1.0, 0.0, 0.0])).collect();
    let o = orders(&e);
    println!("free-streaming pulse along x, sigma = 0.2, t = 0.4, N = {ns:?} ({:?} cells per sigma): relative L1 error {:?}, orders {:?} (expected -> 2)", ns.map(|n| n as f64 * 0.1), e.iter().map(|v| format!("{v:.3e}")).collect::<Vec<_>>(), o.iter().map(|v| format!("{v:.2}")).collect::<Vec<_>>());
    assert!(o[2] > 1.7, "order {:.2} at N = 256/512", o[2]);
}

/// The oblique free-streaming pulse, n = (1, 1, 0)/√2, N = 64, 128 in 2D (about 20 s): the multi-dimensional fluxes
/// at the order the axis-aligned pulse shows at the same resolution (6–13 cells per σ: 1.5), asserted > 1.4.
#[test]
fn oblique_free_streaming_pulse_converges() {
    let r = std::f64::consts::FRAC_1_SQRT_2;
    let ns = [64, 128];
    let e: Vec<f64> = ns.iter().map(|&n| pulse_error(n, [r, r, 0.0])).collect();
    let ex: Vec<f64> = ns.iter().map(|&n| pulse_error(n, [1.0, 0.0, 0.0])).collect();
    let (o, ox) = (orders(&e)[0], orders(&ex)[0]);
    println!("oblique free-streaming pulse, n = (1, 1, 0)/sqrt 2, sigma = 0.2, t = 0.4, N = 64/128: relative L1 error {:.3e} -> {:.3e}, order {o:.2} (along x at the same N: {ox:.2}; expected -> 2)", e[0], e[1]);
    assert!(o > 1.4, "order {o:.2}");
}
