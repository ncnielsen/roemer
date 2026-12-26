// P1b: (1) the damped-wave gauge on a homogeneous slice relaxes the lapse to 1 and the shift to 0 at the rates of Lindblom & Szilagyi 2009
// (own derivation: K = 0, C = 0: dN/dt = mu_L N^2 ln(1/N), d beta^i/dt = -mu_S N beta^i); (2) the module's own tests of that gauge on a copy
// of equations.rs with the sign of the whole gauge flipped.
#[allow(dead_code, clippy::all)] mod orig;
#[allow(dead_code, clippy::all)] mod mutant;
mod t_orig {
#![allow(dead_code)]
use numerical_relativity::spacetime::gh::data::{self, GaugeWave, KerrSchild, Spacetime, DELTA};
use crate::orig::{self as equations, GhDerivs, GhParams, G, H, NF, Q, SYM3};
fn d6<const N: usize>(f: impl Fn(f64) -> [f64; N]) -> [f64; N] {
    let (m3, m2, m1, p1, p2, p3) = (f(-3.0 * DELTA), f(-2.0 * DELTA), f(-DELTA), f(DELTA), f(2.0 * DELTA), f(3.0 * DELTA));
    std::array::from_fn(|k| (-m3[k] + 9.0 * m2[k] - 45.0 * m1[k] + 45.0 * p1[k] - 9.0 * p2[k] + p3[k]) / (60.0 * DELTA))
}

fn shift(x: [f64; 3], i: usize, s: f64) -> [f64; 3] {
    let mut y = x;
    y[i] += s;
    y
}

/// The fields and their spatial derivatives of a function of (t, x) giving the NF fields.
fn analytic(f: &(dyn Fn(f64, [f64; 3]) -> [f64; NF] + Sync), t: f64, x: [f64; 3]) -> ([f64; NF], GhDerivs) {
    let u = f(t, x);
    let mut d = GhDerivs::default();
    for i in 0..3 {
        let du = d6(|s| f(t, shift(x, i, s)));
        for c in 0..10 {
            d.dg[i][c] = du[G + c];
            d.dq[i][c] = du[Q + c];
        }
        for c in 0..4 {
            d.dh[i][c] = du[H + c];
        }
        for j in i..3 {
            let dd = d6(|s| {
                let y = shift(x, j, s);
                let du = d6(|r| f(t, shift(y, i, r)));
                du
            });
            for c in 0..10 {
                d.ddg[SYM3[i][j]][c] = dd[G + c];
            }
        }
    }
    (u, d)
}

/// ∂_t Q from the equations against ∂_t² g of the exact solution; returns the largest difference.
fn residual(st: &dyn Spacetime, p: &GhParams, t: f64, x: [f64; 3], source: &(dyn Fn(f64, [f64; 3]) -> [f64; 4] + Sync)) -> f64 {
    let f = |t: f64, x: [f64; 3]| {
        let mut u = data::fields(st, t, x);
        let hs = source(t, x);
        u[H..H + 4].copy_from_slice(&hs);
        u
    };
    let (u, d) = analytic(&f, t, x);
    let r = equations::rhs_point(&u, &d, p);
    let gtt = d6(|s| d6(|r| st.metric(t + s + r, x)));
    let mut worst = 0.0f64;
    for c in 0..10 {
        worst = worst.max((r[Q + c] - gtt[c]).abs());
        assert_eq!(r[G + c], u[Q + c]);
    }
    worst
}


pub fn kerr_schild_solves_the_equations() {
    let cases = [KerrSchild::schwarzschild(1.0), KerrSchild { mass: 1.0, spin: 0.6, position: [0.0; 3], velocity: [0.0; 3] }, KerrSchild { mass: 1.0, spin: 0.0, position: [0.3, -0.2, 0.1], velocity: [0.3, 0.1, -0.2] }];
    for ks in cases {
        for x in [[3.0, 1.0, -0.5], [1.2, 0.4, 0.7], [0.5, -1.1, 0.9]] {
            for gamma0 in [0.0, 1.0] {
                let p = GhParams { gamma0, velocity: ks.velocity, ..GhParams::default() };
                let src = |t: f64, x: [f64; 3]| {
                    let u = data::fields(&ks, t, x);
                    [u[H], u[H + 1], u[H + 2], u[H + 3]]
                };
                let e = residual(&ks, &p, 0.0, x, &src);
                assert!(e < 1e-7, "{ks:?} at {x:?}, γ₀ {gamma0}: residual {e:e}");
            }
        }
    }
}


pub fn gauge_wave_solves_the_equations_with_and_without_the_damped_wave_gauge() {
    let gw = GaugeWave { amplitude: 0.1 };
    let zero = |_: f64, _: [f64; 3]| [0.0; 4];
    for x in [[0.13, 0.0, 0.0], [0.61, 0.2, -0.3]] {
        let e = residual(&gw, &GhParams { gamma0: 0.7, ..GhParams::default() }, 0.3, x, &zero);
        assert!(e < 1e-8, "harmonic: {e:e}");
        let p = GhParams { gamma0: 0.7, mu_l: 0.4, mu_s: 0.3, exponent: 0.5, velocity: [1.0, 0.0, 0.0] };
        let f_of = |t: f64, x: [f64; 3]| {
            let mut u = data::fields(&gw, t, x);
            u[H..H + 4].fill(0.0);
            equations::gauge_source_at(&u, &GhDerivs { dg: std::array::from_fn(|i| d6(|s| gw.metric(t, shift(x, i, s)))), ..GhDerivs::default() }, &GhParams { velocity: [0.0; 3], ..p })
        };
        let stored = |t: f64, x: [f64; 3]| {
            let f = f_of(t, x);
            [-f[0], -f[1], -f[2], -f[3]]
        };
        let e = residual(&gw, &p, 0.3, x, &stored);
        assert!(e < 1e-7, "damped-wave gauge: {e:e}");
    }
    // the same for a boosted black hole (no symmetry), stored source −Γ − F advected with its velocity
    let ks = KerrSchild { mass: 1.0, spin: 0.4, position: [0.0; 3], velocity: [0.2, -0.1, 0.05] };
    let p = GhParams { gamma0: 0.5, mu_l: 0.3, mu_s: 0.6, exponent: 0.5, velocity: ks.velocity };
    let f_of = |t: f64, x: [f64; 3]| {
        let u0 = data::fields(&ks, t, x);
        let mut u = u0;
        u[H..H + 4].fill(0.0);
        let f = equations::gauge_source_at(&u, &GhDerivs { dg: std::array::from_fn(|i| d6(|s| ks.metric(t, shift(x, i, s)))), ..GhDerivs::default() }, &GhParams { velocity: [0.0; 3], ..p });
        [u0[H] - f[0], u0[H + 1] - f[1], u0[H + 2] - f[2], u0[H + 3] - f[3]]
    };
    for x in [[2.5, 0.7, -1.0], [1.3, -0.4, 0.6]] {
        let e = residual(&ks, &p, 0.2, x, &f_of);
        assert!(e < 1e-6, "boosted Kerr, damped-wave gauge: {e:e}");
    }
}


}
mod t_mutant {
#![allow(dead_code)]
use numerical_relativity::spacetime::gh::data::{self, GaugeWave, KerrSchild, Spacetime, DELTA};
use crate::mutant::{self as equations, GhDerivs, GhParams, G, H, NF, Q, SYM3};
fn d6<const N: usize>(f: impl Fn(f64) -> [f64; N]) -> [f64; N] {
    let (m3, m2, m1, p1, p2, p3) = (f(-3.0 * DELTA), f(-2.0 * DELTA), f(-DELTA), f(DELTA), f(2.0 * DELTA), f(3.0 * DELTA));
    std::array::from_fn(|k| (-m3[k] + 9.0 * m2[k] - 45.0 * m1[k] + 45.0 * p1[k] - 9.0 * p2[k] + p3[k]) / (60.0 * DELTA))
}

fn shift(x: [f64; 3], i: usize, s: f64) -> [f64; 3] {
    let mut y = x;
    y[i] += s;
    y
}

/// The fields and their spatial derivatives of a function of (t, x) giving the NF fields.
fn analytic(f: &(dyn Fn(f64, [f64; 3]) -> [f64; NF] + Sync), t: f64, x: [f64; 3]) -> ([f64; NF], GhDerivs) {
    let u = f(t, x);
    let mut d = GhDerivs::default();
    for i in 0..3 {
        let du = d6(|s| f(t, shift(x, i, s)));
        for c in 0..10 {
            d.dg[i][c] = du[G + c];
            d.dq[i][c] = du[Q + c];
        }
        for c in 0..4 {
            d.dh[i][c] = du[H + c];
        }
        for j in i..3 {
            let dd = d6(|s| {
                let y = shift(x, j, s);
                let du = d6(|r| f(t, shift(y, i, r)));
                du
            });
            for c in 0..10 {
                d.ddg[SYM3[i][j]][c] = dd[G + c];
            }
        }
    }
    (u, d)
}

/// ∂_t Q from the equations against ∂_t² g of the exact solution; returns the largest difference.
fn residual(st: &dyn Spacetime, p: &GhParams, t: f64, x: [f64; 3], source: &(dyn Fn(f64, [f64; 3]) -> [f64; 4] + Sync)) -> f64 {
    let f = |t: f64, x: [f64; 3]| {
        let mut u = data::fields(st, t, x);
        let hs = source(t, x);
        u[H..H + 4].copy_from_slice(&hs);
        u
    };
    let (u, d) = analytic(&f, t, x);
    let r = equations::rhs_point(&u, &d, p);
    let gtt = d6(|s| d6(|r| st.metric(t + s + r, x)));
    let mut worst = 0.0f64;
    for c in 0..10 {
        worst = worst.max((r[Q + c] - gtt[c]).abs());
        assert_eq!(r[G + c], u[Q + c]);
    }
    worst
}


pub fn kerr_schild_solves_the_equations() {
    let cases = [KerrSchild::schwarzschild(1.0), KerrSchild { mass: 1.0, spin: 0.6, position: [0.0; 3], velocity: [0.0; 3] }, KerrSchild { mass: 1.0, spin: 0.0, position: [0.3, -0.2, 0.1], velocity: [0.3, 0.1, -0.2] }];
    for ks in cases {
        for x in [[3.0, 1.0, -0.5], [1.2, 0.4, 0.7], [0.5, -1.1, 0.9]] {
            for gamma0 in [0.0, 1.0] {
                let p = GhParams { gamma0, velocity: ks.velocity, ..GhParams::default() };
                let src = |t: f64, x: [f64; 3]| {
                    let u = data::fields(&ks, t, x);
                    [u[H], u[H + 1], u[H + 2], u[H + 3]]
                };
                let e = residual(&ks, &p, 0.0, x, &src);
                assert!(e < 1e-7, "{ks:?} at {x:?}, γ₀ {gamma0}: residual {e:e}");
            }
        }
    }
}


pub fn gauge_wave_solves_the_equations_with_and_without_the_damped_wave_gauge() {
    let gw = GaugeWave { amplitude: 0.1 };
    let zero = |_: f64, _: [f64; 3]| [0.0; 4];
    for x in [[0.13, 0.0, 0.0], [0.61, 0.2, -0.3]] {
        let e = residual(&gw, &GhParams { gamma0: 0.7, ..GhParams::default() }, 0.3, x, &zero);
        assert!(e < 1e-8, "harmonic: {e:e}");
        let p = GhParams { gamma0: 0.7, mu_l: 0.4, mu_s: 0.3, exponent: 0.5, velocity: [1.0, 0.0, 0.0] };
        let f_of = |t: f64, x: [f64; 3]| {
            let mut u = data::fields(&gw, t, x);
            u[H..H + 4].fill(0.0);
            equations::gauge_source_at(&u, &GhDerivs { dg: std::array::from_fn(|i| d6(|s| gw.metric(t, shift(x, i, s)))), ..GhDerivs::default() }, &GhParams { velocity: [0.0; 3], ..p })
        };
        let stored = |t: f64, x: [f64; 3]| {
            let f = f_of(t, x);
            [-f[0], -f[1], -f[2], -f[3]]
        };
        let e = residual(&gw, &p, 0.3, x, &stored);
        assert!(e < 1e-7, "damped-wave gauge: {e:e}");
    }
    // the same for a boosted black hole (no symmetry), stored source −Γ − F advected with its velocity
    let ks = KerrSchild { mass: 1.0, spin: 0.4, position: [0.0; 3], velocity: [0.2, -0.1, 0.05] };
    let p = GhParams { gamma0: 0.5, mu_l: 0.3, mu_s: 0.6, exponent: 0.5, velocity: ks.velocity };
    let f_of = |t: f64, x: [f64; 3]| {
        let u0 = data::fields(&ks, t, x);
        let mut u = u0;
        u[H..H + 4].fill(0.0);
        let f = equations::gauge_source_at(&u, &GhDerivs { dg: std::array::from_fn(|i| d6(|s| ks.metric(t, shift(x, i, s)))), ..GhDerivs::default() }, &GhParams { velocity: [0.0; 3], ..p });
        [u0[H] - f[0], u0[H + 1] - f[1], u0[H + 2] - f[2], u0[H + 3] - f[3]]
    };
    for x in [[2.5, 0.7, -1.0], [1.3, -0.4, 0.6]] {
        let e = residual(&ks, &p, 0.2, x, &f_of);
        assert!(e < 1e-6, "boosted Kerr, damped-wave gauge: {e:e}");
    }
}


}

macro_rules! relax { ($m:ident, $l:expr, $n0:expr, $b0:expr, $mul:expr, $mus:expr, $g0:expr, $tt:expr) => {{
    use crate::$m::{self as e, GhDerivs, GhParams};
    let p = GhParams { gamma0: $g0, mu_l: $mul, mu_s: $mus, exponent: 0.5, velocity: [0.0; 3] };
    let d = GhDerivs::default();
    let psi = e::metric_from_adm(&[1.0, 0.0, 0.0, 1.0, 0.0, 1.0], &[$b0, 0.0, 0.0], $n0);
    let mut u = [0.0; 24]; u[..10].copy_from_slice(&psi);
    let hh = e::gauge_source_at(&u, &d, &p);
    let mut q = [0.0; 10]; e::solve_gauge_time_derivatives(&psi, &mut q, &d.dg, &hh); u[10..20].copy_from_slice(&q);
    let c0 = e::constraint(&u, &d, &p).iter().fold(0.0f64, |a, v| a.max(v.abs()));
    // the closed-form system by RK4 beside it
    let f = |y: [f64; 2]| [$mul * y[0] * y[0] * (1.0 / y[0]).ln(), -$mus * y[0] * y[1]];
    let mut y = [$n0, $b0]; let dt = 0.005; let n = ($tt / dt) as usize;
    let mut worst = 0.0f64; let mut end = String::new();
    for s in 1..=n {
        let r = |u: &[f64; 24]| e::rhs_point(u, &d, &p); let ad = |u: &[f64; 24], k: &[f64; 24], c: f64| -> [f64; 24] { std::array::from_fn(|i| u[i] + c * k[i]) };
        let k1 = r(&u); let k2 = r(&ad(&u, &k1, dt / 2.0)); let k3 = r(&ad(&u, &k2, dt / 2.0)); let k4 = r(&ad(&u, &k3, dt));
        for i in 0..24 { u[i] += dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]); }
        let g = |y: [f64; 2], k: [f64; 2], c: f64| [y[0] + c * k[0], y[1] + c * k[1]];
        let k1 = f(y); let k2 = f(g(y, k1, dt / 2.0)); let k3 = f(g(y, k2, dt / 2.0)); let k4 = f(g(y, k3, dt));
        for i in 0..2 { y[i] += dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]); }
        if !u.iter().all(|v| v.is_finite()) { end = format!("not finite at t = {}", s as f64 * dt); break; }
        let sp = e::split(&u[..10]); worst = worst.max((sp.alpha - y[0]).abs()).max((sp.beta_up[0] - y[1]).abs());
        if s == n { end = format!("N = {:.6} (own {:.6}), beta = {:+.6} (own {:+.6}), |C| = {:.1e}", sp.alpha, y[0], sp.beta_up[0], y[1], e::constraint(&u, &d, &p).iter().fold(0.0f64, |a, v| a.max(v.abs()))); }
    }
    println!("{}: N0 = {}, beta0 = {}, mu_L = {}, mu_S = {}, gamma0 = {}: |C(0)| = {c0:.1e}; at t = {}: {end}; largest difference {worst:.1e}", $l, $n0, $b0, $mul, $mus, $g0, $tt);
}} }
fn main() {
    relax!(orig, "as shipped", 1.4, 0.2, 0.3, 0.2, 1.0, 20.0);
    relax!(orig, "as shipped", 0.5, -0.1, 0.5, 0.7, 0.0, 20.0);
    relax!(mutant, "sign flipped", 1.4, 0.2, 0.3, 0.2, 1.0, 20.0);
    for (m, a, b) in [("as shipped", t_orig::gauge_wave_solves_the_equations_with_and_without_the_damped_wave_gauge as fn(), t_orig::kerr_schild_solves_the_equations as fn()), ("sign of the damped-wave gauge flipped", t_mutant::gauge_wave_solves_the_equations_with_and_without_the_damped_wave_gauge, t_mutant::kerr_schild_solves_the_equations)] {
        println!("tests.rs:88 on the copy '{m}': {}; tests.rs:67: {}", if std::panic::catch_unwind(a).is_ok() { "PASSES" } else { "fails" }, if std::panic::catch_unwind(b).is_ok() { "PASSES" } else { "fails" });
    }
}
