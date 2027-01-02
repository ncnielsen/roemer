//! Tests of the GH equations at a point, against spacetimes with known metrics.

use crate::run::runner::RunOptions;
use super::data::{self, GaugeWave, KerrSchild, Spacetime, DELTA};
use super::equations::{self, GhDerivs, GhParams, G, H, NF, Q, SYM3};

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
pub(super) fn residual(st: &dyn Spacetime, p: &GhParams, t: f64, x: [f64; 3], source: &(dyn Fn(f64, [f64; 3]) -> [f64; 4] + Sync)) -> f64 {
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

/// The equations hold for Schwarzschild and Kerr in Kerr–Schild coordinates (stationary: ∂_t Q = 0) with the gauge
/// source −Γ_a, and for a boosted Schwarzschild black hole (∂_t² g ≠ 0), at points outside and inside the horizon;
/// with constraint damping too (C = 0 there, so it changes nothing). The moving hole's source is advected with it.
#[test]
fn kerr_schild_solves_the_equations() {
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

/// The gauge wave (harmonic, H = 0) solves the equations; and with the damped-wave gauge on, a stored source
/// −Γ_a − F_a advected with the wave's velocity (1, 0, 0) gives the same total source and the same ∂_t Q: a check of
/// the chain rule for ∂_c F_a.
#[test]
fn gauge_wave_solves_the_equations_with_and_without_the_damped_wave_gauge() {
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

/// The time derivatives of lapse and shift solved from C_a = 0 (East & Ripley's initial-data step) reproduce the
/// exact ∂_t g_ta of a boosted black hole given its gauge source.
#[test]
fn gauge_time_derivatives_from_the_source() {
    let ks = KerrSchild { mass: 1.0, spin: 0.5, position: [0.1, 0.0, 0.0], velocity: [0.25, 0.1, 0.0] };
    for x in [[2.0, 1.0, 0.5], [-1.5, 2.0, -0.7]] {
        let u = data::fields(&ks, 0.0, x);
        let dg4 = data::metric_derivatives(&ks, 0.0, x);
        let dg = [dg4[1], dg4[2], dg4[3]];
        let mut psi = [0.0; 10];
        psi.copy_from_slice(&u[..10]);
        let mut q = [0.0; 10];
        q.copy_from_slice(&u[10..20]);
        let exact = q;
        for c in [0, 1, 2, 3] {
            q[c] = 123.0;
        }
        equations::solve_gauge_time_derivatives(&psi, &mut q, &dg, &[u[H], u[H + 1], u[H + 2], u[H + 3]]);
        for c in 0..10 {
            assert!((q[c] - exact[c]).abs() < 1e-9, "component {c}: {} vs {}", q[c], exact[c]);
        }
    }
}

/// ADM data from the fields: Schwarzschild in Kerr–Schild coordinates has N = (1 + 2M/r)^(−½), β^i = 2M x^i/(r²(1 + 2M/r))
/// and K = 2M(1 + 3M/r)/(r²(1 + 2M/r)^(3/2)) (the trace; e.g. Cook 2000, Living Rev. Rel. 3, 5, Sec. on Kerr–Schild).
#[test]
fn adm_data_of_kerr_schild() {
    let ks = KerrSchild::schwarzschild(1.0);
    let x = [1.5, -2.0, 1.0];
    let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2] as f64).sqrt();
    let u = data::fields(&ks, 0.0, x);
    let dg4 = data::metric_derivatives(&ks, 0.0, x);
    let d = GhDerivs { dg: [dg4[1], dg4[2], dg4[3]], ..GhDerivs::default() };
    let (g, k, alpha, beta) = equations::adm(&u, &d);
    let f = 1.0 + 2.0 / r;
    assert!((alpha - f.powf(-0.5)).abs() < 1e-12);
    for i in 0..3 {
        assert!((beta[i] - 2.0 * x[i] / (r * r * f)).abs() < 1e-12);
    }
    let gi = crate::spacetime::z4c::inverse(&g);
    let tr = gi[0] * k[0] + 2.0 * gi[1] * k[1] + 2.0 * gi[2] * k[2] + gi[3] * k[3] + 2.0 * gi[4] * k[4] + gi[5] * k[5];
    let exact = 2.0 * (1.0 + 3.0 / r) / (r * r * f.powf(1.5));
    assert!((tr - exact).abs() < 1e-10, "K = {tr} vs {exact}");
}

/// log₂ of successive error ratios (refinement by 2).
fn orders(e: &[f64]) -> Vec<f64> {
    e.windows(2).map(|w| (w[0] / w[1]).log2()).collect()
}

/// The gauge wave (A = 0.1) and the linear wave converge at fourth order (RK4 and fourth-order differences, dt ∝ dx)
/// over two crossing times at ρ = 1, 2, 4; the GH constraint and the Hamiltonian constraint too.
#[test]
fn testbed_waves_converge_at_fourth_order() {
    use super::testbeds::{run, GhTestbed};
    for test in [GhTestbed::GaugeWave { amplitude: 0.1 }, GhTestbed::LinearWave] {
        let p = GhParams::default();
        let (mut err, mut cons, mut ham) = (Vec::new(), Vec::new(), Vec::new());
        for rho in [1, 2, 4] {
            let mut last = None;
            run(test, rho, 2.0, 2.0, 0.0, &p, |r| last = Some(*r)).unwrap();
            let r = last.unwrap();
            err.push(r.error);
            cons.push(r.gh_constraint);
            ham.push(r.hamiltonian_l2);
        }
        let (oe, oc, oh) = (orders(&err), orders(&cons), orders(&ham));
        eprintln!("{}: error {err:?} orders {oe:?}; |C| {cons:?} orders {oc:?}; H {ham:?} orders {oh:?}", test.name());
        // the linear wave's errors reach round-off (10⁻¹⁴ against an amplitude of 10⁻⁸) at ρ = 4: its first ratio only
        let n_orders = if test == GhTestbed::LinearWave { 1 } else { 2 };
        assert!(oe.iter().take(n_orders).all(|o| (3.5..4.6).contains(o)), "{}: error orders {oe:?}", test.name());
        // the gauge wave keeps the constraints at round-off (harmonic coordinates are exact for it; Babiuc et al.
        // 2008, CQG 25, 125012, Sec. 5, Fig. 5: "negligible violation of the Hamiltonian constraint by the
        // harmonic codes"); otherwise they converge at fourth order
        let roundoff = cons.iter().chain(&ham).all(|v| *v < 1e-9);
        assert!(roundoff || oc.last().is_some_and(|o| (3.5..4.7).contains(o)), "{}: constraint orders {oc:?}", test.name());
    }
}

/// Robust stability: noise of 10⁻¹⁰/ρ² on flat space does not grow over 20 crossing times (ρ = 1, 2), with and
/// without constraint damping.
#[test]
fn robust_stability_does_not_grow() {
    use super::testbeds::{run, GhTestbed};
    for gamma0 in [0.0, 1.0] {
        for rho in [1, 2] {
            let p = GhParams { gamma0, ..GhParams::default() };
            let mut rows = Vec::new();
            run(GhTestbed::RobustStability, rho, 20.0, 10.0, 0.1, &p, |r| rows.push(*r)).unwrap();
            let first = rows[0].gh_constraint;
            let last = rows.last().unwrap().gh_constraint;
            eprintln!("robust stability ρ = {rho}, γ₀ = {gamma0}: |C| {first:e} → {last:e}, error {:e}", rows.last().unwrap().error);
            assert!(last < 2.0 * first, "ρ = {rho}, γ₀ = {gamma0}: the constraint grew from {first:e} to {last:e}");
        }
    }
}

/// Paper reproduction (decision D33): the constraint-damping rates of Gundlach, Calabrese, Hinder & Martín-García
/// 2005 (CQG 22, 3767, gr-qc/0504114), Sec. III: linearised about flat space the constraint obeys
/// □Z − κ(∂_t Z + ρ ∂Z₀) = 0; for plane waves e^{st + iωx} their matrix (19) with ρ = 0 gives −s² − ω² − κs for the
/// spatial components Z_n and Z_A, i.e. s = −κ/2 ± √(κ²/4 − ω²) (their Eq. 20), and −s² − ω² − 2κs for Z₀, i.e.
/// s = −κ ± √(κ² − ω²) (their Eq. 21). Their Eq. (28) is Lindblom et al.'s Eq. (17) with Z_a = −C_a/2 and κ = γ₀.
/// On the periodic channel with ω = 2π and γ₀ = 20 the late-time decay rates of C must be 10 − √(100 − 4π²) = 2.2204
/// for C_y (a perturbation of g_xy) and C_x (of g_xx), and 20 − √(400 − 4π²) = 1.0126 for C_t (of g_tx).
#[test]
fn constraint_damping_rates_of_gundlach_et_al() {
    use super::grid::GhGrid;
    let omega = 2.0 * std::f64::consts::PI;
    let gamma0 = 20.0;
    let (slow_n, slow_0) = (10.0 - (100.0 - omega * omega).sqrt(), 20.0 - (400.0 - omega * omega).sqrt());
    for (comp, ccomp, exact, window) in [(5usize, 2usize, slow_n, [4.0, 6.0]), (4, 1, slow_n, [4.0, 6.0]), (1, 0, slow_0, [9.0, 12.0])] {
        let rho = 2;
        let n = 50 * rho;
        let mut g = GhGrid::new_box([n, 1, 1], 1.0 / n as f64);
        g.fill(|x| {
            let mut u = data::fields(&data::Flat, 0.0, x);
            u[G + comp] += 1e-6 * (omega * x[0]).sin();
            u
        });
        let p = GhParams { gamma0, ..GhParams::default() };
        let dt = 0.25 / n as f64;
        let rms = |g: &GhGrid| {
            let c = g.constraint_field(&p);
            (c.iter().skip(ccomp).step_by(4).map(|v| v * v).sum::<f64>() / n as f64).sqrt()
        };
        let mut t = 0.0;
        let mut at = Vec::new();
        for target in window {
            while t < target - 1e-12 {
                g.step_rk4(dt, &p, 0.0);
                t += dt;
            }
            at.push(rms(&g));
        }
        // C_t is also driven by C_x (Gundlach et al.'s κiω entry), which decays faster: a later window for it
        let rate = (at[0] / at[1]).ln() / (window[1] - window[0]);
        eprintln!("component {comp}: |C| {at:?}, rate {rate} (Gundlach et al.: {exact})");
        assert!((rate - exact).abs() < 2e-3 * exact, "component {comp}: rate {rate} vs {exact}");
    }
}

/// A Kerr–Schild black hole on one cube of half-width `half` and spacing h, excised inside radius `r_ex` about its
/// (moving) centre, the outer band set to the exact solution at every stage, evolved to `t_end`: (RMS of
/// ψ − exact over the evolved points outside r = 2M, RMS of |C| there, the largest |C| RMS seen, the first |C| RMS
/// sampled at t ≥ 5M).
pub(super) fn run_black_hole(ks: KerrSchild, half: f64, h: f64, r_ex: f64, t_end: f64, gamma0: f64) -> (f64, f64, f64, f64) {
    run_black_hole_with(ks, half, h, r_ex, t_end, gamma0, true, 0.1, false)
}

#[allow(clippy::too_many_arguments)]
pub(super) fn run_black_hole_with(ks: KerrSchild, half: f64, h: f64, r_ex: f64, t_end: f64, gamma0: f64, copy: bool, eps_ko: f64, verbose: bool) -> (f64, f64, f64, f64) {
    run_black_hole_full(ks, half, h, r_ex, t_end, gamma0, copy, eps_ko, verbose, false)
}

/// With `shift_term`: [`super::grid::GhGrid::set_shift_term`] and a copy reach of 3, as the run files set them.
#[allow(clippy::too_many_arguments)]
pub(super) fn run_black_hole_full(ks: KerrSchild, half: f64, h: f64, r_ex: f64, t_end: f64, gamma0: f64, copy: bool, eps_ko: f64, verbose: bool, shift_term: bool) -> (f64, f64, f64, f64) {
    run_black_hole_of(&ks, 2.0, |t| ks.centre(t), ks.velocity, half, h, r_ex, t_end, gamma0, copy, eps_ko, verbose, shift_term)
}

/// The same for a black hole of any known metric, whose centre at time t is `at(t)` and whose horizon is at radius `horizon`: what is
/// measured lies outside it.
#[allow(clippy::too_many_arguments)]
pub(super) fn run_black_hole_of(hole: &dyn Spacetime, horizon: f64, at: impl Fn(f64) -> [f64; 3], velocity: [f64; 3], half: f64, h: f64, r_ex: f64, t_end: f64, gamma0: f64, copy: bool, eps_ko: f64, verbose: bool, shift_term: bool) -> (f64, f64, f64, f64) {
    use super::excision::Excision;
    use super::grid::{GhBoundary, GhGrid, BAND};
    let n = (2.0 * half / h).round() as usize + 1;
    let mut g = GhGrid::new(n, h, GhBoundary::Fixed, [0.0; 3]);
    g.fill(|x| data::fields(hole, 0.0, x));
    g.set_copy_rhs(copy).unwrap();
    if shift_term {
        g.set_copy_reach(3).unwrap();
        g.set_shift_term(true);
    }
    g.set_excision(Some(Excision::sphere(at(0.0), r_ex))).unwrap();
    let p = GhParams { gamma0, velocity: velocity, ..GhParams::default() };
    let dt = 0.25 * h;
    let steps = (t_end / dt).round() as usize;
    let band = |g: &mut GhGrid, t: f64| {
        let n = g.n();
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    if ix < BAND || iy < BAND || iz < BAND || ix >= n - BAND || iy >= n - BAND || iz >= n - BAND {
                        let u = data::fields(hole, t, g.point(ix, iy, iz));
                        let b = g.index(ix, iy, iz) * NF;
                        g.raw_mut()[b..b + NF].copy_from_slice(&u);
                    }
                }
            }
        }
    };
    let outside = |c: [f64; 3]| move |x: [f64; 3]| (0..3).map(|a| (x[a] - c[a]).powi(2)).sum::<f64>() > horizon * horizon;
    let mut worst = 0.0f64;
    let mut early = f64::NAN;
    let moving = velocity != [0.0; 3];
    for s in 0..steps {
        let t0 = s as f64 * dt;
        g.step_rk4_with(dt, &p, eps_ko, |g, frac| if moving { band(g, t0 + frac * dt) });
        if moving {
            g.set_excision(Some(Excision::sphere(at(t0 + dt), r_ex))).unwrap();
        }
        if s % 20 == 19 {
            let c = g.constraint_rms(&p, outside(at(t0 + dt)));
            if verbose {
                // where |C| is largest
                let cf = g.constraint_field(&p);
                let [_, ny, nz] = g.dims();
                let (mut best, mut at) = (0.0f64, [0.0; 3]);
                for q in 0..g.npts() {
                    let v = &cf[q * 4..q * 4 + 4];
                    let m = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2] + v[3] * v[3]).sqrt();
                    if m > best {
                        best = m;
                        at = g.point(q / (ny * nz), (q / nz) % ny, q % nz);
                    }
                }
                let r = (at[0] * at[0] + at[1] * at[1] + at[2] * at[2]).sqrt();
                eprintln!("  t = {:.2}: |C| {c:e}, max {best:e} at {at:?} (r = {r:.2})", t0 + dt);
            }
            worst = worst.max(c);
            if early.is_nan() && t0 + dt >= 5.0 {
                early = c;
            }
            if !g.finite() {
                if verbose {
                    eprintln!("  not finite at t = {}", t0 + dt);
                    return (f64::NAN, f64::NAN, f64::NAN, f64::NAN);
                }
                panic!("not finite at t = {}", t0 + dt);
            }
        }
    }
    let t = steps as f64 * dt;
    let keep = outside(at(t));
    let [_, ny, nz] = g.dims();
    let (mut e2, mut k) = (0.0, 0usize);
    for pidx in 0..g.npts() {
        let (ix, iy, iz) = (pidx / (ny * nz), (pidx / nz) % ny, pidx % nz);
        let x = g.point(ix, iy, iz);
        if !g.active(pidx) || !keep(x) {
            continue;
        }
        let exact = hole.metric(t, x);
        for c in 0..10 {
            e2 += (g.at(ix, iy, iz)[G + c] - exact[c]).powi(2);
        }
        k += 1;
    }
    let cons = g.constraint_rms(&p, keep);
    ((e2 / (10 * k) as f64).sqrt(), cons, worst.max(cons), early)
}

/// Schwarzschild in Kerr–Schild coordinates, excised inside r = 1.5M with simple excision, stays static: the error
/// and the constraint converge (h = 0.4M, 0.2M, to t = 5M). A black hole boosted with v = 0.1 through the grid (the
/// excision moving with it, unexcised points repopulated from the shell) converges at fourth order with one-sided
/// differences over this short time; with simple excision its copied time derivatives are wrong by O(h v ∂²g) and
/// it converges at first to second order only (documented in the guide).
#[test]
fn excised_black_holes_converge() {
    let ks0 = KerrSchild::schwarzschild(1.0);
    let ks1 = KerrSchild { mass: 1.0, spin: 0.0, position: [-0.2, 0.0, 0.0], velocity: [0.1, 0.0, 0.0] };
    for (ks, copy, min_order) in [(ks0, true, 3.0), (ks1, false, 3.5)] {
        let (mut err, mut cons) = (Vec::new(), Vec::new());
        for h in [0.4, 0.2] {
            let (e, c, _, _) = run_black_hole_with(ks, 4.8, h, 1.5, 5.0, 1.0, copy, 0.1, false);
            err.push(e);
            cons.push(c);
        }
        let (oe, oc) = (orders(&err), orders(&cons));
        eprintln!("{ks:?} (simple excision {copy}): error {err:?} order {oe:?}; |C| {cons:?} order {oc:?}");
        assert!(oe[0] > min_order && oc[0] > min_order, "orders {oe:?} {oc:?}");
    }
}

/// The static hole of [`excised_black_holes_converge`] with the shift term (and dissipation 0.5): it still converges at
/// fourth order (h = 0.2M, 0.1M; on the larger cube of that test the error's order is 2.4 from 0.4M to 0.2M, too coarse, and 3.8 from
/// 0.2M to 0.1M, the constraint's 4.3 and 4.1). Without the term the hole at h = 0.1M is not finite at t = 8M (dissipation 0.1) or 14M (0.5).
#[test]
fn excised_schwarzschild_converges_with_the_shift_term() {
    let (mut err, mut cons) = (Vec::new(), Vec::new());
    for h in [0.2, 0.1] {
        let (e, c, _, _) = run_black_hole_full(KerrSchild::schwarzschild(1.0), 3.2, h, 1.5, 5.0, 1.0, true, 0.5, false, true);
        err.push(e);
        cons.push(c);
    }
    let (oe, oc) = (orders(&err), orders(&cons));
    eprintln!("shift term: error {err:?} order {oe:?}; |C| {cons:?} order {oc:?}");
    assert!(oe.iter().chain(&oc).all(|o| *o > 3.5), "orders {oe:?} {oc:?}");
}

/// A kernel other than GH on the same grids ([`super::grid::PointKernel`], as scalar–Gauss–Bonnet plugs in): the
/// scalar wave φ_tt = ∇²φ (fields φ, π = φ_t) on the periodic channel, a plane wave, converging at fourth order.
#[test]
fn another_point_kernel_on_the_grids() {
    use super::grid::{GhGrid, PointDerivs, PointKernel};
    struct Wave;
    impl PointKernel for Wave {
        fn nf(&self) -> usize {
            2
        }
        fn second_order(&self) -> usize {
            1
        }
        fn dissipated(&self) -> usize {
            2
        }
        fn rhs(&self, u: &[f64], d: &PointDerivs, out: &mut [f64]) {
            out[0] = u[1];
            out[1] = d.d2[0][0] + d.d2[3][0] + d.d2[5][0];
        }
    }
    let k = 2.0 * std::f64::consts::PI;
    let mut err = Vec::new();
    for n in [25usize, 50, 100] {
        let mut g = GhGrid::new_box([n, 1, 1], 1.0 / n as f64).with_fields(vec![0.0, 0.0]);
        g.fill_with(|x, row| {
            row[0] = (k * x[0]).sin();
            row[1] = -k * (k * x[0]).cos();
        });
        let dt = 0.25 / n as f64;
        let steps = (1.0 / dt).round() as usize;
        for _ in 0..steps {
            g.step_kernel_with(dt, &Wave, 0.0, |_, _| {});
        }
        let t = steps as f64 * dt;
        err.push((0..n).map(|i| (g.at(i, 0, 0)[0] - (k * (g.point(i, 0, 0)[0] - t)).sin()).abs()).fold(0.0, f64::max));
    }
    let o = orders(&err);
    eprintln!("scalar wave on the GH grid: errors {err:?}, orders {o:?}");
    assert!(o.iter().all(|v| (3.7..4.4).contains(v)), "{o:?}");
}

/// Long-time stability: the excised Schwarzschild black hole (h = 0.4M, simple excision inside r = 1.5M) to t = 100M
/// with constraint damping γ₀ = 1/M: the constraint does not grow (Lindblom et al. 2006, Sec. 5, Fig. 1: with
/// damping the Kerr–Schild evolutions are stable; Alcubierre & Brügmann 2001: simple excision long-term stable).
/// One-sided differences at the surface are not: at a point whose outward direction is not along an axis, one of
/// the characteristic speeds along that axis, −β^x ± N√γ^xx, points into the evolved region from the excised side
/// in Kerr–Schild coordinates unless r < 2M/3 (they blow up by t ≈ 10M here; `excision_schemes_stability`).
#[test]
fn excised_schwarzschild_is_stable_for_long_times() {
    let (e, c, worst, early) = run_black_hole(KerrSchild::schwarzschild(1.0), 4.8, 0.4, 1.5, 100.0, 1.0);
    eprintln!("t = 100M: error {e:e}, |C| {c:e} (at t = 5M {early:e}, largest {worst:e})");
    assert!(c < 1.2 * early && worst < 1.5 * early, "the constraint grew: {early:e} → {c:e} (largest {worst:e})");
}

/// The convergence measurement of the excised black holes with the shift term and dissipation 0.5, at rest and moving with
/// v = 0.1, simple excision, to t = 5M, printed; the numbers of the guide's table. `NR_GH_SPACINGS` (0.4,0.2,0.1), `NR_GH_HALF`
/// (the cube's half-width, 4.8), `NR_GH_HOLE` (rest or moving; both).
#[test]
#[ignore = "minutes to an hour"]
fn excised_black_holes_three_resolutions() {
    let var = |k: &str, d: &str| std::env::var(k).unwrap_or_else(|_| d.into());
    let spacings: Vec<f64> = var("NR_GH_SPACINGS", "0.4,0.2,0.1").split(',').map(|v| v.parse().expect("a spacing")).collect();
    let half: f64 = var("NR_GH_HALF", "4.8").parse().expect("a length");
    let which = var("NR_GH_HOLE", "both");
    let moving = KerrSchild { mass: 1.0, spin: 0.0, position: [-0.2, 0.0, 0.0], velocity: [0.1, 0.0, 0.0] };
    for (name, ks) in [("rest", KerrSchild::schwarzschild(1.0)), ("moving", moving)] {
        if which != "both" && which != name {
            continue;
        }
        let (mut err, mut cons) = (Vec::new(), Vec::new());
        for &h in &spacings {
            let (e, c, _, _) = run_black_hole_full(ks, half, h, 1.5, 5.0, 1.0, true, 0.5, false, true);
            eprintln!("{name}, half-width {half}, h = {h}: error {e:e}, |C| {c:e}");
            err.push(e);
            cons.push(c);
        }
        eprintln!("{name}: error orders {:?}; |C| orders {:?}", orders(&err), orders(&cons));
    }
}

/// Diagnostic: the static hole with its centre off the grid's points (no symmetry), two resolutions.
#[test]
#[ignore = "diagnostic"]
fn excised_static_off_centre() {
    let ks = KerrSchild { mass: 1.0, spin: 0.0, position: [-0.13, 0.07, 0.03], velocity: [0.0; 3] };
    let (mut err, mut cons) = (Vec::new(), Vec::new());
    for h in [0.4, 0.2] {
        let (e, c, _, _) = run_black_hole(ks, 4.8, h, 1.5, 5.0, 1.0);
        err.push(e);
        cons.push(c);
    }
    eprintln!("off centre: error {err:?} {:?}; |C| {cons:?} {:?}", orders(&err), orders(&cons));
}

const GH_RUN_FILE: &str = r#"format = 4
defaults = "0.16"
system = "vacuum"
[grid]
spacing = 0.4
points = 33
levels = 2
[grid.follow]
body = 1
[boundary]
kind = "fixed"
[initial_data]
kind = "kerr_schild"
mass = 1.0
position = [0.0, 0.0, 0.0]
[evolution]
formulation = "gh"
t_end = 1.0
courant = 0.25
dissipation = 0.1
[evolution.damping]
gamma0 = 1.0
[[excision]]
body = 1
radius = 1.4
from_horizon = true
buffer = 0.7
[[observe]]
kind = "constraints"
every = 0.5
[[observe]]
kind = "horizon"
every = 0.5
"#;

/// Diagnostic: the stability of the excision schemes (simple excision, one-sided stencils) and dissipation.
#[test]
#[ignore = "diagnostic"]
fn excision_schemes_stability() {
    let which: Vec<String> = std::env::var("GH_SCHEMES").unwrap_or("copy:0.1,onesided:0.1".into()).split(',').map(String::from).collect();
    for w in which {
        let (s, e) = w.split_once(':').unwrap();
        eprintln!("scheme {s}, dissipation {e}:");
        let rex: f64 = std::env::var("GH_REX").map(|v| v.parse().unwrap()).unwrap_or(1.5);
        let g0: f64 = std::env::var("GH_GAMMA0").map(|v| v.parse().unwrap()).unwrap_or(1.0);
        let h: f64 = std::env::var("GH_H").map(|v| v.parse().unwrap()).unwrap_or(0.4);
        let half: f64 = std::env::var("GH_HALF").map(|v| v.parse().unwrap()).unwrap_or(4.8);
        let v: f64 = std::env::var("GH_V").map(|v| v.parse().unwrap()).unwrap_or(0.0);
        let t_end: f64 = std::env::var("GH_T").map(|v| v.parse().unwrap()).unwrap_or(40.0);
        let ks = KerrSchild { mass: 1.0, spin: 0.0, position: [-0.2 * (v != 0.0) as u8 as f64, 0.0, 0.0], velocity: [v, 0.0, 0.0] };
        let r = run_black_hole_with(ks, half, h, rex, t_end, g0, s == "copy", e.parse().unwrap(), true);
        eprintln!("scheme {s} {e}: {r:?}");
    }
}
/// A GH run file end to end: Schwarzschild (M = 1) on two levels with excision following the horizon, observed by
/// `constraints` and `horizon`; the horizon is found with M_irr = 1 (to 1%) and the output names the formulation.
#[test]
fn a_gh_run_file_runs() {
    let text = GH_RUN_FILE;
    assert!(super::runfile::is_gh(text));
    let rf = super::runfile::parse(text).unwrap();
    assert_eq!(rf.levels, 2);
    let dir = std::env::temp_dir().join(format!("gh_run_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    super::run::run(text, "ks", &dir, &[], None, &RunOptions::default(), &mut |_| {}).unwrap();
    let o = crate::run::output::RunOutput::read(&dir.join("ks.h5")).unwrap();
    assert_eq!(o.attr("formulation"), Some("gh"));
    assert!(o.attr("result").is_some_and(|r| r.starts_with("completed")), "{:?}", o.attr("result"));
    let h = o.series("horizon").unwrap();
    let last = h.rows.last().unwrap();
    assert_eq!(last[1], 1.0, "horizon found");
    assert!((last[3] - 1.0).abs() < 0.01, "M_irr = {}", last[3]);
    let c = o.series("constraints").unwrap();
    assert!(c.rows.iter().all(|r| r[1].is_finite() && r[1] < 1e-2));
    // bad files are refused with a reason
    assert!(super::runfile::parse(&text.replace("radius = 1.4", "radius = -1.0")).is_err());
    assert!(super::runfile::parse(&text.replace("kind = \"horizon\"", "kind = \"psi4\"")).is_err());
    assert!(!super::runfile::parse(&text.replace("buffer = 0.7", "buffer = 0.7\nscheme = \"one_sided\"")).unwrap().excision.unwrap().copy);
    assert!(super::runfile::parse(&text.replace("buffer = 0.7", "buffer = 0.7\nscheme = \"ghost\"")).is_err());
    let with_term = text.replace("dissipation = 0.1", "dissipation = 0.1\nshift_term = true");
    assert!(super::runfile::parse(&with_term).unwrap().shift_term);
    // the default: on with simple excision, off with one-sided differences and without excision; an explicit false is kept
    assert!(rf.shift_term);
    assert!(!super::runfile::parse(&text.replace("dissipation = 0.1", "dissipation = 0.1\nshift_term = false")).unwrap().shift_term);
    assert!(!super::runfile::parse(&text.replace("buffer = 0.7", "buffer = 0.7\nscheme = \"one_sided\"")).unwrap().shift_term);
    let wave = "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.1\npoints = 33\nlevels = 1\n[initial_data]\nkind = \"flat\"\n[evolution]\nformulation = \"gh\"\nt_end = 1.0\n";
    assert!(!super::runfile::parse(wave).unwrap().shift_term);
    // a moving hole is accepted with a warning
    assert!(rf.warnings().is_empty());
    let moving = super::runfile::parse(&text.replace("mass = 1.0", "mass = 1.0\nvelocity = [0.1, 0.0, 0.0]")).unwrap();
    assert!(moving.warnings().len() == 1 && moving.warnings()[0].contains("moving black hole"));
    assert!(super::runfile::parse(&with_term.replace("buffer = 0.7", "buffer = 0.7\nscheme = \"one_sided\"")).is_err());
    let _ = std::fs::remove_dir_all(&dir);
}


/// A run stopped half-way and started again from its checkpoint gives output computationally equivalent (identical to
/// the last bit) to the uninterrupted run's.
#[test]
fn a_stopped_run_resumes_bit_for_bit() {
    let text = GH_RUN_FILE;
    let dir = std::env::temp_dir().join(format!("gh_resume_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    super::run::run(text, "whole", &dir, &[], None, &RunOptions::default(), &mut |_| {}).unwrap();
    super::run::run(text, "parts", &dir, &[], None, &RunOptions::default().stop_after_steps(Some(5)), &mut |_| {}).unwrap();
    let mut log = Vec::new();
    super::run::run(text, "parts", &dir, &[], None, &RunOptions::default(), &mut |l| log.push(l.to_string())).unwrap();
    assert!(log.iter().any(|l| l.contains("resuming at step")), "{log:?}");
    let read = |n: &str| crate::run::output::RunOutput::read(&dir.join(format!("{n}.h5"))).unwrap();
    let (a, b) = (read("whole"), read("parts"));
    for s in ["constraints", "horizon"] {
        let (x, y) = (&a.series(s).unwrap().rows, &b.series(s).unwrap().rows);
        assert_eq!(x.len(), y.len(), "{s}");
        assert!(x.iter().flatten().zip(y.iter().flatten()).all(|(u, v)| u.to_bits() == v.to_bits()), "{s}: {x:?} {y:?}");
    }
    // another run file of the same name does not resume from it
    super::run::run(text, "other", &dir, &[], None, &RunOptions::default().stop_after_steps(Some(1)), &mut |_| {}).unwrap();
    let e = super::run::run(&text.replace("mass = 1.0", "mass = 1.01"), "other", &dir, &[], None, &RunOptions::default(), &mut |_| {}).unwrap_err();
    assert!(e.contains("a checkpoint of another run"), "{e}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// A run file of a black hole at rest that names no outer boundary: the hole stays as it is, to t = 15M on the guide's grid spacing. (With
/// the outgoing-wave condition the horizon's irreducible mass falls by 2 % by then and the constraint grows 15 times.)
#[test]
fn a_hole_at_rest_stays_with_the_default_boundary() {
    let text = GH_RUN_FILE
        .replace("levels = 2\n[grid.follow]\nbody = 1\n[boundary]\nkind = \"fixed\"\n", "")
        .replace("t_end = 1.0", "t_end = 15.0")
        .replace("radius = 1.4\nfrom_horizon = true\nbuffer = 0.7", "radius = 1.5")
        .replace("every = 0.5", "every = 5.0");
    let dir = std::env::temp_dir().join(format!("gh_at_rest_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    super::run::run(&text, "hole", &dir, &[], None, &RunOptions::default(), &mut |_| {}).unwrap();
    let o = crate::run::output::RunOutput::read(&dir.join("hole.h5")).unwrap();
    let (c, m) = (&o.series("constraints").unwrap().rows, &o.series("horizon").unwrap().rows);
    println!("(t, |C|, M_irr): {:?}", c.iter().zip(m).map(|(c, m)| (c[0], c[1], m[3])).collect::<Vec<_>>());
    assert_eq!((c.len(), m.len()), (4, 4));
    assert!(m.iter().all(|m| m[1] == 1.0 && (m[3] - 1.0).abs() < 2e-3), "the irreducible mass is not 1");
    assert!(c.iter().all(|r| r[1] < 1.5 * c[0][1]), "the constraint grew");
    let _ = std::fs::remove_dir_all(&dir);
}

/// Sommerfeld's condition is warned of for a black hole at rest only: a moving one, waves and flat space have it by default.
#[test]
fn an_edge_that_disturbs_a_hole_at_rest_is_warned_of() {
    let of = |t: &str| super::runfile::parse(t).unwrap().warnings();
    let edge = GH_RUN_FILE.replace("\"fixed\"", "\"sommerfeld\"");
    let found = of(&edge);
    assert!(found.len() == 1 && found[0].starts_with("warning: [boundary] kind = \"sommerfeld\" with a black hole at rest"), "{found:?}");
    assert_eq!(of(GH_RUN_FILE), Vec::<String>::new());
    assert_eq!(of(&GH_RUN_FILE.replace("[boundary]\nkind = \"fixed\"\n", "")), Vec::<String>::new());
    assert!(of(&edge.replace("mass = 1.0", "mass = 1.0\nvelocity = [0.1, 0.0, 0.0]")).iter().all(|w| !w.contains("[boundary]")));
    let flat = "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.1\npoints = 33\n[boundary]\nkind = \"sommerfeld\"\n[initial_data]\nkind = \"flat\"\n[evolution]\nformulation = \"gh\"\nt_end = 1.0\n";
    assert_eq!(of(flat), Vec::<String>::new());
}

/// The outer boundary when `[boundary] kind` is not given: fixed for a black hole at rest, Sommerfeld's for a moving one, waves and flat space.
#[test]
fn the_default_boundary_follows_the_data() {
    use super::grid::GhBoundary;
    let of = |t: &str| super::runfile::parse(t).unwrap().boundary;
    let rest = GH_RUN_FILE.replace("[boundary]\nkind = \"fixed\"\n", "");
    assert_eq!(of(&rest), GhBoundary::Fixed);
    assert_eq!(of(&rest.replace("mass = 1.0", "mass = 1.0\nkerr_a = 0.5")), GhBoundary::Fixed);
    assert_eq!(of(&rest.replace("mass = 1.0", "mass = 1.0\nvelocity = [0.1, 0.0, 0.0]")), GhBoundary::Radiative);
    assert_eq!(of(&GH_RUN_FILE.replace("\"fixed\"", "\"sommerfeld\"")), GhBoundary::Radiative);
    let flat = "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.1\npoints = 33\n[initial_data]\nkind = \"flat\"\n[evolution]\nformulation = \"gh\"\nt_end = 1.0\n";
    assert_eq!(of(flat), GhBoundary::Radiative);
    assert_eq!(of(&flat.replace("points = 33", "points = 33\n[boundary]\nkind = \"fixed\"")), GhBoundary::Fixed);
    assert!(super::runfile::parse(&flat.replace("points = 33", "points = 33\n[boundary]\nkind = \"open\"")).unwrap_err().contains("\"open\""));
}

/// The constraint-preserving edge is read for a hole at rest and for flat space. It is refused, each time by name: without damping, with damping
/// that the spacing does not resolve, with long steps, on a card, for a hole that moves, leaves its coordinates or is hardly damped, and with a
/// strong shift at the edge, at the start and during the run.
#[test]
fn the_constraint_preserving_edge_of_a_run_file() {
    use super::grid::GhBoundary;
    let text = |spacing: f64, courant: f64, gamma0: f64, rest: &str| {
        format!(
            "format = 4\ndefaults = \"0.18\"\nsystem = \"vacuum\"\n[grid]\nspacing = {spacing}\npoints = 41\nlevels = 4\n[boundary]\nkind = \"constraint_preserving\"\n[initial_data]\nkind = \"kerr_schild\"\nmass = 1.0\nposition = [0.0, 0.0, 0.0]\n{rest}\
             [evolution]\nformulation = \"gh\"\nt_end = 1.0\ncourant = {courant}\n[evolution.damping]\ngamma0 = {gamma0}\n[[excision]]\nbody = 1\nradius = 1.5\n"
        )
    };
    let good = text(1.7, 0.08, 1.0, "");
    let rf = super::runfile::parse(&good).unwrap();
    assert_eq!(rf.boundary, GhBoundary::ConstraintPreserving);
    let mut tree = super::run::build(&rf).unwrap();
    assert!(tree.levels[1..].iter().flatten().all(|n| n.grid.boundary() == GhBoundary::Fixed));
    let shift = tree.levels[0][0].grid.edge_shift();
    // (2M/r of a hole without spin, nearest in the middle of a face, at 34M)
    assert!((shift - 1.0 / 17.0).abs() < 1e-12, "{shift}");
    assert!(super::run::refuse_edge(&tree).is_ok());

    let refused = |text: String, name: &str| {
        let e = super::runfile::parse(&text).expect_err(name);
        assert!(e.contains("constraint_preserving") && e.contains(name), "{name}: {e}");
    };
    refused(text(1.0, 0.08, 0.0, ""), "gamma0 above 0");
    refused(text(1.0, 0.05, 3.3, ""), "a gamma0 of at most 3.200, or a spacing of at most 0.969");
    refused(text(1.0, 0.25, 1.0, ""), "courant of at most");
    refused(text(1.0, 0.08, 0.4, ""), "gamma0 = 0.4");
    refused(text(1.0, 0.08, 1.0, "velocity = [0.1, 0.0, 0.0]\n"), "at rest");
    refused(text(1.0, 0.08, 1.0, "[gauge]\nsource = \"harmonic\"\n"), "[gauge]");
    refused(good.clone() + "[device]\nkind = \"gpu\"\n", "processor");

    // a strong shift: an edge too near the hole, and one that grows while the run goes on
    let near = super::run::build(&super::runfile::parse(&text(1.6, 0.08, 1.0, "")).unwrap());
    let e = near.map(|_| ()).expect_err("an edge at 32M");
    assert!(e.contains("shift at the outer edge"), "{e}");
    tree.levels[0][0].grid.raw_mut()[super::equations::G + 1] = 0.9;
    assert!(super::run::refuse_edge(&tree).unwrap_err().contains("shift at the outer edge"));

    let flat = "format = 4\ndefaults = \"0.18\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.1\npoints = 33\n[boundary]\nkind = \"constraint_preserving\"\n[initial_data]\nkind = \"flat\"\n[evolution]\nformulation = \"gh\"\nt_end = 1.0\ncourant = 0.08\n[evolution.damping]\ngamma0 = 1.0\n";
    assert_eq!(super::runfile::parse(flat).unwrap().boundary, GhBoundary::ConstraintPreserving);

    // no other system has it
    let refused = |text: &str, old: &str, read: &dyn Fn(&str) -> Option<String>| {
        assert!(text.contains(old) && read(text).is_none(), "{old}");
        let e = read(&text.replace(old, "[boundary]\nkind = \"constraint_preserving\"")).expect("another system takes this edge");
        assert!(e.contains("constraint_preserving"), "{e}");
    };
    let of_z4c = include_str!("../../run/runfile/every_key/flat.toml").replace("[initial_data]", "[boundary]\nkind = \"sommerfeld\"\n[initial_data]");
    refused(&of_z4c, "[boundary]\nkind = \"sommerfeld\"", &|t| crate::run::runfile::parse(t).err().map(|e| e.to_string()));
    let of_sgb = include_str!("../../run/runfile/every_key/sgb_hole.toml");
    refused(of_sgb, "[boundary]\nkind = \"sommerfeld\"", &|t| crate::spacetime::sgb::runfile::parse(t).err().map(|e| e.to_string()));
}

/// Keys that would change nothing in a GH run are refused by name.
#[test]
fn keys_without_effect_are_refused_by_name() {
    let refused = |text: &str, name: &str| {
        let e = super::runfile::parse(text).expect_err(name);
        assert!(e.contains(name) && e.contains("no effect"), "{name}: {e}");
    };
    refused(&GH_RUN_FILE.replace("levels = 2", "levels = 1"), "[grid.follow]");
    refused(&GH_RUN_FILE.replace("[evolution]\n", "[gauge]\nexponent = 0.4\n[evolution]\n"), "[gauge] exponent");
    refused(&GH_RUN_FILE.replace("from_horizon = true\n", ""), "[[excision 1]] buffer");
    refused(&GH_RUN_FILE.replace("[[observe]]\nkind = \"horizon\"\nevery = 0.5\n", ""), "[[excision 1]] from_horizon");
    super::runfile::parse(&GH_RUN_FILE.replace("[evolution]\n", "[gauge]\nmu_l = 0.3\nexponent = 0.4\n[evolution]\n")).unwrap();
}

/// An excised sphere that reaches out of the horizon of a hole in Kerr–Schild coordinates, or leaves the ring singularity on the grid, is refused
/// with the values that are allowed.
#[test]
fn a_sphere_outside_the_horizon_is_refused() {
    let file = |hole: &str, radius: f64| super::runfile::parse(&GH_RUN_FILE.replace("mass = 1.0", &format!("mass = 1.0\n{hole}")).replace("radius = 1.4", &format!("radius = {radius}")));
    for (hole, good, bad) in [
        ("", &[0.1, 1.99][..], &[(2.0, "above 0 and below 2.0000"), (3.0, "above 0 and below 2.0000")][..]),
        ("kerr_a = 0.9", &[0.95, 1.43], &[(0.5, "above 0.9 and below 1.4359"), (0.9, "ring singularity"), (1.44, "the horizon (1.4359)")]),
        ("kerr_a = -0.9", &[0.95], &[(0.5, "above 0.9")]),
        // (flattened by 1/γ = 0.6)
        ("velocity = [0.0, 0.8, 0.0]", &[1.19], &[(1.21, "below 1.2000"), (1.5, "moving hole's horizon")]),
        ("kerr_a = 0.9\nvelocity = [0.0, 0.0, 0.8]", &[], &[(0.95, "no sphere fits")]),
    ] {
        for &r in good {
            file(hole, r).unwrap_or_else(|e| panic!("{hole} {r}: {e}"));
        }
        for &(r, says) in bad {
            let e = file(hole, r).expect_err(hole);
            assert!(e.contains(&format!("[[excision]] radius = {r}:")) && e.contains(says), "{hole} {r}: {e}");
        }
    }
}

/// The nearest point of the horizon, found on the surface itself: the event x is on it where Kerr's radial coordinate in the rest frame is r₊.
#[test]
fn the_nearest_point_of_a_moving_horizon() {
    for (spin, velocity) in [(0.0, [0.3, -0.2, 0.5]), (0.9, [0.6, 0.0, 0.0]), (0.9, [0.0, 0.0, 0.6]), (0.7, [0.3, 0.2, 0.4]), (0.5, [0.0; 3])] {
        let k = KerrSchild { spin, velocity, ..KerrSchild::schwarzschild(1.0) };
        let r = 1.0 + (1.0f64 - spin * spin).sqrt();
        let v2 = velocity.iter().map(|v| v * v).sum::<f64>();
        let g = 1.0 / (1.0 - v2).sqrt() - 1.0;
        let mut nearest = f64::INFINITY;
        for i in 0..=400 {
            for j in 0..800 {
                let (th, ph) = (i as f64 / 400.0 * std::f64::consts::PI, j as f64 / 400.0 * std::f64::consts::PI);
                let n = [th.sin() * ph.cos(), th.sin() * ph.sin(), th.cos()];
                let along = if v2 > 0.0 { g * (0..3).map(|a| n[a] * velocity[a]).sum::<f64>() / v2 } else { 0.0 };
                let x: [f64; 3] = std::array::from_fn(|a| n[a] + along * velocity[a]);
                nearest = nearest.min(1.0 / ((x[0] * x[0] + x[1] * x[1]) / (r * r + spin * spin) + x[2] * x[2] / (r * r)).sqrt());
            }
        }
        let found = k.nearest_horizon();
        assert!(found <= nearest * (1.0 + 1e-12) && nearest - found < 1e-4, "{spin} {velocity:?}: {found} against {nearest}");
    }
}

/// Every number of a GH file with a value that makes no sense is refused; the message names the key and the value.
#[test]
fn impossible_numbers_are_refused_by_name() {
    let wave = GH_RUN_FILE
        .replace("kind = \"kerr_schild\"\nmass = 1.0\nposition = [0.0, 0.0, 0.0]", "kind = \"gauge_wave\"\namplitude = 0.01")
        .replace("[[excision]]\nbody = 1\nradius = 1.4\nfrom_horizon = true\nbuffer = 0.7\n", "")
        .replace("[grid.follow]\nbody = 1\n", "");
    super::runfile::parse(&wave).unwrap();
    let mut bad = Vec::new();
    // (the file, a line of it, its replacement, the key and the value the message must name)
    let mut refused = |text: &str, a: &str, b: &str, key: &str, value: &str| {
        assert!(text.contains(a), "{a}");
        match super::runfile::parse(&text.replacen(a, b, 1)) {
            Ok(_) => bad.push(format!("{b}: accepted")),
            Err(e) if !(e.contains(key) && e.contains(value)) => bad.push(format!("{b}: does not name {key} and {value}: {e}")),
            Err(_) => {}
        }
    };
    let hole = GH_RUN_FILE;
    for (line, key, values) in [
        ("spacing = 0.4", "spacing", &["0", "-0.4", "nan", "inf"][..]),
        ("points = 33", "points", &["15.7", "nan", "-33", "9", "1e30"]),
        ("levels = 2", "levels", &["1.9", "0", "-1", "nan", "1e30"]),
        ("mass = 1.0", "mass", &["0", "-1", "nan", "inf"]),
        ("t_end = 1.0", "t_end", &["0", "-0.2", "nan", "inf"]),
        ("courant = 0.25", "courant", &["0", "-0.25", "5", "0.8", "nan"]),
        ("dissipation = 0.1", "dissipation", &["-3", "3.8", "nan"]),
        ("gamma0 = 1.0", "gamma0", &["-1", "nan", "inf"]),
        ("radius = 1.4", "radius", &["0", "-1", "nan", "inf"]),
        ("buffer = 0.7", "buffer", &["0", "1", "nan"]),
        ("every = 0.5", "every", &["0", "-1", "nan", "inf"]),
    ] {
        for v in values {
            let shown = match *v { "nan" => "nan".to_string(), "1e30" => "1".into(), v => v.parse::<f64>().unwrap().to_string() };
            refused(hole, line, &format!("{key} = {v}"), key, &shown);
        }
    }
    for (b, key, value) in [
        ("mass = 1.0\nkerr_a = 1.0", "kerr_a", "1"),
        ("mass = 1.0\nkerr_a = nan", "kerr_a", "nan"),
        ("mass = 1.0\nvelocity = [0.0, nan, 0.0]", "velocity", "nan"),
        ("mass = 1.0\nvelocity = [0.0, 1.0, 0.0]", "velocity", "1"),
    ] {
        refused(hole, "mass = 1.0", b, key, value);
    }
    refused(hole, "position = [0.0, 0.0, 0.0]", "position = [0.0, nan, 0.0]", "position", "nan");
    refused(hole, "levels = 2", "levels = 2\ncentre = [inf, 0.0, 0.0]", "centre", "inf");
    for k in ["mu_l", "mu_s"] {
        refused(hole, "[evolution]\n", &format!("[gauge]\n{k} = nan\n[evolution]\n"), k, "nan");
    }
    refused(hole, "[evolution]\n", "[gauge]\nmu_l = 0.3\nexponent = nan\n[evolution]\n", "exponent", "nan");
    for v in ["1.0", "-1.5", "nan"] {
        let shown = if v == "nan" { "nan".into() } else { v.parse::<f64>().unwrap().to_string() };
        refused(&wave, "amplitude = 0.01", &format!("amplitude = {v}"), "amplitude", &shown);
        refused(&wave.replace("gauge_wave", "linear_wave"), "amplitude = 0.01", &format!("amplitude = {v}"), "amplitude", &shown);
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
    // 33.0 is not a whole number; the largest courant that ran is accepted
    assert!(super::runfile::parse(&hole.replace("points = 33", "points = 33.0")).unwrap_err().contains("whole number"));
    let rf = super::runfile::parse(&hole.replace("courant = 0.25", "courant = 0.75")).unwrap();
    assert_eq!((rf.points, rf.levels, rf.courant), (33, 2, 0.75));
}

/// `t_end` that is not a whole number of steps: the output states the time reached.
#[test]
fn the_time_reached_is_reported() {
    let wave = "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.5\npoints = 13\n[initial_data]\nkind = \"flat\"\n[evolution]\nformulation = \"gh\"\nt_end = 0.3\n[[observe]]\nkind = \"constraints\"\nevery = 0.125\n";
    let dir = std::env::temp_dir().join(format!("gh_end_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let mut log = Vec::new();
    super::run::run(wave, "short", &dir, &[], None, &RunOptions::default(), &mut |l| log.push(l.to_string())).unwrap();
    super::run::run(&wave.replace("t_end = 0.3", "t_end = 0.25"), "whole", &dir, &[], None, &RunOptions::default(), &mut |_| {}).unwrap();
    let read = |n: &str| crate::run::output::RunOutput::read(&dir.join(format!("{n}.h5"))).unwrap();
    let (a, b) = (read("short"), read("whole"));
    assert_eq!(b.attr("result"), Some("completed to t = 0.25"));
    assert_eq!(a.series("constraints").unwrap().rows, b.series("constraints").unwrap().rows, "the steps are the same");
    assert_eq!(a.attr("result"), Some("completed to t = 0.25 (t_end = 0.3 is not a whole number of steps of 0.125)"));
    assert!(log.iter().any(|l| l.contains("t = 0.25 (t_end = 0.3 is not")), "{log:?}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// From the defaults of 0.17 on, γ₀ is 1/mass of the black hole, and required without one; before, it was 0.
#[test]
fn gamma0_follows_the_mass_from_0_17_on() {
    let hole = "format = 4\ndefaults = \"0.17\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.8\npoints = 41\nlevels = 2\n[initial_data]\nkind = \"kerr_schild\"\nmass = 0.5\nposition = [0.0, 0.0, 0.0]\n[evolution]\nformulation = \"gh\"\nt_end = 1.0\n[[excision]]\nbody = 1\nradius = 0.75\n";
    let flat = "format = 4\ndefaults = \"0.17\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.1\npoints = 13\n[initial_data]\nkind = \"flat\"\n[evolution]\nformulation = \"gh\"\nt_end = 0.1\n";
    let gamma0 = |text: &str| super::runfile::parse(text).unwrap().params.gamma0;
    let old = |text: &str| text.replace("\"0.17\"", "\"0.16\"");
    let given = |text: &str| format!("{text}[evolution.damping]\ngamma0 = 3.0\n");
    assert_eq!((gamma0(hole), gamma0(&old(hole)), gamma0(&given(hole))), (2.0, 0.0, 3.0));
    assert_eq!((gamma0(&old(flat)), gamma0(&given(flat))), (0.0, 3.0));
    let e = super::runfile::parse(flat).unwrap_err();
    assert!(e.contains("[evolution.damping] gamma0 is required"), "{e}");
    let told = crate::run::runfile::notes(&old(hole), std::path::Path::new(""), crate::run::registry::Registry::builtin());
    assert!(told.iter().any(|n| n.contains("gamma0: since 0.17 the default is 1/mass of the black hole; this file keeps that of 0.16 (0.0)")), "{told:?}");
}
