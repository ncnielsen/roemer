//! Tests of the GH equations at a point, against spacetimes with known metrics.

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
    let gi = crate::z4c::inverse(&g);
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
    for (comp, ccomp, exact) in [(5usize, 2usize, slow_n), (4, 1, slow_n), (1, 0, slow_0)] {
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
        for target in [4.0, 6.0] {
            while t < target - 1e-12 {
                g.step_rk4(dt, &p, 0.0);
                t += dt;
            }
            at.push(rms(&g));
        }
        let rate = (at[0] / at[1]).ln() / 2.0;
        eprintln!("component {comp}: |C| {at:?}, rate {rate} (Gundlach et al.: {exact})");
        assert!((rate - exact).abs() < 2e-3 * exact, "component {comp}: rate {rate} vs {exact}");
    }
}

/// A Kerr–Schild black hole on one cube of half-width `half` and spacing h, excised inside radius `r_ex` about its
/// (moving) centre, the outer band set to the exact solution at every stage, evolved to `t_end`: (RMS of
/// ψ − exact over the evolved points outside r = 2M, RMS of |C| there, the largest |C| RMS seen).
pub(super) fn run_black_hole(ks: KerrSchild, half: f64, h: f64, r_ex: f64, t_end: f64, gamma0: f64) -> (f64, f64, f64) {
    use super::excision::Excision;
    use super::grid::{GhBoundary, GhGrid, BAND};
    let n = (2.0 * half / h).round() as usize + 1;
    let mut g = GhGrid::new(n, h, GhBoundary::Fixed, [0.0; 3]);
    g.fill(|x| data::fields(&ks, 0.0, x));
    g.set_excision(Some(Excision { centre: ks.centre(0.0), radius: r_ex })).unwrap();
    let p = GhParams { gamma0, velocity: ks.velocity, ..GhParams::default() };
    let dt = 0.25 * h;
    let steps = (t_end / dt).round() as usize;
    let band = |g: &mut GhGrid, t: f64| {
        let n = g.n();
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    if ix < BAND || iy < BAND || iz < BAND || ix >= n - BAND || iy >= n - BAND || iz >= n - BAND {
                        let u = data::fields(&ks, t, g.point(ix, iy, iz));
                        let b = g.index(ix, iy, iz) * NF;
                        g.raw_mut()[b..b + NF].copy_from_slice(&u);
                    }
                }
            }
        }
    };
    let outside = |c: [f64; 3]| move |x: [f64; 3]| (0..3).map(|a| (x[a] - c[a]).powi(2)).sum::<f64>() > 4.0;
    let mut worst = 0.0f64;
    let moving = ks.velocity != [0.0; 3];
    for s in 0..steps {
        let t0 = s as f64 * dt;
        g.step_rk4_with(dt, &p, 0.1, |g, frac| if moving { band(g, t0 + frac * dt) });
        if moving {
            g.set_excision(Some(Excision { centre: ks.centre(t0 + dt), radius: r_ex })).unwrap();
        }
        if s % 20 == 19 {
            worst = worst.max(g.constraint_rms(&p, outside(ks.centre(t0 + dt))));
            assert!(g.finite(), "not finite at t = {}", t0 + dt);
        }
    }
    let t = steps as f64 * dt;
    let keep = outside(ks.centre(t));
    let [_, ny, nz] = g.dims();
    let (mut e2, mut k) = (0.0, 0usize);
    for pidx in 0..g.npts() {
        let (ix, iy, iz) = (pidx / (ny * nz), (pidx / nz) % ny, pidx % nz);
        let x = g.point(ix, iy, iz);
        if !g.active(pidx) || !keep(x) {
            continue;
        }
        let exact = ks.metric(t, x);
        for c in 0..10 {
            e2 += (g.at(ix, iy, iz)[G + c] - exact[c]).powi(2);
        }
        k += 1;
    }
    let cons = g.constraint_rms(&p, keep);
    ((e2 / (10 * k) as f64).sqrt(), cons, worst.max(cons))
}

/// Schwarzschild in Kerr–Schild coordinates, excised inside r = 1.5M, stays static: the error and the constraint
/// converge (h = 0.4M, 0.2M, to t = 5M); and a black hole boosted with v = 0.1 through the grid (the excision moving
/// with it, unexcised points repopulated from the shell) converges too.
#[test]
fn excised_black_holes_converge() {
    for ks in [KerrSchild::schwarzschild(1.0), KerrSchild { mass: 1.0, spin: 0.0, position: [-0.2, 0.0, 0.0], velocity: [0.1, 0.0, 0.0] }] {
        let (mut err, mut cons) = (Vec::new(), Vec::new());
        for h in [0.4, 0.2] {
            let (e, c, _) = run_black_hole(ks, 4.8, h, 1.5, 5.0, 1.0);
            err.push(e);
            cons.push(c);
        }
        let (oe, oc) = (orders(&err), orders(&cons));
        eprintln!("{ks:?}: error {err:?} order {oe:?}; |C| {cons:?} order {oc:?}");
        assert!(oe[0] > 3.0 && oc[0] > 1.5, "orders {oe:?} {oc:?}");
    }
}

/// Long-time stability: the excised Schwarzschild black hole (h = 0.4M) to t = 100M with constraint damping γ₀ = 1/M:
/// the constraint stays bounded (Lindblom et al. 2006, Sec. 5, Fig. 1: stable with damping).
#[test]
#[ignore = "about two minutes"]
fn excised_schwarzschild_is_stable_for_long_times() {
    let (e, c, worst) = run_black_hole(KerrSchild::schwarzschild(1.0), 4.8, 0.4, 1.5, 100.0, 1.0);
    eprintln!("t = 100M: error {e:e}, |C| {c:e}, largest |C| {worst:e}");
    assert!(c <= 1.5 * worst && worst < 1e-2);
}

/// A GH run file end to end: Schwarzschild (M = 1) on two levels with excision following the horizon, observed by
/// `constraints` and `horizon`; the horizon is found with M_irr = 1 (to 1%) and the output names the formulation.
#[test]
fn a_gh_run_file_runs_and_resumes() {
    let text = r#"format = 3
[grid]
spacing = 0.4
points = 33
levels = 2
boundary = "fixed"
follow = true
[initial_data]
kind = "kerr_schild"
mass = 1.0
[evolution]
formulation = "gh"
t_end = 1.0
courant = 0.25
dissipation = 0.1
[evolution.gh]
gamma0 = 1.0
[excision]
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
    assert!(super::runfile::is_gh(text));
    let rf = super::runfile::parse(text).unwrap();
    assert_eq!(rf.levels, 2);
    let dir = std::env::temp_dir().join(format!("gh_run_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    super::run::run(text, "ks", &dir, &[], None, 30.0, &mut |_| {}).unwrap();
    let o = crate::output::RunOutput::read(&dir.join("ks.h5")).unwrap();
    assert_eq!(o.attr("formulation"), Some("gh"));
    assert!(o.attr("result").is_some_and(|r| r.starts_with("completed")), "{:?}", o.attr("result"));
    let h = o.series("horizon").unwrap();
    let last = h.rows.last().unwrap();
    assert_eq!(last[1], 1.0, "horizon found");
    assert!((last[3] - 1.0).abs() < 0.01, "M_irr = {}", last[3]);
    let c = o.series("constraints").unwrap();
    assert!(c.rows.iter().all(|r| r[1].is_finite() && r[1] < 1e-2));
    // bad files are refused with a reason
    assert!(super::runfile::parse(&text.replace("[excision]\nradius = 1.4", "[excision]\nradius = -1.0")).is_err());
    assert!(super::runfile::parse(&text.replace("kind = \"horizon\"", "kind = \"psi4\"")).is_err());
    let _ = std::fs::remove_dir_all(&dir);
}

/// The convergence measurement of the excised black holes at three resolutions (h = 0.4M, 0.2M, 0.1M, to t = 5M),
/// printed; the numbers of the guide's table.
#[test]
#[ignore = "about an hour"]
fn excised_black_holes_three_resolutions() {
    for ks in [KerrSchild::schwarzschild(1.0), KerrSchild { mass: 1.0, spin: 0.0, position: [-0.2, 0.0, 0.0], velocity: [0.1, 0.0, 0.0] }] {
        let (mut err, mut cons) = (Vec::new(), Vec::new());
        for h in [0.4, 0.2, 0.1] {
            let (e, c, _) = run_black_hole(ks, 4.8, h, 1.5, 5.0, 1.0);
            eprintln!("{ks:?} h = {h}: error {e:e}, |C| {c:e}");
            err.push(e);
            cons.push(c);
        }
        eprintln!("{ks:?}: error orders {:?}; |C| orders {:?}", orders(&err), orders(&cons));
    }
}

/// Diagnostic: the static hole with its centre off the grid's points (no symmetry), two resolutions.
#[test]
#[ignore = "diagnostic"]
fn excised_static_off_centre() {
    let ks = KerrSchild { mass: 1.0, spin: 0.0, position: [-0.13, 0.07, 0.03], velocity: [0.0; 3] };
    let (mut err, mut cons) = (Vec::new(), Vec::new());
    for h in [0.4, 0.2] {
        let (e, c, _) = run_black_hole(ks, 4.8, h, 1.5, 5.0, 1.0);
        err.push(e);
        cons.push(c);
    }
    eprintln!("off centre: error {err:?} {:?}; |C| {cons:?} {:?}", orders(&err), orders(&cons));
}
