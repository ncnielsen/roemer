//! Convergence of the four formulations of the Einstein equations (D30; convergence audit of 19 Dec 2026, gap 3):
//! Z4c, CCZ4, Z4cc and BSSN on the same problems with known answers, each at the expected 4th order:
//!
//! - the Apples-with-Apples testbeds (Alcubierre et al. 2004; `testbeds::run`): gauge wave A = 0.1 (also with
//!   constraint damping κ₁ = 0.1, which exercises the damping terms of CCZ4 and Z4cc at truncation level), shifted
//!   gauge wave A = 0.1, linear wave, to T = 1 at ρ = 1, 2;
//! - the polarised Gowdy spacetime, expanding and collapsing, to T = 1 at ρ = 1, 2;
//! - the Teukolsky (1982) ℓ = 2 linearised wave on a Sommerfeld box, n = 30, 60;
//! - robust stability: noise on flat space grows by less than 5× from t = 1 to 10 (no order; the 2004 specification's test).
//!
//! CCZ4 and Z4cc differ from Z4c only where Θ ≠ 0 or Γ̂ ≠ Γ̃: on these exact solutions both vanish, so the extra
//! terms act on the truncation error, which is what a convergence test sees.
//!
//! `cargo test --release -p numerical-relativity --test convergence_formulations -- --nocapture`

use numerical_relativity::spacetime::testbeds::{run, run_with, Testbed, TestbedGauge, TestbedRun};
use numerical_relativity::spacetime::z4c::{Formulation, Gauge, RicciGamma, Z4cParams, Z_CHI, Z_GT};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

/// The error of the last output (T = 1) of a testbed run.
fn testbed_error(test: Testbed, rho: usize, formulation: Formulation, kappa1: f64, divide_by_lapse: bool) -> f64 {
    let r = TestbedRun { test, rho, t_end: 1.0, every: 1.0, eps_ko: 0.0, kappa1, divide_by_lapse, gauge: TestbedGauge::Specified, formulation };
    let mut last = None;
    run(&r, |row| last = Some(*row)).unwrap_or_else(|e| panic!("{formulation:?} {test:?}: {e}"));
    last.unwrap().error.abs()
}

fn order(test: Testbed, formulation: Formulation, kappa1: f64) -> (f64, f64, f64) {
    order_damped(test, formulation, kappa1, false)
}

fn order_damped(test: Testbed, formulation: Formulation, kappa1: f64, divide_by_lapse: bool) -> (f64, f64, f64) {
    let (e1, e2) = (testbed_error(test, 1, formulation, kappa1, divide_by_lapse), testbed_error(test, 2, formulation, kappa1, divide_by_lapse));
    (e1, e2, (e1 / e2).log2())
}

/// Gauge wave (undamped and damped) and shifted gauge wave: 4th order for all four formulations.
#[test]
fn gauge_waves_converge_for_every_formulation() {
    let mut fails = Vec::new();
    for f in Formulation::ALL {
        for (name, test, kappa1) in [
            ("gauge wave A = 0.1", Testbed::GaugeWave { amplitude: 0.1 }, 0.0),
            ("gauge wave A = 0.1, kappa1 = 0.1", Testbed::GaugeWave { amplitude: 0.1 }, 0.1),
            ("shifted gauge wave A = 0.1", Testbed::ShiftedGaugeWave { amplitude: 0.1 }, 0.0),
        ] {
            // BSSN has no constraint damping: the damped run is the undamped one
            if f == Formulation::Bssn && kappa1 != 0.0 {
                continue;
            }
            let (e1, e2, o) = order(test, f, kappa1);
            println!("{f:?}: {name}, T = 1: {e1:.3e} -> {e2:.3e}, order {o:.2} (expected 4)");
            if o < 3.5 {
                fails.push(format!("{f:?} {name}: order {o:.2}"));
            }
        }
    }
    assert!(fails.is_empty(), "{fails:?}");
}

/// With κ₁/α in the place of κ₁ (`divide_by_lapse`): the same order, for a damping that is weak and one that is strong
/// over the run (κ₁T = 0.1 and 1).
#[test]
fn damping_divided_by_the_lapse_keeps_the_order() {
    let mut fails = Vec::new();
    for f in Formulation::ALL.into_iter().filter(|f| f.has_damping()) {
        for kappa1 in [0.1, 1.0] {
            let (e1, e2, o) = order_damped(Testbed::GaugeWave { amplitude: 0.1 }, f, kappa1, true);
            println!("{f:?}: gauge wave A = 0.1, kappa1/alpha with kappa1 = {kappa1}, T = 1: {e1:.3e} -> {e2:.3e}, order {o:.2} (expected 4)");
            if o < 3.5 {
                fails.push(format!("{f:?} kappa1 = {kappa1}: order {o:.2}"));
            }
        }
    }
    assert!(fails.is_empty(), "{fails:?}");
}

/// Z4c with the metric's Γ in the Ricci tensor (`RicciGamma::FromMetric`), in the tests of this file with their marks: the gauge waves
/// and the Gowdy spacetimes. (Mark P8 of `verification/published-ricci/PLAN.md`.)
#[test]
fn z4c_with_the_metrics_gamma_in_the_ricci_tensor_keeps_the_order() {
    let mut fails = Vec::new();
    let wave = Testbed::GaugeWave { amplitude: 0.1 };
    for (test, kappa1) in [(wave, 0.0), (wave, 0.1), (wave, 1.0), (Testbed::ShiftedGaugeWave { amplitude: 0.1 }, 0.0), (Testbed::GowdyExpanding, 0.0), (Testbed::GowdyCollapsing, 0.0)] {
        let error = |rho: usize| {
            let r = TestbedRun { test, rho, t_end: 1.0, every: 1.0, eps_ko: 0.0, kappa1, divide_by_lapse: false, gauge: TestbedGauge::Specified, formulation: Formulation::Z4c };
            let mut last = None;
            run_with(&r, |p| p.with_ricci_gamma(RicciGamma::FromMetric), |row| last = Some(*row)).unwrap_or_else(|e| panic!("{test:?}: {e}"));
            last.unwrap().error.abs()
        };
        let (e1, e2, evolved) = (error(1), error(2), testbed_error(test, 1, Formulation::Z4c, kappa1, false));
        let o = (e1 / e2).log2();
        println!("Z4c, the metric's Γ: {test:?}, kappa1 = {kappa1}, T = 1: {e1:.3e} -> {e2:.3e}, order {o:.2} (expected 4); with the evolved Γ {evolved:.3e}");
        assert_ne!(e1, evolved, "{test:?}: the option changes nothing");
        if o < 3.5 {
            fails.push(format!("{test:?} kappa1 = {kappa1}: order {o:.2}"));
        }
    }
    assert!(fails.is_empty(), "{fails:?}");
}

/// The linear wave (A = 10⁻⁸): 4th order until round-off. At ρ = 2 the error (10⁻¹⁴) is tens of rounding units of
/// γ_zz ≈ 1, which flattens the measured order (Z4c and BSSN measure 3.1–3.4 in `testbeds::short_runs_converge`);
/// the assertion is the same as there: order > 2.8 and the error at round-off level.
#[test]
fn linear_wave_converges_for_every_formulation() {
    let mut fails = Vec::new();
    for f in Formulation::ALL {
        let (e1, e2, o) = order(Testbed::LinearWave, f, 0.0);
        println!("{f:?}: linear wave A = 1e-8, T = 1: {e1:.3e} -> {e2:.3e}, order {o:.2} (expected 4, round-off at rho = 2)");
        if o < 2.8 || e2 > 2e-14 {
            fails.push(format!("{f:?}: order {o:.2}, error {e2:e}"));
        }
    }
    assert!(fails.is_empty(), "{fails:?}");
}

/// Polarised Gowdy, expanding and collapsing: 4th order for all four formulations.
#[test]
fn gowdy_converges_for_every_formulation() {
    let mut fails = Vec::new();
    for f in Formulation::ALL {
        for test in [Testbed::GowdyExpanding, Testbed::GowdyCollapsing] {
            let (e1, e2, o) = order(test, f, 0.0);
            println!("{f:?}: {test:?}, T = 1: {e1:.3e} -> {e2:.3e}, order {o:.2} (expected 4)");
            if o < 3.5 {
                fails.push(format!("{f:?} {test:?}: order {o:.2}"));
            }
        }
    }
    assert!(fails.is_empty(), "{fails:?}");
}

/// Robust stability (Alcubierre et al. 2004): noise of amplitude 10⁻¹⁰ on flat space, ρ = 1, to T = 10 (the
/// 1000-crossing version is `roemer testbed`): max |γ_xx − 1| must not grow by more than 5× from t = 1 to t = 10.
#[test]
fn robust_stability_for_every_formulation() {
    for f in Formulation::ALL {
        let r = TestbedRun { test: Testbed::RobustStability, rho: 1, t_end: 10.0, every: 1.0, eps_ko: 0.0, kappa1: 0.0, divide_by_lapse: false, gauge: TestbedGauge::Specified, formulation: f };
        let mut rows = Vec::new();
        run(&r, |row| rows.push(*row)).unwrap_or_else(|e| panic!("{f:?}: robust stability: {e}"));
        let (d1, d10) = (rows[1].error, rows.last().unwrap().error);
        println!("{f:?}: robust stability, max |gamma_xx - 1| {d1:.2e} at t = 1 -> {d10:.2e} at t = 10");
        assert!(d10 < 5.0 * d1.max(1e-12), "{f:?}: noise grows {d1:e} -> {d10:e}");
    }
}

#[path = "common/teukolsky.rs"]
mod teukolsky;
use teukolsky::teukolsky_data;

/// The relative metric error of the Teukolsky wave within r ≤ 1.5 at t = 0.5 (box half-width 3, n points).
fn teukolsky_error(n: usize, formulation: Formulation, ricci: RicciGamma) -> f64 {
    let (half, t_end) = (3.0, 0.5);
    let h = 2.0 * half / (n - 1) as f64;
    let mut z = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
    z.fill_from_adm(teukolsky_data(0.0));
    let params = Z4cParams::default().with_damping(0.0, 0.0).with_gauge(Gauge::frozen()).with_formulation(formulation).with_ricci_gamma(ricci);
    let dt = 0.25 * h;
    let steps = (t_end / dt).round() as usize;
    for _ in 0..steps {
        z.step_rk4(dt, &params, 0.0);
    }
    let exact = teukolsky_data(steps as f64 * dt);
    let (mut e, mut scale): (f64, f64) = (0.0, 0.0);
    for ix in 0..n {
        for iy in 0..n {
            for iz in 0..n {
                let x = z.point(ix, iy, iz);
                if x[0] * x[0] + x[1] * x[1] + x[2] * x[2] > 1.5 * 1.5 {
                    continue;
                }
                let (ge, _, _, _) = exact(x);
                let chi = z.get(ix, iy, iz, Z_CHI);
                for c in 0..6 {
                    e = e.max((z.get(ix, iy, iz, Z_GT + c) / chi - ge[c]).abs());
                    let flat = if c == 0 || c == 3 || c == 5 { 1.0 } else { 0.0 };
                    scale = scale.max((ge[c] - flat).abs());
                }
            }
        }
    }
    e / scale
}

/// The Teukolsky wave for one formulation: 4th order (Z4c's own test is `z4c_grid`'s `teukolsky_wave_converges`).
fn teukolsky_converges(f: Formulation, ricci: RicciGamma) {
    let (e1, e2) = (teukolsky_error(30, f, ricci), teukolsky_error(60, f, ricci));
    let o = (e1 / e2).log2();
    println!("{f:?}: Teukolsky wave A = 1e-8, t = 0.5, n = 30/60: relative metric error {e1:.3e} -> {e2:.3e}, order {o:.2} (expected 4)");
    assert!(o > 3.5 && e2 < 1e-2, "{f:?}: order {o:.2}, error {e2:e}");
}

/// The Teukolsky wave on a Sommerfeld box with CCZ4 (one test per formulation: each takes about a minute).
#[test]
fn teukolsky_wave_converges_with_ccz4() {
    teukolsky_converges(Formulation::Ccz4, RicciGamma::Evolved);
}

#[test]
fn teukolsky_wave_converges_with_z4cc() {
    teukolsky_converges(Formulation::Z4cc, RicciGamma::Evolved);
}

#[test]
fn teukolsky_wave_converges_with_bssn() {
    teukolsky_converges(Formulation::Bssn, RicciGamma::Evolved);
}

/// Z4c with the metric's Γ in the Ricci tensor. (On this wave, of amplitude 10⁻⁸, the exchanged term is of second order: the test shows that nothing else changed.)
#[test]
fn teukolsky_wave_converges_with_the_metrics_gamma() {
    teukolsky_converges(Formulation::Z4c, RicciGamma::FromMetric);
}
