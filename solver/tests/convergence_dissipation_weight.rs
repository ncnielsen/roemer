//! Order of convergence with the dissipation times √χ (run-file key `[evolution] dissipation_weight`, `spacetime::dissipation_weight`): the
//! problems of `convergence_formulations.rs` with the same thresholds, here with dissipation (0.1, the default, and 0.5), each beside the
//! run with the plain dissipation. The moving feature through a refined box is in `convergence_refinement.rs`.
//!
//! `cargo test --release -p numerical-relativity --test convergence_dissipation_weight -- --nocapture`

use numerical_relativity::spacetime::dissipation_weight::DissipationWeight::{self, One, SqrtChi};
use numerical_relativity::spacetime::testbeds::{run_with, Testbed, TestbedGauge, TestbedRun};
use numerical_relativity::spacetime::z4c::{Formulation, Gauge, Z4cParams, Z_CHI, Z_GT};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

#[path = "common/teukolsky.rs"]
mod teukolsky;
use teukolsky::teukolsky_data;

/// The error of the last output (T = 1) of a testbed run.
fn testbed_error(test: Testbed, rho: usize, formulation: Formulation, kappa1: f64, eps_ko: f64, weight: DissipationWeight) -> f64 {
    let r = TestbedRun { test, rho, t_end: 1.0, every: 1.0, eps_ko, kappa1, divide_by_lapse: false, gauge: TestbedGauge::Specified, formulation };
    let mut last = None;
    run_with(&r, |p| p.with_dissipation_weight(weight), |row| last = Some(*row)).unwrap_or_else(|t| panic!("{formulation:?} {test:?}: not finite at t = {t}"));
    last.unwrap().error.abs()
}

/// Gauge wave (undamped and damped), shifted gauge wave, Gowdy expanding (whose lapse is prescribed) and collapsing.
#[test]
fn testbeds_converge_for_every_formulation() {
    let mut fails = Vec::new();
    for f in Formulation::ALL {
        for (name, test, kappa1) in [
            ("gauge wave A = 0.1", Testbed::GaugeWave { amplitude: 0.1 }, 0.0),
            ("gauge wave A = 0.1, kappa1 = 0.1", Testbed::GaugeWave { amplitude: 0.1 }, 0.1),
            ("shifted gauge wave A = 0.1", Testbed::ShiftedGaugeWave { amplitude: 0.1 }, 0.0),
            ("Gowdy, expanding", Testbed::GowdyExpanding, 0.0),
            ("Gowdy, collapsing", Testbed::GowdyCollapsing, 0.0),
        ] {
            // BSSN has no constraint damping: the damped run is the undamped one
            if f == Formulation::Bssn && kappa1 != 0.0 {
                continue;
            }
            for sigma in [0.1, 0.5] {
                let [(e1, e2), (p1, p2)] = [SqrtChi, One].map(|w| (testbed_error(test, 1, f, kappa1, sigma, w), testbed_error(test, 2, f, kappa1, sigma, w)));
                let (o, plain) = ((e1 / e2).log2(), (p1 / p2).log2());
                println!("{f:?}: {name}, dissipation {sigma}, T = 1, weighted: {e1:.3e} -> {e2:.3e}, order {o:.2}; not weighted: {p1:.3e} -> {p2:.3e}, order {plain:.2} (expected 4)");
                if o < 3.5 {
                    fails.push(format!("{f:?} {name}, dissipation {sigma}: order {o:.2} (not weighted {plain:.2})"));
                }
                // (else the weight would not have reached the run)
                if e1 == p1 {
                    fails.push(format!("{f:?} {name}, dissipation {sigma}: the weight changes nothing"));
                }
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// The relative metric error of the Teukolsky wave within r ≤ 1.5 at t = 0.5 (box half-width 3, n points).
fn teukolsky_error(n: usize, formulation: Formulation, sigma: f64, weight: DissipationWeight) -> f64 {
    let (half, t_end) = (3.0, 0.5);
    let h = 2.0 * half / (n - 1) as f64;
    let mut z = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
    z.fill_from_adm(teukolsky_data(0.0));
    let params = Z4cParams::default().with_damping(0.0, 0.0).with_gauge(Gauge::frozen()).with_formulation(formulation).with_dissipation_weight(weight);
    let dt = 0.25 * h;
    let steps = (t_end / dt).round() as usize;
    for _ in 0..steps {
        z.step_rk4(dt, &params, sigma);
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

/// The Teukolsky wave on a Sommerfeld box (three dimensions, outer band), n = 30 and 60: Z4c and BSSN. (Its χ is 1 to 10⁻⁸, so this
/// tests the path with the outer band and not the weight's size.)
#[test]
fn teukolsky_wave_converges() {
    for f in [Formulation::Z4c, Formulation::Bssn] {
        for sigma in [0.1, 0.5] {
            let [(e1, e2), (p1, p2)] = [SqrtChi, One].map(|w| (teukolsky_error(30, f, sigma, w), teukolsky_error(60, f, sigma, w)));
            let o = (e1 / e2).log2();
            println!("{f:?}, dissipation {sigma}: Teukolsky wave A = 1e-8, t = 0.5, n = 30/60: relative metric error {e1:.3e} -> {e2:.3e}, order {o:.2}; not weighted {:.2} (expected 4)", (p1 / p2).log2());
            assert!(o > 3.5 && e2 < 1e-2, "{f:?}, {sigma}: order {o:.2}, error {e2:e}");
        }
    }
}
