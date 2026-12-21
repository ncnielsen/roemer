//! The radial F-mode of a stable TOV star on the refinement tree (decision D31: the unstable-star reproduction's resolution run replaced by
//! convergence tests of a stable TOV star with known oscillation frequencies). The star K = 100, Γ = 2, ρ_c = 1.28 ×
//! 10⁻³ (M = 1.400, M/R = 0.15) on two fixed levels ([`convergence::tov_tree`]), its F-mode excited by a small radial
//! velocity (v^i = −0.005 x^i/R), the central density sampled every coarse step for five F periods, F and the first overtone H1
//! fitted together with a cubic drift ([`convergence::fundamental_and_overtone`]). Reference values: with the spacetime fixed 2.686 and 4.549 kHz from the linear equation of
//! the radial modes (`benchmarks/tools/tov_cowling_modes.py`; on the exact modes' signal the fit is 0.07 % low, 0.3 % if the overtones are damped);
//! coupled to Einstein's equations 1.442 kHz (Font et al. 2002, Phys. Rev. D 65, 084024, Table II, perturbation code). Until
//! 19 Dec 2026 the test fitted one sinusoid over two periods, which the overtones pull 0.55 % low, against 2.701 kHz (a nonlinear code's value, Table I).
//! Measured (19 Dec 2026, spacetime fixed; on a card and, to 0.5, on the processor, equal): F 2.360, 2.617, 2.671 kHz at finest spacing 1, 0.5, 0.25 (−12.1,
//! −2.6, −0.56 %), orders 2.24 and 2.20, extrapolated 2.685; H1 3.832, 4.374, 4.481 kHz (−15.8, −3.9, −1.5 %).
//!
//! `NR_FMODE_SERIES=DIR` writes the central density's series. Five F periods on the finest grid take hours on a laptop, so the convergence runs are ignored (run them with
//! `--ignored`, or on a GPU); the regular test is the coarsest grid only.
use numerical_relativity::convergence::{self, TOV_F_COUPLED_KHZ, TOV_F_COWLING_KHZ, TOV_OVERTONES_COWLING_KHZ};
use std::time::Instant;

/// The F-mode frequency in kHz of the star with finest spacing `hf`, Cowling or coupled, over `periods` periods
/// of the reference frequency.
fn fmode_khz(hf: f64, cowling: bool, periods: f64) -> f64 {
    let t0 = Instant::now();
    let mut f = convergence::tov_tree(hf, cowling, -0.005);
    let f_ref = if cowling { TOV_F_COWLING_KHZ } else { TOV_F_COUPLED_KHZ };
    let t_end = periods / (f_ref * 1e3 * convergence::TIME_UNIT_S);
    let dt = 0.25 * 2.0 * hf;
    let steps = (t_end / dt).ceil() as usize;
    let (mut ts, mut rho) = (vec![0.0], vec![f.density_at([0.0; 3])]);
    for k in 1..=steps {
        f.step(dt).unwrap_or_else(|e| panic!("t = {}: {e}", k as f64 * dt));
        ts.push(k as f64 * dt);
        rho.push(f.density_at([0.0; 3]));
    }
    let [khz, h1] = convergence::fundamental_and_overtone(&ts, &rho, f_ref * 1e3 * convergence::TIME_UNIT_S, if cowling { convergence::H1_OVER_F_COWLING } else { convergence::H1_OVER_F_COUPLED }).map(convergence::to_khz);
    if let Ok(dir) = std::env::var("NR_FMODE_SERIES") {
        let rows: String = ts.iter().zip(&rho).map(|(t, r)| format!("{t} {r:e}\n")).collect();
        std::fs::write(format!("{dir}/central_density_{hf}_{cowling}.txt"), rows).expect("the series");
    }
    if cowling {
        println!("H1: {h1:.4} kHz ({:+.2} %)", 100.0 * (h1 / TOV_OVERTONES_COWLING_KHZ[0] - 1.0));
    }
    println!("TOV F-mode, {}, finest h = {hf}: {khz:.4} kHz (reference {f_ref}: {:+.2} %), to t = {t_end:.1} in {steps} steps, {:.0} s", if cowling { "Cowling" } else { "coupled to Z4c" }, 100.0 * (khz / f_ref - 1.0), t0.elapsed().as_secs_f64());
    khz
}

/// The coarsest grid (finest spacing 1, the star 8 cells in radius), Cowling: a regression check of the whole
/// chain at the coarse grid's accuracy (measured 19 Dec 2026: 2.360 kHz, −12.1 %; the convergence runs below show
/// the frequency approach the reference): within 25 %.
#[test]
fn tov_fmode_cowling_coarse() {
    let khz = fmode_khz(1.0, true, 5.0);
    assert!((khz / TOV_F_COWLING_KHZ - 1.0).abs() < 0.25, "{khz} kHz");
}

/// The finest spacings of a convergence run: `hs`, or those of the environment variable `NR_FMODE_SPACINGS`
/// (comma-separated, e.g. `1,0.5` to leave out the longest run).
fn convergence_of(cowling: bool, hs: &[f64]) {
    let given: Option<Vec<f64>> = std::env::var("NR_FMODE_SPACINGS").ok().map(|v| v.split(',').map(|x| x.trim().parse().expect("a spacing")).collect());
    let hs = given.as_deref().unwrap_or(hs);
    let f_ref = if cowling { TOV_F_COWLING_KHZ } else { TOV_F_COUPLED_KHZ };
    let errs: Vec<f64> = hs.iter().map(|&h| fmode_khz(h, cowling, 5.0) / f_ref - 1.0).collect();
    for (w, h) in errs.windows(2).zip(hs) {
        println!("order of the F-mode error from h = {h} to {}: {:.2}", h / 2.0, (w[0].abs() / w[1].abs()).log2());
    }
    let last = errs[errs.len() - 1];
    assert!(last.abs() < errs[0].abs(), "errors {errs:?}");
    if given.is_none() {
        assert!(last.abs() < 0.01, "errors {errs:?}");
    }
}

/// Cowling at finest spacings 1, 0.5, 0.25 (2 min on the processor at 0.5, 2 min on a card at 0.25).
#[test]
#[ignore = "hours on a laptop; run with --ignored or on a GPU"]
fn tov_fmode_cowling_converges() {
    convergence_of(true, &[1.0, 0.5, 0.25]);
}

/// Coupled to Z4c at finest spacings 1, 0.5, 0.25 (hours on a laptop).
#[test]
#[ignore = "hours on a laptop; run with --ignored or on a GPU"]
fn tov_fmode_coupled_converges() {
    convergence_of(false, &[1.0, 0.5, 0.25]);
}
