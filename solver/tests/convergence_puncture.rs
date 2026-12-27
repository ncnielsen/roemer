//! Convergence of the moving-puncture chain on a single black hole (D30; convergence audit of 19 Dec 2026, gap 9):
//! a Schwarzschild puncture (M = 1, Brill–Lindquist data), Z4c, 1+log slicing and the Gamma driver from the
//! pre-collapsed lapse, five nested levels on a box of half-width 24 M, finest spacing M/8, M/12 and M/16, to t = 15 M,
//! where the slice has settled to the trumpet. The known answer is the irreducible mass of the apparent horizon,
//! M_irr = 1. The order mixes the interior's 4th order with the interfaces' 2nd-order time interpolation and the
//! puncture's non-smoothness; expected about 3–4 (the website's recorded run: 3.5 from M/8 to M/16).
//!
//! The runs differ in the spacing only: the five boxes have the same half-widths (24, 12, 6, 3 and 1.5 M), and the
//! puncture sits at 0.4 of the finest spacing from a grid point along every axis. The horizon (coordinate radius 1.19 M
//! at the end) is found on level 4 (spacing twice the finest: M/4, M/6, M/8), the finest whose box holds the search.
//! On level 3 (M/2, M/3, M/4) the finder's interpolation dominates: M_irr = 0.99971, 0.99810 there, the first near 1
//! by a crossing (it swings between 0.9979 and 1.0022 from t = 10 to 15 M).
//!
//! Ignored: on the laptop (4 threads, under load) the M/8 run took 12 min and the M/12 run more than 50; the M/16 run
//! takes some hours there, so the test is for a many-core machine.
//!
//! `cargo test --release -p numerical-relativity --test convergence_puncture -- --ignored --nocapture`

use numerical_relativity::run::output::RunOutput;

/// The run file at coarse spacing `h0` with `points` per side (half-width 24 M).
fn run_file(h0: f64, points: usize) -> String {
    let offset = 0.4 * h0 / 16.0;
    format!(
        r#"format = 4
defaults = "0.16"
system = "vacuum"
[grid]
spacing = {h0}
points = {points}
levels = 5
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
bare_mass = 1.0
position = [{offset}, {offset}, {offset}]
[gauge]
initial = "pre_collapsed"
eta = 2.0
[evolution]
t_end = 15.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "horizon"
every = 5.0
body = 1
level = 4
r0 = 0.9
"#
    )
}

/// M_irr at t = 15 M of the run with finest spacing h0/16.
fn horizon_mass(h0: f64, points: usize) -> f64 {
    let clock = std::time::Instant::now();
    let rf = numerical_relativity::run::runfile::parse(&run_file(h0, points)).unwrap();
    let dir = std::env::temp_dir().join(format!("nr_puncture_convergence_{points}_{}", std::process::id()));
    numerical_relativity::run::runner::run(&rf, "bh", &dir, &[], |_| {}).unwrap();
    let o = RunOutput::read(&dir.join("bh.h5")).unwrap();
    let rows = o.series("horizon").unwrap().rows.clone();
    for r in &rows {
        println!("  finest M/{:.0}: t = {:5.1}  M_irr = {:.6}  mean radius {:.4}", 16.0 / h0, r[0], r[1], r[2]);
    }
    std::fs::remove_dir_all(&dir).ok();
    let last = rows.last().unwrap();
    assert!((last[0] - 15.0).abs() < 1e-9, "the last horizon is at t = {}", last[0]);
    println!("finest M/{:.0}: M_irr(15 M) = {:.6} ({:.0} s)", 16.0 / h0, last[1], clock.elapsed().as_secs_f64());
    last[1]
}

/// The horizon mass at three resolutions: the error |M_irr − 1| falls at order about 3–4 (asserted > 2.5), and the
/// self-convergence order from the three runs is printed beside it.
#[test]
#[ignore = "hours on 4 threads (M/16); run with --ignored on a many-core machine"]
fn single_puncture_horizon_mass_converges() {
    // finest M/8, M/12, M/16 (coarse 2, 4/3, 1)
    let runs = [(2.0, 25usize), (4.0 / 3.0, 37), (1.0, 49)];
    let m: Vec<f64> = runs.iter().map(|&(h0, p)| horizon_mass(h0, p)).collect();
    let e: Vec<f64> = m.iter().map(|v| (v - 1.0).abs()).collect();
    let (o1, o2) = ((e[0] / e[1]).ln() / 1.5f64.ln(), (e[1] / e[2]).ln() / (4.0f64 / 3.0).ln());
    let o_all = (e[0] / e[2]).log2();
    // self-convergence with spacings h, 2h/3, h/2: (M_8 − M_12)/(M_12 − M_16) = (1 − (2/3)^p)/((2/3)^p − (1/2)^p)
    let q = (m[0] - m[1]) / (m[1] - m[2]);
    let f = |p: f64| (1.0 - (2.0f64 / 3.0).powf(p)) / ((2.0f64 / 3.0).powf(p) - 0.5f64.powf(p)) - q;
    let (mut lo, mut hi) = (0.5, 8.0);
    let self_order = if f(lo) * f(hi) < 0.0 {
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if f(lo) * f(mid) <= 0.0 {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        0.5 * (lo + hi)
    } else {
        f64::NAN
    };
    println!(
        "single puncture, M_irr(15 M) at finest M/8, M/12, M/16: {:.6}, {:.6}, {:.6}; |M_irr - 1| {:.3e}, {:.3e}, {:.3e}; orders {o1:.2} (M/8 -> M/12), {o2:.2} (M/12 -> M/16), {o_all:.2} (M/8 -> M/16); self-convergence {self_order:.2}",
        m[0], m[1], m[2], e[0], e[1], e[2]
    );
    assert!(o_all > 2.5, "order {o_all:.2} from M/8 to M/16");
}
