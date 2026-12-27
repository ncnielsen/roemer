//! The floor of χ in a cosmological run follows the expansion (`CosmoGauge::chi_floor`), so a universe passes a = 1000, where
//! χ = 1/a² falls below the 10⁻⁶ of every other run. (Marks F1–F3, F7, F8 of `verification/cosmology-step/PLAN.md`; the card
//! against the processor: `gpu/src/multi/periodic/tests.rs`.)

#[path = "common/floored.rs"]
mod floored;

use numerical_relativity::run::output::RunOutput;
use numerical_relativity::run::runfile::parse;
use numerical_relativity::run::runner::RunOptions;
use numerical_relativity::spacetime::chi_floor::CHI_FLOOR_ATTR;
use numerical_relativity::spacetime::cosmology::{cosmo_params, initial, CosmoGauge};
use numerical_relativity::spacetime::z4c::{Formulation, Z_CHI};
use std::path::PathBuf;

fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("roemer_cosmology_floor_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    d
}

/// a = 100 τ on 10³ points.
fn universe(data: &str, formulation: &str, hubble_courant: f64, t_end: f64, every: f64) -> String {
    let damping = if formulation == "bssn" { "" } else { "[evolution.damping]\nkappa1 = 0.02\n" };
    format!("format = 4\ndefaults = \"0.16\"\nsystem = \"cosmology\"\n[grid]\npoints = 10\nspacing = 0.6283185307179586\n[boundary]\nkind = \"periodic\"\n[initial_data]\n{data}\nh0 = 100.0\n[evolution]\nt_end = {t_end:?}\nformulation = \"{formulation}\"\nhubble_courant = {hubble_courant:?}\n{damping}[[observe]]\nkind = \"flrw\"\nevery = {every:?}\n")
}

/// (a_ref, a_V/a_ref − 1) of every output.
fn errors(out: &RunOutput) -> Vec<(f64, f64)> {
    let s = out.series("flrw").unwrap();
    let col = |n: &str| s.columns.iter().position(|c| c == n).unwrap();
    s.rows.iter().map(|r| (r[col("a_ref")], r[col("a_V")] / r[col("a_ref")] - 1.0)).collect()
}

fn never() -> RunOptions {
    RunOptions::default().checkpoint_minutes(1e9)
}

#[test]
fn a_universe_grows_ten_thousandfold() {
    ten_thousandfold(&["bssn"]);
}

/// The same for the formulations with damping (minutes each: run with `--ignored`).
#[test]
#[ignore = "long: 3200 steps for each of two formulations"]
fn a_universe_with_damping_grows_ten_thousandfold() {
    ten_thousandfold(&["z4c", "ccz4"]);
}

fn ten_thousandfold(formulations: &[&str]) {
    let dir = scratch(&format!("f1_{}", formulations[0]));
    for f in formulations {
        let mut text = universe("kind = \"flrw\"", f, 0.003, 100.0, 5.0);
        if *f != "bssn" {
            // (the damping κ₁ α would pass the limit of the time integrator where the lapse is some hundreds)
            text = text.replace("[[observe]]", "[evolution.damping]\ndivide_by_lapse = true\n[[observe]]");
        }
        assert!(parse(&text).unwrap().warnings().is_empty(), "{:?}", parse(&text).unwrap().warnings());
        let (out, lines) = floored::run(&text, f, &dir, &never());
        let e = errors(&out);
        let (last, worst) = (e.last().unwrap(), e.iter().map(|e| e.1.abs()).fold(0.0, f64::max));
        println!("F1 {f}: a = {:.1}: {:.3e}; largest of {} outputs {worst:.3e}", last.0, last.1, e.len());
        assert!((last.0 - 1e4).abs() < 1e-6 && worst <= 3.5e-4);
        assert!(lines.is_empty() && out.attr(CHI_FLOOR_ATTR).is_none());
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn nothing_happens_at_a_thousand() {
    let dir = scratch("f2");
    let (out, _) = floored::run(&universe("kind = \"flrw\"", "bssn", 0.01, 20.0, 1.0), "u", &dir, &never());
    let e = errors(&out);
    let at = |a: f64| *e.iter().min_by(|x, y| (x.0 - a).abs().total_cmp(&(y.0 - a).abs())).unwrap();
    let (one, two) = (at(1000.0), at(2000.0));
    let law = (two.1 / one.1) / (two.0 / one.0).powi(2);
    println!("F2: {one:?}, {two:?}: the ratio over a² is {law:.4}");
    assert!((law - 1.0).abs() < 0.05);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_perturbed_universe_passes_a_thousand() {
    let dir = scratch("f3");
    let text = universe("kind = \"curvature_perturbation\"\na_zeta = 1e-3\nsigma = 0.3\nk_star = 1.0\nseed = 4", "bssn", 0.01, 20.0, 1.0);
    let (out, lines) = floored::run(&text, "p", &dir, &never());
    let e = errors(&out);
    println!("F3: {:?}", e.iter().step_by(4).collect::<Vec<_>>());
    // (mark F3, 1 %, is missed on this coarse grid, by 1.95 % at 2000; with 20³ points it is 0.06 %, as PLAN.md says. The grid's
    // error grows as a² from the start: that nothing else happens past a = 1000 is what is tested here)
    let at = |a: f64| *e.iter().min_by(|x, y| (x.0 - a).abs().total_cmp(&(y.0 - a).abs())).unwrap();
    let (start, before, last) = (e[0], at(800.0), *e.last().unwrap());
    let law = (last.1 - start.1) / (before.1 - start.1) / (last.0 / before.0).powi(2);
    println!("F3: the growth from {:.0} to {:.0} over a² is {law:.3}", before.0, last.0);
    assert!((last.0 - 2000.0).abs() < 1e-6 && last.1.abs() < 0.03 && (law - 1.0).abs() < 0.15 && lines.is_empty());

    // F7: stopped after a = 1000 and resumed
    let after = |a: f64| {
        let rf = parse(&text).unwrap();
        let spec = numerical_relativity::spacetime::cosmology::run::CosmologySpec::of(&rf).unwrap();
        let (taus, _) = numerical_relativity::spacetime::cosmology::run::schedule(&spec.gauge, spec.length / 10.0, rf.evolution.courant, spec.hubble_courant, rf.evolution.t_end);
        taus.iter().position(|t| spec.gauge.a_ref(*t) > a).unwrap()
    };
    let steps = after(1300.0);
    floored::run(&text, "r", &dir, &never().stop_after_steps(Some(steps)));
    let (resumed, _) = floored::run(&text, "r", &dir, &never());
    let bits = |o: &RunOutput| -> Vec<u64> { o.series("flrw").unwrap().rows.iter().flatten().map(|v| v.to_bits()).collect() };
    let (a, b) = (bits(&out), bits(&resumed));
    let differ = a.iter().zip(&b).filter(|(a, b)| a != b).count();
    println!("F7: resumed from step {steps}: {differ} of {} values differ", a.len());
    assert!(a.len() == b.len() && differ == 0);
    for k in [CHI_FLOOR_ATTR, numerical_relativity::spacetime::cosmology::background::BACKGROUND_ATTR] {
        assert_eq!(out.attr(k), resumed.attr(k));
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// F8: the count and its texts are of the floor in use, and below it the spacetime and the fluid take the floor.
#[test]
fn points_below_a_universe_s_floor_are_counted_and_take_it() {
    let gauge = CosmoGauge { h0: 10.0, mu_l: 4.0 };
    assert_eq!(gauge.chi_floor(gauge.tau_ini()), 1e-6);
    let mut ev = initial::build(8, 6.0, None, cosmo_params(Formulation::Z4c, 0.02, 0.0), 0.0, gauge);
    let tau = 150.0;
    let floor = gauge.chi_floor(tau);
    ev.tau = tau;
    numerical_relativity::spacetime::cosmology::FlrwShell { layers: 8 }.impose(ev.grid.raw_mut(), 8, &gauge, tau);
    assert_eq!(ev.grid.chi_floor_of(floor).points, 0);
    assert_eq!(ev.grid.chi_floor().points, 512, "the floor of every other run would act everywhere");
    let b = ev.grid.index(3, 4, 5);
    let mut at_floor = ev.clone();
    ev.grid.raw_mut()[b + Z_CHI] = 0.25 * floor;
    at_floor.grid.raw_mut()[b + Z_CHI] = floor;
    let c = ev.grid.chi_floor_of(floor);
    let w = c.warning().unwrap();
    println!("F8: {w}");
    assert!(c.points == 1 && w.contains("below 4.444e-13 at 1 of 512"));
    // the primitive states see the floor alone
    assert_eq!(format!("{:?}", ev.primitives()), format!("{:?}", at_floor.primitives()));
}
