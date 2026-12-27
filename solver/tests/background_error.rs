//! A cosmological run says when its time steps do not follow the expansion (`cosmology::background`): the estimate against the
//! grid, in a homogeneous and in a perturbed universe; the log, the output, a resume and `roemer check`. The marks are in
//! `verification/cosmology-step/PLAN.md`.

use numerical_relativity::run::output::RunOutput;
use numerical_relativity::run::runfile::{is_run_file, parse};
use numerical_relativity::run::runner::{run_with, RunOptions};
use numerical_relativity::spacetime::cosmology::background::{Background, BackgroundError, BACKGROUND_ATTR, BACKGROUND_TOLERANCE};
use numerical_relativity::spacetime::cosmology::run::{initial_state, schedule, CosmologySpec};
use numerical_relativity::spacetime::cosmology::{cosmo_params, CosmoGauge, COSMO_FIELDS};
use numerical_relativity::spacetime::z4c::{Formulation, Z_ALPHA, Z_CHI, Z_KHAT};
use std::path::{Path, PathBuf};

const GAUGE: CosmoGauge = CosmoGauge { h0: 10.0, mu_l: 4.0 };

/// h0 = 10 on 10³ points of a box of side 2π.
fn flrw(c_h: f64, t_end: f64, formulation: &str) -> String {
    let damping = if formulation == "bssn" { "" } else { "[evolution.damping]\nkappa1 = 0.02\n" };
    format!("format = 4\ndefaults = \"0.16\"\nsystem = \"cosmology\"\n[grid]\npoints = 10\nspacing = 0.6283185307179586\n[boundary]\nkind = \"periodic\"\n[initial_data]\nkind = \"flrw\"\nh0 = 10.0\n[evolution]\nt_end = {t_end:?}\nformulation = \"{formulation}\"\nhubble_courant = {c_h}\n{damping}[[observe]]\nkind = \"flrw\"\nevery = 0.5\n")
}

/// Mark 1: the one point is the grid's homogeneous universe.
#[test]
fn one_point_equals_the_grid() {
    for f in ["bssn", "z4c", "ccz4"] {
        let rf = parse(&flrw(0.1, 6.0, f)).unwrap();
        let spec = CosmologySpec::of(&rf).unwrap();
        let mut ev = initial_state(&rf, &spec);
        let mut b = Background::new(ev.params, spec.gauge);
        let dts = schedule(&spec.gauge, ev.grid.h(), 0.25, 0.1, 6.0).1;
        for dt in &dts {
            ev.step(*dt);
            b.step(*dt);
        }
        let grid = &ev.grid.raw()[..COSMO_FIELDS];
        let differ = [Z_CHI, Z_KHAT, Z_ALPHA].map(|k| (b.u[k] / grid[k] - 1.0).abs());
        println!("{f}: {} steps to a = {:.1}: chi, K, alpha differ by {differ:?}; errors of a and H {:?}", dts.len(), spec.gauge.a_ref(b.tau), b.errors());
        assert!(differ.iter().all(|d| *d < 1e-10), "{f}: {differ:?}");
    }
}

fn estimate(c_h: f64, t_end: f64) -> BackgroundError {
    BackgroundError::of(cosmo_params(Formulation::Bssn, 0.0, 0.0), GAUGE, &schedule(&GAUGE, std::f64::consts::TAU / 10.0, 0.25, c_h, t_end).1)
}

/// Mark 2: the errors of the scale factor that a run on the grid showed at these times (`hubble_courant` 0.1).
#[test]
fn the_estimate_gives_the_errors_seen() {
    for (tau, seen) in [(10.2257, -2.896e-2), (60.1770, -5.395e-1)] {
        let e = estimate(0.1, tau);
        println!("tau = {}: {:.4e}, seen {seen:.4e}", e.end_at, e.end[0]);
        assert!((e.end[0] / seen - 1.0).abs() < 0.01, "{e:?}");
        assert!(e.largest >= e.end[0].abs() && e.passed.unwrap() < tau);
    }
}

/// Mark 3.
#[test]
fn the_estimate_falls_with_the_fourth_power_of_the_step() {
    let (a, b) = (estimate(0.02, 5.0), estimate(0.01, 5.0));
    let order = (a.end[0] / b.end[0]).log2();
    println!("a = 50: {:.3e}, {:.3e}: order {order:.2}", a.end[0], b.end[0]);
    assert!((3.8..4.3).contains(&order));
}

fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("roemer_background_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    d
}

fn run(text: &str, name: &str, dir: &Path, stop: Option<usize>) -> (RunOutput, Vec<String>) {
    let mut lines = Vec::new();
    run_with(&parse(text).unwrap(), name, dir, &[], &RunOptions::default().checkpoint_minutes(1e9).stop_after_steps(stop), |l| lines.push(l.to_string())).unwrap();
    (RunOutput::read(&dir.join(format!("{name}.h5"))).unwrap_or_default(), lines.into_iter().filter(|l| l.contains("too long for the expansion")).collect())
}

/// Mark 4: in a perturbed universe the proper-volume scale factor changes with the time step as the estimate says.
#[test]
fn the_estimate_holds_in_a_perturbed_universe() {
    let text = |c: f64| {
        format!("format = 4\ndefaults = \"0.16\"\nsystem = \"cosmology\"\n[grid]\npoints = 12\nspacing = 0.5235987755982988\n[boundary]\nkind = \"periodic\"\n[initial_data]\nkind = \"curvature_perturbation\"\na_zeta = 1e-2\nsigma = 0.05\nk_star = 3.0\nh0 = 100.0\nseed = 1\n[evolution]\nt_end = 1.0\ndissipation = 0.0\nformulation = \"bssn\"\nhubble_courant = {c}\n[[observe]]\nkind = \"flrw\"\nevery = 0.5\n")
    };
    let dir = scratch("perturbed");
    let a_v = |c: f64, name: &str| *run(&text(c), name, &dir, None).0.series("flrw").unwrap().rows.last().unwrap().get(1).unwrap();
    let estimate = |c: f64| {
        let rf = parse(&text(c)).unwrap();
        let spec = CosmologySpec::of(&rf).unwrap();
        BackgroundError::of(cosmo_params(Formulation::Bssn, 0.0, 0.0), spec.gauge, &schedule(&spec.gauge, 0.5235987755982988, 0.25, c, 1.0).1).end[0]
    };
    let measured = a_v(0.1, "coarse") / a_v(0.01, "fine") - 1.0;
    let said = (1.0 + estimate(0.1)) / (1.0 + estimate(0.01)) - 1.0;
    println!("a_V at tau = 1, hubble_courant 0.1 against 0.01: {measured:.4e}; the estimate {said:.4e}");
    assert!((measured / said - 1.0).abs() < 0.1);
    let _ = std::fs::remove_dir_all(&dir);
}

/// Marks 5 and 6: said once, through a resume, in the check, with a `hubble_courant` that cures it; and not below the tolerance.
#[test]
fn a_run_says_it_once_and_the_cure_works() {
    let dir = scratch("said");
    let bad = flrw(0.1, 6.0, "bssn");
    let check = parse(&bad).unwrap().warnings();
    assert_eq!(check.len(), 1, "{check:?}");
    let (straight, lines) = run(&bad, "straight", &dir, None);
    println!("{lines:?}");
    assert_eq!(lines, [format!("straight: {}", check[0])]);
    let text = straight.attr(BACKGROUND_ATTR).unwrap();
    assert!(check[0].contains(text));
    let (first, second) = (run(&bad, "resumed", &dir, Some(20)).1, run(&bad, "resumed", &dir, None));
    assert_eq!((first.len(), second.1.len()), (1, 0));
    assert_eq!(second.0.attr(BACKGROUND_ATTR), Some(text));

    let good = check[0].split("hubble_courant = ").nth(1).unwrap().split(' ').next().unwrap().parse::<f64>().unwrap();
    let rf = parse(&flrw(good, 6.0, "bssn")).unwrap();
    assert!(rf.warnings().is_empty(), "{:?}", rf.warnings());
    let (out, lines) = run(&flrw(good, 6.0, "bssn"), "cured", &dir, None);
    assert!(out.attr(BACKGROUND_ATTR).is_none() && lines.is_empty());
    let last = out.series("flrw").unwrap().rows.last().unwrap().clone();
    println!("hubble_courant = {good}: a_V/a_ref - 1 = {:.2e}", last[1] / last[5] - 1.0);
    assert!((last[1] / last[5] - 1.0).abs() < BACKGROUND_TOLERANCE);
    let _ = std::fs::remove_dir_all(&dir);
}

/// Marks 6 and 8: no run file of the repository is warned about, and the check is quick.
#[test]
fn the_repository_s_universes_follow_the_expansion() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../verification/scalar-induced-gw/runs");
    if !dir.is_dir() {
        println!("skipped: not in the repository");
        return;
    }
    let mut n = 0;
    for f in std::fs::read_dir(dir).unwrap().flatten().map(|e| e.path()).filter(|p| p.extension().is_some_and(|e| e == "toml")) {
        let text = std::fs::read_to_string(&f).unwrap();
        if !is_run_file(&text) {
            continue;
        }
        let rf = parse(&text).unwrap();
        let start = std::time::Instant::now();
        let warnings = rf.warnings();
        let spent = start.elapsed().as_secs_f64();
        let spec = CosmologySpec::of(&rf).unwrap();
        let dts = schedule(&spec.gauge, spec.length / rf.grid.points as f64, rf.evolution.courant, spec.hubble_courant, rf.evolution.t_end).1;
        let e = BackgroundError::of(cosmo_params(rf.gauge.params.formulation, 0.0, 0.0), spec.gauge, &dts);
        println!("{}: {} steps, a = {:.0}, largest error {:.2e}, checked in {spent:.4} s", f.file_name().unwrap().to_string_lossy(), dts.len(), spec.gauge.a_ref(e.end_at), e.largest);
        assert!(warnings.is_empty(), "{warnings:?}");
        assert!(spent < 1.0);
        n += 1;
    }
    assert!(n >= 6);
}
