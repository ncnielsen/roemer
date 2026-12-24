//! A star, on one level or refined, says in its log when its rest mass has changed (`run::systems::rest_mass_watch`): once, also
//! through a resume; a star that keeps its mass says nothing. Why it can change: the reset to the atmosphere of cells with
//! D ≤ `threshold` ρ_atm. A refined run's line names the path of its budget. (What is silent there: the tests in `rest_mass_watch.rs`.)

use numerical_relativity::run::output::RunOutput;
use numerical_relativity::run::runner::{run_with, RunOptions};
use std::path::{Path, PathBuf};

fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("roemer_rest_mass_warning_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    d
}

/// A TOV star on a coarse grid with a dense atmosphere, whose reset takes rest mass quickly (`threshold` 100), or hardly (1).
fn star(threshold: f64) -> String {
    format!(
        "format = 3\n[grid]\nspacing = 1.0\npoints = 25\n[initial_data]\nkind = \"tov\"\nk = 100.0\ngamma = 2.0\nrho_c = 1.28e-3\n[evolution]\nt_end = 4.0\ncowling = true\n[fluid.atmosphere]\nrho_atm = 1e-7\nthreshold = {threshold}\n[[observe]]\nkind = \"fluid\"\nevery = 0.5\n"
    )
}

/// The same on two levels, the finer one with the same spacing.
fn refined(threshold: f64) -> String {
    star(threshold).replace("spacing = 1.0\npoints = 25", "spacing = 2.0\npoints = 25\nlevels = 2")
}

/// The relative change of the rest mass at each output, and the lines of the log about it.
fn run(text: &str, name: &str, dir: &Path, opts: &RunOptions) -> (Vec<f64>, Vec<String>) {
    let rf = numerical_relativity::run::runfile::parse(text).unwrap();
    let mut lines = Vec::new();
    run_with(&rf, name, dir, &[], opts, |l| lines.push(l.to_string())).unwrap();
    let out = RunOutput::read(&dir.join(format!("{name}.h5"))).unwrap();
    let rows = &out.series("fluid").unwrap().rows;
    let change = rows.iter().map(|r| r[3] / rows[0][3] - 1.0).collect();
    (change, lines.into_iter().filter(|l| l.contains("warning: the rest mass")).collect())
}

/// `text(1.0)` keeps its rest mass and is silent; `text(100.0)` loses it and says so once, at the first output beyond the limit and not
/// again after a resume (`dt`: the time step). Returns the line.
fn once(name: &str, text: impl Fn(f64) -> String, dt: f64) -> String {
    let dir = scratch(name);
    let never = RunOptions::default().checkpoint_minutes(1e9);
    let (kept, silent) = run(&text(1.0), "kept", &dir, &never);
    let (lost, lines) = run(&text(100.0), "lost", &dir, &never);
    println!("threshold 1: {kept:?}\nthreshold 100: {lost:?}\n{lines:?}");
    // the premise: one star loses more than the limit, before the end, and the other does not
    assert!(kept.iter().all(|c| c.abs() < 5e-4), "{kept:?}");
    let first = lost.iter().position(|c| c.abs() > 5e-4).expect("the star loses rest mass");
    assert!(first > 0 && first + 2 < lost.len(), "{lost:?}");

    assert_eq!(lines.len(), 1, "said once: {lines:?}");
    assert!(lines[0].contains(&format!("t = {}:", 0.5 * first as f64)), "at the first output beyond the limit: {lines:?}");
    assert!(silent.is_empty(), "{silent:?}");

    // stopped after the warning and resumed: not said again
    let mut stop = never.clone();
    stop.stop_after_steps = Some(((0.5 * first as f64 + 1.0) / dt).round() as usize);
    run_stopped(&text(100.0), &dir, &stop);
    let (resumed, second) = run(&text(100.0), "resumed", &dir, &never);
    assert_eq!(resumed, lost);
    assert!(second.is_empty(), "{second:?}");
    let _ = std::fs::remove_dir_all(&dir);
    lines[0].clone()
}

#[test]
fn a_one_level_star_says_once_that_it_loses_rest_mass_also_after_a_resume() {
    let line = once("one", star, 0.25);
    assert!(line.contains("threshold × rho_atm = 1.0e-5"), "{line}");
}

#[test]
fn a_refined_star_says_the_same_and_names_the_path() {
    let line = once("refined", refined, 0.5);
    assert!(line.contains("threshold × rho_atm = 1.0e-5") && line.contains("floor (100 %)"), "{line}");
}

/// The first part of the resumed run; it must have warned.
fn run_stopped(text: &str, dir: &Path, stop: &RunOptions) {
    let (_, first) = run(text, "resumed", dir, stop);
    assert_eq!(first.len(), 1, "{first:?}");
}
