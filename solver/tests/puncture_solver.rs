//! Run files with one or two moving or spinning punctures that do not say how their data are solved: the solution is the spectral one, whatever
//! the grid; a checkpoint begun with finite differences goes on, and is branched only when the file names them.
//!
//! `cargo test --release -p numerical-relativity --test puncture_solver -- --nocapture`

#[path = "common/equality.rs"]
mod equality;

use equality::{assert_same, checkpoint_path, scratch, Ended, NAME};
use numerical_relativity::initial_data::punctures::BowenYork;
use numerical_relativity::initial_data::two_punctures::{SpectralResolution, TwoPunctures};
use numerical_relativity::run::runfile::parse;
use numerical_relativity::run::runner::{build, run_with, RunOptions};

/// Two holes on an orbit, with coarse boxes.
const BINARY: &str = r#"format = 3
[grid]
spacing = 2.0
points = 25
levels = 3
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
mass = 0.483
position = [3.25, 0.25, 0.25]
momentum = [0.0, 0.133, 0.0]
[[initial_data.puncture]]
mass = 0.483
position = [-3.25, 0.25, 0.25]
momentum = [0.0, -0.133, 0.0]
[evolution]
t_end = 2.0
[[observe]]
kind = "constraints"
every = 0.5
[checkpoint]
keep_last = true
"#;

fn with_finite_differences() -> String {
    BINARY.replace("kind = \"punctures\"\n", "kind = \"punctures\"\nsolver = \"finite-difference\"\n")
}

/// ψ − 1 at a corner region of the coarsest box, from its χ = ψ⁻⁴, over that of the solution on all of space: the mass seen far away.
fn mass_far_away(text: &str) -> f64 {
    let tree = build(&parse(text).unwrap()).unwrap();
    let hole = |x: f64, p: f64| BowenYork { mass: 0.483, position: [x, 0.25, 0.25], momentum: [0.0, p, 0.0], spin: [0.0; 3] };
    let exact = TwoPunctures::solve(&[hole(3.25, 0.133), hole(-3.25, -0.133)], SpectralResolution::default()).unwrap();
    // (the 6th point from every face: 14 from the middle on each axis)
    let (g, i, x) = (&tree.levels[0][0].grid, 5, -14.0);
    let psi = g.physical_metric_at(i, i, i)[0].powf(0.25);
    (psi - 1.0) / (exact.psi([x; 3]) - 1.0)
}

#[test]
fn the_data_are_the_solution_on_all_of_space() {
    let (now, fd) = (mass_far_away(BINARY), mass_far_away(&with_finite_differences()));
    println!("ψ − 1 far away over the exact one: {now:.6} by default, {fd:.6} with finite differences");
    assert!((now - 1.0).abs() < 1e-6, "{now}");
    assert!((fd - 1.0).abs() > 1e-3, "finite differences are not that good on this grid: {fd}");
}

#[test]
fn a_checkpoint_begun_with_finite_differences_goes_on() {
    let dir = scratch("puncture_solver");
    let old = with_finite_differences();
    // an earlier version read the file without the key as this one
    let unnamed = BINARY;
    let run = |text: &str, tag: &str, opts: RunOptions| {
        let mut log = Vec::new();
        let r = run_with(&parse(text).unwrap(), NAME, &dir.join(tag), &[], &opts.checkpoint_minutes(1e9), |l| log.push(l.to_string()));
        (r, log.join("\n"))
    };
    let stop = || RunOptions::default().stop_after_steps(Some(2));
    run(&old, "whole", RunOptions::default()).0.unwrap();
    run(&old, "parts", stop()).0.unwrap();
    // a branch keeps the state it starts from, and says which key differs
    let e = run(unnamed, "branch", RunOptions::default().branch_from(Some(checkpoint_path(&dir.join("parts"))))).0.unwrap_err().to_string();
    assert!(e.contains("solver"), "{e}");
    let (r, log) = run(unnamed, "parts", RunOptions::default());
    r.unwrap();
    assert!(log.contains("started with [initial_data] solver = \"finite-difference\""), "{log}");
    assert_same("begun with finite differences, resumed without the key", &Ended::read(&dir.join("whole")), &Ended::read(&dir.join("parts")));
    // a file that names the other solver does not go on
    run(&old, "named", stop()).0.unwrap();
    let e = run(&unnamed.replace("kind = \"punctures\"", "kind = \"punctures\"\nsolver = \"spectral\""), "named", RunOptions::default()).0.unwrap_err().to_string();
    assert!(e.contains("solver"), "{e}");
    let _ = std::fs::remove_dir_all(&dir);
}
