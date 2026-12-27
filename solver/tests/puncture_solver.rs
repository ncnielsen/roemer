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
const BINARY: &str = r#"format = 4
defaults = "0.16"
system = "vacuum"
[grid]
spacing = 2.0
points = 25
levels = 3
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
bare_mass = 0.483
position = [3.25, 0.25, 0.25]
momentum = [0.0, 0.133, 0.0]
[[initial_data.puncture]]
bare_mass = 0.483
position = [-3.25, 0.25, 0.25]
momentum = [0.0, -0.133, 0.0]
[gauge]
eta = 2.0
[evolution]
t_end = 2.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "constraints"
every = 0.5
[checkpoint]
keep_last = true
"#;

fn with_finite_differences() -> String {
    BINARY.replace("kind = \"punctures\"\n", "kind = \"punctures\"\nsolver = \"finite_difference\"\n")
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

/// The solver is part of the data: a checkpoint is not gone on from, nor branched, with a file that names another or leaves the choice
/// to the program; both messages name the key.
#[test]
fn a_checkpoint_keeps_its_solver() {
    let dir = scratch("puncture_solver");
    let run = |text: &str, tag: &str, opts: RunOptions| run_with(&parse(text).unwrap(), NAME, &dir.join(tag), &[], &opts.checkpoint_minutes(1e9), |_| {});
    run(&with_finite_differences(), "parts", RunOptions::default().stop_after_steps(Some(2))).unwrap();
    let spectral = BINARY.replace("kind = \"punctures\"", "kind = \"punctures\"\nsolver = \"spectral\"");
    for other in [BINARY, &spectral] {
        for (tag, from) in [("branch", Some(checkpoint_path(&dir.join("parts")))), ("parts", None)] {
            let e = run(other, tag, RunOptions::default().branch_from(from)).unwrap_err().to_string();
            assert!(e.contains("[initial_data] solver was \"finite_difference\""), "{e}");
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}
