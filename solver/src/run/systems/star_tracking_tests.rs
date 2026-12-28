/// One boosted boson star (the solitonic star of the head-on benchmark, σ₀ = 0.2, A = 0.17, r₉₉ ≈ 4.5) moving at 0.3
/// along x from x = −3: by t = 20 its centre has moved about 3 (the gauge slows it at first), out of the finest chain
/// box it started in (half-width 2). The star must be tracked and the box must follow: the `track` series moves along +x, and the finest box is centred
/// on it at the end (within one parent cell). Before tracking the boxes stayed where they were built (the head-on run
/// of 21 December 2026: its stars left their finest boxes about 55M after the start).
#[test]
fn the_finest_box_follows_a_moving_boson_star() {
    let text = r#"
format = 4
defaults = "0.16"
system = "complex_scalar"
[grid]
spacing = 2.0
points = 41
levels = 4
[grid.chains]
first_level = 4
points = 17
common_points = 41
[complex_scalar]
potential = "solitonic"
sigma0 = 0.2
[initial_data]
kind = "boson_star"
[[initial_data.star]]
central_amplitude = 0.17
position = [-3.0, 0.0, 0.0]
velocity = [0.3, 0.0, 0.0]
[gauge]
eta = 2.0
[evolution]
t_end = 20.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "noether"
every = 2.0
[[observe]]
kind = "track"
every = 2.0
[[observe]]
kind = "fields"
every = 20.0
fields = ["alpha"]
plane = "xy"
precision = "single"
"#;
    let rf = crate::run::runfile::parse(text).unwrap();
    let base = std::env::temp_dir().join(format!("nr_star_tracking_{}", std::process::id()));
    crate::run::runner::run_with(&rf, "bs", &base, &[], &crate::run::runner::RunOptions::default(), |_| {}).unwrap();
    let o = crate::run::output::RunOutput::read(&base.join("bs.h5")).unwrap();
    let _ = std::fs::remove_dir_all(&base);
    let track = o.series("track").unwrap();
    assert_eq!(track.columns, ["t", "x1", "y1", "z1"]);
    // the coordinate speed is not 0.3: the lapse and shift adjust first (on this grid the centre moves 0.12 per M at
    // the start, 0.18 per M at the end; the star itself is not resolved well enough to say more)
    let mut x0 = f64::NEG_INFINITY;
    for row in &track.rows {
        assert!(row[1] >= x0 - 1e-9, "the star tracked backwards: {:?}", track.rows);
        assert!(row[2].abs() < 1e-6 && row[3].abs() < 1e-6, "off the axis: {row:?}");
        x0 = row[1];
    }
    assert!(x0 > -0.5, "the star tracked only to x = {x0} by t = 20");
    // the finest box (level 4 of the fields observer's block list) at the last output: centred on the star, not at −3
    let blocks = o.series("fields_blocks").unwrap();
    let last = blocks.rows.iter().map(|r| r[0]).fold(0.0f64, f64::max);
    let fine: Vec<&Vec<f64>> = blocks.rows.iter().filter(|r| r[0] == last && r[1] == 4.0).collect();
    assert_eq!(fine.len(), 1, "one finest box: {fine:?}");
    let centre = fine[0][3] + fine[0][6] * (fine[0][7] - 1.0) / 2.0;
    assert!((centre - x0).abs() <= 0.5, "the finest box is centred at x = {centre}, the star at {x0}");
}

/// A checkpoint of a boson-star run with chains from before the stars were tracked (0.12) has an empty section
/// `controller/tracking`. Resuming it is a plain error that says why and what to do, not a panic.
#[test]
fn a_checkpoint_without_the_stars_positions_is_refused() {
    use crate::run::checkpoint::{read, save, Section};
    let text = r#"
format = 4
defaults = "0.16"
system = "complex_scalar"
[grid]
spacing = 1.2
points = 25
levels = 3
[grid.chains]
first_level = 3
points = 13
[complex_scalar]
potential = "mini"
[initial_data]
kind = "boson_star"
dr = 0.002
superposition = "plain"
[[initial_data.star]]
central_amplitude = 0.05
position = [-3.0, 0.0, 0.0]
[[initial_data.star]]
central_amplitude = 0.05
position = [3.0, 0.0, 0.0]
[gauge]
eta = 2.0
[evolution]
t_end = 1.2
[evolution.damping]
kappa1 = 0.02
"#;
    let rf = crate::run::runfile::parse(text).unwrap();
    let dir = std::env::temp_dir().join(format!("nr_star_checkpoint_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let opts = crate::run::runner::RunOptions::default();
    crate::run::runner::run_with(&rf, "bs", &dir, &[], &opts.clone().stop_after_steps(Some(1)), |_| {}).unwrap();
    let path = dir.join("checkpoints/bs.ckpt");
    let mut ck = read(&path, &|_| true).unwrap();
    let k = ck.sections.iter().position(|s| s.name == "controller/tracking").unwrap();
    assert_eq!(ck.sections[k].as_f64().unwrap().len(), 6, "two stars");
    ck.sections[k] = Section::f64("controller/tracking", 1, Vec::new());
    save(&ck, &path).unwrap();
    let e = crate::run::runner::run_with(&rf, "bs", &dir, &[], &opts, |_| {}).unwrap_err().to_string();
    let _ = std::fs::remove_dir_all(&dir);
    assert!(e.contains("positions of 0 stars") && e.contains("the run file has 2") && e.contains("from the run file"), "{e}");
}

/// A star with no point nearest to it is not found (it used to come back with its last place, as if found there), and
/// the log says it once.
#[test]
fn a_star_that_is_lost_is_said() {
    use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
    let mut r = crate::mesh::refinement_tree::RefinedTree::new(vec![vec![(Z4cGrid::new(9, 1.0, Z4cBoundary::Sommerfeld), [0.0; 3])]]).unwrap();
    r.levels[0][0].grid.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
    let places = [[1.0, 0.0, 0.0], [90.0, 0.0, 0.0]];
    assert_eq!(super::centroids(&r, 0, &places, &|_| Some(1.0)), [Some([0.0; 3]), None]);
    assert_eq!(super::centroids(&r, 0, &places, &|_| None), [None, None]);
    let mut lines = Vec::new();
    let mut log = |l: &str| lines.push(l.to_string());
    let mut env = crate::run::Env::new("x", None, crate::run::Clock { t0: 0.0, dt: 0.5, first: 0, steps: 9 }, &mut log);
    env.shared.tracked = places.to_vec();
    let mut lost = super::Lost::default();
    for found in [true, false, false, true, false, true] {
        lost.note(&mut env, 1, found, "nothing lies near");
    }
    drop(env);
    assert_eq!(lines.len(), 2, "{lines:?}");
    assert!(lines[0].contains("star 2 is not found: nothing lies near its last place (90.000, 0.000, 0.000)") && lines[1].contains("star 2 is found again"), "{lines:?}");
}
