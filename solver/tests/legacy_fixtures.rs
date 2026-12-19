//! The old-format readers (`checkpoint::legacy`, 0.10 step 1, C1.3) on the fixture checkpoints the 0.9 loops wrote
//! (`fixtures/`, P0.1): each converts to a valid 0.10 container whose identity is the run file's version 1, whose
//! clock is the step it was written at, and whose sections agree with the run file's layout and observers.

mod golden;

use numerical_relativity::run::checkpoint::legacy::{self, Format};
use numerical_relativity::run::checkpoint::{identity_v1, Checkpoint};
use numerical_relativity::run::output::RunOutput;
use numerical_relativity::run::runfile::RunFile;

fn case_rf(name: &str) -> RunFile {
    let c = golden::cases().into_iter().find(|c| c.name == name).unwrap();
    numerical_relativity::run::runfile::parse(&c.text).unwrap()
}

fn clock(ck: &Checkpoint, k: &str) -> f64 {
    f64::from_bits(u64::from_str_radix(ck.header["clock"][k].as_str().unwrap(), 16).unwrap())
}

/// Read fixture `name` with its run file: the format, the identity (version 1, the run file's), the step, the
/// container round trip and the output; returns the checkpoint.
fn read(name: &str, format: Format, step: usize) -> (Checkpoint, RunFile, RunOutput) {
    let rf = case_rf(name);
    let l = legacy::read_file(&golden::fixture_path(name), Some(&rf)).unwrap();
    assert_eq!(l.format, format);
    assert_eq!(l.identity_v1, identity_v1::forms(&rf)[0], "{name}: the fixture's identity is the run file's version 1");
    let ck = l.checkpoint;
    assert_eq!(ck.header["identity"]["text"].as_str(), Some(l.identity_v1.as_str()));
    assert_eq!(ck.header["clock"]["step"].as_integer(), Some(step as i64), "{name}");
    assert_eq!(ck.header["legacy"]["format"].as_str(), Some(format.name()));
    assert_eq!(Checkpoint::from_bytes(&ck.to_bytes().unwrap(), &|_| true).unwrap(), ck, "{name}: container round trip");
    assert!(ck.non_finite().is_none(), "{name}: a 0.9 checkpoint is finite");
    let out = RunOutput::from_bytes(ck.section("output").unwrap().as_bytes().unwrap().to_vec()).unwrap();
    // every observer has its section
    for (i, o) in rf.observe.iter().enumerate() {
        assert!(ck.section(&format!("observer/{i}/{}", o.kind)).is_some(), "{name}: observer {i}");
    }
    (ck, rf, out)
}

/// The tree's sections agree with the layout: one value block per point of every box (the same number of values per
/// point), a presence flag per box for the earlier states.
fn check_tree(ck: &Checkpoint) -> Vec<Vec<(usize, [f64; 3], usize)>> {
    let lay = legacy::layout(ck.section("tree.layout").unwrap()).unwrap();
    let points: usize = lay.iter().flatten().map(|(n, _, _)| n * n * n).sum();
    let fields = ck.section("tree.fields").unwrap().as_f64().unwrap().len();
    assert_eq!(fields % points, 0, "{fields} values for {points} points");
    let present = ck.section("tree.older.present").unwrap().as_bytes().unwrap();
    assert_eq!(present.len(), lay.iter().map(Vec::len).sum::<usize>());
    // (a box's earlier state is kept on boxes with children, for their children's time interpolation)
    let older = ck.section("tree.older").unwrap().as_f64().unwrap();
    assert_eq!(older.is_empty(), present.iter().all(|p| *p == 0));
    lay
}

#[test]
fn nrckpt05_vacuum() {
    let (ck, rf, out) = read("fx_vacuum", Format::Nrckpt05, 3);
    assert_eq!(ck.header["system"].as_str(), Some("vacuum_tree"));
    let lay = check_tree(&ck);
    assert_eq!(lay.iter().map(Vec::len).collect::<Vec<_>>(), [1, 2], "one chain box per puncture");
    let dt = rf.evolution.courant * rf.grid.spacing;
    assert_eq!(clock(&ck, "t").to_bits(), (3.0 * dt).to_bits());
    assert_eq!(ck.section("controller/tracking").unwrap().as_f64().unwrap().len(), 6);
    // the common horizon was searched and not found: the search waits for the punctures to come closer (state 1)
    let h = ck.section("observer/2/horizon").unwrap().as_f64().unwrap();
    assert_eq!(h[h.len() - 2], 1.0, "{h:?}");
    assert_eq!(out.series("track").unwrap().rows.len(), 3);
}

#[test]
fn nrckfl01_star() {
    let (ck, rf, out) = read("tov_tracers_fields", Format::Nrckfl01, 2);
    assert_eq!(ck.header["system"].as_str(), Some("point_star"));
    let n = rf.grid.points;
    assert_eq!(ck.section("grid.fields").unwrap().as_f64().unwrap().len() % (n * n * n), 0);
    let (u, q) = (ck.section("fluid.u").unwrap().as_f64().unwrap(), ck.section("fluid.q").unwrap().as_f64().unwrap());
    assert!(u.len() == q.len() && u.len() % 5 == 0 && !u.is_empty());
    let dt = rf.evolution.courant * rf.grid.spacing;
    assert_eq!(clock(&ck, "t").to_bits(), (2.0 * dt).to_bits());
    // the tracers' state follows next and the horizon radius
    assert!(ck.section("observer/5/tracers").unwrap().as_f64().unwrap().len() > 2);
    assert_eq!(ck.section("observer/0/fluid").unwrap().as_f64().unwrap().len(), 2);
    assert_eq!(out.series("fluid").unwrap().rows.len(), 2, "t = 0, 0.25");
}

#[test]
fn nrckft01_refined_collapse_with_horizon_and_excision() {
    let step = golden::REFINED_COLLAPSE_FIXTURE_STEP;
    let (ck, rf, out) = read("refined_collapse", Format::Nrckft01, step);
    assert_eq!(ck.header["system"].as_str(), Some("fluid_tree"));
    check_tree(&ck);
    // the excised radius and the horizons' centres lifted from the output's attributes, bit for bit
    let r = ck.section("controller/excision").unwrap().as_f64().unwrap();
    assert_eq!(r[0].to_bits(), out.attr("excision_radius").unwrap().parse::<f64>().unwrap().to_bits());
    assert!(r[0] > 0.5, "a horizon was found before the fixture's step: {}", r[0]);
    assert_eq!(ck.section("controller/horizon_centres").unwrap().as_f64().unwrap().len(), 3 * rf.observe.len());
    // the horizon observer's last radius is the excised one or smaller
    let h = ck.section("observer/1/horizon").unwrap().as_f64().unwrap();
    assert!(h[1] > 0.0 && h[1] <= r[0], "{h:?}");
    assert!(ck.section("observer/2/tracers").unwrap().as_f64().unwrap().len() > 2);
    assert_eq!(clock(&ck, "t0"), 0.0);
}

#[test]
fn nrckft01_of_a_branch() {
    let (ck, rf, out) = read("branch_courant", Format::Nrckft01, 2);
    check_tree(&ck);
    // the branch's clock: from the checkpoint's time (branch_t0), with its own time step
    let t0 = clock(&ck, "t0");
    assert_eq!(t0.to_bits(), out.attr("branch_t0").unwrap().parse::<f64>().unwrap().to_bits());
    let dt = rf.evolution.courant * rf.grid.spacing;
    assert_eq!(clock(&ck, "dt").to_bits(), dt.to_bits());
    assert_eq!(ck.header["clock"]["steps"].as_integer(), Some(((rf.evolution.t_end - t0) / dt).round() as i64));
    assert_eq!(clock(&ck, "t").to_bits(), (t0 + 2.0 * dt).to_bits());
}

#[test]
fn simulation_v3_of_the_pump() {
    let l = legacy::read_file(&golden::fixtures_dir().join("pump_nonlinear.ckpt"), None).unwrap();
    assert_eq!(l.format, Format::SimulationV3);
    assert!(l.identity_v1.starts_with("nonlinear: PhaseCConfig {"), "{}", l.identity_v1);
    let ck = l.checkpoint;
    assert_eq!(ck.header["system"].as_str(), Some("single_grid"));
    assert_eq!(ck.header["clock"]["step"].as_integer(), Some(4));
    assert_eq!(ck.section("grid.data").unwrap().as_f64().unwrap().len() % (17 * 17 * 17), 0);
    assert_eq!(ck.section("simulation.meta").unwrap().as_f64().unwrap().len(), 2, "the CTT mass and iterations");
    assert!(ck.section("observer/0/simulation").is_some());
    assert_eq!(Checkpoint::from_bytes(&ck.to_bytes().unwrap(), &|_| true).unwrap(), ck);
}
