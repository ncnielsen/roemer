//! The one run loop (0.10 step 1, phase 2): checkpoints in the 0.10 container, resumes from 0.9 checkpoints keeping a
//! `.ckpt.v09` copy, the header's identity, clock and lineage.

mod golden;

use numerical_relativity::run::checkpoint::{self, legacy};
use numerical_relativity::run::resume::{self, SavedIdentity};
use numerical_relativity::run::runner::{run_with, RunOptions};

fn case(name: &str) -> golden::Case {
    golden::cases().into_iter().find(|c| c.name == name).unwrap()
}

/// Resume the 0.9 fixture of `name`, stopping one step later: the 0.9 file is kept as `<name>.ckpt.v09` (once), the
/// new checkpoint is the 0.10 container of `system`, with identity version 2, the clock at the stop and the lineage
/// naming the 0.9 format and the resume.
fn resume_keeps_a_v09_copy(name: &str, system: &str, format: &str) {
    let c = case(name);
    let step = c.fixture.unwrap();
    let dir = golden::scratch(&format!("loop_{name}"));
    let out = dir.join("out");
    let ck = out.join(format!("checkpoints/{name}.ckpt"));
    std::fs::create_dir_all(ck.parent().unwrap()).unwrap();
    std::fs::copy(golden::fixture_path(name), &ck).unwrap();
    let rf = numerical_relativity::run::runfile::parse(&c.text).unwrap();
    let opts = RunOptions::default().checkpoint_minutes(1e9).stop_after_steps(Some(step + 1));
    let attrs = [("version", "TEST"), ("git_commit", "c0ffee")];
    golden::in_pool(c.serial, || run_with(&rf, name, &out, &attrs, &opts, |l| println!("{l}"))).unwrap();
    let v09 = resume::v09_path(&ck);
    assert_eq!(std::fs::read(&v09).unwrap(), std::fs::read(golden::fixture_path(name)).unwrap(), "{name}: the 0.9 file kept as .ckpt.v09");
    assert!(legacy::detect(&std::fs::read(&v09).unwrap()).is_some());
    let op = resume::open(&ck, Some(&rf), false, &mut |_| {}).unwrap().unwrap();
    assert!(op.legacy.is_none(), "{name}: the new checkpoint is the 0.10 container");
    assert_eq!(op.system(), Some(system));
    assert_eq!(op.clock.step, step + 1);
    assert!(matches!(op.identity, SavedIdentity::V2(_)));
    let lineage = op.ck.header["lineage"].as_table().unwrap();
    assert_eq!(lineage["started_by"]["format"].as_str(), Some(format));
    assert_eq!(lineage["resumed_by"].as_array().unwrap()[0]["version"].as_str(), Some("TEST"));
    assert_eq!(op.ck.header["writer"]["version"].as_str(), Some("TEST"));
    assert!(op.ck.non_finite().is_none());
    // the previous file is the 0.9 one (the first 0.10 checkpoint renamed it); the copy stays when the run goes on
    assert!(legacy::detect(&std::fs::read(checkpoint::prev_path(&ck)).unwrap()).is_some());
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_vacuum_resume_from_0_9_keeps_a_copy() {
    resume_keeps_a_v09_copy("fx_vacuum", "vacuum_tree", "NRCKPT05");
}

#[test]
fn a_one_level_star_resume_from_0_9_keeps_a_copy() {
    resume_keeps_a_v09_copy("tov_tracers_fields", "point_star", "NRCKFL01");
}

#[test]
fn a_refined_resume_from_0_9_keeps_a_copy() {
    resume_keeps_a_v09_copy("refined_collapse", "fluid_tree", "NRCKFT01");
}

/// `--from` for `name`: a branch with the same run file from the checkpoint at `step` writes the straight run's
/// rows from the checkpoint's time on, computationally equivalent (identical to the last bit); a branch with another
/// Courant factor runs to the end with its steps counted from the checkpoint's time.
fn branch_equals_the_straight_run(name: &str, step: usize, series: &[&str]) {
    let c = case(name);
    let rf = numerical_relativity::run::runfile::parse(&c.text).unwrap();
    let dir = golden::scratch(&format!("branch_{name}"));
    let (a, b) = (dir.join("straight"), dir.join("stopped"));
    golden::in_pool(c.serial, || {
        run_with(&rf, name, &a, &[], &RunOptions::default().checkpoint_minutes(1e9), |_| {}).unwrap();
        run_with(&rf, name, &b, &[], &RunOptions::default().checkpoint_minutes(1e9).stop_after_steps(Some(step)), |_| {}).unwrap();
    });
    let ck = dir.join(format!("{name}_step{step}.ckpt"));
    std::fs::rename(b.join(format!("checkpoints/{name}.ckpt")), &ck).unwrap();
    let same = dir.join("same");
    golden::in_pool(c.serial, || run_with(&rf, name, &same, &[], &RunOptions::default().branch_from(Some(ck.clone())), |l| println!("{l}"))).unwrap();
    let (oa, os) = (numerical_relativity::run::output::RunOutput::read(&a.join(format!("{name}.h5"))).unwrap(), numerical_relativity::run::output::RunOutput::read(&same.join(format!("{name}.h5"))).unwrap());
    let dt = rf.evolution.courant * rf.grid.spacing;
    let t_ck = step as f64 * dt;
    assert_eq!(os.attr("branch_time"), Some(format!("{t_ck}").as_str()));
    let bits = |r: &[f64]| r.iter().map(|v| if v.is_nan() { 0x7ff8_0000_0000_0000 } else { v.to_bits() }).collect::<Vec<_>>();
    for s in series {
        let after: Vec<&Vec<f64>> = oa.series(s).unwrap().rows.iter().filter(|r| r[0] >= t_ck - 1e-9).collect();
        let rows = &os.series(s).unwrap().rows;
        assert!(!rows.is_empty(), "{name} {s}");
        assert_eq!(after.len(), rows.len(), "{name} {s}");
        for (x, y) in after.iter().zip(rows) {
            assert_eq!(bits(x), bits(y), "{name} {s}: {x:?} vs {y:?}");
        }
    }
    assert_eq!(os.attr("result"), oa.attr("result"));
    // another Courant factor: the steps count from the checkpoint's time
    let other = numerical_relativity::run::runfile::parse(&c.text.replace("[evolution]\n", "[evolution]\ncourant = 0.2\n")).unwrap();
    let br = dir.join("other");
    golden::in_pool(c.serial, || run_with(&other, name, &br, &[], &RunOptions::default().branch_from(Some(ck.clone())), |l| println!("{l}"))).unwrap();
    let ob = numerical_relativity::run::output::RunOutput::read(&br.join(format!("{name}.h5"))).unwrap();
    assert_eq!(ob.attr("branch_t0"), Some(format!("{t_ck}").as_str()));
    assert!(ob.attr("result").unwrap().starts_with("completed"), "{:?}", ob.attr("result"));
    // another grid: refused, naming what differs
    let n: usize = c.text.lines().find_map(|l| l.strip_prefix("points = ")).unwrap().trim().parse().unwrap();
    let grid = numerical_relativity::run::runfile::parse(&c.text.replacen(&format!("points = {n}"), &format!("points = {}", n + 4), 1)).unwrap();
    let e = run_with(&grid, name, &dir.join("grid"), &[], &RunOptions::default().branch_from(Some(ck.clone())), |_| {}).unwrap_err();
    assert!(e.contains("cannot branch from this checkpoint") && e.contains("[grid]"), "{e}");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_vacuum_branch() {
    branch_equals_the_straight_run("bl_single", 2, &["constraints", "horizon", "track", "psi4"]);
}

#[test]
fn a_one_level_star_branch() {
    branch_equals_the_straight_run("tov_tracers_fields", 2, &["fluid", "constraints"]);
}

#[test]
fn a_vacuum_run_keeps_its_last_checkpoint_and_continues() {
    golden::keep_last_continues("bl_single", "0.4", "0.2", &RunOptions::default(), false);
}

#[test]
fn a_one_level_star_keeps_its_last_checkpoint_and_continues() {
    golden::keep_last_continues("tov_tracers_fields", "1.0", "0.5", &RunOptions::default(), false);
}

#[test]
fn a_refined_star_keeps_its_last_checkpoint_and_continues() {
    golden::keep_last_continues("refined_tov", "1.5", "0.625", &RunOptions::default(), false);
}
