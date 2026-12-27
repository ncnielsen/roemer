//! Branches (`--from`) and kept checkpoints of the run loop.

mod golden;

use numerical_relativity::run::runner::{run_with, RunOptions};

fn case(name: &str) -> golden::Case {
    golden::cases().into_iter().find(|c| c.name == name).unwrap()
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
