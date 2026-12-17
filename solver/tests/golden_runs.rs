//! The golden corpus on the processor (0.10 step 1, P0.1): every case of `golden/mod.rs` run straight through and
//! digested against `golden/digests/`, and every fixture checkpoint (`fixtures/`, written by the 0.9 run loops:
//! NRCKPT05, NRCKFL01, NRCKFT01, a branch's own checkpoint) resumed to the straight run's digest. Record with
//! `ROEMER_GOLDEN_RECORD=1` (see `golden/mod.rs`).

mod golden;

use golden::*;
use numerical_relativity::runner::RunOptions;

fn the_case(name: &str) -> Case {
    cases().into_iter().find(|c| c.name == name).unwrap_or_else(|| panic!("no case {name}"))
}

fn straight(name: &str) {
    let c = the_case(name);
    let dir = scratch(name);
    let t = std::time::Instant::now();
    let d = run_case(&c, &dir, &RunOptions::default(), false, None);
    println!("{name}: {} in {:.1} s\n  {}", d.result, t.elapsed().as_secs_f64(), d.summary.join("\n  "));
    check(name, &d);
    let _ = std::fs::remove_dir_all(&dir);
}

/// Resume the fixture of `name` and compare with the straight run's recorded digest (recording: write the fixture
/// from a run stopped at the case's fixture step).
fn resumed(name: &str) {
    let c = the_case(name);
    let step = c.fixture.expect("a fixture case");
    let dir = scratch(&format!("{name}_fixture"));
    if recording() {
        let d = run_case(&c, &dir, &RunOptions::default(), false, Some(step));
        assert_eq!(d.result, "completed", "{name}: stopping at step {step}");
        std::fs::create_dir_all(fixtures_dir()).unwrap();
        std::fs::copy(dir.join(format!("out/checkpoints/{name}.ckpt")), fixture_path(name)).unwrap();
        println!("{name}: fixture written at step {step}: {} bytes", std::fs::metadata(fixture_path(name)).unwrap().len());
    } else {
        let d = resume_fixture(&c, &dir, &RunOptions::default(), false);
        println!("{name} resumed from its fixture: {}\n  {}", d.result, d.summary.join("\n  "));
        let (output, _, result) = recorded(name);
        assert_eq!(d.result, result, "{name}: the resumed run's outcome differs from the straight run's");
        assert_eq!(d.output, output, "{name}: the run resumed from the fixture differs from the straight run");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

macro_rules! golden {
    ($($name:ident),* $(,)?) => { $( #[test] fn $name() { straight(stringify!($name)); } )* };
}
macro_rules! fixture {
    ($($test:ident => $name:ident),* $(,)?) => { $( #[test] fn $test() { resumed(stringify!($name)); } )* };
}

golden!(bl_single, chains_common, adaptive, bssn, spectral, xcts_bh, fx_vacuum, tov_collapse, tov_tracers_fields, refined_tov, refined_stars, refined_collapse, branch_courant, failure_snapshot);
fixture!(
    fixture_nrckpt05_vacuum => fx_vacuum,
    fixture_nrckfl01_star => tov_tracers_fields,
    fixture_nrckft01_refined_collapse => refined_collapse,
    fixture_nrckft01_branch => branch_courant,
);

/// Every case has a test above (a new case without one would never be checked).
#[test]
fn every_case_has_a_test() {
    let names = ["bl_single", "chains_common", "adaptive", "bssn", "spectral", "xcts_bh", "fx_vacuum", "tov_collapse", "tov_tracers_fields", "refined_tov", "refined_stars", "refined_collapse", "branch_courant", "failure_snapshot"];
    let all: Vec<&str> = cases().iter().map(|c| c.name).collect();
    assert_eq!(all, names);
    let fixtures: Vec<&str> = cases().iter().filter(|c| c.fixture.is_some()).map(|c| c.name).collect();
    assert_eq!(fixtures, ["fx_vacuum", "tov_tracers_fields", "refined_collapse", "branch_courant"]);
}

