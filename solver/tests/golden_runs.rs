//! The golden corpus on the processor (0.10 step 1, P0.1): every case of `golden/mod.rs` run straight through and
//! digested against `golden/digests/`, and every fixture checkpoint (`fixtures/`, written by the 0.9 run loops:
//! NRCKPT05, NRCKFL01, NRCKFT01, a branch's own checkpoint) resumed to the straight run's digest. Record with
//! `ROEMER_GOLDEN_RECORD=1` (see `golden/mod.rs`).

mod golden;

use golden::*;
use numerical_relativity::run::runner::RunOptions;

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

/// Resume the fixture of `name` and compare with the straight run's recorded digest, or with its own ([`digests_of_fixture`]) (recording: write the fixture
/// from a run stopped at the case's fixture step).
fn resumed(name: &str) {
    let c = the_case(name);
    let step = c.fixture.expect("a fixture case");
    let dir = scratch(&format!("{name}_fixture"));
    let digests = digests_of_fixture(name);
    if recording() && digests == name {
        let d = run_case(&c, &dir, &RunOptions::default(), false, Some(step));
        assert_eq!(d.result, "completed", "{name}: stopping at step {step}");
        std::fs::create_dir_all(fixtures_dir()).unwrap();
        std::fs::copy(dir.join(format!("out/checkpoints/{name}.ckpt")), fixture_path(name)).unwrap();
        println!("{name}: fixture written at step {step}: {} bytes", std::fs::metadata(fixture_path(name)).unwrap().len());
    } else {
        let d = resume_fixture(&c, &dir, &RunOptions::default(), false);
        println!("{name} resumed from its fixture: {}\n  {}", d.result, d.summary.join("\n  "));
        if recording() {
            record(&digests, &d);
        }
        let (output, _, result) = recorded(&digests);
        assert_eq!(d.result, result, "{name}: the resumed run's outcome differs from that of {digests}");
        assert_eq!(d.output, output, "{name}: the run resumed from the fixture differs from {digests}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

macro_rules! golden {
    ($($name:ident),* $(,)?) => { $( #[test] fn $name() { straight(stringify!($name)); } )* };
}
macro_rules! fixture {
    ($($test:ident => $name:ident),* $(,)?) => { $( #[test] fn $test() { resumed(stringify!($name)); } )* };
}

golden!(bl_single, chains_common, adaptive, bssn, spectral, xcts_bh, fx_vacuum, tov_collapse, tov_tracers_fields, refined_tov, refined_stars, refined_collapse, branch_courant, failure_snapshot, cosmology);
fixture!(
    fixture_nrckpt05_vacuum => fx_vacuum,
    fixture_nrckfl01_star => tov_tracers_fields,
    fixture_nrckft01_refined_collapse => refined_collapse,
    fixture_nrckft01_branch => branch_courant,
);

/// Every case has a test above (a new case without one would never be checked).
#[test]
fn every_case_has_a_test() {
    let names = ["bl_single", "chains_common", "adaptive", "bssn", "spectral", "xcts_bh", "fx_vacuum", "tov_collapse", "tov_tracers_fields", "refined_tov", "refined_stars", "refined_collapse", "branch_courant", "failure_snapshot", "cosmology"];
    let all: Vec<&str> = cases().iter().map(|c| c.name).collect();
    assert_eq!(all, names);
    let fixtures: Vec<&str> = cases().iter().filter(|c| c.fixture.is_some()).map(|c| c.name).collect();
    assert_eq!(fixtures, ["fx_vacuum", "tov_tracers_fields", "refined_collapse", "branch_courant"]);
}


/// `[fluid.atmosphere] failed_recovery = "keep_density"` became the default in 0.10 (Breaking). The fixtures of the
/// star cases are 0.9 checkpoints of the case's file without the key (0.9's default, "atmosphere"): resumed with the
/// key left out, the run continues with the treatment it was started with (`run::resume::as_started`) and gives
/// the digest of its fixture; and a run of the file without the key from the start takes the new default
/// (refined_collapse: a different output).
#[test]
fn fixtures_without_the_key_resume_as_started() {
    for name in ["tov_tracers_fields", "refined_collapse", "branch_courant"] {
        let mut c = the_case(name);
        assert!(c.text.contains("[fluid.atmosphere]\nfailed_recovery = \"atmosphere\"\n"), "{name}");
        c.text = c.text.replace("[fluid.atmosphere]\nfailed_recovery = \"atmosphere\"\n", "");
        let dir = scratch(&format!("{name}_nokey"));
        let d = resume_fixture(&c, &dir, &RunOptions::default(), false);
        let (output, _, result) = recorded(&digests_of_fixture(name));
        println!("{name} resumed from its fixture without the key: {}", d.result);
        assert_eq!(d.result, result, "{name}: the outcome");
        assert_eq!(d.output, output, "{name}: resumed without the key, the run differs from the one with \"atmosphere\"");
        let _ = std::fs::remove_dir_all(&dir);
    }
    // a checkpoint of the new container whose identity names "atmosphere" (what a 0.10 development build wrote for a
    // file without the key; here written from the file with the key): resumed without the key, the same
    let c = the_case("refined_tov");
    let dir = scratch("refined_tov_v2_nokey");
    let stopped = run_case(&c, &dir, &RunOptions::default(), false, Some(3));
    assert_eq!(stopped.result, "completed");
    let nokey = c.text.replace("[fluid.atmosphere]\nfailed_recovery = \"atmosphere\"\n", "");
    let out = dir.join("out");
    let mut log = Vec::new();
    let rf = numerical_relativity::run::runfile::parse(&nokey).unwrap();
    numerical_relativity::run::runner::run_with(&rf, c.name, &out, &[], &RunOptions::default().checkpoint_minutes(1e9), |l| log.push(l.to_string())).unwrap();
    let d = golden::digest_dir(&out, c.name, "completed", &golden::RESUME_ONLY_ATTRS);
    assert!(log.iter().any(|l| l.contains("written under an earlier default") && l.contains("continues with it")), "{log:?}");
    assert_eq!(d.output, recorded("refined_tov").0, "refined_tov: resumed without the key from a version-2 checkpoint of \"atmosphere\"");
    let _ = std::fs::remove_dir_all(&dir);
    let mut c = the_case("refined_collapse");
    c.text = c.text.replace("[fluid.atmosphere]\nfailed_recovery = \"atmosphere\"\n", "");
    let dir = scratch("refined_collapse_keep");
    let d = run_case(&c, &dir, &RunOptions::default(), false, None);
    println!("refined_collapse without the key from the start (keep_density): {}\n  {}", d.result, d.summary.join("\n  "));
    assert_ne!(d.output, recorded("refined_collapse").0, "keep_density did not act in refined_collapse");
    let _ = std::fs::remove_dir_all(&dir);
}

/// `[fluid] prolongation = "mc"` became the default of refined fluid runs in 0.10 (Breaking; the minmod
/// prolongation before). The refined star cases name "minmod", the prolongation they were recorded with. Their
/// fixtures are 0.9 checkpoints of the files without the key: resumed with both changed keys left out
/// (failed_recovery too), the run continues with what it was started with (`run::resume::as_started`) and gives
/// the straight run's recorded digest. A checkpoint of the new container written from the file naming "minmod"
/// (the identity a 0.10 build before the change wrote) resumed without the key: the same. And a run of the file
/// without the key from the start takes MC (a different output).
#[test]
fn refined_fixtures_without_the_prolongation_key_resume_as_started() {
    const PROLONG: &str = "[fluid]\nprolongation = \"minmod\"\n";
    const FAILED: &str = "[fluid.atmosphere]\nfailed_recovery = \"atmosphere\"\n";
    let mut c = the_case("branch_courant");
    assert!(c.text.contains(PROLONG) && c.text.contains(FAILED));
    c.text = c.text.replace(PROLONG, "").replace(FAILED, "");
    let dir = scratch("branch_courant_noprolong");
    let d = resume_fixture(&c, &dir, &RunOptions::default(), false);
    let (output, _, result) = recorded(&digests_of_fixture("branch_courant"));
    assert_eq!(d.result, result, "branch_courant: the outcome");
    assert_eq!(d.output, output, "branch_courant: resumed without the keys, the run differs from the one with \"minmod\"");
    let _ = std::fs::remove_dir_all(&dir);
    let c = the_case("refined_tov");
    let dir = scratch("refined_tov_v2_noprolong");
    let stopped = run_case(&c, &dir, &RunOptions::default(), false, Some(3));
    assert_eq!(stopped.result, "completed");
    let nokey = c.text.replace(PROLONG, "");
    let out = dir.join("out");
    let mut log = Vec::new();
    let rf = numerical_relativity::run::runfile::parse(&nokey).unwrap();
    numerical_relativity::run::runner::run_with(&rf, c.name, &out, &[], &RunOptions::default().checkpoint_minutes(1e9), |l| log.push(l.to_string())).unwrap();
    let d = golden::digest_dir(&out, c.name, "completed", &golden::RESUME_ONLY_ATTRS);
    assert!(log.iter().any(|l| l.contains("written under an earlier default") && l.contains("prolongation = \"minmod\"") && l.contains("continues with it")), "{log:?}");
    assert_eq!(d.output, recorded("refined_tov").0, "refined_tov: resumed without the key from a version-2 checkpoint of \"minmod\"");
    let _ = std::fs::remove_dir_all(&dir);
    let mut c = the_case("refined_tov");
    c.text = c.text.replace(PROLONG, "");
    let dir = scratch("refined_tov_mc");
    let d = run_case(&c, &dir, &RunOptions::default(), false, None);
    println!("refined_tov without the key from the start (MC prolongation): {}\n  {}", d.result, d.summary.join("\n  "));
    assert_eq!(d.result, "completed");
    assert_ne!(d.output, recorded("refined_tov").0, "the MC prolongation did not act in refined_tov");
    let _ = std::fs::remove_dir_all(&dir);
}
