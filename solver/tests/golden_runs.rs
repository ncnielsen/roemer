//! The golden corpus on the processor: every case of `golden/mod.rs` run straight through and digested against
//! `golden/digests/`. Record with `ROEMER_GOLDEN_RECORD=1` (see `golden/mod.rs`).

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

macro_rules! golden {
    ($($name:ident),* $(,)?) => { $( #[test] fn $name() { straight(stringify!($name)); } )* };
}
golden!(bl_single, chains_common, adaptive, bssn, spectral, xcts_bh, fx_vacuum, tov_collapse, tov_tracers_fields, refined_tov, refined_stars, refined_collapse, branch_courant, failure_snapshot, cosmology);

/// Every case has a test above (a new case without one would never be checked).
#[test]
fn every_case_has_a_test() {
    let names = ["bl_single", "chains_common", "adaptive", "bssn", "spectral", "xcts_bh", "fx_vacuum", "tov_collapse", "tov_tracers_fields", "refined_tov", "refined_stars", "refined_collapse", "branch_courant", "failure_snapshot", "cosmology"];
    let all: Vec<&str> = cases().iter().map(|c| c.name).collect();
    assert_eq!(all, names);
}

/// Case `name` without `lines` of its file: the default takes their place, and acts.
fn the_default_acts(name: &str, lines: &str) {
    let mut c = the_case(name);
    assert!(c.text.contains(lines), "{name}");
    c.text = c.text.replace(lines, "");
    let dir = scratch(&format!("{name}_default"));
    let d = run_case(&c, &dir, &RunOptions::default(), false, None);
    println!("{name} without {lines:?}: {}\n  {}", d.result, d.summary.join("\n  "));
    assert_eq!(d.result, "completed");
    assert_ne!(d.output, recorded(name).0, "{name}: leaving out {lines:?} changed nothing");
    let _ = std::fs::remove_dir_all(&dir);
}

/// Without `failed_recovery` a failed recovery keeps the density.
#[test]
fn keep_density_is_the_default() {
    the_default_acts("refined_collapse", "failed_recovery = \"atmosphere\"\n");
}

/// Without `prolongation` the fluid of refined runs is prolonged with the MC slopes.
#[test]
fn mc_is_the_default_prolongation() {
    the_default_acts("refined_tov", "prolongation = \"minmod\"\n");
}
