//! The golden corpus on the GPU (0.10 step 1, P0.1; design `design_0.10_step1.md`, section 7, test 1): every case
//! of `solver/tests/golden/mod.rs` with `[evolution] device = "gpu"` gives the processor's recorded digests (the GPU
//! is computationally equivalent (identical to the last bit) to the processor), and every fixture checkpoint written on the processor resumes on the GPU to the
//! straight run's digest. Without a device (and without `--features emulate`) the tests say so and pass.
//!
//! `cargo test --release -p numerical-relativity-gpu --features emulate --test golden_gpu`

#[path = "../../solver/tests/golden/mod.rs"]
#[allow(dead_code)]
mod golden;

use golden::*;
use numerical_relativity::run::runner::RunOptions;

fn gpu_options() -> RunOptions {
    numerical_relativity_gpu::gpu_options()
}

fn the_case(name: &str) -> Case {
    cases().into_iter().find(|c| c.name == name).unwrap_or_else(|| panic!("no case {name}"))
}

fn straight(name: &str) {
    if !numerical_relativity_gpu::gpu_available() {
        println!("{name} on the GPU skipped: no GPU device");
        return;
    }
    let c = the_case(name);
    assert!(c.gpu, "{name} is not a GPU case");
    let dir = scratch(&format!("gpu_{name}"));
    let t = std::time::Instant::now();
    let d = run_case(&c, &dir, &gpu_options(), true, None);
    println!("{name} on the GPU: {} in {:.1} s\n  {}", d.result, t.elapsed().as_secs_f64(), d.summary.join("\n  "));
    if c.gpu_own_digest {
        // (recorded with ROEMER_GOLDEN_RECORD=1 on the GPU twin; the processor's run fails in the same cell)
        check(&format!("{name}.gpu"), &d);
        let _ = std::fs::remove_dir_all(&dir);
        return;
    }
    let (output, files, result) = recorded(name);
    assert_eq!(d.result, result, "{name}: the GPU run's outcome differs from the processor's");
    assert_eq!(d.output, output, "{name}: the GPU run's output differs from the processor's");
    assert_eq!(d.files, files, "{name}: the GPU run's other files differ from the processor's");
    let _ = std::fs::remove_dir_all(&dir);
}

/// A fixture written on the processor, resumed on the GPU.
fn resumed(name: &str) {
    if !numerical_relativity_gpu::gpu_available() {
        println!("{name}'s fixture on the GPU skipped: no GPU device");
        return;
    }
    let c = the_case(name);
    let dir = scratch(&format!("gpu_{name}_fixture"));
    let d = resume_fixture(&c, &dir, &gpu_options(), true);
    let digests = digests_of_fixture(name);
    let (output, _, result) = recorded(&digests);
    assert_eq!(d.result, result, "{name}: the GPU run resumed from the processor's fixture ended differently");
    assert_eq!(d.output, output, "{name}: the GPU run resumed from the processor's fixture differs from {digests}");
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

/// `[checkpoint] keep_last` on the GPU: a run kept at t1 and continued equals the run straight through.
fn keep_last(name: &str, t_end: &str, t1: &str) {
    if !numerical_relativity_gpu::gpu_available() {
        println!("{name} keep_last on the GPU skipped: no GPU device");
        return;
    }
    keep_last_continues(name, t_end, t1, &gpu_options(), true);
}

#[test]
fn keep_last_vacuum() {
    keep_last("bl_single", "0.4", "0.2");
}

#[test]
fn keep_last_star() {
    keep_last("tov_tracers_fields", "1.0", "0.5");
}

#[test]
fn keep_last_refined_star() {
    keep_last("refined_tov", "1.5", "0.625");
}

/// Every GPU case of the corpus has a test above.
#[test]
fn every_gpu_case_has_a_test() {
    let names = ["bl_single", "chains_common", "adaptive", "bssn", "spectral", "xcts_bh", "fx_vacuum", "tov_collapse", "tov_tracers_fields", "refined_tov", "refined_stars", "refined_collapse", "branch_courant", "failure_snapshot", "cosmology"];
    let gpu: Vec<&str> = cases().iter().filter(|c| c.gpu).map(|c| c.name).collect();
    assert_eq!(gpu, names);
}
