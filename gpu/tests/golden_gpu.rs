//! The golden corpus on the GPU (0.10 step 1, P0.1; design `design_0.10_step1.md`, section 7, test 1): every case
//! of `solver/tests/golden/mod.rs` with `[device] kind = "gpu"` gives the processor's recorded digests (the GPU
//! is computationally equivalent (identical to the last bit) to the processor), and runs stopped on the processor go on on the GPU to the same
//! digest. Without a device (and without `--features emulate`) the tests say so and pass.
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

/// The case stopped before step `step` on the processor, continued on the GPU.
fn continued(name: &str, step: usize) {
    if !numerical_relativity_gpu::gpu_available() {
        println!("{name} continued on the GPU skipped: no GPU device");
        return;
    }
    let c = the_case(name);
    let dir = scratch(&format!("gpu_{name}_continued"));
    assert_eq!(run_case(&c, &dir, &RunOptions::default(), false, Some(step)).result, "completed", "{name} on the processor to step {step}");
    let out = dir.join("out");
    assert!(out.join(format!("checkpoints/{name}.ckpt")).exists(), "{name}: no checkpoint at step {step}");
    let ended = in_pool(c.serial, || run_text(&text_for(&c, true), name, &out, &gpu_options().checkpoint_minutes(1e9)));
    let d = digest_dir(&out, name, &ended);
    let (output, files, result) = recorded(name);
    assert_eq!(d.result, result, "{name}: the run continued on the GPU ended differently");
    assert_eq!((d.output, d.files), (output, files), "{name}: the run continued on the GPU differs from the processor's");
    let _ = std::fs::remove_dir_all(&dir);
}

macro_rules! golden {
    ($($name:ident),* $(,)?) => { $( #[test] fn $name() { straight(stringify!($name)); } )* };
}

golden!(bl_single, chains_common, adaptive, bssn, spectral, xcts_bh, fx_vacuum, tov_collapse, tov_tracers_fields, refined_tov, refined_stars, refined_collapse, branch_courant, failure_snapshot, cosmology);

#[test]
fn vacuum_from_the_processor() {
    continued("fx_vacuum", 2);
}

#[test]
fn a_star_from_the_processor() {
    continued("tov_tracers_fields", 3);
}

#[test]
fn a_collapse_from_the_processor() {
    continued("refined_collapse", 34);
}

#[test]
fn a_branch_from_the_processor() {
    continued("branch_courant", 2);
}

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
