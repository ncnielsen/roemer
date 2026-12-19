//! The golden corpus's pump case (0.10 step 1, P0.1; design `design_0.10_step1.md`, section 7, test 1): a tiny
//! phase-C run of the baseline train, nonlinear and linear, on `Simulation` (the fourth run loop), digested over the
//! `Debug` form of its whole result (every sample, the radiated energies, the FFI results; `{:?}` of an f64 is
//! its shortest exact form, so the digest covers the bits). And the Simulation v3 fixture: a checkpoint of the
//! nonlinear run written by today's code (`solver/tests/fixtures/pump_nonlinear.ckpt`), resumed to the straight
//! run's digest. One thread: the CTT solve and the diagnostics sum in parallel (see phase_c's resume test).
//!
//! Record with `ROEMER_GOLDEN_RECORD=1` (as `solver/tests/golden/mod.rs`).

#[path = "../../../solver/tests/golden/mod.rs"]
#[allow(dead_code)]
mod golden;

use numerical_relativity::run::checkpoint::sha256::{hex, sha256};
use numerical_relativity_pump::phase_c::{run_linear_until, run_until, PhaseCConfig, PhaseCResult};

/// The tiny configuration: the baseline train at amplitude 0.05 on 17³ points (h = 1), to t = 1.6.
fn config() -> PhaseCConfig {
    let mut cfg = PhaseCConfig::baseline(0.05);
    cfg.h = 1.0;
    cfg.half = 8.0;
    cfg.t_end = 1.6;
    cfg.radii = vec![6.0];
    cfg.n_theta = 8;
    cfg.adm_radius = 6.5;
    cfg.inner_radii = vec![2.0];
    cfg.sample_every = 2;
    cfg
}

fn one_thread<T: Send>(f: impl FnOnce() -> T + Send) -> T {
    rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap().install(f)
}

fn digest(r: &PhaseCResult) -> golden::Digest {
    let text = format!("{r:?}");
    let last = r.samples.last().map(|s| format!("{s:?}")).unwrap_or_default();
    golden::Digest {
        output: hex(&sha256(text.as_bytes())),
        files: hex(&sha256(b"")),
        result: "completed".into(),
        summary: vec![format!("{} samples, n = {}, {} steps, M_CTT {:e}", r.samples.len(), r.n, r.steps, r.initial_mass), format!("last sample {}", last.chars().take(300).collect::<String>())],
    }
}

fn run(linear: bool, checkpoint: Option<std::path::PathBuf>, halt: Option<usize>) -> Option<PhaseCResult> {
    let mut cfg = config();
    cfg.checkpoint = checkpoint;
    cfg.checkpoint_minutes = 1e9;
    one_thread(|| if linear { run_linear_until(&cfg, |_| (), halt) } else { run_until(&cfg, |_| (), halt) })
}

#[test]
fn pump_nonlinear() {
    let d = digest(&run(false, None, None).unwrap());
    println!("pump_nonlinear:\n  {}", d.summary.join("\n  "));
    golden::check("pump_nonlinear", &d);
}

#[test]
fn pump_linear() {
    let d = digest(&run(true, None, None).unwrap());
    println!("pump_linear:\n  {}", d.summary.join("\n  "));
    golden::check("pump_linear", &d);
}

/// The Simulation v3 fixture (written at step 4 of the nonlinear run) resumes to the straight run's digest.
#[test]
fn fixture_simulation_v3_pump() {
    let dir = golden::scratch("pump_fixture");
    let ck = dir.join("pump.ckpt");
    let fixture = golden::fixtures_dir().join("pump_nonlinear.ckpt");
    if golden::recording() {
        assert!(run(false, Some(ck.clone()), Some(4)).is_none());
        std::fs::copy(&ck, &fixture).unwrap();
        println!("pump fixture written: {} bytes", std::fs::metadata(&fixture).unwrap().len());
    } else {
        std::fs::copy(&fixture, &ck).unwrap();
        let d = digest(&run(false, Some(ck.clone()), None).unwrap());
        assert_eq!(d.output, golden::recorded("pump_nonlinear").0, "the pump run resumed from the Simulation v3 fixture differs from the straight run");
    }
    let _ = std::fs::remove_dir_all(&dir);
}
