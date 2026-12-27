//! The golden corpus (0.10 step 1, P0.1; design `design_0.10_step1.md`, section 7, tests 1 and 3): short runs of
//! every system that release 0.10 moves onto one run loop, each digested, the digests recorded at the baseline and
//! asserted after every commit. A regression net, not physics: grids and end times are as small as still exercises
//! each path (observers, refinement, horizons, excision, tracers, branching, failure snapshots, checkpoints).
//!
//! Shared by `solver/tests/golden_runs.rs` (processor) and `gpu/tests/golden_gpu.rs` (the emulated GPU twin,
//! `--features emulate`), which assert the same digests: the GPU's results are computationally equivalent (identical to
//! the last bit) to the processor's.
//!
//! **Digest.** SHA-256 over the run's main output (`<name>.h5`): every attribute (sorted) except `timing`, `time`,
//! `version`, `git_commit` and `resumed_by` (wall-clock time, program version), the counts `chi_floor`, of doubtful horizons and of short waves on spheres, the spheres' rings, path-valued attributes
//! (`branch_from`, `failure_snapshot`) reduced to their file names; every series (sorted) with its columns and
//! the bits of every value (NaN written as one canonical NaN: its payload is not a result); and the run's
//! outcome (completed, or its error message with the output folder replaced). A second digest covers the other
//! files the run wrote (3D output, failure snapshots), their relative paths and bytes.
//!
//! **Recording.** `ROEMER_GOLDEN_RECORD=1 cargo test --release -p numerical-relativity --test golden_runs` writes
//! `tests/golden/digests/<case>.txt` (and the fixture checkpoints, `tests/fixtures/<case>.ckpt`). Record only on
//! purpose (an intended change of results), check the summaries, commit them with the change that explains them.
//!
//! **Threads.** The cases `bssn` and `spectral` run in a one-thread pool since they were recorded, when their initial
//! data's solves (Bowen–York by conjugate gradients, and the spectral solve) were thought to sum in an order that depends
//! on the threads; both sum in a fixed order (`initial_data/poisson.rs`, `dot`; `two_punctures.rs`), as the XCTS solve does
//! since 0.14. The failure case needs its one thread: which of several cells failing in the same step is reported first
//! depends on the threads. The others are independent of the thread count (checked with 1, 2 and 4 threads).
//!
//! **failed_recovery.** The star cases set `[fluid.atmosphere] failed_recovery = "atmosphere"`, the treatment they
//! were recorded with: since 0.10 the default is `"keep_density"` (Breaking), and the corpus records the numerics of
//! the baseline. Their fixtures were written by 0.9 from the same files without the key; `golden_runs.rs` also
//! resumes them with the key left out (a 0.9 checkpoint continues with the treatment it was started with).
//!
//! **prolongation.** The refined star cases set `[fluid] prolongation = "minmod"`, the prolongation they were
//! recorded with: since 0.10 the default is `"mc"` (Breaking). Their fixtures were written without the key;
//! `golden_runs.rs` also resumes them with the key left out (they continue with minmod).
//!
//! **Resumes.** A run resumed from a fixture must give the straight run's output digest, except for
//! [`RESUME_ONLY_ATTRS`] (0.9 control state left in the output); those of `fx_vacuum`, `tov_tracers_fields`, `refined_collapse` and `branch_courant` have their own
//! ([`digests_of_fixture`]), and recording records these and leaves the four fixtures alone.
#![allow(dead_code)]

use numerical_relativity::run::checkpoint::sha256::{hex, Sha256};
use numerical_relativity::run::output::RunOutput;
use numerical_relativity::run::runner::{run_with, RunOptions};
use std::path::{Path, PathBuf};

/// One run of the corpus.
pub struct Case {
    pub name: &'static str,
    pub text: String,
    /// In a one-thread pool (the module's description, Threads).
    pub serial: bool,
    /// A fixture checkpoint is written at this step (`tests/fixtures/<name>.ckpt`), and a test resumes from it.
    pub fixture: Option<usize>,
    /// Branched (`--from`) from the checkpoint of case `.0` written at its step `.1`.
    pub branch: Option<(&'static str, usize)>,
    /// The emulated GPU twin runs it too.
    pub gpu: bool,
    /// The GPU twin compares with digests of its own (`digests/<name>.gpu.txt`): the GPU words this failure's
    /// message differently (the same cell, box and lapse), and the message is in the output.
    pub gpu_own_digest: bool,
}

fn case(name: &'static str, text: &str) -> Case {
    Case { name, text: text.trim_start().to_string(), serial: false, fixture: None, branch: None, gpu: true, gpu_own_digest: false }
}

impl Case {
    fn serial(mut self) -> Self {
        self.serial = true;
        self
    }
    fn fixture(mut self, step: usize) -> Self {
        self.fixture = Some(step);
        self
    }
    fn branch(mut self, from: &'static str, step: usize) -> Self {
        self.branch = Some((from, step));
        self
    }
    fn cpu_only(mut self) -> Self {
        self.gpu = false;
        self
    }
    fn gpu_own_digest(mut self) -> Self {
        self.gpu_own_digest = true;
        self
    }
}

/// The corpus.
pub fn cases() -> Vec<Case> {
    vec![
        // vacuum: one Brill–Lindquist black hole on three levels, every vacuum observer
        case("bl_single", BL_SINGLE),
        // two Brill–Lindquist black holes close enough for a common horizon, one chain of boxes each (merged)
        case("chains_common", CHAINS_COMMON),
        // a binary with adaptive refinement, regridded every two coarse steps
        case("adaptive", ADAPTIVE),
        // BSSN on a Bowen–York binary with chains
        case("bssn", BSSN).serial(),
        // Bowen–York data solved spectrally
        case("spectral", SPECTRAL).serial(),
        // XCTS black holes on three levels
        case("xcts_bh", XCTS_BH),
        // vacuum fixture (NRCKPT05: one box per puncture on level 2, the common-horizon search waiting after a failure)
        case("fx_vacuum", FX_VACUUM).fixture(3),
        // one-level TOV collapse: the horizon forms and the excision acts
        case("tov_collapse", TOV_COLLAPSE),
        // a TOV star on one level with tracers and 3D fields (fixture NRCKFL01)
        case("tov_tracers_fields", TOV_TRACERS_FIELDS).fixture(2),
        // a refined TOV star following its centre, with tracers and fields
        case("refined_tov", REFINED_TOV),
        // two boosted stars with one chain of boxes each, Cowling, tracked, tracers
        case("refined_stars", REFINED_STARS),
        // a refined collapse with tracers: horizon, excision (fixture NRCKFT01 after the horizon formed)
        case("refined_collapse", REFINED_COLLAPSE).fixture(REFINED_COLLAPSE_FIXTURE_STEP),
        // a branch of refined_tov with another Courant factor and dissipation (fixture: the branch's own checkpoint)
        case("branch_courant", BRANCH_COURANT).branch("refined_tov", 3).fixture(2),
        // a refined collapse that fails in its first step: the failure snapshot (one thread: which of several failing
        // cells is reported first depends on the threads)
        case("failure_snapshot", FAILURE).serial().gpu_own_digest(),
        // a radiation-filled periodic universe with a curvature perturbation, every cosmological observer
        case("cosmology", COSMOLOGY),
    ]
}

/// The step of `refined_collapse`'s fixture: after its horizon formed (so the checkpoint holds the excision).
pub const REFINED_COLLAPSE_FIXTURE_STEP: usize = 102;

const COSMOLOGY: &str = r#"
format = 4
defaults = "0.16"
system = "cosmology"
[grid]
points = 16
spacing = 0.39269908169872414
[boundary]
kind = "periodic"
[initial_data]
kind = "curvature_perturbation"
a_zeta = 1e-3
sigma = 0.3
k_star = 2.0
h0 = 5.0
seed = 4
[evolution]
t_end = 0.26
dissipation = 0.02
formulation = "z4c"
[[observe]]
kind = "gw_spectrum"
every = 0.03
[[observe]]
kind = "flrw"
every = 0.01
[[observe]]
kind = "constraints"
every = 0.03
[[observe]]
kind = "fields"
every = 0.03
plane = "xy"
"#;

const BL_SINGLE: &str = r#"
format = 4
defaults = "0.16"
system = "vacuum"
[grid]
spacing = 0.4
points = 25
levels = 3
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
bare_mass = 1.0
position = [0.05, 0.05, 0.05]
[gauge]
initial = "pre_collapsed"
eta = 2.0
[evolution]
t_end = 0.4
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "constraints"
every = 0.2
level = 2
r_in = 1.5
r_out = 2.2
[[observe]]
kind = "horizon"
every = 0.4
body = 1
r0 = 0.55
[[observe]]
kind = "track"
every = 0.1
[[observe]]
kind = "adm"
every = 0.4
radius = 3.0
[[observe]]
kind = "psi4"
every = 0.2
radius = 2.4
[[observe]]
kind = "waves"
every = 0.2
radii = [2.0, 2.4]
l_max = 2
"#;

const CHAINS_COMMON: &str = r#"
format = 4
defaults = "0.16"
system = "vacuum"
[grid]
spacing = 0.4
points = 25
levels = 3
[grid.chains]
first_level = 3
points = 17
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
bare_mass = 0.5
position = [-0.3, 0.05, 0.05]
[[initial_data.puncture]]
bare_mass = 0.5
position = [0.3, 0.05, 0.05]
[gauge]
initial = "pre_collapsed"
eta = 2.0
[evolution]
t_end = 0.4
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "track"
every = 0.2
[[observe]]
kind = "horizon"
name = "horizon_2"
body = "common"
every = 0.2
level = 2
l_max = 4
r0 = 1.0
[[observe]]
kind = "horizon"
name = "horizon_3"
every = 0.2
body = 1
level = 2
r0 = 0.3
"#;

const ADAPTIVE: &str = r#"
format = 4
defaults = "0.16"
system = "vacuum"
[grid]
spacing = 0.8
points = 29
levels = 3
[grid.adaptive]
every_steps = 2
criterion = "lapse_gradient"
threshold = 0.05
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
bare_mass = 0.5
position = [-2.95, 0.05, 0.05]
[[initial_data.puncture]]
bare_mass = 0.5
position = [2.95, 0.05, 0.05]
[gauge]
initial = "pre_collapsed"
eta = 2.0
[evolution]
t_end = 1.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "track"
every = 0.2
[[observe]]
kind = "constraints"
every = 0.4
level = 1
r_out = 6.0
"#;

const BSSN: &str = r#"
format = 4
defaults = "0.16"
system = "vacuum"
[grid]
spacing = 0.8
points = 25
levels = 3
[grid.chains]
first_level = 3
points = 13
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
bare_mass = 0.5
position = [-1.95, 0.05, 0.05]
momentum = [0.0, 0.1, 0.0]
[[initial_data.puncture]]
bare_mass = 0.5
position = [1.95, 0.05, 0.05]
momentum = [0.0, -0.1, 0.0]
[gauge]
initial = "pre_collapsed"
eta = 2.0
[evolution]
t_end = 0.6
formulation = "bssn"
[[observe]]
kind = "track"
every = 0.2
[[observe]]
kind = "constraints"
every = 0.2
level = 1
r_out = 5.0
"#;

const SPECTRAL: &str = r#"
format = 4
defaults = "0.16"
system = "vacuum"
[grid]
spacing = 0.4
points = 25
levels = 2
[initial_data]
kind = "punctures"
solver = "spectral"
n_a = 12
n_b = 12
n_phi = 4
[[initial_data.puncture]]
bare_mass = 0.5
position = [1.05, 0.05, 0.05]
momentum = [0.0, 0.1, 0.0]
[[initial_data.puncture]]
bare_mass = 0.5
position = [-0.95, 0.05, 0.05]
momentum = [0.0, -0.1, 0.0]
spin = [0.0, 0.0, 0.05]
[gauge]
initial = "pre_collapsed"
eta = 2.0
[evolution]
t_end = 0.4
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "track"
every = 0.2
[[observe]]
kind = "constraints"
every = 0.2
level = 1
r_out = 2.0
"#;

const XCTS_BH: &str = r#"
format = 4
defaults = "0.16"
system = "vacuum"
[grid]
spacing = 0.4
points = 25
levels = 3
[initial_data]
kind = "xcts"
omega = [0.0, 0.0, 0.02]
[[initial_data.puncture]]
bare_mass = 0.5
position = [1.05, 0.05, 0.05]
momentum = [0.0, 0.1, 0.0]
[[initial_data.puncture]]
bare_mass = 0.5
position = [-0.95, 0.05, 0.05]
momentum = [0.0, -0.1, 0.0]
spin = [0.0, 0.0, 0.05]
[gauge]
eta = 2.0
[evolution]
t_end = 0.4
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "track"
every = 0.2
[[observe]]
kind = "constraints"
every = 0.2
level = 1
r_out = 2.0
"#;

const FX_VACUUM: &str = r#"
format = 4
defaults = "0.16"
system = "vacuum"
[grid]
spacing = 0.8
points = 21
levels = 2
[grid.chains]
first_level = 2
points = 9
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
bare_mass = 0.5
position = [-2.35, 0.05, 0.05]
[[initial_data.puncture]]
bare_mass = 0.5
position = [2.35, 0.05, 0.05]
[gauge]
initial = "pre_collapsed"
eta = 2.0
[evolution]
t_end = 0.8
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "track"
every = 0.2
[[observe]]
kind = "constraints"
every = 0.4
level = 1
r_out = 4.0
[[observe]]
kind = "horizon"
body = "common"
every = 0.2
level = 1
l_max = 4
max_separation = 5.0
retry_shrink = 0.9
r0 = 1.0
"#;

const TOV_COLLAPSE: &str = r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 0.5
points = 25
[initial_data]
kind = "tov"
k = 100.0
rho_c = 7.993e-3
radial_velocity = -0.45
[fluid.atmosphere]
rho_atm = 1e-10
failed_recovery = "atmosphere"
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[gauge]
eta = 2.0
[evolution]
t_end = 16.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "fluid"
every = 1.0
[[observe]]
kind = "horizon"
every = 2.0
r0 = 0.5
"#;

const TOV_TRACERS_FIELDS: &str = r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 1.0
points = 21
[initial_data]
kind = "tov"
rho_c = 1.28e-3
k = 100.0
[fluid.atmosphere]
rho_atm = 1e-10
failed_recovery = "atmosphere"
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[gauge]
eta = 2.0
[evolution]
t_end = 1.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "fluid"
every = 0.25
[[observe]]
kind = "constraints"
every = 0.5
r_out = 8.0
[[observe]]
kind = "adm"
every = 0.5
radius = 8.0
[[observe]]
kind = "horizon"
every = 0.5
r0 = 0.5
[[observe]]
kind = "fields"
every = 0.5
fields = ["rho", "press", "vel", "alpha", "H"]
[[observe]]
kind = "tracers"
every = 0.25
count = 8
"#;

const REFINED_TOV: &str = r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 1.25
points = 17
levels = 2
[grid.follow]
body = 1
[initial_data]
kind = "tov"
rho_c = 1.28e-3
k = 100.0
[fluid]
prolongation = "minmod"
[fluid.atmosphere]
rho_atm = 1e-10
failed_recovery = "atmosphere"
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[gauge]
eta = 2.0
[evolution]
t_end = 1.5
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "fluid"
every = 0.25
[[observe]]
kind = "constraints"
every = 0.5
r_out = 4.0
[[observe]]
kind = "fields"
every = 0.75
fields = ["rho", "alpha", "H"]
[[observe]]
kind = "tracers"
name = "tracers_4"
every = 0.25
count = 6
[[observe]]
kind = "tracers"
name = "tracers_5"
every = 0.5
count = 4
integrate_every_steps = 3
"#;

const REFINED_STARS: &str = r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 1.0
points = 41
levels = 2
[grid.chains]
first_level = 2
points = 21
[initial_data]
kind = "stars"
[[initial_data.star]]
rho_c = 1.28e-3
position = [-10.0, 0.0, 0.0]
velocity = [0.0, 0.05, 0.0]
k = 100.0
[[initial_data.star]]
rho_c = 1.28e-3
position = [10.0, 0.0, 0.0]
velocity = [0.0, -0.05, 0.0]
k = 100.0
[fluid]
prolongation = "minmod"
[fluid.atmosphere]
rho_atm = 1e-10
failed_recovery = "atmosphere"
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[evolution]
t_end = 1.0
cowling = true
[[observe]]
kind = "fluid"
every = 0.5
[[observe]]
kind = "track"
every = 0.5
[[observe]]
kind = "constraints"
every = 0.5
[[observe]]
kind = "tracers"
every = 0.5
count = 10
"#;

const REFINED_COLLAPSE: &str = r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 0.8
points = 17
levels = 2
[initial_data]
kind = "tov"
k = 100.0
rho_c = 7.993e-3
radial_velocity = -0.3
[fluid]
prolongation = "minmod"
[fluid.atmosphere]
rho_atm = 1e-10
failed_recovery = "atmosphere"
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[gauge]
eta = 2.0
[evolution]
t_end = 22.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "fluid"
every = 1.0
[[observe]]
kind = "horizon"
every = 2.0
fast_every = 1.0
r0 = 0.5
level = 1
[[observe]]
kind = "tracers"
every = 1.0
count = 6
"#;

/// refined_tov's file with Courant 0.2 and dissipation 0.3, branched at its step 3 (t = 0.75).
const BRANCH_COURANT: &str = r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 1.25
points = 17
levels = 2
[grid.follow]
body = 1
[initial_data]
kind = "tov"
rho_c = 1.28e-3
k = 100.0
[fluid]
prolongation = "minmod"
[fluid.atmosphere]
rho_atm = 1e-10
failed_recovery = "atmosphere"
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[gauge]
eta = 2.0
[evolution]
t_end = 1.55
dissipation = 0.3
courant = 0.2
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "fluid"
every = 0.25
[[observe]]
kind = "constraints"
every = 0.5
r_out = 4.0
[[observe]]
kind = "fields"
every = 0.75
fields = ["rho", "alpha", "H"]
[[observe]]
kind = "tracers"
name = "tracers_4"
every = 0.25
count = 6
[[observe]]
kind = "tracers"
name = "tracers_5"
every = 0.5
count = 4
integrate_every_steps = 3
"#;

/// The unstable star with an inward kick on two coarse levels (h = 1, 0.5): the primitive recovery fails in the first
/// step (box (1, 0)): the run stops with a failure snapshot.
const FAILURE: &str = r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 1.0
points = 17
levels = 2
[initial_data]
kind = "tov"
k = 100.0
rho_c = 7.993e-3
radial_velocity = -0.3
[fluid]
prolongation = "minmod"
[fluid.atmosphere]
rho_atm = 1e-10
failed_recovery = "atmosphere"
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[gauge]
eta = 2.0
[evolution]
t_end = 30.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "fluid"
every = 1.0
[[observe]]
kind = "horizon"
every = 2.0
r0 = 0.5
level = 1
[[observe]]
kind = "tracers"
every = 1.0
count = 6
"#;

/// The repository's `solver/tests` (found upward from the crate that includes this file: solver, gpu or a research project).
fn solver_tests() -> PathBuf {
    let mut d = Path::new(env!("CARGO_MANIFEST_DIR")).to_path_buf();
    loop {
        let t = d.join("solver/tests/golden");
        if t.is_dir() {
            return d.join("solver/tests");
        }
        assert!(d.pop(), "solver/tests/golden not found above {}", env!("CARGO_MANIFEST_DIR"));
    }
}

/// The folder of this file (`solver/tests/golden`).
pub fn golden_dir() -> PathBuf {
    solver_tests().join("golden")
}

/// Where the fixture checkpoints live (`solver/tests/fixtures`).
pub fn fixtures_dir() -> PathBuf {
    solver_tests().join("fixtures")
}

/// Whether this run records (`ROEMER_GOLDEN_RECORD=1`) instead of asserting.
pub fn recording() -> bool {
    std::env::var("ROEMER_GOLDEN_RECORD").is_ok_and(|v| v == "1")
}

/// A fresh scratch folder for one case.
pub fn scratch(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("roemer_golden_{tag}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// The case's run file on the GPU (`[evolution] device = "gpu"` in format 2, which is read through its upgrade; `[device]`
/// in format 3) or as it is.
pub fn text_for(c: &Case, gpu: bool) -> String {
    if gpu && c.text.starts_with("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[gauge]\neta = 2.0\n[evolution.damping]\nkappa1 = 0.02\n") {
        return format!("{}\n[device]\nkind = \"gpu\"\n", c.text);
    }
    if gpu { c.text.replace("[evolution]\n", "[evolution]\ndevice = \"gpu\"\n") } else { c.text.clone() }
}

/// What a case produced.
#[derive(Clone, Debug, PartialEq)]
pub struct Digest {
    /// Over the main output and the outcome.
    pub output: String,
    /// Over the other files.
    pub files: String,
    /// "completed" or the error (output folder replaced).
    pub result: String,
    /// Human-readable lines: each series' rows and last row, the attributes digested.
    pub summary: Vec<String>,
}

/// The counts of doubtful horizons (0.16) are not in the digests recorded before, nor can a fixture written before know its first rows:
/// `tests/coarse_horizons.rs` compares them, also through a resume. That the digests stay proves that the rows did not change.
fn is_a_mark_of_a_horizon(attr: &str) -> bool {
    attr.starts_with("horizon") && ["_too_coarse", "_large_expansion", "_left_box", "_not_found"].iter().any(|e| attr.ends_with(e))
}

/// Nor are the count of rows with short waves on the spheres of Ψ₄ and the spheres' rings, those of `adm` too (0.16): `tests/wave_spheres.rs` compares them.
fn is_a_mark_of_a_sphere(attr: &str) -> bool {
    (attr.starts_with("waves") || attr.starts_with("psi4") || attr.starts_with("cce_worldtube") || attr.starts_with("adm")) && (attr.ends_with("_short_waves") || attr.ends_with("_rings"))
}

/// (`chi_floor`, a count of 0.15, is not in the digests recorded before: `tests/chi_floor.rs` compares it.)
const SKIPPED_ATTRS: [&str; 6] = ["timing", "time", "version", "git_commit", "resumed_by", "chi_floor"];
const PATH_ATTRS: [&str; 2] = ["branch_from", "failure_snapshot"];
const CANONICAL_NAN: u64 = 0x7ff8_0000_0000_0000;

fn bits(v: f64) -> u64 {
    if v.is_nan() { CANONICAL_NAN } else { v.to_bits() }
}

/// The attribute `result` as the digests were recorded: until 0.13 a run whose `t_end` is not a whole number of steps
/// said "completed to t = <t_end>"; it now says where it ended and why (`refined_tov`, `branch_courant`). The digests
/// stay, and so prove that only this text changed.
fn result_as_recorded(v: &str) -> String {
    match v.split_once(" (t_end = ").and_then(|(_, r)| r.split_once(" is not a whole number of steps")) {
        Some((t_end, _)) if v.starts_with("completed to t = ") => format!("completed to t = {t_end}"),
        _ => v.to_string(),
    }
}

/// The digest of an output and an outcome (see the module's description).
pub fn digest_output(o: &RunOutput, result: &str, also_skip: &[&str]) -> (String, Vec<String>) {
    let mut h = Sha256::new();
    let mut summary = Vec::new();
    h.update(format!("result {result}\n").as_bytes());
    for (k, v) in o.attrs() {
        if SKIPPED_ATTRS.contains(&k) || also_skip.contains(&k) || is_a_mark_of_a_horizon(k) || is_a_mark_of_a_sphere(k) {
            continue;
        }
        let v = if PATH_ATTRS.contains(&k) { Path::new(v).file_name().map_or(v.to_string(), |f| f.to_string_lossy().into_owned()) } else { v.to_string() };
        let v = if k == "result" { result_as_recorded(&v) } else { v };
        h.update(format!("attr {k}={v}\n").as_bytes());
        let short: String = v.chars().take(100).collect();
        summary.push(format!("attr {k} = {}", short.replace('\n', "\\n")));
    }
    for (name, s) in o.all_series() {
        h.update(format!("series {name} {}\n", s.columns.join(",")).as_bytes());
        for r in &s.rows {
            for v in r {
                h.update(&bits(*v).to_le_bytes());
            }
        }
        let last = s.rows.last().map(|r| r.iter().take(6).map(|v| format!("{v:.6e}")).collect::<Vec<_>>().join(" ")).unwrap_or_default();
        summary.push(format!("series {name}: {} rows x {} columns; last row (first 6) {last}", s.rows.len(), s.columns.len()));
    }
    (hex(&h.finish()), summary)
}

/// The digest of every file under `dir` except the main output `<name>.h5` and the checkpoints.
pub fn digest_files(dir: &Path, name: &str) -> (String, Vec<String>) {
    fn walk(base: &Path, d: &Path, out: &mut Vec<PathBuf>) {
        if let Ok(rd) = std::fs::read_dir(d) {
            for e in rd.flatten() {
                let p = e.path();
                if p.is_dir() {
                    walk(base, &p, out);
                } else {
                    out.push(p.strip_prefix(base).unwrap().to_path_buf());
                }
            }
        }
    }
    let mut files = Vec::new();
    walk(dir, dir, &mut files);
    files.retain(|p| p != Path::new(&format!("{name}.h5")) && !p.starts_with("checkpoints"));
    files.sort();
    let mut h = Sha256::new();
    let mut summary = Vec::new();
    for f in &files {
        let bytes = std::fs::read(dir.join(f)).unwrap();
        h.update(format!("file {} {}\n", f.display(), bytes.len()).as_bytes());
        h.update(&bytes);
        summary.push(format!("file {} ({} bytes)", f.display(), bytes.len()));
    }
    (hex(&h.finish()), summary)
}

/// Run `rf` text as case `name` into `dir` with `opts`; the outcome as text.
pub fn run_text(text: &str, name: &str, dir: &Path, opts: &RunOptions) -> String {
    let rf = numerical_relativity::run::runfile::parse(text).unwrap_or_else(|e| panic!("{name}: {e}"));
    match run_with(&rf, name, dir, &[], opts, |_| {}) {
        Ok(()) => "completed".into(),
        Err(e) => format!("error: {}", e.to_string().replace(&dir.display().to_string(), "<out>")),
    }
}

/// Run a closure in a one-thread pool when `serial`.
pub fn in_pool<T: Send>(serial: bool, f: impl FnOnce() -> T + Send) -> T {
    if serial { rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap().install(f) } else { f() }
}

/// Run case `c` straight through in `dir` (on the GPU through `base`'s steppers when `gpu`) and digest it. A
/// branch first runs its parent to the branch step in `dir/parent`. With `stop_at`, stop there with a checkpoint
/// (left in `dir/checkpoints`) instead.
pub fn run_case(c: &Case, dir: &Path, base: &RunOptions, gpu: bool, stop_at: Option<usize>) -> Digest {
    in_pool(c.serial, || {
        let mut opts = base.clone();
        opts.checkpoint_minutes = 1e9;
        if let Some((parent, step)) = c.branch {
            let p = cases().into_iter().find(|x| x.name == parent).expect("the branch's parent");
            let pd = dir.join("parent");
            let stop = opts.clone().stop_after_steps(Some(step));
            let r = run_text(&text_for(&p, gpu), parent, &pd, &stop);
            assert_eq!(r, "completed", "{}: the parent {parent} stopping at step {step}", c.name);
            let ck = dir.join(format!("{parent}_step{step}.ckpt"));
            std::fs::rename(pd.join(format!("checkpoints/{parent}.ckpt")), &ck).unwrap();
            std::fs::remove_dir_all(&pd).unwrap();
            opts.branch_from = Some(ck);
        }
        opts.stop_after_steps = stop_at;
        let out = dir.join("out");
        let result = run_text(&text_for(c, gpu), c.name, &out, &opts);
        digest_dir(&out, c.name, &result, &[])
    })
}

/// Control state that the 0.9 refined fluid loop keeps in an output attribute at a checkpoint and does not remove
/// (finding 5.7; C2 moves it into a checkpoint section): a run resumed from a checkpoint still carries it at the
/// end, a run straight through never had it. Left out when a resumed run is compared with the straight one.
pub const RESUME_ONLY_ATTRS: [&str; 1] = ["fluid_budget_pending"];

/// The digest of the run `name` in `out` that ended with `result`, the attributes `also_skip` left out.
pub fn digest_dir(out: &Path, name: &str, result: &str, also_skip: &[&str]) -> Digest {
    // (a run refused before it started writes no output: its digest is its outcome's)
    let o = RunOutput::read(&out.join(format!("{name}.h5"))).unwrap_or_default();
    let (output, mut summary) = digest_output(&o, result, also_skip);
    let (files, fs) = digest_files(out, name);
    summary.extend(fs);
    Digest { output, files, result: result.to_string(), summary }
}

/// The digests file of case `name`.
pub fn digest_path(name: &str) -> PathBuf {
    golden_dir().join("digests").join(format!("{name}.txt"))
}

/// Write the digests of case `name`.
pub fn record(name: &str, d: &Digest) {
    let mut s = format!("# golden digests of case {name} (solver/tests/golden/mod.rs); summary lines are not compared\noutput {}\nfiles {}\nresult {}\n", d.output, d.files, d.result);
    if let Some(case) = name.strip_suffix(".fixture") {
        let why = match case {
            "tov_tracers_fields" => "whose sphere of adm has 16 rings and keeps them (48 in a run started anew since 0.16)",
            "refined_collapse" | "branch_courant" => "which starts from Γ̃ = 0 on the outer two layers of each box (one-sided differences in a run started anew since 0.16; they differ in rounding)",
            _ => "whose first steps were tracked by the rule of 0.9 (first order in time)",
        };
        s += &format!("# {case} resumed from its 0.9 fixture, {why}: not the straight run\n");
    }
    for l in &d.summary {
        s += &format!("# {l}\n");
    }
    std::fs::create_dir_all(digest_path(name).parent().unwrap()).unwrap();
    std::fs::write(digest_path(name), s).unwrap();
}

/// The recorded (output, files, result) of case `name`.
pub fn recorded(name: &str) -> (String, String, String) {
    let text = std::fs::read_to_string(digest_path(name)).unwrap_or_else(|e| panic!("{}: {e} (record with ROEMER_GOLDEN_RECORD=1)", digest_path(name).display()));
    let get = |k: &str| text.lines().find_map(|l| l.strip_prefix(k).map(|v| v.trim().to_string())).unwrap_or_else(|| panic!("{name}: no `{k}` line"));
    (get("output "), get("files "), get("result "))
}

/// Assert that `d` is case `name`'s recorded digest (or record it).
pub fn check(name: &str, d: &Digest) {
    if recording() {
        record(name, d);
        return;
    }
    let (output, files, result) = recorded(name);
    let show = d.summary.join("\n  ");
    assert_eq!(d.result, result, "{name}: the outcome changed\n  {show}");
    assert_eq!(d.output, output, "{name}: the output's digest changed\n  {show}");
    assert_eq!(d.files, files, "{name}: the other files' digest changed\n  {show}");
}

/// The digests a run resumed from the fixture of case `name` is compared with: the straight run's, or its own (`digests/<name>.fixture.txt`)
/// where the straight run can no longer be the same. `fx_vacuum`: 0.9 tracked the punctures of its fixture first order in time for three
/// steps, and a straight run tracks them second order from the start (0.16), so the resumed path starts from another place. The fixture
/// stays as 0.9 wrote it: it is the test of that format. `tov_tracers_fields`: its fixture holds a row of `adm`, read with 16 rings, and the
/// resumed run goes on with 16 (`run::wave_marks`), where a straight run has 48: its digest is the one the straight run had before 0.16.
/// `refined_collapse` and `branch_courant`: their fixtures started from Γ̃ = 0 on the outer two layers of each box, a straight run from
/// one-sided differences there (0.16), which are 0 up to rounding for these stars: also the digests of before.
pub fn digests_of_fixture(name: &str) -> String {
    if matches!(name, "fx_vacuum" | "tov_tracers_fields" | "refined_collapse" | "branch_courant") { format!("{name}.fixture") } else { name.to_string() }
}

/// The fixture checkpoint of case `name`.
pub fn fixture_path(name: &str) -> PathBuf {
    fixtures_dir().join(format!("{name}.ckpt"))
}

/// Resume case `c` from its fixture checkpoint in `dir` (on the GPU when `gpu`) and digest the result. The branch
/// option is not needed: a run with its own checkpoint resumes from it.
pub fn resume_fixture(c: &Case, dir: &Path, base: &RunOptions, gpu: bool) -> Digest {
    in_pool(c.serial, || {
        let out = dir.join("out");
        std::fs::create_dir_all(out.join("checkpoints")).unwrap();
        std::fs::copy(fixture_path(c.name), out.join(format!("checkpoints/{}.ckpt", c.name))).unwrap_or_else(|e| panic!("{}: {e}", fixture_path(c.name).display()));
        let opts = base.clone().checkpoint_minutes(1e9);
        let result = run_text(&text_for(c, gpu), c.name, &out, &opts);
        digest_dir(&out, c.name, &result, &RESUME_ONLY_ATTRS)
    })
}

/// `[checkpoint] keep_last` for case `name` (its `[evolution] t_end` = `t_end`): a run to `t1` keeps the checkpoint
/// of its last step (no `.prev`), and a branch from it with the case's own `t_end` (`roemer run --from`) equals the
/// run straight to `t_end`, computationally equivalent: the state and every observer's state in the checkpoint both
/// keep at `t_end`, and the observers' rows from `t1` on (the series of time rows). The fluid's rest-mass budget
/// (`fluid_interventions`, `fluid.budget`) is left out: a branch counts it from its own start, and so does a fields
/// observer's file index. Without the key the checkpoints are removed. On the GPU through `base`'s steppers when `gpu`.
pub fn keep_last_continues(name: &str, t_end: &str, t1: &str, base: &RunOptions, gpu: bool) {
    let c = cases().into_iter().find(|x| x.name == name).unwrap();
    let text = text_for(&c, gpu);
    let line = format!("t_end = {t_end}\n");
    assert!(text.contains(&line), "{name}: t_end = {t_end}");
    let keep = format!("{text}\n[checkpoint]\nkeep_last = true\n");
    let short = keep.replace(&line, &format!("t_end = {t1}\n"));
    let dir = scratch(&format!("keep_last_{name}_{gpu}"));
    let (first, straight, cont, plain) = (dir.join("first"), dir.join("straight"), dir.join("cont"), dir.join("plain"));
    let mut opts = base.clone();
    opts.checkpoint_minutes = 1e9;
    in_pool(c.serial, || {
        assert_eq!(run_text(&short, name, &first, &opts), "completed");
        assert_eq!(run_text(&keep, name, &straight, &opts), "completed");
        assert_eq!(run_text(&text, name, &plain, &opts), "completed");
    });
    let ck = first.join(format!("checkpoints/{name}.ckpt"));
    assert!(ck.exists(), "{name}: the checkpoint at t1 is kept");
    assert!(!numerical_relativity::run::checkpoint::prev_path(&ck).exists(), "{name}: only the last checkpoint is kept");
    let open = |p: &Path| numerical_relativity::run::resume::open(p, None, false, &mut |_| {}).unwrap().unwrap();
    let rf1 = numerical_relativity::run::runfile::parse(&short).unwrap();
    let dt = rf1.evolution.courant * rf1.grid.spacing;
    let at_t1 = open(&ck);
    assert_eq!(at_t1.clock.step, (rf1.evolution.t_end / dt).round() as usize, "{name}: the kept checkpoint is that of the last step");
    // the default: no checkpoint left
    assert!(!plain.join(format!("checkpoints/{name}.ckpt")).exists() && !numerical_relativity::run::checkpoint::prev_path(&plain.join(format!("checkpoints/{name}.ckpt"))).exists(), "{name}: without keep_last the checkpoints are removed");
    // continued to t_end
    let mut from = opts.clone();
    from.branch_from = Some(ck.clone());
    in_pool(c.serial, || assert_eq!(run_text(&keep, name, &cont, &from), "completed"));
    let (a, b) = (open(&straight.join(format!("checkpoints/{name}.ckpt"))), open(&cont.join(format!("checkpoints/{name}.ckpt"))));
    assert_eq!(a.clock.step, b.clock.step, "{name}: both end at the same step");
    let names = |o: &numerical_relativity::run::resume::Opened| o.ck.sections.iter().map(|s| s.name.clone()).filter(|n| n != "output" && !n.contains("budget")).collect::<Vec<_>>();
    assert_eq!(names(&a), names(&b), "{name}: the same sections");
    for n in names(&a) {
        assert!(a.ck.section(&n) == b.ck.section(&n), "{name}: section {n} differs between the straight and the continued run");
    }
    let (oa, ob) = (RunOutput::read(&straight.join(format!("{name}.h5"))).unwrap(), RunOutput::read(&cont.join(format!("{name}.h5"))).unwrap());
    let t1v: f64 = t1.parse().unwrap();
    let bits = |r: &[f64]| r.iter().map(|v| if v.is_nan() { 0x7ff8_0000_0000_0000 } else { v.to_bits() }).collect::<Vec<_>>();
    let mut compared = 0;
    for s in oa.all_series().filter(|(n, x)| x.columns.first().is_some_and(|c| c == "t") && !n.contains("budget") && *n != "fluid_interventions").map(|(n, _)| n.to_string()).collect::<Vec<_>>() {
        let after: Vec<&Vec<f64>> = oa.series(&s).unwrap().rows.iter().filter(|r| r[0] >= t1v - 1e-9).collect();
        let rows = &ob.series(&s).unwrap_or_else(|| panic!("{name}: the continued run has no series {s}")).rows;
        assert_eq!(after.len(), rows.len(), "{name} {s}");
        for (x, y) in after.iter().zip(rows) {
            assert_eq!(bits(x), bits(y), "{name} {s}: {x:?} vs {y:?}");
        }
        compared += rows.len();
    }
    assert!(compared > 0, "{name}: rows compared");
    assert_eq!(oa.attr("result"), ob.attr("result"));
    let _ = std::fs::remove_dir_all(&dir);
}
