//! Short run files with `[evolution] impose_algebraic_constraints = true`, one for every path that evolves the Z4c variables: used by
//! `tests/algebraic_runs.rs` and by the GPU crate's `tests/algebraic_on_the_card.rs`.
#![allow(dead_code)]

use super::equality::Ended;
use numerical_relativity::run::runfile::parse;
use numerical_relativity::run::runner::{run_with, RunOptions};
use numerical_relativity::spacetime::z4c::{det, inverse, sym6, Z_AT, Z_GT};
use std::path::Path;

pub const KEY: &str = "impose_algebraic_constraints = true\n";

/// A run file of four steps or more, its state's section in the checkpoint and the fields per point there.
pub struct File {
    pub name: &'static str,
    pub text: String,
    pub state: &'static str,
    pub fields: usize,
}

impl File {
    pub fn without_the_key(&self) -> String {
        self.text.replace(KEY, "")
    }

    /// The same run in Z4c with the metric's Γ in the Ricci tensor (`[evolution] ricci_gamma`), and without the constraints imposed.
    pub fn with_the_metrics_gamma(mut self) -> File {
        self.text = self.text.replace(KEY, "ricci_gamma = \"from_metric\"\n").lines().filter(|l| !l.starts_with("formulation = ")).map(|l| format!("{l}\n")).collect();
        if !self.text.contains(DAMPING) {
            self.text += DAMPING;
        }
        self
    }

    /// The same run with the constraint damping κ₁/α as well (`[evolution.damping] divide_by_lapse`).
    pub fn with_damping_divided_by_the_lapse(mut self) -> File {
        assert!(self.text.contains(DAMPING));
        self.text = self.text.replace(DAMPING, "[evolution.damping]\nkappa1 = 0.5\ndivide_by_lapse = true\n");
        self
    }
}

const DAMPING: &str = "[evolution.damping]\nkappa1 = 0.02\n";

fn file(name: &'static str, body: &str, state: &'static str, fields: usize) -> File {
    // (BSSN has no constraint damping)
    let damping = if body.contains("\"bssn\"") { "" } else { DAMPING };
    let text = format!("format = 4\ndefaults = \"0.16\"\n{}\n{damping}[checkpoint]\nkeep_last = true\n", body.trim().replace("KEY\n", KEY));
    assert!(text.contains(KEY));
    File { name, text, state, fields }
}

/// The last state's largest |det γ̃ − 1| and |γ̃^ij Ã_ij|, over every point of every box.
pub fn violation(values: &[f64], fields: usize) -> [f64; 2] {
    let mut worst = [0.0f64; 2];
    for u in values.chunks_exact(fields) {
        let g: [f64; 6] = u[Z_GT..Z_GT + 6].try_into().unwrap();
        let gi = inverse(&g);
        let trace: f64 = (0..9).map(|k| gi[sym6(k / 3, k % 3)] * u[Z_AT + sym6(k / 3, k % 3)]).sum();
        for (w, v) in worst.iter_mut().zip([(det(&g) - 1.0).abs(), trace.abs()]) {
            *w = if v.is_nan() { f64::INFINITY } else { w.max(v) };
        }
    }
    worst
}

/// Run `text` in `dir` until it ends or reaches step `stop`.
pub fn run(text: &str, dir: &Path, opts: RunOptions, stop: Option<usize>) -> Vec<String> {
    let mut log = Vec::new();
    let opts = opts.checkpoint_minutes(1e9).stop_after_steps(stop);
    run_with(&parse(text).unwrap(), super::equality::NAME, dir, &[], &opts, |l| log.push(l.to_string())).unwrap_or_else(|e| panic!("{e}\n{text}"));
    log
}

/// Assert that both constraints hold in the state at the end of a run of `f`.
pub fn assert_holds(f: &File, e: &Ended) {
    let v = violation(e.state(f.state), f.fields);
    println!("{}: |det - 1| ≤ {:.1e}, |tr A| ≤ {:.1e} at every point at the end", f.name, v[0], v[1]);
    assert!(v[0] < 1e-13 && v[1] < 1e-13 * scale_of_a(e.state(f.state), f.fields), "{}: {v:?}", f.name);
}

/// Assert that a box of the run `f` has moved: its place at the end is not the one the run file gives it.
pub fn assert_moved(f: &File, e: &Ended) {
    let layout = e.sections.iter().find(|s| s.name == "tree.layout").and_then(|s| s.as_bytes()).expect("a tree's layout");
    let start = numerical_relativity::run::runner::build(&parse(&f.text).unwrap()).unwrap();
    // (levels, then per level its boxes, each points per side, centre, parent: eight bytes a number)
    let mut numbers = layout.chunks_exact(8).map(|b| b.try_into().unwrap()).map(u64::from_le_bytes);
    let mut next = || numbers.next().unwrap();
    let mut moved = Vec::new();
    for l in 0..next() as usize {
        for i in 0..next() as usize {
            let box_now: [u64; 5] = std::array::from_fn(|_| next());
            let now: [f64; 3] = std::array::from_fn(|a| f64::from_bits(box_now[1 + a]));
            if now != start.levels[l][i].origin {
                moved.push((l + 1, start.levels[l][i].origin, now));
            }
        }
    }
    println!("{}: boxes that moved (level, from, to): {moved:?}", f.name);
    assert!(!moved.is_empty(), "{}: no box moved", f.name);
}

/// The size of the terms that cancel in the trace: at a puncture Ã is not small.
fn scale_of_a(values: &[f64], fields: usize) -> f64 {
    values.chunks_exact(fields).flat_map(|u| &u[Z_AT..Z_AT + 6]).fold(1.0f64, |m, v| m.max(v.abs()))
}

const STAR_ON_LEVELS: &str = r#"
system = "fluid"
[grid]
spacing = 1.25
points = 17
levels = 2
[initial_data]
kind = "tov"
rho_c = 1.28e-3
k = 100.0
radial_velocity = -0.05
[fluid]
prolongation = "PROLONGATION"
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[fluid.atmosphere]
rho_atm = 1e-10
MORE[gauge]
eta = 2.0
[evolution]
t_end = 1.5625
KEY
[[observe]]
kind = "fluid"
every = 0.3125
[[observe]]
kind = "constraints"
every = 0.3125
r_out = 4.0
"#;

/// A star on two levels with this prolongation and these further lines of `[fluid.atmosphere]` and below.
fn star(name: &'static str, prolongation: &str, more: &str) -> File {
    file(name, &STAR_ON_LEVELS.replace("PROLONGATION", prolongation).replace("MORE", more), "tree.fields", 22)
}

pub fn files() -> Vec<File> {
    vec![
        // a hole a hair from where the box of level 3 moves by one cell of level 2, 0.2 (`assert_moved`)
        file(
            "hole",
            r#"
system = "vacuum"
[grid]
spacing = 0.4
points = 29
levels = 3
[grid.follow]
body = 1
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
bare_mass = 1.0
position = [0.09999999, 0.05, 0.05]
momentum = [0.6, 0.0, 0.0]
[gauge]
initial = "pre_collapsed"
eta = 2.0
[evolution]
t_end = 0.6
KEY
[[observe]]
kind = "constraints"
every = 0.2
r_in = 1.5
r_out = 2.2
[[observe]]
kind = "track"
every = 0.1
"#,
            "tree.fields",
            22,
        ),
        // two holes with a chain of boxes each, BSSN
        file(
            "chains",
            r#"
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
t_end = 1.0
formulation = "bssn"
KEY
[[observe]]
kind = "track"
every = 0.2
[[observe]]
kind = "constraints"
every = 0.2
level = 1
r_out = 5.0
"#,
            "tree.fields",
            22,
        ),
        // adaptive boxes, rebuilt every two steps, CCZ4
        file(
            "adaptive",
            r#"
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
formulation = "ccz4"
KEY
[[observe]]
kind = "track"
every = 0.2
[[observe]]
kind = "constraints"
every = 0.4
level = 1
r_out = 6.0
"#,
            "tree.fields",
            22,
        ),
        // matter whose fields follow Z4c's in the same grid: a boson star on two levels, Z4cc
        file(
            "boson_star",
            r#"
system = "complex_scalar"
[grid]
spacing = 1.6
points = 25
levels = 2
[initial_data]
kind = "boson_star"
[[initial_data.star]]
central_amplitude = 0.07
position = [0.0, 0.0, 0.0]
velocity = [0.1, 0.0, 0.0]
[complex_scalar]
potential = "mini"
[gauge]
eta = 2.0
[evolution]
t_end = 2.0
formulation = "z4cc"
KEY
[[observe]]
kind = "constraints"
every = 0.4
r_out = 10.0
"#,
            "tree.fields",
            32,
        ),
        // a star on one level
        file(
            "star_on_one_level",
            r#"
system = "fluid"
[grid]
spacing = 1.0
points = 21
[initial_data]
kind = "tov"
rho_c = 1.28e-3
k = 100.0
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[fluid.atmosphere]
rho_atm = 1e-10
[gauge]
eta = 2.0
[evolution]
t_end = 1.25
KEY
[[observe]]
kind = "fluid"
every = 0.25
[[observe]]
kind = "constraints"
every = 0.25
r_out = 8.0
"#,
            "grid.fields",
            22,
        ),
        // stars on two levels: with "mc" the ghost cells' filling takes the metric, with "minmod" the end of the step does
        star("star_mc", "mc", ""),
        star("star_minmod", "minmod", ""),
        star("star_magnetised", "mc", "failed_recovery = \"atmosphere\"\n[fluid.magnetic]\nb_max = 1e-5\n"),
        file(
            "cosmology",
            r#"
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
KEY
[[observe]]
kind = "flrw"
every = 0.01
[[observe]]
kind = "constraints"
every = 0.03
"#,
            "cosmology.state",
            26,
        ),
    ]
}
