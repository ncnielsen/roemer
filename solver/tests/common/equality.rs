//! Two runs of one run file compared in every bit: every row of every series, and the whole state (every section of the
//! checkpoint of the last step: every box's fields, the states before the last step that a resume needs, the layout of
//! the boxes, the excision, the optical depths, the radiation, the magnetic potentials). Used by `tests/thread_counts.rs`
//! and by the GPU crate's `tests/run_files_on_both_devices.rs`, with the run files both use.
#![allow(dead_code)]

use numerical_relativity::run::checkpoint::{self, Payload, Section};
use numerical_relativity::run::output::RunOutput;
use std::path::{Path, PathBuf};

/// Every run of these tests is called this.
pub const NAME: &str = "run";

/// What a run left: its output and the checkpoint of its last step.
pub struct Ended {
    pub output: RunOutput,
    pub sections: Vec<Section>,
}

impl Ended {
    /// The run in `dir`: `run.h5` and `checkpoints/run.ckpt`.
    pub fn read(dir: &Path) -> Self {
        Self { output: RunOutput::read(&dir.join(format!("{NAME}.h5"))).unwrap(), sections: sections(dir) }
    }

    pub fn rows(&self, series: &str) -> &[Vec<f64>] {
        &self.output.series(series).unwrap_or_else(|| panic!("no series {series}")).rows
    }

    /// The values of a section of numbers.
    pub fn state(&self, name: &str) -> &[f64] {
        values(&self.sections, name)
    }
}

pub fn checkpoint_path(dir: &Path) -> PathBuf {
    dir.join(format!("checkpoints/{NAME}.ckpt"))
}

/// The sections of the checkpoint in `dir`.
pub fn sections(dir: &Path) -> Vec<Section> {
    checkpoint::read(&checkpoint_path(dir), &|_| true).unwrap().sections
}

pub fn values<'a>(sections: &'a [Section], name: &str) -> &'a [f64] {
    let s = sections.iter().find(|s| s.name == name).unwrap_or_else(|| panic!("no section {name} among {:?}", sections.iter().map(|s| &s.name).collect::<Vec<_>>()));
    s.as_f64().unwrap_or_else(|| panic!("{name} does not hold numbers"))
}

/// The bits of a value; every NaN counts as the same (its sign and payload are not a result).
fn bits(v: f64) -> u64 {
    if v.is_nan() {
        f64::NAN.to_bits()
    } else {
        v.to_bits()
    }
}

/// How many numbers of the state were compared, and how many of them are not zero.
#[derive(Clone, Copy, Debug, Default)]
pub struct Compared {
    pub rows: usize,
    pub values: usize,
    pub nonzero: usize,
}

/// Every difference between two states, one line per section (the first differing index, how many, the largest).
pub fn state_differences(a: &[Section], b: &[Section], count: &mut Compared) -> Vec<String> {
    // the output is compared by its series; it also holds times on the clock and who resumed the run
    let names = |s: &[Section]| s.iter().map(|s| s.name.clone()).filter(|n| n != "output").collect::<Vec<_>>();
    if names(a) != names(b) {
        return vec![format!("other sections: {:?} and {:?}", names(a), names(b))];
    }
    let mut out = Vec::new();
    for n in names(a) {
        let find = |s: &[Section]| s.iter().find(|s| s.name == n).unwrap().payload.clone();
        match (find(a), find(b)) {
            (Payload::F64(x), Payload::F64(y)) => {
                if x.len() != y.len() {
                    out.push(format!("{n}: {} and {} values", x.len(), y.len()));
                    continue;
                }
                count.values += x.len();
                count.nonzero += x.iter().filter(|v| **v != 0.0).count();
                let bad: Vec<usize> = (0..x.len()).filter(|&i| bits(x[i]) != bits(y[i])).collect();
                if let Some(&i) = bad.first() {
                    let most = bad.iter().map(|&i| (x[i] - y[i]).abs()).fold(0.0, f64::max);
                    out.push(format!("{n}: {} of {} values differ, first at {i} ({:e} and {:e}), at most by {most:.1e}", bad.len(), x.len(), x[i], y[i]));
                }
            }
            (x, y) => {
                if x != y {
                    out.push(format!("{n}: other bytes"));
                }
            }
        }
    }
    out
}

/// Assert that two runs ended with the same series, the same `result` and the same state, in every bit.
pub fn assert_same(label: &str, a: &Ended, b: &Ended) -> Compared {
    let mut count = Compared::default();
    let mut bad = Vec::new();
    let names = |r: &Ended| r.output.all_series().map(|(n, _)| n.to_string()).collect::<Vec<_>>();
    assert_eq!(names(a), names(b), "{label}: other series");
    for (n, x) in a.output.all_series() {
        let y = b.output.series(n).unwrap();
        assert_eq!(x.columns, y.columns, "{label}: {n}");
        if x.rows.len() != y.rows.len() {
            bad.push(format!("series {n}: {} and {} rows", x.rows.len(), y.rows.len()));
        }
        count.rows += x.rows.len();
        for (i, (p, q)) in x.rows.iter().zip(&y.rows).enumerate() {
            if let Some(c) = (0..p.len()).find(|&c| bits(p[c]) != bits(q[c])) {
                bad.push(format!("series {n}: first at row {i}, column {}: {:e} and {:e}", x.columns[c], p[c], q[c]));
                break;
            }
        }
    }
    bad.extend(state_differences(&a.sections, &b.sections, &mut count));
    assert!(bad.is_empty(), "{label}: the runs differ:\n  {}", bad.join("\n  "));
    assert!(count.rows > 0 && count.nonzero > 0, "{label}: nothing was compared: {count:?}");
    let result = a.output.attr("result");
    assert!(result.is_some_and(|r| r.starts_with("completed")), "{label}: {result:?}");
    assert_eq!(result, b.output.attr("result"), "{label}");
    count
}

/// An empty folder of its own for a test.
pub fn scratch(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("roemer_equality_{tag}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// `text` for the GPU: a run file without a `[device]` table gets one.
pub fn on_gpu(text: &str) -> String {
    assert!(!text.contains("[device]"));
    format!("{text}[device]\nkind = \"gpu\"\n")
}

/// Finish a run stopped with a checkpoint at its last step: `rest` makes the last observations and removes the checkpoint,
/// which is put back for [`Ended::read`].
pub fn finish(dir: &Path, rest: impl FnOnce()) {
    let ck = checkpoint_path(dir);
    let kept = std::fs::read(&ck).unwrap();
    rest();
    assert!(!ck.exists(), "a completed run removes its checkpoint");
    std::fs::write(&ck, kept).unwrap();
}

/// The steps of [`gh`]'s and [`SGB`]'s runs.
pub const STEPS: usize = 5;

/// A boosted Kerr–Schild black hole in generalized harmonic form, excised, on three levels whose boxes follow it: the
/// hole starts at x = 0.39 and moves by 0.068 a step, so the box of level 2 (moving by whole cells of 0.8) moves early, when
/// the hole passes x = 0.4, and that of level 3 (cells of 0.4) late, when it passes x = 0.6; the excised sphere moves often.
/// `from_horizon`: simple excision with the shift term, the sphere set from the horizons found; otherwise one-sided
/// differences and the sphere on the data's path.
pub fn gh(from_horizon: bool) -> String {
    let excision = if from_horizon { "from_horizon = true\nbuffer = 0.7\nscheme = \"copy\"" } else { "scheme = \"one_sided\"" };
    format!(
        r#"format = 4
defaults = "0.16"
system = "vacuum"
[grid]
spacing = 0.8
points = 29
levels = 3
[grid.follow]
body = 1
[initial_data]
kind = "kerr_schild"
mass = 0.8
kerr_a = 0.3
position = [0.39, 0.0, 0.0]
velocity = [0.34, 0.0, 0.0]
[gauge]
mu_l = 0.1
mu_s = 0.1
[evolution]
formulation = "gh"
t_end = 1.0
courant = 0.25
dissipation = 0.1
[evolution.damping]
gamma0 = 1.0
[[excision]]
body = 1
radius = 1.1
{excision}
[[observe]]
kind = "horizon"
every = 0.4
[[observe]]
kind = "constraints"
every = 0.4
"#
    )
}

/// A spinning hole in scalar–Gauss–Bonnet gravity on two levels; the scalar grows from zero.
pub const SGB: &str = r#"format = 4
defaults = "0.16"
system = "scalar_gauss_bonnet"
[grid]
spacing = 0.4
points = 29
levels = 2
[scalar_gauss_bonnet]
lambda = 0.05
switch_off = [1.3, 1.8]
[initial_data]
kind = "kerr_schild"
mass = 1.0
kerr_a = 0.5
[evolution]
t_end = 0.5
[[excision]]
body = 1
radius = 1.0
[[observe]]
kind = "horizon"
every = 0.5
[[observe]]
kind = "constraints"
name = "constraint"
every = 0.2
"#;

/// Assert that the scalar field of a run of [`SGB`] is there: on the horizon at the end, and not at the start.
pub fn assert_scalar_grew(e: &Ended) {
    let h = e.rows("horizon");
    let last = h.last().unwrap();
    assert!(h[0][1] == 1.0 && h[0][2] == 0.0, "{h:?}");
    assert!(last[1] == 1.0 && last[2] != 0.0, "{h:?}");
}

/// A synthetic table with the neutrino rates' composition, written to `dir`, for [`hot_star`].
pub fn write_table(dir: &Path) -> PathBuf {
    use numerical_relativity::hydro::eos::tabulated::{model::IdealModel, synthetic};
    let mut t = synthetic(IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 }, [61, 21, 11], 1e-3);
    t.set_composition(numerical_relativity::hydro::neutrinos::model_composition);
    let path = dir.join("table.h5");
    t.write_stellarcollapse(&path, 0.0).unwrap();
    path
}

/// A heated star of a table on two levels, coupled to Z4c, with the `[neutrinos]` keys given, for three steps; it
/// keeps the checkpoint of its last step.
pub fn hot_star(table: &Path, neutrinos: &str, observer: &str) -> String {
    format!(
        r#"format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 1.5
points = 17
levels = 2
[initial_data]
kind = "tov"
rho_c = 1.28e-3
pressure_factor = 1.1
[fluid.atmosphere]
rho_atm = 1e-10
[fluid.eos]
kind = "tabulated"
table = "{}"
cold_temperature_mev = 0.001
atm_temperature_mev = 0.001
[neutrinos]
{neutrinos}
[gauge]
eta = 2.0
[evolution]
t_end = 1.125
[evolution.damping]
kappa1 = 0.02
[checkpoint]
keep_last = true
[[observe]]
kind = "fluid"
every = 0.375
[[observe]]
kind = "neutrinos"
every = 0.375
{observer}
[[observe]]
kind = "track"
every = 0.375
[[observe]]
kind = "constraints"
every = 0.75
r_out = 5.0
"#,
        table.display()
    )
}

/// Assert that every neutrino species has a luminosity at the end of a run of [`hot_star`] with leakage, and optical depths.
pub fn assert_leaks(e: &Ended) {
    let l = &e.rows("neutrinos").last().unwrap()[1..4];
    assert!(l.iter().all(|v| v.is_finite() && *v > 0.0), "{l:?}");
    assert!(e.state("leakage.tau").iter().any(|v| *v > 0.0));
}
