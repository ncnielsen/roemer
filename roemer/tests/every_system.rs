//! For a small run of every system: stopped and continued, branched, refused with another value, and not computed twice.
#![cfg(feature = "cli")]
use numerical_relativity::run::output::RunOutput;
use numerical_relativity::run::runner::{RunOptions, run_with};
use numerical_relativity::spacetime::{gh, sgb};
use std::path::{Path, PathBuf};
use std::process::Command;

struct Folder(PathBuf);

impl Folder {
    fn new(name: &str) -> Self {
        let d = std::env::temp_dir().join(format!("roemer_system_{name}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        Self(d)
    }

    /// `roemer run` of `text` as run.toml: whether it ended well, and all that it said.
    fn roemer(&self, text: &str, args: &[&str]) -> (bool, String) {
        std::fs::write(self.0.join("run.toml"), text).unwrap();
        let o = Command::new(env!("CARGO_BIN_EXE_roemer")).arg("run").args(args).arg("run.toml").current_dir(&self.0).env("CUDA_VISIBLE_DEVICES", "").env("HIP_VISIBLE_DEVICES", "").output().unwrap();
        (o.status.success(), String::from_utf8_lossy(&o.stdout).into_owned() + &String::from_utf8_lossy(&o.stderr))
    }

    fn output(&self, out: &str) -> RunOutput {
        RunOutput::read(&self.0.join(out).join("run.h5")).unwrap()
    }
}

/// Run `text` into `out` and stop after `steps` steps, with a checkpoint.
fn stopped(text: &str, out: &Path, steps: usize) {
    let opts = RunOptions::default().checkpoint_minutes(1e9).stop_after_steps(Some(steps));
    let log = &mut |_: &str| {};
    if gh::runfile::is_gh(text) {
        gh::run::run(text, "run", out, &[], None, &opts, log).unwrap();
    } else if sgb::runfile::is_sgb(text) {
        sgb::run::run(text, "run", out, &[], None, &opts, log).unwrap();
    } else {
        run_with(&numerical_relativity::run::runfile::parse(text).unwrap(), "run", out, &[], &opts, log).unwrap();
    }
}

/// The file with every default written out.
fn full(text: &str) -> String {
    if gh::runfile::is_gh(text) {
        gh::runfile::parse(text).unwrap().full_text
    } else if sgb::runfile::is_sgb(text) {
        sgb::runfile::parse(text).unwrap().full_text
    } else {
        numerical_relativity::run::runfile::parse(text).unwrap().full_text
    }
}

/// The rows of every series from the time `t` on are the same to the last bit. (The budget of a star's rest mass counts from the start of
/// the run, and so from the branch's own.)
fn same_rows(whole: &RunOutput, other: &RunOutput, t: f64) {
    assert!(whole.all_series().count() > 0 && whole.all_series().count() == other.all_series().count());
    for (name, series) in whole.all_series().filter(|(n, _)| t == 0.0 || *n != "fluid_interventions") {
        let bits = |rows: &[Vec<f64>]| rows.iter().filter(|r| r[0] >= t - 1e-9).map(|r| r.iter().map(|v| v.to_bits()).collect::<Vec<_>>()).collect::<Vec<_>>();
        let there = &other.series(name).unwrap().rows;
        let (a, b) = (bits(&series.rows), bits(there));
        assert!(!a.is_empty() && a == b, "{name}: {:?}\n{there:?}", series.rows);
    }
}

fn check(name: &str, text: &str, branches: bool) {
    let d = Folder::new(name);
    let text = &format!("format = 4\ndefaults = \"0.17\"\n{text}");
    assert!(text.contains("dissipation = 0.1\n"));
    let changed = &text.replace("dissipation = 0.1\n", "dissipation = 0.05\n");
    // the same run in other words: a comment, every default written out, other checkpoints
    let reworded = &format!("# a comment\n{}\n", full(text).replace("minutes = 15.0", "minutes = 7.0"));
    assert!(reworded.contains("minutes = 7.0"), "{reworded}");

    let (ok, said) = d.roemer(text, &["--out", "whole"]);
    assert!(ok, "{said}");
    let whole = d.output("whole");
    for again in [text, reworded] {
        let (ok, said) = d.roemer(again, &["--out", "whole"]);
        assert!(ok && said.contains("with these settings and input files: skipped"), "{said}");
    }

    // stopped, refused with another value, and continued
    stopped(text, &d.0.join("parts"), 2);
    let ck = d.0.join("run_stopped.ckpt");
    std::fs::copy(d.0.join("parts/checkpoints/run.ckpt"), &ck).unwrap();
    let (ok, said) = d.roemer(changed, &["--out", "parts"]);
    assert!(!ok && said.contains("[evolution] dissipation was 0.1 and is 0.05") && said.contains("--out"), "{said}");
    let (ok, said) = d.roemer(reworded, &["--out", "parts"]);
    assert!(ok, "{said}");
    same_rows(&whole, &d.output("parts"), 0.0);

    // branched
    let from = ck.to_str().unwrap();
    let (ok, said) = d.roemer(text, &["--from", from, "--out", "same"]);
    if branches {
        assert!(ok, "{said}");
        let same = d.output("same");
        same_rows(&whole, &same, same.attr("branch_time").unwrap().parse().unwrap());
        let (ok, said) = d.roemer(changed, &["--from", from, "--out", "other"]);
        assert!(ok, "{said}");
        assert!(d.output("other").attr("branch_from").unwrap().ends_with("run_stopped.ckpt"));
    } else {
        assert!(!ok && said.contains("branching is not available"), "{said}");
        assert!(!d.0.join("same/run.h5").exists());
    }

    // another value is another run
    let (ok, said) = d.roemer(changed, &["--out", "whole"]);
    assert!(ok && said.contains("replaces whole/run.h5 (completed") && said.contains("with other settings or input files"), "{said}");
    let _ = std::fs::remove_dir_all(&d.0);
}

const END: &str = "[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\ndissipation = 0.1\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"constraints\"\nevery = 0.25\n";

#[test]
fn one_grid() {
    check("grid", &format!("system = \"vacuum\"\n[grid]\nspacing = 0.4\npoints = 21\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = 1.0\nposition = [0.1, 0.1, 0.1]\n{END}"), true);
}

#[test]
fn a_hole_on_refined_boxes() {
    check("hole", &format!("system = \"vacuum\"\n[grid]\nspacing = 0.8\npoints = 21\nlevels = 2\n[grid.follow]\nbody = 1\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = 1.0\nposition = [0.1, 0.1, 0.1]\n{END}[[observe]]\nkind = \"track\"\nevery = 0.25\n"), true);
}

const STAR: &str = "[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\nk = 100.0\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-10\n";

#[test]
fn a_star_on_one_grid() {
    check("star", &format!("system = \"fluid\"\n[grid]\nspacing = 1.0\npoints = 25\n{STAR}{END}[[observe]]\nkind = \"fluid\"\nevery = 0.25\n"), true);
}

#[test]
fn a_star_on_refined_boxes() {
    check("star_boxes", &format!("system = \"fluid\"\n[grid]\nspacing = 1.0\npoints = 25\nlevels = 2\n{STAR}{END}[[observe]]\nkind = \"fluid\"\nevery = 0.25\n"), true);
}

#[test]
fn a_boson_star() {
    check("boson", &format!("system = \"complex_scalar\"\n[grid]\nspacing = 1.0\npoints = 21\nlevels = 2\n[initial_data]\nkind = \"boson_star\"\n[[initial_data.star]]\ncentral_amplitude = 0.05\nposition = [0.0, 0.0, 0.0]\n{END}[[observe]]\nkind = \"noether\"\nevery = 0.25\n"), true);
}

#[test]
fn a_proca_star() {
    check("proca", &format!("system = \"proca\"\n[grid]\nspacing = 1.0\npoints = 21\nlevels = 2\n[initial_data]\nkind = \"proca_star\"\ndr = 0.01\n[[initial_data.star]]\nfrequency = 0.9\nposition = [0.0, 0.0, 0.0]\n{END}[[observe]]\nkind = \"noether\"\nevery = 0.25\n"), true);
}

#[test]
fn a_universe() {
    check(
        "universe",
        "system = \"cosmology\"\n[grid]\nspacing = 0.39269908169872414\npoints = 16\n[boundary]\nkind = \"periodic\"\n[initial_data]\nkind = \"curvature_perturbation\"\nh0 = 100.0\na_zeta = 1e-3\nsigma = 0.5\nk_star = 3.0\nseed = 1\n[evolution]\nt_end = 0.05\ndissipation = 0.1\nformulation = \"bssn\"\n[[observe]]\nkind = \"flrw\"\nevery = 0.01\n",
        false,
    );
}


const HOLE: &str = "[grid]\nspacing = 0.4\npoints = 33\nlevels = 2\n[initial_data]\nkind = \"kerr_schild\"\nmass = 1.0\n[[observe]]\nkind = \"constraints\"\nevery = 0.1\n";

#[test]
fn generalized_harmonic() {
    check("gh", &format!("system = \"vacuum\"\n{}[[excision]]\nbody = 1\nradius = 1.4\n[evolution]\nformulation = \"gh\"\nt_end = 0.3\ndissipation = 0.1\n", HOLE.replace("mass = 1.0\n", "mass = 1.0\nposition = [0.0, 0.0, 0.0]\n")), true);
}

#[test]
fn scalar_gauss_bonnet() {
    check("sgb", &format!("system = \"scalar_gauss_bonnet\"\n{HOLE}[[excision]]\nbody = 1\nradius = 1.1\n[scalar_gauss_bonnet]\nlambda = 0.01\nswitch_off = [1.4, 1.9]\n[evolution]\nt_end = 0.3\ndissipation = 0.1\n"), true);
}
