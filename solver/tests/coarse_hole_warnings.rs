//! The warnings of a black hole with too few cells per mass and of a large dissipation without a weight (`run::coarse_holes`): in
//! `roemer check` (`RunFile::warnings`) and in the log at the start of a run.

use numerical_relativity::run::runfile::{parse, RunFile};
use numerical_relativity::run::runner::{run_with, RunOptions};

/// A hole at (0.03, 0.03, 0.03) on three levels, finest spacing 0.125.
fn hole(mass: f64, evolution: &str) -> RunFile {
    file("points = 33\nlevels = 3", mass, evolution)
}

fn file(grid: &str, mass: f64, evolution: &str) -> RunFile {
    let text = format!("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.5\n{grid}\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = {mass:?}\nposition = [0.03, 0.03, 0.03]\n[gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n[evolution]\nt_end = 0.25\n{evolution}\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"track\"\nevery = 0.125\n");
    parse(&text).unwrap_or_else(|e| panic!("{e}\n{text}"))
}

const WEIGHT: &str = "dissipation_weight = \"sqrt_chi\"";

fn assert_only(rf: &RunFile, words: &[&[&str]]) {
    let w = rf.warnings();
    assert_eq!(w.len(), words.len(), "{w:#?}");
    for (w, words) in w.iter().zip(words) {
        assert!(w.starts_with("warning: ") && words.iter().all(|x| w.contains(x)), "{words:?}: {w}");
    }
}

#[test]
fn ten_cells_and_a_dissipation_of_a_tenth_give_none() {
    for (mass, evolution) in [(1.25, ""), (1.25, "dissipation = 0.1"), (2.0, "dissipation = 0.05"), (1.3, "dissipation = 0.0")] {
        assert_only(&hole(mass, evolution), &[]);
    }
    assert_only(&hole(1.25, &format!("dissipation = 0.5\n{WEIGHT}")), &[]);
    // 0.5 over 0.05: ten cells in spite of the rounding
    let text = "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.2\npoints = 33\nlevels = 3\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = 0.5\nposition = [0.02, 0.02, 0.02]\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n[gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n";
    assert_only(&parse(text).unwrap(), &[]);
    // no hole, no warning
    assert_only(&parse("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 2.0\npoints = 17\n[initial_data]\nkind = \"flat\"\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\ndissipation = 0.5\n[evolution.damping]\nkappa1 = 0.02\n").unwrap(), &[]);
    assert_only(&parse("format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 1.0\npoints = 25\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\nk = 100.0\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-10\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\ndissipation = 0.5\n[evolution.damping]\nkappa1 = 0.02\n").unwrap(), &[]);
}

#[test]
fn each_warning_names_its_numbers() {
    let cells: &[&str] = &["puncture 1 (mass 0.8, finest spacing 0.125): 6.4;", "at least 10", "track"];
    let sigma: &[&str] = &["dissipation = 0.5", "0.22", "Leave it at 0.1", "track"];
    assert_only(&hole(0.8, ""), &[cells]);
    assert_only(&hole(1.25, "dissipation = 0.5"), &[sigma]);
    assert_only(&hole(1.25, "dissipation = 0.11"), &[&["dissipation = 0.11"]]);
    assert_only(&hole(0.8, "dissipation = 0.5"), &[cells, sigma]);
    // the weight answers the second and not the first
    assert_only(&hole(0.8, &format!("dissipation = 0.5\n{WEIGHT}")), &[cells]);
    // adaptive boxes: the finest level there can be
    assert_only(&file("points = 33\nlevels = 3\n[grid.adaptive]\nevery_steps = 2\ncriterion = \"lapse_gradient\"\nthreshold = 0.05", 0.8, ""), &[&["at most 6.4"]]);
}

/// Two holes on one centred box per level: one lies outside the finest box, and its own spacing counts. The same for `xcts`.
#[test]
fn the_spacing_is_that_of_the_box_that_holds_the_hole() {
    for kind in ["punctures", "xcts"] {
        let text = format!("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.5\npoints = 33\nlevels = 3\n[initial_data]\nkind = \"{kind}\"\n[[initial_data.puncture]]\nbare_mass = 1.5\nposition = [0.03, 0.03, 0.03]\n[[initial_data.puncture]]\nbare_mass = 1.5\nposition = [3.03, 0.03, 0.03]\n[gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n");
        let rf = parse(&text).unwrap_or_else(|e| panic!("{kind}: {e}"));
        assert_only(&rf, &[&["mass: puncture 2 (mass 1.5, finest spacing 0.25): 6.0;"]]);
    }
}

/// The log says both once at the start, and the run goes on.
#[test]
fn a_run_logs_them_at_its_start() {
    let dir = std::env::temp_dir().join(format!("coarse_hole_{}", std::process::id()));
    let log = |rf: &RunFile, tag: &str| {
        let mut l = Vec::new();
        run_with(rf, "hole", &dir.join(tag), &[], &RunOptions::default(), |x| l.push(x.to_string())).unwrap();
        l
    };
    let bad = hole(0.8, "dissipation = 0.5");
    let l = log(&bad, "bad");
    let expected: Vec<String> = bad.warnings().iter().map(|w| format!("hole: {w}")).collect();
    assert_eq!(l[..2], expected[..], "{l:#?}");
    assert_eq!(l.iter().filter(|x| x.contains("cells per mass")).count(), 2, "{l:#?}");
    let l = log(&hole(1.25, ""), "good");
    // (the notice of the floor of χ next to the puncture is another one)
    assert!(!l.iter().any(|x| x.contains("n our tests")), "{l:#?}");
    let _ = std::fs::remove_dir_all(&dir);
}
