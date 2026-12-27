//! A horizon read on too coarse a grid, and one that keeps an expansion (`run::horizon_marks`): the log says it once per observer, the
//! output counts the rows, also through a resume; `roemer check` says beforehand what it can.

use numerical_relativity::run::output::RunOutput;
use numerical_relativity::run::runfile::parse;
use numerical_relativity::run::runner::{run_with, RunOptions};
use std::path::{Path, PathBuf};

/// A hole of mass 1 on three levels, the coarsest of `spacing`: at the start its horizon has the radius 0.5.
fn hole(spacing: f64, observers: &str) -> String {
    format!("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = {spacing}\npoints = 33\nlevels = 3\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = 1.0\nposition = [0.053, 0.047, 0.051]\n[gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n[evolution]\nt_end = 0.25\n[evolution.damping]\nkappa1 = 0.02\n{observers}")
}

fn observer(keys: &str) -> String {
    format!("[[observe]]\nkind = \"horizon\"\nevery = 0.0625\nr0 = 0.5\n{keys}")
}

fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("roemer_coarse_horizons_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    d
}

/// The output and the lines of the log about horizons that the run measured (not the estimates at its start).
fn run(text: &str, name: &str, dir: &Path, stop: Option<usize>) -> (RunOutput, Vec<String>) {
    let mut lines = Vec::new();
    let opts = RunOptions::default().checkpoint_minutes(1e9).stop_after_steps(stop);
    run_with(&parse(text).unwrap(), name, dir, &[], &opts, |l| lines.push(l.to_string())).unwrap();
    let out = RunOutput::read(&dir.join(format!("{name}.h5"))).unwrap_or_default();
    (out, lines.into_iter().filter(|l| l.contains("warning: observer")).collect())
}

/// Two observers: one on a level too coarse, one on the finest. Only the first is warned of, once, with its level, cells and remedy.
#[test]
fn a_run_says_once_which_horizon_is_too_coarse_also_after_a_resume() {
    let dir = scratch("once");
    let text = hole(0.25, &format!("{}{}", observer("name = \"horizon_1\"\nlevel = 2\n"), observer("name = \"horizon_2\"\n")));
    let (straight, lines) = run(&text, "straight", &dir, None);
    println!("{lines:#?}\n{:?}", straight.attrs().filter(|a| a.0.starts_with("horizon")).collect::<Vec<_>>());
    let coarse: Vec<_> = lines.iter().filter(|l| l.contains("cells of level")).collect();
    assert_eq!(coarse.len(), 1);
    assert!(["straight: t = 0: warning: observer horizon_1:", "is only 3.9 cells of level 2 (spacing 0.125)", "Leave out its key level", "horizon_1_too_coarse"].iter().all(|w| coarse[0].contains(w)));
    // the attribute agrees with the rows, which are all there
    let rows = &straight.series("horizon_1").unwrap().rows;
    let few: Vec<_> = rows.iter().filter(|r| r[2] / 0.125 < 5.0).collect();
    let text_of = straight.attr("horizon_1_too_coarse").unwrap().to_string();
    assert!(rows.len() == 5 && text_of.contains(&format!("; rows: {}; first at t = 0.0; ", few.len())), "{text_of}");
    assert!(straight.attr("horizon_2_too_coarse").is_none() && straight.attr("horizon_2_large_expansion").is_none());
    // the marks of the expansion are those of the columns
    let large = rows.iter().filter(|r| r[3] * 2.0 * r[1] > 0.1).count();
    assert_eq!(straight.attr("horizon_1_large_expansion").map(|t| t.contains(&format!("; rows: {large}; "))), (large > 0).then_some(true));

    let (_, first) = run(&text, "resumed", &dir, Some(2));
    let (resumed, second) = run(&text, "resumed", &dir, None);
    assert_eq!((first.len(), second.len()), (lines.len(), 0), "{first:?} {second:?}");
    assert_eq!(resumed.attr("horizon_1_too_coarse"), Some(text_of.as_str()));
    let _ = std::fs::remove_dir_all(&dir);
}

/// A surface that keeps a large expansion is reported with its warning, not left out.
#[test]
fn a_surface_with_a_large_expansion_is_written_and_marked() {
    let dir = scratch("expansion");
    let hole = |x: f64| format!("[[initial_data.puncture]]\nbare_mass = 0.5\nposition = [{x}, 0.05, 0.05]\n");
    let text = format!("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.4\npoints = 25\nlevels = 3\n[grid.chains]\nfirst_level = 3\npoints = 17\n[initial_data]\nkind = \"punctures\"\n{}{}[gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n[evolution]\nt_end = 0.4\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"horizon\"\nevery = 0.2\nbody = 1\nlevel = 2\nr0 = 0.3\n", hole(-0.3), hole(0.3));
    let (out, lines) = run(&text, "pair", &dir, None);
    let rows = &out.series("horizon").unwrap().rows;
    println!("{lines:#?}\n{:?}", rows.iter().map(|r| &r[..4]).collect::<Vec<_>>());
    let last = rows.last().unwrap();
    assert!(last[1].is_finite() && last[3] * 2.0 * last[1] > 0.1);
    assert_eq!(lines.iter().filter(|l| l.contains("keeps an expansion")).count(), 1);
    assert!(out.attr("horizon_large_expansion").unwrap().contains("last at t = 0.4"));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn check_says_beforehand_which_level_is_too_coarse() {
    let warnings = |text: &str| -> Vec<String> { parse(text).unwrap().warnings().into_iter().filter(|w| w.contains("horizon")).collect() };
    let w = warnings(&hole(0.4, &observer("level = 2\n")));
    assert_eq!(w.len(), 1, "{w:?}");
    assert!(["warning: [[observe 1]] horizon: level = 2 has spacing 0.2, about 4.0 cells", "mass 1; an estimate", "the finest (3)"].iter().all(|x| w[0].contains(x)), "{w:?}");
    // 8 cells on the finest level, and no key level
    assert!(warnings(&hole(0.4, &observer("level = 3\n"))).is_empty());
    assert!(warnings(&hole(0.4, &observer(""))).is_empty());
    // two holes: each its own mass, the common horizon their sum
    let second = "[[initial_data.puncture]]\nbare_mass = 0.6\nposition = [2.053, 0.047, 0.051]\n[gauge]";
    let pair = |keys: &str| hole(0.4, &observer(keys)).replace("[gauge]", second);
    assert!(warnings(&pair("level = 3\nbody = 2\n"))[0].contains("about 4.8 cells to the horizon's radius (puncture 2, mass 0.6;"));
    assert!(warnings(&pair("level = 3\nbody = 2\n"))[0].contains("Give the hole a finer grid"));
    assert!(warnings(&pair("level = 2\nbody = \"common\"\n")).is_empty(), "6.4 cells for the total mass");
    assert!(warnings(&pair("level = 1\nbody = \"common\"\n"))[0].contains("the common horizon, total mass 1.6"));
}
