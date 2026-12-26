//! Where the search for a horizon starts (`run::horizon_search`): a horizon that nearly fills its box is found at every output, although a sphere
//! 1.3 times as large, the usual start, does not fit; and for one that does not fit its box the log says so once, with the level that would do.

#[path = "common/small_box.rs"]
mod small_box;

use numerical_relativity::run::output::RunOutput;
use numerical_relativity::run::runfile::parse;
use numerical_relativity::run::runner::{run_with, RunOptions};
use small_box::{hole, observer, TIGHT, TOO_SMALL};
use std::path::{Path, PathBuf};

fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("roemer_horizon_search_start_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    d
}

/// The output and the warnings of observers in the log.
fn run(text: &str, name: &str, dir: &Path, stop: Option<usize>) -> (RunOutput, Vec<String>) {
    let mut lines = Vec::new();
    run_with(&parse(text).unwrap(), name, dir, &[], &RunOptions::default().checkpoint_minutes(1e9).stop_after_steps(stop), |l| lines.push(l.to_string())).unwrap();
    (RunOutput::read(&dir.join(format!("{name}.h5"))).unwrap_or_default(), lines.into_iter().filter(|l| l.contains("warning: observer")).collect())
}

fn bits(o: &RunOutput) -> Vec<Vec<u64>> {
    o.series("horizon").unwrap().rows.iter().map(|r| r.iter().map(|v| v.to_bits()).collect()).collect()
}

/// A box of half-width 1.42 horizon radii: found at each output, on its own level, with the right mass; also through a resume.
#[test]
fn a_horizon_that_nearly_fills_its_box_is_found_at_every_output() {
    let dir = scratch("tight");
    let text = hole(TIGHT, "cpu", &observer(TIGHT, ""));
    let (own, lines) = run(&text, "own", &dir, None);
    let rows = &own.series("horizon").unwrap().rows;
    println!("{lines:#?}\n{:?}", rows.iter().map(|r| &r[..4]).collect::<Vec<_>>());
    assert!(rows.len() == 3 && rows.iter().all(|r| (r[1] - 1.0).abs() < 2e-3), "{rows:?}");
    // the usual start would not have fitted: it needs three cells to the faces
    let room = TIGHT * 0.5 * (1.0 - 3.0 / 16.0);
    assert!(rows.iter().all(|r| 1.3 * r[2] > room && 1.05 * r[2] < room));
    assert!(lines.is_empty(), "{lines:#?}");
    run(&text, "resumed", &dir, Some(1));
    assert_eq!(bits(&own), bits(&run(&text, "resumed", &dir, None).0));
    let _ = std::fs::remove_dir_all(&dir);
}

/// A horizon larger than its box: the rows are empty, with and without the key `level`, and the log says once why and which level would do; that level does.
#[test]
fn a_horizon_that_does_not_fit_its_box_is_said_with_the_level_that_would_do() {
    let dir = scratch("small");
    for (name, keys) in [("own", ""), ("given", "level = 3\n")] {
        let (out, lines) = run(&hole(TOO_SMALL, "cpu", &observer(TOO_SMALL, keys)), name, &dir, None);
        println!("{lines:#?}\n{:?}", out.attr("horizon_left_box"));
        assert!(out.series("horizon").unwrap().rows.iter().all(|r| r[1].is_nan()));
        assert_eq!(lines.len(), 1);
        assert!(["on level 3 (half-width 0.56): the surface left the box", "On level 2 (half-width 1.12) it is found, with mean radius 0.", "give the observer level = 2,"].iter().all(|w| lines[0].contains(w)), "{lines:#?}");
        assert!(out.attr("horizon_left_box").unwrap().contains("; rows: 3; first at t = 0.0; "));
    }
    let (out, lines) = run(&hole(TOO_SMALL, "cpu", &observer(TOO_SMALL, "level = 2\n")), "coarser", &dir, None);
    assert!(out.series("horizon").unwrap().rows.iter().all(|r| (r[1] - 1.0).abs() < 2e-3) && lines.is_empty(), "{lines:#?}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// `roemer check` says it before the run, for a hole in a box less than twice its horizon's radius; not for one with room.
#[test]
fn check_says_beforehand_that_the_box_is_small() {
    let small = |keys: &str| parse(&hole(TOO_SMALL, "cpu", &observer(TOO_SMALL, keys))).unwrap().warnings().into_iter().filter(|w| w.contains("The horizon may grow out of it")).collect::<Vec<_>>();
    println!("{:#?}", small(""));
    assert!(small("").len() == 1 && small("")[0].contains("[[observe 1]] horizon: the box of level 3 reaches 0.56"));
    assert!(small("level = 2\n").len() == 1 && small("level = 1\n").is_empty());
}
