//! The floor of χ (`spacetime::chi_floor`) says where it acts: in the log, in the output, through a resume, and in
//! `roemer check`. (The card's text against the processor's: `gpu/tests/chi_floor_on_the_card.rs`.)

#[path = "common/floored.rs"]
mod floored;

use numerical_relativity::run::runfile::parse;
use numerical_relativity::run::runner::RunOptions;
use numerical_relativity::spacetime::chi_floor::{FloorRecord, CHI_FLOOR_ATTR};
use std::path::PathBuf;

fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("roemer_chi_floor_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    d
}

/// A hole: one line, the attribute, the same after a resume; and neither when no point is that close to the puncture.
#[test]
fn a_run_says_once_where_the_floor_acts_also_after_a_resume() {
    let dir = scratch("hole");
    let never = RunOptions::default().checkpoint_minutes(1e9);
    let (straight, lines) = floored::run(&floored::hole("cpu"), "straight", &dir, &never);
    let text = straight.attr(CHI_FLOOR_ATTR).expect("the attribute").to_string();
    println!("{lines:?}\n{text}");
    assert_eq!(lines.len(), 1);
    let r = FloorRecord::parse(&text).unwrap();
    assert!(r.first == 0.0 && r.most > 0 && r.most < r.of / 100, "{r:?}");

    let mut stop = never.clone();
    stop.stop_after_steps = Some(2);
    let (_, first) = floored::run(&floored::hole("cpu"), "resumed", &dir, &stop);
    let (resumed, second) = floored::run(&floored::hole("cpu"), "resumed", &dir, &never);
    assert_eq!((first.len(), second.len()), (1, 0), "said once: {first:?} {second:?}");
    assert_eq!(resumed.attr(CHI_FLOOR_ATTR), Some(text.as_str()));

    let farther = floored::hole("cpu").replace("0.002, 0.003, 0.004", "0.04, 0.04, 0.04");
    let (none, lines) = floored::run(&farther, "farther", &dir, &never);
    assert!(none.attr(CHI_FLOOR_ATTR).is_none() && lines.is_empty(), "{lines:?}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// A homogeneous universe, a = 100 τ, through a = 1000: the check knows it, the run finds every point below the floor
/// from there, and its scale factor is right until then.
#[test]
fn a_universe_that_grows_a_thousandfold_meets_the_floor() {
    let text = |t_end: f64| {
        format!("format = 3\n[grid]\npoints = 10\nspacing = 0.6283185307179586\nboundary = \"periodic\"\n[initial_data]\nkind = \"flrw\"\nh0 = 100.0\n[cosmology]\nhubble_courant = 0.01\n[evolution]\nt_end = {t_end:?}\nformulation = \"bssn\"\n[[observe]]\nkind = \"flrw\"\nevery = 1.0\n")
    };
    assert!(parse(&text(9.0)).unwrap().warnings().is_empty());
    let w = parse(&text(11.0)).unwrap().warnings();
    assert!(w.len() == 1 && w[0].contains("chi = 1/a^2 is below 1e-6"), "{w:?}");

    let dir = scratch("universe");
    let (out, lines) = floored::run(&text(11.0), "universe", &dir, &RunOptions::default().checkpoint_minutes(1e9));
    let s = out.series("flrw").unwrap();
    let col = |n: &str| s.columns.iter().position(|c| c == n).unwrap();
    let error = |r: &Vec<f64>| r[col("a_V")] / r[col("a_ref")] - 1.0;
    for r in &s.rows {
        println!("tau = {:.4}: a = {:.4}, relative error {:.3e}", r[0], r[col("a_ref")], error(r));
    }
    let record = FloorRecord::parse(out.attr(CHI_FLOOR_ATTR).expect("the attribute")).unwrap();
    println!("{lines:?}\n{record:?}");
    let first_past = s.rows.iter().find(|r| r[col("a_V")] > 1000.0).expect("a > 1000");
    assert_eq!(lines.len(), 1);
    assert!((record.first - first_past[0]).abs() < 1e-9 && record.most == record.of, "{record:?}, {first_past:?}");
    assert!(s.rows.iter().filter(|r| r[0] < record.first).all(|r| error(r).abs() < 1e-3));
    let _ = std::fs::remove_dir_all(&dir);
}
