//! The floor of χ (`spacetime::chi_floor`) says where it acts: in the log, in the output, through a resume, and in
//! `roemer testbed`; a cosmological run's floor follows the expansion: `cosmology_floor.rs`. (The card's text against the processor's: `gpu/tests/chi_floor_on_the_card.rs`.)

#[path = "common/floored.rs"]
mod floored;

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
