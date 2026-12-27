//! A single black hole from FUKA (`kind = "fuka_hole"`, synthetic values) on the GPU against the processor, in every bit of the output and
//! of the state at the end: on the card, and stopped there and resumed on the processor.
//!
//! `cargo test --release -p numerical-relativity-gpu --features emulate --test fuka_hole_on_the_card`

#[path = "../../solver/tests/common/equality.rs"]
mod equality;

use equality::{assert_same, on_gpu, scratch, Ended, NAME};
use numerical_relativity::initial_data::fuka::km_per_unit;
use numerical_relativity::initial_data::fuka_hole::{HoleSpec, RawHole};
use numerical_relativity::initial_data::lorene::write_points_in;
use numerical_relativity::run::runfile::parse;
use numerical_relativity::run::runner::run_with;
use numerical_relativity_gpu::gpu_options;

#[test]
fn a_hole_from_fuka_runs_alike_on_the_card() {
    if !numerical_relativity_gpu::gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let dir = scratch("fuka_hole");
    let values = dir.join("hole.values");
    let text = format!(
        "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.2\npoints = 33\nlevels = 2\n[initial_data]\nkind = \"fuka_hole\"\nfile = \"{}\"\nhorizon_radius = 0.779327\n[gauge]\neta = 2.0\n[evolution]\nt_end = 0.15\ncourant = 0.25\n[evolution.damping]\nkappa1 = 0.02\n[checkpoint]\nkeep_last = true\n[[observe]]\nkind = \"constraints\"\nevery = 0.05\nr_in = 1.0\nr_out = 1.3\n",
        values.display()
    );
    let rf = parse(&text).unwrap();
    let points = dir.join("hole.points");
    write_points_in(&points, &HoleSpec::of(&rf).unwrap().points(&rf).unwrap(), km_per_unit()).unwrap();
    RawHole::synthetic(&points, 0.3).unwrap().write(&values).unwrap();
    let go = |tag: &str, first: Option<&str>, text: &str| {
        let out = dir.join(tag);
        if let Some(first) = first {
            run_with(&parse(first).unwrap(), NAME, &out, &[], &gpu_options().stop_after_steps(Some(1)).checkpoint_minutes(1e9), |_| {}).unwrap();
        }
        let mut log = Vec::new();
        run_with(&parse(text).unwrap(), NAME, &out, &[], &gpu_options(), |l| log.push(l.to_string())).unwrap();
        assert_eq!(first.is_some(), log.iter().any(|l| l.contains("resuming at step 1 ")), "{tag}: {log:?}");
        Ended::read(&out)
    };
    let card = on_gpu(&text);
    let cpu = go("processor", None, &text);
    for (tag, first, then) in [("card", None, &card), ("card_then_processor", Some(card.as_str()), &text)] {
        let c = assert_same(tag, &cpu, &go(tag, first, then));
        println!("{tag}: {} rows and {} values of the state equal the processor's", c.rows, c.values);
        assert!(c.rows == 4 && c.values > 100_000);
    }
    let _ = std::fs::remove_dir_all(&dir);
}
