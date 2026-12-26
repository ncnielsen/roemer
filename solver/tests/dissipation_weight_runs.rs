//! Run files with `[evolution] dissipation_weight = "sqrt-chi"` on the processor: black holes, a boson star, stars and a cosmological box
//! ([`weighted::files`]). A run stopped with a checkpoint and resumed ends in the bits of the straight one; the key changes the run; `"one"`
//! does not; and a checkpoint of a run without the key is not resumed with it, but may be branched.
//!
//! `cargo test --release -p numerical-relativity --test dissipation_weight_runs -- --nocapture`

#[path = "common/equality.rs"]
mod equality;
#[path = "common/weighted.rs"]
mod weighted;

use equality::{assert_same, scratch, state_differences, Compared, Ended};
use numerical_relativity::run::runfile::parse;
use numerical_relativity::run::runner::{run_with, RunOptions};
use weighted::{files, imposed::assert_moved, run, without_the_key, KEY};

fn a_resumed_run_equals_a_straight_one_and_the_key_acts(name: &str) {
    let f = files().into_iter().find(|f| f.name == name).unwrap();
    let dir = scratch(&format!("weighted_{name}"));
    let end = |tag: &str, text: &str| {
        run(text, &dir.join(tag), RunOptions::default(), None);
        Ended::read(&dir.join(tag))
    };
    let straight = end("straight", &f.text);
    assert!(straight.state(f.state).iter().all(|v| v.is_finite()), "{name}: not finite");
    if name.starts_with("hole") {
        assert_moved(&f, &straight);
    }
    run(&f.text, &dir.join("resumed"), RunOptions::default(), Some(2));
    let log = run(&f.text, &dir.join("resumed"), RunOptions::default(), None);
    assert!(log.iter().any(|l| l.contains("resuming at step 2 ")), "{name}: {log:?}");
    let c = assert_same(&format!("{name}: straight against resumed"), &straight, &Ended::read(&dir.join("resumed")));
    let off = end("off", &without_the_key(&f));
    let (a, b) = (straight.state(f.state), off.state(f.state));
    // (boxes that adapt may differ in their number of points)
    let changed = if a.len() == b.len() { a.iter().zip(b).filter(|(x, y)| x.to_bits() != y.to_bits()).count() } else { a.len() };
    println!("{name}: {} values of the state equal after a resume; the key changes {changed} of {}", c.values, a.len());
    assert!(changed > a.len() / 4, "{name}: the key changes {changed} of {} values", a.len());
    assert!(!state_differences(&straight.sections, &off.sections, &mut Compared::default()).is_empty());
    let _ = std::fs::remove_dir_all(&dir);
}

macro_rules! runs {
    ($($name:ident),* $(,)?) => {
        $( #[test] fn $name() { a_resumed_run_equals_a_straight_one_and_the_key_acts(stringify!($name)); } )*
        /// Every file is read and has its test.
        #[test]
        fn every_file_is_run() {
            files().iter().for_each(|f| drop(parse(&f.text).unwrap_or_else(|e| panic!("{}: {e}", f.name))));
            assert_eq!(files().iter().map(|f| f.name).collect::<Vec<_>>(), [$(stringify!($name)),*]);
        }
    };
}
runs!(hole, chains, adaptive, boson_star, star_on_one_level, star_mc, star_minmod, star_magnetised, cosmology, hole_with_the_shift_weight, hole_with_the_metrics_gamma);

/// The key is part of the numerics: a resume with another value is refused, a branch is not; `"one"` is the run without the key.
#[test]
fn a_checkpoint_without_the_key_is_branched_and_not_resumed() {
    let f = files().into_iter().find(|f| f.name == "star_on_one_level").unwrap();
    let (dir, off) = (scratch("weighted_branch"), without_the_key(&f));
    run(&off, &dir.join("run"), RunOptions::default(), Some(2));
    let refused = run_with(&parse(&f.text).unwrap(), equality::NAME, &dir.join("run"), &[], &RunOptions::default(), |_| {}).unwrap_err().to_string();
    assert!(refused.contains("dissipation_weight"), "{refused}");
    let from = equality::checkpoint_path(&dir.join("run"));
    run(&f.text, &dir.join("branch"), RunOptions::default().branch_from(Some(from)), None);
    // the same checkpoint goes on under `"one"`, to the bits of the run without the key
    let one = f.text.replace(KEY, "dissipation_weight = \"one\"\n");
    assert_eq!(parse(&one).unwrap(), parse(&off).unwrap());
    run(&one, &dir.join("run"), RunOptions::default(), None);
    run(&off, &dir.join("off"), RunOptions::default(), None);
    assert_same("\"one\" against no key", &Ended::read(&dir.join("off")), &Ended::read(&dir.join("run")));
    let _ = std::fs::remove_dir_all(&dir);
}

/// The formulations without χ name the key they refuse, and a wrong value is refused with the right ones.
#[test]
fn what_is_refused() {
    for (kind, text) in [("gh", equality::gh(false)), ("sgb", equality::SGB.to_string())] {
        let with = text.replace("[evolution]\n", &format!("[evolution]\n{KEY}"));
        let read = |t: &str| if kind == "gh" { numerical_relativity::spacetime::gh::runfile::parse(t).map(|_| ()).map_err(|e| e.to_string()) } else { numerical_relativity::spacetime::sgb::runfile::parse(t).map(|_| ()).map_err(|e| e.to_string()) };
        read(&text).unwrap();
        let e = read(&with).unwrap_err();
        assert!(e.contains("[evolution] unknown key 'dissipation_weight'"), "{kind}: {e}");
    }
    let hole = files().remove(0);
    for wrong in ["dissipation_weight = \"chi\"\n", "dissipation_weight = 1.0\n", "dissipation_weight = true\n"] {
        let e = parse(&hole.text.replace(KEY, wrong)).map(|_| ()).unwrap_err().to_string();
        assert!(e.contains("[evolution] dissipation_weight"), "{wrong}: {e}");
    }
}
