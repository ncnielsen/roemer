//! Run files with `[evolution] impose_algebraic_constraints = true` on the processor: black holes, a boson star, stars and a
//! cosmological box ([`imposed::files`]). At the end of every run both constraints hold to round-off at every point; a run
//! stopped with a checkpoint and resumed ends in the bits of the straight one; the key changes the run; and a checkpoint of a
//! run without the key is not resumed with it, but may be branched.
//!
//! `cargo test --release -p numerical-relativity --test algebraic_runs -- --nocapture`

#[path = "common/equality.rs"]
mod equality;
#[path = "common/imposed.rs"]
mod imposed;

use equality::{assert_same, scratch, state_differences, Compared, Ended};
use imposed::{assert_holds, files, run, violation};
use numerical_relativity::run::runfile::parse;
use numerical_relativity::run::runner::{run_with, RunOptions};

#[test]
fn both_constraints_hold_and_a_resumed_run_equals_a_straight_one() {
    for f in files() {
        let dir = scratch(&format!("imposed_{}", f.name));
        let [straight, resumed, off] = ["straight", "resumed", "off"].map(|d| dir.join(d));
        run(&f.text, &straight, RunOptions::default(), None);
        let a = Ended::read(&straight);
        assert_holds(&f, &a);
        run(&f.text, &resumed, RunOptions::default(), Some(2));
        let log = run(&f.text, &resumed, RunOptions::default(), None);
        assert!(log.iter().any(|l| l.contains("resuming at step 2 ")), "{}: {log:?}", f.name);
        let c = assert_same(&format!("{}: straight against resumed", f.name), &a, &Ended::read(&resumed));
        run(&f.without_the_key(), &off, RunOptions::default(), None);
        let b = Ended::read(&off);
        let v = violation(b.state(f.state), f.fields);
        println!("{}: {} values of the state equal after a resume; without the key |det - 1| ≤ {:.1e}, |tr A| ≤ {:.1e}", f.name, c.values, v[0], v[1]);
        assert!(v[0] > 1e-12, "{}: without the key the constraint holds too: {v:?}", f.name);
        assert!(!state_differences(&a.sections, &b.sections, &mut Compared::default()).is_empty(), "{}: the key changes nothing", f.name);
        let _ = std::fs::remove_dir_all(&dir);
    }
}

/// The key is part of the numerics: a resume with another value is refused, a branch is not.
#[test]
fn a_checkpoint_without_the_key_is_branched_and_not_resumed() {
    let f = files().into_iter().find(|f| f.name == "star_on_one_level").unwrap();
    let (dir, off) = (scratch("imposed_branch"), f.without_the_key());
    run(&off, &dir.join("run"), RunOptions::default(), Some(2));
    let on = parse(&f.text).unwrap();
    let refused = run_with(&on, equality::NAME, &dir.join("run"), &[], &RunOptions::default(), |_| {}).unwrap_err().to_string();
    assert!(refused.contains("impose_algebraic_constraints") || refused.contains("numerics differ"), "{refused}");
    let from = equality::checkpoint_path(&dir.join("run"));
    run(&f.text, &dir.join("branch"), RunOptions::default().branch_from(Some(from)), None);
    assert_holds(&f, &Ended::read(&dir.join("branch")));
    let _ = std::fs::remove_dir_all(&dir);
}

/// The formulations without these variables name the key they refuse.
#[test]
fn other_formulations_refuse_the_key() {
    for (kind, text) in [("gh", equality::gh(false)), ("sgb", equality::SGB.to_string())] {
        let with = text.replace("[evolution]\n", "[evolution]\nimpose_algebraic_constraints = true\n");
        let read = |t: &str| if kind == "gh" { numerical_relativity::spacetime::gh::runfile::parse(t).map(|_| ()).map_err(|e| e.to_string()) } else { numerical_relativity::spacetime::sgb::runfile::parse(t).map(|_| ()).map_err(|e| e.to_string()) };
        read(&text).unwrap();
        let e = read(&with).unwrap_err();
        assert!(e.contains("[evolution] impose_algebraic_constraints"), "{kind}: {e}");
    }
}
