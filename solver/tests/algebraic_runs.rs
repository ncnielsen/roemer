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
use imposed::{assert_holds, assert_moved, files, run, violation};
use numerical_relativity::run::runfile::parse;
use numerical_relativity::run::runner::{run_with, RunOptions};

fn both_constraints_hold_and_a_resumed_run_equals_a_straight_one(name: &str) {
    let f = files().into_iter().find(|f| f.name == name).unwrap();
    let dir = scratch(&format!("imposed_{name}"));
    let [straight, resumed, off] = ["straight", "resumed", "off"].map(|d| dir.join(d));
    run(&f.text, &straight, RunOptions::default(), None);
    let a = Ended::read(&straight);
    assert_holds(&f, &a);
    if name == "hole" {
        assert_moved(&f, &a);
    }
    run(&f.text, &resumed, RunOptions::default(), Some(2));
    let log = run(&f.text, &resumed, RunOptions::default(), None);
    assert!(log.iter().any(|l| l.contains("resuming at step 2 ")), "{name}: {log:?}");
    let c = assert_same(&format!("{name}: straight against resumed"), &a, &Ended::read(&resumed));
    run(&f.without_the_key(), &off, RunOptions::default(), None);
    let b = Ended::read(&off);
    let v = violation(b.state(f.state), f.fields);
    println!("{name}: {} values of the state equal after a resume; without the key |det - 1| ≤ {:.1e}, |tr A| ≤ {:.1e}", c.values, v[0], v[1]);
    assert!(v[0] > 1e-12, "{name}: without the key the constraint holds too: {v:?}");
    assert!(!state_differences(&a.sections, &b.sections, &mut Compared::default()).is_empty(), "{name}: the key changes nothing");
    let _ = std::fs::remove_dir_all(&dir);
}

macro_rules! runs {
    ($($name:ident),* $(,)?) => {
        $( #[test] fn $name() { both_constraints_hold_and_a_resumed_run_equals_a_straight_one(stringify!($name)); } )*
        /// Every file is read and has its test.
        #[test]
        fn every_file_is_run() {
            files().iter().for_each(|f| drop(parse(&f.text).unwrap_or_else(|e| panic!("{}: {e}", f.name))));
            assert_eq!(files().iter().map(|f| f.name).collect::<Vec<_>>(), [$(stringify!($name)),*]);
        }
    };
}
runs!(hole, chains, adaptive, boson_star, star_on_one_level, star_mc, star_minmod, star_magnetised, cosmology);

/// Together with the constraint damping κ₁/α: both constraints hold, a resumed run equals the straight one, and neither key hides the other.
#[test]
fn with_the_damping_divided_by_the_lapse() {
    let f = files().into_iter().find(|f| f.name == "hole").unwrap().with_damping_divided_by_the_lapse();
    let dir = scratch("imposed_and_divided");
    let one = |tag: &str, text: &str| {
        run(text, &dir.join(tag), RunOptions::default(), None);
        Ended::read(&dir.join(tag))
    };
    let both = one("both", &f.text);
    assert_holds(&f, &both);
    run(&f.text, &dir.join("resumed"), RunOptions::default(), Some(2));
    assert_same("both options: straight against resumed", &both, &one("resumed", &f.text));
    for (tag, other) in [("not_imposed", f.without_the_key()), ("not_divided", f.text.replace("divide_by_lapse = true", "divide_by_lapse = false"))] {
        assert_ne!(other, f.text);
        assert!(!state_differences(&both.sections, &one(tag, &other).sections, &mut Compared::default()).is_empty(), "{tag}: no difference");
        let e = run_with(&parse(&f.text).unwrap(), equality::NAME, &dir.join(format!("{tag}_stopped")), &[], &stopped(&other, &dir.join(format!("{tag}_stopped"))), |_| {}).unwrap_err().to_string();
        assert!(e.contains(if tag == "not_imposed" { "impose_algebraic_constraints" } else { "divide_by_lapse" }), "{tag}: {e}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// Run `text` in `dir` for two steps, to be resumed with the options returned.
fn stopped(text: &str, dir: &std::path::Path) -> RunOptions {
    run(text, dir, RunOptions::default(), Some(2));
    RunOptions::default()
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

/// `[evolution] ricci_gamma = "from-metric"` (mark P9 of `verification/published-ricci/PLAN.md`): a resumed run equals the straight one, the key changes
/// the run, and a resume with the other form is refused by name, both ways; a branch is not.
#[test]
fn with_the_metrics_gamma_in_the_ricci_tensor() {
    for name in ["hole", "star_on_one_level", "cosmology"] {
        let f = files().into_iter().find(|f| f.name == name).unwrap();
        let off = f.without_the_key();
        let on = f.with_the_metrics_gamma().text;
        let dir = scratch(&format!("metrics_gamma_{name}"));
        let one = |tag: &str, text: &str| {
            let log = run(text, &dir.join(tag), RunOptions::default(), None);
            (Ended::read(&dir.join(tag)), log)
        };
        let straight = one("straight", &on).0;
        stopped(&on, &dir.join("resumed"));
        let (resumed, log) = one("resumed", &on);
        assert!(log.iter().any(|l| l.contains("resuming at step 2 ")), "{name}: {log:?}");
        assert_same(&format!("{name}, the metric's gamma: straight against resumed"), &straight, &resumed);
        assert!(!state_differences(&straight.sections, &one("off", &off).0.sections, &mut Compared::default()).is_empty(), "{name}: the key changes nothing");
        for (tag, first, then) in [("on_off", &on, &off), ("off_on", &off, &on)] {
            let (dir, opts) = (dir.join(tag), stopped(first, &dir.join(tag)));
            let e = run_with(&parse(then).unwrap(), equality::NAME, &dir, &[], &opts, |_| {}).unwrap_err().to_string();
            assert!(e.contains("ricci_gamma"), "{name}, {tag}: {e}");
        }
        // (cosmological runs do not branch)
        if name != "cosmology" {
            let from = equality::checkpoint_path(&dir.join("on_off"));
            run(&off, &dir.join("branch"), RunOptions::default().branch_from(Some(from)), None);
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
}

/// The formulations without these variables name the key they refuse.
#[test]
fn other_formulations_refuse_the_key() {
    let keys = [("impose_algebraic_constraints", "true"), ("ricci_gamma", "\"evolved\"")];
    keys.iter().for_each(|(key, value)| refused_by_name(key, value));
}

fn refused_by_name(key: &str, value: &str) {
    for (kind, text) in [("gh", equality::gh(false)), ("sgb", equality::SGB.to_string())] {
        let with = text.replace("[evolution]\n", &format!("[evolution]\n{key} = {value}\n"));
        let read = |t: &str| if kind == "gh" { numerical_relativity::spacetime::gh::runfile::parse(t).map(|_| ()).map_err(|e| e.to_string()) } else { numerical_relativity::spacetime::sgb::runfile::parse(t).map(|_| ()).map_err(|e| e.to_string()) };
        read(&text).unwrap();
        let e = read(&with).unwrap_err();
        assert!(e.contains(&format!("[evolution] unknown key '{key}'")), "{kind}: {e}");
    }
}
