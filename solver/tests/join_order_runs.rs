//! Run files with `[evolution] join_order = 6` on the processor: black holes in boxes that follow them, in chains and adaptive, and a boson star
//! ([`join_order::files`]). A run stopped with a checkpoint and resumed ends in the bits of the straight one; the key changes the run; 4 written
//! out does not; a checkpoint of a run without the key is not resumed with it, nor the other way round, but may be branched, unless a box
//! has no room. And what is refused.
//!
//! `cargo test --release -p numerical-relativity --test join_order_runs -- --nocapture`

#[path = "common/equality.rs"]
mod equality;
#[path = "common/join_order.rs"]
mod join_order;

use equality::{assert_same, scratch, Ended};
use join_order::{files, run, without_the_key, File, KEY};
use numerical_relativity::mesh::join::JoinOrder;
use numerical_relativity::run::runfile::parse;
use numerical_relativity::run::runner::{build, check_layout, run_with, RunOptions};

fn file(name: &str) -> File {
    files().into_iter().find(|f| f.name == name).unwrap()
}

/// How many values differ in a bit (boxes that adapt may differ in their number of points: all of them).
fn changed(a: &[f64], b: &[f64]) -> usize {
    if a.len() == b.len() { a.iter().zip(b).filter(|(x, y)| x.to_bits() != y.to_bits()).count() } else { a.len() }
}

fn a_resumed_run_equals_a_straight_one_and_the_key_acts(name: &str) {
    let f = file(name);
    let dir = scratch(&format!("join_order_{name}"));
    let end = |tag: &str, text: &str| {
        run(text, &dir.join(tag), RunOptions::default(), None);
        Ended::read(&dir.join(tag))
    };
    let straight = end("straight", &f.text);
    assert!(straight.state(f.state).iter().all(|v| v.is_finite()), "{name}: not finite");
    run(&f.text, &dir.join("resumed"), RunOptions::default(), Some(2));
    let log = run(&f.text, &dir.join("resumed"), RunOptions::default(), None);
    assert!(log.iter().any(|l| l.contains("resuming at step 2 ")), "{name}: {log:?}");
    let c = assert_same(&format!("{name}: straight against resumed"), &straight, &Ended::read(&dir.join("resumed")));
    let off = end("off", &without_the_key(&f));
    let (a, b) = (straight.state(f.state), off.state(f.state));
    println!("{name}: {} values of the state equal after a resume; the key changes {} of {}", c.values, changed(a, b), a.len());
    assert!(changed(a, b) > a.len() / 50, "{name}: the key changes {} of {} values", changed(a, b), a.len());
    assert_same(&format!("{name}: 4 written out"), &off, &end("four", &f.text.replace(KEY, "join_order = 4\n")));
    let _ = std::fs::remove_dir_all(&dir);
}

macro_rules! runs {
    ($($name:ident),* $(,)?) => {
        $( #[test] fn $name() { a_resumed_run_equals_a_straight_one_and_the_key_acts(stringify!($name)); } )*
        #[test]
        fn every_file_is_run() {
            assert_eq!(files().iter().map(|f| f.name).collect::<Vec<_>>(), [$(stringify!($name)),*]);
        }
    };
}
runs!(hole, chains, adaptive, boson_star);

/// The run's tree is the one stepped by hand with the order set.
#[test]
fn the_key_is_the_trees_order() {
    let f = file("hole");
    let text = f.text.replace("[grid.follow]\nbody = 1\n", "");
    assert_ne!(text, f.text);
    let dir = scratch("join_order_by_hand");
    run(&text, &dir, RunOptions::default(), None);
    let rf = parse(&text).unwrap();
    assert_eq!(build(&rf).unwrap().join_order(), JoinOrder::Six);
    let mut tree = build(&parse(&text.replace(KEY, "")).unwrap()).unwrap();
    tree.set_join_order(JoinOrder::Six).unwrap();
    let dt = rf.evolution.courant * rf.grid.spacing;
    for _ in 0..(rf.evolution.t_end / dt).round() as usize {
        tree.step(dt, &rf.gauge.params, rf.evolution.dissipation);
    }
    let by_hand: Vec<f64> = tree.levels.iter().flatten().flat_map(|b| b.grid.raw().iter().copied()).collect();
    assert_eq!(changed(Ended::read(&dir).state(f.state), &by_hand), 0);
    let _ = std::fs::remove_dir_all(&dir);
}

/// The key is part of the numerics: a resume with the other value is refused both ways, a branch is not.
#[test]
fn a_checkpoint_is_branched_and_not_resumed_with_the_other_value() {
    let f = file("boson_star");
    let (dir, off) = (scratch("join_order_branch"), without_the_key(&f));
    for (tag, first, then) in [("run", &off, &f.text), ("run_on", &f.text, &off)] {
        run(first, &dir.join(tag), RunOptions::default(), Some(2));
        let refused = run_with(&parse(then).unwrap(), equality::NAME, &dir.join(tag), &[], &RunOptions::default(), |_| {}).unwrap_err().to_string();
        assert!(refused.contains("a checkpoint of another run") && refused.contains("[evolution] join_order was"), "{refused}");
    }
    let from = equality::checkpoint_path(&dir.join("run"));
    run(&f.text, &dir.join("branch"), RunOptions::default().branch_from(Some(from)), None);
    run(&off, &dir.join("run"), RunOptions::default(), None);
    let (branch, run) = (Ended::read(&dir.join("branch")), Ended::read(&dir.join("run")));
    assert!(changed(branch.state(f.state), run.state(f.state)) > 0);
    let _ = std::fs::remove_dir_all(&dir);
}

/// Refused by name: a box with four cells of room and not five, one level, a fluid, a formulation with boxes of its own, another number.
#[test]
fn what_is_refused() {
    // with the holes further out the boxes of level 2 have four cells of room
    let six = &file("chains").text.replace("1.55, 0.05", "1.95, 0.05");
    let near = &six.replace(KEY, "");
    check_layout(&parse(near).unwrap()).unwrap();
    let e = check_layout(&parse(six).unwrap()).unwrap_err().to_string();
    println!("{e}");
    assert!(e.contains("[evolution] join_order = 6") && e.contains("must lie 5 cells") && e.contains("join_order = 4"), "{e}");
    let one = |t: &str| t.replace("levels = 3\n[grid.chains]\nfirst_level = 3\npoints = 13\n", "");
    parse(&one(near)).unwrap();
    for key in [KEY, "join_order = 4\n"] {
        let e = parse(&one(six).replace(KEY, key)).map(|_| ()).unwrap_err().to_string();
        assert!(e.contains("[evolution] join_order") && e.contains("one level"), "{e}");
    }
    let mut rf = parse(&one(near)).unwrap();
    rf.evolution.join_order = JoinOrder::Six;
    let e = numerical_relativity::run::runner::validate(&rf).unwrap_err().to_string();
    assert!(e.contains("join_order = 6 has no effect with one level"), "{e}");
    let star = join_order::imposed::files().into_iter().find(|f| f.name == "star_mc").unwrap().text;
    let e = parse(&star.replace(join_order::imposed::KEY, KEY)).map_err(|e| e.to_string()).and_then(|rf| check_layout(&rf).map_err(|e| e.to_string())).unwrap_err();
    assert!(e.contains("[evolution] join_order = 6 is for runs without a fluid"), "{e}");
    let with = |t: &str| t.replace("[evolution]\n", &format!("[evolution]\n{KEY}"));
    let gh = numerical_relativity::spacetime::gh::runfile::parse(&with(&equality::gh(false))).map(|_| ()).unwrap_err().to_string();
    let sgb = numerical_relativity::spacetime::sgb::runfile::parse(&with(equality::SGB)).map(|_| ()).unwrap_err().to_string();
    assert!(gh.contains("join_order") && sgb.contains("join_order"), "{gh}\n{sgb}");
    for wrong in ["join_order = 5\n", "join_order = 8\n", "join_order = \"6\"\n"] {
        let e = parse(&six.replace(KEY, wrong)).map(|_| ()).unwrap_err().to_string();
        assert!(e.contains("[evolution] join_order"), "{wrong}: {e}");
    }
}
