//! Run files with `[evolution] join_uncopied` and `join_refill` on the processor ([`join_edges::files`]). A run stopped with a checkpoint and
//! resumed ends in the bits of the straight one; each key changes the run; its default written out does not; a checkpoint of a run without
//! the keys is not resumed with them, but may be branched. And what is refused.
//!
//! `cargo test --release -p roemer-core --test join_edges_runs -- --nocapture`

#[path = "common/equality.rs"]
mod equality;
#[path = "common/join_edges.rs"]
mod join_edges;

use equality::{assert_same, scratch, Ended};
use join_edges::{files, nested, run, File};
use roemer_core::run::runfile::parse;
use roemer_core::run::runner::{check_layout, run_with, RunOptions};

/// How many values differ in a bit (boxes that adapt may differ in their number of points: all of them).
fn changed(a: &[f64], b: &[f64]) -> usize {
    if a.len() == b.len() { a.iter().zip(b).filter(|(x, y)| x.to_bits() != y.to_bits()).count() } else { a.len() }
}

fn end(dir: &std::path::Path, text: &str) -> Ended {
    run(text, dir, RunOptions::default(), None);
    Ended::read(dir)
}

fn a_resumed_run_equals_a_straight_one_and_the_keys_act(name: &str) {
    let f = files().into_iter().find(|f| f.name == name).unwrap();
    let dir = scratch(&format!("join_edges_{name}"));
    let straight = end(&dir.join("straight"), &f.text);
    assert!(straight.state(f.state).iter().all(|v| v.is_finite()), "{name}: not finite");
    run(&f.text, &dir.join("resumed"), RunOptions::default(), Some(2));
    let log = run(&f.text, &dir.join("resumed"), RunOptions::default(), None);
    assert!(log.iter().any(|l| l.contains("resuming at step 2 ")), "{name}: {log:?}");
    let c = assert_same(&format!("{name}: straight against resumed"), &straight, &Ended::read(&dir.join("resumed")));
    let off = end(&dir.join("off"), &f.without_the_keys());
    let acts = |what: &str, a: &Ended, b: &Ended| {
        let (a, b) = (a.state(f.state), b.state(f.state));
        println!("{name}: {what} changes {} of {} values", changed(a, b), a.len());
        assert!(changed(a, b) > a.len() / 50, "{name}: {what}");
    };
    println!("{name}: {} values of the state equal after a resume", c.values);
    acts(f.keys.trim(), &straight, &off);
    if f.keys.lines().count() == 2 {
        // (the edge is filled again only together with the other key where the order is 4)
        let one = f.text.replace("join_refill = true\n", "");
        acts("join_refill beside join_uncopied", &straight, &end(&dir.join("one"), &one));
    }
    let defaults = end(&dir.join("defaults"), &f.text.replace(f.keys, "join_uncopied = 1\njoin_refill = false\n"));
    assert_same(&format!("{name}: the defaults written out"), &off, &defaults);
    let _ = std::fs::remove_dir_all(&dir);
}

macro_rules! runs {
    ($($name:ident),* $(,)?) => {
        $( #[test] fn $name() { a_resumed_run_equals_a_straight_one_and_the_keys_act(stringify!($name)); } )*
        #[test]
        fn every_file_is_run() {
            assert_eq!(files().iter().map(|f| f.name).collect::<Vec<_>>(), [$(stringify!($name)),*]);
        }
    };
}
runs!(z4c_uncopied_0, z4c_uncopied_2, ccz4_both, bssn_refill, bssn_both, moving, adaptive, boson_star);

/// The keys are part of the numerics: a resume with other values is refused both ways, a branch is not.
#[test]
fn a_checkpoint_is_branched_and_not_resumed_with_other_values() {
    let f: File = files().into_iter().find(|f| f.name == "bssn_both").unwrap();
    let (dir, off) = (scratch("join_edges_branch"), f.without_the_keys());
    for (tag, first, then) in [("run", &off, &f.text), ("run_on", &f.text, &off)] {
        run(first, &dir.join(tag), RunOptions::default(), Some(2));
        let refused = run_with(&parse(then).unwrap(), equality::NAME, &dir.join(tag), &[], &RunOptions::default(), |_| {}).unwrap_err().to_string();
        let named = ["join_uncopied was", "join_refill was"].iter().all(|k| refused.contains(&format!("[evolution] {k}")));
        assert!(refused.contains("a checkpoint of another run") && named, "{refused}");
    }
    let from = equality::checkpoint_path(&dir.join("run"));
    run(&f.text, &dir.join("branch"), RunOptions::default().branch_from(Some(from)), None);
    let (branch, run) = (Ended::read(&dir.join("branch")), end(&dir.join("run"), &off));
    assert!(changed(branch.state(f.state), run.state(f.state)) > 0);
    let _ = std::fs::remove_dir_all(&dir);
}

fn refusal(text: &str) -> String {
    parse(text).and_then(|rf| check_layout(&rf)).expect_err(text).to_string()
}

/// Refused by name: a choice without effect, one level, a fluid, RAM expansion, a box of which nothing would be taken, other numbers.
#[test]
fn what_is_refused() {
    let with = |order, keys: &str| nested(25, "bssn", order, keys);
    for (text, says) in [
        (with(4, "join_refill = true\n"), vec!["join_refill = true has no effect with join_order = 4", "join_uncopied = 0, or join_order = 6"]),
        (with(6, "join_uncopied = 2\njoin_refill = true\n"), vec!["join_refill = true has no effect with join_order = 6", "join_uncopied ≤ 1"]),
        (with(4, "join_uncopied = 5\n"), vec!["join_uncopied = 5", "25 points per side", "29 or more"]),
        (with(4, "join_uncopied = 9\n"), vec!["join_uncopied"]),
        (with(4, "join_uncopied = -1\n"), vec!["join_uncopied"]),
        (with(4, "join_refill = 1\n"), vec!["join_refill must be true or false"]),
    ] {
        let e = refusal(&text);
        assert!(says.iter().all(|s| e.contains(s)), "{says:?}: {e}");
    }
    let one = with(4, "").replace("levels = 3\n", "levels = 1\n").replace("join_order = 4\n", "KEY");
    parse(&one.replace("KEY", "")).unwrap();
    for key in ["join_uncopied = 1\n", "join_uncopied = 0\n", "join_refill = false\n"] {
        let e = refusal(&one.replace("KEY", key));
        assert!(e.contains("one level"), "{e}");
    }
    let (key, star) = (join_edges::join_order::imposed::KEY, join_edges::join_order::imposed::files().into_iter().find(|f| f.name == "star_mc").unwrap().text);
    let e = refusal(&star.replace(key, "join_uncopied = 0\n"));
    assert!(e.contains("[evolution] join_uncopied = 0 is not available with a fluid"), "{e}");
    for key in ["join_uncopied = 0", "join_refill = true"] {
        let e = refusal(&format!("{}[device]\nkind = \"gpu\"\nram_expansion = true\n", with(6, &format!("{key}\n"))));
        assert!(e.contains(&format!("[evolution] {key} is not available with RAM expansion")), "{e}");
    }
    for device in ["gpus = 2\n", "block_points = 8\n"] {
        parse(&format!("{}[device]\nkind = \"gpu\"\n{device}", with(6, "join_uncopied = 0\n"))).unwrap();
        let e = refusal(&format!("{}[device]\nkind = \"gpu\"\n{device}", with(6, "join_refill = true\n")));
        assert!(e.contains("[evolution] join_refill = true is not available on several cards or in blocks"), "{e}");
    }
    parse(&format!("{}[device]\nkind = \"gpu\"\n", with(6, "join_refill = true\n"))).unwrap();
    let put = |t: &str| t.replace("[evolution]\n", "[evolution]\njoin_uncopied = 0\n");
    let gh = roemer_core::spacetime::gh::runfile::parse(&put(&equality::gh(false))).map(|_| ()).unwrap_err().to_string();
    let sgb = roemer_core::spacetime::sgb::runfile::parse(&put(equality::SGB)).map(|_| ()).unwrap_err().to_string();
    assert!(gh.contains("join_uncopied") && sgb.contains("join_uncopied"), "{gh}\n{sgb}");
}

/// Nine nested boxes of 65 points in BSSN, as of a long run about a spinning hole, have the room for every choice with both orders.
#[test]
fn nine_boxes_of_65_points_take_every_choice() {
    for (order, refills) in [(4, false), (6, true)] {
        let mut keys = vec!["join_uncopied = 0\n", "join_uncopied = 0\njoin_refill = true\n"];
        if refills {
            keys.push("join_refill = true\n");
        }
        for keys in keys {
            let text = nested(65, "bssn", order, keys).replace("levels = 3", "levels = 9").replace("spacing = 0.4", "spacing = 4.0");
            check_layout(&parse(&text).unwrap()).unwrap_or_else(|e| panic!("{order}, {keys}: {e}"));
        }
    }
}

/// The processor time of this program so far, in seconds (Linux: hundredths, all threads).
fn processor_time() -> f64 {
    let stat = std::fs::read_to_string("/proc/self/stat").unwrap();
    let of: Vec<f64> = stat.rsplit_once(')').unwrap().1.split_whitespace().skip(11).take(2).map(|v| v.parse().unwrap()).collect();
    (of[0] + of[1]) / 100.0
}

/// The processor time of a coarse step with each choice over that without, on three nested boxes in BSSN. The choices take turns, and the
/// shortest time of each counts, so that other programs on the computer disturb little. `JOIN_COST` = the points per side (65).
#[test]
#[ignore = "a measurement"]
fn measure_the_cost_of_a_step() {
    let points: usize = std::env::var("JOIN_COST").map_or(65, |n| n.parse().unwrap());
    let ways = [(4, ""), (4, "join_uncopied = 0\n"), (4, "join_uncopied = 0\njoin_refill = true\n"), (6, ""), (6, "join_uncopied = 0\n"), (6, "join_refill = true\n"), (6, "join_uncopied = 0\njoin_refill = true\n")];
    let mut runs: Vec<_> = ways
        .iter()
        .map(|(order, keys)| {
            let rf = parse(&nested(points, "bssn", *order, keys)).unwrap();
            (roemer_core::run::runner::build(&rf).unwrap(), rf, f64::INFINITY)
        })
        .collect();
    for _ in 0..8 {
        for (tree, rf, best) in &mut runs {
            let t = processor_time();
            tree.step(0.1, &rf.gauge.params, rf.evolution.dissipation);
            *best = best.min(processor_time() - t);
        }
    }
    for ((order, keys), (_, _, best)) in ways.iter().zip(&runs) {
        let today = runs[if *order == 4 { 0 } else { 3 }].2;
        println!("{points} points, join_order {order}, {:?}: {best:.2} s of processor time a step, {:.3} times today's", keys.trim(), best / today);
    }
}
