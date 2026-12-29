//! Run files with `[boundary] kind = "sommerfeld"`, and with another `fall_off`, on the processor: black holes, a boson star and stars ([`outer_edge::files`]).
//! A run stopped with a checkpoint and resumed ends in the bits of the straight one; the key changes the run; the default written out does
//! not; a checkpoint of a run without the key is not resumed with it, nor the other way round, but may be branched. And what the two
//! values are: the coarsest grid's `set_radpower` with 1 and with nothing.
//!
//! `cargo test --release -p roemer-core --test outer_edge_runs -- --nocapture`

#[path = "common/equality.rs"]
mod equality;
#[path = "common/outer_edge.rs"]
mod outer_edge;

use equality::{assert_same, scratch, state_differences, Compared, Ended};
use roemer_core::run::runfile::parse;
use roemer_core::run::runner::{build, run_with, RunOptions};
use outer_edge::{files, files_cubed, run, without_the_key, File, CUBED, KEY};

const DEFAULT: &str = "[boundary]\nkind = \"interior_rate\"\n";

fn file(name: &str) -> File {
    files().into_iter().find(|f| f.name == name).unwrap()
}

/// How many values differ in a bit (boxes that adapt may differ in their number of points: all of them).
fn changed(a: &[f64], b: &[f64]) -> usize {
    if a.len() == b.len() { a.iter().zip(b).filter(|(x, y)| x.to_bits() != y.to_bits()).count() } else { a.len() }
}

fn a_resumed_run_equals_a_straight_one_and_the_key_acts(name: &str) {
    resumed_and_acts(name, file(name));
}

fn resumed_and_acts(name: &str, f: File) {
    let dir = scratch(&format!("outer_edge_{name}"));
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
    assert!(changed(a, b) > a.len() / 20, "{name}: the key changes {} of {} values", changed(a, b), a.len());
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
runs!(hole, chains, adaptive, boson_star, star_on_one_level, star_mc, star_minmod, star_magnetised);

/// The same with the default's band falling off with another power (`fall_off`).
macro_rules! runs_cubed {
    ($($test:ident $name:literal),* $(,)?) => {
        $( #[test] fn $test() { resumed_and_acts(stringify!($test), files_cubed().into_iter().find(|f| f.name == $name).unwrap()); } )*
    };
}
runs_cubed!(cubed_hole "hole", cubed_boson_star "boson_star", cubed_star_on_one_level "star_on_one_level", cubed_star_mc "star_mc");

/// A hole in boxes that stay where they are: the run without the key (and with the default written out) is the tree stepped with
/// `set_radpower(Some(1.0))`, the run with it the tree stepped with `set_radpower(None)`, in every bit.
#[test]
fn the_two_values_are_the_two_conditions_of_the_grid() {
    let f = file("hole");
    let on = f.text.replace("[grid.follow]\nbody = 1\n", "");
    let dir = scratch("outer_edge_conditions");
    let mut states = Vec::new();
    for (tag, key, power) in [("none", "", Some(1.0)), ("default", DEFAULT, Some(1.0)), ("sommerfeld", KEY, None), ("cubed", CUBED, Some(3.0))] {
        let text = on.replace(KEY, key);
        run(&text, &dir.join(tag), RunOptions::default(), None);
        let ended = Ended::read(&dir.join(tag));
        let rf = parse(&text).unwrap();
        // (the tree is laid out without the key, and the power set by hand)
        let mut tree = build(&parse(&on.replace(KEY, "")).unwrap()).unwrap();
        tree.levels[0][0].grid.set_radpower(power);
        let dt = rf.evolution.courant * rf.grid.spacing;
        let steps = (rf.evolution.t_end / dt).round() as usize;
        assert!(steps >= 4);
        for _ in 0..steps {
            tree.step(dt, &rf.gauge.params, rf.evolution.dissipation);
        }
        let by_hand: Vec<f64> = tree.levels.iter().flatten().flat_map(|b| b.grid.raw().iter().copied()).collect();
        let state = ended.state(f.state);
        assert_eq!(state.len(), by_hand.len());
        println!("{tag}: {} of {} values differ from the tree stepped with {power:?}", changed(state, &by_hand), state.len());
        assert_eq!(changed(state, &by_hand), 0, "{tag}");
        states.push(by_hand);
    }
    assert_eq!(changed(&states[0], &states[1]), 0);
    assert!(changed(&states[0], &states[2]) > states[0].len() / 20);
    assert!(changed(&states[0], &states[3]) > states[0].len() / 20);
    let _ = std::fs::remove_dir_all(&dir);
}

/// The key is part of the numerics: a resume with the other value is refused both ways, a branch is not; the default written out is the
/// run without the key.
#[test]
fn a_checkpoint_is_branched_and_not_resumed_with_the_other_value() {
    let f = file("star_on_one_level");
    let (dir, off) = (scratch("outer_edge_branch"), without_the_key(&f));
    for (tag, first, then) in [("run", &off, &f.text), ("run_on", &f.text, &off)] {
        run(first, &dir.join(tag), RunOptions::default(), Some(2));
        let refused = run_with(&parse(then).unwrap(), equality::NAME, &dir.join(tag), &[], &RunOptions::default(), |_| {}).unwrap_err().to_string();
        assert!(refused.contains("[boundary] kind was"), "{refused}");
    }
    let from = equality::checkpoint_path(&dir.join("run"));
    run(&f.text, &dir.join("branch"), RunOptions::default().branch_from(Some(from)), None);
    // the same checkpoint goes on under the default written out, to the bits of the run without the key
    let default = f.text.replace(KEY, DEFAULT);
    assert_eq!(parse(&default).unwrap(), parse(&off).unwrap());
    run(&default, &dir.join("run"), RunOptions::default(), None);
    run(&off, &dir.join("off"), RunOptions::default(), None);
    assert_same("the default written out against no key", &Ended::read(&dir.join("off")), &Ended::read(&dir.join("run")));
    let _ = std::fs::remove_dir_all(&dir);
}

/// The formulations with a boundary of their own and the cosmological box name the key they refuse, and a wrong value is refused with the
/// right ones.
#[test]
fn what_is_refused() {
    for (kind, text) in [("gh", equality::gh(false)), ("sgb", equality::SGB.to_string())] {
        let with = text.replace("[evolution]\n", &format!("{DEFAULT}[evolution]\n"));
        let read = |t: &str| if kind == "gh" { roemer_core::spacetime::gh::runfile::parse(t).map(|_| ()).map_err(|e| e.to_string()) } else { roemer_core::spacetime::sgb::runfile::parse(t).map(|_| ()).map_err(|e| e.to_string()) };
        read(&text).unwrap();
        let e = read(&with).unwrap_err();
        assert!(e.contains("[boundary] kind") && e.contains("interior_rate"), "{kind}: {e}");
    }
    let cosmology = outer_edge::imposed::files().into_iter().find(|f| f.name == "cosmology").unwrap().text;
    for key in [KEY, DEFAULT] {
        let e = parse(&cosmology.replace("[boundary]\nkind = \"periodic\"\n", key)).map(|_| ()).unwrap_err().to_string();
        assert!(e.contains("[boundary] kind") && e.contains("periodic"), "{e}");
    }
    let hole = file("hole");
    for wrong in ["[boundary]\nkind = \"radiative\"\n", "[boundary]\nkind = 1.0\n", "[boundary]\nkind = true\n"] {
        let e = parse(&hole.text.replace(KEY, wrong)).map(|_| ()).unwrap_err().to_string();
        assert!(e.contains("[boundary] kind"), "{wrong}: {e}");
    }
}
