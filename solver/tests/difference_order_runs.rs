//! Run files of the generalized harmonic formulation with `[evolution] difference_order = 6` and `join_order = 6`: check C2 of
//! `verification/sixth-order-0.20/PLAN_BOXES.md` and every refusal. A run stopped with a checkpoint and resumed ends in the bits of the straight
//! one, on one thread as on four; the keys change the run; 4 written out is the run without them; a checkpoint does not resume with another
//! value, and a branch may change it.
//!
//! `cargo test --release -p roemer-core --test difference_order_runs -- --nocapture`

#[path = "common/equality.rs"]
mod equality;

use equality::{assert_same, on_gpu, scratch, Ended, NAME};
use roemer_core::run::runner::RunOptions;
use roemer_core::spacetime::gh::run::{build, run as run_gh};
use roemer_core::spacetime::gh::runfile::parse;
use std::path::Path;

const DIFFERENCES: &str = "difference_order = 6\n";
const JOINS: &str = "join_order = 6\n";
const METRIC_ERROR: &str = "[[observe]]\nkind = \"metric_error\"\nevery = 0.1\nr_min = 2.0\nr_max = 3.0\n";

/// A hole at rest on two boxes, 0.1M at the hole; the sphere is small so that the boxes can be.
const HOLE: &str = r#"format = 4
defaults = "0.18"
system = "vacuum"
[grid]
spacing = 0.2
points = 41
levels = 2
[grid.follow]
body = 1
[boundary]
kind = "fixed"
[initial_data]
kind = "kerr_schild"
mass = 1.0
position = [0.03, 0.02, 0.01]
[gauge]
source = "initial"
[evolution]
formulation = "gh"
difference_order = 6
join_order = 6
t_end = 0.2
[evolution.damping]
gamma0 = 1.0
[[excision]]
body = 1
radius = 1.0
scheme = "copy"
[checkpoint]
keep_last = true
[[observe]]
kind = "metric_error"
every = 0.1
r_min = 2.0
r_max = 3.0
[[observe]]
kind = "constraints"
every = 0.1
"#;

/// A gauge wave on one level, whose edge keeps its first values, without the keys.
const WAVE: &str = r#"format = 4
defaults = "0.18"
system = "vacuum"
[grid]
spacing = 0.03125
points = 33
[boundary]
kind = "fixed"
[initial_data]
kind = "gauge_wave"
amplitude = 0.1
[evolution]
formulation = "gh"
t_end = 0.03125
[evolution.damping]
gamma0 = 1.0
[checkpoint]
keep_last = true
[[observe]]
kind = "constraints"
every = 0.015625
"#;

/// The hole on one box.
fn one_level() -> String {
    let text = without(HOLE, &[JOINS, METRIC_ERROR, "levels = 2\n", "[grid.follow]\nbody = 1\n"]);
    text.replace("spacing = 0.2", "spacing = 0.1").replace("points = 41", "points = 61")
}

fn options() -> RunOptions {
    RunOptions::default().checkpoint_minutes(1e9)
}

fn run(text: &str, dir: &Path, opts: RunOptions) -> Result<Vec<String>, String> {
    let mut log = Vec::new();
    run_gh(text, NAME, dir, &[], None, &opts, &mut |l| log.push(l.to_string())).map_err(|e| e.to_string())?;
    Ok(log)
}

fn on(threads: usize, f: impl FnOnce() + Send) {
    rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap().install(f)
}

fn without(text: &str, keys: &[&str]) -> String {
    keys.iter().fold(text.to_string(), |t, k| {
        assert_eq!(t.matches(k).count(), 1, "{k}");
        t.replace(k, "")
    })
}

fn state(e: &Ended) -> Vec<u64> {
    let boxes = e.sections.iter().filter(|s| s.name.starts_with("gh.box/"));
    boxes.flat_map(|s| s.as_f64().unwrap()).map(|v| v.to_bits()).collect()
}

fn check(name: &str, text: &str, keys: &[&str]) {
    let dir = scratch(&format!("difference_order_{name}"));
    let end = |tag: &str, text: &str, threads: usize| {
        on(threads, || drop(run(text, &dir.join(tag), options()).unwrap()));
        Ended::read(&dir.join(tag))
    };
    let straight = end("straight", text, 4);
    let n = state(&straight).len();
    assert!(n > 0 && state(&straight).iter().all(|v| f64::from_bits(*v).is_finite()));
    let c = assert_same(&format!("{name}: 1 thread"), &straight, &end("one", text, 1));
    run(text, &dir.join("resumed"), options().stop_after_steps(Some(2))).unwrap();
    let log = run(text, &dir.join("resumed"), options()).unwrap();
    assert!(log.iter().any(|l| l.contains("resuming at step 2 ")), "{name}: {log:?}");
    assert_same(&format!("{name}: resumed"), &straight, &Ended::read(&dir.join("resumed")));

    let off = end("off", &without(text, keys), 4);
    let four = keys.iter().fold(text.to_string(), |t, k| t.replace(k, &k.replace('6', "4")));
    assert_same(&format!("{name}: 4 written out"), &off, &end("four", &four, 4));
    for key in keys {
        let other = end(key.split(' ').next().unwrap(), &without(text, &[key]), 4);
        let changed = state(&straight).iter().zip(state(&other)).filter(|(a, b)| **a != *b).count();
        println!("{name}: {} values equal on 1 and 4 threads and after a resume; {} changes {changed} of {n}", c.values, key.trim());
        assert!(changed > n / 50, "{name}: {key} changes {changed} of {n}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_hole_at_rest() {
    check("hole", HOLE, &[DIFFERENCES, JOINS]);
}

#[test]
fn a_hole_on_one_level() {
    check("one_level", &one_level(), &[DIFFERENCES]);
}

#[test]
fn a_hole_with_joins_of_sixth_order_alone() {
    check("joins", &without(HOLE, &[DIFFERENCES]), &[JOINS]);
}

/// The keys are part of the numerics: a resume with another value is refused both ways, also from a checkpoint that does not know the keys; a
/// branch may change them.
#[test]
fn a_checkpoint_is_branched_and_not_resumed_with_another_order() {
    let dir = scratch("difference_order_branch");
    for key in [DIFFERENCES, JOINS] {
        let off = without(HOLE, &[key]);
        let name = key.split(' ').next().unwrap();
        for (tag, first, then) in [("off", off.as_str(), HOLE), ("on", HOLE, off.as_str())] {
            let at = dir.join(format!("{name}_{tag}"));
            run(first, &at, options().stop_after_steps(Some(2))).unwrap();
            let e = run(then, &at, options()).unwrap_err();
            assert!(e.contains("a checkpoint of another run") && e.contains(&format!("[evolution] {name} was")), "{e}");
            let to = dir.join(format!("{name}_{tag}_branch"));
            run(then, &to, options().branch_from(Some(equality::checkpoint_path(&at)))).unwrap();
            run(first, &at, options()).unwrap();
            assert_ne!(state(&Ended::read(&at)), state(&Ended::read(&to)));
        }
        let [four, six] = [&off, HOLE].map(|t| parse(t).unwrap().identity);
        let mut old = four.clone();
        old.settings.retain(|(k, _)| k != &format!("[evolution] {name}"));
        assert_eq!(old.settings.len() + 1, four.settings.len());
        four.may_resume(&old, "a.ckpt").unwrap();
        assert!(six.may_resume(&old, "a.ckpt").is_err());
        six.may_branch(&old).unwrap();
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// A branch keeps the boxes' places, and is refused where the wider band leaves them no room or the wider layer reaches the horizon.
#[test]
fn a_branch_without_room_is_refused() {
    let dir = scratch("difference_order_no_room");
    // (8 cells from the parent's middle, where a box of 33 points has 8 to its faces: 4 are left)
    let far = without(HOLE, &[DIFFERENCES, JOINS]).replace("points = 41", "points = 33").replace("position = [0.03", "position = [0.83").replace("radius = 1.0", "radius = 0.7");
    let far = far.replace(METRIC_ERROR, "");
    run(&far, &dir.join("run"), options().stop_after_steps(Some(1))).unwrap();
    let six = far.replace("[evolution]\n", &format!("[evolution]\n{DIFFERENCES}"));
    let e = run(&six, &dir.join("branch"), options().branch_from(Some(equality::checkpoint_path(&dir.join("run"))))).unwrap_err();
    assert!(e.contains("would leave its parent") || e.contains("must lie 5 cells"), "{e}");
    let _ = std::fs::remove_dir_all(&dir);
}

fn refused(text: &str, old: &str, new: &str, words: &[&str]) {
    assert_eq!(text.matches(old).count(), 1, "{old}");
    let text = text.replace(old, new);
    let e = match parse(&text) {
        Err(e) => e,
        Ok(rf) => build(&rf).map(|_| ()).expect_err(&text),
    };
    println!("{e}");
    assert!(words.iter().all(|w| e.contains(w)), "{words:?}: {e}");
}

#[test]
fn what_sixth_order_is_refused_with() {
    const KEY: &str = "[evolution] difference_order = 6";
    build(&parse(HOLE).unwrap()).unwrap();
    for (old, new, words) in [
        ("mass = 1.0\n", "mass = 1.0\nvelocity = [0.1, 0.0, 0.0]\n", "at rest"),
        ("mass = 1.0\n", "mass = 1.0\nkerr_a = 0.1\n", "without spin"),
        ("scheme = \"copy\"", "scheme = \"one_sided\"", "one-sided"),
        ("kind = \"fixed\"", "kind = \"sommerfeld\"", "sommerfeld"),
    ] {
        refused(HOLE, old, new, &[KEY, words]);
        refused(&on_gpu(HOLE), old, new, &[KEY, words]);
    }
    // 0.2M at the hole: the layer reaches beyond the horizon
    refused(&HOLE.replace("spacing = 0.2", "spacing = 0.4"), "radius = 1.0", "radius = 1.5", &[KEY, "copied time derivatives", "the horizon is at 2.000"]);
    // (the edge that holds the constraints needs short steps)
    let short = HOLE.replace("t_end", "courant = 0.1\nt_end");
    parse(&without(&short, &[DIFFERENCES]).replace("\"fixed\"", "\"constraint_preserving\"")).unwrap();
    refused(&short, "kind = \"fixed\"", "kind = \"constraint_preserving\"", &[KEY, "constraint_preserving"]);
    // room: 6 cells with both, 5 with one of them
    let hole = without(HOLE, &[METRIC_ERROR]);
    refused(&hole, "points = 41", "points = 21", &[KEY, "must lie 6 cells"]);
    refused(&without(&hole, &[JOINS]), "points = 41", "points = 17", &[KEY, "must lie 5 cells"]);
    refused(&without(&hole, &[DIFFERENCES]), "points = 41", "points = 17", &["join_order = 6", "must lie 5 cells"]);
}

/// Both keys, together and alone, are for a hole at rest without spin, on one level as on several.
#[test]
fn all_but_a_hole_at_rest_without_spin_are_refused() {
    const AT: &str = "formulation = \"gh\"\n";
    let with = |keys: &str| format!("{AT}{keys}");
    let boxes = |t: &str| t.replacen("[grid]\n", "[grid]\nlevels = 2\n", 1);
    let only = ["black hole at rest without spin only", "Leave the key out"];
    let joins = [&only[..], &["third order in time", "at every output"][..]].concat();
    let one = [&only[..], &["one level was tested with such a hole only"][..]].concat();
    let wave = "kind = \"gauge_wave\"\namplitude = 0.1\n";
    for data in [wave, "kind = \"linear_wave\"\namplitude = 0.01\n", "kind = \"flat\"\n"] {
        let text = WAVE.replace(wave, data);
        // also where the file does not name the edge
        for text in [text.clone(), without(&text, &["[boundary]\nkind = \"fixed\"\n"])] {
            for plain in [text.clone(), boxes(&text)] {
                build(&parse(&plain).unwrap()).unwrap();
            }
            refused(&text, AT, &with(DIFFERENCES), &[&["difference_order = 6"][..], &one].concat());
            refused(&boxes(&text), AT, &with(DIFFERENCES), &[&["difference_order = 6"][..], &joins].concat());
            refused(&boxes(&text), AT, &with(&format!("{DIFFERENCES}{JOINS}")), &[&["difference_order = 6"][..], &joins].concat());
            refused(&boxes(&text), AT, &with(JOINS), &[&["join_order = 6"][..], &joins].concat());
        }
    }
    let alone = without(HOLE, &[DIFFERENCES]);
    for text in [HOLE, &alone, &without(HOLE, &[JOINS]), &one_level()] {
        build(&parse(text).unwrap()).unwrap();
    }
    let (moving, spinning) = ("mass = 1.0\nvelocity = [0.1, 0.0, 0.0]\n", "mass = 1.0\nkerr_a = 0.1\n");
    refused(&alone, "mass = 1.0\n", moving, &["join_order = 6", "at rest without spin", "third order in time"]);
    refused(&alone, "mass = 1.0\n", spinning, &["join_order = 6", "at rest without spin", "spinning one"]);
    refused(&one_level(), "mass = 1.0\n", moving, &["difference_order = 6", "at rest"]);
    refused(&one_level(), "mass = 1.0\n", spinning, &["difference_order = 6", "without spin"]);
}

#[test]
fn other_values_and_other_systems_are_refused() {
    for v in ["5", "8", "6.0", "\"6\""] {
        refused(HOLE, DIFFERENCES, &format!("difference_order = {v}\n"), &["[evolution] difference_order"]);
        refused(HOLE, JOINS, &format!("join_order = {v}\n"), &["[evolution] join_order"]);
    }
    // a card takes what the processor takes, the first card alone and its boxes whole
    for text in [HOLE, &without(HOLE, &[DIFFERENCES]), &without(HOLE, &[JOINS]), &one_level()] {
        let card = on_gpu(text);
        assert_eq!(parse(&card).unwrap().device, "gpu");
        for more in ["gpus = 2\n", "block_points = 16\n", "computers = [\"192.168.1.2:4040\"]\n"] {
            refused(&card, "kind = \"gpu\"\n", &format!("kind = \"gpu\"\n{more}"), &["first card only"]);
        }
    }
    let one = without(HOLE, &["[grid.follow]\nbody = 1\n"]).replace("r_max = 3.0", "r_max = 2.5");
    refused(&one, "levels = 2", "levels = 1", &["[evolution] join_order", "one level"]);

    let with = |t: &str| t.replacen("[evolution]\n", &format!("[evolution]\n{DIFFERENCES}"), 1);
    let main = |t: &str| roemer_core::run::runfile::parse(t).map(|_| ()).map_err(|e| e.to_string());
    let flat = include_str!("../src/run/runfile/every_key/flat.toml");
    let star = include_str!("../src/run/runfile/every_key/stars_polytrope.toml");
    let sgb = |t: &str| roemer_core::spacetime::sgb::runfile::parse(t).map(|_| ());
    sgb(equality::SGB).unwrap();
    for e in [main(&with(flat)), main(&with(star)), sgb(&with(equality::SGB))] {
        let e = e.unwrap_err();
        assert!(e.contains("difference_order"), "{e}");
    }
}

/// Settings that take away what sixth order is for are allowed, with a warning.
#[test]
fn what_is_warned_of() {
    let warnings = |t: &str| parse(t).unwrap().warnings().join("\n");
    assert_eq!(warnings(HOLE), "");
    assert!(warnings(&without(HOLE, &[JOINS])).contains("join_order = 4"));
    let text = without(HOLE, &[METRIC_ERROR]);
    assert!(warnings(&text.replace("source = \"initial\"", "mu_l = 0.1")).contains("first order"));
}
