//! Runs on several cards from run files (`[device] gpus`), in emulation: the golden vacuum cases give the digests
//! recorded on the processor, a run continues on any other number of cards, and every error says what is wrong. Needs
//! `--features emulate` (four emulated cards); on real cards the same cases run where the machine has enough of them.
//!
//! `cargo test --release -p numerical-relativity-gpu --features emulate --test golden_cards`

#[path = "../../solver/tests/golden/mod.rs"]
#[allow(dead_code)]
mod golden;

use golden::*;
use numerical_relativity::run::runfile::{parse, upgrade::upgrade_2_to_3};
use numerical_relativity::run::runner::run_with;
use std::path::Path;

fn the_case(name: &str) -> Case {
    cases().into_iter().find(|c| c.name == name).unwrap_or_else(|| panic!("no case {name}"))
}

/// Run case `name` in `out` with this `[device]` table (its boxes in blocks of about 8 points, so that these small ones are
/// cut) until it ends or reaches step `stop`; the outcome and the log.
fn run(name: &str, out: &Path, device: &str, stop: Option<usize>) -> (String, Vec<String>) {
    let c = the_case(name);
    let text = format!("{}\n[device]\n{device}\n", upgrade_2_to_3(&c.text).unwrap().text);
    let mut log = Vec::new();
    let result = in_pool(c.serial, || {
        let rf = parse(&text).unwrap_or_else(|e| panic!("{name}: {e}"));
        let opts = numerical_relativity_gpu::gpu_options().checkpoint_minutes(1e9).stop_after_steps(stop);
        match run_with(&rf, name, out, &[], &opts, |l| log.push(l.to_string())) {
            Ok(()) => "completed".to_string(),
            Err(e) => format!("error: {e}"),
        }
    });
    (result, log)
}

fn cards(n: usize) -> String {
    format!("kind = \"gpu\"\ngpus = {n}\nblock_points = 8")
}

/// Whether the machine has `n` cards.
fn present(n: usize) -> bool {
    let has = numerical_relativity_gpu::device::card_count();
    if has < n {
        println!("skipped: {has} of {n} cards");
    }
    has >= n
}

/// The line of the log that names the cards, checked: `n` of them, each with blocks of every level that has at least `n`.
fn spread(name: &str, log: &[String], n: usize) {
    let line = log.iter().find(|l| l.contains("blocks (on each card)")).unwrap_or_else(|| panic!("{name}: no line on the cards in {log:?}"));
    assert!(line.contains(&format!(": {n} card")), "{line}");
    let levels: Vec<Vec<usize>> = line.split("level ").skip(1).map(|l| l[l.find('(').unwrap() + 1..l.find(')').unwrap()].split(" + ").map(|v| v.parse().unwrap()).collect()).collect();
    assert!(levels.iter().any(|l| l.iter().sum::<usize>() > n), "nothing is cut: {line}");
    for l in &levels {
        assert_eq!(l.len(), n, "{line}");
        assert!(l.iter().sum::<usize>() < n || l.iter().all(|&blocks| blocks > 0), "a card without work: {line}");
    }
}

/// The run in `out` is the recorded one.
fn is_the_recorded(name: &str, out: &Path, result: &str) {
    let d = digest_dir(out, name, result, &[]);
    let (output, files, expected) = recorded(name);
    let show = d.summary.join("\n  ");
    assert_eq!(d.result, expected, "{name}: the outcome\n  {show}");
    assert_eq!(d.output, output, "{name}: the output's digest\n  {show}");
    assert_eq!(d.files, files, "{name}: the other files' digest\n  {show}");
}

/// S5-a: `name` on two cards.
fn on_two_cards(name: &str) {
    if !present(2) {
        return;
    }
    let dir = scratch(&format!("cards_{name}"));
    let (result, log) = run(name, &dir, &cards(2), None);
    spread(name, &log, 2);
    is_the_recorded(name, &dir, &result);
    let _ = std::fs::remove_dir_all(&dir);
}

macro_rules! golden_on_two_cards {
    ($($name:ident),* $(,)?) => { $( #[test] fn $name() { on_two_cards(stringify!($name)); } )* };
}
golden_on_two_cards!(bl_single, chains_common, adaptive, bssn, spectral, xcts_bh, fx_vacuum);

/// S5-b: one step on each device in turn, a checkpoint between them; the last goes to the end.
fn in_legs(tag: &str, legs: &[&str]) {
    if !present(3) {
        return;
    }
    let dir = scratch(&format!("cards_legs_{tag}"));
    let mut result = String::new();
    for (k, device) in legs.iter().enumerate() {
        let last = k + 1 == legs.len();
        let (r, log) = run("fx_vacuum", &dir, device, (!last).then_some(k + 1));
        assert!(k == 0 || log.iter().any(|l| l.contains(&format!("resuming at step {k} "))), "leg {k} did not resume: {log:?}");
        assert_eq!(r, "completed", "leg {k}");
        result = r;
    }
    is_the_recorded("fx_vacuum", &dir, &result);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn from_the_processor_to_two_three_and_one_card() {
    in_legs("a", &["kind = \"cpu\"", &cards(2), &cards(3), "kind = \"gpu\""]);
}

#[test]
fn from_three_cards_to_the_processor_two_and_one() {
    in_legs("b", &[&cards(3), "kind = \"cpu\"", &cards(2), &cards(1)]);
}

/// The fixture written on the processor continues on two cards.
#[test]
fn a_processors_checkpoint_on_two_cards() {
    if !present(2) {
        return;
    }
    let (name, dir) = ("fx_vacuum", scratch("cards_fixture"));
    std::fs::create_dir_all(dir.join("checkpoints")).unwrap();
    std::fs::copy(fixture_path(name), dir.join(format!("checkpoints/{name}.ckpt"))).unwrap();
    let (result, log) = run(name, &dir, &cards(2), None);
    spread(name, &log, 2);
    assert!(log.iter().any(|l| l.contains("resuming")), "{log:?}");
    let d = digest_dir(&dir, name, &result, &RESUME_ONLY_ATTRS);
    assert_eq!((d.output, d.result), (recorded(name).0, recorded(name).2));
    let _ = std::fs::remove_dir_all(&dir);
}

/// S5-d: more cards than there are, or one that is not there: an error that says how many there are, and no run.
#[test]
fn too_few_cards_is_an_error() {
    let has = numerical_relativity_gpu::device::card_count();
    let dir = scratch("cards_too_few");
    for gpus in [format!("{}", has + 1), format!("[0, {has}]")] {
        let (result, log) = run("fx_vacuum", &dir, &format!("kind = \"gpu\"\ngpus = {gpus}"), None);
        assert!(result.starts_with("error: ") && result.contains(&format!("gpus = {gpus}: this machine has {has} card")), "{result}");
        assert!(!log.iter().any(|l| l.contains("t = ")), "it ran: {log:?}");
        assert!(!dir.join("fx_vacuum.h5").exists());
    }
}

/// S5-d: too little memory: the error names the card, the level and the bytes.
#[cfg(feature = "emulate")]
#[test]
fn too_little_memory_is_an_error() {
    use numerical_relativity_gpu::device::{card_bytes, reset_device_peak, set_card_limit};
    let dir = scratch("cards_memory");
    reset_device_peak();
    assert_eq!(run("fx_vacuum", &dir, &cards(2), None).0, "completed");
    let peak = card_bytes(0).1.max(card_bytes(1).1);
    // too little for the coarsest level, and just too little for everything
    for (most, level) in [(peak / 20, "level 1"), (peak - 1000, "level 2")] {
        set_card_limit(Some(most));
        let (result, _) = run("fx_vacuum", &dir, &cards(2), None);
        set_card_limit(None);
        println!("{result}");
        for part in ["card ", " MB for ", level, "could not be allocated", "are free"] {
            assert!(result.starts_with("error: ") && result.contains(part), "no '{part}' in: {result}");
        }
    }
    // (nothing of the failed runs stays on the cards)
    assert_eq!((card_bytes(0).0, card_bytes(1).0), (0, 0));
}
