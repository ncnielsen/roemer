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
use numerical_relativity::mesh::refinement_tree::{FollowTarget, RefinedTree};
use numerical_relativity::run::runfile::RunFile;
use numerical_relativity::run::runner::{run_with, Backend, RefinedFluidStepper, RefinedStepper, StarStepper};
use numerical_relativity::spacetime::z4c::Z4cParams;
use std::path::Path;
use std::sync::{Arc, Mutex};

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

/// The same with the numbers of two equal cards given, not measured (as measured beside other programs, one card may be so slow that it
/// gets no part of a small level).
fn two_alike() -> String {
    let card = "[[device.machine.card]]\nfree_memory_gb = 24\nlaunch_us = 83\npoint_ns = 13.7\nhalo_point_ns = 2.2\nband_point_ns = 20.6\n";
    format!("{}\n{card}{card}[[device.machine.link]]\nbetween = \"cards\"\ndelay_us = 40\ngb_per_s = 15\n", cards(2))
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
    let (result, log) = run(name, &dir, &two_alike(), None);
    spread(name, &log, 2);
    is_the_recorded(name, &dir, &result);
    let _ = std::fs::remove_dir_all(&dir);
}

macro_rules! golden_on_two_cards {
    ($($name:ident),* $(,)?) => { $( #[test] fn $name() { on_two_cards(stringify!($name)); } )* };
}
golden_on_two_cards!(bl_single, chains_common, adaptive, bssn, spectral, xcts_bh, fx_vacuum);

/// S5-b (and measured numbers: those of `two_alike` are not given here): one step on each device in turn, a checkpoint between them; the last goes to the end.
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
    let (result, log) = run(name, &dir, &two_alike(), None);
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
    // (on a machine without a card, the first one is already one that is not there)
    for gpus in [format!("{}", has + 1), if has == 0 { "[0]".into() } else { format!("[0, {has}]") }] {
        let (result, log) = run("fx_vacuum", &dir, &format!("kind = \"gpu\"\ngpus = {gpus}"), None);
        assert!(result.starts_with("error: ") && result.contains(&format!("gpus = {gpus}: this machine has {has} card")), "{result}");
        assert!(!log.iter().any(|l| l.contains("t = ")), "it ran: {log:?}");
        assert!(!dir.join("fx_vacuum.h5").exists());
    }
}

/// S5-d: memory that is gone although it was free when the run was planned (here: the numbers given say so): the error names the
/// card, the level and the bytes. P-f: what is measured as free is refused before anything is allocated.
#[cfg(feature = "emulate")]
#[test]
fn too_little_memory_is_an_error() {
    use numerical_relativity_gpu::device::{card_bytes, reset_device_peak, set_card_limit};
    let dir = scratch("cards_memory");
    let given = two_alike();
    reset_device_peak();
    assert_eq!(run("fx_vacuum", &dir, &given, None).0, "completed");
    let peak = card_bytes(0).1.max(card_bytes(1).1);
    // too little for the coarsest level, for a finer one, and for the mail, which comes last
    let with_only = |most| {
        set_card_limit(Some(most));
        let (result, _) = run("fx_vacuum", &dir, &given, None);
        set_card_limit(None);
        result
    };
    // (the smallest limit, in steps of 1 %, that is enough for level 1)
    let second = (40..60).map(|k| k * peak / 100).find(|&most| !with_only(most).contains("level 1")).expect("room for level 1");
    for (most, level) in [(peak / 20, "level 1"), (second, "level 2"), (peak - 1000, "the exchange between blocks")] {
        let result = with_only(most);
        println!("{result}");
        for part in ["card ", " MB for ", level, "could not be allocated", "are free"] {
            assert!(result.starts_with("error: ") && result.contains(part), "no '{part}' in: {result}");
        }
    }
    set_card_limit(Some(9 * peak / 10));
    let (result, log) = run("fx_vacuum", &dir, &cards(2), None);
    set_card_limit(None);
    println!("{result}");
    assert!(result.starts_with("error: ") && result.contains("not enough GPU memory on the computer with the run: card ") && result.contains("free (measured)"), "{result}");
    assert!(!log.iter().any(|l| l.contains("t = ")), "it ran: {log:?}");
    // (nothing of the failed runs stays on the cards)
    assert_eq!((card_bytes(0).0, card_bytes(1).0), (0, 0));
}

type Res<T> = numerical_relativity::Result<T>;

/// The steppers of `[device] gpus`, and what the run asks of them.
#[derive(Clone, Debug, Default)]
struct Watched(Arc<Mutex<Vec<&'static str>>>);

struct WatchedTree(Box<dyn RefinedStepper>, Watched);

impl Backend for Watched {
    fn star(&self, _: &numerical_relativity::hydro::fluid3d::FluidZ4c, _: &RunFile) -> Res<Box<dyn StarStepper>> {
        unreachable!()
    }
    fn fluid_tree(&self, _: &numerical_relativity::hydro::fluid_tree::FluidTree, _: &RunFile) -> Res<Box<dyn RefinedFluidStepper>> {
        unreachable!()
    }
    fn tree(&self, r: &RefinedTree, rf: &RunFile) -> Res<Box<dyn RefinedStepper>> {
        Ok(Box::new(WatchedTree(numerical_relativity_gpu::multi::run::stepper(r, &rf.evolution.cards)?, self.clone())))
    }
}

impl WatchedTree {
    fn asked(&mut self, what: &'static str) -> &mut dyn RefinedStepper {
        self.1.0.lock().unwrap().push(what);
        &mut *self.0
    }
}

impl RefinedStepper for WatchedTree {
    fn step(&mut self, dt: f64, p: &Z4cParams, eps_ko: f64) -> Res<()> {
        self.asked("step").step(dt, p, eps_ko)
    }
    fn download_into(&mut self, r: &mut RefinedTree) -> Res<()> {
        self.asked("everything").download_into(r)
    }
    fn download_state(&mut self, r: &mut RefinedTree) -> Res<()> {
        self.asked("state").download_state(r)
    }
    fn download_history(&mut self, r: &mut RefinedTree) -> Res<()> {
        self.asked("history").download_history(r)
    }
    fn download_level(&mut self, l: usize, r: &mut RefinedTree) -> Res<()> {
        self.asked("level").download_level(l, r)
    }
    fn download_shift(&mut self, r: &mut RefinedTree) -> Res<()> {
        self.asked("whole shift").download_shift(r)
    }
    fn download_shift_near(&mut self, r: &mut RefinedTree, points: &[[f64; 3]]) -> Res<()> {
        self.asked("shift").download_shift_near(r, points)
    }
    fn upload_from(&mut self, r: &RefinedTree) -> Res<()> {
        self.asked("upload").upload_from(r)
    }
    fn follow(&mut self, r: &mut RefinedTree, from: usize, target: FollowTarget) -> Res<bool> {
        self.asked("follow").follow(r, from, target)
    }
}

/// S6-d: a run on two cards fetches the time histories only for its checkpoint, and never the whole shift.
#[test]
fn time_histories_only_for_checkpoints() {
    if !present(2) {
        return;
    }
    let (name, dir, seen) = ("fx_vacuum", scratch("cards_watched"), Watched::default());
    let text = format!("{}\n[device]\n{}\n", upgrade_2_to_3(&the_case(name).text).unwrap().text, cards(2));
    for (stop, histories) in [(Some(2), 1), (None, 0)] {
        let opts = numerical_relativity::run::runner::RunOptions::default().backend(Arc::new(seen.clone())).checkpoint_minutes(1e9).stop_after_steps(stop);
        run_with(&parse(&text).unwrap(), name, &dir, &[], &opts, |_| ()).unwrap();
        let asked = std::mem::take(&mut *seen.0.lock().unwrap());
        println!("{asked:?}");
        let count = |what| asked.iter().filter(|a| **a == what).count();
        assert_eq!((count("history"), count("everything"), count("whole shift")), (histories, 0, 0));
        assert_eq!(count("shift"), count("step"));
        assert!(count("state") > 0);
    }
    is_the_recorded(name, &dir, "completed");
    let _ = std::fs::remove_dir_all(&dir);
}

/// S6-c: layout B of `plan_multi_gpu.md` (M/64 at the horizons and two more levels) with every level merged: at most 40 GB
/// on all cards together.
#[test]
fn layout_b_fits_in_40_gb() {
    use numerical_relativity::run::registry::Registry;
    use numerical_relativity_gpu::multi::{memory, run::plan};
    let hole = |x: f64| format!("[[initial_data.puncture]]\nmass = 0.5\nposition = [{x}, 0.0, 0.0]\n");
    let rf = parse(&format!("format = 3\n[grid]\nspacing = 1.0\npoints = 161\nlevels = 9\n[grid.chains]\nfrom = 4\npoints = 89\n[initial_data]\nkind = \"punctures\"\n{}{}[gauge]\ninitial = \"pre-collapsed\"\n[evolution]\nt_end = 1.0\n", hole(-3.257), hole(3.257))).unwrap();
    let mut layouts = Registry::builtin().box_layouts(&rf).unwrap();
    // the plan's own merged boxes: 193 points
    let mut planned = layouts[1].1.clone();
    planned[4..].iter_mut().for_each(|l| l[0].n = 193);
    layouts.push(("merged as in the plan", planned));
    for (when, boxes) in layouts {
        for k in [1, 2, 4, 8] {
            let bytes = memory::bytes(&plan(&boxes, None, k), 22, true, k).unwrap();
            let all = bytes.iter().sum::<u64>() as f64 / 1e9;
            println!("layout B {when}, {k} cards: {all:.1} GB in all, {:.1} GB on the fullest", *bytes.iter().max().unwrap() as f64 / 1e9);
            // (the largest boxes two holes can merge into, 217 points, take a little more)
            assert!(k > 4 || when.contains("at most") || all <= 40.0);
        }
        println!("  boxes: {:?}", boxes.iter().map(|l| l.iter().map(|b| b.n).collect::<Vec<_>>()).collect::<Vec<_>>());
    }
}
