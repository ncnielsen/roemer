//! Runs on several cards from run files (`[device] gpus`), in emulation: the golden cases of vacuum, cosmology and stars on refinement
//! trees give the digests recorded on the processor, a run continues on any other number of cards, and every error says what is wrong. Needs
//! `--features emulate` (four emulated cards); on real cards the same cases run where the machine has enough of them.
//!
//! `cargo test --release -p numerical-relativity-gpu --features emulate --test golden_cards`

#[path = "../../solver/tests/golden/mod.rs"]
#[allow(dead_code)]
mod golden;

use golden::*;
use numerical_relativity::run::runfile::parse;
use numerical_relativity::mesh::refinement_tree::{FollowTarget, RefinedTree};
use numerical_relativity::run::runfile::RunFile;
use numerical_relativity::run::runner::{run_with, Backend, RefinedFluidStepper, RefinedStepper, StarStepper};
use numerical_relativity::spacetime::z4c::Z4cParams;
use std::path::Path;
use std::sync::{Arc, Mutex};

fn the_case(name: &str) -> Case {
    cases().into_iter().find(|c| c.name == name).unwrap_or_else(|| panic!("no case {name}"))
}

/// Case `c` with this `[device]` table.
fn text_on(c: &Case, device: &str) -> String {
    format!("{}\n[device]\n{device}\n", c.text)
}

/// Run case `name` in `out` with this `[device]` table (its boxes in blocks of about 8 points, so that these small ones are
/// cut) until it ends or reaches step `stop`; the outcome and the log.
fn run(name: &str, out: &Path, device: &str, stop: Option<usize>) -> (String, Vec<String>) {
    run_from(name, out, device, stop, None)
}

/// The same, branched from this checkpoint.
fn run_from(name: &str, out: &Path, device: &str, stop: Option<usize>, branch: Option<std::path::PathBuf>) -> (String, Vec<String>) {
    let c = the_case(name);
    let text = text_on(&c, device);
    let mut log = Vec::new();
    let result = in_pool(c.serial, || {
        let rf = parse(&text).unwrap_or_else(|e| panic!("{name}: {e}"));
        let mut opts = numerical_relativity_gpu::gpu_options().checkpoint_minutes(1e9).stop_after_steps(stop);
        opts.branch_from = branch;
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
    let card = "[[device.machine.card]]\nfree_memory_gb = 24\nlaunch_us = 83\npoint_ns = 13.7\nhalo_point_ns = 2.2\nband_point_ns = 20.6\nouter_point_ns = 25.8\n";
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
    // (the card words a failure in its own way)
    let (output, files, expected) = recorded(&if the_case(name).gpu_own_digest { format!("{name}.gpu") } else { name.to_string() });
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
golden_on_two_cards!(bl_single, chains_common, adaptive, bssn, spectral, xcts_bh, fx_vacuum, cosmology, refined_tov, refined_stars, refined_collapse, failure_snapshot);

/// F3-a: a branch of a run on two cards, itself on two cards.
#[test]
fn branch_courant() {
    if !present(2) {
        return;
    }
    let (name, dir) = ("branch_courant", scratch("cards_branch_courant"));
    let (parent, step) = the_case(name).branch.expect("a branch");
    assert_eq!(run(parent, &dir.join("parent"), &two_alike(), Some(step)).0, "completed");
    let from = dir.join(format!("{parent}_step{step}.ckpt"));
    std::fs::rename(dir.join(format!("parent/checkpoints/{parent}.ckpt")), &from).unwrap();
    let out = dir.join("out");
    let (result, log) = run_from(name, &out, &two_alike(), None, Some(from));
    spread(name, &log, 2);
    is_the_recorded(name, &out, &result);
    let _ = std::fs::remove_dir_all(&dir);
}

/// S5-b (and measured numbers: those of `two_alike` are not given here): one step of `fx_vacuum` on each device in turn, a checkpoint between them; the last goes to the end.
fn in_legs(tag: &str, legs: &[&str]) {
    in_legs_of("fx_vacuum", 1, tag, legs);
}

/// `steps` steps of case `name` on each device in turn.
fn in_legs_of(name: &str, steps: usize, tag: &str, legs: &[&str]) {
    if !present(3) {
        return;
    }
    let dir = scratch(&format!("cards_legs_{tag}"));
    let mut result = String::new();
    for (k, device) in legs.iter().enumerate() {
        let last = k + 1 == legs.len();
        let (r, log) = run(name, &dir, device, (!last).then_some(steps * (k + 1)));
        assert!(k == 0 || log.iter().any(|l| l.contains(&format!("resuming at step {} ", steps * k))), "leg {k} did not resume: {log:?}");
        assert_eq!(r, "completed", "leg {k}");
        result = r;
    }
    is_the_recorded(name, &dir, &result);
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

/// The path of the holes and every other result of a run whose boxes follow them, compared with the processor's own run (not with a
/// recorded digest): on one card, on two, and with a checkpoint after every step on another device.
#[test]
fn the_path_of_a_hole_is_the_processors() {
    if !present(3) {
        return;
    }
    let dir = scratch("cards_path");
    for name in ["chains_common", "adaptive", "spectral", "fx_vacuum"] {
        let on = |tag: &str, legs: &[&str]| {
            let out = dir.join(format!("{name}_{tag}"));
            let mut result = String::new();
            for (k, device) in legs.iter().enumerate() {
                let last = k + 1 == legs.len();
                result = run(name, &out, device, (!last).then_some(k + 1)).0;
                assert_eq!(result, "completed", "{name}, leg {k} of {tag}");
            }
            digest_dir(&out, name, &result, &[])
        };
        let processor = on("processor", &["kind = \"cpu\""]);
        assert!(processor.summary.iter().any(|l| l.starts_with("series track")), "{name}");
        assert_eq!(on("one", &["kind = \"gpu\""]), processor, "{name}: one card");
        assert_eq!(on("two", &[&two_alike()]), processor, "{name}: two cards");
        assert_eq!(on("legs", &["kind = \"cpu\"", &cards(2), "kind = \"gpu\"", "kind = \"cpu\""]), processor, "{name}: in legs");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// C1-d: a cosmological run stopped on two cards goes on on three, one and the processor.
#[test]
fn a_universe_from_two_cards_to_three_one_and_the_processor() {
    in_legs_of("cosmology", 5, "universe_a", &[&cards(2), &cards(3), "kind = \"gpu\"", "kind = \"cpu\""]);
}

#[test]
fn a_universe_from_the_processor_to_two_cards() {
    in_legs_of("cosmology", 5, "universe_b", &["kind = \"cpu\"", &cards(2)]);
}

/// F3-b: a star that collapses, stopped on two cards before its horizon forms and after it, goes on on three, one and the processor.
#[test]
fn a_star_from_two_cards_to_three_one_and_the_processor() {
    in_legs_of("refined_collapse", 34, "star_a", &[&cards(2), &cards(3), "kind = \"gpu\"", "kind = \"cpu\""]);
}

#[test]
fn a_star_from_the_processor_to_two_cards() {
    in_legs_of("refined_collapse", 104, "star_b", &["kind = \"cpu\"", &cards(2)]);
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
    let (output, _, expected) = recorded(&digests_of_fixture(name));
    assert_eq!((d.output, d.result), (output, expected));
    let _ = std::fs::remove_dir_all(&dir);
}

/// S5-d: more cards than there are, or one that is not there: an error that says how many there are, and no run.
#[test]
fn too_few_cards_is_an_error() {
    let has = numerical_relativity_gpu::device::card_count();
    let dir = scratch("cards_too_few");
    // (on a machine without a card, the first one is already one that is not there)
    let missing = [format!("{}", has + 1), if has == 0 { "[0]".into() } else { format!("[0, {has}]") }];
    for (name, gpus) in ["fx_vacuum", "cosmology"].iter().flat_map(|n| missing.iter().map(move |g| (n, g))) {
        let (result, log) = run(name, &dir, &format!("kind = \"gpu\"\ngpus = {gpus}"), None);
        assert!(result.starts_with("error: ") && result.contains(&format!("gpus = {gpus}: this machine has {has} card")), "{result}");
        assert!(!log.iter().any(|l| l.contains("t = ")), "it ran: {log:?}");
        assert!(!dir.join(format!("{name}.h5")).exists());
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

/// The `block_points` that an error recommends.
#[cfg(feature = "emulate")]
fn refused_in_blocks(result: &str) -> usize {
    let after = result.split("[device] block_points = ").nth(1).unwrap_or_else(|| panic!("no way out in: {result}"));
    after.split(' ').next().unwrap().parse().unwrap()
}

/// V-d and V-b of 4u, one computer: a run that cannot fit ends before its initial data (nothing is written yet) with the bytes needed and
/// free, on one card and on two; one that just fits runs to the recorded digest.
#[cfg(feature = "emulate")]
#[test]
fn memory_is_asked_before_the_initial_data() {
    use numerical_relativity_gpu::device::{card_bytes, reset_device_peak, set_card_limit};
    let dir = scratch("cards_before");
    let one = "kind = \"gpu\"".to_string();
    let with = |name: &str, device: &str, most: u64| {
        let _ = std::fs::remove_dir_all(&dir);
        set_card_limit(Some(most));
        let (result, _) = run(name, &dir, device, None);
        set_card_limit(None);
        println!("{name} with {most} bytes: {result}");
        result
    };
    let refused = |result: &str, says: &str| {
        assert!(result.starts_with("error: ") && result.contains(says) && result.contains("free (measured)"), "{result}");
        assert!(!dir.join("checkpoints").exists(), "it began");
    };
    for name in ["bl_single", "fx_vacuum", "adaptive", "cosmology", "tov_collapse", "refined_tov", "refined_stars"] {
        // (adaptive boxes are not known from the file: warned of, and here the emulated card has no limit of its own)
        if name == "adaptive" {
            assert_eq!(with(name, &one, 1_000_000), "completed");
        } else {
            refused(&with(name, &one, 1_000_000), "not enough GPU memory: the run needs ");
        }
    }
    for name in ["fx_vacuum", "cosmology", "refined_tov", "refined_stars"] {
        refused(&with(name, &cards(2), 1_000_000), "not enough GPU memory on the computer with the run: card ");
    }
    reset_device_peak();
    let _ = std::fs::remove_dir_all(&dir);
    assert_eq!(run("bl_single", &dir, &one, None).0, "completed");
    let held = card_bytes(0).1;
    refused(&with("bl_single", &one, 97 * held / 100), " of the card at the start and ");
    // (what the error recommends: the same boxes in blocks)
    let blocks = refused_in_blocks(&with("bl_single", &one, 97 * held / 100));
    let result = with("bl_single", &format!("{one}\nblock_points = {blocks}"), 97 * held / 100);
    is_the_recorded("bl_single", &dir, &result);
    let result = with("bl_single", &one, 103 * held / 100);
    is_the_recorded("bl_single", &dir, &result);
    let _ = std::fs::remove_dir_all(&dir);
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
        Ok(Box::new(WatchedTree(numerical_relativity_gpu::multi::run::stepper(r, &rf.device.cards)?, self.clone())))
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
    let text = text_on(&the_case(name), &cards(2));
    for (stop, histories) in [(Some(2), 1), (None, 0)] {
        let opts = numerical_relativity::run::runner::RunOptions::default().backend(Arc::new(seen.clone())).checkpoint_minutes(1e9).stop_after_steps(stop);
        run_with(&parse(&text).unwrap(), name, &dir, &[], &opts, |_| ()).unwrap();
        let asked = std::mem::take(&mut *seen.0.lock().unwrap());
        println!("{asked:?}");
        let count = |what| asked.iter().filter(|a| **a == what).count();
        assert_eq!((count("history"), count("everything"), count("whole shift")), (histories, 0, 0));
        // (around the punctures, at the start and at the end of every step)
        assert_eq!(count("shift"), 2 * count("step"));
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
    let hole = |x: f64| format!("[[initial_data.puncture]]\nbare_mass = 0.5\nposition = [{x}, 0.0, 0.0]\n");
    let rf = parse(&format!("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 1.0\npoints = 161\nlevels = 9\n[grid.chains]\nfirst_level = 5\npoints = 89\n[initial_data]\nkind = \"punctures\"\n{}{}[gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n", hole(-3.257), hole(3.257))).unwrap();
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

/// GR28's boson-star file and GR31's Proca-star file (two levels of 21 points), and a boosted boson star whose chain boxes
/// follow it.
const BOSON: &str = r#"
format = 4
defaults = "0.16"
system = "complex_scalar"
[grid]
spacing = 0.8
points = 21
levels = 2
[complex_scalar]
potential = "mini"
[initial_data]
kind = "boson_star"
dr = 0.002
[[initial_data.star]]
central_amplitude = 0.07
position = [0.2, 0.0, 0.0]
velocity = [0.1, 0.0, 0.0]
[gauge]
eta = 2.0
[evolution]
t_end = 1.2
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "noether"
every = 0.4
[[observe]]
kind = "constraints"
every = 0.4
[[observe]]
kind = "adm"
every = 0.4
radius = 4.5
"#;

const PROCA: &str = r#"
format = 4
defaults = "0.16"
system = "proca"
[grid]
spacing = 0.8
points = 21
levels = 2
[initial_data]
kind = "proca_star"
dr = 0.002
[[initial_data.star]]
central_potential = 0.03
position = [0.2, 0.0, 0.0]
velocity = [0.1, 0.0, 0.0]
[gauge]
eta = 2.0
[evolution]
t_end = 1.2
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "noether"
every = 0.4
[[observe]]
kind = "constraints"
every = 0.4
"#;

const FOLLOWED: &str = r#"
format = 4
defaults = "0.16"
system = "complex_scalar"
[grid]
spacing = 1.0
points = 33
levels = 3
[grid.chains]
first_level = 3
points = 17
common_points = 33
[complex_scalar]
potential = "solitonic"
sigma0 = 0.2
[initial_data]
kind = "boson_star"
[[initial_data.star]]
central_amplitude = 0.17
position = [-2.0, 0.0, 0.0]
velocity = [0.6, 0.0, 0.0]
[gauge]
eta = 2.0
[evolution]
t_end = 6.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "noether"
every = 1.0
[[observe]]
kind = "track"
every = 1.0
[[observe]]
kind = "fields"
every = 3.0
fields = ["alpha", "phi_re"]
plane = "xy"
"#;

/// Run `text` in `out` with this `[device]` table until it ends or reaches step `stop`; the log.
fn run_text(text: &str, out: &Path, device: &str, stop: Option<usize>) -> Vec<String> {
    let mut log = Vec::new();
    let opts = numerical_relativity_gpu::gpu_options().checkpoint_minutes(1e9).stop_after_steps(stop);
    run_with(&parse(&format!("{text}\n[device]\n{device}\n")).unwrap(), "star", out, &[], &opts, |l| log.push(l.to_string())).unwrap();
    log
}

/// The digests of `text`'s output (every value of every series) when it runs through these legs: a device, and after how many
/// steps it stops there.
fn through(tag: &str, text: &str, legs: &[(&str, Option<usize>)]) -> (String, Vec<String>) {
    let dir = scratch(&format!("cards_star_{tag}"));
    let mut logs = Vec::new();
    for (k, (device, stop)) in legs.iter().enumerate() {
        let log = run_text(text, &dir, device, *stop);
        assert!(k == 0 || log.iter().any(|l| l.contains("resuming at step")), "leg {k} did not resume: {log:?}");
        logs.extend(log);
    }
    let d = digest_dir(&dir, "star", "completed", &RESUME_ONLY_ATTRS);
    let _ = std::fs::remove_dir_all(&dir);
    (d.output, logs)
}

fn in_blocks(cards: usize, points: Option<usize>) -> String {
    format!("kind = \"gpu\"\ngpus = {cards}\n{}", points.map_or(String::new(), |p| format!("block_points = {p}")))
}

const PROCESSOR: &str = "kind = \"cpu\"";
const ONE_CARD: &str = "kind = \"gpu\"";

/// V2-c and V2-d: `text` on two cards with three ways of cutting, then stopped and resumed on other numbers of cards and the
/// processor: the processor's output every time.
fn star_on_cards(tag: &str, text: &str) {
    if !present(3) {
        return;
    }
    let (expected, _) = through(tag, text, &[(PROCESSOR, None)]);
    assert_eq!(through(tag, text, &[(ONE_CARD, None)]).0, expected, "{tag}: one card");
    for points in [Some(8), Some(11), None] {
        let (output, log) = through(tag, text, &[(&in_blocks(2, points), None)]);
        assert_eq!(output, expected, "{tag}: 2 cards, blocks of about {points:?}");
        let line = log.iter().find(|l| l.contains("blocks (on each card)")).unwrap();
        println!("{tag}: {line}: the processor's digest {output}");
        assert!(line.contains(": 2 card"), "{line}");
    }
    let (two, three) = (in_blocks(2, Some(8)), in_blocks(3, Some(8)));
    for (from, to) in [(two.as_str(), ONE_CARD), (&two, &three), (&two, PROCESSOR), (PROCESSOR, &two)] {
        assert_eq!(through(tag, text, &[(from, Some(3)), (to, None)]).0, expected, "{tag}: from {from:?} to {to:?}");
    }
    // the comparison notices one value
    let other = text.replace("[0.2, 0.0, 0.0]", "[0.2000000000000001, 0.0, 0.0]");
    assert_ne!(through(tag, &other, &[(PROCESSOR, None)]).0, expected);
}

#[test]
fn a_boson_star_on_two_cards() {
    star_on_cards("boson", BOSON);
}

#[test]
fn a_proca_star_on_two_cards() {
    star_on_cards("proca", PROCA);
}

/// V2-e: the chain boxes follow a boson star on two cards as on the processor, also across a stop.
#[test]
fn boxes_follow_a_boson_star_on_two_cards() {
    if !present(3) {
        return;
    }
    let (expected, _) = through("followed", FOLLOWED, &[(PROCESSOR, None)]);
    let seen = Watched::default();
    let dir = scratch("cards_star_watched");
    let rf = parse(&format!("{FOLLOWED}\n[device]\n{}\n", in_blocks(2, Some(8)))).unwrap();
    let opts = numerical_relativity::run::runner::RunOptions::default().backend(Arc::new(seen.clone())).checkpoint_minutes(1e9);
    run_with(&rf, "star", &dir, &[], &opts, |_| ()).unwrap();
    assert_eq!(digest_dir(&dir, "star", "completed", &RESUME_ONLY_ATTRS).output, expected, "2 cards");
    let _ = std::fs::remove_dir_all(&dir);
    let asked = seen.0.lock().unwrap().clone();
    let count = |what| asked.iter().filter(|a| **a == what).count();
    println!("{} steps, {} follows, {} levels fetched", count("step"), count("follow"), count("level"));
    assert!(count("follow") >= 1, "no box moved: {asked:?}");
    assert_eq!(through("followed", FOLLOWED, &[(&in_blocks(2, None), Some(10)), (&in_blocks(3, Some(8)), None)]).0, expected, "2, then 3 cards");
}

/// V2-f: what `roemer check` prints for the boson star is the estimate for the boxes that the run builds, with the field's
/// values in it.
#[test]
fn check_counts_the_stars_field() {
    use numerical_relativity::run::registry::Registry;
    use numerical_relativity_gpu::multi::{memory, run::{check, plan}};
    let rf = parse(&format!("{BOSON}\n[device]\n{}\n", two_alike())).unwrap();
    let lines = check(&rf, Registry::builtin()).unwrap();
    let line = lines.iter().find(|l| l.contains("blocks (on each card)")).unwrap();
    let boxes = Registry::builtin().box_layouts(&rf).unwrap().remove(0).1;
    let with = |nf| memory::bytes(&plan(&boxes, Some(8), 2), nf, true, 2).unwrap().iter().map(|&b| format!("{:.1} MB", b as f64 / 1e6)).collect::<Vec<_>>().join(" + ");
    println!("{line}");
    assert!(line.contains(&with(32)) && with(32) != with(22), "{line} against {}", with(32));
    // and it is what the run holds
    #[cfg(feature = "emulate")]
    {
        use numerical_relativity_gpu::device::{card_bytes, reset_device_peak};
        let dir = scratch("cards_star_memory");
        reset_device_peak();
        run_text(BOSON, &dir, &two_alike(), Some(2));
        let _ = std::fs::remove_dir_all(&dir);
        for (c, e) in memory::bytes(&plan(&boxes, Some(8), 2), 32, true, 2).unwrap().into_iter().enumerate() {
            let held = card_bytes(c).1;
            println!("card {c}: {held} bytes at most in the run, {e} estimated");
            assert!((held as f64 / e as f64 - 1.0).abs() < 0.02);
        }
    }
}
