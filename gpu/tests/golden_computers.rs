//! Runs on two computers from run files (`[device] computers`), here two processes that talk over 127.0.0.1: the golden cases of vacuum,
//! of cosmology and of stars give the digests recorded on the processor (N-c of `plan_multi_gpu.md`, 4k), and when a side dies or the cable stops
//! passing anything the other ends within 15 seconds and the last checkpoint resumes to the recorded digest (N-d).
//!
//! `cargo test --release -p roemer-gpu --features emulate --test golden_computers`

#[path = "../../solver/tests/golden/mod.rs"]
#[allow(dead_code)]
mod golden;
#[path = "field_stars/mod.rs"]
mod field_stars;

use golden::*;
use roemer_core::hydro::eos::tabulated::{model::IdealModel, synthetic};
use roemer_core::run::cards::Cards;
use roemer_core::run::runfile::parse;
use roemer_core::run::runner::run_with;
use roemer_gpu::multi::{pair::Assistant, Patience};
use std::io::{BufRead, BufReader, Read, Write};
use std::net::{Shutdown, TcpListener, TcpStream};
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::sync::mpsc::{channel, Receiver, Sender};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

/// The run files of boson and Proca stars, which have no recorded digest: they are compared with the processor.
const FIELD_STARS: [(&str, &str); 4] = [("boson", field_stars::BOSON), ("proca", field_stars::PROCA), ("followed", field_stars::FOLLOWED), ("regridded", field_stars::REGRIDDED)];

/// A golden case; one of [`FIELD_STARS`]; or `tabulated`, a star with a table; or `moving`: `fx_vacuum` with each hole a hair from where its box moves by one cell of its parent. With `_imposed` behind the
/// name: with the algebraic constraints imposed after every step; with `_ricci`: with the metric's Γ in the Ricci tensor; with `_weighted`: with the
/// dissipation times √χ; with `_edge`: with the Sommerfeld condition alone at the outer edge; with `_cubed`: with the interior's rate falling off as 1/r³ there; with `_join`:
/// with the boxes joined with 6 points per axis; with `_uncopied`: with the parents taking every shared point; with `_refill`: with the edges filled once more after that; with `_wide`: in a larger coarsest box, for the room these need. Several may follow each other.
fn the_case(name: &str) -> Case {
    let options = [("_imposed", "impose_algebraic_constraints = true\n"), ("_ricci", "ricci_gamma = \"from_metric\"\n"), ("_weighted", "dissipation_weight = \"sqrt_chi\"\n"), ("_edge", "[boundary]\nkind = \"sommerfeld\"\n"), ("_cubed", "[boundary]\nfall_off = 3.0\nkind = \"interior_rate\"\n"), ("_join", "join_order = 6\n"), ("_uncopied", "join_uncopied = 0\n"), ("_refill", "join_refill = true\n"), ("_wide", "")];
    let wide = name.contains("_wide");
    let (mut name, mut keys) = (name, String::new());
    while let Some((n, key)) = options.iter().find_map(|(s, key)| name.strip_suffix(s).map(|n| (n, key))) {
        (name, keys) = (n, keys + key);
    }
    let of_field = FIELD_STARS.iter().find(|f| f.0 == name);
    let golden = match name {
        _ if of_field.is_some() => "fx_vacuum",
        "moving" => "fx_vacuum",
        "tabulated" => "refined_tov",
        name => name,
    };
    let mut c = cases().into_iter().find(|c| c.name == golden).unwrap_or_else(|| panic!("no case {name}"));
    if let Some((_, text)) = of_field {
        c.text = text.to_string();
    }
    if name == "moving" {
        // A box moves when its hole passes 2.8 (half a cell of the coarse grid from its centre). The right hole starts at that place and passes it
        // outwards and back; the left one passes it inwards, the only move whose new points come from the other computer's half.
        let text = c.text.replace("[-2.35, 0.05, 0.05]", "[-2.8001, 0.05, 0.05]").replace("[2.35, 0.05, 0.05]", "[2.80000001, 0.05, 0.05]");
        assert_ne!(c.text, text);
        c.text = text;
    }
    if name == "tabulated" {
        // a star of another kind, with a table that is written here
        let table = std::env::temp_dir().join(format!("roemer_computers_table_{}.h5", std::process::id()));
        if !table.exists() {
            synthetic(IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 }, [121, 61, 25], 1e-3).write_stellarcollapse(&table, 0.0).unwrap();
        }
        c.text = format!("format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 1.0\npoints = 25\nlevels = 2\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\npressure_factor = 1.1\n[gauge]\neta = 2.0\n[evolution]\nt_end = 0.25\n[evolution.damping]\nkappa1 = 0.02\n[fluid.atmosphere]\nrho_atm = 1e-10\n[fluid.eos]\nkind = \"tabulated\"\ntable = \"{}\"\ncold_temperature_mev = 0.001\natm_temperature_mev = 0.001\n", table.display());
    }
    if wide {
        assert!(c.text.contains("\npoints = 21\n"));
        c.text = c.text.replace("\npoints = 21\n", "\npoints = 25\n");
    }
    if !keys.is_empty() {
        let (tables, keys): (Vec<&str>, Vec<&str>) = keys.split_inclusive("\"\n").partition(|k| k.starts_with('['));
        c.text = c.text.replace("[evolution]\n", &format!("{}[evolution]\n{}", tables.concat(), keys.concat()));
    }
    c
}

/// Run case `name` in `out` until it ends or reaches step `stop`; the outcome and the log. `minutes`: between checkpoints.
fn run(name: &str, out: &Path, device: &str, stop: Option<usize>, minutes: f64) -> (String, Vec<String>) {
    run_from(name, out, device, stop, minutes, None)
}

/// `from`: the checkpoint that a branch starts from.
fn run_from(name: &str, out: &Path, device: &str, stop: Option<usize>, minutes: f64, from: Option<PathBuf>) -> (String, Vec<String>) {
    let c = the_case(name);
    let text = format!("{}\n[device]\n{device}\n", c.text);
    let mut log = Vec::new();
    let result = in_pool(c.serial, || {
        let rf = parse(&text).unwrap_or_else(|e| panic!("{name}: {e}"));
        let mut opts = roemer_gpu::gpu_options().checkpoint_minutes(minutes).stop_after_steps(stop);
        opts.branch_from = from;
        match run_with(&rf, name, out, &[], &opts, |l| log.push(l.to_string())) {
            Ok(()) => "completed".to_string(),
            Err(e) => format!("error: {e}"),
        }
    });
    (result, log)
}

/// One card here and those of the computer at `address`, the small boxes in blocks of about 8 points.
fn with_the_other(address: &str) -> String {
    format!("kind = \"gpu\"\ngpus = 1\nblock_points = 8\ncomputers = [\"{address}\"]")
}

/// The same with the numbers of two equal cards and a quick cable given, so that what travels does not depend on what else this machine
/// does. (The runs in legs measure theirs.)
fn with_an_equal(address: &str) -> String {
    let card = "[[device.machine.card]]\nfree_memory_gb = 24\nlaunch_us = 83\npoint_ns = 13.7\nhalo_point_ns = 2.2\nband_point_ns = 20.6\nouter_point_ns = 25.8\n";
    format!("{}\n{card}{card}[[device.machine.link]]\nbetween = \"computers\"\ndelay_us = 1\ngb_per_s = 100\n", with_the_other(address))
}

/// This test program again, as another process that runs the ignored test `what`.
fn process(what: &str, env: &[(&str, &str)]) -> Child {
    Command::new(std::env::current_exe().unwrap())
        .args(["--exact", what, "--ignored", "--nocapture"])
        .envs(env.iter().copied())
        .stdout(Stdio::piped())
        .stderr(Stdio::null())
        .spawn()
        .unwrap()
}

/// The second computer: a process that listens, for one run or (`again`) run after run.
struct Second {
    child: Child,
    address: String,
    /// What it says afterwards.
    lines: Receiver<String>,
}

impl Second {
    fn start(again: bool) -> Self {
        Self::limited(again, "")
    }

    /// `most`: the bytes of its emulated card (empty: no limit).
    fn limited(again: bool, most: &str) -> Self {
        let mut child = process("the_second_process", &[("ROEMER_TEST_AGAIN", if again { "1" } else { "0" }), ("ROEMER_TEST_SECOND", "1"), ("ROEMER_TEST_LIMIT", most)]);
        let mut from = BufReader::new(child.stdout.take().unwrap()).lines().map_while(Result::ok);
        let address = from.find_map(|l| l.split_once("listens on ").map(|x| x.1.to_string())).expect("the second process's address");
        let (to, lines) = channel();
        std::thread::spawn(move || from.for_each(|l| _ = to.send(l)));
        Self { child, address, lines }
    }
}

impl Drop for Second {
    fn drop(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}

/// Not a test: what [`Second::start`] runs.
#[test]
#[ignore = "the second process of other tests"]
fn the_second_process() {
    if std::env::var("ROEMER_TEST_SECOND").is_err() {
        return;
    }
    #[cfg(feature = "emulate")]
    roemer_gpu::device::set_card_limit(std::env::var("ROEMER_TEST_LIMIT").ok().and_then(|v| v.parse().ok()));
    let mut at = "127.0.0.1:0".to_string();
    loop {
        let here = Assistant::listen(&at, "127.0.0.1").unwrap();
        // (the same port for the next run)
        at = here.address().unwrap().to_string();
        println!("listens on {at}");
        let done = here.one_run(&Cards::default(), Patience::default(), &mut |l| println!("{l}"));
        println!("ended: {done:?}");
        if std::env::var("ROEMER_TEST_AGAIN").as_deref() != Ok("1") {
            return;
        }
    }
}

/// The run in `out` is the recorded one.
fn is_the_recorded(name: &str, out: &Path, result: &str) {
    let d = digest_dir(out, name, result);
    // (the card words a failure in its own way)
    let (output, files, expected) = recorded(&if the_case(name).gpu_own_digest { format!("{name}.gpu") } else { name.to_string() });
    let show = d.summary.join("\n  ");
    assert_eq!(d.result, expected, "{name}: the outcome\n  {show}");
    assert_eq!(d.output, output, "{name}: the output's digest\n  {show}");
    assert_eq!(d.files, files, "{name}: the other files' digest\n  {show}");
}

fn no_card() -> bool {
    let none = roemer_gpu::device::card_count() == 0;
    if none {
        println!("skipped: no card");
    }
    none
}

/// The log names the other computer, and it has blocks.
fn took_part(name: &str, log: &[String]) {
    assert!(log.iter().any(|l| l.contains("takes part with 1 card")), "{name}: {log:?}");
    let line = log.iter().find(|l| l.contains("blocks (on each card)")).unwrap_or_else(|| panic!("{name}: {log:?}"));
    assert!(line.contains("(the other computer)") && !line.contains("+ 0)"), "{line}");
}

/// N-c: `name` on two processes.
fn on_two_computers(name: &str) {
    if no_card() {
        return;
    }
    let (dir, second) = (scratch(&format!("computers_{name}")), Second::start(false));
    let (result, log) = run(name, &dir, &with_an_equal(&second.address), None, 1e9);
    took_part(name, &log);
    is_the_recorded(name, &dir, &result);
    let end = std::iter::from_fn(|| second.lines.recv_timeout(Duration::from_secs(20)).ok()).find(|l| l.starts_with("ended: "));
    assert_eq!(end.as_deref(), Some("ended: Ok(())"));
    let _ = std::fs::remove_dir_all(&dir);
}

macro_rules! golden_on_two_computers {
    ($($name:ident),* $(,)?) => { $( #[test] fn $name() { on_two_computers(stringify!($name)); } )* };
}
golden_on_two_computers!(bl_single, chains_common, adaptive, bssn, spectral, xcts_bh, fx_vacuum, cosmology, refined_tov, refined_stars, failure_snapshot);

/// The same for a star that collapses. (In every suite its legs below.)
#[test]
#[ignore = "about 5 minutes in emulation; run it before a merge"]
fn refined_collapse() {
    on_two_computers("refined_collapse");
}

/// T2-d of `plan_stars_many_gpus.md`, section 19: a branch of a star's run on two computers, itself on two.
#[test]
fn branch_courant() {
    if no_card() {
        return;
    }
    let (name, dir, second) = ("branch_courant", scratch("computers_branch_courant"), Second::start(true));
    let (parent, step) = the_case(name).branch.expect("a branch");
    let device = with_an_equal(&second.address);
    assert_eq!(run(parent, &dir.join("parent"), &device, Some(step), 1e9).0, "completed");
    let from = dir.join(format!("{parent}_step{step}.ckpt"));
    std::fs::rename(dir.join(format!("parent/checkpoints/{parent}.ckpt")), &from).unwrap();
    let out = dir.join("out");
    let (result, log) = run_from(name, &out, &device, None, 1e9, Some(from));
    took_part(name, &log);
    is_the_recorded(name, &out, &result);
    let _ = std::fs::remove_dir_all(&dir);
}

/// The order for a step tells the other computer to impose the algebraic constraints: boxes that move, on two processes and on the processor.
#[test]
fn the_algebraic_constraints_are_imposed_on_both() {
    acts_on_both("moving_imposed");
}

/// Holes whose boxes move, without any key: the path and the rest are the processor's own (not compared with a recorded digest).
#[test]
fn the_path_of_a_hole_is_the_processors() {
    if no_card() {
        return;
    }
    let (dir, second) = (scratch("computers_path"), Second::start(false));
    let on = |device: &str, out: &str| {
        let out = dir.join(out);
        let (result, log) = run("moving", &out, device, None, 1e9);
        (digest_dir(&out, "moving", &result), log)
    };
    let relay = Relay::new(&second.address, None, Does::Nothing);
    let (both, log) = on(&with_an_equal(&relay.address), "both");
    took_part("moving", &log);
    // (`whoever_is_left_ends_within_15_seconds` waits for this message)
    assert!(relay.seen.lock().unwrap().contains(&(false, "layers")), "no box took new points from the other computer");
    assert_eq!(both, on("kind = \"cpu\"", "processor").0);
    let _ = std::fs::remove_dir_all(&dir);
}

/// The same for the Γ of the metric in the Ricci tensor (mark P5 of `verification/published-ricci/PLAN.md`).
#[test]
fn the_metrics_gamma_is_taken_on_both() {
    acts_on_both("moving_ricci");
}

/// The order for a step carries the weight of the dissipation (`[evolution] dissipation_weight`).
#[test]
fn the_dissipation_is_weighted_on_both() {
    acts_on_both("moving_weighted");
}

/// Both computers take the outer edge from the grid (`[evolution] outer_edge`), whichever has it.
#[test]
fn the_outer_edge_is_the_run_files_on_both() {
    acts_on_both("moving_edge");
}

/// Both use the same power of the fall-off.
#[test]
fn the_fall_off_is_the_run_files_on_both() {
    acts_on_both("moving_cubed");
}

/// The second computer learns the order of the joins with the boxes (`[evolution] join_order`).
#[test]
fn the_boxes_are_joined_alike_on_both() {
    acts_on_both("moving_wide_join");
}

/// The second computer learns what the parents take back (`[evolution] join_uncopied`), and that the edges are then filled once more (`join_refill`).
#[test]
fn the_parents_take_the_same_on_both() {
    acts_on_both("moving_uncopied");
    acts_on_both("moving_uncopied_refill");
}

/// The metric's Γ and the weight together: they have their own bits in the kernels' flags.
#[test]
fn the_metrics_gamma_and_the_weight_act_together_on_both() {
    acts_on_both("moving_ricci_weighted");
}

fn acts_on_both(name: &str) {
    if no_card() {
        return;
    }
    let (dir, second) = (scratch(&format!("computers_{name}")), Second::start(false));
    let on = |device: &str, name: &str| {
        let out = dir.join(format!("{name}_{}", device.contains("computers")));
        let (result, log) = run(name, &out, device, None, 1e9);
        (digest_dir(&out, name, &result), log)
    };
    let (both, log) = on(&with_an_equal(&second.address), name);
    took_part(name, &log);
    let (processor, plain) = (on("kind = \"cpu\"", name).0, on("kind = \"cpu\"", if name.contains("_wide") { "moving_wide" } else { "moving" }).0);
    assert_eq!(both, processor, "two computers and the processor");
    assert_ne!(processor.output, plain.output, "the key changes nothing");
    let _ = std::fs::remove_dir_all(&dir);
}

/// N-c: `steps` steps of case `name` on each in turn, a checkpoint between them; the last goes to the end.
fn in_legs(name: &str, steps: usize, tag: &str, legs: &[&str]) {
    if no_card() {
        return;
    }
    let (dir, second) = (scratch(&format!("computers_legs_{tag}")), Second::start(true));
    let mut result = String::new();
    for (k, leg) in legs.iter().enumerate() {
        let last = k + 1 == legs.len();
        let device = if *leg == "two" { with_the_other(&second.address) } else { leg.to_string() };
        let (r, log) = run(name, &dir, &device, (!last).then_some(steps * (k + 1)), 1e9);
        assert!(k == 0 || log.iter().any(|l| l.contains(&format!("resuming at step {} ", steps * k))), "leg {k} did not resume: {log:?}");
        assert_eq!(r, "completed", "leg {k}: {log:?}");
        result = r;
    }
    is_the_recorded(name, &dir, &result);
    let _ = std::fs::remove_dir_all(&dir);
}

const ONE: &str = "kind = \"gpu\"";

/// What crossed the cable: from the first?, what for.
type Messages = Vec<(bool, &'static str)>;

/// A star of [`FIELD_STARS`] through these legs, each a device and the step at which it stops; the digest, the logs, and what crossed the cable.
fn star_through(name: &str, tag: &str, second: &Second, legs: &[(&str, Option<usize>)]) -> (Digest, Vec<String>, Messages) {
    let (dir, mut logs, mut seen, mut result) = (scratch(&format!("computers_star_{name}_{tag}")), Vec::new(), Vec::new(), String::new());
    for (k, (leg, stop)) in legs.iter().enumerate() {
        let relay = (*leg == "two").then(|| Relay::new(&second.address, None, Does::Nothing));
        let device = relay.as_ref().map_or(leg.to_string(), |r| with_an_equal(&r.address));
        let (r, log) = run(name, &dir, &device, *stop, 1e9);
        assert_eq!(r, "completed", "{name}, leg {k}: {log:?}");
        assert!(k == 0 || log.iter().any(|l| l.contains(&format!("resuming at step {} ", legs[k - 1].1.unwrap()))), "leg {k} did not resume: {log:?}");
        if let Some(relay) = relay {
            took_part(name, &log);
            seen.extend(relay.seen.lock().unwrap().iter());
        }
        logs.extend(log);
        result = r;
    }
    let d = digest_dir(&dir, name, &result);
    let _ = std::fs::remove_dir_all(&dir);
    (d, logs, seen)
}

/// N2 of `plan_after_0.18.md`: the run file on two processes, whole and stopped at step `stop` on the way to and from two, gives the bits of one card
/// and of the processor. The logs and the messages of the whole run.
fn a_field_star(name: &str, stop: usize) -> Option<(Vec<String>, Messages)> {
    if no_card() {
        return None;
    }
    let (second, cpu) = (Second::start(true), "kind = \"cpu\"");
    let one = star_through(name, "one", &second, &[(ONE, None)]).0;
    assert_eq!(star_through(name, "cpu", &second, &[(cpu, None)]).0, one, "{name}: the processor and one card");
    let (two, logs, seen) = star_through(name, "two", &second, &[("two", None)]);
    assert_eq!(two, one, "{name}: two computers and one card");
    for (from, to) in [("two", "two"), (ONE, "two"), ("two", ONE)] {
        assert_eq!(star_through(name, "legs", &second, &[(from, Some(stop)), (to, None)]).0, one, "{name}: from {from:?} to {to:?}");
    }
    println!("{name}: 0 values differ between one card, the processor, two computers, and three runs resumed at step {stop}");
    Some((logs, seen))
}

#[test]
fn a_boson_star() {
    a_field_star("boson", 3);
}

#[test]
fn a_proca_star() {
    a_field_star("proca", 3);
}

/// Boxes that follow a boson star: new points of a box came from the other computer.
#[test]
fn boxes_follow_a_boson_star() {
    let Some((_, seen)) = a_field_star("followed", 10) else { return };
    let layers = seen.iter().filter(|s| s.1 == "layers").count();
    println!("{layers} messages with new points of moved boxes");
    assert!(layers > 0, "no box took new points from the other computer");
}

/// Boxes that are laid anew around a Proca star.
#[test]
fn boxes_are_laid_anew_around_a_proca_star() {
    let Some((logs, seen)) = a_field_star("regridded", 3) else { return };
    let new = logs.iter().filter(|l| l.contains("regridded, boxes moved or resized")).count();
    println!("the boxes changed {new} times; {} blocks were sent", seen.iter().filter(|s| **s == (true, "state")).count());
    assert!(new > 0, "the boxes stayed as they were: {logs:?}");
}

/// V-b of 4u: too little memory on the cards of both, as measured, or for the other's processor, as given, ends the run before its initial
/// data (nothing is written yet); the other computer ends too and says why.
#[cfg(feature = "emulate")]
#[test]
fn memory_is_asked_before_the_initial_data() {
    use roemer_gpu::device::set_card_limit;
    let little = "\n[[device.machine.computer]]\n[[device.machine.computer]]\nfree_memory_gb = 0.1\n";
    for (name, (limit, given, says)) in ["fx_vacuum", "cosmology", "refined_collapse"].into_iter().flat_map(|n| [("1000000", "", ["not enough GPU memory on the ", "1.0 MB free (measured)"]), ("", little, ["not enough processor memory on the other computer: the run needs ", "100.0 MB are free"])].map(|c| (n, c))) {
        let (dir, second) = (scratch("computers_before"), Second::limited(false, limit));
        set_card_limit(limit.parse().ok());
        let (result, _) = run(name, &dir, &format!("{}{given}", with_the_other(&second.address)), None, 1e9);
        set_card_limit(None);
        let end = std::iter::from_fn(|| second.lines.recv_timeout(Duration::from_secs(20)).ok()).find(|l| l.starts_with("ended: ")).unwrap_or_default();
        println!("{result}\nthe other: {end}");
        assert!(result.starts_with("error: ") && says.iter().all(|s| result.contains(s)), "{result}");
        assert!(!dir.join("checkpoints").exists(), "it began");
        assert!(end.contains("Err") && end.contains(says[0]), "{end}");
        let _ = std::fs::remove_dir_all(&dir);
    }
}

#[test]
fn from_one_computer_to_two_and_back() {
    in_legs("fx_vacuum", 1, "a", &[ONE, "two", ONE, "two"]);
}

#[test]
fn from_two_computers_to_the_processor_and_back() {
    in_legs("fx_vacuum", 1, "b", &["two", "kind = \"cpu\"", "two", "kind = \"cpu\""]);
}

/// U2-d of `plan_stars_many_gpus.md`, section 18.
#[test]
fn a_universe_from_one_computer_to_two_and_back() {
    in_legs("cosmology", 5, "c", &[ONE, "two", ONE]);
}

#[test]
fn a_universe_from_two_computers_to_the_processor_and_back() {
    in_legs("cosmology", 5, "d", &["two", "kind = \"cpu\"", "two"]);
}

/// T2-e of section 19: a star that collapses, stopped before its horizon forms and after it.
#[test]
fn a_star_from_one_computer_to_two_and_back() {
    in_legs("refined_collapse", 52, "e", &[ONE, "two", ONE]);
}

#[test]
#[ignore = "about 5 minutes in emulation; run it before a merge"]
fn a_star_from_two_computers_to_the_processor_and_back() {
    in_legs("refined_collapse", 52, "f", &["two", "kind = \"cpu\"", "two"]);
}

/// What the messages are for, as numbered in `gpu/src/multi/link.rs`.
const WHAT: [&str; 13] = ["talk", "halos", "patches", "restriction", "kept", "layers", "state", "history", "weights", "shift", "timing", "report", "table"];

/// When the cable of [`Relay`] is touched: before the message number `count` for `what` that the first (or the second) sends.
#[derive(Clone, Debug)]
struct Moment {
    from_the_first: bool,
    what: &'static str,
    count: usize,
}

/// What the cable does at its moment.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Does {
    /// It only says so.
    Nothing,
    /// It stops passing anything, for good.
    Stop,
    Lose,
    Double,
    /// One bit is flipped, of the message's values or of its header.
    Flip { header: bool },
}

/// A cable between the two processes that knows the messages' headers.
struct Relay {
    address: String,
    /// The moment has come.
    touched: Receiver<Instant>,
    /// (from the first?, what for) of every message.
    seen: Arc<Mutex<Vec<(bool, &'static str)>>>,
}

impl Relay {
    /// To `to`; `does`: what happens at `moment`.
    fn new(to: &str, moment: Option<Moment>, does: Does) -> Self {
        let (listener, to) = (TcpListener::bind("127.0.0.1:0").unwrap(), to.to_string());
        let address = listener.local_addr().unwrap().to_string();
        let (tell, touched) = channel();
        let seen = Arc::new(Mutex::new(Vec::new()));
        let all = seen.clone();
        std::thread::spawn(move || {
            let first = listener.accept().unwrap().0;
            // (between two runs it takes a moment until the second listens again, as `Partner::call` knows)
            let second = (0..100).find_map(|_| TcpStream::connect(&to).inspect_err(|_| std::thread::sleep(Duration::from_millis(100))).ok()).expect("the second listens");
            let stopped = Arc::new(Mutex::new(false));
            for (from, to, is_first) in [(first.try_clone().unwrap(), second.try_clone().unwrap(), true), (second, first, false)] {
                let (moment, tell, all, stopped) = (moment.clone().filter(|m| m.from_the_first == is_first), tell.clone(), all.clone(), stopped.clone());
                std::thread::spawn(move || pass(from, to, is_first, moment, does, &tell, &all, &stopped));
            }
        });
        Self { address, touched, seen }
    }
}

#[allow(clippy::too_many_arguments)]
fn pass(mut from: TcpStream, mut to: TcpStream, is_first: bool, moment: Option<Moment>, does: Does, tell: &Sender<Instant>, all: &Mutex<Vec<(bool, &'static str)>>, stopped: &Mutex<bool>) {
    let (mut header, mut count) = ([0u8; 32], 0);
    while from.read_exact(&mut header).is_ok() {
        let mut load = vec![0; u32::from_le_bytes(header[20..24].try_into().unwrap()) as usize];
        if from.read_exact(&mut load).is_err() {
            break;
        }
        let mut times = 1;
        // (orders, answers and values have the kinds 1 to 3; the others are signs of life and receipts)
        if (1..=3).contains(&header[6]) {
            // (a box's time history, on its way to a checkpoint, is a state of stage 1)
            let what = if WHAT[header[16] as usize] == "state" && header[18] == 1 { "history" } else { WHAT[header[16] as usize] };
            all.lock().unwrap().push((is_first, what));
            if moment.as_ref().is_some_and(|m| m.what == what) {
                count += 1;
                if count == moment.as_ref().unwrap().count {
                    match does {
                        Does::Nothing => {}
                        Does::Stop => *stopped.lock().unwrap() = true,
                        Does::Lose => times = 0,
                        Does::Double => times = 2,
                        Does::Flip { header: true } => header[17] ^= 4,
                        Does::Flip { header: false } => load[5] ^= 64,
                    }
                    let _ = tell.send(Instant::now());
                    // (time to kill a process before the message arrives)
                    std::thread::sleep(Duration::from_millis(100));
                }
            }
        }
        // a stopped cable takes everything and passes nothing
        if !*stopped.lock().unwrap() && (0..times).try_for_each(|_| to.write_all(&header).and_then(|_| to.write_all(&load))).is_err() {
            break;
        }
    }
    if !*stopped.lock().unwrap() {
        let _ = to.shutdown(Shutdown::Write);
    }
    if does == Does::Stop {
        // (a cable that is pulled does not close the connection)
        std::thread::sleep(Duration::from_secs(60));
    }
}

/// Not a test: the first computer as a process, for [`a_failure`].
#[test]
#[ignore = "the first process of other tests"]
fn the_first_process() {
    let Ok(out) = std::env::var("ROEMER_TEST_OUT") else { return };
    let of = |v| std::env::var(v).unwrap();
    // (a checkpoint after every step)
    let (result, log) = run(&of("ROEMER_TEST_CASE"), &PathBuf::from(out), &with_an_equal(&of("ROEMER_TEST_COMPUTER")), None, 0.0);
    log.iter().for_each(|l| println!("{l}"));
    println!("ended: {result}");
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Fails {
    Second,
    First,
    Cable,
}

/// N-d: one step on one card, then on two processes until `moment`, when `who` fails: whoever is left ends with an error
/// within 15 seconds, and the last checkpoint resumes on one card to the recorded digest.
fn a_failure(case: &str, who: Fails, moment: &Moment, limit: Duration, whole: &Digest) {
    let tag = format!("{case}_{who:?}_{}_{}", moment.what, moment.from_the_first);
    let dir = scratch(&format!("computers_failure_{tag}"));
    assert_eq!(run(case, &dir, ONE, Some(1), 1e9).0, "completed");
    let mut second = Second::start(false);
    let relay = Relay::new(&second.address, Some(moment.clone()), if who == Fails::Cable { Does::Stop } else { Does::Nothing });
    let mut first = process("the_first_process", &[("ROEMER_TEST_OUT", dir.to_str().unwrap()), ("ROEMER_TEST_CASE", case), ("ROEMER_TEST_COMPUTER", &relay.address)]);
    let said = first.stdout.take().unwrap();
    let reader = std::thread::spawn(move || BufReader::new(said).lines().map_while(Result::ok).collect::<Vec<_>>());
    let Ok(when) = relay.touched.recv_timeout(Duration::from_secs(300)) else {
        let _ = first.kill();
        panic!("{tag}: the moment never came: {:?}", reader.join().unwrap());
    };
    match who {
        Fails::Second => second.child.kill().unwrap(),
        Fails::First => first.kill().unwrap(),
        Fails::Cable => {}
    }
    let ends = |child: &mut Child, name: &str| {
        while child.try_wait().unwrap().is_none() {
            if when.elapsed() > limit {
                let _ = child.kill();
                panic!("{tag}: {name} has not ended after {limit:?}");
            }
            std::thread::sleep(Duration::from_millis(20));
        }
        when.elapsed().as_secs_f64()
    };
    let (a, b) = (ends(&mut first, "the first"), ends(&mut second.child, "the second"));
    let (first_said, second_said) = (reader.join().unwrap(), second.lines.try_iter().collect::<Vec<_>>());
    let last = |all: &[String]| all.iter().rev().find(|l| l.starts_with("ended: ")).cloned().unwrap_or_default();
    println!("{tag}: the first ended after {a:.1} s: {}\n    the second after {b:.1} s: {}", last(&first_said), last(&second_said));
    if who != Fails::First {
        assert!(last(&first_said).contains("error: ") && last(&first_said).contains("the other computer"), "{tag}: {first_said:?}");
    }
    if who != Fails::Second {
        assert!(last(&second_said).contains("Err(") && last(&second_said).contains("the other computer"), "{tag}: {second_said:?}");
    }
    let (result, log) = run(case, &dir, ONE, None, 1e9);
    assert!(log.iter().any(|l| l.contains("resuming at step ")), "{tag}: {log:?}");
    let d = digest_dir(&dir, case, &result);
    assert_eq!((&d.result, &d.output, &d.files), (&whole.result, &whole.output, &whole.files), "{tag}: {}", d.summary.join("\n  "));
    let _ = std::fs::remove_dir_all(&dir);
}

/// The run that is not interrupted: the recorded one, or `moving` on one card.
fn whole(case: &str) -> Digest {
    if case != "moving" {
        let (output, files, result) = recorded(case);
        return Digest { output, files, result, summary: Vec::new() };
    }
    let dir = scratch("computers_moving_whole");
    let result = run(case, &dir, ONE, None, 1e9).0;
    let d = digest_dir(&dir, case, &result);
    let _ = std::fs::remove_dir_all(&dir);
    d
}

fn at(from_the_first: bool, what: &'static str, count: usize) -> Moment {
    Moment { from_the_first, what, count }
}

/// N-d, short and without the limit: the second dies within a stage.
#[test]
fn the_second_computer_dies() {
    if !no_card() {
        a_failure("fx_vacuum", Fails::Second, &at(false, "halos", 6), Duration::from_secs(300), &whole("fx_vacuum"));
    }
}

/// U2-k of `plan_stars_many_gpus.md`, section 18: the same in a universe.
#[test]
fn the_second_computer_of_a_universe_dies() {
    if !no_card() {
        a_failure("cosmology", Fails::Second, &at(false, "halos", 6), Duration::from_secs(300), &whole("cosmology"));
    }
}

/// T2-n of section 19: the same within a star's step.
#[test]
fn the_second_computer_of_a_star_dies() {
    if !no_card() {
        a_failure("refined_tov", Fails::Second, &at(false, "halos", 6), Duration::from_secs(300), &whole("refined_tov"));
    }
}

/// U2-b (1): a universe's halo message that is damaged, lost or doubled on its way, in either direction, is an error on both sides.
#[test]
fn a_universes_bad_message_is_an_error() {
    bad_messages("cosmology", &[(true, "halos", 6), (false, "halos", 6)]);
}

/// T2-b (1) of section 19: the same for a star's halos, restriction with the fluxes and reports.
#[test]
fn a_stars_bad_message_is_an_error() {
    bad_messages("refined_stars", &[(false, "restriction", 2)]);
    bad_messages("refined_tov", &[(true, "halos", 6), (false, "halos", 6), (true, "report", 2), (false, "report", 2)]);
}

/// The same for the table, which goes one way only and in several parts. (Where the last part is lost nothing comes after it, so both end only after
/// the 120 seconds that a computer waits for one that is alive.)
#[test]
#[ignore = "about 5 minutes, most of them for the star with a table"]
fn a_stars_bad_table_is_an_error() {
    bad_messages("tabulated", &[(true, "table", 1)]);
}

/// `at`: (from the first?, what for, which) of the message.
fn bad_messages(case: &str, at_these: &[(bool, &'static str, usize)]) {
    if no_card() {
        return;
    }
    for (does, says) in [
        (Does::Nothing, ""),
        (Does::Flip { header: false }, "arrived damaged"),
        (Does::Flip { header: true }, "damaged (its header"),
        (Does::Lose, "was due"),
        (Does::Double, "was due"),
    ] {
        // (that an unharmed run ends well needs to be seen once)
        for &(from_the_first, what, count) in &at_these[..if does == Does::Nothing { 1 } else { at_these.len() }] {
            let (dir, second) = (scratch(&format!("computers_bad_message_{case}")), Second::start(false));
            let relay = Relay::new(&second.address, Some(at(from_the_first, what, count)), does);
            let start = Instant::now();
            let (result, _) = run(case, &dir, &with_an_equal(&relay.address), None, 1e9);
            let end = std::iter::from_fn(|| second.lines.recv_timeout(Duration::from_secs(60)).ok()).find(|l| l.starts_with("ended: ")).unwrap_or_default();
            println!("{does:?}, {what}, from the first: {from_the_first}, after {:.1} s: {result}\n    the second: {end}", start.elapsed().as_secs_f64());
            assert!(relay.touched.try_recv().is_ok(), "the moment never came");
            assert_eq!(result == "completed" && end == "ended: Ok(())", does == Does::Nothing);
            assert_eq!(result.starts_with("error: ") && end.contains("Err("), does != Does::Nothing);
            assert!([&result, &end].iter().any(|s| s.contains(says)), "{says}");
            let _ = std::fs::remove_dir_all(&dir);
        }
    }
}

/// N-d: at the greeting, in the initial data, within a stage, between levels both ways, in a move, in a download and in a
/// checkpoint.
#[test]
#[ignore = "a wall-clock limit, about 10 minutes: run it alone on an idle machine"]
fn whoever_is_left_ends_within_15_seconds() {
    if no_card() {
        return;
    }
    let moments = [
        ("fx_vacuum", at(true, "talk", 1)),
        ("fx_vacuum", at(true, "state", 2)),
        ("fx_vacuum", at(false, "halos", 6)),
        ("fx_vacuum", at(false, "patches", 3)),
        ("chains_common", at(false, "restriction", 3)),
        ("moving", at(true, "talk", 6)),
        ("moving", at(false, "layers", 1)),
        ("fx_vacuum", at(false, "state", 2)),
        ("fx_vacuum", at(false, "history", 1)),
        ("cosmology", at(true, "state", 1)),
        ("cosmology", at(false, "halos", 6)),
        ("cosmology", at(false, "state", 2)),
        ("refined_tov", at(true, "state", 1)),
        ("refined_tov", at(false, "halos", 6)),
        ("refined_tov", at(false, "report", 2)),
    ];
    let only = std::env::var("ROEMER_TEST_MOMENT").ok();
    for (case, moment) in moments.iter().filter(|m| only.as_deref().is_none_or(|o| o == m.1.what)) {
        let whole = whole(case);
        for who in [Fails::Second, Fails::First, Fails::Cable] {
            a_failure(case, who, moment, Duration::from_secs(15), &whole);
        }
    }
}

/// What travels in each golden case (to choose the moments below).
#[test]
#[ignore = "prints, checks nothing"]
fn what_travels() {
    let only = std::env::var("ROEMER_TEST_CASE").ok();
    for case in ["bl_single", "chains_common", "adaptive", "bssn", "spectral", "xcts_bh", "fx_vacuum", "moving", "cosmology", "refined_tov", "refined_stars", "refined_collapse", "failure_snapshot"].into_iter().filter(|c| only.as_deref().is_none_or(|o| o == *c)) {
        let (dir, second) = (scratch(&format!("computers_travel_{case}")), Second::start(false));
        let relay = Relay::new(&second.address, None, Does::Nothing);
        let start = Instant::now();
        let result = run(case, &dir, &with_an_equal(&relay.address), None, 0.0).0;
        let seen = relay.seen.lock().unwrap();
        let count = |first, what| seen.iter().filter(|s| **s == (first, what)).count();
        println!("{case}: {result} in {:.0} s; (first, second): {}", start.elapsed().as_secs_f64(), WHAT.map(|w| format!("{w} {} {}", count(true, w), count(false, w))).join(", "));
        let _ = std::fs::remove_dir_all(&dir);
    }
}
