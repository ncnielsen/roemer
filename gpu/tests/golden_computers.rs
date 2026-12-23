//! Runs on two computers from run files (`[device] computers`), here two processes that talk over 127.0.0.1: the golden vacuum
//! cases give the digests recorded on the processor (N-c of `plan_multi_gpu.md`, 4k), and when a side dies or the cable stops
//! passing anything the other ends within 15 seconds and the last checkpoint resumes to the recorded digest (N-d).
//!
//! `cargo test --release -p numerical-relativity-gpu --features emulate --test golden_computers`

#[path = "../../solver/tests/golden/mod.rs"]
#[allow(dead_code)]
mod golden;

use golden::*;
use numerical_relativity::run::cards::Cards;
use numerical_relativity::run::runfile::{parse, upgrade::upgrade_2_to_3};
use numerical_relativity::run::runner::run_with;
use numerical_relativity_gpu::multi::{pair::Assistant, Patience};
use std::io::{BufRead, BufReader, Read, Write};
use std::net::{Shutdown, TcpListener, TcpStream};
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::sync::mpsc::{channel, Receiver, Sender};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

/// Run case `name` in `out` until it ends or reaches step `stop`; the outcome and the log. `minutes`: between checkpoints.
fn run(name: &str, out: &Path, device: &str, stop: Option<usize>, minutes: f64) -> (String, Vec<String>) {
    let c = cases().into_iter().find(|c| c.name == name).unwrap_or_else(|| panic!("no case {name}"));
    let text = format!("{}\n[device]\n{device}\n", upgrade_2_to_3(&c.text).unwrap().text);
    let mut log = Vec::new();
    let result = in_pool(c.serial, || {
        let rf = parse(&text).unwrap_or_else(|e| panic!("{name}: {e}"));
        let opts = numerical_relativity_gpu::gpu_options().checkpoint_minutes(minutes).stop_after_steps(stop);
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
        let mut child = process("the_second_process", &[("ROEMER_TEST_AGAIN", if again { "1" } else { "0" }), ("ROEMER_TEST_SECOND", "1")]);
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
    let d = digest_dir(out, name, result, &[]);
    let (output, files, expected) = recorded(name);
    let show = d.summary.join("\n  ");
    assert_eq!(d.result, expected, "{name}: the outcome\n  {show}");
    assert_eq!(d.output, output, "{name}: the output's digest\n  {show}");
    assert_eq!(d.files, files, "{name}: the other files' digest\n  {show}");
}

fn no_card() -> bool {
    let none = numerical_relativity_gpu::device::card_count() == 0;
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
    let (result, log) = run(name, &dir, &with_the_other(&second.address), None, 1e9);
    took_part(name, &log);
    is_the_recorded(name, &dir, &result);
    let end = second.lines.recv_timeout(Duration::from_secs(20)).and_then(|_| second.lines.recv_timeout(Duration::from_secs(20))).unwrap();
    assert_eq!(end, "ended: Ok(())");
    let _ = std::fs::remove_dir_all(&dir);
}

macro_rules! golden_on_two_computers {
    ($($name:ident),* $(,)?) => { $( #[test] fn $name() { on_two_computers(stringify!($name)); } )* };
}
golden_on_two_computers!(bl_single, chains_common, adaptive, bssn, spectral, xcts_bh, fx_vacuum);

/// N-c: one step on each in turn, a checkpoint between them; the last goes to the end.
fn in_legs(tag: &str, legs: &[&str]) {
    if no_card() {
        return;
    }
    let (dir, second) = (scratch(&format!("computers_legs_{tag}")), Second::start(true));
    let mut result = String::new();
    for (k, leg) in legs.iter().enumerate() {
        let last = k + 1 == legs.len();
        let device = if *leg == "two" { with_the_other(&second.address) } else { leg.to_string() };
        let (r, log) = run("fx_vacuum", &dir, &device, (!last).then_some(k + 1), 1e9);
        assert!(k == 0 || log.iter().any(|l| l.contains(&format!("resuming at step {k} "))), "leg {k} did not resume: {log:?}");
        assert_eq!(r, "completed", "leg {k}: {log:?}");
        result = r;
    }
    is_the_recorded("fx_vacuum", &dir, &result);
    let _ = std::fs::remove_dir_all(&dir);
}

const ONE: &str = "kind = \"gpu\"";

#[test]
fn from_one_computer_to_two_and_back() {
    in_legs("a", &[ONE, "two", ONE, "two"]);
}

#[test]
fn from_two_computers_to_the_processor_and_back() {
    in_legs("b", &["two", "kind = \"cpu\"", "two", "kind = \"cpu\""]);
}

/// What the messages are for, as numbered in `gpu/src/multi/link.rs`.
const WHAT: [&str; 10] = ["talk", "halos", "patches", "restriction", "kept", "layers", "state", "history", "weights", "shift"];

/// When the cable of [`Relay`] is touched: before the message number `count` for `what` that the first (or the second) sends.
#[derive(Clone, Debug)]
struct Moment {
    from_the_first: bool,
    what: &'static str,
    count: usize,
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
    /// To `to`; at `moment` it stops passing anything (`stops`), or only says so.
    fn new(to: &str, moment: Option<Moment>, stops: bool) -> Self {
        let (listener, to) = (TcpListener::bind("127.0.0.1:0").unwrap(), to.to_string());
        let address = listener.local_addr().unwrap().to_string();
        let (tell, touched) = channel();
        let seen = Arc::new(Mutex::new(Vec::new()));
        let all = seen.clone();
        std::thread::spawn(move || {
            let first = listener.accept().unwrap().0;
            let second = TcpStream::connect(to).unwrap();
            let stopped = Arc::new(Mutex::new(false));
            for (from, to, is_first) in [(first.try_clone().unwrap(), second.try_clone().unwrap(), true), (second, first, false)] {
                let (moment, tell, all, stopped) = (moment.clone().filter(|m| m.from_the_first == is_first), tell.clone(), all.clone(), stopped.clone());
                std::thread::spawn(move || pass(from, to, is_first, moment, stops, &tell, &all, &stopped));
            }
        });
        Self { address, touched, seen }
    }
}

#[allow(clippy::too_many_arguments)]
fn pass(mut from: TcpStream, mut to: TcpStream, is_first: bool, moment: Option<Moment>, stops: bool, tell: &Sender<Instant>, all: &Mutex<Vec<(bool, &'static str)>>, stopped: &Mutex<bool>) {
    let (mut header, mut count) = ([0u8; 32], 0);
    while from.read_exact(&mut header).is_ok() {
        let mut load = vec![0; u32::from_le_bytes(header[20..24].try_into().unwrap()) as usize];
        if from.read_exact(&mut load).is_err() {
            break;
        }
        // (signs of life have the kind 0)
        if header[6] != 0 {
            let what = WHAT[header[16] as usize];
            all.lock().unwrap().push((is_first, what));
            if moment.as_ref().is_some_and(|m| m.what == what) {
                count += 1;
                if count == moment.as_ref().unwrap().count {
                    if stops {
                        *stopped.lock().unwrap() = true;
                    }
                    let _ = tell.send(Instant::now());
                    // (time to kill a process before the message arrives)
                    std::thread::sleep(Duration::from_millis(100));
                }
            }
        }
        // a stopped cable takes everything and passes nothing
        if !*stopped.lock().unwrap() && to.write_all(&header).and_then(|_| to.write_all(&load)).is_err() {
            break;
        }
    }
    if !*stopped.lock().unwrap() {
        let _ = to.shutdown(Shutdown::Write);
    }
    if stops {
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
    let (result, log) = run(&of("ROEMER_TEST_CASE"), &PathBuf::from(out), &with_the_other(&of("ROEMER_TEST_COMPUTER")), None, 0.0);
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
fn a_failure(case: &str, who: Fails, moment: &Moment) {
    let tag = format!("{case}_{who:?}_{}_{}", moment.what, moment.from_the_first);
    let dir = scratch(&format!("computers_failure_{tag}"));
    assert_eq!(run(case, &dir, ONE, Some(1), 1e9).0, "completed");
    let mut second = Second::start(false);
    let relay = Relay::new(&second.address, Some(moment.clone()), who == Fails::Cable);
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
            if when.elapsed() > Duration::from_secs(15) {
                let _ = child.kill();
                panic!("{tag}: {name} has not ended after 15 seconds");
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
    is_the_recorded(case, &dir, &result);
    let _ = std::fs::remove_dir_all(&dir);
}

/// What travels in each golden case (to choose the moments below).
#[test]
#[ignore = "prints, checks nothing"]
fn what_travels() {
    for case in ["bl_single", "chains_common", "adaptive", "bssn", "spectral", "xcts_bh", "fx_vacuum"] {
        let (dir, second) = (scratch(&format!("computers_travel_{case}")), Second::start(false));
        let relay = Relay::new(&second.address, None, false);
        let start = Instant::now();
        let result = run(case, &dir, &with_the_other(&relay.address), None, 0.0).0;
        let seen = relay.seen.lock().unwrap();
        let count = |first, what| seen.iter().filter(|s| **s == (first, what)).count();
        println!("{case}: {result} in {:.0} s; (first, second): {}", start.elapsed().as_secs_f64(), WHAT.map(|w| format!("{w} {} {}", count(true, w), count(false, w))).join(", "));
        let _ = std::fs::remove_dir_all(&dir);
    }
}
