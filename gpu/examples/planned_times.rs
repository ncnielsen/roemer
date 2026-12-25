//! What a coarse step of large black-hole runs takes on one or more cards, by the planner that cuts the boxes of a run: a
//! calculation for cards that need not be there. `benchmarks/tools/domain_decomposition_model.py` adds the phases up to whole runs
//! (`plan_multi_gpu.md`, 4r).
//!
//! ```sh
//! cargo run --release -p numerical-relativity-gpu --features emulate --example planned_times -- benchmarks/results/multi_gpu/planned_times.json
//! ```
//!
//! (`emulate` only so that it builds without a card's compiler.) Two threads, some minutes.

#[path = "shared/layouts.rs"]
#[allow(dead_code)]
mod layouts;

use layouts::LAYOUTS;
use numerical_relativity::mesh::refinement_tree::Cube;
use numerical_relativity::run::machine::{Between, Card};
use numerical_relativity::spacetime::z4c::Z4C_FIELDS;
use numerical_relativity_gpu::multi::layout::LevelPlan;
use numerical_relativity_gpu::multi::machine::{Layer, Machine};
use numerical_relativity_gpu::multi::run::{forecast, Forecast};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

/// A kind of card: its name, its speed (an RTX 4090: 1) and its memory in GB.
type Kind = (&'static str, f64, f64);
const RTX: Kind = ("RTX 4090", 1.0, 24.0);
const RX: Kind = ("RX 9070 XT", 0.6, 16.0);
/// (the ratio of two refined runs on one card each; assumed to hold for blocks)
const H100: Kind = ("H100", 22.5 / 5.2, 80.0);

/// Gbit/s each way in one computer, and seconds before a message arrives there and on a network (all assumed).
const PCIE: f64 = 120.0;
const NVLINK: f64 = 1600.0;
const NEAR: f64 = 0.04e-3;
const NETWORK: f64 = 0.1e-3;

/// Courant factor of the runs.
const COURANT: f64 = 0.25;
/// What the first computer keeps of the tree per point (with the time histories), and what a further one holds in all (measured
/// in emulation: `plan_multi_gpu.md`, 4k).
const TREE_BYTES: f64 = 350.0;
const FURTHER_GB: f64 = 0.3;

/// A layout of `domain_decomposition_model.py`: its name, the spacing of its coarsest level, and the boxes of each phase.
struct Run {
    name: &'static str,
    h0: f64,
    phases: Vec<Vec<Vec<Cube>>>,
}

/// The binaries A and B, and C: one hole, a box per level.
fn runs() -> Vec<Run> {
    let binaries = LAYOUTS.iter().filter(|l| ["A", "B"].contains(&l.name));
    let mut all: Vec<Run> = binaries.map(|l| Run { name: l.name, h0: l.h0, phases: (0..l.phases()).map(|merged| l.boxes(merged).0).collect() }).collect();
    let level = |l: usize| vec![Cube { n: if l < 6 { 225 } else { 353 }, h: 1.0 / (1u64 << l) as f64, origin: [0.0; 3] }];
    let _ = &level;
    all.clear();
    let h = |l: usize| 1.0 / (1u64 << l) as f64;
    // C2: the same finest box, smaller outer ones
    all.push(Run { name: "C2", h0: 1.0, phases: vec![(0..9).map(|l| vec![Cube { n: if l < 8 { 201 } else { 353 }, h: h(l), origin: [0.0; 3] }]).collect()] });
    // pairs: 161 points on the four common levels, then a size per level
    let pair = |name: &'static str, sizes: [usize; 5], both: usize, phases: &[usize]| {
        let make = |merged: usize| {
            let hw = |l: usize| (sizes[l - 4] - 1) as f64 / 2.0 * h(l);
            let d = |l: usize| (1.18 * 2.0 * hw(l)).min(6.5);
            let next = (4 + merged).min(8);
            (0..9)
                .map(|l| {
                    if l < 4 {
                        return vec![Cube { n: 161, h: h(l), origin: [0.0; 3] }];
                    }
                    let at = |x: f64| Cube { n: sizes[l - 4], h: h(l), origin: [(x / (2.0 * h(l))).round() * 2.0 * h(l), 0.0, 0.0] };
                    if l - 4 < merged {
                        vec![at(-d(l) / 2.0).merged(&at(d(l) / 2.0), [0.0; 3], 2.0 * h(l))]
                    } else if l < 4 + both {
                        vec![at(-d(next) / 2.0), at(d(next) / 2.0)]
                    } else {
                        vec![at(d(next.min(3 + both)) / 2.0)]
                    }
                })
                .collect::<Vec<_>>()
        };
        Run { name, h0: 1.0, phases: phases.iter().map(|&m| make(m)).collect() }
    };
    all.push(pair("D", [89, 89, 117, 201, 353], 5, &[0, 1, 2, 5]));
    all.push(pair("E", [89, 89, 89, 89, 89], 2, &[0, 1]));
    for r in &all { for p in &r.phases { eprintln!("{} {:?} points {}", r.name, p.iter().map(|l| l.iter().map(|b| b.n).collect::<Vec<_>>()).collect::<Vec<_>>(), p.iter().flatten().map(|b| b.n.pow(3)).sum::<usize>()); } }
    all
}

/// What the planner takes these cards and connections for: the saved numbers of an RTX 4090, its times divided by each card's speed.
fn machine(s: &Setup) -> Result<Machine, String> {
    let mut set = Machine::saved().set;
    let saved = set.cards[0].clone();
    // two computers are joined by one cable; more of them, which are not built, as if each two had one
    let two = s.network && s.cards.len() == 2;
    let card = |(c, kind): (usize, &Kind)| {
        let [_, times @ ..] = saved.values.map(|v| v.map(|v| v / kind.1));
        let [launch, point, halo, band, outer] = times;
        Card { computer: if two { c } else { 0 }, name: Some(kind.0.into()), values: [Some(kind.2), launch, point, halo, band, outer], scatter: None }
    };
    set.cards = s.cards.iter().enumerate().map(card).collect();
    let delay = if s.network { NETWORK } else { NEAR };
    let link = if s.gbit.is_finite() { [Some(1e6 * delay), Some(s.gbit / 8.0)] } else { [Some(0.0), Some(1e15)] };
    set.links = vec![(if two { Between::Computers } else { Between::Cards }, link)];
    let names: Vec<(usize, String)> = set.cards.iter().map(|c| (c.computer, c.name.clone().unwrap_or_default())).collect();
    Machine::complete(Z4C_FIELDS, &names, &[Layer::new("assumed", set)])
}

/// Cards with a connection between any two of them, in Gbit/s each way; infinite: takes no time.
struct Setup {
    cards: Vec<Kind>,
    gbit: f64,
    /// Whether each card has a computer of its own.
    network: bool,
    /// Only a point of the figure of time against speed, for layout B.
    figure: bool,
}

fn setups() -> Vec<Setup> {
    let mut all = Vec::new();
    let a100: Kind = ("A100", 13.3 / 8.8, 80.0);
    all.push(Setup { cards: vec![RTX], gbit: PCIE, network: false, figure: false });
    for n in [1, 2, 4, 8] {
        all.push(Setup { cards: vec![a100; n], gbit: PCIE, network: false, figure: false });
    }
    all
}

/// How a level is shared, in a few words, with the points of each card in per cent.
fn shared(p: &LevelPlan, cards: usize) -> String {
    let on = |c: usize| p.spots.iter().filter(|s| s.card == c).map(|s| s.own.points()).sum::<usize>();
    let all: usize = (0..cards).map(on).sum();
    let how = if (0..cards).any(|c| on(c) == all) {
        "one card"
    } else if p.cuts().iter().all(|c| c.count() == 1) {
        "whole boxes"
    } else {
        "cut"
    };
    let parts: Vec<String> = (0..cards).map(|c| format!("{:.0}", 100.0 * on(c) as f64 / all as f64)).collect();
    format!("{how} {}", parts.join(":"))
}

/// One phase as a JSON object.
fn line(run: &Run, merged: usize, s: &Setup, f: &Forecast) -> String {
    let (step, computing): (f64, f64) = (f.seconds.iter().sum(), f.computing.iter().sum());
    let list = |v: Vec<String>| format!("[{}]", v.join(", "));
    let points: usize = f.plans.iter().flat_map(|p| &p.boxes).map(|b| b.n.pow(3)).sum();
    let computers = if s.network { s.cards.len() } else { 1 };
    let processor = (0..computers).map(|c| format!("{:.2}", if c == 0 { points as f64 * TREE_BYTES / 1e9 } else { FURTHER_GB })).collect();
    let gbit = if s.gbit.is_finite() { s.gbit.to_string() } else { "null".into() };
    let cards = list(s.cards.iter().map(|c| format!("\"{}\"", c.0)).collect());
    let mut out = format!(
        "{{\"layout\": \"{}\", \"cards\": {cards}, \"gbit_per_s\": {gbit}, \"network\": {}, \"figure_only\": {}, \"merged\": {merged}, \"fits\": {}, ",
        run.name, s.network, s.figure, f.fits
    );
    out += &format!("\"step_s\": {step:.5}, \"s_per_M\": {:.4}, \"computing_s\": {computing:.5}, \"waiting_s\": {:.5}, ", step / (COURANT * run.h0), step - computing);
    out += &format!("\"link_bytes\": {}, \"card_gb\": {}, \"processor_gb\": {}", f.sent, list(f.memory.iter().map(|&b| format!("{:.2}", b as f64 / 1e9)).collect()), list(processor));
    if !s.figure {
        out += &format!(", \"levels\": {}", list(f.plans.iter().map(|p| format!("\"{}\"", shared(p, s.cards.len()))).collect()));
    }
    out + "}"
}

fn main() -> Result<(), String> {
    let path = std::env::args().nth(1).ok_or("planned_times FILE: where to write")?;
    let (setups, runs) = (setups(), &runs());
    let work: Vec<(&Setup, &Run, usize)> =
        setups.iter().flat_map(|s| runs.iter().filter(move |r| !s.figure || r.name == "B").flat_map(move |r| (0..r.phases.len()).map(move |m| (s, r, m)))).collect();
    let (next, lines) = (AtomicUsize::new(0), Mutex::new(vec![String::new(); work.len()]));
    let some = || -> Result<(), String> {
        loop {
            let place = next.fetch_add(1, Ordering::Relaxed);
            let Some((s, run, merged)) = work.get(place) else { return Ok(()) };
            let start = std::time::Instant::now();
            let f = forecast(&run.phases[*merged], &machine(s)?)?;
            let names: Vec<&str> = s.cards.iter().map(|c| c.0).collect();
            eprintln!("{} of {}: {} with {merged} merged on {} at {:.3} Gbit/s, {:.1} s", place + 1, work.len(), run.name, names.join(" + "), s.gbit, start.elapsed().as_secs_f64());
            lines.lock().expect("lines")[place] = line(run, *merged, s, &f);
        }
    };
    std::thread::scope(|scope| {
        let both = [scope.spawn(some), scope.spawn(some)];
        both.into_iter().try_for_each(|t| t.join().map_err(|_| "a thread failed".to_string())?)
    })?;
    let kinds: Vec<String> = [RTX, RX, H100].iter().map(|(name, speed, gb)| format!("\"{name}\": {{\"speed\": {speed:.4}, \"memory_gb\": {gb}}}")).collect();
    let about = "calculated by the planner of the block program, not measured; written by gpu/examples/planned_times.rs. Times: evolution alone. link_bytes: per coarse step, all cards together. gbit_per_s null: a connection that takes no time";
    let head = format!("\"about\": \"{about}\",\n\"version\": \"{}\",\n\"cards\": {{{}}},\n\"delay_s\": {{\"network\": {NETWORK}, \"one_computer\": {NEAR}}}", env!("CARGO_PKG_VERSION"), kinds.join(", "));
    let lines = lines.into_inner().expect("lines");
    std::fs::write(&path, format!("{{{head},\n\"phases\": [\n{}\n]}}\n", lines.join(",\n"))).map_err(|e| format!("{path}: {e}"))
}
