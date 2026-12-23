//! What a coarse step of large black-hole runs takes on one or more cards, by the planner that cuts the boxes of a run: a
//! calculation for cards that need not be there. `benchmarks/tools/domain_decomposition_model.py` adds the phases up to whole runs
//! (`plan_multi_gpu.md`, 4q).
//!
//! ```sh
//! cargo run --release -p numerical-relativity-gpu --features emulate --example planned_times -- benchmarks/results/multi_gpu/planned_times.json
//! ```
//!
//! (`emulate` only so that it builds without a card's compiler.) Two threads, some minutes.

use numerical_relativity::mesh::refinement_tree::{Cube, RefinedTree};
use numerical_relativity_gpu::multi::layout::LevelPlan;
use numerical_relativity_gpu::multi::model::Connection;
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
/// Levels of one box round both holes.
const COMMON: usize = 4;
/// What the first computer keeps of the tree per point (with the time histories), and what a further one holds in all (measured
/// in emulation: `plan_multi_gpu.md`, 4k).
const TREE_BYTES: f64 = 350.0;
const FURTHER_GB: f64 = 0.3;

/// The layouts of `domain_decomposition_model.py`.
enum Layout {
    /// `COMMON` boxes of `points`³ from spacing `h0`, then `chain`³ round each hole up to `levels` levels, merging one by one.
    Binary { name: &'static str, h0: f64, points: usize, chain: usize, levels: usize },
    /// C: one hole, a box per level.
    Hole,
}

const LAYOUTS: [Layout; 3] = [
    Layout::Binary { name: "A", h0: 2.0, points: 81, chain: 45, levels: 10 },
    Layout::Binary { name: "B", h0: 1.0, points: 161, chain: 89, levels: 9 },
    Layout::Hole,
];

impl Layout {
    fn name(&self) -> &'static str {
        match self {
            Layout::Binary { name, .. } => name,
            Layout::Hole => "C",
        }
    }

    fn h0(&self) -> f64 {
        match self {
            Layout::Binary { h0, .. } => *h0,
            Layout::Hole => 1.0,
        }
    }

    fn phases(&self) -> usize {
        match self {
            Layout::Binary { levels, .. } => levels - COMMON + 1,
            Layout::Hole => 1,
        }
    }

    /// The boxes with `merged` merged levels, the holes as far apart as when the next level merges (1.18 box widths, at most 6.5 M).
    fn boxes(&self, merged: usize) -> Vec<Vec<Cube>> {
        let &Layout::Binary { h0, points, chain, levels, .. } = self else {
            return (0..9).map(|l| vec![Cube { n: if l < 6 { 225 } else { 353 }, h: 1.0 / (1u64 << l) as f64, origin: [0.0; 3] }]).collect();
        };
        let at = |l: usize| {
            let half_width = (chain - 1) as f64 / 2.0 * h0 / (1u64 << l) as f64;
            let x = (1.18 * half_width).min(3.25);
            RefinedTree::puncture_cubes(points, chain, h0, levels, COMMON, [0.0; 3], &[[-x, 0.0, 0.0], [x, 0.0, 0.0]])
        };
        let mut boxes = at((COMMON + merged).min(levels - 1));
        for (l, level) in boxes.iter_mut().enumerate().skip(COMMON).take(merged) {
            let pair = &at(l)[l];
            *level = vec![pair[0].merged(&pair[1], [0.0; 3], 2.0 * pair[0].h)];
        }
        boxes
    }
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
    let mut add = |cards: &[Kind], speeds: &[f64], network: bool| {
        all.extend(speeds.iter().map(|&gbit| Setup { cards: cards.to_vec(), gbit, network, figure: false }));
    };
    add(&[RTX], &[PCIE], false);
    add(&[RTX, RX], &[1.0, 2.5, 10.0, f64::INFINITY], true);
    add(&[RTX; 2], &[1.0, 2.5, 5.0, 10.0, 25.0, f64::INFINITY], true);
    add(&[RTX; 2], &[PCIE], false);
    add(&[RTX; 4], &[PCIE, f64::INFINITY], false);
    add(&[H100], &[PCIE], false);
    for n in [2, 4] {
        add(&vec![H100; n], &[2.5, 10.0, 25.0, 100.0, f64::INFINITY], true);
        add(&vec![H100; n], &[PCIE, NVLINK], false);
    }
    add(&[H100; 8], &[NVLINK, f64::INFINITY], false);
    // the points in between, 20 for a factor of ten
    for card in [RTX, H100] {
        let have: Vec<f64> = all.iter().filter(|s| s.cards == [card; 2]).map(|s| s.gbit).collect();
        let between = (0..=40).map(|i| 10f64.powf(i as f64 / 20.0)).filter(|g| have.iter().all(|h| (h / g - 1.0).abs() > 1e-9));
        all.extend(between.map(|gbit| Setup { cards: vec![card; 2], gbit, network: true, figure: true }).collect::<Vec<_>>());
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
fn line(layout: &Layout, merged: usize, s: &Setup, f: &Forecast) -> String {
    let (step, computing): (f64, f64) = (f.seconds.iter().sum(), f.computing.iter().sum());
    let list = |v: Vec<String>| format!("[{}]", v.join(", "));
    let points: usize = f.plans.iter().flat_map(|p| &p.boxes).map(|b| b.n.pow(3)).sum();
    let computers = if s.network { s.cards.len() } else { 1 };
    let processor = (0..computers).map(|c| format!("{:.2}", if c == 0 { points as f64 * TREE_BYTES / 1e9 } else { FURTHER_GB })).collect();
    let gbit = if s.gbit.is_finite() { s.gbit.to_string() } else { "null".into() };
    let cards = list(s.cards.iter().map(|c| format!("\"{}\"", c.0)).collect());
    let mut out = format!(
        "{{\"layout\": \"{}\", \"cards\": {cards}, \"gbit_per_s\": {gbit}, \"network\": {}, \"figure_only\": {}, \"merged\": {merged}, \"fits\": {}, ",
        layout.name(), s.network, s.figure, f.fits
    );
    out += &format!("\"step_s\": {step:.5}, \"s_per_M\": {:.4}, \"computing_s\": {computing:.5}, \"waiting_s\": {:.5}, ", step / (COURANT * layout.h0()), step - computing);
    out += &format!("\"link_bytes\": {}, \"card_gb\": {}, \"processor_gb\": {}", f.sent, list(f.memory.iter().map(|&b| format!("{:.2}", b as f64 / 1e9)).collect()), list(processor));
    if !s.figure {
        out += &format!(", \"levels\": {}", list(f.plans.iter().map(|p| format!("\"{}\"", shared(p, s.cards.len()))).collect()));
    }
    out + "}"
}

fn main() -> Result<(), String> {
    let path = std::env::args().nth(1).ok_or("planned_times FILE: where to write")?;
    let setups = setups();
    let work: Vec<(&Setup, &Layout, usize)> =
        setups.iter().flat_map(|s| LAYOUTS.iter().filter(move |l| !s.figure || l.name() == "B").flat_map(move |l| (0..l.phases()).map(move |m| (s, l, m)))).collect();
    let (next, lines) = (AtomicUsize::new(0), Mutex::new(vec![String::new(); work.len()]));
    let some = || -> Result<(), String> {
        loop {
            let place = next.fetch_add(1, Ordering::Relaxed);
            let Some((s, l, merged)) = work.get(place) else { return Ok(()) };
            let connection = match s.gbit.is_finite() {
                true => Connection { delay: if s.network { NETWORK } else { NEAR }, rate: s.gbit * 1e9 / 8.0 },
                false => Connection { delay: 0.0, rate: f64::INFINITY },
            };
            let (speeds, room): (Vec<f64>, Vec<u64>) = s.cards.iter().map(|c| (c.1, room(c.2))).unzip();
            let start = std::time::Instant::now();
            let f = forecast(&l.boxes(*merged), &speeds, connection, &room)?;
            let names: Vec<&str> = s.cards.iter().map(|c| c.0).collect();
            eprintln!("{} of {}: {} with {merged} merged on {} at {:.3} Gbit/s, {:.1} s", place + 1, work.len(), l.name(), names.join(" + "), s.gbit, start.elapsed().as_secs_f64());
            lines.lock().expect("lines")[place] = line(l, *merged, s, &f);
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

/// What a run may use of a card with `gb` GB.
fn room(gb: f64) -> u64 {
    // as a run: 3 % stay free for the driver
    (0.97e9 * gb) as u64
}
