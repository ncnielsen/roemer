//! P-a to P-h of `plan_multi_gpu.md` (4o), as far as they need no card, and one ignored test for the rest on real cards.

use super::super::between::{restricted, Estimate};
use super::super::machine::{Layer, Machine};
use super::super::tests::{a_tree, open, trees_differ};
use super::super::{measure, BlockedTree, LeftOut};
use super::*;
use crate::gpu_available;
use roemer_core::mesh::refinement_tree::RefinedTree;
use roemer_core::run::machine::Machine as Set;
use roemer_core::spacetime::z4c::Z4cParams;
use std::time::Instant;

const EMULATED: bool = cfg!(all(feature = "emulate", not(feature = "hip")));

/// `common` levels of one box, then `finer` of one box or two at ±x: how many, and the points per side.
fn boxes(common: (usize, usize), finer: (usize, &[usize]), h0: f64) -> Vec<Vec<BoxAt>> {
    let level = |l: usize| {
        let n = if l < common.0 { &[common.1][..] } else { finer.1 };
        let x = |i: usize| if n.len() == 1 { 0.0 } else { [-4.0, 4.0][i] };
        n.iter().enumerate().map(|(i, &n)| BoxAt { join: Default::default(), edges: Default::default(), n, h: h0 / (1 << l) as f64, origin: [x(i), 0.0, 0.0], parent: if l > common.0 { i } else { 0 } }).collect()
    };
    (0..common.0 + finer.0).map(level).collect()
}

/// R1's boxes at M/32, separate and merged.
fn r1() -> [(&'static str, Vec<Vec<BoxAt>>); 2] {
    [("apart", boxes((4, 81), (3, &[45, 45]), 2.0)), ("merged", boxes((4, 81), (3, &[97]), 2.0))]
}

/// Machine `text` over the saved set, all cards alike.
fn with(cards: usize, text: &str) -> Machine {
    let saved = Layer::new("saved", Machine::of_saved(22, cards).as_set());
    let given = Layer::new("a test", Set::from_text(text, "a test").unwrap());
    let names: Vec<_> = (0..cards).map(|c| (given.set.cards.get(c).map_or(0, |c| c.computer), format!("card {c}"))).collect();
    Machine::complete(22, &names, &[given, saved]).unwrap()
}

/// Two cards in two computers, 1 : 0.6, with a cable of `gb` GB/s.
fn two_computers(gb: f64) -> Machine {
    with(2, &format!("[[card]]\n[[card]]\ncomputer = 1\nlaunch_us = 172\npoint_ns = 15.97\nhalo_point_ns = 1.3\nband_point_ns = 31.2\nouter_point_ns = 13.3\n[[link]]\nbetween = \"computers\"\ndelay_us = 100\ngb_per_s = {gb}\n"))
}

fn cards_used(levels: &[LevelPlan]) -> Vec<usize> {
    let mut all: Vec<usize> = levels.iter().flat_map(|l| l.cards()).collect();
    all.sort();
    all.dedup();
    all
}

/// O-c: numbers as the program measures them, from what the RTX 4090 gave for single blocks (4j) and for one uniform box of 97³ (4s),
/// and the steps measured on it. The time per band point is taken from the merged boxes, so there only the stages and copies are
/// predicted; the separate boxes and the box of 193³ are predicted altogether.
#[test]
fn recorded_steps_are_predicted_from_single_blocks() {
    let single = [(24, 18.13), (27, 24.26), (30, 17.90), (33, 20.35), (36, 15.92), (39, 16.46)].map(|(n, ns): (usize, f64)| (n.pow(3) as f64, 1e-9 * ns * n.pow(3) as f64));
    let one = |s: f64| measure::Timings(vec![s]);
    let large = 64f64.powi(3);
    let card = |whole: f64| {
        let small = ([6.0, single.iter().map(|s| s.0).sum()], one(single.iter().map(|s| s.1).sum()));
        let groups = super::super::outer::groups(&super::super::cuts::Brick { lo: [0; 3], hi: [97; 3] }, 97);
        measure::CardTimings { large: (large, one(14.61e-9 * large)), small, whole: Some((groups, one(whole))), border: one(2.2e-9), band: one(1e-9) }.numbers().unwrap()
    };
    let [launch, point, border, _, outer] = card(0.0822 / 4.0);
    let [apart, merged] = r1();
    let m = |band: f64| with(1, &format!("[[card]]\nlaunch_us = {launch}\npoint_ns = {point}\nhalo_point_ns = {border}\nband_point_ns = {band}\nouter_point_ns = {outer}"));
    let levels = quickest(&merged.1, &Options::default(), &m(1.0));
    let band = 1436e-3 / step(&levels, &m(1.0)).iter().map(|t| t.bands).sum::<f64>();
    println!("{launch:.1} µs per launch, {point:.2} ns per point, {band:.2} ns per band point, {outer:.1} ns more at the outer boundary");
    let uniform = |n: usize| boxes((1, n), (0, &[]), 1.0);
    for (when, boxes, measured) in [("R1 apart", &apart.1, 1.8467), ("R1 merged", &merged.1, 6.3068), ("97³", &uniform(97), 0.0822), ("193³", &uniform(193), 0.5602)] {
        let predicted = step_time(&quickest(boxes, &Options::default(), &m(band)), &m(band));
        println!("{when}: predicted {predicted:.4} s, measured {measured:.4} s ({:+.1} %)", 100.0 * (predicted / measured - 1.0));
        assert!((predicted / measured - 1.0f64).abs() < 0.15);
    }
}

/// O-f: the plan with every level on all cards is among those compared, and leaves no card out though one alone would be quicker.
#[test]
fn every_level_on_all_cards_is_tried() {
    let run = boxes((4, 161), (5, &[193]), 2.0);
    for cards in [2, 4] {
        for gb in [15.0, 0.3, 0.03] {
            let m = |memory: f64| with(cards, &format!("{}[[link]]\nbetween = \"cards\"\ngb_per_s = {gb}\n", format!("[[card]]\nfree_memory_gb = {memory}\n").repeat(cards)));
            let spread = align::plan(&run, &Options::default(), &m(80.0), &m(80.0).speeds(), true);
            assert!(spread.iter().all(|l| (0..cards).all(|c| l.cards().contains(&c))), "{cards} cards, {gb} GB/s: a level leaves a card out");
            // with little more memory than that plan needs, one card alone does not fit
            let need = *memory::quick_bytes(&spread, 22, true, cards).iter().max().unwrap() as f64 / 1e9;
            for memory in [80.0, 1.1 * need] {
                let chosen = step_time(&plan(&run, &Options::default(), &m(memory), true).unwrap().levels, &m(memory));
                let spread = step_time(&spread, &m(memory));
                println!("{cards} cards of {memory:.1} GB, {gb} GB/s: {chosen:.3} s, every level on all cards {spread:.3} s");
                assert!(chosen <= 1.1001 * spread);
            }
        }
    }
}

/// O-d: measuring gives every byte back.
#[test]
#[cfg(all(feature = "emulate", not(feature = "hip")))]
fn measuring_frees_what_it_takes() {
    let cards = BlockedTree::ready(open(1).unwrap(), &crate::default_z4c_source(), 0).unwrap();
    let before = crate::device::card_bytes(0).0;
    for _ in 0..2 {
        measure::machine(&cards, &[(0, "x".into())], 22, &Default::default(), None, None).unwrap();
        assert_eq!(crate::device::card_bytes(0).0, before);
    }
}

/// What passes between levels, estimated from bricks, against the exact lists.
#[test]
fn points_between_levels_are_as_listed() {
    use super::super::layout::Interpolation;
    for (when, boxes) in r1() {
        for (m, name) in [(Machine::of_saved(22, 2), "two equal cards"), (two_computers(0.3), "1 : 0.6")] {
            let levels: Vec<LevelPlan> = boxes.iter().enumerate().map(|(l, b)| LevelPlan::new(b.clone(), l > 0, &Options::default(), &m)).collect();
            let (mut all, mut crossing) = ([0.0; 2], [0.0; 2]);
            for (l, pair) in levels.windows(2).enumerate() {
                let (up, level) = (&pair[0], &pair[1]);
                let mut exact = vec![vec![0usize; 2]; 2];
                for (b, s) in level.spots.iter().enumerate() {
                    let interior = level.boxes[s.bx].interior();
                    let Some(ip) = Interpolation::new(level, up, s, false, |i| !interior.contains(i)).unwrap() else { continue };
                    ip.copies(up, level.boxes[s.bx].parent, b).for_each(|c| exact[up.spots[c.from].card][s.card] += 1);
                }
                let Estimate { after: patches, .. } = Estimate::new(level, up, 2, true);
                // (what is mended counts as restricted too, so the lists hold more than the points given back)
                let restricted = level.spots.iter().map(|s| restricted(level, up, s).points()).sum::<usize>();
                for (k, t) in [&patches, &exact].into_iter().enumerate() {
                    all[k] += t.iter().flatten().sum::<usize>() as f64;
                    crossing[k] += (t[0][1] + t[1][0]) as f64;
                }
                assert_eq!(restricted, level.restriction(up).len(), "level {}", l + 2);
            }
            println!("R1 {when}, {name}: parent points estimated {:.0}, listed {:.0}; from the other card {:.0} and {:.0}", all[0], all[1], crossing[0], crossing[1]);
            assert!((all[0] / all[1] - 1.0).abs() < 0.02 && (crossing[0] - crossing[1]).abs() < 0.02 * all[1]);
            let (quick, exact) = (memory::quick_bytes(&levels, 22, true, 2), memory::bytes(&levels, 22, true, 2).unwrap());
            println!("  bytes on the cards: {quick:?} quickly, {exact:?} exactly");
            assert!(quick.iter().zip(&exact).all(|(a, b)| (*a as f64 / *b as f64 - 1.0).abs() < 0.01));
        }
    }
}

/// The plan follows the numbers: a slow cable leaves a small run on the faster card and a large one shared; and it is never
/// slower, by the model, than one card alone, or by at most [`MARGIN`] if that gives every card a part.
#[test]
fn plans_follow_the_numbers() {
    let [apart, merged] = r1();
    let large = boxes((4, 161), (5, &[193]), 1.0);
    let o = Options::default();
    for (name, boxes) in [("R1 apart", &apart.1), ("R1 merged", &merged.1), ("B merged", &large)] {
        for m in [Machine::of_saved(22, 2), two_computers(1.25), two_computers(0.3), two_computers(0.003)] {
            let t = Instant::now();
            let levels = quickest(boxes, &o, &m);
            let ms = 1e3 * t.elapsed().as_secs_f64();
            let alone = step_time(&quickest(boxes, &o, &with(1, "")), &with(1, ""));
            let time = step_time(&levels, &m);
            println!("{name}, {:.3} GB/s between the cards: cards {:?}, {time:.2} s ({alone:.2} s on the first alone), planned in {ms:.0} ms", m.between(0, 1).1 / 1e9, cards_used(&levels));
            assert!(time <= alone * if uses_all(&levels, &m) { 1.0 + MARGIN } else { 1.0001 });
            if m.between(0, 1).1 < 1e7 {
                assert_eq!(cards_used(&levels), [0], "{name}");
            }
            if m.between(0, 1).1 > 1e9 {
                assert_eq!(cards_used(&levels), [0, 1], "{name}");
            }
        }
    }
    // a move of R1's merged boxes plans once
    for cards in 1..=4 {
        let m = Machine::of_saved(22, cards);
        let once = || {
            let t = Instant::now();
            plan(&merged.1, &o, &m, true).unwrap();
            1e3 * t.elapsed().as_secs_f64()
        };
        println!("R1 merged on {cards} cards: planned with its memory in {:.1} ms", (0..5).map(|_| once()).fold(f64::INFINITY, f64::min));
    }
    // 8 equal cards, quick enough
    let m = Machine::of_saved(22, 8);
    let t = Instant::now();
    assert_eq!(cards_used(&quickest(&large, &o, &m)).len(), 8);
    println!("B merged on 8 cards: planned in {:.0} ms", 1e3 * t.elapsed().as_secs_f64());
}

/// A card with little memory gets less than its speed allows, and the plan says so; where nothing fits an error names the card, its
/// computer, what it would hold and what is free. (P-f, the plan.)
#[test]
fn shares_fit_the_memory() {
    let large = boxes((4, 161), (5, &[193]), 1.0);
    let free = |a: f64, b: f64| with(2, &format!("[[card]]\nfree_memory_gb = {a}\n[[card]]\nfree_memory_gb = {b}"));
    let plenty = plan(&large, &Options::default(), &free(80.0, 80.0), true).unwrap();
    assert_eq!(plenty.too_small, None);
    let need: Vec<f64> = plenty.bytes.iter().map(|b| *b as f64 / 1e9).collect();
    println!("B merged, two equal cards: {need:.1?} GB");
    let m = free(80.0, 0.6 * need[1]);
    let less = plan(&large, &Options::default(), &m, true).unwrap();
    println!("the second with {:.1} GB: {:.1?} GB", 0.6 * need[1], less.bytes.iter().map(|b| *b as f64 / 1e9).collect::<Vec<_>>());
    assert!(less.bytes[1] as f64 <= 0.6e9 * need[1] && less.too_small == Some(1));
    // (quicker than the first alone, which has room for everything)
    let (time, alone) = (step_time(&less.levels, &m), step_time(&quickest(&large, &Options::default(), &with(1, "")), &with(1, "")));
    println!("{:.1} s per step with plenty, {time:.1} s so, {alone:.1} s on the first alone", step_time(&plenty.levels, &m));
    assert!(less.bytes[1] > 0 && time < 0.85 * alone);
    assert_eq!(limit(&less, &m, &[0]), Limit::GpuMemory(1));
    assert!(describe(&less, &m, &[0]).iter().any(|l| l.contains("limited by GPU memory: card 1")));
    // both too small for half, enough together only in small blocks: whatever comes out fits
    let tight = free(0.55 * (need[0] + need[1]), 0.55 * (need[0] + need[1]));
    let p = plan(&large, &Options::default(), &tight, true).unwrap();
    assert!((0..2).all(|c| p.bytes[c] as f64 <= tight.free(c)));
    let e = plan(&large, &Options::default(), &free(5.0, 5.0), true).unwrap_err();
    println!("{e}");
    for part in ["not enough GPU memory on the computer with the run: card ", " would hold ", "has 5.00 GB free (a test)", "all cards together would hold", "10.00 GB free"] {
        assert!(e.contains(part), "no '{part}' in {e}");
    }
}

/// P-e: a card ten times slower, a cable a hundred times slower: other cuts, the same values.
#[test]
fn other_numbers_other_cuts_same_values() {
    if !gpu_available() {
        println!("P-e skipped: no GPU device");
        return;
    }
    let p = Z4cParams::default();
    let mut good = a_tree();
    (0..2).for_each(|_| good.step(0.2, &p, 0.1));
    let slow = "[[card]]\nlaunch_us = 830\npoint_ns = 137\nhalo_point_ns = 22\nband_point_ns = 206\nouter_point_ns = 258\n";
    let sets = [("as saved", String::new()), ("the first card ten times slower", slow.to_string()), ("copies a hundred times slower", "[[link]]\nbetween = \"cards\"\ndelay_us = 4000\ngb_per_s = 0.15\n".into())];
    let mut seen: Vec<Vec<Vec<(super::super::cuts::Brick, usize)>>> = Vec::new();
    for (name, text) in sets {
        let Some(cards) = open(2) else { return };
        let mut out = a_tree();
        let mut b = BlockedTree::on(&out, cards, Options::default(), Some(Layer::new(name, with(2, &text).as_set())), None).unwrap();
        println!("{name}: {}", b.describe());
        seen.push(b.levels.iter().map(|l| l.plan.spots.iter().map(|s| (s.own, s.card)).collect()).collect());
        (0..2).for_each(|_| b.step(0.2, &p, 0.1).unwrap());
        b.download_into(&mut out).unwrap();
        let (d, n) = trees_differ(&good, &out);
        println!("P-e {name}: {d} of {n} values differ");
        assert_eq!(d, 0);
    }
    assert!(seen[0] != seen[1] && seen[0] != seen[2] && seen[1] != seen[2], "the same cuts");
}

/// P-f: too little memory of a card or of the processor is an error before the first step, which names the computer, what is needed and
/// what is free.
#[test]
fn too_little_memory_is_refused_before_the_run() {
    if !gpu_available() || open(2).is_none() {
        println!("P-f skipped: no two cards");
        return;
    }
    let start = |text: &str| BlockedTree::on(&a_tree(), open(2).unwrap(), Options::default(), Some(Layer::new("from a test", Set::from_text(text, "x").unwrap())), None).map(|_| ());
    let set = Machine::of_saved(22, 2).as_set().to_text();
    start(&set).unwrap();
    let e = start(&set.replace("free_memory_gb = 24.0", "free_memory_gb = 0.004")).unwrap_err();
    println!("{e}");
    assert!(e.starts_with("not enough GPU memory on the computer with the run: card ") && e.contains("4.0 MB free (from a test)"), "{e}");
    let e = start(&set.replace("[[computer]]", "[[computer]]\nfree_memory_gb = 0.004")).unwrap_err();
    println!("{e}");
    assert!(e.starts_with("not enough processor memory on the computer with the run: the run needs ") && e.contains("4.0 MB are free (from a test)"), "{e}");
    #[cfg(all(feature = "emulate", not(feature = "hip")))]
    {
        // what the driver says is free, not only what is given
        crate::device::set_card_limit(Some(30_000_000));
        let e = BlockedTree::on(&a_tree(), open(2).unwrap(), Options::default(), None, None).map(|_| ()).unwrap_err();
        crate::device::set_card_limit(None);
        println!("{e}");
        assert!(e.contains("30.0 MB free (measured)"), "{e}");
        assert_eq!([0, 1].map(|c| crate::device::card_bytes(c).0), [0, 0]);
    }
}

/// The second computer's part of the marks (`pair::tests` starts it).
pub(in crate::multi) fn on_two_computers() {
    use super::super::{link::Link, pair::tests::share};
    let p = Z4cParams::default();
    let mut good = a_tree();
    (0..2).for_each(|_| good.step(0.2, &p, 0.1));
    let start = |t: &RefinedTree, given: &str| {
        let (here, socket) = share(2);
        let cards = open(here).unwrap();
        let link = Link::new(socket.unwrap(), cards[0].ctx.clone(), Default::default()).unwrap();
        super::super::pair::greet(&link).unwrap();
        let given = (!given.is_empty()).then(|| Layer::new("from a test", Set::from_text(given, "x").unwrap()));
        BlockedTree::on(t, cards, Options::default(), given, Some(link))
    };
    // the second card ten times slower, the cable quick; and a cable so slow that the first card does everything
    let slow = "[[card]]\nlaunch_us = 83\npoint_ns = 13.7\nhalo_point_ns = 2.2\nband_point_ns = 20.6\nouter_point_ns = 25.8\n[[card]]\ncomputer = 1\nlaunch_us = 166\npoint_ns = 27.4\nhalo_point_ns = 4.4\nband_point_ns = 41.2\nouter_point_ns = 51.6\n[[link]]\nbetween = \"computers\"\ndelay_us = 1\ngb_per_s = 100\n";
    let mut seen = Vec::new();
    for (name, given) in [("measured", String::new()), ("a quick cable", slow.to_string()), ("a slow cable", slow.replace("gb_per_s = 100", "gb_per_s = 1e-4"))] {
        let mut out = a_tree();
        let mut b = start(&out, &given).unwrap();
        println!("{name}: {}", b.describe());
        let m = b.machine.as_ref().unwrap();
        assert!(m.cards[1].computer == 1 && m.computers.len() == 2 && m.free_ram(1).is_some() == m.free_ram(0).is_some());
        let source = &*m.cards[1].values[2].source;
        assert!(if given.is_empty() { ["measured", "smallest of scattered timings"].contains(&source) } else { source == "from a test" }, "{source}");
        seen.push(cards_used(&b.levels.iter().map(|l| l.plan.clone()).collect::<Vec<_>>()));
        (0..2).for_each(|_| b.step(0.2, &p, 0.1).unwrap());
        b.download_into(&mut out).unwrap();
        let (d, n) = trees_differ(&good, &out);
        println!("P-e on two computers, {name}: {d} of {n} values differ");
        assert_eq!(d, 0);
    }
    assert_eq!(seen[1..], [vec![0, 1], vec![0]]);
    let e = start(&a_tree(), "[[computer]]\n[[computer]]\nfree_memory_gb = 0.1").map(|_| ()).unwrap_err();
    println!("{e}");
    assert!(e.starts_with("not enough processor memory on the other computer: the run needs ") && e.contains("100.0 MB are free"), "{e}");
    let e = start(&a_tree(), "[[card]]\nfree_memory_gb = 0.001\n[[card]]\nfree_memory_gb = 0.002").map(|_| ()).unwrap_err();
    println!("{e}");
    assert!(e.starts_with("not enough GPU memory on the "), "{e}");
}

/// P-g: no constant of a card outside the saved set: the sources that plan have no number with an exponent or a unit's size but the
/// conversions in `machine.rs`.
#[test]
fn no_constant_of_a_card_in_the_sources() {
    let sources = [("model.rs", include_str!("../model.rs")), ("planner.rs", include_str!("../planner.rs")), ("layout.rs", include_str!("../layout.rs")), ("cuts.rs", include_str!("../cuts.rs")), ("tree.rs", include_str!("../tree.rs")), ("run.rs", include_str!("../run.rs")), ("pair.rs", include_str!("../pair.rs")), ("stage.rs", include_str!("../stage.rs")), ("outer.rs", include_str!("../outer.rs"))];
    for (name, text) in sources {
        let code = text.split("#[cfg(test)]\nmod tests").next().unwrap();
        for (i, line) in code.lines().enumerate().filter(|(_, l)| !l.trim_start().starts_with("//")) {
            let small = line.match_indices("e-").any(|(k, _)| k > 0 && line.as_bytes()[k - 1].is_ascii_digit());
            // (a step of the timed stage writes nearly nothing)
            assert!(!small || line.contains("c_out: 1e-9"), "{name}, line {}: {line}", i + 1);
        }
        // the saved set is asked for only by plans without a run
        let saved = code.lines().filter(|l| l.contains("saved(") && !l.trim_start().starts_with("//")).count();
        assert_eq!(saved, if name == "run.rs" { 2 } else { 0 }, "{name}");
    }
}

/// Numbers from timings of a known card, and timings that make no sense.
#[test]
fn numbers_from_timings() {
    let (launch, point, more) = (5e-5, 2e-8, 3e-8);
    let one = |s: f64| measure::Timings(vec![s]);
    let card = |large: f64| measure::CardTimings { large: (1e5, one(large)), small: ([3.0, 6e3], one(3.0 * launch + 6e3 * point)), whole: Some(([5e4, 4e4], one(launch + 5e4 * point + 4e4 * more))), border: one(1e-9), band: one(2e-9) };
    let found = card(1e5 * point).numbers().unwrap();
    for (a, b) in found.into_iter().zip([50.0, 20.0, 1.0, 2.0, 30.0]) {
        assert!((a / b - 1.0).abs() < 1e-9, "{found:?}");
    }
    // a launch and a boundary too cheap to measure cost nothing
    let slow = card(1e5 * 1e-6).numbers().unwrap();
    assert_eq!((slow[0], slow[4]), (0.0, 0.0));
    assert!(card(0.0).numbers().unwrap_err().contains("makes no sense"));
}

/// Everything measured in emulation: complete, from the driver and the system, and P-c's memory (at the sizes of a real card).
#[test]
fn a_machine_is_measured() {
    use super::super::stage::Sample;
    if !gpu_available() || open(2).is_none() {
        println!("skipped: no two cards");
        return;
    }
    let mut out = a_tree();
    let mut b = BlockedTree::on(&out, open(2).unwrap(), Options::default(), None, None).unwrap();
    println!("{}", b.describe());
    // (beside other programs a launch and a boundary may seem to cost nothing: `numbers_from_timings`)
    let cards = &b.machine.as_ref().unwrap().cards;
    assert!(cards.iter().flat_map(|c| &c.values).all(|v| ["measured", "smallest of scattered timings"].contains(&&*v.source)));
    assert!(cards.iter().all(|c| c.values.iter().enumerate().all(|(k, v)| v.value > 0.0 || (k == 1 || k == 5) && v.value == 0.0)));
    let mut good = a_tree();
    good.step(0.2, &Z4cParams::default(), 0.1);
    b.left_out = LeftOut::Nothing;
    b.step(0.2, &Z4cParams::default(), 0.1).unwrap();
    b.download_into(&mut out).unwrap();
    assert_eq!(trees_differ(&good, &out).0, 0);
    for nf in [22, 24, 28, 32, 44] {
        let side = (16..=64).rev().step_by(4).find(|&s| Sample::bytes(nf, s) <= 190_000_000).unwrap();
        println!("{nf} fields: up to {side}³ points, {} MB", Sample::bytes(nf, side) / 1_000_000);
        assert!(Sample::bytes(nf, side) < 200_000_000);
    }
}

/// A fixed random sequence in [0, 1).
fn random(seed: u64) -> impl FnMut() -> f64 {
    let mut x = seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) | 1;
    move || {
        (x ^= x << 13, x ^= x >> 7, x ^= x << 17);
        (x >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// P-i: timings of a known card, with noise, some of them lengthened by other work: a set that is trusted predicts the stages.
#[test]
fn disturbed_timings_are_right_or_distrusted() {
    use measure::{CardTimings, Timings, TRUSTED};
    let (launch, point, border, band, more) = (83e-6, 13.7e-9, 2.2e-9, 20.6e-9, 25.8e-9);
    let (few, groups) = ([6.0, 200e3], [230e3, 180e3]);
    for count in [33, 9] {
        for chance in [0.0, 0.1, 0.3, 0.5, 0.7, 0.9] {
            let (mut distrusted, mut wrong, mut worst) = (0, 0, 0.0f64);
            for seed in 0..1000 {
                let mut next = random(1 + seed + (1000.0 * chance) as u64 * 10_000 + count as u64 * 100_000_000);
                let mut timings = |t: f64| Timings((0..count).map(|_| t * (1.0 + 0.03 * next()) * if next() < chance { 1.0 + 29.0 * next() } else { 1.0 }).collect());
                let (large, small) = ((64f64.powi(3), timings(launch + point * 64f64.powi(3))), (few, timings(few[0] * launch + few[1] * point)));
                let whole = (groups, timings(launch + groups[0] * point + groups[1] * more));
                let card = CardTimings { large, small, whole: Some(whole), border: timings(border), band: timings(band) };
                if card.scatter() > TRUSTED {
                    distrusted += 1;
                    continue;
                }
                let [l, p, h, b, o] = card.numbers().unwrap();
                let stage = [24.0f64, 48.0, 97.0].map(|n| (1e-6 * l + 1e-9 * p * n.powi(3)) / (launch + point * n.powi(3)));
                let off = stage.into_iter().chain([1e-9 * h / border, 1e-9 * b / band, 1e-9 * (p * groups[0] + o * groups[1]) / (point * groups[0] + more * groups[1])]).map(|v| (v - 1.0).abs()).fold(0.0, f64::max);
                worst = worst.max(off);
                wrong += (off > 0.1) as usize;
            }
            println!("P-i, {count} timings, {:.0} % disturbed: {distrusted} of 1000 sets distrusted, {wrong} trusted ones wrong, at most {:.1} % off", 100.0 * chance, 100.0 * worst);
            assert_eq!(wrong, 0);
            assert!(count == 9 || chance > 0.3 || distrusted <= 50);
        }
    }
}

/// The saved set against an RTX 4090's steps, measured on 28 December 2026 by `the_planners_marks_on_real_cards` (P-a, 1cf1c0b0).
#[test]
fn the_saved_set_predicts_a_real_cards_steps() {
    let [apart, merged] = r1();
    let one = |n: usize| boxes((1, n), (0, &[]), 1.0);
    for (name, boxes, measured) in [("R1 apart", apart.1, 1.5093), ("R1 merged", merged.1, 4.9499), ("97³", one(97), 0.0441), ("193³", one(193), 0.3207)] {
        let m = Machine::of_saved(22, 1);
        let predicted = step_time(&plan(&boxes, &Options::default(), &m, true).unwrap().levels, &m);
        println!("{name}: measured {measured:.4} s, predicted {predicted:.4} s ({:+.1} %)", 100.0 * (predicted / measured - 1.0));
        assert!((predicted / measured - 1.0f64).abs() <= 0.15);
    }
}

/// P-j: whose numbers a card with scattered timings gets, here or in the other computer.
#[test]
fn a_distrusted_card_gets_saved_numbers_or_its_smallest() {
    let card = |name: &str, scatter: f64| Set::from_text(&format!("fields = 22\n[[computer]]\n[[card]]\nname = \"{name}\"\nscatter = {scatter}\nfree_memory_gb = 7\nlaunch_us = 1000\npoint_ns = 500\nhalo_point_ns = 90\nband_point_ns = 800\nouter_point_ns = 900\n"), "x").unwrap();
    let known = "NVIDIA GeForce RTX 4090";
    for (name, scatter, source, point) in [(known, 1.2, "measured", 500.0), (known, 3.0, "saved for this model", 9.581), ("NVIDIA GeForce RTX 4090 Laptop GPU", 3.0, "smallest of scattered timings", 500.0)] {
        // the second card is the other computer's: its numbers come as text
        let mut found = card("another", 1.0);
        measure::join(&mut found, Set::from_text(&card(name, scatter).to_text(), "y").unwrap());
        found.links.push((roemer_core::run::machine::Between::Computers, [Some(100.0), Some(0.3)]));
        found.link_scatter.push((roemer_core::run::machine::Between::Computers, 1.5));
        let (layers, notes) = measure::judged(found, 22);
        let m = Machine::complete(22, &[(0, "another".into()), (1, name.into())], &layers).unwrap().noted(notes);
        println!("{}", m.describe().join("\n"));
        assert_eq!((&*m.cards[1].values[2].source, m.cards[1].values[2].value), (source, point));
        assert_eq!((&*m.cards[1].values[0].source, m.free(1)), ("measured", 7e9));
        assert_eq!(&*m.cards[0].values[2].source, "measured");
        let said = m.describe().iter().filter(|l| l.starts_with("warning: the timings of card 1") && l.contains("3.00 times")).count();
        assert_eq!(said, (scatter > 1.25) as usize);
        assert!(m.describe().iter().any(|l| l.contains("the copies over the cable scatter")));
        // P-l: planned with these, the values are the same
        if source == "saved for this model" && gpu_available() && let Some(cards) = open(2) {
            let mut set = m.as_set();
            set.cards[1].computer = 0;
            set.cards.iter_mut().for_each(|c| c.values[0] = Some(24.0));
            let (mut good, mut out, p) = (a_tree(), a_tree(), Z4cParams::default());
            let mut b = BlockedTree::on(&out, cards, Options::default(), Some(Layer::new("judged", set)), None).unwrap();
            good.step(0.2, &p, 0.1);
            b.step(0.2, &p, 0.1).unwrap();
            b.download_into(&mut out).unwrap();
            assert_eq!(trees_differ(&good, &out).0, 0);
        }
    }
    // other fields than those saved: its own
    assert!(Machine::saved_model(known, 32).is_none() && Machine::saved_model(known, 22).is_some_and(|c| c.values[0].is_none()));
}

/// P-k: a card has no part only if a part would cost more than [`MARGIN`], and a part never costs more.
#[test]
fn no_card_is_idle_without_cause() {
    let [apart, merged] = r1();
    let large = boxes((4, 161), (5, &[193]), 1.0);
    let (o, mut idle, mut kept) = (Options::default(), 0, 0);
    for (name, boxes) in [("R1 apart", &apart.1), ("R1 merged", &merged.1), ("B merged", &large)] {
        for speed in [1.0, 0.6, 0.3, 0.1, 0.05, 0.02] {
            for gb in [15.0, 1.25, 0.3, 0.03, 0.003] {
                let s = |v: f64| v / speed;
                let m = with(2, &format!("[[card]]\nfree_memory_gb = 48\n[[card]]\nfree_memory_gb = 48\nlaunch_us = {}\npoint_ns = {}\nhalo_point_ns = {}\nband_point_ns = {}\nouter_point_ns = {}\n[[link]]\nbetween = \"cards\"\ngb_per_s = {gb}\n", s(83.0), s(13.7), s(2.2), s(20.6), s(25.8)));
                let all = candidates(boxes, &o, &m);
                let quickest = all.iter().map(|p| p.0).fold(f64::INFINITY, f64::min);
                let with_all = all.iter().filter(|p| uses_all(&p.1, &m)).map(|p| p.0).fold(f64::INFINITY, f64::min);
                let p = plan(boxes, &o, &m, true).unwrap();
                let time = step_time(&p.levels, &m);
                assert!(time <= 1.1 * quickest * 1.0001, "{name}, {speed}, {gb}");
                if uses_all(&p.levels, &m) {
                    kept += (time > quickest * 1.0001) as usize;
                } else {
                    idle += 1;
                    assert!(with_all.is_finite(), "{name}, {speed}, {gb}: no plan with both found");
                    assert!(with_all > 1.1 * quickest, "{name}, {speed}, {gb}: {with_all} {quickest}");
                    let said = describe(&p, &m, &[0]).into_iter().find(|l| l.contains("no part for card 1")).expect("why");
                    assert!(said.contains("% longer"), "{said}");
                    if speed == 0.6 {
                        println!("{name}, 1 : {speed}, {gb} GB/s: {said}");
                    }
                }
            }
        }
    }
    println!("P-k: of 90 cases the second card has no part in {idle}, and a part although one card were up to 10 % quicker in {kept}");
}

/// P-k and P-l: two equal emulated cards, measured again and again beside whatever else runs here.
#[test]
fn equal_cards_measured_many_times_both_work() {
    if !gpu_available() || open(2).is_none() {
        println!("skipped: no two cards");
        return;
    }
    let cards = BlockedTree::ready(open(2).unwrap(), &crate::default_z4c_source(), 0).unwrap();
    let names: Vec<_> = cards.iter().map(|c| (c.number, c.name.clone())).collect();
    let boxes = [vec![(41, 0.8, 0.0, 0)], vec![(25, 0.4, -5.6, 0), (25, 0.4, 5.6, 0)], vec![(17, 0.2, -5.6, 0), (17, 0.2, 5.6, 1)]].map(|l| l.into_iter().map(|(n, h, x, parent)| BoxAt { join: Default::default(), edges: Default::default(), n, h, origin: [x, 0.0, 0.0], parent }).collect::<Vec<_>>());
    let (mut idle, mut warned, mut longest) = (0, 0, 0.0f64);
    for _ in 0..20 {
        let t = Instant::now();
        let m = measure::machine(&cards, &names, 22, &Default::default(), None, None).unwrap();
        longest = longest.max(t.elapsed().as_secs_f64());
        let p = plan(&boxes, &Options::default(), &m, true).unwrap();
        warned += m.notes.iter().any(|n| n.contains("of card")) as usize;
        if !uses_all(&p.levels, &m) {
            idle += 1;
            let said = describe(&p, &m, &[0]).into_iter().find(|l| l.contains("no part for")).expect("why");
            println!("{said}\n    {}", m.describe().join("\n    "));
            assert!(said.contains("% longer"), "{said}");
        }
    }
    println!("P-k: 20 measurements, a card without a part in {idle}, a warning in {warned}; P-l: at most {longest:.2} s for two cards");
    // (P-l's 2 s per card are for this machine at rest as much as for a loaded one, but a test must not depend on that)
}

/// P-m: matter's fields count in memory and borders, and a set measured with others is scaled and says so.
#[test]
fn the_real_number_of_fields_counts() {
    use roemer_core::fields::{complex_scalar::{ComplexScalarField, Potential}, proca::ProcaField};
    use roemer_core::spacetime::matter::{Matter, Maxwell};
    use std::sync::Arc;
    let set = Set::from_text("[[card]]\npoint_ns = 10\nlaunch_us = 50\n", "x").unwrap();
    let m = Machine::complete(44, &[(0, "a".into())], &[Layer::new("given", set), Machine::saved()]).unwrap();
    println!("{}", m.describe().join("\n"));
    assert!((m.point(0) / 20e-9 - 1.0).abs() < 1e-12 && m.launch(0) == 50.0 * 1e-6 && m.free(0) == 24e9);
    assert_eq!(&*m.cards[0].values[2].source, "given, scaled from 22 to 44 fields");
    let scalar = ComplexScalarField { potential: Potential::Mini };
    let matters: [(usize, Option<Arc<dyn Matter>>); 4] = [(22, None), (28, Some(Arc::new(Maxwell))), (32, Some(Arc::new(scalar))), (44, Some(Arc::new(ProcaField::new(1.0, 1.0))))];
    for (nf, matter) in matters {
        // border bytes: twice the fields at the same bandwidth take twice the time
        let level = |nf| {
            let mut m = Machine::of_saved(22, 2);
            m.fields = nf;
            let halves = LevelPlan::on_cards(vec![BoxAt { join: Default::default(), edges: Default::default(), n: 97, h: 0.1, origin: [0.0; 3], parent: 0 }], vec![super::super::cuts::Cuts::in_pieces(97, [2, 1, 1])], |_| vec![0, 1]);
            super::super::model::travel(&super::super::model::halos(&halves, 2), &m)[1]
        };
        let expected = 40e-6 + (3 * 97 * 97 * 8 * nf) as f64 / 15e9;
        assert!((level(nf) / expected - 1.0).abs() < 1e-9, "{} {expected}", level(nf));
        let Some(cards) = open(2).filter(|_| gpu_available()) else { continue };
        let make = || {
            let mut t = super::super::tests::two_chains(matter.clone());
            // (small waves in the matter's fields)
            for (k, node) in t.levels.iter_mut().flatten().enumerate().filter(|_| nf > 28) {
                for (i, v) in node.grid.raw_mut().iter_mut().enumerate().filter(|(i, _)| i % nf >= 22) {
                    *v = 1e-3 * ((i / nf + 7 * (i % nf) + k) as f64 * 0.01).sin();
                }
            }
            t
        };
        #[cfg(all(feature = "emulate", not(feature = "hip")))]
        let before = [0, 1].map(|c| crate::device::card_bytes(c).0);
        let (p, mut good) = (Z4cParams::default(), make());
        let options = || Options { block_points: Some(12), ..Options::default() };
        let mut b = BlockedTree::on(&good, cards, options(), Some(super::super::tests::saved(2)), None).unwrap();
        assert_eq!(b.machine.as_ref().unwrap().fields, nf);
        #[cfg(all(feature = "emulate", not(feature = "hip")))]
        for c in 0..2 {
            let (held, planned) = ((crate::device::card_bytes(c).0 - before[c]) as f64, b.planned.as_ref().unwrap().bytes[c] as f64);
            println!("P-m, {nf} fields, card {c}: {:.2} MB held, {:.2} MB planned", held / 1e6, planned / 1e6);
            assert!((held / planned - 1.0).abs() < 0.02);
        }
        let mut other = BlockedTree::on(&good, open(2).unwrap(), Options::default(), Some(super::super::tests::saved(2)), None).unwrap();
        b.step(0.05, &p, 0.1).unwrap();
        other.step(0.05, &p, 0.1).unwrap();
        let (mut one, mut two) = (make(), make());
        b.download_into(&mut one).unwrap();
        other.download_into(&mut two).unwrap();
        good.step(0.05, &p, 0.1);
        let (d, n) = trees_differ(&one, &two);
        println!("P-m, {nf} fields: {d} of {n} values differ between two sets of cuts, {} from the processor", trees_differ(&good, &one).0);
        assert_eq!((d, trees_differ(&good, &one).0), (0, 0));
    }
}

/// P-m: `roemer check` plans the memory of the run file's fields.
#[test]
fn check_counts_the_fields_of_the_run_file() {
    use super::super::run;
    use roemer_core::run::{registry::Registry, runfile::parse};
    let text = "format = 4\ndefaults = \"0.16\"\nsystem = \"complex_scalar\"\n[grid]\nspacing = 1.2\npoints = 25\nlevels = 3\n[grid.chains]\nfirst_level = 3\npoints = 13\n[complex_scalar]\npotential = \"mini\"\n[initial_data]\nkind = \"boson_star\"\ndr = 0.002\nsuperposition = \"plain\"\n[[initial_data.star]]\ncentral_amplitude = 0.05\nposition = [-3.0, 0.0, 0.0]\n[[initial_data.star]]\ncentral_amplitude = 0.05\nposition = [3.0, 0.0, 0.0]\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.2\n[evolution.damping]\nkappa1 = 0.02\n[device]\nkind = \"gpu\"\ngpus = 2\n";
    let given = Machine::of_saved(22, 2).as_set().to_text().replace("fields = 22\n", "").replace("[[", "[[device.machine.");
    let rf = match parse(&format!("{text}{given}")) {
        Ok(rf) => rf,
        // (a kind of run that uses one card so far is refused before)
        Err(e) => panic!("{e}"),
    };
    let lines = run::check(&rf, Registry::builtin()).unwrap();
    println!("{}", lines.join("\n"));
    let set = Layer::new("from the run file", Machine::of_saved(22, 2).as_set());
    let m = Machine::complete(32, &[(0, "a".into()), (0, "b".into())], &[set]).unwrap();
    let at = Registry::builtin().box_layouts(&rf).unwrap().swap_remove(0).1;
    let bytes = plan(&run::boxes_at(&at, Default::default()), &Options::default(), &m, true).unwrap().bytes;
    let memory = format!("memory (on each card): {} + {}", size(bytes[0]), size(bytes[1]));
    assert!(lines.iter().any(|l| l.contains("at the start") && l.ends_with(&memory)), "{memory}");
    assert!(lines[0].contains("scaled from 22 to 32 fields"), "{}", lines[0]);
}

/// A connection to the other computer, which may need a moment after a run before it listens again (`roemer assist --again`).
fn call(address: &str) -> std::net::TcpStream {
    let start = Instant::now();
    loop {
        match std::net::TcpStream::connect(address) {
            Ok(s) => return s,
            Err(e) if start.elapsed().as_secs() < 20 => _ = (e, std::thread::sleep(std::time::Duration::from_millis(100))),
            Err(e) => panic!("{address}: {e}"),
        }
    }
}

/// Bytes of stack per thread of the kernels compiled so far, as the driver says; an RTX 4090 holds 196 608 threads.
#[cfg(not(any(feature = "hip", feature = "emulate")))]
fn stack(card: &super::super::Card) -> String {
    format!("{:?} bytes per thread", card.stages.stack())
}

#[cfg(any(feature = "hip", feature = "emulate"))]
fn stack(_: &super::super::Card) -> String {
    "unknown here".into()
}

fn layout(common: usize, coarse: usize, n: usize, levels: usize, holes: &[[f64; 3]]) -> RefinedTree {
    let mut t = RefinedTree::new(RefinedTree::puncture_layout(common, n, 2.0, levels, coarse, [0.0; 3], holes)).unwrap();
    t.levels[0][0].grid.set_radpower(Some(1.0));
    t.fill_from_adm(super::super::parts::tests::pulse);
    t
}

fn one_box(n: usize) -> RefinedTree {
    layout(n, 1, n, 1, &[[0.0; 3]])
}

/// The boxes of P-a, or `small` ones.
pub(in crate::multi) fn card_boxes(small: bool) -> Vec<(&'static str, RefinedTree)> {
    if small {
        return vec![("two chains", a_tree()), ("one box of 33³", one_box(33))];
    }
    vec![("R1 apart", layout(81, 4, 45, 7, &[[-3.25, 0.0, 0.0], [3.25, 0.0, 0.0]])), ("R1 merged", layout(81, 4, 97, 7, &[[0.0; 3]])), ("one box of 97³", one_box(97)), ("one box of 193³", one_box(193))]
}

/// P-a, P-c, P-d, P-h, O-d and O-e on real cards. Alone on each card of this computer; with `NR_OTHER_COMPUTER=ADDRESS:PORT`, where the other one
/// waits for runs, also P-b and P-h on both together. It prints a verdict for every mark and fails at the end if one is missed.
#[test]
#[ignore = "a measurement on idle cards, about 10 minutes; nothing else may run on them"]
fn the_planners_marks_on_real_cards() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let p = Z4cParams::default();
    let mut missed: Vec<String> = Vec::new();
    let mut mark = |name: &str, met: bool, what: String| {
        println!("{name} {}: {what}", if met { "met" } else { "MISSED" });
        if !met {
            missed.push(format!("{name}: {what}"));
        }
    };
    let small = EMULATED;
    let trees = || card_boxes(small);
    let step_of = |b: &mut BlockedTree| {
        let one = |b: &mut BlockedTree| {
            let t = Instant::now();
            b.step(1e-3, &p, 0.1).unwrap();
            b.synchronize().unwrap();
            t.elapsed().as_secs_f64()
        };
        one(b);
        (0..3).map(|_| one(b)).fold(f64::INFINITY, f64::min)
    };
    let other = std::env::var("NR_OTHER_COMPUTER").ok();
    let cards = crate::device::card_count().min(if small { 1 } else { usize::MAX });
    for setup in (0..cards).map(Some).chain(other.is_some().then_some(None)) {
        let start = |t: &RefinedTree, options: Options| -> BlockedTree {
            let card = vec![crate::Gpu::open(setup.unwrap_or(0)).unwrap()];
            match setup {
                Some(_) => BlockedTree::on(t, card, options, None, None).unwrap(),
                None => BlockedTree::on_two_computers(t, card, options, call(other.as_ref().unwrap()), Default::default()).unwrap(),
            }
        };
        let who = setup.map_or("both computers".to_string(), |c| format!("card {c}"));
        println!("== {who}");
        if let Some(c) = setup {
            // P-c: time and memory; P-d: five times
            let made = BlockedTree::ready(vec![crate::Gpu::open(c).unwrap()], &crate::default_z4c_source(), 0).unwrap();
            // (P-c: compiling not counted)
            made.iter().next().unwrap().stages.get("z4c_rk4_block", &p, 0.1, 22).unwrap();
            let names = [(c, "x".to_string())];
            let free = || made.iter().next().unwrap().gpu.ctx.mem_get_info().unwrap().0 as f64;
            let (before, mut after) = (free(), Vec::new());
            let mut all = Vec::new();
            for _ in 0..5 {
                let t = Instant::now();
                all.push(measure::machine(&made, &names, 22, &Default::default(), None, None).unwrap());
                let s = t.elapsed().as_secs_f64();
                assert_eq!(made.iter().next().unwrap().stages.count("z4c_rk4_block"), 1, "compiled while the clock ran");
                mark("P-c", s <= 5.0, format!("{who} measured in {s:.2} s"));
                made.iter().next().unwrap().synchronize().unwrap();
                after.push(free());
            }
            // (what the driver keeps from the first launches on, the kernels' stack, is no leak: a run needs it too)
            println!("{who}: {:.1} MB less free after one measurement than before it; stack of the kernels: {}", (before - after[0]) / 1e6, stack(made.iter().next().unwrap()));
            mark("O-d", after[0] - after[4] < 2e7, format!("{who}: {:.1} MB less free after five measurements than after one", (after[0] - after[4]) / 1e6));
            let counted = 1e9 * all[0].cards[0].values[0].value;
            mark("O-e", counted < after[4] + 2e7, format!("{who}: the plan counts on {:.1} MB, {:.1} MB are free after measuring", counted / 1e6, after[4] / 1e6));
            for (k, key) in roemer_core::run::machine::CARD.iter().enumerate().skip(1) {
                let mut v: Vec<f64> = all.iter().map(|m| m.cards[0].values[k].value).collect();
                v.sort_by(f64::total_cmp);
                let off = (v[4] / v[2] - 1.0).max(1.0 - v[0] / v[2]);
                mark("P-d", off <= 0.1, format!("{who}, {key}: {v:.3?}, at most {:.1} % from the median", 100.0 * off));
            }
            for (name, t) in trees() {
                let level = |l: &Vec<roemer_core::mesh::refinement_tree::Node>| l.iter().map(|b| BoxAt { join: Default::default(), edges: Default::default(), n: b.grid.n(), h: b.grid.h(), origin: b.origin, parent: b.parent }).collect();
                let boxes: Vec<Vec<BoxAt>> = t.levels.iter().map(level).collect();
                let times: Vec<f64> = all.iter().map(|m| step_time(&quickest(&boxes, &Options::default(), m), &all[0])).collect();
                let (low, high) = times.iter().fold((f64::INFINITY, 0.0f64), |a, t| (a.0.min(*t), a.1.max(*t)));
                mark("P-d", high / low < 1.03, format!("{who}, {name}: the five plans are predicted within {:.1} %", 100.0 * (high / low - 1.0)));
            }
        }
        // P-a, P-b: the prediction first, then the steps
        let within = if setup.is_some() { ("P-a", 0.15) } else { ("P-b", 0.25) };
        for (name, t) in trees() {
            let mut b = start(&t, Options::default());
            println!("{}", b.describe());
            let predicted = b.predicted_step();
            println!("{who}, {name}: predicted {predicted:.4} s");
            let measured = step_of(&mut b);
            let off = predicted / measured - 1.0;
            mark(within.0, off.abs() <= within.1, format!("{who}, {name}: measured {measured:.4} s, predicted {predicted:.4} s ({:+.1} %)", 100.0 * off));
        }
        // P-h: the chosen plan against whole boxes, halves and quarters
        for n in if small { [25, 33] } else { [97, 193] } {
            let t = one_box(n);
            let chosen = step_of(&mut start(&t, Options::default()));
            let by_hand: Vec<(&str, f64)> = [("whole", n), ("halves", n / 2), ("quarters", n / 4)].into_iter().map(|(how, target)| (how, step_of(&mut start(&t, Options { block_points: Some(target), ..Options::default() })))).collect();
            let best = by_hand.iter().map(|b| b.1).fold(f64::INFINITY, f64::min);
            mark("P-h", chosen <= 1.05 * best, format!("{who}, {n}³: chosen {chosen:.4} s, by hand {by_hand:.4?}"));
        }
    }
    assert!(small || missed.is_empty(), "missed:\n{}", missed.join("\n"));
}
