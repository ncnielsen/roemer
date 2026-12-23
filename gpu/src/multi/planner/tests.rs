//! P-a to P-h of `plan_multi_gpu.md` (4o), as far as they need no card, and one ignored test for the rest on real cards.

use super::super::machine::{Layer, Machine};
use super::super::tests::{a_tree, open, trees_differ};
use super::super::{measure, BlockedTree, LeftOut};
use super::*;
use crate::gpu_available;
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::run::machine::Machine as Set;
use numerical_relativity::spacetime::z4c::Z4cParams;
use std::time::Instant;

const EMULATED: bool = cfg!(all(feature = "emulate", not(feature = "hip")));

/// `common` levels of one box, then `finer` of one box or two at ±x: how many, and the points per side.
fn boxes(common: (usize, usize), finer: (usize, &[usize]), h0: f64) -> Vec<Vec<BoxAt>> {
    let level = |l: usize| {
        let n = if l < common.0 { &[common.1][..] } else { finer.1 };
        let x = |i: usize| if n.len() == 1 { 0.0 } else { [-4.0, 4.0][i] };
        n.iter().enumerate().map(|(i, &n)| BoxAt { n, h: h0 / (1 << l) as f64, origin: [x(i), 0.0, 0.0], parent: if l > common.0 { i } else { 0 } }).collect()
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
    with(2, &format!("[[card]]\n[[card]]\ncomputer = 1\nlaunch_us = 138\npoint_ns = 22.8\nhalo_point_ns = 3.7\nband_point_ns = 34.3\n[[link]]\nbetween = \"computers\"\ndelay_us = 100\ngb_per_s = {gb}\n"))
}

fn cards_used(levels: &[LevelPlan]) -> Vec<usize> {
    let mut all: Vec<usize> = levels.iter().flat_map(|l| l.cards()).collect();
    all.sort();
    all.dedup();
    all
}

/// Before any card is asked (not P-a itself): numbers as the program would measure them, from what the RTX 4090 gave for single
/// blocks (S0), and the whole steps measured on it later (`parts_of_a_step`, 4j). The time per band point is taken from the merged
/// boxes, so there only the stages and copies are predicted; the separate boxes are predicted altogether.
#[test]
fn recorded_steps_are_predicted_from_single_blocks() {
    let single = [(24, 19.9), (32, 16.3), (97, 13.2)].map(|(n, ns): (usize, f64)| (n.pow(3) as f64, 1e-9 * ns * n.pow(3) as f64));
    let (launch, point) = measure::line(&single).unwrap();
    let [apart, merged] = r1();
    let m = |band: f64| with(1, &format!("[[card]]\nlaunch_us = {}\npoint_ns = {}\nband_point_ns = {band}", 1e6 * launch, 1e9 * point));
    let levels = quickest(&merged.1, &Options::default(), &m(1.0));
    let band = 1436e-3 / step(&levels, &m(1.0)).iter().map(|t| t.bands).sum::<f64>();
    println!("{:.1} µs per launch, {:.2} ns per point, {band:.2} ns per band point", 1e6 * launch, 1e9 * point);
    for (when, boxes, measured) in [("apart", &apart.1, 1.842), ("merged", &merged.1, 6.307)] {
        let predicted = step_time(&quickest(boxes, &Options::default(), &m(band)), &m(band));
        println!("R1 {when}: predicted {predicted:.3} s, measured {measured:.3} s ({:+.1} %)", 100.0 * (predicted / measured - 1.0));
        assert!((predicted / measured - 1.0f64).abs() < 0.15);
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
                let [patches, restricted] = between(level, up, 2);
                for (k, t) in [&patches, &exact].into_iter().enumerate() {
                    all[k] += t.iter().flatten().sum::<usize>() as f64;
                    crossing[k] += (t[0][1] + t[1][0]) as f64;
                }
                assert_eq!(restricted.iter().flatten().sum::<usize>(), level.restriction(up).len(), "level {}", l + 2);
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
/// slower, by the model, than one card alone or the same cuts on every level.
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
            assert!(time <= alone * 1.0001);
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
    let slow = "[[card]]\nlaunch_us = 830\npoint_ns = 137\nhalo_point_ns = 22\nband_point_ns = 206\n";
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
    let slow = "[[card]]\nlaunch_us = 83\npoint_ns = 13.7\nhalo_point_ns = 2.2\nband_point_ns = 20.6\n[[card]]\ncomputer = 1\nlaunch_us = 166\npoint_ns = 27.4\nhalo_point_ns = 4.4\nband_point_ns = 41.2\n[[link]]\nbetween = \"computers\"\ndelay_us = 1\ngb_per_s = 100\n";
    let mut seen = Vec::new();
    for (name, given) in [("measured", String::new()), ("a quick cable", slow.to_string()), ("a slow cable", slow.replace("gb_per_s = 100", "gb_per_s = 1e-4"))] {
        let mut out = a_tree();
        let mut b = start(&out, &given).unwrap();
        println!("{name}: {}", b.describe());
        let m = b.machine.as_ref().unwrap();
        assert!(m.cards[1].computer == 1 && m.computers.len() == 2 && m.free_ram(1).is_some() == m.free_ram(0).is_some());
        assert_eq!(&*m.cards[1].values[2].source, if given.is_empty() { "measured" } else { "from a test" });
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
    let sources = [("model.rs", include_str!("../model.rs")), ("planner.rs", include_str!("../planner.rs")), ("layout.rs", include_str!("../layout.rs")), ("cuts.rs", include_str!("../cuts.rs")), ("tree.rs", include_str!("../tree.rs")), ("run.rs", include_str!("../run.rs")), ("pair.rs", include_str!("../pair.rs")), ("stage.rs", include_str!("../stage.rs"))];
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

/// The line through the times of three blocks, and times that make no sense.
#[test]
fn a_line_through_times() {
    let (launch, point) = measure::line(&[16.0f64, 32.0, 64.0].map(|n| (n.powi(3), 5e-5 + 2e-8 * n.powi(3)))).unwrap();
    assert!((launch / 5e-5 - 1.0).abs() < 1e-9 && (point / 2e-8 - 1.0).abs() < 1e-9);
    assert_eq!(measure::line(&[(1.0, 1e-3), (10.0, 2e-2)]).unwrap().0, 0.0);
    assert!(measure::line(&[(1.0, 2.0), (10.0, 1.0)]).unwrap_err().contains("makes no sense"));
}

/// Everything measured in emulation: complete, from the driver and the system, and P-c's memory (at the sizes of a real card).
#[test]
fn a_machine_is_measured() {
    use super::super::stage::Flat;
    if !gpu_available() || open(2).is_none() {
        println!("skipped: no two cards");
        return;
    }
    let mut out = a_tree();
    let mut b = BlockedTree::on(&out, open(2).unwrap(), Options::default(), None, None).unwrap();
    println!("{}", b.describe());
    // (a launch may seem to cost nothing beside other programs)
    let cards = &b.machine.as_ref().unwrap().cards;
    assert!(cards.iter().flat_map(|c| &c.values).all(|v| &*v.source == "measured"));
    assert!(cards.iter().all(|c| c.values.iter().enumerate().all(|(k, v)| v.value > 0.0 || k == 1 && v.value == 0.0)));
    let mut good = a_tree();
    good.step(0.2, &Z4cParams::default(), 0.1);
    b.left_out = LeftOut::Nothing;
    b.step(0.2, &Z4cParams::default(), 0.1).unwrap();
    b.download_into(&mut out).unwrap();
    assert_eq!(trees_differ(&good, &out).0, 0);
    for nf in [22, 24, 28, 30] {
        let side = (16..=64).rev().step_by(4).find(|&s| Flat::bytes(nf, s) <= 190_000_000).unwrap();
        println!("{nf} fields: up to {side}³ points, {} MB", Flat::bytes(nf, side) / 1_000_000);
        assert!(Flat::bytes(nf, side) < 200_000_000);
    }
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

/// P-a, P-c, P-d and P-h on real cards. Alone on each card of this computer; with `NR_OTHER_COMPUTER=ADDRESS:PORT`, where the other one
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
    let layout = |common: usize, coarse: usize, n: usize, levels: usize, holes: &[[f64; 3]]| {
        let mut t = RefinedTree::new(RefinedTree::puncture_layout(common, n, 2.0, levels, coarse, [0.0; 3], holes)).unwrap();
        t.levels[0][0].grid.set_radpower(Some(1.0));
        t.fill_from_adm(super::super::parts::pulse);
        t
    };
    let one_box = |n: usize| layout(n, 1, n, 1, &[[0.0; 3]]);
    let small = EMULATED;
    let trees = || -> Vec<(&str, RefinedTree)> {
        if small {
            return vec![("two chains", a_tree()), ("one box of 33³", one_box(33))];
        }
        vec![("R1 apart", layout(81, 4, 45, 7, &[[-3.25, 0.0, 0.0], [3.25, 0.0, 0.0]])), ("R1 merged", layout(81, 4, 97, 7, &[[0.0; 3]])), ("one box of 97³", one_box(97)), ("one box of 193³", one_box(193))]
    };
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
            let names = [(c, "x".to_string())];
            let free = || made.iter().next().unwrap().gpu.ctx.mem_get_info().unwrap().0 as f64;
            let before = free();
            let mut all = Vec::new();
            for _ in 0..5 {
                let t = Instant::now();
                all.push(measure::machine(&made, &names, 22, None, None).unwrap());
                let s = t.elapsed().as_secs_f64();
                mark("P-c", s <= 5.0, format!("{who} measured in {s:.2} s"));
            }
            mark("P-c", before - free() < 2e7, format!("{who}: {:.1} MB not freed", (before - free()) / 1e6));
            for (k, key) in numerical_relativity::run::machine::CARD.iter().enumerate().skip(1) {
                let mut v: Vec<f64> = all.iter().map(|m| m.cards[0].values[k].value).collect();
                v.sort_by(f64::total_cmp);
                let off = (v[4] / v[2] - 1.0).max(1.0 - v[0] / v[2]);
                mark("P-d", off <= 0.1, format!("{who}, {key}: {v:.3?}, at most {:.1} % from the median", 100.0 * off));
            }
            for (name, t) in trees() {
                let level = |l: &Vec<numerical_relativity::mesh::refinement_tree::Node>| l.iter().map(|b| BoxAt { n: b.grid.n(), h: b.grid.h(), origin: b.origin, parent: b.parent }).collect();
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
