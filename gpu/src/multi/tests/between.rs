//! C-b and C-f of `plan_multi_gpu.md` (4l): the points that travel between levels, and how many go to another card.

use super::super::between::{Between, Count};
use super::super::layout::{BoxAt, LevelPlan};
use super::super::machine::{self, Machine};
use super::*;
use numerical_relativity::mesh::refinement_tree::Cube;

/// A binary of `domain_decomposition_model.py`: 4 common levels of `points`³ from spacing h0, then boxes of `chain`³ round each hole.
struct Run {
    name: &'static str,
    h0: f64,
    points: usize,
    chain: usize,
    levels: usize,
}

const COMMON: usize = 4;
const RUNS: [Run; 3] = [
    Run { name: "R1", h0: 2.0, points: 81, chain: 45, levels: 7 },
    Run { name: "A", h0: 2.0, points: 81, chain: 45, levels: 10 },
    Run { name: "B", h0: 1.0, points: 161, chain: 89, levels: 9 },
];
/// Bytes of a point: 22 fields.
const POINT: usize = 22 * 8;

impl Run {
    /// The boxes with `merged` merged levels, the holes as far apart as when the next level merges (at most 6.5), turned by `degrees`.
    fn boxes(&self, merged: usize, degrees: f64) -> Vec<Vec<BoxAt>> {
        let at = |l: usize| {
            let half_width = (self.chain - 1) as f64 / 2.0 * self.h0 / (1u64 << l) as f64;
            let (r, a) = ((1.18 * half_width).min(3.25), degrees.to_radians());
            let holes = [[-r * a.cos(), -r * a.sin(), 0.0], [r * a.cos(), r * a.sin(), 0.0]];
            RefinedTree::puncture_cubes(self.points, self.chain, self.h0, self.levels, COMMON, [0.0; 3], &holes)
        };
        let mut boxes = at((COMMON + merged).min(self.levels - 1));
        for l in COMMON..COMMON + merged {
            let pair: &[Cube] = &at(l)[l];
            boxes[l] = vec![pair[0].merged(&pair[1], [0.0; 3], 2.0 * pair[0].h)];
        }
        run::boxes_at(&boxes)
    }
}

/// Points between levels in a coarse step as commit 8551fb0 sends them: per parent step the three states and one restriction.
fn before(plans: &[LevelPlan]) -> Count {
    let level = |l: usize| {
        let b = Between::new(&plans[l], &plans[l - 1]).unwrap();
        let (up, own) = (plans[l - 1].cards(), plans[l].cards());
        let restricted = plans[l].restriction(&plans[l - 1]);
        Count::of(&b.patches, &up, &own).times(3).plus(Count::of(&restricted, &own, &up)).times(1 << (l - 1))
    };
    (1..plans.len()).map(level).fold(Count::default(), Count::plus)
}

/// Every level cut for itself, as commit 8551fb0 did: whatever the cards are, as if they were in one computer.
fn alone(boxes: &[Vec<BoxAt>], speeds: &[f64]) -> Vec<LevelPlan> {
    let m = machine_of(speeds, LINKS[0].1);
    boxes.iter().enumerate().map(|(l, b)| LevelPlan::new(b.clone(), l > 0, &Options::default(), &m)).collect()
}

/// Every phase of the three runs, and separate boxes with the holes turned: (name, merged levels, degrees).
fn cases() -> impl Iterator<Item = (&'static Run, usize, f64)> {
    RUNS.iter().flat_map(|r| [45.0, 90.0].map(|d| (r, 0, d)).into_iter().chain((0..=r.levels - COMMON).map(move |m| (r, m, 0.0))))
}

/// What the points of a coarse step are in words.
fn words(c: Count) -> String {
    format!("{:9} of {:9} cross ({:5.2} %), {:8.1} MB", c.crossing, c.all, 100.0 * c.crossing as f64 / c.all as f64, (c.crossing * POINT) as f64 / 1e6)
}

/// Cards in one computer, and two computers with 2.5 Gb/s between them: delay in µs and GB/s.
const LINKS: [(&str, [f64; 2]); 2] = [("15 GB/s", [40.0, 15.0]), ("2.5 Gb/s", [100.0, 2.5 / 8.0])];

/// Cards 1 / `speeds` times slower than the saved set's, with this between any two.
fn machine_of(speeds: &[f64], link: [f64; 2]) -> Machine {
    let mut set = Machine::of_speeds(speeds).as_set();
    set.links = vec![(numerical_relativity::run::machine::Between::Cards, link.map(Some))];
    let names = vec![(0, "a card".to_string()); speeds.len()];
    Machine::complete(22, &names, &[machine::Layer::new("a test", set)]).unwrap()
}

/// The cuts of all levels as the planner finds them, before it looks at memory and idle cards.
fn aligned(boxes: &[Vec<BoxAt>], m: &Machine) -> Vec<LevelPlan> {
    align::plan(boxes, &Options::default(), m, &m.speeds(), false)
}

/// Seconds of each level in a coarse step.
fn level_times(plans: &[LevelPlan], m: &Machine) -> Vec<f64> {
    align::step(plans, m).iter().map(model::StageTime::all).collect()
}

/// Points in the halos that go to another card in a coarse step.
fn halos(plans: &[LevelPlan]) -> usize {
    let level = |(l, p): (usize, &LevelPlan)| (4 << l) * { let h = model::halos(p, 2); h[0][1] + h[1][0] };
    plans.iter().enumerate().map(level).sum()
}

/// Whether every level is on more than one card.
fn all_cut(plans: &[LevelPlan]) -> bool {
    plans.iter().all(|p| p.spots.iter().any(|s| s.card != p.spots[0].card))
}

/// How each level is spread: its blocks on each card, and the first card's share of the points.
fn spread(plans: &[LevelPlan]) -> String {
    let level = |p: &LevelPlan| {
        let of = |c: usize| p.spots.iter().filter(move |s| s.card == c);
        let points = |c| of(c).map(|s| s.own.points()).sum::<usize>() as f64;
        format!("{}+{}:{:.0}%", of(0).count(), of(1).count(), 100.0 * points(0) / (points(0) + points(1)))
    };
    plans.iter().map(level).collect::<Vec<_>>().join(" ")
}

/// C-b, C-f and C-i: every level cut for itself as before, and all together.
#[test]
fn points_between_levels() {
    let (mut missed, mut more) = (Vec::new(), Vec::new());
    for speeds in [[1.0, 1.0], [1.0, 0.6]] {
        for (link, numbers) in LINKS {
            let m = machine_of(&speeds, numbers);
            for (run, merged, degrees) in cases() {
                let name = format!("{} with {merged} merged, {degrees}°, 1 : {}, {link}", run.name, speeds[1]);
                let boxes = run.boxes(merged, degrees);
                let (old, new) = (alone(&boxes, &speeds), aligned(&boxes, &m));
                let (a, b) = (before(&old), now(&new));
                let [s, t] = [&old, &new].map(|p| level_times(p, &m).iter().sum::<f64>());
                let borders = |p: &[LevelPlan]| (halos(p) * POINT) as f64 / 1e6;
                println!("{name}\n  before {}, borders {:8.0} MB; {s:.3} s\n  now    {}, borders {:8.0} MB; {t:.3} s; {}{}", words(a), borders(&old), words(b), borders(&new), spread(&new), if all_cut(&new) { "" } else { " (some level on one card)" });
                if t > s {
                    missed.push(format!("C-i: {name}: {:.1e} of a step slower", t / s - 1.0));
                }
                if b.crossing > a.crossing {
                    more.push(name.clone());
                }
                let most = if speeds[1] == 1.0 { 0.02 } else { 0.15 };
                if run.name != "R1" && merged == run.levels - COMMON || run.name == "R1" && merged == 3 {
                    let share = b.crossing as f64 / b.all as f64;
                    println!("  C-b: {:.2} % of at most {} %", 100.0 * share, 100.0 * most);
                    if share > most {
                        missed.push(format!("C-b: {name}"));
                    }
                }
            }
        }
    }
    // (a mark that is missed: a plan that is quicker may send more between levels, and less in borders)
    println!("C-f: more bytes cross between levels than before in {} cases: {more:#?}", more.len());
    assert!(missed.is_empty(), "{missed:#?}");
}

/// What crosses while the holes go round each other: the cuts are chosen with the holes on the x axis and stay with their boxes.
#[test]
fn points_between_levels_of_an_orbit() {
    for speeds in [[1.0, 1.0], [1.0, 0.6]] {
        for (link, numbers) in LINKS {
            let m = machine_of(&speeds, numbers);
            for run in [&RUNS[0], &RUNS[2]] {
                let start = aligned(&run.boxes(0, 0.0), &m);
                for degrees in [0.0, 45.0, 90.0, 180.0] {
                    let boxes = run.boxes(0, degrees);
                    let turned: Vec<LevelPlan> = boxes.iter().zip(&start).map(|(b, p)| {
                        let mut t = LevelPlan::on_cards(b.clone(), p.cuts().to_vec(), |_| p.cards());
                        t.in_pieces = p.in_pieces;
                        t
                    }).collect();
                    let [kept, again] = [&turned, &aligned(&boxes, &m)].map(|p| level_times(p, &m).iter().sum::<f64>());
                    println!("{} at {degrees}°, 1 : {}, {link}: {}; {kept:.3} s, cut again {again:.3} s", run.name, speeds[1], words(now(&turned)));
                }
            }
        }
    }
}

/// C-e and C-d: the RTX 4090 and a card 0.6 as fast with 2.5 Gb/s between them, layout B.
#[test]
fn a_slow_link_changes_the_cuts() {
    use align::{string, whole};
    let speeds = [1.0, 0.6];
    let m = machine_of(&speeds, LINKS[1].1);
    let costs = [m.point(0), m.band(0)];
    let apart = RUNS[2].boxes(0, 0.0);
    let plans = aligned(&apart, &m);
    println!("apart: {}", spread(&plans));
    for l in COMMON..apart.len() {
        // (in pieces or not, as it is quicker)
        let time = |p: &LevelPlan| {
            let ways = [false, true].map(|in_pieces| {
                let mut p = p.clone();
                p.in_pieces = in_pieces;
                model::stage_time(&p, true, &m)
            });
            1e3 * ways[0].min(ways[1])
        };
        let both = time(&align::grid(&apart[l], true, [2, 1, 1], &speeds, costs));
        let each = time(&whole(&apart[l], vec![0, 1]));
        let one = time(&string(&apart[l], true, 0, false, &[0, 1], &speeds, costs));
        println!("level {}: both boxes cut {both:.1} ms, one on each card {each:.1} ms, one of them cut {one:.1} ms, chosen {:.1} ms per stage", l + 1, time(&plans[l]));
        let whole_boxes = (0..2).filter(|b| plans[l].cuts()[*b].count() == 1).count();
        assert!(whole_boxes > 0, "both boxes of level {} are cut", l + 1);
    }
    // each of the three ways on every level with two boxes: a coarse step, the traffic between levels included
    let step = |p: &[LevelPlan]| level_times(p, &m).iter().sum::<f64>();
    type Way<'a> = (&'a str, &'a dyn Fn(&[BoxAt]) -> LevelPlan);
    let ways: [Way; 3] = [("both cut", &|b| align::grid(b, true, [2, 1, 1], &speeds, costs)), ("one on each card", &|b| whole(b, vec![0, 1])), ("one of them cut", &|b| string(b, true, 0, false, &[0, 1], &speeds, costs))];
    for (how, way) in ways {
        let mut p = plans.clone();
        for l in COMMON..apart.len() {
            p[l] = way(&apart[l]);
            p[l].in_pieces = true;
        }
        println!("apart, {how} on every level: {:.2} s, chosen {:.2} s", step(&p), step(&plans));
        assert!(step(&plans) <= step(&p), "{how} is quicker");
    }
    let merged = RUNS[2].boxes(5, 0.0);
    let (old, new) = (alone(&merged, &speeds), aligned(&merged, &m));
    println!("merged: {}", spread(&new));
    assert!(all_cut(&new[COMMON..]), "a merged level is not cut");
    let [a, b] = [&old, &new].map(|p| level_times(p, &m));
    for (l, (a, b)) in a.iter().zip(&b).enumerate() {
        println!("merged, level {}: {a:.3} s before, {b:.3} s now", l + 1);
        assert!(*b <= 1.001 * a, "C-d: level {} got slower", l + 1);
    }
}

/// C-g: choosing the cuts of all levels is quick.
#[test]
#[ignore = "a wall-clock limit: run it alone on an idle machine"]
fn all_levels_are_chosen_in_50_ms() {
    let merged = RUNS[2].boxes(5, 0.0);
    for speeds in [vec![1.0; 8], vec![1.0, 0.6]] {
        let m = machine_of(&speeds, LINKS[0].1);
        let once = || {
            let t = std::time::Instant::now();
            aligned(&merged, &m);
            1e3 * t.elapsed().as_secs_f64()
        };
        // (time of this thread on a processor, which other programs disturb less: first number of the kernel's schedstat, in ns)
        let on_processor = || std::fs::read_to_string("/proc/thread-self/schedstat").ok()?.split(' ').next()?.parse::<f64>().ok();
        let start = on_processor();
        let ms = (0..20).map(|_| once()).fold(f64::INFINITY, f64::min);
        let own = start.zip(on_processor()).map(|(a, b)| (b - a) / 20e6);
        println!("B merged, speeds {speeds:?}: chosen in {ms:.1} ms at best, on average {own:.1?} ms of processor time");
        assert!(cfg!(debug_assertions) || ms < 50.0);
    }
}

/// Points between levels in a coarse step: per parent step its two states and one restriction. (What a first step, or one after a
/// move, sends besides is not in it.)
fn now(plans: &[LevelPlan]) -> Count {
    let level = |l: usize| {
        let b = Between::new(&plans[l], &plans[l - 1]).unwrap();
        let (up, own) = (plans[l - 1].cards(), plans[l].cards());
        let states = Count::of(&b.patches, &up, &own).plus(Count::of(b.from_halos.as_ref().unwrap_or(&b.patches), &up, &own));
        // (halos that are mended: counted where they cross, but not as points passed on)
        let back = Count::of(&b.restriction, &own, &Between::targets(&plans[l - 1]));
        let all = b.restriction.iter().filter(|c| c.to < up.len()).count();
        states.plus(Count { all, ..back }).times(1 << (l - 1))
    };
    (1..plans.len()).map(level).fold(Count::default(), Count::plus)
}

/// Layout W on unequal cards, blocks in pieces: planes of the levels do not lie together, as they would by chance.
fn skew(cards: usize, block_points: Option<usize>) -> Option<BlockedTree> {
    let speeds = [1.0, 0.6, 0.6][..cards].to_vec();
    let options = Options { block_points, pieces: Some(true), ..Options::default() };
    Some(BlockedTree::on(&two_chains(None), open(cards)?, options, Some(machine::Layer::new("a test", Machine::of_speeds(&speeds).as_set())), None).unwrap())
}

/// C-f: the count is what the messages carry.
#[test]
fn the_count_is_what_travels() {
    if !gpu_available() {
        return;
    }
    use link::What;
    for (cards, block_points) in [(2, None), (3, Some(12))] {
        let Some(mut b) = skew(cards, block_points) else { return };
        let p = Z4cParams::default();
        b.step(0.2, &p, 0.1).unwrap();
        let sent = |b: &BlockedTree| b.mail.crossed[What::Patches as usize] + b.mail.crossed[What::Restriction as usize];
        let first = sent(&b);
        b.step(0.2, &p, 0.1).unwrap();
        let plans: Vec<LevelPlan> = b.levels.iter().map(|l| l.plan.clone()).collect();
        println!("{} points between levels crossed in a step", sent(&b) - first);
        assert_eq!(sent(&b) - first, now(&plans).crossing);
        // the timing program's numbers are these
        let loads = parts::loads(&plans, b.nf, b.names.len()).unwrap();
        let bytes: u64 = loads.iter().flatten().map(|l| l.parent_bytes).sum();
        assert_eq!(bytes, (8 * b.nf * now(&plans).crossing) as u64);
        assert!(first > 0);
    }
}

/// C-c: what the parents sent is waited for only after the first inner points, and what the finer level restricted too, but where the next
/// thing to do is to pass those points on.
#[test]
fn levels_wait_after_their_inner_points() {
    if !gpu_available() {
        return;
    }
    use link::What;
    use route::Did;
    let Some(mut b) = skew(2, Some(12)) else { return };
    let p = Z4cParams::default();
    b.step(0.2, &p, 0.1).unwrap();
    b.mail.did.clear();
    b.step(0.2, &p, 0.1).unwrap();
    let (mut patches, mut hidden, mut open) = (0, 0, 0);
    // the last inner points begun, and whether the next restricted points are needed at once
    let (mut inner, mut at_once) = (None, false);
    for did in &b.mail.did {
        match did {
            Did::Inner { level, stage } => (inner, at_once) = (Some((*level, *stage)), false),
            Did::ReadsRestricted => at_once = true,
            Did::Waited(tag) => {
                let l = tag.level as usize;
                match tag.what {
                    What::Patches => {
                        assert_eq!(inner, Some((l, 0)), "a wait for {tag}");
                        patches += 1;
                    }
                    What::Restriction if at_once => open += 1,
                    What::Restriction => {
                        assert_eq!(inner, Some((l - 1, 0)), "a wait for {tag}");
                        hidden += 1;
                    }
                    _ => {}
                }
            }
        }
    }
    println!("waits for the parents' states: {patches}, for restricted points: {hidden} behind inner points, {open} at once");
    assert!(patches > 0 && hidden > 0 && open > 0);
}

/// Whole boxes, neighbouring levels of layout W on different cards: no halos travel, so nothing but its own wait orders a copy.
fn by_level(blocks: &[cuts::Brick], _: &[f64]) -> Vec<usize> {
    blocks.iter().map(|b| (b.size()[0] == 25) as usize).collect()
}

/// C-a: each wait that is new, and what goes with it, left out changes values.
#[test]
fn what_is_left_out_between_levels_is_noticed() {
    if !cfg!(all(feature = "emulate", not(feature = "hip"))) {
        return;
    }
    use route::Room;
    use LeftOut::*;
    let mut good = two_chains(None);
    for _ in 0..2 {
        good.step(0.2, &Z4cParams::default(), 0.1);
    }
    let scattered = Options { pieces: Some(true), ..about(8, 2) };
    let whole = Options { assign: by_level, ..about(41, 0) };
    let cases = [(scattered, 3, [Nothing, RestrictedEarly, Mending, PatchesStay]), (whole, 2, [Nothing, ArrivalIn(Room::Before), ArrivalIn(Room::After), ArrivalIn(Room::Restricted)])];
    for (options, cards, left_out) in cases.into_iter().flat_map(|(o, k, l)| l.map(|l| (o, k, l))) {
        let mut out = two_chains(None);
        let Some(mut b) = blocked_tree(&out, cards, options) else { return };
        b.left_out = left_out;
        for _ in 0..2 {
            b.step(0.2, &Z4cParams::default(), 0.1).unwrap();
        }
        b.download_into(&mut out).unwrap();
        let (d, total) = trees_differ(&good, &out);
        println!("C-a {left_out:?}: {d} of {total} values differ");
        assert_eq!(d > 0, left_out != Nothing, "{left_out:?}");
    }
}
