//! `plan_multi_gpu.md`: S2, one uniform grid (GM1, GM2), S3, a refinement tree (GM3, GM4), and S4, boxes that move, merge
//! and are regridded (GM5–GM8), in blocks on several cards are
//! identical, in every bit, to one card and to the processor. (In emulation: `--features emulate`; on a machine with fewer cards the tests skip what they
//! cannot open.)

use super::cuts::Cuts;
use super::*;
use crate::z4c_tests::{em_grid, test_grid};
use crate::{gpu_available, GpuRefinedTree, GpuZ4c};
use numerical_relativity::mesh::refinement_tree::{FollowTarget, RefineCriterion, RefinedTree, RegridSettings};
use numerical_relativity::run::runner::RefinedStepper;
use numerical_relativity::spacetime::matter::{Matter, Maxwell};
use numerical_relativity::spacetime::z4c::Z4cParams;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::sync::Arc;

const N: usize = 33;
const H: f64 = 0.3;
const DT: f64 = 0.25 * H;
const EPS: f64 = 0.05;

fn differing(a: &[f64], b: &[f64]) -> usize {
    assert_eq!(a.len(), b.len());
    a.iter().zip(b).filter(|(x, y)| x.to_bits() != y.to_bits()).count()
}

/// The cards 0..k, if the machine has them.
fn open(k: usize) -> Option<Vec<Gpu>> {
    let cards = (0..k).map(Gpu::open).collect::<Result<Vec<_>, _>>();
    if let Err(e) = &cards {
        println!("skipped on {k} cards: {e}");
    }
    cards.ok()
}

/// The blocks along the curve; the same with the cards in reverse; and scattered (a fixed pseudo-random sequence).
const ASSIGNMENTS: [(&str, cuts::Assign); 3] = [("in order", cuts::along_curve), ("reversed", reversed), ("scattered", scattered)];

fn reversed(blocks: &[cuts::Brick], cards: usize) -> Vec<usize> {
    cuts::along_curve(blocks, cards).into_iter().map(|c| cards - 1 - c).collect()
}

fn scattered(blocks: &[cuts::Brick], cards: usize) -> Vec<usize> {
    let mut x = 12345u32;
    let mut next = || {
        x = x.wrapping_mul(1103515245).wrapping_add(12345);
        (x >> 16) as usize % cards
    };
    blocks.iter().map(|_| next()).collect()
}

/// The assignments that differ on `cards` cards.
fn assignments(cards: usize) -> &'static [(&'static str, cuts::Assign)] {
    &ASSIGNMENTS[..if cards == 1 { 1 } else { 3 }]
}

fn grids() -> [(&'static str, Z4cGrid); 3] {
    let mut newrad = test_grid(N, H);
    newrad.set_radpower(Some(4.0));
    [("vacuum, Sommerfeld", test_grid(N, H)), ("vacuum, NewRad", newrad), ("Einstein–Maxwell, NewRad", em_grid(N, H))]
}

/// `steps` steps of `g`, a tree of one level.
fn blocked(g: &Z4cGrid, cards: Vec<Gpu>, options: Options, steps: usize, left_out: LeftOut) -> Vec<f64> {
    let mut tree = RefinedTree::new(vec![vec![(g.clone(), [0.0; 3])]]).unwrap();
    let mut b = BlockedTree::new(&tree, cards, options).unwrap();
    b.left_out = left_out;
    for _ in 0..steps {
        b.step(DT, &Z4cParams::default(), EPS).unwrap();
    }
    b.download_into(&mut tree).unwrap();
    tree.levels[0][0].grid.raw().to_vec()
}

/// `g` in blocks of about each of `targets` points on each number of `cards`, every assignment, `steps` steps: 0 values
/// differ from `GpuZ4c` on one card and from the processor.
fn matches_one_card(name: &str, g: &Z4cGrid, targets: &[usize], cards: &[usize], steps: usize) {
    let p = Z4cParams::default();
    let mut one = GpuZ4c::for_grid(g, crate::Storage::Rk4).unwrap();
    one.set_radpower(g.radpower()).unwrap();
    let mut cpu = g.clone();
    for _ in 0..steps {
        one.step_rk4(DT, &p, EPS).unwrap();
        cpu.step_rk4(DT, &p, EPS);
    }
    let mut reference = vec![0.0; g.raw().len()];
    one.download_state(&mut reference).unwrap();
    assert!(reference.iter().all(|v| v.is_finite()), "{name}: the reference blew up");
    assert_eq!(differing(&reference, cpu.raw()), 0, "{name}: one card and the processor");
    assert!(differing(&reference, g.raw()) > reference.len() / 2, "{name}: the state must change");
    for &block_points in targets {
        let blocks = Cuts::new(N, block_points).blocks().len();
        for &k in cards {
            for &(order, assign) in assignments(k) {
                let Some(cards) = open(k) else { continue };
                let out = blocked(g, cards, Options { block_points: Some(block_points), assign }, steps, LeftOut::Nothing);
                let d = differing(&out, &reference);
                println!("GM1 {name}, {steps} steps: {blocks} blocks (about {block_points}), {k} cards, {order}: {d} of {} values differ", out.len());
                assert_eq!(d, 0);
            }
        }
    }
}

/// GM1: blocks on several cards are computationally equivalent to one card, for each kind of grid.
#[test]
fn blocks_on_several_cards_match_one_card() {
    if !gpu_available() {
        println!("GM1 skipped: no GPU device");
        return;
    }
    let [sommerfeld, newrad, maxwell] = grids();
    matches_one_card(sommerfeld.0, &sommerfeld.1, &[16], &[2], 2);
    matches_one_card(newrad.0, &newrad.1, &[11], &[3], 2);
    matches_one_card(maxwell.0, &maxwell.1, &[16], &[2], 2);
}

/// GM1, the whole matrix of the plan's pass mark: 20 steps, blocks of about 8, 11, 16 and 33 points, 1, 2 and 3 cards.
#[test]
#[ignore = "about 20 minutes of one processor thread in emulation; run it before a merge"]
fn blocks_on_several_cards_match_one_card_whole_matrix() {
    for (name, g) in grids() {
        matches_one_card(name, &g, &[8, 11, 16, 33], &[1, 2, 3], 20);
    }
}

/// GM2: the test can fail. A message left out of the exchange, a copy that does not wait for the kernels that fill the mail, and
/// a filling that does not wait for the last copy each change the result. (The two events only in emulation, whose
/// cards run as late as the events allow; on a real card a race may go unnoticed.)
#[test]
fn what_is_left_out_of_an_exchange_is_noticed() {
    if !gpu_available() {
        println!("GM2 skipped: no GPU device");
        return;
    }
    let g = test_grid(N, H);
    let options = Options { block_points: Some(16), ..Options::default() };
    let run = |left_out| Some(blocked(&g, open(2)?, options, 2, left_out));
    let Some(good) = run(LeftOut::Nothing) else { return };
    let emulated = cfg!(all(feature = "emulate", not(feature = "hip")));
    let left: &[LeftOut] = if emulated { &[LeftOut::Message, LeftOut::PackEvent, LeftOut::CopyEvent] } else { &[LeftOut::Message] };
    for &l in left {
        let bad = run(l).unwrap();
        let (d, nan) = (differing(&good, &bad), bad.iter().filter(|v| v.is_nan()).count());
        println!("GM2 without {l:?}: {d} of {} values differ, {nan} are NaN", bad.len());
        assert!(d > 0, "{l:?} was not noticed");
    }
}

/// Layout W of the plan: two chains as in GR4, wide enough to be cut (41 points, 2 × 25, 2 × 17), an asymmetric pulse,
/// NewRad outside; with `matter`, a field too.
fn two_chains(matter: Option<Arc<dyn Matter>>) -> RefinedTree {
    let p = [[-5.6, 0.0, 0.0], [5.6, 0.0, 0.0]];
    let mut layout = RefinedTree::puncture_layout_with(41, 25, 0.8, 3, 1, [0.0; 3], &p, matter.clone());
    for (g, _) in layout[2].iter_mut() {
        *g = match &matter {
            Some(m) => Z4cGrid::new_with_matter(17, 0.2, Z4cBoundary::Sommerfeld, m.clone()),
            None => Z4cGrid::new(17, 0.2, Z4cBoundary::Sommerfeld),
        };
    }
    let mut t = RefinedTree::new(layout).unwrap();
    t.levels[0][0].grid.set_radpower(Some(1.0));
    t.fill_from_adm(|x| {
        let r2 = |c: f64, z: f64| (x[0] - c) * (x[0] - c) + x[1] * x[1] + z * x[2] * x[2];
        let (a, b) = ((-r2(-5.6, 1.0)).exp(), (-r2(5.6, 0.5)).exp());
        ([1.0 + 0.01 * a, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0 + 0.05 * a + 0.03 * b, [0.02 * b, 0.01 * a, 0.0])
    });
    if matter.is_some() {
        t.fill_em(|x| {
            let g = 1e-2 * (-((x[0] - 4.6).powi(2) + x[1] * x[1] + x[2] * x[2]) / 8.0).exp();
            ([-x[1] * g, x[0] * g, 0.3 * g], [0.2 * x[2] * g, 0.1 * g, -0.5 * x[0] * g])
        });
    }
    t
}

/// The values of two trees of the same layout that differ, over every box and time history, and their number.
fn trees_differ(a: &RefinedTree, b: &RefinedTree) -> (usize, usize) {
    let (mut d, mut total) = (0, 0);
    assert_eq!(a.levels.len(), b.levels.len());
    for l in 0..a.levels.len() {
        assert_eq!(a.levels[l].len(), b.levels[l].len(), "level {l}: box counts");
        for (i, (x, y)) in a.levels[l].iter().zip(&b.levels[l]).enumerate() {
            assert_eq!((x.origin, x.parent), (y.origin, y.parent), "box ({l}, {i})");
            d += differing(x.grid.raw(), y.grid.raw());
            total += x.grid.raw().len();
            assert_eq!(a.older(l, i).is_some(), b.older(l, i).is_some(), "box ({l}, {i}): time history");
            if let (Some(x), Some(y)) = (a.older(l, i), b.older(l, i)) {
                d += differing(x, y);
                total += x.len();
            }
        }
    }
    (d, total)
}

/// The processor's tree after each of `steps` coarse steps, checked against one card.
fn reference(start: &dyn Fn() -> RefinedTree, steps: usize) -> Vec<RefinedTree> {
    let (mut cpu, mut mirror) = (start(), start());
    let mut one = GpuRefinedTree::new(&mirror).unwrap();
    let mut after = Vec::new();
    for _ in 0..steps {
        cpu.step(0.2, &Z4cParams::default(), 0.1);
        one.step(0.2, &Z4cParams::default(), 0.1).unwrap();
        one.download_into(&mut mirror).unwrap();
        assert_eq!(trees_differ(&cpu, &mirror).0, 0, "one card and the processor");
        let mut copy = start();
        for l in 0..cpu.levels.len() {
            for i in 0..cpu.levels[l].len() {
                copy.levels[l][i].grid.raw_mut().copy_from_slice(cpu.levels[l][i].grid.raw());
                copy.set_older(l, i, cpu.older(l, i).map(|o| o.to_vec()));
            }
        }
        after.push(copy);
    }
    after
}

/// `start` in blocks, compared with `after` at every step.
fn tree_matches(name: &str, start: &dyn Fn() -> RefinedTree, after: &[RefinedTree], k: usize, (order, assign): (&str, cuts::Assign), block_points: usize) {
    let Some(cards) = open(k) else { return };
    let mut mirror = start();
    let mut b = BlockedTree::new(&mirror, cards, Options { block_points: Some(block_points), assign }).unwrap();
    let mut total = 0;
    for (step, expected) in after.iter().enumerate() {
        b.step(0.2, &Z4cParams::default(), 0.1).unwrap();
        b.download_into(&mut mirror).unwrap();
        let (d, n) = trees_differ(expected, &mirror);
        assert_eq!(d, 0, "{name}, {k} cards, {order}, blocks of about {block_points}, step {step}: {d} of {n} values differ");
        total += n;
    }
    println!("GM3 {name}: {k} cards, {order}, blocks of about {block_points}: 0 of {total} values differ over {} steps", after.len());
}

/// GM3 (S3-a): a refinement tree with fixed boxes, in blocks, is computationally equivalent to one card's and to the
/// processor's after every step, time histories included.
#[test]
fn a_tree_in_blocks_matches_one_card() {
    if !gpu_available() {
        println!("GM3 skipped: no GPU device");
        return;
    }
    let vacuum = || two_chains(None);
    let after = reference(&vacuum, 2);
    tree_matches("vacuum", &vacuum, &after, 2, ASSIGNMENTS[0], 8);
    tree_matches("vacuum", &vacuum, &after, 3, ASSIGNMENTS[2], 8);
    let light = || two_chains(Some(Arc::new(Maxwell)));
    tree_matches("Maxwell", &light, &reference(&light, 1), 2, ASSIGNMENTS[2], 8);
}

/// GM3, the whole matrix (S3-b): 16 steps, 1 to 4 cards, two block sizes, every assignment.
#[test]
#[ignore = "about 20 minutes of one processor thread in emulation; run it before a merge"]
fn a_tree_in_blocks_matches_one_card_whole_matrix() {
    let start = || two_chains(None);
    let after = reference(&start, 16);
    for block_points in [8, 12] {
        for k in 1..=4 {
            for &a in assignments(k) {
                tree_matches("vacuum", &start, &after, k, a, block_points);
            }
        }
    }
}

/// GM4 (S3-c): each thing left out or done in the wrong order changes values.
#[test]
fn what_is_wrong_between_levels_is_noticed() {
    if !gpu_available() {
        println!("GM4 skipped: no GPU device");
        return;
    }
    let mut good = two_chains(None);
    for _ in 0..2 {
        good.step(0.2, &Z4cParams::default(), 0.1);
    }
    use LeftOut::*;
    for left_out in [Nothing, Halos(0), Halos(1), Halos(2), PatchAfter, PatchesExchanged, EarlyRestriction] {
        let Some(cards) = open(2) else { return };
        let mut out = two_chains(None);
        let mut b = BlockedTree::new(&out, cards, Options { block_points: Some(8), ..Options::default() }).unwrap();
        b.left_out = left_out;
        for _ in 0..2 {
            b.step(0.2, &Z4cParams::default(), 0.1).unwrap();
        }
        b.download_into(&mut out).unwrap();
        let (d, total) = trees_differ(&good, &out);
        let nan = out.levels.iter().flatten().flat_map(|n| n.grid.raw()).filter(|v| v.is_nan()).count();
        println!("GM4 {left_out:?}: {d} of {total} values differ, {nan} are NaN");
        assert_eq!(d > 0, left_out != Nothing, "{left_out:?}");
    }
}

fn small_pulse(x: [f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) {
    let r2 = |c: f64, z: f64| (x[0] - c) * (x[0] - c) + x[1] * x[1] + z * x[2] * x[2];
    let (a, b) = ((-r2(-4.8, 1.0)).exp(), (-r2(4.8, 0.5)).exp());
    ([1.0 + 0.01 * a, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0 + 0.05 * a + 0.03 * b, [0.02 * b, 0.0, 0.0])
}

/// GR4's two chains (29 points, 2 × 17, 2 × 9), centred at ±x.
fn small_chains(x: f64) -> RefinedTree {
    let p = [[-x, 0.0, 0.0], [x, 0.0, 0.0]];
    let mut layout = RefinedTree::puncture_layout(29, 17, 0.8, 3, 1, [0.0; 3], &p);
    for (g, _) in layout[2].iter_mut() {
        *g = Z4cGrid::new(9, 0.2, Z4cBoundary::Sommerfeld);
    }
    let mut t = RefinedTree::new(layout).unwrap();
    t.levels[0][0].grid.set_radpower(Some(1.0));
    t.fill_from_adm(small_pulse);
    t
}

const SMALL: Options = Options { block_points: Some(8), assign: scattered };

fn boxes(t: &RefinedTree) -> usize {
    t.levels.iter().map(|l| l.len()).sum()
}

/// What happened in [`follows`]: follows on the cards, follows through the processor, whole-state transfers of the follows.
#[derive(Debug, Default, PartialEq)]
struct Followed {
    on_cards: usize,
    with_merges: usize,
    transfers: (usize, usize),
}

/// `steps` steps of two chains from ±x, their boxes following `points(step)`: blocks on k cards, one card and the
/// processor, equal after every step.
fn follows(name: &str, x: f64, k: usize, steps: usize, points: impl Fn(usize) -> [[f64; 3]; 2]) -> Option<Followed> {
    let (cards, p) = (open(k)?, Z4cParams::default());
    let (mut cpu, mut mirror, mut mirror_one) = (small_chains(x), small_chains(x), small_chains(x));
    let mut b = BlockedTree::new(&mirror, cards, SMALL).unwrap();
    let mut one = GpuRefinedTree::new(&mirror_one).unwrap();
    let mut seen = Followed::default();
    for step in 0..steps {
        cpu.step(0.2, &p, 0.1);
        one.step(0.2, &p, 0.1).unwrap();
        b.step(0.2, &p, 0.1).unwrap();
        let pts = points(step);
        let target = FollowTarget::Punctures(&pts);
        if cpu.needs_follow_to(1, target) {
            match cpu.plan_follow(1, target) {
                Some(_) => seen.on_cards += 1,
                None => seen.with_merges += 1,
            }
            cpu.follow(1, &pts).unwrap();
            one.follow(&mut mirror_one, 1, target).unwrap();
            let t0 = b.full_transfers();
            assert!(b.follow(&mut mirror, 1, target).unwrap());
            let t1 = b.full_transfers();
            seen.transfers = (seen.transfers.0 + t1.0 - t0.0, seen.transfers.1 + t1.1 - t0.1);
        }
        b.download_into(&mut mirror).unwrap();
        one.download_into(&mut mirror_one).unwrap();
        let (d, n) = trees_differ(&cpu, &mirror);
        assert_eq!((d, trees_differ(&cpu, &mirror_one).0), (0, 0), "{name}, {k} cards, step {step}: of {n} values, blocks and one card");
    }
    println!("{name}: {k} cards, {seen:?}, {} boxes at the end: 0 values differ over {steps} steps", boxes(&cpu));
    Some(seen)
}

/// The points of GR6: along x toward each other, 0.1 per step, from ±x.
fn approach(x: f64) -> impl Fn(usize) -> [[f64; 3]; 2] {
    move |step| {
        let x = (0..=step).fold(x, |x, _| x - 0.1);
        [[-x, 0.0, 0.0], [x, 0.0, 0.0]]
    }
}

/// GM5 (S4-a): boxes that move on the cards, then merge.
#[test]
fn moving_and_merging_boxes_match_one_card() {
    if !gpu_available() {
        println!("GM5 skipped: no GPU device");
        return;
    }
    if let Some(f) = follows("GM5", 4.0, 2, 6, approach(4.0)) {
        assert!(f.on_cards >= 1 && f.with_merges == 1 && f.transfers == (1, 1), "{f:?}");
    }
}

/// GM6 (S4-b): GR5's wandering chains and GR6's merging ones, whole, on 2 and 3 cards.
#[test]
#[ignore = "about 10 minutes of one processor thread in emulation; run it before a merge"]
fn moving_and_merging_boxes_match_one_card_whole_matrix() {
    let wander = |step: usize| {
        let t = (step + 1) as f64;
        let a = [-4.4 - 0.4 * (0.3 * t).sin(), 1.6 * (0.3 * t).sin(), 0.8 * (0.25 * t).sin()];
        [a, [-a[0], -a[1], -a[2]]]
    };
    for k in [2, 3] {
        if let Some(f) = follows("GM6 (GR5)", 4.8, k, 40, wander) {
            assert!(f.on_cards >= 10 && f.with_merges == 0 && f.transfers == (0, 0), "{f:?}");
        }
        if let Some(f) = follows("GM6 (GR6)", 4.8, k, 48, approach(4.8)) {
            assert!(f.on_cards >= 10 && f.with_merges == 2 && f.transfers == (2, 2), "{f:?}");
        }
    }
}

/// GM7 (S4-b): adaptive refinement, as GR7: boxes appear, move, split and merge round moving tags.
#[test]
#[ignore = "about 10 minutes of one processor thread in emulation; run it before a merge"]
fn regridding_matches_one_card_whole_matrix() {
    let p = Z4cParams::default();
    let start = || {
        let level = |n, h| vec![(Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), [0.0; 3])];
        let mut t = RefinedTree::new(vec![level(33, 0.8), level(17, 0.4), level(17, 0.2)]).unwrap();
        t.levels[0][0].grid.set_radpower(Some(1.0));
        t.fill_from_adm(small_pulse);
        t
    };
    let s = RegridSettings { from: 1, criterion: RefineCriterion::LapseGradient, threshold: 0.004, buffer: 1, ..Default::default() };
    for k in [2, 3] {
        let Some(cards) = open(k) else { return };
        let (mut cpu, mut mirror, mut mirror_one) = (start(), start(), start());
        let mut b = BlockedTree::new(&mirror, cards, SMALL).unwrap();
        let mut one = GpuRefinedTree::new(&mirror_one).unwrap();
        let (mut regrids, mut changed) = (0, 0);
        for step in 0..32 {
            cpu.step(0.2, &p, 0.1);
            one.step(0.2, &p, 0.1).unwrap();
            b.step(0.2, &p, 0.1).unwrap();
            if step % 2 == 1 {
                let x = 4.0 - 0.15 * step as f64;
                let tags = [[-x, 0.3, 0.1], [x, -0.2, 0.0]];
                let tagger = |_l: usize, x: [f64; 3], _h: f64| tags.iter().any(|q| (0..3).all(|a| (x[a] - q[a]).abs() < 0.7));
                let mut regrid = |r: &mut RefinedTree| r.regrid(&s, Some(&tagger));
                let expected = regrid(&mut cpu).unwrap();
                assert_eq!(RefinedStepper::regrid(&mut one, &mut mirror_one, &mut regrid).unwrap(), expected);
                assert_eq!(RefinedStepper::regrid(&mut b, &mut mirror, &mut regrid).unwrap(), expected);
                regrids += 1;
                changed += expected.changed as usize;
            }
            b.download_into(&mut mirror).unwrap();
            one.download_into(&mut mirror_one).unwrap();
            let (d, n) = trees_differ(&cpu, &mirror);
            assert_eq!((d, trees_differ(&cpu, &mirror_one).0), (0, 0), "GM7, {k} cards, step {step}: of {n} values, blocks and one card");
        }
        assert!(regrids == 16 && changed >= 5, "{changed} of {regrids} regrids changed the boxes");
        println!("GM7: {k} cards, {regrids} regrids ({changed} changed the boxes): 0 values differ over 32 steps");
    }
}

/// GM8 (S4-c): after a move, a new layer left out and a time history kept change values.
#[test]
fn what_is_wrong_in_a_move_is_noticed() {
    if !gpu_available() {
        println!("GM8 skipped: no GPU device");
        return;
    }
    let p = Z4cParams::default();
    // one step for a time history, a move of every box in y, one step
    let pts = [[-4.8, 0.9, 0.0], [4.8, -0.9, 0.0]];
    let mut good = small_chains(4.8);
    good.step(0.2, &p, 0.1);
    good.follow(1, &pts).unwrap();
    good.step(0.2, &p, 0.1);
    for left_out in [LeftOut::Nothing, LeftOut::NewLayer, LeftOut::KeptHistory] {
        let Some(cards) = open(2) else { return };
        let mut out = small_chains(4.8);
        let mut b = BlockedTree::new(&out, cards, SMALL).unwrap();
        b.left_out = left_out;
        b.step(0.2, &p, 0.1).unwrap();
        assert!(b.follow(&mut out, 1, FollowTarget::Punctures(&pts)).unwrap());
        b.step(0.2, &p, 0.1).unwrap();
        b.download_into(&mut out).unwrap();
        let (d, total) = trees_differ(&good, &out);
        println!("GM8 {left_out:?}: {d} of {total} values differ");
        assert_eq!(d > 0, left_out != LeftOut::Nothing, "{left_out:?}");
    }
}
