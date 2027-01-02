//! `plan_multi_gpu.md`: S2, one uniform grid (GM1, GM2), S3, a refinement tree (GM3, GM4), and S4, boxes that move, merge
//! and are regridded (GM5–GM8), in blocks on several cards are
//! identical, in every bit, to one card and to the processor. (In emulation: `--features emulate`; on a machine with fewer cards the tests skip what they
//! cannot open.)

mod between;
mod damping;
mod dissipation_weight;
mod join_edges;
mod join_order;
mod outer_edge;
mod step_list;

use super::cuts::Cuts;
use super::*;
use crate::z4c_tests::{em_grid, test_grid};
use crate::{gpu_available, GpuRefinedTree, GpuZ4c};
use roemer_core::mesh::refinement_tree::{FollowTarget, RefineCriterion, RefinedTree, RegridSettings};
use roemer_core::run::runner::RefinedStepper;
use roemer_core::spacetime::matter::{Matter, Maxwell};
use roemer_core::spacetime::z4c::Z4cParams;
use roemer_core::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::sync::Arc;

const N: usize = 33;
const H: f64 = 0.3;
const DT: f64 = 0.25 * H;
const EPS: f64 = 0.05;

pub(super) fn differing(a: &[f64], b: &[f64]) -> usize {
    assert_eq!(a.len(), b.len());
    a.iter().zip(b).filter(|(x, y)| x.to_bits() != y.to_bits()).count()
}

/// The cards 0..k, if the machine has them.
pub(crate) fn open(k: usize) -> Option<Vec<Gpu>> {
    let cards = (0..k).map(Gpu::open).collect::<Result<Vec<_>, _>>();
    if let Err(e) = &cards {
        println!("skipped on {k} cards: {e}");
    }
    cards.ok()
}

/// The cards 0..k, if the machine has them; within [`pair::tests::on_two`], the last ones behind the link to the second computer.
pub(super) fn open_on_both(k: usize) -> Option<(Vec<Gpu>, Option<link::Link>)> {
    let (here, socket) = pair::tests::share(k);
    let cards = open(here)?;
    let link = socket.map(|socket| {
        let link = link::Link::new(socket, cards[0].ctx.clone(), link::Patience::default()).unwrap();
        pair::greet(&link).unwrap();
        link
    });
    Some((cards, link))
}

/// `r` on cards 0..k, if the machine has them, some of them perhaps on the second computer.
fn blocked_tree(r: &RefinedTree, k: usize, options: Options) -> Option<BlockedTree> {
    let (cards, link) = open_on_both(k)?;
    Some(BlockedTree::on(r, cards, options, Some(saved(k)), link).unwrap())
}

/// The saved set for k cards, whatever computer they are in: tests of values need no measurement.
pub(super) fn saved(k: usize) -> machine::Layer {
    saved_for(22, k)
}

/// The same for `nf` fields.
pub(super) fn saved_for(nf: usize, k: usize) -> machine::Layer {
    use roemer_core::run::machine::Between;
    let mut set = machine::Machine::of_saved(nf, k).as_set();
    set.links = vec![(Between::Computers, [Some(100.0), Some(0.3)]), (Between::Cards, [Some(40.0), Some(15.0)])];
    machine::Layer::new("a saved set", set)
}

/// The blocks along the curve; the same with the cards in reverse; and scattered (a fixed pseudo-random sequence).
pub(super) const ASSIGNMENTS: [(&str, cuts::Assign); 3] = [("in order", cuts::along_curve), ("reversed", reversed), ("scattered", scattered)];

fn reversed(blocks: &[cuts::Brick], speeds: &[f64]) -> Vec<usize> {
    cuts::along_curve(blocks, speeds).into_iter().map(|c| speeds.len() - 1 - c).collect()
}

fn scattered(blocks: &[cuts::Brick], speeds: &[f64]) -> Vec<usize> {
    let mut x = 12345u32;
    let mut next = || {
        x = x.wrapping_mul(1103515245).wrapping_add(12345);
        (x >> 16) as usize % speeds.len()
    };
    blocks.iter().map(|_| next()).collect()
}

/// The assignments that differ on `cards` cards.
pub(super) fn assignments(cards: usize) -> &'static [(&'static str, cuts::Assign)] {
    &ASSIGNMENTS[..if cards == 1 { 1 } else { 3 }]
}

fn grids() -> [(&'static str, Z4cGrid); 3] {
    let mut newrad = test_grid(N, H);
    newrad.set_radpower(Some(4.0));
    [("vacuum, Sommerfeld", test_grid(N, H)), ("vacuum, NewRad", newrad), ("Einstein–Maxwell, NewRad", em_grid(N, H))]
}

/// `steps` steps of `g`, a tree of one level.
fn blocked(g: &Z4cGrid, k: usize, options: Options, steps: usize, left_out: LeftOut) -> Option<Vec<f64>> {
    let mut tree = RefinedTree::new(vec![vec![(g.clone(), [0.0; 3])]]).unwrap();
    let mut b = blocked_tree(&tree, k, options)?;
    b.left_out = left_out;
    for _ in 0..steps {
        b.step(DT, &Z4cParams::default(), EPS).unwrap();
    }
    b.download_into(&mut tree).unwrap();
    Some(tree.levels[0][0].grid.raw().to_vec())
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
                let Some(out) = blocked(g, k, Options { block_points: Some(block_points), assign, ..Options::default() }, steps, LeftOut::Nothing) else { continue };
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
pub(super) fn blocks_on_several_cards_match_one_card_whole_matrix() {
    for (name, g) in grids() {
        matches_one_card(name, &g, &[8, 11, 16, 33], &[1, 2, 3], 20);
    }
}

/// GM2: the test can fail. A message left out of the exchange, a copy that does not wait for the kernels that fill the mail, and
/// a filling that does not wait for the last copy each change the result. What needs the mail computed before it is there does so too. (The events only in emulation, whose
/// cards run as late as the events allow; on a real card a race may go unnoticed.)
#[test]
fn what_is_left_out_of_an_exchange_is_noticed() {
    if !gpu_available() {
        println!("GM2 skipped: no GPU device");
        return;
    }
    let g = test_grid(N, H);
    let options = Options { block_points: Some(16), ..Options::default() };
    let run = |left_out| blocked(&g, 2, options, 2, left_out);
    let Some(good) = run(LeftOut::Nothing) else { return };
    let emulated = cfg!(all(feature = "emulate", not(feature = "hip")));
    let left: &[LeftOut] = if emulated { &[LeftOut::Message, LeftOut::PackEvent, LeftOut::CopyEvent, LeftOut::Arrival] } else { &[LeftOut::Message] };
    for &l in left {
        let bad = run(l).unwrap();
        let (d, nan) = (differing(&good, &bad), bad.iter().filter(|v| v.is_nan()).count());
        println!("GM2 without {l:?}: {d} of {} values differ, {nan} are NaN", bad.len());
        assert!(d > 0, "{l:?} was not noticed");
    }
    // a copy into mail that is still being unpacked: only where a card's copies run ahead of its kernels
    if emulated {
        let noticed = (1..=20).find(|&seed| {
            in_order(Some(seed));
            differing(&good, &run(LeftOut::MailInUse).unwrap()) > 0
        });
        in_order(None);
        println!("GM2 without MailInUse: noticed in random order {noticed:?}");
        assert!(noticed.is_some());
    }
}

/// Layout W of the plan: two chains as in GR4, wide enough to be cut (41 points, 2 × 25, 2 × 17), an asymmetric pulse,
/// NewRad outside; with `matter`, a field too.
pub(super) fn two_chains(matter: Option<Arc<dyn Matter>>) -> RefinedTree {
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
    if t.levels[0][0].grid.has_maxwell() {
        t.fill_em(|x| {
            let g = 1e-2 * (-((x[0] - 4.6).powi(2) + x[1] * x[1] + x[2] * x[2]) / 8.0).exp();
            ([-x[1] * g, x[0] * g, 0.3 * g], [0.2 * x[2] * g, 0.1 * g, -0.5 * x[0] * g])
        });
    }
    t
}

/// For the planner's tests.
pub(super) fn a_tree() -> RefinedTree {
    two_chains(None)
}

/// The values of two trees of the same layout that differ, over every box and time history, and their number.
pub(super) fn trees_differ(a: &RefinedTree, b: &RefinedTree) -> (usize, usize) {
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

/// Blocks of about `points`, with assignment `a` of [`ASSIGNMENTS`].
fn about(points: usize, a: usize) -> Options {
    Options { block_points: Some(points), assign: ASSIGNMENTS[a].1, ..Options::default() }
}

/// `start` in blocks, compared with `after` at every step.
fn tree_matches(name: &str, start: &dyn Fn() -> RefinedTree, after: &[RefinedTree], k: usize, options: Options, how: &str) {
    let mut mirror = start();
    let Some(mut b) = blocked_tree(&mirror, k, options) else { return };
    let mut total = 0;
    for (step, expected) in after.iter().enumerate() {
        b.step(0.2, &Z4cParams::default(), 0.1).unwrap();
        b.download_into(&mut mirror).unwrap();
        let (d, n) = trees_differ(expected, &mirror);
        assert_eq!(d, 0, "{name}, {k} cards, {how}, step {step}: {d} of {n} values differ");
        total += n;
    }
    println!("GM3 {name}: {k} cards, {how}: 0 of {total} values differ over {} steps", after.len());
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
    tree_matches("vacuum", &vacuum, &after, 2, about(8, 0), "blocks of about 8, in order");
    tree_matches("vacuum", &vacuum, &after, 3, about(8, 2), "blocks of about 8, scattered");
    tree_matches("vacuum", &vacuum, &after, 2, Options::default(), "the chosen cuts");
    tree_matches("vacuum", &vacuum, &after, 3, Options::default(), "the chosen cuts");
    let light = || two_chains(Some(Arc::new(Maxwell)));
    tree_matches("Maxwell", &light, &reference(&light, 1), 2, about(8, 2), "blocks of about 8, scattered");
}

/// GM3, the whole matrix (S3-b): 16 steps, 1 to 4 cards, two block sizes, every assignment.
#[test]
#[ignore = "about 20 minutes of one processor thread in emulation; run it before a merge"]
pub(super) fn a_tree_in_blocks_matches_one_card_whole_matrix() {
    let start = || two_chains(None);
    let after = reference(&start, 16);
    for block_points in [8, 12] {
        for k in 1..=4 {
            for (a, (order, _)) in assignments(k).iter().enumerate() {
                tree_matches("vacuum", &start, &after, k, about(block_points, a), &format!("blocks of about {block_points}, {order}"));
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
    for left_out in [Nothing, PatchesExchanged] {
        let mut out = two_chains(None);
        let Some(mut b) = blocked_tree(&out, 2, about(8, 0)) else { return };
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

const SMALL: Options = Options { block_points: Some(8), assign: scattered, pieces: None, equations: None };

/// Cards, and whether blocks are computed in pieces, for the whole matrices.
const PIECES: [(usize, Option<bool>); 4] = [(2, Some(true)), (3, Some(true)), (3, Some(false)), (4, None)];

/// The emulated cards of this thread run as late as their events allow, or in the random order of `seed`. (On real cards:
/// nothing.)
pub(super) fn in_order(seed: Option<u64>) {
    #[cfg(all(feature = "emulate", not(feature = "hip")))]
    crate::device::run_ahead(seed);
    let _ = seed;
}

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
fn follows(name: &str, x: f64, k: usize, options: Options, steps: usize, points: impl Fn(usize) -> [[f64; 3]; 2]) -> Option<Followed> {
    let p = Z4cParams::default();
    let (mut cpu, mut mirror, mut mirror_one) = (small_chains(x), small_chains(x), small_chains(x));
    let mut b = blocked_tree(&mirror, k, options)?;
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

/// For N-a (`pair::tests`): a grid with a field and fall-off outside, a tree with a field, and a move with a merge, on k cards.
pub(super) fn one_grid_short(k: usize) {
    let [_, _, maxwell] = grids();
    matches_one_card(maxwell.0, &maxwell.1, &[16], &[k], 1);
}

pub(super) fn a_tree_short(k: usize) {
    let light = || two_chains(Some(Arc::new(Maxwell)));
    let after = reference(&light, 2);
    tree_matches("Maxwell", &light, &after, k, Options { pieces: Some(true), ..about(12, 0) }, "blocks of about 12, in pieces");
    tree_matches("Maxwell", &light, &after, k, Options { pieces: Some(false), ..about(12, 2) }, "blocks of about 12, whole, scattered");
}

pub(super) fn a_move_and_a_merge(k: usize) {
    let f = follows("a move and a merge", 4.0, k, SMALL, 6, approach(4.0)).unwrap();
    assert!(f.on_cards >= 1 && f.with_merges == 1, "{f:?}");
}

/// For N-b: a grid whose cards do not wait for what arrived differs.
pub(super) fn without_the_upload() {
    let g = test_grid(N, H);
    let options = Options { block_points: Some(16), ..Options::default() };
    let run = |left_out| blocked(&g, 2, options, 2, left_out).unwrap();
    let good = run(LeftOut::Nothing);
    for left_out in [LeftOut::Arrival, LeftOut::PackEvent] {
        let d = differing(&good, &run(left_out));
        println!("N-b without {left_out:?}: {d} of {} values differ", good.len());
        assert!(d > 0, "{left_out:?} was not noticed");
    }
}

/// GM5 (S4-a): boxes that move on the cards, then merge.
#[test]
fn moving_and_merging_boxes_match_one_card() {
    if !gpu_available() {
        println!("GM5 skipped: no GPU device");
        return;
    }
    if let Some(f) = follows("GM5", 4.0, 2, SMALL, 6, approach(4.0)) {
        assert!(f.on_cards >= 1 && f.with_merges == 1 && f.transfers == (1, 1), "{f:?}");
    }
}

/// GM6 (S4-b): GR5's wandering chains and GR6's merging ones, whole, on 2 and 3 cards.
#[test]
#[ignore = "about 10 minutes of one processor thread in emulation; run it before a merge"]
pub(super) fn moving_and_merging_boxes_match_one_card_whole_matrix() {
    let wander = |step: usize| {
        let t = (step + 1) as f64;
        let a = [-4.4 - 0.4 * (0.3 * t).sin(), 1.6 * (0.3 * t).sin(), 0.8 * (0.25 * t).sin()];
        [a, [-a[0], -a[1], -a[2]]]
    };
    for (k, pieces) in PIECES {
        in_order((pieces == Some(true)).then_some(k as u64));
        if let Some(f) = follows("GM6 (GR5)", 4.8, k, Options { pieces, ..SMALL }, 40, wander) {
            assert!(f.on_cards >= 10 && f.with_merges == 0 && f.transfers == (0, 0), "{f:?}");
        }
        if let Some(f) = follows("GM6 (GR6)", 4.8, k, Options { pieces, ..SMALL }, 48, approach(4.8)) {
            assert!(f.on_cards >= 10 && f.with_merges == 2 && f.transfers == (2, 2), "{f:?}");
        }
    }
}

/// The numbers of cards for the tests on one to four: all, or the one in `NR_ON_CARDS`, so that several processes can share the work (each
/// compiles its kernels anew).
pub(crate) fn one_to_four() -> std::ops::RangeInclusive<usize> {
    std::env::var("NR_ON_CARDS").ok().map_or(1..=4, |k| k.parse().map(|k| k..=k).expect("NR_ON_CARDS: a number of cards"))
}

/// W1 of `benchmarks/runs/several_cards/PLAN.md`: two chains whose boxes move and merge, on 1, 2, 3 and 4 cards, with small blocks and
/// with the chosen cuts.
#[test]
#[ignore = "for a computer with four cards; in emulation some minutes"]
fn boxes_of_black_holes_on_one_to_four_cards() {
    for k in one_to_four() {
        for (options, how) in [(SMALL, "small blocks"), (Options { pieces: Some(true), ..SMALL }, "small blocks in pieces"), (Options::default(), "the chosen cuts")] {
            if let Some(f) = follows(&format!("W1, {how}"), 4.0, k, options, 6, approach(4.0)) {
                assert!(f.on_cards >= 1 && f.with_merges == 1, "{f:?}");
            }
        }
    }
}

/// GM7 (S4-b): adaptive refinement, as GR7: boxes appear, move, split and merge round moving tags.
#[test]
#[ignore = "about 10 minutes of one processor thread in emulation; run it before a merge"]
pub(super) fn regridding_matches_one_card_whole_matrix() {
    let p = Z4cParams::default();
    let start = || {
        let level = |n, h| vec![(Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), [0.0; 3])];
        let mut t = RefinedTree::new(vec![level(33, 0.8), level(17, 0.4), level(17, 0.2)]).unwrap();
        t.levels[0][0].grid.set_radpower(Some(1.0));
        t.fill_from_adm(small_pulse);
        t
    };
    let s = RegridSettings { from: 1, criterion: RefineCriterion::LapseGradient, threshold: 0.004, buffer: 1, ..Default::default() };
    for (k, pieces) in PIECES {
        in_order((pieces == Some(true)).then_some(k as u64));
        let (mut cpu, mut mirror, mut mirror_one) = (start(), start(), start());
        let Some(mut b) = blocked_tree(&mirror, k, Options { pieces, ..SMALL }) else { return };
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
        println!("GM7: {k} cards, pieces {pieces:?}, {regrids} regrids ({changed} changed the boxes): 0 values differ over 32 steps");
    }
}

/// GM8 (S4-c, S6-a): after a move, a new layer or a brick of kept points left out and a time history kept change values.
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
    for left_out in [LeftOut::Nothing, LeftOut::NewLayer, LeftOut::Brick, LeftOut::KeptHistory] {
        let mut out = small_chains(4.8);
        let Some(mut b) = blocked_tree(&out, 2, SMALL) else { return };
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

/// GM9 (S7-a): blocks computed in pieces while the mail travels, or whole, are computationally equivalent to one card's
/// tree, in whatever order the cards' streams run.
#[test]
fn pieces_in_any_order_match_one_card() {
    if !gpu_available() {
        println!("GM9 skipped: no GPU device");
        return;
    }
    let start = || two_chains(None);
    let after = reference(&start, 1);
    for (k, pieces, seed) in [(2, Some(true), None), (3, Some(true), Some(1)), (3, Some(false), Some(2)), (4, Some(true), Some(3))] {
        in_order(seed);
        tree_matches("vacuum", &start, &after, k, Options { pieces, ..about(12, 0) }, &format!("blocks of about 12, pieces {pieces:?}, order {seed:?}"));
    }
    in_order(None);
}

/// GM9, the whole matrix: 20 random orders and the latest one.
#[test]
#[ignore = "about 15 minutes of one processor thread in emulation; run it before a merge"]
pub(super) fn pieces_in_any_order_match_one_card_whole_matrix() {
    if !gpu_available() {
        println!("GM9 skipped: no GPU device");
        return;
    }
    let start = || two_chains(None);
    let after = reference(&start, 2);
    let [_, newrad, _] = grids();
    let whole = blocked(&newrad.1, 1, Options::default(), 2, LeftOut::Nothing).unwrap();
    for seed in 0..=20 {
        in_order((seed > 0).then_some(seed));
        let k = 2 + seed as usize % 3;
        for (options, how) in [(Options { pieces: Some(true), ..about(8, seed as usize % 3) }, "about 8"), (Options { pieces: Some(true), ..Options::default() }, "chosen"), (Options { pieces: Some(false), ..about(12, 0) }, "about 12, whole")] {
            tree_matches("vacuum", &start, &after, k, options, &format!("{how}, order {seed}"));
            // (None: there are fewer cards, which has been printed)
            if let Some(grid) = blocked(&newrad.1, k, options, 2, LeftOut::Nothing) {
                assert_eq!(differing(&grid, &whole), 0, "GM9 one grid, {k} cards, {how}, order {seed}");
            }
        }
        if let Some(f) = follows("GM9", 4.0, k, Options { pieces: Some(true), ..SMALL }, 6, approach(4.0)) {
            assert!(f.on_cards >= 1 && f.with_merges == 1, "{f:?}");
        }
    }
    in_order(None);
}

/// S7-d: cards of unequal speed get unequal shares, and the values do not change.
#[test]
fn unequal_cards_match_one_card() {
    if !gpu_available() {
        println!("S7-d skipped: no GPU device");
        return;
    }
    let mut good = two_chains(None);
    good.step(0.2, &Z4cParams::default(), 0.1);
    let Some(cards) = open(3) else { return };
    let mut out = two_chains(None);
    let mut b = BlockedTree::on(&out, cards, about(8, 0), Some(machine::Layer::new("a test", machine::Machine::of_speeds(&[0.5, 1.0, 0.5]).as_set())), None).unwrap();
    println!("{}", b.describe());
    let points = |c| b.levels[0].plan.spots.iter().filter(|s| s.card == c).map(|s| s.own.points()).sum::<usize>();
    assert!(points(1) > 3 * points(0) / 2 && points(1) > 3 * points(2) / 2);
    b.step(0.2, &Z4cParams::default(), 0.1).unwrap();
    b.download_into(&mut out).unwrap();
    assert_eq!(trees_differ(&good, &out).0, 0);
}

/// A run says how its copies travel, also when the driver refuses direct ones; and a timed step copies what the plan says, with the same values.
#[test]
fn copies_are_named_and_counted() {
    assert_eq!([None, Some("host"), Some("refused")].map(|v| Copies::of(v).unwrap()), [Copies::Direct, Copies::Host, Copies::Refused]);
    assert!(Copies::of(Some("quick")).is_err());
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let Some(cards) = open(2) else { return };
    let (p, mut good) = (Z4cParams::default(), two_chains(None));
    let mut b = BlockedTree::on(&good, cards, SMALL, Some(saved(2)), None).unwrap();
    let said = b.describe();
    assert_eq!(said.lines().filter(|l| l.contains("cards 0 and 1 copy directly") || l.contains("copies between cards 0 and 1 go through")).count(), 1, "{said}");
    let copying = b.copying(|b| b.step(0.2, &p, 0.1).map_err(|e| e.to_string())).unwrap();
    // (the first step has no state before it to send)
    let again = b.copying(|b| b.step(0.2, &p, 0.1).map_err(|e| e.to_string())).unwrap();
    let planned: u64 = b.loads().unwrap().iter().flatten().map(|l| l.halo_bytes + l.parent_bytes).sum();
    println!("{copying:?}, {again:?}, planned {planned} bytes");
    assert!(copying.seconds > 0.0 && copying.messages > 0 && again.bytes == planned);
    let mut out = two_chains(None);
    b.download_into(&mut out).unwrap();
    (0..2).for_each(|_| good.step(0.2, &p, 0.1));
    assert_eq!(trees_differ(&good, &out).0, 0);
}

/// Cards that may not copy directly say why.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
fn refused_copies_are_said() {
    let said = |how| {
        let cards = open(3).unwrap().into_iter().map(|g| Card::new(g, &crate::default_z4c_source()).unwrap()).collect();
        Card::ways(&Card::together(0, cards, how))
    };
    assert_eq!(said(Copies::Direct), [(0, 1), (0, 2), (1, 2)].map(|(a, b)| format!("cards {a} and {b} copy directly to each other")));
    for (how, why) in [(Copies::Host, "ROEMER_CARD_COPIES"), (Copies::Refused, "refused")] {
        assert!(said(how).len() == 3 && said(how).iter().all(|l| l.contains("through the processor's memory") && l.contains(why)));
    }
}

/// S7-c: pieces cover what a block computes once, and an inner piece reads nothing of another card.
#[test]
fn inner_pieces_need_no_other_card() {
    use layout::{BoxAt, LevelPlan};
    let boxes = |n: usize, count: usize| (0..count).map(|_| BoxAt { join: Default::default(), edges: Default::default(), n, h: 0.1, origin: [0.0; 3], parent: 0 }).collect::<Vec<_>>();
    for (n, count, block_points, cards, a) in [(97, 1, None, 2, 0), (97, 1, None, 4, 0), (45, 2, None, 4, 0), (33, 1, Some(8), 3, 2), (41, 2, Some(12), 4, 2), (25, 1, Some(8), 2, 1)] {
        for refined in [false, true] {
            let options = Options { block_points, assign: ASSIGNMENTS[a].1, pieces: Some(true), equations: None };
            let plan = LevelPlan::new(boxes(n, count), refined, &options, &machine::Machine::of_saved(22, cards));
            let (mut inner, mut all) = (0, 0);
            for (b, s) in plan.spots.iter().enumerate() {
                let pieces = plan.pieces(b, refined);
                let region = plan.region(s, refined);
                let mut seen = vec![false; s.own.points()];
                for i in pieces.iter().flat_map(|p| p.iter()) {
                    assert!(region.contains(i) && !std::mem::replace(&mut seen[s.own.index(i)], true), "a point twice or outside");
                }
                assert_eq!(seen.iter().filter(|v| **v).count(), region.points());
                all += region.points();
                let card = |i: [i64; 3]| (0..3).all(|a| (0..n as i64).contains(&i[a])).then(|| plan.spots[plan.place(s.bx, i.map(|v| v as usize)).0].card);
                for i in pieces.inner.iter().flat_map(|p| p.iter()) {
                    inner += 1;
                    let own = |d: [i64; 3]| {
                        let at = std::array::from_fn(|a| i[a] as i64 + d[a]);
                        assert!(card(at).is_none_or(|c| c == s.card), "{n} points, block {b}: inner point {i:?} reads {at:?} of another card");
                    };
                    for a in 0..3 {
                        for v in [-3, 3, -1, 1] {
                            let mut d = [0; 3];
                            d[a] = v;
                            own(d);
                        }
                        for (v, w) in [(2, 2), (2, -2), (-2, 2), (-2, -2)] {
                            let mut d = [0; 3];
                            (d[a], d[(a + 1) % 3]) = (v, w);
                            own(d);
                        }
                    }
                }
            }
            println!("{count} × {n} points on {cards} cards, {} blocks, refined {refined}: {:.1} % of the points are inner", plan.spots.len(), 100.0 * inner as f64 / all as f64);
            assert!((n, cards) != (97, 2) || inner as f64 > 0.9 * all as f64);
        }
    }
}

/// S6-a: the bricks of a moved box are its kept points, each once, from its old owner.
#[test]
fn kept_points_are_bricks() {
    use super::{bricks::{kept, Bricks}, layout::*};
    for (n, target, cells) in [(97, 48, [1, 0, 0]), (97, 32, [-1, 1, 1]), (45, 8, [3, -2, 0]), (17, 8, [9, 0, 0])] {
        let plan = LevelPlan::new(vec![BoxAt { join: Default::default(), edges: Default::default(), n, h: 0.1, origin: [0.0; 3], parent: 0 }], false, &Options { block_points: Some(target), ..SMALL }, &machine::Machine::of_saved(22, 3));
        let (mut points, mut crossing, mut all) = (0, 0, Vec::new());
        for (b, s) in plan.spots.iter().enumerate() {
            let bricks = kept(&plan, b, cells);
            assert!(bricks.len() <= 8);
            let mut from = vec![None; s.own.points()];
            for k in &bricks {
                for j in (cuts::Brick { lo: [0; 3], hi: k.size }).iter() {
                    let (to, at): ([usize; 3], [usize; 3]) = (std::array::from_fn(|a| k.to_at[a] + j[a]), std::array::from_fn(|a| k.at[a] + j[a]));
                    assert!(from[s.own.index(to)].replace((k.from, at)).is_none(), "a point twice");
                }
            }
            for i in s.own.iter() {
                let old: [i64; 3] = std::array::from_fn(|a| i[a] as i64 + 2 * cells[a]);
                let held = old.iter().all(|&v| v >= 0 && v < n as i64).then(|| old.map(|v| v as usize));
                assert_eq!(from[s.own.index(i)], held.map(|o| (plan.place(0, o).0, o)));
                points += held.is_some() as usize;
                crossing += held.is_some_and(|o| plan.spots[plan.place(0, o).0].card != s.card) as usize;
            }
            all.extend(bricks);
        }
        // between the cards: exactly the points whose card changes
        let sent: usize = Bricks::new(all, &plan.cards(), 3).messages.iter().map(|m| m.points).sum();
        assert_eq!(sent, crossing);
        println!("{n} points, blocks of about {target}, moved by {cells:?}: {points} kept points in bricks, {crossing} to another card");
    }
}

/// R1's grid at M/32 (`plan_multi_gpu.md`): 4 common boxes of 81 points, then 3 levels of 45 points per puncture, or of one
/// merged box each.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
pub(super) fn r1(merged: bool) -> RefinedTree {
    let level = |l: usize| 2.0 / (1 << l) as f64;
    let mut layout: Vec<Vec<(Z4cGrid, [f64; 3])>> = (0..4).map(|l| vec![(Z4cGrid::new(81, level(l), Z4cBoundary::Sommerfeld), [0.0; 3])]).collect();
    for l in 4..7 {
        let centres: &[f64] = if merged { &[0.0] } else { &[-4.0, 4.0] };
        layout.push(centres.iter().map(|&x| (Z4cGrid::new(if merged { 97 } else { 45 }, level(l), Z4cBoundary::Sommerfeld), [x, 0.0, 0.0])).collect());
    }
    let mut t = RefinedTree::new(layout).unwrap();
    t.levels[0][0].grid.set_radpower(Some(1.0));
    t
}

#[cfg(all(feature = "emulate", not(feature = "hip")))]
fn plans(t: &RefinedTree, block_points: Option<usize>, cards: usize) -> Vec<layout::LevelPlan> {
    let level = |l: &Vec<roemer_core::mesh::refinement_tree::Node>| l.iter().map(|b| layout::BoxAt { join: Default::default(), edges: Default::default(), n: b.grid.n(), h: b.grid.h(), origin: b.origin, parent: b.parent }).collect();
    let boxes: Vec<Vec<layout::BoxAt>> = t.levels.iter().map(level).collect();
    planner::plan(&boxes, &Options { block_points, ..Options::default() }, &machine::Machine::of_saved(22, cards), t.levels[0][0].grid.radpower().is_some()).unwrap().levels
}

/// S6-b: the bytes on each card against the estimate, also while R1's boxes move.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
fn memory_is_as_estimated() {
    memory_and_moves(|_| ());
}

/// S6-a: the processor's part of a move of R1's boxes.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
#[ignore = "a wall-clock limit: run it alone on an idle machine"]
fn a_move_takes_the_processor_less_than_200_ms() {
    // (2 % of a coarse step on the 4090; a debug build is no measure)
    memory_and_moves(|seconds| assert!(cfg!(debug_assertions) || seconds < 0.2));
}

/// `took`: is given the seconds of the processor in each move.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
fn memory_and_moves(took: impl Fn(f64)) {
    use crate::device::{card_bytes, reset_device_peak};
    let within = |name: &str, k: usize, held: &[u64], estimate: &[u64]| {
        for c in 0..k {
            let off = held[c] as f64 / estimate[c] as f64 - 1.0;
            println!("{name}, card {} of {k}: {:.4} GB held, {:.4} GB estimated ({:+.3} %)", c + 1, held[c] as f64 / 1e9, estimate[c] as f64 / 1e9, 100.0 * off);
            assert!(off.abs() < 0.02);
        }
    };
    for (name, start, block_points) in [("layout W", two_chains(None), Some(8)), ("R1 at the start", r1(false), None), ("R1 merged", r1(true), None)] {
        for k in 1..=4 {
            let estimate = memory::bytes(&plans(&start, block_points, k), 22, true, k).unwrap();
            let before: Vec<u64> = (0..k).map(|c| card_bytes(c).0 as u64).collect();
            assert!(before.iter().all(|&b| b == 0), "something is left on the cards: {before:?}");
            let mut b = BlockedTree::on(&start, open(k).unwrap(), Options { block_points, ..Options::default() }, Some(saved(k)), None).unwrap();
            within(name, k, &(0..k).map(|c| card_bytes(c).0 as u64).collect::<Vec<_>>(), &estimate);
            if name == "layout W" {
                continue;
            }
            // every chain box moves by 0.25 along x: 1, 2 and 4 parent cells
            let x = if name == "R1 merged" { 1.0 } else { 4.0 };
            let mut r = r1(name == "R1 merged");
            reset_device_peak();
            b.waited.set(0.0);
            let t = std::time::Instant::now();
            assert!(b.follow(&mut r, 4, FollowTarget::Punctures(&[[-x + 0.25, 0.0, 0.0], [x + 0.25, 0.0, 0.0]])).unwrap());
            let (all, waited) = (t.elapsed().as_secs_f64(), b.waited.get());
            let peak: Vec<f64> = (0..k).map(|c| card_bytes(c).1 as f64 / estimate[c] as f64).collect();
            println!("{name}, {k} cards: a move took the processor {:.3} s ({all:.3} s with the emulated cards), peaks {peak:.3?} of the estimate", all - waited);
            assert!(peak.iter().all(|&p| p < 1.05));
            took(all - waited);
        }
    }
}

pub(super) mod matter;
