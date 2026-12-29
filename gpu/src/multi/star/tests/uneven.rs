//! `plan_uneven_work_0.18.md`: shares that follow the matter, for every kind of star, and what they save on the boxes of real runs.

use super::super::plan::{in_groups, Matter, Shared, StarPlan};
use super::*;
use crate::multi::cuts::Brick;
use std::cell::Cell;

/// M1's cost of matter on an A100 (`benchmarks/runs/several_cards/results/marks.md`).
pub(super) const M1_ON_A100: f64 = 0.28;

fn boxes_of(f: &FluidTree) -> Vec<Vec<BoxAt>> {
    f.tree.levels.iter().map(|l| l.iter().map(|b| BoxAt { join: Default::default(), n: b.grid.n(), h: b.grid.h(), origin: b.origin, parent: b.parent }).collect()).collect()
}

/// The case with shares cut for `extra` on `k` cards, and with `resumed` from the middle of the run on, taken up again from its state, on
/// one card more or less; and whether the first blocks are others than the even ones.
fn followed(c: &Case, extra: f64, k: usize, resumed: bool, left_out: LeftOut) -> Option<(Outcome, bool)> {
    let others = Cell::new(false);
    let made = |state: &FluidTree, again: bool| {
        let cards = if again { 5 - k } else { k };
        let options = about(None, 0);
        let b = BlockedFluidTree::with_shares(state, open(cards)?, options, BlockedFluidTree::alike(cards), None, left_out, extra).unwrap();
        if !again {
            let even = boxes_of(state).into_iter().map(|l| StarPlan::new(l, b.halo(), &options, &vec![1.0; cards]));
            others.set(b.levels.iter().zip(even).any(|(l, e)| l.plan.spots() != e.spots()));
        }
        Some(b)
    };
    let found = c.compared_in(made, resumed.then_some(c.after.len() / 2))?;
    Some((found, others.get()))
}

const EVERY: [(f64, usize); 3] = [(M1_ON_A100, 3), (10.0, 3), (10.0, 2)];

fn matches(c: &Case, shares: &[(f64, usize)]) {
    for &(extra, k) in shares {
        let Some((found, others)) = followed(c, extra, k, true, LeftOut::Nothing) else { continue };
        println!("U-a {}, r = {extra}, {k} cards, then {}: {} values differ over {} steps, blocks {}", c.name, 5 - k, found.values, c.after.len(), if others { "that follow the matter" } else { "as even ones" });
        assert_eq!(found, Outcome::default());
        assert!(others || extra < 10.0 || k == 2, "{}: the shares do not follow the matter", c.name);
    }
}

/// The hot star in boxes whose slabs can be made thinner.
fn wider_boxes() -> Vec<Vec<(usize, f64, [f64; 3])>> {
    vec![vec![(33, 0.7, CENTRE)], vec![(25, 0.35, CENTRE)]]
}

/// U-a, a part: the rest is [`every_star`].
#[test]
fn stars_with_shares_that_follow_the_matter_are_as_on_one_card() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    matches(&two_boxes(2), &EVERY[..1]);
    matches(&radiating_boxes_that_merge(), &EVERY[1..2]);
}

/// U-a, whole; one of the long tests.
pub(super) fn every_star() {
    let cases: [fn() -> Case; 5] = [|| two_boxes(2), boxes_that_merge, magnetised_boxes_that_merge, || leaking(wider_boxes(), false, 2, 2), radiating_boxes_that_merge];
    cases.iter().for_each(|case| matches(&case(), &EVERY));
}

/// U-b: mistakes in blocks of unequal size are noticed.
#[test]
fn mistakes_change_stars_with_shares_that_follow_the_matter() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let m1 = M1 { initial: Initial::Equilibrium, ..Default::default() };
    for (left_out, c) in [(LeftOut::Message, two_boxes(2)), (LeftOut::RadiationMeans, radiating(wider_boxes(), true, m1, 3))] {
        let Some((found, others)) = followed(&c, 10.0, 3, false, left_out) else { continue };
        println!("U-b {left_out:?}, {}: {found:?}", c.name);
        assert!(others && (found.values > 0 || found.stopped.is_some()), "{left_out:?} is not noticed");
    }
}

/// Boxes of a level: points per side, spacing, their centres along x.
type Boxes = (usize, f64, Vec<f64>);

/// A level's boxes, and per box the cells inside one of the stars (centres along x, radius).
fn level((n, h, at): &Boxes, stars: &[f64], radius: f64) -> (Vec<BoxAt>, Vec<Vec<bool>>) {
    let half = h * (n - 1) as f64 / 2.0;
    let cells = |x0: &f64| {
        let inside = |c: [usize; 3]| {
            let x = c.map(|i| (i as f64 + 0.5) * h - half);
            stars.iter().any(|s| (x[0] + x0 - s).powi(2) + x[1].powi(2) + x[2].powi(2) < radius * radius)
        };
        in_groups(&Brick { lo: [0; 3], hi: [n - 1; 3] }.iter().map(inside).collect::<Vec<bool>>())
    };
    (at.iter().map(|x| BoxAt { join: Default::default(), n: *n, h: *h, origin: [*x, 0.0, 0.0], parent: 0 }).collect(), at.iter().map(cells).collect())
}

/// The work of the busiest card over a step of the coarsest level, with shares cut for `extra` and a cell that costs `r`.
fn busiest(levels: &[(Vec<BoxAt>, Vec<Vec<bool>>)], cards: usize, extra: f64, r: f64) -> f64 {
    let of = |(l, (boxes, matter)): (usize, &(Vec<BoxAt>, Vec<Vec<bool>>))| {
        let with = |extra: f64| Matter { extra, cells: matter.clone() };
        let plan = StarPlan::following(boxes.clone(), halo(3), &about(None, 0), &vec![1.0; cards], Shared::BySpeed, &with(extra));
        let (work, mut each) = (with(r), vec![0.0; cards]);
        plan.spots().iter().for_each(|s| each[s.card] += work.work(s.bx, boxes[s.bx].n - 1, &s.own));
        (1 << l) as f64 * each.into_iter().fold(0.0, f64::max)
    };
    levels.iter().enumerate().map(of).sum()
}

/// U-c.
#[test]
fn the_busiest_card_has_less_to_do_with_m1() {
    // so many levels of n points round the centre, the coarsest with spacing h, and then the finer ones
    let run = |n: usize, h: f64, coarse: usize, fine: [Boxes; 2]| (0..coarse).map(|l| (n, h / (1 << l) as f64, vec![0.0])).chain(fine).collect::<Vec<Boxes>>();
    let (d, one) = (15.237452, vec![0.0]);
    let layouts = [
        ("one star, finest box 69³", run(65, 32.0, 6, [(49, 0.5, one.clone()), (69, 0.25, one.clone())]), one.clone(), 7.05, 0.05),
        ("one star, finest box 141³", run(65, 32.0, 6, [(101, 0.24, one.clone()), (141, 0.12, one.clone())]), one.clone(), 7.05, 0.05),
        ("one star, one box of 129³", vec![(129, 0.1875, one.clone())], one.clone(), 8.1, 0.05),
        ("a remnant of radius 10", run(65, 32.0, 6, [(105, 0.5, one.clone()), (105, 0.25, one.clone())]), one.clone(), 10.0, 0.05),
        ("two stars, boxes of 69³", run(65, 32.0, 6, [(105, 0.5, one.clone()), (69, 0.25, vec![-d, d])]), vec![-d, d], 7.05, 0.01),
        ("two stars, boxes of 101³", run(133, 16.0, 5, [(121, 0.5, one.clone()), (101, 0.25, vec![-11.5, 11.5])]), vec![-11.5, 11.5], 8.1, 0.01),
        ("two stars, finest boxes merged", run(65, 32.0, 6, [(105, 0.5, one.clone()), (141, 0.25, one.clone())]), vec![-9.0, 9.0], 7.05, 0.0),
    ];
    for (name, boxes, stars, radius, least) in layouts {
        let levels: Vec<_> = boxes.iter().map(|b| level(b, &stars, radius)).collect();
        for cards in [2, 3, 4, 6, 8] {
            let saved = 1.0 - busiest(&levels, cards, M1_ON_A100, M1_ON_A100) / busiest(&levels, cards, 0.0, M1_ON_A100);
            println!("U-c {name}, {cards} cards: the busiest card has {:.1} % less to do", 100.0 * saved);
            assert!(saved >= if cards == 3 { least } else { 0.0 } - 1e-12, "{name}, {cards} cards: {saved}");
        }
    }
}

/// A group of threads with one cell of matter is a group with matter.
#[test]
fn a_group_of_threads_waits_for_its_matter() {
    let mut cells = vec![false; 70];
    (cells[31], cells[69]) = (true, true);
    let found = in_groups(&cells);
    assert!((0..70).all(|i| found[i] == !(32..64).contains(&i)));
}
