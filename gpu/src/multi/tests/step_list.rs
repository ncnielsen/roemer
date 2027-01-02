//! The list of a step in blocks (`multi/step.rs`), its checker and its executor (`plan_step_list_cards_0.17.md`: M1, M2, M4).

use super::*;
use super::super::between::Between;
use super::super::cuts::Cuts;
use super::super::layout::{BoxAt, LevelPlan};
use super::super::step::{Facts, Op, Plan};
use super::super::tree::Patch;
use roemer_core::mesh::place;
use std::panic::{catch_unwind, AssertUnwindSafe};

/// Pseudo-random numbers below a bound.
struct Dice(u64);

impl Dice {
    fn below(&mut self, n: usize) -> usize {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (self.0 >> 33) as usize % n
    }
}

/// Boxes drawn at random: 1 to 5 levels, up to 3 boxes on each, anywhere in their parents with the stencils' margin, none overlapping.
fn random_boxes(dice: &mut Dice) -> Vec<Vec<BoxAt>> {
    let h0 = [1.0, 0.8, 4.0 / 3.0][dice.below(3)];
    let mut levels = vec![vec![BoxAt { n: 25 + 2 * dice.below(9), h: h0, origin: [0.0; 3], parent: 0, join: Default::default(), edges: Default::default() }]];
    let mut places = vec![[0i64; 3]];
    for l in 1..=dice.below(5) {
        let up = &levels[l - 1];
        let (mut here, mut at): (Vec<BoxAt>, Vec<place::Cells>) = (Vec::new(), Vec::new());
        for _ in 0..1 + dice.below(6) {
            let parent = dice.below(up.len());
            let (p, n) = (&up[parent], 9 + 4 * dice.below(5));
            let room = (p.n as i64 - 1) / 2 - 4 - (n as i64 - 1) / 4;
            if room < 0 || here.len() == 3 {
                continue;
            }
            let d: place::Cells = std::array::from_fn(|_| dice.below(2 * room as usize + 1) as i64 - room);
            assert!(place::fits(n, d, p.n, 4));
            let cells = std::array::from_fn(|a| 2 * places[parent][a] + d[a]);
            if here.iter().zip(&at).any(|(b, c)| place::overlap(*c, b.n, cells, n)) {
                continue;
            }
            here.push(BoxAt { n, h: 0.5 * p.h, origin: std::array::from_fn(|a| p.origin[a] + d[a] as f64 * p.h), parent, join: Default::default(), edges: Default::default() });
            at.push(cells);
        }
        if here.is_empty() {
            break;
        }
        levels.push(here);
        places = at;
    }
    levels
}

/// M2 and the first half of M4: the lists of 1000 layouts drawn at random on 1 to 8 cards are accepted, for a first step, for one that goes
/// on, and for one after a move. That a list without its copies is the scheme's is the first thing the checker looks at.
#[test]
fn lists_of_random_layouts_are_accepted() {
    let mut dice = Dice(1);
    let (mut lists, mut levels, mut cards_used, mut crossed) = (Vec::<Facts>::new(), [0; 6], [0; 9], 0);
    for k in 0..1000 {
        let boxes = random_boxes(&mut dice);
        let cards = 1 + dice.below(8);
        let plans: Vec<LevelPlan> = boxes
            .into_iter()
            .map(|level| {
                let cuts = level.iter().map(|b| Cuts::new(b.n, 8 + dice.below(24))).collect();
                LevelPlan::cut(level, cuts, ASSIGNMENTS[dice.below(3)].1, &vec![1.0; cards])
            })
            .collect();
        let crossing: Vec<bool> = (0..plans.len())
            .map(|l| l > 0 && {
                let b = Between::new(&plans[l], &plans[l - 1]).unwrap();
                let (own, to) = (plans[l].cards(), Between::targets(&plans[l - 1]));
                b.restriction.iter().any(|c| own[c.from] != to[c.to])
            })
            .collect();
        (levels[plans.len()], cards_used[cards], crossed) = (levels[plans.len()] + 1, cards_used[cards] + 1, crossed + crossing.contains(&true) as usize);
        let n = plans.len();
        let some = |dice: &mut Dice| (0..n).map(|l| l > 0 && dice.below(2) == 1).collect::<Vec<_>>();
        let (going_on, random) = ((0..n).map(|l| l > 0).collect::<Vec<_>>(), some(&mut dice));
        for (earlier, knows_last) in [(vec![false; n], vec![false; n]), (going_on.clone(), going_on), (random, some(&mut dice))] {
            // (the patches know the last state only where there was one)
            let knows_last = knows_last.iter().zip(&earlier).map(|(k, e)| *k && *e).collect();
            let facts = Facts { crossing: crossing.clone(), earlier, knows_last, refill: k % 3 == 0 };
            Plan::new(facts.clone()).unwrap_or_else(|e| panic!("layout {k}: {e}"));
            if !lists.contains(&facts) {
                lists.push(facts);
            }
        }
    }
    println!("1000 layouts (with 1 to 5 levels: {:?}; on 1 to 8 cards: {:?}), points restricted across cards in {crossed}: 3000 lists accepted, {} of them different", &levels[1..], &cards_used[1..], lists.len());
    assert!(levels[1..].iter().chain(&cards_used[1..]).all(|&n| n > 20) && crossed > 200);
}

/// Every list with one mistake: an operation removed, doubled, exchanged with a later one, or given another level, stage or state.
fn with_a_mistake(ops: &[Op], levels: usize) -> Vec<(String, Vec<Op>)> {
    let mut all = Vec::new();
    for (n, op) in ops.iter().enumerate() {
        let mut changed = |what: String, f: &dyn Fn(&mut Vec<Op>)| {
            let mut v = ops.to_vec();
            f(&mut v);
            if v != ops {
                all.push((format!("operation {n}, {op:?}: {what}"), v));
            }
        };
        changed("left out".into(), &|v| _ = v.remove(n));
        changed("done twice".into(), &|v| v.insert(n, *op));
        for m in n + 1..ops.len() {
            changed(format!("exchanged with operation {m}, {:?}", ops[m]), &|v| v.swap(n, m));
        }
        for other in others(op, levels) {
            changed(format!("as {other:?}"), &|v| v[n] = other);
        }
    }
    all
}

/// `op` for another level, stage, state or time.
fn others(op: &Op, levels: usize) -> Vec<Op> {
    let mut all = Vec::new();
    let has_parents = |l: usize| l > 0;
    let every = |least: usize| (least..levels).collect::<Vec<_>>();
    match *op {
        Op::Begin { .. } => all.extend(every(0).into_iter().map(|level| Op::Begin { level })),
        Op::Finish { .. } => all.extend(every(0).into_iter().map(|level| Op::Finish { level })),
        Op::Keep { .. } => all.extend(every(0).into_iter().map(|level| Op::Keep { level })),
        Op::Release { .. } => all.extend(every(0).into_iter().map(|level| Op::Release { level })),
        Op::Hand { .. } => all.extend(every(1).into_iter().map(|level| Op::Hand { level })),
        Op::Restrict { .. } => all.extend(every(1).into_iter().map(|level| Op::Restrict { level })),
        Op::SwapPatches { .. } => all.extend(every(1).into_iter().map(|level| Op::SwapPatches { level })),
        Op::Refill { .. } => all.extend(every(1).into_iter().map(|level| Op::Refill { level })),
        Op::Mend { .. } => all.extend(every(0).into_iter().map(|level| Op::Mend { level })),
        Op::Edge { at } => all.push(Op::Edge { at: 1.5 - at }),
        Op::Inner { level, stage, wait } => {
            all.extend(every(0).into_iter().map(|level| Op::Inner { level, stage, wait }));
            all.extend((0..4).map(|stage| Op::Inner { level, stage, wait }));
            all.push(Op::Inner { level, stage, wait: !wait });
        }
        Op::Border { level, stage, wait } => {
            all.extend(every(0).into_iter().map(|level| Op::Border { level, stage, wait }));
            all.extend((0..4).map(|stage| Op::Border { level, stage, wait }));
            all.push(Op::Border { level, stage, wait: !wait });
        }
        Op::Band { level, stage, at } => {
            all.extend(every(1).into_iter().map(|level| Op::Band { level, stage, at }));
            all.extend((0..4).map(|stage| Op::Band { level, stage, at }));
            all.extend([0.0, 0.25, 0.5, 0.75, 1.0].map(|at| Op::Band { level, stage, at }));
        }
        Op::SendHalos { level, stage } => {
            all.extend(every(0).into_iter().map(|level| Op::SendHalos { level, stage }));
            all.extend((0..4).map(|stage| Op::SendHalos { level, stage }));
        }
        Op::ReceiveHalos { level, stage } => {
            all.extend(every(0).into_iter().map(|level| Op::ReceiveHalos { level, stage }));
            all.extend((0..4).map(|stage| Op::ReceiveHalos { level, stage }));
        }
        Op::SendPatches { level, which } => {
            all.extend(every(1).into_iter().map(|level| Op::SendPatches { level, which }));
            all.extend([Patch::Older, Patch::Old, Patch::New, Patch::Taken].map(|which| Op::SendPatches { level, which }));
        }
        Op::ReceivePatches { level, which } => {
            all.extend(every(1).into_iter().map(|level| Op::ReceivePatches { level, which }));
            all.extend([Patch::Older, Patch::Old, Patch::New, Patch::Taken].map(|which| Op::ReceivePatches { level, which }));
        }
        Op::ReceiveRestricted { level, started } => {
            all.extend(every(1).into_iter().map(|level| Op::ReceiveRestricted { level, started }));
            all.push(Op::ReceiveRestricted { level, started: !started });
        }
    }
    all.retain(|o| o != op && (o.level() < levels) && (!matches!(o, Op::Band { .. }) || has_parents(o.level())));
    all
}

/// The bits of every value of a tree, the parents' earlier states and the boxes' positions included.
fn every_value(r: &RefinedTree) -> Vec<u64> {
    let boxes = (0..r.levels.len()).flat_map(|l| (0..r.levels[l].len()).map(move |i| (l, i)));
    let values = boxes.flat_map(|(l, i)| r.levels[l][i].grid.raw().iter().chain(r.older(l, i).unwrap_or(&[])).chain(&r.levels[l][i].origin));
    values.map(|v: &f64| v.to_bits()).collect()
}

/// One of the small runs in which mistakes are planted.
struct Small {
    name: &'static str,
    start: fn() -> RefinedTree,
    cards: usize,
    options: Options,
    /// Steps before the one with the mistake, and whether the boxes move just before it.
    before: usize,
    moved: bool,
}

fn small_grid() -> RefinedTree {
    let mut t = RefinedTree::new(vec![vec![(Z4cGrid::new(19, 0.8, Z4cBoundary::Sommerfeld), [0.0; 3])]]).unwrap();
    t.levels[0][0].grid.set_radpower(Some(1.0));
    t.fill_from_adm(small_pulse);
    t
}

fn small_pair() -> RefinedTree {
    let g = |n, h| Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
    let mut t = RefinedTree::new(vec![vec![(g(21, 0.8), [0.0; 3])], vec![(g(9, 0.4), [-2.4, 0.0, 0.8]), (g(13, 0.4), [2.4, 0.0, 0.0])]]).unwrap();
    t.levels[0][0].grid.set_radpower(Some(1.0));
    t.fill_from_adm(small_pulse);
    t
}

/// [`small_pair`], its edges filled once more.
fn small_pair_refilled() -> RefinedTree {
    refilled(small_pair())
}

fn refilled(mut t: RefinedTree) -> RefinedTree {
    let mut edges = t.edges();
    (edges.uncopied, edges.refill) = (0, true);
    t.set_edges(edges).unwrap();
    t
}

fn small_three() -> RefinedTree {
    let g = |n, h| Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
    let mut t = RefinedTree::new(vec![vec![(g(19, 0.8), [0.0; 3])], vec![(g(17, 0.4), [0.8, 0.0, 0.0])], vec![(g(9, 0.2), [0.8, 0.4, 0.0])]]).unwrap();
    t.levels[0][0].grid.set_radpower(Some(1.0));
    t.fill_from_adm(small_pulse);
    t
}

fn small_runs() -> Vec<Small> {
    let scattered = Options { pieces: Some(true), ..about(8, 2) };
    let whole = Options { assign: cuts::along_curve, ..about(41, 0) };
    vec![
        Small { name: "one grid, 2 cards", start: small_grid, cards: 2, options: scattered, before: 0, moved: false },
        Small { name: "two levels, 3 cards, the first step", start: small_pair, cards: 3, options: scattered, before: 0, moved: false },
        Small { name: "two levels, 3 cards, a later step", start: small_pair, cards: 3, options: scattered, before: 1, moved: false },
        Small { name: "two levels, 3 cards, edges filled again", start: small_pair_refilled, cards: 3, options: scattered, before: 1, moved: false },
        Small { name: "three levels, 2 cards, edges filled again", start: || refilled(small_three()), cards: 2, options: scattered, before: 1, moved: false },
        Small { name: "two levels, whole boxes, 2 cards", start: small_pair, cards: 2, options: whole, before: 1, moved: false },
        Small { name: "three levels, 2 cards, a later step", start: small_three, cards: 2, options: scattered, before: 1, moved: false },
        Small { name: "three levels, 2 cards, after a move", start: small_three, cards: 2, options: scattered, before: 1, moved: true },
    ]
}

impl Small {
    const DT: f64 = 0.2;

    /// The run, up to where the mistake comes.
    fn begin(&self) -> Option<(BlockedTree, RefinedTree)> {
        let mut r = (self.start)();
        let mut b = blocked_tree(&r, self.cards, self.options)?;
        for _ in 0..self.before {
            b.step(Self::DT, &Z4cParams::default(), 0.1).unwrap();
        }
        if self.moved {
            assert!(b.follow(&mut r, 1, FollowTarget::Point([0.0, -0.2, 0.0])).unwrap());
        }
        Some((b, r))
    }

    /// The values after a step with `ops` and one more with the right list.
    fn values(&self, b: &mut BlockedTree, r: &mut RefinedTree, ops: &[Op]) -> Result<Vec<u64>, String> {
        let p = Z4cParams::default();
        ops.iter().try_for_each(|op| b.perform(op, Self::DT, stage::Equations::new(&p, 0.1)))?;
        b.step(Self::DT, &p, 0.1)?;
        b.download_into(r)?;
        Ok(every_value(r))
    }
}

/// The second half of M4: mistakes planted one by one in the lists of small runs. `all`: those that the checker refuses are carried out
/// too, to count how many of them would have changed a value or stopped the run.
fn plant(run: &Small, all: bool) -> Option<[usize; 5]> {
    let (mut b, mut r) = run.begin()?;
    let plan = b.planned_step().unwrap();
    let good = run.values(&mut b, &mut r, plan.ops()).unwrap();
    let mistakes = with_a_mistake(plan.ops(), plan.facts.crossing.len());
    // accepted and harmless; accepted and not (missed); refused: harmful, harmless, not carried out
    let (mut count, began) = ([0; 5], std::time::Instant::now());
    for (what, ops) in &mistakes {
        let refused = Plan { facts: plan.facts.clone(), ops: ops.clone() }.check().is_err();
        if refused && !all {
            count[4] += 1;
            continue;
        }
        let same = catch_unwind(AssertUnwindSafe(|| {
            let (mut b, mut r) = run.begin()?;
            Some(run.values(&mut b, &mut r, ops).is_ok_and(|v| v == good))
        }));
        let same = same.is_ok_and(|s| s == Some(true));
        count[match (refused, same) {
            (false, true) => 0,
            (false, false) => 1,
            (true, false) => 2,
            (true, true) => 3,
        }] += 1;
        if !refused && !same {
            println!("  MISSED: {what}");
        }
    }
    let [harmless, missed, found, strict, left] = count;
    println!("{}: {} operations, {} mistakes; missed {missed}; accepted and harmless {harmless}; refused: {found} change a value or stop the run, {strict} change nothing, {left} not carried out ({:.0} s)", run.name, plan.ops().len(), mistakes.len(), began.elapsed().as_secs_f64());
    Some(count)
}

/// Every mistake that the checker accepts is carried out: none changes a value.
#[test]
fn no_mistake_in_a_list_is_missed() {
    if !cfg!(all(feature = "emulate", not(feature = "hip"))) {
        return;
    }
    for run in &small_runs()[..2] {
        assert_eq!(plant(run, false).unwrap()[1], 0, "{}", run.name);
    }
}

/// The same where the edges are filled once more.
#[test]
fn no_mistake_in_a_list_that_fills_edges_again_is_missed() {
    if !cfg!(all(feature = "emulate", not(feature = "hip"))) {
        return;
    }
    let run = small_runs().into_iter().find(|r| r.name == "two levels, 3 cards, edges filled again").unwrap();
    assert_eq!(plant(&run, false).unwrap()[1], 0);
}

/// The same for all small runs; and in the first the refused mistakes are carried out too, to see that most of them do harm.
#[test]
#[ignore = "hundreds of short runs on the emulated cards: some minutes"]
fn every_mistake_in_a_list_is_carried_out() {
    if !cfg!(all(feature = "emulate", not(feature = "hip"))) {
        return;
    }
    // (what stops a run would say so thousands of times)
    std::panic::set_hook(Box::new(|_| {}));
    let counts: Vec<_> = small_runs().iter().enumerate().map(|(k, run)| plant(run, k == 0).unwrap()).collect();
    let _ = std::panic::take_hook();
    let sum: [usize; 5] = std::array::from_fn(|k| counts.iter().map(|c| c[k]).sum());
    println!("together: missed {}, accepted and harmless {}, refused {} harmful, {} harmless and {} not carried out", sum[1], sum[0], sum[2], sum[3], sum[4]);
    assert_eq!(sum[1], 0);
    assert!(sum[2] > 200);
}

/// The mistakes that are easily made in the order of the copies, on a larger tree: the checker refuses each, and each changes values.
#[test]
fn what_is_wrong_in_the_order_of_the_copies_is_noticed() {
    if !cfg!(all(feature = "emulate", not(feature = "hip"))) {
        return;
    }
    let run = Small { name: "two chains", start: || two_chains(None), cards: 3, options: Options { pieces: Some(true), ..about(8, 2) }, before: 1, moved: false };
    let (mut b, mut r) = run.begin().unwrap();
    let plan = b.planned_step().unwrap();
    let good = run.values(&mut b, &mut r, plan.ops()).unwrap();
    let without = |left_out: &dyn Fn(&Op) -> bool| plan.ops().iter().filter(|o| !left_out(o)).copied().collect::<Vec<_>>();
    // each operation that `moves`, right after the last one before it that is `to`
    let earlier = |moves: &dyn Fn(&Op) -> bool, to: &dyn Fn(&Op) -> bool| {
        plan.ops().iter().fold(Vec::new(), |mut v: Vec<Op>, op| {
            let at = if moves(op) { v.iter().rposition(to).expect("the earlier place") + 1 } else { v.len() };
            v.insert(at, *op);
            v
        })
    };
    let halos = |l: usize| move |o: &Op| matches!(o, Op::SendHalos { level, .. } | Op::ReceiveHalos { level, .. } if *level == l);
    let at_once = plan.ops().iter().map(|o| match *o {
        Op::Inner { level, stage, .. } => Op::Inner { level, stage, wait: false },
        Op::Border { level, stage, .. } => Op::Border { level, stage, wait: false },
        other => other,
    });
    let after = |o: &Op| matches!(o, Op::SendPatches { which: Patch::New, .. } | Op::ReceivePatches { which: Patch::New, .. });
    let mistakes = [
        ("no halos on level 0", without(&halos(0))),
        ("no halos on level 1", without(&halos(1))),
        ("no halos on level 2", without(&halos(2))),
        ("no patches of the parents' states after their step", without(&after)),
        ("the patches of the states before do not change places", without(&|o| matches!(o, Op::SwapPatches { .. }))),
        ("halos sent too early are not mended", without(&|o| matches!(o, Op::Mend { .. }))),
        ("the border before the halos have come", earlier(&|o| matches!(o, Op::Border { .. }), &|o| matches!(o, Op::Inner { .. }))),
        ("restricted points are read before they have come", at_once.collect()),
        ("the restriction after the children's first half step", earlier(&|o| matches!(o, Op::Restrict { level: 1 }), &|o| matches!(o, Op::Release { level: 1 }))),
    ];
    for (what, ops) in mistakes {
        assert_ne!(ops, plan.ops(), "{what}: nothing was changed");
        let refused = Plan { facts: plan.facts.clone(), ops: ops.clone() }.check().expect_err(what);
        let (mut b, mut r) = run.begin().unwrap();
        let bad = catch_unwind(AssertUnwindSafe(|| run.values(&mut b, &mut r, &ops)));
        match bad {
            Ok(Ok(bad)) => {
                let d = good.iter().zip(&bad).filter(|(a, b)| a != b).count();
                println!("{what}: {d} of {} values differ; refused: {refused}", good.len());
                assert!(d > 0, "{what}");
            }
            _ => println!("{what}: the step stops; refused: {refused}"),
        }
    }
}
