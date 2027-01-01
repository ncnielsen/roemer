//! One time step as a list of operations: Berger–Oliger on a tree of boxes or on one grid, with the classical Runge–Kutta scheme, or for a star
//! with that of order 3 and all that matter needs besides ([`matter`]).
//!
//! [`Plan`] writes down what a step of the coarsest box does: which box computes what, at which stage, from which values, in which order.
//! It is plain data and depends only on which box lies in which. [`Plan::check`] goes through it without any fields and refuses a list in
//! which something is missing, comes twice, or is out of order or for the wrong time. `execute` carries it out on the processor for
//! whatever implements `Boxes`: refinement boxes with any grid ([`super::grid`]; Z4c, CCZ4 and BSSN among them), those of the generalized harmonic code, and a universe. A star goes
//! through its list in [`crate::hydro::fluid_tree`] and [`crate::hydro::fluid3d`]. A card goes through the same lists with its own kernels
//! (`step.rs` and `fluid_tree.rs` of `roemer-gpu`).
//!
//! The scheme: a box takes two steps per step of its parent. Its band is filled from the parent at every stage, between the parent's values
//! before and after the parent's step (and those one step earlier, once there are any). When it has caught up, the parent takes its values
//! at the common points. With [`Edges::refill`] the bands of its boxes are then filled once more.

use rayon::prelude::*;
use std::sync::LazyLock;

use crate::mesh::join::Edges;

pub mod matter;
use matter::Matter;

/// Where the stages lie in the step (the last entry: the new values).
pub const NODES: [f64; 5] = [0.0, 0.5, 0.5, 1.0, 1.0];
/// The weights of the stages' rates, over 6.
pub const WEIGHTS: [f64; 4] = [1.0, 2.0, 2.0, 1.0];

/// A box: its level, and its place among the boxes of that level.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BoxId {
    pub level: usize,
    pub index: usize,
}

/// One operation of a step.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Op {
    /// Remember the box's values before its step.
    Begin { b: BoxId },
    /// The rates of the values the box holds, those of `stage` (0 to 3).
    Rates { b: BoxId, stage: usize },
    /// From the rates of `stage`: the values of the next stage, after the last one the new values.
    Combine { b: BoxId, stage: usize },
    /// The band from the parent, at the fraction `at` of the parent's step.
    Band { b: BoxId, at: f64 },
    /// The coarsest box's edge from outside, at the fraction `at` of its step.
    Edge { b: BoxId, at: f64 },
    /// What the system does with the new values.
    Finish { b: BoxId },
    /// Remember the values after the step, before children change them.
    Keep { b: BoxId },
    /// The parent's values before its step become the earlier ones for the box's next bands.
    Hand { b: BoxId },
    /// The parent takes the box's values at their common points.
    Inject { b: BoxId },
    /// The band once more, from the values the parent has after it took those of all its boxes ([`Edges::refill`]).
    Refill { b: BoxId },
    /// Let go of what was remembered of the box.
    Release { b: BoxId },

    // for matter only, in the order of a step ([`matter`])
    /// The box's own step begins.
    Enter { b: BoxId },
    /// The sums of the fluxes over the box's own step start at zero.
    Sums { b: BoxId },
    /// The cells' metric from the spacetime.
    Metric { b: BoxId },
    /// The optical depths in the ghost cells, from the parent as it is now.
    Depths { b: BoxId },
    /// The neutrinos' leakage over the whole step: the depths, then what the matter loses.
    Leak { b: BoxId },
    /// Remember the neutrinos before the step, for the children.
    HoldRadiation { b: BoxId },
    /// The neutrinos' ghost cells for `substep` (after the last one: of the new values), at the fraction `at` of the parent's step (coarsest box: of its own).
    RadiationGhosts { b: BoxId, substep: usize, at: f64 },
    /// One substep of the neutrinos' transport; the last one gives the matter what they exchange.
    Radiation { b: BoxId, substep: usize },
    /// The closure of the new neutrinos, and their fluxes into the sums.
    RadiationDone { b: BoxId },
    /// Remember the values before the step, for the children.
    Hold { b: BoxId },
    /// The ghost cells from the parent, at the fraction `at` of the parent's step.
    Cells { b: BoxId, at: f64 },
    /// The fluxes of `stage` into the sums, and from the coarsest box what flows out.
    Fluxes { b: BoxId, stage: usize },
    /// The primitives of the new values; cells reset to the atmosphere change them.
    Recover { b: BoxId },
    /// A copy of a finest box, for a failure's snapshot.
    Record { b: BoxId },
    /// The box's own step ends.
    Leave { b: BoxId },
    /// The two steps of a child begin: the sums of its fluxes over them start at zero.
    Open { b: BoxId },
    /// The parent's cells under the box take the means of its cells.
    Average { b: BoxId },
    /// The parent's cells beside the box are corrected by the difference of the fluxes.
    Correct { b: BoxId },
    /// The parent has taken all it needs from the child.
    Close { b: BoxId },
}

/// The list of one step of the coarsest box.
#[derive(Clone, Debug, PartialEq)]
pub struct Plan {
    /// For every level and box the index of the parent on the level above; level 0 is one box.
    parents: Vec<Vec<usize>>,
    /// The list is for a star.
    matter: Option<Matter>,
    /// What the parents take back, and whether the bands are then filled again.
    edges: Edges,
    ops: Vec<Op>,
}

impl Plan {
    /// The list for boxes with these parents, checked.
    pub fn new(parents: Vec<Vec<usize>>) -> Self {
        Self::of(parents, None, Edges::default())
    }

    /// [`Self::new`] with other choices about the edges than the default.
    pub fn with_edges(parents: Vec<Vec<usize>>, edges: Edges) -> Self {
        Self::of(parents, None, edges)
    }

    /// The list for a star on boxes with these parents, checked.
    pub fn of_matter(parents: Vec<Vec<usize>>, matter: Matter) -> Self {
        Self::of(parents, Some(matter), Edges::default())
    }

    fn of(parents: Vec<Vec<usize>>, matter: Option<Matter>, edges: Edges) -> Self {
        assert!(parents.first().is_some_and(|l| l.len() == 1), "level 0 must be exactly one box");
        let mut plan = Self { parents, matter, edges, ops: Vec::new() };
        let coarsest = BoxId { level: 0, index: 0 };
        match matter {
            None => plan.advance(coarsest, None),
            Some(m) => plan.matter_step(m, coarsest, None),
        }
        plan.check().unwrap_or_else(|e| panic!("the plan of a step is wrong: {e}"));
        plan
    }

    /// The list for one grid.
    pub fn one_box() -> &'static Self {
        static ONE: LazyLock<Plan> = LazyLock::new(|| Plan::new(vec![vec![0]]));
        &ONE
    }

    /// The list in `slot` if it is for boxes that lie as `parents` say, else a new one, kept there.
    pub fn kept(slot: &mut Option<Self>, parents: Vec<Vec<usize>>) -> &Self {
        Self::kept_with(slot, parents, Edges::default())
    }

    /// [`Self::kept`] with other choices about the edges than the default.
    pub fn kept_with(slot: &mut Option<Self>, parents: Vec<Vec<usize>>, edges: Edges) -> &Self {
        Self::kept_of(slot, parents, None, edges)
    }

    /// [`Self::kept`] for a star.
    pub fn kept_matter(slot: &mut Option<Self>, parents: Vec<Vec<usize>>, matter: Matter) -> &Self {
        Self::kept_of(slot, parents, Some(matter), Edges::default())
    }

    fn kept_of(slot: &mut Option<Self>, parents: Vec<Vec<usize>>, matter: Option<Matter>, edges: Edges) -> &Self {
        if slot.as_ref().is_some_and(|p| p.parents != parents || p.matter != matter || p.edges != edges) {
            *slot = None;
        }
        slot.get_or_insert_with(|| Self::of(parents, matter, edges))
    }

    /// The operations in their order.
    pub fn ops(&self) -> &[Op] {
        &self.ops
    }

    /// The box on the level above that `b` lies in (not for level 0).
    pub fn parent(&self, b: BoxId) -> BoxId {
        BoxId { level: b.level - 1, index: self.parents[b.level][b.index] }
    }

    fn children(&self, b: BoxId) -> Vec<BoxId> {
        let level = b.level + 1;
        let next = self.parents.get(level).map_or(&[][..], |l| l);
        (0..next.len()).filter(|&index| next[index] == b.index).map(|index| BoxId { level, index }).collect()
    }

    /// One step of `b` and all that lies in it; `half`: the first or the second half of the parent's step.
    fn advance(&mut self, b: BoxId, half: Option<usize>) {
        self.ops.push(Op::Begin { b });
        for stage in 0..WEIGHTS.len() {
            let node = NODES[stage + 1];
            self.ops.extend([Op::Rates { b, stage }, Op::Combine { b, stage }]);
            self.ops.push(half.map_or(Op::Edge { b, at: node }, |half| Op::Band { b, at: 0.5 * half as f64 + 0.5 * node }));
        }
        self.ops.push(Op::Finish { b });
        let children = self.children(b);
        if !children.is_empty() {
            self.ops.push(Op::Keep { b });
        }
        for &c in &children {
            self.advance(c, Some(0));
            self.advance(c, Some(1));
            self.ops.extend([Op::Hand { b: c }, Op::Inject { b: c }]);
        }
        if self.edges.refill {
            self.ops.extend(children.into_iter().map(|b| Op::Refill { b }));
        }
        self.ops.push(Op::Release { b });
    }

    /// Go through the list and keep account of what every box holds. Err: the first operation that has not what it needs, or what the
    /// list leaves undone.
    pub fn check(&self) -> Result<(), String> {
        if let Some(m) = self.matter {
            return self.check_matter(m);
        }
        // times in whole numbers: the finest box's step is 2
        let step = |level: usize| 1i64 << (self.parents.len() - level);
        let first = |level: usize| Account { earlier: if level > 0 { -step(level - 1) } else { 0 }, ..Account::default() };
        let mut books: Vec<Vec<Account>> = self.parents.iter().enumerate().map(|(l, boxes)| vec![first(l); boxes.len()]).collect();
        for (n, op) in self.ops.iter().enumerate() {
            self.enter(op, &mut books, &step).map_err(|e| format!("operation {n}, {op:?}: {e}"))?;
        }
        for (l, i, a) in books.iter().enumerate().flat_map(|(l, boxes)| boxes.iter().enumerate().map(move |(i, a)| (l, i, a))) {
            if a.before.is_some() || a.time != step(0) {
                return Err(format!("box {i} of level {l} is not at the end of the step"));
            }
        }
        Ok(())
    }

    /// Enter one operation in the books.
    fn enter(&self, op: &Op, books: &mut [Vec<Account>], step: &dyn Fn(usize) -> i64) -> Result<(), &'static str> {
        let need = |ok: bool, what: &'static str| if ok { Ok(()) } else { Err(what) };
        let b = op.of();
        need(books.get(b.level).is_some_and(|l| b.index < l.len()), "there is no such box")?;
        let dt = step(b.level);
        let mut a = books[b.level][b.index];
        let up = (b.level > 0).then(|| self.parent(b)).map(|p| books[p.level][p.index]);
        let caught_up = |c: &BoxId, time: i64| {
            let c = &books[c.level][c.index];
            c.before.is_none() && c.time == time
        };
        match *op {
            Op::Begin { .. } => {
                need(a.before.is_none(), "the box is already in a step")?;
                a.before = Some(a.time);
            }
            Op::Rates { stage, .. } => {
                need(a.before.is_some() && !a.finished && a.stage == stage && stage < WEIGHTS.len(), "the box does not hold this stage's values")?;
                need(a.filled || stage == 0, "the edge of these values is not filled")?;
                need(!a.rates, "these rates have been computed")?;
                a.rates = true;
            }
            Op::Combine { stage, .. } => {
                need(a.rates && a.stage == stage, "this stage's rates are missing")?;
                (a.rates, a.filled, a.stage) = (false, false, stage + 1);
                a.time = a.before.ok_or("the values before the step are missing")? + (NODES[stage + 1] * dt as f64) as i64;
            }
            Op::Band { at, .. } | Op::Edge { at, .. } => {
                need(a.stage > 0 && !a.filled, "the edge does not wait for values")?;
                let (from, length) = match (op, up) {
                    (Op::Edge { .. }, None) => (a.before, dt),
                    (Op::Band { .. }, Some(p)) => {
                        need(p.after.is_some(), "the parent's values after its step are missing")?;
                        need(p.before.is_some_and(|t| a.earlier == t - step(b.level - 1)), "the parent's earlier values are not those of one step before")?;
                        (p.before, step(b.level - 1))
                    }
                    _ => return Err("the coarsest box has no parent, and only it has an edge set from outside"),
                };
                need(from.is_some_and(|t| t as f64 + at * length as f64 == a.time as f64), "the edge is for another time than the box's values")?;
                a.filled = true;
            }
            Op::Finish { .. } => {
                need(a.stage == WEIGHTS.len() && a.filled, "the new values are not ready")?;
                a.stage = 0;
                a.finished = true;
            }
            Op::Keep { .. } => {
                need(a.finished && a.after.is_none(), "the step is not finished, or its values are already kept")?;
                a.after = Some(a.time);
            }
            Op::Hand { .. } => {
                let start = up.and_then(|p| p.before).ok_or("the parent's values before its step are missing")?;
                need(a.earlier < start && caught_up(&b, start + step(b.level - 1)), "the box has not caught up with its parent, or has these values")?;
                a.earlier = start;
            }
            Op::Inject { .. } => {
                let end = up.and_then(|p| p.after).ok_or("the parent's values after its step are missing")?;
                need(!a.injected && caught_up(&b, end), "the box has not caught up with its parent, or has been copied")?;
                a.injected = true;
            }
            Op::Refill { .. } => {
                let end = up.and_then(|p| p.after).ok_or("the parent's values after its step are missing")?;
                let beside = self.children(self.parent(b));
                need(self.edges.refill && !a.refilled, "the edge is not to be filled again")?;
                need(caught_up(&b, end) && beside.iter().all(|c| books[c.level][c.index].injected), "the parent has not taken the values of all its boxes")?;
                a.refilled = true;
            }
            Op::Release { .. } => {
                need(a.finished && a.before.is_some(), "the box has not finished a step")?;
                for c in self.children(b) {
                    let d = &mut books[c.level][c.index];
                    need(d.injected && a.before == Some(d.earlier), "a child has not been copied, or lacks the earlier values")?;
                    need(d.refilled == self.edges.refill, "a child's edge has not been filled again")?;
                    (d.injected, d.refilled) = (false, false);
                }
                a = Account { time: a.time, earlier: a.earlier, ..Account::default() };
            }
            _ => return Err("this belongs to a star's step"),
        }
        books[b.level][b.index] = a;
        Ok(())
    }
}

impl Op {
    /// The box it is for.
    pub fn of(&self) -> BoxId {
        match *self {
            Op::Begin { b } | Op::Rates { b, .. } | Op::Combine { b, .. } | Op::Band { b, .. } | Op::Edge { b, .. } => b,
            Op::Finish { b } | Op::Keep { b } | Op::Hand { b } | Op::Inject { b } | Op::Refill { b } | Op::Release { b } => b,
            Op::Enter { b } | Op::Sums { b } | Op::Metric { b } | Op::Depths { b } | Op::Leak { b } | Op::HoldRadiation { b } => b,
            Op::RadiationGhosts { b, .. } | Op::Radiation { b, .. } | Op::RadiationDone { b } | Op::Hold { b } | Op::Cells { b, .. } => b,
            Op::Fluxes { b, .. } | Op::Recover { b } | Op::Record { b } | Op::Leave { b } => b,
            Op::Open { b } | Op::Average { b } | Op::Correct { b } | Op::Close { b } => b,
        }
    }
}

/// What [`Plan::check`] knows of a box.
#[derive(Clone, Copy, Debug, Default)]
struct Account {
    /// The time of its values, and the stage they belong to (0: complete; 4: new, not finished).
    time: i64,
    stage: usize,
    /// Whether the edge of these values is filled, their rates computed, the step finished.
    filled: bool,
    rates: bool,
    finished: bool,
    /// The times of the remembered values before and after its step.
    before: Option<i64>,
    after: Option<i64>,
    /// The time of the parent's earlier values.
    earlier: i64,
    /// Whether the parent has taken its values, and whether its edge was filled again since.
    injected: bool,
    refilled: bool,
}

/// The parent's values before and after its step.
pub(crate) struct Interval<'a> {
    pub before: &'a [f64],
    pub after: &'a [f64],
}

/// The boxes of a system, as [`execute`] sees them. A system of one grid needs nothing of what concerns parents.
pub(crate) trait Boxes {
    fn values(&mut self, b: BoxId) -> &mut [f64];
    /// The time derivative of every value.
    fn rates(&self, b: BoxId) -> Vec<f64>;
    /// Set the coarsest box's edge at the fraction `at` of the step.
    fn edge(&mut self, _at: f64) {}
    /// What follows the last stage.
    fn finish(&mut self, b: BoxId);
    /// Fill the band at the fraction `at` of the parent's step.
    fn band(&mut self, b: BoxId, parent: Interval, at: f64);
    /// Keep the parent's values one step earlier for [`Self::band`].
    fn hand(&mut self, b: BoxId, earlier: Vec<f64>);
    /// Copy the box's values to the common points of its parent.
    fn inject(&mut self, b: BoxId);
    /// Fill the band from the values the parent has now.
    fn refill(&mut self, _b: BoxId) {
        unreachable!("these boxes' lists do not fill a band twice")
    }
}

/// What is remembered of a box during its step.
#[derive(Clone, Default)]
struct Memory {
    before: Vec<f64>,
    after: Vec<f64>,
    /// The rates of the present stage, and the weighted sum of those before.
    rates: Vec<f64>,
    sum: Vec<f64>,
}

/// Carry out `plan` on `boxes`: one step of the coarsest box by `dt`.
pub(crate) fn execute(plan: &Plan, dt: f64, boxes: &mut impl Boxes) {
    let mut memory: Vec<Vec<Memory>> = plan.parents.iter().map(|l| vec![Memory::default(); l.len()]).collect();
    for op in &plan.ops {
        let b = op.of();
        match *op {
            Op::Begin { .. } => memory[b.level][b.index].before = boxes.values(b).to_vec(),
            Op::Rates { .. } => memory[b.level][b.index].rates = boxes.rates(b),
            Op::Combine { stage, .. } => combine(boxes.values(b), &mut memory[b.level][b.index], stage, dt * 0.5f64.powi(b.level as i32)),
            Op::Band { at, .. } => {
                let p = plan.parent(b);
                let m = &memory[p.level][p.index];
                boxes.band(b, Interval { before: &m.before, after: &m.after }, at);
            }
            Op::Edge { at, .. } => boxes.edge(at),
            Op::Finish { .. } => boxes.finish(b),
            Op::Keep { .. } => memory[b.level][b.index].after = boxes.values(b).to_vec(),
            Op::Hand { .. } => {
                let p = plan.parent(b);
                boxes.hand(b, memory[p.level][p.index].before.clone());
            }
            Op::Inject { .. } => boxes.inject(b),
            Op::Refill { .. } => boxes.refill(b),
            Op::Release { .. } => memory[b.level][b.index] = Memory::default(),
            _ => unreachable!("the check refuses what belongs to a star's step"),
        }
    }
}

/// The next stage's values from the rates of `stage`, by a box's step `dt`; the rates are added to the sum.
fn combine(values: &mut [f64], m: &mut Memory, stage: usize, dt: f64) {
    /// Values per piece of work: few enough to stay in the processor's nearest memory, so that short loops follow each other.
    const PIECE: usize = 1 << 12;
    let rates = std::mem::take(&mut m.rates);
    let pieces = values.par_chunks_mut(PIECE).zip(m.before.par_chunks(PIECE)).zip(rates.par_chunks(PIECE));
    let c = NODES[stage + 1] * dt;
    let w = WEIGHTS[stage];
    let next = |v: &mut [f64], y: &[f64], k: &[f64]| v.iter_mut().zip(y).zip(k).for_each(|((v, y), k)| *v = y + c * k);
    if stage == 0 {
        pieces.for_each(|((v, y), k)| next(v, y, k));
        m.sum = rates;
    } else if stage + 1 < WEIGHTS.len() {
        pieces.zip(m.sum.par_chunks_mut(PIECE)).for_each(|(((v, y), k), s)| {
            next(v, y, k);
            s.iter_mut().zip(k).for_each(|(s, k)| *s += w * k);
        });
    } else {
        let sum = std::mem::take(&mut m.sum);
        pieces.zip(sum.par_chunks(PIECE)).for_each(|(((v, y), k), s)| {
            v.iter_mut().zip(s).zip(k).for_each(|((v, s), k)| *v = s + k);
            v.iter_mut().zip(y).for_each(|(v, y)| *v = y + dt / 6.0 * *v);
        });
    }
}

mod boxes;
pub(crate) use boxes::{step_one, GridBox, GridBoxes};

#[cfg(test)]
mod tests;
