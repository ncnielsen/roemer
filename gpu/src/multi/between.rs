//! What travels between a level and its parent's, as lists of points: [`super::BlockedTree`] sends them, the memory estimate and the
//! planner's tests count them. Index arithmetic only.

use super::cuts::Brick;
use super::layout::{Interpolation, LevelPlan, Spot};
use super::memory::read_by_band;
use super::model::Traffic;
use super::route::Copy;
use crate::refine_tree::restrict_offset;

/// The copies between a level (`level`) and the one above (`up`).
#[derive(Debug, Default)]
pub struct Between {
    /// A state of the parents into the patches that the bands are interpolated from: from each point's owner.
    pub patches: Vec<Copy>,
    /// The same once the parents' halos are filled: from a block of the patch's own card wherever one stores the point. None: no
    /// different.
    pub from_halos: Option<Vec<Copy>>,
    /// The children's points into the parents' at the same places; and, as targets after all blocks of `up`, those that go to
    /// another card into the halos that hold copies of them ([`Between::targets`]).
    pub restriction: Vec<Copy>,
}

impl Between {
    pub fn new(level: &LevelPlan, up: &LevelPlan) -> Result<Self, String> {
        let mut b = Self { restriction: level.restriction(up), ..Self::default() };
        let mut mended = Vec::new();
        for c in b.restriction.iter().filter(|c| level.spots[c.from].card != up.spots[c.to].card) {
            let owner = &up.spots[c.to];
            let i = owner.stored.point(c.to_at);
            let copies = up.spots.iter().enumerate().filter(|(t, s)| *t != c.to && s.bx == owner.bx && s.stored.contains(i));
            mended.extend(copies.map(|(t, s)| Copy { to: up.spots.len() + t, to_at: s.stored.index(i), ..*c }));
        }
        b.restriction.extend(mended);
        let mut near = Vec::new();
        for (s, spot) in level.spots.iter().enumerate() {
            let bx = &level.boxes[spot.bx];
            let interior = bx.interior();
            if let Some(ip) = Interpolation::new(level, up, spot, false, |i| !interior.contains(i)).map_err(|e| format!("box at {:?}: {e}", bx.origin))? {
                b.patches.extend(ip.copies(up, bx.parent, s));
                let own_card = |c: Copy| {
                    let from = &up.spots[c.from];
                    if from.card == spot.card {
                        return c;
                    }
                    let i = from.stored.point(c.at);
                    let holds = up.spots.iter().position(|o| o.bx == from.bx && o.card == spot.card && o.stored.contains(i));
                    holds.map_or(c, |o| Copy { from: o, at: up.spots[o].stored.index(i), ..c })
                };
                near.extend(ip.copies(up, bx.parent, s).map(own_card));
            }
        }
        b.from_halos = (near != b.patches).then_some(near);
        Ok(b)
    }

    /// The card of every target of [`Between::restriction`].
    pub fn targets(up: &LevelPlan) -> Vec<usize> {
        [up.cards(), up.cards()].concat()
    }
}

/// The points of `up` that block `s` of `level` is restricted into.
pub fn restricted(level: &LevelPlan, up: &LevelPlan, s: &Spot) -> Brick {
    let b = &level.boxes[s.bx];
    let p = &up.boxes[b.parent];
    let off = restrict_offset(p.n, p.h, p.origin, b.n, b.origin);
    // every second point of the block that is restricted
    let (first, last) = b.given_back();
    let end = |a: usize| last.min(s.own.hi[a]);
    let lo: [usize; 3] = std::array::from_fn(|a| (off[a] + first.max(s.own.lo[a]).div_ceil(2) as i32) as usize);
    Brick { lo, hi: std::array::from_fn(|a| ((off[a] + end(a).div_ceil(2) as i32) as usize).max(lo[a])) }
}

/// The points of [`Between`]'s lists from card to card, counted from bricks (a small part of the time).
#[derive(Debug)]
pub(super) struct Estimate {
    /// [`Between::patches`]; the same once the parents' halos are filled, and whether that differs; [`Between::restriction`].
    pub after: Traffic,
    pub before: Traffic,
    pub differ: bool,
    pub restricted: Traffic,
}

impl Estimate {
    /// `near`: also what stays on its card (else some of it).
    pub fn new(level: &LevelPlan, up: &LevelPlan, cards: usize, near: bool) -> Self {
        let none = || vec![vec![0; cards]; cards];
        let mut e = Self { after: none(), before: none(), differ: false, restricted: none() };
        for s in &level.spots {
            let parent = level.boxes[s.bx].parent;
            let above = || up.spots.iter().filter(|o| o.bx == parent);
            if !near && above().all(|o| o.card == s.card) {
                continue;
            }
            let wanted = |o: &&Spot| near || o.card != s.card;
            let to = restricted(level, up, s);
            for o in above().filter(wanted) {
                let part = o.own.common(&to);
                let points = part.points();
                if points == 0 {
                    continue;
                }
                e.restricted[s.card][o.card] += points;
                if o.card != s.card {
                    for t in above().filter(|t| t.own != o.own) {
                        e.restricted[s.card][t.card] += t.stored.common(&part).points();
                    }
                }
            }
            let Some((all, rest)) = read_by_band(level, up, s) else { continue };
            for o in above().filter(wanted) {
                let (a, b) = (o.own.common(&all), o.own.common(&rest));
                let points = a.points() - b.points();
                if points == 0 {
                    continue;
                }
                let held = if o.card == s.card { 0 } else { above().filter(|q| q.card == s.card).map(|q| q.stored.common(&a).points() - q.stored.common(&b).points()).sum::<usize>().min(points) };
                e.after[o.card][s.card] += points;
                e.before[o.card][s.card] += points - held;
                e.before[s.card][s.card] += held;
                e.differ |= held > 0;
            }
        }
        e
    }
}

/// Points that travel, and those of them that go to another card.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Count {
    pub all: usize,
    pub crossing: usize,
}

impl Count {
    /// `source`, `target`: the cards of the blocks.
    pub fn of(copies: &[Copy], source: &[usize], target: &[usize]) -> Self {
        Self { all: copies.len(), crossing: copies.iter().filter(|c| source[c.from] != target[c.to]).count() }
    }

    pub fn times(self, k: usize) -> Self {
        Self { all: k * self.all, crossing: k * self.crossing }
    }

    pub fn plus(self, o: Self) -> Self {
        Self { all: self.all + o.all, crossing: self.crossing + o.crossing }
    }
}

/// Points between levels in a coarse step: per parent step its two states (a third if the bands are filled again) and one restriction. (What a first step, or one after a
/// move, sends besides is not in it.)
pub fn in_a_step(plans: &[LevelPlan]) -> Result<Count, String> {
    let level = |l: usize| {
        let b = Between::new(&plans[l], &plans[l - 1])?;
        let (up, own) = (plans[l - 1].cards(), plans[l].cards());
        let after = Count::of(&b.patches, &up, &own).times(if plans[l].refills() { 2 } else { 1 });
        let states = after.plus(Count::of(b.from_halos.as_ref().unwrap_or(&b.patches), &up, &own));
        // (halos that are mended: counted where they cross, but not as points passed on)
        let back = Count::of(&b.restriction, &own, &Between::targets(&plans[l - 1]));
        let all = b.restriction.iter().filter(|c| c.to < up.len()).count();
        Ok::<_, String>(states.plus(Count { all, ..back }).times(1 << (l - 1)))
    };
    (1..plans.len()).map(level).try_fold(Count::default(), |sum, c| Ok(sum.plus(c?)))
}
