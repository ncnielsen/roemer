//! What a run takes on each card, worked out from the blocks alone: every array [`super::BlockedTree`] allocates.

use super::between::{Between, Estimate};
use super::cuts::Brick;
use super::layout::{Interpolation, LevelPlan, Spot};
use super::route::{Copy, Room, ROOMS};
use crate::refine_tree::restrict_offset;

/// Points that travel, from each card to each card.
pub(super) struct Traffic(pub Vec<Vec<usize>>);

impl Traffic {
    pub fn new(cards: usize) -> Self {
        Self(vec![vec![0; cards]; cards])
    }

    fn of(copies: &[Copy], source: &[usize], target: &[usize], cards: usize) -> Self {
        let mut t = Self::new(cards);
        copies.iter().for_each(|c| t.0[source[c.from]][target[c.to]] += 1);
        t
    }

    /// The room of the mail it uses (`route::Post::room`).
    fn room(&self, own: Room) -> Room {
        if (0..self.0.len()).all(|a| (0..self.0.len()).all(|b| a == b || self.0[a][b] == 0)) { Room::Halos } else { own }
    }

    /// Slots of card c's mail (`route::Route`): what it sends to others, then what it receives.
    pub fn slots(&self, c: usize) -> usize {
        let received: usize = self.0.iter().map(|from| from[c]).sum();
        received + self.0[c].iter().sum::<usize>() - self.0[c][c]
    }

    /// Bytes of card c's lists: two indices per point where it is packed and where it is unpacked.
    pub fn lists(&self, c: usize) -> usize {
        8 * (self.0[c].iter().sum::<usize>() + self.0.iter().map(|from| from[c]).sum::<usize>())
    }
}

/// The parent points that the bands of block `s` read, as bricks: those in the first and not in the second; None without a band.
pub(super) fn read_by_band(plan: &LevelPlan, up: &LevelPlan, s: &Spot) -> Option<(Brick, Brick)> {
    let b = &plan.boxes[s.bx];
    let p = &up.boxes[b.parent];
    let (off, w) = (restrict_offset(p.n, p.h, p.origin, b.n, b.origin), b.join.points() as i32);
    // the first point of the stencils (4³, or 6³) of the box's first point `i` along axis a, and one past the last of its last
    let first = |i: usize, a: usize| (off[a] + i as i32 / 2 - (w / 2 - 1)).clamp(0, p.n as i32 - w) as usize;
    let read = |own: &Brick| Brick { lo: std::array::from_fn(|a| first(own.lo[a], a)), hi: std::array::from_fn(|a| first(own.hi[a] - 1, a) + w as usize) };
    // slab by slab, for each side of the box
    let interior = b.interior();
    let mut slabs: Vec<(usize, bool, Brick)> = Vec::new();
    for a in 0..3 {
        for high in [false, true] {
            let mut slab = s.own;
            if high {
                slab.lo[a] = slab.lo[a].max(interior.hi[a]);
            } else {
                slab.hi[a] = slab.hi[a].min(interior.lo[a]);
            }
            if slab.lo[a] < slab.hi[a] {
                slabs.push((a, high, read(&slab)));
            }
        }
    }
    let all = slabs.iter().map(|x| x.2).reduce(|x, y| Brick { lo: std::array::from_fn(|a| x.lo[a].min(y.lo[a])), hi: std::array::from_fn(|a| x.hi[a].max(y.hi[a])) })?;
    let mut rest = all;
    for (a, high, slab) in slabs {
        if high { rest.hi[a] = rest.hi[a].min(slab.lo[a]) } else { rest.lo[a] = rest.lo[a].max(slab.hi[a]) }
    }
    for a in 0..3 {
        rest.hi[a] = rest.hi[a].max(rest.lo[a]);
    }
    Some((all, rest))
}

/// [`bytes`] in a small part of the time, from the bricks alone: within 1 % of it.
pub(super) fn quick_bytes(levels: &[LevelPlan], nf: usize, newrad: bool, cards: usize) -> Vec<u64> {
    let band = |plan: &LevelPlan, up: &LevelPlan, s: &Spot| {
        let (n, w) = (plan.boxes[s.bx].n, plan.boxes[s.bx].join.points());
        Ok(read_by_band(plan, up, s).map(|(all, _)| (4 * (s.own.points() - plan.region(s, true).points() + 3 * n) + 8 * 3 * w * n, all.points())))
    };
    let between = |plan: &LevelPlan, up: &LevelPlan| {
        let e = Estimate::new(plan, up, cards, true);
        Ok([Some(e.after), e.differ.then_some(e.before), Some(e.restricted)].map(|t| t.map(Traffic)))
    };
    with(levels, nf, newrad, cards, band, between).expect("no stencils are made")
}

/// Bytes on each of `cards` cards for a run on `levels` with `nf` fields; `newrad`: the outer boundary has fall-off weights.
pub fn bytes(levels: &[LevelPlan], nf: usize, newrad: bool, cards: usize) -> Result<Vec<u64>, String> {
    let band = |plan: &LevelPlan, up: &LevelPlan, s: &Spot| {
        let interior = plan.boxes[s.bx].interior();
        let ip = Interpolation::new(plan, up, s, false, |i| !interior.contains(i))?;
        Ok(ip.map(|ip| (4 * (ip.at.len() + ip.base.len()) + 8 * ip.weights.len(), ip.patch.points())))
    };
    let between = |plan: &LevelPlan, up: &LevelPlan| {
        let (b, own, above) = (Between::new(plan, up)?, plan.cards(), up.cards());
        Ok([Some(Traffic::of(&b.patches, &above, &own, cards)), b.from_halos.map(|c| Traffic::of(&c, &above, &own, cards)), Some(Traffic::of(&b.restriction, &own, &Between::targets(up), cards))])
    };
    with(levels, nf, newrad, cards, band, between)
}

/// `band`: bytes of the lists of a block's band and points of its patch; `between`: what goes from card to card between a level and the
/// one above, the parents' state after a step, before it if that takes another way, and the restriction.
fn with(
    levels: &[LevelPlan], nf: usize, newrad: bool, cards: usize, band: impl Fn(&LevelPlan, &LevelPlan, &Spot) -> Result<Option<(usize, usize)>, String>,
    between: impl Fn(&LevelPlan, &LevelPlan) -> Result<[Option<Traffic>; 3], String>,
) -> Result<Vec<u64>, String> {
    let mut held = vec![0usize; cards];
    // the most that any level needs, per card: the two stage arrays, the sums, the mail's rooms (in values)
    let mut most = vec![[0usize; 3 + ROOMS.len()]; cards];
    for (l, plan) in levels.iter().enumerate() {
        let has_children: Vec<bool> = (0..plan.boxes.len()).map(|i| levels.get(l + 1).is_some_and(|f| f.boxes.iter().any(|b| b.parent == i))).collect();
        let up = l.checked_sub(1).map(|u| &levels[u]);
        let mut here = vec![[0usize; 3 + ROOMS.len()]; cards];
        for s in &plan.spots {
            let stored = s.stored.points();
            let old = if has_children[s.bx] { nf * stored } else { 1 };
            let weights = if l == 0 && newrad { s.own.points() } else { 1 };
            held[s.card] += 8 * (nf * stored + old + weights);
            let region = plan.region(s, l > 0);
            here[s.card][0] += nf * stored;
            here[s.card][1] += if has_children[s.bx] { 0 } else { nf * stored };
            here[s.card][2] += nf * region.points();
            if let Some(up) = up.filter(|_| region != s.own) && let Some((lists, patch)) = band(plan, up, s)? {
                held[s.card] += lists + 8 * 3 * nf * patch;
            }
        }
        // the exchanges: their lists, and the room they need in the mail
        let mut exchanges = vec![(Traffic(super::model::halos(plan, cards)), Room::Halos)];
        // (the state before, where it goes the same way, has the same lists but a room of its own)
        let mut twice = false;
        if let Some(up) = up {
            let all = between(plan, up)?;
            twice = all[1].is_none();
            exchanges.extend(all.into_iter().zip([Room::After, Room::Before, Room::Restricted]).filter_map(|(t, room)| Some((t?, room))));
        }
        for c in 0..cards {
            for (t, own) in &exchanges {
                held[c] += t.lists(c);
                let also = (twice && *own == Room::After).then_some(Room::Before);
                for own in [Some(*own), also].into_iter().flatten() {
                    let room = 3 + t.room(own) as usize;
                    here[c][room] = here[c][room].max(nf * t.slots(c));
                }
            }
            for (m, h) in most[c].iter_mut().zip(here[c]) {
                *m = (*m).max(h);
            }
        }
    }
    Ok(held.iter().zip(&most).map(|(h, m)| (h + 8 * m.iter().map(|v| v.max(&1)).sum::<usize>()) as u64).collect())
}

/// The plans of `levels` levels that `plan` (level, speeds) makes for `speeds`; where a card would hold more than its `room` in
/// bytes, with lower ones for it on some levels, one after the other, always where that helps most. None if that does not lead
/// to shares that fit.
pub(super) fn fitting(levels: usize, plan: impl Fn(usize, &[f64]) -> LevelPlan, speeds: &[f64], room: &[u64], nf: usize, newrad: bool) -> Option<Vec<LevelPlan>> {
    let points = |p: &LevelPlan| (0..room.len()).map(|c| p.spots.iter().filter(|s| s.card == c).map(|s| s.stored.points()).sum::<usize>() as f64).collect::<Vec<_>>();
    // how full the fullest card is, and which it is
    let fullest = |held: &[f64]| held.iter().zip(room).map(|(h, r)| h / *r as f64).enumerate().max_by(|a, b| a.1.total_cmp(&b.1)).expect("a card");
    let mut weights = vec![speeds.to_vec(); levels];
    let mut plans: Vec<LevelPlan> = (0..levels).map(|l| plan(l, speeds)).collect();
    for _ in 0..100 {
        let held: Vec<f64> = quick_bytes(&plans, nf, newrad, room.len()).iter().map(|&b| b as f64).collect();
        let (full, most) = fullest(&held);
        if most <= 1.0 {
            return Some(plans);
        }
        let per_point = held.iter().sum::<f64>() / plans.iter().flat_map(&points).sum::<f64>();
        // the next smaller share of that card on each level (blocks are whole, so a slightly lower weight may change nothing)
        let smaller = |l: usize| {
            let (mut w, now) = (weights[l].clone(), points(&plans[l]));
            (0..40).find_map(|_| {
                w[full] *= 0.93;
                let p = plan(l, &w);
                let then = points(&p);
                let after: Vec<f64> = (0..room.len()).map(|c| held[c] + per_point * (then[c] - now[c])).collect();
                (then[full] < now[full]).then(|| (fullest(&after).1, l, w.clone(), p))
            })
        };
        match (0..levels).filter_map(smaller).min_by(|a, b| a.0.total_cmp(&b.0)) {
            Some((after, l, w, p)) if after < most => (weights[l], plans[l]) = (w, p),
            _ => break,
        }
    }
    None
}
