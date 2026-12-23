//! What a run takes on each card, worked out from the blocks alone: every array [`super::BlockedTree`] allocates.

use super::between::Between;
use super::layout::{Interpolation, LevelPlan};
use super::route::{Copy, Room, ROOMS};

/// Points that travel, from each card to each card.
struct Traffic(Vec<Vec<usize>>);

impl Traffic {
    fn new(cards: usize) -> Self {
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
    fn slots(&self, c: usize) -> usize {
        let received: usize = self.0.iter().map(|from| from[c]).sum();
        received + self.0[c].iter().sum::<usize>() - self.0[c][c]
    }

    /// Bytes of card c's lists: two indices per point where it is packed and where it is unpacked.
    fn lists(&self, c: usize) -> usize {
        8 * (self.0[c].iter().sum::<usize>() + self.0.iter().map(|from| from[c]).sum::<usize>())
    }
}

/// Bytes on each of `cards` cards for a run on `levels` with `nf` fields; `newrad`: the outer boundary has fall-off weights.
pub fn bytes(levels: &[LevelPlan], nf: usize, newrad: bool, cards: usize) -> Result<Vec<u64>, String> {
    let mut held = vec![0usize; cards];
    // the most that any level needs, per card: the two stage arrays, the sums, the mail's rooms (in values)
    let mut most = vec![[0usize; 3 + ROOMS.len()]; cards];
    for (l, plan) in levels.iter().enumerate() {
        let has_children: Vec<bool> = (0..plan.boxes.len()).map(|i| levels.get(l + 1).is_some_and(|f| f.boxes.iter().any(|b| b.parent == i))).collect();
        let mut here = vec![[0usize; 3 + ROOMS.len()]; cards];
        let mut halos = Traffic::new(cards);
        for s in &plan.spots {
            let (bx, stored) = (&plan.boxes[s.bx], s.stored.points());
            let old = if has_children[s.bx] { nf * stored } else { 1 };
            let weights = if l == 0 && newrad { s.own.points() } else { 1 };
            held[s.card] += 8 * (nf * stored + old + weights);
            let region = plan.region(s, l > 0);
            here[s.card][0] += nf * stored;
            here[s.card][1] += if has_children[s.bx] { 0 } else { nf * stored };
            here[s.card][2] += nf * region.points();
            for o in plan.spots.iter().filter(|o| o.bx == s.bx && o.own != s.own) {
                halos.0[o.card][s.card] += s.stored.common(&o.own).points();
            }
            let Some(up) = l.checked_sub(1).map(|u| &levels[u]) else { continue };
            if region == s.own {
                continue;
            }
            let interior = bx.interior();
            if let Some(ip) = Interpolation::new(plan, up, s, false, |i| !interior.contains(i))? {
                held[s.card] += 4 * (ip.at.len() + ip.base.len()) + 8 * (ip.weights.len() + 3 * nf * ip.patch.points());
            }
        }
        // the exchanges: their lists, and the room they need in the mail
        let (mut posts, mut held_twice) = (vec![(halos, Room::Halos)], Vec::new());
        if let Some(up) = l.checked_sub(1).map(|u| &levels[u]) {
            let (between, own, above) = (Between::new(plan, up)?, plan.cards(), up.cards());
            posts.push((Traffic::of(&between.patches, &above, &own, cards), Room::After));
            match &between.from_halos {
                Some(copies) => posts.push((Traffic::of(copies, &above, &own, cards), Room::Before)),
                // the same lists, a room of its own
                None => held_twice.push((Traffic::of(&between.patches, &above, &own, cards), Room::Before)),
            }
            posts.push((Traffic::of(&between.restriction, &own, &Between::targets(up), cards), Room::Restricted));
        }
        for c in 0..cards {
            for (lists, (t, own)) in posts.iter().map(|p| (true, p)).chain(held_twice.iter().map(|p| (false, p))) {
                held[c] += if lists { t.lists(c) } else { 0 };
                let room = 3 + t.room(*own) as usize;
                here[c][room] = here[c][room].max(nf * t.slots(c));
            }
            for (m, h) in most[c].iter_mut().zip(here[c]) {
                *m = (*m).max(h);
            }
        }
    }
    Ok(held.iter().zip(&most).map(|(h, m)| (h + 8 * m.iter().map(|v| v.max(&1)).sum::<usize>()) as u64).collect())
}
