//! A box cut into blocks: who owns which point, and which points travel between blocks. Index arithmetic only.
//!
//! Every point has one owner. A block stores its own points and a halo of [`HALO`] round them (none beyond the box's
//! faces); halo points are copies of their owners' values.

use crate::BAND;

/// Halo width: the stencils and the dissipation reach 3 points.
pub const HALO: usize = 3;
/// No block is thinner: the outer band's one-sided stencils, and the interior neighbour a band point takes its NewRad
/// correction from, then lie in the block (or its halo) that owns the band point.
pub const MIN_POINTS: usize = 2 * BAND + 2;

/// A brick of grid points: lo ≤ index < hi on each axis.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Brick {
    pub lo: [usize; 3],
    pub hi: [usize; 3],
}

impl Brick {
    pub fn size(&self) -> [usize; 3] {
        std::array::from_fn(|a| self.hi[a] - self.lo[a])
    }

    pub fn points(&self) -> usize {
        self.size().iter().product()
    }

    pub fn contains(&self, i: [usize; 3]) -> bool {
        (0..3).all(|a| (self.lo[a]..self.hi[a]).contains(&i[a]))
    }

    /// Place of the global point `i` in this brick's storage.
    pub fn index(&self, i: [usize; 3]) -> usize {
        let s = self.size();
        ((i[0] - self.lo[0]) * s[1] + i[1] - self.lo[1]) * s[2] + i[2] - self.lo[2]
    }

    /// The points in storage order.
    pub fn iter(self) -> impl Iterator<Item = [usize; 3]> {
        let Brick { lo, hi } = self;
        (lo[0]..hi[0]).flat_map(move |x| (lo[1]..hi[1]).flat_map(move |y| (lo[2]..hi[2]).map(move |z| [x, y, z])))
    }
}

/// The cuts of a box of n points per side, the same on every axis.
#[derive(Clone, Debug)]
pub struct Cuts {
    n: usize,
    /// First point of every piece, then n.
    starts: Vec<usize>,
}

impl Cuts {
    /// Nearly equal pieces of about `target` points per side.
    pub fn new(n: usize, target: usize) -> Self {
        let most = (n / MIN_POINTS).max(1);
        let k = ((n as f64 / target.max(1) as f64).round() as usize).clamp(1, most);
        Self { n, starts: (0..=k).map(|i| i * n / k).collect() }
    }

    /// The points each block owns; the last axis runs fastest.
    pub fn blocks(&self) -> Vec<Brick> {
        let k = self.starts.len() - 1;
        let piece = |c: [usize; 3]| Brick { lo: c.map(|i| self.starts[i]), hi: c.map(|i| self.starts[i + 1]) };
        Brick { lo: [0; 3], hi: [k; 3] }.iter().map(piece).collect()
    }

    /// The block (its place in [`Cuts::blocks`]) that owns the point `i`.
    pub fn owner(&self, i: [usize; 3]) -> usize {
        let k = self.starts.len() - 1;
        let c = i.map(|v| self.starts.partition_point(|&s| s <= v) - 1);
        (c[0] * k + c[1]) * k + c[2]
    }

    /// The points stored for a block: its own and the halo.
    pub fn stored(&self, own: &Brick) -> Brick {
        Brick { lo: own.lo.map(|v| v.saturating_sub(HALO)), hi: own.hi.map(|v| (v + HALO).min(self.n)) }
    }
}

/// Points copied between a block's storage and its card's mail: storage index and slot, one pair per point.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Slots {
    pub at: Vec<i32>,
    pub slot: Vec<i32>,
}

/// The slots `from_slot`.. of card `from`'s outgoing mail become `to_slot`.. of card `to`'s incoming mail.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Message {
    pub from: usize,
    pub to: usize,
    pub from_slot: usize,
    pub to_slot: usize,
    pub points: usize,
}

/// One halo exchange of a box: every block packs, the messages travel (one per pair of cards), every block unpacks.
#[derive(Clone, Debug)]
pub struct Exchange {
    /// Per block: the points others need from it, and its own halo.
    pub pack: Vec<Slots>,
    pub unpack: Vec<Slots>,
    pub messages: Vec<Message>,
    /// Slots of each card's outgoing and incoming mail.
    pub outgoing: Vec<usize>,
    pub incoming: Vec<usize>,
}

impl Exchange {
    /// The exchange of `cuts`' blocks when block b lives on card `card_of[b]` of `cards`.
    pub fn new(cuts: &Cuts, card_of: &[usize], cards: usize) -> Self {
        let blocks = cuts.blocks();
        let stored: Vec<Brick> = blocks.iter().map(|b| cuts.stored(b)).collect();
        // per pair of cards (from · cards + to): (source block, index there, target block, index there)
        let mut pairs = vec![Vec::new(); cards * cards];
        for (b, own) in blocks.iter().enumerate() {
            for i in stored[b].iter().filter(|&i| !own.contains(i)) {
                let s = cuts.owner(i);
                pairs[card_of[s] * cards + card_of[b]].push((s, stored[s].index(i), b, stored[b].index(i)));
            }
        }
        let none = vec![Slots::default(); blocks.len()];
        let mut x = Self { pack: none.clone(), unpack: none, messages: Vec::new(), outgoing: vec![0; cards], incoming: vec![0; cards] };
        for (k, points) in pairs.iter().enumerate().filter(|(_, p)| !p.is_empty()) {
            let (from, to) = (k / cards, k % cards);
            let m = Message { from, to, from_slot: x.outgoing[from], to_slot: x.incoming[to], points: points.len() };
            for (j, &(s, at_s, b, at_b)) in points.iter().enumerate() {
                x.pack[s].at.push(at_s as i32);
                x.pack[s].slot.push((m.from_slot + j) as i32);
                x.unpack[b].at.push(at_b as i32);
                x.unpack[b].slot.push((m.to_slot + j) as i32);
            }
            x.outgoing[from] += m.points;
            x.incoming[to] += m.points;
            x.messages.push(m);
        }
        x
    }
}

/// Blocks in order, in equal contiguous parts, one per card.
pub fn contiguous(blocks: usize, cards: usize) -> Vec<usize> {
    (0..blocks).map(|b| b * cards / blocks).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every point has one owner, blocks are at least MIN_POINTS thick, and about as large as asked.
    #[test]
    fn cuts_cover_the_box_once() {
        for (n, target, k) in [(33, 8, 4), (33, 11, 3), (33, 16, 2), (33, 33, 1), (97, 48, 2), (193, 48, 4), (33, 1, 4), (9, 8, 1)] {
            let c = Cuts::new(n, target);
            let b = c.blocks();
            assert_eq!(b.len(), k * k * k, "n = {n}, target {target}");
            assert_eq!(b.iter().map(Brick::points).sum::<usize>(), n * n * n);
            assert!(b.iter().all(|b| b.size().iter().all(|&s| s >= MIN_POINTS)));
            for i in (Brick { lo: [0; 3], hi: [n; 3] }).iter().step_by(7) {
                assert!(b[c.owner(i)].contains(i));
            }
        }
    }

    /// After an exchange every halo point holds its owner's value, whatever the assignment (the messages carried out
    /// on global indices).
    #[test]
    fn an_exchange_fills_every_halo() {
        let c = Cuts::new(33, 11);
        let blocks = c.blocks();
        let global = |b: usize, at: i32| c.stored(&blocks[b]).iter().nth(at as usize).unwrap();
        for card_of in [contiguous(27, 3), (0..27).map(|b| b % 2).collect()] {
            let x = Exchange::new(&c, &card_of, 3);
            let mut out: Vec<Vec<Option<[usize; 3]>>> = x.outgoing.iter().map(|&m| vec![None; m]).collect();
            for b in 0..27 {
                for (&at, &s) in x.pack[b].at.iter().zip(&x.pack[b].slot).step_by(13) {
                    out[card_of[b]][s as usize] = Some(global(b, at));
                }
            }
            for b in 0..27 {
                assert_eq!(x.unpack[b].at.len(), c.stored(&blocks[b]).points() - blocks[b].points());
                for (&at, &s) in x.unpack[b].at.iter().zip(&x.unpack[b].slot).step_by(5) {
                    let m = x.messages.iter().find(|m| m.to == card_of[b] && (m.to_slot..m.to_slot + m.points).contains(&(s as usize))).unwrap();
                    if let Some(i) = out[m.from][s as usize - m.to_slot + m.from_slot] {
                        assert_eq!(i, global(b, at));
                    }
                }
            }
        }
    }
}
