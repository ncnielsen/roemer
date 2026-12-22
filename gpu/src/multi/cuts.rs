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

    /// The points in both (none: the size of an axis is 0).
    pub fn common(&self, other: &Brick) -> Brick {
        let lo = std::array::from_fn(|a| self.lo[a].max(other.lo[a]));
        Brick { lo, hi: std::array::from_fn(|a| self.hi[a].min(other.hi[a]).max(lo[a])) }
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

/// Which card each block of a level lives on. A level is spread over every card, since levels wait for each other.
pub type Assign = fn(&[Brick], usize) -> Vec<usize>;

/// Neighbours together: the blocks along a space-filling curve (Morton order, box after box, as `blocks` lists the
/// boxes), cut into one part per card so that the fullest card has as few points as possible.
pub fn along_curve(blocks: &[Brick], cards: usize) -> Vec<usize> {
    let key = |b: &Brick| (0..21).fold(0u64, |k, bit| (0..3).fold(k, |k, a| k | ((b.lo[a] / MIN_POINTS) as u64 >> bit & 1) << (3 * bit + 2 - a)));
    // a box ends where the next block starts at the origin again
    let mut order: Vec<(usize, u64, usize)> = Vec::new();
    for (i, b) in blocks.iter().enumerate() {
        let bx = order.last().map_or(0, |o| o.0) + (i > 0 && b.lo == [0; 3]) as usize;
        order.push((bx, key(b), i));
    }
    order.sort();
    // cards filled one after another up to `most` points each
    let fill = |most: usize| {
        let (mut card, mut points, mut card_of) = (0, 0, vec![0; blocks.len()]);
        for &(_, _, i) in &order {
            let p = blocks[i].points();
            if points + p > most {
                (card, points) = (card + 1, 0);
            }
            points += p;
            card_of[i] = card;
        }
        (card < cards).then_some(card_of)
    };
    let largest = blocks.iter().map(Brick::points).max().unwrap_or(0);
    let (mut low, mut high) = (largest, blocks.iter().map(Brick::points).sum::<usize>().max(largest));
    while low < high {
        let middle = (low + high) / 2;
        if fill(middle).is_some() { high = middle } else { low = middle + 1 }
    }
    fill(high).expect("one card holds everything")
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

    /// The fullest card has little more than the mean, and boxes stay whole where they can.
    #[test]
    fn the_curve_shares_the_points() {
        let one = Cuts::new(97, 24).blocks();
        let two: Vec<Brick> = one.iter().chain(&one).copied().collect();
        for blocks in [&one, &two] {
            for cards in [1, 2, 4, 8] {
                let c = along_curve(blocks, cards);
                let share = |k| blocks.iter().zip(&c).filter(|x| *x.1 == k).map(|x| x.0.points()).sum::<usize>() as f64;
                let mean = blocks.iter().map(Brick::points).sum::<usize>() as f64 / cards as f64;
                let fullest = (0..cards).map(share).fold(0.0, f64::max);
                assert!(fullest < 1.07 * mean, "{cards} cards: the fullest has {:.2} of the mean", fullest / mean);
            }
        }
        assert!(along_curve(&two, 2)[..64].iter().all(|&k| k == 0), "one box per card");
    }
}
