//! A refinement level in blocks, and the points that travel within it and between levels. Index arithmetic only:
//! it says which value goes where, as `RefinedTree` does on whole boxes.

use super::cuts::{Assign, Brick, Cuts};
use super::route::Copy;
use crate::refine_tree::{restrict_offset, stencil_values, RESTRICT_FROM};
use crate::BAND;

/// One box: points per side, spacing, centre, and its parent on the level above.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BoxAt {
    pub n: usize,
    pub h: f64,
    pub origin: [f64; 3],
    pub parent: usize,
}

impl BoxAt {
    /// The points at least `BAND` from the faces.
    pub fn interior(&self) -> Brick {
        Brick { lo: [BAND; 3], hi: [self.n - BAND; 3] }
    }
}

/// One block: its box, its card, the points it owns and those it stores.
#[derive(Clone, Copy, Debug)]
pub struct Spot {
    pub bx: usize,
    pub card: usize,
    pub own: Brick,
    pub stored: Brick,
}

/// A level: its boxes, and their blocks box after box.
#[derive(Clone, Debug)]
pub struct LevelPlan {
    pub boxes: Vec<BoxAt>,
    pub spots: Vec<Spot>,
    cuts: Vec<Cuts>,
    /// The first block of each box.
    first: Vec<usize>,
}

impl LevelPlan {
    /// The points per side a block should have: `asked`, or about 48, or 32 when that gives fewer blocks than cards; on
    /// one card the boxes stay whole.
    pub fn block_points(asked: Option<usize>, boxes: &[BoxAt], cards: usize) -> usize {
        let blocks = |target| boxes.iter().map(|b| Cuts::new(b.n, target).blocks().len()).sum::<usize>();
        asked.unwrap_or(if cards == 1 { usize::MAX } else if blocks(48) >= cards { 48 } else { 32 })
    }

    /// `boxes` in blocks of about `asked` points per side ([`LevelPlan::block_points`]), spread over the cards.
    pub fn new(boxes: Vec<BoxAt>, asked: Option<usize>, assign: Assign, cards: usize) -> Self {
        let target = Self::block_points(asked, &boxes, cards);
        let cuts: Vec<Cuts> = boxes.iter().map(|b| Cuts::new(b.n, target)).collect();
        let (mut own, mut of, mut first) = (Vec::new(), Vec::new(), Vec::new());
        for (i, c) in cuts.iter().enumerate() {
            first.push(own.len());
            own.extend(c.blocks());
            of.resize(own.len(), i);
        }
        let card = assign(&own, cards);
        let spots = own.iter().zip(&of).zip(&card).map(|((own, &bx), &card)| Spot { bx, card, own: *own, stored: cuts[bx].stored(own) }).collect();
        Self { boxes, spots, cuts, first }
    }

    pub fn cards(&self) -> Vec<usize> {
        self.spots.iter().map(|s| s.card).collect()
    }

    /// The block that owns point `i` of box `bx`, and the point's place in its storage.
    pub fn place(&self, bx: usize, i: [usize; 3]) -> (usize, usize) {
        let b = self.first[bx] + self.cuts[bx].owner(i);
        (b, self.spots[b].stored.index(i))
    }

    /// The copy of point `i` of box `bx` to storage index `to_at` of block `to`.
    pub fn copy(&self, bx: usize, i: [usize; 3], to: usize, to_at: usize) -> Copy {
        let (from, at) = self.place(bx, i);
        Copy { from, at, to, to_at }
    }

    /// Every halo point from its owner.
    pub fn halos(&self) -> Vec<Copy> {
        let halo = |(b, s): (usize, &Spot)| {
            let s = *s;
            s.stored.iter().filter(move |&i| !s.own.contains(i)).map(move |i| self.copy(s.bx, i, b, s.stored.index(i)))
        };
        self.spots.iter().enumerate().flat_map(halo).collect()
    }

    /// The restriction of this level's boxes into their parents (`up`): the points `rf_restrict` copies.
    pub fn restriction(&self, up: &LevelPlan) -> Vec<Copy> {
        let mut copies = Vec::new();
        for (c, b) in self.boxes.iter().enumerate() {
            let p = &up.boxes[b.parent];
            let off = restrict_offset(p.n, p.h, p.origin, b.n, b.origin);
            let even = |s: &Spot, a: usize| (RESTRICT_FROM.max(s.own.lo[a])..(b.n - RESTRICT_FROM.min(b.n)).min(s.own.hi[a])).filter(|i| i % 2 == 0).collect::<Vec<_>>();
            for (k, s) in self.spots.iter().enumerate().filter(|(_, s)| s.bx == c) {
                let axes: [Vec<usize>; 3] = std::array::from_fn(|a| even(s, a));
                for &x in &axes[0] {
                    for &y in &axes[1] {
                        for &z in &axes[2] {
                            let i = [x, y, z];
                            let (to, to_at) = up.place(b.parent, std::array::from_fn(|a| (off[a] + (i[a] / 2) as i32) as usize));
                            copies.push(Copy { from: k, at: s.stored.index(i), to, to_at });
                        }
                    }
                }
            }
        }
        copies
    }
}

/// Interpolation of some points of one block from its box's parent: the points, the parent points their 4³ stencils read
/// (a brick of the parent, of which only `needed` are filled), and the stencils per axis (`refine_tree::stencil_values`).
pub struct Interpolation {
    /// Storage indices of the points.
    pub at: Vec<i32>,
    pub patch: Brick,
    needed: Vec<[usize; 3]>,
    pub base: Vec<i32>,
    pub weights: Vec<f64>,
}

impl Interpolation {
    /// For the points `i` of spot `s` of `level` with `wanted(i)`; None if there are none. `every`: any point of the
    /// box may be wanted (a moved box), not only its band.
    pub fn new(level: &LevelPlan, up: &LevelPlan, s: &Spot, every: bool, wanted: impl Fn([usize; 3]) -> bool) -> Result<Option<Self>, String> {
        let points: Vec<[usize; 3]> = s.own.iter().filter(|&i| wanted(i)).collect();
        if points.is_empty() {
            return Ok(None);
        }
        let b = &level.boxes[s.bx];
        let p = &up.boxes[b.parent];
        let (base, weights) = stencil_values(b.n, b.h, b.origin, p.n, p.h, p.origin, every)?;
        let first = |i: [usize; 3]| -> [usize; 3] { std::array::from_fn(|a| base[a * b.n + i[a]] as usize) };
        let (mut lo, mut hi) = ([usize::MAX; 3], [0; 3]);
        for f in points.iter().map(|&i| first(i)) {
            for a in 0..3 {
                lo[a] = lo[a].min(f[a]);
                hi[a] = hi[a].max(f[a] + 4);
            }
        }
        let patch = Brick { lo, hi };
        let mut read = vec![false; patch.points()];
        for f in points.iter().map(|&i| first(i)) {
            for i in (Brick { lo: f, hi: f.map(|v| v + 4) }).iter() {
                read[patch.index(i)] = true;
            }
        }
        let needed = patch.iter().filter(|&i| read[patch.index(i)]).collect();
        Ok(Some(Self { at: points.iter().map(|&i| s.stored.index(i) as i32).collect(), patch, needed, base, weights }))
    }

    /// The copies that fill the patch of block `b` (a block of box `parent`'s child) from the level above.
    pub fn copies<'a>(&'a self, up: &'a LevelPlan, parent: usize, b: usize) -> impl Iterator<Item = Copy> + 'a {
        self.needed.iter().map(move |&i| up.copy(parent, i, b, self.patch.index(i)))
    }
}
