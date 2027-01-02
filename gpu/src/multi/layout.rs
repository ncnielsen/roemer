//! A refinement level in blocks, and the points that travel within it and between levels. Index arithmetic only:
//! it says which value goes where, as `RefinedTree` does on whole boxes.

use super::between::restricted;
use super::cuts::{along_curve, Assign, Brick, Cuts, HALO};
use super::machine::Machine;
use super::model::{self, Among};
use super::route::Copy;
use super::stage::Equations;
use crate::refine_tree::{restrict_offset, stencil_values};
use crate::BAND;
use roemer_core::mesh::join::{Edges, JoinOrder};

/// How boxes are cut and spread.
#[derive(Clone, Copy, Debug)]
pub struct Options {
    /// About this many points per side of a block; None: the quickest cuts by the model, for one level [`model::choose`], for a run
    /// `planner::plan`.
    pub block_points: Option<usize>,
    pub assign: Assign,
    /// Blocks next to another card's are computed in pieces ([`LevelPlan::pieces`]); None: where the model finds it quicker.
    pub pieces: Option<bool>,
    /// The equations the cards are timed with; None: the default ones. (With others than the run's the stages are compiled twice.)
    pub equations: Option<Equations>,
}

impl Default for Options {
    fn default() -> Self {
        Self { block_points: None, assign: along_curve, pieces: None, equations: None }
    }
}

/// One box: points per side, spacing, centre, and its parent on the level above.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BoxAt {
    pub n: usize,
    pub h: f64,
    pub origin: [f64; 3],
    pub parent: usize,
    /// How it takes values from its parent, and what its parent takes back.
    pub join: JoinOrder,
    pub edges: Edges,
}

impl BoxAt {
    /// The points at least `BAND` from the faces.
    pub fn interior(&self) -> Brick {
        Brick { lo: [BAND; 3], hi: [self.n - BAND; 3] }
    }

    /// Along each axis the first of its points that its parent takes, and one past the last.
    pub fn given_back(&self) -> (usize, usize) {
        let from = self.edges.copied_from();
        (from, self.n.saturating_sub(from))
    }

    /// The work of filling a point of its band, over that with 4 points per axis, for which the cards are measured: the points read.
    pub fn band_work(&self) -> f64 {
        (self.join.points() as f64 / 4.0).powi(3)
    }
}

/// One block: its box, its card, the points it owns and those it stores.
#[derive(Clone, Copy, Debug, PartialEq)]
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
    pub(super) cuts: Vec<Cuts>,
    /// The first block of each box.
    first: Vec<usize>,
    /// Whether [`LevelPlan::pieces`] divides blocks.
    pub in_pieces: bool,
    /// Points restricted from a finer block of another card ([`LevelPlan::expect`]): their owners, and where.
    missing: Vec<(usize, Brick)>,
}

/// The points a stage of one block computes: first those that need nothing from another card, while the mail travels; those
/// that read what the finer level's blocks on other cards restrict, which may still be under way at the start of a step; then
/// the others.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Pieces {
    pub inner: Option<Brick>,
    pub restricted: Option<Brick>,
    pub border: Vec<Brick>,
}

/// Per axis, whether the border has a slab on the low and on the high side.
pub(super) type Border = [[bool; 2]; 3];

/// The slabs that keep the inner points away from the halos in these directions (-1, 0, 1 per axis). At a corner (all three
/// axes) no stencil reads the halo.
pub(super) fn border(directions: impl Iterator<Item = [i32; 3]>) -> Border {
    let mut sides: Vec<[i32; 3]> = directions.filter(|d| d.contains(&0)).collect();
    // faces first: they mostly cover the edges
    sides.sort_by_key(|d| d.iter().filter(|v| **v != 0).count());
    let mut cut = [[false; 2]; 3];
    for d in sides {
        let axes = || (0..3).filter(|&a| d[a] != 0);
        if !axes().any(|a| cut[a][(d[a] > 0) as usize]) {
            let a = axes().next().expect("another block");
            cut[a][(d[a] > 0) as usize] = true;
        }
    }
    cut
}

impl Pieces {
    /// `region` of a block that owns `own`, divided by these slabs (as thick as the halo); whole if it is not to be divided or
    /// nothing else would be left.
    pub(super) fn new(own: &Brick, region: Brick, cut: Border, divided: bool) -> Self {
        if cut == [[false; 2]; 3] {
            return Self { inner: Some(region), ..Self::default() };
        }
        let (mut rest, mut border) = (region, Vec::new());
        for (a, [low, high]) in cut.into_iter().enumerate() {
            if low {
                let at = own.lo[a] + HALO;
                let mut slab = rest;
                (slab.hi[a], rest.lo[a]) = (at, at);
                border.push(slab);
            }
            if high {
                let at = own.hi[a] - HALO;
                let mut slab = rest;
                (slab.lo[a], rest.hi[a]) = (at, at);
                border.push(slab);
            }
        }
        // (a block is at least 8 points thick, so slabs on both sides leave something; a band may not)
        if !divided || (0..3).any(|a| rest.lo[a] >= rest.hi[a]) {
            return Self { border: vec![region], ..Self::default() };
        }
        border.retain(|b| b.points() > 0);
        Self { inner: Some(rest), restricted: None, border }
    }

    pub fn iter(&self) -> impl Iterator<Item = &Brick> {
        self.inner.iter().chain(&self.restricted).chain(&self.border)
    }
}

impl LevelPlan {
    /// `boxes` cut and spread over the cards of `m` as `options` say; `refined`: not the coarsest level.
    pub fn new(boxes: Vec<BoxAt>, refined: bool, options: &Options, m: &Machine) -> Self {
        Self::among(boxes, refined, options, &Among::all(m))
    }

    /// The same, the cards sharing as `among` says.
    pub fn among(boxes: Vec<BoxAt>, refined: bool, options: &Options, among: &Among) -> Self {
        let Some(target) = options.block_points else { return model::choose(&boxes, refined, options, among) };
        let cuts = boxes.iter().map(|b| Cuts::new(b.n, target)).collect();
        let mut plan = Self::cut(boxes, cuts, options.assign, &among.weights);
        plan.in_pieces = options.pieces.unwrap_or_else(|| {
            let time = |in_pieces| model::stage_time(&Self { in_pieces, ..plan.clone() }, refined, among.machine);
            time(true) < time(false)
        });
        plan
    }

    /// `boxes` with these cuts, blocks computed whole.
    pub fn cut(boxes: Vec<BoxAt>, cuts: Vec<Cuts>, assign: Assign, speeds: &[f64]) -> Self {
        Self::on_cards(boxes, cuts, |own| assign(own, speeds))
    }

    /// The same, the card of each block given.
    pub fn on_cards(boxes: Vec<BoxAt>, cuts: Vec<Cuts>, card: impl FnOnce(&[Brick]) -> Vec<usize>) -> Self {
        let (mut own, mut of, mut first) = (Vec::new(), Vec::new(), Vec::new());
        for (i, c) in cuts.iter().enumerate() {
            first.push(own.len());
            own.extend(c.blocks());
            of.resize(own.len(), i);
        }
        let card = card(&own);
        let spots = own.iter().zip(&of).zip(&card).map(|((own, &bx), &card)| Spot { bx, card, own: *own, stored: cuts[bx].stored(own) }).collect();
        Self { boxes, spots, cuts, first, in_pieces: false, missing: Vec::new() }
    }

    /// The points a stage computes in block `s`: its own, without the box's band on a refined level.
    pub fn region(&self, s: &Spot, refined: bool) -> Brick {
        if refined { s.own.common(&self.boxes[s.bx].interior()) } else { s.own }
    }

    /// Take note of what the blocks of the next finer level restrict into blocks of other cards.
    pub fn expect(&mut self, finer: &LevelPlan) {
        self.missing.clear();
        for s in &finer.spots {
            let to = restricted(finer, self, s);
            let parent = finer.boxes[s.bx].parent;
            let others = self.spots.iter().enumerate().filter(|(_, o)| o.bx == parent && o.card != s.card);
            self.missing.extend(others.map(|(b, o)| (b, o.own.common(&to))).filter(|m| m.1.points() > 0));
        }
    }

    /// The points of `region` of block `s` whose stencils read a missing point that its own card's blocks own, in one brick.
    fn reads_missing(&self, s: &Spot, region: &Brick) -> Option<Brick> {
        let near = self.missing.iter().filter(|(b, _)| self.spots[*b].bx == s.bx && self.spots[*b].card == s.card);
        let read = near.map(|(_, m)| Brick { lo: m.lo.map(|v| v.saturating_sub(HALO)), hi: m.hi.map(|v| v + HALO) }.common(region)).filter(|r| r.points() > 0);
        read.reduce(|a, b| Brick { lo: std::array::from_fn(|k| a.lo[k].min(b.lo[k])), hi: std::array::from_fn(|k| a.hi[k].max(b.hi[k])) })
    }

    /// `whole`, which needs no halo from another card, as the points that read nothing missing, on one side of the others, and the
    /// rest.
    fn without_missing(&self, s: &Spot, whole: Brick) -> (Option<Brick>, Option<Brick>) {
        let Some(read) = self.reads_missing(s, &whole) else { return (Some(whole), None) };
        let sides = (0..3).flat_map(|a| {
            let (mut low, mut high) = ((whole, whole), (whole, whole));
            (low.0.hi[a], low.1.lo[a]) = (read.lo[a], read.lo[a]);
            (high.0.lo[a], high.1.hi[a]) = (read.hi[a], read.hi[a]);
            [low, high]
        });
        match sides.max_by_key(|x| x.0.points()) {
            Some((free, rest)) if self.in_pieces && free.points() > 0 => (Some(free), Some(rest)),
            _ => (None, Some(whole)),
        }
    }

    /// [`LevelPlan::region`] of block `b` in pieces. The border: slabs as thick as the halo along the sides where another card's
    /// block lies, the whole block if nothing else would be left or blocks are not divided.
    pub fn pieces(&self, b: usize, refined: bool) -> Pieces {
        let s = &self.spots[b];
        let region = self.region(s, refined);
        // on which side of `s` each other card's neighbour lies, per axis
        let side = |o: &Spot| -> [i32; 3] { std::array::from_fn(|a| (o.own.lo[a] >= s.own.hi[a]) as i32 - (o.own.hi[a] <= s.own.lo[a]) as i32) };
        let others = self.spots.iter().filter(|o| o.card != s.card && o.bx == s.bx && s.stored.meets(&o.own));
        let mut pieces = Pieces::new(&s.own, region, border(others.map(side)), self.in_pieces);
        if let Some(whole) = pieces.inner {
            (pieces.inner, pieces.restricted) = self.without_missing(s, whole);
        }
        pieces
    }

    pub fn cuts(&self) -> &[Cuts] {
        &self.cuts
    }

    /// The card of every block.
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

    /// Whether the bands are filled once more after the restriction.
    pub fn refills(&self) -> bool {
        self.boxes.iter().any(|b| b.edges.refill)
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
            let (from, to) = b.given_back();
            let even = |s: &Spot, a: usize| (from.max(s.own.lo[a])..to.min(s.own.hi[a])).filter(|i| i % 2 == 0).collect::<Vec<_>>();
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

/// Interpolation of some points of one block from its box's parent: the points, the parent points their 4³ (or 6³) stencils read
/// (a brick of the parent, of which only `needed` are filled), and the stencils per axis (`refine_tree::stencil_values`).
pub struct Interpolation {
    /// Storage indices of the points.
    pub at: Vec<i32>,
    pub patch: Brick,
    needed: Vec<[usize; 3]>,
    pub base: Vec<i32>,
    pub weights: Vec<f64>,
    pub join: JoinOrder,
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
        let (base, weights) = stencil_values(b.n, b.h, b.origin, p.n, p.h, p.origin, every, b.join)?;
        let w = b.join.points();
        let first = |i: [usize; 3]| -> [usize; 3] { std::array::from_fn(|a| base[a * b.n + i[a]] as usize) };
        let (mut lo, mut hi) = ([usize::MAX; 3], [0; 3]);
        for f in points.iter().map(|&i| first(i)) {
            for a in 0..3 {
                lo[a] = lo[a].min(f[a]);
                hi[a] = hi[a].max(f[a] + w);
            }
        }
        let patch = Brick { lo, hi };
        let mut read = vec![false; patch.points()];
        for f in points.iter().map(|&i| first(i)) {
            for i in (Brick { lo: f, hi: f.map(|v| v + w) }).iter() {
                read[patch.index(i)] = true;
            }
        }
        let needed = patch.iter().filter(|&i| read[patch.index(i)]).collect();
        Ok(Some(Self { at: points.iter().map(|&i| s.stored.index(i) as i32).collect(), patch, needed, base, weights, join: b.join }))
    }

    /// The copies that fill the patch of block `b` (a block of box `parent`'s child) from the level above.
    pub fn copies<'a>(&'a self, up: &'a LevelPlan, parent: usize, b: usize) -> impl Iterator<Item = Copy> + 'a {
        self.needed.iter().map(move |&i| up.copy(parent, i, b, self.patch.index(i)))
    }
}
