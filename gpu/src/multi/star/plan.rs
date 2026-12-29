//! A star's level in blocks: who owns which cell, and which values travel. Index arithmetic only, on top of [`LevelPlan`], which
//! does the points.

use super::super::cuts::{by_work, Brick, Cuts, HALO, MIN_POINTS};
use super::super::layout::{BoxAt, LevelPlan, Options, Spot};
use super::super::route::Copy;
use super::FIELD;
use roemer_core::hydro::fluid_cells::Coupling;

/// The layers of points round a block's own.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(super) struct Halo {
    pub below: usize,
    pub above: usize,
}

/// So many above, and [`HALO`] below.
impl From<usize> for Halo {
    fn from(above: usize) -> Self {
        Self { below: HALO, above }
    }
}

impl Halo {
    /// The layers whose points have every field of the spacetime.
    pub const WHOLE: Self = Self { below: HALO, above: HALO };

    /// With `ghost` layers of ghost cells the higher-order reconstructions read a fourth layer above.
    pub fn of(ghost: usize) -> Self {
        Self::from(HALO + (ghost > HALO) as usize)
    }

    /// What a block stores with this coupling: to fourth order a cell takes its metric from the points one farther to each side.
    pub fn coupled(self, coupling: Coupling) -> Self {
        let more = (coupling == Coupling::FourthOrder) as usize;
        Self { below: self.below + more, above: self.above + more }
    }

    /// Whether point `i` is a halo point of `own` in these layers.
    fn holds(self, own: &Brick, i: [usize; 3]) -> bool {
        !own.contains(i) && (0..3).all(|a| i[a] + self.below >= own.lo[a] && i[a] < own.hi[a] + self.above)
    }
}

/// The blocks of a level's boxes, cut along x and y at even points.
#[derive(Clone, Debug)]
pub(super) struct StarPlan {
    pub points: LevelPlan,
    /// The layers whose cells hold the fluid; what is stored beyond is only for the cells' metric.
    fluid: Halo,
}

/// The ghost cells a block owns are filled from this brick of the parent's cells, of which only `needed` come.
pub(super) struct FromCells {
    pub patch: Brick,
    pub needed: Vec<[usize; 3]>,
}

/// What a level's boxes change in the cells of their parents. In the lists of places, a face is axis * (stored cells) + the cell
/// above it.
#[derive(Default)]
pub(super) struct Upward {
    /// Per block: the first of each eight children, and of each four fine faces.
    pub children: Vec<Vec<i32>>,
    pub fine: Vec<Vec<i32>>,
    /// Per block of the parents: the cells corrected at a face, and those faces.
    pub cell: Vec<Vec<i32>>,
    pub face: Vec<Vec<i32>>,
    /// The means of the children into the parents' cells, and the sums of the faces to the entries of `cell`.
    pub means: Vec<Copy>,
    pub sums: Vec<Copy>,
}

/// How a level's boxes are shared: the first of these that fits the cards is taken ([`StarPlan::shared`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Shared {
    /// [`StarPlan::new`].
    BySpeed,
    /// [`StarPlan::even`]: equal blocks, of which a faster card may have more.
    EqualBlocks,
    /// The same as if the cards were alike.
    Alike,
}

impl Shared {
    pub const ALL: [Shared; 3] = [Shared::BySpeed, Shared::EqualBlocks, Shared::Alike];
}

/// How much less the card that takes longest must have to do for cuts by the cards' speeds: measured speeds of like cards differ by a few
/// per cent.
const WORTH: f64 = 0.1;

/// The cells between the points of `b`.
pub(super) fn cells(b: &Brick) -> Brick {
    Brick { lo: b.lo, hi: b.hi.map(|v| v - 1) }
}

/// A card runs so many neighbouring threads together, and they take as long as the slowest of them.
const TOGETHER: usize = 32;

/// The cells for which a card works as for one with matter: all those of a group with a cell that has some.
pub(super) fn in_groups(matter: &[bool]) -> Vec<bool> {
    matter.chunks(TOGETHER).flat_map(|group| std::iter::repeat_n(group.contains(&true), group.len())).collect()
}

/// The cells that a level's boxes work on as on matter, each as much work as so many points more.
pub(super) struct Matter {
    pub extra: f64,
    /// Per box, in the order of its cells ([`in_groups`]).
    pub cells: Vec<Vec<bool>>,
}

impl Matter {
    /// The work of these points of box `bx`, which has `nc` cells per side.
    pub fn work(&self, bx: usize, nc: usize, own: &Brick) -> f64 {
        let cells = own.common(&Brick { lo: [0; 3], hi: [nc; 3] });
        own.points() as f64 + self.extra * cells.iter().filter(|c| self.cells[bx][(c[0] * nc + c[1]) * nc + c[2]]).count() as f64
    }
}

/// The first points of the pieces of an axis, at even points, so that the piece that takes longest with its share of the `work` of the
/// planes, at its one of the `speeds`, takes as short as possible.
fn evenly(work: &[f64], speeds: &[f64]) -> Vec<usize> {
    let n = work.len();
    let mut before = vec![0.0; n + 1];
    (0..n).for_each(|i| before[i + 1] = before[i] + work[i]);
    // best[i]: the most work of a piece if so many pieces end at point i, and where the last of them starts
    let mut best = vec![(f64::INFINITY, 0); n + 1];
    best[0].0 = 0.0;
    let mut starts = Vec::new();
    for speed in speeds {
        let next: Vec<(f64, usize)> = (0..=n)
            .map(|end| {
                let from = (0..(end + 1).saturating_sub(MIN_POINTS)).step_by(2).map(|s| (best[s].0.max((before[end] - before[s]) / speed), s));
                from.fold((f64::INFINITY, 0), |a, b| if b.0 < a.0 { b } else { a })
            })
            .collect();
        starts.push(next.iter().map(|b| b.1).collect::<Vec<usize>>());
        best = next;
    }
    let mut at = vec![n];
    for from in starts.iter().rev() {
        at.push(from[*at.last().expect("an end")]);
    }
    at.reverse();
    at
}

impl StarPlan {
    /// [`StarPlan::new`] with shares that follow the matter: every axis cut so that no piece has much more work than another, and the
    /// blocks shared by their work; the even shares where these are no better for the busiest card.
    pub fn following(boxes: Vec<BoxAt>, halo: (Halo, Coupling), options: &Options, speeds: &[f64], how: Shared, matter: &Matter) -> Self {
        let plan = Self::shared(boxes, halo, options, speeds, how);
        if matter.extra <= 0.0 {
            return plan;
        }
        let boxes = plan.points.boxes.clone();
        let cuts: Vec<Cuts> = boxes.iter().enumerate().map(|(bx, b)| {
            let starts = plan.points.cuts[bx].starts();
            let along = |a: usize| {
                let plane = |i: usize| {
                    let mut p = Brick { lo: [0; 3], hi: [b.n; 3] };
                    (p.lo[a], p.hi[a]) = (i, i + 1);
                    matter.work(bx, b.n - 1, &p)
                };
                evenly(&(0..b.n).map(plane).collect::<Vec<f64>>(), &vec![1.0; starts[a].len() - 1])
            };
            Cuts::at([along(0), along(1), starts[2].clone()])
        }).collect();
        let of: Vec<usize> = cuts.iter().enumerate().flat_map(|(bx, c)| vec![bx; c.count()]).collect();
        let share = |own: &[Brick]| by_work(own, &own.iter().zip(&of).map(|(o, &bx)| matter.work(bx, boxes[bx].n - 1, o)).collect::<Vec<f64>>(), speeds);
        let followed = Self::with_halo(LevelPlan::on_cards(boxes.clone(), cuts, share), halo);
        let busiest = |p: &Self| {
            let mut work = vec![0.0; speeds.len()];
            p.spots().iter().for_each(|s| work[s.card] += matter.work(s.bx, boxes[s.bx].n - 1, &s.own));
            work.iter().zip(speeds).map(|(w, s)| w / s).fold(0.0, f64::max)
        };
        if busiest(&followed) < busiest(&plan) { followed } else { plan }
    }

    pub fn shared(boxes: Vec<BoxAt>, halo: (Halo, Coupling), options: &Options, speeds: &[f64], how: Shared) -> Self {
        match how {
            Shared::BySpeed => Self::new(boxes, halo, options, speeds),
            Shared::EqualBlocks => Self::even(boxes, halo, options, speeds),
            Shared::Alike => Self::even(boxes, halo, options, &vec![1.0; speeds.len()]),
        }
    }

    /// [`StarPlan::even`]; or, without `options.block_points` and if the card that takes longest then has at least [`WORTH`] less to do,
    /// slabs along x, one per card and as thick as it is fast.
    pub fn new(boxes: Vec<BoxAt>, halo: (Halo, Coupling), options: &Options, speeds: &[f64]) -> Self {
        let even = Self::even(boxes, halo, options, speeds);
        let boxes = &even.points.boxes;
        if options.block_points.is_some() || boxes.iter().any(|b| speeds.len() > Cuts::most(b.n)) {
            return even;
        }
        let cuts = boxes.iter().map(|b| Cuts::at([evenly(&vec![1.0; b.n], speeds), vec![0, b.n], vec![0, b.n]])).collect();
        let slabs = LevelPlan::on_cards(boxes.clone(), cuts, |own| (0..own.len()).map(|i| i % speeds.len()).collect());
        let longest = |p: &LevelPlan| {
            let mut points = vec![0; speeds.len()];
            p.spots.iter().for_each(|s| points[s.card] += s.own.points());
            points.iter().zip(speeds).map(|(n, s)| *n as f64 / s).fold(0.0, f64::max)
        };
        if longest(&slabs) <= (1.0 - WORTH) * longest(&even.points) { Self::with_halo(slabs, halo) } else { even }
    }

    /// `boxes` with these layers of halo points round a block, cut into about `options.block_points` per side or, without them,
    /// into one block per card with the least surface.
    pub fn even(boxes: Vec<BoxAt>, halo: (Halo, Coupling), options: &Options, speeds: &[f64]) -> Self {
        let pieces = |n: usize| {
            let most = Cuts::most(n);
            let [x, y] = match options.block_points {
                Some(target) => [((n as f64 / target.max(1) as f64).round() as usize).clamp(1, most); 2],
                None => least_surface(speeds.len(), most),
            };
            [x, y, 1]
        };
        Self::cut(boxes, halo, pieces, 0, options, speeds)
    }

    /// So many pieces of a box of n points; the inner cuts `shift` points above even ones.
    pub fn cut(boxes: Vec<BoxAt>, halo: (Halo, Coupling), pieces: impl Fn(usize) -> [usize; 3], shift: usize, options: &Options, speeds: &[f64]) -> Self {
        let even = |n: usize, k: usize, i: usize| match i {
            0 => 0,
            _ if i == k => n,
            _ => 2 * (i * n / (2 * k)) + shift,
        };
        let cuts = boxes.iter().map(|b| Cuts::at(pieces(b.n).map(|k| (0..=k).map(|i| even(b.n, k, i)).collect()))).collect();
        Self::with_halo(LevelPlan::cut(boxes, cuts, options.assign, speeds), halo)
    }

    pub fn with_halo(mut points: LevelPlan, (fluid, coupling): (Halo, Coupling)) -> Self {
        let Halo { below, above } = fluid.coupled(coupling);
        for s in &mut points.spots {
            s.stored = Brick { lo: s.own.lo.map(|v| v.saturating_sub(below)), hi: s.own.hi.map(|v| (v + above).min(points.boxes[s.bx].n)) };
        }
        Self { points, fluid }
    }

    pub fn spots(&self) -> &[Spot] {
        &self.points.spots
    }

    /// The eight children of a parent's cell, and the four fine faces of a coarse face, must lie in one block.
    pub fn check(&self) -> Result<(), String> {
        match self.spots().iter().find(|s| s.own.lo.iter().any(|v| v % 2 != 0)) {
            Some(s) => Err(format!("a box of a star is cut at an odd point: {:?}", s.own)),
            None => Ok(()),
        }
    }

    /// With neutrinos: `m1_outflow` copies the active cell nearest to a ghost cell of level 0, which must lie in the same block.
    pub fn check_outflow(&self, ghost: usize) -> Result<(), String> {
        let within = |s: &Spot| {
            let (own, nc) = (self.own_cells(s), self.points.boxes[s.bx].n - 1);
            (0..3).all(|a| own.lo[a] < nc - ghost && own.hi[a] > ghost)
        };
        match self.spots().iter().find(|s| !within(s)) {
            Some(s) => Err(format!("a block with nothing but ghost cells ({:?}): neutrinos need larger blocks", s.own)),
            None => Ok(()),
        }
    }

    /// With leakage: one card fills the ghost cells' optical depths from the parent's after the siblings before have restricted theirs
    /// into them. So no box may read what another changes. Arguments as in [`StarPlan::upward`].
    pub fn check_depths(&self, off: &[[usize; 3]], ghost: usize) -> Result<(), String> {
        let half = |i: usize| (self.points.boxes[i].n - 1) / 2;
        for (i, b) in self.points.boxes.iter().enumerate() {
            let read = Brick { lo: off[i].map(|v| v.saturating_sub(1)), hi: off[i].map(|v| v + half(i) + 1) };
            for j in (0..off.len()).filter(|&j| j != i && self.points.boxes[j].parent == b.parent) {
                let changed = Brick { lo: off[j].map(|v| v + ghost / 2), hi: off[j].map(|v| v + half(j) - ghost / 2) };
                if read.common(&changed).points() > 0 {
                    return Err(format!("the box at {:?} reads optical depths that its sibling at {:?} changes", b.origin, self.points.boxes[j].origin));
                }
            }
        }
        Ok(())
    }

    /// Every halo point from its owner: those within [`Halo::WHOLE`] (`far`: the others).
    pub fn halo_points(&self, far: bool) -> Vec<Copy> {
        self.halo_points_where(|own, i| Halo::WHOLE.holds(own, i) != far)
    }

    /// The far ones that a cell with fluid has as a corner: those that the magnetic field needs.
    pub fn far_corners(&self) -> Vec<Copy> {
        self.halo_points_where(|own, i| self.fluid.holds(own, i) && !Halo::WHOLE.holds(own, i))
    }

    fn halo_points_where(&self, wanted: impl Fn(&Brick, [usize; 3]) -> bool) -> Vec<Copy> {
        let wanted = &wanted;
        let halo = |(b, s): (usize, &Spot)| {
            let s = *s;
            s.stored.iter().filter(move |&i| !s.own.contains(i) && wanted(&s.own, i)).map(move |i| self.points.copy(s.bx, i, b, s.stored.index(i)))
        };
        self.spots().iter().enumerate().flat_map(halo).collect()
    }

    /// Every halo cell with fluid from its owner.
    pub fn halo_cells(&self) -> Vec<Copy> {
        let Halo { below, above } = self.fluid;
        self.halo_cells_where(move |own, i| (0..3).all(|a| i[a] + below >= own.lo[a] && i[a] + 1 < own.hi[a] + above))
    }

    /// Those at most so many `layers` from the block.
    pub fn halo_cells_within(&self, layers: usize) -> Vec<Copy> {
        self.halo_cells_where(move |own, i| (0..3).all(|a| i[a] + layers >= own.lo[a] && i[a] < own.hi[a] + layers))
    }

    fn halo_cells_where(&self, wanted: impl Fn(&Brick, [usize; 3]) -> bool) -> Vec<Copy> {
        let wanted = &wanted;
        let halo = |(b, s): (usize, &Spot)| {
            let (s, stored) = (*s, cells(&s.stored));
            stored.iter().filter(move |&i| !s.own.contains(i) && wanted(&s.own, i)).map(move |i| self.copy_cell(s.bx, i, b, stored.index(i)))
        };
        self.spots().iter().enumerate().flat_map(halo).collect()
    }

    /// The copy of cell `i` of box `bx` to place `to_at` of block `to`.
    pub fn copy_cell(&self, bx: usize, i: [usize; 3], to: usize, to_at: usize) -> Copy {
        let from = self.points.place(bx, i).0;
        Copy { from, at: cells(&self.spots()[from].stored).index(i), to, to_at }
    }

    /// The cells block `s` owns.
    pub fn own_cells(&self, s: &Spot) -> Brick {
        s.own.common(&Brick { lo: [0; 3], hi: [self.points.boxes[s.bx].n - 1; 3] })
    }

    /// Where the ghost cells (`ghost` layers) of block `s` come from; `off`: the parent's cell that holds its box's first cell.
    pub fn ghosts(&self, s: &Spot, off: [usize; 3], ghost: usize) -> Option<FromCells> {
        let nc = self.points.boxes[s.bx].n - 1;
        let is_ghost = |c: [usize; 3]| c.iter().any(|&v| v < ghost || v >= nc - ghost);
        let own = self.own_cells(s);
        let parents = Brick { lo: own.lo.map(|v| v / 2), hi: own.hi.map(|v| v.div_ceil(2)) };
        let centres: Vec<[usize; 3]> = parents.iter().filter(|p| is_ghost(p.map(|v| 2 * v))).map(|p| std::array::from_fn(|a| off[a] + p[a])).collect();
        if centres.is_empty() {
            return None;
        }
        let lo = std::array::from_fn(|a| centres.iter().map(|c| c[a]).min().expect("a cell") - 1);
        let hi = std::array::from_fn(|a| centres.iter().map(|c| c[a]).max().expect("a cell") + 2);
        let patch = Brick { lo, hi };
        let mut read = vec![false; patch.points()];
        for c in centres {
            (Brick { lo: c.map(|v| v - 1), hi: c.map(|v| v + 2) }).iter().for_each(|i| read[patch.index(i)] = true);
        }
        Some(FromCells { patch, needed: patch.iter().filter(|&i| read[patch.index(i)]).collect() })
    }

    /// Where the inactive entries of the magnetic field on the points of block `s` come from (`fluid_tree::prolong_mag`): the parent's
    /// points. Arguments as in [`StarPlan::ghosts`]; `pn`: the parent's points per side.
    pub fn field_ghosts(&self, s: &Spot, off: [usize; 3], ghost: usize, pn: usize) -> Option<FromCells> {
        let nc = self.points.boxes[s.bx].n - 1;
        let parents = Brick { lo: s.own.lo.map(|v| v / 2), hi: s.own.hi.map(|v| v.div_ceil(2)) };
        let reach = |a: usize, v: usize| ((off[a] + v).saturating_sub(1), (off[a] + v + 3).min(pn));
        let read: Vec<Brick> = parents
            .iter()
            .filter(|p| p.iter().any(|&v| 2 * v < ghost || 2 * v >= nc - ghost))
            .map(|p| Brick { lo: std::array::from_fn(|a| reach(a, p[a]).0), hi: std::array::from_fn(|a| reach(a, p[a]).1) })
            .collect();
        if read.is_empty() {
            return None;
        }
        let patch = Brick {
            lo: std::array::from_fn(|a| read.iter().map(|b| b.lo[a]).min().expect("a brick")),
            hi: std::array::from_fn(|a| read.iter().map(|b| b.hi[a]).max().expect("a brick")),
        };
        let mut needed = vec![false; patch.points()];
        read.iter().flat_map(|b| b.iter()).for_each(|i| needed[patch.index(i)] = true);
        Some(FromCells { patch, needed: patch.iter().filter(|&i| needed[patch.index(i)]).collect() })
    }

    /// `FluidTree::restrict` of the magnetic field: for every component the places of the children's entries in each block, and their
    /// copies into the parents.
    pub fn field_upward(&self, up: &Self, off: &[[usize; 3]], ghost: usize) -> [(Vec<Vec<i32>>, Vec<Copy>); FIELD] {
        std::array::from_fn(|k| {
            let (mut places, mut copies) = (vec![Vec::new(); self.spots().len()], Vec::new());
            for (b, s) in self.spots().iter().enumerate() {
                let bx = &self.points.boxes[s.bx];
                let mut active = Brick { lo: [ghost; 3], hi: [bx.n - ghost; 3] };
                if k < 3 {
                    // (an edge ends at the next point)
                    active.hi[k] -= 1;
                }
                for c in s.own.common(&active).iter().filter(|c| c.iter().all(|v| v % 2 == 0)) {
                    let parent = std::array::from_fn(|a| off[s.bx][a] + c[a] / 2);
                    copies.push(up.points.copy(bx.parent, parent, b, 0).reversed(places[b].len()));
                    places[b].push(s.stored.index(c) as i32);
                }
            }
            (places, copies)
        })
    }

    /// `FluidTree::restrict` and `FluidTree::reflux_into_parent` of this level's boxes into the level above. `off` and `ghost` as in
    /// [`StarPlan::ghosts`], `off` for every box. An error if two boxes change the same cell: then their order would matter.
    pub fn upward(&self, up: &Self, off: &[[usize; 3]], ghost: usize) -> Result<Upward, String> {
        let (here, above) = (self.spots().len(), up.spots().len());
        let mut found = Upward { children: vec![Vec::new(); here], fine: vec![Vec::new(); here], cell: vec![Vec::new(); above], face: vec![Vec::new(); above], ..Upward::default() };
        let mut changed: Vec<Vec<bool>> = up.points.boxes.iter().map(|b| vec![false; (b.n - 1).pow(3)]).collect();
        for (b, s) in self.spots().iter().enumerate() {
            let (bx, own, stored) = (&self.points.boxes[s.bx], self.own_cells(s), cells(&s.stored));
            let (nc, pnc) = (bx.n - 1, up.points.boxes[bx.parent].n - 1);
            let mut once = |i: [usize; 3]| match std::mem::replace(&mut changed[bx.parent][(i[0] * pnc + i[1]) * pnc + i[2]], true) {
                true => Err(format!("two boxes at {:?} correct the same cell of their parent", bx.origin)),
                false => Ok(()),
            };
            let parent = |c: [usize; 3]| -> [usize; 3] { std::array::from_fn(|a| off[s.bx][a] + c[a] / 2) };
            let active = Brick { lo: [ghost; 3], hi: [nc - ghost; 3] };
            for c in own.common(&active).iter().filter(|c| c.iter().all(|v| v % 2 == 0)) {
                once(parent(c))?;
                found.means.push(up.copy_cell(bx.parent, parent(c), b, 0).reversed(found.children[b].len()));
                found.children[b].push(stored.index(c) as i32);
            }
            for a in 0..3 {
                for (side, at) in [ghost, nc - ghost].into_iter().enumerate() {
                    let mut layer = active;
                    (layer.lo[a], layer.hi[a]) = (at, at + 1);
                    for c in own.common(&layer).iter().filter(|c| c.iter().all(|v| v % 2 == 0)) {
                        // the coarse face lies below `beyond`; the cell outside the child's active region is corrected
                        let beyond = parent(c);
                        let mut outside = beyond;
                        outside[a] -= 1 - side;
                        once(outside)?;
                        let Copy { from: to, at: place, .. } = up.copy_cell(bx.parent, outside, b, 0);
                        let theirs = cells(&up.spots()[to].stored);
                        found.sums.push(Copy { from: b, at: found.fine[b].len(), to, to_at: found.cell[to].len() });
                        found.fine[b].push((a * stored.points() + stored.index(c)) as i32);
                        found.cell[to].push(place as i32);
                        found.face[to].push((a * theirs.points() + theirs.index(beyond)) as i32);
                    }
                }
            }
        }
        Ok(found)
    }
}

impl Copy {
    /// To where this one comes from, from place `at` of where it goes.
    fn reversed(self, at: usize) -> Self {
        Self { from: self.to, at, to: self.from, to_at: self.at }
    }
}

/// Pieces along x and y, at most `most` on each: as near to `cards` blocks as possible, then with the least surface.
fn least_surface(cards: usize, most: usize) -> [usize; 2] {
    let pairs = (1..=most).flat_map(|x| (1..=x).map(move |y| [x, y]));
    pairs.filter(|k| k[0] * k[1] <= cards).max_by_key(|k| (k[0] * k[1], std::cmp::Reverse(k[0] + k[1]))).expect("one block")
}
