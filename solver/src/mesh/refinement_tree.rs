//! Mesh refinement with several boxes per level: one chain of boxes per black hole below a
//! shared trunk, each box following its puncture, two boxes merged into one when they would overlap.
//!
//! The levels form a tree. Level 0 is one box with the outer boundary; every box of level l ≥ 1 has half
//! the spacing of level l − 1 and one *parent* there that contains it (with the margin the interpolation
//! stencils need). Stepping is Berger–Oliger with RK4 exactly as in [`Refined`](crate::mesh::refinement::Refined): a box takes two steps per
//! parent step, its boundary band filled from its parent (4th-order Lagrange in space, quadratic in time)
//! at every stage; after the parent's step its children are restricted into it by injection. A tree with
//! one box per level is a [`Refined`](crate::mesh::refinement::Refined) chain and steps to the same bits (test).
//!
//! Boxes of one level never overlap: two that would (black holes approaching each other) are merged into one
//! cube covering both, filled from the old boxes where they cover it and from the parent elsewhere; their
//! children move to the merged box (and merge in turn when they would overlap).
//!
//! Following can also be split for a device that holds the fields: [`RefinedTree::plan_follow`]
//! lists the moves when no boxes would merge, [`RefinedTree::move_layout`] applies them to the layout only, and
//! the device moves the data itself (as [`RefinedTree::follow`] would: kept values copied, new layers from the
//! parent).
//!
//! Adaptive refinement: [`RefinedTree::regrid`] rebuilds the boxes of the finer levels from an
//! error indicator and from tags set by users and matter models; see [`adaptive`].
//!
//! Not yet: boxes that are not cubes.

#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub mod adaptive;
pub use adaptive::{RefineCriterion, PunctureTags, RefinementTagger, RegridReport, RegridSettings};

use crate::spacetime::matter::Matter;
use crate::mesh::refinement::{mean_step, predicted};
use crate::mesh::join::JoinOrder;
use crate::mesh::place::{self, nearest, Cells};
use crate::mesh::step::{execute, Plan, Z4cBox, Z4cBoxes};
use crate::spacetime::z4c::Z4cParams;
use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::sync::Arc;

/// One box of the tree.
pub struct Node {
    pub grid: Z4cGrid,
    /// Global position of the box's centre (its grid's coordinates are local, centred on it).
    pub origin: [f64; 3],
    /// The same centre in whole cells ([`place::Cells`]): what is decided about boxes is decided with it. The two change together.
    cells: Cells,
    /// Index of the parent box on the next coarser level (0 for level 0).
    pub parent: usize,
    /// The parent's state at the previous parent time (quadratic time interpolation of the band).
    older: Option<Vec<f64>>,
}

impl Node {
    fn new(mut grid: Z4cGrid, origin: [f64; 3], cells: Cells, parent: usize, older: Option<Vec<f64>>) -> Self {
        grid.set_origin(origin);
        Self { grid, origin, cells, parent, older }
    }

    fn for_step(&mut self) -> Z4cBox<'_> {
        self.grid.set_origin(self.origin); // (both are public)
        Z4cBox { grid: &mut self.grid, origin: self.origin, cells: self.cells, parent: self.parent, older: &mut self.older }
    }

    /// The parent's state at its previous time ([`RefinedTree::older`]).
    pub(crate) fn older(&self) -> Option<&[f64]> {
        self.older.as_deref()
    }
    pub(crate) fn older_mut(&mut self) -> Option<&mut [f64]> {
        self.older.as_deref_mut()
    }
    pub fn half_width(&self) -> f64 {
        half_width(&self.grid)
    }

    /// The centre in whole cells of the level above, from the centre of the coarsest box.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn cells(&self) -> Cells {
        self.cells
    }

    /// Whether the global point `x` lies in the box (its closed cube).
    pub fn contains(&self, x: [f64; 3]) -> bool {
        let hw = self.half_width();
        (0..3).all(|a| (x[a] - self.origin[a]).abs() <= hw + 1e-12)
    }
}

/// What the boxes follow: each box the punctures inside it ([`RefinedTree::follow`]), or every box one point
/// ([`RefinedTree::follow_target`]).
#[derive(Clone, Copy, Debug)]
pub enum FollowTarget<'a> {
    Punctures(&'a [[f64; 3]]),
    Point([f64; 3]),
}

impl FollowTarget<'_> {
    /// The point box `n` moves toward, if any.
    fn of(&self, n: &Node) -> Option<[f64; 3]> {
        match self {
            FollowTarget::Punctures(p) => mean_inside(n, p),
            FollowTarget::Point(t) => Some(*t),
        }
    }
}

/// One move of [`RefinedTree::follow`]: box `index` of `level` by `cells` of its parent's spacing.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub struct BoxMove {
    pub level: usize,
    pub index: usize,
    pub cells: [i64; 3],
}

/// A tree of refined boxes; `levels[0]` holds exactly one box.
pub struct RefinedTree {
    pub levels: Vec<Vec<Node>>,
    pub t: f64,
    /// How the boxes take values from their parents ([`RefinedTree::set_join_order`]).
    join: JoinOrder,
    /// What the last step did, in order ([`RefinedTree::step`]).
    plan: Option<Plan>,
}

/// The mean of the punctures inside box `n`, if any.
fn mean_inside(n: &Node, punctures: &[[f64; 3]]) -> Option<[f64; 3]> {
    let inside: Vec<[f64; 3]> = punctures.iter().copied().filter(|p| n.contains(*p)).collect();
    (!inside.is_empty()).then(|| std::array::from_fn(|a| inside.iter().map(|p| p[a]).sum::<f64>() / inside.len() as f64))
}

fn half_width(g: &Z4cGrid) -> f64 {
    (g.n() - 1) as f64 / 2.0 * g.h()
}

/// Points per side of the box two equal boxes of `n` points per side merge into when they meet on a diagonal of their
/// orbital plane, the largest that [`RefinedTree`]'s merge makes for a pair in one plane: it leaves room for both at any
/// orientation, so its half-width is (1 + √2) times theirs, rounded up to a whole parent cell. For estimates (`check`'s memory).
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn merged_points_at_most(n: usize) -> usize {
    let half_cells = (n - 1) as f64 / 2.0;
    let parent_cells = (half_cells * (1.0 + std::f64::consts::SQRT_2) / 2.0 - 1e-9).ceil() as usize;
    4 * parent_cells + 1
}

/// A box's size and place: points per side, spacing, centre.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cube {
    pub n: usize,
    pub h: f64,
    pub origin: [f64; 3],
}

impl Cube {
    pub fn half_width(&self) -> f64 {
        (self.n - 1) as f64 / 2.0 * self.h
    }

    fn of(n: &Node) -> Self {
        Self { n: n.grid.n(), h: n.grid.h(), origin: n.origin }
    }

    /// Whether the two (closed) overlap.
    pub fn overlaps(&self, other: &Cube) -> bool {
        // (with a tolerance: a cube need not lie on a grid; the boxes of a tree are compared in whole cells)
        let reach = self.half_width() + other.half_width() + 1e-12;
        (0..3).all(|k| (self.origin[k] - other.origin[k]).abs() <= reach)
    }

    /// The cube that replaces `self` and `other` when they merge, on the grid of their parent (spacing `hp`, centre
    /// `parent`).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn merged(&self, other: &Cube, parent: [f64; 3], hp: f64) -> Cube {
        let (na, nb, hc) = (self, other, self.h);
        let (lo, hi): ([f64; 3], [f64; 3]) = (
            std::array::from_fn(|k| (na.origin[k] - na.half_width()).min(nb.origin[k] - nb.half_width())),
            std::array::from_fn(|k| (na.origin[k] + na.half_width()).max(nb.origin[k] + nb.half_width())),
        );
        // centre on the parent's grid, half-width a multiple of 2 hc (n ≡ 1 mod 4) covering both
        let origin: [f64; 3] = std::array::from_fn(|k| parent[k] + ((0.5 * (lo[k] + hi[k]) - parent[k]) / hp).round() * hp);
        // large enough for both boxes at any orientation about the new centre: the boxes merge while their
        // black holes orbit, and a cube that only just covers them on a diagonal is too small a quarter orbit
        // later, when the same separation lies along an axis (R1 with wide boxes, 14 Dec 2026)
        let reach = |n: &Cube| {
            let d = (0..3).map(|k| (n.origin[k] - origin[k]).powi(2)).sum::<f64>().sqrt();
            d + n.half_width()
        };
        let cover = (0..3).map(|k| (hi[k] - origin[k]).max(origin[k] - lo[k])).fold(0.0f64, f64::max);
        let need = cover.max(reach(na)).max(reach(nb));
        let half = (need / (2.0 * hc) - 1e-9).ceil() * 2.0 * hc;
        Cube { n: (2.0 * half / hc).round() as usize + 1, h: hc, origin }
    }
}

/// A box of level `l` whose centre is not on a point of the level above.
fn off_the_points(l: usize, origin: [f64; 3]) -> String {
    format!("level {l}: the box at {origin:?} is not centred on a point of its parent")
}

impl RefinedTree {
    /// Build the tree from boxes per level (coarsest first), each a cubic Sommerfeld grid with its global
    /// centre. Level 0 must be one box; every finer box needs n ≡ 1 (mod 4), half the spacing of the level
    /// above, a centre on that level's grid, and a parent there that contains it. Overlapping boxes of a
    /// level are merged.
    pub fn new(levels: Vec<Vec<(Z4cGrid, [f64; 3])>>) -> crate::Result<Self> {
        Self::new_s(levels).map_err(|message| crate::Error::Config { message })
    }

    fn new_s(levels: Vec<Vec<(Z4cGrid, [f64; 3])>>) -> Result<Self, String> {
        if levels.is_empty() || levels[0].len() != 1 {
            return Err("level 0 must be exactly one box".into());
        }
        let mut tree = Self { levels: Vec::new(), t: 0.0, join: JoinOrder::Four, plan: None };
        for (l, boxes) in levels.into_iter().enumerate() {
            let mut nodes = Vec::new();
            for (mut g, origin) in boxes {
                if let Some(root) = tree.levels.first().map(|b| &b[0].grid)
                    && !g.same_matter(root)
                {
                    let name = |g: &Z4cGrid| g.matter().map_or("vacuum".into(), |m| format!("the matter '{}'", m.name()));
                    return Err(format!("level {l}: the box at {origin:?} has {}, and level 0 {}: all boxes have one model with the same parameters", name(&g), name(root)));
                }
                let (parent, cells) = if l == 0 {
                    (0, [0; 3])
                } else {
                    let up = &tree.levels[l - 1];
                    let hp = up[0].grid.h();
                    if g.n() % 4 != 1 || (g.h() * 2.0 - hp).abs() > 1e-12 * hp {
                        return Err(format!("level {l}: a box needs n ≡ 1 (mod 4) and half the spacing of level {}", l - 1));
                    }
                    let i = up
                        .iter()
                        .position(|p| place::fits(g.n(), nearest(p.origin, origin, hp), p.grid.n(), JoinOrder::Four.margin()))
                        .ok_or(format!("level {l}: the box at {origin:?} lies in no box of level {}", l - 1))?;
                    let cells = place::read(origin, up[i].origin, up[i].cells, hp).ok_or_else(|| off_the_points(l, origin))?;
                    g.set_prescribed_boundary(true);
                    (i, cells)
                };
                nodes.push(Node::new(g, origin, cells, parent, None));
            }
            tree.levels.push(nodes);
        }
        for l in 1..tree.levels.len() {
            tree.merge_overlaps(l)?;
        }
        Ok(tree)
    }

    /// How the boxes take values from their parents.
    pub fn join_order(&self) -> JoinOrder {
        self.join
    }

    /// Take values from the parents in order `join` from now on (a new tree: 4 points per axis). An error, and nothing changed, if a box lies
    /// nearer to its parent's faces than [`JoinOrder::margin`]. The fluid's trees, whose cells have an interpolation of their own, and
    /// [`Refined`](crate::mesh::refinement::Refined) keep order 4.
    pub fn set_join_order(&mut self, join: JoinOrder) -> crate::Result<()> {
        self.set_join_order_s(join).map_err(|message| crate::Error::Config { message })
    }

    fn set_join_order_s(&mut self, join: JoinOrder) -> Result<(), String> {
        for l in 1..self.levels.len() {
            for (i, b) in self.levels[l].iter().enumerate() {
                let p = &self.levels[l - 1][b.parent];
                if !place::fits(b.grid.n(), self.cells_from_parent(l, i), p.grid.n(), join.margin()) {
                    return Err(join.too_near(l, b.half_width(), b.origin, p.grid.h()));
                }
            }
        }
        self.join = join;
        Ok(())
    }

    /// The boxes of the standard layout for punctures: levels 0..`split` are single boxes of `n` points per
    /// side centred on `centre` (snapped to the grid of the level above), levels `split`.. one box of `n_chain`
    /// points per puncture, centred on it (snapped); level l has spacing `h0 / 2^l`. Pass to
    /// [`RefinedTree::new`], which merges boxes that overlap.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn puncture_layout(n: usize, n_chain: usize, h0: f64, n_levels: usize, split: usize, centre: [f64; 3], punctures: &[[f64; 3]]) -> Vec<Vec<(Z4cGrid, [f64; 3])>> {
        Self::puncture_layout_with(n, n_chain, h0, n_levels, split, centre, punctures, None)
    }

    /// [`RefinedTree::puncture_layout`] with every box coupled to `matter` (none: vacuum), e.g.
    /// [`crate::spacetime::matter::Maxwell`] for electromagnetic fields on the tree; boxes created later (moved, merged,
    /// regridded) keep it.
    #[allow(clippy::too_many_arguments)]
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn puncture_layout_with(n: usize, n_chain: usize, h0: f64, n_levels: usize, split: usize, centre: [f64; 3], punctures: &[[f64; 3]], matter: Option<Arc<dyn Matter>>) -> Vec<Vec<(Z4cGrid, [f64; 3])>> {
        let grid = |n: usize, h: f64| match &matter {
            Some(m) => Z4cGrid::new_with_matter(n, h, Z4cBoundary::Sommerfeld, m.clone()),
            None => Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld),
        };
        let places = Self::puncture_cubes(n, n_chain, h0, n_levels, split, centre, punctures);
        places.into_iter().map(|level| level.into_iter().map(|c| (grid(c.n, c.h), c.origin)).collect()).collect()
    }

    /// The sizes and places of [`RefinedTree::puncture_layout`]'s boxes, without the grids.
    pub fn puncture_cubes(n: usize, n_chain: usize, h0: f64, n_levels: usize, split: usize, centre: [f64; 3], punctures: &[[f64; 3]]) -> Vec<Vec<Cube>> {
        let mut out: Vec<Vec<Cube>> = Vec::new();
        let mut trunk = centre;
        for l in 0..n_levels {
            let h = h0 / (1u64 << l) as f64;
            let snap = |x: [f64; 3], base: [f64; 3]| -> [f64; 3] {
                if l == 0 {
                    x
                } else {
                    let hp = 2.0 * h;
                    std::array::from_fn(|a| base[a] + ((x[a] - base[a]) / hp).round() * hp)
                }
            };
            if l < split.max(1) {
                trunk = snap(centre, trunk);
                out.push(vec![Cube { n, h, origin: trunk }]);
            } else {
                // each puncture's box snaps to the parent box it came from (its own chain, or the trunk)
                let prev = &out[l - 1];
                out.push(
                    punctures
                        .iter()
                        .map(|p| {
                            let base = prev.iter().find(|c| (0..3).all(|a| (p[a] - c.origin[a]).abs() <= c.half_width())).map_or(trunk, |c| c.origin);
                            Cube { n: n_chain, h, origin: snap(*p, base) }
                        })
                        .collect(),
                );
            }
        }
        out
    }

    /// Every box of `layout` (as [`RefinedTree::new`] takes it) replaced by an empty one of the same size coupled
    /// to `matter`: e.g. [`crate::mesh::refinement::nested_cubes`] with electromagnetic fields.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn layout_with_matter(layout: Vec<Vec<(Z4cGrid, [f64; 3])>>, matter: Arc<dyn Matter>) -> Vec<Vec<(Z4cGrid, [f64; 3])>> {
        layout.into_iter().map(|level| level.into_iter().map(|(g, o)| (g.empty_like_with(Some(matter.clone())), o)).collect()).collect()
    }

    /// Set the electromagnetic field of every box from `em(x) = (E^i, B^i)` (global coordinates); the boxes must
    /// carry [`crate::spacetime::matter::Maxwell`].
    pub fn fill_em(&mut self, em: impl Fn([f64; 3]) -> ([f64; 3], [f64; 3]) + Sync) {
        for node in self.levels.iter_mut().flatten() {
            let o = node.origin;
            node.grid.fill_em(|x| em([x[0] + o[0], x[1] + o[1], x[2] + o[2]]));
        }
    }

    /// Fill every box from ADM data (global coordinates).
    pub fn fill_from_adm(&mut self, adm: impl Fn([f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) + Sync) {
        for node in self.levels.iter_mut().flatten() {
            let o = node.origin;
            node.grid.fill_from_adm(|x| adm([x[0] + o[0], x[1] + o[1], x[2] + o[2]]));
        }
    }

    /// Flat space on every box: lapse 1, no shift. The matter's fields stay as they are, 0 on a new tree.
    pub fn fill_flat(&mut self) {
        self.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
    }

    /// Set the matter's fields on every box: `fill` gets each point (global coordinates) and the fields there, in the order of the model's
    /// [`field_names`](crate::spacetime::matter::Matter::field_names).
    pub fn fill_matter(&mut self, fill: impl Fn([f64; 3], &mut [f64]) + Sync) {
        for node in self.levels.iter_mut().flatten() {
            let o = node.origin;
            node.grid.fill_matter(|x, f| fill([x[0] + o[0], x[1] + o[1], x[2] + o[2]], f));
        }
    }

    /// Box (l, i)'s centre from its parent's, in whole cells of the parent.
    pub(crate) fn cells_from_parent(&self, l: usize, i: usize) -> Cells {
        let b = &self.levels[l][i];
        place::offset(b.cells, self.levels[l - 1][b.parent].cells)
    }

    /// Whether every box's position is the one its whole cells say, to a thousandth of a cell.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn places_agree(&self) -> bool {
        let centre = self.levels[0][0].origin;
        self.levels.windows(2).all(|two| {
            let h = two[0][0].grid.h();
            two[1].iter().all(|b| (0..3).all(|a| (b.origin[a] - centre[a] - b.cells[a] as f64 * h).abs() <= 1e-3 * h))
        })
    }

    fn children(&self, l: usize, i: usize) -> Vec<usize> {
        match self.levels.get(l + 1) {
            Some(next) => (0..next.len()).filter(|&c| next[c].parent == i).collect(),
            None => Vec::new(),
        }
    }

    /// One step of the coarsest level by `dt` (level l takes 2^l steps).
    pub fn step(&mut self, dt: f64, params: &Z4cParams, eps_ko: f64) {
        let levels = self.levels.iter_mut().map(|l| l.iter_mut().map(Node::for_step).collect()).collect();
        let mut boxes = Z4cBoxes { levels, join: self.join, params, eps_ko };
        execute(Plan::kept(&mut self.plan, boxes.parents()), dt, &mut boxes);
        self.t += dt;
    }

    /// The shift β^i at `x`, interpolated on the finest box containing it; None if `x` lies outside every box.
    pub fn shift_at(&self, x: [f64; 3]) -> Option<[f64; 3]> {
        use crate::spacetime::z4c::Z_BETA;
        self.levels.iter().rev().flatten().find_map(|node| {
            let g = &node.grid;
            let local: [f64; 3] = std::array::from_fn(|a| x[a] - node.origin[a]);
            let st = g.raw().len() / g.n().pow(3);
            let b: Option<Vec<f64>> = (0..3).map(|k| crate::analysis::sphere::interpolate(g.raw(), g.n(), g.h(), st, Z_BETA + k, local).ok()).collect();
            b.map(|b| [b[0], b[1], b[2]])
        })
    }

    /// Move a puncture over the step of `dt` that this tree has just taken, along dx/dt = −β, second order in time: with the mean of
    /// the shift at the step's start (`start`, which [`RefinedTree::shift_at`] gave at `x` before the step) and at its end, at the
    /// place where `start` alone would take it. None if that place lies outside every box.
    ///
    /// ```no_run
    /// # fn go(tree: &mut numerical_relativity::mesh::refinement_tree::RefinedTree, mut x: [f64; 3], dt: f64) -> Option<()> {
    /// # let params = numerical_relativity::spacetime::z4c::Z4cParams::default();
    /// let start = tree.shift_at(x)?;
    /// tree.step(dt, &params, 0.1);
    /// x = tree.track_from(x, start, dt)?;
    /// # Some(())
    /// # }
    /// ```
    pub fn track_from(&self, x: [f64; 3], start: [f64; 3], dt: f64) -> Option<[f64; 3]> {
        let end = self.shift_at(predicted(x, start, dt))?;
        Some(mean_step(x, start, end, dt))
    }

    /// Move a puncture by `dt` along dx/dt = −β with this state's shift alone, interpolated on the finest box containing it: first
    /// order in time. [`RefinedTree::track_from`] is second order. Panics if `x` lies outside every box
    /// ([`RefinedTree::try_track`] returns None instead).
    pub fn track(&self, x: [f64; 3], dt: f64) -> [f64; 3] {
        self.try_track(x, dt).unwrap_or_else(|| panic!("puncture at {x:?} outside every box"))
    }

    /// [`RefinedTree::track`], None if `x` lies outside every box (e.g. after a shift that has blown up moved it
    /// far away).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn try_track(&self, x: [f64; 3], dt: f64) -> Option<[f64; 3]> {
        self.shift_at(x).map(|b| predicted(x, b, dt))
    }

    /// The points [`RefinedTree::shift_at`] reads for `x`: (level, box, first point of 4 on each axis).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn stencil_at(&self, x: [f64; 3]) -> Option<(usize, usize, [usize; 3])> {
        let boxes = self.levels.iter().enumerate().rev().flat_map(|(l, level)| level.iter().enumerate().map(move |(i, b)| (l, i, b)));
        boxes.into_iter().find_map(|(l, i, b)| {
            let axis = |a: usize| crate::analysis::sphere::axis_stencil(x[a] - b.origin[a], b.grid.n(), b.grid.h()).map(|s| s.0);
            Some((l, i, [axis(0)?, axis(1)?, axis(2)?]))
        })
    }

    /// The finest box containing `x`: (level, index).
    pub fn finest_at(&self, x: [f64; 3]) -> (usize, usize) {
        for l in (0..self.levels.len()).rev() {
            if let Some(i) = self.levels[l].iter().position(|n| n.contains(x)) {
                return (l, i);
            }
        }
        (0, 0)
    }

    /// Move the boxes of levels `from`.. toward the punctures they contain (the mean of those, after a merge),
    /// each by whole cells of its parent, coarsest level first; boxes that would overlap are merged. Returns
    /// whether anything changed, or an error when a box would leave its parent.
    pub fn follow(&mut self, from: usize, punctures: &[[f64; 3]]) -> crate::Result<bool> {
        self.follow_s(from, punctures).map_err(crate::Error::numerics)
    }

    fn follow_s(&mut self, from: usize, punctures: &[[f64; 3]]) -> Result<bool, String> {
        self.follow_to(from, FollowTarget::Punctures(punctures)).map_err(Into::into)
    }

    /// Move every box of levels `from`.. toward one `target` (the chain behaviour of [`Refined::follow`](crate::mesh::refinement::Refined::follow):
    /// `[grid] follow` in run files).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn follow_target(&mut self, from: usize, target: [f64; 3]) -> Result<bool, String> {
        self.follow_to(from, FollowTarget::Point(target)).map_err(Into::into)
    }

    /// Whether [`RefinedTree::follow`] would move anything.
    pub fn needs_follow(&self, from: usize, punctures: &[[f64; 3]]) -> bool {
        self.needs_follow_to(from, FollowTarget::Punctures(punctures))
    }

    /// Whether [`RefinedTree::follow_target`] would move anything.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn needs_follow_target(&self, from: usize, target: [f64; 3]) -> bool {
        self.needs_follow_to(from, FollowTarget::Point(target))
    }

    /// Whether [`RefinedTree::follow_to`] would move anything.
    pub fn needs_follow_to(&self, from: usize, target: FollowTarget) -> bool {
        (from.max(1)..self.levels.len()).any(|l| {
            let hp = self.levels[l - 1][0].grid.h();
            self.levels[l].iter().any(|n| target.of(n).is_some_and(|t| nearest(n.origin, t, hp) != [0; 3]))
        })
    }

    /// The moves [`RefinedTree::follow_to`] would make, in its order (coarsest level first, then by index),
    /// when it would only shift boxes; `None` when boxes would merge. Reads the layout only, not the fields.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn plan_follow(&self, from: usize, target: FollowTarget) -> Option<Vec<BoxMove>> {
        let mut shifts = Vec::new();
        for l in from.max(1)..self.levels.len() {
            let level = &self.levels[l];
            let mut places: Vec<Cells> = level.iter().map(|n| n.cells).collect();
            for (i, n) in level.iter().enumerate() {
                let hp = self.levels[l - 1][0].grid.h();
                let Some(t) = target.of(n) else { continue };
                let cells = nearest(n.origin, t, hp);
                if cells != [0; 3] {
                    places[i] = place::moved(n.cells, cells);
                    shifts.push(BoxMove { level: l, index: i, cells });
                }
            }
            for a in 0..level.len() {
                for b in a + 1..level.len() {
                    if place::overlap(places[a], level[a].grid.n(), places[b], level[b].grid.n()) {
                        return None;
                    }
                }
            }
        }
        Some(shifts)
    }

    /// Apply `shifts` (from [`RefinedTree::plan_follow`]) to the layout only: centres and time history end as
    /// [`RefinedTree::follow_to`] leaves them, with the same checks; the fields are not touched (the device that
    /// holds them moves the data).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn move_layout(&mut self, shifts: &[BoxMove]) -> Result<(), String> {
        for s in shifts {
            self.move_box(s.level, s.index, s.cells)?;
        }
        self.check_fits()
    }

    /// Move the boxes of levels `from`.. toward `target`: [`RefinedTree::follow`] or
    /// [`RefinedTree::follow_target`].
    pub fn follow_to(&mut self, from: usize, target: FollowTarget) -> crate::Result<bool> {
        self.follow_to_s(from, target).map_err(crate::Error::numerics)
    }

    fn follow_to_s(&mut self, from: usize, target: FollowTarget) -> Result<bool, String> {
        self.follow_with(from, |n| target.of(n))
    }

    /// Whether every level holds one box (a [`Refined`](crate::mesh::refinement::Refined) chain).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn is_chain(&self) -> bool {
        self.levels.iter().all(|l| l.len() == 1)
    }

    /// Box (l, i)'s time history: its parent's state at the previous parent time.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn older(&self, l: usize, i: usize) -> Option<&[f64]> {
        self.levels[l][i].older.as_deref()
    }

    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn set_older(&mut self, l: usize, i: usize, v: Option<Vec<f64>>) {
        self.levels[l][i].older = v;
    }

    /// Make the boxes of levels ≥ 1 match `layout` (per level: points per side, centre, parent), keeping the
    /// boxes that already match and creating the others empty (for restoring a checkpoint whose boxes moved
    /// or merged; the caller fills the fields).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn set_layout(&mut self, layout: &[Vec<(usize, [f64; 3], usize)>]) -> Result<(), String> {
        if layout.len() != self.levels.len() || layout[0].len() != 1 {
            return Err("checkpoint: the levels differ from the run file".into());
        }
        for l in 1..self.levels.len() {
            let h = self.levels[l][0].grid.h();
            let mut nodes = Vec::new();
            for &(n, origin, parent) in &layout[l] {
                let up = self.levels[l - 1].get(parent).ok_or("checkpoint: a box's parent is missing")?;
                let cells = place::read(origin, up.origin, up.cells, up.grid.h()).ok_or_else(|| off_the_points(l, origin))?;
                let keep = self.levels[l].iter().position(|nd| nd.grid.n() == n && nd.cells == cells);
                let grid = match keep {
                    Some(k) => self.levels[l][k].grid.clone(),
                    None => {
                        let mut g = self.levels[l][0].grid.empty_box(n, h);
                        g.set_prescribed_boundary(true);
                        g
                    }
                };
                nodes.push(Node::new(grid, origin, cells, parent, None));
            }
            self.levels[l] = nodes;
        }
        // (order 4 has been checked where the checkpoint was written)
        if self.join == JoinOrder::Four { Ok(()) } else { self.set_join_order_s(self.join) }
    }

    fn follow_with(&mut self, from: usize, target_of: impl Fn(&Node) -> Option<[f64; 3]>) -> Result<bool, String> {
        let mut changed = false;
        for l in from.max(1)..self.levels.len() {
            let hp = self.levels[l - 1][0].grid.h();
            for i in 0..self.levels[l].len() {
                let Some(target) = target_of(&self.levels[l][i]) else { continue };
                let cells = nearest(self.levels[l][i].origin, target, hp);
                if cells != [0; 3] {
                    self.shift_box(l, i, cells)?;
                    changed = true;
                }
            }
            changed |= self.merge_overlaps(l)?;
            // a moved or merged parent: its children must still fit (they move with the next level)
        }
        self.check_fits()?;
        Ok(changed)
    }

    /// Every box of levels ≥ 1 still fits its parent (the finest levels are checked when they move; this
    /// checks the rest after a follow).
    fn check_fits(&self) -> Result<(), String> {
        for l in 1..self.levels.len() {
            for i in 0..self.levels[l].len() {
                let p = &self.levels[l - 1][self.levels[l][i].parent];
                if !place::fits(self.levels[l][i].grid.n(), self.cells_from_parent(l, i), p.grid.n(), self.join.margin()) {
                    return Err(format!("a box of level {l} left its parent: enlarge level {} or follow from a finer level", l - 1));
                }
            }
        }
        Ok(())
    }

    /// Box (l, i)'s centre moved by `cells` of its parent's spacing.
    fn moved_origin(&self, l: usize, i: usize, cells: [i64; 3]) -> [f64; 3] {
        let hp = self.levels[l - 1][self.levels[l][i].parent].grid.h();
        std::array::from_fn(|a| self.levels[l][i].origin[a] + cells[a] as f64 * hp)
    }

    /// Move box (l, i)'s centre by `cells` of its parent's spacing, checking that it still fits its parent,
    /// and reset its children's time history; the fields are not touched. Returns the new offset from the
    /// parent's centre.
    fn move_box(&mut self, l: usize, i: usize, cells: [i64; 3]) -> Result<[f64; 3], String> {
        let p = self.levels[l][i].parent;
        let place = place::moved(self.levels[l][i].cells, cells);
        if !place::fits(self.levels[l][i].grid.n(), place::offset(place, self.levels[l - 1][p].cells), self.levels[l - 1][p].grid.n(), self.join.margin()) {
            return Err(format!("a box of level {l} would leave its parent following the punctures: enlarge level {}", l - 1));
        }
        let new_origin = self.moved_origin(l, i, cells);
        let d = std::array::from_fn(|a| new_origin[a] - self.levels[l - 1][p].origin[a]);
        (self.levels[l][i].origin, self.levels[l][i].cells) = (new_origin, place);
        self.levels[l][i].grid.set_origin(new_origin);
        for c in self.children(l, i) {
            self.levels[l + 1][c].older = None;
        }
        Ok(d)
    }

    /// Move box (l, i) by `cells` of its parent's spacing: still-covered points keep their values, the newly
    /// covered ones are filled from the parent; its children's time history is reset.
    fn shift_box(&mut self, l: usize, i: usize, cells: [i64; 3]) -> Result<(), String> {
        let d = self.move_box(l, i, cells)?;
        let p = self.levels[l][i].parent;
        let (hp, pn) = (self.levels[l - 1][p].grid.h(), self.levels[l - 1][p].grid.n());
        let parent = self.levels[l - 1][p].grid.raw().to_vec();
        let join = self.join;
        let node = &mut self.levels[l][i];
        let old = node.grid.raw().to_vec();
        let n = node.grid.n();
        let st = old.len() / n.pow(3);
        let hc = node.grid.h();
        let coord = |k: usize| (k as f64 - (n - 1) as f64 / 2.0) * hc;
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    let b = node.grid.index(ix, iy, iz);
                    let src = [ix as i64 + 2 * cells[0], iy as i64 + 2 * cells[1], iz as i64 + 2 * cells[2]];
                    if src.iter().all(|&v| v >= 0 && (v as usize) < n) {
                        let sb = ((src[0] as usize * n + src[1] as usize) * n + src[2] as usize) * st;
                        node.grid.raw_mut()[b..b + st].copy_from_slice(&old[sb..sb + st]);
                    } else {
                        let x = [coord(ix) + d[0], coord(iy) + d[1], coord(iz) + d[2]];
                        for f in 0..st {
                            node.grid.raw_mut()[b + f] = join.interpolate(&parent, pn, hp, st, f, x).ok_or("shift: a point outside its parent")?;
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// Merge overlapping boxes of level `l` (repeatedly) into cubes covering both; returns whether any merged.
    fn merge_overlaps(&mut self, l: usize) -> Result<bool, String> {
        let mut merged = false;
        'again: loop {
            let nodes = &self.levels[l];
            for a in 0..nodes.len() {
                for b in a + 1..nodes.len() {
                    if place::overlap(nodes[a].cells, nodes[a].grid.n(), nodes[b].cells, nodes[b].grid.n()) {
                        self.merge(l, a, b)?;
                        merged = true;
                        continue 'again;
                    }
                }
            }
            return Ok(merged);
        }
    }

    /// Replace boxes a < b of level `l` (same parent) by one cube covering both.
    fn merge(&mut self, l: usize, a: usize, b: usize) -> Result<(), String> {
        let (na, nb) = (&self.levels[l][a], &self.levels[l][b]);
        if na.parent != nb.parent {
            return Err(format!("level {l}: overlapping boxes with different parents"));
        }
        let p = na.parent;
        let (hc, st) = (na.grid.h(), na.grid.raw().len() / na.grid.n().pow(3));
        let (pnode, hp) = (&self.levels[l - 1][p], self.levels[l - 1][p].grid.h());
        let cube = Cube::of(na).merged(&Cube::of(nb), pnode.origin, hp);
        let (n, origin) = (cube.n, cube.origin);
        // (as `merged` computes it: a multiple of 2 hc)
        let half = (n - 1) as f64 / 2.0 * hc;
        let d = nearest(pnode.origin, origin, hp);
        let cells: Cells = std::array::from_fn(|k| 2 * pnode.cells[k] + d[k]);
        if !place::fits(n, d, pnode.grid.n(), self.join.margin()) {
            return Err(format!("level {l}: merged box (half-width {half}) does not fit its parent: enlarge level {}", l - 1));
        }
        let mut g = pnode.grid.empty_box(n, hc);
        g.set_prescribed_boundary(true);
        let parent = pnode.grid.raw().to_vec();
        let pn = pnode.grid.n();
        let coord = |k: usize| (k as f64 - (n - 1) as f64 / 2.0) * hc;
        // the value at a point of an old box, if it covers it
        let from_box = |node: &Node, i: [usize; 3]| -> Option<usize> {
            let m = node.grid.n();
            place::point_in(i, place::between(cells, n, node.cells, m), m).map(|i| node.grid.index(i[0], i[1], i[2]))
        };
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    let b = g.index(ix, iy, iz);
                    let x = [coord(ix) + origin[0], coord(iy) + origin[1], coord(iz) + origin[2]];
                    if let Some(s) = from_box(na, [ix, iy, iz]) {
                        g.raw_mut()[b..b + st].copy_from_slice(&na.grid.raw()[s..s + st]);
                    } else if let Some(s) = from_box(nb, [ix, iy, iz]) {
                        g.raw_mut()[b..b + st].copy_from_slice(&nb.grid.raw()[s..s + st]);
                    } else {
                        let xl = [x[0] - pnode.origin[0], x[1] - pnode.origin[1], x[2] - pnode.origin[2]];
                        for f in 0..st {
                            g.raw_mut()[b + f] = self.join.interpolate(&parent, pn, hp, st, f, xl).ok_or("merge: a point outside its parent")?;
                        }
                    }
                }
            }
        }
        let older = self.levels[l][a].older.take();
        self.levels[l][a] = Node::new(g, origin, cells, p, older);
        self.levels[l].remove(b);
        if let Some(next) = self.levels.get_mut(l + 1) {
            for c in next.iter_mut() {
                if c.parent == b {
                    c.parent = a;
                } else if c.parent > b {
                    c.parent -= 1;
                }
                if c.parent == a {
                    c.older = None;
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh::refinement::{nested_cubes, Refined};
    use crate::spacetime::z4c::Z_ALPHA;

    fn pulse(x: [f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) {
        let r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
        ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0 + 0.02 * (-r2).exp(), [0.0; 3])
    }

    /// A tree with one box per level is a `Refined` chain: the same steps give the same bits.
    #[test]
    fn a_single_chain_equals_refined_bit_for_bit() {
        let params = Z4cParams::default();
        let mut r = Refined::new(nested_cubes(21, 0.4, 3));
        r.fill_from_adm(pulse);
        let mut t = RefinedTree::new(nested_cubes(21, 0.4, 3).into_iter().map(|g| vec![(g, [0.0; 3])]).collect()).unwrap();
        t.fill_from_adm(pulse);
        for _ in 0..3 {
            r.step(0.1, &params, 0.1);
            t.step(0.1, &params, 0.1);
        }
        // following one target (run files' `[grid] follow`) moves both the same way
        let target = [0.3, -0.2, 0.1];
        r.try_follow(1, target).unwrap();
        assert!(t.needs_follow_target(1, target));
        t.follow_target(1, target).unwrap();
        for _ in 0..2 {
            r.step(0.1, &params, 0.1);
            t.step(0.1, &params, 0.1);
        }
        for l in 0..3 {
            let (a, b) = (r.levels[l].raw(), t.levels[l][0].grid.raw());
            assert!(a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits()), "level {l} differs");
            assert_eq!(r.origin(l), t.levels[l][0].origin);
        }
    }

    /// A smooth electromagnetic field (not a solution; enough to follow the values through the boxes).
    fn em(x: [f64; 3]) -> ([f64; 3], [f64; 3]) {
        let g = 1e-3 * (-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]) / 4.0).exp();
        ([-x[1] * g, x[0] * g, 0.3 * g], [0.2 * x[2] * g, 0.0, -0.5 * x[0] * g])
    }

    /// Electromagnetic fields on the tree: a chain of boxes with Maxwell matter steps
    /// and follows a target to the same bits as the `Refined` chain, every box keeping its fields.
    #[test]
    fn a_maxwell_chain_equals_refined_bit_for_bit() {
        use crate::spacetime::matter::Maxwell;
        let params = Z4cParams::default();
        let cubes = || RefinedTree::layout_with_matter(nested_cubes(21, 0.4, 3).into_iter().map(|g| vec![(g, [0.0; 3])]).collect(), Arc::new(Maxwell));
        let mut r = Refined::new(cubes().into_iter().map(|mut l| l.remove(0).0).collect());
        r.fill_from_adm(pulse);
        r.levels.iter_mut().for_each(|g| g.fill_em(em));
        let mut t = RefinedTree::new(cubes()).unwrap();
        t.fill_from_adm(pulse);
        t.fill_em(em);
        for _ in 0..3 {
            r.step(0.1, &params, 0.1);
            t.step(0.1, &params, 0.1);
        }
        let target = [0.3, -0.2, 0.1];
        r.try_follow(1, target).unwrap();
        t.follow_target(1, target).unwrap();
        for _ in 0..2 {
            r.step(0.1, &params, 0.1);
            t.step(0.1, &params, 0.1);
        }
        for l in 0..3 {
            let (a, b) = (r.levels[l].raw(), t.levels[l][0].grid.raw());
            assert!(t.levels[l][0].grid.has_maxwell() && a.len() == b.len());
            assert!(a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits()), "level {l} differs");
        }
        let e = t.levels[2][0].grid.get(10, 11, 10, crate::spacetime::z4c_grid::Z_E + 1);
        assert!(e.abs() > 1e-6, "the field is there: {e}");
    }

    /// Boxes created during a run keep the run's matter (S1): the layout for punctures with Maxwell, boxes that
    /// move and merge (the merged box keeps the old boxes' field values, computationally equivalent, identical to the
    /// last bit, where they covered it), a regrid that creates new boxes, and a checkpoint layout with new boxes: every
    /// box carries E and B.
    #[test]
    fn moved_merged_and_regridded_boxes_keep_the_electromagnetic_fields() {
        use crate::spacetime::matter::Maxwell;
        use crate::spacetime::z4c_grid::Z_E;
        let params = Z4cParams::default();
        let p = [[-4.8, 0.0, 0.0], [4.8, 0.0, 0.0]];
        let mut layout = RefinedTree::puncture_layout_with(29, 17, 0.8, 3, 1, [0.0; 3], &p, Some(Arc::new(Maxwell)));
        for (g, _) in layout[2].iter_mut() {
            *g = Z4cGrid::new_with_maxwell(9, 0.2, Z4cBoundary::Sommerfeld);
        }
        let mut t = RefinedTree::new(layout).unwrap();
        t.fill_from_adm(pulse);
        t.fill_em(em);
        // fields per point from the matter itself (22 Z4c fields plus its own)
        let st = crate::spacetime::z4c::Z4C_FIELDS + crate::spacetime::matter::Matter::field_names(&Maxwell).len();
        let nm = st - crate::spacetime::z4c::Z4C_FIELDS;
        let all_maxwell = |t: &RefinedTree| t.levels.iter().flatten().all(|nd| nd.grid.has_maxwell() && nd.grid.raw().len() == st * nd.grid.n().pow(3));
        assert!(all_maxwell(&t));
        let mut x = 4.8;
        let mut merges = 0;
        while x > 0.35 {
            t.step(0.2, &params, 0.1);
            x -= 0.1;
            let pts = [[-x, 0.0, 0.0], [x, 0.0, 0.0]];
            let before: Vec<(Vec<f64>, [f64; 3], usize)> = t.levels[2].iter().map(|nd| (nd.grid.raw().to_vec(), nd.origin, nd.grid.n())).collect();
            t.follow(1, &pts).unwrap();
            assert!(t.places_agree(), "x = {x}");
            assert!(all_maxwell(&t), "x = {x}");
            if t.levels[2].len() == 1 && before.len() == 2 {
                merges += 1;
                let m = &t.levels[2][0];
                let (old, o, nb) = &before[1];
                let c = (nb - 1) / 2;
                let idx: Vec<usize> = (0..3).map(|k| ((o[k] - m.origin[k]) / m.grid.h() + (m.grid.n() - 1) as f64 / 2.0).round() as usize).collect();
                let (bo, bm) = (((c * nb + c) * nb + c) * st, m.grid.index(idx[0], idx[1], idx[2]));
                for f in Z_E..Z_E + nm {
                    assert_eq!(old[bo + f].to_bits(), m.grid.raw()[bm + f].to_bits(), "field {f}");
                }
            }
        }
        assert_eq!(merges, 1);
        // a regrid around a tagged point: new boxes with the fields interpolated from their parents
        let s = RegridSettings { from: 1, criterion: RefineCriterion::LapseGradient, threshold: 1e9, buffer: 1, ..Default::default() };
        let tagger = |_l: usize, x: [f64; 3], _h: f64| (x[0] - 1.6).abs() < 0.7 && (x[1] - 0.8).abs() < 0.7 && x[2].abs() < 0.7;
        let rep = t.regrid(&s, Some(&tagger)).unwrap();
        assert!(rep.changed && t.places_agree());
        assert!(all_maxwell(&t));
        t.step(0.2, &params, 0.1);
        let e = t.levels.iter().flatten().flat_map(|nd| nd.grid.raw().chunks_exact(st).map(|v| v[Z_E].abs())).fold(0.0f64, f64::max);
        assert!(e > 1e-5 && e.is_finite(), "largest |E^x| {e}");
        // a checkpoint layout with a box that is not there yet
        let mut lay: Vec<Vec<(usize, [f64; 3], usize)>> = t.levels.iter().map(|l| l.iter().map(|nd| (nd.grid.n(), nd.origin, nd.parent)).collect()).collect();
        lay[1][0].1[0] += 0.8;
        t.set_layout(&lay).unwrap();
        assert!(all_maxwell(&t) && t.places_agree());
        // a place changed by one, or a position moved without its place, is noticed; a layout between the points is refused with its value
        t.levels[2][0].cells[1] += 1;
        assert!(!t.places_agree());
        t.levels[2][0].cells[1] -= 1;
        assert!(t.places_agree());
        t.levels[1][0].origin[2] += 0.8;
        assert!(!t.places_agree());
        lay[1][0].1[0] += 0.3;
        let e = t.set_layout(&lay).unwrap_err();
        assert!(e.contains("not centred on a point") && e.contains(&format!("{:?}", lay[1][0].1)), "{e}");
    }

    /// Boxes that merge while their points orbit: the level-1 boxes meet with the points on a diagonal, and the
    /// merged box must still hold the finest boxes a quarter orbit later, when the same separation lies along
    /// an axis (a cube that only just covered the two boxes on the diagonal did not: R1 with wide boxes stopped
    /// at t = 65, 14 Dec 2026).
    #[test]
    fn merged_boxes_still_fit_after_the_points_rotate() {
        let r = 4.4;
        // level 0: half-width 16; levels 1 and 2 per point: half-widths 3.2 and 0.8
        let mut layout = RefinedTree::puncture_layout(41, 17, 0.8, 3, 1, [0.0; 3], &[[r, 0.0, 0.0], [-r, 0.0, 0.0]]);
        for (g, _) in layout[2].iter_mut() {
            *g = Z4cGrid::new(9, 0.2, Z4cBoundary::Sommerfeld);
        }
        let mut t = RefinedTree::new(layout).unwrap();
        let mut merged_at = None;
        for deg in 1..=135 {
            let a = (deg as f64).to_radians();
            let pts = [[r * a.cos(), r * a.sin(), 0.0], [-r * a.cos(), -r * a.sin(), 0.0]];
            t.follow(1, &pts).unwrap_or_else(|e| panic!("at {deg}°: {e}"));
            assert!(t.places_agree());
            if t.levels[1].len() == 1 && merged_at.is_none() {
                merged_at = Some(deg);
            }
            for (l, level) in t.levels.iter().enumerate().skip(1) {
                assert!(pts.iter().all(|p| level.iter().any(|n| n.contains(*p))), "level {l} lost a point at {deg}°");
            }
        }
        let m = merged_at.expect("the level-1 boxes merge");
        assert!((30..=50).contains(&m), "they meet well before the axis (at {m}°)");
        assert_eq!(t.levels[2].len(), 2, "the finest boxes stay apart");
    }

    /// Two chains, one per "puncture": the boxes are placed and nested as asked, both evolve a pulse
    /// symmetrically (mirror images to round-off), and following two approaching points merges first the
    /// level-1 boxes, then the finest ones, the merged box keeping the old boxes' values where they covered it.
    #[test]
    fn two_chains_step_follow_and_merge() {
        let params = Z4cParams::default();
        let p = [[-4.8, 0.0, 0.0], [4.8, 0.0, 0.0]];
        // level 0: half-width 11.2; levels 1 and 2 per puncture: half-widths 3.2 and 0.8
        let mut layout = RefinedTree::puncture_layout(29, 17, 0.8, 3, 1, [0.0; 3], &p);
        for (g, o) in layout[2].iter_mut() {
            *g = Z4cGrid::new(9, 0.2, Z4cBoundary::Sommerfeld);
            let _ = o;
        }
        let mut t = RefinedTree::new(layout).unwrap();
        assert_eq!(t.levels.iter().map(|l| l.len()).collect::<Vec<_>>(), [1, 2, 2]);
        assert_eq!(t.levels[2][1].parent, 1);
        assert!((t.levels[2][1].origin[0] - 4.8).abs() < 1e-12);
        t.fill_from_adm(pulse);
        for _ in 0..2 {
            t.step(0.2, &params, 0.1);
        }
        let (a, b) = (&t.levels[2][0].grid, &t.levels[2][1].grid);
        let n = a.n();
        let mut d = 0.0f64;
        for i in 0..n {
            for j in 0..n {
                for k in 0..n {
                    d = d.max((a.get(i, j, k, Z_ALPHA) - b.get(n - 1 - i, j, k, Z_ALPHA)).abs());
                }
            }
        }
        assert!(d < 1e-12, "mirror difference {d}");
        // the points approach in steps of 0.1; the boxes follow and merge level by level
        let mut x = 4.8;
        let mut seen_level1_merge = false;
        while x > 0.35 {
            x -= 0.1;
            let pts = [[-x, 0.0, 0.0], [x, 0.0, 0.0]];
            let finest_before: Vec<(Vec<f64>, [f64; 3], usize)> = t.levels[2].iter().map(|nd| (nd.grid.raw().to_vec(), nd.origin, nd.grid.n())).collect();
            t.follow(1, &pts).unwrap();
            if t.levels[1].len() == 1 {
                seen_level1_merge = true;
            }
            if t.levels[2].len() == 1 && finest_before.len() == 2 {
                // just merged: a point of the old left box keeps its bits in the merged box
                assert!(seen_level1_merge, "the level-1 boxes merge first");
                let m = &t.levels[2][0];
                let (old, o, nb) = &finest_before[0];
                let st = old.len() / nb.pow(3);
                let c = (nb - 1) / 2;
                let g = [o[0], o[1], o[2]];
                let idx: Vec<usize> = (0..3).map(|k| ((g[k] - m.origin[k]) / m.grid.h() + (m.grid.n() - 1) as f64 / 2.0).round() as usize).collect();
                let (bo, bm) = (((c * nb + c) * nb + c) * st, m.grid.index(idx[0], idx[1], idx[2]));
                assert_eq!(old[bo + Z_ALPHA].to_bits(), m.grid.raw()[bm + Z_ALPHA].to_bits());
                assert!(m.contains(pts[0]) && m.contains(pts[1]));
            }
        }
        assert_eq!(t.levels.iter().map(|l| l.len()).collect::<Vec<_>>(), [1, 1, 1]);
        // and the merged tree still steps
        t.step(0.2, &params, 0.1);
        assert!(t.levels.iter().flatten().all(|nd| nd.grid.raw().iter().all(|v| v.is_finite())));
    }

    /// `plan_follow` + `move_layout` (the split a GPU uses: layout here, data on the device) leave the layout
    /// and time history exactly as `follow` does while boxes only shift, and `plan_follow` declines exactly
    /// when `follow` merges boxes.
    #[test]
    fn planned_moves_equal_follow() {
        let params = Z4cParams::default();
        let p = [[-4.8, 0.0, 0.0], [4.8, 0.0, 0.0]];
        let make = || {
            let mut layout = RefinedTree::puncture_layout(29, 17, 0.8, 3, 1, [0.0; 3], &p);
            for (g, _) in layout[2].iter_mut() {
                *g = Z4cGrid::new(9, 0.2, Z4cBoundary::Sommerfeld);
            }
            let mut t = RefinedTree::new(layout).unwrap();
            t.fill_from_adm(pulse);
            t
        };
        let (mut full, mut split) = (make(), make());
        let (mut x, mut moved, mut merged) = (4.8, 0, 0);
        while x > 0.35 {
            full.step(0.2, &params, 0.1);
            split.step(0.2, &params, 0.1);
            x -= 0.1;
            let pts = [[-x, 0.0, 0.0], [x, 0.0, 0.0]];
            let target = FollowTarget::Punctures(&pts);
            let before = full.levels.iter().map(|l| l.len()).sum::<usize>();
            let plan = split.plan_follow(1, target);
            assert_eq!(full.follow(1, &pts).unwrap(), split.needs_follow_to(1, target));
            match &plan {
                Some(shifts) => {
                    split.move_layout(shifts).unwrap();
                    assert!(split.places_agree());
                    moved += shifts.len();
                }
                None => {
                    split.follow(1, &pts).unwrap();
                    merged += 1;
                }
            }
            assert_eq!(plan.is_none(), full.levels.iter().map(|l| l.len()).sum::<usize>() < before, "x = {x}: plan and merge disagree");
            for (a, b) in full.levels.iter().flatten().zip(split.levels.iter().flatten()) {
                assert_eq!((a.origin, a.parent, a.grid.n(), a.older.is_some()), (b.origin, b.parent, b.grid.n(), b.older.is_some()), "x = {x}");
            }
        }
        assert!(moved > 10 && merged == 2, "{moved} moves, {merged} merges");
        // one target (`[grid] follow`): the same plan as follow_target
        let target = [0.4, -0.2, 0.0];
        let shifts = split.plan_follow(1, FollowTarget::Point(target)).unwrap();
        full.follow_target(1, target).unwrap();
        split.move_layout(&shifts).unwrap();
        for (a, b) in full.levels.iter().flatten().zip(split.levels.iter().flatten()) {
            assert_eq!(a.origin, b.origin);
        }
    }

    /// A lapse pulse through two fine boxes (one per "puncture", at x = ±2) inside one coarse box: both agree
    /// with a uniform grid of the fine spacing, and the difference converges as everything is refined.
    #[test]
    #[ignore = "about a minute; run with --ignored"]
    fn two_boxes_converge_to_a_uniform_grid() {
        let params = Z4cParams::default();
        let run = |n: usize, h0: f64| {
            let nf = (2.0 / (0.5 * h0)).round() as usize + 1;
            let layout = vec![
                vec![(Z4cGrid::new(n, h0, Z4cBoundary::Sommerfeld), [0.0; 3])],
                vec![(Z4cGrid::new(nf, 0.5 * h0, Z4cBoundary::Sommerfeld), [-2.0, 0.0, 0.0]), (Z4cGrid::new(nf, 0.5 * h0, Z4cBoundary::Sommerfeld), [2.0, 0.0, 0.0])],
            ];
            let mut t = RefinedTree::new(layout).unwrap();
            t.fill_from_adm(pulse);
            let mut u = Z4cGrid::new(2 * n - 1, h0 / 2.0, Z4cBoundary::Sommerfeld);
            u.fill_from_adm(pulse);
            let dt = 0.25 * h0;
            for _ in 0..(2.0 / dt).round() as usize {
                t.step(dt, &params, 0.1);
                for _ in 0..2 {
                    u.step_rk4(0.5 * dt, &params, 0.1);
                }
            }
            let mut d = 0.0f64;
            for b in &t.levels[1] {
                let f = &b.grid;
                let nf = f.n();
                let c = (u.n() - 1) as i64 / 2;
                let shift = (b.origin[0] / f.h()).round() as i64;
                for i in 3..nf - 3 {
                    for j in 3..nf - 3 {
                        for k in 3..nf - 3 {
                            let o = |q: usize, s: i64| (c + s + q as i64 - (nf as i64 - 1) / 2) as usize;
                            d = d.max((f.get(i, j, k, Z_ALPHA) - u.get(o(i, shift), o(j, 0), o(k, 0), Z_ALPHA)).abs());
                        }
                    }
                }
            }
            d
        };
        let (d1, d2) = (run(21, 0.5), run(41, 0.25));
        println!("two boxes vs uniform: max diff {d1:.2e} → {d2:.2e} (order {:.2})", (d1 / d2).log2());
        // measured 3.24 (19 Dec 2026); the interface is 4th order in space and 2nd in time, and the difference to a uniform
        // grid cancels the error both share, so the order is not the scheme's: assert 3 (D30), not 2
        assert!((d1 / d2).log2() > 3.0 && d2 < 1e-4, "{d1:e} → {d2:e}");
    }
}
