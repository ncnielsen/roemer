//! Mesh refinement for the GH fields: the Berger–Oliger scheme of [`crate::mesh::refinement_tree::RefinedTree`] (nested
//! cubic boxes, each finer level with half the spacing and two RK4 steps per parent step, its band of three points, or
//! four with [`GhTree::set_sixth_order`], filled from the parent at every stage by Lagrange interpolation in space ([`JoinOrder`]: 4 points per axis, or 6) and quadratic
//! interpolation in time, the children injected into their parent after its step), on [`GhGrid`]s, with boxes that move with a
//! target (the black hole) by whole parent cells, and the same excised sphere on every level.
//!
//! Several boxes per level are allowed (each with its parent); boxes of a level must not overlap (no merging yet:
//! binary black holes in GH need it).

use super::equations::{GhParams, NF, spatial_determinant};
use super::excision::Excision;
use super::grid::{GhBoundary, GhGrid, MAX_FIELDS, SIXTH_ORDER};
use super::grid::{GhKernel, PointKernel};
use crate::mesh::join::JoinOrder;
use crate::mesh::nested::{MARGIN, RESTRICT_MARGIN};
use crate::mesh::place::{self, Cells, nearest};
use crate::mesh::step::{BoxId, Boxes, Interval, Plan, execute};
use rayon::prelude::*;

/// One box.
pub struct GhNode {
    pub grid: GhGrid,
    /// Its centre in whole cells ([`place::Cells`]); changes together with the grid's `origin`.
    cells: Cells,
    /// The box's parent on the next coarser level (0 on level 0).
    pub parent: usize,
    /// The parent's state at the previous parent time (quadratic time interpolation of the band).
    older: Option<Vec<f64>>,
}

impl GhNode {
    fn for_step(&mut self) -> GhBox<'_> {
        GhBox {
            grid: &mut self.grid,
            parent: self.parent,
            older: &mut self.older,
        }
    }

    pub fn half_width(&self) -> f64 {
        (self.grid.n() - 1) as f64 / 2.0 * self.grid.h()
    }
    pub fn contains(&self, x: [f64; 3]) -> bool {
        let hw = self.half_width();
        (0..3).all(|a| (x[a] - self.grid.origin[a]).abs() <= hw + 1e-12)
    }
    /// The place of a child centred on `origin`, if that is a point of this box's lattice.
    fn place_below(&self, origin: [f64; 3]) -> Option<Cells> {
        place::read(origin, self.grid.origin, self.cells, self.grid.h())
    }
    pub fn older(&self) -> Option<&[f64]> {
        self.older.as_deref()
    }
    pub(crate) fn older_mut(&mut self) -> Option<&mut [f64]> {
        self.older.as_deref_mut()
    }
    pub fn set_older(&mut self, v: Option<Vec<f64>>) {
        self.older = v;
    }
}

/// The tree; `levels[0]` holds one box.
pub struct GhTree {
    pub levels: Vec<Vec<GhNode>>,
    pub t: f64,
    excision: Option<Excision>,
    /// How the boxes take values from their parents.
    join: JoinOrder,
    /// What the last step did, in order.
    plan: Option<Plan>,
}

/// The first point of a box, counted from its face, whose values its parent takes.
const COPIED_FROM: usize = RESTRICT_MARGIN + (RESTRICT_MARGIN % 2);

/// A parent's states for a child's band: (old, new, older, parent n, parent h, parent origin).
type ParentData<'a> = (
    &'a [f64],
    &'a [f64],
    Option<&'a [f64]>,
    usize,
    f64,
    [f64; 3],
);

/// One box for [`crate::mesh::step::execute`]: its grid, and where its parent's earlier values are kept.
pub(super) struct GhBox<'a> {
    pub grid: &'a mut GhGrid,
    pub parent: usize,
    pub older: &'a mut Option<Vec<f64>>,
}

/// The boxes of every level, with what the equations need; `outer(grid, frac)` sets the coarsest box's band.
pub(super) struct GhBoxes<'a> {
    pub levels: Vec<Vec<GhBox<'a>>>,
    pub kernel: &'a dyn PointKernel,
    pub eps_ko: f64,
    pub join: JoinOrder,
    pub outer: &'a mut dyn FnMut(&mut GhGrid, f64),
}

impl<'a> GhBoxes<'a> {
    /// The box and its parent.
    fn with_parent(&mut self, b: BoxId) -> (&mut GhBox<'a>, &mut GhGrid) {
        let (up, down) = self.levels.split_at_mut(b.level);
        let child = &mut down[0][b.index];
        let parent = child.parent;
        (child, up[b.level - 1][parent].grid)
    }
}

impl Boxes for GhBoxes<'_> {
    fn values(&mut self, b: BoxId) -> &mut [f64] {
        self.levels[b.level][b.index].grid.raw_mut()
    }
    fn rates(&self, b: BoxId) -> Vec<f64> {
        self.levels[b.level][b.index]
            .grid
            .rhs_kernel(self.kernel, self.eps_ko)
    }
    fn edge(&mut self, at: f64) {
        (self.outer)(self.levels[0][0].grid, at);
    }
    fn finish(&mut self, b: BoxId) {
        self.levels[b.level][b.index].grid.refill();
    }
    fn band(&mut self, b: BoxId, values: Interval, at: f64) {
        let join = self.join;
        let (child, parent) = self.with_parent(b);
        GhTree::fill_band(
            child.grid,
            (
                values.before,
                values.after,
                child.older.as_deref(),
                parent.n(),
                parent.h(),
                parent.origin,
            ),
            at,
            join,
        );
    }
    fn hand(&mut self, b: BoxId, earlier: Vec<f64>) {
        *self.levels[b.level][b.index].older = Some(earlier);
    }
    fn inject(&mut self, b: BoxId) {
        let (child, parent) = self.with_parent(b);
        GhTree::restrict(parent, child.grid);
    }
}

impl GhTree {
    /// The tree from boxes per level, coarsest first, each a cubic grid centred on its `origin`. Level 0 is one box
    /// (its boundary as given: radiative, constraint-preserving, or fixed with values set by [`Self::step_with`]); finer boxes need
    /// n ≡ 1 (mod 4), half the spacing, a centre on a point of their parent, and room in it; their band is set to
    /// fixed (filled from the parent).
    pub fn new(levels: Vec<Vec<GhGrid>>) -> Result<Self, String> {
        if levels.is_empty() || levels[0].len() != 1 {
            return Err("level 0 must be exactly one box".into());
        }
        let mut tree = Self {
            levels: Vec::new(),
            t: 0.0,
            excision: None,
            join: JoinOrder::Four,
            plan: None,
        };
        for (l, boxes) in levels.into_iter().enumerate() {
            let mut nodes = Vec::new();
            for mut g in boxes {
                if g.sixth_order() {
                    return Err(format!(
                        "{SIXTH_ORDER} are chosen for a whole refined tree, when it is made"
                    ));
                }
                if g.boundary() == GhBoundary::Periodic || g.dims() != [g.n(); 3] {
                    return Err("GH refinement needs cubic, non-periodic boxes".into());
                }
                let (parent, cells) = if l == 0 {
                    (0, [0; 3])
                } else {
                    let up = &tree.levels[l - 1];
                    let hp = up[0].grid.h();
                    if g.n() % 4 != 1 || (g.h() * 2.0 - hp).abs() > 1e-12 * hp {
                        return Err(format!(
                            "level {l}: a box needs n ≡ 1 (mod 4) and half the spacing of level {}",
                            l - 1
                        ));
                    }
                    let i = up
                        .iter()
                        .position(|p| {
                            place::fits(
                                g.n(),
                                nearest(p.grid.origin, g.origin, hp),
                                p.grid.n(),
                                MARGIN,
                            )
                        })
                        .ok_or(format!(
                            "level {l}: the box at {:?} lies in no box of level {}",
                            g.origin,
                            l - 1
                        ))?;
                    let cells = up[i].place_below(g.origin).ok_or_else(|| {
                        format!(
                            "level {l}: the box at {:?} is not centred on a point of its parent",
                            g.origin
                        )
                    })?;
                    g.set_boundary(GhBoundary::Fixed);
                    (i, cells)
                };
                nodes.push(GhNode {
                    grid: g,
                    cells,
                    parent,
                    older: None,
                });
            }
            tree.levels.push(nodes);
        }
        Ok(tree)
    }

    /// Nested cubes of `n` points centred on `centre`, level l with spacing h0/2^l; level 0 with `boundary`.
    pub fn nested(
        n: usize,
        h0: f64,
        n_levels: usize,
        centre: [f64; 3],
        boundary: GhBoundary,
    ) -> Result<Self, String> {
        let levels = (0..n_levels)
            .map(|l| {
                vec![GhGrid::new(
                    n,
                    h0 / (1u64 << l) as f64,
                    if l == 0 { boundary } else { GhBoundary::Fixed },
                    centre,
                )]
            })
            .collect();
        Self::new(levels)
    }

    /// [`Self::nested`] with boxes of another field count (`flat`: the fields' flat values; [`GhGrid::with_fields`]).
    pub fn nested_with(
        n: usize,
        h0: f64,
        n_levels: usize,
        centre: [f64; 3],
        boundary: GhBoundary,
        flat: &[f64],
    ) -> Result<Self, String> {
        let levels = (0..n_levels)
            .map(|l| {
                vec![
                    GhGrid::new(
                        n,
                        h0 / (1u64 << l) as f64,
                        if l == 0 { boundary } else { GhBoundary::Fixed },
                        centre,
                    )
                    .with_fields(flat.to_vec()),
                ]
            })
            .collect();
        Self::new(levels)
    }

    /// Set every box from `f(x)` (global coordinates).
    pub fn fill(&mut self, f: impl Fn([f64; 3]) -> [f64; NF] + Sync) {
        for node in self.levels.iter_mut().flatten() {
            node.grid.fill(&f);
        }
        if let Some(e) = self.excision {
            self.set_excision(Some(e)).expect("excision fitted before");
        }
    }

    /// Set every box: `f(x, row)` writes the fields at x (for another [`PointKernel`]; the boxes made with
    /// [`GhGrid::with_fields`]).
    pub fn fill_with(&mut self, f: impl Fn([f64; 3], &mut [f64]) + Sync) {
        for node in self.levels.iter_mut().flatten() {
            node.grid.fill_with(&f);
        }
        if let Some(e) = self.excision {
            self.set_excision(Some(e)).expect("excision fitted before");
        }
    }

    pub fn excision(&self) -> Option<Excision> {
        self.excision
    }

    /// Simple excision (copied time derivatives) or one-sided differences on every box ([`GhGrid::set_copy_rhs`]).
    pub fn set_copy_rhs(&mut self, on: bool) -> Result<(), String> {
        for node in self.levels.iter_mut().flatten() {
            node.grid.set_copy_rhs(on)?;
        }
        Ok(())
    }

    /// How the boxes take values from their parents.
    pub fn join_order(&self) -> JoinOrder {
        self.join
    }

    /// Take values from the parents in order `join` from now on, as
    /// [`RefinedTree::set_join_order`](crate::mesh::refinement_tree::RefinedTree::set_join_order) (a new tree: 4 points per axis). An error, and
    /// nothing changed, if a box lies too near to its parent's faces.
    pub fn set_join_order(&mut self, join: JoinOrder) -> Result<(), String> {
        self.check_room(join, self.band())?;
        self.join = join;
        Ok(())
    }

    /// Points of the outer band of every box.
    fn band(&self) -> usize {
        self.levels[0][0].grid.band()
    }

    /// An error if the interpolation of order `join` would read the outer `band` points of a parent.
    fn check_room(&self, join: JoinOrder, band: usize) -> Result<(), String> {
        for l in 1..self.levels.len() {
            for b in &self.levels[l] {
                let p = &self.levels[l - 1][b.parent];
                let d = place::offset(b.cells, p.cells);
                if !place::fits(b.grid.n(), d, p.grid.n(), join.margin_beside(band)) {
                    return Err(join.too_near_beside(
                        band,
                        l,
                        b.half_width(),
                        b.grid.origin,
                        p.grid.h(),
                    ));
                }
            }
        }
        Ok(())
    }

    pub fn sixth_order(&self) -> bool {
        self.levels[0][0].grid.sixth_order()
    }

    /// Differences of sixth order on every box ([`GhGrid::set_sixth_order`]); off in a new tree. The boxes' bands are then four points wide, so that
    /// a box must lie one cell farther inside its parent. The joins keep their order: [`Self::set_join_order`].
    ///
    /// An error, and nothing changed, for what a single grid refuses and for a box too near to its parent's faces.
    pub fn set_sixth_order(&mut self, on: bool) -> Result<(), String> {
        let before = self.sixth_order();
        let set = |tree: &mut Self, on: bool| {
            let mut all = tree.levels.iter_mut().flatten();
            all.try_for_each(|n| n.grid.set_sixth_order(on))
        };
        set(self, on)
            .and_then(|_| self.check_room(self.join, self.band()))
            .inspect_err(|_| set(self, before).expect("as it was"))
    }

    /// An error if a point with copied time derivatives lies at `horizon` or beyond, unless a finer box gives the point its values after every step.
    pub fn check_copied_radius(&self, horizon: f64) -> Result<(), String> {
        let Some(e) = self.excision else {
            return Ok(());
        };
        for (l, level) in self.levels.iter().enumerate() {
            for (i, node) in level.iter().enumerate() {
                let children = self.children(l, i);
                let given = |x: [f64; 3]| {
                    children.iter().any(|&c| {
                        let g = &self.levels[l + 1][c].grid;
                        let half = ((g.n() - 1) as f64 / 2.0 - COPIED_FROM as f64) * g.h();
                        (0..3).all(|a| (x[a] - g.origin[a]).abs() <= half + 1e-9 * g.h())
                    })
                };
                let [_, ny, nz] = node.grid.dims();
                let radius = node
                    .grid
                    .copy_list()
                    .iter()
                    .map(|c| {
                        node.grid
                            .point(c.point / (ny * nz), (c.point / nz) % ny, c.point % nz)
                    })
                    .filter(|x| !given(*x))
                    .map(|x| {
                        (0..3)
                            .map(|a| (x[a] - e.centre[a]).powi(2))
                            .sum::<f64>()
                            .sqrt()
                    })
                    .fold(0.0, f64::max);
                if radius >= horizon {
                    return Err(format!(
                        "level {l}: the points with copied time derivatives reach radius {radius:.3}, the horizon is at {horizon:.3}: take a smaller spacing, a smaller excised sphere or a larger box of level {}",
                        l + 1
                    ));
                }
            }
        }
        Ok(())
    }

    /// [`GhGrid::set_shift_term`] on every grid.
    pub fn set_shift_term(&mut self, on: bool) {
        self.levels
            .iter_mut()
            .flatten()
            .for_each(|n| n.grid.set_shift_term(on));
    }

    /// [`GhGrid::set_copy_reach`] on every box.
    pub fn set_copy_reach(&mut self, reach: u32) -> Result<(), String> {
        for node in self.levels.iter_mut().flatten() {
            node.grid.set_copy_reach(reach)?;
        }
        Ok(())
    }

    /// Excise the sphere on every box it meets (or stop with None). Deep excised points are set to flat space.
    pub fn set_excision(&mut self, ex: Option<Excision>) -> Result<(), String> {
        for node in self.levels.iter_mut().flatten() {
            let meets = ex.is_some_and(|e| {
                let hw = node.half_width();
                (0..3).all(|a| (e.centre[a] - node.grid.origin[a]).abs() <= hw + e.reach())
            });
            node.grid.set_excision(if meets { ex } else { None })?;
        }
        self.excision = ex;
        Ok(())
    }

    /// Put box (l, i) at `origin` (a saved state's); an error if that is no point of its parent.
    pub(crate) fn put(&mut self, l: usize, i: usize, origin: [f64; 3]) -> Result<(), String> {
        let at = self
            .levels
            .get(l)
            .and_then(|v| v.get(i))
            .ok_or("checkpoint: another layout of boxes")?;
        let cells = match l {
            0 => [0; 3],
            _ => self.levels[l - 1][at.parent]
                .place_below(origin)
                .ok_or_else(|| {
                    format!(
                        "level {l}: the box at {origin:?} is not centred on a point of its parent"
                    )
                })?,
        };
        let node = &mut self.levels[l][i];
        (node.grid.origin, node.cells) = (origin, cells);
        Ok(())
    }

    /// As [`RefinedTree::places_agree`](crate::mesh::refinement_tree::RefinedTree::places_agree).
    #[cfg(test)]
    pub(crate) fn places_agree(&self) -> bool {
        let centre = self.levels[0][0].grid.origin;
        self.levels.windows(2).all(|two| {
            let h = two[0][0].grid.h();
            two[1].iter().all(|b| {
                (0..3).all(|a| {
                    (b.grid.origin[a] - centre[a] - b.cells[a] as f64 * h).abs() <= 1e-3 * h
                })
            })
        })
    }

    fn children(&self, l: usize, i: usize) -> Vec<usize> {
        match self.levels.get(l + 1) {
            Some(next) => (0..next.len()).filter(|&c| next[c].parent == i).collect(),
            None => Vec::new(),
        }
    }

    /// Fill a child's band from its parent at time fraction `s` of the parent step (quadratic in time with
    /// `older`, else linear).
    pub fn fill_band(child: &mut GhGrid, parent: ParentData, s: f64, join: JoinOrder) {
        let (old, new, older, pn, ph, porigin) = parent;
        let n = child.n();
        let (w_older, w_old, w_new) = match older {
            Some(_) => (0.5 * s * (s - 1.0), 1.0 - s * s, 0.5 * s * (s + 1.0)),
            None => (0.0, 1.0 - s, s),
        };
        let (nf, band) = (child.nf(), child.band());
        let along =
            |a: usize| -> Vec<f64> { (0..n).map(|i| child.coord(a, i) - porigin[a]).collect() };
        let [x, y, z] = [along(0), along(1), along(2)];
        let inside = |i: usize| i >= band && i < n - band;
        child
            .raw_mut()
            .par_chunks_mut(n * n * nf)
            .enumerate()
            .for_each(|(ix, slab)| {
                for (p, out) in slab.chunks_mut(nf).enumerate() {
                    let (iy, iz) = (p / n, p % n);
                    if inside(ix) && inside(iy) && inside(iz) {
                        continue;
                    }
                    let at = |state: &[f64]| {
                        let mut v = [0.0; MAX_FIELDS];
                        join.interpolate_all(
                            state,
                            pn,
                            ph,
                            nf,
                            [x[ix], y[iy], z[iz]],
                            &mut v[..nf],
                        )
                        .expect("a refined box must lie inside its parent");
                        v
                    };
                    let (first, last, before) = (at(old), at(new), older.map(at));
                    for (f, out) in out.iter_mut().enumerate() {
                        let mut v = w_old * first[f] + w_new * last[f];
                        if let Some(b) = &before {
                            v += w_older * b[f];
                        }
                        *out = v;
                    }
                }
            });
    }

    /// Inject the child's values into the coincident parent points of the child's interior.
    pub fn restrict(parent: &mut GhGrid, child: &GhGrid) {
        let (nc, np) = (child.n(), parent.n());
        let off: [usize; 3] =
            place::first_point(np, nc, nearest(parent.origin, child.origin, parent.h()))
                .map(|v| v as usize);
        let lo = COPIED_FROM;
        for cx in (lo..nc - lo).step_by(2) {
            for cy in (lo..nc - lo).step_by(2) {
                for cz in (lo..nc - lo).step_by(2) {
                    let nf = child.nf();
                    let bc = child.index(cx, cy, cz) * nf;
                    let bp = parent.index(off[0] + cx / 2, off[1] + cy / 2, off[2] + cz / 2) * nf;
                    parent.raw_mut()[bp..bp + nf].copy_from_slice(&child.raw()[bc..bc + nf]);
                }
            }
        }
    }

    /// One step of level 0 by `dt` (level l takes 2^l steps); `outer(grid, t)` sets level 0's band when it is fixed.
    pub fn step_with(
        &mut self,
        dt: f64,
        p: &GhParams,
        eps_ko: f64,
        outer: &dyn Fn(&mut GhGrid, f64),
    ) {
        self.step_kernel_with(dt, &GhKernel(p), eps_ko, outer);
    }

    /// [`Self::step_with`] for any [`PointKernel`] (boxes made with its field count).
    pub fn step_kernel_with(
        &mut self,
        dt: f64,
        p: &dyn PointKernel,
        eps_ko: f64,
        outer: &dyn Fn(&mut GhGrid, f64),
    ) {
        let t0 = self.t;
        let levels: Vec<Vec<_>> = self
            .levels
            .iter_mut()
            .map(|l| l.iter_mut().map(GhNode::for_step).collect())
            .collect();
        let parents = levels
            .iter()
            .map(|l| l.iter().map(|b| b.parent).collect())
            .collect();
        execute(
            Plan::kept(&mut self.plan, parents),
            dt,
            &mut GhBoxes {
                levels,
                kernel: p,
                eps_ko,
                join: self.join,
                outer: &mut |g, frac| outer(g, t0 + frac * dt),
            },
        );
        self.t += dt;
    }

    pub fn step(&mut self, dt: f64, p: &GhParams, eps_ko: f64) {
        self.step_with(dt, p, eps_ko, &|_, _| {});
    }

    /// The finest box containing x: (level, index).
    pub fn finest_at(&self, x: [f64; 3]) -> (usize, usize) {
        for l in (0..self.levels.len()).rev() {
            if let Some(i) = self.levels[l].iter().position(|n| n.contains(x)) {
                return (l, i);
            }
        }
        (0, 0)
    }

    /// Move the boxes of levels ≥ `from` toward `target` by whole parent cells (coarsest first, children with their
    /// parents); returns whether any moved. Kept points keep their values, new ones are interpolated from the parent,
    /// the excision mask follows.
    pub fn follow_target(&mut self, from: usize, target: [f64; 3]) -> Result<bool, String> {
        let mut moved = false;
        for l in from.max(1)..self.levels.len() {
            for i in 0..self.levels[l].len() {
                let hp = self.levels[l - 1][self.levels[l][i].parent].grid.h();
                let o = self.levels[l][i].grid.origin;
                let cells = nearest(o, target, hp);
                if cells.iter().any(|&c| c != 0) {
                    self.shift_box(l, i, cells)?;
                    moved = true;
                }
            }
        }
        if moved {
            if let Some(e) = self.excision {
                self.set_excision(Some(e))?;
            }
        }
        Ok(moved)
    }

    /// Move box (l, i) by `cells` of its parent's spacing.
    fn shift_box(&mut self, l: usize, i: usize, cells: [i64; 3]) -> Result<(), String> {
        let p = self.levels[l][i].parent;
        let (hp, pn, porigin) = (
            self.levels[l - 1][p].grid.h(),
            self.levels[l - 1][p].grid.n(),
            self.levels[l - 1][p].grid.origin,
        );
        let node = &self.levels[l][i];
        let new_origin: [f64; 3] =
            std::array::from_fn(|a| node.grid.origin[a] + cells[a] as f64 * hp);
        let place = place::moved(node.cells, cells);
        if !place::fits(
            node.grid.n(),
            place::offset(place, self.levels[l - 1][p].cells),
            pn,
            self.join.margin_beside(self.band()),
        ) {
            return Err(format!(
                "a box of level {l} would leave its parent following the black hole: enlarge level {}",
                l - 1
            ));
        }
        let parent = self.levels[l - 1][p].grid.raw().to_vec();
        let join = self.join;
        let node = &mut self.levels[l][i];
        let old = node.grid.raw().to_vec();
        (node.grid.origin, node.cells) = (new_origin, place);
        let n = node.grid.n();
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    let nf = node.grid.nf();
                    let b = node.grid.index(ix, iy, iz) * nf;
                    let src = [
                        ix as i64 + 2 * cells[0],
                        iy as i64 + 2 * cells[1],
                        iz as i64 + 2 * cells[2],
                    ];
                    if src.iter().all(|&v| v >= 0 && (v as usize) < n) {
                        let sb =
                            ((src[0] as usize * n + src[1] as usize) * n + src[2] as usize) * nf;
                        node.grid.raw_mut()[b..b + nf].copy_from_slice(&old[sb..sb + nf]);
                    } else {
                        let xg = node.grid.point(ix, iy, iz);
                        let x = [xg[0] - porigin[0], xg[1] - porigin[1], xg[2] - porigin[2]];
                        join.interpolate_all(
                            &parent,
                            pn,
                            hp,
                            nf,
                            x,
                            &mut node.grid.raw_mut()[b..b + nf],
                        )
                        .ok_or("shift: a point outside its parent")?;
                    }
                }
            }
        }
        for c in self.children(l, i) {
            self.levels[l + 1][c].older = None;
        }
        Ok(())
    }

    /// Whether every box is finite.
    pub fn finite(&self) -> bool {
        self.levels.iter().flatten().all(|n| n.grid.finite())
    }

    /// Where the determinant of the spatial metric is not positive, in words; `None` where it is positive everywhere. The
    /// finest such level is named, since the coarser ones take its values.
    pub(crate) fn wrong_determinant(&self) -> Option<String> {
        let boxes = self
            .levels
            .iter()
            .enumerate()
            .rev()
            .flat_map(|(l, level)| level.iter().enumerate().map(move |(i, n)| (l, i, n)));
        let (l, i, g, (p, points)) = boxes
            .into_iter()
            .find_map(|(l, i, n)| Some((l, i, &n.grid, n.grid.wrong_determinant()?)))?;
        let [_, ny, nz] = g.dims();
        let x = g.point(p / (ny * nz), (p / nz) % ny, p % nz);
        let det = spatial_determinant(&g.raw()[p * g.nf()..]);
        let which = if self.levels[l].len() > 1 {
            format!(", box {}", i + 1)
        } else {
            String::new()
        };
        let more = if points > 1 {
            format!(", the first of {points} such points in that box")
        } else {
            String::new()
        };
        Some(format!(
            "the determinant of the spatial metric is {det:e} at ({}, {}, {}) on level {}{which}{more}. It must be positive: the equations have no meaning there",
            x[0],
            x[1],
            x[2],
            l + 1
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Boxes that follow a target keep their place in whole cells together with their position; a move out of the parent is refused and
    /// changes neither; a saved position between the parent's points is refused.
    #[test]
    fn places_and_positions_move_together() {
        let mut t = GhTree::nested(33, 0.8, 3, [0.3, 0.0, 0.0], GhBoundary::Radiative).unwrap();
        for k in 1..6 {
            assert!(
                t.follow_target(1, [0.3 + 0.27 * k as f64, -0.13 * k as f64, 0.0])
                    .unwrap()
            );
            assert!(t.places_agree());
        }
        let place = (t.levels[2][0].cells, t.levels[2][0].grid.origin);
        assert!(
            t.shift_box(2, 0, [9, 0, 0])
                .unwrap_err()
                .contains("would leave its parent")
        );
        assert_eq!(place, (t.levels[2][0].cells, t.levels[2][0].grid.origin));
        let mut off = place.1;
        t.put(2, 0, off).unwrap();
        off[1] += 0.1;
        assert!(
            t.put(2, 0, off)
                .unwrap_err()
                .contains("not centred on a point")
        );
        t.levels[1][0].cells[2] += 1;
        assert!(!t.places_agree());
    }
}
