//! Mesh refinement for the GH fields: the Berger–Oliger scheme of [`crate::mesh::refinement_tree::RefinedTree`] (nested
//! cubic boxes, each finer level with half the spacing and two RK4 steps per parent step, its band of three points
//! filled from the parent at every stage by fourth-order Lagrange interpolation in space and quadratic interpolation
//! in time, the children injected into their parent after its step), on [`GhGrid`]s, with boxes that move with a
//! target (the black hole) by whole parent cells, and the same excised sphere on every level.
//!
//! Several boxes per level are allowed (each with its parent); boxes of a level must not overlap (no merging yet:
//! binary black holes in GH need it).

use super::equations::{GhParams, NF};
use super::grid::{GhKernel, PointKernel};
use super::excision::Excision;
use super::grid::{GhBoundary, GhGrid, BAND};
use crate::mesh::refinement::RESTRICT_MARGIN;
use crate::mesh::step::{execute, BoxId, Boxes, Interval, Plan};
use crate::analysis::sphere::interpolate;

/// One box.
pub struct GhNode {
    pub grid: GhGrid,
    /// The box's parent on the next coarser level (0 on level 0).
    pub parent: usize,
    /// The parent's state at the previous parent time (quadratic time interpolation of the band).
    older: Option<Vec<f64>>,
}

impl GhNode {
    fn for_step(&mut self) -> GhBox<'_> {
        GhBox { grid: &mut self.grid, parent: self.parent, older: &mut self.older }
    }

    pub fn half_width(&self) -> f64 {
        (self.grid.n() - 1) as f64 / 2.0 * self.grid.h()
    }
    pub fn contains(&self, x: [f64; 3]) -> bool {
        let hw = self.half_width();
        (0..3).all(|a| (x[a] - self.grid.origin[a]).abs() <= hw + 1e-12)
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
    /// What the last step did, in order.
    plan: Option<Plan>,
}

/// A parent's states for a child's band: (old, new, older, parent n, parent h, parent origin).
type ParentData<'a> = (&'a [f64], &'a [f64], Option<&'a [f64]>, usize, f64, [f64; 3]);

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
        self.levels[b.level][b.index].grid.rhs_kernel(self.kernel, self.eps_ko)
    }
    fn edge(&mut self, at: f64) {
        (self.outer)(self.levels[0][0].grid, at);
    }
    fn finish(&mut self, b: BoxId) {
        self.levels[b.level][b.index].grid.refill();
    }
    fn band(&mut self, b: BoxId, values: Interval, at: f64) {
        let (child, parent) = self.with_parent(b);
        GhTree::fill_band(child.grid, (values.before, values.after, child.older.as_deref(), parent.n(), parent.h(), parent.origin), at);
    }
    fn hand(&mut self, b: BoxId, earlier: Vec<f64>) {
        *self.levels[b.level][b.index].older = Some(earlier);
    }
    fn inject(&mut self, b: BoxId) {
        let (child, parent) = self.with_parent(b);
        GhTree::restrict(parent, child.grid);
    }
}

/// Whether a box of half-width `hc` centred `d` from its parent's centre lies inside the parent (half-width
/// `hp_half`, spacing `hp`) with the interpolation's margin (as `RefinedTree`).
fn fits(hc: f64, d: [f64; 3], hp_half: f64, hp: f64) -> bool {
    d.iter().all(|x| x.abs() + hc <= hp_half - 4.0 * hp + 1e-12)
}

impl GhTree {
    /// The tree from boxes per level, coarsest first, each a cubic grid centred on its `origin`. Level 0 is one box
    /// (its boundary as given: radiative, or fixed with values set by [`Self::step_with`]); finer boxes need
    /// n ≡ 1 (mod 4), half the spacing, a centre on a point of their parent, and room in it; their band is set to
    /// fixed (filled from the parent).
    pub fn new(levels: Vec<Vec<GhGrid>>) -> Result<Self, String> {
        if levels.is_empty() || levels[0].len() != 1 {
            return Err("level 0 must be exactly one box".into());
        }
        let mut tree = Self { levels: Vec::new(), t: 0.0, excision: None, plan: None };
        for (l, boxes) in levels.into_iter().enumerate() {
            let mut nodes = Vec::new();
            for mut g in boxes {
                if g.boundary() == GhBoundary::Periodic || g.dims() != [g.n(); 3] {
                    return Err("GH refinement needs cubic, non-periodic boxes".into());
                }
                let parent = if l == 0 {
                    0
                } else {
                    let up = &tree.levels[l - 1];
                    let hp = up[0].grid.h();
                    if g.n() % 4 != 1 || (g.h() * 2.0 - hp).abs() > 1e-12 * hp {
                        return Err(format!("level {l}: a box needs n ≡ 1 (mod 4) and half the spacing of level {}", l - 1));
                    }
                    let hw = (g.n() - 1) as f64 / 2.0 * g.h();
                    let i = up
                        .iter()
                        .position(|p| fits(hw, std::array::from_fn(|a| g.origin[a] - p.grid.origin[a]), p.half_width(), hp))
                        .ok_or(format!("level {l}: the box at {:?} lies in no box of level {}", g.origin, l - 1))?;
                    let d: [f64; 3] = std::array::from_fn(|a| (g.origin[a] - up[i].grid.origin[a]) / hp);
                    if d.iter().any(|v| (v - v.round()).abs() > 1e-9) {
                        return Err(format!("level {l}: the box at {:?} is not centred on a point of its parent", g.origin));
                    }
                    g.set_boundary(GhBoundary::Fixed);
                    i
                };
                nodes.push(GhNode { grid: g, parent, older: None });
            }
            tree.levels.push(nodes);
        }
        Ok(tree)
    }

    /// Nested cubes of `n` points centred on `centre`, level l with spacing h0/2^l; level 0 with `boundary`.
    pub fn nested(n: usize, h0: f64, n_levels: usize, centre: [f64; 3], boundary: GhBoundary) -> Result<Self, String> {
        let levels = (0..n_levels).map(|l| vec![GhGrid::new(n, h0 / (1u64 << l) as f64, if l == 0 { boundary } else { GhBoundary::Fixed }, centre)]).collect();
        Self::new(levels)
    }

    /// [`Self::nested`] with boxes of another field count (`flat`: the fields' flat values; [`GhGrid::with_fields`]).
    pub fn nested_with(n: usize, h0: f64, n_levels: usize, centre: [f64; 3], boundary: GhBoundary, flat: &[f64]) -> Result<Self, String> {
        let levels = (0..n_levels).map(|l| vec![GhGrid::new(n, h0 / (1u64 << l) as f64, if l == 0 { boundary } else { GhBoundary::Fixed }, centre).with_fields(flat.to_vec())]).collect();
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

    /// [`GhGrid::set_shift_term`] on every grid.
    pub fn set_shift_term(&mut self, on: bool) {
        self.levels.iter_mut().flatten().for_each(|n| n.grid.set_shift_term(on));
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

    fn children(&self, l: usize, i: usize) -> Vec<usize> {
        match self.levels.get(l + 1) {
            Some(next) => (0..next.len()).filter(|&c| next[c].parent == i).collect(),
            None => Vec::new(),
        }
    }

    /// Fill a child's band from its parent at time fraction `s` of the parent step (quadratic in time with
    /// `older`, else linear).
    pub fn fill_band(child: &mut GhGrid, parent: ParentData, s: f64) {
        let (old, new, older, pn, ph, porigin) = parent;
        let n = child.n();
        let (w_older, w_old, w_new) = match older {
            Some(_) => (0.5 * s * (s - 1.0), 1.0 - s * s, 0.5 * s * (s + 1.0)),
            None => (0.0, 1.0 - s, s),
        };
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    let edge = ix < BAND || iy < BAND || iz < BAND || ix >= n - BAND || iy >= n - BAND || iz >= n - BAND;
                    if !edge {
                        continue;
                    }
                    let xg = child.point(ix, iy, iz);
                    let x = [xg[0] - porigin[0], xg[1] - porigin[1], xg[2] - porigin[2]];
                    let nf = child.nf();
                    let b = child.index(ix, iy, iz) * nf;
                    for f in 0..nf {
                        let at = |state: &[f64]| interpolate(state, pn, ph, nf, f, x).expect("a refined box must lie inside its parent");
                        let mut v = w_old * at(old) + w_new * at(new);
                        if let Some(o) = older {
                            v += w_older * at(o);
                        }
                        child.raw_mut()[b + f] = v;
                    }
                }
            }
        }
    }

    /// Inject the child's values into the coincident parent points of the child's interior.
    pub fn restrict(parent: &mut GhGrid, child: &GhGrid) {
        let (nc, np) = (child.n(), parent.n());
        let off: [usize; 3] = std::array::from_fn(|a| (((np - 1) / 2) as i64 + ((child.origin[a] - parent.origin[a]) / parent.h()).round() as i64 - ((nc - 1) / 4) as i64) as usize);
        let lo = RESTRICT_MARGIN + (RESTRICT_MARGIN % 2);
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
    pub fn step_with(&mut self, dt: f64, p: &GhParams, eps_ko: f64, outer: &dyn Fn(&mut GhGrid, f64)) {
        self.step_kernel_with(dt, &GhKernel(p), eps_ko, outer);
    }

    /// [`Self::step_with`] for any [`PointKernel`] (boxes made with its field count).
    pub fn step_kernel_with(&mut self, dt: f64, p: &dyn PointKernel, eps_ko: f64, outer: &dyn Fn(&mut GhGrid, f64)) {
        let t0 = self.t;
        let levels: Vec<Vec<_>> = self.levels.iter_mut().map(|l| l.iter_mut().map(GhNode::for_step).collect()).collect();
        let parents = levels.iter().map(|l| l.iter().map(|b| b.parent).collect()).collect();
        execute(Plan::kept(&mut self.plan, parents), dt, &mut GhBoxes { levels, kernel: p, eps_ko, outer: &mut |g, frac| outer(g, t0 + frac * dt) });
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
                let cells: [i64; 3] = std::array::from_fn(|a| ((target[a] - o[a]) / hp).round() as i64);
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
        let (hp, pn, porigin) = (self.levels[l - 1][p].grid.h(), self.levels[l - 1][p].grid.n(), self.levels[l - 1][p].grid.origin);
        let hp_half = self.levels[l - 1][p].half_width();
        let node = &self.levels[l][i];
        let new_origin: [f64; 3] = std::array::from_fn(|a| node.grid.origin[a] + cells[a] as f64 * hp);
        let d: [f64; 3] = std::array::from_fn(|a| new_origin[a] - porigin[a]);
        if !fits(node.half_width(), d, hp_half, hp) {
            return Err(format!("a box of level {l} would leave its parent following the black hole: enlarge level {}", l - 1));
        }
        let parent = self.levels[l - 1][p].grid.raw().to_vec();
        let node = &mut self.levels[l][i];
        let old = node.grid.raw().to_vec();
        node.grid.origin = new_origin;
        let n = node.grid.n();
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    let nf = node.grid.nf();
                    let b = node.grid.index(ix, iy, iz) * nf;
                    let src = [ix as i64 + 2 * cells[0], iy as i64 + 2 * cells[1], iz as i64 + 2 * cells[2]];
                    if src.iter().all(|&v| v >= 0 && (v as usize) < n) {
                        let sb = ((src[0] as usize * n + src[1] as usize) * n + src[2] as usize) * nf;
                        node.grid.raw_mut()[b..b + nf].copy_from_slice(&old[sb..sb + nf]);
                    } else {
                        let xg = node.grid.point(ix, iy, iz);
                        let x = [xg[0] - porigin[0], xg[1] - porigin[1], xg[2] - porigin[2]];
                        for f in 0..nf {
                            node.grid.raw_mut()[b + f] = interpolate(&parent, pn, hp, nf, f, x).map_err(|e| format!("shift: {e:?}"))?;
                        }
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
}
