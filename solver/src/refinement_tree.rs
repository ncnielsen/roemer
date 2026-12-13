//! Mesh refinement with several boxes per level (roadmap 2i): one chain of boxes per black hole below a
//! shared trunk, each box following its puncture, two boxes merged into one when they would overlap.
//!
//! The levels form a tree. Level 0 is one box with the outer boundary; every box of level l ≥ 1 has half
//! the spacing of level l − 1 and one *parent* there that contains it (with the margin the interpolation
//! stencils need). Stepping is Berger–Oliger with RK4 exactly as in [`Refined`]: a box takes two steps per
//! parent step, its boundary band filled from its parent (4th-order Lagrange in space, quadratic in time)
//! at every stage; after the parent's step its children are restricted into it by injection. A tree with
//! one box per level is a [`Refined`] chain and steps to the same bits (test).
//!
//! Boxes of one level never overlap: two that would (black holes approaching each other) are merged into one
//! cube covering both, filled from the old boxes where they cover it and from the parent elsewhere; their
//! children move to the merged box (and merge in turn when they would overlap).
//!
//! Not yet: on the GPU; boxes that are not cubes.

use crate::refinement::Refined;
use crate::sphere::interpolate;
use crate::z4c::Z4cParams;
use crate::z4c_grid::{Z4cBoundary, Z4cGrid};

/// One box of the tree.
pub struct Node {
    pub grid: Z4cGrid,
    /// Global position of the box's centre (its grid's coordinates are local, centred on it).
    pub origin: [f64; 3],
    /// Index of the parent box on the next coarser level (0 for level 0).
    pub parent: usize,
    /// The parent's state at the previous parent time (quadratic time interpolation of the band).
    older: Option<Vec<f64>>,
}

impl Node {
    pub fn half_width(&self) -> f64 {
        half_width(&self.grid)
    }

    /// Whether the global point `x` lies in the box (its closed cube).
    pub fn contains(&self, x: [f64; 3]) -> bool {
        let hw = self.half_width();
        (0..3).all(|a| (x[a] - self.origin[a]).abs() <= hw + 1e-12)
    }
}

/// A tree of refined boxes; `levels[0]` holds exactly one box.
pub struct RefinedTree {
    pub levels: Vec<Vec<Node>>,
    pub t: f64,
}

/// The mean of the punctures inside box `n`, if any.
fn mean_inside(n: &Node, punctures: &[[f64; 3]]) -> Option<[f64; 3]> {
    let inside: Vec<[f64; 3]> = punctures.iter().copied().filter(|p| n.contains(*p)).collect();
    (!inside.is_empty()).then(|| std::array::from_fn(|a| inside.iter().map(|p| p[a]).sum::<f64>() / inside.len() as f64))
}

fn half_width(g: &Z4cGrid) -> f64 {
    (g.n() - 1) as f64 / 2.0 * g.h()
}

/// Whether a box of half-width `hc` centred `d` from its parent's centre lies inside the parent (half-width
/// `hp_half`, spacing `hp`) with the stencils' margin (as [`Refined`]).
fn fits(hc: f64, d: [f64; 3], hp_half: f64, hp: f64) -> bool {
    d.iter().all(|x| x.abs() + hc <= hp_half - 4.0 * hp + 1e-12)
}

/// Whether two boxes (closed cubes) overlap.
fn overlap(a: &Node, b: &Node) -> bool {
    let (ha, hb) = (a.half_width(), b.half_width());
    (0..3).all(|k| (a.origin[k] - b.origin[k]).abs() <= ha + hb + 1e-12)
}

type ParentData<'a> = (&'a [f64], &'a [f64], Option<&'a [f64]>, f64, f64, usize, f64);

impl RefinedTree {
    /// Build the tree from boxes per level (coarsest first), each a cubic Sommerfeld grid with its global
    /// centre. Level 0 must be one box; every finer box needs n ≡ 1 (mod 4), half the spacing of the level
    /// above, a centre on that level's grid, and a parent there that contains it. Overlapping boxes of a
    /// level are merged.
    pub fn new(levels: Vec<Vec<(Z4cGrid, [f64; 3])>>) -> Result<Self, String> {
        if levels.is_empty() || levels[0].len() != 1 {
            return Err("level 0 must be exactly one box".into());
        }
        let mut tree = Self { levels: Vec::new(), t: 0.0 };
        for (l, boxes) in levels.into_iter().enumerate() {
            let mut nodes = Vec::new();
            for (mut g, origin) in boxes {
                let parent = if l == 0 {
                    0
                } else {
                    let up = &tree.levels[l - 1];
                    let hp = up[0].grid.h();
                    if g.n() % 4 != 1 || (g.h() * 2.0 - hp).abs() > 1e-12 * hp {
                        return Err(format!("level {l}: a box needs n ≡ 1 (mod 4) and half the spacing of level {}", l - 1));
                    }
                    let i = up
                        .iter()
                        .position(|p| fits(half_width(&g), std::array::from_fn(|a| origin[a] - p.origin[a]), p.half_width(), hp))
                        .ok_or(format!("level {l}: the box at {origin:?} lies in no box of level {}", l - 1))?;
                    let d: [f64; 3] = std::array::from_fn(|a| (origin[a] - up[i].origin[a]) / hp);
                    if d.iter().any(|v| (v - v.round()).abs() > 1e-9) {
                        return Err(format!("level {l}: the box at {origin:?} is not centred on a point of its parent"));
                    }
                    g.set_prescribed_boundary(true);
                    i
                };
                nodes.push(Node { grid: g, origin, parent, older: None });
            }
            tree.levels.push(nodes);
        }
        for l in 1..tree.levels.len() {
            tree.merge_overlaps(l)?;
        }
        Ok(tree)
    }

    /// The boxes of the standard layout for punctures: levels 0..`split` are single boxes of `n` points per
    /// side centred on `centre` (snapped to the grid of the level above), levels `split`.. one box of `n_chain`
    /// points per puncture, centred on it (snapped); level l has spacing `h0 / 2^l`. Pass to
    /// [`RefinedTree::new`], which merges boxes that overlap.
    pub fn puncture_layout(n: usize, n_chain: usize, h0: f64, n_levels: usize, split: usize, centre: [f64; 3], punctures: &[[f64; 3]]) -> Vec<Vec<(Z4cGrid, [f64; 3])>> {
        let mut out: Vec<Vec<(Z4cGrid, [f64; 3])>> = Vec::new();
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
                out.push(vec![(Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), trunk)]);
            } else {
                // each puncture's box snaps to the parent box it came from (its own chain, or the trunk)
                let prev = &out[l - 1];
                out.push(
                    punctures
                        .iter()
                        .map(|p| {
                            let base = prev.iter().find(|(g, o)| (0..3).all(|a| (p[a] - o[a]).abs() <= half_width(g))).map(|b| b.1).unwrap_or(trunk);
                            (Z4cGrid::new(n_chain, h, Z4cBoundary::Sommerfeld), snap(*p, base))
                        })
                        .collect(),
                );
            }
        }
        out
    }

    /// Fill every box from ADM data (global coordinates).
    pub fn fill_from_adm(&mut self, adm: impl Fn([f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) + Sync) {
        for node in self.levels.iter_mut().flatten() {
            let o = node.origin;
            node.grid.fill_from_adm(|x| adm([x[0] + o[0], x[1] + o[1], x[2] + o[2]]));
        }
    }

    /// Offset of box (l, i)'s centre from its parent's, in the parent's local coordinates.
    fn offset(&self, l: usize, i: usize) -> [f64; 3] {
        let (c, p) = (self.levels[l][i].origin, self.levels[l - 1][self.levels[l][i].parent].origin);
        std::array::from_fn(|a| c[a] - p[a])
    }

    fn children(&self, l: usize, i: usize) -> Vec<usize> {
        match self.levels.get(l + 1) {
            Some(next) => (0..next.len()).filter(|&c| next[c].parent == i).collect(),
            None => Vec::new(),
        }
    }

    /// One RK4 step of box (l, i), its band refilled from the parent at every stage (as [`Refined`]).
    fn rk4_box(&mut self, l: usize, i: usize, dt: f64, params: &Z4cParams, eps_ko: f64, parent: Option<ParentData>) {
        let offset = if l > 0 { self.offset(l, i) } else { [0.0; 3] };
        let g = &mut self.levels[l][i].grid;
        let y0 = g.raw().to_vec();
        let fill = |g: &mut Z4cGrid, frac: f64| {
            if let Some((old, new, older, s0, ds, pn, ph)) = parent {
                Refined::fill_band(g, pn, ph, offset, old, new, older, s0 + frac * ds);
            }
        };
        let k1 = g.rhs(params, eps_ko);
        let set = |g: &mut Z4cGrid, k: &[f64], c: f64| g.raw_mut().iter_mut().zip(&y0).zip(k).for_each(|((v, y), k)| *v = y + c * k);
        set(g, &k1, 0.5 * dt);
        fill(g, 0.5);
        let k2 = g.rhs(params, eps_ko);
        set(g, &k2, 0.5 * dt);
        fill(g, 0.5);
        let k3 = g.rhs(params, eps_ko);
        set(g, &k3, dt);
        fill(g, 1.0);
        let k4 = g.rhs(params, eps_ko);
        g.raw_mut().iter_mut().enumerate().for_each(|(i, v)| *v = y0[i] + dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]));
        fill(g, 1.0);
    }

    /// Advance box (l, i) and its subtree by `dt`.
    fn advance(&mut self, l: usize, i: usize, dt: f64, params: &Z4cParams, eps_ko: f64, parent: Option<ParentData>) {
        let old = self.levels[l][i].grid.raw().to_vec();
        self.rk4_box(l, i, dt, params, eps_ko, parent);
        let kids = self.children(l, i);
        if kids.is_empty() {
            return;
        }
        let new = self.levels[l][i].grid.raw().to_vec();
        let (pn, ph) = (self.levels[l][i].grid.n(), self.levels[l][i].grid.h());
        for &c in &kids {
            let older = self.levels[l + 1][c].older.take();
            for half in 0..2 {
                self.advance(l + 1, c, 0.5 * dt, params, eps_ko, Some((&old, &new, older.as_deref(), 0.5 * half as f64, 0.5, pn, ph)));
            }
            self.levels[l + 1][c].older = Some(old.clone());
            let offset = self.offset(l + 1, c);
            let (lo, hi) = self.levels.split_at_mut(l + 1);
            Refined::restrict(&mut lo[l][i].grid, &hi[0][c].grid, offset);
        }
    }

    /// One step of the coarsest level by `dt` (level l takes 2^l steps).
    pub fn step(&mut self, dt: f64, params: &Z4cParams, eps_ko: f64) {
        self.advance(0, 0, dt, params, eps_ko, None);
        self.t += dt;
    }

    /// Advance a puncture by `dt` along dx/dt = −β, β interpolated on the finest box containing it.
    pub fn track(&self, x: [f64; 3], dt: f64) -> [f64; 3] {
        use crate::z4c::Z_BETA;
        for level in self.levels.iter().rev() {
            for node in level {
                let g = &node.grid;
                let local: [f64; 3] = std::array::from_fn(|a| x[a] - node.origin[a]);
                let st = g.raw().len() / g.n().pow(3);
                let b: Option<Vec<f64>> = (0..3).map(|k| interpolate(g.raw(), g.n(), g.h(), st, Z_BETA + k, local).ok()).collect();
                if let Some(b) = b {
                    return [x[0] - b[0] * dt, x[1] - b[1] * dt, x[2] - b[2] * dt];
                }
            }
        }
        panic!("puncture at {x:?} outside every box");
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
    pub fn follow(&mut self, from: usize, punctures: &[[f64; 3]]) -> Result<bool, String> {
        self.follow_with(from, |n| mean_inside(n, punctures))
    }

    /// Move every box of levels `from`.. toward one `target` (the chain behaviour of [`Refined::follow`]:
    /// `[grid] follow` in run files).
    pub fn follow_target(&mut self, from: usize, target: [f64; 3]) -> Result<bool, String> {
        self.follow_with(from, |_| Some(target))
    }

    /// Whether [`RefinedTree::follow`] would move anything.
    pub fn needs_follow(&self, from: usize, punctures: &[[f64; 3]]) -> bool {
        self.needs_follow_with(from, |n| mean_inside(n, punctures))
    }

    /// Whether [`RefinedTree::follow_target`] would move anything.
    pub fn needs_follow_target(&self, from: usize, target: [f64; 3]) -> bool {
        self.needs_follow_with(from, |_| Some(target))
    }

    fn needs_follow_with(&self, from: usize, target_of: impl Fn(&Node) -> Option<[f64; 3]>) -> bool {
        (from.max(1)..self.levels.len()).any(|l| {
            let hp = self.levels[l - 1][0].grid.h();
            self.levels[l].iter().any(|n| target_of(n).is_some_and(|t| (0..3).any(|a| ((t[a] - n.origin[a]) / hp).round() as i64 != 0)))
        })
    }

    /// Whether every level holds one box (a [`Refined`] chain).
    pub fn is_chain(&self) -> bool {
        self.levels.iter().all(|l| l.len() == 1)
    }

    /// Box (l, i)'s time history: its parent's state at the previous parent time.
    pub fn older(&self, l: usize, i: usize) -> Option<&[f64]> {
        self.levels[l][i].older.as_deref()
    }

    pub fn set_older(&mut self, l: usize, i: usize, v: Option<Vec<f64>>) {
        self.levels[l][i].older = v;
    }

    /// Make the boxes of levels ≥ 1 match `layout` (per level: points per side, centre, parent), keeping the
    /// boxes that already match and creating the others empty (for restoring a checkpoint whose boxes moved
    /// or merged; the caller fills the fields).
    pub fn set_layout(&mut self, layout: &[Vec<(usize, [f64; 3], usize)>]) -> Result<(), String> {
        if layout.len() != self.levels.len() || layout[0].len() != 1 {
            return Err("checkpoint: the levels differ from the run file".into());
        }
        for l in 1..self.levels.len() {
            let h = self.levels[l][0].grid.h();
            let mut nodes = Vec::new();
            for &(n, origin, parent) in &layout[l] {
                let keep = self.levels[l].iter().position(|nd| nd.grid.n() == n && nd.origin == origin);
                let grid = match keep {
                    Some(k) => self.levels[l][k].grid.clone(),
                    None => {
                        let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
                        g.set_prescribed_boundary(true);
                        g
                    }
                };
                nodes.push(Node { grid, origin, parent, older: None });
            }
            self.levels[l] = nodes;
        }
        Ok(())
    }

    fn follow_with(&mut self, from: usize, target_of: impl Fn(&Node) -> Option<[f64; 3]>) -> Result<bool, String> {
        let mut changed = false;
        for l in from.max(1)..self.levels.len() {
            let hp = self.levels[l - 1][0].grid.h();
            for i in 0..self.levels[l].len() {
                let Some(target) = target_of(&self.levels[l][i]) else { continue };
                let o = self.levels[l][i].origin;
                let cells: [i64; 3] = std::array::from_fn(|a| ((target[a] - o[a]) / hp).round() as i64);
                if cells != [0; 3] {
                    self.shift_box(l, i, cells)?;
                    changed = true;
                }
            }
            changed |= self.merge_overlaps(l)?;
            // a moved or merged parent: its children must still fit (they move with the next level)
        }
        // the finest levels' fits are checked when they move; check the rest now
        for l in 1..self.levels.len() {
            for i in 0..self.levels[l].len() {
                let p = &self.levels[l - 1][self.levels[l][i].parent];
                if !fits(self.levels[l][i].half_width(), self.offset(l, i), p.half_width(), p.grid.h()) {
                    return Err(format!("a box of level {l} left its parent: enlarge level {} or follow from a finer level", l - 1));
                }
            }
        }
        Ok(changed)
    }

    /// Move box (l, i) by `cells` of its parent's spacing: still-covered points keep their values, the newly
    /// covered ones are filled from the parent; its children's time history is reset.
    fn shift_box(&mut self, l: usize, i: usize, cells: [i64; 3]) -> Result<(), String> {
        let p = self.levels[l][i].parent;
        let (hp, hp_half, pn) = (self.levels[l - 1][p].grid.h(), self.levels[l - 1][p].half_width(), self.levels[l - 1][p].grid.n());
        let new_origin: [f64; 3] = std::array::from_fn(|a| self.levels[l][i].origin[a] + cells[a] as f64 * hp);
        let d: [f64; 3] = std::array::from_fn(|a| new_origin[a] - self.levels[l - 1][p].origin[a]);
        if !fits(self.levels[l][i].half_width(), d, hp_half, hp) {
            return Err(format!("a box of level {l} would leave its parent following the punctures: enlarge level {}", l - 1));
        }
        let parent = self.levels[l - 1][p].grid.raw().to_vec();
        let node = &mut self.levels[l][i];
        let old = node.grid.raw().to_vec();
        let n = node.grid.n();
        let st = old.len() / n.pow(3);
        let hc = node.grid.h();
        node.origin = new_origin;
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
                            node.grid.raw_mut()[b + f] = interpolate(&parent, pn, hp, st, f, x).map_err(|e| format!("shift: {e:?}"))?;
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

    /// Merge overlapping boxes of level `l` (repeatedly) into cubes covering both; returns whether any merged.
    fn merge_overlaps(&mut self, l: usize) -> Result<bool, String> {
        let mut merged = false;
        'again: loop {
            let nodes = &self.levels[l];
            for a in 0..nodes.len() {
                for b in a + 1..nodes.len() {
                    if overlap(&nodes[a], &nodes[b]) {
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
        let (lo, hi): ([f64; 3], [f64; 3]) = (
            std::array::from_fn(|k| (na.origin[k] - na.half_width()).min(nb.origin[k] - nb.half_width())),
            std::array::from_fn(|k| (na.origin[k] + na.half_width()).max(nb.origin[k] + nb.half_width())),
        );
        // centre on the parent's grid, half-width a multiple of 2 hc (n ≡ 1 mod 4) covering both
        let origin: [f64; 3] = std::array::from_fn(|k| pnode.origin[k] + ((0.5 * (lo[k] + hi[k]) - pnode.origin[k]) / hp).round() * hp);
        let need = (0..3).map(|k| (hi[k] - origin[k]).max(origin[k] - lo[k])).fold(0.0f64, f64::max);
        let half = (need / (2.0 * hc) - 1e-9).ceil() * 2.0 * hc;
        let n = (2.0 * half / hc).round() as usize + 1;
        let d: [f64; 3] = std::array::from_fn(|k| origin[k] - pnode.origin[k]);
        if !fits(half, d, pnode.half_width(), hp) {
            return Err(format!("level {l}: merged box (half-width {half}) does not fit its parent: enlarge level {}", l - 1));
        }
        let mut g = Z4cGrid::new(n, hc, Z4cBoundary::Sommerfeld);
        g.set_prescribed_boundary(true);
        let parent = pnode.grid.raw().to_vec();
        let pn = pnode.grid.n();
        let coord = |k: usize| (k as f64 - (n - 1) as f64 / 2.0) * hc;
        // the value at a point of an old box, if it covers it
        let from_box = |node: &Node, x: [f64; 3]| -> Option<usize> {
            let m = node.grid.n();
            let idx: Vec<i64> = (0..3).map(|k| ((x[k] - node.origin[k]) / hc + (m - 1) as f64 / 2.0).round() as i64).collect();
            if idx.iter().all(|&v| v >= 0 && (v as usize) < m) {
                Some(node.grid.index(idx[0] as usize, idx[1] as usize, idx[2] as usize))
            } else {
                None
            }
        };
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    let b = g.index(ix, iy, iz);
                    let x = [coord(ix) + origin[0], coord(iy) + origin[1], coord(iz) + origin[2]];
                    if let Some(s) = from_box(na, x) {
                        g.raw_mut()[b..b + st].copy_from_slice(&na.grid.raw()[s..s + st]);
                    } else if let Some(s) = from_box(nb, x) {
                        g.raw_mut()[b..b + st].copy_from_slice(&nb.grid.raw()[s..s + st]);
                    } else {
                        let xl = [x[0] - pnode.origin[0], x[1] - pnode.origin[1], x[2] - pnode.origin[2]];
                        for f in 0..st {
                            g.raw_mut()[b + f] = interpolate(&parent, pn, hp, st, f, xl).map_err(|e| format!("merge: {e:?}"))?;
                        }
                    }
                }
            }
        }
        let older = self.levels[l][a].older.take();
        self.levels[l][a] = Node { grid: g, origin, parent: p, older };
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
    use crate::refinement::nested_cubes;
    use crate::z4c::Z_ALPHA;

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
        assert!(d2 < 0.25 * d1 && d2 < 1e-4, "{d1:e} → {d2:e}");
    }
}
