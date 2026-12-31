//! The spacetime on refinement boxes: [`Z4cGrid`] as a box of `mesh`, its equations for the step, and what the trees of boxes offer only
//! when they hold a spacetime: filling from ADM data, matter, and following punctures with the shift.

use super::matter::Matter;
use super::z4c::{Z4cParams, Z_ALPHA, Z_BETA, Z_CHI};
use super::z4c_grid::{Z4cBoundary, Z4cGrid};
use crate::analysis::sphere::{axis_stencil, interpolate};
use crate::mesh::grid::{BoxGrid, Equations};
use crate::mesh::nested::Refined;
use crate::mesh::tree::{RefineCriterion, RefinedTree};
use std::sync::Arc;

impl BoxGrid for Z4cGrid {
    fn n(&self) -> usize {
        self.n()
    }
    fn h(&self) -> f64 {
        self.h()
    }
    fn raw(&self) -> &[f64] {
        self.raw()
    }
    fn raw_mut(&mut self) -> &mut [f64] {
        self.raw_mut()
    }
    fn empty_box(&self, n: usize, h: f64) -> Self {
        self.empty_box(n, h)
    }
    fn set_prescribed_boundary(&mut self, on: bool) {
        self.set_prescribed_boundary(on);
    }
    fn set_origin(&mut self, origin: [f64; 3]) {
        self.set_origin(origin);
    }
    fn fields(&self) -> usize {
        self.fields_per_point()
    }
    fn same_model(&self, other: &Self) -> bool {
        self.same_matter(other)
    }
    fn model(&self) -> String {
        self.matter().map_or("vacuum".into(), |m| format!("the matter '{}'", m.name()))
    }
    fn criterion_field(&self, criterion: RefineCriterion) -> Option<usize> {
        match criterion {
            RefineCriterion::None => None,
            RefineCriterion::ChiGradient | RefineCriterion::ChiSecond => Some(Z_CHI),
            RefineCriterion::LapseGradient | RefineCriterion::LapseSecond => Some(Z_ALPHA),
        }
    }
}

/// Z4c, CCZ4 or BSSN with the matter that lives in the same grid.
pub(crate) struct Z4cEquations<'a> {
    pub params: &'a Z4cParams,
    pub eps_ko: f64,
}

impl Equations<Z4cGrid> for Z4cEquations<'_> {
    fn rates(&self, grid: &Z4cGrid) -> Vec<f64> {
        grid.rhs(self.params, self.eps_ko)
    }
    fn finish(&self, grid: &mut Z4cGrid) {
        grid.end_step(self.params);
    }
}

/// Where a puncture at `x` is after `dt` with the shift `start` all the way.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn predicted(x: [f64; 3], start: [f64; 3], dt: f64) -> [f64; 3] {
    std::array::from_fn(|a| x[a] - start[a] * dt)
}

/// Where a puncture at `x` is after `dt` with the mean of the shift at the step's start and at its end.
fn mean_step(x: [f64; 3], start: [f64; 3], end: [f64; 3], dt: f64) -> [f64; 3] {
    std::array::from_fn(|a| x[a] - 0.5 * (start[a] + end[a]) * dt)
}

impl Refined<Z4cGrid> {
    /// One step of the coarsest level by `dt` (finer levels take 2^l steps).
    pub fn step(&mut self, dt: f64, params: &Z4cParams, eps_ko: f64) {
        self.step_with(dt, &Z4cEquations { params, eps_ko });
    }

    /// Fill every level from ADM data (as [`Z4cGrid::fill_from_adm`]).
    pub fn fill_from_adm(&mut self, adm: impl Fn([f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) + Sync) {
        for l in 0..self.levels.len() {
            let (o, g) = (self.origin(l), &mut self.levels[l]);
            if o == [0.0; 3] {
                g.fill_from_adm(&adm);
            } else {
                g.fill_from_adm(|x| adm([x[0] + o[0], x[1] + o[1], x[2] + o[2]]));
            }
        }
    }

    /// Advance a puncture position by `dt` along dx/dt = −β (the moving-puncture gauge carries
    /// the puncture with minus the shift) with this state's shift alone: first order in time ([`Refined::track_from`] is second
    /// order). Panics if `x` lies outside every level.
    pub fn track(&self, x: [f64; 3], dt: f64) -> [f64; 3] {
        predicted(x, self.shift_at(x), dt)
    }

    /// Move a puncture over the step of `dt` just taken with the mean of the shift at its start (`start`, which
    /// [`Refined::shift_at`] gave at `x` before the step) and at its end: second order in time, as
    /// [`RefinedTree::track_from`](crate::mesh::refinement_tree::RefinedTree::track_from). Panics if the puncture lies outside every level.
    pub fn track_from(&self, x: [f64; 3], start: [f64; 3], dt: f64) -> [f64; 3] {
        mean_step(x, start, self.shift_at(predicted(x, start, dt)), dt)
    }

    /// The shift β^i at `x`, interpolated on the finest level containing it. Panics if `x` lies outside every level.
    pub fn shift_at(&self, x: [f64; 3]) -> [f64; 3] {
        for l in (0..self.levels.len()).rev() {
            let g = &self.levels[l];
            let o = self.origin(l);
            let local = [x[0] - o[0], x[1] - o[1], x[2] - o[2]];
            let st = g.fields_per_point();
            let b: Option<Vec<f64>> = (0..3).map(|i| interpolate(g.raw(), g.n(), g.h(), st, Z_BETA + i, local).ok()).collect();
            if let Some(b) = b {
                return [b[0], b[1], b[2]];
            }
        }
        panic!("puncture at {x:?} outside every level");
    }
}

/// A level's spacing must be its parent's halved: helper to build nested cubes of `n` points
/// each, coarsest spacing `h0`, outer boundary Sommerfeld.
pub fn nested_cubes(n: usize, h0: f64, n_levels: usize) -> Vec<Z4cGrid> {
    (0..n_levels).map(|l| Z4cGrid::new(n, h0 / (1u64 << l) as f64, Z4cBoundary::Sommerfeld)).collect()
}

impl RefinedTree<Z4cGrid> {
    /// One step of the coarsest level by `dt` (level l takes 2^l steps).
    pub fn step(&mut self, dt: f64, params: &Z4cParams, eps_ko: f64) {
        self.step_with(dt, &Z4cEquations { params, eps_ko });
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

    /// The shift β^i at `x`, interpolated on the finest box containing it; None if `x` lies outside every box.
    pub fn shift_at(&self, x: [f64; 3]) -> Option<[f64; 3]> {
        self.levels.iter().rev().flatten().find_map(|node| {
            let g = &node.grid;
            let local: [f64; 3] = std::array::from_fn(|a| x[a] - node.origin[a]);
            let st = g.fields_per_point();
            let b: Option<Vec<f64>> = (0..3).map(|k| interpolate(g.raw(), g.n(), g.h(), st, Z_BETA + k, local).ok()).collect();
            b.map(|b| [b[0], b[1], b[2]])
        })
    }

    /// Move a puncture over the step of `dt` that this tree has just taken, along dx/dt = −β, second order in time: with the mean of
    /// the shift at the step's start (`start`, which [`RefinedTree::shift_at`] gave at `x` before the step) and at its end, at the
    /// place where `start` alone would take it. None if that place lies outside every box.
    ///
    /// ```no_run
    /// # fn go(tree: &mut roemer_core::mesh::refinement_tree::RefinedTree, mut x: [f64; 3], dt: f64) -> Option<()> {
    /// # let params = roemer_core::spacetime::z4c::Z4cParams::default();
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
            let axis = |a: usize| axis_stencil(x[a] - b.origin[a], b.grid.n(), b.grid.h()).map(|s| s.0);
            Some((l, i, [axis(0)?, axis(1)?, axis(2)?]))
        })
    }
}
