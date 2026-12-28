//! What observers ask of a system: its boxes and where they lie ([`Sampler`], [`Place`]), the box to read a sphere, a point or a shell from, and
//! which grid points a plane or a thinned box keeps ([`Cut`]). Places are given in the run's coordinates. The boxes are the processor's
//! copy, which the run brings up to date before an observation, so that this is the same for a run on the processor, a card or several cards.

use crate::hydro::fluid3d::{Fluid3d, FluidZ4c, Prim5};
use crate::hydro::fluid_cells::CellFluid;
use crate::hydro::fluid_tree::FluidTree;
use crate::mesh::refinement_tree::RefinedTree;
use crate::spacetime::z4c::Z_ALPHA;
use crate::spacetime::z4c_grid::{ExternalSource, Z4cGrid};
use std::borrow::Cow;

/// A box: its level (from 0, the coarsest), its number on the level, its middle, its grid and the fluid on it.
#[derive(Clone, Copy)]
pub(crate) struct Place<'a> {
    pub level: usize,
    pub index: usize,
    pub origin: [f64; 3],
    pub grid: &'a Z4cGrid,
    pub fluid: Option<Fluid<'a>>,
}

impl<'a> Place<'a> {
    /// `x` in the box's own coordinates.
    pub fn local(&self, x: [f64; 3]) -> [f64; 3] {
        std::array::from_fn(|a| x[a] - self.origin[a])
    }

    pub fn half_width(&self) -> f64 {
        (self.grid.n() - 1) as f64 / 2.0 * self.grid.h()
    }

    /// Whether `x` lies in the box (its closed cube).
    pub fn contains(&self, x: [f64; 3]) -> bool {
        self.local(x).iter().all(|d| d.abs() <= self.half_width() + 1e-12)
    }

    /// The fluid's E = (τ + D)/√γ and S_i/√γ at the grid points, for the constraints; `None` without a fluid. (Matter that lives on the grid
    /// itself the grid knows.)
    pub fn source(&self) -> Option<Box<ExternalSource<'a>>> {
        let (n, u) = (self.grid.n(), self.fluid?.conserved());
        Some(Box::new(move |ix, iy, iz, sqrtg| {
            let w = u[(ix * n + iy) * n + iz];
            ((w[4] + w[0]) / sqrtg, [w[1] / sqrtg, w[2] / sqrtg, w[3] / sqrtg])
        }))
    }

    /// The radius of the largest sphere about `x` on which the expansion can be read: three cells from the faces, for the
    /// interpolation of the derivatives.
    pub fn room(&self, x: [f64; 3]) -> f64 {
        self.half_width() - 3.0 * self.grid.h() - self.local(x).iter().fold(0.0f64, |m, v| m.max(v.abs()))
    }

    /// Whether fourth-order derivatives can be interpolated to `x`: the stencils of both, two points each to either side, lie in the box.
    fn holds_derivatives(&self, x: &[f64; 3]) -> bool {
        let (n, h) = (self.grid.n(), self.grid.h());
        (0..3).all(|a| {
            let s = (x[a] - self.origin[a]) / h + 0.5 * (n as f64 - 1.0);
            s.floor() >= 3.0 && s.floor() + 4.0 <= (n - 1) as f64
        })
    }
}

/// The fluid of a box: at the grid points, or in the cells between them, whose values are averaged to the points.
#[derive(Clone, Copy)]
pub(crate) enum Fluid<'a> {
    Points(&'a Fluid3d),
    Cells(&'a CellFluid),
}

impl<'a> Fluid<'a> {
    fn conserved(self) -> Cow<'a, [[f64; 5]]> {
        match self {
            Fluid::Points(f) => Cow::Borrowed(&f.u),
            Fluid::Cells(f) => Cow::Owned(f.at_points(&f.u)),
        }
    }

    /// ρ, v^i, p.
    pub fn primitives(self) -> Cow<'a, [Prim5]> {
        match self {
            Fluid::Points(f) => Cow::Borrowed(&f.q),
            Fluid::Cells(f) => Cow::Owned(f.at_points(&f.q)),
        }
    }

    /// The M1 radiation ([`CellFluid::rad_points`]: E per species, then |F|/E), if it is evolved.
    pub fn radiation(self) -> Option<Vec<[f64; 6]>> {
        match self {
            Fluid::Points(_) => None,
            Fluid::Cells(f) => Some(f.rad_points()).filter(|r| !r.is_empty()),
        }
    }

    /// B^x, B^y, B^z, b², ∇·B̃, if there is a magnetic field.
    pub fn magnetic(self) -> Option<Vec<[f64; 5]>> {
        match self {
            Fluid::Points(_) => None,
            Fluid::Cells(f) => f.mhd.is_some().then(|| f.at_points(&f.magnetic_cells())),
        }
    }
}

/// The fluid of all boxes together: its rest mass, its density, and the lapse in it.
#[derive(Clone, Copy)]
pub(crate) enum Stars<'a> {
    /// On one level, about the grid's centre.
    One(&'a FluidZ4c),
    Boxes(&'a FluidTree),
}

impl Stars<'_> {
    /// The rest-mass density at `x` (of a star on one level: at its centre).
    pub fn density_at(self, x: [f64; 3]) -> f64 {
        match self {
            Stars::One(s) => s.fluid.central_density(),
            Stars::Boxes(t) => t.density_at(x),
        }
    }

    pub fn max_density(self) -> f64 {
        match self {
            Stars::One(s) => s.fluid.q.iter().fold(0.0f64, |m, q| m.max(q[0])),
            Stars::Boxes(t) => t.max_density(),
        }
    }

    pub fn rest_mass(self) -> f64 {
        match self {
            Stars::One(s) => s.fluid.rest_mass(),
            Stars::Boxes(t) => t.rest_mass(),
        }
    }

    /// The rest mass farther than `r` from `x` (of a star on one level: from its centre).
    pub fn rest_mass_outside(self, x: [f64; 3], r: f64) -> f64 {
        match self {
            Stars::One(s) => s.fluid.rest_mass_outside(r),
            Stars::Boxes(t) => t.rest_mass_outside(x, r),
        }
    }

    /// The lapse at the grid point nearest to `x` (of a star on one level: at its centre).
    pub fn lapse_at(self, x: [f64; 3]) -> f64 {
        match self {
            Stars::One(s) => {
                let c = (s.grid.n() - 1) / 2;
                s.grid.get(c, c, c, Z_ALPHA)
            }
            Stars::Boxes(t) => t.lapse_at(x),
        }
    }

    /// The magnetic energy, the largest |∇·B̃| and its L2 norm, the largest |B| ([`FluidTree::magnetic_diagnostics`]).
    pub fn magnetic_diagnostics(self) -> (f64, f64, f64, f64) {
        match self {
            Stars::One(_) => (0.0, 0.0, 0.0, 0.0),
            Stars::Boxes(t) => t.magnetic_diagnostics(),
        }
    }
}

/// The boxes of a system, and what else its observers ask for.
pub(crate) struct Sampler<'a> {
    levels: Vec<Vec<Place<'a>>>,
    /// `[grid] centre`.
    pub centre: [f64; 3],
    /// The tree of the boxes, if they are refinement boxes.
    pub tree: Option<&'a RefinedTree>,
    stars: Option<Stars<'a>>,
    /// The punctures' total mass (0 without punctures).
    pub hole_mass: f64,
    /// The constant that the metric tends to far away, when it is not δ.
    pub far_metric: Option<[f64; 6]>,
}

impl<'a> Sampler<'a> {
    /// Refinement boxes without a fluid.
    pub fn of_tree(tree: &'a RefinedTree, centre: [f64; 3]) -> Self {
        Self::of(tree, centre, |_, _| None)
    }

    /// With the punctures' total mass and the far metric.
    pub fn with_holes(self, hole_mass: f64, far_metric: Option<[f64; 6]>) -> Self {
        Self { hole_mass, far_metric, ..self }
    }

    /// Refinement boxes with a fluid in their cells.
    pub fn of_stars(t: &'a FluidTree, centre: [f64; 3]) -> Self {
        Self { stars: Some(Stars::Boxes(t)), ..Self::of(&t.tree, centre, |l, i| Some(Fluid::Cells(&t.fluids[l][i]))) }
    }

    /// A star on one level.
    pub fn of_star(s: &'a FluidZ4c) -> Self {
        let place = Place { level: 0, index: 0, origin: [0.0; 3], grid: &s.grid, fluid: Some(Fluid::Points(&s.fluid)) };
        Self { levels: vec![vec![place]], centre: [0.0; 3], tree: None, stars: Some(Stars::One(s)), hole_mass: 0.0, far_metric: None }
    }

    fn of(tree: &'a RefinedTree, centre: [f64; 3], fluid: impl Fn(usize, usize) -> Option<Fluid<'a>>) -> Self {
        let place = |level: usize, index: usize| {
            let b = &tree.levels[level][index];
            Place { level, index, origin: b.origin, grid: &b.grid, fluid: fluid(level, index) }
        };
        let levels = tree.levels.iter().enumerate().map(|(l, boxes)| (0..boxes.len()).map(|i| place(l, i)).collect()).collect();
        Self { levels, centre, tree: Some(tree), stars: None, hole_mass: 0.0, far_metric: None }
    }

    /// How many levels there are.
    pub fn levels(&self) -> usize {
        self.levels.len()
    }

    /// The boxes of level `l`, at least one.
    pub fn level(&self, l: usize) -> &[Place<'a>] {
        &self.levels[l]
    }

    /// Every box, the coarsest first.
    pub fn all(&self) -> impl Iterator<Item = &Place<'a>> {
        self.levels.iter().flatten()
    }

    /// The box of level `l` that contains `x`, else its first.
    pub fn at(&self, l: usize, x: [f64; 3]) -> &Place<'a> {
        self.levels[l].iter().find(|b| b.contains(x)).unwrap_or(&self.levels[l][0])
    }

    /// The finest box that contains `x`, else the first of the coarsest level.
    pub fn finest_at(&self, x: [f64; 3]) -> &Place<'a> {
        self.levels.iter().rev().flatten().find(|b| b.contains(x)).unwrap_or(&self.levels[0][0])
    }

    /// The finest box in which derivatives can be interpolated to all of `points`.
    pub fn finest_with_derivatives(&self, points: &[[f64; 3]]) -> Option<&Place<'a>> {
        self.levels.iter().rev().flatten().find(|b| b.grid.dims() == [b.grid.n(); 3] && points.iter().all(|x| b.holds_derivatives(x)))
    }

    /// The finest level whose first box lies about the same middle as the coarsest and holds a sphere of radius `r` there, `margin` cells from its faces.
    pub fn finest_with_sphere(&self, r: f64, margin: f64) -> Option<usize> {
        let holds = |b: &Place| r <= b.half_width() - (margin - 1e-9) * b.grid.h() && b.origin == self.levels[0][0].origin;
        (0..self.levels.len()).rev().find(|&l| holds(&self.levels[l][0]))
    }

    /// The fluid as a whole; only for observers of stars.
    pub fn stars(&self) -> Stars<'a> {
        self.stars.expect("an observer of stars on a system with a fluid")
    }
}

/// The grid points of a box that an output keeps: along each axis every so-many-th, or on the axis normal to a plane one layer.
pub(crate) struct Cut {
    along: [Vec<usize>; 3],
}

impl Cut {
    /// Of a box of `dims` points every `stride`-th; with `plane` = (axis, its place in points from the box's first) the layer nearest to
    /// it: `None` if it misses the box by more than half a cell. In a `periodic` box the layer may be an image.
    pub fn new(dims: [usize; 3], stride: usize, plane: Option<(usize, f64)>, periodic: bool) -> Option<Self> {
        let mut along: [Vec<usize>; 3] = std::array::from_fn(|a| (0..dims[a]).step_by(stride).collect());
        if let Some((a, at)) = plane {
            let k = at.round();
            along[a] = match periodic {
                true => vec![(k as i64).rem_euclid(dims[a] as i64) as usize],
                false if k < 0.0 || k > (dims[a] - 1) as f64 => return None,
                false => vec![k as usize],
            };
        }
        Some(Self { along })
    }

    /// The first point kept.
    pub fn first(&self) -> [usize; 3] {
        std::array::from_fn(|a| self.along[a][0])
    }

    /// The points kept along each axis.
    pub fn dims(&self) -> [usize; 3] {
        std::array::from_fn(|a| self.along[a].len())
    }

    /// The points kept, z slowest and x fastest, as every file of the 3D output has them.
    pub fn points(&self) -> impl Iterator<Item = [usize; 3]> + '_ {
        let [x, y, z] = &self.along;
        z.iter().flat_map(move |&iz| y.iter().flat_map(move |&iy| x.iter().map(move |&ix| [ix, iy, iz])))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A thinned box, the layer nearest to a plane, a plane beside the box, and its image in a periodic one.
    #[test]
    fn a_cut_keeps_the_nearest_layer() {
        let all = Cut::new([4, 5, 6], 2, None, false).unwrap();
        assert_eq!((all.dims(), all.first(), all.points().count()), ([2, 3, 3], [0; 3], 18));
        assert_eq!(all.points().take(3).collect::<Vec<_>>(), [[0, 0, 0], [2, 0, 0], [0, 2, 0]]);
        let layer = |at: f64, periodic: bool| Cut::new([4, 5, 6], 1, Some((1, at)), periodic).map(|c| (c.first(), c.dims()));
        assert_eq!(layer(2.6, false), Some(([0, 3, 0], [4, 1, 6])));
        assert_eq!((layer(-0.4, false), layer(4.4, false)), (Some(([0; 3], [4, 1, 6])), Some(([0, 4, 0], [4, 1, 6]))));
        assert_eq!((layer(-0.6, false), layer(4.6, false)), (None, None));
        assert_eq!((layer(-0.6, true), layer(5.0, true)), (Some(([0, 4, 0], [4, 1, 6])), Some(([0; 3], [4, 1, 6]))));
    }
}
