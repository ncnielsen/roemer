//! What observers ask of a system: its boxes and where they lie ([`Sampler`], [`Place`]), the box to read a sphere, a point or a shell from, and
//! which grid points a plane or a thinned box keeps ([`Cut`]). Places are given in the run's coordinates. The boxes are the processor's
//! copy, which the run brings up to date before an observation, so that this is the same for a run on the processor, a card or several cards.

use crate::mesh::refinement_tree::RefinedTree;
use crate::spacetime::z4c_grid::Z4cGrid;

/// A box: its level (from 0, the coarsest), its middle and its grid.
#[derive(Clone, Copy)]
pub(crate) struct Place<'a> {
    pub level: usize,
    pub origin: [f64; 3],
    pub grid: &'a Z4cGrid,
}

impl Place<'_> {
    /// `x` in the box's own coordinates.
    pub fn local(&self, x: [f64; 3]) -> [f64; 3] {
        std::array::from_fn(|a| x[a] - self.origin[a])
    }

    pub fn half_width(&self) -> f64 {
        (self.grid.n() - 1) as f64 / 2.0 * self.grid.h()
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

/// The boxes of a system and its centre (`[grid] centre`).
pub(crate) struct Sampler<'a> {
    pub tree: &'a RefinedTree,
    pub centre: [f64; 3],
}

impl<'a> Sampler<'a> {
    /// The boxes of level `l`.
    pub fn level(&self, l: usize) -> impl Iterator<Item = Place<'a>> + 'a {
        self.tree.levels[l].iter().map(move |b| Place { level: l, origin: b.origin, grid: &b.grid })
    }

    /// The finest box in which derivatives can be interpolated to all of `points`.
    pub fn finest_with_derivatives(&self, points: &[[f64; 3]]) -> Option<Place<'a>> {
        (0..self.tree.levels.len()).rev().flat_map(|l| self.level(l)).find(|b| b.grid.dims() == [b.grid.n(); 3] && points.iter().all(|x| b.holds_derivatives(x)))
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
