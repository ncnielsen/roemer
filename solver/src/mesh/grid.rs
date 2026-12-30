//! What refinement boxes need of the grid inside them. [`RefinedTree`](super::tree::RefinedTree) and [`Refined`](super::nested::Refined) hold
//! any grid that has [`BoxGrid`], and step it with any [`Equations`] for it.

use super::tree::RefineCriterion;

/// Points at each face of a refined box that take their values from the parent.
pub const BAND: usize = 3;

/// A cubic grid that can be a refinement box: `n` points per side with spacing `h`, whose coordinates count from its middle.
///
/// The values lie in one array, all fields of a point together: field `f` of point (i, j, k) is number `((i·n + j)·n + k)·fields + f`.
///
/// ```
/// use roemer_core::mesh::grid::{BoxGrid, Equations};
/// use roemer_core::mesh::tree::RefinedTree;
///
/// /// One field per point.
/// #[derive(Clone)]
/// struct Heat { n: usize, h: f64, u: Vec<f64> }
///
/// impl BoxGrid for Heat {
///     fn n(&self) -> usize { self.n }
///     fn h(&self) -> f64 { self.h }
///     fn raw(&self) -> &[f64] { &self.u }
///     fn raw_mut(&mut self) -> &mut [f64] { &mut self.u }
///     fn empty_box(&self, n: usize, h: f64) -> Self { Heat { n, h, u: vec![0.0; n.pow(3)] } }
///     fn set_prescribed_boundary(&mut self, _on: bool) {} // (the rates below are zero at every edge)
/// }
///
/// struct Diffusion;
///
/// impl Equations<Heat> for Diffusion {
///     fn rates(&self, g: &Heat) -> Vec<f64> {
///         let (n, u) = (g.n, &g.u);
///         let inside = |i: usize| (3..n - 3).contains(&i);
///         let rate = |p: usize| {
///             let sum = u[p - n * n] + u[p + n * n] + u[p - n] + u[p + n] + u[p - 1] + u[p + 1];
///             (sum - 6.0 * u[p]) / (g.h * g.h)
///         };
///         (0..n.pow(3)).map(|p| if inside(p / (n * n)) && inside((p / n) % n) && inside(p % n) { rate(p) } else { 0.0 }).collect()
///     }
/// }
///
/// let of = |n, h| Heat { n, h, u: vec![1.0; 17 * 17 * 17] };
/// let mut tree = RefinedTree::new(vec![vec![(of(17, 1.0), [0.0; 3])], vec![(of(17, 0.5), [1.0, 0.0, 0.0])]])?;
/// tree.step_with(0.01, &Diffusion);
/// # Ok::<(), roemer_core::Error>(())
/// ```
pub trait BoxGrid: Clone {
    /// Points per side.
    fn n(&self) -> usize;
    /// The spacing.
    fn h(&self) -> f64;
    /// All values.
    fn raw(&self) -> &[f64];
    fn raw_mut(&mut self) -> &mut [f64];

    /// An empty box of `n` points per side and spacing `h` with the same fields and the same model, for boxes that are made during a run.
    fn empty_box(&self, n: usize, h: f64) -> Self;

    /// Whether the outer [`BAND`] points at every face are set from outside. If so, [`Equations::rates`] must be zero there.
    fn set_prescribed_boundary(&mut self, on: bool);

    /// The box's middle in the coordinates of the run, told whenever a box is placed or moved. For models that depend on the place.
    fn set_origin(&mut self, _origin: [f64; 3]) {}

    /// Values per point.
    fn fields(&self) -> usize {
        self.raw().len() / self.n().pow(3)
    }

    /// Whether `other` has the same fields with the same meaning: all boxes of a tree must.
    fn same_model(&self, other: &Self) -> bool {
        self.fields() == other.fields()
    }

    /// What the grid holds, in words, for the message when two boxes differ.
    fn model(&self) -> String {
        format!("{} fields per point", self.fields())
    }

    /// The number of the field that `criterion` looks at when the boxes are rebuilt. None: this grid has no such field, and only taggers can
    /// ask for boxes.
    fn criterion_field(&self, _criterion: RefineCriterion) -> Option<usize> {
        None
    }
}

/// The equations that a step solves on a grid `G`. The step is the classical Runge–Kutta scheme of order 4 ([`super::step`]).
pub trait Equations<G> {
    /// The time derivative of every value, in the order of [`BoxGrid::raw`].
    fn rates(&self, grid: &G) -> Vec<f64>;

    /// Set the edge of the coarsest box at the fraction `at` of its step; called after every stage. Not needed when the rates hold the
    /// outer boundary condition.
    fn edge(&self, _grid: &mut G, _at: f64) {}

    /// What follows the last stage of every box's step.
    fn finish(&self, _grid: &mut G) {}
}
