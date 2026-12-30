//! Fixed nested boxes with the grid of the spacetime: [`Refined`] is [`mesh::nested::Refined`](crate::mesh::nested::Refined) that holds
//! [`Z4cGrid`]s, and [`nested_cubes`] makes its levels.
//!
//! This module lies in the layer of the spacetime, not in that of `mesh`.

use crate::mesh::nested;
use crate::spacetime::z4c_grid::Z4cGrid;

pub use crate::mesh::nested::RESTRICT_MARGIN;
pub use crate::spacetime::z4c_boxes::{nested_cubes, predicted};

/// A hierarchy of nested levels of a spacetime; level 0 is the coarsest.
pub type Refined = nested::Refined<Z4cGrid>;
