//! The tree of refinement boxes with the grid of the spacetime: [`RefinedTree`] is [`mesh::tree::RefinedTree`](crate::mesh::tree::RefinedTree)
//! that holds [`Z4cGrid`]s with their matter. How the boxes nest, follow, merge and are rebuilt is described in [`crate::mesh::tree`].
//!
//! This module lies in the layer of the spacetime, not in that of `mesh`.

use crate::mesh::tree;
use crate::spacetime::z4c_grid::Z4cGrid;

pub use crate::mesh::tree::{adaptive, merged_points_at_most, BoxMove, Cube, FollowTarget};
pub use crate::mesh::tree::{PunctureTags, RefineCriterion, RefinementTagger, RegridReport, RegridSettings};

/// One box of the tree.
pub type Node = tree::Node<Z4cGrid>;

/// A tree of refined boxes of a spacetime; `levels[0]` holds exactly one box.
pub type RefinedTree = tree::RefinedTree<Z4cGrid>;
