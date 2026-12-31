//! Mesh refinement for any grid that has [`grid::BoxGrid`]: the tree of refinement boxes ([`tree::RefinedTree`]) with boxes that follow
//! punctures or stars, one chain of boxes per object merged when they meet, and adaptive regridding from an error
//! criterion ([`tree::adaptive`]); and the older fixed nested boxes of [`nested`].
//!
//! With the grid of the spacetime inside they are [`refinement_tree::RefinedTree`] and [`refinement::Refined`].

pub mod grid;
pub mod join;
pub mod nested;
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub mod place;
pub mod refinement;
pub mod refinement_tree;
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub mod step;
pub mod tree;

#[cfg(test)]
mod transfer_tests;
