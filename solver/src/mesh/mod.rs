//! Mesh refinement: the tree of refinement boxes ([`refinement_tree::RefinedTree`]) with boxes that follow
//! punctures or stars, one chain of boxes per object merged when they meet, and adaptive regridding from an error
//! criterion ([`refinement_tree::adaptive`]); and the older fixed nested boxes of [`refinement`].

pub mod join;
pub mod refinement;
pub mod refinement_tree;
pub(crate) mod step;

#[cfg(test)]
mod transfer_tests;
