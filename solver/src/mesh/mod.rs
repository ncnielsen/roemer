//! Mesh refinement: the tree of refinement boxes ([`refinement_tree::RefinedTree`]) with boxes that follow
//! punctures or stars, one chain of boxes per object merged when they meet, and adaptive regridding from an error
//! criterion ([`refinement_tree::adaptive`]); and the older fixed nested boxes of [`refinement`].

pub mod join;
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub mod place;
pub mod refinement;
pub mod refinement_tree;
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub mod step;

#[cfg(test)]
mod transfer_tests;
