//! A module inside the lower layer.
pub use crate::high::big as passed_on; // WRONG: high

pub fn f(_: super::Small) {
    super::super::high::big(); // WRONG: high
    <crate::high::Big as Default>::default(); // WRONG: high
}
