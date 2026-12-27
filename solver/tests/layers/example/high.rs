//! The upper layer.
use crate::low::Small;

pub mod deep {
    pub struct Deep;
}
pub struct Big(pub Small);
pub fn big() {}
