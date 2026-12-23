//! What travels between a level and its parent's, as lists of points: [`super::BlockedTree`] sends them, the memory estimate and the
//! planner's tests count them. Index arithmetic only.

use super::layout::{Interpolation, LevelPlan};
use super::route::Copy;

/// The copies between a level (`level`) and the one above (`up`).
#[derive(Debug, Default)]
pub struct Between {
    /// A state of the parents into the patches that the bands are interpolated from: from each point's owner.
    pub patches: Vec<Copy>,
    /// The children's points into the parents' at the same places.
    pub restriction: Vec<Copy>,
}

impl Between {
    pub fn new(level: &LevelPlan, up: &LevelPlan) -> Result<Self, String> {
        let mut b = Self { restriction: level.restriction(up), ..Self::default() };
        for (s, spot) in level.spots.iter().enumerate() {
            let bx = &level.boxes[spot.bx];
            let interior = bx.interior();
            if let Some(ip) = Interpolation::new(level, up, spot, false, |i| !interior.contains(i))? {
                b.patches.extend(ip.copies(up, bx.parent, s));
            }
        }
        Ok(b)
    }
}

/// Points that travel, and those of them that go to another card.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Count {
    pub all: usize,
    pub crossing: usize,
}

impl Count {
    pub fn of(copies: &[Copy], source: &LevelPlan, target: &LevelPlan) -> Self {
        let crossing = copies.iter().filter(|c| source.spots[c.from].card != target.spots[c.to].card).count();
        Self { all: copies.len(), crossing }
    }

    pub fn times(self, k: usize) -> Self {
        Self { all: k * self.all, crossing: k * self.crossing }
    }

    pub fn plus(self, o: Self) -> Self {
        Self { all: self.all + o.all, crossing: self.crossing + o.crossing }
    }
}
