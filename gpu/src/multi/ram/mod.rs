//! RAM expansion of runs without a fluid (`plan_ram_expansion_1.0.md`): the state of a box waits in main memory and goes through the card in
//! windows of x-planes, once per step. When the planes up to b are there, the first stage is computed up to b − 3, the second up to b − 6,
//! and so on: every plane arrives once, leaves once, and no stage is computed twice. The kernels are those of blocks ([`super::stage`],
//! [`super::periodic`]) and the values the same to the last bit.
//!
//! - [`windows`]: which planes are on the card when, and which each stage computes;
//! - [`plan`]: which boxes wait where, and what that takes: memory, and bytes that move;
//! - `lane`: the arrays that all boxes share on the card, and the three streams;
//! - [`tree`]: [`SweptTree`], a refinement tree or one grid;
//! - [`universe`]: [`SweptPeriodic`], a periodic box.

mod lane;
pub mod plan;
pub mod tree;
pub mod universe;
pub mod windows;
#[cfg(test)]
mod tests;

pub use tree::SweptTree;
pub use universe::SweptPeriodic;

/// Why a periodic grid with matter is refused.
pub(super) const PERIODIC_MATTER: &str = "[device] ram_expansion does not take a periodic grid with matter: leave the key out";

/// Bytes of steps that crossed the bus.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Moved {
    pub to_card: u64,
    pub to_host: u64,
}

impl std::ops::AddAssign for Moved {
    fn add_assign(&mut self, o: Self) {
        self.to_card += o.to_card;
        self.to_host += o.to_host;
    }
}

impl Moved {
    pub fn times(self, k: u64) -> Self {
        Self { to_card: k * self.to_card, to_host: k * self.to_host }
    }
}

/// What a test does wrong, to see that it is noticed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[cfg_attr(not(test), allow(dead_code))]
enum Fault {
    None,
    /// The lowest plane that stays for the next window is not kept.
    KeptPlane,
    /// The new state goes to main memory without waiting for its computation.
    SavedEarly,
    /// The parent's states before and after its step are taken for each other.
    PatchesExchanged,
    /// The planes that a periodic box loads twice come from the new state.
    WrappedLate,
}
