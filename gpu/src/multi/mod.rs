//! One run on several cards (in development; `plan_multi_gpu.md`). The boxes of a refinement tree are cut into blocks
//! ([`cuts`]), every level spread over all cards, since levels wait for each other. The result is computationally
//! equivalent (identical to the last bit) to one card's, whatever the cuts and the assignment: every point is computed
//! once, by its owner, with the one-card arithmetic on the same inputs (`block.cu`); everything else is copies.
//!
//! - [`cuts`]: a box in blocks, and which card each block lives on;
//! - [`layout`]: which points travel: halos, parent patches, restriction;
//! - [`route`]: how they travel: mail between blocks and cards;
//! - [`tree`]: [`BlockedTree`], which steps as [`crate::GpuRefinedTree`]; `moves`: its boxes follow the punctures, merge and
//!   are regridded.

pub mod cuts;
pub mod layout;
mod moves;
pub mod route;
#[cfg(test)]
mod tests;
pub mod tree;
pub use tree::{BlockedTree, Options};

use crate::device::{self, CudaFunction};
use crate::Gpu;

fn err(e: device::DriverError) -> String {
    format!("{e:?}")
}

/// One card and its kernels.
struct Card {
    gpu: Gpu,
    /// A stage with the outer band, and without it.
    stage: CudaFunction,
    stage_inner: CudaFunction,
    fill_band: CudaFunction,
    new_layer: CudaFunction,
    pack: CudaFunction,
    unpack: CudaFunction,
}

impl Card {
    /// `z4c`: the kernel source of the run's matter (`z4c_source`).
    fn new(gpu: Gpu, z4c: &str) -> Result<Self, String> {
        let src = format!("#define Z4C_BLOCKS\n{z4c}\n{}\n{}", crate::refine::REFINE_SRC, include_str!("block.cu"));
        let k = gpu.load_named(&src, &["z4c_rk4_block", "z4c_rk4_block_inner", "block_fill_band", "block_new_layer", "block_pack", "block_unpack"])?;
        Ok(Self {
            stage: k.get("z4c_rk4_block")?,
            stage_inner: k.get("z4c_rk4_block_inner")?,
            fill_band: k.get("block_fill_band")?,
            new_layer: k.get("block_new_layer")?,
            pack: k.get("block_pack")?,
            unpack: k.get("block_unpack")?,
            gpu,
        })
    }
}

/// What a test leaves out or does wrong in every step, to see that it is noticed.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
#[cfg_attr(not(test), allow(dead_code))]
enum LeftOut {
    Nothing,
    /// The first message between two cards, of every route.
    Message,
    /// The copies' wait for the kernels that fill the mail.
    PackEvent,
    /// The next filling's wait for the copies.
    CopyEvent,
    /// The halos of one level.
    Halos(usize),
    /// The parent patches of the state after its step.
    PatchAfter,
    /// The parent's states before and after its step taken for each other.
    PatchesExchanged,
    /// The restriction after the children's first half step, not their second.
    EarlyRestriction,
    /// The new layers of a box that has moved.
    NewLayer,
    /// The time history of a moved box's children is not dropped.
    KeptHistory,
}
