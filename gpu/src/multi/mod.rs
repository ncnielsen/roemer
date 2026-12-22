//! One run on several cards (in development; `plan_multi_gpu.md`). The boxes of a refinement tree are cut into blocks
//! ([`cuts`]), every level spread over all cards, since levels wait for each other. The result is computationally
//! equivalent (identical to the last bit) to one card's, whatever the cuts and the assignment: every point is computed
//! once, by its owner, with the one-card arithmetic on the same inputs (`block.cu`); everything else is copies.
//!
//! - [`cuts`]: a box in blocks, and which card each block lives on;
//! - [`layout`]: which points travel: halos, parent patches, restriction;
//! - [`route`]: how they travel: mail between blocks and cards; [`bricks`]: whole bricks (boxes that move);
//! - [`memory`]: what all of it takes on each card;
//! - [`run`]: what a run file asks for, and what a run would take;
//! - [`tree`]: [`BlockedTree`], which steps as [`crate::GpuRefinedTree`]; `moves`: its boxes follow the punctures, merge and
//!   are regridded.

pub mod bricks;
pub mod cuts;
pub mod layout;
pub mod memory;
mod moves;
pub mod route;
pub mod run;
#[cfg(test)]
mod tests;
pub mod tree;
pub use tree::{BlockedTree, Options};

use crate::device::{self, CudaFunction, CudaSlice};
use crate::Gpu;

fn err(e: device::DriverError) -> String {
    format!("{e:?}")
}

/// One card and its kernels.
struct Card {
    gpu: Gpu,
    number: usize,
    name: String,
    /// A stage with the outer band, and without it.
    stage: CudaFunction,
    stage_inner: CudaFunction,
    fill_band: CudaFunction,
    new_layer: CudaFunction,
    pack: CudaFunction,
    brick: CudaFunction,
    unpack: CudaFunction,
}

impl Card {
    /// `z4c`: the kernel source of the run's matter (`z4c_source`).
    fn new(gpu: Gpu, z4c: &str) -> Result<Self, String> {
        let src = format!("#define Z4C_BLOCKS\n{z4c}\n{}\n{}", crate::refine::REFINE_SRC, include_str!("block.cu"));
        let k = gpu.load_named(&src, &["z4c_rk4_block", "z4c_rk4_block_inner", "block_fill_band", "block_new_layer", "block_pack", "block_unpack", "block_brick"])?;
        let (number, name) = device::card_name(&gpu.ctx);
        Ok(Self {
            number,
            name,
            stage: k.get("z4c_rk4_block")?,
            stage_inner: k.get("z4c_rk4_block_inner")?,
            fill_band: k.get("block_fill_band")?,
            new_layer: k.get("block_new_layer")?,
            pack: k.get("block_pack")?,
            brick: k.get("block_brick")?,
            unpack: k.get("block_unpack")?,
            gpu,
        })
    }

    /// `made`, `bytes` of memory for `what`, or the error that names all of it.
    fn memory<T>(&self, made: Result<T, device::DriverError>, bytes: usize, what: &str) -> Result<T, String> {
        made.map_err(|e| {
            let free = self.gpu.ctx.mem_get_info().map_or("unknown".into(), |(free, _)| run::size(free as u64));
            format!("card {} ({}): {} for {what} could not be allocated, {free} are free ({e:?})", self.number, self.name, run::size(bytes as u64))
        })
    }

    fn zeros(&self, len: usize, what: &str) -> Result<CudaSlice<f64>, String> {
        self.memory(self.gpu.stream.alloc_zeros::<f64>(len), 8 * len, what)
    }

    fn numbers(&self, v: &Vec<f64>, what: &str) -> Result<CudaSlice<f64>, String> {
        self.memory(self.gpu.stream.clone_htod(v), 8 * v.len(), what)
    }

    fn indices(&self, v: &Vec<i32>, what: &str) -> Result<CudaSlice<i32>, String> {
        self.memory(self.gpu.stream.clone_htod(v), 4 * v.len(), what)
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
    /// One brick of kept points of a move.
    Brick,
    /// The time history of a moved box's children is not dropped.
    KeptHistory,
}
