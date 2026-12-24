//! One run on several cards (in development; `plan_multi_gpu.md`). The boxes of a refinement tree are cut into blocks
//! ([`cuts`]), every level spread over all cards, since levels wait for each other. The result is computationally
//! equivalent (identical to the last bit) to one card's, whatever the cuts and the assignment: every point is computed
//! once, by its owner, with the one-card arithmetic on the same inputs (`block.cu`); everything else is copies.
//!
//! - [`cuts`]: a box in blocks, and which card each block lives on;
//! - [`machine`]: the numbers of cards, connections and computers, `measure`d at the start or given;
//! - [`model`]: what a stage takes with given cuts, and the quickest cuts of a level; `align`: the cuts of all levels together, so that
//!   little travels between levels; [`planner`]: the plan of a run, and what limits it;
//! - [`layout`]: which points travel: halos, parent patches, restriction; which are computed while they travel;
//! - [`between`]: the points that travel between two levels;
//! - [`route`]: how they travel: mail between blocks and cards; [`bricks`]: whole bricks (boxes that move);
//! - `link`, `pair`: the cable to a second computer, and what the two say to each other;
//! - [`memory`]: what all of it takes on each card;
//! - `room`: what a run needs and what is free, said before its initial data;
//! - [`run`]: what a run file asks for, and what a run would take;
//! - [`periodic`]: a cosmological run's periodic box in blocks ([`BlockedPeriodic`]);
//! - [`tree`]: [`BlockedTree`], which steps as [`crate::GpuRefinedTree`]; `moves`: its boxes follow the punctures, merge and
//!   are regridded.

mod align;
pub mod between;
pub mod bricks;
pub mod cuts;
mod here;
pub mod layout;
mod link;
pub mod machine;
mod measure;
pub mod memory;
pub mod model;
mod moves;
mod outer;
pub mod pair;
#[doc(hidden)]
pub mod parts;
pub mod periodic;
pub mod planner;
mod room;
pub mod route;
pub mod run;
mod stage;
#[cfg(test)]
mod tests;
pub mod tree;
pub use layout::Options;
pub use link::Patience;
pub use periodic::BlockedPeriodic;
pub use tree::BlockedTree;

use crate::device::{self, CudaFunction, CudaSlice, CudaStream};
use crate::{Gpu, NamedKernels};
use std::sync::Arc;

fn err(e: device::DriverError) -> String {
    format!("{e:?}")
}

/// The block kernels, beside `z4c.cu` and `refine.cu`.
const BLOCK_SRC: &str = include_str!("block.cu");

/// The kernel program of a run in blocks, whose Z4c kernels with their matter are `z4c`.
pub(crate) fn blocks_source(z4c: &str) -> String {
    format!("#define Z4C_BLOCKS\n{z4c}\n{}\n{BLOCK_SRC}", crate::refine::REFINE_SRC)
}

/// One card and its kernels.
struct Card {
    gpu: Gpu,
    /// Copies from other cards run here, beside the kernels on `gpu.stream`.
    copies: Arc<CudaStream>,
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
        Self::with(gpu, z4c, &[]).map(|c| c.0)
    }

    /// The same with `more` kernels, which `z4c` holds too.
    fn with(gpu: Gpu, z4c: &str, more: &[&str]) -> Result<(Self, NamedKernels), String> {
        let src = blocks_source(z4c);
        let own = ["z4c_rk4_block", "z4c_rk4_block_inner", "block_fill_band", "block_new_layer", "block_pack", "block_unpack", "block_brick"];
        let k = gpu.load_named(&src, &[&own, more].concat())?;
        let (number, name) = device::card_name(&gpu.ctx);
        let card = Self {
            copies: device::copy_stream(&gpu.ctx).map_err(err)?,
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
        };
        Ok((card, k))
    }

    /// Wait until everything given to the card is done.
    fn synchronize(&self) -> Result<(), String> {
        self.gpu.stream.synchronize().and_then(|_| self.copies.synchronize()).map_err(err)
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
    /// The copies' wait for the receiver to finish with its last mail.
    MailInUse,
    /// The wait for the copies before the mail is unpacked.
    Arrival,
    /// The same in one room of the mail.
    ArrivalIn(route::Room),
    /// What needs the mail is computed with the inner points.
    BorderEarly,
    /// What reads restricted points of another card is computed before they are there.
    RestrictedEarly,
    /// The halos that were sent before those points had come are not mended.
    Mending,
    /// The patches of the parents' states before and before last do not change places.
    PatchesStay,
    /// The halos of one level.
    Halos(usize),
    /// The matter fields in the halos of one level; the metric's travel.
    MatterHalos(usize),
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
    /// The copies across the faces of a periodic box.
    Wrapped,
    /// The cosmological lapse term is added before the dissipation.
    LapseFirst,
    /// The primitives in the halos from other cards.
    FarPrimitives,
}
