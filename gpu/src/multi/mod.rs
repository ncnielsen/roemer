//! One run on several cards, of one computer or two (in development; `plan_multi_gpu.md`). The boxes of a refinement tree are cut into blocks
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
//! - `step`: a step as one list of what is computed and what travels, and its checker;
//! - `link`, `pair`: the cable to a second computer, and what the two say to each other;
//! - [`memory`]: what all of it takes on each card;
//! - `room`: what a run needs and what is free, said before its initial data;
//! - [`run`]: what a run file asks for, and what a run would take;
//! - [`periodic`]: a cosmological run's periodic box in blocks ([`BlockedPeriodic`]);
//! - [`star`]: stars on one level or a refinement tree in blocks ([`BlockedFluidTree`]);
//! - [`ram`]: runs on one card whose state waits in main memory (RAM expansion);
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
pub mod ram;
mod room;
pub mod route;
pub mod run;
mod stage;
pub mod star;
mod step;
#[cfg(test)]
pub(crate) mod tests;
pub mod tree;
pub use layout::Options;
pub use link::Patience;
pub use periodic::BlockedPeriodic;
pub use star::BlockedFluidTree;
pub use tree::BlockedTree;

use crate::device::{self, CudaFunction, CudaSlice, CudaStream};
use crate::refine_tree::of_order;
use crate::stages::Stages;
use crate::{Gpu, NamedKernels};
use roemer_core::mesh::join::JoinOrder;
use std::sync::Arc;

fn err(e: device::DriverError) -> String {
    format!("{e:?}")
}

/// The block kernels, beside `z4c.cu` and `refine.cu`.
const BLOCK_SRC: &str = include_str!("block.cu");

/// The kernel program of a run in blocks, whose Z4c kernels with their matter are `z4c`.
pub(crate) fn blocks_source(z4c: &str) -> String {
    format!("#define Z4C_BLOCKS\n{z4c}\n#ifndef Z4C_STAGES\n{}\n#endif\n{BLOCK_SRC}", crate::refine::REFINE_SRC)
}

/// A kernel that interpolates from the parent, for each order of the joins (`mesh::join`).
struct ByOrder([CudaFunction; 2]);

const ORDERS: [JoinOrder; 2] = [JoinOrder::Four, JoinOrder::Six];

impl ByOrder {
    fn names(name: &str) -> [String; 2] {
        ORDERS.map(|o| of_order(name, o))
    }
    fn get(k: &NamedKernels, name: &str) -> Result<Self, String> {
        let [four, six] = Self::names(name);
        Ok(Self([k.get(&four)?, k.get(&six)?]))
    }
    fn of(&self, join: JoinOrder) -> &CudaFunction {
        &self.0[ORDERS.iter().position(|o| *o == join).expect("an order with a kernel")]
    }
}

/// How the copies between two cards of a computer are to travel: `ROEMER_CARD_COPIES`, read when a run is set up. The values of a run are the
/// same for each. For measurements; cards that once copied directly go on doing so until the program ends.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Copies {
    /// Directly where the driver allows it, else through the processor's memory (`direct`, or not set).
    Direct,
    /// Through the processor's memory (`host`).
    Host,
    /// The driver is asked for what it must refuse, so that a run falls back to the processor's memory (`refused`).
    Refused,
}

impl Copies {
    pub fn asked() -> Result<Self, String> {
        Self::of(std::env::var("ROEMER_CARD_COPIES").ok().as_deref())
    }

    fn of(value: Option<&str>) -> Result<Self, String> {
        match value {
            None | Some("" | "direct") => Ok(Self::Direct),
            Some("host") => Ok(Self::Host),
            Some("refused") => Ok(Self::Refused),
            Some(v) => Err(format!("ROEMER_CARD_COPIES = {v}: direct, host or refused")),
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::Direct => "direct",
            Self::Host => "host",
            Self::Refused => "refused",
        }
    }
}

/// The bytes of an array on a card.
fn bytes<T>(a: &CudaSlice<T>) -> u64 {
    std::mem::size_of::<T>() as u64 * a.len() as u64
}

/// The copies between the cards of this computer in some steps, each exchange waited for: longer than they hold up a run, which computes
/// meanwhile.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Copying {
    pub seconds: f64,
    pub bytes: u64,
    pub messages: usize,
}

/// One card and its kernels.
struct Card {
    gpu: Gpu,
    /// Copies from other cards run here, beside the kernels on `gpu.stream`.
    copies: Arc<CudaStream>,
    number: usize,
    name: String,
    /// The kernels of a stage.
    stages: Stages,
    fill_band: ByOrder,
    new_layer: ByOrder,
    pack: CudaFunction,
    brick: CudaFunction,
    unpack: CudaFunction,
    impose: CudaFunction,
    /// For every other card of this computer, by its number in the run: whether it reaches that card's memory directly, or why not.
    reaches: Vec<(usize, Result<(), String>)>,
}

impl Card {
    /// `z4c`: the kernel source of the run's matter (`z4c_source`).
    fn new(gpu: Gpu, z4c: &str) -> Result<Self, String> {
        Self::with(gpu, z4c, &[]).map(|c| c.0)
    }

    /// The same with `more` kernels, which `z4c` holds too (none of a stage: those are asked for from [`Card::stages`]).
    fn with(gpu: Gpu, z4c: &str, more: &[&str]) -> Result<(Self, NamedKernels), String> {
        let src = blocks_source(z4c);
        let own = ["block_pack", "block_unpack", "block_brick", crate::algebraic::KERNEL];
        let from_parent = ["block_fill_band", "block_new_layer"].map(ByOrder::names).concat();
        let from_parent: Vec<&str> = from_parent.iter().map(|n| &n[..]).collect();
        let k = gpu.load_named(&src, &[&own, &from_parent[..], more].concat())?;
        let (number, name) = device::card_name(&gpu.ctx);
        let card = Self {
            copies: device::copy_stream(&gpu.ctx).map_err(err)?,
            number,
            name,
            stages: Stages::new(&gpu.ctx, &src),
            fill_band: ByOrder::get(&k, "block_fill_band")?,
            new_layer: ByOrder::get(&k, "block_new_layer")?,
            pack: k.get("block_pack")?,
            brick: k.get("block_brick")?,
            unpack: k.get("block_unpack")?,
            impose: k.get(crate::algebraic::KERNEL)?,
            reaches: Vec::new(),
            gpu,
        };
        Ok((card, k))
    }

    /// `cards` as the run's, numbered from `first`, with direct copies between every two that can reach each other, if `how` allows them.
    fn together(first: usize, mut cards: Vec<Self>, how: Copies) -> here::Here<Self> {
        let reach = |a: &Self, b: &Self| match how {
            Copies::Host => Err("asked for by ROEMER_CARD_COPIES".into()),
            _ => device::reach(&a.gpu.ctx, &b.gpu.ctx, how == Copies::Refused),
        };
        let all: Vec<Vec<_>> = cards.iter().map(|a| cards.iter().enumerate().filter(|(_, b)| b.number != a.number).map(|(c, b)| (first + c, reach(a, b))).collect()).collect();
        cards.iter_mut().zip(all).for_each(|(card, reaches)| card.reaches = reaches);
        here::Here::new(first, cards)
    }

    /// How the copies between every two of `cards` travel, in words, for the run's log.
    fn ways(cards: &here::Here<Self>) -> Vec<String> {
        let mut lines = Vec::new();
        for a in cards.numbers() {
            for (b, there) in cards[a].reaches.iter().filter(|(b, _)| *b > a) {
                let back = cards[*b].reaches.iter().find(|(c, _)| *c == a).map(|(_, r)| r);
                lines.push(match (there, back) {
                    (Ok(()), Some(Ok(()))) => format!("cards {a} and {b} copy directly to each other"),
                    (Err(why), Some(Ok(())) | None) | (Ok(()), Some(Err(why))) => format!("cards {a} and {b} copy directly one way only: {why}"),
                    (Ok(()), None) => format!("cards {a} and {b} copy directly one way only"),
                    (Err(why), Some(Err(_))) => format!("copies between cards {a} and {b} go through the processor's memory: {why}"),
                });
            }
        }
        lines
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
    /// The matter fields in the halos of one level; the metric's travel.
    MatterHalos(usize),
    /// The parent's states before and after its step taken for each other.
    PatchesExchanged,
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
    /// The third layer of a star's halo points.
    ThirdLayer,
    /// The fourth layer above, of the metric and the lapse.
    FourthLayer,
    /// Of the coupling to fourth order: the outermost layer of halo points above, or below; the shift in the layers beyond the third; the
    /// second layer of halo cells for M1's χ.
    CouplingLayer {
        above: bool,
    },
    CouplingShift,
    CouplingChi,
    /// The recovery in a star's halo cells.
    HaloRecovery,
    /// A star's halo cells are counted with the owned ones.
    HalosCounted,
    /// A star's blocks are cut along z too, across the rows of the budget's sums.
    CutAlongZ,
    /// A star's blocks are cut at odd points.
    OddCut,
    /// The ghost cells of a star's refined boxes travel before they are filled, not after.
    GhostsLate,
    /// The fall-back of the ghost cells (then the test knows that some fall back).
    FallBack,
    /// It takes the metric before the halo points have come.
    MetricEarly,
    /// The first message of the sums of the fine faces, and of the means of the children.
    FaceSums,
    Means,
    /// The metric that a star's box keeps while its children step.
    KeptMetric,
    /// The primitives of a star whose boxes have moved are not uploaded.
    OldPrimitives,
    /// The first message of D Y_e in the halo cells, and among the sums of the fine faces.
    ElectronHalo,
    ElectronFaces,
    /// Of a star's magnetic field in the halo points: the first message, the 4th layer above, what lies outside a block along two axes,
    /// the exchange after the ghost entries at the start of a step.
    FieldHalo,
    FieldFourthLayer,
    FieldEdges,
    FieldAtStart,
    /// The parent's magnetic field before and after its step taken for each other.
    FieldPatches,
    /// The first message of the restricted magnetic field.
    FieldMeans,
    /// The optical depths between two sweeps; the radiation of the half step; u and D Y_e after the neutrinos' sources on level 0.
    DepthsBetweenSweeps,
    HalfStepRadiation,
    AfterSources,
    /// The first message of the restricted radiation, and of the sums of its fluxes.
    RadiationMeans,
    RadiationFaces,
    /// The parent's radiation before and after its step taken for each other.
    RadiationPatches,
    /// What leaves through the outer boundary is added block by block, not face by face in the order of one card.
    LeftPerBlock,
    /// The second computer of a run with stars is told this number wrong.
    Told(Number),
}

/// A number of a star's matter that the second computer is told.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
#[cfg_attr(not(test), allow(dead_code))]
enum Number {
    Gamma,
    /// The damping of the magnetic field's gauge.
    Xi,
    /// The rates of the neutrinos.
    Rates,
    /// The radius of the excision.
    Excision,
}
