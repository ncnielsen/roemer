//! What a run file asks for (`[device] gpus`, `block_points`): the stepper on those cards, and in words how the boxes
//! are cut and spread.

use super::between::in_a_step;
use super::layout::{BoxAt, LevelPlan};
use super::model::{self, Connection};
use super::pair::Partner;
use super::{align, memory, BlockedTree, Options, Patience};
use crate::{device, Gpu};
use numerical_relativity::mesh::refinement_tree::{Cube, RefinedTree};
use numerical_relativity::run::cards::{Cards, Which};
use numerical_relativity::run::registry::Registry;
use numerical_relativity::run::runfile::RunFile;
use numerical_relativity::hydro::{fluid3d::FluidZ4c, fluid_tree::FluidTree};
use numerical_relativity::run::runner::{Backend, RefinedFluidStepper, RefinedStepper, StarStepper};
use numerical_relativity::spacetime::z4c::Z4C_FIELDS;
use std::sync::Mutex;

/// The numbers of the cards asked for; an error if this machine has too few.
pub(super) fn numbers(cards: &Cards) -> Result<Vec<usize>, String> {
    cards.numbers(device::card_count()).map_err(|e| if cfg!(feature = "hip") { format!("{e} that it can use (one with HIP)") } else { e })
}

/// This computer's cards asked for.
pub(super) fn open(cards: &Cards) -> Result<Vec<Gpu>, String> {
    numbers(cards)?.into_iter().map(Gpu::open).collect()
}

/// The vacuum tree `r` on `cards`: [`crate::GpuRefinedTree`] on the first card alone, else [`BlockedTree`], with the cards of
/// the other computer if `cards` names one.
pub fn stepper(r: &RefinedTree, cards: &Cards) -> Result<Box<dyn RefinedStepper>, String> {
    if !cards.computers.is_empty() {
        return Ok(Box::new(Partner::call(cards, Patience::default(), &mut |_| ())?.tree(r)?));
    }
    // (also for one card: a machine without any says so)
    numbers(cards)?;
    if cards.first_card_only() {
        return crate::refine_tree::tree_stepper(r);
    }
    Ok(Box::new(BlockedTree::new(r, open(cards)?, Options { block_points: cards.block_points, ..Options::default() })?))
}

/// [`crate::GpuBackend`] for one run on two computers: the other one has answered before the initial data are computed.
#[derive(Debug)]
pub(crate) struct WithPartner(Mutex<Option<Partner>>);

impl WithPartner {
    pub fn call(rf: &RunFile, log: &mut dyn FnMut(&str)) -> Result<Self, String> {
        Ok(Self(Mutex::new(Some(Partner::call(&rf.evolution.cards, Patience::default(), log)?))))
    }
}

impl Backend for WithPartner {
    fn star(&self, fz: &FluidZ4c, rf: &RunFile) -> numerical_relativity::Result<Box<dyn StarStepper>> {
        crate::GpuBackend.star(fz, rf)
    }
    fn fluid_tree(&self, ft: &FluidTree, rf: &RunFile) -> numerical_relativity::Result<Box<dyn RefinedFluidStepper>> {
        crate::GpuBackend.fluid_tree(ft, rf)
    }
    fn tree(&self, r: &RefinedTree, rf: &RunFile) -> numerical_relativity::Result<Box<dyn RefinedStepper>> {
        match self.0.lock().expect("the other computer").take() {
            Some(p) => Ok(Box::new(p.tree(r).map_err(numerical_relativity::Error::device)?)),
            None => crate::GpuBackend.tree(r, rf),
        }
    }
}

/// Bytes in words.
pub(super) fn size(bytes: u64) -> String {
    if bytes < 1_000_000_000 { format!("{:.1} MB", bytes as f64 / 1e6) } else { format!("{:.2} GB", bytes as f64 / 1e9) }
}

/// The blocks of each level and how many each card has.
pub(super) fn describe_blocks<'a>(plans: impl Iterator<Item = &'a LevelPlan>, cards: usize) -> String {
    let level = |(l, p): (usize, &LevelPlan)| {
        let of = |card| p.spots.iter().filter(|s| s.card == card).count().to_string();
        format!("level {} {} ({})", l + 1, p.spots.len(), (0..cards).map(of).collect::<Vec<_>>().join(" + "))
    };
    format!("blocks (on each card): {}", plans.enumerate().map(level).collect::<Vec<_>>().join(", "))
}

/// The levels of `boxes` as [`BlockedTree`] would cut and spread them over `cards` cards.
pub fn plan(boxes: &[Vec<Cube>], block_points: Option<usize>, cards: usize) -> Vec<LevelPlan> {
    plan_for(boxes, block_points, &vec![1.0; cards])
}

/// The same on cards of these `speeds`.
pub(super) fn plan_for(boxes: &[Vec<Cube>], block_points: Option<usize>, speeds: &[f64]) -> Vec<LevelPlan> {
    align::plan(&nested(boxes), &Options { block_points, ..Options::default() }, speeds)
}

/// A run's coarse step as the planner sees it, on cards that need not be there.
#[derive(Debug)]
pub struct Forecast {
    pub plans: Vec<LevelPlan>,
    /// Whether every card holds its share; if not, the cuts are those for cards of any memory.
    pub fits: bool,
    /// Seconds of each level, the traffic with the level above included; and with the same cuts, but a link that takes no time.
    pub seconds: Vec<f64>,
    pub computing: Vec<f64>,
    /// Bytes each card holds.
    pub memory: Vec<u64>,
    /// Bytes that go from card to card, all of them together.
    pub sent: usize,
}

/// A vacuum tree with these boxes on cards of these `speeds` (an RTX 4090: 1), each with `room` bytes, joined by `connection`.
pub fn forecast(boxes: &[Vec<Cube>], speeds: &[f64], connection: Connection, room: &[u64]) -> Result<Forecast, String> {
    let (boxes, options, cards) = (nested(boxes), Options { connection, ..Options::default() }, speeds.len());
    let found = align::plan_that_fits(&boxes, &options, speeds, room, Z4C_FIELDS, true)?;
    let fits = found.is_some();
    let plans = found.unwrap_or_else(|| align::plan(&boxes, &options, speeds));
    let at_once = Options { connection: Connection { delay: 0.0, rate: f64::INFINITY }, ..options };
    let halos = |(l, p): (usize, &LevelPlan)| (4 << l) * model::halos(p, cards).far.iter().sum::<usize>();
    let between = if cards == 1 { 0 } else { in_a_step(&plans)?.crossing };
    let points = plans.iter().enumerate().map(halos).sum::<usize>() + between;
    Ok(Forecast {
        fits,
        seconds: align::level_times(&plans, &options, speeds),
        computing: align::level_times(&plans, &at_once, speeds),
        memory: memory::bytes(&plans, Z4C_FIELDS, true, cards)?,
        sent: 8 * Z4C_FIELDS * points,
        plans,
    })
}

/// `boxes` with their parents.
pub(super) fn nested(boxes: &[Vec<Cube>]) -> Vec<Vec<BoxAt>> {
    let mut all: Vec<Vec<BoxAt>> = Vec::new();
    for level in boxes {
        let parent = |c: &Cube| match all.last() {
            Some(up) => up.iter().position(|p| (0..3).all(|a| (c.origin[a] - p.origin[a]).abs() <= (p.n - 1) as f64 / 2.0 * p.h)).unwrap_or(0),
            None => 0,
        };
        let here = level.iter().map(|c| BoxAt { n: c.n, h: c.h, origin: c.origin, parent: parent(c) }).collect();
        all.push(here);
    }
    all
}

impl BlockedTree {
    /// The cards and the blocks on them, for the run's log.
    pub fn describe(&self) -> String {
        let cards: Vec<String> = self.names.iter().enumerate().map(|(c, (number, name))| format!("{number}: {name}{}", if self.cards.has(c) { "" } else { " (the other computer)" })).collect();
        format!("{} card{} ({}); {}", cards.len(), if cards.len() == 1 { "" } else { "s" }, cards.join(", "), describe_blocks(self.levels.iter().map(|l| &l.plan), cards.len()))
    }
}

/// `roemer check`'s lines on the blocks of `rf`'s boxes, at the start and once they have merged, over the cards the file
/// asks for; a warning if this machine has fewer.
pub fn check(rf: &RunFile, registry: &Registry) -> Result<Vec<String>, String> {
    let (cards, present) = (&rf.evolution.cards, device::card_count());
    let own = match &cards.which {
        Which::All => present.max(1),
        Which::Count(n) => *n,
        Which::List(l) => l.len(),
    };
    let asked = own + cards.computers.len();
    let mut lines = Vec::new();
    if let [at] = &cards.computers[..] {
        lines.push(format!("with the computer at {at}, taken here to have one card as quick as these; it is not asked"));
    }
    let matter = registry.matter_of(rf).map_err(|e| e.to_string())?;
    if !cards.computers.is_empty() && matter.as_deref().is_some_and(|m| crate::builtin_gpu_matter(m).is_some()) {
        return Err(super::pair::ONE_COMPUTER.into());
    }
    let nf = Z4C_FIELDS + matter.map_or(0, |m| m.field_names().len());
    for (when, boxes) in registry.box_layouts(rf).map_err(|e| e.to_string())? {
        let plans = plan(&boxes, cards.block_points, asked);
        let bytes = memory::bytes(&plans, nf, true, asked)?;
        let each: Vec<String> = bytes.iter().map(|&b| size(b)).collect();
        lines.push(format!("on {asked} card{} {when}: {}; memory (on each card): {}", if asked == 1 { "" } else { "s" }, describe_blocks(plans.iter(), asked), each.join(" + ")));
    }
    if let Err(e) = cards.numbers(present) {
        lines.push(format!("warning: {e}; roemer run stops on this file here"));
    }
    Ok(lines)
}
