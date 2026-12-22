//! What a run file asks for (`[device] gpus`, `block_points`): the stepper on those cards, and in words how the boxes
//! are cut and spread.

use super::layout::{BoxAt, LevelPlan};
use super::{memory, BlockedTree, Options};
use crate::{device, Gpu};
use numerical_relativity::mesh::refinement_tree::{Cube, RefinedTree};
use numerical_relativity::run::cards::{Cards, Which};
use numerical_relativity::run::registry::Registry;
use numerical_relativity::run::runfile::RunFile;
use numerical_relativity::run::runner::RefinedStepper;
use numerical_relativity::spacetime::z4c::Z4C_FIELDS;

/// The vacuum tree `r` on `cards`: [`crate::GpuRefinedTree`] on the first card alone, else [`BlockedTree`].
pub fn stepper(r: &RefinedTree, cards: &Cards) -> Result<Box<dyn RefinedStepper>, String> {
    if cards.first_card_only() {
        return crate::refine_tree::tree_stepper(r);
    }
    let numbers = cards.numbers(device::card_count()).map_err(|e| if cfg!(feature = "hip") { format!("{e} that it can use (one with HIP)") } else { e })?;
    let gpus = numbers.into_iter().map(Gpu::open).collect::<Result<Vec<_>, _>>()?;
    Ok(Box::new(BlockedTree::new(r, gpus, Options { block_points: cards.block_points, ..Options::default() })?))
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
    let mut plans: Vec<LevelPlan> = Vec::new();
    for level in boxes {
        let parent = |c: &Cube| match plans.last() {
            Some(up) => up.boxes.iter().position(|p| (0..3).all(|a| (c.origin[a] - p.origin[a]).abs() <= (p.n - 1) as f64 / 2.0 * p.h)).unwrap_or(0),
            None => 0,
        };
        let here = level.iter().map(|c| BoxAt { n: c.n, h: c.h, origin: c.origin, parent: parent(c) }).collect();
        plans.push(LevelPlan::new(here, !plans.is_empty(), &Options { block_points, ..Options::default() }, &vec![1.0; cards]));
    }
    plans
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
    let asked = match &cards.which {
        Which::All => present.max(1),
        Which::Count(n) => *n,
        Which::List(l) => l.len(),
    };
    let mut lines = Vec::new();
    let nf = Z4C_FIELDS + registry.matter_of(rf).map_err(|e| e.to_string())?.map_or(0, |m| m.field_names().len());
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
