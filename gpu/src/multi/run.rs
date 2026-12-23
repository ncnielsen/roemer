//! What a run file asks for (`[device] gpus`, `block_points`): the stepper on those cards, and in words how the boxes
//! are cut and spread.

use super::layout::{BoxAt, LevelPlan, Spot};
use super::periodic::PeriodicPlan;
use super::{memory, star, BlockedFluidTree, BlockedPeriodic, BlockedTree, Options};
use crate::{device, Gpu};
use numerical_relativity::mesh::refinement_tree::{Cube, RefinedTree};
use numerical_relativity::hydro::fluid_tree::FluidTree;
use numerical_relativity::run::cards::{self, Cards, Which};
use numerical_relativity::run::registry::Registry;
use numerical_relativity::run::runfile::RunFile;
use numerical_relativity::run::runner::{RefinedFluidStepper, RefinedStepper};
use numerical_relativity::spacetime::cosmology::{run::is_cosmological, CosmoEvolver, CosmoStepper, COSMO_FIELDS};
use numerical_relativity::spacetime::z4c::Z4C_FIELDS;

/// The vacuum tree `r` on `cards`: [`crate::GpuRefinedTree`] on the first card alone, else [`BlockedTree`].
pub fn stepper(r: &RefinedTree, cards: &Cards) -> Result<Box<dyn RefinedStepper>, String> {
    if cards.first_card_only() {
        return crate::refine_tree::tree_stepper(r);
    }
    Ok(Box::new(BlockedTree::new(r, open(cards)?, Options { block_points: cards.block_points, ..Options::default() })?))
}

/// The universe `ev` on `cards`: [`crate::cosmology::GpuPeriodic`] on the first card alone, else [`BlockedPeriodic`].
pub fn cosmo_stepper(ev: &CosmoEvolver, cards: &Cards) -> Result<Box<dyn CosmoStepper>, String> {
    if cards.first_card_only() {
        return crate::cosmology::cosmo_stepper(ev);
    }
    Ok(Box::new(BlockedPeriodic::cosmology(ev, open(cards)?, Options { block_points: cards.block_points, ..Options::default() })?))
}

/// The stars `ft` on the cards of `rf`: [`crate::GpuFluidTree`] on the first card alone, else [`BlockedFluidTree`].
pub fn fluid_stepper(ft: &FluidTree, rf: &RunFile) -> Result<Box<dyn RefinedFluidStepper>, String> {
    let cards = &rf.evolution.cards;
    if cards.first_card_only() {
        return crate::fluid_tree::fluid_tree_stepper(ft, &rf.evolution.gpu_memory);
    }
    Ok(Box::new(BlockedFluidTree::new(ft, open(cards)?, Options { block_points: cards.block_points, ..Options::default() })?))
}

fn open(cards: &Cards) -> Result<Vec<Gpu>, String> {
    let numbers = cards.numbers(device::card_count()).map_err(|e| if cfg!(feature = "hip") { format!("{e} that it can use (one with HIP)") } else { e })?;
    numbers.into_iter().map(Gpu::open).collect()
}

/// Bytes in words.
pub(super) fn size(bytes: u64) -> String {
    if bytes < 1_000_000_000 { format!("{:.1} MB", bytes as f64 / 1e6) } else { format!("{:.2} GB", bytes as f64 / 1e9) }
}

/// The blocks of each level and how many each card has.
pub(super) fn describe_blocks<'a>(levels: impl Iterator<Item = &'a [Spot]>, cards: usize) -> String {
    let level = |(l, spots): (usize, &[Spot])| {
        let of = |card| spots.iter().filter(|s| s.card == card).count().to_string();
        format!("level {} {} ({})", l + 1, spots.len(), (0..cards).map(of).collect::<Vec<_>>().join(" + "))
    };
    format!("blocks (on each card): {}", levels.enumerate().map(level).collect::<Vec<_>>().join(", "))
}

/// The levels of `boxes` as [`BlockedTree`] would cut and spread them over `cards` cards.
pub fn plan(boxes: &[Vec<Cube>], block_points: Option<usize>, cards: usize) -> Vec<LevelPlan> {
    let level = |(l, here)| LevelPlan::new(here, l > 0, &Options { block_points, ..Options::default() }, &vec![1.0; cards]);
    placed(boxes).into_iter().enumerate().map(level).collect()
}

/// The boxes of each level, with the box of the level above that holds each.
fn placed(boxes: &[Vec<Cube>]) -> Vec<Vec<BoxAt>> {
    let mut levels: Vec<Vec<BoxAt>> = Vec::new();
    for level in boxes {
        let parent = |c: &Cube| match levels.last() {
            Some(up) => up.iter().position(|p| (0..3).all(|a| (c.origin[a] - p.origin[a]).abs() <= (p.n - 1) as f64 / 2.0 * p.h)).unwrap_or(0),
            None => 0,
        };
        let here = level.iter().map(|c| BoxAt { n: c.n, h: c.h, origin: c.origin, parent: parent(c) }).collect();
        levels.push(here);
    }
    levels
}

/// The cards (number, name, whether it is this computer's) and the blocks on them, for the run's log.
pub(super) fn describe<'a>(cards: impl Iterator<Item = (usize, &'a str, bool)>, levels: impl Iterator<Item = &'a [Spot]>) -> String {
    let names: Vec<String> = cards.map(|(number, name, here)| format!("{number}: {name}{}", if here { "" } else { " (the other computer)" })).collect();
    format!("{} card{} ({}); {}", names.len(), if names.len() == 1 { "" } else { "s" }, names.join(", "), describe_blocks(levels, names.len()))
}

impl BlockedTree {
    /// The cards and the blocks on them, for the run's log.
    pub fn describe(&self) -> String {
        let cards = self.names.iter().enumerate().map(|(c, (number, name))| (*number, &name[..], self.cards.has(c)));
        describe(cards, self.levels.iter().map(|l| &l.plan.spots[..]))
    }
}

/// `roemer check`'s lines on the blocks of `rf`'s boxes, at the start and once they have merged (a cosmological run: of its one
/// box), over the cards the file asks for; a warning if this machine has fewer.
pub fn check(rf: &RunFile, registry: &Registry) -> Result<Vec<String>, String> {
    let (cards, present) = (&rf.evolution.cards, device::card_count());
    let asked = match &cards.which {
        Which::All => present.max(1),
        Which::Count(n) => *n,
        Which::List(l) => l.len(),
    };
    let mut lines = Vec::new();
    let mut line = |when: &str, blocks: String, bytes: &[u64]| {
        let each: Vec<String> = bytes.iter().map(|&b| size(b)).collect();
        lines.push(format!("on {asked} card{}{when}: {blocks}; memory (on each card): {}", if asked == 1 { "" } else { "s" }, each.join(" + ")));
    };
    if is_cosmological(rf) {
        let plan = PeriodicPlan::new(rf.grid.points, &Options { block_points: cards.block_points, ..Options::default() }, &vec![1.0; asked])?;
        line("", describe_blocks(std::iter::once(&plan.spots[..]), asked), &plan.bytes(COSMO_FIELDS, asked));
        return Ok(with_warning(lines, cards, present));
    }
    if let Some(star) = cards::star_memory(rf) {
        let options = Options { block_points: cards.block_points, ..Options::default() };
        let run = star::Physics { ghost: star.ghost, table: star.table, fixed: star.fixed, field: star.field, leakage: star.leakage, m1: star.m1, reflux: true, newrad: true };
        for (when, boxes) in registry.box_layouts(rf).map_err(|e| e.to_string())? {
            let (blocks, bytes) = star::bytes(&placed(&boxes), run, &options, &vec![1.0; asked])?;
            line(&format!(" {when}"), blocks, &bytes);
        }
        return Ok(with_warning(lines, cards, present));
    }
    let nf = Z4C_FIELDS + registry.matter_of(rf).map_err(|e| e.to_string())?.map_or(0, |m| m.field_names().len());
    for (when, boxes) in registry.box_layouts(rf).map_err(|e| e.to_string())? {
        let plans = plan(&boxes, cards.block_points, asked);
        let bytes = memory::bytes(&plans, nf, true, asked)?;
        line(&format!(" {when}"), describe_blocks(plans.iter().map(|p| &p.spots[..]), asked), &bytes);
    }
    Ok(with_warning(lines, cards, present))
}

/// `lines`, and a warning if this machine has fewer cards than asked for.
fn with_warning(mut lines: Vec<String>, cards: &Cards, present: usize) -> Vec<String> {
    lines.extend(cards.numbers(present).err().map(|e| format!("warning: {e}; roemer run stops on this file here")));
    lines
}
