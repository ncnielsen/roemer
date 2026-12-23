//! What a run file asks for (`[device] gpus`, `block_points`): the stepper on those cards, and in words how the boxes
//! are cut and spread.

use super::layout::{BoxAt, LevelPlan};
use super::machine::{Layer, Machine};
use super::{memory, planner, BlockedTree, Options};
use crate::{device, Gpu};
use numerical_relativity::mesh::refinement_tree::{Cube, RefinedTree};
use numerical_relativity::run::cards::{Cards, Which};
use numerical_relativity::run::machine::Machine as Set;
use numerical_relativity::run::registry::Registry;
use numerical_relativity::run::runfile::RunFile;
use numerical_relativity::run::runner::RefinedStepper;
use numerical_relativity::spacetime::z4c::Z4C_FIELDS;

/// The vacuum tree `r` on `cards`: [`crate::GpuRefinedTree`] on the first card alone, else [`BlockedTree`].
pub fn stepper(r: &RefinedTree, cards: &Cards) -> Result<Box<dyn RefinedStepper>, String> {
    if cards.first_card_only() {
        return crate::refine_tree::tree_stepper(r);
    }
    Ok(Box::new(BlockedTree::on(r, open(cards)?, Options { block_points: cards.block_points, ..Options::default() }, given(cards)?, None)?))
}

/// This computer's cards asked for.
fn open(cards: &Cards) -> Result<Vec<Gpu>, String> {
    let numbers = cards.numbers(device::card_count()).map_err(|e| if cfg!(feature = "hip") { format!("{e} that it can use (one with HIP)") } else { e })?;
    numbers.into_iter().map(Gpu::open).collect()
}

/// The numbers `[device] machine` gives.
pub(super) fn given(cards: &Cards) -> Result<Option<Layer>, String> {
    cards.machine.as_ref().map(|g| g.read().map(|(source, set)| Layer::new(&source, set))).transpose()
}

/// `roemer check --measure`: the numbers of these cards of this computer, as `[device] machine` takes them.
pub fn measure(cards: &Cards) -> Result<Set, String> {
    super::measure::here(open(cards)?, Z4C_FIELDS)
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

/// The levels of `boxes` as [`BlockedTree`] would cut and spread them over `cards` cards like that of the saved set, whether they
/// fit or not.
pub fn plan(boxes: &[Vec<Cube>], block_points: Option<usize>, cards: usize) -> Vec<LevelPlan> {
    planner::quickest(&boxes_at(boxes), &Options { block_points, ..Options::default() }, &Machine::of_saved(Z4C_FIELDS, cards))
}

/// Every box with its parent.
fn boxes_at(boxes: &[Vec<Cube>]) -> Vec<Vec<BoxAt>> {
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
    /// The cards and the blocks on them, for the run's log; then the numbers they were planned with, and what limits the run.
    pub fn describe(&self) -> String {
        let cards: Vec<String> = self.names.iter().enumerate().map(|(c, (number, name))| format!("{number}: {name}{}", if self.cards.has(c) { "" } else { " (the other computer)" })).collect();
        let blocks = format!("{} card{} ({}); {}", cards.len(), if cards.len() == 1 { "" } else { "s" }, cards.join(", "), describe_blocks(self.levels.iter().map(|l| &l.plan), cards.len()));
        std::iter::once(blocks).chain(self.describe_plan()).collect::<Vec<_>>().join("\n")
    }
}

/// The numbers `roemer check` plans `asked` cards with: those given; the others measured on the cards that are here; for cards that
/// are not here, those of the first one here; without any card, the saved set's.
fn numbers_for_check(cards: &Cards, asked: usize, nf: usize) -> Result<Machine, String> {
    let given = given(cards)?;
    let of = |set: Option<&Set>, c: usize| set.and_then(|s| s.cards.get(c)).map(|c| (c.computer, c.name.clone()));
    let mut layers: Vec<Layer> = given.into_iter().collect();
    let named = |layers: &[Layer]| -> Vec<(usize, String)> {
        (0..asked).map(|c| {
            let mut all = layers.iter().filter_map(|l| of(Some(&l.set), c));
            let computer = all.clone().map(|x| x.0).next().unwrap_or(0);
            (computer, all.find_map(|x| x.1).unwrap_or_else(|| "a card that is not here".into()))
        }).collect()
    };
    if let Ok(m) = Machine::complete(nf, &named(&layers), &layers) {
        return Ok(m);
    }
    let present = device::card_count();
    let here: Vec<usize> = cards.numbers(present).unwrap_or_else(|_| (0..present.min(asked)).collect());
    if !here.is_empty() {
        let found = super::measure::here(here.into_iter().map(Gpu::open).collect::<Result<_, _>>()?, nf)?;
        let first = Set { cards: vec![found.cards[0].clone(); asked], ..Set::default() };
        layers.push(Layer::new("measured", found));
        layers.push(Layer::new("as of the first card here", first));
    }
    let mut saved = Machine::saved();
    saved.set.cards = vec![saved.set.cards[0].clone(); asked];
    // (two computers have no saved numbers of a cable: they are given, or the plan needs none)
    layers.push(saved);
    Machine::complete(nf, &named(&layers), &layers)
}

/// `roemer check`'s lines on the blocks of `rf`'s boxes, at the start and once they have merged, over the cards the file
/// asks for, with the numbers they are planned with and what limits the run; a warning if this machine has fewer cards, or
/// if they are too small.
pub fn check(rf: &RunFile, registry: &Registry) -> Result<Vec<String>, String> {
    let (cards, present) = (&rf.evolution.cards, device::card_count());
    let asked = match &cards.which {
        Which::All => given(cards)?.map(|g| g.set.cards.len()).filter(|n| *n > 0).unwrap_or(present.max(1)),
        Which::Count(n) => *n,
        Which::List(l) => l.len(),
    };
    let nf = Z4C_FIELDS + registry.matter_of(rf).map_err(|e| e.to_string())?.map_or(0, |m| m.field_names().len());
    let m = numbers_for_check(cards, asked, nf)?;
    let mut lines = m.describe();
    let options = Options { block_points: cards.block_points, ..Options::default() };
    // (the tree, the time histories and what else the processor holds)
    let tree = (1e9 * registry.memory_estimate_gb(rf)) as u64;
    for (when, boxes) in registry.box_layouts(rf).map_err(|e| e.to_string())? {
        let boxes = boxes_at(&boxes);
        let (plan, warning) = match planner::plan(&boxes, &options, &m, true) {
            Ok(p) => (p, None),
            Err(e) => {
                let levels = planner::quickest(&boxes, &options, &m);
                let bytes = memory::quick_bytes(&levels, nf, true, asked);
                (planner::Plan { levels, bytes, too_small: None }, Some(e))
            }
        };
        let each: Vec<String> = plan.bytes.iter().map(|&b| size(b)).collect();
        lines.push(format!("on {asked} card{} {when}: {}; memory (on each card): {}", if asked == 1 { "" } else { "s" }, describe_blocks(plan.levels.iter(), asked), each.join(" + ")));
        match warning {
            Some(e) => lines.push(format!("warning: {when}: {e}; roemer run stops there")),
            None => {
                let need = planner::processor_bytes(&plan, &m, tree);
                lines.extend(planner::describe(&plan, &m, &need));
                lines.extend(planner::check_processors(&need, &m).err().map(|e| format!("warning: {e}")));
            }
        }
    }
    if let Err(e) = cards.numbers(present) {
        lines.push(format!("warning: {e}; roemer run stops on this file here"));
    }
    Ok(lines)
}
