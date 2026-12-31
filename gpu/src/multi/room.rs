//! What a run needs of the cards' memory and of the processors', from its run file alone, against what is free: said before the
//! initial data, which may take hours ([`before`]), and by `roemer check`. A run is stopped only if it cannot fit; where it may not
//! fit (no plan found with the saved speeds, boxes that will have merged, adaptive boxes) it is warned of and goes on.

use super::layout::{BoxAt, Options};
use super::machine::{Layer, Machine};
use super::pair::ONE_COMPUTER;
use super::periodic::{self, PeriodicPlan};
use super::ram::{plan as ram, plan::{Ask, Takes}, PERIODIC_MATTER};
use super::run::{boxes_at, size};
use super::{link, measure, planner, star};
use crate::cosmology::GHOST;
use crate::{Gpu, BAND};
use roemer_core::mesh::join::JoinOrder;
use roemer_core::mesh::refinement_tree::Cube;
use roemer_core::run::machine::{self as set, Machine as Set};
use roemer_core::run::registry::Registry;
use roemer_core::run::residency::GpuMemory;
use roemer_core::run::runfile::RunFile;
use roemer_core::run::runner::{fluid_card_bytes, refined_fluid_run};
use roemer_core::spacetime::cosmology::{run::is_cosmological, COSMO_FIELDS};
use roemer_core::spacetime::card::Written;
use roemer_core::spacetime::z4c::Z4C_FIELDS;

const F64: u64 = 8;

/// The memory of the card that `roemer check` plans RAM expansion for where there is none: 24 GB.
const CARD_BYTES: u64 = 24_000_000_000;

type Res<T> = roemer_core::Result<T>;

/// Fields per point of a run without a fluid; an error if its matter cannot use the computers asked for.
pub(super) fn fields(rf: &RunFile, registry: &Registry) -> Res<usize> {
    let matter = registry.matter_of(rf)?;
    if !rf.device.cards.computers.is_empty() && matter.as_deref().is_some_and(|m| m.written() != Some(Written::Maxwell)) {
        return Err(ONE_COMPUTER.into());
    }
    Ok(Z4C_FIELDS + matter.as_ref().map_or(0, |m| m.field_names().len()))
}

/// What the first computer's processor holds of a run on cards: the boxes' state, and the time histories (each box's parent's state).
pub(super) fn tree_bytes(boxes: &[Vec<BoxAt>], nf: usize) -> u64 {
    let histories = (1..boxes.len()).flat_map(|l| boxes[l].iter().map(move |b| (l - 1, b.parent))).map(|(l, p)| boxes[l][p].n.pow(3));
    let points: usize = boxes.iter().flatten().map(|b| b.n.pow(3)).chain(histories).sum();
    F64 * (nf * points) as u64
}

/// Bytes [`crate::GpuRefinedTree`] holds once it has stepped: per box its state, the stage, the start, the sum (between the
/// steps of its children: its state after its step) and the outer weights, a state of its parent's and the band's stencils; and the coarsest level's faces.
fn one_card_tree(boxes: &[Vec<Cube>], nf: usize) -> u64 {
    let boxes = boxes_at(boxes, JoinOrder::Four);
    let mut values = nf * 6 * (boxes[0][0].n - 2 * BAND).pow(2);
    for (l, level) in boxes.iter().enumerate() {
        for b in level {
            let parent = l.checked_sub(1).map_or(0, |up| boxes[up][b.parent].n.pow(3));
            values += (4 * nf + 1) * b.n.pow(3) + nf * parent;
        }
    }
    F64 * values as u64
}

/// Bytes [`crate::cosmology::GpuPeriodic`] holds for n points per side: state, right-hand side, start and sum, the outer weights it
/// does not use, and the `fluid`'s primitives.
pub(super) fn one_card_periodic(n: usize, nf: usize, fluid: bool) -> u64 {
    F64 * ((4 * nf + 1 + if fluid { 4 } else { 0 }) * (n + 2 * GHOST).pow(3)) as u64
}

/// What the run needs of the free memory of the first card, without cutting its boxes: when, and how many bytes.
fn on_one_card(rf: &RunFile, registry: &Registry) -> Res<Vec<(&'static str, u64)>> {
    let (g, start) = (&rf.grid, "at the start");
    if is_cosmological(rf) {
        return Ok(vec![(start, one_card_periodic(g.points, COSMO_FIELDS, true))]);
    }
    if refined_fluid_run(rf) {
        return Ok(fluid_card_bytes(rf, registry));
    }
    if rf.initial_data.is_star() {
        return Ok(vec![(start, crate::fluid::bytes(g.points, rf.evolution.cowling))]);
    }
    let nf = fields(rf, registry)?;
    if g.periodic {
        return Ok(vec![(start, one_card_periodic(g.points, nf, false))]);
    }
    let layouts = registry.box_layouts(rf)?;
    Ok(layouts.iter().map(|(when, boxes)| (*when, one_card_tree(boxes, nf))).collect())
}

/// The card's memory that a run with RAM expansion may take.
pub(super) fn budget(memory: &GpuMemory, free: u64) -> u64 {
    memory.budget_for(free).min(free)
}

/// Whether the run goes through the card in windows with RAM expansion (`super::ram`); stars have a plan of their own.
fn swept(rf: &RunFile) -> bool {
    rf.device.memory.ram_expansion && !rf.initial_data.is_star()
}

/// A plan in words and what it takes, or why there is none.
type Told = Result<(String, Takes), String>;

/// The plans of such a run with `budget` bytes of the card, in words, and what they take; an error where none fits.
fn plans(rf: &RunFile, registry: &Registry, budget: u64) -> Res<Vec<(&'static str, Told)>> {
    let (n, universe, start) = (rf.grid.points, is_cosmological(rf), "at the start");
    if universe || rf.grid.periodic {
        let nf = if universe { COSMO_FIELDS } else { fields(rf, registry)? };
        if !universe && nf > Z4C_FIELDS {
            return Err(PERIODIC_MATTER.into());
        }
        let whole = one_card_periodic(n, nf, universe);
        let plan = if whole <= budget {
            Ok((format!("RAM expansion: not needed, the periodic box fits the card: {}, nothing moves in a step", size(whole)), Takes { card: whole, ..Takes::default() }))
        } else {
            ram::PeriodicPlan::new(n, nf, &Ask::within(budget)).map(|p| (p.describe(), p.takes))
        };
        return Ok(vec![(start, plan)]);
    }
    let nf = fields(rf, registry)?;
    let one = |(when, boxes): (&'static str, Vec<Vec<Cube>>)| {
        let plan = ram::Plan::new(&boxes_at(&boxes, rf.evolution.join_order), nf, super::run::fall_off(rf), &Ask::within(budget));
        (when, plan.map(|p| (p.describe(), p.takes)))
    };
    Ok(registry.box_layouts(rf)?.into_iter().map(one).collect())
}

/// Bytes of main memory that such a run has beside its plan: the state, which the observers and the checkpoints read, and the time histories.
fn state_in_main_memory(rf: &RunFile, registry: &Registry, layout: usize) -> Res<u64> {
    if is_cosmological(rf) {
        return Ok(periodic::state_bytes(rf.grid.points, COSMO_FIELDS));
    }
    let boxes = registry.box_layouts(rf)?;
    Ok(tree_bytes(&boxes_at(&boxes[layout].1, rf.evolution.join_order), fields(rf, registry)?))
}

/// `roemer check`'s lines on such a run. Without a card or a budget: for a card of 24 GB.
fn check_plans(rf: &RunFile, registry: &Registry, free: Option<u64>) -> Res<Vec<String>> {
    let memory = &rf.device.memory;
    let (budget, whose) = match (free, memory.budget) {
        (Some(free), _) => (budget(memory, free), format!("{} of the card are free (measured)", size(free))),
        (None, Some(b)) => (b, "no card here says what is free".into()),
        (None, None) => (memory.budget_for(CARD_BYTES), "no card here says what is free: planned for one of 24 GB".into()),
    };
    let mut lines = vec![format!("planned for {} of the card; {whose}", size(budget))];
    if rf.grid.adaptive.is_some() {
        lines.push("the run lays out the boxes of its adaptive grid itself: what follows is for the boxes that the file gives, and the run's log tells its own plan at the start".into());
    }
    let processor = measure::free_processor_memory_gb().map(|gb| (gb * 1e9) as u64);
    for (k, (when, plan)) in plans(rf, registry, budget)?.into_iter().enumerate() {
        let state = state_in_main_memory(rf, registry, k)?;
        lines.push(match &plan {
            Ok((text, takes)) => format!("{when}: {text}; main memory in all: {}", size(state + takes.host)),
            Err(e) => format!("warning: {when}: {e}; roemer run {}", if certain(rf, k) { "stops before the initial data" } else { "may stop there" }),
        });
        if let (Ok((_, takes)), Some(free)) = (plan, processor) {
            lines.extend((state + takes.host > free).then(|| too_little_main_memory(when, state + takes.host, free)));
        }
    }
    Ok(lines)
}

fn too_little_main_memory(when: &str, need: u64, free: u64) -> String {
    format!("warning: not enough processor memory: the run needs {} {when} and {} are free (measured)", size(need), size(free))
}

/// [`before`] for such a run.
fn before_a_sweep(rf: &RunFile, registry: &Registry, free: u64, log: &mut dyn FnMut(&str)) -> Res<()> {
    let processor = measure::free_processor_memory_gb().map(|gb| (gb * 1e9) as u64);
    for (k, (when, plan)) in plans(rf, registry, budget(&rf.device.memory, free))?.into_iter().enumerate() {
        match plan {
            Err(e) if certain(rf, k) => return Err(format!("not enough GPU memory {when}: {e}").into()),
            Err(e) => log(&format!("warning: {when}: {e}; the run may stop there")),
            // (swap cannot hold what the card copies from: only a run whose waiting boxes alone are too much is stopped)
            Ok((_, takes)) => match processor {
                Some(free) if takes.host > free && certain(rf, k) => return Err(format!("not enough processor memory: RAM expansion needs {} of it {when} and {} are free (measured)", size(takes.host), size(free)).into()),
                Some(free) => {
                    let need = state_in_main_memory(rf, registry, k)? + takes.host;
                    if need > free {
                        log(&too_little_main_memory(when, need, free));
                    }
                }
                None => (),
            },
        }
    }
    Ok(())
}

fn vacuum_tree(rf: &RunFile) -> bool {
    !is_cosmological(rf) && !rf.initial_data.is_star() && !rf.grid.periodic
}

fn too_little(when: &str, need: u64, free: u64) -> String {
    format!("not enough GPU memory: the run needs {} of the card {when} and {} are free (measured)", size(need), size(free))
}

/// What the way out is if the boxes `k` of a run do not fit one card whole, but do in blocks, which share their work arrays.
fn in_blocks(rf: &RunFile, registry: &Registry, k: usize, free: u64) -> Option<String> {
    let (_, boxes) = registry.box_layouts(rf).ok().filter(|_| vacuum_tree(rf))?.into_iter().nth(k)?;
    let largest = boxes.iter().flatten().map(|b| b.n).max()?;
    let mut m = Machine::of_saved(fields(rf, registry).ok()?, 1);
    m.cards[0].values[0].value = free as f64 / 1e9;
    let plan = planner::plan(&boxes_at(&boxes, rf.evolution.join_order), &Options { block_points: Some(largest), ..Options::default() }, &m, super::run::fall_off(rf)).ok()?;
    Some(format!("; with [device] block_points = {largest} it needs about {}", size(plan.bytes[0])))
}

/// The boxes at the start are known, so that they must fit.
fn certain(rf: &RunFile, layout: usize) -> bool {
    layout == 0 && rf.grid.adaptive.is_none()
}

/// `roemer check`'s lines on the memory of a run on one card, its boxes whole.
pub(super) fn check_one_card(rf: &RunFile, registry: &Registry) -> Res<Vec<String>> {
    // (without a driver opening a card would panic)
    let free = (crate::device::card_count() > 0).then(|| Gpu::new().ok().and_then(|g| measure::free_memory(&g).ok())).flatten();
    if swept(rf) {
        return check_plans(rf, registry, free);
    }
    let needs = on_one_card(rf, registry)?;
    let known = free.map_or("no card here says what is free".into(), |f| format!("{} are free (measured)", size(f)));
    let each: Vec<String> = needs.iter().map(|(when, need)| format!("{} {when}", size(*need))).collect();
    let mut lines = vec![format!("memory of the card: {}; {known}", each.join(", "))];
    for (k, (when, need)) in needs.iter().enumerate() {
        if let Some(free) = free.filter(|f| need > f) {
            lines.push(format!("warning: {}; roemer run {}", too_little(when, *need, free) + &in_blocks(rf, registry, k, free).unwrap_or_default(), if certain(rf, k) { "stops before the initial data" } else { "may stop there" }));
        }
    }
    Ok(lines)
}

/// What another computer says is free: of its cards (GB each) and of its processor.
#[derive(Clone, Debug, Default, PartialEq)]
pub(super) struct Free {
    pub cards: Vec<f64>,
    pub processor: Option<f64>,
}

/// Before the initial data of `rf`: an error if the run cannot fit, a line to `log` if it may not. `theirs`: the names and the free
/// memory of the other computer's cards.
pub(super) fn before(rf: &RunFile, registry: &Registry, theirs: Option<(&[(usize, String)], &Free)>, log: &mut dyn FnMut(&str)) -> Res<()> {
    let cards = &rf.device.cards;
    // (a machine with too few cards says so)
    super::run::numbers(cards)?;
    if cards.first_card_only() {
        let free = measure::free_memory(&Gpu::new()?)?;
        if swept(rf) {
            return before_a_sweep(rf, registry, free, log);
        }
        // (what the file gets wrong is said by those who read it)
        for (k, (when, need)) in on_one_card(rf, registry).unwrap_or_default().into_iter().enumerate().filter(|(_, n)| n.1 > free) {
            let e = too_little(when, need, free) + &in_blocks(rf, registry, k, free).unwrap_or_default();
            if certain(rf, k) {
                return Err(e.into());
            }
            log(&format!("warning: {e}; the run may stop there"));
        }
        // (swap may help the processor: only a warning)
        if vacuum_tree(rf) && let (Ok(layouts), Ok(nf), Some(gb)) = (registry.box_layouts(rf), fields(rf, registry), measure::free_processor_memory_gb()) {
            let need = tree_bytes(&boxes_at(&layouts[0].1, rf.evolution.join_order), nf);
            if need as f64 > gb * 1e9 {
                log(&format!("warning: not enough processor memory: the run needs {} and {} are free (measured)", size(need), size((gb * 1e9) as u64)));
            }
        }
        return Ok(());
    }
    let own = super::run::open(cards)?;
    let mut names = Vec::new();
    let mut found = Set { computers: vec![[measure::free_processor_memory_gb(), None, None]], ..Set::default() };
    let card = |computer: usize, free: f64| set::Card { computer, name: None, values: [Some(free), None, None, None, None, None], scatter: None };
    for gpu in &own {
        names.push((0, crate::device::card_name(&gpu.ctx).1));
        found.cards.push(card(0, measure::free_memory(gpu)? as f64 / 1e9));
    }
    if let Some((cards, free)) = theirs {
        names.extend(cards.iter().map(|c| (1, c.1.clone())));
        found.cards.extend(free.cards.iter().map(|f| card(1, *f)));
        found.computers.push([free.processor, None, None]);
    }
    // the speeds are measured later: they hardly matter for what fits
    let mut saved = Machine::saved();
    saved.set.cards = vec![saved.set.cards[0].clone(); names.len()];
    let layers: Vec<Layer> = super::run::given(cards)?.into_iter().chain([Layer::new("measured", found), saved]).collect();
    let options = Options { block_points: cards.block_points, ..Options::default() };
    let mut may = |when: &str, e: String| log(&format!("warning: {when}: {e}; the run may stop there"));
    if is_cosmological(rf) {
        let m = Machine::complete(COSMO_FIELDS, &names, &layers)?;
        let n = rf.grid.points;
        let plan = PeriodicPlan::new(n, &options, &m)?;
        // (blocks are cut anew once the speeds are known, which changes what the processors need by little)
        planner::check_processors(&plan.processor_bytes(&m, periodic::state_bytes(n, COSMO_FIELDS)), &m)?;
        if let Err(e) = planner::check_cards(&plan.bytes(COSMO_FIELDS, m.cards.len()), &m) {
            // (whole on one card it takes least)
            let least = PeriodicPlan::new(n, &Options { block_points: Some(n), ..Options::default() }, &Machine::of_saved(COSMO_FIELDS, 1))?.bytes(COSMO_FIELDS, 1)[0];
            if least as f64 > planner::usable(&m) {
                return Err(e.into());
            }
            may("at the start", e);
        }
        return Ok(());
    }
    if let Some(run) = super::run::star_physics(rf) {
        let m = Machine::complete(Z4C_FIELDS, &names, &layers)?;
        let Ok(layouts) = registry.box_layouts(rf) else { return Ok(()) };
        for (k, (when, boxes)) in layouts.iter().enumerate() {
            let boxes = boxes_at(boxes, JoinOrder::Four);
            let found = star::shares(&boxes, run, &options, &m)?;
            // (the shares follow the cards' speeds, which are measured later; whole on one card the boxes take least)
            if let Err(e) = planner::check_cards(&found.cards, &m) {
                let whole = Options { block_points: boxes.iter().flatten().map(|b| b.n).max(), ..Options::default() };
                if certain(rf, k) && star::shares(&boxes, run, &whole, &Machine::of_saved(Z4C_FIELDS, 1))?.cards[0] as f64 > planner::usable(&m) {
                    return Err(e.into());
                }
                may(when, e);
            }
            if let Err(e) = planner::check_processors(&found.processors, &m) {
                if certain(rf, k) && m.has_two_computers() {
                    return Err(e.into());
                }
                may(when, e);
            }
        }
        return Ok(());
    }
    let nf = fields(rf, registry)?;
    let m = Machine::complete(nf, &names, &layers)?;
    let Ok(layouts) = registry.box_layouts(rf) else { return Ok(()) };
    for (k, (when, boxes)) in layouts.iter().enumerate() {
        let (boxes, certain) = (boxes_at(boxes, rf.evolution.join_order), certain(rf, k));
        let tree = tree_bytes(&boxes, nf);
        // what the processors need whatever the plan
        let least: Vec<u64> = (0..m.computers.len()).map(|i| if i == 0 { tree } else { 0 } + if m.has_two_computers() { link::most_buffered() } else { 0 }).collect();
        if certain {
            planner::check_processors(&least, &m)?;
        }
        match planner::plan(&boxes, &options, &m, super::run::fall_off(rf)) {
            Err(e) if certain && planner::cannot_fit(&boxes, &m, super::run::fall_off(rf)) => return Err(e.into()),
            Err(e) => may(when, e),
            Ok(plan) => {
                if let Err(e) = planner::check_processors(&planner::processor_bytes(&plan, &m, first_needs(&boxes, &plan, nf)), &m) {
                    may(when, e);
                }
            }
        }
    }
    Ok(())
}

/// Bytes the first computer's processor needs: the tree with its time histories, and a block on its way.
pub(super) fn first_needs(boxes: &[Vec<BoxAt>], plan: &planner::Plan, nf: usize) -> u64 {
    tree_bytes(boxes, nf) + F64 * (2 * nf * planner::largest_block(&plan.levels)) as u64
}

#[cfg(test)]
mod tests;
