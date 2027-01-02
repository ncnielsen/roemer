//! What a run file asks for (`[device] gpus`, `block_points`): the stepper on those cards, and in words how the boxes
//! are cut and spread.

use super::between::in_a_step;
use super::layout::{BoxAt, LevelPlan, Spot};
use super::machine::{Layer, Machine};
use super::pair::Partner;
use super::periodic::{self, PeriodicPlan};
use super::ram::{plan::Ask, SweptPeriodic, SweptTree};
use super::stage::Equations;
use super::{memory, model, planner, room, star, BlockedFluidTree, BlockedPeriodic, BlockedTree, Options, Patience};
use crate::{device, Gpu};
use roemer_core::error::ResultExt;
use roemer_core::mesh::join::JoinOrder;
use roemer_core::mesh::place::nearest;
use roemer_core::mesh::refinement_tree::{Cube, RefinedTree};
use roemer_core::run::cards::{self, Cards, Which};
use roemer_core::run::machine::Machine as Set;
use roemer_core::run::registry::Registry;
use roemer_core::run::residency::GpuMemory;
use roemer_core::run::runfile::RunFile;
use roemer_core::hydro::{fluid3d::FluidZ4c, fluid_tree::FluidTree};
use roemer_core::run::runner::{Backend, RefinedFluidStepper, RefinedStepper, StarStepper};
use roemer_core::spacetime::cosmology::{cosmo_params, run::is_cosmological, CosmoEvolver, CosmoStepper, COSMO_FIELDS};
use roemer_core::spacetime::z4c::{Z4cParams, Z4C_FIELDS};
use roemer_core::spacetime::z4c_grid::Z4cBoundary;
use std::sync::Mutex;

/// The numbers of the cards asked for; an error if this machine has too few.
pub(super) fn numbers(cards: &Cards) -> Result<Vec<usize>, String> {
    cards.numbers(device::card_count()).map_err(|e| if cfg!(feature = "hip") { format!("{e} that it can use (one with HIP)") } else { e })
}

/// This computer's cards asked for.
pub(super) fn open(cards: &Cards) -> Result<Vec<Gpu>, String> {
    numbers(cards)?.into_iter().map(Gpu::open).collect()
}

/// The spacetime's equations of a run file.
fn equations(rf: &RunFile) -> Equations {
    Equations::new(&rf.gauge.params, rf.evolution.dissipation)
}

/// The vacuum tree `r` on the cards of `rf`: [`crate::GpuRefinedTree`] on the first card alone ([`SweptTree`] with RAM expansion), else
/// [`BlockedTree`], with the cards of the other computer if they name one.
pub fn stepper(r: &RefinedTree, rf: &RunFile) -> Result<Box<dyn RefinedStepper>, String> {
    let cards = &rf.device.cards;
    if !cards.computers.is_empty() {
        return Ok(Box::new(Partner::call(cards, Patience::default(), &mut |_| ())?.tree(r, &rf.gauge.params, rf.evolution.dissipation)?));
    }
    // (also for one card: a machine without any says so)
    numbers(cards)?;
    if rf.device.memory.ram_expansion {
        let gpu = Gpu::new()?;
        let ask = Ask::within(room::budget(&rf.device.memory, super::measure::free_memory(&gpu)?));
        let grid = &r.levels[0][0].grid;
        if grid.boundary() != Z4cBoundary::Periodic {
            return Ok(Box::new(SweptTree::new(r, gpu, ask)?));
        }
        if room::one_card_periodic(grid.n(), Z4C_FIELDS, false) > ask.budget || grid.matter().is_some() {
            return Ok(Box::new(SweptPeriodic::vacuum(r, gpu, &ask)?));
        }
    }
    if cards.first_card_only() {
        return crate::refine_tree::tree_stepper(r);
    }
    Ok(Box::new(BlockedTree::on(r, open(cards)?, Options { block_points: cards.block_points, equations: Some(equations(rf)), ..Options::default() }, given(cards)?, None)?))
}

/// The universe `ev` on `cards`: [`crate::cosmology::GpuPeriodic`] on the first card alone, else [`BlockedPeriodic`], with the cards of the
/// other computer if they name one. With RAM expansion: [`SweptPeriodic`], if the first card cannot hold it whole.
pub fn cosmo_stepper(ev: &CosmoEvolver, cards: &Cards, memory: &GpuMemory) -> Result<Box<dyn CosmoStepper>, String> {
    if !cards.computers.is_empty() {
        return Ok(Box::new(Partner::call(cards, Patience::default(), &mut |_| ())?.universe(ev)?));
    }
    // (also for one card: a machine without any says so)
    numbers(cards)?;
    if memory.ram_expansion {
        let gpu = Gpu::new()?;
        let ask = Ask::within(room::budget(memory, super::measure::free_memory(&gpu)?));
        if room::one_card_periodic(ev.grid.dims()[0], COSMO_FIELDS, true) > ask.budget {
            return Ok(Box::new(SweptPeriodic::cosmology(ev, gpu, &ask)?));
        }
    }
    if cards.first_card_only() {
        return crate::cosmology::cosmo_stepper(ev);
    }
    Ok(Box::new(BlockedPeriodic::on_cards(ev, open(cards)?, Options { block_points: cards.block_points, ..Options::default() }, given(cards)?, None)?))
}

/// The stars `ft` on the cards of `rf`: [`crate::GpuFluidTree`] on the first card alone, else [`BlockedFluidTree`], with the cards of the
/// other computer if they name one.
pub fn fluid_stepper(ft: &FluidTree, rf: &RunFile) -> Result<Box<dyn RefinedFluidStepper>, String> {
    let cards = &rf.device.cards;
    if !cards.computers.is_empty() {
        return Ok(Box::new(Partner::call(cards, Patience::default(), &mut |_| ())?.stars(ft)?));
    }
    // (also for one card: a machine without any says so)
    numbers(cards)?;
    if cards.first_card_only() {
        return crate::fluid_tree::fluid_tree_stepper(ft, &rf.device.memory);
    }
    Ok(Box::new(BlockedFluidTree::on_cards(ft, open(cards)?, Options { block_points: cards.block_points, ..Options::default() }, given(cards)?, None)?))
}

/// The numbers `[device] machine` gives.
pub(super) fn given(cards: &Cards) -> Result<Option<Layer>, String> {
    cards.machine.as_ref().map(|g| g.read().map(|(source, set)| Layer::new(&source, set))).transpose()
}

/// `roemer check --measure`: the numbers of these cards of this computer, as `[device] machine` takes them, for vacuum's 22 fields; and
/// what there is to say against them.
pub fn measure(cards: &Cards) -> Result<(Set, Vec<String>), String> {
    let set = super::measure::here(open(cards)?, Z4C_FIELDS, &crate::default_z4c_source(), &Equations::default())?;
    let notes = super::measure::judged(set.clone(), Z4C_FIELDS).1;
    Ok((set, notes))
}

/// The same for a universe with these equations, whose stage has the fluid too: about twice vacuum's time per point. `at_rest`: its shift is
/// 0, as every run file has it.
pub fn measure_universe(cards: &Cards, params: &Z4cParams, eps_ko: f64, at_rest: bool) -> Result<(Set, Vec<String>), String> {
    let set = periodic::here(open(cards)?, periodic::Timed::cosmology(params, eps_ko, at_rest))?;
    let notes = super::measure::judged(set.clone(), COSMO_FIELDS).1;
    Ok((set, notes))
}

/// [`crate::GpuBackend`] for one run on two computers: the other one has answered before the initial data are computed.
#[derive(Debug)]
pub(crate) struct WithPartner(Mutex<Option<Partner>>);

impl WithPartner {
    pub fn call(rf: &RunFile, log: &mut dyn FnMut(&str)) -> Result<Self, String> {
        Ok(Self(Mutex::new(Some(Partner::call(&rf.device.cards, Patience::default(), log)?))))
    }
}

impl Backend for WithPartner {
    fn room_for(&self, rf: &RunFile, reg: &Registry, log: &mut dyn FnMut(&str)) -> roemer_core::Result<()> {
        match self.0.lock().expect("the other computer").as_mut() {
            Some(p) => p.room_for(rf, reg, log).or_kind(roemer_core::Error::device),
            None => Ok(()),
        }
    }
    fn star(&self, fz: &FluidZ4c, rf: &RunFile) -> roemer_core::Result<Box<dyn StarStepper>> {
        crate::GpuBackend.star(fz, rf)
    }
    fn fluid_tree(&self, ft: &FluidTree, rf: &RunFile) -> roemer_core::Result<Box<dyn RefinedFluidStepper>> {
        match self.0.lock().expect("the other computer").take() {
            Some(p) => Ok(Box::new(p.stars(ft).map_err(roemer_core::Error::device)?)),
            None => crate::GpuBackend.fluid_tree(ft, rf),
        }
    }
    fn tree(&self, r: &RefinedTree, rf: &RunFile) -> roemer_core::Result<Box<dyn RefinedStepper>> {
        match self.0.lock().expect("the other computer").take() {
            Some(p) => Ok(Box::new(p.tree(r, &rf.gauge.params, rf.evolution.dissipation).map_err(roemer_core::Error::device)?)),
            None => crate::GpuBackend.tree(r, rf),
        }
    }
    fn cosmology(&self, ev: &CosmoEvolver, rf: &RunFile) -> roemer_core::Result<Box<dyn CosmoStepper>> {
        match self.0.lock().expect("the other computer").take() {
            Some(p) => Ok(Box::new(p.universe(ev).map_err(roemer_core::Error::device)?)),
            None => crate::GpuBackend.cosmology(ev, rf),
        }
    }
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

/// The levels of `boxes` as [`BlockedTree`] would cut and spread them over `cards` cards like that of the saved set, whether they
/// fit or not.
pub fn plan(boxes: &[Vec<Cube>], block_points: Option<usize>, cards: usize) -> Vec<LevelPlan> {
    planner::quickest(&boxes_at(boxes, JoinOrder::Four), &Options { block_points, ..Options::default() }, &Machine::of_saved(Z4C_FIELDS, cards))
}

/// A run's coarse step as the planner sees it, on cards that need not be there.
#[derive(Debug)]
pub struct Forecast {
    pub plans: Vec<LevelPlan>,
    /// Whether every card holds its share; if not, the cuts are those for cards of any memory.
    pub fits: bool,
    /// Seconds of each level, the traffic with the level above included; and with the same cuts, but copies between cards that take
    /// no time.
    pub seconds: Vec<f64>,
    pub computing: Vec<f64>,
    /// Bytes each card holds, within 1 %.
    pub memory: Vec<u64>,
    /// Bytes that go from card to card, all of them together.
    pub sent: usize,
}

/// A vacuum tree with these boxes on the machine `m`, with the outer edge that run files have unless they say otherwise.
pub fn forecast(boxes: &[Vec<Cube>], m: &Machine) -> Result<Forecast, String> {
    let (boxes, options, cards) = (boxes_at(boxes, JoinOrder::Four), Options::default(), m.cards.len());
    let (plans, fits) = planner::plan(&boxes, &options, m, true).map_or_else(|_| (planner::quickest(&boxes, &options, m), false), |p| (p.levels, true));
    let seconds = |m: &Machine| planner::step(&plans, m).iter().map(|t| t.all()).collect();
    let crossing = |p: &LevelPlan| model::halos(p, cards).iter().enumerate().flat_map(|(a, to)| to.iter().enumerate().filter(move |(b, _)| a != *b)).map(|x| x.1).sum::<usize>();
    let points = plans.iter().enumerate().map(|(l, p)| (4 << l) * crossing(p)).sum::<usize>() + if cards == 1 { 0 } else { in_a_step(&plans)?.crossing };
    Ok(Forecast { fits, seconds: seconds(m), computing: seconds(&m.with_instant_copies()), memory: memory::quick_bytes(&plans, m.fields, true, cards), sent: 8 * m.fields * points, plans })
}

/// Every box with its parent: the one of the level above that holds its centre, from which it takes values in order `join`.
pub(super) fn boxes_at(boxes: &[Vec<Cube>], join: JoinOrder) -> Vec<Vec<BoxAt>> {
    let mut all: Vec<Vec<BoxAt>> = Vec::new();
    for level in boxes {
        let parent = |c: &Cube| match all.last() {
            Some(up) => up.iter().position(|p| nearest(p.origin, c.origin, p.h).iter().all(|d| 2 * (d.unsigned_abs() as usize) < p.n)).unwrap_or(0),
            None => 0,
        };
        let here = level.iter().map(|c| BoxAt { join, edges: Default::default(), n: c.n, h: c.h, origin: c.origin, parent: parent(c) }).collect();
        all.push(here);
    }
    all
}

/// [`boxes_at`] as the run `rf` joins them.
pub(super) fn boxes_of(boxes: &[Vec<Cube>], rf: &RunFile) -> Vec<Vec<BoxAt>> {
    let mut all = boxes_at(boxes, rf.evolution.join_order);
    all.iter_mut().flatten().for_each(|b| b.edges = rf.evolution.join_edges);
    all
}

/// The cards (number, name, whether it is this computer's) and the blocks on them, for the run's log.
pub(super) fn describe<'a>(cards: impl Iterator<Item = (usize, &'a str, bool)>, levels: impl Iterator<Item = &'a [Spot]>) -> String {
    let names: Vec<String> = cards.map(|(number, name, here)| format!("{number}: {name}{}", if here { "" } else { " (the other computer)" })).collect();
    format!("{} card{} ({}); {}", names.len(), if names.len() == 1 { "" } else { "s" }, names.join(", "), describe_blocks(levels, names.len()))
}

impl BlockedTree {
    /// The cards and the blocks on them, for the run's log; then the numbers they were planned with, and what limits the run.
    pub fn describe(&self) -> String {
        let cards = self.names.iter().enumerate().map(|(c, (number, name))| (*number, &name[..], self.cards.has(c)));
        let blocks = describe(cards, self.levels.iter().map(|l| &l.plan.spots[..]));
        std::iter::once(blocks).chain(self.describe_plan()).collect::<Vec<_>>().join("\n")
    }
}

/// The numbers `roemer check` plans `asked` cards with: those given; the others measured on the cards that are here; for cards that
/// are not here, those of the first one here; without any card, the saved set's. `own`: how many are in this computer, if the run
/// names another one.
fn numbers_for_check(cards: &Cards, asked: usize, own: usize, nf: usize, measure: impl FnOnce(Vec<Gpu>) -> Result<Set, String>) -> Result<Machine, String> {
    let given = given(cards)?;
    let of = |set: Option<&Set>, c: usize| set.and_then(|s| s.cards.get(c)).map(|c| (c.computer, c.name.clone()));
    let mut layers: Vec<Layer> = given.into_iter().collect();
    let named = |layers: &[Layer]| -> Vec<(usize, String)> {
        (0..asked).map(|c| {
            let mut all = layers.iter().filter_map(|l| of(Some(&l.set), c));
            let computer = if cards.computers.is_empty() { all.clone().map(|x| x.0).next().unwrap_or(0) } else { (c >= own) as usize };
            (computer, all.find_map(|x| x.1).unwrap_or_else(|| "a card that is not here".into()))
        }).collect()
    };
    if let Ok(m) = Machine::complete(nf, &named(&layers), &layers) {
        return Ok(m);
    }
    let mut notes = Vec::new();
    let present = device::card_count();
    let here: Vec<usize> = cards.numbers(present).unwrap_or_else(|_| (0..present.min(asked)).collect());
    if !here.is_empty() {
        let found = measure(here.into_iter().map(Gpu::open).collect::<Result<_, _>>()?)?;
        let names: Vec<_> = found.cards.iter().map(|c| (0, c.name.clone().unwrap_or_default())).collect();
        let (found, against) = super::measure::judged(found, nf);
        let first = Set { cards: vec![Machine::complete(nf, &names, &found)?.as_set().cards[0].clone(); asked], fields: Some(nf), ..Set::default() };
        layers.extend(found);
        notes = against;
        layers.push(Layer::new("as of the first card here", first));
    }
    let mut saved = Machine::saved();
    saved.set.cards = vec![saved.set.cards[0].clone(); asked];
    layers.push(saved);
    Machine::complete(nf, &named(&layers), &layers).map(|m| m.noted(notes))
}

/// Whether the outer boundary of the run `rf` has fall-off weights (`[boundary] kind`), which the cards hold.
pub(super) fn fall_off(rf: &RunFile) -> bool {
    rf.evolution.radpower().is_some()
}

/// What `rf`, a run of stars on refinement trees, puts on the cards; None for other runs.
pub(super) fn star_physics(rf: &RunFile) -> Option<star::Physics> {
    cards::star_memory(rf).map(|s| star::Physics { ghost: s.ghost, table: s.table, fixed: s.fixed, field: s.field, leakage: s.leakage, m1: s.m1, coupling: s.coupling, reflux: true, newrad: fall_off(rf) })
}

/// Before the initial data of `rf` on the cards of this computer: an error if the run cannot fit their memory or the processor's, a
/// line to `log` if it may not.
pub fn room_for(rf: &RunFile, registry: &Registry, log: &mut dyn FnMut(&str)) -> roemer_core::Result<()> {
    super::room::before(rf, registry, None, log)
}

/// `roemer check`'s lines on the memory of a run on the first card alone; else on the blocks of `rf`'s boxes, at the start and once they have merged (a cosmological run: of its
/// one box), over the cards the file asks for, with the numbers they are planned with and what limits the run; a warning if this machine has fewer cards, or
/// if they are too small.
/// An error of the file or of an extension keeps its kind; one of the cards is a [`roemer_core::Error::Device`].
pub fn check(rf: &RunFile, registry: &Registry) -> roemer_core::Result<Vec<String>> {
    check_in(rf, registry).or_kind(roemer_core::Error::device)
}

fn check_in(rf: &RunFile, registry: &Registry) -> roemer_core::Result<Vec<String>> {
    let (cards, present) = (&rf.device.cards, device::card_count());
    if cards.first_card_only() {
        return super::room::check_one_card(rf, registry);
    }
    let given_cards = given(cards)?.map(|g| g.set.cards).unwrap_or_default();
    let of = |computer: usize| given_cards.iter().filter(|c| c.computer == computer).count();
    // (the cards of the other computer: those given, else one)
    let others = if cards.computers.is_empty() { 0 } else { of(1).max(1) };
    let own = match &cards.which {
        Which::All if cards.computers.is_empty() && !given_cards.is_empty() => given_cards.len(),
        Which::All => Some(of(0)).filter(|n| *n > 0).unwrap_or(present.max(1)),
        Which::Count(n) => *n,
        Which::List(l) => l.len(),
    };
    let asked = own + others;
    let mut lines = Vec::new();
    if let [at] = &cards.computers[..] {
        lines.push(format!("with the computer at {at}; it is not asked: what is not given of its {others} card{} and of the cable is assumed", if others == 1 { "" } else { "s" }));
    }
    if is_cosmological(rf) {
        let timed = periodic::Timed::cosmology(&Z4cParams { gauge: cosmo_params(rf.gauge.params.formulation, 0.0, 0.0).gauge, ..rf.gauge.params }, rf.evolution.dissipation, true);
        let m = numbers_for_check(cards, asked, own, COSMO_FIELDS, |here| periodic::here(here, timed))?;
        let plan = PeriodicPlan::new(rf.grid.points, &Options { block_points: cards.block_points, ..Options::default() }, &m)?;
        let bytes = plan.bytes(COSMO_FIELDS, asked);
        let each: Vec<String> = bytes.iter().map(|&b| size(b)).collect();
        lines.extend(m.describe());
        lines.push(format!("on {asked} card{}: {}; memory (on each card): {}", if asked == 1 { "" } else { "s" }, describe_blocks(std::iter::once(&plan.spots[..]), asked), each.join(" + ")));
        lines.extend(planner::check_cards(&bytes, &m).err().map(|e| format!("warning: {e}; roemer run stops there")));
        let need = plan.processor_bytes(&m, periodic::state_bytes(rf.grid.points, COSMO_FIELDS));
        lines.extend(processors(&need, &m, " for the state (what the observers work out takes more)"));
        lines.extend(planner::check_processors(&need, &m).err().map(|e| format!("warning: {e}")));
        return Ok(with_warning(lines, cards, present));
    }
    if let Some(run) = star_physics(rf) {
        let m = numbers_for_check(cards, asked, own, Z4C_FIELDS, |here| super::measure::here(here, Z4C_FIELDS, &star::z4c_source(), &equations(rf)))?;
        lines.extend(m.describe());
        let options = Options { block_points: cards.block_points, ..Options::default() };
        for (when, boxes) in registry.box_layouts(rf)? {
            let star::Shares { blocks, cards: bytes, processors: need } = star::shares(&boxes_at(&boxes, JoinOrder::Four), run, &options, &m)?;
            let each: Vec<String> = bytes.iter().map(|&b| size(b)).collect();
            lines.push(format!("on {asked} card{} {when}: {blocks}; memory (on each card): {}", if asked == 1 { "" } else { "s" }, each.join(" + ")));
            lines.extend(planner::check_cards(&bytes, &m).err().map(|e| format!("warning: {when}: {e}; roemer run stops there")));
            lines.extend(processors(&need, &m, " for the state"));
            lines.extend(planner::check_processors(&need, &m).err().map(|e| format!("warning: {when}: {e}")));
        }
        return Ok(with_warning(lines, cards, present));
    }
    let nf = super::room::fields(rf, registry)?;
    let matter = registry.matter_of(rf)?;
    // (the kernel the run will use)
    let z4c = matter.as_deref().map_or_else(|| Ok(crate::default_z4c_source()), crate::model_source)?;
    let m = numbers_for_check(cards, asked, own, nf, |here| super::measure::here(here, nf, &z4c, &equations(rf)))?;
    lines.extend(m.describe());
    let options = Options { block_points: cards.block_points, ..Options::default() };
    for (when, boxes) in registry.box_layouts(rf)? {
        let boxes = boxes_of(&boxes, rf);
        let (plan, warning) = match planner::plan(&boxes, &options, &m, fall_off(rf)) {
            Ok(p) => (p, None),
            Err(e) => {
                let levels = planner::quickest(&boxes, &options, &m);
                let bytes = memory::quick_bytes(&levels, nf, fall_off(rf), asked);
                (planner::Plan { levels, bytes, too_small: None }, Some(e))
            }
        };
        let each: Vec<String> = plan.bytes.iter().map(|&b| size(b)).collect();
        lines.push(format!("on {asked} card{} {when}: {}; memory (on each card): {}", if asked == 1 { "" } else { "s" }, describe_blocks(plan.levels.iter().map(|p| &p.spots[..]), asked), each.join(" + ")));
        match warning {
            Some(e) => lines.push(format!("warning: {when}: {e}; roemer run stops there")),
            None => {
                let need = planner::processor_bytes(&plan, &m, super::room::first_needs(&boxes, &plan, nf));
                lines.extend(processors(&need, &m, ""));
                lines.extend(planner::describe(&plan, &m, &need));
                lines.extend(planner::check_processors(&need, &m).err().map(|e| format!("warning: {e}")));
            }
        }
    }
    Ok(with_warning(lines, cards, present))
}

/// The line on what the processors of two computers `need`; `what`: which part of it on the first.
fn processors(need: &[u64], m: &Machine, what: &str) -> Option<String> {
    let [first, second] = need[..] else { return None };
    let free = if m.free_ram(1).is_some() { "" } else { ", which is not asked what it has free" };
    Some(format!("memory of the processors: {} on this computer{what}; {} on the other one, for the cable's buffers and the lists of what travels{free}", size(first), size(second)))
}

/// `lines`, and a warning if this machine has fewer cards than asked for.
fn with_warning(mut lines: Vec<String>, cards: &Cards, present: usize) -> Vec<String> {
    lines.extend(cards.numbers(present).err().map(|e| format!("warning: {e}; roemer run stops on this file here")));
    lines
}
