//! How a run's levels are cut and shared: the quickest plan by the model ([`super::model`]) that fits every card's memory, and
//! what limits it. A level may stay on one card, or on the cards of one computer, where sending costs more than it saves.
//! With what is measured or given ([`Machine`]) this decides the time a run takes, never a value.

use super::cuts::Cuts;
use super::layout::{BoxAt, LevelPlan, Options};
use super::machine::{computer, Machine};
use super::model::{Among, StageTime};
use super::{align, link, memory, run::size};

/// Blocks are cut smaller, for cards with little memory, down to about this many points.
const LEAST_BLOCK: usize = 16 * 16 * 16;
/// Of a card's free memory: the driver rounds every array up and takes some itself.
const USABLE: f64 = 0.97;

/// A card gets no part of a run only if every plan found that gives all cards a part takes more than this share longer.
const MARGIN: f64 = 0.1;

/// The levels of a run in blocks, and what each card holds.
#[derive(Clone, Debug)]
pub struct Plan {
    pub levels: Vec<LevelPlan>,
    pub bytes: Vec<u64>,
    /// A card whose memory was too small for the quickest plan.
    pub too_small: Option<usize>,
}

/// Seconds of a coarse step spent on one level: its stages, and what passes between it and its parent.
pub type LevelTime = StageTime;

/// The predicted seconds of one step of the coarsest level, level by level.
pub fn step(levels: &[LevelPlan], m: &Machine) -> Vec<LevelTime> {
    align::step(levels, m)
}

/// The predicted seconds of one step of the coarsest level.
pub fn step_time(levels: &[LevelPlan], m: &Machine) -> f64 {
    step(levels, m).iter().map(StageTime::all).sum()
}

/// Whether every card has a block on some level.
fn uses_all(levels: &[LevelPlan], m: &Machine) -> bool {
    (0..m.cards.len()).all(|c| levels.iter().flat_map(|l| &l.spots).any(|s| s.card == c))
}

/// Plans with their times, the one to take first: the quickest, or the quickest with a part for every card if it is within [`MARGIN`].
/// The others follow by their time.
fn ordered<T>(mut plans: Vec<(f64, T)>, uses_all: impl Fn(&T) -> bool) -> Vec<(f64, T)> {
    plans.sort_by(|a, b| a.0.total_cmp(&b.0));
    if let Some(i) = plans.iter().position(|p| uses_all(&p.1)).filter(|&i| plans[i].0 <= (1.0 + MARGIN) * plans[0].0) {
        plans[..=i].rotate_right(1);
    }
    plans
}

/// Plans of these boxes and their times, in the order of [`ordered`], whether they fit or not. With `block_points` there is one: that
/// size, on all cards.
fn candidates(boxes: &[Vec<BoxAt>], options: &Options, m: &Machine) -> Vec<(f64, Vec<LevelPlan>)> {
    let all = Among::all(m);
    if options.block_points.is_some() || m.cards.len() == 1 {
        let levels: Vec<LevelPlan> = boxes.iter().enumerate().map(|(l, b)| LevelPlan::among(b.clone(), l > 0, options, &all)).collect();
        return vec![(step_time(&levels, m), levels)];
    }
    // all levels together on all cards, on those of each computer, and on each card alone
    let shares = |of: &dyn Fn(usize) -> bool| all.weights.iter().enumerate().map(|(c, w)| if of(c) { *w } else { 0.0 }).collect::<Vec<_>>();
    // (the search for the first drops chains early and may miss the second, every level on all cards)
    let mut plans = vec![align::plan(boxes, options, m, &all.weights, false), align::plan(boxes, options, m, &all.weights, true)];
    if m.has_two_computers() {
        let groups = (0..2).map(|i| shares(&|c| m.cards[c].computer == i)).filter(|w| w.iter().filter(|w| **w > 0.0).count() > 1);
        plans.extend(groups.map(|w| align::plan(boxes, options, m, &w, false)));
    }
    plans.extend((0..m.cards.len()).map(|k| align::plan(boxes, options, m, &shares(&|c| c == k), false)));
    if !uses_all(&plans[0], m) {
        // one level on all cards, though it would be quicker on fewer
        let some = plans[0].clone();
        plans.extend(boxes.iter().enumerate().filter_map(|(l, b)| {
            let mut p = some.clone();
            p[l] = super::model::quickest(b, l > 0, options, &all, true)?;
            Some(p)
        }));
    }
    ordered(plans.into_iter().map(|p| (step_time(&p, m), p)).collect(), |p| uses_all(p, m))
}

/// The plan to take for these boxes, whether it fits or not.
pub fn quickest(boxes: &[Vec<BoxAt>], options: &Options, m: &Machine) -> Vec<LevelPlan> {
    candidates(boxes, options, m).swap_remove(0).1
}

/// The quickest plan that fits every card; `newrad`: the outer boundary has fall-off weights. An error says which card is too
/// small and what it would need.
pub fn plan(boxes: &[Vec<BoxAt>], options: &Options, m: &Machine, newrad: bool) -> Result<Plan, String> {
    let cards = m.cards.len();
    let room = |c: usize| USABLE * m.free(c);
    // the card with least room for what it would hold, if it has too little
    let worst = |held: &[u64]| (0..held.len()).filter(|&c| held[c] as f64 > room(c)).max_by(|&a, &b| (held[a] as f64 / room(a)).total_cmp(&(held[b] as f64 / room(b))));
    // what the cards hold, and the worst of them
    let holds = |levels: &[LevelPlan]| {
        let held = memory::quick_bytes(levels, m.fields, newrad, cards);
        let c = worst(&held);
        (held, c)
    };
    let mut too_small = None;
    // the plan that lacks least: its card, that card's bytes, and the sum
    let mut nearest: Option<(f64, usize, u64, u64)> = None;
    let mut lacks = |held: &[u64], c: usize| {
        let ratio = held[c] as f64 / room(c);
        if nearest.is_none_or(|n| ratio < n.0) {
            nearest = Some((ratio, c, held[c], held.iter().sum()));
        }
    };
    // plans that fit, and their times
    let mut fit: Vec<(f64, Plan)> = Vec::new();
    for (time, levels) in candidates(boxes, options, m) {
        let (held, c) = holds(&levels);
        let Some(c) = c else {
            fit.push((time, Plan { levels, bytes: held, too_small }));
            break;
        };
        too_small.get_or_insert(c);
        lacks(&held, c);
    }
    if too_small.is_none() {
        return Ok(fit.swap_remove(0).1);
    }
    if cannot_fit(boxes, m, newrad) {
        let (_, c, held, sum) = nearest.expect("a plan");
        return Err(too_little(m, c, held, sum));
    }
    // smaller shares for the cards that are too small, in ever smaller blocks, until that has worked twice
    let mut largest = boxes.iter().flatten().map(|b| b.n.pow(3)).max().unwrap_or(1);
    let mut found = 0;
    // (level by level, where that helps most)
    let shared = |l: usize, weights: &[f64]| LevelPlan::among(boxes[l].clone(), l > 0, options, &Among { weights: weights.to_vec(), ..Among::all(m) });
    // (all levels together)
    let mut shares = m.speeds();
    for k in 0..if cards > 1 && options.block_points.is_none() { 24 } else { 0 } {
        let levels = align::plan(boxes, options, m, &shares, k % 2 == 1);
        let (held, c) = holds(&levels);
        let Some(c) = c else {
            fit.push((step_time(&levels, m), Plan { levels, bytes: held, too_small }));
            found += 1;
            break;
        };
        lacks(&held, c);
        if k % 2 == 1 {
            shares[c] *= (room(c) / held[c] as f64).min(0.97);
        }
    }
    let rooms: Vec<u64> = (0..cards).map(|c| room(c) as u64).collect();
    if cards > 1 && let Some(levels) = memory::fitting(boxes.len(), shared, &m.speeds(), &rooms, m.fields, newrad) {
        let bytes = holds(&levels).0;
        fit.push((step_time(&levels, m), Plan { levels, bytes, too_small }));
        found += 1;
    }
    while cards > 1 && found < 2 {
        let mut among = Among { largest, ..Among::all(m) };
        for _ in 0..8 {
            let levels: Vec<LevelPlan> = boxes.iter().enumerate().map(|(l, b)| LevelPlan::among(b.clone(), l > 0, options, &among)).collect();
            let (held, c) = holds(&levels);
            let Some(c) = c else {
                fit.push((step_time(&levels, m), Plan { levels, bytes: held, too_small }));
                found += 1;
                break;
            };
            lacks(&held, c);
            for (c, w) in among.weights.iter_mut().enumerate() {
                *w *= if held[c] as f64 > room(c) { 0.97 * room(c) / held[c] as f64 } else { 1.0 };
            }
        }
        if options.block_points.is_some() || largest <= LEAST_BLOCK {
            break;
        }
        largest /= 2;
    }
    if !fit.is_empty() {
        return Ok(ordered(fit, |p| uses_all(&p.levels, m)).swap_remove(0).1);
    }
    let (_, c, held, sum) = nearest.expect("a plan");
    Err(too_little(m, c, held, sum))
}

/// Bytes that a run may take of all cards together.
pub(super) fn usable(m: &Machine) -> f64 {
    (0..m.cards.len()).map(|c| USABLE * m.free(c)).sum()
}

/// Whether these boxes cannot be shared so that they fit: whole on one card they take the least bytes in all, and that is more than all
/// cards have.
pub(super) fn cannot_fit(boxes: &[Vec<BoxAt>], m: &Machine, newrad: bool) -> bool {
    let whole = |b: &Vec<BoxAt>| LevelPlan::on_cards(b.clone(), b.iter().map(|b| Cuts::in_pieces(b.n, [1; 3])).collect(), |own| vec![0; own.len()]);
    memory::quick_bytes(&boxes.iter().map(whole).collect::<Vec<_>>(), m.fields, newrad, 1)[0] as f64 > usable(m)
}

/// The error of a plan in which card `c` would hold `held` bytes, more than it has, and all cards `sum`.
fn too_little(m: &Machine, c: usize, held: u64, sum: u64) -> String {
    let cards = m.cards.len();
    let all: f64 = (0..cards).map(|c| m.free(c)).sum();
    format!(
        "not enough GPU memory on {}: {} would hold {} and has {} free ({}){}",
        computer(m.cards[c].computer), m.name(c), size(held), size(m.free(c) as u64), m.cards[c].values[0].source,
        if cards > 1 { format!("; all cards together would hold {} and have {} free", size(sum), size(all as u64)) } else { String::new() }
    )
}

/// An error if a card has too little free memory for the bytes it would hold.
pub(super) fn check_cards(held: &[u64], m: &Machine) -> Result<(), String> {
    let over = |c: usize| held[c] as f64 / (USABLE * m.free(c));
    match (0..held.len()).max_by(|&a, &b| over(a).total_cmp(&over(b))) {
        Some(c) if over(c) > 1.0 => Err(too_little(m, c, held[c], held.iter().sum())),
        _ => Ok(()),
    }
}

/// Bytes each computer's processor needs once its cards are planned: `first`: what the one with the run holds of the run; the second
/// keeps no fields, only the cable's buffers, which both have.
pub fn processor_bytes(plan: &Plan, m: &Machine, first: u64) -> Vec<u64> {
    with_buffers(|| plan.levels.iter().map(|l| super::model::halos(l, m.cards.len()).iter().flatten().sum::<usize>()).max().unwrap_or(0), m, first)
}

/// The same for a run that sends at most `borders` points at once.
pub(super) fn with_buffers(borders: impl FnOnce() -> usize, m: &Machine, first: u64) -> Vec<u64> {
    let mut all = vec![0; m.computers.len()];
    all[0] = first;
    if m.has_two_computers() {
        // the buffers both ways, and more of them if a level's borders need them all at once
        let buffers = link::most_buffered() + (8 * m.fields * borders()) as u64;
        all.iter_mut().for_each(|b| *b += buffers);
    }
    all
}

/// An error if a processor has too little free memory for `need`; where it is not known nothing is said.
pub fn check_processors(need: &[u64], m: &Machine) -> Result<(), String> {
    for (i, &need) in need.iter().enumerate() {
        if let Some(free) = m.free_ram(i).filter(|f| need as f64 > *f) {
            let source = &m.computers[i][0].as_ref().expect("known").source;
            return Err(format!("not enough processor memory on {}: the run needs {} more and {} are free ({source})", computer(i), size(need), size(free as u64)));
        }
    }
    Ok(())
}

/// A run is limited by its copies if copies at no cost would save more than this share of its time, else by its cards.
const COPIES_LIMIT: f64 = 0.1;

/// What limits a run.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Limit {
    /// A card's memory made the shares worse.
    GpuMemory(usize),
    /// The memory of a computer's processor is nearly full.
    ProcessorMemory(usize),
    GpuSpeed,
    /// Copies between the cards of one computer, or between two.
    Copies,
    Network,
}

/// `need`: [`processor_bytes`].
pub fn limit(plan: &Plan, m: &Machine, need: &[u64]) -> Limit {
    if let Some(c) = plan.too_small {
        return Limit::GpuMemory(c);
    }
    if let Some(i) = (0..need.len()).find(|&i| m.free_ram(i).is_some_and(|f| need[i] as f64 > 0.9 * f)) {
        return Limit::ProcessorMemory(i);
    }
    if copies_cost(plan, m) <= COPIES_LIMIT {
        Limit::GpuSpeed
    } else if m.has_two_computers() {
        Limit::Network
    } else {
        Limit::Copies
    }
}

/// The share of a step that copies at no cost between the cards would save, other cuts included.
fn copies_cost(plan: &Plan, m: &Machine) -> f64 {
    let at_once = m.with_instant_copies();
    let boxes: Vec<Vec<BoxAt>> = plan.levels.iter().map(|l| l.boxes.clone()).collect();
    let best = candidates(&boxes, &Options::default(), &at_once).iter().map(|p| p.0).fold(step_time(&plan.levels, &at_once), f64::min);
    1.0 - best / step_time(&plan.levels, m)
}

/// What a plan with a part for every card would cost, in words.
fn without(plan: &Plan, m: &Machine) -> String {
    let boxes: Vec<Vec<BoxAt>> = plan.levels.iter().map(|l| l.boxes.clone()).collect();
    let time = step_time(&plan.levels, m);
    match candidates(&boxes, &Options::default(), m).into_iter().filter(|p| uses_all(&p.1, m)).map(|p| p.0).reduce(f64::min) {
        Some(t) if t > time => format!("with one for every card a step would take {:.0} % longer", 100.0 * (t / time - 1.0)),
        Some(_) => "its memory leaves none".into(),
        None => "the boxes have too few blocks".into(),
    }
}

/// The plan in words: the time predicted, what limits each level and the run, and which memory is nearest its end.
pub fn describe(plan: &Plan, m: &Machine, need: &[u64]) -> Vec<String> {
    let time = step(&plan.levels, m);
    let sum = |of: fn(&StageTime) -> f64| time.iter().map(of).sum::<f64>();
    let all = sum(StageTime::all);
    let part = |of: fn(&StageTime) -> f64| format!("{:.0} %", 100.0 * sum(of) / all);
    let sent = if m.has_two_computers() { "the network" } else { "other cards" };
    let largest = |t: &StageTime| {
        let all = [(t.computing, "computing"), (t.bands, "filling bands"), (t.copying, "copies on a card"), (t.waiting, if m.has_two_computers() { "network" } else { "copies between cards" })];
        all.into_iter().fold((-1.0, ""), |a, b| if b.0 > a.0 { b } else { a }).1
    };
    let levels: Vec<String> = time.iter().enumerate().map(|(l, t)| format!("{} {}", l + 1, largest(t))).collect();
    let mut lines = vec![
        format!("a step of the coarsest level: {:.3} s predicted (computing {}, bands {}, copies on a card {}, waiting for {sent} {}); such predictions were checked in vacuum only: on single cards within 13 % of the measured steps, on two computers up to 26 % too short", all, part(|t| t.computing), part(|t| t.bands), part(|t| t.copying), part(|t| t.waiting)),
        format!("most of the time by level: {}", levels.join(", ")),
    ];
    let busy = |c: usize| plan.levels.iter().flat_map(|l| &l.spots).any(|s| s.card == c);
    let idle: Vec<String> = (0..m.cards.len()).filter(|&c| !busy(c)).map(|c| m.name(c)).collect();
    let why = if idle.is_empty() { String::new() } else { format!("; no part for {}: {}", idle.join(", "), without(plan, m)) };
    lines.push(match limit(plan, m, need) {
        Limit::GpuMemory(c) => format!("limited by GPU memory: {} is too small for its part of the quickest plan{why}", m.name(c)),
        Limit::ProcessorMemory(i) => format!("limited by processor memory: {} needs {} of {} free{why}", computer(i), size(need[i]), size(m.free_ram(i).unwrap_or(0.0) as u64)),
        Limit::GpuSpeed => format!("limited by GPU speed{why}"),
        Limit::Network => format!("limited by the network: without its delay and cost a step would take {:.0} % less{why}", 100.0 * copies_cost(plan, m)),
        Limit::Copies => format!("limited by the copies between cards: at no cost they would save {:.0} % of a step{why}", 100.0 * copies_cost(plan, m)),
    });
    // the memory nearest its end
    let cards = (0..m.cards.len()).map(|c| (plan.bytes[c] as f64 / m.free(c), format!("{}: {} of {} free", m.name(c), size(plan.bytes[c]), size(m.free(c) as u64))));
    let processors = need.iter().enumerate().filter_map(|(i, &n)| m.free_ram(i).map(|f| (n as f64 / f, format!("the processor of {}: {} of {} free", computer(i), size(n), size(f as u64)))));
    let nearest = cards.chain(processors).fold((-1.0, String::new()), |a, b| if b.0 > a.0 { b } else { a });
    lines.push(format!("memory nearest its end: {}", nearest.1));
    lines
}

/// Points of the largest block, with its halo.
pub(super) fn largest_block(levels: &[LevelPlan]) -> usize {
    levels.iter().flat_map(|l| &l.spots).map(|s| s.stored.points()).max().unwrap_or(0)
}

#[cfg(test)]
pub(super) mod tests;
