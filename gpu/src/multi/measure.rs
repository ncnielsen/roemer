//! The numbers a run on several cards is planned with, measured at its start on every computer (`plan_multi_gpu.md`, 4o): the
//! block kernels themselves on small blocks, copies by the route a border takes, and what the driver and the system say is
//! free. Cards are timed also when all have the same name: one may be shared, slowed or hot.

use super::cuts::{Brick, Cuts};
use super::here::Here;
use super::layout::{BoxAt, Interpolation, LevelPlan};
use super::link::{Kind, Link, Tag, What};
use super::machine::{Layer, Machine};
use super::route::{List, Slots};
use super::stage::Flat;
use super::tree::{launch_band, FromParent};
use super::{err, Card};
use numerical_relativity::run::machine::{self as set, Between, Machine as Set};
use std::time::Instant;

const EMULATED: bool = cfg!(all(feature = "emulate", not(feature = "hip")));
/// Seconds for all cards of a computer together, compiling not counted.
const BUDGET: f64 = if EMULATED { 0.1 } else { 3.0 };
/// Points per side of the blocks whose stage is timed, the largest if [`MOST_BYTES`] allow.
const SIDES: [usize; 3] = if EMULATED { [8, 12, 16] } else { [16, 32, 64] };
/// Of a card's memory, at most, freed again.
const MOST_BYTES: usize = 190_000_000;
/// Values in a message whose bandwidth is measured (8 MB), and rounds of a small one and of a large one.
const LARGE: usize = if EMULATED { 1 << 14 } else { 1 << 20 };
const ROUNDS: [usize; 2] = [20, 5];
const WHAT: &str = "the timing of the cards";

/// Seconds of one `f`: the quickest of at least three batches, for about `budget` seconds.
fn quickest(card: &Card, budget: f64, mut f: impl FnMut() -> Result<(), String>) -> Result<f64, String> {
    let mut batch = |calls: usize| -> Result<f64, String> {
        let start = Instant::now();
        (0..calls).try_for_each(|_| f())?;
        card.synchronize()?;
        Ok(start.elapsed().as_secs_f64() / calls as f64)
    };
    // long enough batches that waiting for the card does not count
    card.synchronize()?;
    let start = Instant::now();
    let calls = (0.002f64.min(budget / 5.0) / batch(1)?.max(1e-7)).ceil().clamp(1.0, 500.0) as usize;
    let mut best = f64::INFINITY;
    let mut done = 0;
    while done < 3 || start.elapsed().as_secs_f64() < budget {
        best = best.min(batch(calls)?);
        done += 1;
    }
    Ok(best)
}

/// Seconds per launch and per point of a line through (points, seconds), each time as important in proportion.
pub(super) fn line(times: &[(f64, f64)]) -> Result<(f64, f64), String> {
    let (mut w, mut wx, mut wxx, mut wt, mut wxt) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for &(x, t) in times {
        let k = 1.0 / (t * t);
        (w, wx, wxx, wt, wxt) = (w + k, wx + k * x, wxx + k * x * x, wt + k * t, wxt + k * x * t);
    }
    let point = (w * wxt - wx * wt) / (w * wxx - wx * wx);
    let launch = (wt - point * wx) / w;
    // (a launch costs nothing measurable: the line through 0)
    let (launch, point) = if launch < 0.0 { (0.0, wxt / wxx) } else { (launch, point) };
    if point > 0.0 && point.is_finite() { Ok((launch, point)) } else { Err(format!("the timing of a card makes no sense: {times:?} (points, seconds)")) }
}

/// Points per side of the largest timed block with `nf` fields.
fn largest_side(nf: usize) -> usize {
    (SIDES[0]..=SIDES[2]).rev().step_by(4).find(|&s| Flat::bytes(nf, s) <= MOST_BYTES).unwrap_or(SIDES[0])
}

/// Microseconds per launch, nanoseconds per point and stage, per halo point, per band point.
fn speed(card: &Card, nf: usize, budget: f64) -> Result<[f64; 4], String> {
    let mut times = Vec::new();
    // the largest first: an idle card needs a moment to reach its clock
    for side in [largest_side(nf), SIDES[1], SIDES[0]] {
        let mut flat = Flat::new(card, nf, side)?;
        if times.is_empty() {
            quickest(card, 0.2 * budget, || flat.launch(card, 128))?;
        }
        times.push((side.pow(3) as f64, quickest(card, 0.15 * budget, || flat.launch(card, 128))?));
        card.synchronize()?;
    }
    let (launch, point) = line(&times)?;
    let halo = layer(card, nf, 0.1 * budget)?;
    let band = band(card, nf, 0.15 * budget)?;
    Ok([1e6 * launch, 1e9 * point, 1e9 * halo, 1e9 * band])
}

/// Seconds per point to pack and unpack a layer of 3 × 64² points.
fn layer(card: &Card, nf: usize, budget: f64) -> Result<f64, String> {
    let side = SIDES[2];
    let stored = Brick { lo: [0; 3], hi: [9, side, side] };
    let layer = Brick { lo: [3, 0, 0], hi: [6, side, side] };
    let slots = Slots { at: layer.iter().map(|i| stored.index(i) as i32).collect(), slot: (0..layer.points() as i32).collect() };
    let list = List::new(card, &slots, WHAT)?.ok_or("an empty layer")?;
    let len = nf * stored.points();
    let (mut block, mut mail) = (card.zeros(len, WHAT)?, card.zeros(nf * layer.points(), WHAT)?);
    let seconds = quickest(card, budget, || {
        list.launch(&card.gpu, &card.pack, &mut mail.as_view_mut(), &block.as_view(), len, nf)?;
        list.launch(&card.gpu, &card.unpack, &mut block.as_view_mut(), &mail.as_view(), len, nf)
    })?;
    card.synchronize()?;
    Ok(seconds / layer.points() as f64)
}

/// Seconds per point to fill the band of a block of 65³ points, a whole box, from its parent.
fn band(card: &Card, nf: usize, budget: f64) -> Result<f64, String> {
    let n = SIDES[2] + 1;
    let whole = |n: usize, h: f64| {
        let bx = BoxAt { n, h, origin: [0.0; 3], parent: 0 };
        LevelPlan::on_cards(vec![bx], vec![Cuts::in_pieces(n, [1; 3])], |b| vec![0; b.len()])
    };
    let (up, level) = (whole(SIDES[2] / 2 + 17, 0.5), whole(n, 0.25));
    let (interior, spot) = (level.boxes[0].interior(), level.spots[0]);
    let ip = Interpolation::new(&level, &up, &spot, false, |i| !interior.contains(i))?.ok_or("a box without a band")?;
    let from = FromParent::new(card, &ip, WHAT)?;
    let patch = || card.zeros(nf * ip.patch.points(), WHAT);
    let (old, new, older) = (patch()?, patch()?, patch()?);
    let mut u = card.zeros(nf * spot.stored.points(), WHAT)?;
    let seconds = quickest(card, budget, || launch_band(card, &mut u.as_view_mut(), [&old, &new, &older], &from, true, 0.5, nf, n, &spot.stored))?;
    card.synchronize()?;
    Ok(seconds / from.points as f64)
}

/// Microseconds of delay and GB/s each way between two cards of this computer, as [`super::route::Mail`] copies.
fn copies(a: &Card, b: &Card) -> Result<[f64; 2], String> {
    let made = |c: &Card| Ok::<_, String>((c.zeros(LARGE, WHAT)?, c.zeros(LARGE, WHAT)?));
    let ((out_a, mut in_a), (out_b, mut in_b)) = (made(a)?, made(b)?);
    a.synchronize()?;
    b.synchronize()?;
    let mut best = [f64::INFINITY; 2];
    for ((best, values), rounds) in best.iter_mut().zip([1, LARGE]).zip(ROUNDS) {
        for _ in 0..=rounds {
            let start = Instant::now();
            b.copies.memcpy_dtod(&out_a.slice(0..values), &mut in_b.slice_mut(0..values)).map_err(err)?;
            a.copies.memcpy_dtod(&out_b.slice(0..values), &mut in_a.slice_mut(0..values)).map_err(err)?;
            a.synchronize()?;
            b.synchronize()?;
            *best = best.min(start.elapsed().as_secs_f64());
        }
    }
    Ok(numbers_of(best))
}

/// Delay and bandwidth from the seconds of one value and of [`LARGE`] both ways at once.
fn numbers_of([small, large]: [f64; 2]) -> [f64; 2] {
    [1e6 * small, 8e-9 * LARGE as f64 / (large - small).max(1e-9)]
}

/// The same between the first card of this computer and the other's; both computers call this at the same time.
fn cable(link: &Link, card: &Card) -> Result<[f64; 2], String> {
    let (out, mut into) = (card.zeros(LARGE, WHAT)?, card.zeros(LARGE, WHAT)?);
    card.synchronize()?;
    let mut best = [f64::INFINITY; 2];
    for (k, values) in [1, LARGE].into_iter().enumerate() {
        // (in the first round either may still wait for the other)
        for round in 0..=ROUNDS[k] {
            let start = Instant::now();
            let tag = Tag::new(What::Timing, 0, k);
            link.send(tag, &card.copies, &out.slice(0..values))?;
            link.receive(tag, &card.copies, &mut into.slice_mut(0..values))?;
            card.copies.synchronize().map_err(err)?;
            if round > 0 {
                best[k] = best[k].min(start.elapsed().as_secs_f64());
            }
        }
    }
    Ok(numbers_of(best))
}

/// The memory a processor has free, in GB (Linux: `MemAvailable`; None elsewhere).
fn free_processor_memory_gb() -> Option<f64> {
    let text = std::fs::read_to_string("/proc/meminfo").ok()?;
    let kb: f64 = text.lines().find(|l| l.starts_with("MemAvailable:"))?.split_whitespace().nth(1)?.parse().ok()?;
    Some(kb * 1024.0 / 1e9)
}

/// The processor's cores (Linux; None elsewhere).
fn cores() -> Option<f64> {
    let text = std::fs::read_to_string("/proc/cpuinfo").ok()?;
    let of = |block: &str, key: &str| block.lines().find(|l| l.starts_with(key)).and_then(|l| l.split(':').nth(1)).map(|v| v.trim().to_string());
    let all: std::collections::HashSet<_> = text.split("\n\n").filter_map(|b| Some((of(b, "physical id")?, of(b, "core id")?))).collect();
    (!all.is_empty()).then_some(all.len() as f64)
}

/// What this computer has: free memory, cores, threads; with `timed` also the speed of its cards and of the copies between them,
/// for `nf` fields.
fn this_computer(cards: &Here<Card>, nf: usize, timed: bool) -> Result<Set, String> {
    let mut found = Set { computers: vec![[free_processor_memory_gb(), cores(), Some(rayon::current_num_threads() as f64)]], ..Set::default() };
    let all: Vec<&Card> = cards.iter().collect();
    for card in &all {
        let free = card.gpu.ctx.mem_get_info().map_err(err)?.0 as f64 / 1e9;
        found.cards.push(set::Card { computer: 0, name: Some(card.name.clone()), values: [Some(free), None, None, None, None] });
    }
    if timed {
        for (card, found) in all.iter().zip(&mut found.cards) {
            for (v, s) in found.values[1..].iter_mut().zip(speed(card, nf, BUDGET / all.len() as f64)?) {
                *v = Some(s);
            }
        }
        for (a, one) in all.iter().enumerate() {
            for (b, other) in all.iter().enumerate().skip(a + 1) {
                found.links.push((Between::Two(a, b), copies(one, other)?.map(Some)));
            }
        }
    }
    Ok(found)
}

/// Put what the other computer found behind what this one did.
fn join(own: &mut Set, theirs: Set) {
    let first = own.cards.len();
    own.computers.extend(theirs.computers);
    own.cards.extend(theirs.cards.into_iter().map(|c| set::Card { computer: 1, ..c }));
    own.links.extend(theirs.links.into_iter().map(|(b, v)| (if let Between::Two(a, b) = b { Between::Two(a + first, b + first) } else { b }, v)));
}

/// The run's numbers on the computer with the run: what is `given`, and the rest measured here and, over `link`, by the other
/// computer. `names`: of every card of the run, first those of this one. If all that takes time is given nothing is timed.
pub(super) fn machine(cards: &Here<Card>, names: &[(usize, String)], nf: usize, given: Option<Layer>, link: Option<&Link>) -> Result<Machine, String> {
    let own = cards.numbers().len();
    let names: Vec<(usize, String)> = names.iter().enumerate().map(|(c, n)| ((c >= own) as usize, n.1.clone())).collect();
    let layers = |found: Set| given.iter().cloned().chain([Layer::new("measured", found)]).collect::<Vec<_>>();
    // would the memory alone do?
    let memory = Set { cards: vec![set::Card { values: [Some(1.0), None, None, None, None], ..Default::default() }; names.len()], ..Set::default() };
    let timed = Machine::complete(nf, &names, &layers(memory)).is_err();
    if let Some(link) = link {
        link.say(Kind::Command, vec![timed as u8])?;
    }
    let mut found = this_computer(cards, nf, timed)?;
    if let Some(link) = link {
        let theirs = String::from_utf8_lossy(&link.hear(Kind::Answer, false)?).into_owned();
        join(&mut found, Set::from_text(&theirs, "the other computer's numbers")?);
        if timed {
            found.links.push((Between::Computers, cable(link, cards.iter().next().ok_or("no card")?)?.map(Some)));
        }
    }
    Machine::complete(nf, &names, &layers(found))
}

/// The second computer's side of [`machine`].
pub(super) fn answer(link: &Link, cards: &Here<Card>, nf: usize) -> Result<(), String> {
    let timed = link.hear(Kind::Command, false)? != [0];
    link.say(Kind::Answer, this_computer(cards, nf, timed)?.to_text().into_bytes())?;
    if timed {
        cable(link, cards.iter().next().ok_or("no card")?)?;
    }
    Ok(())
}

/// The numbers of these cards of this computer, for `roemer check`.
pub(super) fn here(cards: Vec<crate::Gpu>, nf: usize) -> Result<Set, String> {
    let cards = super::BlockedTree::ready(cards, &crate::default_z4c_source(), 0)?;
    this_computer(&cards, nf, true)
}
