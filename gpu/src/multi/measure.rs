//! The numbers a run on several cards is planned with, measured at its start on every computer (`plan_multi_gpu.md`, 4o): the
//! block kernels themselves on small blocks, copies by the route a border takes, and what the driver and the system say is
//! free. Cards are timed also when all have the same name: one may be shared, slowed or hot.

use super::cuts::{Brick, Cuts, MIN_POINTS};
use super::here::Here;
use super::layout::{BoxAt, Interpolation, LevelPlan};
use super::link::{Kind, Link, Tag, What};
use super::machine::{Layer, Machine};
use super::outer::groups;
use super::route::{List, Major, Slots};
use super::stage::{Equations, Sample};
use super::tree::{launch_band, FromParent};
use super::{err, periodic, Card};
use roemer_core::run::machine::{self as set, Between, Machine as Set};
use std::time::Instant;

const EMULATED: bool = cfg!(all(feature = "emulate", not(feature = "hip")));
/// Seconds for all cards of a computer together, compiling not counted.
const BUDGET: f64 = if EMULATED { 0.1 } else { 3.0 };
/// Points per side of the block whose stage gives the time per point, if [`MOST_BYTES`] allow: all of a card's processors are busy.
const LARGE_SIDE: usize = if EMULATED { 16 } else { 64 };
/// Those of small ones, one round of all of them: the cost of a launch, which jumps with the size where another turn of the card's
/// processors is needed, is what they take longer on average.
const SMALL_SIDES: &[usize] = if EMULATED { &[6, 8, 10, 12] } else { &[24, 27, 30, 33, 36, 39] };
/// Of a card's memory, at most, freed again.
const MOST_BYTES: usize = 190_000_000;
/// Values in a message whose bandwidth is measured (8 MB), and rounds of a small one and of a large one.
const LARGE: usize = if EMULATED { 1 << 14 } else { 1 << 20 };
const ROUNDS: [usize; 2] = [20, 5];
const WHAT: &str = "the timing of the cards";

/// Everything on a card is timed in so many passes over all of it: what disturbs a moment does not meet every timing of a thing.
const PASSES: usize = 3;
/// The middle timing may take so many times the smallest; else the card is taken to be shared with other work.
pub(super) const TRUSTED: f64 = 1.25;

/// Several timings of one thing, in seconds.
#[derive(Clone, Debug, Default)]
pub(super) struct Timings(pub Vec<f64>);

impl Timings {
    /// What counts: other work only adds time.
    pub fn smallest(&self) -> f64 {
        self.0.iter().copied().fold(f64::INFINITY, f64::min)
    }

    /// The middle one over the smallest. Near 1 at least half of them are like the smallest, so that it is no lucky one.
    pub fn scatter(&self) -> f64 {
        let mut all = self.0.clone();
        all.sort_by(f64::total_cmp);
        all.get(all.len() / 2).map_or(f64::INFINITY, |middle| middle / all[0])
    }
}

/// The timings of a card: a stage of a large block and its points; a round of small ones, their number and points; a stage of a whole
/// box and the points of its groups of threads ([`groups`]; none for a periodic box, which has no outer boundary); a border's and a band's seconds per point.
#[derive(Clone, Debug, Default)]
pub(super) struct CardTimings {
    pub large: (f64, Timings),
    pub small: ([f64; 2], Timings),
    pub whole: Option<([f64; 2], Timings)>,
    pub border: Timings,
    pub band: Timings,
}

impl CardTimings {
    pub fn scatter(&self) -> f64 {
        [&self.large.1, &self.small.1, &self.border, &self.band].into_iter().chain(self.whole.as_ref().map(|w| &w.1)).map(Timings::scatter).fold(1.0, f64::max)
    }

    /// Microseconds per launch; nanoseconds per point and stage, per border point, per band point, and more per point at the outer
    /// boundary.
    pub fn numbers(&self) -> Result<[f64; 5], String> {
        let point = self.large.1.smallest() / self.large.0;
        if !(point > 0.0 && point.is_finite()) {
            return Err(format!("the timing of a card makes no sense: {self:?}"));
        }
        let [launches, points] = self.small.0;
        // (not measurable: nothing)
        let launch = ((self.small.1.smallest() - point * points) / launches).max(0.0);
        let more = self.whole.as_ref().map_or(0.0, |([inner, outer], whole)| ((whole.smallest() - launch - point * inner) / outer).max(0.0));
        Ok([1e6 * launch, 1e9 * point, 1e9 * self.border.smallest(), 1e9 * self.band.smallest(), 1e9 * more])
    }
}

/// Whose stages are timed.
pub(super) enum Work<'a> {
    /// The Z4c kernels of boxes in blocks, with these equations. (Stars too: their fluid is not in it.)
    Tree(Equations),
    /// A periodic box, whose stage has the fluid and its primitives; the kernels of every card.
    Universe(&'a [periodic::Kernels], periodic::Timed),
}

/// A block whose stages are timed.
enum Timed<'a> {
    Tree(Sample),
    Universe(periodic::Sample<'a>),
}

impl<'a> Work<'a> {
    /// Bytes on the card of a block of `side` points per side.
    fn bytes(&self, nf: usize, side: usize) -> usize {
        match self {
            Work::Tree(_) => Sample::bytes(nf, side),
            Work::Universe(..) => periodic::Sample::bytes(nf, side),
        }
    }

    /// A block of `side` points per side on `card`, the `c`-th of this computer.
    fn block(&self, card: &Card, c: usize, nf: usize, side: usize) -> Result<Timed<'a>, String> {
        Ok(match self {
            Work::Tree(e) => Timed::Tree(Sample::new(card, e, nf, side)?),
            Work::Universe(kernels, timed) => Timed::Universe(periodic::Sample::new(card, &kernels[c], *timed, nf, side)?),
        })
    }
}

impl Timed<'_> {
    /// One stage of `side` points per side, or of the whole block.
    fn launch(&mut self, card: &Card, side: Option<usize>) -> Result<(), String> {
        match (self, side) {
            (Timed::Tree(s), None) => s.launch(card, 128),
            (Timed::Tree(s), Some(side)) => s.launch_part(card, 128, side),
            (Timed::Universe(s), side) => s.launch(card, side),
        }
    }
}

/// Add the seconds of one `f` to `all`: of at least three batches, for about `budget` seconds.
fn time(card: &Card, budget: f64, all: &mut Timings, mut f: impl FnMut() -> Result<(), String>) -> Result<(), String> {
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
    let mut done = 0;
    while done < 3 || start.elapsed().as_secs_f64() < budget {
        all.0.push(batch(calls)?);
        done += 1;
    }
    Ok(())
}

/// The largest side from `most` down with at most [`MOST_BYTES`].
fn largest(most: usize, bytes: impl Fn(usize) -> usize) -> usize {
    (SMALL_SIDES[SMALL_SIDES.len() - 1]..=most).rev().step_by(4).find(|&s| bytes(s) <= MOST_BYTES).unwrap_or(SMALL_SIDES[SMALL_SIDES.len() - 1])
}

/// Time `card`, the `c`-th of this computer, with `nf` fields per point.
fn speed(card: &Card, c: usize, nf: usize, work: &Work, budget: f64) -> Result<CardTimings, String> {
    let (side, n) = (largest(LARGE_SIDE, |s| work.bytes(nf, s)), largest(LARGE_SIDE + 1, |n| Sample::bytes_of_box(nf, n)));
    let cube = |s: usize| s.pow(3) as f64;
    let mut found = CardTimings::default();
    found.large.0 = cube(side);
    found.small.0 = [SMALL_SIDES.len() as f64, SMALL_SIDES.iter().map(|s| cube(*s)).sum()];
    found.whole = matches!(work, Work::Tree(_)).then(|| (groups(&Brick { lo: [0; 3], hi: [n; 3] }, n), Timings::default()));
    let share = budget / PASSES as f64;
    for pass in 0..PASSES {
        // the largest first: an idle card needs a moment to reach its clock
        let mut block = work.block(card, c, nf, side)?;
        if pass == 0 {
            time(card, 0.2 * budget, &mut Timings::default(), || block.launch(card, None))?;
        }
        time(card, 0.15 * share, &mut found.large.1, || block.launch(card, None))?;
        time(card, 0.15 * share, &mut found.small.1, || SMALL_SIDES.iter().try_for_each(|s| block.launch(card, Some(*s))))?;
        drop(block);
        card.synchronize()?;
        if let (Some((_, timings)), Work::Tree(e)) = (&mut found.whole, work) {
            let mut whole = Sample::of_box(card, e, nf, n)?;
            time(card, 0.15 * share, timings, || whole.launch(card, 128))?;
            drop(whole);
            card.synchronize()?;
        }
        layer(card, nf, 0.1 * share, &mut found.border)?;
        band(card, nf, 0.15 * share, &mut found.band)?;
        // (the driver gives back what is freed when it is waited for)
        card.synchronize()?;
    }
    Ok(found)
}

/// Run both kernels of a stage once. The driver sets their stack aside at their first launch and keeps it: after this the card's free
/// memory is what a run can have.
pub(super) fn first_launches(card: &Card, equations: &Equations, nf: usize) -> Result<(), String> {
    Sample::new(card, equations, nf, SMALL_SIDES[0])?.launch(card, 128)?;
    // (a whole box needs more points than a block, which has a halo)
    Sample::of_box(card, equations, nf, SMALL_SIDES[0].max(MIN_POINTS))?.launch(card, 128)?;
    card.synchronize()
}

/// Add timings of one thing with `points` points, in seconds per point.
fn per_point(all: &mut Timings, points: usize, f: impl FnOnce(&mut Timings) -> Result<(), String>) -> Result<(), String> {
    let mut these = Timings::default();
    f(&mut these)?;
    all.0.extend(these.0.iter().map(|t| t / points as f64));
    Ok(())
}

/// Seconds per point to pack and unpack a layer of 3 × 64² points.
fn layer(card: &Card, nf: usize, budget: f64, all: &mut Timings) -> Result<(), String> {
    let side = LARGE_SIDE;
    let stored = Brick { lo: [0; 3], hi: [9, side, side] };
    let layer = Brick { lo: [3, 0, 0], hi: [6, side, side] };
    let slots = Slots { at: layer.iter().map(|i| stored.index(i) as i32).collect(), slot: (0..layer.points() as i32).collect() };
    let list = List::new(card, &slots, WHAT)?.ok_or("an empty layer")?;
    let strides = Major::Field.strides(nf * stored.points(), nf);
    let (mut block, mut mail) = (card.zeros(nf * stored.points(), WHAT)?, card.zeros(nf * layer.points(), WHAT)?);
    per_point(all, layer.points(), |all| time(card, budget, all, || {
        list.launch(&card.gpu, &card.pack, &mut mail.as_view_mut(), &block.as_view(), strides, nf)?;
        list.launch(&card.gpu, &card.unpack, &mut block.as_view_mut(), &mail.as_view(), strides, nf)
    }))?;
    card.synchronize()
}

/// Seconds per point to fill the band of a block of 65³ points, a whole box, from its parent.
fn band(card: &Card, nf: usize, budget: f64, all: &mut Timings) -> Result<(), String> {
    let n = LARGE_SIDE + 1;
    let whole = |n: usize, h: f64| {
        let bx = BoxAt { join: Default::default(), edges: Default::default(), n, h, origin: [0.0; 3], parent: 0 };
        LevelPlan::on_cards(vec![bx], vec![Cuts::in_pieces(n, [1; 3])], |b| vec![0; b.len()])
    };
    let (up, level) = (whole(LARGE_SIDE / 2 + 17, 0.5), whole(n, 0.25));
    let (interior, spot) = (level.boxes[0].interior(), level.spots[0]);
    let ip = Interpolation::new(&level, &up, &spot, false, |i| !interior.contains(i))?.ok_or("a box without a band")?;
    let from = FromParent::new(card, &ip, WHAT)?;
    let patch = || card.zeros(nf * ip.patch.points(), WHAT);
    let (old, new, older) = (patch()?, patch()?, patch()?);
    let mut u = card.zeros(nf * spot.stored.points(), WHAT)?;
    per_point(all, from.points, |all| time(card, budget, all, || launch_band(card, &mut u.as_view_mut(), [&old, &new, &older], &from, true, 0.5, nf, n, &spot.stored)))?;
    card.synchronize()
}

/// Microseconds of delay and GB/s each way between two cards of this computer, as [`super::route::Mail`] copies.
fn copies(a: &Card, b: &Card) -> Result<([f64; 2], f64), String> {
    let made = |c: &Card| Ok::<_, String>((c.zeros(LARGE, WHAT)?, c.zeros(LARGE, WHAT)?));
    let ((out_a, mut in_a), (out_b, mut in_b)) = (made(a)?, made(b)?);
    a.synchronize()?;
    b.synchronize()?;
    let mut all: [Timings; 2] = Default::default();
    for ((all, values), rounds) in all.iter_mut().zip([1, LARGE]).zip(ROUNDS) {
        for _ in 0..=rounds {
            let start = Instant::now();
            b.copies.memcpy_dtod(&out_a.slice(0..values), &mut in_b.slice_mut(0..values)).map_err(err)?;
            a.copies.memcpy_dtod(&out_b.slice(0..values), &mut in_a.slice_mut(0..values)).map_err(err)?;
            a.synchronize()?;
            b.synchronize()?;
            all.0.push(start.elapsed().as_secs_f64());
        }
    }
    Ok(numbers_of(&all))
}

/// Delay and bandwidth from the seconds of one value and of [`LARGE`] both ways at once, and the scatter of the latter.
fn numbers_of(all: &[Timings; 2]) -> ([f64; 2], f64) {
    let [small, large] = all.each_ref().map(Timings::smallest);
    ([1e6 * small, 8e-9 * LARGE as f64 / (large - small).max(1e-9)], all[1].scatter())
}

/// The same between the first card of this computer and the other's; both computers call this at the same time.
fn cable(link: &Link, card: &Card) -> Result<([f64; 2], f64), String> {
    let (out, mut into) = (card.zeros(LARGE, WHAT)?, card.zeros(LARGE, WHAT)?);
    card.synchronize()?;
    let mut all: [Timings; 2] = Default::default();
    for (k, values) in [1, LARGE].into_iter().enumerate() {
        // (in the first round either may still wait for the other)
        for round in 0..=ROUNDS[k] {
            let start = Instant::now();
            let tag = Tag::new(What::Timing, 0, k);
            link.send(tag, &card.copies, &out.slice(0..values))?;
            link.receive(tag, &card.copies, &mut into.slice_mut(0..values))?;
            card.copies.synchronize().map_err(err)?;
            if round > 0 {
                all[k].0.push(start.elapsed().as_secs_f64());
            }
        }
    }
    Ok(numbers_of(&all))
}

/// Bytes free on a card, as its driver reports them.
pub(super) fn free_memory(gpu: &crate::Gpu) -> Result<u64, String> {
    Ok(gpu.ctx.mem_get_info().map_err(err)?.0 as u64)
}

/// The memory a processor has free, in GB (Linux: `MemAvailable`; None elsewhere).
pub(super) fn free_processor_memory_gb() -> Option<f64> {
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
pub(super) fn this_computer(cards: &Here<Card>, nf: usize, work: &Work, timed: bool) -> Result<Set, String> {
    let mut found = Set { computers: vec![[free_processor_memory_gb(), cores(), Some(rayon::current_num_threads() as f64)]], fields: Some(nf), ..Set::default() };
    let all: Vec<&Card> = cards.iter().collect();
    for (c, card) in all.iter().enumerate() {
        // (without memory even for that the plan is refused, and says what it needs)
        _ = match work {
            Work::Tree(e) => first_launches(card, e, nf),
            Work::Universe(..) => work.block(card, c, nf, SMALL_SIDES[0]).and_then(|mut b| b.launch(card, None)).and_then(|_| card.synchronize()),
        };
        let free = free_memory(&card.gpu)? as f64 / 1e9;
        found.cards.push(set::Card { computer: 0, name: Some(card.name.clone()), values: [Some(free), None, None, None, None, None], scatter: None });
    }
    if timed {
        for (c, (card, found)) in all.iter().zip(&mut found.cards).enumerate() {
            let timings = speed(card, c, nf, work, BUDGET / all.len() as f64)?;
            for (v, s) in found.values[1..].iter_mut().zip(timings.numbers()?) {
                *v = Some(s);
            }
            found.scatter = Some(timings.scatter());
        }
        for (a, one) in all.iter().enumerate() {
            for (b, other) in all.iter().enumerate().skip(a + 1) {
                let (numbers, scatter) = copies(one, other)?;
                found.links.push((Between::Two(a, b), numbers.map(Some)));
                found.link_scatter.push((Between::Two(a, b), scatter));
            }
        }
    }
    Ok(found)
}

/// Put what the other computer found behind what this one did.
pub(super) fn join(own: &mut Set, theirs: Set) {
    let first = own.cards.len();
    own.computers.extend(theirs.computers);
    own.cards.extend(theirs.cards.into_iter().map(|c| set::Card { computer: 1, ..c }));
    let behind = |b: Between| if let Between::Two(a, b) = b { Between::Two(a + first, b + first) } else { b };
    own.links.extend(theirs.links.into_iter().map(|(b, v)| (behind(b), v)));
    own.link_scatter.extend(theirs.link_scatter.into_iter().map(|(b, v)| (behind(b), v)));
}

/// What was measured, as the planner may use it, and what there is to say against it. The speeds of a card whose timings scatter by more
/// than [`TRUSTED`] are those saved for its model, if there are any, else its smallest timings all the same.
pub(super) fn judged(found: Set, nf: usize) -> (Vec<Layer>, Vec<String>) {
    let mut notes = Vec::new();
    let without = |set: &Set| Set { cards: vec![set::Card::default(); set.cards.len()], fields: set.fields, ..Set::default() };
    let (mut trusted, mut scattered, mut saved) = (found.clone(), without(&found), without(&found));
    for (c, card) in found.cards.iter().enumerate() {
        let Some(scatter) = card.scatter.filter(|s| *s > TRUSTED) else { continue };
        let name = card.name.as_deref().unwrap_or("");
        trusted.cards[c].values[1..].fill(None);
        scattered.cards[c].values[1..].copy_from_slice(&card.values[1..]);
        let model = Machine::saved_model(name, nf);
        let used = if model.is_some() { "the numbers saved for this model are used" } else { "its smallest timings are used, and its share may not suit it" };
        notes.push(format!("warning: the timings of card {c} ({name}) scatter: the middle one took {scatter:.2} times the smallest, so other work may be using this card; {used}"));
        if let Some(model) = model {
            saved.cards[c] = model;
        }
    }
    for (between, scatter) in found.link_scatter.iter().filter(|l| l.1 > TRUSTED) {
        let what = match between {
            Between::Two(a, b) => format!("the copies between cards {a} and {b}"),
            Between::Cards => "the copies between cards".into(),
            Between::Computers => "the copies over the cable".into(),
        };
        notes.push(format!("warning: the timings of {what} scatter: the middle one took {scatter:.2} times the smallest, which is used"));
    }
    (vec![Layer::new("measured", trusted), Layer::new("saved for this model", saved), Layer::new("smallest of scattered timings", scattered)], notes)
}

/// The run's numbers on the computer with the run: what is `given`, and the rest measured here and, over `link`, by the other
/// computer. `names`: of every card of the run, first those of this one. If all that takes time is given nothing is timed.
pub(super) fn machine(cards: &Here<Card>, names: &[(usize, String)], nf: usize, equations: &Equations, given: Option<Layer>, link: Option<&Link>) -> Result<Machine, String> {
    machine_of(cards, names, nf, &Work::Tree(*equations), given, link)
}

/// The same for a run whose stages are those of `work`, as [`answer`] has it from the invitation.
pub(super) fn machine_of(cards: &Here<Card>, names: &[(usize, String)], nf: usize, work: &Work, given: Option<Layer>, link: Option<&Link>) -> Result<Machine, String> {
    let own = cards.numbers().len();
    let names: Vec<(usize, String)> = names.iter().enumerate().map(|(c, n)| ((c >= own) as usize, n.1.clone())).collect();
    let layers = |found: Vec<Layer>| given.iter().cloned().chain(found).collect::<Vec<_>>();
    // would the memory alone do?
    let memory = Set { cards: vec![set::Card { values: [Some(1.0), None, None, None, None, None], ..Default::default() }; names.len()], ..Set::default() };
    let timed = Machine::complete(nf, &names, &layers(vec![Layer::new("", memory)])).is_err();
    if let Some(link) = link {
        link.say(Kind::Command, vec![timed as u8])?;
    }
    let mut found = this_computer(cards, nf, work, timed)?;
    if let Some(link) = link {
        // (it compiles the stage first, which takes long for matter with many fields)
        let theirs = String::from_utf8_lossy(&link.hear(Kind::Answer, true)?).into_owned();
        join(&mut found, Set::from_text(&theirs, "the other computer's numbers")?);
        if timed {
            let (numbers, scatter) = cable(link, cards.iter().next().ok_or("no card")?)?;
            found.links.push((Between::Computers, numbers.map(Some)));
            found.link_scatter.push((Between::Computers, scatter));
        }
    }
    let (found, notes) = judged(found, nf);
    Machine::complete(nf, &names, &layers(found)).map(|m| m.noted([Card::ways(cards), notes].concat()))
}

/// The second computer's side of [`machine`].
pub(super) fn answer(link: &Link, cards: &Here<Card>, nf: usize, work: &Work) -> Result<(), String> {
    let timed = link.hear(Kind::Command, false)? != [0];
    link.say(Kind::Answer, this_computer(cards, nf, work, timed)?.to_text().into_bytes())?;
    if timed {
        cable(link, cards.iter().next().ok_or("no card")?)?;
    }
    Ok(())
}

/// The numbers of these cards of this computer with the kernel `z4c` of `nf` fields and these equations, for `roemer check`.
pub(super) fn here(cards: Vec<crate::Gpu>, nf: usize, z4c: &str, equations: &Equations) -> Result<Set, String> {
    let cards = super::BlockedTree::ready(cards, z4c, 0)?;
    this_computer(&cards, nf, &Work::Tree(*equations), true)
}
