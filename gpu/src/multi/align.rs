//! The cuts of all levels, chosen together: a coarse block and the finer blocks over the same place on the same card as far as
//! that pays. Judged by [`model`]'s time of a coarse step: the stages of every level, and the points that go from card to card
//! between neighbouring levels ([`super::between`]), as far as computing does not hide them. It decides speed only.

use super::between::Estimate;
use super::cuts::{Cuts, HALO, MIN_POINTS};
use super::layout::{BoxAt, LevelPlan, Options};
use super::machine::Machine;
use super::model::{self, Among, StageTime, Traffic};
use crate::refine_tree::restrict_offset;
use crate::BAND;

/// Chains of cuts kept while the levels are added, from the finest to the coarsest.
const KEPT: usize = 8;
/// Cuts of a level tried with every chain, and how many of them also with their planes moved to the chain's.
const TRIED: usize = 14;
const MOVED: usize = 5;

/// How a level may be cut, with its stage's time.
#[derive(Clone)]
struct Choice {
    plan: LevelPlan,
    halos: Traffic,
    stage: StageTime,
}

/// What the choice depends on besides the boxes.
struct Judge<'a> {
    options: &'a Options,
    machine: &'a Machine,
    /// How the points are to be shared: the speeds, unless memory is short; 0: a card that gets nothing.
    shares: &'a [f64],
    /// Copies between levels that stay on their card count too (nearly the same for all cuts, and slower to work out).
    near: bool,
}

impl<'a> Judge<'a> {
    fn cards(&self) -> usize {
        self.shares.len()
    }

    /// The cards that get a share.
    fn used(&self) -> Vec<usize> {
        (0..self.cards()).filter(|&c| self.shares[c] > 0.0).collect()
    }

    fn stage(&self, halos: &Traffic, plan: &LevelPlan, refined: bool) -> StageTime {
        model::stage_with(halos, &model::travel(halos, self.machine), plan, refined, self.machine)
    }

    /// What a stage takes longer if these points travel too.
    fn longer(&self, c: &Choice, refined: bool, more: &Traffic) -> StageTime {
        let mut halos = c.halos.clone();
        halos.iter_mut().flatten().zip(more.iter().flatten()).for_each(|(a, b)| *a += b);
        self.stage(&halos, &c.plan, refined).plus(-1.0, &c.stage)
    }

    /// `plan` in pieces or not, as it is quicker or as the options say.
    fn choice(&self, mut plan: LevelPlan, refined: bool) -> Choice {
        let halos = model::halos(&plan, self.cards());
        let travel = model::travel(&halos, self.machine);
        let [whole, pieces] = [false, true].map(|in_pieces| {
            plan.in_pieces = in_pieces;
            model::stage_with(&halos, &travel, &plan, refined, self.machine)
        });
        plan.in_pieces = self.options.pieces.unwrap_or(pieces.all() <= whole.all());
        Choice { stage: if plan.in_pieces { pieces } else { whole }, plan, halos }
    }

    /// The quickest cuts of a level for itself.
    fn alone(&self, level: &[BoxAt], refined: bool) -> LevelPlan {
        LevelPlan::among(level.to_vec(), refined, self.options, &Among { weights: self.shares.to_vec(), ..Among::all(self.machine) })
    }

    /// `plan` as it is.
    fn as_is(&self, plan: &LevelPlan, refined: bool) -> Choice {
        let halos = model::halos(plan, self.cards());
        Choice { stage: self.stage(&halos, plan, refined), plan: plan.clone(), halos }
    }

    /// What the traffic between `level` and `up` adds to a step of `up` (its two half steps included); `first`: `up` is the coarsest
    /// level.
    fn between(&self, level: &Choice, up: &Choice, first: bool) -> StageTime {
        let e = Estimate::new(&level.plan, &up.plan, self.cards(), self.near);
        let some = |t: &Traffic| t.iter().flatten().any(|v| *v > 0);
        let mut time = StageTime::default();
        if some(&e.after) {
            // behind the child's first inner points
            time = time.plus(1.0, &self.longer(level, true, &e.after));
        }
        if level.plan.refills() {
            // the bands once more, and what they are filled from: behind nothing
            time.bands += level.stage.bands;
            time.waiting += model::travel(&e.after, self.machine).into_iter().fold(0.0, f64::max);
        }
        if some(&e.before) {
            // behind the parent's
            time = time.plus(1.0, &self.longer(up, !first, &e.before));
        }
        if some(&e.restricted) {
            let m = self.machine;
            let copying = |c: usize| m.halo(c) * e.restricted.iter().map(|from| from[c]).sum::<usize>() as f64;
            let travel = model::travel(&e.restricted, m).into_iter().fold(0.0, f64::max);
            let open = StageTime { waiting: travel, copying: (0..self.cards()).map(copying).fold(0.0, f64::max), ..StageTime::default() };
            // after every other step of the parents, behind their next step's inner points; one more piece in each of its stages
            time = time.plus(if first || travel == 0.0 { 1.0 } else { 0.5 }, &open);
            if !first && travel > 0.0 {
                let hidden = if up.plan.in_pieces { self.longer(up, !first, &e.restricted) } else { open };
                time = time.plus(0.5, &hidden);
                time.computing += 4.0 * self.used().into_iter().map(|c| m.launch(c)).fold(0.0, f64::max);
            }
        }
        time
    }

    /// Each level in a coarse step with these cuts, coarsest level first; what goes to and from the level above included.
    fn levels(&self, levels: &[Choice]) -> Vec<StageTime> {
        let level = |(l, c): (usize, &Choice)| {
            let stages = StageTime::default().plus(4.0 * steps(l), &c.stage);
            if l > 0 { stages.plus(steps(l - 1), &self.between(c, &levels[l - 1], l == 1)) } else { stages }
        };
        levels.iter().enumerate().map(level).collect()
    }

    fn step(&self, levels: &[Choice]) -> f64 {
        self.levels(levels).iter().map(StageTime::all).sum()
    }

    /// Nanoseconds or any other measure of an inner and of a band point: the quickest card's.
    fn costs(&self) -> [f64; 2] {
        let c = self.used().into_iter().max_by(|&a, &b| self.shares[a].total_cmp(&self.shares[b])).unwrap_or(0);
        [self.machine.point(c), self.machine.band(c)]
    }
}

/// Steps of level l in a coarse step.
fn steps(l: usize) -> f64 {
    (1u64 << l) as f64
}

/// The predicted seconds of one step of the coarsest level, level by level, what goes to and from the level above included.
pub fn step(plans: &[LevelPlan], m: &Machine) -> Vec<StageTime> {
    let judge = Judge { options: &Options::default(), machine: m, shares: &m.speeds(), near: true };
    judge.levels(&plans.iter().enumerate().map(|(l, p)| judge.as_is(p, l > 0)).collect::<Vec<_>>())
}

/// What a level's points cost to compute (`point`, `band`: each of them): a layer at index `i` of an axis.
fn layer(b: &BoxAt, refined: bool, i: usize, [point, band]: [f64; 2]) -> f64 {
    let band = band * b.band_work();
    let (n, inside) = (b.n as f64, b.n as f64 - 2.0 * BAND as f64);
    match refined {
        false => n * n * point,
        true if i < BAND || i >= b.n - BAND => n * n * band,
        true => inside * inside * point + (n * n - inside * inside) * band,
    }
}

/// Where the shares of an axis of `b` end: planes at these parts of its cost, at even points (which the coarser grid has too); a
/// piece that would be too thin is left out. `parts`: rising, within 0 and 1.
fn planes(b: &BoxAt, refined: bool, parts: &[f64], costs: [f64; 2]) -> Vec<usize> {
    let all: f64 = (0..b.n).map(|i| layer(b, refined, i, costs)).sum();
    let mut starts = vec![0];
    for part in parts {
        let (mut i, mut cost) = (0, 0.0);
        while i < b.n && cost + 0.5 * layer(b, refined, i, costs) < part * all {
            cost += layer(b, refined, i, costs);
            i += 1;
        }
        let i = i.div_ceil(2) * 2;
        if i >= starts[starts.len() - 1] + MIN_POINTS && i + MIN_POINTS <= b.n {
            starts.push(i);
        }
    }
    starts.push(b.n);
    starts
}

/// The boxes strung along axis `axis`, in order or reversed, and the string cut at the shares of the cards in the order `cards`: at
/// most one box is cut at each end of a share.
pub(super) fn string(boxes: &[BoxAt], refined: bool, axis: usize, reversed: bool, cards: &[usize], speeds: &[f64], costs: [f64; 2]) -> LevelPlan {
    let cost = |b: &BoxAt| (0..b.n).map(|i| layer(b, refined, i, costs)).sum::<f64>();
    let all: f64 = boxes.iter().map(cost).sum();
    let speed: f64 = speeds.iter().sum();
    let mut ends = Vec::new();
    cards.iter().fold(0.0, |at, &c| {
        ends.push(at + speeds[c] / speed * all);
        at + speeds[c] / speed * all
    });
    let card_at = |x: f64| cards[ends.iter().position(|e| x < *e).unwrap_or(cards.len() - 1)];
    let mut order: Vec<usize> = (0..boxes.len()).collect();
    if reversed {
        order.reverse();
    }
    let (mut made, mut at) = (vec![None; boxes.len()], 0.0);
    for i in order {
        let (b, own) = (&boxes[i], cost(&boxes[i]));
        let parts: Vec<f64> = ends.iter().map(|e| (e - at) / own).filter(|p| *p > 0.0 && *p < 1.0).collect();
        let starts = planes(b, refined, &parts, costs);
        let before = |k: usize| (0..k).map(|i| layer(b, refined, i, costs)).sum::<f64>();
        let card: Vec<usize> = starts.windows(2).map(|w| card_at(at + 0.5 * (before(w[0]) + before(w[1])))).collect();
        let mut axes = [(); 3].map(|_| vec![0, b.n]);
        axes[axis] = starts;
        made[i] = Some((Cuts::at(axes), card));
        at += own;
    }
    let (cuts, card): (Vec<_>, Vec<_>) = made.into_iter().map(|m| m.expect("every box")).unzip();
    LevelPlan::on_cards(boxes.to_vec(), cuts, |_| card.concat())
}

/// Every box in a grid of pieces, one for each card, as large as its speed: `k` pieces on each axis.
pub(super) fn grid(boxes: &[BoxAt], refined: bool, k: [usize; 3], speeds: &[f64], costs: [f64; 2]) -> LevelPlan {
    // the quickest first, so that cards of equal speed lie side by side
    let mut order: Vec<usize> = (0..speeds.len()).filter(|&c| speeds[c] > 0.0).collect();
    order.sort_by(|&a, &b| speeds[b].total_cmp(&speeds[a]));
    let all: f64 = speeds.iter().sum();
    let place = |i: usize| [i / (k[1] * k[2]), i / k[2] % k[1], i % k[2]];
    let cut = |b: &BoxAt| {
        let axis = |a: usize| {
            let slab = |s: usize| order.iter().enumerate().filter(|(i, _)| place(*i)[a] < s).map(|(_, c)| speeds[*c]).sum::<f64>() / all;
            let starts = planes(b, refined, &(1..k[a]).map(slab).collect::<Vec<_>>(), costs);
            // (thin boxes: equal pieces if they are thick enough)
            if starts.len() == k[a] + 1 { Some(starts) } else { None }
        };
        [axis(0), axis(1), axis(2)]
    };
    let cuts: Option<Vec<Cuts>> = boxes.iter().map(|b| if let [Some(x), Some(y), Some(z)] = cut(b) { Some(Cuts::at([x, y, z])) } else { None }).collect();
    match cuts {
        Some(cuts) => LevelPlan::on_cards(boxes.to_vec(), cuts, |own| order.iter().copied().cycle().take(own.len()).collect()),
        None => whole(boxes, vec![order[0]; boxes.len()]),
    }
}

pub(super) fn whole(boxes: &[BoxAt], cards: Vec<usize>) -> LevelPlan {
    LevelPlan::on_cards(boxes.to_vec(), boxes.iter().map(|b| Cuts::in_pieces(b.n, [1; 3])).collect(), |_| cards)
}

/// The orders in which cards are tried along a string.
fn orders(cards: &[usize]) -> Vec<Vec<usize>> {
    match *cards {
        [a, b, c] => [[a, b, c], [a, c, b], [b, a, c], [b, c, a], [c, a, b], [c, b, a]].map(|o| o.to_vec()).to_vec(),
        _ => vec![cards.to_vec(), cards.iter().rev().copied().collect()],
    }
}

/// Ways to cut a level, `alone` (the quickest for itself) first. `spread`: none that leaves a level to some of the cards.
fn candidates(boxes: &[BoxAt], refined: bool, alone: &LevelPlan, judge: &Judge, spread: bool) -> Vec<LevelPlan> {
    let (used, speeds, costs) = (judge.used(), judge.shares, judge.costs());
    let cards = used.len();
    let mut all = vec![alone.clone()];
    for axis in 0..3 {
        for order in orders(&used) {
            for reversed in [false, true].into_iter().take(boxes.len().min(2)) {
                all.push(string(boxes, refined, axis, reversed, &order, speeds, costs));
            }
        }
    }
    for x in 1..=cards {
        for y in (1..=cards / x).filter(|y| cards.is_multiple_of(x * y)) {
            let k = [x, y, cards / (x * y)];
            // (one box cut along one axis is a string)
            if boxes.len() > 1 || k.iter().filter(|k| **k > 1).count() > 1 {
                all.push(grid(boxes, refined, k, speeds, costs));
            }
        }
    }
    // equal pieces, more than cards: shares of unequal cards whose planes still lie together
    for k in [[2, 2, 1], [2, 1, 2], [1, 2, 2], [2, 2, 2], [4, 2, 1], [4, 2, 2]] {
        if k.iter().product::<usize>() > cards && boxes.iter().all(|b| k.iter().all(|k| *k <= Cuts::most(b.n))) {
            all.push(LevelPlan::cut(boxes.to_vec(), boxes.iter().map(|b| Cuts::in_pieces(b.n, k)).collect(), judge.options.assign, speeds));
        }
    }
    let ways = cards.checked_pow(boxes.len() as u32).filter(|w| *w <= 64);
    match ways {
        Some(ways) => all.extend((0..ways).map(|w| whole(boxes, (0..boxes.len()).map(|b| used[w / cards.pow(b as u32) % cards]).collect()))),
        None => all.extend(used.iter().map(|&c| whole(boxes, vec![c; boxes.len()]))),
    }
    if spread {
        let idle = |p: &LevelPlan| used.iter().any(|&c| p.spots.iter().all(|s| s.card != c));
        all.retain(|p| !idle(p));
        if all.is_empty() {
            all.push(alone.clone());
        }
    }
    all
}

/// `plan` with its planes moved by the part `t` of the way to the nearest plane that `below`, the next finer level, has there; or
/// (`edges`) to the nearest edge of a finer box, so that all of that lies on one side. None: nothing moves, or a piece gets too thin.
fn moved(plan: &LevelPlan, below: &LevelPlan, t: f64, edges: bool) -> Option<LevelPlan> {
    let mut any = false;
    let mut cuts = Vec::with_capacity(plan.boxes.len());
    for (i, p) in plan.boxes.iter().enumerate() {
        let mut starts = plan.cuts()[i].starts().clone();
        for (a, starts) in starts.iter_mut().enumerate().filter(|(_, s)| s.len() > 2) {
            let mut there = Vec::new();
            for (b, finer) in below.boxes.iter().zip(below.cuts()).filter(|(b, _)| b.parent == i) {
                let off = restrict_offset(p.n, p.h, p.origin, b.n, b.origin)[a];
                if edges {
                    // the patches of a finer box reach a point beyond it, the stencils of what is restricted not
                    there.extend([off - HALO as i32, off + b.n as i32 / 2 + 1 + HALO as i32]);
                } else {
                    let axis = &finer.starts()[a];
                    there.extend(axis[1..axis.len() - 1].iter().map(|c| off + *c as i32 / 2));
                }
            }
            for v in 1..starts.len() - 1 {
                let now = starts[v] as i32;
                if let Some(near) = there.iter().min_by_key(|q| (*q - now).abs()) {
                    let to = now + (t * (near - now) as f64).round() as i32;
                    any |= to != now;
                    starts[v] = to.max(0) as usize;
                }
            }
            if starts.windows(2).any(|w| w[0] + MIN_POINTS > w[1]) {
                return None;
            }
        }
        cuts.push(Cuts::at(starts));
    }
    any.then(|| LevelPlan::on_cards(plan.boxes.clone(), cuts, |_| plan.cards()))
}

fn same(a: &LevelPlan, b: &LevelPlan) -> bool {
    a.cards() == b.cards() && a.cuts().iter().zip(b.cuts()).all(|(x, y)| x.starts() == y.starts())
}

/// The best chain of cuts found, finest level first.
fn search(boxes: &[Vec<BoxAt>], alone: &[LevelPlan], judge: &Judge, spread: bool) -> Vec<Choice> {
    let mut chains: Vec<(f64, Vec<Choice>)> = vec![(0.0, Vec::new())];
    for (l, level) in boxes.iter().enumerate().rev() {
        let mut bases: Vec<Choice> = candidates(level, l > 0, &alone[l], judge, spread).into_iter().map(|p| judge.choice(p, l > 0)).collect();
        // (a stable sort: the same choice every time)
        bases.sort_by(|a, b| a.stage.all().total_cmp(&b.stage.all()));
        let quickest = bases[0].stage.all();
        let alone_on_one = |c: &Choice| c.plan.spots.iter().all(|s| s.card == c.plan.spots[0].card);
        let mut n = 0;
        bases.retain(|c| {
            n += 1;
            alone_on_one(c) || (n <= TRIED && c.stage.all() < 1.7 * quickest)
        });
        // the first of all kinds that have planes
        let with_planes: Vec<Choice> = bases.iter().filter(|c| !alone_on_one(c) && c.plan.spots.len() > level.len()).take(MOVED).cloned().collect();
        // every cut with every chain, and its seconds without the traffic to the finer level
        let mut tried: Vec<(f64, usize, Choice)> = Vec::new();
        for (k, (cost, chain)) in chains.iter().enumerate() {
            let mut add = |c: Choice| tried.push((cost + 4.0 * steps(l) * c.stage.all(), k, c));
            bases.iter().cloned().for_each(&mut add);
            for c in &with_planes {
                let ways: Vec<LevelPlan> = match chain.last() {
                    Some(finer) => [(0.5, false), (1.0, false), (1.0, true)].iter().filter_map(|&(t, edges)| moved(&c.plan, &finer.plan, t, edges)).collect(),
                    // the finest level: towards the middle, where a coarser level's plane costs that one less
                    None => [0.25, 0.5, 1.0].iter().filter_map(|&t| to_the_middle(&c.plan, t)).collect(),
                };
                ways.into_iter().map(|p| judge.choice(p, l > 0)).for_each(&mut add);
            }
        }
        tried.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut found: Vec<(f64, usize, Choice)> = Vec::new();
        // the best different cuts so far: seconds and place in `found`
        let mut best: Vec<(f64, usize)> = Vec::new();
        for (least, k, c) in tried {
            // the traffic only adds to it, so this one cannot be kept any more
            if best.len() >= KEPT && least > best[KEPT - 1].0 && !alone_on_one(&c) {
                continue;
            }
            let all = least + chains[k].1.last().map_or(0.0, |finer| steps(l) * judge.between(finer, &c, l == 0).all());
            match best.iter_mut().find(|b| same(&found[b.1].2.plan, &c.plan)) {
                Some(b) if b.0 <= all => {}
                Some(b) => *b = (all, found.len()),
                None => best.push((all, found.len())),
            }
            best.sort_by(|a, b| a.0.total_cmp(&b.0));
            found.push((all, k, c));
        }
        found.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut kept: Vec<(f64, usize, Choice)> = Vec::new();
        for f in found {
            // beside the quickest, the best with everything on each one card: what is coarser may make it worth while
            let one = alone_on_one(&f.2);
            let card = f.2.plan.spots[0].card;
            let wanted = kept.len() < KEPT || (one && !kept.iter().any(|k| alone_on_one(&k.2) && k.2.plan.spots[0].card == card));
            if wanted && !kept.iter().any(|k| same(&k.2.plan, &f.2.plan)) {
                kept.push(f);
            }
        }
        chains = kept.into_iter().map(|(cost, k, c)| (cost, chains[k].1.iter().cloned().chain([c]).collect())).collect();
    }
    chains.swap_remove(0).1
}

fn to_the_middle(plan: &LevelPlan, t: f64) -> Option<LevelPlan> {
    let mut any = false;
    let cuts = plan.cuts().iter().zip(&plan.boxes).map(|(c, b)| {
        Cuts::at(c.starts().clone().map(|mut axis| {
            if axis.len() == 3 {
                let to = axis[1] as f64 + t * (b.n as f64 / 2.0 - axis[1] as f64);
                let to = (to / 2.0).round() as usize * 2;
                any |= to != axis[1];
                axis[1] = to.clamp(MIN_POINTS, b.n - MIN_POINTS);
            }
            axis
        }))
    });
    let cuts = cuts.collect();
    any.then(|| LevelPlan::on_cards(plan.boxes.clone(), cuts, |_| plan.cards()))
}

/// The levels of a run, coarsest first, cut as `options` say and spread over the cards of `m` in proportion to `shares` (0: none).
/// `spread`: every level on every card that has a share.
pub fn plan(boxes: &[Vec<BoxAt>], options: &Options, m: &Machine, shares: &[f64], spread: bool) -> Vec<LevelPlan> {
    let judge = Judge { options, machine: m, shares, near: false };
    if options.block_points.is_some() || judge.used().len() == 1 {
        return boxes.iter().enumerate().map(|(l, b)| judge.alone(b, l > 0)).collect();
    }
    together(boxes, &judge, spread)
}

/// The quickest cuts found, or those of every level for itself if these are quicker: cut for this machine, and as if copies between its
/// cards took no time. `spread`: every level on every card.
fn together(boxes: &[Vec<BoxAt>], judge: &Judge, spread: bool) -> Vec<LevelPlan> {
    // levels with boxes of the same sizes are cut alike
    let each = |judge: &Judge| {
        let mut alone: Vec<LevelPlan> = Vec::new();
        for (l, level) in boxes.iter().enumerate() {
            let sizes = |b: &[BoxAt]| b.iter().map(|b| b.n).collect::<Vec<_>>();
            let next = match (1..l).find(|&k| sizes(&boxes[k]) == sizes(level)).map(|k| &alone[k]) {
                Some(k) => LevelPlan::on_cards(level.clone(), k.cuts().to_vec(), |_| k.cards()),
                None => judge.alone(level, l > 0),
            };
            alone.push(next);
        }
        alone
    };
    let alone = each(judge);
    let mut chain = search(boxes, &alone, judge, spread);
    chain.reverse();
    // (the search leaves out what stays on its card, which can decide between plans as good as equal)
    let whole = Judge { near: true, ..*judge };
    let mut best = (whole.step(&chain), chain);
    let instant = each(&Judge { machine: &judge.machine.with_instant_copies(), ..*judge });
    for plans in [alone, instant] {
        let apart: Vec<Choice> = plans.into_iter().enumerate().map(|(l, p)| judge.choice(p, l > 0)).collect();
        // (levels for themselves may leave a card out, which `spread` does not allow)
        let allowed = !spread || apart.iter().all(|c| judge.used().iter().all(|&k| c.plan.spots.iter().any(|s| s.card == k)));
        if allowed {
            let time = whole.step(&apart);
            if time < best.0 {
                best = (time, apart);
            }
        }
    }
    best.1.into_iter().map(|c| c.plan).collect()
}
