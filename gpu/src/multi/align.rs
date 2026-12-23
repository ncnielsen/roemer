//! The cuts of all levels, chosen together: a coarse block and the finer blocks over the same place on the same card as far as
//! that pays. Judged by [`model`]'s time of a coarse step: the stages of every level, and the points that go from card to card
//! between neighbouring levels ([`super::between`]), as far as computing does not hide them. It decides speed only.

use super::between::restricted;
use super::cuts::{Brick, Cuts, HALO, MIN_POINTS};
use super::layout::{BoxAt, LevelPlan, Options, Spot};
use super::memory;
use super::model::{self, Halos};
use crate::refine_tree::restrict_offset;
use crate::BAND;
use numerical_relativity::spacetime::z4c::Z4C_FIELDS;

/// Chains of cuts kept while the levels are added, from the finest to the coarsest.
const KEPT: usize = 8;
/// Cuts of a level tried with every chain, and how many of them also with their planes moved to the chain's.
const TRIED: usize = 14;
const MOVED: usize = 5;

/// Points each card receives and sends.
type Far = Vec<[usize; 2]>;

/// What goes to other cards between a level and the one above, estimated from bricks (the patches' corners count twice).
#[derive(Debug)]
struct Crossing {
    /// The parents' state after a step; that before it, as far as halos do not hold it; and one restriction.
    after: Far,
    before: Far,
    restricted: Far,
}

fn crossing(level: &LevelPlan, up: &LevelPlan, cards: usize) -> Crossing {
    let none = || vec![[0; 2]; cards];
    let mut c = Crossing { after: none(), before: none(), restricted: none() };
    fn add(far: &mut Far, from: usize, to: usize, points: usize) {
        far[to][0] += points;
        far[from][1] += points;
    }
    for s in &level.spots {
        let b = &level.boxes[s.bx];
        let p = &up.boxes[b.parent];
        let above = || up.spots.iter().filter(|o| o.bx == b.parent);
        if above().all(|o| o.card == s.card) {
            continue;
        }
        let to = restricted(level, up, s);
        above().filter(|o| o.card != s.card).for_each(|o| add(&mut c.restricted, s.card, o.card, o.own.common(&to).points()));
        let off = restrict_offset(p.n, p.h, p.origin, b.n, b.origin);
        for slab in band(s, b) {
            // the parent's points that the 4³ stencils of the slab's points read
            let patch = Brick { lo: std::array::from_fn(|a| (off[a] as usize + slab.lo[a] / 2).saturating_sub(1)), hi: std::array::from_fn(|a| off[a] as usize + (slab.hi[a] - 1) / 2 + 3) };
            for o in above().filter(|o| o.card != s.card) {
                let part = patch.common(&o.own);
                let points = part.points();
                if points > 0 {
                    add(&mut c.after, o.card, s.card, points);
                    let held: usize = above().filter(|q| q.card == s.card).map(|q| q.stored.common(&part).points()).sum();
                    add(&mut c.before, o.card, s.card, points.saturating_sub(held));
                }
            }
        }
    }
    c
}

/// The points of block `s` in its box's band, in bricks.
fn band(s: &Spot, b: &BoxAt) -> impl Iterator<Item = Brick> {
    let mut rest = s.own;
    let mut slabs = Vec::with_capacity(6);
    for a in 0..3 {
        let (mut low, mut high) = (rest, rest);
        low.hi[a] = rest.hi[a].min(BAND);
        high.lo[a] = rest.lo[a].max(b.n - BAND);
        (rest.lo[a], rest.hi[a]) = (rest.lo[a].max(BAND), rest.hi[a].min(b.n - BAND));
        slabs.extend([low, high].into_iter().filter(|s| (0..3).all(|a| s.lo[a] < s.hi[a])));
        if rest.lo[a] >= rest.hi[a] {
            break;
        }
    }
    slabs.into_iter()
}

/// How a level may be cut, with its stage's time.
#[derive(Clone)]
struct Choice {
    plan: LevelPlan,
    halos: Halos,
    stage: f64,
}

/// What the choice depends on besides the boxes.
struct Judge<'a> {
    options: &'a Options,
    speeds: &'a [f64],
    /// How the points are to be shared: the speeds, unless memory is short.
    shares: &'a [f64],
}

impl Judge<'_> {
    fn cards(&self) -> usize {
        self.speeds.len()
    }

    /// Seconds of a stage in which these points travel too.
    fn stage_with(&self, c: &Choice, refined: bool, more: &Far) -> f64 {
        let mut halos = c.halos.clone();
        for (k, [received, sent]) in more.iter().enumerate() {
            halos.far[k] += received;
            halos.sent[k] += sent;
        }
        model::time_with(&halos, &c.plan, refined, self.speeds, &self.options.connection)
    }

    /// `plan` in pieces or not, as it is quicker or as the options say.
    fn choice(&self, mut plan: LevelPlan, refined: bool) -> Choice {
        let halos = model::halos(&plan, self.cards());
        let mut time = |pieces| {
            plan.in_pieces = pieces;
            model::time_with(&halos, &plan, refined, self.speeds, &self.options.connection)
        };
        let (whole, pieces) = (time(false), time(true));
        plan.in_pieces = self.options.pieces.unwrap_or(pieces <= whole);
        Choice { stage: if plan.in_pieces { pieces } else { whole }, plan, halos }
    }

    /// Seconds that the traffic between `level` and `up` adds to a step of `up` (its two half steps included); `first`: `up` is the
    /// coarsest level.
    fn between(&self, level: &Choice, up: &Choice, first: bool) -> f64 {
        let c = crossing(&level.plan, &up.plan, self.cards());
        let some = |f: &Far| f.iter().any(|v| *v != [0; 2]);
        let mut seconds = 0.0;
        if some(&c.after) {
            // behind the child's first inner points
            seconds += self.stage_with(level, true, &c.after) - level.stage;
        }
        if some(&c.before) {
            // behind the parent's
            seconds += self.stage_with(up, !first, &c.before) - up.stage;
        }
        if some(&c.restricted) {
            let link = &self.options.connection;
            let most = c.restricted.iter().flatten().max().expect("a card");
            let open = link.delay + (8 * Z4C_FIELDS * most) as f64 / link.rate;
            // after every other step of the parents, behind their next step's inner points; one more piece in each of its stages
            let hidden = if up.plan.in_pieces { self.stage_with(up, !first, &c.restricted) - up.stage } else { open };
            seconds += if first { open } else { 0.5 * (open + hidden) + 4.0 * model::LAUNCH };
        }
        seconds
    }

    /// Seconds of each level in a coarse step with these cuts, coarsest level first; what goes to and from the level above included.
    fn levels(&self, levels: &[Choice]) -> Vec<f64> {
        let level = |(l, c): (usize, &Choice)| 4.0 * steps(l) * c.stage + if l > 0 { steps(l - 1) * self.between(c, &levels[l - 1], l == 1) } else { 0.0 };
        levels.iter().enumerate().map(level).collect()
    }

    fn step(&self, levels: &[Choice]) -> f64 {
        self.levels(levels).iter().sum()
    }
}

/// Steps of level l in a coarse step.
fn steps(l: usize) -> f64 {
    (1u64 << l) as f64
}

/// Seconds of each level in a coarse step by the model, the traffic with the level above included.
pub fn level_times(plans: &[LevelPlan], options: &Options, speeds: &[f64]) -> Vec<f64> {
    let judge = Judge { options, speeds, shares: speeds };
    let level = |(l, p): (usize, &LevelPlan)| {
        let halos = model::halos(p, speeds.len());
        Choice { stage: model::time_with(&halos, p, l > 0, speeds, &options.connection), plan: p.clone(), halos }
    };
    judge.levels(&plans.iter().enumerate().map(level).collect::<Vec<_>>())
}

/// What a level's points cost to compute: a layer at index `i` of an axis.
fn layer(b: &BoxAt, refined: bool, i: usize) -> f64 {
    let (n, inside) = (b.n as f64, b.n as f64 - 2.0 * BAND as f64);
    match refined {
        false => n * n * model::POINT,
        true if i < BAND || i >= b.n - BAND => n * n * model::BAND_POINT,
        true => inside * inside * model::POINT + (n * n - inside * inside) * model::BAND_POINT,
    }
}

/// Where the shares of an axis of `b` end: planes at these parts of its cost, at even points (which the coarser grid has too); a
/// piece that would be too thin is left out. `parts`: rising, within 0 and 1.
fn planes(b: &BoxAt, refined: bool, parts: &[f64]) -> Vec<usize> {
    let all: f64 = (0..b.n).map(|i| layer(b, refined, i)).sum();
    let mut starts = vec![0];
    for part in parts {
        let (mut i, mut cost) = (0, 0.0);
        while i < b.n && cost + 0.5 * layer(b, refined, i) < part * all {
            cost += layer(b, refined, i);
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
pub(super) fn string(boxes: &[BoxAt], refined: bool, axis: usize, reversed: bool, cards: &[usize], speeds: &[f64]) -> LevelPlan {
    let cost = |b: &BoxAt| (0..b.n).map(|i| layer(b, refined, i)).sum::<f64>();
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
        let starts = planes(b, refined, &parts);
        let before = |k: usize| (0..k).map(|i| layer(b, refined, i)).sum::<f64>();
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
pub(super) fn grid(boxes: &[BoxAt], refined: bool, k: [usize; 3], speeds: &[f64]) -> LevelPlan {
    // the quickest first, so that cards of equal speed lie side by side
    let mut order: Vec<usize> = (0..speeds.len()).collect();
    order.sort_by(|&a, &b| speeds[b].total_cmp(&speeds[a]));
    let all: f64 = speeds.iter().sum();
    let place = |i: usize| [i / (k[1] * k[2]), i / k[2] % k[1], i % k[2]];
    let cut = |b: &BoxAt| {
        let axis = |a: usize| {
            let slab = |s: usize| order.iter().enumerate().filter(|(i, _)| place(*i)[a] < s).map(|(_, c)| speeds[*c]).sum::<f64>() / all;
            let starts = planes(b, refined, &(1..k[a]).map(slab).collect::<Vec<_>>());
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
fn orders(cards: usize) -> Vec<Vec<usize>> {
    let up: Vec<usize> = (0..cards).collect();
    match cards {
        3 => [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]].map(|o| o.to_vec()).to_vec(),
        _ => vec![up.clone(), up.into_iter().rev().collect()],
    }
}

/// Ways to cut a level, `alone` (the quickest for itself) first. `spread`: none that leaves a level to some of the cards.
fn candidates(boxes: &[BoxAt], refined: bool, alone: &LevelPlan, judge: &Judge, spread: bool) -> Vec<LevelPlan> {
    let (cards, speeds) = (judge.cards(), judge.shares);
    let mut all = vec![alone.clone()];
    for axis in 0..3 {
        for order in orders(cards) {
            for reversed in [false, true].into_iter().take(boxes.len().min(2)) {
                all.push(string(boxes, refined, axis, reversed, &order, speeds));
            }
        }
    }
    for x in 1..=cards {
        for y in (1..=cards / x).filter(|y| cards.is_multiple_of(x * y)) {
            let k = [x, y, cards / (x * y)];
            // (one box cut along one axis is a string)
            if boxes.len() > 1 || k.iter().filter(|k| **k > 1).count() > 1 {
                all.push(grid(boxes, refined, k, speeds));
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
        Some(ways) => all.extend((0..ways).map(|w| whole(boxes, (0..boxes.len()).map(|b| w / cards.pow(b as u32) % cards).collect()))),
        None => all.extend((0..cards).map(|c| whole(boxes, vec![c; boxes.len()]))),
    }
    if spread {
        let idle = |p: &LevelPlan| (0..cards).any(|c| p.spots.iter().all(|s| s.card != c));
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
        bases.sort_by(|a, b| a.stage.total_cmp(&b.stage));
        let quickest = bases[0].stage;
        let alone_on_one = |c: &Choice| c.plan.spots.iter().all(|s| s.card == c.plan.spots[0].card);
        let mut n = 0;
        bases.retain(|c| {
            n += 1;
            alone_on_one(c) || (n <= TRIED && c.stage < 1.7 * quickest)
        });
        // the first of all kinds that have planes
        let with_planes: Vec<Choice> = bases.iter().filter(|c| !alone_on_one(c) && c.plan.spots.len() > level.len()).take(MOVED).cloned().collect();
        // every cut with every chain, and its seconds without the traffic to the finer level
        let mut tried: Vec<(f64, usize, Choice)> = Vec::new();
        for (k, (cost, chain)) in chains.iter().enumerate() {
            let mut add = |c: Choice| tried.push((cost + 4.0 * steps(l) * c.stage, k, c));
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
            let all = least + chains[k].1.last().map_or(0.0, |finer| steps(l) * judge.between(finer, &c, l == 0));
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

/// The levels of a run, coarsest first, cut and spread over cards of these `speeds` (the fastest 1) as `options` say.
pub fn plan(boxes: &[Vec<BoxAt>], options: &Options, speeds: &[f64]) -> Vec<LevelPlan> {
    if options.block_points.is_some() || speeds.len() == 1 {
        return boxes.iter().enumerate().map(|(l, b)| LevelPlan::new(b.clone(), l > 0, options, speeds)).collect();
    }
    together(boxes, &Judge { options, speeds, shares: speeds }, false)
}

/// The same for several cards with `room` for so many bytes (none: not looked at), of a run with `nf` fields and fall-off weights if
/// `newrad`. A card that would hold too much gets a smaller share. None if that does not lead to a plan that fits.
pub(super) fn plan_that_fits(boxes: &[Vec<BoxAt>], options: &Options, speeds: &[f64], room: &[u64], nf: usize, newrad: bool) -> Result<Option<Vec<LevelPlan>>, String> {
    if room.is_empty() {
        return Ok(Some(plan(boxes, options, speeds)));
    }
    let points = |plans: &[LevelPlan]| {
        let mut held = vec![0.0; room.len()];
        plans.iter().flat_map(|p| &p.spots).for_each(|s| held[s.card] += s.stored.points() as f64);
        held
    };
    let mut shares = speeds.to_vec();
    // bytes per stored point on each card, from the last plan whose bytes were counted (counting takes seconds, choosing does not)
    let mut each: Option<Vec<f64>> = None;
    for _ in 0..if options.block_points.is_none() { 40 } else { 0 } {
        let judge = Judge { options, speeds, shares: &shares };
        let mut fullest = 0;
        for spread in [false, true] {
            let plans = together(boxes, &judge, spread);
            let stored = points(&plans);
            let fits = |held: &[f64]| held.iter().zip(room).all(|(h, r)| *h <= *r as f64);
            let mut held: Vec<f64> = each.iter().flat_map(|e| e.iter().zip(&stored).map(|(e, p)| e * p)).collect();
            if fits(&held) {
                held = memory::bytes(&plans, nf, newrad, room.len())?.into_iter().map(|b| b as f64).collect();
                if fits(&held) {
                    return Ok(Some(plans));
                }
                // whole boxes on one card take the least bytes in all: more than all cards have cannot be shared so that it fits
                if each.is_none() {
                    let least = memory::bytes(&boxes.iter().map(|b| whole(b, vec![0; b.len()])).collect::<Vec<_>>(), nf, newrad, 1)?;
                    if least[0] > room.iter().sum() {
                        return Ok(None);
                    }
                }
                let mean = held.iter().sum::<f64>() / stored.iter().sum::<f64>();
                each = Some(held.iter().zip(&stored).map(|(h, p)| if *p > 0.0 { h / p } else { mean }).collect());
            }
            let full = |c: usize| held[c] / room[c] as f64;
            fullest = (0..room.len()).max_by(|a, b| full(*a).total_cmp(&full(*b))).expect("a card");
        }
        shares[fullest] *= 0.95;
    }
    // no aligned plan: every level by itself, with shares that differ from level to level
    memory::fitting(boxes.len(), |l, speeds| LevelPlan::new(boxes[l].clone(), l > 0, options, speeds), speeds, room, nf, newrad)
}

/// The quickest cuts found, or those of every level for itself if these are quicker. `spread`: every level on every card.
fn together(boxes: &[Vec<BoxAt>], judge: &Judge, spread: bool) -> Vec<LevelPlan> {
    // levels with boxes of the same sizes are cut alike
    let mut alone: Vec<LevelPlan> = Vec::new();
    for (l, level) in boxes.iter().enumerate() {
        let sizes = |b: &[BoxAt]| b.iter().map(|b| b.n).collect::<Vec<_>>();
        let next = match (1..l).find(|&k| sizes(&boxes[k]) == sizes(level)).map(|k| &alone[k]) {
            Some(k) => LevelPlan::on_cards(level.clone(), k.cuts().to_vec(), |_| k.cards()),
            None => LevelPlan::new(level.clone(), l > 0, judge.options, judge.shares),
        };
        alone.push(next);
    }
    let apart: Vec<Choice> = alone.iter().enumerate().map(|(l, p)| judge.choice(p.clone(), l > 0)).collect();
    let mut chain = search(boxes, &alone, judge, spread);
    chain.reverse();
    let best = if judge.step(&apart) < judge.step(&chain) { apart } else { chain };
    best.into_iter().map(|c| c.plan).collect()
}
