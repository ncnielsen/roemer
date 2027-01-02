//! What a stage of one level takes on the slowest card, predicted from its cuts: with it the planner chooses how to cut
//! ([`choose`]). It decides speed only; the result of a run is the same for every choice. Every number of a card or a
//! connection comes from [`Machine`].

use super::cuts::{Brick, Cuts};
use super::layout::{BoxAt, LevelPlan, Options};
use super::machine::Machine;
use super::outer::groups;

/// At most this many blocks per card and level.
const MOST_BLOCKS: usize = 8;

/// Points that travel, from each card to each card.
pub(super) type Traffic = Vec<Vec<usize>>;

pub(super) fn halos(level: &LevelPlan, cards: usize) -> Traffic {
    let mut points = vec![vec![0; cards]; cards];
    for s in &level.spots {
        for o in level.spots.iter().filter(|o| o.bx == s.bx && s.stored.meets(&o.own) && o.own != s.own) {
            points[o.card][s.card] += s.stored.common(&o.own).points();
        }
    }
    points
}

/// Seconds until everything has arrived, for each card. Within a computer a card's messages follow each other; what goes
/// between two computers shares one cable.
pub(super) fn travel(points: &Traffic, m: &Machine) -> Vec<f64> {
    let cards = points.len();
    let bytes = |a: usize, b: usize| (8 * m.fields * points[a][b]) as f64;
    let apart = |a: usize, b: usize| m.cards[a].computer != m.cards[b].computer;
    let mut time = vec![0.0; cards];
    // the cable: seconds each way, and its delay
    let (mut way, mut cable_delay) = ([0.0; 2], 0.0f64);
    for a in 0..cards {
        for b in (0..cards).filter(|&b| apart(a, b) && points[a][b] > 0) {
            let (delay, bandwidth) = m.between(a, b);
            way[m.cards[a].computer.min(1)] += bytes(a, b) / bandwidth;
            cable_delay = cable_delay.max(delay);
        }
    }
    for (c, time) in time.iter_mut().enumerate() {
        let (mut into, mut out, mut first, mut far) = (0.0, 0.0, 0.0f64, false);
        for o in (0..cards).filter(|&o| o != c && points[o][c] + points[c][o] > 0) {
            if apart(c, o) {
                far = true;
                continue;
            }
            let (delay, bandwidth) = m.between(c, o);
            (into, out, first) = (into + bytes(o, c) / bandwidth, out + bytes(c, o) / bandwidth, first.max(delay));
        }
        *time = first + f64::max(into, out) + if far { cable_delay + way[0].max(way[1]) } else { 0.0 };
    }
    time
}

/// Seconds of a stage on one card.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct StageTime {
    /// Points computed, bands filled from the parent, borders packed and unpacked.
    pub computing: f64,
    pub bands: f64,
    pub copying: f64,
    /// For other cards' borders, once the inner points are done.
    pub waiting: f64,
}

impl StageTime {
    pub fn all(&self) -> f64 {
        self.computing + self.bands + self.copying + self.waiting
    }

    /// This and `times` times `o`, part by part.
    pub fn plus(&self, times: f64, o: &Self) -> Self {
        Self {
            computing: self.computing + times * o.computing,
            bands: self.bands + times * o.bands,
            copying: self.copying + times * o.copying,
            waiting: self.waiting + times * o.waiting,
        }
    }
}

/// A stage of `level` on its slowest card.
pub fn stage(level: &LevelPlan, refined: bool, m: &Machine) -> StageTime {
    let points = halos(level, m.cards.len());
    stage_with(&points, &travel(&points, m), level, refined, m)
}

/// Seconds for one stage of `level` on its slowest card.
pub fn stage_time(level: &LevelPlan, refined: bool, m: &Machine) -> f64 {
    stage(level, refined, m).all()
}

pub(super) fn stage_with(halos: &Traffic, travel: &[f64], level: &LevelPlan, refined: bool, m: &Machine) -> StageTime {
    let cards = m.cards.len();
    let (mut inner, mut border, mut band) = (vec![0.0; cards], vec![0.0; cards], vec![0.0; cards]);
    for (b, s) in level.spots.iter().enumerate() {
        // (the band of a refined box is not computed but filled)
        let launch = |b: &Brick| {
            let [inner, outer] = if refined { [b.points() as f64, 0.0] } else { groups(b, level.boxes[s.bx].n) };
            m.launch(s.card) + m.point(s.card) * inner + m.outer(s.card) * outer
        };
        let pieces = level.pieces(b, refined);
        inner[s.card] += pieces.inner.iter().chain(&pieces.restricted).map(launch).sum::<f64>();
        border[s.card] += pieces.border.iter().map(launch).sum::<f64>();
        band[s.card] += (s.own.points() - level.region(s, refined).points()) as f64 * level.boxes[s.bx].band_work();
    }
    let time = |c: usize| StageTime {
        computing: inner[c] + border[c],
        bands: m.band(c) * band[c],
        copying: m.halo(c) * halos.iter().map(|from| from[c]).sum::<usize>() as f64,
        waiting: (travel[c] - inner[c]).max(0.0),
    };
    (0..cards).map(time).fold(StageTime::default(), |a, b| if b.all() > a.all() { b } else { a })
}

/// What [`choose`] may use.
#[derive(Clone, Debug)]
pub struct Among<'a> {
    pub machine: &'a Machine,
    /// The share of every card in proportion to these; 0: none.
    pub weights: Vec<f64>,
    /// Points of a block at most (a card's memory may be too small for more).
    pub largest: usize,
}

impl<'a> Among<'a> {
    /// All cards, by their speed.
    pub fn all(machine: &'a Machine) -> Self {
        Self { machine, weights: machine.speeds(), largest: usize::MAX }
    }
}

/// The quickest plan of a level: for block sizes from the whole box down, every box in as few blocks as keep them below that
/// size, computed whole or in pieces ([`LevelPlan::pieces`]).
pub fn choose(boxes: &[BoxAt], refined: bool, options: &Options, among: &Among) -> LevelPlan {
    quickest(boxes, refined, options, among, false).expect("whole boxes are among the choices")
}

/// Give each of the `used` cards without a block the smallest one of a card that has several; whether each has one then.
fn give_each(plan: &mut LevelPlan, used: &[usize]) -> bool {
    for &c in used {
        let count = |card: usize| plan.spots.iter().filter(|s| s.card == card).count();
        if count(c) == 0 {
            let Some(i) = (0..plan.spots.len()).filter(|&i| count(plan.spots[i].card) > 1).min_by_key(|&i| plan.spots[i].own.points()) else { return false };
            plan.spots[i].card = c;
        }
    }
    true
}

/// The same; with `every` only plans that give each card with a share at least one block, `None` if there are none.
pub fn quickest(boxes: &[BoxAt], refined: bool, options: &Options, among: &Among, every: bool) -> Option<LevelPlan> {
    let m = among.machine;
    let used: Vec<usize> = (0..m.cards.len()).filter(|&c| among.weights[c] > 0.0).collect();
    let most = if used.len() == 1 && among.largest == usize::MAX { boxes.len() } else { boxes.len().max(MOST_BLOCKS * used.len()) };
    // the cuts of a box of n points, fewest blocks and then least surface first, with the points of the largest block
    let cuts_of = |n: usize| {
        let k_most = Cuts::most(n).min(most);
        let mut all: Vec<([usize; 3], usize)> = Vec::new();
        for x in 1..=k_most {
            for y in 1..=x.min(most / x) {
                for z in 1..=y.min(most / (x * y)) {
                    all.push(([x, y, z], [x, y, z].iter().map(|k| n.div_ceil(*k)).product()));
                }
            }
        }
        all.sort_by_key(|(k, _)| (k.iter().product::<usize>(), k.iter().sum::<usize>()));
        all
    };
    let each: Vec<_> = boxes.iter().map(|b| cuts_of(b.n)).collect();
    let mut sizes: Vec<usize> = each.iter().flatten().map(|c| c.1).collect();
    sizes.sort_unstable_by(|a, b| b.cmp(a));
    sizes.dedup();
    // (blocks as small as allowed, if none is small enough)
    let least = each.iter().map(|all| all.iter().map(|c| c.1).min().expect("a whole box")).max().expect("a box");
    sizes.retain(|&s| s <= among.largest.max(least));
    let mut best: Option<(f64, LevelPlan)> = None;
    // if a card did everything, without the launches
    let alone = |c: usize| {
        let work = |b: &BoxAt| {
            let (all, inner) = (b.n.pow(3), if refined { b.interior().points() } else { b.n.pow(3) });
            m.point(c) * inner as f64 + m.band(c) * b.band_work() * (all - inner) as f64
        };
        boxes.iter().map(work).sum::<f64>()
    };
    let alone: Vec<f64> = used.iter().map(|&c| alone(c)).collect();
    for size in sizes {
        let cuts: Option<Vec<Cuts>> = boxes.iter().zip(&each).map(|(b, all)| all.iter().find(|c| c.1 <= size).map(|c| Cuts::in_pieces(b.n, c.0))).collect();
        let Some(cuts) = cuts else { break };
        let blocks = cuts.iter().map(Cuts::count).sum::<usize>();
        if blocks > most && best.is_some() {
            break;
        }
        // the slowest card takes at least what each would if all shared perfectly and nothing travelled
        let shared = || 1.0 / used.iter().zip(&alone).map(|(&c, t)| 1.0 / (t + m.launch(c) * blocks as f64)).sum::<f64>();
        if best.as_ref().is_some_and(|b| shared() >= b.0) {
            continue;
        }
        let mut plan = LevelPlan::cut(boxes.to_vec(), cuts, options.assign, &among.weights);
        if every && !give_each(&mut plan, &used) {
            continue;
        }
        let halos = halos(&plan, m.cards.len());
        let travel = travel(&halos, m);
        for pieces in [false, true].into_iter().filter(|p| options.pieces.unwrap_or(*p) == *p) {
            plan.in_pieces = pieces;
            let time = stage_with(&halos, &travel, &plan, refined, m).all();
            if best.as_ref().is_none_or(|b| time < b.0) {
                best = Some((time, plan.clone()));
            }
        }
    }
    best.map(|b| b.1)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Points per side of the boxes of every level.
    type Boxes = Vec<Vec<usize>>;

    fn boxes(common: (usize, usize), finer: (Vec<usize>, usize)) -> Boxes {
        std::iter::repeat_n(vec![common.0], common.1).chain(std::iter::repeat_n(finer.0, finer.1)).collect()
    }

    fn level(n: &[usize]) -> Vec<BoxAt> {
        n.iter().map(|&n| BoxAt { join: Default::default(), edges: Default::default(), n, h: 0.1, origin: [0.0; 3], parent: 0 }).collect()
    }

    fn about(block_points: usize) -> Options {
        Options { block_points: Some(block_points), ..Options::default() }
    }

    /// Seconds of a coarse step.
    fn step(boxes: &Boxes, options: &Options, cards: usize) -> f64 {
        step_on(&Machine::of_saved(22, cards), boxes, options)
    }

    fn step_on(m: &Machine, boxes: &Boxes, options: &Options) -> f64 {
        boxes.iter().enumerate().map(|(l, n)| (4 << l) as f64 * stage_time(&LevelPlan::new(level(n), l > 0, options, m), l > 0, m)).sum()
    }

    /// R-a: a coarse step of R1's boxes on the RTX 4090 with the kernels of S0, by hand. The constants, of the same kernels, were fitted to the
    /// uniform grids and the boxes apart; the merged boxes are predicted.
    #[test]
    fn a_step_is_predicted_within_ten_percent() {
        let (apart, merged) = (boxes((81, 4), (vec![45, 45], 3)), boxes((81, 4), (vec![97], 3)));
        let mut m = Machine::of_saved(22, 1);
        m.cards[0].values[1..].iter_mut().zip([83.0, 13.7, 2.2, 20.6, 25.8]).for_each(|(v, s0)| v.value = s0);
        for (name, b, measured) in [("apart", apart, [2.061, 1.971, 1.846, 1.849]), ("merged", merged, [7.886, 6.946, 6.819, 6.320])] {
            for (block_points, measured) in [32, 48, 64, 128].into_iter().zip(measured) {
                let predicted = step_on(&m, &b, &about(block_points));
                println!("{name}, blocks of about {block_points}: predicted {predicted:.3} s, measured {measured:.3} s ({:+.1} %)", 100.0 * (predicted / measured - 1.0));
                assert!((predicted / measured - 1.0f64).abs() < 0.1);
            }
        }
    }

    /// R-b: one card's boxes stay whole, which S0 found quickest (within 0.2 %) wherever it measured whole boxes in the block kernel.
    #[test]
    fn one_card_keeps_whole_boxes() {
        for n in [vec![24], vec![97], vec![149], vec![45, 45], vec![193]] {
            for refined in [false, true] {
                assert_eq!(LevelPlan::new(level(&n), refined, &Options::default(), &Machine::of_saved(22, 1)).spots.len(), n.len());
            }
        }
    }

    /// R-c: no level is slower, by the model, than with equal cuts of any size, the former rule's among them.
    #[test]
    fn the_chosen_cuts_are_the_quickest() {
        let runs: [(&str, Boxes, Boxes); 5] = [
            ("R1 at M/32", boxes((81, 4), (vec![45, 45], 3)), boxes((81, 4), (vec![97], 3))),
            ("R1 at M/48", boxes((121, 4), (vec![69, 69], 3)), boxes((121, 4), (vec![149], 3))),
            ("R1 at M/64", boxes((161, 4), (vec![89, 89], 3)), boxes((161, 4), (vec![193], 3))),
            ("A", boxes((81, 4), (vec![45, 45], 6)), boxes((81, 4), (vec![97], 6))),
            ("B", boxes((161, 4), (vec![89, 89], 5)), boxes((161, 4), (vec![193], 5))),
        ];
        for (name, apart, merged) in &runs {
            for (when, b) in [("apart", apart), ("merged", merged)] {
                let mut line = format!("{name} {when}: speed-up");
                for cards in 1..=8 {
                    let m = Machine::of_saved(22, cards);
                    for (l, n) in b.iter().enumerate() {
                        let time = |o: &Options| stage_time(&LevelPlan::new(level(n), l > 0, o, &m), l > 0, &m);
                        let chosen = time(&Options::default());
                        for target in [24, 32, 48, 64, 97, 1000] {
                            assert!(chosen <= time(&about(target)), "{name} {when}, {cards} cards, level {l}: blocks of about {target} are quicker");
                        }
                    }
                    line += &format!(" {:.2}", step(b, &Options::default(), 1) / step(b, &Options::default(), cards));
                }
                println!("{line} on 1 to 8 cards");
            }
        }
    }

    /// R-e: choosing is quick.
    #[test]
    #[ignore = "a wall-clock limit: run it alone on an idle machine"]
    fn cuts_are_chosen_in_50_ms() {
        let merged = boxes((161, 4), (vec![193], 5));
        // (the best of three: other programs may be running)
        let m = Machine::of_saved(22, 8);
        let all_levels = || {
            let t = std::time::Instant::now();
            for (l, n) in merged.iter().enumerate() {
                LevelPlan::new(level(n), l > 0, &Options::default(), &m);
            }
            1e3 * t.elapsed().as_secs_f64()
        };
        let ms = (0..3).map(|_| all_levels()).fold(f64::INFINITY, f64::min);
        println!("B merged on 8 cards: chosen in {ms:.1} ms");
        assert!(cfg!(debug_assertions) || ms < 50.0);
    }
}
