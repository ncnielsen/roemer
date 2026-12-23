//! What a stage of one level takes on the slowest card, predicted from its cuts: with it the planner chooses how to cut
//! ([`choose`]). It decides speed only; the result of a run is the same for every choice.
//!
//! The constants are fitted to an RTX 4090's times of uniform grids and of a binary's boxes in blocks (`plan_multi_gpu.md`,
//! S0), with 22 fields. The two for copies between cards are assumed.

use super::cuts::{Brick, Cuts};
use super::layout::{BoxAt, LevelPlan, Options};
use numerical_relativity::spacetime::z4c::Z4C_FIELDS;

/// Seconds: for every launch of a stage, whatever its size; per point it computes; per halo point copied; per band point
/// filled from the parent, with all else that joins two levels.
pub(super) const LAUNCH: f64 = 83e-6;
pub(super) const POINT: f64 = 13.7e-9;
const HALO: f64 = 2.2e-9;
pub(super) const BAND_POINT: f64 = 20.6e-9;
/// Seconds before the first byte from another card arrives, and bytes per second each way.
const MESSAGE: f64 = 40e-6;
const BETWEEN: f64 = 15e9;

/// Copies between two cards.
#[derive(Clone, Copy, Debug)]
pub struct Connection {
    /// Seconds before the first byte arrives.
    pub delay: f64,
    /// Bytes per second each way.
    pub rate: f64,
}

impl Default for Connection {
    /// Two cards in one computer (assumed).
    fn default() -> Self {
        Self { delay: MESSAGE, rate: BETWEEN }
    }
}

/// At most this many blocks per card and level.
const MOST_BLOCKS: usize = 8;

/// Halo points each card copies from its own blocks, receives and sends.
#[derive(Clone)]
pub(super) struct Halos {
    pub near: Vec<usize>,
    pub far: Vec<usize>,
    pub sent: Vec<usize>,
}

pub(super) fn halos(level: &LevelPlan, cards: usize) -> Halos {
    let (mut near, mut far, mut sent) = (vec![0; cards], vec![0; cards], vec![0; cards]);
    for s in &level.spots {
        for o in level.spots.iter().filter(|o| o.bx == s.bx && s.stored.meets(&o.own) && o.own != s.own) {
            let halo = s.stored.common(&o.own).points();
            if o.card == s.card {
                near[s.card] += halo;
            } else {
                far[s.card] += halo;
                sent[o.card] += halo;
            }
        }
    }
    Halos { near, far, sent }
}

/// Seconds for one stage of `level` on its slowest card; `speeds`: of the cards, the fastest 1.
pub fn stage_time(level: &LevelPlan, refined: bool, speeds: &[f64]) -> f64 {
    stage_time_over(level, refined, speeds, &Connection::default())
}

/// The same with this connection between the cards.
pub fn stage_time_over(level: &LevelPlan, refined: bool, speeds: &[f64], link: &Connection) -> f64 {
    time_with(&halos(level, speeds.len()), level, refined, speeds, link)
}

pub(super) fn time_with(Halos { near, far, sent }: &Halos, level: &LevelPlan, refined: bool, speeds: &[f64], link: &Connection) -> f64 {
    let cards = speeds.len();
    let (mut inner, mut border, mut band) = (vec![0.0; cards], vec![0.0; cards], vec![0; cards]);
    let launch = |b: &Brick| LAUNCH + POINT * b.points() as f64;
    for (b, s) in level.spots.iter().enumerate() {
        let pieces = level.pieces(b, refined);
        inner[s.card] += pieces.inner.iter().chain(&pieces.restricted).map(launch).sum::<f64>();
        border[s.card] += pieces.border.iter().map(launch).sum::<f64>();
        band[s.card] += s.own.points() - level.region(s, refined).points();
    }
    let time = |c: usize| {
        let travel = if far[c] + sent[c] > 0 { link.delay + (8 * Z4C_FIELDS * far[c].max(sent[c])) as f64 / link.rate } else { 0.0 };
        let here = |seconds: f64| seconds / speeds[c];
        here(HALO * near[c] as f64) + here(inner[c]).max(travel) + here(HALO * far[c] as f64 + border[c] + BAND_POINT * band[c] as f64)
    };
    (0..cards).map(time).fold(0.0, f64::max)
}

/// The quickest plan of a level: for block sizes from the whole box down, every box in as few blocks as keep them below that
/// size, computed whole or in pieces ([`LevelPlan::pieces`]).
pub fn choose(boxes: &[BoxAt], refined: bool, options: &Options, speeds: &[f64]) -> LevelPlan {
    let cards = speeds.len();
    let most = if cards == 1 { boxes.len() } else { boxes.len().max(MOST_BLOCKS * cards) };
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
    let mut best: Option<(f64, LevelPlan)> = None;
    let work = |b: &BoxAt| {
        let (all, inner) = (b.n.pow(3), if refined { b.interior().points() } else { b.n.pow(3) });
        POINT * inner as f64 + BAND_POINT * (all - inner) as f64
    };
    let shared: f64 = boxes.iter().map(work).sum();
    for size in sizes {
        let cuts: Option<Vec<Cuts>> = boxes.iter().zip(&each).map(|(b, all)| all.iter().find(|c| c.1 <= size).map(|c| Cuts::in_pieces(b.n, c.0))).collect();
        let Some(cuts) = cuts else { break };
        let blocks = cuts.iter().map(Cuts::count).sum::<usize>();
        if blocks > most {
            break;
        }
        // the slowest card takes at least what each would if all shared perfectly and nothing travelled
        if best.as_ref().is_some_and(|b| (LAUNCH * blocks as f64 + shared) / speeds.iter().sum::<f64>() >= b.0) {
            continue;
        }
        let mut plan = LevelPlan::cut(boxes.to_vec(), cuts, options.assign, speeds);
        let halos = halos(&plan, cards);
        for pieces in [false, true].into_iter().filter(|p| options.pieces.unwrap_or(*p) == *p) {
            plan.in_pieces = pieces;
            let time = time_with(&halos, &plan, refined, speeds, &options.connection);
            if best.as_ref().is_none_or(|b| time < b.0) {
                best = Some((time, plan.clone()));
            }
        }
    }
    best.expect("whole boxes are among the choices").1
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
        n.iter().map(|&n| BoxAt { n, h: 0.1, origin: [0.0; 3], parent: 0 }).collect()
    }

    fn about(block_points: usize) -> Options {
        Options { block_points: Some(block_points), ..Options::default() }
    }

    /// Seconds of a coarse step.
    fn step(boxes: &Boxes, options: &Options, cards: usize) -> f64 {
        let speeds = vec![1.0; cards];
        boxes.iter().enumerate().map(|(l, n)| (4 << l) as f64 * stage_time(&LevelPlan::new(level(n), l > 0, options, &speeds), l > 0, &speeds)).sum()
    }

    /// R-a: a coarse step of R1's boxes on the RTX 4090 (S0). The constants were fitted to the uniform grids and the boxes apart; the
    /// merged boxes are predicted.
    #[test]
    fn a_step_is_predicted_within_ten_percent() {
        let (apart, merged) = (boxes((81, 4), (vec![45, 45], 3)), boxes((81, 4), (vec![97], 3)));
        for (name, b, measured) in [("apart", apart, [2.061, 1.971, 1.846, 1.849]), ("merged", merged, [7.886, 6.946, 6.819, 6.320])] {
            for (block_points, measured) in [32, 48, 64, 128].into_iter().zip(measured) {
                let predicted = step(&b, &about(block_points), 1);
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
                assert_eq!(LevelPlan::new(level(&n), refined, &Options::default(), &[1.0]).spots.len(), n.len());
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
                    let speeds = vec![1.0; cards];
                    for (l, n) in b.iter().enumerate() {
                        let time = |o: &Options| stage_time(&LevelPlan::new(level(n), l > 0, o, &speeds), l > 0, &speeds);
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
        let all_levels = || {
            let t = std::time::Instant::now();
            for (l, n) in merged.iter().enumerate() {
                LevelPlan::new(level(n), l > 0, &Options::default(), &[1.0; 8]);
            }
            1e3 * t.elapsed().as_secs_f64()
        };
        let ms = (0..3).map(|_| all_levels()).fold(f64::INFINITY, f64::min);
        println!("B merged on 8 cards: chosen in {ms:.1} ms");
        assert!(cfg!(debug_assertions) || ms < 50.0);
    }
}
