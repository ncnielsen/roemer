//! C-b and C-f of `plan_multi_gpu.md` (4l): the points that travel between levels, and how many go to another card.

use super::super::between::{Between, Count};
use super::super::layout::{BoxAt, LevelPlan};
use super::*;
use numerical_relativity::mesh::refinement_tree::Cube;

/// A binary of `domain_decomposition_model.py`: 4 common levels of `points`³ from spacing h0, then boxes of `chain`³ round each hole.
struct Run {
    name: &'static str,
    h0: f64,
    points: usize,
    chain: usize,
    levels: usize,
}

const COMMON: usize = 4;
const RUNS: [Run; 3] = [
    Run { name: "R1", h0: 2.0, points: 81, chain: 45, levels: 7 },
    Run { name: "A", h0: 2.0, points: 81, chain: 45, levels: 10 },
    Run { name: "B", h0: 1.0, points: 161, chain: 89, levels: 9 },
];
/// Bytes of a point: 22 fields.
const POINT: usize = 22 * 8;

impl Run {
    /// The boxes with `merged` merged levels, the holes as far apart as when the next level merges (at most 6.5), turned by `degrees`.
    fn boxes(&self, merged: usize, degrees: f64) -> Vec<Vec<BoxAt>> {
        let at = |l: usize| {
            let half_width = (self.chain - 1) as f64 / 2.0 * self.h0 / (1u64 << l) as f64;
            let (r, a) = ((1.18 * half_width).min(3.25), degrees.to_radians());
            let holes = [[-r * a.cos(), -r * a.sin(), 0.0], [r * a.cos(), r * a.sin(), 0.0]];
            RefinedTree::puncture_cubes(self.points, self.chain, self.h0, self.levels, COMMON, [0.0; 3], &holes)
        };
        let mut boxes = at((COMMON + merged).min(self.levels - 1));
        for l in COMMON..COMMON + merged {
            let pair: &[Cube] = &at(l)[l];
            boxes[l] = vec![pair[0].merged(&pair[1], [0.0; 3], 2.0 * pair[0].h)];
        }
        let mut out: Vec<Vec<BoxAt>> = Vec::new();
        for level in &boxes {
            let parent = |c: &Cube| out.last().map_or(0, |up| up.iter().position(|p| (0..3).all(|a| (c.origin[a] - p.origin[a]).abs() <= (p.n - 1) as f64 / 2.0 * p.h)).expect("a parent"));
            let here = level.iter().map(|c| BoxAt { n: c.n, h: c.h, origin: c.origin, parent: parent(c) }).collect();
            out.push(here);
        }
        out
    }
}

/// Points between levels in a coarse step as commit 8551fb0 sends them: per parent step the three states and one restriction.
fn before(plans: &[LevelPlan]) -> Count {
    let level = |l: usize| {
        let b = Between::new(&plans[l], &plans[l - 1]).unwrap();
        let of = |c, from, to| Count::of(c, from, to);
        of(&b.patches, &plans[l - 1], &plans[l]).times(3).plus(of(&b.restriction, &plans[l], &plans[l - 1])).times(1 << (l - 1))
    };
    (1..plans.len()).map(level).fold(Count::default(), Count::plus)
}

fn alone(boxes: &[Vec<BoxAt>], speeds: &[f64]) -> Vec<LevelPlan> {
    boxes.iter().enumerate().map(|(l, b)| LevelPlan::new(b.clone(), l > 0, &Options::default(), speeds)).collect()
}

/// Every phase of the three runs, and separate boxes with the holes turned: (name, merged levels, degrees).
fn cases() -> impl Iterator<Item = (&'static Run, usize, f64)> {
    RUNS.iter().flat_map(|r| [45.0, 90.0].map(|d| (r, 0, d)).into_iter().chain((0..=r.levels - COMMON).map(move |m| (r, m, 0.0))))
}

/// What the points of a coarse step are in words.
fn words(c: Count) -> String {
    format!("{:9} of {:9} cross ({:5.2} %), {:8.1} MB", c.crossing, c.all, 100.0 * c.crossing as f64 / c.all as f64, (c.crossing * POINT) as f64 / 1e6)
}

/// C-f, the numbers before: every level cut for itself.
#[test]
fn points_between_levels_cut_apart() {
    for speeds in [[1.0, 1.0], [1.0, 0.6]] {
        for (run, merged, degrees) in cases() {
            let plans = alone(&run.boxes(merged, degrees), &speeds);
            println!("{} with {merged} merged, {degrees}°, 1 : {}: {}", run.name, speeds[1], words(before(&plans)));
        }
    }
}

/// C-f: the count is what the messages carry.
#[test]
fn the_count_is_what_travels() {
    if !gpu_available() {
        return;
    }
    use link::What;
    let start = two_chains(None);
    for (block_points, speeds) in [(None, vec![1.0, 1.0]), (Some(12), vec![1.0, 0.6, 0.6])] {
        let Some(cards) = open(speeds.len()) else { return };
        let options = Options { block_points, ..Options::default() };
        let mut b = BlockedTree::on(&start, cards, options, Some(speeds), None).unwrap();
        let p = Z4cParams::default();
        b.step(0.2, &p, 0.1).unwrap();
        let sent = |b: &BlockedTree| b.mail.crossed[What::Patches as usize] + b.mail.crossed[What::Restriction as usize];
        let first = sent(&b);
        b.step(0.2, &p, 0.1).unwrap();
        let plans: Vec<LevelPlan> = b.levels.iter().map(|l| l.plan.clone()).collect();
        println!("{} points between levels crossed in a step", sent(&b) - first);
        assert_eq!(sent(&b) - first, before(&plans).crossing);
        assert!(first > 0);
    }
}
