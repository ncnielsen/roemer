//! The boxes that the examples `decomposition_speed` (measured) and `planned_times` (calculated) are about: pairs of holes, and a
//! single hole whose finest box holds its horizon.

use numerical_relativity::mesh::refinement_tree::{Cube, RefinedTree};

/// Levels of one box round both holes; the finer ones have a box round each until they merge.
pub const COMMON: usize = 4;

/// A pair's boxes: `COMMON` levels of `points`³, then two chains of `chain`³. A single hole's: the same with one chain, which begins
/// at level `from`.
pub struct Layout {
    pub name: &'static str,
    pub holes: usize,
    /// The first level (from 0) with boxes of `chain`³.
    pub from: usize,
    pub h0: f64,
    pub points: usize,
    pub chain: usize,
    pub levels: usize,
}

const PAIR: Layout = Layout { name: "", holes: 2, from: COMMON, h0: 2.0, points: 81, chain: 45, levels: 7 };
const ONE: Layout = Layout { holes: 1, from: 8, h0: 1.0, points: 201, chain: 353, levels: 9, ..PAIR };

/// C2: one hole of mass 1 at rest. The finest box, 1.375 wide at 1/256, holds the whole horizon at first (radius 0.5 at t = 0).
pub const LAYOUTS: [Layout; 6] = [
    Layout { name: "R1", ..PAIR },
    Layout { name: "A", levels: 10, ..PAIR },
    Layout { name: "B", h0: 1.0, points: 161, chain: 89, levels: 9, ..PAIR },
    Layout { name: "tiny", points: 33, chain: 21, levels: 6, ..PAIR },
    Layout { name: "C2", ..ONE },
    // (to try the program: C2's shape, its horizon in the finest box too, at 1/16)
    Layout { name: "C2tiny", from: 4, points: 33, chain: 49, levels: 5, ..ONE },
];

impl Layout {
    pub fn phases(&self) -> usize {
        if self.holes == 1 { 1 } else { self.levels - COMMON + 1 }
    }

    /// The holes' distance when the boxes of level `l` are about to merge: 1.18 box widths, at most R1's 6.5 M at the start
    /// (as in `benchmarks/tools/domain_decomposition_model.py`).
    fn distance(&self, l: usize) -> f64 {
        let half_width = (self.chain - 1) as f64 / 2.0 * self.h0 / (1u64 << l) as f64;
        (1.18 * 2.0 * half_width).min(6.5)
    }

    fn holes(&self, distance: f64) -> Vec<[f64; 3]> {
        if self.holes == 1 { vec![[0.0; 3]] } else { vec![[-distance / 2.0, 0.0, 0.0], [distance / 2.0, 0.0, 0.0]] }
    }

    /// The boxes in the phase with `merged` merged levels, and the holes: a merged box is the one [`Cube::merged`] makes when
    /// its level's boxes meet; the others lie where they are just before the next merge.
    pub fn boxes(&self, merged: usize) -> (Vec<Vec<Cube>>, Vec<[f64; 3]>) {
        let at = |l: usize| {
            let holes = self.holes(self.distance(l));
            (RefinedTree::puncture_cubes(self.points, self.chain, self.h0, self.levels, self.from, [0.0; 3], &holes), holes)
        };
        let (mut boxes, holes) = at((COMMON + merged).min(self.levels - 1));
        for (l, level) in boxes.iter_mut().enumerate().skip(COMMON).take(merged) {
            let pair = &at(l).0[l];
            *level = vec![pair[0].merged(&pair[1], [0.0; 3], 2.0 * pair[0].h)];
        }
        (boxes, holes)
    }
}
