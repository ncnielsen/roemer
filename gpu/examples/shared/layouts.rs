//! The boxes of the binaries that the examples `decomposition_speed` (measured) and `planned_times` (calculated) are about.

use numerical_relativity::mesh::refinement_tree::{Cube, RefinedTree};

/// Levels of one box round both holes; the finer ones have a box round each until they merge.
pub const COMMON: usize = 4;

/// A binary's boxes: `COMMON` levels of `points`³, then two chains of `chain`³.
pub struct Layout {
    pub name: &'static str,
    pub h0: f64,
    pub points: usize,
    pub chain: usize,
    pub levels: usize,
}

pub const LAYOUTS: [Layout; 4] = [
    Layout { name: "R1", h0: 2.0, points: 81, chain: 45, levels: 7 },
    Layout { name: "A", h0: 2.0, points: 81, chain: 45, levels: 10 },
    Layout { name: "B", h0: 1.0, points: 161, chain: 89, levels: 9 },
    Layout { name: "tiny", h0: 2.0, points: 33, chain: 21, levels: 6 },
];

impl Layout {
    pub fn phases(&self) -> usize {
        self.levels - COMMON + 1
    }

    /// The holes' distance when the boxes of level `l` are about to merge: 1.18 box widths, at most R1's 6.5 M at the start
    /// (as in `benchmarks/tools/domain_decomposition_model.py`).
    fn distance(&self, l: usize) -> f64 {
        let half_width = (self.chain - 1) as f64 / 2.0 * self.h0 / (1u64 << l) as f64;
        (1.18 * 2.0 * half_width).min(6.5)
    }

    fn holes(&self, distance: f64) -> [[f64; 3]; 2] {
        [[-distance / 2.0, 0.0, 0.0], [distance / 2.0, 0.0, 0.0]]
    }

    /// The boxes in the phase with `merged` merged levels, and the holes: a merged box is the one [`Cube::merged`] makes when
    /// its level's boxes meet; the others lie where they are just before the next merge.
    pub fn boxes(&self, merged: usize) -> (Vec<Vec<Cube>>, [[f64; 3]; 2]) {
        let at = |l: usize| {
            let holes = self.holes(self.distance(l));
            (RefinedTree::puncture_cubes(self.points, self.chain, self.h0, self.levels, COMMON, [0.0; 3], &holes), holes)
        };
        let (mut boxes, holes) = at((COMMON + merged).min(self.levels - 1));
        for (l, level) in boxes.iter_mut().enumerate().skip(COMMON).take(merged) {
            let pair = &at(l).0[l];
            *level = vec![pair[0].merged(&pair[1], [0.0; 3], 2.0 * pair[0].h)];
        }
        (boxes, holes)
    }
}
