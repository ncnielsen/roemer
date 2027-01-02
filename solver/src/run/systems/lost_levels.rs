//! Bodies that lost their fine levels. Boxes of `[grid.chains]` that merged do not part again ([`crate::mesh::tree`]): the merged box follows the mean of the
//! bodies in it, so two that move apart after a close passage leave it one level after the other. The grid stays as it is; the log says it.

use crate::mesh::refinement_tree::RefinedTree;

/// What helps stars.
pub const LARGER_BOXES: &str = "Larger boxes ([grid.chains] points) hold both for longer";

/// What was said of each body: the finest level it was left with.
#[derive(Default)]
pub struct LostLevels(Vec<Option<usize>>);

impl LostLevels {
    /// The warnings for the `bodies` (`what`: their name) that the finest boxes of `r` no longer hold, each once for every level lost.
    pub fn look(&mut self, r: &RefinedTree, bodies: &[[f64; 3]], what: &str, cure: &str) -> Vec<String> {
        let finest = r.levels.len() - 1;
        self.0.resize(bodies.len(), None);
        if r.levels[finest].len() >= bodies.len() {
            return Vec::new(); // (no finest boxes have merged)
        }
        let mut found = Vec::new();
        for (k, (x, said)) in bodies.iter().zip(&mut self.0).enumerate() {
            let left = (0..=finest).rev().find(|&l| r.levels[l].iter().any(|b| b.contains(*x))).unwrap_or(0);
            if left == finest || said.is_some_and(|s| s <= left) {
                continue;
            }
            *said = Some(left);
            found.push(format!(
                "warning: {what} {} now lies outside the finest boxes, on level {} of {}, where the spacing is {} and not {}. Its boxes merged with those of another one when the two were close, and merged boxes do not part again. The run goes on with too few points there: do not rely on what follows. {cure}",
                k + 1,
                left + 1,
                finest + 1,
                r.levels[left][0].grid.h(),
                r.levels[finest][0].grid.h()
            ));
        }
        found
    }
}

#[cfg(test)]
mod tests {
    use crate::mesh::refinement_tree::RefinedTree;
    use crate::run::controller::Controller;
    use crate::run::systems::vacuum_tree::{FollowPunctures, VacuumTree};
    use crate::run::{Clock, Env};
    use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

    const FLAT: &str = "format = 4\ndefaults = \"0.17\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.8\npoints = 29\n[initial_data]\nkind = \"flat\"\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n";

    /// Two bodies approach, their boxes merge, and they part to where they began: nothing is said until they leave the finest box, then once for each body and
    /// level. Two that stay together say nothing.
    #[test]
    fn bodies_that_part_after_their_boxes_merged_are_told() {
        let rf = crate::run::runfile::parse(FLAT).unwrap();
        let place = |x: f64| vec![[-x, 0.0, 0.0], [x, 0.0, 0.0]];
        let run = |path: &[f64]| {
            // level 1 and 2 about each body: half-widths 3.2 and 0.8
            let mut layout = RefinedTree::puncture_layout(29, 17, 0.8, 3, 1, [0.0; 3], &place(4.8));
            layout[2].iter_mut().for_each(|(g, _)| *g = Z4cGrid::new(9, 0.2, Z4cBoundary::Sommerfeld));
            let mut tree = RefinedTree::new(layout).unwrap();
            tree.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
            let mut sys = VacuumTree::new(&rf, tree, None, "x");
            let mut said: Vec<String> = Vec::new();
            {
                let mut log = |l: &str| said.push(l.to_string());
                let mut env = Env::new("x", None, Clock { t0: 0.0, dt: 0.2, first: 0, steps: 1000 }, &mut log);
                let mut follow = FollowPunctures::new(Some(1), None, 1, false);
                for &x in path {
                    env.shared.tracked = place(x);
                    follow.after_step(&mut sys, &mut env).unwrap();
                }
            }
            (said, sys.r.levels.iter().map(|l| l.len()).collect::<Vec<_>>())
        };
        let inward: Vec<f64> = (0..44).map(|i| 4.8 - 0.1 * i as f64).collect();
        let (said, boxes) = run(&inward);
        assert_eq!(boxes, [1, 1, 1]);
        assert!(said.iter().all(|l| l.contains("boxes merged")), "{said:?}");
        let (said, boxes) = run(&[inward.clone(), inward.iter().rev().copied().collect()].concat());
        assert_eq!(boxes, [1, 1, 1]);
        let lost: Vec<&String> = said.iter().filter(|l| l.contains("warning: ")).collect();
        println!("{lost:#?}");
        let on = |k: usize, level: usize| lost.iter().filter(|l| l.contains(&format!("star {k} now lies")) && l.contains(&format!("on level {level} of 3"))).count();
        assert_eq!([on(1, 2), on(2, 2)], [1, 1], "{lost:?}");
        assert!(lost.len() <= 4 && lost[0].starts_with("x: t = ") && lost[0].contains("spacing is 0.4 and not 0.2"), "{lost:?}");
    }
}
