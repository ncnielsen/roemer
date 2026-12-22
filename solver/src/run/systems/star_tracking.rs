//! Tracking stars without punctures (boson stars), so that chains of boxes follow them.
//!
//! [`super::vacuum_tree::TrackPunctures`] moves punctures with the shift; a star of a field has no puncture, and before
//! this its chains stayed where they were built while the star moved away (the head-on collision of boson stars, 21
//! December 2026: the stars left their finest boxes about 55M after the start). [`TrackStars`] puts each star at the
//! centroid of the initial data's tracking density ([`crate::run::registry::InitialData::tracking_density`], |φ|² for
//! boson stars) on the level that holds all of them, the common region below the chains: every point counts for the
//! star nearest to it, so two stars are told apart until they meet. Once they have merged, the two halves of the one
//! object stay closer than a box's width, their boxes overlap and [`super::vacuum_tree::FollowPunctures`] merges them.
//! On the GPU that level is downloaded after every step (the evolution itself is unchanged). Checkpoint section
//! `controller/tracking`, as for punctures.

use super::vacuum_tree::VacuumTree;
use crate::mesh::refinement_tree::RefinedTree;
use crate::run::checkpoint::{Checkpoint, Section};
use crate::run::controller::Controller;
use crate::run::registry::InitialData;
use crate::run::system::{Restore, StepFailure};
use crate::run::Env;
use crate::spacetime::z4c::Z4C_FIELDS;
use std::time::Instant;

/// Points whose density is below this fraction of the level's largest are left out (the field's tail and noise).
pub const CUT: f64 = 1e-4;

/// The stars' new positions: for each star the centroid of `density` over the points of level `l` nearest to it
/// (among `previous`), the points with density below [`CUT`] of the largest left out. A star without any point
/// keeps its position.
pub fn centroids(r: &RefinedTree, l: usize, previous: &[[f64; 3]], density: &dyn Fn(&[f64]) -> Option<f64>) -> Vec<[f64; 3]> {
    let mut points: Vec<([f64; 3], f64)> = Vec::new();
    for node in &r.levels[l] {
        let g = &node.grid;
        let n = g.n();
        let st = g.raw().len() / n.pow(3);
        for (p, row) in g.raw().chunks(st).enumerate() {
            let Some(w) = density(&row[Z4C_FIELDS..]) else { return previous.to_vec() };
            let x = g.point(p / (n * n), (p / n) % n, p % n);
            points.push(([x[0] + node.origin[0], x[1] + node.origin[1], x[2] + node.origin[2]], w));
        }
    }
    let top = points.iter().map(|q| q.1).fold(0.0f64, f64::max);
    let mut sum = vec![(0.0f64, [0.0f64; 3]); previous.len()];
    for (x, w) in points.into_iter().filter(|q| q.1 > CUT * top && q.1.is_finite()) {
        let d2 = |p: &[f64; 3]| (0..3).map(|a| (x[a] - p[a]).powi(2)).sum::<f64>();
        let k = (0..previous.len()).min_by(|&a, &b| d2(&previous[a]).total_cmp(&d2(&previous[b]))).unwrap();
        sum[k].0 += w;
        for a in 0..3 {
            sum[k].1[a] += w * x[a];
        }
    }
    sum.iter().zip(previous).map(|((w, wx), p)| if *w > 0.0 { std::array::from_fn(|a| wx[a] / w) } else { *p }).collect()
}

/// The controller: after every step the stars move to the centroids on level `level`.
pub struct TrackStars {
    pub level: usize,
    pub data: Box<dyn InitialData>,
}

impl Controller<VacuumTree> for TrackStars {
    fn name(&self) -> &'static str {
        "tracking"
    }
    fn after_step(&mut self, sys: &mut VacuumTree, env: &mut Env) -> Result<(), StepFailure> {
        let t0 = Instant::now();
        sys.fresh_level(self.level).map_err(|e| StepFailure::raw(crate::Error::other(e)))?;
        let data = &self.data;
        env.shared.tracked = centroids(&sys.r, self.level, &env.shared.tracked, &|m| data.tracking_density(m));
        env.times.add("tracking and moving boxes", t0);
        Ok(())
    }
    fn save(&self, env: &Env) -> Vec<Section> {
        vec![Section::f64("controller/tracking", 1, env.shared.tracked.iter().flatten().copied().collect())]
    }
    fn restore(&mut self, ck: &Checkpoint, _sys: &mut VacuumTree, env: &mut Env, _mode: Restore) -> Result<(), String> {
        let v = ck.section("controller/tracking").and_then(|s| s.as_f64()).ok_or("checkpoint: no section controller/tracking")?;
        let stars = self.data.positions().len();
        if v.len() != 3 * stars {
            return Err(format!(
                "the checkpoint holds the positions of {} stars, the run file has {stars}: it was written by a version (0.12 or earlier) that did not track boson stars, and cannot be continued; start the run again from the run file, in another --out folder or with the checkpoint removed",
                v.len() / 3
            ));
        }
        env.shared.tracked = v.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
        Ok(())
    }
}

#[cfg(test)]
#[path = "star_tracking_tests.rs"]
mod tests;
