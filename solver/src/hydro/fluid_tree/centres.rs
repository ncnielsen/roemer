//! Where the stars are, found in the state alone.
//!
//! A run whose boxes follow the stars, or that writes their track, takes each star's centre of rest mass after every step, near the last one. A
//! run that needs the centres only for its checkpoints does not: on the GPU every step would cost a download. [`FluidTree::find_stars`] finds
//! them when a checkpoint is written, from the state and the stars' initial data only, so the result depends neither on the
//! device nor on when earlier checkpoints were written.

use super::stars::TrackedStar;
use super::FluidTree;

fn distance2(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    (0..3).map(|k| (a[k] - b[k]).powi(2)).sum()
}

impl FluidTree {
    /// The centre of rest mass of each of `stars` now (`rho_atm`: the atmosphere's density).
    ///
    /// As many bodies as there are stars are looked for, each from the densest cell of the composite grid outside those found (twice a star's radius
    /// from their centres): from there the centre of rest mass within the radius is taken again until it stays. The nearest pairs of
    /// a star's initial position and a body belong together; stars that have changed places since the start thus change names. When fewer bodies are
    /// left than stars (after a merger), the remaining stars take the body nearest to them; without any body a star keeps its initial position.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn find_stars(&self, stars: &[TrackedStar], rho_atm: f64) -> Vec<[f64; 3]> {
        let radius = stars.iter().map(|s| s.radius).fold(0.0, f64::max);
        let rho_min = stars.iter().map(|s| (1e-3 * s.rho_c).max(100.0 * rho_atm)).fold(f64::INFINITY, f64::min);
        let mut bodies: Vec<[f64; 3]> = Vec::new();
        while bodies.len() < stars.len() {
            // the densest cell (the first of equals, in the composite sums' fixed order)
            let densest = std::cell::Cell::new((rho_min, None));
            self.composite_sum(|f, q, _| {
                let rho = f.q[q][0];
                if rho > densest.get().0 {
                    let x = f.centre_of(q);
                    if bodies.iter().all(|b| distance2(b, &x) > 4.0 * radius * radius) {
                        densest.set((rho, Some(x)));
                    }
                }
                0.0
            });
            let Some(mut c) = densest.get().1 else { break };
            for _ in 0..50 {
                let Some(next) = self.centre_of_mass(c, radius, rho_min) else { break };
                let moved = distance2(&c, &next);
                c = next;
                if moved < 1e-24 * radius * radius {
                    break;
                }
            }
            bodies.push(c);
        }
        let mut found: Vec<Option<[f64; 3]>> = vec![None; stars.len()];
        let mut free = vec![true; bodies.len()];
        while let Some((s, b)) = (0..stars.len())
            .filter(|&s| found[s].is_none())
            .flat_map(|s| (0..bodies.len()).map(move |b| (s, b)))
            .filter(|&(_, b)| free[b])
            .min_by(|&(s, b), &(t, d)| distance2(&stars[s].position, &bodies[b]).total_cmp(&distance2(&stars[t].position, &bodies[d])))
        {
            found[s] = Some(bodies[b]);
            free[b] = false;
        }
        (0..stars.len())
            .map(|s| found[s].or_else(|| bodies.iter().copied().min_by(|a, b| distance2(a, &stars[s].position).total_cmp(&distance2(b, &stars[s].position)))).unwrap_or(stars[s].position))
            .collect()
    }
}

#[cfg(test)]
#[path = "centres_tests.rs"]
mod tests;
