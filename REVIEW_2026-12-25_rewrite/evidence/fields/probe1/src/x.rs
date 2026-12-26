// The place a field model is given (MatterPoint::x) against the place of the point in space.
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::spacetime::matter::*;
use numerical_relativity::spacetime::z4c::{Gauge, Z4cParams, Z4C_FIELDS};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::sync::Arc;
/// Three fields without weight: d_t u_a = x_a, so that u_a/t is the place the model was given. And a lamp: d_t u_3 = exp(-|x - x0|^2).
struct Place;
const X0: [f64; 3] = [6.0, 0.0, 0.0];
fn lamp(x: [f64; 3]) -> f64 { (-(0..3).map(|a| (x[a] - X0[a]).powi(2)).sum::<f64>()).exp() }
impl Matter for Place {
    fn name(&self) -> &str { "place" }
    fn field_names(&self) -> &[&'static str] { &["ux", "uy", "uz", "lamp"] }
    fn stress_energy(&self, _: &MatterPoint) -> StressEnergy { StressEnergy { rho: 0.0, s_i: [0.0; 3], s_ij: [0.0; 6], s: 0.0 } }
    fn rhs(&self, p: &MatterPoint, _: &MatterDerivs, out: &mut [f64]) { out[..3].copy_from_slice(&p.x); out[3] = lamp(p.x); }
}
fn grid(n: usize, h: f64, b: Z4cBoundary) -> Z4cGrid {
    let mut g = Z4cGrid::new_with_matter(n, h, b, Arc::new(Place));
    g.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
    g
}
pub fn main() {
    let p = Z4cParams::default().with_gauge(Gauge::frozen());
    let s = Z4cBoundary::Sommerfeld;
    let mut r = RefinedTree::new(vec![vec![(grid(33, 1.0, s), [0.0; 3])], vec![(grid(17, 0.5, s), [6.0, 0.0, 0.0])]]).unwrap();
    let dt = 0.25;
    r.step(dt, &p, 0.0);
    println!("tree: coarse box around the origin, fine box around (6, 0, 0); one step of 0.25");
    for (l, lev) in r.levels.iter().enumerate() {
        let g = &lev[0].grid;
        let c = g.n() / 2;
        for i in [c, c + 2] {
            let x = g.point(i, c, c);
            let place = x[0] + lev[0].origin[0];
            let f = |k| g.get(i, c, c, Z4C_FIELDS + k) / dt;
            println!("  level {l}: point at x = {place:5.2}: the model was given x = {:5.2}; lamp at x = 6: {:.4}, expected {:.4}", f(0), f(3), lamp([place, 0.0, 0.0]));
        }
    }
    let mut g = grid(16, 1.0, Z4cBoundary::Periodic);
    g.step_rk4(dt, &p, 0.0);
    println!("periodic grid, 16 points, spacing 1, processor: point 0 is given x = {:.2}, point 15 x = {:.2}; point() says {:.2}", g.get(0, 0, 0, Z4C_FIELDS) / dt, g.get(15, 0, 0, Z4C_FIELDS) / dt, g.point(0, 0, 0)[0]);
}
