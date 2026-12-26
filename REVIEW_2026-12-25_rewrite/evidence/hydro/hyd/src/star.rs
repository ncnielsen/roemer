// The crate's TOV star with 4-point (cubic) interpolation of its tables, and exact metric data at any point.
use numerical_relativity::hydro::fluid3d::{Metric, Prim5, Tov};
use numerical_relativity::spacetime::z4c::{det, inverse};
pub struct Star { pub t: Tov }
impl Star {
    pub fn new(rho_c: f64) -> Self { Self { t: Tov::solve(100.0, 2.0, rho_c) } }
    /// psi^4, alpha, p at isotropic radius
    pub fn radial(&self, rb: f64) -> (f64, f64, f64) {
        let t = &self.t;
        if rb >= t.radius_isotropic {
            let psi = 1.0 + t.mass / (2.0 * rb);
            return (psi.powi(4), (1.0 - t.mass / (2.0 * rb)) / psi, 0.0);
        }
        let n = t.rbar.len();
        let i = t.rbar.partition_point(|&v| v < rb).clamp(2, n - 2) - 2; // 4 points i..i+4
        let x = &t.rbar[i..i + 4];
        let l: [f64; 4] = std::array::from_fn(|a| (0..4).filter(|&b| b != a).map(|b| (rb - x[b]) / (x[a] - x[b])).product());
        let it = |f: &[f64]| (0..4).map(|a| l[a] * f[i + a]).sum::<f64>();
        // r/rbar is even in rbar: interpolate it with its central value from the table's second point
        let ratio: Vec<f64> = (0..4).map(|a| if i + a == 0 { t.r[1] / t.rbar[1] } else { t.r[i + a] / t.rbar[i + a] }).collect();
        let q = (0..4).map(|a| l[a] * ratio[a]).sum::<f64>();
        (q * q, it(&t.nu).exp(), it(&t.p).max(0.0))
    }
    pub fn at(&self, x: [f64; 3]) -> (([f64; 6], [f64; 6], f64, [f64; 3]), Prim5) {
        let rb = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        let (p4, al, p) = self.radial(rb);
        (([p4, 0.0, 0.0, p4, 0.0, p4], [0.0; 6], al, [0.0; 3]), [(p / 100.0).sqrt(), 0.0, 0.0, 0.0, p])
    }
}
pub type Adm = ([f64; 6], [f64; 6], f64, [f64; 3]);
/// The exact metric at x with derivatives by 6th-order differences of step d of the exact data
pub fn exact(adm: &dyn Fn([f64; 3]) -> Adm, x: [f64; 3], d: f64) -> Metric {
    let (g, k, alpha, beta) = adm(x);
    let mut dalpha = [0.0; 3];
    let mut dbeta = [[0.0; 3]; 3];
    let mut dg = [[0.0; 6]; 3];
    for a in 0..3 {
        for (s, w) in [(-3.0, -1.0), (-2.0, 9.0), (-1.0, -45.0), (1.0, 45.0), (2.0, -9.0), (3.0, 1.0)] {
            let mut y = x;
            y[a] += s * d;
            let (g, _, al, be) = adm(y);
            let w = w / (60.0 * d);
            dalpha[a] += w * al;
            for i in 0..3 { dbeta[a][i] += w * be[i]; }
            for c in 0..6 { dg[a][c] += w * g[c]; }
        }
    }
    Metric { g, gi: inverse(&g), sqrtg: det(&g).sqrt(), k, alpha, beta, dalpha, dbeta, dg }
}
