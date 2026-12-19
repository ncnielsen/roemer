//! A direct test for trapped surfaces, independent of the horizon finder (taken over from the prototype): the
//! outgoing expansion Θ = D_i s^i + K_ij s^i s^j − K on the spheroids ρ² = x² + y² + (z/q)² about a box's centre.
//! Checked on a Brill–Lindquist hole of mass 2 (horizon at r = 1): the mean of Θ changes sign in the shell next to r = 1.
use numerical_relativity::{spacetime::z4c::*, spacetime::z4c_grid::*};

use rayon::prelude::*;
const S: [[usize; 3]; 3] = [[0, 1, 2], [1, 3, 4], [2, 4, 5]];

/// Per shell of width h: (ρ, largest Θ, mean Θ). A shell whose largest Θ is negative is a trapped surface; where only
/// the mean is negative, a horizon is likely close by.
pub fn expansion(g: &Z4cGrid, q: f64, rho_max: f64) -> Vec<(f64, f64, f64)> {
    let (n, h, raw) = (g.n(), g.h(), g.raw());
    let f = raw.len() / n.pow(3);
    let mid = (n - 1) / 2;
    let m = ((rho_max / h).ceil() as usize + 3).min(mid);
    let (lo, w) = (mid - m, 2 * m + 1);
    let x = |i: usize| (i as f64 - m as f64) * h;
    let rho = |y: [f64; 3]| (y[0] * y[0] + y[1] * y[1] + y[2] * y[2] / (q * q)).sqrt();
    // √γ s^i, √γ and K_ij s^i s^j − K
    let v: Vec<([f64; 3], f64, f64)> = (0..w * w * w).into_par_iter().map(|p| {
        let (i, j, k) = (p / (w * w), (p / w) % w, p % w);
        let u = &raw[(((lo + i) * n + lo + j) * n + lo + k) * f..][..f];
        let y = [x(i), x(j), x(k)];
        let r = rho(y).max(1e-9);
        let nn = [y[0] / r, y[1] / r, y[2] / (q * q * r)];
        let (chi, gt) = (u[Z_CHI], |a: usize, b: usize| u[Z_GT + S[a][b]]);
        let cof = |a: usize, b: usize| { let (c, d, e, l) = ((a + 1) % 3, (a + 2) % 3, (b + 1) % 3, (b + 2) % 3); gt(c, e) * gt(d, l) - gt(c, l) * gt(d, e) };
        let det: f64 = (0..3).map(|b| gt(0, b) * cof(0, b)).sum();
        let mut up = [0.0; 3];
        for a in 0..3 { for b in 0..3 { up[a] += chi * cof(a, b) / det * nn[b]; } }
        let norm = (0..3).map(|a| up[a] * nn[a]).sum::<f64>().sqrt();
        let s = up.map(|z| z / norm);
        let k = u[Z_KHAT] + 2.0 * u[Z_THETA];
        let mut kss = 0.0;
        for a in 0..3 { for b in 0..3 { kss += (u[Z_AT + S[a][b]] + gt(a, b) * k / 3.0) / chi * s[a] * s[b]; } }
        let sg = chi.powf(-1.5) * det.sqrt();
        (s.map(|z| z * sg), sg, kss - k)
    }).collect();
    let mut shells = vec![(f64::MIN, 0.0, 0usize); (rho_max / h) as usize + 1];
    let step = [w * w, w, 1];
    for i in 2..w - 2 { for j in 2..w - 2 { for k in 2..w - 2 {
        let r = rho([x(i), x(j), x(k)]);
        if r < 2.0 * h || r >= rho_max { continue; }
        let p = (i * w + j) * w + k;
        let div: f64 = (0..3).map(|a| { let s = step[a]; (8.0 * (v[p + s].0[a] - v[p - s].0[a]) - v[p + 2 * s].0[a] + v[p - 2 * s].0[a]) / (12.0 * h) }).sum();
        let theta = div / v[p].1 + v[p].2;
        let b = &mut shells[(r / h) as usize];
        b.0 = b.0.max(theta); b.1 += theta; b.2 += 1;
    } } }
    shells.iter().enumerate().filter(|(_, b)| b.2 > 0).map(|(i, b)| ((i as f64 + 0.5) * h, b.0, b.1 / b.2 as f64)).collect()
}

#[cfg(test)]
mod tests {
    #[test]
    fn finds_a_known_horizon() {
        let h = 0.1;
        let mut g = super::Z4cGrid::new(81, h, super::Z4cBoundary::Sommerfeld);
        g.fill_from_adm(|x| { let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt().max(0.3 * h); let p = (1.0 + 1.0 / r).powi(4); ([p, 0.0, 0.0, p, 0.0, p], [0.0; 6], 1.0, [0.0; 3]) });
        let e = super::expansion(&g, 1.0, 3.0);
        let last = e.iter().filter(|b| b.2 < 0.0).map(|b| b.0).fold(0.0, f64::max);
        println!("mean expansion negative out to ρ = {last}");
        assert!((0.9..1.05).contains(&last));
        assert!(e.iter().filter(|b| b.0 > 1.1).all(|b| b.1 > 0.0 && b.2 > 0.0));
    }
}
