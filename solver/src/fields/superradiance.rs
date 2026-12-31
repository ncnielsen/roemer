//! A Proca test field round a Kerr black hole: the superradiant instability (validated at one configuration: spin 0.99M, Mμ = 0.4).
//!
//! The field equations are those of [`super::proca`] (first derivatives only) on a fixed background in Cartesian Kerr–Schild
//! coordinates, evolved on the grids, boxes and excision of [`crate::spacetime::gh`]. A [`PointKernel`] sees the fields at a point and
//! their derivatives, not the point's position, so the background's g_ab is stored after the Proca fields as ten fields that
//! are constant in time. The lapse, the shift, γ_ij and K follow from g_ab and its differences.
//!
//! The outer band must be held fixed ([`crate::spacetime::gh::grid::GhBoundary::Fixed`]): a bound state falls off exponentially, and the radiative
//! condition would let the background drift.

use super::proca::{ProcaField, P_A, P_B, P_FIELDS, P_PHI, P_Z};
use crate::spacetime::gh::data::{KerrSchild, Spacetime};
use crate::spacetime::gh::grid::{GhGrid, PointDerivs, PointKernel};
use crate::spacetime::gh::tree::GhTree;
use crate::spacetime::matter::{Matter, MatterDerivs, MatterPoint};

/// Fields per point: the Proca fields, then g_tt, g_tx, g_ty, g_tz, g_xx, g_xy, g_xz, g_yy, g_yz, g_zz.
pub const NF: usize = P_FIELDS + 10;

/// The fields' values far away (the Minkowski metric), as the grids want them.
pub fn flat() -> Vec<f64> {
    let mut f = vec![0.0; NF];
    f[P_FIELDS] = -1.0;
    for i in [4, 7, 9] {
        f[P_FIELDS + i] = 1.0;
    }
    f
}

const S3: [[usize; 3]; 3] = [[0, 1, 2], [1, 3, 4], [2, 4, 5]];

/// The 3+1 quantities of a stationary metric at a point, and their first derivatives.
#[derive(Debug, Clone, Copy, Default)]
pub struct Background {
    pub gamma: [f64; 6],
    pub alpha: f64,
    pub beta: [f64; 3],
    pub ktr: f64,
    pub sqrt_gamma: f64,
    pub dgamma: [[f64; 6]; 3],
    pub dalpha: [f64; 3],
    pub dbeta: [[f64; 3]; 3],
}

impl Background {
    /// From g_ab (ten components) and ∂_k g_ab, ∂_t g_ab = 0: K = D_i β^i/α.
    pub fn new(g: &[f64], dg: &[[f64; 10]; 3]) -> Self {
        let mut b = Background::default();
        b.gamma.copy_from_slice(&g[4..10]);
        for k in 0..3 {
            b.dgamma[k].copy_from_slice(&dg[k][4..10]);
        }
        let [xx, xy, xz, yy, yz, zz] = b.gamma;
        let det = xx * (yy * zz - yz * yz) - xy * (xy * zz - yz * xz) + xz * (xy * yz - yy * xz);
        b.sqrt_gamma = det.sqrt();
        let gi = [(yy * zz - yz * yz) / det, (xz * yz - xy * zz) / det, (xy * yz - xz * yy) / det, (xx * zz - xz * xz) / det, (xy * xz - xx * yz) / det, (xx * yy - xy * xy) / det];
        for i in 0..3 {
            for j in 0..3 {
                b.beta[i] += gi[S3[i][j]] * g[1 + j];
            }
        }
        b.alpha = ((0..3).map(|i| b.beta[i] * g[1 + i]).sum::<f64>() - g[0]).sqrt();
        let mut div = 0.0;
        for k in 0..3 {
            // ∂_k β^i = γ^ij (∂_k β_j − ∂_k γ_jl β^l)
            let mut low = [0.0; 3];
            for j in 0..3 {
                low[j] = dg[k][1 + j];
                for l in 0..3 {
                    low[j] -= b.dgamma[k][S3[j][l]] * b.beta[l];
                }
            }
            let mut da2 = -dg[k][0];
            let mut tr = 0.0;
            for i in 0..3 {
                for j in 0..3 {
                    b.dbeta[k][i] += gi[S3[i][j]] * low[j];
                    tr += gi[S3[i][j]] * b.dgamma[k][S3[i][j]];
                }
                da2 += b.dbeta[k][i] * g[1 + i] + b.beta[i] * dg[k][1 + i];
            }
            b.dalpha[k] = 0.5 * da2 / b.alpha;
            div += b.dbeta[k][k] + 0.5 * b.beta[k] * tr;
        }
        b.ktr = div / b.alpha;
        b
    }
}

/// The Proca equations on the stored background.
pub struct ProcaKernel(pub ProcaField);

fn background(u: &[f64], d: &PointDerivs) -> Background {
    let dg: [[f64; 10]; 3] = std::array::from_fn(|k| std::array::from_fn(|c| d.d1[k][P_FIELDS + c]));
    Background::new(&u[P_FIELDS..NF], &dg)
}

impl PointKernel for ProcaKernel {
    fn nf(&self) -> usize {
        NF
    }
    fn second_order(&self) -> usize {
        0
    }
    fn dissipated(&self) -> usize {
        P_FIELDS
    }
    fn rhs(&self, u: &[f64], d: &PointDerivs, out: &mut [f64]) {
        let b = background(u, d);
        let df: [[f64; 3]; P_FIELDS] = std::array::from_fn(|f| std::array::from_fn(|k| d.d1[k][f]));
        let p = MatterPoint { fields: &u[..P_FIELDS], gamma: b.gamma, alpha: b.alpha, beta: b.beta, ktr: b.ktr, x: [0.0; 3] };
        self.0.rhs(&p, &MatterDerivs { dgamma: b.dgamma, dalpha: b.dalpha, dbeta: b.dbeta, dfields: &df }, &mut out[..P_FIELDS]);
        out[P_FIELDS..NF].fill(0.0);
    }
}

/// The background g_ab of a hole at rest.
pub fn metric(ks: &KerrSchild, x: [f64; 3]) -> [f64; 10] {
    ks.metric(0.0, x)
}

/// East 2017 (arXiv:1705.01544), Sec. III A: a_x = −i a_y = A e^{−r/r₀}/√γ, everything else zero, which satisfies the Gauss
/// constraint. The curl b^i is taken from sixth-order differences of this function.
pub fn initial_data(ks: &KerrSchild, amplitude: f64, r0: f64, x: [f64; 3], u: &mut [f64]) {
    let a = |x: [f64; 3]| {
        let g = metric(ks, x);
        let b = Background::new(&g, &[[0.0; 10]; 3]);
        amplitude * (-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt() / r0).exp() / b.sqrt_gamma
    };
    u.fill(0.0);
    let a0 = a(x);
    u[P_A] = a0; // real part along x
    u[P_A + 4] = a0; // imaginary part along y: a_y = i a_x
    let e = 1e-3;
    let d: [f64; 3] = std::array::from_fn(|k| {
        let at = |s: f64| {
            let mut y = x;
            y[k] += s * e;
            a(y)
        };
        (45.0 * (at(1.0) - at(-1.0)) - 9.0 * (at(2.0) - at(-2.0)) + (at(3.0) - at(-3.0))) / (60.0 * e)
    });
    // curl (a, 0, 0) = (0, ∂_z a, −∂_y a); curl (0, a, 0) = (−∂_z a, 0, ∂_x a)
    u[P_B + 1] = d[2];
    u[P_B + 2] = -d[1];
    u[P_B + 3] = -d[2];
    u[P_B + 5] = d[0];
    u[P_FIELDS..NF].copy_from_slice(&metric(ks, x));
}

/// The stress-energy of the Proca field holds no derivatives: none are worked out for it.
const NO_DERIVATIVES: &[[f64; 3]] = &[[f64::NAN; 3]; P_FIELDS];

/// Energy −∫T^t_t √−g d³x = ∫(αρ − β^i S_i)√γ d³x and angular momentum ∫S_φ √γ d³x of the field at the points `keep` of one grid.
pub fn energy_and_spin(g: &GhGrid, field: &ProcaField, keep: impl Fn([f64; 3]) -> bool) -> [f64; 2] {
    let none = MatterDerivs::flat(NO_DERIVATIVES);
    let [nx, ny, nz] = g.dims();
    let mut s = [0.0; 2];
    for ix in 0..nx {
        for iy in 0..ny {
            for iz in 0..nz {
                let x = g.point(ix, iy, iz);
                if !g.active(g.index(ix, iy, iz)) || !keep(x) {
                    continue;
                }
                let u = g.at(ix, iy, iz);
                let b = Background::new(&u[P_FIELDS..NF], &[[0.0; 10]; 3]);
                let t = field.stress_energy(&MatterPoint { fields: &u[..P_FIELDS], gamma: b.gamma, alpha: b.alpha, beta: b.beta, ktr: 0.0, x }, &none);
                let bs: f64 = (0..3).map(|i| b.beta[i] * t.s_i[i]).sum();
                s[0] += (b.alpha * t.rho - bs) * b.sqrt_gamma;
                s[1] += (x[0] * t.s_i[1] - x[1] * t.s_i[0]) * b.sqrt_gamma;
            }
        }
    }
    let v = g.h().powi(3);
    [s[0] * v, s[1] * v]
}

/// [`energy_and_spin`] on a tree of nested boxes, every region on its finest box, outside the horizon of `ks`.
pub fn energy_and_spin_tree(t: &GhTree, field: &ProcaField, ks: &KerrSchild) -> [f64; 2] {
    let rp = ks.mass + (ks.mass * ks.mass - ks.spin * ks.spin).sqrt();
    let outside = |x: [f64; 3]| (x[0] * x[0] + x[1] * x[1]) / (rp * rp + ks.spin * ks.spin) + x[2] * x[2] / (rp * rp) > 1.0;
    let mut s = [0.0; 2];
    for (l, nodes) in t.levels.iter().enumerate() {
        for n in nodes {
            let v = energy_and_spin(&n.grid, field, |x| outside(x) && t.finest_at(x).0 == l);
            s = [s[0] + v[0], s[1] + v[1]];
        }
    }
    s
}

/// The complex amplitude of the co-rotating m = 1 state: Σ (a_x − i a_y) e^{−r/r₀} h³ over r > `r_min`, each region on its finest
/// box. For a state a ∝ (1, i, 0) f(r) e^{−iωt} it is proportional to e^{−iωt}.
pub fn amplitude_tree(t: &GhTree, r0: f64, r_min: f64) -> [f64; 2] {
    let mut s = [0.0; 2];
    for (l, nodes) in t.levels.iter().enumerate() {
        for n in nodes {
            let g = &n.grid;
            let ([nx, ny, nz], v) = (g.dims(), g.h().powi(3));
            for ix in 0..nx {
                for iy in 0..ny {
                    for iz in 0..nz {
                        let x = g.point(ix, iy, iz);
                        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
                        if r <= r_min || r > 30.0 * r0 || !g.active(g.index(ix, iy, iz)) || t.finest_at(x).0 != l {
                            continue;
                        }
                        let (u, w) = (g.at(ix, iy, iz), (-r / r0).exp() * v);
                        s[0] += (u[P_A] + u[P_A + 4]) * w;
                        s[1] += (u[P_A + 3] - u[P_A + 1]) * w;
                    }
                }
            }
        }
    }
    s
}

/// Where the field is: for the shells between the Kerr radii `edges` (the first from the horizon on) energy, angular momentum and the root mean square
/// of the Gauss-constraint field Z; each region on its finest box.
pub fn shells(t: &GhTree, field: &ProcaField, ks: &KerrSchild, edges: &[f64]) -> Vec<[f64; 3]> {
    let none = MatterDerivs::flat(NO_DERIVATIVES);
    let mut s = vec![[0.0; 3]; edges.len() - 1];
    let mut vol = vec![0.0; edges.len() - 1];
    let a2 = ks.spin * ks.spin;
    for (l, nodes) in t.levels.iter().enumerate() {
        for n in nodes {
            let g = &n.grid;
            let ([nx, ny, nz], v) = (g.dims(), g.h().powi(3));
            for p in 0..nx * ny * nz {
                let (ix, iy, iz) = (p / (ny * nz), (p / nz) % ny, p % nz);
                let x = g.point(ix, iy, iz);
                let b = x[0] * x[0] + x[1] * x[1] + x[2] * x[2] - a2;
                let r = (0.5 * b + (0.25 * b * b + a2 * x[2] * x[2]).sqrt()).sqrt();
                let Some(k) = (0..edges.len() - 1).find(|&k| edges[k] <= r && r < edges[k + 1]) else { continue };
                if !g.active(p) || t.finest_at(x).0 != l {
                    continue;
                }
                let u = g.at(ix, iy, iz);
                let bg = Background::new(&u[P_FIELDS..NF], &[[0.0; 10]; 3]);
                let m = field.stress_energy(&MatterPoint { fields: &u[..P_FIELDS], gamma: bg.gamma, alpha: bg.alpha, beta: bg.beta, ktr: 0.0, x }, &none);
                let bs: f64 = (0..3).map(|i| bg.beta[i] * m.s_i[i]).sum();
                let w = v * bg.sqrt_gamma;
                s[k][0] += (bg.alpha * m.rho - bs) * w;
                s[k][1] += (x[0] * m.s_i[1] - x[1] * m.s_i[0]) * w;
                s[k][2] += (u[P_Z] * u[P_Z] + u[P_Z + 1] * u[P_Z + 1]) * w;
                vol[k] += w;
            }
        }
    }
    for (q, v) in s.iter_mut().zip(vol) {
        q[2] = (q[2] / v).sqrt();
    }
    s
}

/// |Φ_m| for m = −4 … 4 on the circle of radius `rho` at height `z`, from the complex scalar Φ at 32 points (trilinear, finest box).
pub fn azimuthal(t: &GhTree, rho: f64, z: f64) -> [f64; 9] {
    let mut c = [[0.0; 2]; 9];
    for q in 0..32 {
        let ph = q as f64 * std::f64::consts::PI / 16.0;
        let x = [rho * ph.cos(), rho * ph.sin(), z];
        let (l, i) = t.finest_at(x);
        let g = &t.levels[l][i].grid;
        let o = g.point(0, 0, 0);
        let y: [f64; 3] = std::array::from_fn(|a| (x[a] - o[a]) / g.h());
        let f = y.map(|v| v.floor().min((g.n() - 2) as f64)); // a point on the box's far face belongs to the last cell
        let mut v = [0.0; 2];
        for k in 0..8usize {
            let d = [k & 1, (k >> 1) & 1, k >> 2];
            let w: f64 = (0..3).map(|a| if d[a] == 1 { y[a] - f[a] } else { 1.0 - y[a] + f[a] }).product();
            let u = g.at(f[0] as usize + d[0], f[1] as usize + d[1], f[2] as usize + d[2]);
            v = [v[0] + w * u[P_PHI], v[1] + w * u[P_PHI + 1]];
        }
        for (m, e) in c.iter_mut().enumerate() {
            let (s, k) = ((m as f64 - 4.0) * ph).sin_cos();
            e[0] += (v[0] * k + v[1] * s) / 32.0;
            e[1] += (v[1] * k - v[0] * s) / 32.0;
        }
    }
    c.map(|e| e[0].hypot(e[1]))
}

/// A Gaussian a_z = e^{−|x − c|²/2s²} (1 + i/2), everything else zero but b = curl a: every m at once, and the Gauss constraint holds.
pub fn blob(ks: &KerrSchild, c: [f64; 3], width: f64, x: [f64; 3], u: &mut [f64]) {
    u.fill(0.0);
    let d: [f64; 3] = std::array::from_fn(|k| x[k] - c[k]);
    let w2 = width * width;
    let a = (-0.5 * (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) / w2).exp();
    for (p, q) in [(0, 1.0), (3, 0.5)] {
        u[P_A + p + 2] = q * a;
        u[P_B + p] = -q * d[1] / w2 * a;
        u[P_B + p + 1] = q * d[0] / w2 * a;
    }
    u[P_FIELDS..NF].copy_from_slice(&metric(ks, x));
}

/// ω = ω_R + iω_I of one mode e^{−iωt} in equally spaced samples, by least squares on c_{k+1} = q c_k (|ω_R| Δt < π).
pub fn single_mode(c: &[[f64; 2]], dt: f64) -> [f64; 2] {
    let (mut re, mut im, mut d) = (0.0, 0.0, 0.0);
    for p in c.windows(2) {
        let ([a, b], [e, f]) = (p[0], p[1]);
        re += e * a + f * b;
        im += f * a - e * b;
        d += a * a + b * b;
    }
    [-im.atan2(re) / dt, 0.5 * ((re * re + im * im) / (d * d)).ln() / dt]
}

#[cfg(test)]
#[path = "superradiance_tests.rs"]
mod tests;
