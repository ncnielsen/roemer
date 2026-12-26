use numerical_relativity::spacetime::matter::{MatterDerivs, MatterPoint, StressEnergy};
// Review only: single wrong terms, chosen by number. 0 = the code as it is.
use std::sync::atomic::{AtomicU32, Ordering};
static M: AtomicU32 = AtomicU32::new(u32::MAX);
pub fn which() -> u32 {
    let m = M.load(Ordering::Relaxed);
    if m != u32::MAX { return m; }
    let v = std::env::var("FLD_MUT").ok().and_then(|v| v.parse().ok()).unwrap_or(0);
    M.store(v, Ordering::Relaxed);
    v
}
#[allow(dead_code)]
pub fn set(k: u32) { M.store(k, Ordering::Relaxed); }
const Y: [[usize; 3]; 3] = [[0, 1, 2], [1, 3, 4], [2, 4, 5]];
const EPS: [(usize, usize, usize, f64); 6] = [(0, 1, 2, 1.0), (1, 2, 0, 1.0), (2, 0, 1, 1.0), (0, 2, 1, -1.0), (2, 1, 0, -1.0), (1, 0, 2, -1.0)];
fn inv(g: &[f64; 6]) -> ([[f64; 3]; 3], f64) {
    let m = |i: usize, j: usize| g[Y[i][j]];
    let c = |i: usize, j: usize| { let (a, b, c, d) = ((i + 1) % 3, (i + 2) % 3, (j + 1) % 3, (j + 2) % 3); m(a, c) * m(b, d) - m(a, d) * m(b, c) };
    let det = m(0, 0) * c(0, 0) + m(0, 1) * c(0, 1) + m(0, 2) * c(0, 2);
    let mut r = [[0.0; 3]; 3];
    for i in 0..3 { for j in 0..3 { r[i][j] = c(i, j) / det; } }
    (r, det)
}
fn dlnsg(gi: &[[f64; 3]; 3], d: &MatterDerivs) -> [f64; 3] {
    let mut r = [0.0; 3];
    for k in 0..3 { for i in 0..3 { for j in 0..3 { r[k] += 0.5 * gi[i][j] * d.dgamma[k][Y[i][j]]; } } }
    r
}
pub const PROCA: [(u32, &str); 14] = [
    (1, "dE: sign of alpha K E"), (2, "dPhi: sign of alpha K Phi"), (3, "dE: without E^j d_j beta^i"), (4, "dPhi: without a^i d_i alpha"),
    (5, "dE: without alpha D^i Z"), (6, "dZ: sign of the damping"), (7, "dE: without grad(alpha) x B"), (8, "dE: curl without d gamma"),
    (9, "dPhi: D_i a^i without Christoffel"), (10, "S_i: sign of E x B"), (11, "S_i: sign of mu^2 Phi a_i"), (12, "S_ij and S: mass part halved"),
    (13, "S: sign of the a^2 term"), (14, "rho: mass part doubled"),
];
pub const COMPLEX: [(u32, &str); 8] = [
    (21, "dPi: sign of alpha K Pi"), (22, "dPsi: without Psi_j d_i beta^j"), (23, "dPi: without grad(alpha).Psi"), (24, "S_i: sign"),
    (25, "S_ij and S: Psi_i Psi_j doubled"), (26, "dPi: V' doubled"), (27, "S: V with weight -1/2"), (28, "rho: V doubled"),
];
pub const REAL: [(u32, &str); 5] = [(31, "dPi: sign of alpha K Pi"), (32, "S_i: sign"), (33, "S: sign of the Psi^2 term"), (34, "dPi: without grad(alpha).Psi"), (35, "rho doubled")];
pub const MAXWELL: [(u32, &str); 8] = [
    (41, "dE: sign of alpha K E"), (42, "dE: without E^j d_j beta^i"), (43, "S_i: sign"), (44, "all of T: 1/4pi for 1/8pi"), (45, "S_ij doubled, S kept"),
    (46, "cleaning: D_i E^i without Christoffel"), (47, "dB: sign of alpha K B"), (48, "dE: without grad(alpha) x B"),
];
pub fn proca_rhs(kappa: f64, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {
    let w = which();
    if w == 0 || w > 9 { return; }
    let ((gi, det), f, al) = (inv(&p.gamma), p.fields, p.alpha);
    let sg = det.sqrt();
    for q in 0..2 {
        let (a, e, b) = (2 + 3 * q, 8 + 3 * q, 14 + 3 * q);
        match w {
            1 => for i in 0..3 { out[e + i] -= 2.0 * al * p.ktr * f[e + i]; },
            2 => out[q] -= 2.0 * al * p.ktr * f[q],
            3 => for i in 0..3 { for j in 0..3 { out[e + i] += f[e + j] * d.dbeta[j][i]; } },
            4 => for i in 0..3 { for j in 0..3 { out[q] += gi[i][j] * f[a + j] * d.dalpha[i]; } },
            5 => for i in 0..3 { for j in 0..3 { out[e + i] -= al * gi[i][j] * d.dfields[20 + q][j]; } },
            6 => out[20 + q] += 2.0 * al * kappa * f[20 + q],
            7 => for (i, j, k, s) in EPS { for l in 0..3 { out[e + i] -= s / sg * d.dalpha[j] * p.gamma[Y[k][l]] * f[b + l] / sg; } },
            8 => { let dl = dlnsg(&gi, d); for (i, j, k, s) in EPS { for l in 0..3 { out[e + i] -= s / sg * al * (d.dgamma[j][Y[k][l]] - p.gamma[Y[k][l]] * dl[j]) / sg * f[b + l]; } } }
            _ => { let dl = dlnsg(&gi, d); for k in 0..3 { let mut g = 0.0; for l in 0..3 { let mut s = -dl[l]; for i in 0..3 { for j in 0..3 { s += gi[i][j] * d.dgamma[i][Y[j][l]]; } } g += gi[k][l] * s; } out[q] -= al * g * f[a + k]; } }
        }
    }
}
pub fn proca_matter(mu: f64, p: &MatterPoint, t: &mut StressEnergy) {
    let w = which();
    if !(10..=14).contains(&w) { return; }
    let ((gi, _), f, m2) = (inv(&p.gamma), p.fields, mu * mu);
    for q in 0..2 {
        let (a, e, b) = (2 + 3 * q, 8 + 3 * q, 14 + 3 * q);
        let mut a2 = 0.0;
        for i in 0..3 { for j in 0..3 { a2 += gi[i][j] * f[a + i] * f[a + j]; } }
        match w {
            10 => for (i, j, k, s) in EPS { t.s_i[i] -= 2.0 * s * f[e + j] * f[b + k]; },
            11 => for i in 0..3 { t.s_i[i] -= 2.0 * m2 * f[q] * f[a + i]; },
            12 => { for i in 0..3 { for j in i..3 { t.s_ij[Y[i][j]] -= 0.5 * m2 * (f[a + i] * f[a + j] - 0.5 * p.gamma[Y[i][j]] * (a2 - f[q] * f[q])); } } t.s -= 0.5 * m2 * (1.5 * f[q] * f[q] - 0.5 * a2); }
            13 => t.s += m2 * a2,
            _ => t.rho += 0.5 * m2 * (f[q] * f[q] + a2),
        }
    }
}
pub fn complex_rhs(vp: f64, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {
    let w = which();
    if !(21..=26).contains(&w) { return; }
    let ((gi, _), f) = (inv(&p.gamma), p.fields);
    for q in 0..2 {
        let s = 4 + 3 * q;
        match w {
            21 => out[2 + q] -= 2.0 * p.alpha * p.ktr * f[2 + q],
            22 => for i in 0..3 { for j in 0..3 { out[s + i] -= d.dbeta[i][j] * f[s + j]; } },
            23 => for i in 0..3 { for j in 0..3 { out[2 + q] -= gi[i][j] * d.dalpha[i] * f[s + j]; } },
            26 => out[2 + q] -= p.alpha * vp * f[q],
            _ => {}
        }
    }
}
pub fn complex_matter(v: f64, p: &MatterPoint, t: &mut StressEnergy) {
    let w = which();
    if !(24..=28).contains(&w) { return; }
    let ((gi, _), f) = (inv(&p.gamma), p.fields);
    match w {
        24 => for i in 0..3 { t.s_i[i] = -t.s_i[i]; },
        25 => for q in 0..2 { for i in 0..3 { for j in 0..3 { let x = f[4 + 3 * q + i] * f[4 + 3 * q + j]; if j >= i { t.s_ij[Y[i][j]] += x; } t.s += gi[i][j] * x; } } },
        27 => t.s += v,
        28 => t.rho += 0.5 * v,
        _ => {}
    }
}
pub fn real_rhs(p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {
    match which() {
        31 => out[1] -= 2.0 * p.alpha * p.ktr * p.fields[1],
        34 => { let gi = inv(&p.gamma).0; for i in 0..3 { for j in 0..3 { out[1] -= gi[i][j] * d.dalpha[i] * p.fields[2 + j]; } } }
        _ => {}
    }
}
pub fn real_matter(p: &MatterPoint, t: &mut StressEnergy) {
    match which() {
        32 => for i in 0..3 { t.s_i[i] = -t.s_i[i]; },
        33 => { let gi = inv(&p.gamma).0; for i in 0..3 { for j in 0..3 { t.s += gi[i][j] * p.fields[2 + i] * p.fields[2 + j]; } } }
        35 => t.rho *= 2.0,
        _ => {}
    }
}
