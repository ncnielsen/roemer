//! The five models as they were written at a point for `f64` alone, for the comparison in [`super`].

#![allow(clippy::needless_range_loop, clippy::too_many_arguments)]

use crate::fields::complex_scalar::Potential;
use crate::fields::proca::{P_A, P_B, P_E, P_PHI, P_Z};
use crate::spacetime::matter::{Matter, MatterDerivs, MatterPoint, StressEnergy};
use crate::spacetime::z4c::{inverse, sym6};
use std::f64::consts::PI;

fn det6(s: &[f64; 6]) -> f64 {
    crate::spacetime::z4c::det(s)
}

fn lower(gamma: &[f64; 6], v: &[f64; 3]) -> [f64; 3] {
    let mut out = [0.0; 3];
    for i in 0..3 {
        out[i] = (0..3).map(|j| gamma[sym6(i, j)] * v[j]).sum();
    }
    out
}
#[derive(Debug, Clone, Copy, Default)]
struct MaxwellDerivs {
    dgamma: [[f64; 6]; 3],
    dalpha: [f64; 3],
    dbeta: [[f64; 3]; 3],
    de: [[f64; 3]; 3],
    db: [[f64; 3]; 3],
}
fn curl_alpha(gamma: &[f64; 6], alpha: f64, v: &[f64; 3], dv: &[[f64; 3]; 3], d: &MaxwellDerivs) -> [f64; 3] {
    let sqrt_g = det6(gamma).sqrt();
    let vl = lower(gamma, v);
    // ∂_j(α V_k) = ∂_jα V_k + α (∂_j γ_kl V^l + γ_kl ∂_j V^l)
    let dav = |j: usize, k: usize| -> f64 {
        let dvk: f64 = (0..3).map(|l| d.dgamma[j][sym6(k, l)] * v[l] + gamma[sym6(k, l)] * dv[j][l]).sum();
        d.dalpha[j] * vl[k] + alpha * dvk
    };
    [
        (dav(1, 2) - dav(2, 1)) / sqrt_g,
        (dav(2, 0) - dav(0, 2)) / sqrt_g,
        (dav(0, 1) - dav(1, 0)) / sqrt_g,
    ]
}
fn maxwell_rhs(
    e: &[f64; 3],
    b: &[f64; 3],
    gamma: &[f64; 6],
    ktr: f64,
    alpha: f64,
    beta: &[f64; 3],
    current: &[f64; 3],
    d: &MaxwellDerivs,
) -> ([f64; 3], [f64; 3]) {
    let ce = curl_alpha(gamma, alpha, e, &d.de, d);
    let cb = curl_alpha(gamma, alpha, b, &d.db, d);
    let mut edot = [0.0; 3];
    let mut bdot = [0.0; 3];
    for i in 0..3 {
        let lie_e: f64 = (0..3).map(|j| beta[j] * d.de[j][i] - e[j] * d.dbeta[j][i]).sum();
        let lie_b: f64 = (0..3).map(|j| beta[j] * d.db[j][i] - b[j] * d.dbeta[j][i]).sum();
        edot[i] = cb[i] - 4.0 * PI * alpha * current[i] + alpha * ktr * e[i] + lie_e;
        bdot[i] = -ce[i] + alpha * ktr * b[i] + lie_b;
    }
    (edot, bdot)
}
fn cleaning_terms(
    e: &[f64; 3],
    b: &[f64; 3],
    psi: f64,
    phi: f64,
    gamma: &[f64; 6],
    alpha: f64,
    beta: &[f64; 3],
    kappa: f64,
    d: &MaxwellDerivs,
    dpsi: &[f64; 3],
    dphi: &[f64; 3],
) -> ([f64; 3], [f64; 3], f64, f64) {
    let gi = inverse(gamma);
    let mut contr = [0.0; 3];
    for (i, c) in contr.iter_mut().enumerate() {
        let mut s = 0.0;
        for j in 0..3 {
            for k in 0..3 {
                s += gi[sym6(j, k)] * d.dgamma[i][sym6(j, k)];
            }
        }
        *c = 0.5 * s;
    }
    let (mut dive, mut divb) = (0.0, 0.0);
    for i in 0..3 {
        dive += d.de[i][i] + contr[i] * e[i];
        divb += d.db[i][i] + contr[i] * b[i];
    }
    let (mut ge, mut gb) = ([0.0; 3], [0.0; 3]);
    for i in 0..3 {
        let (mut s, mut t) = (0.0, 0.0);
        for j in 0..3 {
            s += gi[sym6(i, j)] * dpsi[j];
            t += gi[sym6(i, j)] * dphi[j];
        }
        ge[i] = -(alpha * s);
        gb[i] = -(alpha * t);
    }
    let (mut ap, mut af) = (0.0, 0.0);
    for j in 0..3 {
        ap += beta[j] * dpsi[j];
        af += beta[j] * dphi[j];
    }
    let psidot = ap - alpha * dive - alpha * kappa * psi;
    let phidot = af - alpha * divb - alpha * kappa * phi;
    (ge, gb, psidot, phidot)
}

fn em_matter(e: &[f64; 3], b: &[f64; 3], gamma: &[f64; 6]) -> (f64, [f64; 3], [f64; 6], f64) {
    let el = lower(gamma, e);
    let bl = lower(gamma, b);
    let e2: f64 = (0..3).map(|i| e[i] * el[i]).sum();
    let b2: f64 = (0..3).map(|i| b[i] * bl[i]).sum();
    let rho = (e2 + b2) / (8.0 * PI);
    let sq = det6(gamma).sqrt();
    let s_i = [
        sq * (e[1] * b[2] - e[2] * b[1]) / (4.0 * PI),
        sq * (e[2] * b[0] - e[0] * b[2]) / (4.0 * PI),
        sq * (e[0] * b[1] - e[1] * b[0]) / (4.0 * PI),
    ];
    let mut s_ij = [0.0; 6];
    for (c, &(i, j)) in crate::spacetime::z4c::SYM6.iter().enumerate() {
        s_ij[c] = (-el[i] * el[j] - bl[i] * bl[j] + 0.5 * gamma[c] * (e2 + b2)) / (4.0 * PI);
    }
    let gi = inverse(gamma);
    let s: f64 = (0..3).map(|i| (0..3).map(|j| gi[sym6(i, j)] * s_ij[sym6(i, j)]).sum::<f64>()).sum();
    (rho, s_i, s_ij, s)
}

#[derive(Clone, Copy)]
pub struct Maxwell;

impl Matter for Maxwell {
    fn name(&self) -> &str {
        "maxwell"
    }
    fn field_names(&self) -> &[&'static str] {
        &["e_x", "e_y", "e_z", "b_x", "b_y", "b_z"]
    }
    fn stress_energy(&self, p: &MatterPoint, _: &MatterDerivs) -> StressEnergy {
        let e = [p.fields[0], p.fields[1], p.fields[2]];
        let b = [p.fields[3], p.fields[4], p.fields[5]];
        let (rho, s_i, s_ij, s) = em_matter(&e, &b, &p.gamma);
        StressEnergy { rho, s_i, s_ij, s }
    }
    fn rhs(&self, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {
        let e = [p.fields[0], p.fields[1], p.fields[2]];
        let b = [p.fields[3], p.fields[4], p.fields[5]];
        let mut md = MaxwellDerivs { dgamma: d.dgamma, dalpha: d.dalpha, dbeta: d.dbeta, ..Default::default() };
        for k in 0..3 {
            for i in 0..3 {
                md.de[k][i] = d.dfields[i][k];
                md.db[k][i] = d.dfields[3 + i][k];
            }
        }
        let (edot, bdot) = maxwell_rhs(&e, &b, &p.gamma, p.ktr, p.alpha, &p.beta, &[0.0; 3], &md);
        out[..3].copy_from_slice(&edot);
        out[3..6].copy_from_slice(&bdot);
    }
}

#[derive(Clone, Copy)]
pub struct MaxwellCleaning {
    pub kappa: f64,
}

impl Matter for MaxwellCleaning {
    fn name(&self) -> &str {
        "maxwell-cleaning"
    }
    fn field_names(&self) -> &[&'static str] {
        &["e_x", "e_y", "e_z", "b_x", "b_y", "b_z", "psi_e", "phi_b"]
    }
    fn stress_energy(&self, p: &MatterPoint, d: &MatterDerivs) -> StressEnergy {
        Maxwell.stress_energy(p, d)
    }
    fn rhs(&self, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {
        let e = [p.fields[0], p.fields[1], p.fields[2]];
        let b = [p.fields[3], p.fields[4], p.fields[5]];
        let mut md = MaxwellDerivs { dgamma: d.dgamma, dalpha: d.dalpha, dbeta: d.dbeta, ..Default::default() };
        for k in 0..3 {
            for i in 0..3 {
                md.de[k][i] = d.dfields[i][k];
                md.db[k][i] = d.dfields[3 + i][k];
            }
        }
        let (edot, bdot) = maxwell_rhs(&e, &b, &p.gamma, p.ktr, p.alpha, &p.beta, &[0.0; 3], &md);
        let (ge, gb, psidot, phidot) =
            cleaning_terms(&e, &b, p.fields[6], p.fields[7], &p.gamma, p.alpha, &p.beta, self.kappa, &md, &d.dfields[6], &d.dfields[7]);
        for i in 0..3 {
            out[i] = edot[i] + ge[i];
            out[3 + i] = bdot[i] + gb[i];
        }
        out[6] = psidot;
        out[7] = phidot;
    }
}

pub struct ScalarField;

fn sf_inverse(g: &[f64; 6]) -> ([f64; 6], f64) {
    let [xx, xy, xz, yy, yz, zz] = *g;
    let det = xx * (yy * zz - yz * yz) - xy * (xy * zz - yz * xz) + xz * (xy * yz - yy * xz);
    ([(yy * zz - yz * yz) / det, (xz * yz - xy * zz) / det, (xy * yz - xz * yy) / det, (xx * zz - xz * xz) / det, (xy * xz - xx * yz) / det, (xx * yy - xy * xy) / det], det)
}
fn sf_sym(i: usize, j: usize) -> usize {
    [[0, 1, 2], [1, 3, 4], [2, 4, 5]][i][j]
}
impl Matter for ScalarField {
    fn name(&self) -> &str {
        "scalar-field"
    }
    fn field_names(&self) -> &[&'static str] {
        &["phi", "pi", "psi_x", "psi_y", "psi_z"]
    }
    fn stress_energy(&self, p: &MatterPoint, _: &MatterDerivs) -> StressEnergy {
        let (gi, _) = sf_inverse(&p.gamma);
        let (pi, psi) = (p.fields[1], [p.fields[2], p.fields[3], p.fields[4]]);
        let mut psi2 = 0.0;
        for i in 0..3 {
            for j in 0..3 {
                psi2 += gi[sf_sym(i, j)] * psi[i] * psi[j];
            }
        }
        let mut s_ij = [0.0; 6];
        for i in 0..3 {
            for j in i..3 {
                s_ij[sf_sym(i, j)] = psi[i] * psi[j] - 0.5 * p.gamma[sf_sym(i, j)] * (psi2 - pi * pi);
            }
        }
        StressEnergy { rho: 0.5 * (pi * pi + psi2), s_i: [-pi * psi[0], -pi * psi[1], -pi * psi[2]], s_ij, s: -0.5 * psi2 + 1.5 * pi * pi }
    }
    fn rhs(&self, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {
        let (pi, psi) = (p.fields[1], [p.fields[2], p.fields[3], p.fields[4]]);
        let (gi, det) = sf_inverse(&p.gamma);
        let sqrtg = det.sqrt();
        let mut dgi = [[0.0; 6]; 3];
        let mut dsq = [0.0; 3];
        for k in 0..3 {
            for a in 0..3 {
                for b in a..3 {
                    let mut v = 0.0;
                    for c in 0..3 {
                        for e in 0..3 {
                            v -= gi[sf_sym(a, c)] * d.dgamma[k][sf_sym(c, e)] * gi[sf_sym(e, b)];
                        }
                    }
                    dgi[k][sf_sym(a, b)] = v;
                }
            }
            let mut tr = 0.0;
            for a in 0..3 {
                for b in 0..3 {
                    tr += gi[sf_sym(a, b)] * d.dgamma[k][sf_sym(a, b)];
                }
            }
            dsq[k] = 0.5 * sqrtg * tr;
        }
        let (dpi, dpsi) = (d.dfields[1], [d.dfields[2], d.dfields[3], d.dfields[4]]);
        out[0] = p.alpha * pi + p.beta[0] * psi[0] + p.beta[1] * psi[1] + p.beta[2] * psi[2];
        for i in 0..3 {
            let mut v = d.dalpha[i] * pi + p.alpha * dpi[i];
            for j in 0..3 {
                v += d.dbeta[i][j] * psi[j] + p.beta[j] * dpsi[j][i];
            }
            out[2 + i] = v;
        }
        let mut div = 0.0;
        for i in 0..3 {
            for j in 0..3 {
                let g = gi[sf_sym(i, j)];
                div += (d.dalpha[i] * sqrtg * g + p.alpha * dsq[i] * g + p.alpha * sqrtg * dgi[i][sf_sym(i, j)]) * psi[j] + p.alpha * sqrtg * g * dpsi[j][i];
            }
        }
        out[1] = p.beta[0] * dpi[0] + p.beta[1] * dpi[1] + p.beta[2] * dpi[2] + div / sqrtg + p.alpha * p.ktr * pi;
    }
}

pub struct ComplexScalarField {
    pub potential: Potential,
}

fn cs_sym(i: usize, j: usize) -> usize {
    [[0, 1, 2], [1, 3, 4], [2, 4, 5]][i][j]
}

fn cs_inverse(g: &[f64; 6]) -> ([f64; 6], f64) {
    let [xx, xy, xz, yy, yz, zz] = *g;
    let det = xx * (yy * zz - yz * yz) - xy * (xy * zz - yz * xz) + xz * (xy * yz - yy * xz);
    ([(yy * zz - yz * yz) / det, (xz * yz - xy * zz) / det, (xy * yz - xz * yy) / det, (xx * zz - xz * xz) / det, (xy * xz - xx * yz) / det, (xx * yy - xy * xy) / det], det)
}

impl Matter for ComplexScalarField {
    fn name(&self) -> &str {
        "complex-scalar-field"
    }
    fn field_names(&self) -> &[&'static str] {
        &crate::fields::complex_scalar::FIELD_NAMES
    }
    fn stress_energy(&self, p: &MatterPoint, _: &MatterDerivs) -> StressEnergy {
        let f = p.fields;
        let (gi, _) = cs_inverse(&p.gamma);
        let a2 = f[0] * f[0] + f[1] * f[1];
        let (v, _) = self.potential.eval(a2);
        let p2 = f[2] * f[2] + f[3] * f[3];
        let mut q2 = 0.0;
        for c in 0..2 {
            let psi = [f[4 + 3 * c], f[5 + 3 * c], f[6 + 3 * c]];
            for i in 0..3 {
                for j in 0..3 {
                    q2 += gi[cs_sym(i, j)] * psi[i] * psi[j];
                }
            }
        }
        let mut s_ij = [0.0; 6];
        for i in 0..3 {
            for j in i..3 {
                s_ij[cs_sym(i, j)] = f[4 + i] * f[4 + j] + f[7 + i] * f[7 + j] - 0.5 * p.gamma[cs_sym(i, j)] * (q2 - p2 + v);
            }
        }
        let mut s_i = [0.0; 3];
        for (i, s) in s_i.iter_mut().enumerate() {
            *s = -f[2] * f[4 + i] - f[3] * f[7 + i];
        }
        StressEnergy { rho: 0.5 * (p2 + q2) + 0.5 * v, s_i, s_ij, s: -0.5 * q2 + 1.5 * p2 - 1.5 * v }
    }
    fn rhs(&self, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {
        let f = p.fields;
        let (gi, det) = cs_inverse(&p.gamma);
        let sqrtg = det.sqrt();
        let a2 = f[0] * f[0] + f[1] * f[1];
        let (_, dv) = self.potential.eval(a2);
        let mut dgi = [[0.0; 6]; 3];
        let mut dsq = [0.0; 3];
        for k in 0..3 {
            for a in 0..3 {
                for b in a..3 {
                    let mut v = 0.0;
                    for c in 0..3 {
                        for e in 0..3 {
                            v -= gi[cs_sym(a, c)] * d.dgamma[k][cs_sym(c, e)] * gi[cs_sym(e, b)];
                        }
                    }
                    dgi[k][cs_sym(a, b)] = v;
                }
            }
            let mut tr = 0.0;
            for a in 0..3 {
                for b in 0..3 {
                    tr += gi[cs_sym(a, b)] * d.dgamma[k][cs_sym(a, b)];
                }
            }
            dsq[k] = 0.5 * sqrtg * tr;
        }
        for c in 0..2 {
            let (phi, pi) = (f[c], f[2 + c]);
            let o = 4 + 3 * c;
            let psi = [f[o], f[o + 1], f[o + 2]];
            let dpi = d.dfields[2 + c];
            out[c] = p.alpha * pi + p.beta[0] * psi[0] + p.beta[1] * psi[1] + p.beta[2] * psi[2];
            for i in 0..3 {
                let mut v = d.dalpha[i] * pi + p.alpha * dpi[i];
                for j in 0..3 {
                    v += d.dbeta[i][j] * psi[j] + p.beta[j] * d.dfields[o + j][i];
                }
                out[o + i] = v;
            }
            let mut div = 0.0;
            for i in 0..3 {
                for j in 0..3 {
                    let g = gi[cs_sym(i, j)];
                    div += (d.dalpha[i] * sqrtg * g + p.alpha * dsq[i] * g + p.alpha * sqrtg * dgi[i][cs_sym(i, j)]) * psi[j] + p.alpha * sqrtg * g * d.dfields[o + j][i];
                }
            }
            out[2 + c] = p.beta[0] * dpi[0] + p.beta[1] * dpi[1] + p.beta[2] * dpi[2] + div / sqrtg + p.alpha * p.ktr * pi - p.alpha * dv * phi;
        }
    }
}

pub struct ProcaField {
    pub mu: f64,
    pub kappa: f64,
}

fn psym(i: usize, j: usize) -> usize {
    [[0, 1, 2], [1, 3, 4], [2, 4, 5]][i][j]
}

fn pinv(g: &[f64; 6]) -> ([f64; 6], f64) {
    let [xx, xy, xz, yy, yz, zz] = *g;
    let det = xx * (yy * zz - yz * yz) - xy * (xy * zz - yz * xz) + xz * (xy * yz - yy * xz);
    ([(yy * zz - yz * yz) / det, (xz * yz - xy * zz) / det, (xy * yz - xz * yy) / det, (xx * zz - xz * xz) / det, (xy * xz - xx * yz) / det, (xx * yy - xy * xy) / det], det)
}

impl Matter for ProcaField {
    fn name(&self) -> &str {
        "proca-field"
    }
    fn field_names(&self) -> &[&'static str] {
        &crate::fields::proca::FIELD_NAMES
    }
    fn stress_energy(&self, p: &MatterPoint, _: &MatterDerivs) -> StressEnergy {
        let f = p.fields;
        let g = &p.gamma;
        let (gi, det) = pinv(g);
        let sq = det.sqrt();
        let mu2 = self.mu * self.mu;
        let mut e2 = 0.0;
        let mut b2 = 0.0;
        let mut a2 = 0.0;
        let mut p2 = 0.0;
        let mut s_i = [0.0; 3];
        let mut s_ij = [0.0; 6];
        for c in 0..2 {
            let phi = f[P_PHI + c];
            let a = [f[P_A + 3 * c], f[P_A + 3 * c + 1], f[P_A + 3 * c + 2]];
            let e = [f[P_E + 3 * c], f[P_E + 3 * c + 1], f[P_E + 3 * c + 2]];
            let b = [f[P_B + 3 * c], f[P_B + 3 * c + 1], f[P_B + 3 * c + 2]];
            let mut el = [0.0; 3];
            let mut bl = [0.0; 3];
            for i in 0..3 {
                for j in 0..3 {
                    el[i] += g[psym(i, j)] * e[j];
                    bl[i] += g[psym(i, j)] * b[j];
                }
                bl[i] /= sq;
            }
            for i in 0..3 {
                e2 += el[i] * e[i];
                b2 += bl[i] * b[i];
                for j in 0..3 {
                    a2 += gi[psym(i, j)] * a[i] * a[j];
                }
            }
            p2 += phi * phi;
            // ε_ijk E^j B^k = [ijk] E^j b^k
            s_i[0] += e[1] * b[2] - e[2] * b[1] + mu2 * phi * a[0];
            s_i[1] += e[2] * b[0] - e[0] * b[2] + mu2 * phi * a[1];
            s_i[2] += e[0] * b[1] - e[1] * b[0] + mu2 * phi * a[2];
            for i in 0..3 {
                for j in i..3 {
                    s_ij[psym(i, j)] += -(el[i] * el[j] + bl[i] * bl[j]) + mu2 * a[i] * a[j];
                }
            }
        }
        // b2 so far sums γ_ij b^i b^j/√γ: one more 1/√γ makes B²
        b2 /= sq;
        let em = 0.5 * (e2 + b2);
        for i in 0..3 {
            for j in i..3 {
                s_ij[psym(i, j)] += g[psym(i, j)] * (em - 0.5 * mu2 * (a2 - p2));
            }
        }
        StressEnergy { rho: em + 0.5 * mu2 * (p2 + a2), s_i, s_ij, s: em + mu2 * (1.5 * p2 - 0.5 * a2) }
    }
    fn rhs(&self, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {
        let f = p.fields;
        let g = &p.gamma;
        let (gi, det) = pinv(g);
        let sq = det.sqrt();
        let mu2 = self.mu * self.mu;
        let al = p.alpha;
        let be = &p.beta;
        // ∂_k γ^ab and ∂_k √γ
        let mut dgi = [[0.0; 6]; 3];
        let mut dsq = [0.0; 3];
        for k in 0..3 {
            for a in 0..3 {
                for b in a..3 {
                    let mut v = 0.0;
                    for c in 0..3 {
                        for e in 0..3 {
                            v -= gi[psym(a, c)] * d.dgamma[k][psym(c, e)] * gi[psym(e, b)];
                        }
                    }
                    dgi[k][psym(a, b)] = v;
                }
            }
            let mut tr = 0.0;
            for a in 0..3 {
                for b in 0..3 {
                    tr += gi[psym(a, b)] * d.dgamma[k][psym(a, b)];
                }
            }
            dsq[k] = 0.5 * sq * tr;
        }
        for c in 0..2 {
            let (io_phi, io_a, io_e, io_b, io_z) = (P_PHI + c, P_A + 3 * c, P_E + 3 * c, P_B + 3 * c, P_Z + c);
            let phi = f[io_phi];
            let z = f[io_z];
            let a = [f[io_a], f[io_a + 1], f[io_a + 2]];
            let e = [f[io_e], f[io_e + 1], f[io_e + 2]];
            let b = [f[io_b], f[io_b + 1], f[io_b + 2]];
            let mut au = [0.0; 3];
            let mut el = [0.0; 3];
            let mut bl = [0.0; 3];
            for i in 0..3 {
                for j in 0..3 {
                    au[i] += gi[psym(i, j)] * a[j];
                    el[i] += g[psym(i, j)] * e[j];
                    bl[i] += g[psym(i, j)] * b[j];
                }
            }
            // Φ: −a^i ∂_i α + α (K Φ − D_i a^i − Z) + β^i ∂_i Φ
            let mut diva = 0.0;
            let mut adal = 0.0;
            let mut bdphi = 0.0;
            for i in 0..3 {
                for j in 0..3 {
                    diva += dgi[i][psym(i, j)] * a[j] + gi[psym(i, j)] * d.dfields[io_a + j][i];
                }
                diva += au[i] * dsq[i] / sq;
                adal += au[i] * d.dalpha[i];
                bdphi += be[i] * d.dfields[io_phi][i];
            }
            out[io_phi] = -adal + al * (p.ktr * phi - diva - z) + bdphi;
            // a_i: −α (E_i + ∂_i Φ) − Φ ∂_i α + β^j ∂_j a_i + a_j ∂_i β^j
            for i in 0..3 {
                let mut v = -al * (el[i] + d.dfields[io_phi][i]) - phi * d.dalpha[i];
                for j in 0..3 {
                    v += be[j] * d.dfields[io_a + i][j] + a[j] * d.dbeta[i][j];
                }
                out[io_a + i] = v;
            }
            // E^i: α K E^i + α γ^ij ∂_j Z + α μ² a^i + (1/√γ)[ijk] ∂_j(α γ_kl b^l/√γ) + β^j ∂_j E^i − E^j ∂_j β^i
            let mut q = [[0.0; 3]; 3]; // q[j][k] = ∂_j(α γ_kl b^l/√γ)
            for j in 0..3 {
                for k in 0..3 {
                    let mut v = d.dalpha[j] * bl[k];
                    for l in 0..3 {
                        v += al * d.dgamma[j][psym(k, l)] * b[l] + al * g[psym(k, l)] * d.dfields[io_b + l][j];
                    }
                    q[j][k] = v / sq - al * bl[k] * dsq[j] / (sq * sq);
                }
            }
            let curl = [q[1][2] - q[2][1], q[2][0] - q[0][2], q[0][1] - q[1][0]];
            for i in 0..3 {
                let mut v = al * p.ktr * e[i] + al * mu2 * au[i] + curl[i] / sq;
                for j in 0..3 {
                    v += al * gi[psym(i, j)] * d.dfields[io_z][j] + be[j] * d.dfields[io_e + i][j] - e[j] * d.dbeta[j][i];
                }
                out[io_e + i] = v;
            }
            // b^i: [ijk] ∂_j W_k, W_k = −α γ_kl E^l − (β × b)_k
            let mut dw = [[0.0; 3]; 3];
            for j in 0..3 {
                let db = [d.dfields[io_b][j], d.dfields[io_b + 1][j], d.dfields[io_b + 2][j]];
                let dbe = &d.dbeta[j];
                let cr1 = [dbe[1] * b[2] - dbe[2] * b[1], dbe[2] * b[0] - dbe[0] * b[2], dbe[0] * b[1] - dbe[1] * b[0]];
                let cr2 = [be[1] * db[2] - be[2] * db[1], be[2] * db[0] - be[0] * db[2], be[0] * db[1] - be[1] * db[0]];
                for k in 0..3 {
                    let mut v = -d.dalpha[j] * el[k];
                    for l in 0..3 {
                        v -= al * d.dgamma[j][psym(k, l)] * e[l] + al * g[psym(k, l)] * d.dfields[io_e + l][j];
                    }
                    dw[j][k] = v - cr1[k] - cr2[k];
                }
            }
            out[io_b] = dw[1][2] - dw[2][1];
            out[io_b + 1] = dw[2][0] - dw[0][2];
            out[io_b + 2] = dw[0][1] - dw[1][0];
            // Z: α (D_i E^i + μ² Φ − κ Z) + β^i ∂_i Z
            let mut dive = 0.0;
            let mut bdz = 0.0;
            for i in 0..3 {
                dive += d.dfields[io_e + i][i] + e[i] * dsq[i] / sq;
                bdz += be[i] * d.dfields[io_z][i];
            }
            out[io_z] = al * (dive + mu2 * phi - self.kappa * z) + bdz;
        }
    }
}
