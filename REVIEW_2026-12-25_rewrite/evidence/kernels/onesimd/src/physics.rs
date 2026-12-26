// Made by convert.py from solver/src/spacetime/z4c.rs and damping.rs: do not edit.
use super::real::*;
use super::point::*;


#[derive(Clone, Copy)]
pub struct Z4cMatter<R> {
    pub rho: R,
    pub s_i: [R; 3],
    pub s_ij: [R; 6],
    pub s: R,
}

#[derive(Clone, Copy)]
pub struct Z4cDerivs<R> {
    pub dchi: [R; 3],
    pub ddchi: [R; 9],
    pub dgt: [[R; 6]; 3],
    pub ddgt: [[R; 6]; 9],
    pub dkhat: [R; 3],
    pub dtheta: [R; 3],
    pub dgam: [[R; 3]; 3],
    pub dalpha: [R; 3],
    pub ddalpha: [R; 9],
    pub dbeta: [[R; 3]; 3],
    pub ddbeta: [[R; 3]; 9],
}

#[derive(Clone, Copy)]
pub struct Damping<R> { pub kappa1: R, pub kappa2: R, pub divide_by_lapse: bool }
impl<R: Real> Damping<R> {
    #[inline(always)]
pub fn split(&self, alpha: R) -> (R, R, R) {
        if self.divide_by_lapse { (R::c(0.0), R::c(1.0), self.kappa1) } else { (self.kappa1, alpha, R::c(0.0)) }
    }
}

#[inline(always)]
pub fn full<R: Real>(s: &[R; 6]) -> [R; 9] {
    let mut m = [R::c(0.0); 9];
    for i in 0..3 {
        for j in 0..3 {
            m[i * 3 + j] = s[sym6(i, j)];
        }
    }
    m
}

#[inline(always)]
pub fn det<R: Real>(s: &[R; 6]) -> R {
    let (xx, xy, xz, yy, yz, zz) = (s[0], s[1], s[2], s[3], s[4], s[5]);
    xx * (yy * zz - yz * yz) - xy * (xy * zz - yz * xz) + xz * (xy * yz - yy * xz)
}

#[inline(always)]
pub fn inverse<R: Real>(s: &[R; 6]) -> [R; 6] {
    let (xx, xy, xz, yy, yz, zz) = (s[0], s[1], s[2], s[3], s[4], s[5]);
    let d = det(s);
    [
        (yy * zz - yz * yz) / d,
        (xz * yz - xy * zz) / d,
        (xy * yz - xz * yy) / d,
        (xx * zz - xz * xz) / d,
        (xy * xz - xx * yz) / d,
        (xx * yy - xy * xy) / d,
    ]
}

#[inline(always)]
pub fn advect_upwind4<R: Real>(u: impl Fn(isize) -> R, beta: R, h: R) -> R {
    let d = R::branch(beta.ge(R::c(0.0)), || {
        (-R::c(3.0) * u(-1) - R::c(10.0) * u(0) + R::c(18.0) * u(1) - R::c(6.0) * u(2) + u(3)) / (R::c(12.0) * h)
    }, || {
        -(-R::c(3.0) * u(1) - R::c(10.0) * u(0) + R::c(18.0) * u(-1) - R::c(6.0) * u(-2) + u(-3)) / (R::c(12.0) * h)
    });
    beta * d
}

#[inline(always)]
pub fn ricci_conformal<R: Real>(
    chi: R,
    dchi: &[R; 3],
    ddchi: &[R; 9],
    gt: &[R; 6],
    dgt: &[[R; 6]; 3],
    ddgt: &[[R; 6]; 9],
    gam: &[R; 3],
    dgam: &[[R; 3]; 3],
) -> [R; 6] {
    let gi = inverse(gt);
    // Full 3×3 copies: the closures then index arrays instead of branching
    // through sym6 in the inner loops (same values, same arithmetic).
    let (gm, gim) = (full(gt), full(&gi));
    let dgm = [full(&dgt[0]), full(&dgt[1]), full(&dgt[2])];
    let g = |i: usize, j: usize| gm[3 * i + j];
    let ginv = |i: usize, j: usize| gim[3 * i + j];
    let dg = |k: usize, i: usize, j: usize| dgm[k][3 * i + j];
    // Γ̃_kij (first index lowered) and Γ̃^k_ij
    let mut c_low = [[[R::c(0.0); 3]; 3]; 3];
    for k in 0..3 {
        for i in 0..3 {
            for j in 0..3 {
                c_low[k][i][j] = R::c(0.5) * (dg(i, k, j) + dg(j, k, i) - dg(k, i, j));
            }
        }
    }
    let mut c_up = [[[R::c(0.0); 3]; 3]; 3];
    for k in 0..3 {
        for i in 0..3 {
            for j in 0..3 {
                c_up[k][i][j] = (0..3).map(|l| ginv(k, l) * c_low[l][i][j]).sum();
            }
        }
    }
    // Conformal covariant second derivative of χ
    let mut dd_chi = [[R::c(0.0); 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            dd_chi[i][j] = ddchi[i * 3 + j] - (0..3).map(|k| c_up[k][i][j] * dchi[k]).sum::<R>();
        }
    }
    let lap_chi: R = (0..3).map(|l| (0..3).map(|m| ginv(l, m) * dd_chi[l][m]).sum::<R>()).sum();
    let grad2: R = (0..3).map(|l| (0..3).map(|m| ginv(l, m) * dchi[l] * dchi[m]).sum::<R>()).sum();

    let mut out = [R::c(0.0); 6];
    for (c, &(i, j)) in SYM6.iter().enumerate() {
        let mut r = R::c(0.0);
        for l in 0..3 {
            for m in 0..3 {
                r -= R::c(0.5) * ginv(l, m) * ddgt[l * 3 + m][c];
            }
        }
        for k in 0..3 {
            r += R::c(0.5) * (g(k, i) * dgam[j][k] + g(k, j) * dgam[i][k]);
            r += gam[k] * R::c(0.5) * (c_low[i][j][k] + c_low[j][i][k]);
        }
        for l in 0..3 {
            for m in 0..3 {
                let mut s = R::c(0.0);
                for k in 0..3 {
                    s += c_up[k][l][i] * c_low[j][k][m] + c_up[k][l][j] * c_low[i][k][m];
                    s += c_up[k][i][m] * c_low[k][l][j];
                }
                r += ginv(l, m) * s;
            }
        }
        let r_chi = (dd_chi[i][j] + g(i, j) * lap_chi) / (R::c(2.0) * chi)
            - (dchi[i] * dchi[j] + R::c(3.0) * g(i, j) * grad2) / (R::c(4.0) * chi * chi);
        out[c] = r + r_chi;
    }
    out
}

#[inline(always)]
pub fn z4c_rhs_with_floor<R: Real>(u: &[R; Z4C_FIELDS], d: &Z4cDerivs<R>, adv: &[R; Z4C_FIELDS], m: &Z4cMatter<R>, p: &Z4cParams<R>, chi_floor: R) -> [R; Z4C_FIELDS] {
    if p.formulation == Formulation::Ccz4 || p.formulation == Formulation::Z4cc {
        let s = if p.formulation == Formulation::Ccz4 { 0.0 } else { 1.0 };
        return z4_sc_rhs_with(u, d, adv, m, p, s, 1.0, chi_floor);
    }
    // BSSN: Θ = 0, κ₁ = 0 and Γ̃_d in the Ricci tensor; for Z4c these are the stored values, so Z4c is unchanged
    let bssn = p.formulation == Formulation::Bssn;
    use std::f64::consts::PI;
    // the floor matters only next to a black-hole puncture, where χ = ψ⁻⁴ → 0 (and a
    // finite-difference undershoot could make it negative); above it nothing changes
    let chi = u[Z_CHI].max(chi_floor);
    let mut gt = [R::c(0.0); 6];
    let mut at = [R::c(0.0); 6];
    gt.copy_from_slice(&u[Z_GT..Z_GT + 6]);
    at.copy_from_slice(&u[Z_AT..Z_AT + 6]);
    let (khat, theta, alpha) = (u[Z_KHAT], if bssn { R::c(0.0) } else { u[Z_THETA] }, u[Z_ALPHA]);
    let (kappa1, dtheta) = if bssn { (R::c(0.0), [R::c(0.0); 3]) } else { (p.damping.kappa1, d.dtheta) };
    // (with κ₁/α the product with the lapse is κ₁: `Damping::split`)
    let (k_in, k_alpha, k_out) = Damping { kappa1, ..p.damping }.split(alpha);
    let gam = [u[Z_GAM], u[Z_GAM + 1], u[Z_GAM + 2]];
    let beta = [u[Z_BETA], u[Z_BETA + 1], u[Z_BETA + 2]];
    let ktr = khat + R::c(2.0) * theta;
    let gi = inverse(&gt);
    // Full 3×3 copies (see ricci_conformal).
    let (gm, gim, am) = (full(&gt), full(&gi), full(&at));
    let dgm = [full(&d.dgt[0]), full(&d.dgt[1]), full(&d.dgt[2])];
    let g = |i: usize, j: usize| gm[3 * i + j];
    let ginv = |i: usize, j: usize| gim[3 * i + j];
    let a = |i: usize, j: usize| am[3 * i + j];
    let dg = |k: usize, i: usize, j: usize| dgm[k][3 * i + j];

    // Conformal Christoffels Γ̃^k_ij and Γ̃^i_d
    let mut cu = [[[R::c(0.0); 3]; 3]; 3];
    for k in 0..3 {
        for i in 0..3 {
            for j in 0..3 {
                cu[k][i][j] = (0..3).map(|l| R::c(0.5) * ginv(k, l) * (dg(i, l, j) + dg(j, l, i) - dg(l, i, j))).sum();
            }
        }
    }
    let mut gam_d = [R::c(0.0); 3];
    for i in 0..3 {
        gam_d[i] = (0..3).map(|j| (0..3).map(|k| ginv(j, k) * cu[i][j][k]).sum::<R>()).sum();
    }
    // Physical Christoffels Γ^k_ij = Γ̃^k_ij − (1/2χ)(δ^k_i ∂_jχ + δ^k_j ∂_iχ − γ̃_ij γ̃^kl ∂_lχ)
    let dchi = d.dchi;
    let mut cphys = [[[R::c(0.0); 3]; 3]; 3];
    for k in 0..3 {
        let up: R = (0..3).map(|l| ginv(k, l) * dchi[l]).sum();
        for i in 0..3 {
            for j in 0..3 {
                let del = |x: usize, y: usize| if x == y { R::c(1.0) } else { R::c(0.0) };
                cphys[k][i][j] = cu[k][i][j] - (del(k, i) * dchi[j] + del(k, j) * dchi[i] - g(i, j) * up) / (R::c(2.0) * chi);
            }
        }
    }
    // D_iD_jα and its trace with γ^ij = χ γ̃^ij
    let mut ddal = [[R::c(0.0); 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            ddal[i][j] = d.ddalpha[i * 3 + j] - (0..3).map(|k| cphys[k][i][j] * d.dalpha[k]).sum::<R>();
        }
    }
    let lap_alpha: R = chi * (0..3).map(|i| (0..3).map(|j| ginv(i, j) * ddal[i][j]).sum::<R>()).sum::<R>();
    // Ã^ij, Ã^k_j, Ã_ij Ã^ij
    let mut a_up = [[R::c(0.0); 3]; 3];
    let mut a_mix = [[R::c(0.0); 3]; 3]; // Ã^k_j
    for i in 0..3 {
        for j in 0..3 {
            a_mix[i][j] = (0..3).map(|k| ginv(i, k) * a(k, j)).sum();
        }
    }
    for i in 0..3 {
        for j in 0..3 {
            a_up[i][j] = (0..3).map(|k| a_mix[i][k] * ginv(k, j)).sum();
        }
    }
    let aa: R = (0..3).map(|i| (0..3).map(|j| a(i, j) * a_up[i][j]).sum::<R>()).sum();
    // Ricci
    let ric = ricci_conformal(chi, &dchi, &d.ddchi, &gt, &d.dgt, &d.ddgt, if p.ricci_gamma_from_metric() { &gam_d } else { &gam }, &d.dgam);
    let rscalar: R = chi * (0..3).map(|i| (0..3).map(|j| ginv(i, j) * ric[sym6(i, j)]).sum::<R>()).sum::<R>();
    let div_beta = d.dbeta[0][0] + d.dbeta[1][1] + d.dbeta[2][2];

    let mut r = [R::c(0.0); Z4C_FIELDS];
    r[Z_CHI] = R::c(2.0) / R::c(3.0) * chi * (alpha * ktr - div_beta);
    // Trace-free part of X_ij = −D_iD_jα + α(R_ij − 8πS_ij)
    let mut x = [R::c(0.0); 6];
    for (c, &(i, j)) in SYM6.iter().enumerate() {
        x[c] = -ddal[i][j] + alpha * (ric[c] - R::c(8.0) * R::c(PI) * m.s_ij[c]);
    }
    let x_tr: R = (0..3).map(|i| (0..3).map(|j| ginv(i, j) * x[sym6(i, j)]).sum::<R>()).sum();
    for (c, &(i, j)) in SYM6.iter().enumerate() {
        let lie_g: R = (0..3).map(|k| g(i, k) * d.dbeta[j][k] + g(j, k) * d.dbeta[i][k]).sum();
        r[Z_GT + c] = -R::c(2.0) * alpha * a(i, j) + lie_g - R::c(2.0) / R::c(3.0) * g(i, j) * div_beta;
        let aak: R = (0..3).map(|k| a(i, k) * a_mix[k][j]).sum();
        let lie_a: R = (0..3).map(|k| a(i, k) * d.dbeta[j][k] + a(j, k) * d.dbeta[i][k]).sum();
        r[Z_AT + c] = chi * (x[c] - g(i, j) * x_tr / R::c(3.0)) + alpha * (ktr * a(i, j) - R::c(2.0) * aak) + lie_a
            - R::c(2.0) / R::c(3.0) * a(i, j) * div_beta;
    }
    r[Z_KHAT] = -lap_alpha + alpha * (aa + ktr * ktr / R::c(3.0)) + kappa1 * (R::c(1.0) - p.damping.kappa2) * k_alpha * theta
        + R::c(4.0) * R::c(PI) * alpha * (m.s + m.rho);
    if !bssn {
        r[Z_THETA] = R::c(0.5) * alpha * (rscalar - aa + R::c(2.0) / R::c(3.0) * ktr * ktr - R::c(2.0) * k_in * (R::c(2.0) + p.damping.kappa2) * theta - R::c(16.0) * R::c(PI) * m.rho);
        if p.damping.divide_by_lapse {
            r[Z_THETA] -= k_out * (R::c(2.0) + p.damping.kappa2) * theta;
        }
    }
    for i in 0..3 {
        let mut v = R::c(0.0);
        for j in 0..3 {
            v -= R::c(2.0) * a_up[i][j] * d.dalpha[j];
            v += R::c(2.0) * alpha * (-R::c(1.5) * a_up[i][j] * dchi[j] / chi - ginv(i, j) * (R::c(2.0) * d.dkhat[j] + dtheta[j]) / R::c(3.0)
                - R::c(8.0) * R::c(PI) * ginv(i, j) * m.s_i[j]);
            for k in 0..3 {
                v += R::c(2.0) * alpha * cu[i][j][k] * a_up[j][k];
                v += ginv(j, k) * d.ddbeta[j * 3 + k][i] + ginv(i, j) * d.ddbeta[j * 3 + k][k] / R::c(3.0);
            }
        }
        v += R::c(2.0) / R::c(3.0) * gam_d[i] * div_beta;
        v -= (0..3).map(|k| gam_d[k] * d.dbeta[k][i]).sum::<R>();
        v -= R::c(2.0) * k_alpha * kappa1 * (gam[i] - gam_d[i]);
        r[Z_GAM + i] = v;
    }
    match p.gauge.lapse {
        Lapse::OnePlusLog => r[Z_ALPHA] = -R::c(2.0) * alpha * khat,
        Lapse::Harmonic => r[Z_ALPHA] = -alpha * alpha * khat,
        Lapse::Frozen => {}
    }
    if matches!(p.gauge.shift, Shift::Harmonic) {
        // harmonic shift: ∂_t β^i = β^j∂_jβ^i − α γ^ij ∂_jα + α² Γ^i, with γ^ij = χγ̃^ij and
        // Γ^i = γ^jk Γ^i_jk = χΓ̃^i + ½γ̃^ij ∂_jχ (advection added below); same order as z4c.cu
        for i in 0..3 {
            let (mut ga, mut gc) = (R::c(0.0), R::c(0.0));
            for j in 0..3 {
                ga += ginv(i, j) * d.dalpha[j];
                gc += ginv(i, j) * d.dchi[j];
            }
            r[Z_BETA + i] = -alpha * chi * ga + alpha * alpha * (chi * gam[i] + R::c(0.5) * gc);
        }
    } else if let Shift::GammaDriver { eta, coefficient } = p.gauge.shift {
        for i in 0..3 {
            r[Z_BETA + i] = match coefficient {
                DriverCoefficient::One => gam[i] - eta * beta[i],
                DriverCoefficient::ThreeQuarters => R::c(0.75) * gam[i] - eta * beta[i],
            };
        }
    }
    for f in 0..Z4C_FIELDS {
        let frozen = (f == Z_ALPHA && matches!(p.gauge.lapse, Lapse::Frozen)) || (f >= Z_BETA && matches!(p.gauge.shift, Shift::Frozen)) || (f == Z_THETA && bssn);
        if !frozen {
            r[f] += adv[f];
        }
    }
    r
}

#[inline(always)]
pub fn z4_sc_rhs_with<R: Real>(u: &[R; Z4C_FIELDS], d: &Z4cDerivs<R>, adv: &[R; Z4C_FIELDS], m: &Z4cMatter<R>, p: &Z4cParams<R>, s0: f64, c: f64, chi_floor: R) -> [R; Z4C_FIELDS] {
    let (s, c) = (R::c(s0), R::c(c));
    use std::f64::consts::PI;
    let chi = u[Z_CHI].max(chi_floor);
    let mut gt = [R::c(0.0); 6];
    let mut at = [R::c(0.0); 6];
    gt.copy_from_slice(&u[Z_GT..Z_GT + 6]);
    at.copy_from_slice(&u[Z_AT..Z_AT + 6]);
    let (khat, theta, alpha) = (u[Z_KHAT], u[Z_THETA], u[Z_ALPHA]);
    let ghat = [u[Z_GAM], u[Z_GAM + 1], u[Z_GAM + 2]];
    let beta = [u[Z_BETA], u[Z_BETA + 1], u[Z_BETA + 2]];
    // the paper's K and its gradient
    let kd = khat + R::c(2.0) * (R::c(1.0) - s) * theta;
    let dkd: [R; 3] = std::array::from_fn(|j| d.dkhat[j] + R::c(2.0) * (R::c(1.0) - s) * d.dtheta[j]);
    let gi = inverse(&gt);
    let (gm, gim, am) = (full(&gt), full(&gi), full(&at));
    let g = |i: usize, j: usize| gm[3 * i + j];
    let ginv = |i: usize, j: usize| gim[3 * i + j];
    let a = |i: usize, j: usize| am[3 * i + j];
    let dgm = [full(&d.dgt[0]), full(&d.dgt[1]), full(&d.dgt[2])];
    let dg = |k: usize, i: usize, j: usize| dgm[k][3 * i + j];
    let ddg = |k: usize, l: usize, i: usize, j: usize| d.ddgt[k * 3 + l][sym6(i, j)];
    let (dchi, dal) = (d.dchi, d.dalpha);
    let ddchi = |i: usize, j: usize| d.ddchi[i * 3 + j];
    let ddal = |i: usize, j: usize| d.ddalpha[i * 3 + j];
    // Γ̃_kij = ½(∂_i γ̃_jk + ∂_j γ̃_ik − ∂_k γ̃_ij) (first index lowered), Γ̃^k_ij, Γ̃^i = γ̃^jk Γ̃^i_jk
    let mut cl = [[[R::c(0.0); 3]; 3]; 3];
    for k in 0..3 {
        for i in 0..3 {
            for j in 0..3 {
                cl[k][i][j] = R::c(0.5) * (dg(i, j, k) + dg(j, i, k) - dg(k, i, j));
            }
        }
    }
    let mut cu = [[[R::c(0.0); 3]; 3]; 3];
    for k in 0..3 {
        for i in 0..3 {
            for j in 0..3 {
                cu[k][i][j] = (0..3).map(|l| ginv(k, l) * cl[l][i][j]).sum();
            }
        }
    }
    let gtd: [R; 3] = std::array::from_fn(|i| (0..3).map(|j| (0..3).map(|k| ginv(j, k) * cu[i][j][k]).sum::<R>()).sum());
    let zt: [R; 3] = std::array::from_fn(|i| R::c(0.5) * (ghat[i] - gtd[i]));
    let gq = |q: R| -> [R; 3] { std::array::from_fn(|i| q * ghat[i] + (R::c(1.0) - q) * gtd[i]) };
    let (ghat_c, ghat_sc) = (gq(c), gq(s * c));
    // R̂_ij = χ R_ij + (Z terms), the paper's eq. for R̂
    let lap_chi_part: R = (0..3).map(|k| (0..3).map(|l| ginv(k, l) * (ddchi(k, l) - R::c(1.5) * dchi[k] * dchi[l] / chi)).sum::<R>()).sum();
    let gc_dchi: R = (0..3).map(|k| ghat_c[k] * dchi[k]).sum();
    let mut rhat = [[R::c(0.0); 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let mut conf = R::c(0.0);
            for k in 0..3 {
                for l in 0..3 {
                    conf -= R::c(0.5) * ginv(k, l) * ddg(k, l, i, j);
                }
                conf += R::c(0.5) * (g(k, i) * d.dgam[j][k] + g(k, j) * d.dgam[i][k]);
                conf += R::c(0.5) * (cl[i][j][k] + cl[j][i][k]) * ghat_c[k];
            }
            for k in 0..3 {
                for l in 0..3 {
                    let mut t = R::c(0.0);
                    for mm in 0..3 {
                        t += cu[mm][k][i] * cl[mm][l][j] + cu[mm][k][i] * cl[j][mm][l] + cu[mm][k][j] * cl[i][mm][l];
                    }
                    conf += ginv(k, l) * t;
                }
            }
            let chi_part = R::c(0.5)
                * (ddchi(i, j) - R::c(0.5) * dchi[i] * dchi[j] / chi + g(i, j) * lap_chi_part
                    - (0..3).map(|k| cu[k][i][j] * dchi[k]).sum::<R>()
                    - g(i, j) * gc_dchi);
            rhat[i][j] = chi * conf + chi_part;
        }
    }
    let tr_rhat: R = (0..3).map(|i| (0..3).map(|j| ginv(i, j) * rhat[i][j]).sum::<R>()).sum();
    // Ã^k_j, Ã^ij, Ã_ij Ã^ij
    let mut a_mix = [[R::c(0.0); 3]; 3];
    let mut a_up = [[R::c(0.0); 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            a_mix[i][j] = (0..3).map(|k| ginv(i, k) * a(k, j)).sum();
        }
    }
    for i in 0..3 {
        for j in 0..3 {
            a_up[i][j] = (0..3).map(|k| a_mix[i][k] * ginv(k, j)).sum();
        }
    }
    let aa: R = (0..3).map(|i| (0..3).map(|j| a(i, j) * a_up[i][j]).sum::<R>()).sum();
    let div_beta = d.dbeta[0][0] + d.dbeta[1][1] + d.dbeta[2][2];
    let k2 = p.damping.kappa2;
    // k1: inside the brackets that α multiplies; k_out: κ₁/α's own terms, already multiplied (`Damping::split`)
    let (k1, _, k_out) = p.damping.split(alpha);

    let mut r = [R::c(0.0); Z4C_FIELDS];
    r[Z_CHI] = R::c(2.0) / R::c(3.0) * chi * (alpha * (kd + R::c(2.0) * s * theta) - div_beta);
    // Θ
    let zt_term: R = (0..3).map(|i| zt[i] * (alpha * dchi[i] - chi * dal[i])).sum();
    let mut dtheta = alpha
        * (kd * kd / R::c(3.0) - (R::c(1.0) - R::c(4.0) / R::c(3.0) * s) * kd * theta - k1 * (R::c(2.0) + k2) * theta - R::c(2.0) / R::c(3.0) * s * theta * theta - R::c(0.5) * aa + R::c(0.5) * tr_rhat)
        + zt_term
        - R::c(8.0) * R::c(PI) * alpha * m.rho;
    // the paper's K
    let damp_k_of = |k: R| if s0 == 0.0 { -R::c(3.0) * k * (R::c(1.0) + k2) } else { k * (R::c(1.0) - k2) };
    let damp_k = damp_k_of(k1);
    let zt_dchi: R = (0..3).map(|i| zt[i] * dchi[i]).sum();
    let mut lap = R::c(0.0);
    for i in 0..3 {
        lap += chi * ghat_sc[i] * dal[i];
        for j in 0..3 {
            lap += ginv(i, j) * (-chi * ddal(i, j) + R::c(0.5) * dchi[i] * dal[j] + alpha * (R::c(1.0) - s) * rhat[i][j]);
        }
    }
    let mut dk = alpha
        * ((R::c(1.0) - R::c(2.0) / R::c(3.0) * s) * kd * kd - R::c(2.0) * (R::c(1.0) - R::c(5.0) / R::c(3.0) * s) * kd * theta + damp_k * theta + R::c(4.0) / R::c(3.0) * s * theta * theta + s * aa
            + R::c(2.0) * (R::c(1.0) - s) * c * zt_dchi)
        + lap
        + R::c(4.0) * R::c(PI) * alpha * (m.s + m.rho - R::c(4.0) * (R::c(1.0) - s) * m.rho);
    if p.damping.divide_by_lapse {
        dtheta -= k_out * (R::c(2.0) + k2) * theta;
        dk += damp_k_of(k_out) * theta;
    }
    r[Z_THETA] = dtheta;
    r[Z_KHAT] = dk - R::c(2.0) * (R::c(1.0) - s) * dtheta;
    // γ̃ and Ã
    let mut x = [[R::c(0.0); 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let zc: R = (0..3).map(|k| zt[k] * (g(k, i) * dchi[j] + g(k, j) * dchi[i])).sum();
            x[i][j] = chi * (-ddal(i, j) + (0..3).map(|k| cu[k][i][j] * dal[k]).sum::<R>()) - R::c(0.5) * (dchi[i] * dal[j] + dchi[j] * dal[i])
                + c * alpha * zc
                + alpha * rhat[i][j]
                - R::c(8.0) * R::c(PI) * alpha * chi * m.s_ij[sym6(i, j)];
        }
    }
    let x_tr: R = (0..3).map(|i| (0..3).map(|j| ginv(i, j) * x[i][j]).sum::<R>()).sum();
    for (cc, &(i, j)) in SYM6.iter().enumerate() {
        let lie_g: R = (0..3).map(|k| g(i, k) * d.dbeta[j][k] + g(j, k) * d.dbeta[i][k]).sum();
        r[Z_GT + cc] = -R::c(2.0) * alpha * a(i, j) + lie_g - R::c(2.0) / R::c(3.0) * g(i, j) * div_beta;
        let aak: R = (0..3).map(|k| a(i, k) * a_mix[k][j]).sum();
        let lie_a: R = (0..3).map(|k| a(i, k) * d.dbeta[j][k] + a(j, k) * d.dbeta[i][k]).sum();
        r[Z_AT + cc] = alpha * (-R::c(2.0) * aak + (kd - R::c(2.0) * (R::c(1.0) - s) * theta) * a(i, j)) + lie_a - R::c(2.0) / R::c(3.0) * a(i, j) * div_beta
            + (x[i][j] - g(i, j) * x_tr / R::c(3.0));
    }
    // Γ̂
    for i in 0..3 {
        let mut v = R::c(0.0);
        for j in 0..3 {
            for k in 0..3 {
                v += R::c(2.0) * alpha * cu[i][j][k] * a_up[j][k];
                v += ginv(j, k) * d.ddbeta[j * 3 + k][i] + ginv(i, j) * d.ddbeta[j * 3 + k][k] / R::c(3.0);
            }
            v += R::c(2.0) * alpha * (-R::c(1.5) * a_up[i][j] * dchi[j] / chi + ginv(i, j) * ((R::c(1.0) - R::c(4.0) / R::c(3.0) * s) * d.dtheta[j] - R::c(2.0) / R::c(3.0) * dkd[j]));
            v -= R::c(2.0) * c * theta * ginv(i, j) * dal[j] + R::c(2.0) * a_up[i][j] * dal[j];
            v -= ghat_c[j] * d.dbeta[j][i];
        }
        v -= R::c(2.0) * alpha * c * (R::c(2.0) / R::c(3.0) * kd + R::c(4.0) / R::c(3.0) * s * theta + k1) * zt[i];
        if p.damping.divide_by_lapse {
            v -= R::c(2.0) * c * k_out * zt[i];
        }
        v -= (0..3).map(|j| R::c(16.0) * R::c(PI) * alpha * ginv(i, j) * m.s_i[j]).sum::<R>();
        v += R::c(2.0) / R::c(3.0) * ghat_c[i] * div_beta;
        r[Z_GAM + i] = v;
    }
    // gauge: as in z4c_rhs (the slicing uses K − 2(1 − s)Θ = K̂ in both cases)
    match p.gauge.lapse {
        Lapse::OnePlusLog => r[Z_ALPHA] = -R::c(2.0) * alpha * khat,
        Lapse::Harmonic => r[Z_ALPHA] = -alpha * alpha * khat,
        Lapse::Frozen => {}
    }
    if matches!(p.gauge.shift, Shift::Harmonic) {
        for i in 0..3 {
            let (mut ga, mut gc) = (R::c(0.0), R::c(0.0));
            for j in 0..3 {
                ga += ginv(i, j) * dal[j];
                gc += ginv(i, j) * dchi[j];
            }
            r[Z_BETA + i] = -alpha * chi * ga + alpha * alpha * (chi * ghat[i] + R::c(0.5) * gc);
        }
    } else if let Shift::GammaDriver { eta, coefficient } = p.gauge.shift {
        for i in 0..3 {
            r[Z_BETA + i] = match coefficient {
                DriverCoefficient::One => ghat[i] - eta * beta[i],
                DriverCoefficient::ThreeQuarters => R::c(0.75) * ghat[i] - eta * beta[i],
            };
        }
    }
    for f in 0..Z4C_FIELDS {
        let frozen = (f == Z_ALPHA && matches!(p.gauge.lapse, Lapse::Frozen)) || (f >= Z_BETA && matches!(p.gauge.shift, Shift::Frozen));
        if !frozen {
            r[f] += adv[f];
        }
    }
    r
}
