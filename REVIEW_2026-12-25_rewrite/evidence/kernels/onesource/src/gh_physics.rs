// Made by convert_gh.py from solver/src/spacetime/gh/equations.rs: do not edit.
use super::gh::*;
use super::real::*;

#[derive(Clone, Copy)]
pub struct GhDerivs<R> {
    pub dg: [[R; 10]; 3],
    pub ddg: [[R; 10]; 6],
    pub dq: [[R; 10]; 3],
    pub dh: [[R; 4]; 3],
}

#[derive(Clone, Copy)]
pub struct Split<R> {
    pub g: [[R; 4]; 4],
    pub gi: [[R; 4]; 4],
    pub gup: [[R; 3]; 3],
    pub det: R,
    pub beta_up: [R; 3],
    pub alpha2: R,
    pub alpha: R,
}

#[derive(Clone, Copy)]
pub struct Point<R> {
    s: Split<R>,
    dg: [[[R; 4]; 4]; 4],
    gam: [[[R; 4]; 4]; 4],
    trace: [R; 4],
    hh: [R; 4],
    dh: [[R; 4]; 4],
}

#[inline(always)]
pub fn split<R: Real>(psi: &[R]) -> Split<R> {
    let mut g = [[R::c(0.0); 4]; 4];
    for a in 0..4 {
        for b in 0..4 {
            g[a][b] = psi[SYM4[a][b]];
        }
    }
    let (gxx, gxy, gxz, gyy, gyz, gzz) = (g[1][1], g[1][2], g[1][3], g[2][2], g[2][3], g[3][3]);
    let cxx = gyy * gzz - gyz * gyz;
    let cxy = gxz * gyz - gxy * gzz;
    let cxz = gxy * gyz - gxz * gyy;
    let cyy = gxx * gzz - gxz * gxz;
    let cyz = gxy * gxz - gxx * gyz;
    let czz = gxx * gyy - gxy * gxy;
    let det = gxx * cxx + gxy * cxy + gxz * cxz;
    let idet = R::c(1.0) / det;
    let gup = [[cxx * idet, cxy * idet, cxz * idet], [cxy * idet, cyy * idet, cyz * idet], [cxz * idet, cyz * idet, czz * idet]];
    let beta = [g[0][1], g[0][2], g[0][3]];
    let mut beta_up = [R::c(0.0); 3];
    for i in 0..3 {
        beta_up[i] = gup[i][0] * beta[0] + gup[i][1] * beta[1] + gup[i][2] * beta[2];
    }
    let bb = beta_up[0] * beta[0] + beta_up[1] * beta[1] + beta_up[2] * beta[2];
    let alpha2 = bb - g[0][0];
    let alpha = alpha2.sqrt();
    let ia2 = R::c(1.0) / alpha2;
    let mut gi = [[R::c(0.0); 4]; 4];
    gi[0][0] = -ia2;
    for i in 0..3 {
        gi[0][i + 1] = beta_up[i] * ia2;
        gi[i + 1][0] = beta_up[i] * ia2;
        for j in 0..3 {
            gi[i + 1][j + 1] = gup[i][j] - beta_up[i] * beta_up[j] * ia2;
        }
    }
    Split { g, gi, gup, det, beta_up, alpha2, alpha }
}

#[inline(always)]
pub fn dg4<R: Real>(u: &[R], d: &GhDerivs<R>) -> [[[R; 4]; 4]; 4] {
    let mut out = [[[R::c(0.0); 4]; 4]; 4];
    for a in 0..4 {
        for b in 0..4 {
            let s = SYM4[a][b];
            out[0][a][b] = u[Q + s];
            for i in 0..3 {
                out[i + 1][a][b] = d.dg[i][s];
            }
        }
    }
    out
}

#[inline(always)]
pub fn christoffel<R: Real>(dg: &[[[R; 4]; 4]; 4]) -> [[[R; 4]; 4]; 4] {
    let mut gam = [[[R::c(0.0); 4]; 4]; 4];
    for c in 0..4 {
        for a in 0..4 {
            for b in 0..4 {
                gam[c][a][b] = R::c(0.5) * (dg[a][c][b] + dg[b][c][a] - dg[c][a][b]);
            }
        }
    }
    gam
}

#[inline(always)]
pub fn gauge_source<R: Real>(u: &[R], d: &GhDerivs<R>, p: &GhParams<R>, s: &Split<R>, dg: &[[[R; 4]; 4]; 4]) -> ([R; 4], [[R; 4]; 4]) {
    let mut hh = [R::c(0.0); 4];
    let mut dh = [[R::c(0.0); 4]; 4];
    for a in 0..4 {
        hh[a] = u[H + a];
        let mut adv = R::c(0.0);
        for k in 0..3 {
            adv -= p.velocity[k] * d.dh[k][a];
        }
        dh[0][a] = adv;
        for k in 0..3 {
            dh[k + 1][a] = d.dh[k][a];
        }
    }
    if p.with_l || p.with_s {
        let (alpha, alpha2) = (s.alpha, s.alpha2);
        // ∂_c N = ½ N³ ∂_c g^tt, ∂_c g^tt = −g^ta g^tb ∂_c g_ab
        let mut dalpha = [R::c(0.0); 4];
        for c in 0..4 {
            let mut dgtt = R::c(0.0);
            for a in 0..4 {
                for b in 0..4 {
                    dgtt -= s.gi[0][a] * s.gi[0][b] * dg[c][a][b];
                }
            }
            dalpha[c] = R::c(0.5) * alpha * alpha2 * dgtt;
        }
        // β_i β^i = g_tt + N²
        let bb = s.g[0][0] + alpha2;
        let mut lterm = R::c(0.0);
        let mut dl = [R::c(0.0); 4];
        if p.with_l {
            lterm = p.exponent * R::ln(s.det) - R::ln(alpha);
            for c in 0..4 {
                let mut dlndet = R::c(0.0);
                for i in 0..3 {
                    for j in 0..3 {
                        dlndet += s.gup[i][j] * dg[c][i + 1][j + 1];
                    }
                }
                dl[c] = p.exponent * dlndet - dalpha[c] / alpha;
            }
        }
        hh[0] += -p.mu_l * lterm * alpha - p.mu_s * bb / alpha;
        for c in 0..4 {
            dh[c][0] += -p.mu_l * (dl[c] * alpha + lterm * dalpha[c]) - p.mu_s * ((dg[c][0][0] + R::c(2.0) * alpha * dalpha[c]) / alpha - bb * dalpha[c] / alpha2);
        }
        for j in 1..4 {
            hh[j] += -p.mu_s * s.g[0][j] / alpha;
            for c in 0..4 {
                dh[c][j] += -p.mu_s * (dg[c][0][j] / alpha - s.g[0][j] * dalpha[c] / alpha2);
            }
        }
    }
    (hh, dh)
}

#[inline(always)]
pub fn point<R: Real>(u: &[R], d: &GhDerivs<R>, p: &GhParams<R>) -> Point<R> {
    let s = split(&u[G..G + 10]);
    let dg = dg4(u, d);
    let gam = christoffel(&dg);
    let mut trace = [R::c(0.0); 4];
    for c in 0..4 {
        let mut t = R::c(0.0);
        for a in 0..4 {
            for b in 0..4 {
                t += s.gi[a][b] * gam[c][a][b];
            }
        }
        trace[c] = t;
    }
    let (hh, dh) = gauge_source(u, d, p, &s, &dg);
    Point { s, dg, gam, trace, hh, dh }
}

#[inline(always)]
pub fn rhs_point<R: Real>(u: &[R], d: &GhDerivs<R>, p: &GhParams<R>) -> [R; NF] {
    let pt = point(u, d, p);
    let s = &pt.s;
    let (gi, dg, gam) = (&s.gi, &pt.dg, &pt.gam);
    // Γ^c_ab = g^cd Γ_dab
    let mut gup3 = [[[R::c(0.0); 4]; 4]; 4];
    for c in 0..4 {
        for a in 0..4 {
            for b in 0..4 {
                let mut v = R::c(0.0);
                for e in 0..4 {
                    v += gi[c][e] * gam[e][a][b];
                }
                gup3[c][a][b] = v;
            }
        }
    }
    // m[c][e][b] = g^cd g^ef ∂_f g_db, w[c][e][b] = g^cd g^ef Γ_bdf
    let mut m = [[[R::c(0.0); 4]; 4]; 4];
    let mut w = [[[R::c(0.0); 4]; 4]; 4];
    for c in 0..4 {
        for e in 0..4 {
            for b in 0..4 {
                let (mut mv, mut wv) = (R::c(0.0), R::c(0.0));
                for dd in 0..4 {
                    for f in 0..4 {
                        let gg = gi[c][dd] * gi[e][f];
                        mv += gg * dg[f][dd][b];
                        wv += gg * gam[b][dd][f];
                    }
                }
                m[c][e][b] = mv;
                w[c][e][b] = wv;
            }
        }
    }
    let mut cc = [R::c(0.0); 4];
    for a in 0..4 {
        cc[a] = pt.hh[a] + pt.trace[a];
    }
    let ialpha = R::c(1.0) / s.alpha;
    let t_up = [ialpha, -s.beta_up[0] * ialpha, -s.beta_up[1] * ialpha, -s.beta_up[2] * ialpha];
    let t_dn = [-s.alpha, R::c(0.0), R::c(0.0), R::c(0.0)];
    let tc = t_up[0] * cc[0] + t_up[1] * cc[1] + t_up[2] * cc[2] + t_up[3] * cc[3];
    let mut out = [R::c(0.0); NF];
    for (k, &(a, b)) in PAIRS.iter().enumerate() {
        // −2∇_(a H_b) = −(∂_a H_b + ∂_b H_a) + 2 Γ^c_ab H_c
        let mut src = -(pt.dh[a][b] + pt.dh[b][a]);
        let mut gh = R::c(0.0);
        for c in 0..4 {
            gh += gup3[c][a][b] * pt.hh[c];
        }
        src += R::c(2.0) * gh;
        // 2 g^cd g^ef (∂_e g_ca ∂_f g_db − Γ_ace Γ_bdf)
        let mut quad = R::c(0.0);
        for c in 0..4 {
            for e in 0..4 {
                quad += dg[e][c][a] * m[c][e][b] - gam[a][c][e] * w[c][e][b];
            }
        }
        src += R::c(2.0) * quad;
        // γ₀ (t_a C_b + t_b C_a − g_ab t^c C_c)
        src += p.gamma0 * (t_dn[a] * cc[b] + t_dn[b] * cc[a] - s.g[a][b] * tc);
        // the principal terms besides ∂_t Q: 2 g^ti ∂_i Q_ab + g^ij ∂_i∂_j g_ab
        let mut pr = R::c(2.0) * (gi[0][1] * d.dq[0][k] + gi[0][2] * d.dq[1][k] + gi[0][3] * d.dq[2][k]);
        pr += gi[1][1] * d.ddg[0][k] + R::c(2.0) * gi[1][2] * d.ddg[1][k] + R::c(2.0) * gi[1][3] * d.ddg[2][k] + gi[2][2] * d.ddg[3][k] + R::c(2.0) * gi[2][3] * d.ddg[4][k] + gi[3][3] * d.ddg[5][k];
        // g^tt = −1/N²
        out[Q + k] = -s.alpha2 * (src - pr);
        out[G + k] = u[Q + k];
    }
    // the stored part only is evolved: ∂_t H_a = −v^k ∂_k H_a
    for a in 0..4 {
        let mut adv = R::c(0.0);
        for k in 0..3 {
            adv -= p.velocity[k] * d.dh[k][a];
        }
        out[H + a] = adv;
    }
    out
}
