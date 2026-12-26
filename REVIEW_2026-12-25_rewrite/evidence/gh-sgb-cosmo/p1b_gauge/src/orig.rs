//! The generalized harmonic equations at one point: the right-hand side of the second-order system with
//! constraint damping, the gauge-source functions, the constraint C_a, and the 3+1 quantities.
//!
//! The equations (all from the papers, not from memory):
//!
//! - Lindblom et al. 2006 (CQG 23, S447, gr-qc/0512093), Eq. (18), the damped GH system of Gundlach et al. 2005
//!   and Pretorius 2005:
//!   ψ^cd ∂_c∂_d ψ_ab = −2∇_(a H_b) + 2ψ^cd ψ^ef (∂_e ψ_ca ∂_f ψ_db − Γ_ace Γ_bdf) + γ₀ [2δ^c_(a t_b) − ψ_ab t^c] C_c,
//!   with Γ_abc = ½(∂_b ψ_ac + ∂_c ψ_ab − ∂_a ψ_bc) (Eq. 3), Γ_a = ψ^bc Γ_abc, C_a = H_a + Γ_a (Eq. 12),
//!   ∇_a H_b = ∂_a H_b − Γ^c_ab H_c, and t^a the future unit normal of the slices.
//! - East & Ripley 2021 (PRD 103, 044040, arXiv:2011.03547), Appendix C, Eq. (C4): the same system as the
//!   g̃ = ĝ = g case of their modified generalized harmonic (MGH) equations, with κ = −γ₀ and ρ = 0. They evolve
//!   {g_ab, ∂_0 g_ab} with fourth-order finite differences and RK4, as here.
//! - Lindblom & Szilágyi 2009 (PRD 80, 084019, arXiv:0904.4873), Eq. (A15): the damped-wave gauge
//!   F_a = μ_L log(γ^p/N) t_a − μ_S N⁻¹ g_ai N^i (γ = det g_ij, N the lapse, N^i the shift, t_a = (−N, 0, 0, 0)).
//!
//! The evolved fields at a point ([`NF`] = 24): ψ_ab (10, [`G`]), Q_ab = ∂_t ψ_ab (10, [`Q`]) and the stored part
//! of the gauge source H_a (4, [`H`], lower index), which is advected with a constant velocity v
//! (∂_t H_a = −v^k ∂_k H_a; v = 0 freezes it). The source the equations use is H_a = stored H_a + F_a(ψ) (the
//! damped-wave part is off with μ_L = μ_S = 0).
//!
//! Solved for ∂_t Q_ab: ψ^tt ∂_t Q_ab + 2ψ^ti ∂_i Q_ab + ψ^ij ∂_i∂_j ψ_ab = S_ab, ψ^tt = −1/N².
//!
//! The arithmetic is written so that the GPU kernel `gh_rhs_point` (gpu/src/gh.cu) repeats it operation by
//! operation (no fused multiply-add there): change both together.

/// Fields per point.
pub const NF: usize = 24;
/// Offset of ψ_ab (10 components, [`SYM4`] order: tt, tx, ty, tz, xx, xy, xz, yy, yz, zz).
pub const G: usize = 0;
/// Offset of Q_ab = ∂_t ψ_ab.
pub const Q: usize = 10;
/// Offset of the stored gauge source H_a (t, x, y, z).
pub const H: usize = 20;
/// The evolved fields' names (output, checkpoints).
pub const FIELD_NAMES: [&str; NF] = [
    "g_tt", "g_tx", "g_ty", "g_tz", "g_xx", "g_xy", "g_xz", "g_yy", "g_yz", "g_zz", "q_tt", "q_tx", "q_ty", "q_tz", "q_xx", "q_xy", "q_xz", "q_yy", "q_yz", "q_zz", "h_t", "h_x", "h_y",
    "h_z",
];

/// The component index of the symmetric pair (a, b), a, b ∈ 0..4.
pub const SYM4: [[usize; 4]; 4] = [[0, 1, 2, 3], [1, 4, 5, 6], [2, 5, 7, 8], [3, 6, 8, 9]];
/// The pair of each of the 10 components.
pub const PAIRS: [(usize, usize); 10] = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)];
/// The spatial symmetric pair (i, j) → 0..6 (xx, xy, xz, yy, yz, zz).
pub const SYM3: [[usize; 3]; 3] = [[0, 1, 2], [1, 3, 4], [2, 4, 5]];

/// Constraint damping and the gauge source.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GhParams {
    /// γ₀ ≥ 0 of Lindblom et al. 2006, Eq. (18) (East & Ripley's κ = −γ₀): the constraints are damped on the
    /// time scale 1/γ₀ (typically γ₀ ~ 1/M).
    pub gamma0: f64,
    /// The damped-wave gauge's μ_L (0: off).
    pub mu_l: f64,
    /// The damped-wave gauge's μ_S (0: off).
    pub mu_s: f64,
    /// The damped-wave gauge's exponent p (½ in Lindblom & Szilágyi's tests).
    pub exponent: f64,
    /// The velocity with which the stored H_a is advected (zero: frozen in time).
    pub velocity: [f64; 3],
}

impl Default for GhParams {
    fn default() -> Self {
        Self { gamma0: 0.0, mu_l: 0.0, mu_s: 0.0, exponent: 0.5, velocity: [0.0; 3] }
    }
}

impl GhParams {
    /// The parameters as 8 numbers (the GPU kernels' constant block): γ₀, μ_L, μ_S, p, v.
    pub fn packed(&self) -> [f64; 8] {
        [self.gamma0, self.mu_l, self.mu_s, self.exponent, self.velocity[0], self.velocity[1], self.velocity[2], 0.0]
    }
}

/// The spatial derivatives at a point, by finite differences.
#[derive(Clone, Copy, Debug)]
pub struct GhDerivs {
    /// ∂_i ψ_ab.
    pub dg: [[f64; 10]; 3],
    /// ∂_i∂_j ψ_ab, (i, j) in [`SYM3`] order.
    pub ddg: [[f64; 10]; 6],
    /// ∂_i Q_ab.
    pub dq: [[f64; 10]; 3],
    /// ∂_i of the stored H_a.
    pub dh: [[f64; 4]; 3],
}

impl Default for GhDerivs {
    fn default() -> Self {
        Self { dg: [[0.0; 10]; 3], ddg: [[0.0; 10]; 6], dq: [[0.0; 10]; 3], dh: [[0.0; 4]; 3] }
    }
}

/// ln x with the operations of `eos_ln` on the GPU ([`numerical_relativity::hydro::eos::ln`]), so that the damped-wave gauge is the
/// same bits on both.
#[inline]
pub fn ln(x: f64) -> f64 {
    numerical_relativity::hydro::eos::ln(x)
}

/// The 3+1 split of ψ_ab and the inverse 4-metric.
#[derive(Clone, Copy, Debug)]
pub struct Split {
    /// g_ab (full 4 × 4).
    pub g: [[f64; 4]; 4],
    /// g^ab.
    pub gi: [[f64; 4]; 4],
    /// γ^ij.
    pub gup: [[f64; 3]; 3],
    /// det γ_ij.
    pub det: f64,
    /// β^i.
    pub beta_up: [f64; 3],
    /// N² and N.
    pub alpha2: f64,
    pub alpha: f64,
}

/// The 3+1 split at a point (ψ from `u[G..G + 10]`).
pub fn split(psi: &[f64]) -> Split {
    let mut g = [[0.0; 4]; 4];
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
    let idet = 1.0 / det;
    let gup = [[cxx * idet, cxy * idet, cxz * idet], [cxy * idet, cyy * idet, cyz * idet], [cxz * idet, cyz * idet, czz * idet]];
    let beta = [g[0][1], g[0][2], g[0][3]];
    let mut beta_up = [0.0; 3];
    for i in 0..3 {
        beta_up[i] = gup[i][0] * beta[0] + gup[i][1] * beta[1] + gup[i][2] * beta[2];
    }
    let bb = beta_up[0] * beta[0] + beta_up[1] * beta[1] + beta_up[2] * beta[2];
    let alpha2 = bb - g[0][0];
    let alpha = alpha2.sqrt();
    let ia2 = 1.0 / alpha2;
    let mut gi = [[0.0; 4]; 4];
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

/// ∂_c g_ab as a 4 × 4 × 4 array: c = 0 from Q, c = i from the differences.
fn dg4(u: &[f64], d: &GhDerivs) -> [[[f64; 4]; 4]; 4] {
    let mut out = [[[0.0; 4]; 4]; 4];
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

/// Γ_cab = ½(∂_a g_cb + ∂_b g_ca − ∂_c g_ab) (Lindblom et al. 2006, Eq. 3: first index lowered).
fn christoffel(dg: &[[[f64; 4]; 4]; 4]) -> [[[f64; 4]; 4]; 4] {
    let mut gam = [[[0.0; 4]; 4]; 4];
    for c in 0..4 {
        for a in 0..4 {
            for b in 0..4 {
                gam[c][a][b] = 0.5 * (dg[a][c][b] + dg[b][c][a] - dg[c][a][b]);
            }
        }
    }
    gam
}

/// The gauge source H_a = stored + F_a and its derivatives ∂_c H_a (`dh[c][a]`).
fn gauge_source(u: &[f64], d: &GhDerivs, p: &GhParams, s: &Split, dg: &[[[f64; 4]; 4]; 4]) -> ([f64; 4], [[f64; 4]; 4]) {
    let mut hh = [0.0; 4];
    let mut dh = [[0.0; 4]; 4];
    for a in 0..4 {
        hh[a] = u[H + a];
        let mut adv = 0.0;
        for k in 0..3 {
            adv -= p.velocity[k] * d.dh[k][a];
        }
        dh[0][a] = adv;
        for k in 0..3 {
            dh[k + 1][a] = d.dh[k][a];
        }
    }
    if p.mu_l != 0.0 || p.mu_s != 0.0 {
        let (alpha, alpha2) = (s.alpha, s.alpha2);
        // ∂_c N = ½ N³ ∂_c g^tt, ∂_c g^tt = −g^ta g^tb ∂_c g_ab
        let mut dalpha = [0.0; 4];
        for c in 0..4 {
            let mut dgtt = 0.0;
            for a in 0..4 {
                for b in 0..4 {
                    dgtt -= s.gi[0][a] * s.gi[0][b] * dg[c][a][b];
                }
            }
            dalpha[c] = 0.5 * alpha * alpha2 * dgtt;
        }
        // β_i β^i = g_tt + N²
        let bb = s.g[0][0] + alpha2;
        let mut lterm = 0.0;
        let mut dl = [0.0; 4];
        if p.mu_l != 0.0 {
            lterm = p.exponent * ln(s.det) - ln(alpha);
            for c in 0..4 {
                let mut dlndet = 0.0;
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
            dh[c][0] += -p.mu_l * (dl[c] * alpha + lterm * dalpha[c]) - p.mu_s * ((dg[c][0][0] + 2.0 * alpha * dalpha[c]) / alpha - bb * dalpha[c] / alpha2);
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

/// Everything the right-hand side and the constraint monitors share.
struct Point {
    s: Split,
    dg: [[[f64; 4]; 4]; 4],
    gam: [[[f64; 4]; 4]; 4],
    /// Γ_c = g^ab Γ_cab.
    trace: [f64; 4],
    hh: [f64; 4],
    dh: [[f64; 4]; 4],
}

fn point(u: &[f64], d: &GhDerivs, p: &GhParams) -> Point {
    let s = split(&u[G..G + 10]);
    let dg = dg4(u, d);
    let gam = christoffel(&dg);
    let mut trace = [0.0; 4];
    for c in 0..4 {
        let mut t = 0.0;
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

/// The constraint C_a = H_a + Γ_a at a point.
pub fn constraint(u: &[f64], d: &GhDerivs, p: &GhParams) -> [f64; 4] {
    let pt = point(u, d, p);
    let mut c = [0.0; 4];
    for a in 0..4 {
        c[a] = pt.hh[a] + pt.trace[a];
    }
    c
}

/// The gauge source H_a the equations use at a point (stored part plus the damped-wave part).
pub fn gauge_source_at(u: &[f64], d: &GhDerivs, p: &GhParams) -> [f64; 4] {
    point(u, d, p).hh
}

/// The time derivative of the [`NF`] fields at a point (without dissipation and boundary conditions).
pub fn rhs_point(u: &[f64], d: &GhDerivs, p: &GhParams) -> [f64; NF] {
    let pt = point(u, d, p);
    let s = &pt.s;
    let (gi, dg, gam) = (&s.gi, &pt.dg, &pt.gam);
    // Γ^c_ab = g^cd Γ_dab
    let mut gup3 = [[[0.0; 4]; 4]; 4];
    for c in 0..4 {
        for a in 0..4 {
            for b in 0..4 {
                let mut v = 0.0;
                for e in 0..4 {
                    v += gi[c][e] * gam[e][a][b];
                }
                gup3[c][a][b] = v;
            }
        }
    }
    // m[c][e][b] = g^cd g^ef ∂_f g_db, w[c][e][b] = g^cd g^ef Γ_bdf
    let mut m = [[[0.0; 4]; 4]; 4];
    let mut w = [[[0.0; 4]; 4]; 4];
    for c in 0..4 {
        for e in 0..4 {
            for b in 0..4 {
                let (mut mv, mut wv) = (0.0, 0.0);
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
    let mut cc = [0.0; 4];
    for a in 0..4 {
        cc[a] = pt.hh[a] + pt.trace[a];
    }
    let ialpha = 1.0 / s.alpha;
    let t_up = [ialpha, -s.beta_up[0] * ialpha, -s.beta_up[1] * ialpha, -s.beta_up[2] * ialpha];
    let t_dn = [-s.alpha, 0.0, 0.0, 0.0];
    let tc = t_up[0] * cc[0] + t_up[1] * cc[1] + t_up[2] * cc[2] + t_up[3] * cc[3];
    let mut out = [0.0; NF];
    for (k, &(a, b)) in PAIRS.iter().enumerate() {
        // −2∇_(a H_b) = −(∂_a H_b + ∂_b H_a) + 2 Γ^c_ab H_c
        let mut src = -(pt.dh[a][b] + pt.dh[b][a]);
        let mut gh = 0.0;
        for c in 0..4 {
            gh += gup3[c][a][b] * pt.hh[c];
        }
        src += 2.0 * gh;
        // 2 g^cd g^ef (∂_e g_ca ∂_f g_db − Γ_ace Γ_bdf)
        let mut quad = 0.0;
        for c in 0..4 {
            for e in 0..4 {
                quad += dg[e][c][a] * m[c][e][b] - gam[a][c][e] * w[c][e][b];
            }
        }
        src += 2.0 * quad;
        // γ₀ (t_a C_b + t_b C_a − g_ab t^c C_c)
        src += p.gamma0 * (t_dn[a] * cc[b] + t_dn[b] * cc[a] - s.g[a][b] * tc);
        // the principal terms besides ∂_t Q: 2 g^ti ∂_i Q_ab + g^ij ∂_i∂_j g_ab
        let mut pr = 2.0 * (gi[0][1] * d.dq[0][k] + gi[0][2] * d.dq[1][k] + gi[0][3] * d.dq[2][k]);
        pr += gi[1][1] * d.ddg[0][k] + 2.0 * gi[1][2] * d.ddg[1][k] + 2.0 * gi[1][3] * d.ddg[2][k] + gi[2][2] * d.ddg[3][k] + 2.0 * gi[2][3] * d.ddg[4][k] + gi[3][3] * d.ddg[5][k];
        // g^tt = −1/N²
        out[Q + k] = -s.alpha2 * (src - pr);
        out[G + k] = u[Q + k];
    }
    // the stored part only is evolved: ∂_t H_a = −v^k ∂_k H_a
    for a in 0..4 {
        let mut adv = 0.0;
        for k in 0..3 {
            adv -= p.velocity[k] * d.dh[k][a];
        }
        out[H + a] = adv;
    }
    out
}

/// ADM quantities at a point: (γ_ij, K_ij, N, β^i), K_ij = −(∂_t γ_ij − D_i β_j − D_j β_i)/(2N) with
/// β_i = g_ti (Lindblom et al. 2006, Eq. 8 for the split).
pub fn adm(u: &[f64], d: &GhDerivs) -> ([f64; 6], [f64; 6], f64, [f64; 3]) {
    let s = split(&u[G..G + 10]);
    let mut gamma = [0.0; 6];
    let mut k = [0.0; 6];
    // spatial Christoffels of the first kind Γ_kij = ½(∂_i γ_kj + ∂_j γ_ki − ∂_k γ_ij)
    let dsp = |i: usize, a: usize, b: usize| d.dg[i][SYM4[a + 1][b + 1]];
    for i in 0..3 {
        for j in i..3 {
            let c = SYM3[i][j];
            gamma[c] = s.g[i + 1][j + 1];
            let dbj = d.dg[i][SYM4[0][j + 1]];
            let dbi = d.dg[j][SYM4[0][i + 1]];
            // D_i β_j + D_j β_i = ∂_i β_j + ∂_j β_i − 2 Γ^k_ij β_k = ∂_i β_j + ∂_j β_i − 2 β^k Γ_kij
            let mut gb = 0.0;
            for kk in 0..3 {
                gb += s.beta_up[kk] * 0.5 * (dsp(i, kk, j) + dsp(j, kk, i) - dsp(kk, i, j));
            }
            k[c] = -(u[Q + SYM4[i + 1][j + 1]] - dbj - dbi + 2.0 * gb) / (2.0 * s.alpha);
        }
    }
    (gamma, k, s.alpha, s.beta_up)
}

/// ψ_ab and Q_ab from ADM data and the time derivatives of lapse and shift: g_tt = −N² + β_iβ^i, g_ti = β_i,
/// ∂_t γ_ij = −2N K_ij + D_i β_j + D_j β_i needs the shift's derivatives, so the caller passes ∂_t γ_ij itself.
pub fn metric_from_adm(gamma: &[f64; 6], beta_up: &[f64; 3], alpha: f64) -> [f64; 10] {
    let gm = |i: usize, j: usize| gamma[SYM3[i][j]];
    let mut beta = [0.0; 3];
    for i in 0..3 {
        beta[i] = gm(i, 0) * beta_up[0] + gm(i, 1) * beta_up[1] + gm(i, 2) * beta_up[2];
    }
    let bb = beta[0] * beta_up[0] + beta[1] * beta_up[1] + beta[2] * beta_up[2];
    let mut psi = [0.0; 10];
    psi[0] = -alpha * alpha + bb;
    for i in 0..3 {
        psi[SYM4[0][i + 1]] = beta[i];
        for j in i..3 {
            psi[SYM4[i + 1][j + 1]] = gm(i, j);
        }
    }
    psi
}

/// The time derivatives ∂_t g_ta that make C_a = 0 for the gauge source `hh` (East & Ripley 2021, Sec. III D: "solving
/// Eq. 1 for ∂_0 g_0a"), given ψ_ab, ∂_t γ_ij (in `q`, the g_ij components; the g_ta components are overwritten) and
/// ∂_i ψ_ab. From Γ_a = g^bc ∂_b g_ac − ½ g^bc ∂_a g_bc:
/// C_i = H_i + g^tt ∂_t g_ti + (known), C_t = H_t + ½ g^tt ∂_t g_tt + (known).
pub fn solve_gauge_time_derivatives(psi: &[f64; 10], q: &mut [f64; 10], dg: &[[f64; 10]; 3], hh: &[f64; 4]) {
    let s = split(psi);
    let gi = &s.gi;
    let d = |c: usize, a: usize, b: usize| if c == 0 { q[SYM4[a][b]] } else { dg[c - 1][SYM4[a][b]] };
    // spatial a = i: everything but the g^tt ∂_t g_ti term
    let mut xi = [0.0; 3];
    for i in 1..4 {
        let mut known = 0.0;
        for j in 1..4 {
            known += gi[0][j] * d(0, i, j);
        }
        for j in 1..4 {
            for c in 0..4 {
                known += gi[j][c] * d(j, i, c);
            }
        }
        for b in 0..4 {
            for c in 0..4 {
                known -= 0.5 * gi[b][c] * d(i, b, c);
            }
        }
        xi[i - 1] = -(hh[i] + known) / gi[0][0];
    }
    // a = t: H_t + ½ g^tt X_t + g^jc ∂_j g_tc − ½ g^ij ∂_t γ_ij = 0
    let mut known = 0.0;
    for j in 1..4 {
        for c in 0..4 {
            known += gi[j][c] * d(j, 0, c);
        }
    }
    for i in 1..4 {
        for j in 1..4 {
            known -= 0.5 * gi[i][j] * d(0, i, j);
        }
    }
    let x0 = -2.0 * (hh[0] + known) / gi[0][0];
    q[0] = x0;
    for i in 0..3 {
        q[SYM4[0][i + 1]] = xi[i];
    }
}
