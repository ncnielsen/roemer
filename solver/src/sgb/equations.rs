//! The equations of scalar–Gauss–Bonnet gravity at one point, in modified harmonic gauge.
//!
//! East & Ripley 2021 (arXiv:2011.03547) with V = α = 0, in their normalization (no 8π in front of the scalar):
//!
//! - the scalar, Eq. (7): □φ + β′(φ) 𝒢 = 0;
//! - the metric, the trace-reversed Eqs. (9)–(10):
//!   R_ab − ∇_aφ ∇_bφ + (Gauss–Bonnet terms) − (P̂_c^d_ab − ½ g_ab P̂_c^d) ∇_d C^c
//!   − ½κ (n_a C_b + n_b C_a − (1 + ρ) n^c C_c g_ab) = 0;
//! - the constraint, Eq. (1): C^c = H^c + g̃^ab Γ^c_ab, and the auxiliary metrics, Eq. (12): g̃^ab = g^ab − Ã n^a n^b,
//!   ĝ^ab = g^ab − Â n^a n^b.
//!
//! The generalized Kronecker deltas are expanded. With P^ab_cd = ¼ δ^abef_cdij R^ij_ef (the double dual of Riemann up to
//! sign) and B_ab = ∇_a∇_b β, the Gauss–Bonnet terms are
//!
//! 8 (R_cbda B^cd − B R_ab + B_a^c R_bc + B_b^c R_ac) − 4 g_ab R_cd B^cd + 2 g_ab R B − 4 R B_ab,  𝒢 = P^ab_cd R^cd_ab.
//!
//! **Linear in the second time derivatives.** With τ_a = ∂_a t and X_ab = ∂_t² g_ab, Riemann depends on X through
//! δR_abcd = −½ (τ_aτ_c X_bd − τ_bτ_c X_ad − τ_aτ_d X_bc + τ_bτ_d X_ac), so δ𝒢 = −4 P^tbtd X_bd (no square: X enters P^tbtd
//! not at all), and B through τ_aτ_b β′ ∂_t²φ, whose product with δR drops out of the metric equation. The 11 × 11
//! system is therefore exact, and [`tests`](super) checks it against the residual written with the deltas.

use super::linear::{NU, solve};

pub type M4 = [[f64; 4]; 4];

/// The pair (a, b) of each of the 10 components of a symmetric tensor (the order of the generalized harmonic code).
pub const PAIRS: [(usize, usize); 10] = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)];

/// The constants of the formulation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MghParams {
    /// Ã of g̃^ab = g^ab − Ã n^a n^b.
    pub a_tilde: f64,
    /// Â of ĝ^ab = g^ab − Â n^a n^b.
    pub a_hat: f64,
    /// The constraint damping κ (negative: damped; the generalized harmonic code's γ₀ is −κ).
    pub kappa: f64,
    pub rho: f64,
}

impl Default for MghParams {
    /// East & Ripley's auxiliary metrics, no damping (κ = −1/M needs the mass).
    fn default() -> Self {
        Self { a_tilde: 0.2, a_hat: 0.4, kappa: 0.0, rho: 0.0 }
    }
}

/// The fields and their derivatives at a point. Index 0 is t; derivative indices come first.
#[derive(Clone, Copy, Debug)]
pub struct Jet {
    /// g_ab.
    pub g: M4,
    /// ∂_c g_ab as `dg[c][a][b]`.
    pub dg: [M4; 4],
    /// ∂_c∂_d g_ab as `ddg[c][d][a][b]`; the tt entries are the unknowns and [`second_time_derivatives`] ignores them.
    pub ddg: [[M4; 4]; 4],
    /// ∂_a φ.
    pub dphi: [f64; 4],
    /// ∂_a∂_b φ; the tt entry is the unknown, ignored in the same way.
    pub ddphi: M4,
    /// The gauge source H_a (lower index) and ∂_c H_a as `dh[c][a]`.
    pub hh: [f64; 4],
    pub dh: M4,
}

/// g^ab, the lapse N and n^a (n_a = −N τ_a).
pub fn inverse(g: &M4) -> (M4, f64, [f64; 4]) {
    let (gxx, gxy, gxz, gyy, gyz, gzz) = (g[1][1], g[1][2], g[1][3], g[2][2], g[2][3], g[3][3]);
    let cxx = gyy * gzz - gyz * gyz;
    let cxy = gxz * gyz - gxy * gzz;
    let cxz = gxy * gyz - gxz * gyy;
    let cyy = gxx * gzz - gxz * gxz;
    let cyz = gxy * gxz - gxx * gyz;
    let czz = gxx * gyy - gxy * gxy;
    let idet = 1.0 / (gxx * cxx + gxy * cxy + gxz * cxz);
    let gup = [[cxx * idet, cxy * idet, cxz * idet], [cxy * idet, cyy * idet, cyz * idet], [cxz * idet, cyz * idet, czz * idet]];
    let mut b = [0.0; 3];
    for i in 0..3 {
        b[i] = gup[i][0] * g[0][1] + gup[i][1] * g[0][2] + gup[i][2] * g[0][3];
    }
    let n2 = b[0] * g[0][1] + b[1] * g[0][2] + b[2] * g[0][3] - g[0][0];
    let ia2 = 1.0 / n2;
    let mut gi = [[0.0; 4]; 4];
    gi[0][0] = -ia2;
    for i in 0..3 {
        gi[0][i + 1] = b[i] * ia2;
        gi[i + 1][0] = b[i] * ia2;
        for j in 0..3 {
            gi[i + 1][j + 1] = gup[i][j] - b[i] * b[j] * ia2;
        }
    }
    let n = n2.sqrt();
    (gi, n, [-n * gi[0][0], -n * gi[0][1], -n * gi[0][2], -n * gi[0][3]])
}

/// a^ab = g^ac g^bd a_cd.
fn raise2(gi: &M4, a: &M4) -> M4 {
    let mixed = mul(gi, a);
    mul(&mixed, gi)
}

/// Σ_c a_ac b_cb.
fn mul(a: &M4, b: &M4) -> M4 {
    let mut out = [[0.0; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            let mut s = 0.0;
            for c in 0..4 {
                s += a[i][c] * b[c][j];
            }
            out[i][j] = s;
        }
    }
    out
}

/// Σ_ab a_ab b_ab.
fn dot(a: &M4, b: &M4) -> f64 {
    let mut s = 0.0;
    for i in 0..4 {
        for j in 0..4 {
            s += a[i][j] * b[i][j];
        }
    }
    s
}

/// Γ_cab = ½(∂_a g_cb + ∂_b g_ca − ∂_c g_ab).
fn christoffel(dg: &[M4; 4]) -> [M4; 4] {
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

/// The Gauss–Bonnet terms of the metric equation, from R_cbda B^cd, R_ab, R and B_ab.
fn gauss_bonnet_terms(g: &M4, gi: &M4, rb: &M4, ric: &M4, r: f64, b: &M4, b_up: &M4) -> M4 {
    let tr = dot(gi, b);
    let rdb = dot(ric, b_up);
    // B_a^c R_cb
    let x = mul(&mul(b, gi), ric);
    let mut out = [[0.0; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            out[i][j] = 8.0 * (rb[i][j] - tr * ric[i][j] + x[i][j] + x[j][i]) + g[i][j] * (2.0 * r * tr - 4.0 * rdb) - 4.0 * r * b[i][j];
        }
    }
    out
}

/// −(P̂_c^d_ab − ½ g_ab P̂_c^d) ∇_d C^c from dc[d][c] = ∇_d C_c: ĝ_a^c ∇_c C_b symmetrised, the divergence and the trace.
fn gauge_terms(g: &M4, gi: &M4, hat_mixed: &M4, hat_dn: &M4, hat_up: &M4, hat_tr: f64, dc: &M4) -> M4 {
    let div = dot(gi, dc);
    let tr = dot(hat_up, dc) - 0.5 * hat_tr * div;
    let x = mul(hat_mixed, dc);
    let mut out = [[0.0; 4]; 4];
    for a in 0..4 {
        for b in 0..4 {
            out[a][b] = -0.5 * (x[a][b] + x[b][a] - hat_dn[a][b] * div) + 0.5 * g[a][b] * tr;
        }
    }
    out
}

/// What the equations are at a point: matrix · (∂_t² g_ab, ∂_t² φ) + source = 0.
pub struct System {
    pub matrix: [[f64; NU]; NU],
    pub source: [f64; NU],
    /// C_a = H_a + g̃^bc Γ_abc.
    pub constraint: [f64; 4],
}

/// The curvature at a point with the second time derivatives in `j.ddg` taken as given.
pub struct Curvature {
    pub gi: M4,
    pub gam: [M4; 4],
    /// R_abcd.
    pub riem: [[M4; 4]; 4],
    pub ric: M4,
    pub r: f64,
}

pub fn curvature(j: &Jet) -> Curvature {
    let (gi, _, _) = inverse(&j.g);
    let gam = christoffel(&j.dg);
    // Γ^e_ab
    let mut gup = [[[0.0; 4]; 4]; 4];
    for e in 0..4 {
        for a in 0..4 {
            for b in 0..4 {
                let mut s = 0.0;
                for f in 0..4 {
                    s += gi[e][f] * gam[f][a][b];
                }
                gup[e][a][b] = s;
            }
        }
    }
    let mut riem = [[[[0.0; 4]; 4]; 4]; 4];
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                for d in 0..4 {
                    let mut s = 0.5 * (j.ddg[b][c][a][d] + j.ddg[a][d][b][c] - j.ddg[a][c][b][d] - j.ddg[b][d][a][c]);
                    for e in 0..4 {
                        s += gup[e][b][c] * gam[e][a][d] - gup[e][b][d] * gam[e][a][c];
                    }
                    riem[a][b][c][d] = s;
                }
            }
        }
    }
    let mut ric = [[0.0; 4]; 4];
    for b in 0..4 {
        for d in 0..4 {
            let mut s = 0.0;
            for a in 0..4 {
                for c in 0..4 {
                    s += gi[a][c] * riem[a][b][c][d];
                }
            }
            ric[b][d] = s;
        }
    }
    let r = dot(&gi, &ric);
    Curvature { gi, gam, riem, ric, r }
}

impl Curvature {
    /// R^abcd.
    fn raised(&self) -> [[M4; 4]; 4] {
        let mut t = self.riem;
        for pos in 0..4 {
            let mut o = [[[[0.0; 4]; 4]; 4]; 4];
            for a in 0..4 {
                for b in 0..4 {
                    for c in 0..4 {
                        for d in 0..4 {
                            let mut s = 0.0;
                            for e in 0..4 {
                                s += match pos {
                                    0 => self.gi[a][e] * t[e][b][c][d],
                                    1 => self.gi[b][e] * t[a][e][c][d],
                                    2 => self.gi[c][e] * t[a][b][e][d],
                                    _ => self.gi[d][e] * t[a][b][c][e],
                                };
                            }
                            o[a][b][c][d] = s;
                        }
                    }
                }
            }
            t = o;
        }
        t
    }

    /// The Gauss–Bonnet scalar 𝒢 = R_abcd R^abcd − 4 R_ab R^ab + R², and P^tbtd.
    pub fn gauss_bonnet(&self) -> (f64, M4) {
        let up = self.raised();
        let ric_up = raise2(&self.gi, &self.ric);
        let mut k = 0.0;
        for a in 0..4 {
            for b in 0..4 {
                k += dot(&self.riem[a][b], &up[a][b]);
            }
        }
        let gi = &self.gi;
        let mut p = [[0.0; 4]; 4];
        for b in 0..4 {
            for d in 0..4 {
                p[b][d] = up[0][b][0][d] - (gi[0][0] * ric_up[b][d] - gi[0][d] * ric_up[b][0] - gi[b][0] * ric_up[0][d] + gi[b][d] * ric_up[0][0])
                    + 0.5 * self.r * (gi[0][0] * gi[b][d] - gi[0][d] * gi[b][0]);
            }
        }
        (k - 4.0 * dot(&self.ric, &ric_up) + self.r * self.r, p)
    }
}

/// The linear system at a point; `b1` = β′(φ), `b2` = β″(φ).
pub fn system(jet: &Jet, b1: f64, b2: f64, p: &MghParams) -> System {
    let mut j = *jet;
    j.ddg[0][0] = [[0.0; 4]; 4];
    j.ddphi[0][0] = 0.0;
    let g = &j.g;
    let cv = curvature(&j);
    let (gi, gam) = (&cv.gi, &cv.gam);
    let (_, n, nu) = inverse(g);

    // the auxiliary metrics, and ∂_d g̃^ab
    let mut tilde = [[0.0; 4]; 4];
    let mut hat_up = [[0.0; 4]; 4];
    for a in 0..4 {
        for b in 0..4 {
            tilde[a][b] = gi[a][b] - p.a_tilde * nu[a] * nu[b];
            hat_up[a][b] = gi[a][b] - p.a_hat * nu[a] * nu[b];
        }
    }
    // ĝ_a^b = δ_a^b − Â n_a n^b, ĝ_ab = g_ab − Â n_a n_b with n_a = −N τ_a; ĝ = 4 + Â
    let mut hat_mixed = [[0.0; 4]; 4];
    for a in 0..4 {
        hat_mixed[a][a] = 1.0;
    }
    for b in 0..4 {
        hat_mixed[0][b] += p.a_hat * n * nu[b];
    }
    let mut hat_dn = *g;
    hat_dn[0][0] -= p.a_hat * n * n;
    let hat_tr = 4.0 + p.a_hat;

    // C_c and ∇_d C_c (without ∂_t² g)
    let mut cc = [0.0; 4];
    for c in 0..4 {
        cc[c] = j.hh[c] + dot(&tilde, &gam[c]);
    }
    let mut dc = [[0.0; 4]; 4];
    for d in 0..4 {
        let dgi = raise2(gi, &j.dg[d]); // −∂_d g^ab
        let dn = -0.5 * n * n * n * dgi[0][0];
        let mut dnu = [0.0; 4];
        for a in 0..4 {
            dnu[a] = -dn * gi[0][a] + n * dgi[0][a];
        }
        for c in 0..4 {
            let mut s = j.dh[d][c];
            for a in 0..4 {
                for b in 0..4 {
                    let dt = -dgi[a][b] - p.a_tilde * (dnu[a] * nu[b] + nu[a] * dnu[b]);
                    s += dt * gam[c][a][b] + tilde[a][b] * (j.ddg[d][a][c][b] - 0.5 * j.ddg[d][c][a][b]);
                }
            }
            // −Γ^e_dc C_e
            for e in 0..4 {
                for f in 0..4 {
                    s -= gi[e][f] * gam[f][d][c] * cc[e];
                }
            }
            dc[d][c] = s;
        }
    }

    // ∇_a∇_b φ and B_ab = ∇_a∇_b β (without ∂_t² φ)
    let mut hess = [[0.0; 4]; 4];
    let mut b = [[0.0; 4]; 4];
    for a in 0..4 {
        for c in 0..4 {
            let mut s = j.ddphi[a][c];
            for e in 0..4 {
                for f in 0..4 {
                    s -= gi[e][f] * gam[f][a][c] * j.dphi[e];
                }
            }
            hess[a][c] = s;
            b[a][c] = b1 * s + b2 * j.dphi[a] * j.dphi[c];
        }
    }
    let b_up = raise2(gi, &b);
    let mut rb = [[0.0; 4]; 4];
    for i in 0..4 {
        for k in 0..4 {
            let mut s = 0.0;
            for c in 0..4 {
                for d in 0..4 {
                    s += cv.riem[c][i][d][k] * b_up[c][d];
                }
            }
            rb[i][k] = s;
        }
    }
    let (gb, ptt) = cv.gauss_bonnet();

    // the source
    let e_gb = gauss_bonnet_terms(g, gi, &rb, &cv.ric, cv.r, &b, &b_up);
    let e_c = gauge_terms(g, gi, &hat_mixed, &hat_dn, &hat_up, hat_tr, &dc);
    let nc = nu[0] * cc[0] + nu[1] * cc[1] + nu[2] * cc[2] + nu[3] * cc[3];
    let n_dn = [-n, 0.0, 0.0, 0.0];
    let mut source = [0.0; NU];
    for (k, &(a, c)) in PAIRS.iter().enumerate() {
        let damp = -0.5 * p.kappa * (n_dn[a] * cc[c] + n_dn[c] * cc[a] - (1.0 + p.rho) * nc * g[a][c]);
        source[k] = cv.ric[a][c] - j.dphi[a] * j.dphi[c] + e_gb[a][c] + e_c[a][c] + damp;
    }
    source[10] = dot(gi, &hess) + b1 * gb;

    // the columns of ∂_t² g_ab
    let mut matrix = [[0.0; NU]; NU];
    let gtt = gi[0][0];
    for (col, &(p0, q0)) in PAIRS.iter().enumerate() {
        let mut x = [[0.0; 4]; 4];
        x[p0][q0] = 1.0;
        x[q0][p0] = 1.0;
        // X^t_b, B^tc X_cb, X, X^tt, X_ab B^ab
        let mut xt = [0.0; 4];
        let mut bx = [0.0; 4];
        for k in 0..4 {
            for c in 0..4 {
                xt[k] += gi[0][c] * x[c][k];
                bx[k] += b_up[0][c] * x[c][k];
            }
        }
        let tr = dot(gi, &x);
        let xtt = gi[0][0] * xt[0] + gi[0][1] * xt[1] + gi[0][2] * xt[2] + gi[0][3] * xt[3];
        let xb = dot(&x, &b_up);
        let mut dric = [[0.0; 4]; 4];
        let mut drb = [[0.0; 4]; 4];
        for i in 0..4 {
            for k in 0..4 {
                dric[i][k] = -0.5 * gtt * x[i][k];
                drb[i][k] = -0.5 * b_up[0][0] * x[i][k];
            }
        }
        for k in 0..4 {
            dric[0][k] += 0.5 * xt[k];
            dric[k][0] += 0.5 * xt[k];
            drb[0][k] += 0.5 * bx[k];
            drb[k][0] += 0.5 * bx[k];
        }
        dric[0][0] -= 0.5 * tr;
        drb[0][0] -= 0.5 * xb;
        let dr = -(gtt * tr - xtt);
        let d_gb = gauss_bonnet_terms(g, gi, &drb, &dric, dr, &b, &b_up);
        // ∇_d C_c: τ_d (g̃^ta X_ac − ½ τ_c g̃^ab X_ab)
        let mut ddc = [[0.0; 4]; 4];
        for c in 0..4 {
            for a in 0..4 {
                ddc[0][c] += tilde[0][a] * x[a][c];
            }
        }
        ddc[0][0] -= 0.5 * dot(&tilde, &x);
        let d_c = gauge_terms(g, gi, &hat_mixed, &hat_dn, &hat_up, hat_tr, &ddc);
        for (k, &(a, c)) in PAIRS.iter().enumerate() {
            matrix[k][col] = dric[a][c] + d_gb[a][c] + d_c[a][c];
        }
        matrix[10][col] = -4.0 * b1 * dot(&ptt, &x);
    }
    // the column of ∂_t² φ: B_ab = β′ τ_aτ_b
    let mut bt = [[0.0; 4]; 4];
    bt[0][0] = b1;
    let mut bt_up = [[0.0; 4]; 4];
    for a in 0..4 {
        for c in 0..4 {
            bt_up[a][c] = b1 * gi[0][a] * gi[0][c];
        }
    }
    let mut rbt = [[0.0; 4]; 4];
    for i in 0..4 {
        for k in 0..4 {
            for c in 0..4 {
                for d in 0..4 {
                    rbt[i][k] += cv.riem[c][i][d][k] * bt_up[c][d];
                }
            }
        }
    }
    let d_phi = gauss_bonnet_terms(g, gi, &rbt, &cv.ric, cv.r, &bt, &bt_up);
    for (k, &(a, c)) in PAIRS.iter().enumerate() {
        matrix[k][10] = d_phi[a][c];
    }
    matrix[10][10] = gtt;
    System { matrix, source, constraint: cc }
}

/// ∂_t² g_ab (10, the order of [`PAIRS`]) and ∂_t² φ; `None` where the system cannot be solved.
pub fn second_time_derivatives(j: &Jet, b1: f64, b2: f64, p: &MghParams) -> Option<[f64; NU]> {
    let s = system(j, b1, b2, p);
    let mut m = s.matrix;
    let mut r = [0.0; NU];
    for k in 0..NU {
        r[k] = -s.source[k];
    }
    solve(&mut m, &mut r)
}
