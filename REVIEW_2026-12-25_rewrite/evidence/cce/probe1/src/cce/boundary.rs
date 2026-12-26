//! The worldtube data of the Cauchy evolution transformed to Bondi-like boundary values of the characteristic
//! system (Bishop et al. 1998, gr-qc/9801070, Sec. 4.3; Barkett et al. 2019, arXiv:1910.09677, Sec. II A, eqs. 20–57;
//! the sequence of the SpECTRE implementation, Moxon et al. 2021, arXiv:2110.08635, and its `BoundaryData.cpp`).
//!
//! Input: the 3+1 metric (γ_ij, β^i, α) on a coordinate sphere of radius R in Cartesian components, with its radial and
//! time derivatives, at the points of a [`Grid`]. Steps:
//!
//! 1. the spacetime metric g_ab, ∂_t g_ab and ∂_i g_ab (angular derivatives spectrally, by ð);
//! 2. the outward unit normal s^i of the sphere in the slice and the null generator
//!    l^a = (n^a + s^a)/(α − γ_ij β^i s^j) (Moxon et al. 2020, arXiv:2007.01339, eqs. 14–16), with ∂_t l^a;
//! 3. the metric in null coordinates (u = t, affine λ along l, the Cauchy angles), g_uλ = −1, g_λλ = g_λA = 0
//!    (eq. 17), its u and λ derivatives (Barkett et al. eqs. 31–32);
//! 4. the Bondi-like areal radius r = (det g_AB / det q_AB)^{1/4} (eq. 18), its derivatives, and the spin-weighted
//!    scalars β = −½ ln ∂_λ r, U, W, J, ∂_r J, Q (eqs. 19–21; ∂²_λ r from the β hypersurface equation) and
//!    (∂_u J)_r, the time derivative at fixed Bondi radius.
//!
//! As in the SpECTRE code, the φ components carry the factors of sin θ that cancel: a lower φ index stands for
//! (1/sin θ) A_φ, an upper one for sin θ A^φ, and the dyad is q_A = (−1, −i), q^A = (−1, −i).

use super::complex::{C64, I};
use super::swsh::Grid;
use numerical_relativity::spacetime::z4c::{inverse, sym6};

/// The 3+1 metric on the worldtube at one time, in Cartesian components, at the points of a [`Grid`].
#[derive(Clone, Debug, Default)]
pub struct CartesianWorldtube {
    /// The coordinate radius of the sphere.
    pub radius: f64,
    pub g: Vec<[f64; 6]>,
    pub dt_g: Vec<[f64; 6]>,
    pub dr_g: Vec<[f64; 6]>,
    pub shift: Vec<[f64; 3]>,
    pub dt_shift: Vec<[f64; 3]>,
    pub dr_shift: Vec<[f64; 3]>,
    pub lapse: Vec<f64>,
    pub dt_lapse: Vec<f64>,
    pub dr_lapse: Vec<f64>,
}

/// Bondi-like boundary values on the worldtube (Cauchy angular coordinates), at the points of a [`Grid`].
#[derive(Clone, Debug, Default)]
pub struct BondiBoundary {
    /// The Bondi-like radius R of the worldtube and ∂_u R along it.
    pub r: Vec<f64>,
    pub du_r: Vec<f64>,
    pub beta: Vec<f64>,
    /// U (spin 1), ∂_r U (spin 1), Q (spin 1).
    pub u: Vec<C64>,
    pub dr_u: Vec<C64>,
    pub q: Vec<C64>,
    pub w: Vec<f64>,
    /// J (spin 2), ∂_r J, and (∂_u J) at fixed Bondi radius.
    pub j: Vec<C64>,
    pub dr_j: Vec<C64>,
    pub du_j: Vec<C64>,
}

/// −Re ð f and −Im ð f of a real function: ∂_θ f and (1/sin θ) ∂_φ f.
fn angular_gradient(grid: &Grid, f: &[f64]) -> Vec<[f64; 2]> {
    let c: Vec<C64> = f.iter().map(|&v| C64::real(v)).collect();
    grid.eth(0, &c).iter().map(|e| [-e.re, -e.im]).collect()
}

/// Inverse of a symmetric 4 × 4 matrix (row-major), by Gauss–Jordan elimination.
fn inverse4(m: &[[f64; 4]; 4]) -> [[f64; 4]; 4] {
    let mut a = super::radial::Matrix::zeros(4);
    for i in 0..4 {
        for j in 0..4 {
            a.set(i, j, m[i][j]);
        }
    }
    let inv = a.inverse();
    let mut out = [[0.0; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            out[i][j] = 0.5 * (inv.at(i, j) + inv.at(j, i));
        }
    }
    out
}

/// The Bondi-like boundary values of worldtube data (see the module's description).
pub fn bondi_boundary(grid: &Grid, wt: &CartesianWorldtube) -> BondiBoundary {
    let n = grid.size();
    let rad = wt.radius;
    // angular derivatives of every input field
    let comp = |v: &Vec<[f64; 6]>, c: usize| v.iter().map(|x| x[c]).collect::<Vec<f64>>();
    let comp3 = |v: &Vec<[f64; 3]>, c: usize| v.iter().map(|x| x[c]).collect::<Vec<f64>>();
    let ang_g: Vec<Vec<[f64; 2]>> = (0..6).map(|c| angular_gradient(grid, &comp(&wt.g, c))).collect();
    let ang_b: Vec<Vec<[f64; 2]>> = (0..3).map(|c| angular_gradient(grid, &comp3(&wt.shift, c))).collect();
    let ang_a = angular_gradient(grid, &wt.lapse);

    // per-point first stage: everything up to the null metric and l
    struct P1 {
        jac: [[f64; 3]; 3],
        g4: [[f64; 4]; 4],
        dt4: [[f64; 4]; 4],
        phi: [[[f64; 4]; 4]; 3],
        l: [f64; 4],
        dl: [f64; 4],
    }
    let stage1: Vec<P1> = (0..n)
        .map(|p| {
            let (th, ph) = (grid.theta[p], grid.phi[p]);
            let (st, ct, sp, cp) = (th.sin(), th.cos(), ph.sin(), ph.cos());
            // ∂x^i/∂(r, θ, φ/sin θ) and ∂(r, θ, sin θ φ)/∂x^i
            let jac = [[st * cp, st * sp, ct], [rad * ct * cp, rad * ct * sp, -rad * st], [-rad * sp, rad * cp, 0.0]];
            let inv = [[st * cp, ct * cp / rad, -sp / rad], [st * sp, ct * sp / rad, cp / rad], [ct, -st / rad, 0.0]];
            let g = wt.g[p];
            let (b, a) = (wt.shift[p], wt.lapse[p]);
            let (dtg, dtb, dta) = (wt.dt_g[p], wt.dt_shift[p], wt.dt_lapse[p]);
            // Cartesian spatial derivatives ∂_k of γ_ij, β^i, α
            let d = |dr: f64, ang: [f64; 2], k: usize| inv[k][0] * dr + inv[k][1] * ang[0] + inv[k][2] * ang[1];
            let dg: [[f64; 6]; 3] = std::array::from_fn(|k| std::array::from_fn(|c| d(wt.dr_g[p][c], ang_g[c][p], k)));
            let db: [[f64; 3]; 3] = std::array::from_fn(|k| std::array::from_fn(|i| d(wt.dr_shift[p][i], ang_b[i][p], k)));
            let da: [f64; 3] = std::array::from_fn(|k| d(wt.dr_lapse[p], ang_a[p], k));
            let gij = |i: usize, j: usize| g[sym6(i, j)];
            let lower: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| gij(i, j) * b[j]).sum());
            let bb: f64 = (0..3).map(|i| lower[i] * b[i]).sum();
            let mut g4 = [[0.0; 4]; 4];
            let mut dt4 = [[0.0; 4]; 4];
            let mut phi = [[[0.0; 4]; 4]; 3];
            g4[0][0] = -a * a + bb;
            dt4[0][0] = -2.0 * a * dta + (0..3).map(|i| (0..3).map(|j| 2.0 * b[i] * gij(i, j) * dtb[j] + b[i] * b[j] * dtg[sym6(i, j)]).sum::<f64>()).sum::<f64>();
            for i in 0..3 {
                g4[0][i + 1] = lower[i];
                g4[i + 1][0] = lower[i];
                let v: f64 = (0..3).map(|j| dtg[sym6(i, j)] * b[j] + gij(i, j) * dtb[j]).sum();
                dt4[0][i + 1] = v;
                dt4[i + 1][0] = v;
                for j in 0..3 {
                    g4[i + 1][j + 1] = gij(i, j);
                    dt4[i + 1][j + 1] = dtg[sym6(i, j)];
                }
            }
            for k in 0..3 {
                let dgk = |i: usize, j: usize| dg[k][sym6(i, j)];
                phi[k][0][0] = -2.0 * a * da[k] + (0..3).map(|i| (0..3).map(|j| 2.0 * b[i] * gij(i, j) * db[k][j] + b[i] * b[j] * dgk(i, j)).sum::<f64>()).sum::<f64>();
                for i in 0..3 {
                    let v: f64 = (0..3).map(|j| dgk(i, j) * b[j] + gij(i, j) * db[k][j]).sum();
                    phi[k][0][i + 1] = v;
                    phi[k][i + 1][0] = v;
                    for j in 0..3 {
                        phi[k][i + 1][j + 1] = dgk(i, j);
                    }
                }
            }
            // the unit normal s^i of the sphere and ∂_t s^i
            let ginv = inverse(&g);
            let gu = |i: usize, j: usize| ginv[sym6(i, j)];
            let nrm = [st * cp, st * sp, ct];
            let norm: f64 = (0..3).map(|i| (0..3).map(|j| gu(i, j) * nrm[i] * nrm[j]).sum::<f64>()).sum::<f64>().sqrt();
            let s: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| gu(i, j) * nrm[j]).sum::<f64>() / norm);
            let ds: [f64; 3] = std::array::from_fn(|i| {
                (0..3).map(|m| (0..3).map(|nn| (0.5 * s[i] * s[m] - gu(i, m)) * s[nn] * dtg[sym6(m, nn)]).sum::<f64>()).sum()
            });
            // l^a = (n^a + s^a)/(α − γ_ij β^i s^j) and ∂_t l^a
            let den = a - (0..3).map(|i| lower[i] * s[i]).sum::<f64>();
            let dden = -dta + (0..3).map(|i| (0..3).map(|j| (dtb[i] * s[j] + b[i] * ds[j]) * gij(i, j) + b[i] * s[j] * dtg[sym6(i, j)]).sum::<f64>()).sum::<f64>();
            // ∂_t(1/den) = −∂_t den / den²: with the sign convention above, dden is −∂_t den
            let d_inv_den = dden / (den * den);
            let mut l = [0.0; 4];
            let mut dl = [0.0; 4];
            l[0] = 1.0 / (a * den);
            dl[0] = (d_inv_den - dta / (a * den)) / a;
            for i in 0..3 {
                l[i + 1] = (s[i] - b[i] / a) / den;
                dl[i + 1] = (ds[i] - dtb[i] / a) / den + b[i] * dta / (a * a * den) + (s[i] - b[i] / a) * d_inv_den;
            }
            P1 { jac, g4, dt4, phi, l, dl }
        })
        .collect();

    // angular derivatives of l^a
    let dl_ang: Vec<Vec<[f64; 2]>> = (0..4).map(|a| angular_gradient(grid, &stage1.iter().map(|x| x.l[a]).collect::<Vec<_>>())).collect();

    // second stage: null metric, its derivatives, r and its derivatives
    struct P2 {
        g_null: [[f64; 4]; 4],
        du_null: [[f64; 4]; 4],
        dl_null: [[f64; 4]; 4],
        ginv_null: [[f64; 4]; 4],
        dl_inv: [[f64; 4]; 4],
        r: f64,
        du_r: f64,
        dlam_r: f64,
    }
    let stage2: Vec<P2> = (0..n)
        .map(|p| {
            let P1 { jac, g4, dt4, phi, l, dl } = &stage1[p];
            let mut gn = [[0.0; 4]; 4];
            let mut dun = [[0.0; 4]; 4];
            gn[0][0] = g4[0][0];
            dun[0][0] = dt4[0][0];
            gn[0][1] = -1.0;
            gn[1][0] = -1.0;
            for aa in 0..2 {
                let (mut v, mut dv) = (0.0, 0.0);
                for i in 0..3 {
                    v += jac[aa + 1][i] * g4[0][i + 1];
                    dv += jac[aa + 1][i] * dt4[0][i + 1];
                }
                gn[0][aa + 2] = v;
                gn[aa + 2][0] = v;
                dun[0][aa + 2] = dv;
                dun[aa + 2][0] = dv;
                for bb in 0..2 {
                    let (mut v, mut dv) = (0.0, 0.0);
                    for i in 0..3 {
                        for j in 0..3 {
                            v += jac[aa + 1][i] * jac[bb + 1][j] * g4[i + 1][j + 1];
                            dv += jac[aa + 1][i] * jac[bb + 1][j] * dt4[i + 1][j + 1];
                        }
                    }
                    gn[aa + 2][bb + 2] = v;
                    dun[aa + 2][bb + 2] = dv;
                }
            }
            // ∂_λ of the null metric (Barkett et al. eq. 31; SpECTRE `dlambda_null_metric_and_inverse`)
            let mut dln = [[0.0; 4]; 4];
            let mut v = l[0] * dt4[0][0] + 2.0 * dl[0] * g4[0][0];
            for i in 0..3 {
                v += l[i + 1] * phi[i][0][0] + 2.0 * dl[i + 1] * g4[i + 1][0];
            }
            dln[0][0] = v;
            for aa in 0..2 {
                let mut v = 0.0;
                for k in 0..3 {
                    v += jac[aa + 1][k] * (dl[0] * g4[k + 1][0] + l[0] * dt4[k + 1][0]);
                }
                for c in 0..4 {
                    v += dl_ang[c][p][aa] * g4[c][0];
                }
                for i in 0..3 {
                    for k in 0..3 {
                        v += jac[aa + 1][k] * (dl[i + 1] * g4[k + 1][i + 1] + l[i + 1] * phi[i][k + 1][0]);
                    }
                }
                dln[0][aa + 2] = v;
                dln[aa + 2][0] = v;
            }
            for aa in 0..2 {
                for bb in aa..2 {
                    let mut v = 0.0;
                    for i in 0..3 {
                        for j in 0..3 {
                            let jj = jac[aa + 1][i] * jac[bb + 1][j];
                            v += l[0] * jj * dt4[i + 1][j + 1];
                            for k in 0..3 {
                                v += l[k + 1] * jj * phi[k][i + 1][j + 1];
                            }
                        }
                    }
                    for i in 0..3 {
                        for c in 0..4 {
                            v += (dl_ang[c][p][aa] * jac[bb + 1][i] + dl_ang[c][p][bb] * jac[aa + 1][i]) * g4[c][i + 1];
                        }
                    }
                    dln[aa + 2][bb + 2] = v;
                    dln[bb + 2][aa + 2] = v;
                }
            }
            // the inverse null metric (scaled for conditioning: angular rows by 1/R)
            let scale = |i: usize| if i > 1 { rad } else { 1.0 };
            let mut sc = [[0.0; 4]; 4];
            for i in 0..4 {
                for j in 0..4 {
                    sc[i][j] = gn[i][j] / (scale(i) * scale(j));
                }
            }
            let si = inverse4(&sc);
            let mut gi = [[0.0; 4]; 4];
            for i in 0..4 {
                for j in 0..4 {
                    gi[i][j] = si[i][j] / (scale(i) * scale(j));
                }
            }
            // ∂_λ of the inverse null metric (the components the boundary values need)
            let mut dli = [[0.0; 4]; 4];
            for aa in 0..2 {
                for bb in 0..2 {
                    let mut v = 0.0;
                    for c in 0..2 {
                        for d in 0..2 {
                            v -= gi[aa + 2][c + 2] * gi[bb + 2][d + 2] * dln[c + 2][d + 2];
                        }
                    }
                    dli[aa + 2][bb + 2] = v;
                }
            }
            for aa in 0..2 {
                let mut v = 0.0;
                for bb in 0..2 {
                    v += gi[aa + 2][bb + 2] * dln[0][bb + 2];
                    for c in 0..2 {
                        v -= gi[aa + 2][bb + 2] * gi[1][c + 2] * dln[c + 2][bb + 2];
                    }
                }
                dli[1][aa + 2] = v;
                dli[aa + 2][1] = v;
            }
            let mut v = -dln[0][0];
            for aa in 0..2 {
                v += 2.0 * gi[1][aa + 2] * dln[0][aa + 2];
                for bb in 0..2 {
                    v -= gi[1][aa + 2] * gi[1][bb + 2] * dln[aa + 2][bb + 2];
                }
            }
            dli[1][1] = v;
            let r = (gn[2][2] * gn[3][3] - gn[2][3] * gn[2][3]).powf(0.25);
            let trace = |m: &[[f64; 4]; 4]| gi[2][2] * m[2][2] + 2.0 * gi[2][3] * m[2][3] + gi[3][3] * m[3][3];
            let du_r = 0.25 * r * trace(&dun);
            let dlam_r = 0.25 * r * trace(&dln);
            P2 { g_null: gn, du_null: dun, dl_null: dln, ginv_null: gi, dl_inv: dli, r, du_r, dlam_r }
        })
        .collect();

    let r: Vec<f64> = stage2.iter().map(|x| x.r).collect();
    let dr_ang = angular_gradient(grid, &r);
    let dlam_r_ang = angular_gradient(grid, &stage2.iter().map(|x| x.dlam_r).collect::<Vec<_>>());
    let q_down = [C64::real(-1.0), -I];
    let q_up = [C64::real(-1.0), -I];

    let mut out = BondiBoundary {
        r: r.clone(),
        du_r: stage2.iter().map(|x| x.du_r).collect(),
        ..Default::default()
    };
    for p in 0..n {
        let P2 { g_null: gn, du_null: dun, dl_null: dln, ginv_null: gi, dl_inv: dli, r, du_r, dlam_r } = &stage2[p];
        let (r, du_r, dlr) = (*r, *du_r, *dlam_r);
        let da_r = dr_ang[p];
        let beta = -0.5 * dlr.ln();
        // U = −(∂_λ r g^{λA} + ∂_B r g^{AB}) q_A / ∂_λ r
        let mut u = C64::ZERO;
        for aa in 0..2 {
            u -= q_down[aa] * gi[1][aa + 2];
            for bb in 0..2 {
                u -= q_down[bb] * (da_r[aa] * gi[aa + 2][bb + 2] / dlr);
            }
        }
        // W
        let mut w = -1.0 + dlr * gi[1][1] - 2.0 * du_r;
        for aa in 0..2 {
            w += 2.0 * da_r[aa] * gi[1][aa + 2];
            for bb in 0..2 {
                w += da_r[aa] * da_r[bb] * gi[aa + 2][bb + 2] / dlr;
            }
        }
        w /= r;
        // J, ∂_r J
        let qq = |m: &[[f64; 4]; 4]| {
            let mut s = C64::ZERO;
            for aa in 0..2 {
                for bb in 0..2 {
                    s += q_up[aa] * q_up[bb] * m[aa + 2][bb + 2];
                }
            }
            s
        };
        let j = qq(gn) * (0.5 / (r * r));
        let dr_j = qq(dln) * (0.5 / (r * r * dlr)) - j * (2.0 / r);
        let k2 = 1.0 + j.norm_sqr();
        // ∂²_λ r from the β hypersurface equation
        let jr = (j.conj() * dr_j + j * dr_j.conj()).re;
        let d2lr = -0.25 * r * (dr_j.norm_sqr() - 0.25 * jr * jr / k2) * dlr * dlr;
        // ∂_λ U, ∂_r U, Q
        let mut dlu = -u * (d2lr / dlr);
        for aa in 0..2 {
            dlu -= q_down[aa] * (dli[1][aa + 2] + d2lr * gi[1][aa + 2] / dlr);
            for bb in 0..2 {
                dlu -= q_down[aa] * (da_r[bb] * dli[aa + 2][bb + 2] / dlr);
                dlu -= q_down[aa] * (dlam_r_ang[p][bb] * gi[aa + 2][bb + 2] / dlr);
            }
        }
        let dr_u = dlu / dlr;
        let q = (j * dlu.conj() + dlu * k2.sqrt()) * (r * r);
        // (∂_u J) at fixed Bondi radius
        let mut du_j = C64::ZERO;
        for aa in 0..2 {
            for bb in 0..2 {
                du_j -= q_up[aa] * q_up[bb] * ((0.5 / (r * r)) * (du_r / dlr * dln[aa + 2][bb + 2] - dun[aa + 2][bb + 2]));
            }
        }
        out.beta.push(beta);
        out.u.push(u);
        out.dr_u.push(dr_u);
        out.q.push(q);
        out.w.push(w);
        out.j.push(j);
        out.dr_j.push(dr_j);
        out.du_j.push(du_j);
    }
    out
}
