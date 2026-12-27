// Z4c right-hand side on the GPU (port module 2). A line-by-line translation
// of solver::z4c::{z4c_rhs, ricci_conformal, advect_upwind4} and of the
// interior part of Z4cGrid::rhs (Sommerfeld mode: plain offsets, interior
// points only; the boundary band follows in module 3). The order of every
// floating-point operation is the CPU's, so with fmad=false the results agree
// bit for bit. Layout: field-major, u[f * npts + p], p = (ix*n + iy)*n + iz.

#define CHI 0
#define GT 1
#define KHAT 7
#define AT 8
#define THETA 14
#define GAM 15
#define ALPHA 18
#define BETA 19
#define NZ4C 22

__device__ const double PI_D = 3.14159265358979323846;

__device__ __forceinline__ int sym6(int i, int j) {
    int a = i <= j ? i : j, b = i <= j ? j : i;
    if (a == 0) return b;          // 00→0, 01→1, 02→2
    if (a == 1) return b + 2;      // 11→3, 12→4
    return 5;
}

__device__ __forceinline__ double det6(const double* s) {
    double xx = s[0], xy = s[1], xz = s[2], yy = s[3], yz = s[4], zz = s[5];
    return xx * (yy * zz - yz * yz) - xy * (xy * zz - yz * xz) + xz * (xy * yz - yy * xz);
}

__device__ void inverse6(const double* s, double* o) {
    double xx = s[0], xy = s[1], xz = s[2], yy = s[3], yz = s[4], zz = s[5];
    double d = det6(s);
    o[0] = (yy * zz - yz * yz) / d;
    o[1] = (xz * yz - xy * zz) / d;
    o[2] = (xy * yz - xz * yy) / d;
    o[3] = (xx * zz - xz * xz) / d;
    o[4] = (xy * xz - xx * yz) / d;
    o[5] = (xx * yy - xy * xy) / d;
}

__device__ void full6(const double* s, double* m) {
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) m[i * 3 + j] = s[sym6(i, j)];
}

// ---- stencils (q = f*npts + p, s = point stride of the axis) ----
__device__ __forceinline__ double d1(const double* u, long long q, long long s, double h) {
    return (-u[q + 2 * s] + 8.0 * u[q + s] - 8.0 * u[q - s] + u[q - 2 * s]) / (12.0 * h);
}

__device__ double d2(const double* u, long long q, long long sa, long long sb, double h) {
    double h2 = h * h;
    if (sa == sb)
        return (-u[q + 2 * sa] + 16.0 * u[q + sa] - 30.0 * u[q] + 16.0 * u[q - sa] - u[q - 2 * sa]) / (12.0 * h2);
    const double w[5] = {1.0, -8.0, 0.0, 8.0, -1.0};
    double s = 0.0;
    for (int i = 0; i < 5; i++) {
        if (w[i] == 0.0) continue;
        long long bi = q + (i - 2) * sa;
        for (int j = 0; j < 5; j++) {
            if (w[j] == 0.0) continue;
            s += w[i] * w[j] * u[bi + (j - 2) * sb];
        }
    }
    return s / (144.0 * h2);
}

__device__ __forceinline__ double advect_upwind4(const double* u, long long q, long long s, double beta, double h) {
    double d;
    if (beta >= 0.0)
        d = (-3.0 * u[q - s] - 10.0 * u[q] + 18.0 * u[q + s] - 6.0 * u[q + 2 * s] + u[q + 3 * s]) / (12.0 * h);
    else
        d = -(-3.0 * u[q + s] - 10.0 * u[q] + 18.0 * u[q - s] - 6.0 * u[q - 2 * s] + u[q - 3 * s]) / (12.0 * h);
    return beta * d;
}

// ---- Ricci tensor of γ = γ̃/χ (solver::z4c::ricci_conformal) ----
__device__ void ricci_conformal(double chi, const double* dchi, const double* ddchi, const double* gt,
                                const double (*dgt)[6], const double (*ddgt)[6], const double* gam,
                                const double (*dgam)[3], double* out) {
    double gi[6];
    inverse6(gt, gi);
    double gm[9], gim[9], dgm[3][9];
    full6(gt, gm);
    full6(gi, gim);
    for (int k = 0; k < 3; k++) full6(dgt[k], dgm[k]);
#define G(i, j) gm[3 * (i) + (j)]
#define GI(i, j) gim[3 * (i) + (j)]
#define DG(k, i, j) dgm[k][3 * (i) + (j)]
    double c_low[3][3][3], c_up[3][3][3];
    for (int k = 0; k < 3; k++)
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) c_low[k][i][j] = 0.5 * (DG(i, k, j) + DG(j, k, i) - DG(k, i, j));
    for (int k = 0; k < 3; k++)
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) {
                double s = -0.0;
                for (int l = 0; l < 3; l++) s += GI(k, l) * c_low[l][i][j];
                c_up[k][i][j] = s;
            }
    double dd_chi[3][3];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            double s = -0.0;
            for (int k = 0; k < 3; k++) s += c_up[k][i][j] * dchi[k];
            dd_chi[i][j] = ddchi[i * 3 + j] - s;
        }
    double lap_chi = -0.0, grad2 = -0.0;
    for (int l = 0; l < 3; l++) {
        double s = -0.0;
        for (int m = 0; m < 3; m++) s += GI(l, m) * dd_chi[l][m];
        lap_chi += s;
    }
    for (int l = 0; l < 3; l++) {
        double s = -0.0;
        for (int m = 0; m < 3; m++) s += GI(l, m) * dchi[l] * dchi[m];
        grad2 += s;
    }
    for (int c = 0; c < 6; c++) {
        const int I[6] = {0, 0, 0, 1, 1, 2}, J[6] = {0, 1, 2, 1, 2, 2};
        int i = I[c], j = J[c];
        double r = 0.0;
        for (int l = 0; l < 3; l++)
            for (int m = 0; m < 3; m++) r -= 0.5 * GI(l, m) * ddgt[l * 3 + m][c];
        for (int k = 0; k < 3; k++) {
            r += 0.5 * (G(k, i) * dgam[j][k] + G(k, j) * dgam[i][k]);
            r += gam[k] * 0.5 * (c_low[i][j][k] + c_low[j][i][k]);
        }
        for (int l = 0; l < 3; l++)
            for (int m = 0; m < 3; m++) {
                double s = 0.0;
                for (int k = 0; k < 3; k++) {
                    s += c_up[k][l][i] * c_low[j][k][m] + c_up[k][l][j] * c_low[i][k][m];
                    s += c_up[k][i][m] * c_low[k][l][j];
                }
                r += GI(l, m) * s;
            }
        double r_chi = (dd_chi[i][j] + G(i, j) * lap_chi) / (2.0 * chi)
                     - (dchi[i] * dchi[j] + 3.0 * G(i, j) * grad2) / (4.0 * chi * chi);
        out[c] = r + r_chi;
    }
#undef G
#undef GI
#undef DG
}

// ---- pointwise Z4c right-hand side (solver::z4c::z4c_rhs) ----
#define CHI_FLOOR 1e-6  // = numerical_relativity::z4c::CHI_FLOOR

struct Derivs {
    double dchi[3], ddchi[9], dgt[3][6], ddgt[9][6], dkhat[3], dtheta[3], dgam[3][3];
    double dalpha[3], ddalpha[9], dbeta[3][3], ddbeta[9][3];
};
struct Matter { double rho, s_i[3], s_ij[6], s; };

// ---- CCZ4 / Z4cc right-hand side (solver::z4c::z4_sc_rhs_with), line by line; Rust `.sum()` starts
// at -0.0, an explicit `let mut x = 0.0` at +0.0, as in the rest of this file. With matter.
__device__ void z4_sc_rhs(const double* u, const Derivs& d, const double* adv, const Matter& m, double s, double c,
                          double kappa1, double k2, double eta, int evolve_lapse, int harmonic, int evolve_shift, int divide_by_lapse, double* r, double chi_floor) {
    // κ₁/α (solver::damping::Damping::split): k1 inside the brackets that α multiplies, k_out in the terms of its own
    double k1 = divide_by_lapse ? 0.0 : kappa1, k_out = divide_by_lapse ? kappa1 : 0.0;
    double chi = fmax(u[CHI], chi_floor);
    double gt[6], at[6];
    for (int q = 0; q < 6; q++) { gt[q] = u[GT + q]; at[q] = u[AT + q]; }
    double khat = u[KHAT], theta = u[THETA], alpha = u[ALPHA];
    double ghat[3] = {u[GAM], u[GAM + 1], u[GAM + 2]};
    double beta[3] = {u[BETA], u[BETA + 1], u[BETA + 2]};
    double kd = khat + 2.0 * (1.0 - s) * theta;
    double dkd[3];
    for (int j = 0; j < 3; j++) dkd[j] = d.dkhat[j] + 2.0 * (1.0 - s) * d.dtheta[j];
    double gi[6];
    inverse6(gt, gi);
    double gm[9], gim[9], am[9], dgm[3][9];
    full6(gt, gm);
    full6(gi, gim);
    full6(at, am);
    for (int k = 0; k < 3; k++) full6(d.dgt[k], dgm[k]);
#define G(i, j) gm[3 * (i) + (j)]
#define GI(i, j) gim[3 * (i) + (j)]
#define A(i, j) am[3 * (i) + (j)]
#define DG(k, i, j) dgm[k][3 * (i) + (j)]
#define DDG(k, l, i, j) d.ddgt[(k) * 3 + (l)][sym6(i, j)]
#define DDCHI(i, j) d.ddchi[(i) * 3 + (j)]
#define DDAL(i, j) d.ddalpha[(i) * 3 + (j)]
    const double* dchi = d.dchi;
    const double* dal = d.dalpha;
    double cl[3][3][3], cu[3][3][3];
    for (int k = 0; k < 3; k++)
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) cl[k][i][j] = 0.5 * (DG(i, j, k) + DG(j, i, k) - DG(k, i, j));
    for (int k = 0; k < 3; k++)
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) {
                double t = -0.0;
                for (int l = 0; l < 3; l++) t += GI(k, l) * cl[l][i][j];
                cu[k][i][j] = t;
            }
    double gtd[3], zt[3], ghat_c[3], ghat_sc[3];
    for (int i = 0; i < 3; i++) {
        double o = -0.0;
        for (int j = 0; j < 3; j++) {
            double t = -0.0;
            for (int k = 0; k < 3; k++) t += GI(j, k) * cu[i][j][k];
            o += t;
        }
        gtd[i] = o;
    }
    for (int i = 0; i < 3; i++) zt[i] = 0.5 * (ghat[i] - gtd[i]);
    for (int i = 0; i < 3; i++) ghat_c[i] = c * ghat[i] + (1.0 - c) * gtd[i];
    double sc = s * c;
    for (int i = 0; i < 3; i++) ghat_sc[i] = sc * ghat[i] + (1.0 - sc) * gtd[i];
    double lap_chi_part = -0.0;
    for (int k = 0; k < 3; k++) {
        double t = -0.0;
        for (int l = 0; l < 3; l++) t += GI(k, l) * (DDCHI(k, l) - 1.5 * dchi[k] * dchi[l] / chi);
        lap_chi_part += t;
    }
    double gc_dchi = -0.0;
    for (int k = 0; k < 3; k++) gc_dchi += ghat_c[k] * dchi[k];
    double rhat[3][3];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            double conf = 0.0;
            for (int k = 0; k < 3; k++) {
                for (int l = 0; l < 3; l++) conf -= 0.5 * GI(k, l) * DDG(k, l, i, j);
                conf += 0.5 * (G(k, i) * d.dgam[j][k] + G(k, j) * d.dgam[i][k]);
                conf += 0.5 * (cl[i][j][k] + cl[j][i][k]) * ghat_c[k];
            }
            for (int k = 0; k < 3; k++)
                for (int l = 0; l < 3; l++) {
                    double t = 0.0;
                    for (int mm = 0; mm < 3; mm++)
                        t += cu[mm][k][i] * cl[mm][l][j] + cu[mm][k][i] * cl[j][mm][l] + cu[mm][k][j] * cl[i][mm][l];
                    conf += GI(k, l) * t;
                }
            double cd = -0.0;
            for (int k = 0; k < 3; k++) cd += cu[k][i][j] * dchi[k];
            double chi_part = 0.5 * (DDCHI(i, j) - 0.5 * dchi[i] * dchi[j] / chi + G(i, j) * lap_chi_part - cd - G(i, j) * gc_dchi);
            rhat[i][j] = chi * conf + chi_part;
        }
    double tr_rhat = -0.0;
    for (int i = 0; i < 3; i++) {
        double t = -0.0;
        for (int j = 0; j < 3; j++) t += GI(i, j) * rhat[i][j];
        tr_rhat += t;
    }
    double a_mix[3][3], a_up[3][3];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            double t = -0.0;
            for (int k = 0; k < 3; k++) t += GI(i, k) * A(k, j);
            a_mix[i][j] = t;
        }
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            double t = -0.0;
            for (int k = 0; k < 3; k++) t += a_mix[i][k] * GI(k, j);
            a_up[i][j] = t;
        }
    double aa = -0.0;
    for (int i = 0; i < 3; i++) {
        double t = -0.0;
        for (int j = 0; j < 3; j++) t += A(i, j) * a_up[i][j];
        aa += t;
    }
    double div_beta = d.dbeta[0][0] + d.dbeta[1][1] + d.dbeta[2][2];

    for (int f = 0; f < NZ4C; f++) r[f] = 0.0;
    r[CHI] = 2.0 / 3.0 * chi * (alpha * (kd + 2.0 * s * theta) - div_beta);
    double zt_term = -0.0;
    for (int i = 0; i < 3; i++) zt_term += zt[i] * (alpha * dchi[i] - chi * dal[i]);
    double dtheta = alpha * (kd * kd / 3.0 - (1.0 - 4.0 / 3.0 * s) * kd * theta - k1 * (2.0 + k2) * theta - 2.0 / 3.0 * s * theta * theta
                             - 0.5 * aa + 0.5 * tr_rhat)
                  + zt_term
                  - 8.0 * PI_D * alpha * m.rho;
    double damp_k = s == 0.0 ? -3.0 * k1 * (1.0 + k2) : k1 * (1.0 - k2);
    double zt_dchi = -0.0;
    for (int i = 0; i < 3; i++) zt_dchi += zt[i] * dchi[i];
    double lap = 0.0;
    for (int i = 0; i < 3; i++) {
        lap += chi * ghat_sc[i] * dal[i];
        for (int j = 0; j < 3; j++) lap += GI(i, j) * (-chi * DDAL(i, j) + 0.5 * dchi[i] * dal[j] + alpha * (1.0 - s) * rhat[i][j]);
    }
    double dk = alpha * ((1.0 - 2.0 / 3.0 * s) * kd * kd - 2.0 * (1.0 - 5.0 / 3.0 * s) * kd * theta + damp_k * theta + 4.0 / 3.0 * s * theta * theta
                         + s * aa + 2.0 * (1.0 - s) * c * zt_dchi)
              + lap
              + 4.0 * PI_D * alpha * (m.s + m.rho - 4.0 * (1.0 - s) * m.rho);
    if (divide_by_lapse) {
        dtheta -= k_out * (2.0 + k2) * theta;
        dk += (s == 0.0 ? -3.0 * k_out * (1.0 + k2) : k_out * (1.0 - k2)) * theta;
    }
    r[THETA] = dtheta;
    r[KHAT] = dk - 2.0 * (1.0 - s) * dtheta;
    double x[3][3];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            double zc = -0.0;
            for (int k = 0; k < 3; k++) zc += zt[k] * (G(k, i) * dchi[j] + G(k, j) * dchi[i]);
            double cda = -0.0;
            for (int k = 0; k < 3; k++) cda += cu[k][i][j] * dal[k];
            x[i][j] = chi * (-DDAL(i, j) + cda) - 0.5 * (dchi[i] * dal[j] + dchi[j] * dal[i]) + c * alpha * zc + alpha * rhat[i][j]
                    - 8.0 * PI_D * alpha * chi * m.s_ij[sym6(i, j)];
        }
    double x_tr = -0.0;
    for (int i = 0; i < 3; i++) {
        double t = -0.0;
        for (int j = 0; j < 3; j++) t += GI(i, j) * x[i][j];
        x_tr += t;
    }
    const int I[6] = {0, 0, 0, 1, 1, 2}, J[6] = {0, 1, 2, 1, 2, 2};
    for (int q = 0; q < 6; q++) {
        int i = I[q], j = J[q];
        double lie_g = -0.0, aak = -0.0, lie_a = -0.0;
        for (int k = 0; k < 3; k++) lie_g += G(i, k) * d.dbeta[j][k] + G(j, k) * d.dbeta[i][k];
        r[GT + q] = -2.0 * alpha * A(i, j) + lie_g - 2.0 / 3.0 * G(i, j) * div_beta;
        for (int k = 0; k < 3; k++) aak += A(i, k) * a_mix[k][j];
        for (int k = 0; k < 3; k++) lie_a += A(i, k) * d.dbeta[j][k] + A(j, k) * d.dbeta[i][k];
        r[AT + q] = alpha * (-2.0 * aak + (kd - 2.0 * (1.0 - s) * theta) * A(i, j)) + lie_a - 2.0 / 3.0 * A(i, j) * div_beta
                  + (x[i][j] - G(i, j) * x_tr / 3.0);
    }
    for (int i = 0; i < 3; i++) {
        double v = 0.0;
        for (int j = 0; j < 3; j++) {
            for (int k = 0; k < 3; k++) {
                v += 2.0 * alpha * cu[i][j][k] * a_up[j][k];
                v += GI(j, k) * d.ddbeta[j * 3 + k][i] + GI(i, j) * d.ddbeta[j * 3 + k][k] / 3.0;
            }
            v += 2.0 * alpha * (-1.5 * a_up[i][j] * dchi[j] / chi + GI(i, j) * ((1.0 - 4.0 / 3.0 * s) * d.dtheta[j] - 2.0 / 3.0 * dkd[j]));
            v -= 2.0 * c * theta * GI(i, j) * dal[j] + 2.0 * a_up[i][j] * dal[j];
            v -= ghat_c[j] * d.dbeta[j][i];
        }
        v -= 2.0 * alpha * c * (2.0 / 3.0 * kd + 4.0 / 3.0 * s * theta + k1) * zt[i];
        if (divide_by_lapse) v -= 2.0 * c * k_out * zt[i];
        {
            double t = -0.0;
            for (int j = 0; j < 3; j++) t += 16.0 * PI_D * alpha * GI(i, j) * m.s_i[j];
            v -= t;
        }
        v += 2.0 / 3.0 * ghat_c[i] * div_beta;
        r[GAM + i] = v;
    }
    if (evolve_lapse) r[ALPHA] = harmonic ? -alpha * alpha * khat : -2.0 * alpha * khat;
    if (evolve_shift == 2) {
        for (int i = 0; i < 3; i++) {
            double ga = 0.0, gc = 0.0;
            for (int j = 0; j < 3; j++) {
                ga += GI(i, j) * dal[j];
                gc += GI(i, j) * dchi[j];
            }
            r[BETA + i] = -alpha * chi * ga + alpha * alpha * (chi * ghat[i] + 0.5 * gc);
        }
    } else if (evolve_shift == 3) {
        for (int i = 0; i < 3; i++) r[BETA + i] = ghat[i] - eta * beta[i];
    } else if (evolve_shift) {
        for (int i = 0; i < 3; i++) r[BETA + i] = 0.75 * ghat[i] - eta * beta[i];
    }
    for (int f = 0; f < NZ4C; f++) {
        bool frozen = (f == ALPHA && !evolve_lapse) || (f >= BETA && !evolve_shift);
        if (!frozen) r[f] += adv[f];
    }
#undef G
#undef GI
#undef A
#undef DG
#undef DDG
#undef DDCHI
#undef DDAL
}

__device__ void z4c_rhs(const double* u, const Derivs& d, const double* adv, const Matter& m,
                        double kappa1, double kappa2, double eta, int evolve_lapse, int harmonic,
                        int evolve_shift, double* r, double chi_floor = CHI_FLOOR) {
    // the flag word `harmonic` is harmonic + 2 × scheme (0 Z4c, 1 CCZ4, 2 Z4cc, 3 BSSN) + 8 × (κ₁ divided by the lapse)
    // + 16 × (the dissipation times √χ: ko_weight) + 32 × (Z4c with the Γ̃^i of the metric in the undifferentiated term of the Ricci tensor)
    int divide_by_lapse = (harmonic >> 3) & 1;
    int ricci_from_metric = (harmonic >> 5) & 1;
    int scheme = (harmonic >> 1) & 3;
    harmonic &= 1;
    if (scheme == 1) { z4_sc_rhs(u, d, adv, m, 0.0, 1.0, kappa1, kappa2, eta, evolve_lapse, harmonic, evolve_shift, divide_by_lapse, r, chi_floor); return; }
    if (scheme == 2) { z4_sc_rhs(u, d, adv, m, 1.0, 1.0, kappa1, kappa2, eta, evolve_lapse, harmonic, evolve_shift, divide_by_lapse, r, chi_floor); return; }
    // BSSN (Scheme::Bssn): Θ = 0, κ₁ = 0 and Γ̃_d in the Ricci tensor; Z4c takes the stored values, unchanged
    bool bssn = scheme == 3;
    double chi = fmax(u[CHI], chi_floor);
    double gt[6], at[6];
    for (int c = 0; c < 6; c++) { gt[c] = u[GT + c]; at[c] = u[AT + c]; }
    double khat = u[KHAT], theta = bssn ? 0.0 : u[THETA], alpha = u[ALPHA];
    if (bssn) kappa1 = 0.0;
    // κ₁/α (solver::damping::Damping::split)
    double k_in = divide_by_lapse ? 0.0 : kappa1, k_alpha = divide_by_lapse ? 1.0 : alpha, k_out = divide_by_lapse ? kappa1 : 0.0;
    double dtheta[3];
    for (int k = 0; k < 3; k++) dtheta[k] = bssn ? 0.0 : d.dtheta[k];
    double gam[3] = {u[GAM], u[GAM + 1], u[GAM + 2]};
    double beta[3] = {u[BETA], u[BETA + 1], u[BETA + 2]};
    double ktr = khat + 2.0 * theta;
    double gi[6];
    inverse6(gt, gi);
    double gm[9], gim[9], am[9], dgm[3][9];
    full6(gt, gm);
    full6(gi, gim);
    full6(at, am);
    for (int k = 0; k < 3; k++) full6(d.dgt[k], dgm[k]);
#define G(i, j) gm[3 * (i) + (j)]
#define GI(i, j) gim[3 * (i) + (j)]
#define A(i, j) am[3 * (i) + (j)]
#define DG(k, i, j) dgm[k][3 * (i) + (j)]
    double cu[3][3][3];
    for (int k = 0; k < 3; k++)
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) {
                double s = -0.0;
                for (int l = 0; l < 3; l++) s += 0.5 * GI(k, l) * (DG(i, l, j) + DG(j, l, i) - DG(l, i, j));
                cu[k][i][j] = s;
            }
    double gam_d[3];
    for (int i = 0; i < 3; i++) {
        double s = -0.0;
        for (int j = 0; j < 3; j++) {
            double t = -0.0;
            for (int k = 0; k < 3; k++) t += GI(j, k) * cu[i][j][k];
            s += t;
        }
        gam_d[i] = s;
    }
    const double* dchi = d.dchi;
    double cphys[3][3][3];
    for (int k = 0; k < 3; k++) {
        double up = -0.0;
        for (int l = 0; l < 3; l++) up += GI(k, l) * dchi[l];
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) {
                double dki = k == i ? 1.0 : 0.0, dkj = k == j ? 1.0 : 0.0;
                cphys[k][i][j] = cu[k][i][j] - (dki * dchi[j] + dkj * dchi[i] - G(i, j) * up) / (2.0 * chi);
            }
    }
    double ddal[3][3];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            double s = -0.0;
            for (int k = 0; k < 3; k++) s += cphys[k][i][j] * d.dalpha[k];
            ddal[i][j] = d.ddalpha[i * 3 + j] - s;
        }
    double lap_alpha;
    {
        double s = -0.0;
        for (int i = 0; i < 3; i++) {
            double t = -0.0;
            for (int j = 0; j < 3; j++) t += GI(i, j) * ddal[i][j];
            s += t;
        }
        lap_alpha = chi * s;
    }
    double a_up[3][3], a_mix[3][3];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            double s = -0.0;
            for (int k = 0; k < 3; k++) s += GI(i, k) * A(k, j);
            a_mix[i][j] = s;
        }
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            double s = -0.0;
            for (int k = 0; k < 3; k++) s += a_mix[i][k] * GI(k, j);
            a_up[i][j] = s;
        }
    double aa = -0.0;
    for (int i = 0; i < 3; i++) {
        double t = -0.0;
        for (int j = 0; j < 3; j++) t += A(i, j) * a_up[i][j];
        aa += t;
    }
    double ric[6];
    ricci_conformal(chi, dchi, d.ddchi, gt, d.dgt, d.ddgt, bssn || ricci_from_metric ? gam_d : gam, d.dgam, ric);
    double rscalar;
    {
        double s = -0.0;
        for (int i = 0; i < 3; i++) {
            double t = -0.0;
            for (int j = 0; j < 3; j++) t += GI(i, j) * ric[sym6(i, j)];
            s += t;
        }
        rscalar = chi * s;
    }
    double div_beta = d.dbeta[0][0] + d.dbeta[1][1] + d.dbeta[2][2];

    for (int f = 0; f < NZ4C; f++) r[f] = 0.0;
    r[CHI] = 2.0 / 3.0 * chi * (alpha * ktr - div_beta);
    const int I[6] = {0, 0, 0, 1, 1, 2}, J[6] = {0, 1, 2, 1, 2, 2};
    double x[6];
    for (int c = 0; c < 6; c++) x[c] = -ddal[I[c]][J[c]] + alpha * (ric[c] - 8.0 * PI_D * m.s_ij[c]);
    double x_tr = -0.0;
    for (int i = 0; i < 3; i++) {
        double t = -0.0;
        for (int j = 0; j < 3; j++) t += GI(i, j) * x[sym6(i, j)];
        x_tr += t;
    }
    for (int c = 0; c < 6; c++) {
        int i = I[c], j = J[c];
        double lie_g = -0.0, aak = -0.0, lie_a = -0.0;
        for (int k = 0; k < 3; k++) lie_g += G(i, k) * d.dbeta[j][k] + G(j, k) * d.dbeta[i][k];
        r[GT + c] = -2.0 * alpha * A(i, j) + lie_g - 2.0 / 3.0 * G(i, j) * div_beta;
        for (int k = 0; k < 3; k++) aak += A(i, k) * a_mix[k][j];
        for (int k = 0; k < 3; k++) lie_a += A(i, k) * d.dbeta[j][k] + A(j, k) * d.dbeta[i][k];
        r[AT + c] = chi * (x[c] - G(i, j) * x_tr / 3.0) + alpha * (ktr * A(i, j) - 2.0 * aak) + lie_a
                  - 2.0 / 3.0 * A(i, j) * div_beta;
    }
    r[KHAT] = -lap_alpha + alpha * (aa + ktr * ktr / 3.0) + kappa1 * (1.0 - kappa2) * k_alpha * theta
            + 4.0 * PI_D * alpha * (m.s + m.rho);
    if (!bssn) r[THETA] = 0.5 * alpha * (rscalar - aa + 2.0 / 3.0 * ktr * ktr - 2.0 * k_in * (2.0 + kappa2) * theta - 16.0 * PI_D * m.rho);
    if (!bssn && divide_by_lapse) r[THETA] -= k_out * (2.0 + kappa2) * theta;
    for (int i = 0; i < 3; i++) {
        double v = 0.0;
        for (int j = 0; j < 3; j++) {
            v -= 2.0 * a_up[i][j] * d.dalpha[j];
            v += 2.0 * alpha * (-1.5 * a_up[i][j] * dchi[j] / chi - GI(i, j) * (2.0 * d.dkhat[j] + dtheta[j]) / 3.0
                                - 8.0 * PI_D * GI(i, j) * m.s_i[j]);
            for (int k = 0; k < 3; k++) {
                v += 2.0 * alpha * cu[i][j][k] * a_up[j][k];
                v += GI(j, k) * d.ddbeta[j * 3 + k][i] + GI(i, j) * d.ddbeta[j * 3 + k][k] / 3.0;
            }
        }
        v += 2.0 / 3.0 * gam_d[i] * div_beta;
        double s = -0.0;
        for (int k = 0; k < 3; k++) s += gam_d[k] * d.dbeta[k][i];
        v -= s;
        v -= 2.0 * k_alpha * kappa1 * (gam[i] - gam_d[i]);
        r[GAM + i] = v;
    }
    if (evolve_lapse) r[ALPHA] = harmonic ? -alpha * alpha * khat : -2.0 * alpha * khat;
    if (evolve_shift == 2) {
        // harmonic shift (numerical_relativity::z4c, Z4cParams::harmonic_shift); same order as Rust
        for (int i = 0; i < 3; i++) {
            double ga = 0.0, gc = 0.0;
            for (int j = 0; j < 3; j++) {
                ga += GI(i, j) * d.dalpha[j];
                gc += GI(i, j) * d.dchi[j];
            }
            r[BETA + i] = -alpha * chi * ga + alpha * alpha * (chi * gam[i] + 0.5 * gc);
        }
    } else if (evolve_shift == 3) {
        // Gamma driver with the coefficient 1 (Z4cParams::driver_unit)
        for (int i = 0; i < 3; i++) r[BETA + i] = gam[i] - eta * beta[i];
    } else if (evolve_shift) {
        for (int i = 0; i < 3; i++) r[BETA + i] = 0.75 * gam[i] - eta * beta[i];
    }
    for (int f = 0; f < NZ4C; f++) {
        bool frozen = (f == ALPHA && !evolve_lapse) || (f >= BETA && !evolve_shift);
        if (bssn && f == THETA) frozen = true;
        if (!frozen) r[f] += adv[f];
    }
#undef G
#undef GI
#undef A
#undef DG
}

// ---- Maxwell on a curved slice (solver::maxwell) ----
#define ZE 22
#define ZB 25

__device__ void lower3(const double* gamma, const double* v, double* out) {
    for (int i = 0; i < 3; i++) {
        double s = -0.0;
        for (int j = 0; j < 3; j++) s += gamma[sym6(i, j)] * v[j];
        out[i] = s;
    }
}

// (ρ, S_i, S_ij, S) of the field (solver::maxwell::em_matter)
__device__ void em_matter(const double* e, const double* b, const double* gamma, Matter& m) {
    double el[3], bl[3];
    lower3(gamma, e, el);
    lower3(gamma, b, bl);
    double e2 = -0.0, b2 = -0.0;
    for (int i = 0; i < 3; i++) e2 += e[i] * el[i];
    for (int i = 0; i < 3; i++) b2 += b[i] * bl[i];
    m.rho = (e2 + b2) / (8.0 * PI_D);
    double sq = sqrt(det6(gamma));
    m.s_i[0] = sq * (e[1] * b[2] - e[2] * b[1]) / (4.0 * PI_D);
    m.s_i[1] = sq * (e[2] * b[0] - e[0] * b[2]) / (4.0 * PI_D);
    m.s_i[2] = sq * (e[0] * b[1] - e[1] * b[0]) / (4.0 * PI_D);
    const int I[6] = {0, 0, 0, 1, 1, 2}, J[6] = {0, 1, 2, 1, 2, 2};
    for (int c = 0; c < 6; c++) {
        int i = I[c], j = J[c];
        m.s_ij[c] = (-el[i] * el[j] - bl[i] * bl[j] + 0.5 * gamma[c] * (e2 + b2)) / (4.0 * PI_D);
    }
    double gi[6];
    inverse6(gamma, gi);
    double s = -0.0;
    for (int i = 0; i < 3; i++) {
        double t = -0.0;
        for (int j = 0; j < 3; j++) t += gi[sym6(i, j)] * m.s_ij[sym6(i, j)];
        s += t;
    }
    m.s = s;
}

struct MaxwellDerivs { double dgamma[3][6], dalpha[3], dbeta[3][3], de[3][3], db[3][3]; };

// ε^{ijk} ∂_j(α V_k)
__device__ void curl_alpha(const double* gamma, double alpha, const double* v, const double (*dv)[3],
                           const MaxwellDerivs& d, double* out) {
    double sqrt_g = sqrt(det6(gamma));
    double vl[3];
    lower3(gamma, v, vl);
    double dav[3][3];
    for (int j = 0; j < 3; j++)
        for (int k = 0; k < 3; k++) {
            if (j == k) continue;
            double dvk = -0.0;
            for (int l = 0; l < 3; l++) dvk += d.dgamma[j][sym6(k, l)] * v[l] + gamma[sym6(k, l)] * dv[j][l];
            dav[j][k] = d.dalpha[j] * vl[k] + alpha * dvk;
        }
    out[0] = (dav[1][2] - dav[2][1]) / sqrt_g;
    out[1] = (dav[2][0] - dav[0][2]) / sqrt_g;
    out[2] = (dav[0][1] - dav[1][0]) / sqrt_g;
}

// (∂_t E, ∂_t B) with J^i = 0 (solver::maxwell::maxwell_rhs)
__device__ void maxwell_rhs(const double* e, const double* b, const double* gamma, double ktr, double alpha,
                            const double* beta, const MaxwellDerivs& d, double* edot, double* bdot) {
    const double current[3] = {0.0, 0.0, 0.0};
    double ce[3], cb[3];
    curl_alpha(gamma, alpha, e, d.de, d, ce);
    curl_alpha(gamma, alpha, b, d.db, d, cb);
    for (int i = 0; i < 3; i++) {
        double lie_e = -0.0, lie_b = -0.0;
        for (int j = 0; j < 3; j++) lie_e += beta[j] * d.de[j][i] - e[j] * d.dbeta[j][i];
        for (int j = 0; j < 3; j++) lie_b += beta[j] * d.db[j][i] - b[j] * d.dbeta[j][i];
        edot[i] = cb[i] - 4.0 * PI_D * alpha * current[i] + alpha * ktr * e[i] + lie_e;
        bdot[i] = -ce[i] + alpha * ktr * b[i] + lie_b;
    }
}

// ---- grid kernel: interior points (Z4cGrid::rhs, Sommerfeld mode) ----
// nf = fields per point (22: vacuum). Writes r at interior points only.
// the right-hand side of all nf fields at one interior point (ix, iy, iz),
// including KO dissipation, written to rv[0..nf)
// ---- matter interface (the Rust trait numerical_relativity::matter::Matter) ----
// The host prepends `#define MATTER_NF k` and appends the matter model's device
// functions (Maxwell's by default; see gpu::GpuMatter).
#ifndef MATTER_NF
#define MATTER_NF 6
#endif
#define MATTER_NF_ARR (MATTER_NF > 0 ? MATTER_NF : 1)
struct MatterPoint { const double* f; double gamma[6]; double alpha; double beta[3]; double ktr; double x[3]; };
struct MatterDerivs { double dgamma[3][6]; double dalpha[3]; double dbeta[3][3]; const double (*df)[3]; };
__device__ void matter_stress_energy(const MatterPoint* p, Matter* out);
__device__ void matter_rhs(const MatterPoint* p, const MatterDerivs* d, double* out);
__device__ void matter_radiative(int f, double* asym, double* speed);

#define NF_MAX (NZ4C + MATTER_NF_ARR)
// Where the values are: u holds the x-planes [x0, x0 + nxl) of every field (field stride nxl·n²); (ix, iy, iz)
// are global indices. The whole grid is x0 = 0, nxl = n. With Z4C_BLOCKS (multi/block.cu) u holds a brick of the
// grid instead, and x0 and nxl are both that brick.
#ifndef Z4C_BLOCKS
#define Stored int
#define STORED_POINTS(nxl, n) ((long long)nxl * n * n)
#define STORED_INDEX(ix, iy, iz, x0, n) (((long long)(ix - x0) * n + iy) * n + iz)
#define STORED_STRIDES(x0, n) {(long long)n * n, (long long)n, 1}
#else
struct Stored { int x, y, z, nx, ny, nz; };  // its first point and its size
#define STORED_POINTS(b, n) ((long long)b.nx * b.ny * b.nz)
#define STORED_INDEX(ix, iy, iz, b, n) (((long long)((ix) - b.x) * b.ny + ((iy) - b.y)) * b.nz + ((iz) - b.z))
#define STORED_STRIDES(b, n) {(long long)b.ny * b.nz, (long long)b.nz, 1}
#endif
// DissipationWeight::at of the flag word `harmonic` (z4c_rhs) at a point with this χ: 1, or √χ, and 0 where χ is not positive
__device__ __forceinline__ double ko_weight(int harmonic, double chi) {
    if (!((harmonic >> 4) & 1)) return 1.0;
    return chi > 0.0 ? sqrt(chi) : 0.0;
}

#ifdef Z4C_STAGES  // a program with one of the kernels below that need the rates (stages.rs)
// The metric and the matter at a point as the matter's functions take them; into x the stress-energy (rho, S_i, S_ij, S), and after it the
// rates of the matter's fields. chi_floor as in z4c_rhs_point.
__device__ void matter_at_point(const double* __restrict__ u, long long npts, long long p, const long long* S, int ix, int iy, int iz, int n, int nm, double h, double chi_floor, double* x) {
#define Q(f) ((long long)(f) * npts + p)
    double chi = chi_floor > 0.0 && u[Q(CHI)] < chi_floor ? chi_floor : u[Q(CHI)];
    MatterPoint mp;
    for (int c = 0; c < 6; c++) mp.gamma[c] = u[Q(GT + c)] / chi;
    double mf[MATTER_NF_ARR];
    for (int f = 0; f < nm; f++) mf[f] = u[Q(NZ4C + f)];
    mp.f = mf;
    mp.alpha = u[Q(ALPHA)];
    for (int i = 0; i < 3; i++) mp.beta[i] = u[Q(BETA + i)];
    mp.ktr = u[Q(KHAT)] + 2.0 * u[Q(THETA)];
    const int at[3] = {ix, iy, iz};
    for (int a = 0; a < 3; a++) mp.x[a] = ((double)at[a] - 0.5 * ((double)n - 1.0)) * h;
    Matter m;
    m.rho = 0.0; m.s = 0.0;
    for (int i = 0; i < 3; i++) m.s_i[i] = 0.0;
    for (int c = 0; c < 6; c++) m.s_ij[c] = 0.0;
    matter_stress_energy(&mp, &m);
    x[0] = m.rho;
    for (int i = 0; i < 3; i++) x[1 + i] = m.s_i[i];
    for (int c = 0; c < 6; c++) x[4 + c] = m.s_ij[c];
    x[10] = m.s;
    double df[MATTER_NF_ARR][3];
    for (int f = 0; f < nm; f++)
        for (int k = 0; k < 3; k++) df[f][k] = d1(u, Q(NZ4C + f), S[k], h);
    MatterDerivs md;
    for (int k = 0; k < 3; k++) {
        double dchi = d1(u, Q(CHI), S[k], h);
        for (int c = 0; c < 6; c++) md.dgamma[k][c] = d1(u, Q(GT + c), S[k], h) / chi - u[Q(GT + c)] * dchi / (chi * chi);
        md.dalpha[k] = d1(u, Q(ALPHA), S[k], h);
        for (int i = 0; i < 3; i++) md.dbeta[k][i] = d1(u, Q(BETA + i), S[k], h);
    }
    md.df = df;
    matter_rhs(&mp, &md, x + 11);
#undef Q
}
#endif  // Z4C_STAGES

#ifndef Z4C_BY_HAND
// The rates of all nf fields at one interior point (ix, iy, iz), dissipation included, written to rv_out[0..nf): the function printed from the
// equations as they are written once (numerical_relativity::spacetime::card), which the host appends.
__device__ void z4c_rhs_point(const double* __restrict__ u, int ix, int iy, int iz,
                              int n, Stored x0, Stored nxl, int nf, double h, double eps_ko, double ko_shift,
                              double kappa1, double kappa2, double eta,
                              int evolve_lapse, int harmonic, int evolve_shift, double* rv_out, double chi_floor = 0.0);
#else
// chi_floor > 0: the floor of chi of a cosmological run, for the spacetime and in the metric its fluid is given
// (Z4cGrid::rhs_with_floor); 0: the spacetime takes CHI_FLOOR, the matter chi as it is.
__device__ void z4c_rhs_point(const double* __restrict__ u, int ix, int iy, int iz,
                              int n, Stored x0, Stored nxl, int nf, double h, double eps_ko, double ko_shift,
                              double kappa1, double kappa2, double eta,
                              int evolve_lapse, int harmonic, int evolve_shift, double* rv_out, double chi_floor = 0.0) {
    long long npts = STORED_POINTS(nxl, n);
    long long p = STORED_INDEX(ix, iy, iz, x0, n);
    const long long S[3] = STORED_STRIDES(x0, n);
#define Q(f) ((long long)(f) * npts + p)
    double uu[NZ4C];
    for (int f = 0; f < NZ4C; f++) uu[f] = u[Q(f)];
    Derivs d;
    for (int k = 0; k < 3; k++) {
        d.dchi[k] = d1(u, Q(CHI), S[k], h);
        d.dkhat[k] = d1(u, Q(KHAT), S[k], h);
        d.dtheta[k] = d1(u, Q(THETA), S[k], h);
        d.dalpha[k] = d1(u, Q(ALPHA), S[k], h);
        for (int c = 0; c < 6; c++) d.dgt[k][c] = d1(u, Q(GT + c), S[k], h);
        for (int i = 0; i < 3; i++) {
            d.dgam[k][i] = d1(u, Q(GAM + i), S[k], h);
            d.dbeta[k][i] = d1(u, Q(BETA + i), S[k], h);
        }
        for (int l = k; l < 3; l++) {
            double v = d2(u, Q(CHI), S[k], S[l], h);
            d.ddchi[k * 3 + l] = v; d.ddchi[l * 3 + k] = v;
            v = d2(u, Q(ALPHA), S[k], S[l], h);
            d.ddalpha[k * 3 + l] = v; d.ddalpha[l * 3 + k] = v;
            for (int c = 0; c < 6; c++) {
                v = d2(u, Q(GT + c), S[k], S[l], h);
                d.ddgt[k * 3 + l][c] = v; d.ddgt[l * 3 + k][c] = v;
            }
            for (int i = 0; i < 3; i++) {
                v = d2(u, Q(BETA + i), S[k], S[l], h);
                d.ddbeta[k * 3 + l][i] = v; d.ddbeta[l * 3 + k][i] = v;
            }
        }
    }
    double beta[3] = {uu[BETA], uu[BETA + 1], uu[BETA + 2]};
    double adv[NZ4C];
    for (int f = 0; f < NZ4C; f++) adv[f] = 0.0;
    if (beta[0] != 0.0 || beta[1] != 0.0 || beta[2] != 0.0)
        for (int f = 0; f < NZ4C; f++) {
            double s = -0.0;
            for (int k = 0; k < 3; k++) s += advect_upwind4(u, Q(f), S[k], beta[k], h);
            adv[f] = s;
        }
    Matter mt;
    mt.rho = 0.0; mt.s = 0.0;
    for (int i = 0; i < 3; i++) mt.s_i[i] = 0.0;
    for (int c = 0; c < 6; c++) mt.s_ij[c] = 0.0;
    double m_out[MATTER_NF_ARR];
    if (nf > NZ4C) {
        // physical metric and its derivatives from the conformal variables
        double chi = chi_floor > 0.0 && uu[CHI] < chi_floor ? chi_floor : uu[CHI];
        MatterPoint mp;
        for (int c = 0; c < 6; c++) mp.gamma[c] = uu[GT + c] / chi;
        double mf[MATTER_NF_ARR];
        for (int f = 0; f < nf - NZ4C; f++) mf[f] = u[Q(NZ4C + f)];
        mp.f = mf;
        mp.alpha = uu[ALPHA];
        for (int i = 0; i < 3; i++) mp.beta[i] = beta[i];
        mp.ktr = uu[KHAT] + 2.0 * uu[THETA];
        mp.x[0] = ((double)ix - 0.5 * ((double)n - 1.0)) * h;
        mp.x[1] = ((double)iy - 0.5 * ((double)n - 1.0)) * h;
        mp.x[2] = ((double)iz - 0.5 * ((double)n - 1.0)) * h;
        matter_stress_energy(&mp, &mt);
        double df[MATTER_NF_ARR][3];
        for (int f = 0; f < nf - NZ4C; f++)
            for (int k = 0; k < 3; k++) df[f][k] = d1(u, Q(NZ4C + f), S[k], h);
        MatterDerivs md;
        for (int k = 0; k < 3; k++) {
            for (int c = 0; c < 6; c++) md.dgamma[k][c] = d.dgt[k][c] / chi - uu[GT + c] * d.dchi[k] / (chi * chi);
            md.dalpha[k] = d.dalpha[k];
            for (int i = 0; i < 3; i++) md.dbeta[k][i] = d.dbeta[k][i];
        }
        md.df = df;
        matter_rhs(&mp, &md, m_out);
    }
    double out[NZ4C];
    z4c_rhs(uu, d, adv, mt, kappa1, kappa2, eta, evolve_lapse, harmonic, evolve_shift, out, chi_floor > 0.0 ? chi_floor : CHI_FLOOR);
    double weight = ko_weight(harmonic, uu[CHI]);
    double scale = eps_ko / (64.0 * h) * weight;
    // shift-weighted dissipation (Z4cGrid::rhs): σ_a = σ₀ + c_p |β^a| along axis a
    double sig[3];
    for (int a = 0; a < 3; a++) sig[a] = (eps_ko + ko_shift * fabs(beta[a])) * weight;
    for (int f = 0; f < nf; f++) {
        double rv = f < NZ4C ? out[f] : m_out[f - NZ4C];
        if (weight == 0.0) {  // no dissipation at this point
        } else if (ko_shift != 0.0) {
            double s = 0.0;
            long long q = Q(f);
            for (int a = 0; a < 3; a++) {
                long long sa = S[a];
#define V(k) u[q + (k) * sa]
                double st = V(3) - 6.0 * V(2) + 15.0 * V(1) - 20.0 * V(0) + 15.0 * V(-1) - 6.0 * V(-2) + V(-3);
#undef V
                s += sig[a] * st;
            }
            rv += s / (64.0 * h);
        } else if (eps_ko != 0.0) {
            double s = 0.0;
            long long q = Q(f);
            for (int a = 0; a < 3; a++) {
                long long sa = S[a];
#define V(k) u[q + (k) * sa]
                s += V(3) - 6.0 * V(2) + 15.0 * V(1) - 20.0 * V(0) + 15.0 * V(-1) - 6.0 * V(-2) + V(-3);
#undef V
            }
            rv += scale * s;
        }
        rv_out[f] = rv;
    }
#undef Q
}
#endif  // Z4C_BY_HAND

#ifdef STAGE_z4c_rhs_interior
extern "C" __global__ void z4c_rhs_interior(const double* __restrict__ u, double* __restrict__ r,
                                            int n, int band, int nf, double h, double eps_ko, double ko_shift,
                                            double kappa1, double kappa2, double eta,
                                            int evolve_lapse, int harmonic, int evolve_shift, double chi_floor) {
    int m = n - 2 * band;
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= (long long)m * m * m) return;
    int iz = band + t % m, iy = band + (t / m) % m, ix = band + t / ((long long)m * m);
    long long npts = (long long)n * n * n;
    long long p = ((long long)ix * n + iy) * n + iz;
    double rv[NF_MAX];
    z4c_rhs_point(u, ix, iy, iz, n, 0, n, nf, h, eps_ko, ko_shift, kappa1, kappa2, eta, evolve_lapse, harmonic, evolve_shift, rv, chi_floor);
    for (int f = 0; f < nf; f++) r[(long long)f * npts + p] = rv[f];
}
#endif

// ---- boundary band (solver::boundary::{sommerfeld_rhs, sommerfeld_rhs_newrad}) ----

__device__ __forceinline__ double coord(int i, int n, double h) { return ((double)i - 0.5 * ((double)n - 1.0)) * h; }

// one-sided near the faces (boundary::d1_axis); u(j) = u[q0 + j*s]
__device__ double d1_axis(const double* u, long long q0, long long s, int i, int n, double h) {
#define UA(j) u[q0 + (long long)(j) * s]
    double c = 1.0 / (12.0 * h);
    if (i == 0) return c * (-25.0 * UA(0) + 48.0 * UA(1) - 36.0 * UA(2) + 16.0 * UA(3) - 3.0 * UA(4));
    if (i == 1) return c * (-3.0 * UA(0) - 10.0 * UA(1) + 18.0 * UA(2) - 6.0 * UA(3) + UA(4));
    if (i == n - 1) return -c * (-25.0 * UA(n - 1) + 48.0 * UA(n - 2) - 36.0 * UA(n - 3) + 16.0 * UA(n - 4) - 3.0 * UA(n - 5));
    if (i == n - 2) return -c * (-3.0 * UA(n - 1) - 10.0 * UA(n - 2) + 18.0 * UA(n - 3) - 6.0 * UA(n - 4) + UA(n - 5));
    return c * (-UA(i + 2) + 8.0 * UA(i + 1) - 8.0 * UA(i - 1) + UA(i - 2));
#undef UA
}

// the radiative data of field f in Z4cGrid::rhs
__device__ __forceinline__ void radiative(int f, double* asym, double* speed) {
    if (f >= NZ4C) { matter_radiative(f - NZ4C, asym, speed); return; }
    bool flat = f == CHI || f == ALPHA || f == GT + 0 || f == GT + 3 || f == GT + 5;
    *asym = flat ? 1.0 : 0.0;
    *speed = f == ALPHA ? 1.41421356237309504880 : 1.0;
}

// derivatives of field f at (ix, iy, iz) along the three axes
// fo: offset of the field in u, which holds x-planes from x0 on
__device__ __forceinline__ void grad_axis(const double* u, long long fo, int ix, int iy, int iz, int n, Stored x0, double h, double* g) {
    const long long S[3] = STORED_STRIDES(x0, n);
    g[0] = d1_axis(u, fo + STORED_INDEX(0, iy, iz, x0, n), S[0], ix, n, h);
    g[1] = d1_axis(u, fo + STORED_INDEX(ix, 0, iz, x0, n), S[1], iy, n, h);
    g[2] = d1_axis(u, fo + STORED_INDEX(ix, iy, 0, x0, n), S[2], iz, n, h);
}

// NewRad form: −v((x ∂_x u + y ∂_y u + z ∂_z u)/r + (u − u₀)/r)
__device__ double somm_newrad(const double* u, long long fo, int ix, int iy, int iz, int n, Stored x0, double h, double asym, double speed) {
    double x = coord(ix, n, h), y = coord(iy, n, h), z = coord(iz, n, h);
    double r = sqrt(x * x + y * y + z * z);
    double g[3];
    grad_axis(u, fo, ix, iy, iz, n, x0, h, g);
    double uv = u[fo + STORED_INDEX(ix, iy, iz, x0, n)];
    return -speed * ((x * g[0] + y * g[1] + z * g[2]) / r + (uv - asym) / r);
}

#ifndef Z4C_BLOCKS  // kernels of a whole grid
#ifndef Z4C_STAGES
// band points; newrad != 0 adds w[p]·(interior rhs − Sommerfeld) from the
// nearest interior point (needs the interior rhs in r already).
extern "C" __global__ void z4c_rhs_band(const double* __restrict__ u, double* __restrict__ r, const double* __restrict__ w,
                                        int n, int band, int nf, double h, int newrad) {
    long long npts = (long long)n * n * n;
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npts) return;
    int iz = p % n, iy = (p / n) % n, ix = p / ((long long)n * n);
    bool edge = ix < band || ix >= n - band || iy < band || iy >= n - band || iz < band || iz >= n - band;
    if (!edge) return;
    if (!newrad) {
        double x = coord(ix, n, h), y = coord(iy, n, h), z = coord(iz, n, h);
        double rr = sqrt(x * x + y * y + z * z);
        double nx = x / rr, ny = y / rr, nz = z / rr;
        for (int f = 0; f < nf; f++) {
            double asym, speed;
            radiative(f, &asym, &speed);
            long long fo = (long long)f * npts;
            double g[3];
            grad_axis(u, fo, ix, iy, iz, n, 0, h, g);
            double radial = nx * g[0] + ny * g[1] + nz * g[2];
            r[fo + p] = -speed * (radial + (u[fo + p] - asym) / rr);
        }
        return;
    }
    int hi = n - band - 1;
    int jx = ix < band ? band : (ix > hi ? hi : ix);
    int jy = iy < band ? band : (iy > hi ? hi : iy);
    int jz = iz < band ? band : (iz > hi ? hi : iz);
    long long pj = ((long long)jx * n + jy) * n + jz;
    for (int f = 0; f < nf; f++) {
        double asym, speed;
        radiative(f, &asym, &speed);
        long long fo = (long long)f * npts;
        double k = r[fo + pj] - somm_newrad(u, fo, jx, jy, jz, n, 0, h, asym, speed);
        r[fo + p] = somm_newrad(u, fo, ix, iy, iz, n, 0, h, asym, speed) + k * w[p];
    }
}

// ---- update helpers (the linear code's RK4 as linear_step_rk4, the low-storage update) ----
// out = y + c·k
extern "C" __global__ void axpy_to(const double* __restrict__ y, const double* __restrict__ k,
                                   double* __restrict__ out, double c, long long len) {
    long long i = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (i < len) out[i] = y[i] + c * k[i];
}
// acc += c·k   (c = 1 is exact: 1·k = k)
extern "C" __global__ void axpy_inplace(double* __restrict__ acc, const double* __restrict__ k, double c, long long len) {
    long long i = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (i < len) acc[i] = acc[i] + c * k[i];
}

// ---- Weyl fields (Z4cGrid::weyl_fields with psi4::weyl_eb) ----

// physical K_ij = Ã_ij/χ + γ̃_ij/χ · K/3, field-major 6 × npts
extern "C" __global__ void kphys_kernel(const double* __restrict__ u, double* __restrict__ kp, int n) {
    long long npts = (long long)n * n * n;
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npts) return;
    double chi = u[CHI * npts + p];
    double ktr = u[KHAT * npts + p] + 2.0 * u[THETA * npts + p];
    for (int c = 0; c < 6; c++)
        kp[c * npts + p] = u[(AT + c) * npts + p] / chi + u[(GT + c) * npts + p] / chi * ktr / 3.0;
}

__device__ void weyl_eb(const double* gamma, const double (*dgamma)[6], const double* ricci, const double* k,
                        const double (*dk)[6], double* e, double* b) {
    double gi[6];
    inverse6(gamma, gi);
#define Gm(i, j) gamma[sym6(i, j)]
#define GU(i, j) gi[sym6(i, j)]
#define KK(i, j) k[sym6(i, j)]
#define DGm(c, i, j) dgamma[c][sym6(i, j)]
    double ktr = -0.0;
    for (int i = 0; i < 3; i++) {
        double t = -0.0;
        for (int j = 0; j < 3; j++) t += GU(i, j) * KK(i, j);
        ktr += t;
    }
    double chr[3][3][3];
    for (int m = 0; m < 3; m++)
        for (int a = 0; a < 3; a++)
            for (int bb = 0; bb < 3; bb++) {
                double s = -0.0;
                for (int l = 0; l < 3; l++) s += GU(m, l) * (DGm(a, l, bb) + DGm(bb, l, a) - DGm(l, a, bb));
                chr[m][a][bb] = 0.5 * s;
            }
    double sqrt_g = sqrt(det6(gamma));
    double bm[3][3];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            double s = 0.0;
            for (int m = 0; m < 3; m++)
                for (int kx = 0; kx < 3; kx++)
                    for (int l = 0; l < 3; l++) {
                        double lv;
                        if ((m == 0 && kx == 1 && l == 2) || (m == 1 && kx == 2 && l == 0) || (m == 2 && kx == 0 && l == 1)) lv = 1.0;
                        else if ((m == 0 && kx == 2 && l == 1) || (m == 2 && kx == 1 && l == 0) || (m == 1 && kx == 0 && l == 2)) lv = -1.0;
                        else lv = 0.0;
                        if (lv != 0.0) {
                            double t = -0.0;
                            for (int mm = 0; mm < 3; mm++) t += chr[mm][kx][l] * KK(mm, j) + chr[mm][kx][j] * KK(l, mm);
                            double dkk = dk[kx][sym6(l, j)] - t;
                            s += Gm(i, m) * lv * dkk;
                        }
                    }
            bm[i][j] = s / sqrt_g;
        }
    const int I[6] = {0, 0, 0, 1, 1, 2}, J[6] = {0, 1, 2, 1, 2, 2};
    for (int c = 0; c < 6; c++) {
        int i = I[c], j = J[c];
        double kkj = -0.0;
        for (int a = 0; a < 3; a++) {
            double t = -0.0;
            for (int l = 0; l < 3; l++) t += KK(i, a) * GU(a, l) * KK(l, j);
            kkj += t;
        }
        e[c] = ricci[c] + ktr * KK(i, j) - kkj;
        b[c] = 0.5 * (bm[i][j] + bm[j][i]);
    }
#undef Gm
#undef GU
#undef KK
#undef DGm
}

// Weyl E_ij, B_ij at one point into out[0..12]; u and kp hold npl points per field,
// pl is the point's local index, S the strides.
__device__ void weyl_point(const double* __restrict__ u, const double* __restrict__ kp, long long npl, long long pl,
                           const long long* S, double h, double* out) {
#define Q(f) ((long long)(f) * npl + pl)
    double chi = u[Q(CHI)];
    double gt[6], gam[3];
    for (int c = 0; c < 6; c++) gt[c] = u[Q(GT + c)];
    for (int i = 0; i < 3; i++) gam[i] = u[Q(GAM + i)];
    double dchi[3], ddchi[9], dgt[3][6], ddgt[9][6], dgam[3][3], dk[3][6];
    for (int k = 0; k < 3; k++) {
        dchi[k] = d1(u, Q(CHI), S[k], h);
        for (int c = 0; c < 6; c++) dgt[k][c] = d1(u, Q(GT + c), S[k], h);
        for (int i = 0; i < 3; i++) dgam[k][i] = d1(u, Q(GAM + i), S[k], h);
        for (int l = 0; l < 3; l++) {
            ddchi[k * 3 + l] = d2(u, Q(CHI), S[k], S[l], h);
            for (int c = 0; c < 6; c++) ddgt[k * 3 + l][c] = d2(u, Q(GT + c), S[k], S[l], h);
        }
        for (int c = 0; c < 6; c++) dk[k][c] = d1(kp, (long long)c * npl + pl, S[k], h);
    }
    double ric[6];
    ricci_conformal(chi, dchi, ddchi, gt, dgt, ddgt, gam, dgam, ric);
    double gamma[6], dgamma[3][6], kk[6];
    for (int c = 0; c < 6; c++) gamma[c] = gt[c] / chi;
    for (int k = 0; k < 3; k++)
        for (int c = 0; c < 6; c++) dgamma[k][c] = dgt[k][c] / chi - gt[c] * dchi[k] / (chi * chi);
    for (int c = 0; c < 6; c++) kk[c] = kp[(long long)c * npl + pl];
    weyl_eb(gamma, dgamma, ric, kk, dk, out, out + 6);
#undef Q
}

// w (point-major, 12 per point: E then B) at lo..hi−1 on every axis
extern "C" __global__ void weyl_kernel(const double* __restrict__ u, const double* __restrict__ kp,
                                       double* __restrict__ w, int n, int lo, int hi, double h) {
    int m = hi - lo;
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (m <= 0 || t >= (long long)m * m * m) return;
    int iz = lo + t % m, iy = lo + (t / m) % m, ix = lo + t / ((long long)m * m);
    long long npts = (long long)n * n * n;
    long long p = ((long long)ix * n + iy) * n + iz;
    const long long S[3] = {(long long)n * n, (long long)n, 1};
    weyl_point(u, kp, npts, p, S, h, w + p * 12);
}

// physical K_ij over the unx planes held in u (as kphys_kernel)
extern "C" __global__ void kphys_slab(const double* __restrict__ u, double* __restrict__ kp, int n, int unx) {
    long long npl = (long long)unx * n * n;
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npl) return;
    double chi = u[CHI * npl + p];
    double ktr = u[KHAT * npl + p] + 2.0 * u[THETA * npl + p];
    for (int c = 0; c < 6; c++)
        kp[c * npl + p] = u[(AT + c) * npl + p] / chi + u[(GT + c) * npl + p] / chi * ktr / 3.0;
}

// Weyl fields of the slab planes [dx0, dx0 + dnx) into wout (point-major, slab-local,
// zero outside lo..hi−1 as the kernel of a whole grid leaves it); u, kp hold planes from ux0.
extern "C" __global__ void weyl_slab(const double* __restrict__ u, const double* __restrict__ kp, int ux0, int unx,
                                     double* __restrict__ wout, int dx0, int dnx, int n, int lo, int hi, double h) {
    long long nn = (long long)n * n;
    long long pd = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (pd >= (long long)dnx * nn) return;
    int iz = pd % n, iy = (pd / n) % n, ix = dx0 + (int)(pd / nn);
    double* o = wout + pd * 12;
    if (ix < lo || ix >= hi || iy < lo || iy >= hi || iz < lo || iz >= hi) {
        for (int c = 0; c < 12; c++) o[c] = 0.0;
        return;
    }
    long long npl = (long long)unx * nn;
    long long pl = ((long long)(ix - ux0) * n + iy) * n + iz;
    const long long S[3] = {nn, (long long)n, 1};
    weyl_point(u, kp, npl, pl, S, h, o);
}

// 4×4×4 Lagrange interpolation of the 12 Weyl components at sphere nodes
// (sphere::interpolate); base[3·q..], wts[12·q..] (x, y, z weights).
extern "C" __global__ void sample_nodes(const double* __restrict__ w, const int* __restrict__ base,
                                        const double* __restrict__ wts, double* __restrict__ out, int n, int nodes) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= (long long)nodes * 12) return;
    int q = t / 12, comp = t % 12;
    int bx = base[3 * q], by = base[3 * q + 1], bz = base[3 * q + 2];
    const double* wx = wts + 12 * q;
    const double* wy = wx + 4;
    const double* wz = wx + 8;
    double sum = 0.0;
    for (int a = 0; a < 4; a++) {
        double sy = 0.0;
        for (int b = 0; b < 4; b++) {
            long long row = ((long long)(bx + a) * n + by + b) * n + bz;
            double sz = 0.0;
            for (int c = 0; c < 4; c++) sz += wz[c] * w[(row + c) * 12 + comp];
            sy += wy[b] * sz;
        }
        sum += wx[a] * sy;
    }
    out[t] = sum;
}

// chi and gt (fields 0 to 6 of the field-major state u) interpolated to the nodes, as sample_nodes.
extern "C" __global__ void sample_metric(const double* __restrict__ u, const int* __restrict__ base,
                                         const double* __restrict__ wts, double* __restrict__ out, int n, int nodes) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= (long long)nodes * 7) return;
    int q = t / 7, comp = t % 7;
    int bx = base[3 * q], by = base[3 * q + 1], bz = base[3 * q + 2];
    const double* f = u + (long long)comp * n * n * n;
    const double* wx = wts + 12 * q;
    const double* wy = wx + 4;
    const double* wz = wx + 8;
    double sum = 0.0;
    for (int a = 0; a < 4; a++) {
        double sy = 0.0;
        for (int b = 0; b < 4; b++) {
            long long row = ((long long)(bx + a) * n + by + b) * n + bz;
            double sz = 0.0;
            for (int c = 0; c < 4; c++) sz += wz[c] * f[row + c];
            sy += wy[b] * sz;
        }
        sum += wx[a] * sy;
    }
    out[t] = sum;
}

#endif  // Z4C_STAGES
#endif  // Z4C_BLOCKS

// ---- low-storage RK (Carpenter & Kennedy 1994, 2N storage) ----
// One stage at every point: du = a·du + dt·rhs(u) (du = dt·rhs(u) if a == 0).
// rhs as z4c_rhs_interior / z4c_rhs_band; with NewRad the band point needs the
// interior rhs at its clamped neighbour, which is recomputed here (du no longer
// holds it). Reads u only, writes du only.
// The index of the interior point a band point takes its NewRad correction from (boundary::clamp).
__device__ __forceinline__ int clamp_band(int i, int n, int band) {
    int hi = n - band - 1;
    return i < band ? band : (i > hi ? hi : i);
}

// The rhs at band point (ix, iy, iz): Sommerfeld, or NewRad with ri the interior rhs (nf values) at the
// clamped neighbour, as z4c_rhs_band. u holds the x-planes [x0, x0 + nxl); w is the global NewRad weight
// array (index gp).
__device__ __forceinline__ void band_rhs_point(const double* __restrict__ u, Stored x0, Stored nxl, const double* __restrict__ w,
                                               int ix, int iy, int iz, long long gp, int n, int band, int nf, double h,
                                               int newrad, const double* ri, double* rv) {
    long long npl = STORED_POINTS(nxl, n);
    long long pl = STORED_INDEX(ix, iy, iz, x0, n);
    if (!newrad) {
        double x = coord(ix, n, h), y = coord(iy, n, h), z = coord(iz, n, h);
        double rr = sqrt(x * x + y * y + z * z);
        double nx = x / rr, ny = y / rr, nz = z / rr;
        for (int f = 0; f < nf; f++) {
            double asym, speed;
            radiative(f, &asym, &speed);
            long long fo = (long long)f * npl;
            double g[3];
            grad_axis(u, fo, ix, iy, iz, n, x0, h, g);
            double radial = nx * g[0] + ny * g[1] + nz * g[2];
            rv[f] = -speed * (radial + (u[fo + pl] - asym) / rr);
        }
        return;
    }
    int jx = clamp_band(ix, n, band), jy = clamp_band(iy, n, band), jz = clamp_band(iz, n, band);
    for (int f = 0; f < nf; f++) {
        double asym, speed;
        radiative(f, &asym, &speed);
        long long fo = (long long)f * npl;
        double k = ri[f] - somm_newrad(u, fo, jx, jy, jz, n, x0, h, asym, speed);
        rv[f] = somm_newrad(u, fo, ix, iy, iz, n, x0, h, asym, speed) + k * w[gp];
    }
}

#ifdef Z4C_STAGES
// The full rhs (interior or boundary band) at global point (ix, iy, iz); u holds the
// x-planes [x0, x0 + nxl); w is the global NewRad weight array (index gp).
// The interior rhs is computed at the point's nearest interior point, which is the point itself inside: one call for both.
// Inlined: on AMD (hipRTC) a separate call with the per-point arrays overflowed the default stack and
// corrupted the stage without an error (found on an RX 9070 XT, 12 Dec 2026); NVRTC inlines it anyway.
__device__ __forceinline__ void lsrk_rhs_point(const double* __restrict__ u, Stored x0, Stored nxl, const double* __restrict__ w,
                               int ix, int iy, int iz, long long gp, int n, int band, int nf, double h,
                               double eps_ko, double ko_shift, double kappa1, double kappa2, double eta,
                               int evolve_lapse, int harmonic, int evolve_shift, int newrad, double* rv) {
    int jx = clamp_band(ix, n, band), jy = clamp_band(iy, n, band), jz = clamp_band(iz, n, band);
    bool edge = ix != jx || iy != jy || iz != jz;
    double ri[NF_MAX];
    if (!edge || newrad) z4c_rhs_point(u, jx, jy, jz, n, x0, nxl, nf, h, eps_ko, ko_shift, kappa1, kappa2, eta, evolve_lapse, harmonic, evolve_shift, ri);
    if (edge) {
        band_rhs_point(u, x0, nxl, w, ix, iy, iz, gp, n, band, nf, h, newrad, ri, rv);
    } else {
        for (int f = 0; f < nf; f++) rv[f] = ri[f];
    }
}
#endif  // Z4C_STAGES

#ifdef STAGE_z4c_lsrk_stage
extern "C" __global__ void z4c_lsrk_stage(const double* __restrict__ u, double* __restrict__ du,
                                          const double* __restrict__ w, int n, int band, int nf, double h,
                                          double eps_ko, double ko_shift, double kappa1, double kappa2, double eta,
                                          int evolve_lapse, int harmonic, int evolve_shift, int newrad,
                                          double a, double dt) {
    long long npts = (long long)n * n * n;
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npts) return;
    int iz = p % n, iy = (p / n) % n, ix = p / ((long long)n * n);
    double rv[NF_MAX];
    lsrk_rhs_point(u, 0, n, w, ix, iy, iz, p, n, band, nf, h, eps_ko, ko_shift, kappa1, kappa2, eta, evolve_lapse, harmonic, evolve_shift, newrad, rv);
    for (int f = 0; f < nf; f++) {
        long long q = (long long)f * npts + p;
        du[q] = a == 0.0 ? dt * rv[f] : a * du[q] + dt * rv[f];
    }
}

#endif

// ---- classical RK4 with the stage update fused into the right-hand side (roadmap 3v-d) ----
// Z4cGrid::step_rk4 is k1 = rhs(y); y2 = y + (dt/2)k1; k2 = rhs(y2); y3 = y + (dt/2)k2; k3 = rhs(y3);
// y4 = y + dt·k3; k4 = rhs(y4); y ← y + (dt/6)(k1 + 2k2 + 2k3 + k4), the sum built left to right in acc.
// A fused stage reads the stage state x (neighbours included) and the step's start state y (x itself in the
// first stage), and with k = rhs(x) at a point writes that point's values at once (k is never stored):
//   RK_FIRST:  acc = k;                    out = y + c_out·k
//   RK_MIDDLE: acc = acc + c_acc·k;        out = y + c_out·k
//   RK_LAST:   a = acc + c_acc·k (c_acc = 1, exact); out = y + c_out·a   (acc not needed any more)
// These are the operations of the separate axpy_to/axpy_inplace launches, in the same order, so the values
// are the same bit for bit. out is never x or y (the host swaps buffers between stages).
// q: the value's place in y and out; s: in acc.
#define RK_FIRST 0
#define RK_MIDDLE 1
#define RK_LAST 2
__device__ __forceinline__ void rk4_update(int stage, long long q, long long s, double k, const double* __restrict__ y,
                                           double* __restrict__ out, double* __restrict__ acc, double c_out, double c_acc) {
    if (stage == RK_FIRST) {
        acc[s] = k;
        out[q] = y[q] + c_out * k;
    } else if (stage == RK_MIDDLE) {
        acc[s] = acc[s] + c_acc * k;
        out[q] = y[q] + c_out * k;
    } else {
        double a = acc[s] + c_acc * k;
        out[q] = y[q] + c_out * a;
    }
}

#ifndef Z4C_BLOCKS  // kernels of a whole grid
// The NewRad band needs the interior rhs at each band point's clamped neighbour, a point on a face of the
// interior cube [band, n − band)³. The fused interior kernel keeps the rhs there (and only there) in `face`:
// face 2a + s holds the points with index band (s = 0) or n − band − 1 (s = 1) along axis a, m² of them
// (m = n − 2·band), indexed by the other two indices minus band, in axis order; field f of entry e at
// f·6m² + e. An edge or corner point is kept on each of its faces.
__device__ __forceinline__ long long face_entry(int a, int s, const int* j, int band, int m) {
    int b0 = a == 0 ? 1 : 0, b1 = a == 2 ? 1 : 2;
    return ((long long)(2 * a + s) * m + (j[b0] - band)) * m + (j[b1] - band);
}

#ifdef STAGE_z4c_rk4_interior
// Interior points: the rhs of z4c_rhs_interior, then the stage update; with keep_faces the rhs on the faces
// of the interior cube also goes to `face` (for z4c_rk4_band with NewRad).
extern "C" __global__ void z4c_rk4_interior(const double* __restrict__ x, const double* __restrict__ y,
                                            double* __restrict__ out, double* __restrict__ acc,
                                            double* __restrict__ face, int keep_faces,
                                            int n, int band, int nf, double h, double eps_ko, double ko_shift,
                                            double kappa1, double kappa2, double eta,
                                            int evolve_lapse, int harmonic, int evolve_shift,
                                            int stage, double c_out, double c_acc) {
    int m = n - 2 * band;
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= (long long)m * m * m) return;
    int iz = band + t % m, iy = band + (t / m) % m, ix = band + t / ((long long)m * m);
    long long npts = (long long)n * n * n;
    long long p = ((long long)ix * n + iy) * n + iz;
    double rv[NF_MAX];
    z4c_rhs_point(x, ix, iy, iz, n, 0, n, nf, h, eps_ko, ko_shift, kappa1, kappa2, eta, evolve_lapse, harmonic, evolve_shift, rv);
    for (int f = 0; f < nf; f++) rk4_update(stage, (long long)f * npts + p, (long long)f * npts + p, rv[f], y, out, acc, c_out, c_acc);
    if (!keep_faces) return;
    const int j[3] = {ix, iy, iz};
    long long fs = 6LL * m * m;
    for (int a = 0; a < 3; a++)
        for (int s = 0; s < 2; s++)
            if (j[a] == (s == 0 ? band : n - band - 1)) {
                long long e = face_entry(a, s, j, band, m);
                for (int f = 0; f < nf; f++) face[(long long)f * fs + e] = rv[f];
            }
}

#endif

#ifndef Z4C_STAGES
// Band points: the rhs of z4c_rhs_band (NewRad: the interior rhs at the clamped neighbour from `face`,
// written by z4c_rk4_interior of the same stage), then the stage update.
extern "C" __global__ void z4c_rk4_band(const double* __restrict__ x, const double* __restrict__ y,
                                        double* __restrict__ out, double* __restrict__ acc,
                                        const double* __restrict__ face, const double* __restrict__ w,
                                        int n, int band, int nf, double h, int newrad,
                                        int stage, double c_out, double c_acc) {
    long long npts = (long long)n * n * n;
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npts) return;
    int iz = p % n, iy = (p / n) % n, ix = p / ((long long)n * n);
    bool edge = ix < band || ix >= n - band || iy < band || iy >= n - band || iz < band || iz >= n - band;
    if (!edge) return;
    double ri[NF_MAX];
    if (newrad) {
        int m = n - 2 * band;
        const int i[3] = {ix, iy, iz};
        const int j[3] = {clamp_band(ix, n, band), clamp_band(iy, n, band), clamp_band(iz, n, band)};
        // an axis along which the point lies outside the interior: its neighbour is on that face
        int a = i[0] != j[0] ? 0 : (i[1] != j[1] ? 1 : 2);
        long long e = face_entry(a, i[a] < band ? 0 : 1, j, band, m);
        long long fs = 6LL * m * m;
        for (int f = 0; f < nf; f++) ri[f] = face[(long long)f * fs + e];
    }
    double rv[NF_MAX];
    band_rhs_point(x, 0, n, w, ix, iy, iz, p, n, band, nf, h, newrad, ri, rv);
    for (int f = 0; f < nf; f++) rk4_update(stage, (long long)f * npts + p, (long long)f * npts + p, rv[f], y, out, acc, c_out, c_acc);
}

#endif  // Z4C_STAGES

// ---- slab versions, for RAM expansion ----
// u: x-planes [ux0, ux0 + unx) with halo; du: the slab's own planes [dx0, dx0 + dnx).
#ifdef STAGE_z4c_lsrk_stage_slab
extern "C" __global__ void z4c_lsrk_stage_slab(const double* __restrict__ u, int ux0, int unx,
                                               double* __restrict__ du, int dx0, int dnx,
                                               const double* __restrict__ w, int n, int band, int nf, double h,
                                               double eps_ko, double ko_shift, double kappa1, double kappa2, double eta,
                                               int evolve_lapse, int harmonic, int evolve_shift, int newrad,
                                               double a, double dt) {
    long long nn = (long long)n * n;
    long long npd = (long long)dnx * nn;
    long long pd = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (pd >= npd) return;
    int iz = pd % n, iy = (pd / n) % n, ix = dx0 + (int)(pd / nn);
    long long gp = ((long long)ix * n + iy) * n + iz;
    double rv[NF_MAX];
    lsrk_rhs_point(u, ux0, unx, w, ix, iy, iz, gp, n, band, nf, h, eps_ko, ko_shift, kappa1, kappa2, eta, evolve_lapse, harmonic, evolve_shift, newrad, rv);
    for (int f = 0; f < nf; f++) {
        long long q = (long long)f * npd + pd;
        du[q] = a == 0.0 ? dt * rv[f] : a * du[q] + dt * rv[f];
    }
}

#endif

#ifndef Z4C_STAGES
// out (slab planes [dx0, dx0 + dnx)) = u (planes from ux0) + c·du, the update of
// axpy_inplace with the same operation, so steps with RAM expansion equal those without it bitwise.
extern "C" __global__ void lsrk_update_slab(const double* __restrict__ u, int ux0, int unx,
                                            const double* __restrict__ du, double* __restrict__ out,
                                            int dx0, int dnx, int n, int nf, double c) {
    long long nn = (long long)n * n;
    long long npd = (long long)dnx * nn;
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= npd * nf) return;
    long long f = t / npd, pd = t % npd;
    long long pu = (long long)(dx0 - ux0) * nn + pd;
    out[t] = u[f * (long long)unx * nn + pu] + c * du[t];
}
#endif  // Z4C_STAGES
#endif  // Z4C_BLOCKS
