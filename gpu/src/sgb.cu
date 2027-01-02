// Scalar–Gauss–Bonnet gravity in modified harmonic gauge on the GPU (roadmap 5k; release 0.11): the right-hand side of
// solver::gh::grid::GhGrid::rhs_kernel with solver::sgb::grid::SgbKernel, operation by operation as on the processor (no
// fused multiply-add), so that the results agree bit for bit. Compiled after gh.cu with GH_NF = 27, whose stencils,
// radiative band, RK4 updates, refill, refinement and copy kernels it uses.
//
// Fields per point: g_ab (10), φ, ∂_t g_ab (10), ∂_t φ (or q = ∂_t φ − β^i ∂_i φ, prm[10]), H_a (4), w (the coupling is w λ).

#define SG_PHI 10
#define SG_Q 11
#define SG_DPHI 21
#define SG_H 22
#define SG_W 26
#define SG_SECOND 11
#define SG_NU 11

typedef double SgM4[4][4];

// sgb::equations::inverse
__device__ __forceinline__ void sg_inverse(const SgM4 g, SgM4 gi, double* lapse, double nu[4]) {
    double gxx = g[1][1], gxy = g[1][2], gxz = g[1][3], gyy = g[2][2], gyz = g[2][3], gzz = g[3][3];
    double cxx = gyy * gzz - gyz * gyz;
    double cxy = gxz * gyz - gxy * gzz;
    double cxz = gxy * gyz - gxz * gyy;
    double cyy = gxx * gzz - gxz * gxz;
    double cyz = gxy * gxz - gxx * gyz;
    double czz = gxx * gyy - gxy * gxy;
    double idet = 1.0 / (gxx * cxx + gxy * cxy + gxz * cxz);
    double gup[3][3] = {{cxx * idet, cxy * idet, cxz * idet}, {cxy * idet, cyy * idet, cyz * idet}, {cxz * idet, cyz * idet, czz * idet}};
    double b[3];
    for (int i = 0; i < 3; i++) b[i] = gup[i][0] * g[0][1] + gup[i][1] * g[0][2] + gup[i][2] * g[0][3];
    double n2 = b[0] * g[0][1] + b[1] * g[0][2] + b[2] * g[0][3] - g[0][0];
    double ia2 = 1.0 / n2;
    gi[0][0] = -ia2;
    for (int i = 0; i < 3; i++) {
        gi[0][i + 1] = b[i] * ia2;
        gi[i + 1][0] = b[i] * ia2;
        for (int j = 0; j < 3; j++) gi[i + 1][j + 1] = gup[i][j] - b[i] * b[j] * ia2;
    }
    double n = sqrt(n2);
    *lapse = n;
    for (int a = 0; a < 4; a++) nu[a] = -n * gi[0][a];
}

__device__ __forceinline__ void sg_mul(const SgM4 a, const SgM4 b, SgM4 out) {
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) {
            double s = 0.0;
            for (int c = 0; c < 4; c++) s += a[i][c] * b[c][j];
            out[i][j] = s;
        }
}

__device__ __forceinline__ void sg_raise2(const SgM4 gi, const SgM4 a, SgM4 out) {
    SgM4 mixed;
    sg_mul(gi, a, mixed);
    sg_mul(mixed, gi, out);
}

__device__ __forceinline__ double sg_dot(const SgM4 a, const SgM4 b) {
    double s = 0.0;
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) s += a[i][j] * b[i][j];
    return s;
}

__device__ __forceinline__ void sg_gb_terms(const SgM4 g, const SgM4 gi, const SgM4 rb, const SgM4 ric, double r, const SgM4 b, const SgM4 b_up, SgM4 out) {
    double tr = sg_dot(gi, b);
    double rdb = sg_dot(ric, b_up);
    SgM4 bg, x;
    sg_mul(b, gi, bg);
    sg_mul(bg, ric, x);
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            out[i][j] = 8.0 * (rb[i][j] - tr * ric[i][j] + x[i][j] + x[j][i]) + g[i][j] * (2.0 * r * tr - 4.0 * rdb) - 4.0 * r * b[i][j];
}

__device__ __forceinline__ void sg_gauge_terms(const SgM4 g, const SgM4 gi, const SgM4 hat_mixed, const SgM4 hat_dn, const SgM4 hat_up, double hat_tr, const SgM4 dc, SgM4 out) {
    double div = sg_dot(gi, dc);
    double tr = sg_dot(hat_up, dc) - 0.5 * hat_tr * div;
    SgM4 x;
    sg_mul(hat_mixed, dc, x);
    for (int a = 0; a < 4; a++)
        for (int b = 0; b < 4; b++) out[a][b] = -0.5 * (x[a][b] + x[b][a] - hat_dn[a][b] * div) + 0.5 * g[a][b] * tr;
}

struct SgJet {
    SgM4 g;
    SgM4 dg[4];
    SgM4 ddg[4][4];
    double dphi[4];
    SgM4 ddphi;
    double hh[4];
    SgM4 dh;
};

// sgb::equations::curvature
__device__ __forceinline__ void sg_curvature(const SgJet* j, const SgM4 gi, SgM4 gam[4], SgM4 riem[4][4], SgM4 ric, double* r) {
    for (int c = 0; c < 4; c++)
        for (int a = 0; a < 4; a++)
            for (int b = 0; b < 4; b++) gam[c][a][b] = 0.5 * (j->dg[a][c][b] + j->dg[b][c][a] - j->dg[c][a][b]);
    SgM4 gup[4];
    for (int e = 0; e < 4; e++)
        for (int a = 0; a < 4; a++)
            for (int b = 0; b < 4; b++) {
                double s = 0.0;
                for (int f = 0; f < 4; f++) s += gi[e][f] * gam[f][a][b];
                gup[e][a][b] = s;
            }
    for (int a = 0; a < 4; a++)
        for (int b = 0; b < 4; b++)
            for (int c = 0; c < 4; c++)
                for (int d = 0; d < 4; d++) {
                    double s = 0.5 * (j->ddg[b][c][a][d] + j->ddg[a][d][b][c] - j->ddg[a][c][b][d] - j->ddg[b][d][a][c]);
                    for (int e = 0; e < 4; e++) s += gup[e][b][c] * gam[e][a][d] - gup[e][b][d] * gam[e][a][c];
                    riem[a][b][c][d] = s;
                }
    for (int b = 0; b < 4; b++)
        for (int d = 0; d < 4; d++) {
            double s = 0.0;
            for (int a = 0; a < 4; a++)
                for (int c = 0; c < 4; c++) s += gi[a][c] * riem[a][b][c][d];
            ric[b][d] = s;
        }
    *r = sg_dot(gi, ric);
}

// Curvature::raised, one index (pos) at a time: o = g^{..e} t_{..e..}. Flat arrays (a·64 + b·16 + c·4 + d).
__device__ __forceinline__ void sg_raise(const SgM4 gi, const double* t, double* o, int pos) {
    int stride = pos == 0 ? 64 : pos == 1 ? 16 : pos == 2 ? 4 : 1;
    for (int i = 0; i < 256; i++) {
        int k = (i / stride) % 4;
        int base = i - k * stride;
        double s = 0.0;
        for (int e = 0; e < 4; e++) s += gi[k][e] * t[base + e * stride];
        o[i] = s;
    }
}

// Curvature::gauss_bonnet
__device__ __forceinline__ double sg_gauss_bonnet(const SgM4 gi, const SgM4 riem[4][4], const SgM4 ric, double r, SgM4 p) {
    double t0[256], t1[256];
    for (int i = 0; i < 256; i++) t1[i] = riem[i / 64][(i / 16) % 4][(i / 4) % 4][i % 4];
    sg_raise(gi, t1, t0, 0);
    sg_raise(gi, t0, t1, 1);
    sg_raise(gi, t1, t0, 2);
    sg_raise(gi, t0, t1, 3);
    SgM4 ric_up;
    sg_raise2(gi, ric, ric_up);
    double k = 0.0;
    for (int a = 0; a < 4; a++)
        for (int b = 0; b < 4; b++) {
            double v = 0.0;
            for (int c = 0; c < 4; c++)
                for (int d = 0; d < 4; d++) v += riem[a][b][c][d] * t1[a * 64 + b * 16 + c * 4 + d];
            k += v;
        }
    for (int b = 0; b < 4; b++)
        for (int d = 0; d < 4; d++)
            p[b][d] = t1[b * 16 + d] - (gi[0][0] * ric_up[b][d] - gi[0][d] * ric_up[b][0] - gi[b][0] * ric_up[0][d] + gi[b][d] * ric_up[0][0]) +
                      0.5 * r * (gi[0][0] * gi[b][d] - gi[0][d] * gi[b][0]);
    return k - 4.0 * sg_dot(ric, ric_up) + r * r;
}

// sgb::linear::solve
__device__ __forceinline__ bool sg_solve(double m[SG_NU][SG_NU], double* r, double* x) {
    for (int c = 0; c < SG_NU; c++) {
        int p = c;
        for (int i = c + 1; i < SG_NU; i++)
            if (fabs(m[i][c]) > fabs(m[p][c])) p = i;
        if (m[p][c] == 0.0 || !(fabs(m[p][c]) <= 1.7976931348623157e308)) return false;
        if (p != c) {
            for (int k = 0; k < SG_NU; k++) {
                double t = m[p][k];
                m[p][k] = m[c][k];
                m[c][k] = t;
            }
            double t = r[p];
            r[p] = r[c];
            r[c] = t;
        }
        double inv = 1.0 / m[c][c];
        for (int i = c + 1; i < SG_NU; i++) {
            double f = m[i][c] * inv;
            if (f != 0.0) {
                for (int k = c + 1; k < SG_NU; k++) m[i][k] -= f * m[c][k];
                r[i] -= f * r[c];
            }
        }
    }
    for (int c = SG_NU - 1; c >= 0; c--) {
        double s = r[c];
        for (int k = c + 1; k < SG_NU; k++) s -= m[c][k] * x[k];
        x[c] = s / m[c][c];
    }
    return true;
}

// sgb::equations::second_time_derivatives (β″ = b2). The tt entries of j->ddg and j->ddphi must be zero.
__device__ __forceinline__ bool sg_second(const SgJet* j, double b1, double b2, double a_tilde, double a_hat, double kappa, double rho, double* xout) {
    const SgM4& g = j->g;
    SgM4 gi, gam[4], riem[4][4], ric;
    double n, nu[4], r;
    sg_inverse(g, gi, &n, nu);
    sg_curvature(j, gi, gam, riem, ric, &r);
    SgM4 tilde, hat_up, hat_mixed, hat_dn;
    for (int a = 0; a < 4; a++)
        for (int b = 0; b < 4; b++) {
            tilde[a][b] = gi[a][b] - a_tilde * nu[a] * nu[b];
            hat_up[a][b] = gi[a][b] - a_hat * nu[a] * nu[b];
            hat_mixed[a][b] = a == b ? 1.0 : 0.0;
            hat_dn[a][b] = g[a][b];
        }
    for (int b = 0; b < 4; b++) hat_mixed[0][b] += a_hat * n * nu[b];
    hat_dn[0][0] -= a_hat * n * n;
    double hat_tr = 4.0 + a_hat;

    double cc[4];
    for (int c = 0; c < 4; c++) cc[c] = j->hh[c] + sg_dot(tilde, gam[c]);
    SgM4 dc;
    for (int d = 0; d < 4; d++) {
        SgM4 dgi;
        sg_raise2(gi, j->dg[d], dgi);
        double dn = -0.5 * n * n * n * dgi[0][0];
        double dnu[4];
        for (int a = 0; a < 4; a++) dnu[a] = -dn * gi[0][a] + n * dgi[0][a];
        for (int c = 0; c < 4; c++) {
            double s = j->dh[d][c];
            for (int a = 0; a < 4; a++)
                for (int b = 0; b < 4; b++) {
                    double dt = -dgi[a][b] - a_tilde * (dnu[a] * nu[b] + nu[a] * dnu[b]);
                    s += dt * gam[c][a][b] + tilde[a][b] * (j->ddg[d][a][c][b] - 0.5 * j->ddg[d][c][a][b]);
                }
            for (int e = 0; e < 4; e++)
                for (int f = 0; f < 4; f++) s -= gi[e][f] * gam[f][d][c] * cc[e];
            dc[d][c] = s;
        }
    }

    SgM4 hess, b, b_up, rb;
    for (int a = 0; a < 4; a++)
        for (int c = 0; c < 4; c++) {
            double s = j->ddphi[a][c];
            for (int e = 0; e < 4; e++)
                for (int f = 0; f < 4; f++) s -= gi[e][f] * gam[f][a][c] * j->dphi[e];
            hess[a][c] = s;
            b[a][c] = b1 * s + b2 * j->dphi[a] * j->dphi[c];
        }
    sg_raise2(gi, b, b_up);
    for (int i = 0; i < 4; i++)
        for (int k = 0; k < 4; k++) {
            double s = 0.0;
            for (int c = 0; c < 4; c++)
                for (int d = 0; d < 4; d++) s += riem[c][i][d][k] * b_up[c][d];
            rb[i][k] = s;
        }
    SgM4 ptt;
    double gb = sg_gauss_bonnet(gi, riem, ric, r, ptt);

    double src[SG_NU], m[SG_NU][SG_NU];
    {
        SgM4 e_gb, e_c;
        sg_gb_terms(g, gi, rb, ric, r, b, b_up, e_gb);
        sg_gauge_terms(g, gi, hat_mixed, hat_dn, hat_up, hat_tr, dc, e_c);
        double nc = nu[0] * cc[0] + nu[1] * cc[1] + nu[2] * cc[2] + nu[3] * cc[3];
        double n_dn[4] = {-n, 0.0, 0.0, 0.0};
        for (int k = 0; k < 10; k++) {
            int a = GH_PA[k], c = GH_PB[k];
            double damp = -0.5 * kappa * (n_dn[a] * cc[c] + n_dn[c] * cc[a] - (1.0 + rho) * nc * g[a][c]);
            src[k] = ric[a][c] - j->dphi[a] * j->dphi[c] + e_gb[a][c] + e_c[a][c] + damp;
        }
        src[10] = sg_dot(gi, hess) + b1 * gb;
    }

    double gtt = gi[0][0];
    for (int col = 0; col < 10; col++) {
        SgM4 x, dric, drb, ddc, d_gb, d_c;
        for (int a = 0; a < 4; a++)
            for (int c = 0; c < 4; c++) {
                x[a][c] = 0.0;
                ddc[a][c] = 0.0;
            }
        x[GH_PA[col]][GH_PB[col]] = 1.0;
        x[GH_PB[col]][GH_PA[col]] = 1.0;
        double xt[4] = {0.0, 0.0, 0.0, 0.0}, bx[4] = {0.0, 0.0, 0.0, 0.0};
        for (int k = 0; k < 4; k++)
            for (int c = 0; c < 4; c++) {
                xt[k] += gi[0][c] * x[c][k];
                bx[k] += b_up[0][c] * x[c][k];
            }
        double tr = sg_dot(gi, x);
        double xtt = gi[0][0] * xt[0] + gi[0][1] * xt[1] + gi[0][2] * xt[2] + gi[0][3] * xt[3];
        double xb = sg_dot(x, b_up);
        for (int i = 0; i < 4; i++)
            for (int k = 0; k < 4; k++) {
                dric[i][k] = -0.5 * gtt * x[i][k];
                drb[i][k] = -0.5 * b_up[0][0] * x[i][k];
            }
        for (int k = 0; k < 4; k++) {
            dric[0][k] += 0.5 * xt[k];
            dric[k][0] += 0.5 * xt[k];
            drb[0][k] += 0.5 * bx[k];
            drb[k][0] += 0.5 * bx[k];
        }
        dric[0][0] -= 0.5 * tr;
        drb[0][0] -= 0.5 * xb;
        double dr = -(gtt * tr - xtt);
        sg_gb_terms(g, gi, drb, dric, dr, b, b_up, d_gb);
        for (int c = 0; c < 4; c++)
            for (int a = 0; a < 4; a++) ddc[0][c] += tilde[0][a] * x[a][c];
        ddc[0][0] -= 0.5 * sg_dot(tilde, x);
        sg_gauge_terms(g, gi, hat_mixed, hat_dn, hat_up, hat_tr, ddc, d_c);
        for (int k = 0; k < 10; k++) {
            int a = GH_PA[k], c = GH_PB[k];
            m[k][col] = dric[a][c] + d_gb[a][c] + d_c[a][c];
        }
        m[10][col] = -4.0 * b1 * sg_dot(ptt, x);
    }
    {
        SgM4 bt, bt_up, rbt, d_phi;
        for (int a = 0; a < 4; a++)
            for (int c = 0; c < 4; c++) {
                bt[a][c] = 0.0;
                bt_up[a][c] = b1 * gi[0][a] * gi[0][c];
            }
        bt[0][0] = b1;
        for (int i = 0; i < 4; i++)
            for (int k = 0; k < 4; k++) {
                double s = 0.0;
                for (int c = 0; c < 4; c++)
                    for (int d = 0; d < 4; d++) s += riem[c][i][d][k] * bt_up[c][d];
                rbt[i][k] = s;
            }
        sg_gb_terms(g, gi, rbt, ric, r, bt, bt_up, d_phi);
        for (int k = 0; k < 10; k++) m[k][10] = d_phi[GH_PA[k]][GH_PB[k]];
        m[10][10] = gtt;
    }
    for (int k = 0; k < SG_NU; k++) src[k] = -src[k];
    return sg_solve(m, src, xout);
}

// sgb::grid::shift_and_derivatives: β^i, and db[a][i] = ∂_a β^i
__device__ void sg_shift_and_derivatives(const SgJet* j, double b[3], double db[4][3]) {
    const SgM4& g = j->g;
    double gxx = g[1][1], gxy = g[1][2], gxz = g[1][3], gyy = g[2][2], gyz = g[2][3], gzz = g[3][3];
    double cxx = gyy * gzz - gyz * gyz;
    double cxy = gxz * gyz - gxy * gzz;
    double cxz = gxy * gyz - gxz * gyy;
    double cyy = gxx * gzz - gxz * gxz;
    double cyz = gxy * gxz - gxx * gyz;
    double czz = gxx * gyy - gxy * gxy;
    double idet = 1.0 / (gxx * cxx + gxy * cxy + gxz * cxz);
    double gup[3][3] = {{cxx * idet, cxy * idet, cxz * idet}, {cxy * idet, cyy * idet, cyz * idet}, {cxz * idet, cyz * idet, czz * idet}};
    b[0] = (cxx * g[0][1] + cxy * g[0][2] + cxz * g[0][3]) * idet;
    b[1] = (cxy * g[0][1] + cyy * g[0][2] + cyz * g[0][3]) * idet;
    b[2] = (cxz * g[0][1] + cyz * g[0][2] + czz * g[0][3]) * idet;
    for (int a = 0; a < 4; a++) {
        double w[3];
        for (int k = 0; k < 3; k++) w[k] = j->dg[a][0][k + 1] - (j->dg[a][k + 1][1] * b[0] + j->dg[a][k + 1][2] * b[1] + j->dg[a][k + 1][3] * b[2]);
        for (int i = 0; i < 3; i++) db[a][i] = gup[i][0] * w[0] + gup[i][1] * w[1] + gup[i][2] * w[2];
    }
}

// GhGrid::along_shift of field f: β^i ∂_i by lopsided differences
__device__ double sg_along_shift(const double* u, GhDims d, unsigned code, int ix, int iy, int iz, const double b[3], double i12h, int f) {
    double s = 0.0;
    for (int a = 0; a < 3; a++) {
        if (gh_left(code, a) == 3 && gh_right(code, a) == 3) {
#define V(k) u[gh_nb(d, ix, iy, iz, a, k) * GH_NF + f]
            double d1 = V(1) - V(-1), d2 = V(2) - V(-2), d3 = V(3) - V(-3);
            double sixth = V(3) - 6.0 * V(2) + 15.0 * V(1) - 20.0 * V(0) + 15.0 * V(-1) - 6.0 * V(-2) + V(-3);
            s += b[a] * (10.5 * d1 - 3.0 * d2 + 0.5 * d3) + 0.5 * fabs(b[a]) * sixth;
#undef V
        }
    }
    return s * i12h;
}

// GhGrid::rhs_kernel with SgbKernel for one point. prm: λ, Ã, Â, κ, ρ, v_x, v_y, v_z, ε_KO, the shift term (GhGrid::set_shift_term) on or off,
// ScalarScheme::Upwind on or off.
extern "C" __global__ void sgb_rhs(const double* __restrict__ u, double* __restrict__ rhs, const unsigned* __restrict__ codes,
                                   int nx, int ny, int nz, int periodic, int band, double h, const double* __restrict__ prm) {
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    long long npts = (long long)nx * ny * nz;
    if (p >= npts) return;
    int iz = (int)(p % nz), iy = (int)((p / nz) % ny), ix = (int)(p / ((long long)ny * nz));
    double* row = rhs + p * GH_NF;
    for (int f = 0; f < GH_NF; f++) row[f] = 0.0;
    if (!periodic) {
        if (ix < band || iy < band || iz < band || ix >= nx - band || iy >= ny - band || iz >= nz - band) return;
    }
    unsigned code = codes[p];
    if ((code & GH_ACTIVE) == 0u) return;
    GhDims d = {nx, ny, nz, periodic};
    double i12h = 1.0 / (12.0 * h);
    double i12h2 = 1.0 / (12.0 * h * h);
    const double* up = u + p * GH_NF;
    double d1[3][GH_NF], d2[6][SG_SECOND];
    for (int a = 0; a < 3; a++) {
        int s1 = gh_first(gh_left(code, a), gh_right(code, a));
        int s2 = gh_second(gh_left(code, a), gh_right(code, a));
        for (int c = 0; c < GH_NF; c++) d1[a][c] = gh_apply(u, d, s1, ix, iy, iz, a, c) * i12h;
        for (int c = 0; c < SG_SECOND; c++) d2[GH_SYM3[a][a]][c] = gh_apply(u, d, s2, ix, iy, iz, a, c) * i12h2;
    }
    const int pa[3] = {0, 0, 1}, pb[3] = {1, 2, 2};
    for (int m = 0; m < 3; m++) {
        int a = pa[m], b = pb[m];
        int sa = gh_first(gh_left(code, a), gh_right(code, a));
        // one component at a time with a scalar sum: summing all components into an array here, CUDA 12.4 compiles wrongly
        // (the first two come out wrong at every optimisation level; the same text as C++ is right)
        for (int c = 0; c < SG_SECOND; c++) {
            double v = 0.0;
            for (int k = 0; k < GH_SLEN[sa]; k++) {
                long long q = gh_nb(d, ix, iy, iz, a, GH_SOFF[sa][k]);
                int qz = (int)(q % nz), qy = (int)((q / nz) % ny), qx = (int)(q / ((long long)ny * nz));
                unsigned cq = codes[q];
                int sb = gh_first(gh_left(cq, b), gh_right(cq, b));
                v += GH_SW[sa][k] * (gh_apply(u, d, sb, qx, qy, qz, b, c) * i12h);
            }
            d2[GH_SYM3[a][b]][c] = v * i12h;
        }
    }
    // SgbKernel::jet
    SgJet j;
    for (int a = 0; a < 4; a++) {
        j.hh[a] = up[SG_H + a];
        j.dh[0][a] = 0.0;
        for (int b = 0; b < 4; b++) {
            int s = GH_SYM4[a][b];
            j.g[a][b] = up[s];
            j.dg[0][a][b] = up[SG_Q + s];
            j.ddg[0][0][a][b] = 0.0;
            for (int i = 0; i < 3; i++) {
                j.dg[i + 1][a][b] = d1[i][s];
                j.ddg[0][i + 1][a][b] = d1[i][SG_Q + s];
                j.ddg[i + 1][0][a][b] = d1[i][SG_Q + s];
                for (int k = 0; k < 3; k++) j.ddg[i + 1][k + 1][a][b] = d2[GH_SYM3[i][k]][s];
            }
        }
    }
    j.dphi[0] = up[SG_DPHI];
    j.ddphi[0][0] = 0.0;
    for (int i = 0; i < 3; i++) {
        j.dphi[i + 1] = d1[i][SG_PHI];
        j.ddphi[0][i + 1] = d1[i][SG_DPHI];
        j.ddphi[i + 1][0] = d1[i][SG_DPHI];
        for (int k = 0; k < 3; k++) j.ddphi[i + 1][k + 1] = d2[GH_SYM3[i][k]][SG_PHI];
        for (int a = 0; a < 4; a++) {
            j.dh[i + 1][a] = d1[i][SG_H + a];
            j.dh[0][a] -= prm[5 + i] * d1[i][SG_H + a];
        }
    }
    // SgbKernel::rhs_along: ∂_t φ and ∂_i ∂_t φ from q before the solution, ∂_t q after it
    bool upwind = prm[10] != 0.0;
    double b_up[3], db[4][3], p_rate = 0.0, along_p = 0.0, along_q = 0.0, lopsided_q = 0.0;
    if (upwind) {
        sg_shift_and_derivatives(&j, b_up, db);
        p_rate = up[SG_DPHI] + sg_along_shift(u, d, code, ix, iy, iz, b_up, i12h, SG_PHI);
        lopsided_q = sg_along_shift(u, d, code, ix, iy, iz, b_up, i12h, SG_DPHI);
        for (int i = 0; i < 3; i++) {
            double dp = d1[i][SG_DPHI];
            for (int k = 0; k < 3; k++) dp += db[i + 1][k] * j.dphi[k + 1] + b_up[k] * j.ddphi[i + 1][k + 1];
            j.ddphi[0][i + 1] = dp;
            j.ddphi[i + 1][0] = dp;
            along_p += b_up[i] * dp;
            along_q += b_up[i] * d1[i][SG_DPHI];
        }
        j.dphi[0] = p_rate;
    }
    double x[SG_NU];
    bool ok = sg_second(&j, prm[0] * up[SG_W], 0.0, prm[1], prm[2], prm[3], prm[4], x);
    for (int f = 0; f < SG_Q; f++) row[f] = up[SG_Q + f];
    for (int f = 0; f < SG_NU; f++) row[SG_Q + f] = ok ? x[f] : __longlong_as_double(0x7ff8000000000000LL);
    if (upwind) {
        row[SG_PHI] = p_rate;
        if (ok) {
            double moving = db[0][0] * j.dphi[1] + db[0][1] * j.dphi[2] + db[0][2] * j.dphi[3];
            row[SG_DPHI] = x[SG_PHI] - moving - along_p + (lopsided_q - along_q);
        }
    }
    for (int a = 0; a < 4; a++) row[SG_H + a] = j.dh[0][a];
    row[SG_W] = 0.0;
    if (prm[9] != 0.0) {
        double gxx = up[4], gxy = up[5], gxz = up[6], gyy = up[7], gyz = up[8], gzz = up[9];
        double cxx = gyy * gzz - gyz * gyz;
        double cxy = gxz * gyz - gxy * gzz;
        double cxz = gxy * gyz - gxz * gyy;
        double cyy = gxx * gzz - gxz * gxz;
        double cyz = gxy * gxz - gxx * gyz;
        double czz = gxx * gyy - gxy * gxy;
        double idet = 1.0 / (gxx * cxx + gxy * cxy + gxz * cxz);
        double b[3] = {(cxx * up[1] + cxy * up[2] + cxz * up[3]) * idet, (cxy * up[1] + cyy * up[2] + cyz * up[3]) * idet,
                       (cxz * up[1] + cyz * up[2] + czz * up[3]) * idet};
        int shifted = upwind ? SG_PHI : SG_SECOND;  // SgbKernel::shifted
        for (int f = 0; f < shifted; f++) {
            double s = 0.0;
            for (int a = 0; a < 3; a++) {
                if (gh_left(code, a) == 3 && gh_right(code, a) == 3) {
#define V(k) u[gh_nb(d, ix, iy, iz, a, k) * GH_NF + f]
                    s += b[a] * b[a] * (V(3) - 6.0 * V(2) + 15.0 * V(1) - 20.0 * V(0) + 15.0 * V(-1) - 6.0 * V(-2) + V(-3));
#undef V
                }
            }
            row[SG_SECOND + f] += i12h2 * s;
        }
    }
    double eps_ko = prm[8];
    if (eps_ko != 0.0) {
        double scale = eps_ko / (64.0 * h);
        for (int f = 0; f < SG_H; f++) {
            double s = 0.0;
            for (int a = 0; a < 3; a++) {
                if (gh_left(code, a) == 3 && gh_right(code, a) == 3) {
#define V(k) u[gh_nb(d, ix, iy, iz, a, k) * GH_NF + f]
                    s += V(3) - 6.0 * V(2) + 15.0 * V(1) - 20.0 * V(0) + 15.0 * V(-1) - 6.0 * V(-2) + V(-3);
#undef V
                }
            }
            row[f] += scale * s;
        }
    }
}
