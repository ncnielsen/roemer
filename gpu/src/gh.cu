// The generalized harmonic (GH) system on the GPU (roadmap 7b, 2n; release 0.11): the right-hand side of
// solver::gh::grid::GhGrid::rhs, its radiative band, the RK4 updates and the refill of the excised shell, operation
// by operation as on the processor (no fused multiply-add), so that the results agree bit for bit.
//
// Layout as on the processor: GH_NF values per point, point (ix, iy, iz) at ((ix·ny + iy)·nz + iz)·GH_NF.
// Fields: ψ_ab at 0 (10, order tt tx ty tz xx xy xz yy yz zz), Q_ab = ∂_t ψ_ab at 10, the stored H_a at 20.
// Every point carries an availability code (solver::gh::stencils): per axis the evolved points on the left and
// right (0..3, two bits each) and bit 12 for an evolved point.

// (another system on these grids defines its own count before including this file: sgb.cu)
#ifndef GH_NF
#define GH_NF 24
#endif
#define GH_G 0
#define GH_Q 10
#define GH_H 20

// solver::gh::stencils: D1_C, D1_B, D1_F, D1_BR, D1_FR, D2_C, D2_B, D2_F, D2_BR, D2_FR
__constant__ int GH_SLEN[10] = {4, 5, 5, 5, 5, 5, 6, 6, 6, 6};
__constant__ int GH_SOFF[10][6] = {
    {-2, -1, 1, 2, 0, 0}, {-1, 0, 1, 2, 3, 0}, {0, 1, 2, 3, 4, 0}, {1, 0, -1, -2, -3, 0}, {0, -1, -2, -3, -4, 0},
    {-2, -1, 0, 1, 2, 0}, {-1, 0, 1, 2, 3, 4}, {0, 1, 2, 3, 4, 5}, {1, 0, -1, -2, -3, -4}, {0, -1, -2, -3, -4, -5}};
__constant__ double GH_SW[10][6] = {
    {1.0, -8.0, 8.0, -1.0, 0.0, 0.0},       {-3.0, -10.0, 18.0, -6.0, 1.0, 0.0},       {-25.0, 48.0, -36.0, 16.0, -3.0, 0.0},
    {3.0, 10.0, -18.0, 6.0, -1.0, 0.0},     {25.0, -48.0, 36.0, -16.0, 3.0, 0.0},      {-1.0, 16.0, -30.0, 16.0, -1.0, 0.0},
    {10.0, -15.0, -4.0, 14.0, -6.0, 1.0},   {45.0, -154.0, 214.0, -156.0, 61.0, -10.0}, {10.0, -15.0, -4.0, 14.0, -6.0, 1.0},
    {45.0, -154.0, 214.0, -156.0, 61.0, -10.0}};

__constant__ int GH_SYM4[4][4] = {{0, 1, 2, 3}, {1, 4, 5, 6}, {2, 5, 7, 8}, {3, 6, 8, 9}};
__constant__ int GH_PA[10] = {0, 0, 0, 0, 1, 1, 1, 2, 2, 3};
__constant__ int GH_PB[10] = {0, 1, 2, 3, 1, 2, 3, 2, 3, 3};
__constant__ int GH_SYM3[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};

#define GH_ACTIVE (1u << 12)

__device__ __forceinline__ int gh_left(unsigned code, int a) { return (int)((code >> (4 * a)) & 3u); }
__device__ __forceinline__ int gh_right(unsigned code, int a) { return (int)((code >> (4 * a + 2)) & 3u); }

// stencils::first / stencils::second
__device__ __forceinline__ int gh_first(int l, int r) {
    if (l >= 2 && r >= 2) return 0;
    if (l <= r) return l == 1 ? 1 : 2;
    return r == 1 ? 3 : 4;
}
__device__ __forceinline__ int gh_second(int l, int r) { return 5 + gh_first(l, r); }

struct GhDims {
    int nx, ny, nz, periodic;
};

// GhGrid::nb
__device__ __forceinline__ long long gh_nb(GhDims d, int ix, int iy, int iz, int a, int o) {
    int j[3] = {ix, iy, iz};
    int n[3] = {d.nx, d.ny, d.nz};
    int v = j[a] + o;
    if (d.periodic) v = ((v % n[a]) + n[a]) % n[a];
    j[a] = v;
    return ((long long)j[0] * d.ny + j[1]) * d.nz + j[2];
}

// GhGrid::apply
__device__ __forceinline__ double gh_apply(const double* u, GhDims d, int s, int ix, int iy, int iz, int a, int f) {
    double v = 0.0;
    for (int k = 0; k < GH_SLEN[s]; k++) v += GH_SW[s][k] * u[gh_nb(d, ix, iy, iz, a, GH_SOFF[s][k]) * GH_NF + f];
    return v;
}

// eos::ln (solver::gh::equations::ln)
__device__ double gh_ln(double x) {
    long long bits = __double_as_longlong(x);
    long long e = ((bits >> 52) & 0x7ff) - 1023;
    double m = __longlong_as_double((bits & 0x000fffffffffffffLL) | 0x3ff0000000000000LL);
    if (m > 1.4142135623730951) {
        m *= 0.5;
        e += 1;
    }
    double s = (m - 1.0) / (m + 1.0);
    double t = s * s;
    double poly = 1.0 / 25.0;
    for (int k = 11; k >= 0; k--) poly = poly * t + 1.0 / (double)(2 * k + 1);
    double ef = (double)e;
    return ef * 0.6931471803691238 + (2.0 * s * poly + ef * 1.9082149292705877e-10);
}

// equations::rhs_point. prm: γ₀, μ_L, μ_S, p, v_x, v_y, v_z.
#ifdef GH_PRINTED
// (printed from the equations of the processor, after these kernels)
__device__ void gh_rhs_point(const double* u, const double dg[3][10], const double ddg[6][10], const double dq[3][10],
                             const double dhs[3][4], const double* prm, double* out);
#else
__device__ void gh_rhs_point(const double* u, const double dg[3][10], const double ddg[6][10], const double dq[3][10],
                             const double dhs[3][4], const double* prm, double* out) {
    // split
    double g[4][4];
    for (int a = 0; a < 4; a++)
        for (int b = 0; b < 4; b++) g[a][b] = u[GH_G + GH_SYM4[a][b]];
    double gxx = g[1][1], gxy = g[1][2], gxz = g[1][3], gyy = g[2][2], gyz = g[2][3], gzz = g[3][3];
    double cxx = gyy * gzz - gyz * gyz;
    double cxy = gxz * gyz - gxy * gzz;
    double cxz = gxy * gyz - gxz * gyy;
    double cyy = gxx * gzz - gxz * gxz;
    double cyz = gxy * gxz - gxx * gyz;
    double czz = gxx * gyy - gxy * gxy;
    double det = gxx * cxx + gxy * cxy + gxz * cxz;
    double idet = 1.0 / det;
    double gup[3][3] = {{cxx * idet, cxy * idet, cxz * idet}, {cxy * idet, cyy * idet, cyz * idet}, {cxz * idet, cyz * idet, czz * idet}};
    double beta[3] = {g[0][1], g[0][2], g[0][3]};
    double beta_up[3];
    for (int i = 0; i < 3; i++) beta_up[i] = gup[i][0] * beta[0] + gup[i][1] * beta[1] + gup[i][2] * beta[2];
    double bbu = beta_up[0] * beta[0] + beta_up[1] * beta[1] + beta_up[2] * beta[2];
    double alpha2 = bbu - g[0][0];
    double alpha = sqrt(alpha2);
    double ia2 = 1.0 / alpha2;
    double gi[4][4];
    gi[0][0] = -ia2;
    for (int i = 0; i < 3; i++) {
        gi[0][i + 1] = beta_up[i] * ia2;
        gi[i + 1][0] = beta_up[i] * ia2;
        for (int j = 0; j < 3; j++) gi[i + 1][j + 1] = gup[i][j] - beta_up[i] * beta_up[j] * ia2;
    }
    // dg4, christoffel, trace
    double d4[4][4][4];
    for (int a = 0; a < 4; a++)
        for (int b = 0; b < 4; b++) {
            int s = GH_SYM4[a][b];
            d4[0][a][b] = u[GH_Q + s];
            for (int i = 0; i < 3; i++) d4[i + 1][a][b] = dg[i][s];
        }
    double gam[4][4][4];
    for (int c = 0; c < 4; c++)
        for (int a = 0; a < 4; a++)
            for (int b = 0; b < 4; b++) gam[c][a][b] = 0.5 * (d4[a][c][b] + d4[b][c][a] - d4[c][a][b]);
    double trace[4];
    for (int c = 0; c < 4; c++) {
        double t = 0.0;
        for (int a = 0; a < 4; a++)
            for (int b = 0; b < 4; b++) t += gi[a][b] * gam[c][a][b];
        trace[c] = t;
    }
    // gauge_source
    double hh[4], dh[4][4];
    for (int a = 0; a < 4; a++) {
        hh[a] = u[GH_H + a];
        double adv = 0.0;
        for (int k = 0; k < 3; k++) adv -= prm[4 + k] * dhs[k][a];
        dh[0][a] = adv;
        for (int k = 0; k < 3; k++) dh[k + 1][a] = dhs[k][a];
    }
    double mu_l = prm[1], mu_s = prm[2], pe = prm[3];
    if (mu_l != 0.0 || mu_s != 0.0) {
        double dalpha[4];
        for (int c = 0; c < 4; c++) {
            double dgtt = 0.0;
            for (int a = 0; a < 4; a++)
                for (int b = 0; b < 4; b++) dgtt -= gi[0][a] * gi[0][b] * d4[c][a][b];
            dalpha[c] = 0.5 * alpha * alpha2 * dgtt;
        }
        double bb = g[0][0] + alpha2;
        double lterm = 0.0;
        double dl[4] = {0.0, 0.0, 0.0, 0.0};
        if (mu_l != 0.0) {
            lterm = pe * gh_ln(det) - gh_ln(alpha);
            for (int c = 0; c < 4; c++) {
                double dlndet = 0.0;
                for (int i = 0; i < 3; i++)
                    for (int j = 0; j < 3; j++) dlndet += gup[i][j] * d4[c][i + 1][j + 1];
                dl[c] = pe * dlndet - dalpha[c] / alpha;
            }
        }
        hh[0] += -mu_l * lterm * alpha - mu_s * bb / alpha;
        for (int c = 0; c < 4; c++)
            dh[c][0] += -mu_l * (dl[c] * alpha + lterm * dalpha[c]) - mu_s * ((d4[c][0][0] + 2.0 * alpha * dalpha[c]) / alpha - bb * dalpha[c] / alpha2);
        for (int j = 1; j < 4; j++) {
            hh[j] += -mu_s * g[0][j] / alpha;
            for (int c = 0; c < 4; c++) dh[c][j] += -mu_s * (d4[c][0][j] / alpha - g[0][j] * dalpha[c] / alpha2);
        }
    }
    // rhs_point
    double gup3[4][4][4];
    for (int c = 0; c < 4; c++)
        for (int a = 0; a < 4; a++)
            for (int b = 0; b < 4; b++) {
                double v = 0.0;
                for (int e = 0; e < 4; e++) v += gi[c][e] * gam[e][a][b];
                gup3[c][a][b] = v;
            }
    double m[4][4][4], w[4][4][4];
    for (int c = 0; c < 4; c++)
        for (int e = 0; e < 4; e++)
            for (int b = 0; b < 4; b++) {
                double mv = 0.0, wv = 0.0;
                for (int dd = 0; dd < 4; dd++)
                    for (int f = 0; f < 4; f++) {
                        double gg = gi[c][dd] * gi[e][f];
                        mv += gg * d4[f][dd][b];
                        wv += gg * gam[b][dd][f];
                    }
                m[c][e][b] = mv;
                w[c][e][b] = wv;
            }
    double cc[4];
    for (int a = 0; a < 4; a++) cc[a] = hh[a] + trace[a];
    double ialpha = 1.0 / alpha;
    double t_up[4] = {ialpha, -beta_up[0] * ialpha, -beta_up[1] * ialpha, -beta_up[2] * ialpha};
    double t_dn[4] = {-alpha, 0.0, 0.0, 0.0};
    double tc = t_up[0] * cc[0] + t_up[1] * cc[1] + t_up[2] * cc[2] + t_up[3] * cc[3];
    for (int k = 0; k < 10; k++) {
        int a = GH_PA[k], b = GH_PB[k];
        double src = -(dh[a][b] + dh[b][a]);
        double ghs = 0.0;
        for (int c = 0; c < 4; c++) ghs += gup3[c][a][b] * hh[c];
        src += 2.0 * ghs;
        double quad = 0.0;
        for (int c = 0; c < 4; c++)
            for (int e = 0; e < 4; e++) quad += d4[e][c][a] * m[c][e][b] - gam[a][c][e] * w[c][e][b];
        src += 2.0 * quad;
        src += prm[0] * (t_dn[a] * cc[b] + t_dn[b] * cc[a] - g[a][b] * tc);
        double pr = 2.0 * (gi[0][1] * dq[0][k] + gi[0][2] * dq[1][k] + gi[0][3] * dq[2][k]);
        pr += gi[1][1] * ddg[0][k] + 2.0 * gi[1][2] * ddg[1][k] + 2.0 * gi[1][3] * ddg[2][k] + gi[2][2] * ddg[3][k] + 2.0 * gi[2][3] * ddg[4][k] + gi[3][3] * ddg[5][k];
        out[GH_Q + k] = -alpha2 * (src - pr);
        out[GH_G + k] = u[GH_Q + k];
    }
    for (int a = 0; a < 4; a++) {
        double adv = 0.0;
        for (int k = 0; k < 3; k++) adv -= prm[4 + k] * dhs[k][a];
        out[GH_H + a] = adv;
    }
}

#endif  // GH_PRINTED

// solver::gh::grid::shift: β^i from the fields of a point.
__device__ __forceinline__ void gh_shift(const double* up, double* b) {
    double gxx = up[4], gxy = up[5], gxz = up[6], gyy = up[7], gyz = up[8], gzz = up[9];
    double cxx = gyy * gzz - gyz * gyz;
    double cxy = gxz * gyz - gxy * gzz;
    double cxz = gxy * gyz - gxz * gyy;
    double cyy = gxx * gzz - gxz * gxz;
    double cyz = gxy * gxz - gxx * gyz;
    double czz = gxx * gyy - gxy * gxy;
    double idet = 1.0 / (gxx * cxx + gxy * cxy + gxz * cxz);
    b[0] = (cxx * up[1] + cxy * up[2] + cxz * up[3]) * idet;
    b[1] = (cxy * up[1] + cyy * up[2] + cyz * up[3]) * idet;
    b[2] = (cxz * up[1] + cyz * up[2] + czz * up[3]) * idet;
}

// GhGrid::set_shift_term at one point: + (β^i)² δ_i⁶u/(12h²) to ∂_t² of the first `second` fields (their ∂_t follow them).
__device__ void gh_shift_term(const double* u, double* row, GhDims d, unsigned code, int ix, int iy, int iz, double i12h2, int second) {
    double b[3];
    gh_shift(u + gh_nb(d, ix, iy, iz, 0, 0) * GH_NF, b);
    for (int f = 0; f < second; f++) {
        double s = 0.0;
        for (int a = 0; a < 3; a++) {
            if (gh_left(code, a) == 3 && gh_right(code, a) == 3) {
#define V(k) u[gh_nb(d, ix, iy, iz, a, k) * GH_NF + f]
                s += b[a] * b[a] * (V(3) - 6.0 * V(2) + 15.0 * V(1) - 20.0 * V(0) + 15.0 * V(-1) - 6.0 * V(-2) + V(-3));
#undef V
            }
        }
        row[second + f] += i12h2 * s;
    }
}

// GhGrid::rhs for one point: zero on the band of a non-periodic grid (`band` points) and on excised points; the
// radiative band is set by gh_radiative afterwards. prm[7] = ε_KO, prm[8]: the shift term on or off.
extern "C" __global__ void gh_rhs(const double* __restrict__ u, double* __restrict__ rhs, const unsigned* __restrict__ codes,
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
    double dg[3][10], ddg[6][10], dq[3][10], dhs[3][4];
    for (int a = 0; a < 3; a++) {
        int s1 = gh_first(gh_left(code, a), gh_right(code, a));
        int s2 = gh_second(gh_left(code, a), gh_right(code, a));
        for (int c = 0; c < 10; c++) {
            dg[a][c] = gh_apply(u, d, s1, ix, iy, iz, a, GH_G + c) * i12h;
            dq[a][c] = gh_apply(u, d, s1, ix, iy, iz, a, GH_Q + c) * i12h;
            ddg[GH_SYM3[a][a]][c] = gh_apply(u, d, s2, ix, iy, iz, a, GH_G + c) * i12h2;
        }
        for (int c = 0; c < 4; c++) dhs[a][c] = gh_apply(u, d, s1, ix, iy, iz, a, GH_H + c) * i12h;
    }
    const int pa[3] = {0, 0, 1}, pb[3] = {1, 2, 2};
    for (int m = 0; m < 3; m++) {
        int a = pa[m], b = pb[m];
        int sa = gh_first(gh_left(code, a), gh_right(code, a));
        for (int c = 0; c < 10; c++) {
            double v = 0.0;
            for (int k = 0; k < GH_SLEN[sa]; k++) {
                long long q = gh_nb(d, ix, iy, iz, a, GH_SOFF[sa][k]);
                int qz = (int)(q % nz), qy = (int)((q / nz) % ny), qx = (int)(q / ((long long)ny * nz));
                unsigned cq = codes[q];
                int sb = gh_first(gh_left(cq, b), gh_right(cq, b));
                v += GH_SW[sa][k] * (gh_apply(u, d, sb, qx, qy, qz, b, GH_G + c) * i12h);
            }
            ddg[GH_SYM3[a][b]][c] = v * i12h;
        }
    }
    gh_rhs_point(u + p * GH_NF, dg, ddg, dq, dhs, prm, row);
    if (prm[8] != 0.0) gh_shift_term(u, row, d, code, ix, iy, iz, i12h2, 10);
    double eps_ko = prm[7];
    if (eps_ko != 0.0) {
        double scale = eps_ko / (64.0 * h);
        for (int f = 0; f < GH_H; f++) {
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

// GhGrid::flat
__device__ __forceinline__ double gh_flat(int f) {
    if (f == 0) return -1.0;
    if (f == 4 || f == 7 || f == 9) return 1.0;
#ifdef GH_FLAT_ONE
    if (f == GH_FLAT_ONE) return 1.0;  // a further field with the flat value 1
#endif
    return 0.0;
}

// GhGrid::radiative_rhs (one thread per point; points off the band return).
extern "C" __global__ void gh_radiative(const double* __restrict__ u, double* __restrict__ rhs, int nx, int ny, int nz, int band, double h) {
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    long long npts = (long long)nx * ny * nz;
    if (p >= npts) return;
    int idx[3] = {(int)(p / ((long long)ny * nz)), (int)((p / nz) % ny), (int)(p % nz)};
    int n[3] = {nx, ny, nz};
    if (idx[0] >= band && idx[0] + band < nx && idx[1] >= band && idx[1] + band < ny && idx[2] >= band && idx[2] + band < nz) return;
    GhDims d = {nx, ny, nz, 0};
    double x[3];
    for (int a = 0; a < 3; a++) x[a] = ((double)idx[a] - 0.5 * ((double)n[a] - 1.0)) * h;
    double r = sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
    double i12h = 1.0 / (12.0 * h);
    for (int f = 0; f < GH_NF; f++) {
        double adv = 0.0;
        for (int a = 0; a < 3; a++) {
            int l = idx[a] < 3 ? idx[a] : 3;
            int rr = (n[a] - 1 - idx[a]) < 3 ? (n[a] - 1 - idx[a]) : 3;
            int s = gh_first(l, rr);
            adv += x[a] / r * (gh_apply(u, d, s, idx[0], idx[1], idx[2], a, f) * i12h);
        }
        rhs[p * GH_NF + f] = -adv - (u[p * GH_NF + f] - gh_flat(f)) / r;
    }
}

// y = y0 + c·k
extern "C" __global__ void gh_stage(const double* __restrict__ y0, const double* __restrict__ k, double* __restrict__ y, double c, long long len) {
    long long i = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= len) return;
    y[i] = y0[i] + c * k[i];
}

// y = y0 + dt/6 (k1 + 2 k2 + 2 k3 + k4)
extern "C" __global__ void gh_final(const double* __restrict__ y0, const double* __restrict__ k1, const double* __restrict__ k2,
                                    const double* __restrict__ k3, const double* __restrict__ k4, double* __restrict__ y, double dt, long long len) {
    long long i = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= len) return;
    y[i] = y0[i] + dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
}

// excision::apply_refills: one thread per refilled point; src: 4 point indices, w: 4 weights per refill.
extern "C" __global__ void gh_refill(double* __restrict__ u, const long long* __restrict__ pts, const long long* __restrict__ src,
                                     const double* __restrict__ w, long long count) {
    long long i = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count) return;
    long long p = pts[i];
    for (int f = 0; f < GH_NF; f++) {
        double v = w[4 * i] * u[src[4 * i] * GH_NF + f] + w[4 * i + 1] * u[src[4 * i + 1] * GH_NF + f] + w[4 * i + 2] * u[src[4 * i + 2] * GH_NF + f] +
                   w[4 * i + 3] * u[src[4 * i + 3] * GH_NF + f];
        u[p * GH_NF + f] = v;
    }
}

// GhTree::fill_band on the device: one thread per (band point, field). For band point i: its index in the child
// (pt[i]), the parent's base indices (base[3i..3i+3]) and the Lagrange weights (wt[3Wi..3Wi+3W]: x, y, z W each, for W points
// per axis), as JoinOrder::sum adds them; the time weights w_old, w_new, w_older (older may be null).
template <int W>
__device__ __forceinline__ double gh_interp(const double* s, long long pn, const long long* base, const double* wt, int f) {
    double sum = 0.0;
    for (int a = 0; a < W; a++) {
        double sy = 0.0;
        for (int b = 0; b < W; b++) {
            long long row = ((base[0] + a) * pn + base[1] + b) * pn + base[2];
            double sz = 0.0;
            for (int c = 0; c < W; c++) sz += wt[2 * W + c] * s[(row + c) * GH_NF + f];
            sy += wt[W + b] * sz;
        }
        sum += wt[a] * sy;
    }
    return sum;
}

template <int W>
__device__ __forceinline__ void gh_band_at(long long t, double* __restrict__ child, const long long* __restrict__ pt, const long long* __restrict__ base,
                                           const double* __restrict__ wt, const double* __restrict__ old, const double* __restrict__ nw,
                                           const double* __restrict__ older, int has_older, long long pn, double w_older, double w_old, double w_new,
                                           long long count) {
    if (t >= count * GH_NF) return;
    long long i = t / GH_NF;
    int f = (int)(t % GH_NF);
    double v = w_old * gh_interp<W>(old, pn, base + 3 * i, wt + 3 * W * i, f) + w_new * gh_interp<W>(nw, pn, base + 3 * i, wt + 3 * W * i, f);
    if (has_older) v += w_older * gh_interp<W>(older, pn, base + 3 * i, wt + 3 * W * i, f);
    child[pt[i] * GH_NF + f] = v;
}

extern "C" __global__ void gh_band(double* __restrict__ child, const long long* __restrict__ pt, const long long* __restrict__ base, const double* __restrict__ wt,
                                   const double* __restrict__ old, const double* __restrict__ nw, const double* __restrict__ older, int has_older,
                                   long long pn, double w_older, double w_old, double w_new, long long count) {
    gh_band_at<4>((long long)blockIdx.x * blockDim.x + threadIdx.x, child, pt, base, wt, old, nw, older, has_older, pn, w_older, w_old, w_new, count);
}

// GhTree::restrict: copy point src[i] of the child to dst[i] of the parent (all fields).
extern "C" __global__ void gh_restrict(double* __restrict__ parent, const double* __restrict__ child, const long long* __restrict__ dst,
                                       const long long* __restrict__ src, long long count) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= count * GH_NF) return;
    long long i = t / GH_NF;
    int f = (int)(t % GH_NF);
    parent[dst[i] * GH_NF + f] = child[src[i] * GH_NF + f];
}

// Simple excision (GhGrid::rhs): rhs(pts[i]) = w[2i]·rhs(src[2i]) + w[2i+1]·rhs(src[2i+1]) (all fields). The
// sources are points with centred stencils, never copied themselves.
extern "C" __global__ void gh_copy(double* __restrict__ rhs, const long long* __restrict__ pts, const long long* __restrict__ src, const double* __restrict__ w, long long count) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= count * GH_NF) return;
    long long i = t / GH_NF;
    int f = (int)(t % GH_NF);
    rhs[pts[i] * GH_NF + f] = w[2 * i] * rhs[src[2 * i] * GH_NF + f] + w[2 * i + 1] * rhs[src[2 * i + 1] * GH_NF + f];
}
