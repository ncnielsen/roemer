// The linear code on the GPU: Maxwell + linearized gravity in Lorenz gauge
// (solver::linear::linear_rhs, Sommerfeld/NewRad band) and the map of its
// metric to Z4c variables (to ADM variables, then as
// Z4cGrid::fill_from_adm), so that the Weyl and sphere kernels of z4c.cu can
// be applied. Compiled together with z4c.cu (shares coord, d1_axis,
// somm_newrad, det6, inverse6, sym6 and the Z4c field indices). Same
// operation order as the CPU; field-major layout u[f * npts + p].

#define LIN_NF 26
#define L_E 0
#define L_B 3
#define L_H 6
#define L_P 16

// solver::linear::sym_index
__device__ __forceinline__ int sym10(int mu, int nu) {
    int a = mu <= nu ? mu : nu, b = mu <= nu ? nu : mu;
    if (a == 0) return b;         // 00 01 02 03 → 0..3
    if (a == 1) return 3 + b;     // 11 12 13 → 4..6
    if (a == 2) return 5 + b;     // 22 23 → 7, 8
    return 9;                     // 33
}

// em_stress_energy
__device__ void em_t(const double* e, const double* b, double* t) {
    double e2 = e[0] * e[0] + e[1] * e[1] + e[2] * e[2];
    double b2 = b[0] * b[0] + b[1] * b[1] + b[2] * b[2];
    double s[3] = {e[1] * b[2] - e[2] * b[1], e[2] * b[0] - e[0] * b[2], e[0] * b[1] - e[1] * b[0]};
    t[sym10(0, 0)] = (e2 + b2) / (8.0 * PI_D);
    for (int i = 0; i < 3; i++) {
        t[sym10(0, i + 1)] = -s[i] / (4.0 * PI_D);
        for (int j = i; j < 3; j++) {
            double delta = i == j ? 0.5 * (e2 + b2) : 0.0;
            t[sym10(i + 1, j + 1)] = (-e[i] * e[j] - b[i] * b[j] + delta) / (4.0 * PI_D);
        }
    }
}

// interior points [band, n - band)³ (linear_rhs, Sommerfeld mode, no current)
// u holds x-planes [x0, x0 + nxl) (the whole grid: 0, n); (ix, iy, iz) global
__device__ void lin_rhs_point(const double* __restrict__ u, int ix, int iy, int iz, int n, int x0, int nxl, double h, double eps_ko,
                              double* row) {
    long long npts = (long long)nxl * n * n, nn = (long long)n * n;
    long long p = ((long long)(ix - x0) * n + iy) * n + iz;
    long long st[3] = {nn, (long long)n, 1};
#define U(f, off) u[(long long)(f) * npts + p + (off)]
    // LinearGrid::d1: (−f(2) + 8 f(1) − 8 f(−1) + f(−2)) / (12 h)
#define D1(a, f) ((-U(f, 2 * st[a]) + 8.0 * U(f, st[a]) - 8.0 * U(f, -st[a]) + U(f, -2 * st[a])) / (12.0 * h))
    double cb[3] = {D1(1, L_B + 2) - D1(2, L_B + 1), D1(2, L_B + 0) - D1(0, L_B + 2), D1(0, L_B + 1) - D1(1, L_B + 0)};
    double ce[3] = {D1(1, L_E + 2) - D1(2, L_E + 1), D1(2, L_E + 0) - D1(0, L_E + 2), D1(0, L_E + 1) - D1(1, L_E + 0)};
    for (int i = 0; i < 3; i++) {
        row[L_E + i] = cb[i] - 4.0 * PI_D * 0.0;
        row[L_B + i] = -ce[i];
    }
    double e[3] = {U(L_E, 0), U(L_E + 1, 0), U(L_E + 2, 0)};
    double b[3] = {U(L_B, 0), U(L_B + 1, 0), U(L_B + 2, 0)};
    double src[10];
    em_t(e, b, src);
    for (int a = 0; a < 10; a++) {
        row[L_H + a] = U(L_P + a, 0);
        int f = L_H + a;
        double u0 = U(f, 0), s = 0.0;
        for (int ax = 0; ax < 3; ax++)
            s += -U(f, 2 * st[ax]) + 16.0 * U(f, st[ax]) - 30.0 * u0 + 16.0 * U(f, -st[ax]) - U(f, -2 * st[ax]);
        row[L_P + a] = s / (12.0 * h * h) + 16.0 * PI_D * src[a];
    }
    if (eps_ko != 0.0) {
        for (int f = 0; f < LIN_NF; f++) {
            double s = 0.0;
            for (int ax = 0; ax < 3; ax++)
                s += U(f, 3 * st[ax]) - 6.0 * U(f, 2 * st[ax]) + 15.0 * U(f, st[ax]) - 20.0 * U(f, 0) + 15.0 * U(f, -st[ax]) -
                     6.0 * U(f, -2 * st[ax]) + U(f, -3 * st[ax]);
            row[f] += eps_ko / (64.0 * h) * s;
        }
    }
#undef D1
#undef U
}

extern "C" __global__ void lin_rhs_interior(const double* __restrict__ u, double* __restrict__ r, int n, int band,
                                            double h, double eps_ko) {
    int m = n - 2 * band;
    long long q = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (q >= (long long)m * m * m) return;
    int iz = band + q % m, iy = band + (q / m) % m, ix = band + q / ((long long)m * m);
    long long npts = (long long)n * n * n;
    long long p = ((long long)ix * n + iy) * n + iz;
    double row[LIN_NF];
    lin_rhs_point(u, ix, iy, iz, n, 0, n, h, eps_ko, row);
    for (int f = 0; f < LIN_NF; f++) r[(long long)f * npts + p] = row[f];
}

// band points: Sommerfeld (asymptotic 0, speed 1) for every field; newrad
// adds w[p]·(interior rhs − Sommerfeld) at the clamped interior point
extern "C" __global__ void lin_rhs_band(const double* __restrict__ u, double* __restrict__ r, const double* __restrict__ w,
                                        int n, int band, double h, int newrad) {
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
        for (int f = 0; f < LIN_NF; f++) {
            long long fo = (long long)f * npts;
            double g[3];
            grad_axis(u, fo, ix, iy, iz, n, 0, h, g);
            double radial = nx * g[0] + ny * g[1] + nz * g[2];
            r[fo + p] = -1.0 * (radial + (u[fo + p] - 0.0) / rr);
        }
        return;
    }
    int hi = n - band - 1;
    int jx = ix < band ? band : (ix > hi ? hi : ix);
    int jy = iy < band ? band : (iy > hi ? hi : iy);
    int jz = iz < band ? band : (iz > hi ? hi : iz);
    long long pj = ((long long)jx * n + jy) * n + jz;
    for (int f = 0; f < LIN_NF; f++) {
        long long fo = (long long)f * npts;
        double k = r[fo + pj] - somm_newrad(u, fo, jx, jy, jz, n, 0, h, 0.0, 1.0);
        r[fo + p] = somm_newrad(u, fo, ix, iy, iz, n, 0, h, 0.0, 1.0) + k * w[p];
    }
}

// lowered h_μν = h̄_μν − ½ η_μν h̄ (the closure `lower` of run_linear_until)
__device__ __forceinline__ double lowered(const double* u, long long npts, long long p, int off, int mu, int nu) {
    double tr = -u[(long long)(off + sym10(0, 0)) * npts + p] + u[(long long)(off + sym10(1, 1)) * npts + p] +
                u[(long long)(off + sym10(2, 2)) * npts + p] + u[(long long)(off + sym10(3, 3)) * npts + p];
    double eta = mu != nu ? 0.0 : (mu == 0 ? -1.0 : 1.0);
    return u[(long long)(off + sym10(mu, nu)) * npts + p] - 0.5 * eta * tr;
}

// ∂_i h_0j (4th order, 2nd order one cell from the edge, 0 on the edge)
__device__ double d_h0(const double* u, long long npts, int ix, int iy, int iz, int n, int x0, double h, int i, int j) {
    int idx[3] = {ix, iy, iz};
    int c = idx[i];
    long long st[3] = {(long long)n * n, (long long)n, 1};
    long long p = ((long long)(ix - x0) * n + iy) * n + iz;
#define HAT(s) lowered(u, npts, p + (long long)(s) * st[i], L_H, 0, j + 1)
    if (c >= 2 && c + 2 < n) return (-HAT(2) + 8.0 * HAT(1) - 8.0 * HAT(-1) + HAT(-2)) / (12.0 * h);
    if (c >= 1 && c + 1 < n) return (HAT(1) - HAT(-1)) / (2.0 * h);
    return 0.0;
#undef HAT
}

// linear fields → Z4c variables at every point (from_adm), Γ̃ set to zero (gamma_tilde_direct or _slab follows)
// the Z4c image at global point (ix, iy, iz): u holds lin planes from x0 (npl points
// per field, local index pl), z the image with the same layout
// xder = 0: skip the x-derivative of h_0j (planes whose ±2 x-neighbours are not held;
// their K is then wrong and must not be used)
__device__ void lin_to_z4c_point(const double* __restrict__ u, double* __restrict__ z, long long npts, long long p,
                                 int ix, int iy, int iz, int n, int x0, double h, int xder) {
    const int ij[6][2] = {{0, 0}, {0, 1}, {0, 2}, {1, 1}, {1, 2}, {2, 2}};
    double gam[6], k[6];
    for (int c = 0; c < 6; c++) {
        int i = ij[c][0], j = ij[c][1];
        double delta = i == j ? 1.0 : 0.0;
        gam[c] = delta + lowered(u, npts, p, L_H, i + 1, j + 1);
        double dij = (i == 0 && !xder) ? 0.0 : d_h0(u, npts, ix, iy, iz, n, x0, h, i, j);
        double dji = (j == 0 && !xder) ? 0.0 : d_h0(u, npts, ix, iy, iz, n, x0, h, j, i);
        k[c] = -0.5 * (lowered(u, npts, p, L_P, i + 1, j + 1) - dij - dji);
    }
    double alpha = 1.0 - 0.5 * lowered(u, npts, p, L_H, 0, 0);
    // solver::z4c::from_adm
    double chi = pow(det6(gam), -1.0 / 3.0);
    double ginv[6];
    inverse6(gam, ginv);
    double ktr = -0.0;
    for (int i = 0; i < 3; i++) {
        double s = -0.0;
        for (int j = 0; j < 3; j++) s += ginv[sym6(i, j)] * k[sym6(i, j)];
        ktr += s;
    }
    z[(long long)CHI * npts + p] = chi;
    for (int c = 0; c < 6; c++) {
        z[(long long)(GT + c) * npts + p] = chi * gam[c];
        z[(long long)(AT + c) * npts + p] = chi * (k[c] - gam[c] * ktr / 3.0);
    }
    z[(long long)KHAT * npts + p] = ktr;
    z[(long long)THETA * npts + p] = 0.0;
    for (int c = 0; c < 3; c++) {
        z[(long long)(GAM + c) * npts + p] = 0.0;
        z[(long long)(BETA + c) * npts + p] = 0.0;
    }
    z[(long long)ALPHA * npts + p] = alpha;
}

extern "C" __global__ void lin_to_z4c(const double* __restrict__ u, double* __restrict__ z, int n, double h) {
    long long npts = (long long)n * n * n;
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npts) return;
    int iz = p % n, iy = (p / n) % n, ix = p / ((long long)n * n);
    lin_to_z4c_point(u, z, npts, p, ix, iy, iz, n, 0, h, 1);
}

// slab: the image of every plane held in u (planes [x0, x0 + nxl)); planes whose
// ±2 neighbours are not held get wrong K, and are only used for their metric
extern "C" __global__ void lin_to_z4c_slab(const double* __restrict__ u, double* __restrict__ z, int x0, int nxl, int n, double h) {
    long long nn = (long long)n * n, npl = (long long)nxl * nn;
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npl) return;
    int iz = p % n, iy = (p / n) % n, ix = x0 + (int)(p / nn);
    // d_h0 reads ±2 planes along x (±1 within 2 of the grid faces): only where held
    int lx = ix - x0;
    // (ix < 2 or ix ≥ n − 2: d_h0 reads ±1 at most, and such planes are held only if the buffer reaches the face)
    int xder = (lx >= 2 && lx < nxl - 2) || (ix < 2 && x0 == 0) || (ix >= n - 2 && x0 + nxl == n);
    lin_to_z4c_point(u, z, npl, p, ix, iy, iz, n, x0, h, xder);
}

// inverse conformal metric at every point (6 × npts)
extern "C" __global__ void gt_inverse(const double* __restrict__ z, double* __restrict__ inv, int n) {
    long long npts = (long long)n * n * n;
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npts) return;
    double g[6], o[6];
    for (int c = 0; c < 6; c++) g[c] = z[(long long)(GT + c) * npts + p];
    inverse6(g, o);
    for (int c = 0; c < 6; c++) inv[(long long)c * npts + p] = o[c];
}

// Γ̃^i = −∂_j γ̃^ij on [2, n − 2)³ (fill_from_adm)
extern "C" __global__ void gamma_tilde(double* __restrict__ z, const double* __restrict__ inv, int n, double h) {
    int m = n - 4;
    long long q = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (q >= (long long)m * m * m) return;
    int iz = 2 + q % m, iy = 2 + (q / m) % m, ix = 2 + q / ((long long)m * m);
    long long npts = (long long)n * n * n;
    long long p = ((long long)ix * n + iy) * n + iz;
    long long st[3] = {(long long)n * n, (long long)n, 1};
    for (int i = 0; i < 3; i++) {
        double g = 0.0;
        for (int j = 0; j < 3; j++) {
            long long o = (long long)sym6(i, j) * npts + p;
#define IAT(k) inv[o + (long long)(k) * st[j]]
            g -= (-IAT(2) + 8.0 * IAT(1) - 8.0 * IAT(-1) + IAT(-2)) / (12.0 * h);
#undef IAT
        }
        z[(long long)(GAM + i) * npts + p] = g;
    }
}

// the linear rhs (interior or band) at global point (ix, iy, iz); u holds planes from x0
__device__ void lin_lsrk_point(const double* __restrict__ u, int x0, int nxl, const double* __restrict__ w,
                               int ix, int iy, int iz, long long gp, int n, int band, double h, double eps_ko, int newrad, double* rv) {
    long long npts = (long long)nxl * n * n;
    long long p = ((long long)(ix - x0) * n + iy) * n + iz;
    bool edge = ix < band || ix >= n - band || iy < band || iy >= n - band || iz < band || iz >= n - band;
    if (!edge) {
        lin_rhs_point(u, ix, iy, iz, n, x0, nxl, h, eps_ko, rv);
    } else if (!newrad) {
        double x = coord(ix, n, h), y = coord(iy, n, h), z = coord(iz, n, h);
        double rr = sqrt(x * x + y * y + z * z);
        double nx = x / rr, ny = y / rr, nz = z / rr;
        for (int f = 0; f < LIN_NF; f++) {
            long long fo = (long long)f * npts;
            double g[3];
            grad_axis(u, fo, ix, iy, iz, n, x0, h, g);
            double radial = nx * g[0] + ny * g[1] + nz * g[2];
            rv[f] = -1.0 * (radial + (u[fo + p] - 0.0) / rr);
        }
    } else {
        int hi = n - band - 1;
        int jx = ix < band ? band : (ix > hi ? hi : ix);
        int jy = iy < band ? band : (iy > hi ? hi : iy);
        int jz = iz < band ? band : (iz > hi ? hi : iz);
        double ri[LIN_NF];
        lin_rhs_point(u, jx, jy, jz, n, x0, nxl, h, eps_ko, ri);
        for (int f = 0; f < LIN_NF; f++) {
            long long fo = (long long)f * npts;
            double k = ri[f] - somm_newrad(u, fo, jx, jy, jz, n, x0, h, 0.0, 1.0);
            rv[f] = somm_newrad(u, fo, ix, iy, iz, n, x0, h, 0.0, 1.0) + k * w[gp];
        }
    }
}

// low-storage RK stage for the linear code (as z4c_lsrk_stage)
extern "C" __global__ void lin_lsrk_stage(const double* __restrict__ u, double* __restrict__ du,
                                          const double* __restrict__ w, int n, int band, double h, double eps_ko,
                                          int newrad, double a, double dt) {
    long long npts = (long long)n * n * n;
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npts) return;
    int iz = p % n, iy = (p / n) % n, ix = p / ((long long)n * n);
    double rv[LIN_NF];
    lin_lsrk_point(u, 0, n, w, ix, iy, iz, p, n, band, h, eps_ko, newrad, rv);
    for (int f = 0; f < LIN_NF; f++) {
        long long q = (long long)f * npts + p;
        du[q] = a == 0.0 ? dt * rv[f] : a * du[q] + dt * rv[f];
    }
}

// slab version: u planes from ux0 (unx held), du the slab's planes [dx0, dx0 + dnx)
extern "C" __global__ void lin_lsrk_stage_slab(const double* __restrict__ u, int ux0, int unx,
                                               double* __restrict__ du, int dx0, int dnx,
                                               const double* __restrict__ w, int n, int band, double h, double eps_ko,
                                               int newrad, double a, double dt) {
    long long nn = (long long)n * n, npd = (long long)dnx * nn;
    long long pd = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (pd >= npd) return;
    int iz = pd % n, iy = (pd / n) % n, ix = dx0 + (int)(pd / nn);
    long long gp = ((long long)ix * n + iy) * n + iz;
    double rv[LIN_NF];
    lin_lsrk_point(u, ux0, unx, w, ix, iy, iz, gp, n, band, h, eps_ko, newrad, rv);
    for (int f = 0; f < LIN_NF; f++) {
        long long q = (long long)f * npd + pd;
        du[q] = a == 0.0 ? dt * rv[f] : a * du[q] + dt * rv[f];
    }
}

// Γ̃^i = −∂_j γ̃^ij at local point p of z (npl points per field), with the inverse
// recomputed at each stencil point (no stored inverse; same values as gamma_tilde). at: the point's place on the grid
// of n points per side; on the outer two layers of an axis the differences are one-sided (fill_from_adm with d1_axis).
__device__ void gamma_tilde_point(double* __restrict__ z, long long npts, long long p, const long long* st, const int* at, int n, double h) {
    double gam[3];
    const double w = 1.0 / (12.0 * h);
    for (int i = 0; i < 3; i++) {
        double g = 0.0;
        for (int j = 0; j < 3; j++) {
            double v[5];
            const int a = at[j];
            const bool centred = a >= 2 && a < n - 2;
            const int first = centred ? -2 : a < 2 ? -a : n - 5 - a;   // the five points, from the lowest
            for (int m = 0; m < 5; m++) {
                const int k = first + m;
                if (centred && k == 0) continue;
                long long pk = p + (long long)k * st[j];
                double gt[6], o[6];
                for (int c = 0; c < 6; c++) gt[c] = z[(long long)(GT + c) * npts + pk];
                inverse6(gt, o);
                v[m] = o[sym6(i, j)];
            }
            if (centred) g -= (-v[4] + 8.0 * v[3] - 8.0 * v[1] + v[0]) / (12.0 * h);
            else if (a == 0) g -= w * (-25.0 * v[0] + 48.0 * v[1] - 36.0 * v[2] + 16.0 * v[3] - 3.0 * v[4]);
            else if (a == 1) g -= w * (-3.0 * v[0] - 10.0 * v[1] + 18.0 * v[2] - 6.0 * v[3] + v[4]);
            else if (a == n - 1) g -= -w * (-25.0 * v[4] + 48.0 * v[3] - 36.0 * v[2] + 16.0 * v[1] - 3.0 * v[0]);
            else g -= -w * (-3.0 * v[4] - 10.0 * v[3] + 18.0 * v[2] - 6.0 * v[1] + v[0]);
        }
        gam[i] = g;
    }
    // written after all reads of this point's neighbours' GT (GAM is a separate field)
    for (int i = 0; i < 3; i++) z[(long long)(GAM + i) * npts + p] = gam[i];
}

extern "C" __global__ void gamma_tilde_direct(double* __restrict__ z, int n, double h) {
    long long npts = (long long)n * n * n;
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npts) return;
    int at[3] = {(int)(p / ((long long)n * n)), (int)((p / n) % n), (int)(p % n)};
    long long st[3] = {(long long)n * n, (long long)n, 1};
    gamma_tilde_point(z, npts, p, st, at, n, h);
}

// slab: Γ̃ on the global planes [gx0, gx1), every iy and iz; z holds planes from x0, among them the five of each stencil
extern "C" __global__ void gamma_tilde_slab(double* __restrict__ z, int x0, int nxl, int gx0, int gx1, int n, double h) {
    long long nn = (long long)n * n, npl = (long long)nxl * nn;
    long long q = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (gx1 <= gx0 || q >= (long long)(gx1 - gx0) * nn) return;
    int at[3] = {gx0 + (int)(q / nn), (int)((q / n) % n), (int)(q % n)};
    long long p = (long long)(at[0] - x0) * nn + q % nn;
    long long st[3] = {nn, (long long)n, 1};
    gamma_tilde_point(z, npl, p, st, at, n, h);
}
