// Sixth order of the generalized harmonic system (run-file keys difference_order = 6 and join_order = 6), compiled after gh.cu: the
// right-hand side of GhGrid::set_sixth_order, and the band of a finer box from 6 points per axis of its parent. Operation by operation as on
// the processor.

// solver::gh::stencils: a point whose differences read no excised one.
#define GH_CENTRED (1u << 13)

// How far away (in points) the points at −4 to 4 along each axis are: near[a][4 + k].
__device__ __forceinline__ void gh6_near(GhDims d, long long p, int ix, int iy, int iz, long long near[3][9]) {
    for (int a = 0; a < 3; a++)
        for (int k = -4; k <= 4; k++) near[a][4 + k] = gh_nb(d, ix, iy, iz, a, k) - p;
}

// The first derivative (stencils::D1_SIXTH) of field f at point q.
__device__ __forceinline__ double gh6_first(const double* u, const long long* near, long long q, int f, double i60h) {
#define V(k) u[(q + near[4 + (k)]) * GH_NF + f]
    return (45.0 * (V(1) - V(-1)) + -9.0 * (V(2) - V(-2)) + 1.0 * (V(3) - V(-3))) * i60h;
#undef V
}

// The second derivative (stencils::D2_SIXTH) of field f at point q.
__device__ __forceinline__ double gh6_second(const double* u, const long long* near, long long q, int f, double i180h2) {
    double c = u[q * GH_NF + f];
#define TWICE(k) ((u[(q + near[4 + (k)]) * GH_NF + f] - c) + (u[(q + near[4 - (k)]) * GH_NF + f] - c))
    return (270.0 * TWICE(1) + -27.0 * TWICE(2) + 2.0 * TWICE(3)) * i180h2;
}

// The eighth difference (stencils::EIGHTH_DIFFERENCE) of field f at point q.
__device__ __forceinline__ double gh6_eighth(const double* u, const long long* near, long long q, int f) {
    double c = u[q * GH_NF + f];
    return -56.0 * TWICE(1) + 28.0 * TWICE(2) + -8.0 * TWICE(3) + 1.0 * TWICE(4);
#undef TWICE
}

// gh_rhs at sixth order: the same arguments, with a band of four points. Points that read an excised one stay zero and are set by gh_copy.
extern "C" __global__ void gh_rhs6(const double* __restrict__ u, double* __restrict__ rhs, const unsigned* __restrict__ codes,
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
    if ((codes[p] & GH_CENTRED) == 0u) return;
    GhDims d = {nx, ny, nz, periodic};
    long long near[3][9];
    gh6_near(d, p, ix, iy, iz, near);
    double i60h = 1.0 / (60.0 * h);
    double i180h2 = 1.0 / (180.0 * h * h);
    double dg[3][10], ddg[6][10], dq[3][10], dhs[3][4];
    for (int a = 0; a < 3; a++) {
        for (int c = 0; c < 10; c++) {
            dg[a][c] = gh6_first(u, near[a], p, GH_G + c, i60h);
            dq[a][c] = gh6_first(u, near[a], p, GH_Q + c, i60h);
            ddg[GH_SYM3[a][a]][c] = gh6_second(u, near[a], p, GH_G + c, i180h2);
        }
        for (int c = 0; c < 4; c++) dhs[a][c] = gh6_first(u, near[a], p, GH_H + c, i60h);
    }
    // the first derivative along a of the first derivative along b
    const int pa[3] = {0, 0, 1}, pb[3] = {1, 2, 2};
    const double w[3] = {45.0, -9.0, 1.0};
    for (int m = 0; m < 3; m++) {
        int a = pa[m], b = pb[m];
        for (int c = 0; c < 10; c++) {
            double s = 0.0;
            for (int k = 1; k <= 3; k++) {
                double l = gh6_first(u, near[b], p + near[a][4 - k], GH_G + c, i60h);
                double r = gh6_first(u, near[b], p + near[a][4 + k], GH_G + c, i60h);
                s += w[k - 1] * (r - l);
            }
            ddg[GH_SYM3[a][b]][c] = s * i60h;
        }
    }
    gh_rhs_point(u + p * GH_NF, dg, ddg, dq, dhs, prm, row);
    // GhGrid::add_eighth_differences: the shift term, then the dissipation
    if (prm[8] != 0.0) {
        double b[3];
        gh_shift(u + p * GH_NF, b);
        double scale = 17.0 / 720.0 / (h * h);
        for (int f = 0; f < 10; f++) {
            double s = 0.0;
            for (int a = 0; a < 3; a++) s += b[a] * b[a] * gh6_eighth(u, near[a], p, GH_G + f);
            row[GH_Q + f] -= scale * s;
        }
    }
    double eps_ko = prm[7];
    if (eps_ko != 0.0) {
        double scale = eps_ko / (256.0 * h);
        for (int f = 0; f < GH_H; f++) {
            double s = 0.0;
            for (int a = 0; a < 3; a++) s += gh6_eighth(u, near[a], p, f);
            row[f] -= scale * s;
        }
    }
}

// gh_band with 6 points per axis.
extern "C" __global__ void gh_band6(double* __restrict__ child, const long long* __restrict__ pt, const long long* __restrict__ base, const double* __restrict__ wt,
                                    const double* __restrict__ old, const double* __restrict__ nw, const double* __restrict__ older, int has_older,
                                    long long pn, double w_older, double w_old, double w_new, long long count) {
    gh_band_at<6>((long long)blockIdx.x * blockDim.x + threadIdx.x, child, pt, base, wt, old, nw, older, has_older, pn, w_older, w_old, w_new, count);
}
