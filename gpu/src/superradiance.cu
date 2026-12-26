// The Proca test field on a stored, stationary background (numerical_relativity::fields::superradiance::ProcaKernel), for the grids of gh.cu
// with 32 fields: 22 Proca fields, then g_ab. After gh.cu and the Proca field's functions (gpu/src/proca.rs), with the structs they
// take. Operation for operation as the Rust. prm[0] = eps_KO.

#define SR_P 22

// Background::new
__device__ void sr_background(const double* g, const double dg[3][10], MatterPoint* b, MatterDerivs* db) {
    for (int i = 0; i < 6; i++) b->gamma[i] = g[4 + i];
    for (int k = 0; k < 3; k++)
        for (int i = 0; i < 6; i++) db->dgamma[k][i] = dg[k][4 + i];
    double xx = b->gamma[0], xy = b->gamma[1], xz = b->gamma[2], yy = b->gamma[3], yz = b->gamma[4], zz = b->gamma[5];
    double det = xx * (yy * zz - yz * yz) - xy * (xy * zz - yz * xz) + xz * (xy * yz - yy * xz);
    double gi[6] = {(yy * zz - yz * yz) / det, (xz * yz - xy * zz) / det, (xy * yz - xz * yy) / det,
                    (xx * zz - xz * xz) / det, (xy * xz - xx * yz) / det, (xx * yy - xy * xy) / det};
    for (int i = 0; i < 3; i++) {
        double s = 0.0;
        for (int j = 0; j < 3; j++) s += gi[psym(i, j)] * g[1 + j];
        b->beta[i] = s;
    }
    b->alpha = sqrt((b->beta[0] * g[1] + b->beta[1] * g[2] + b->beta[2] * g[3]) - g[0]);
    double div = 0.0;
    for (int k = 0; k < 3; k++) {
        double low[3];
        for (int j = 0; j < 3; j++) {
            double s = dg[k][1 + j];
            for (int l = 0; l < 3; l++) s -= db->dgamma[k][psym(j, l)] * b->beta[l];
            low[j] = s;
        }
        double da2 = -dg[k][0];
        double tr = 0.0;
        for (int i = 0; i < 3; i++) {
            double s = 0.0;
            for (int j = 0; j < 3; j++) {
                s += gi[psym(i, j)] * low[j];
                tr += gi[psym(i, j)] * db->dgamma[k][psym(i, j)];
            }
            db->dbeta[k][i] = s;
            da2 += s * g[1 + i] + b->beta[i] * dg[k][1 + i];
        }
        db->dalpha[k] = 0.5 * da2 / b->alpha;
        div += db->dbeta[k][k] + 0.5 * b->beta[k] * tr;
    }
    b->ktr = div / b->alpha;
}

// GhGrid::rhs_kernel with ProcaKernel, for one point.
extern "C" __global__ void sr_rhs(const double* __restrict__ u, double* __restrict__ rhs, const unsigned* __restrict__ codes,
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
    double df[SR_P][3], dg[3][10];
    for (int a = 0; a < 3; a++) {
        int s1 = gh_first(gh_left(code, a), gh_right(code, a));
        for (int f = 0; f < SR_P; f++) df[f][a] = gh_apply(u, d, s1, ix, iy, iz, a, f) * i12h;
        for (int c = 0; c < 10; c++) dg[a][c] = gh_apply(u, d, s1, ix, iy, iz, a, SR_P + c) * i12h;
    }
    const double* up = u + p * GH_NF;
    MatterPoint mp;
    MatterDerivs md;
    sr_background(up + SR_P, dg, &mp, &md);
    mp.f = up;
    mp.x[0] = 0.0; mp.x[1] = 0.0; mp.x[2] = 0.0;
    md.df = df;
    double o[SR_P];
    matter_rhs(&mp, &md, o);
    for (int f = 0; f < SR_P; f++) row[f] = o[f];
    double eps_ko = prm[0];
    if (eps_ko != 0.0) {
        double scale = eps_ko / (64.0 * h);
        for (int f = 0; f < SR_P; f++) {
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
