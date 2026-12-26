// Fixed and moving mesh refinement on the GPU (release 0.5; rf_shift 0.7): the operations of
// solver::refinement::Refined and refinement_tree::RefinedTree, line by line, so that every level equals the
// processor's bit for bit.
// States are field-major (field f of point p at f·npts + p), points p = (ix·n + iy)·n + iz.

// The RK4 stages of every level are the fused Z4c kernels (z4c_rk4_interior, z4c_rk4_band in z4c.cu).

// The W×W×W Lagrange sum (W = 4: sphere::interpolate, W = 6: mesh::join's order 6): sum over a of wx[a]·(sum over b of wy[b]·(sum over c of
// wz[c]·state)), each sum from +0.0. s holds ny × nz points per plane.
template <int W>
__device__ __forceinline__ double rf_interp(const double* __restrict__ s, long long fo, int ny, int nz, int bx, const double* wx,
                                            int by, const double* wy, int bz, const double* wz) {
    double sum = 0.0;
    for (int a = 0; a < W; a++) {
        double sy = 0.0;
        for (int b = 0; b < W; b++) {
            long long row = ((long long)(bx + a) * ny + by + b) * nz + bz;
            double sz = 0.0;
            for (int c = 0; c < W; c++) sz += wz[c] * s[fo + row + c];
            sy += wy[b] * sz;
        }
        sum += wx[a] * sy;
    }
    return sum;
}

// The band's value: the parent before and after its step (old, nw) and at the step before (older, if has_older), with the
// time weights.
template <int W>
__device__ __forceinline__ double rf_band_value(const double* __restrict__ old, const double* __restrict__ nw,
                                                const double* __restrict__ older, int has_older,
                                                double w_older, double w_old, double w_new, long long fo, int ny, int nz,
                                                int bx, const double* wx, int by, const double* wy, int bz, const double* wz) {
    double v = w_old * rf_interp<W>(old, fo, ny, nz, bx, wx, by, wy, bz, wz) + w_new * rf_interp<W>(nw, fo, ny, nz, bx, wx, by, wy, bz, wz);
    if (has_older) v += w_older * rf_interp<W>(older, fo, ny, nz, bx, wx, by, wy, bz, wz);
    return v;
}

// Refined::fill_band: every band point of the child (within `band` of its faces), every field, from the
// parent at the time weights (w_older, w_old, w_new). Per axis a and child index i the stencil base
// base[a·nc + i] and weights wt[(a·nc + i)·W ..] come from the host (JoinOrder::stencil itself); rf_fill_band6 is
// that of join_order = 6. One thread per value of the band (band.cu).
template <int W>
__device__ __forceinline__ void rf_fill_band_at(long long t, double* __restrict__ child, int nc, int nf, int band,
        const double* __restrict__ old, const double* __restrict__ nw,
        const double* __restrict__ older, int has_older, int np,
        double w_older, double w_old, double w_new,
        const int* __restrict__ base, const double* __restrict__ wt) {
    long long npc = (long long)nc * nc * nc;
    long long points = band_count(nc, nc, nc, band);
    if (t >= points * nf) return;
    int f = t / points;
    int c[3];
    band_point(t % points, nc, nc, nc, band, c);
    int ix = c[0], iy = c[1], iz = c[2];
    long long p = ((long long)ix * nc + iy) * nc + iz;
    long long npp = (long long)np * np * np;
    long long fo = (long long)f * npp;
    int bx = base[ix], by = base[nc + iy], bz = base[2 * nc + iz];
    const double* wx = wt + (long long)ix * W;
    const double* wy = wt + (long long)(nc + iy) * W;
    const double* wz = wt + (long long)(2 * nc + iz) * W;
    child[(long long)f * npc + p] = rf_band_value<W>(old, nw, older, has_older, w_older, w_old, w_new, fo, np, np, bx, wx, by, wy, bz, wz);
}
extern "C" __global__ void rf_fill_band(double* __restrict__ child, int nc, int nf, int band,
        const double* __restrict__ old, const double* __restrict__ nw,
        const double* __restrict__ older, int has_older, int np,
        double w_older, double w_old, double w_new,
        const int* __restrict__ base, const double* __restrict__ wt) {
    rf_fill_band_at<4>((long long)blockIdx.x * blockDim.x + threadIdx.x, child, nc, nf, band, old, nw, older, has_older, np, w_older, w_old, w_new, base, wt);
}
extern "C" __global__ void rf_fill_band6(double* __restrict__ child, int nc, int nf, int band,
        const double* __restrict__ old, const double* __restrict__ nw,
        const double* __restrict__ older, int has_older, int np,
        double w_older, double w_old, double w_new,
        const int* __restrict__ base, const double* __restrict__ wt) {
    rf_fill_band_at<6>((long long)blockIdx.x * blockDim.x + threadIdx.x, child, nc, nf, band, old, nw, older, has_older, np, w_older, w_old, w_new, base, wt);
}

// Refined::restrict: the child's values at even indices lo ≤ c < nc − lo copied to the coincident parent
// points (parent index off[a] + c/2).
extern "C" __global__ void rf_restrict(double* __restrict__ parent, const double* __restrict__ child, int np, int nc, int nf,
                                       int offx, int offy, int offz, int lo) {
    int m = (nc - 2 * lo + 1) / 2; // number of even indices in [lo, nc − lo)
    long long cnt = (long long)m * m * m;
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= cnt * nf) return;
    int f = t / cnt;
    long long q = t % cnt;
    int kz = q % m, ky = (q / m) % m, kx = q / ((long long)m * m);
    int cx = lo + 2 * kx, cy = lo + 2 * ky, cz = lo + 2 * kz;
    long long pc = ((long long)cx * nc + cy) * nc + cz;
    long long pp = ((long long)(offx + cx / 2) * np + offy + cy / 2) * np + offz + cz / 2;
    parent[(long long)f * np * np * np + pp] = child[(long long)f * nc * nc * nc + pc];
}

// RefinedTree::shift_box: the box has moved by (cx, cy, cz) cells of its parent, 2·c of its own. A point whose
// old index (i + 2·c per axis) lies in the box takes the old value there; every other point (a newly covered
// layer) is interpolated from the parent's current state with the box's stencils at its new position
// (base/wt as in rf_fill_band, rf_interp as sphere::interpolate). `out` and `old` are different buffers.
template <int W>
__device__ __forceinline__ void rf_shift_at(long long t, double* __restrict__ out, const double* __restrict__ old,
        const double* __restrict__ parent, int nc, int nf, int np, int cx, int cy,
        int cz, const int* __restrict__ base, const double* __restrict__ wt) {
    long long npc = (long long)nc * nc * nc;
    if (t >= npc * nf) return;
    int f = t / npc;
    long long p = t % npc;
    int iz = p % nc, iy = (p / nc) % nc, ix = p / ((long long)nc * nc);
    int sx = ix + 2 * cx, sy = iy + 2 * cy, sz = iz + 2 * cz;
    if (sx >= 0 && sx < nc && sy >= 0 && sy < nc && sz >= 0 && sz < nc) {
        out[(long long)f * npc + p] = old[(long long)f * npc + ((long long)sx * nc + sy) * nc + sz];
        return;
    }
    long long fo = (long long)f * np * np * np;
    out[(long long)f * npc + p] = rf_interp<W>(parent, fo, np, np, base[ix], wt + (long long)ix * W, base[nc + iy], wt + (long long)(nc + iy) * W,
                                       base[2 * nc + iz], wt + (long long)(2 * nc + iz) * W);
}
extern "C" __global__ void rf_shift(double* __restrict__ out, const double* __restrict__ old,
        const double* __restrict__ parent, int nc, int nf, int np, int cx, int cy,
        int cz, const int* __restrict__ base, const double* __restrict__ wt) {
    rf_shift_at<4>((long long)blockIdx.x * blockDim.x + threadIdx.x, out, old, parent, nc, nf, np, cx, cy, cz, base, wt);
}
extern "C" __global__ void rf_shift6(double* __restrict__ out, const double* __restrict__ old,
        const double* __restrict__ parent, int nc, int nf, int np, int cx, int cy,
        int cz, const int* __restrict__ base, const double* __restrict__ wt) {
    rf_shift_at<6>((long long)blockIdx.x * blockDim.x + threadIdx.x, out, old, parent, nc, nf, np, cx, cy, cz, base, wt);
}
