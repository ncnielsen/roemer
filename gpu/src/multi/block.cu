// One block of a box on several cards: the arithmetic is z4c.cu's (compiled with Z4C_BLOCKS), only the place of
// a value in memory differs. Indices are the box's, so coordinates and stencil choices are the whole grid's.

#ifdef STAGE_z4c_rk4_block
// One fused RK4 stage at every point the block owns, interior and outer band (as z4c_rk4_interior and
// z4c_rk4_band; with NewRad the interior rhs at a band point's clamped neighbour is computed again, as
// z4c_lsrk_stage does). s*, m*: first point and size of the stored brick; o*, p*: of the owned one. w: the
// owned points' NewRad weights. acc holds the points o*, p* only.
extern "C" __global__ void z4c_rk4_block(const double* __restrict__ x, const double* __restrict__ y,
                                         double* __restrict__ out, double* __restrict__ acc,
                                         const double* __restrict__ w,
                                         int sx, int sy, int sz, int mx, int my, int mz,
                                         int ox, int oy, int oz, int px, int py, int pz,
                                         int n, int band, int nf, double h, double eps_ko, double ko_shift,
                                         double kappa1, double kappa2, double eta,
                                         int evolve_lapse, int harmonic, int evolve_shift, int newrad,
                                         int stage, double c_out, double c_acc) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= (long long)px * py * pz) return;
    int iz = oz + t % pz, iy = oy + (t / pz) % py, ix = ox + t / ((long long)py * pz);
    const Stored b = {sx, sy, sz, mx, my, mz};
    double rv[NF_MAX];
    lsrk_rhs_point(x, b, b, w, ix, iy, iz, t, n, band, nf, h, eps_ko, ko_shift, kappa1, kappa2, eta, evolve_lapse, harmonic, evolve_shift, newrad, rv);
    long long npts = STORED_POINTS(b, n), p = STORED_INDEX(ix, iy, iz, b, n);
    for (int f = 0; f < nf; f++) rk4_update(stage, (long long)f * npts + p, (long long)f * px * py * pz + t, rv[f], y, out, acc, c_out, c_acc);
}

#endif

#ifdef STAGE_z4c_rk4_block_inner
// As z4c_rk4_block, for points away from the outer band only (o* and p* inside it): refined boxes, whose band
// block_fill_band fills, and inner blocks. The parameters are z4c_rk4_block's; w and newrad are not used.
extern "C" __global__ void z4c_rk4_block_inner(const double* __restrict__ x, const double* __restrict__ y,
                                               double* __restrict__ out, double* __restrict__ acc,
                                               const double* __restrict__ w,
                                               int sx, int sy, int sz, int mx, int my, int mz,
                                               int ox, int oy, int oz, int px, int py, int pz,
                                               int n, int band, int nf, double h, double eps_ko, double ko_shift,
                                               double kappa1, double kappa2, double eta,
                                               int evolve_lapse, int harmonic, int evolve_shift, int newrad,
                                               int stage, double c_out, double c_acc) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= (long long)px * py * pz) return;
    int iz = oz + t % pz, iy = oy + (t / pz) % py, ix = ox + t / ((long long)py * pz);
    const Stored b = {sx, sy, sz, mx, my, mz};
    double rv[NF_MAX];
    z4c_rhs_point(x, ix, iy, iz, n, b, b, nf, h, eps_ko, ko_shift, kappa1, kappa2, eta, evolve_lapse, harmonic, evolve_shift, rv);
    long long npts = STORED_POINTS(b, n), p = STORED_INDEX(ix, iy, iz, b, n);
    for (int f = 0; f < nf; f++) rk4_update(stage, (long long)f * npts + p, (long long)f * px * py * pz + t, rv[f], y, out, acc, c_out, c_acc);
}

#endif

#ifndef Z4C_STAGES
// Point j of the list (m points): all fields of storage index at[j] to slot[j] of the card's outgoing mail. Field f of point p is
// u[f·sf + p·sp]: one field after another (sp = 1), or a point's fields together (sf = 1).
extern "C" __global__ void block_pack(double* __restrict__ mail, const double* __restrict__ u,
                                      const int* __restrict__ at, const int* __restrict__ slot,
                                      long long sf, long long sp, int m, int nf) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= (long long)m * nf) return;
    int j = t / nf, f = t % nf;
    mail[(long long)slot[j] * nf + f] = u[(long long)f * sf + at[j] * sp];
}

// The reverse: from the incoming mail into the halo.
extern "C" __global__ void block_unpack(double* __restrict__ u, const double* __restrict__ mail,
                                        const int* __restrict__ at, const int* __restrict__ slot,
                                        long long sf, long long sp, int m, int nf) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= (long long)m * nf) return;
    int j = t / nf, f = t % nf;
    u[(long long)f * sf + at[j] * sp] = mail[(long long)slot[j] * nf + f];
}

// A brick of px × py × pz points, all nf fields, from one place to another. A place: the index of the brick's first point, the
// size of the storage on the last two axes, and its points per field.
extern "C" __global__ void block_brick(double* __restrict__ to, const double* __restrict__ from,
                                       long long t0, int ty, int tz, long long tn, long long s0, int sy, int sz, long long sn,
                                       int px, int py, int pz, int nf) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x, m = (long long)px * py * pz;
    if (t >= m * nf) return;
    long long f = t / m, j = t % m;
    int z = j % pz, y = (j / pz) % py, x = j / ((long long)py * pz);
    to[f * tn + t0 + ((long long)x * ty + y) * tz + z] = from[f * sn + s0 + ((long long)x * sy + y) * sz + z];
}

// ---- from the parent (refine.cu's operations on a patch of it) ----
// at: storage indices of m points of the block (stored brick s*, m*). The patch holds the parent's points from q* on,
// r* of them. base, wt: the box's stencils in its parent, n per axis (as rf_fill_band).

// rf_fill_band at the listed points.
template <int W>
__device__ __forceinline__ void block_fill_band_at(long long t, double* __restrict__ u, const double* __restrict__ old,
        const double* __restrict__ nw, const double* __restrict__ older,
        const int* __restrict__ at, const int* __restrict__ base,
        const double* __restrict__ wt, int has_older,
        double w_older, double w_old, double w_new, int m, int nf, int n,
        int sx, int sy, int sz, int mx, int my, int mz,
        int qx, int qy, int qz, int rx, int ry, int rz) {
    if (t >= (long long)m * nf) return;
    int f = t / m, p = at[t % m];
    int iz = sz + p % mz, iy = sy + (p / mz) % my, ix = sx + p / (my * mz);
    u[(long long)f * mx * my * mz + p] = rf_band_value<W>(old, nw, older, has_older, w_older, w_old, w_new, (long long)f * rx * ry * rz, ry, rz,
                                                  base[ix] - qx, wt + (long long)ix * W, base[n + iy] - qy, wt + (long long)(n + iy) * W,
                                                  base[2 * n + iz] - qz, wt + (long long)(2 * n + iz) * W);
}
extern "C" __global__ void block_fill_band(double* __restrict__ u, const double* __restrict__ old,
        const double* __restrict__ nw, const double* __restrict__ older,
        const int* __restrict__ at, const int* __restrict__ base,
        const double* __restrict__ wt, int has_older,
        double w_older, double w_old, double w_new, int m, int nf, int n,
        int sx, int sy, int sz, int mx, int my, int mz,
        int qx, int qy, int qz, int rx, int ry, int rz) {
    block_fill_band_at<4>((long long)blockIdx.x * blockDim.x + threadIdx.x, u, old, nw, older, at, base, wt, has_older, w_older, w_old, w_new, m, nf, n, sx, sy, sz, mx, my, mz, qx, qy, qz, rx, ry, rz);
}
extern "C" __global__ void block_fill_band6(double* __restrict__ u, const double* __restrict__ old,
        const double* __restrict__ nw, const double* __restrict__ older,
        const int* __restrict__ at, const int* __restrict__ base,
        const double* __restrict__ wt, int has_older,
        double w_older, double w_old, double w_new, int m, int nf, int n,
        int sx, int sy, int sz, int mx, int my, int mz,
        int qx, int qy, int qz, int rx, int ry, int rz) {
    block_fill_band_at<6>((long long)blockIdx.x * blockDim.x + threadIdx.x, u, old, nw, older, at, base, wt, has_older, w_older, w_old, w_new, m, nf, n, sx, sy, sz, mx, my, mz, qx, qy, qz, rx, ry, rz);
}

// rf_shift's new layers: the listed points of a box that has moved, from its parent's current state.
template <int W>
__device__ __forceinline__ void block_new_layer_at(long long t, double* __restrict__ u, const double* __restrict__ parent,
        const int* __restrict__ at, const int* __restrict__ base,
        const double* __restrict__ wt, int m, int nf, int n,
        int sx, int sy, int sz, int mx, int my, int mz,
        int qx, int qy, int qz, int rx, int ry, int rz) {
    if (t >= (long long)m * nf) return;
    int f = t / m, p = at[t % m];
    int iz = sz + p % mz, iy = sy + (p / mz) % my, ix = sx + p / (my * mz);
    u[(long long)f * mx * my * mz + p] = rf_interp<W>(parent, (long long)f * rx * ry * rz, ry, rz,
                                              base[ix] - qx, wt + (long long)ix * W, base[n + iy] - qy, wt + (long long)(n + iy) * W,
                                              base[2 * n + iz] - qz, wt + (long long)(2 * n + iz) * W);
}
extern "C" __global__ void block_new_layer(double* __restrict__ u, const double* __restrict__ parent,
        const int* __restrict__ at, const int* __restrict__ base,
        const double* __restrict__ wt, int m, int nf, int n,
        int sx, int sy, int sz, int mx, int my, int mz,
        int qx, int qy, int qz, int rx, int ry, int rz) {
    block_new_layer_at<4>((long long)blockIdx.x * blockDim.x + threadIdx.x, u, parent, at, base, wt, m, nf, n, sx, sy, sz, mx, my, mz, qx, qy, qz, rx, ry, rz);
}
extern "C" __global__ void block_new_layer6(double* __restrict__ u, const double* __restrict__ parent,
        const int* __restrict__ at, const int* __restrict__ base,
        const double* __restrict__ wt, int m, int nf, int n,
        int sx, int sy, int sz, int mx, int my, int mz,
        int qx, int qy, int qz, int rx, int ry, int rz) {
    block_new_layer_at<6>((long long)blockIdx.x * blockDim.x + threadIdx.x, u, parent, at, base, wt, m, nf, n, sx, sy, sz, mx, my, mz, qx, qy, qz, rx, ry, rz);
}
#endif  // Z4C_STAGES
