// One block of a box on several cards: the arithmetic is z4c.cu's (compiled with Z4C_BLOCKS), only the place of
// a value in memory differs. Indices are the box's, so coordinates and stencil choices are the whole grid's.

// One fused RK4 stage at every point the block owns, interior and outer band (as z4c_rk4_interior and
// z4c_rk4_band; with NewRad the interior rhs at a band point's clamped neighbour is computed again, as
// z4c_lsrk_stage does). s*, m*: first point and size of the stored brick; o*, p*: of the owned one. w: the
// owned points' NewRad weights.
extern "C" __global__ void z4c_rk4_block(const double* __restrict__ x, const double* __restrict__ y,
                                         double* __restrict__ out, double* __restrict__ acc,
                                         const double* __restrict__ w,
                                         int sx, int sy, int sz, int mx, int my, int mz,
                                         int ox, int oy, int oz, int px, int py, int pz,
                                         int n, int band, int nf, double h, double eps_ko, double ko_shift,
                                         double kappa1, double kappa2, double eta,
                                         int evolve_lapse, int harmonic, int evolve_shift, int newrad,
                                         int stage, double c_out, double c_acc) {
    long t = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= (long)px * py * pz) return;
    int iz = oz + t % pz, iy = oy + (t / pz) % py, ix = ox + t / ((long)py * pz);
    const Stored b = {sx, sy, sz, mx, my, mz};
    double rv[NF_MAX];
    lsrk_rhs_point(x, b, b, w, ix, iy, iz, t, n, band, nf, h, eps_ko, ko_shift, kappa1, kappa2, eta, evolve_lapse, harmonic, evolve_shift, newrad, rv);
    long npts = STORED_POINTS(b, n), p = STORED_INDEX(ix, iy, iz, b, n);
    for (int f = 0; f < nf; f++) rk4_update(stage, (long)f * npts + p, rv[f], y, out, acc, c_out, c_acc);
}

// Point j of the list (m points): all fields of storage index at[j] to slot[j] of the card's outgoing mail.
extern "C" __global__ void block_pack(double* __restrict__ mail, const double* __restrict__ u,
                                      const int* __restrict__ at, const int* __restrict__ slot,
                                      long npts, int m, int nf) {
    long t = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= (long)m * nf) return;
    int j = t / nf, f = t % nf;
    mail[(long)slot[j] * nf + f] = u[(long)f * npts + at[j]];
}

// The reverse: from the incoming mail into the halo.
extern "C" __global__ void block_unpack(double* __restrict__ u, const double* __restrict__ mail,
                                        const int* __restrict__ at, const int* __restrict__ slot,
                                        long npts, int m, int nf) {
    long t = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= (long)m * nf) return;
    int j = t / nf, f = t % nf;
    u[(long)f * npts + at[j]] = mail[(long)slot[j] * nf + f];
}
