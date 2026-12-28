// One block of a cosmological run's periodic box: the arithmetic is z4c.cu's and cosmology.cu's, only the place of a value in
// memory differs. Indices are those of the box padded by its 3 ghost layers, so no point a block owns needs a one-sided stencil.
// s*, m*: first point and size of the stored brick; o*, p*: of the brick a launch computes.

#ifndef Z4C_STAGES
// The primitive states, stored as the state is.
extern "C" __global__ void cosmo_block_prim(const double* __restrict__ u, double* __restrict__ q,
                                            int sx, int sy, int sz, int mx, int my, int mz,
                                            int ox, int oy, int oz, int px, int py, int pz, double chi_floor) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= (long long)px * py * pz) return;
    int iz = oz + t % pz, iy = oy + (t / pz) % py, ix = ox + t / ((long long)py * pz);
    const Stored b = {sx, sy, sz, mx, my, mz};
    rad_primitives(u, q, STORED_POINTS(b, 0), STORED_INDEX(ix, iy, iz, b, 0), chi_floor);
}

#endif

#ifdef STAGE_cosmo_block_stage
// One fused RK4 stage (rk4_update) of the full right-hand side, as GpuPeriodic's launches one after another: the Z4c rates with
// their dissipation; to the lapse's, if lapse != 0, the cosmological term; then the fluid's, if fluid != 0. acc holds the
// points o*, p* only.
extern "C" __global__ void cosmo_block_stage(const double* __restrict__ x, const double* __restrict__ y,
                                             double* __restrict__ out, double* __restrict__ acc,
                                             const double* __restrict__ q,
                                             int sx, int sy, int sz, int mx, int my, int mz,
                                             int ox, int oy, int oz, int px, int py, int pz,
                                             int n, int nf, double h, double eps_ko, double ko_shift,
                                             double kappa1, double kappa2, double eta,
                                             int fluid, int lapse, double hc, double mua, double kref, double chi_floor,
                                             int stage, double c_out, double c_acc) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= (long long)px * py * pz) return;
    int iz = oz + t % pz, iy = oy + (t / pz) % py, ix = ox + t / ((long long)py * pz);
    const Stored b = {sx, sy, sz, mx, my, mz};
    const long long S[3] = STORED_STRIDES(b, n);
    long long npts = STORED_POINTS(b, n), p = STORED_INDEX(ix, iy, iz, b, n);
    double rv[NF_MAX];
    z4c_rhs_point(x, ix, iy, iz, n, b, b, nf, h, eps_ko, ko_shift, kappa1, kappa2, eta, rv, chi_floor);
#ifndef LAPSE_FIRST
    if (lapse) rv[ALPHA] = rv[ALPHA] + lapse_rate(x, npts, p, hc, mua, kref);
#else  // a test's mistake: the same term before the dissipation
    if (lapse) {
        double bare[NF_MAX];
        z4c_rhs_point(x, ix, iy, iz, n, b, b, nf, h, 0.0, 0.0, kappa1, kappa2, eta, bare, chi_floor);
        const double* a = x + (long long)ALPHA * npts + p;
        double s = 0.0;
        for (int k = 0; k < 3; k++)
            s += a[3 * S[k]] - 6.0 * a[2 * S[k]] + 15.0 * a[S[k]] - 20.0 * a[0] + 15.0 * a[-S[k]] - 6.0 * a[-2 * S[k]] + a[-3 * S[k]];
        rv[ALPHA] = (bare[ALPHA] + lapse_rate(x, npts, p, hc, mua, kref)) + eps_ko / (64.0 * h) * s;
    }
#endif
    for (int f = 0; f < (fluid ? NZ4C : nf); f++) rk4_update(stage, (long long)f * npts + p, (long long)f * px * py * pz + t, rv[f], y, out, acc, c_out, c_acc);
    // The fluid only when the spacetime's rates are no longer needed: NVIDIA's compiler (12.4) gave rv and an array of rad_rates the same
    // place, and the rates of chi and the metric were lost.
    if (fluid) {
        double rates[4];
        rad_rates(x, q, npts, p, S, h, chi_floor, rates);
        for (int c = 0; c < 4; c++) {
            long long f = NZ4C + c;
            rk4_update(stage, f * npts + p, f * px * py * pz + t, rates[c], y, out, acc, c_out, c_acc);
        }
    }
}
#endif
