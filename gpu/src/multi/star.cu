// One stage of a star's spacetime in a block (multi/star.rs): the rates are those of z4c.cu (compiled with Z4C_BLOCKS), the sum
// fluid_lin's.

#ifdef STAGE_star_block_stage
// One stage of the star's TVD RK3 at every point the block owns: out = a·u0 + b·y + c·rate(x), as z4c_rhs_interior and
// z4c_rhs_band followed by fluid_lin; the 22 spacetime fields only (the source fields of x are written before every stage).
// s*, m*: first point and size of the stored brick; o*, p*: of the owned one. w: the owned points' NewRad weights.
extern "C" __global__ void star_block_stage(const double* __restrict__ x, const double* __restrict__ u0, const double* __restrict__ y,
                                            double* __restrict__ out, const double* __restrict__ w,
                                            int sx, int sy, int sz, int mx, int my, int mz,
                                            int ox, int oy, int oz, int px, int py, int pz,
                                            int n, int band, int nf, double h, double eps_ko, double ko_shift,
                                            double kappa1, double kappa2, double eta,
                                            int evolve_lapse, int harmonic, int evolve_shift, int newrad,
                                            double a, double b, double c) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= (long long)px * py * pz) return;
    int iz = oz + t % pz, iy = oy + (t / pz) % py, ix = ox + t / ((long long)py * pz);
    const Stored s = {sx, sy, sz, mx, my, mz};
    double rv[NF_MAX];
    lsrk_rhs_point(x, s, s, w, ix, iy, iz, t, n, band, nf, h, eps_ko, ko_shift, kappa1, kappa2, eta, evolve_lapse, harmonic, evolve_shift, newrad, rv);
    long long npts = STORED_POINTS(s, n), p = STORED_INDEX(ix, iy, iz, s, n);
    for (int f = 0; f < NZ4C; f++) {
        long long q = (long long)f * npts + p;
        out[q] = a * u0[q] + b * y[q] + c * rv[f];
    }
}
#endif
