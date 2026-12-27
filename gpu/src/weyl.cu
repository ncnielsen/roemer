// The electric and magnetic parts E_ij, B_ij of the Weyl tensor over a whole grid (Z4cGrid::weyl_fields) or a slab of it (WEYL_SLAB). What is computed at a point
// is printed from the equations as they are written once (numerical_relativity::spacetime::card::weyl_functions) and stands after this file.
// Fields as in z4c.cu: u[f * npl + pl] with npl points per field, those that are held.

// K_ij of point pl, 6 fields
__device__ void k_physical_point(const double* __restrict__ u, double* __restrict__ kp, long long npl, long long pl);
// E_ij and B_ij of point pl into out[0..12]; S: the strides
__device__ void weyl_point(const double* __restrict__ u, const double* __restrict__ kp, long long npl, long long pl, const long long* S, double h, double* out);

#ifndef WEYL_SLAB
extern "C" __global__ void kphys_kernel(const double* __restrict__ u, double* __restrict__ kp, int n) {
    long long npts = (long long)n * n * n;
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npts) return;
    k_physical_point(u, kp, npts, p);
}

// w (point-major, 12 per point: E then B) at lo..hi−1 on every axis
extern "C" __global__ void weyl_kernel(const double* __restrict__ u, const double* __restrict__ kp,
                                       double* __restrict__ w, int n, int lo, int hi, double h) {
    int m = hi - lo;
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (m <= 0 || t >= (long long)m * m * m) return;
    int iz = lo + t % m, iy = lo + (t / m) % m, ix = lo + t / ((long long)m * m);
    long long npts = (long long)n * n * n;
    long long p = ((long long)ix * n + iy) * n + iz;
    const long long S[3] = {(long long)n * n, (long long)n, 1};
    weyl_point(u, kp, npts, p, S, h, w + p * 12);
}
#else
// over the unx planes held in u
extern "C" __global__ void kphys_slab(const double* __restrict__ u, double* __restrict__ kp, int n, int unx) {
    long long npl = (long long)unx * n * n;
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npl) return;
    k_physical_point(u, kp, npl, p);
}

// of the slab planes [dx0, dx0 + dnx) into wout (point-major, slab-local, zero outside lo..hi−1 as the kernel of a whole grid leaves it); u, kp hold
// planes from ux0
extern "C" __global__ void weyl_slab(const double* __restrict__ u, const double* __restrict__ kp, int ux0, int unx,
                                     double* __restrict__ wout, int dx0, int dnx, int n, int lo, int hi, double h) {
    long long nn = (long long)n * n;
    long long pd = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (pd >= (long long)dnx * nn) return;
    int iz = pd % n, iy = (pd / n) % n, ix = dx0 + (int)(pd / nn);
    double* o = wout + pd * 12;
    if (ix < lo || ix >= hi || iy < lo || iy >= hi || iz < lo || iz >= hi) {
        for (int c = 0; c < 12; c++) o[c] = 0.0;
        return;
    }
    long long npl = (long long)unx * nn;
    long long pl = ((long long)(ix - ux0) * n + iy) * n + iz;
    const long long S[3] = {nn, (long long)n, 1};
    weyl_point(u, kp, npl, pl, S, h, o);
}
#endif
