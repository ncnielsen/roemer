// Kernels that only stars on refinement levels on one card have (GpuFluidTree; compiled after fluid_cells.cu).

// The cube of m x m x m places from `first` on out of a state of n x n x n places: nf fields one after the other, nv values at each place
extern "C" __global__ void fc_cut(double* __restrict__ out, const double* __restrict__ in, int n, int m, int firstx, int firsty, int firstz, int nf, int nv) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    long long places = (long long)m * m * m;
    if (t >= places * nf * nv) return;
    int v = t % nv;
    long long q = t / nv, p = q % places, f = q / places;
    int ix = p / ((long long)m * m), iy = (p / m) % m, iz = p % m;
    long long from = ((long long)(firstx + ix) * n + firsty + iy) * n + firstz + iz;
    out[t] = in[(f * n * n * n + from) * nv + v];
}

// The fluxes through the six faces of a cube of m x m x m cells, whose first cell is `first`, times `weight` onto their sums: thread t is value
// t % nv of face (i, j) of side s (0: low, 1: high) of axis a, at ((2 a + s) m + i) m + j; i and j count along the axes a + 1 and a + 2. flux:
// [axis][cell][nv], through the low face of each cell of the box
extern "C" __global__ void fc_add_faces(double* __restrict__ sum, const double* __restrict__ flux, double weight, int nc, int firstx, int firsty, int firstz, int m, int nv) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= 6LL * m * m * nv) return;
    int v = t % nv;
    long long q = t / nv;
    int a = q / (2LL * m * m), side = (q / ((long long)m * m)) % 2, i = (q / m) % m, j = q % m;
    int c[3] = {firstx, firsty, firstz};
    c[a] += side == 0 ? 0 : m;
    c[(a + 1) % 3] += i;
    c[(a + 2) % 3] += j;
    sum[t] += weight * flux[((long long)a * nc * nc * nc + ((long long)c[0] * nc + c[1]) * nc + c[2]) * nv + v];
}

// fc_reflux from these sums: the parent's cells beside the child, which covers m x m x m of them from off + ghost/2 on, take the difference of
// the parent's own fluxes (coarse, m x m on each side) and the mean of the child's (fine, 2m x 2m); hp the parent's spacing
extern "C" __global__ void fc_correct(double* __restrict__ pu, const double* __restrict__ coarse, const double* __restrict__ fine,
                                      int pnc, int offx, int offy, int offz, int m, double hp, int ghost, int nv) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= 6LL * m * m) return;
    int a = t / (2LL * m * m), side = (t / ((long long)m * m)) % 2, i = (t / m) % m, j = t % m;
    const double* phi_c = coarse + t * nv;
    double s[15];
    for (int v = 0; v < 15; v++) s[v] = 0.0;
    for (int e = 0; e < 4; e++) {
        const double* f = fine + (((2LL * a + side) * 2 * m + 2 * i + (e >> 1)) * 2 * m + 2 * j + (e & 1)) * nv;
        for (int v = 0; v < nv; v++) s[v] += f[v];
    }
    int pc[3] = {offx + ghost / 2, offy + ghost / 2, offz + ghost / 2}; // (the parent's cells under the ghost layers)
    pc[a] += side == 0 ? -1 : m;
    pc[(a + 1) % 3] += i;
    pc[(a + 2) % 3] += j;
    long long q = ((long long)pc[0] * pnc + pc[1]) * pnc + pc[2];
    double sign = side == 0 ? 1.0 : -1.0;
    for (int v = 0; v < nv; v++) pu[q * nv + v] += sign * (phi_c[v] - 0.25 * s[v]) / hp;
}

// fluid_lin with v in the place of y: v = a x + b v + c k, for a stage whose values nothing has changed since its rates were calculated from them
extern "C" __global__ void fc_combine(double* __restrict__ v, const double* __restrict__ x, double a, double b, const double* __restrict__ k, double c, long long len) {
    long long i = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= len) return;
    v[i] = a * x[i] + b * v[i] + c * k[i];
}
