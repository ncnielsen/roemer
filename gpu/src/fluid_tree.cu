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
