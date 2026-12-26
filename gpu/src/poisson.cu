// Plain conjugate gradients for the Poisson problems of the initial data (roadmap 3w-b): the iteration of
// solver::poisson::solve_dirichlet with PoissonMethod::ConjugateGradient, operation by operation, so that
// the solution equals the processor's bit for bit.
//
// Grids are n³ points, p = (ix·n + iy)·n + iz; the unknowns are [2, n−2)³ (the two outer layers hold the
// Dirichlet values, carried by the host).
//
// Every kernel runs exactly `partials` threads (poisson::DOT_PARTIALS on the host) and thread k visits the
// points k, k + partials, k + 2·partials, … in that order. A kernel that also forms a dot product adds its
// products in that order from +0.0 and writes its partial sum k; the host adds the partial sums in order
// (poisson::sum_partials). That is exactly the order of poisson::dot on the processor.

// The 4th-order second difference of solver::poisson::laplacian, terms left to right.
__device__ __forceinline__ double cg_d2(double p2, double p1, double u0, double m1, double m2) {
    return -p2 + 16.0 * p1 - 30.0 * u0 + 16.0 * m1 - m2;
}

// ap = −∇²p (zero Laplacian outside the unknowns, negated, as solve_dirichlet's `apply`), and the partial
// sums of p·ap. c = 1/(12h²) from the host (poisson::laplacian_scale).
extern "C" __global__ void cg_apply_dot(const double* __restrict__ p, double* __restrict__ ap, int n, double c,
                                        long long partials, double* __restrict__ partial) {
    long long k = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= partials) return;
    long long nn = (long long)n * n;
    long long npts = nn * n;
    double sum = 0.0;
    for (long long q = k; q < npts; q += partials) {
        int iz = q % n, iy = (q / n) % n, ix = q / nn;
        double lap = 0.0;
        if (ix >= 2 && ix < n - 2 && iy >= 2 && iy < n - 2 && iz >= 2 && iz < n - 2) {
            double u0 = p[q];
            double s = cg_d2(p[q + 2 * nn], p[q + nn], u0, p[q - nn], p[q - 2 * nn])
                     + cg_d2(p[q + 2 * n], p[q + n], u0, p[q - n], p[q - 2 * n])
                     + cg_d2(p[q + 2], p[q + 1], u0, p[q - 1], p[q - 2]);
            lap = c * s;
        }
        double a = -lap;
        ap[q] = a;
        sum += p[q] * a;
    }
    partial[k] = sum;
}

// u += α p, r −= α ap, and the partial sums of r·r with the updated r.
extern "C" __global__ void cg_update_dot(double* __restrict__ u, double* __restrict__ r, const double* __restrict__ p,
                                         const double* __restrict__ ap, double alpha, long long npts, long long partials,
                                         double* __restrict__ partial) {
    long long k = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= partials) return;
    double sum = 0.0;
    for (long long q = k; q < npts; q += partials) {
        u[q] += alpha * p[q];
        double rq = r[q] - alpha * ap[q];
        r[q] = rq;
        sum += rq * rq;
    }
    partial[k] = sum;
}

// p = r + β p.
extern "C" __global__ void cg_direction(double* __restrict__ p, const double* __restrict__ r, double beta, long long npts,
                                        long long partials) {
    long long k = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= partials) return;
    for (long long q = k; q < npts; q += partials) p[q] = r[q] + beta * p[q];
}
