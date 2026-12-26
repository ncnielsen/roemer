// det γ̃ = 1 and tr Ã = 0 imposed on a grid, a slab or a block after a time step: solver::spacetime::algebraic's operations in
// its order, to the same bits (+ − × ÷ only; no cbrt or pow, which differ between libraries). Compiled with z4c.cu.

// algebraic::inverse_cube_root
__device__ __forceinline__ double inverse_cube_root(double d) {
    double scale = 1.0;
    while (d >= 2.0) {
        d *= 0.125;
        scale *= 0.5;
    }
    while (d < 0.25) {
        d *= 8.0;
        scale *= 2.0;
    }
    double y = 1.0;
    for (int i = 0; i < 8; i++) y = y * (4.0 - d * (y * y * y)) / 3.0;
    return y * scale;
}

// Every point of a brick of px × py × pz points (algebraic::impose_at). `first`: the index of the brick's first point in the
// storage, which has my × mz points on its last two axes and npts in all; field f begins at f·npts.
extern "C" __global__ void z4c_impose_algebraic(double* __restrict__ u, long long first, int my, int mz, long long npts, int px, int py, int pz) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= (long long)px * py * pz) return;
    int z = t % pz, y = (t / pz) % py, x = t / ((long long)py * pz);
    double* p = u + first + ((long long)x * my + y) * mz + z;
    double g[6], a[6];
    for (int c = 0; c < 6; c++) g[c] = p[(long long)(GT + c) * npts];
    double d = det6(g);
    // a broken point is left as it is (and !(d > 0) holds for NaN)
    if (!(d > 0.0 && d <= 1.7976931348623157e308)) return;
    double w = inverse_cube_root(d);
    for (int c = 0; c < 6; c++) {
        g[c] *= w;
        a[c] = p[(long long)(AT + c) * npts];
    }
    double xx = g[0], xy = g[1], xz = g[2], yy = g[3], yz = g[4], zz = g[5];
    double diagonal = (yy * zz - yz * yz) * a[0] + (xx * zz - xz * xz) * a[3] + (xx * yy - xy * xy) * a[5];
    double mixed = (xz * yz - xy * zz) * a[1] + (xy * yz - xz * yy) * a[2] + (xy * xz - xx * yz) * a[4];
    double trace = diagonal + 2.0 * mixed;
    for (int c = 0; c < 6; c++) {
        p[(long long)(GT + c) * npts] = g[c];
        p[(long long)(AT + c) * npts] = a[c] - g[c] * trace / 3.0;
    }
}
