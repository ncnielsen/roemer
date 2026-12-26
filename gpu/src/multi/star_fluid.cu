// The fluid's corrections of a coarse box by its children when both are in blocks (multi/star.rs): fluid_cells.cu's fc_restrict and
// fc_reflux in two parts each, the first where the child's cells are, the second where the parent's are (that of the restriction
// is block_unpack). u and the registers are the blocks' own, with nv <= 15 values per cell; x, y: from a cell to the next along x
// and along y; ncells: the cells a block stores.

// out[t]: the mean of the eight children of one parent cell, the first of them at place at[t] of u
extern "C" __global__ void star_means(double* __restrict__ out, const double* __restrict__ u, const int* __restrict__ at, long long x, long long y, int m, int nv) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= m) return;
    double s[15];
    for (int v = 0; v < nv; v++) s[v] = 0.0;
    for (int d = 0; d < 8; d++) {
        long long q = at[t] + (d >> 2) * x + ((d >> 1) & 1) * y + (d & 1);
        for (int v = 0; v < nv; v++) s[v] += u[q * nv + v];
    }
    for (int v = 0; v < nv; v++) out[t * nv + v] = 0.125 * s[v];
}

// out[t]: what one parent entry of a component x of the magnetic state (mhd.cu's mh_restrict) gets: of the vector potential the
// mean of the two child edges at place at[t] and `up` further, of the gauge's scalar (up = 0) the child's value
extern "C" __global__ void star_edge_means(double* __restrict__ out, const double* __restrict__ x, const int* __restrict__ at, long long up, int m) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= m) return;
    out[t] = up == 0 ? x[at[t]] : 0.5 * (x[at[t]] + x[at[t] + up]);
}

// out[t]: the sum of the four fine faces of one coarse face, the first of them entry at[t] of the register (axis * ncells + the cell
// above the face)
extern "C" __global__ void star_face_sums(double* __restrict__ out, const double* __restrict__ fine, const int* __restrict__ at, long long x, long long y, long long ncells, int m, int nv) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= m) return;
    const long long st[3] = {x, y, 1};
    int a = at[t] / ncells, b = (a + 1) % 3, d = (a + 2) % 3;
    double s[15];
    for (int v = 0; v < nv; v++) s[v] = 0.0;
    for (int e = 0; e < 4; e++) {
        const double* f = fine + (at[t] + (e >> 1) * st[b] + (e & 1) * st[d]) * nv;
        for (int v = 0; v < nv; v++) s[v] += f[v];
    }
    for (int v = 0; v < nv; v++) out[t * nv + v] = s[v];
}

// The parent cell at place cell[t] of u corrected at its face, entry face[t] of the coarse register, by the sums that came. The
// face is the cell's own low one (on the child's high side) or that of the next cell.
extern "C" __global__ void star_reflux(double* __restrict__ u, const double* __restrict__ coarse, const double* __restrict__ sums,
                                       const int* __restrict__ cell, const int* __restrict__ face, long long ncells, int m, double hp, int nv) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= m) return;
    const double* phi_c = coarse + (long long)face[t] * nv;
    const double* s = sums + t * nv;
    double sign = face[t] % ncells == cell[t] ? -1.0 : 1.0;
    for (int v = 0; v < nv; v++) u[(long long)cell[t] * nv + v] += sign * (phi_c[v] - 0.25 * s[v]) / hp;
}
