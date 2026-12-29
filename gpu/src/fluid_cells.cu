// The cell-centred fluid of refined runs on the GPU (roadmap 5f, release 0.9): the kernels of
// solver::fluid_cells::CellFluid and solver::fluid_tree::FluidTree, written line by line from the Rust so that
// every result equals the processor's bit for bit. Compiled after fluid.cu, whose device functions (fl_to_prim,
// fl_flux, fl_source, fl_mc, …) and metric layout (MSZ values per cell at the MG.. offsets) they use unchanged.
// Same rules as there: Rust `.sum()` starts at -0.0, `let mut x = 0.0` at +0.0, no contraction (fmad off).
//
// Layouts: a box of n points per side has nc = n − 1 cells per side, cell p = (i·nc + j)·nc + k; u and q
// cell-major, 5 per cell; the face fluxes and flux registers [axis][cell][5] (entry p of axis a: the flux through
// the low face of cell p along a); the Z4c state field-major over the n³ points, as in z4c.cu.
// The fluid's parameters, shared by every box: FP_GAMMA.. below.

// the ghost layers g (CellFluid::ghost: 2 with MC, 4 with the higher-order reconstructions) are a kernel parameter
#define VSZ 46    // vertex quantities per point
#define VG 0      // γ_ij (6)
#define VK 6      // K_ij (6)
#define VAL 12    // α
#define VBE 13    // β^i (3)
#define VDA 16    // ∂_a α (3)
#define VDB 19    // ∂_a β^b at 19 + 3a + b
#define VDG 28    // ∂_a γ_c at 28 + 6a + c
// The metric at a point (CellFluid::vmetric_from), of the magnetic field and of the faces with FOURTH_ORDER
#define VMSZ 11   // VMetric: γ_ij (6), √γ, α, β^i (3)
#define VMG 0
#define VMSQ 6
#define VMAL 7
#define VMBE 8
#define FP_GAMMA 0
#define FP_RHO_ATM 1
#define FP_EX_LAPSE 2
#define FP_EX_RADIUS 3
#define FP_EX_CENTRE 4 // (3)
#define FP_ATM 7       // the atmosphere's treatment (ATM_LEN values, fluid.cu)
#define FP_STRONG (FP_ATM + ATM_LEN) // CellFluid::strong_sqrt_gamma
#define FP_LEN (FP_STRONG + 1)
#define NEAR_HORIZON 1.2 // fluid_cells.rs NEAR_HORIZON

// Where the values of a box of n cells (or points) per side are: all of them, or, with FLUID_BLOCKS (multi/star.rs), a brick of
// them. Then the host puts the brick's numbers after n where BRICK stands: the first index and the size of what is stored (s, m)
// and of what the block owns (l, p); and where PATCH stands, those of the patch of the parent's cells that it holds (q, r).
// Coordinates are the box's in both cases.
#ifndef FLUID_BLOCKS
#define BRICK
#define FC_STORED(n) ((long long)n * n * n)                   // how many
#define FC_SIDE(a, n) n                                  // owned along axis a
#define FC_OWN(i, j, k, n) (((long long)i * n + j) * n + k)   // the place of owned (i, j, k), counted from 0
#define FC_COORDS(p, n) {(int)(p / ((long long)n * n)), (int)((p / n) % n), (int)(p % n)}
#define FC_STRIDES(n) {(long long)n * n, (long long)n, 1}
#define FC_IN_BOX(p, n) (p)                              // the box's index of the one at place p
#define FC_OWNED(p) true
#define FC_RECOVERED(p) true                             // whether a recovery launch computes cell p
#define FC_OWN_FACE(c, ax) true                          // whether a rate of an owned cell needs the low face of cell c
#define FC_REACH(c, d) true                              // whether what lies d away along each axis is stored
#define FC_NEAR(c, d) true                               // whether cell c is owned or at most d cells from such a one
#define FC_FIRST(a) 0                                    // the first stored along axis a
#define FC_BOX(n) n                                      // the box as the argument of a function
#define PATCH
#define FC_IN_PARENT(x, n) (((long long)(x)[0] * n + (x)[1]) * n + (x)[2]) // the place of the parent's cell x
#else
#define FC_STORED(n) ((long long)mx * my * mz)
#define FC_SIDE(a, n) (a == 0 ? px : a == 1 ? py : pz)
#define FC_OWN(i, j, k, n) (((long long)(i + lx - sx) * my + j + ly - sy) * mz + k + lz - sz)
#define FC_COORDS(p, n) {(int)(p / ((long long)my * mz)) + sx, (int)((p / mz) % my) + sy, (int)(p % mz) + sz}
#define FC_STRIDES(n) {(long long)my * mz, (long long)mz, 1}
#define FC_IN_BOX(p, n) ((((p) / ((long long)my * mz) + sx) * n + ((p) / mz) % my + sy) * n + (p) % mz + sz)
#define FC_OWNED(p) fc_within((p) / ((long long)my * mz) + sx, ((p) / mz) % my + sy, (p) % mz + sz, 0, lx, ly, lz, px, py, pz)
#define FC_RECOVERED(p) true
#define FC_OWN_FACE(c, ax) fc_within(c[0], c[1], c[2], 0, lx, ly, lz, px + (ax == 0), py + (ax == 1), pz + (ax == 2))
#define FC_REACH(c, d) fc_within(c[0], c[1], c[2], d, sx, sy, sz, mx, my, mz)
#define FC_NEAR(c, d) fc_within(c[0], c[1], c[2], -(d), lx, ly, lz, px, py, pz)
#define FC_FIRST(a) ((a) == 0 ? sx : (a) == 1 ? sy : sz)
#define FC_BOX(n) n, sx, sy, sz, mx, my, mz, lx, ly, lz, px, py, pz
#define FC_IN_PARENT(x, n) (((long long)((x)[0] - qx) * ry + (x)[1] - qy) * rz + (x)[2] - qz)
// Whether (x, y, z) is in the brick from l of size p, at least d from its faces
__device__ __forceinline__ bool fc_within(long long x, long long y, long long z, int d, int lx, int ly, int lz, int px, int py, int pz) {
    return x >= lx + d && x + d < lx + px && y >= ly + d && y + d < ly + py && z >= lz + d && z + d < lz + pz;
}
#endif

// CellFluid::rho_atm_at: the floor at cell p (its centre as CellFluid::centre_of)
__device__ __forceinline__ double fc_atm_rho(long long p, int nc, double h, double ox, double oy, double oz, const double* fp) {
    const double* atm = fp + FP_ATM;
    if (atm[ATM_R0] <= 0.0) return fp[FP_RHO_ATM];
    int c[3] = {(int)(p / ((long long)nc * nc)), (int)((p / nc) % nc), (int)(p % nc)};
    double o[3] = {ox, oy, oz};
    double x[3];
    for (int a = 0; a < 3; a++) x[a] = o[a] + ((double)c[a] + 0.5 - 0.5 * (double)nc) * h;
    return fl_atm_rho(fp[FP_RHO_ATM], atm, x[0], x[1], x[2]);
}

// CellFluid::val_at's atmosphere temperature: y = ln T at cell p (a table; Atmosphere::lt_at at its centre)
__device__ __forceinline__ double fc_atm_lt(long long p, int nc, double h, double ox, double oy, double oz, const double* fp) {
    const double* atm = fp + FP_ATM;
    if (atm[ATM_TPOW] <= 0.0) return EOS_TAB[1];
    int c[3] = {(int)(p / ((long long)nc * nc)), (int)((p / nc) % nc), (int)(p % nc)};
    double o[3] = {ox, oy, oz};
    double x[3];
    for (int a = 0; a < 3; a++) x[a] = o[a] + ((double)c[a] + 0.5 - 0.5 * (double)nc) * h;
    return fl_atm_lt(atm, x[0], x[1], x[2]);
}

// CellFluid::metric_from, first half: the vertex quantities at every point of the box (Z4cGrid::adm_gauge_at
// everywhere; the derivatives of adm_with_derivatives and gauge_with_derivatives at points two or more from the
// edge, zero elsewhere).
extern "C" __global__ void fc_vertex(const double* __restrict__ zu, double* __restrict__ vert, BRICK int n, double h) {
    long long npts = FC_STORED(n);
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npts) return;
    int c[3] = FC_COORDS(p, n);
    int ix = c[0], iy = c[1], iz = c[2];
    double* v = vert + p * VSZ;
#define Z(f, off) zu[(long long)(f) * npts + p + (off)]
    double chi = Z(F_CHI, 0) < 1e-6 ? 1e-6 : Z(F_CHI, 0);  // z4c_grid::floored_chi (z4c::CHI_FLOOR)
    double ktr = Z(F_KHAT, 0) + 2.0 * Z(F_THETA, 0);
    for (int c = 0; c < 6; c++) v[VG + c] = Z(F_GT + c, 0) / chi;
    for (int c = 0; c < 6; c++) v[VK + c] = Z(F_AT + c, 0) / chi + v[VG + c] * ktr / 3.0;
    v[VAL] = Z(F_ALPHA, 0);
    for (int i = 0; i < 3; i++) v[VBE + i] = Z(F_BETA + i, 0);
    bool inner = ix >= 2 && ix + 2 < n && iy >= 2 && iy + 2 < n && iz >= 2 && iz + 2 < n;
    if (inner && FC_REACH(c, 2)) {
        long long st[3] = FC_STRIDES(n);
#define D1(f, a) ((-Z(f, 2 * st[a]) + 8.0 * Z(f, st[a]) - 8.0 * Z(f, -st[a]) + Z(f, -2 * st[a])) / (12.0 * h))
        for (int a = 0; a < 3; a++) {
            double dchi = D1(F_CHI, a);
            for (int c = 0; c < 6; c++) v[VDG + 6 * a + c] = D1(F_GT + c, a) / chi - Z(F_GT + c, 0) * dchi / (chi * chi);
        }
        for (int a = 0; a < 3; a++) v[VDA + a] = D1(F_ALPHA, a);
        for (int j = 0; j < 3; j++)
            for (int i = 0; i < 3; i++) v[VDB + 3 * j + i] = D1(F_BETA + i, j);
#undef D1
    } else if (!inner) {
        for (int k = VDA; k < VSZ; k++) v[k] = 0.0;
    }
#undef Z
}

// CellFluid::metric_from, second half: each cell's metric the mean of its eight corners (each quantity summed
// from +0.0 over the corners in the order d = 0..7, then times 0.125); γ^ij and √γ from the mean γ_ij.
extern "C" __global__ void fc_metric(const double* __restrict__ vert, double* __restrict__ met, BRICK int nc) {
    long long ncells = FC_STORED(nc);
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells) return;
    // a cell and its lowest corner have the same indices; the points stored are one more per axis than the cells
    const long long cells[3] = FC_STRIDES(nc);
    long long across = cells[1] + 1, plane = (cells[0] / cells[1] + 1) * across;
    long long at = p / cells[0] * plane + p / cells[1] % (cells[0] / cells[1]) * across + p % cells[1];
    double s[VSZ];
    for (int c = 0; c < VSZ; c++) s[c] = 0.0;
    for (int d = 0; d < 8; d++) {
        const double* v = vert + (at + (d >> 2) * plane + ((d >> 1) & 1) * across + (d & 1)) * VSZ;
        for (int c = 0; c < VSZ; c++) s[c] += v[c];
    }
    double e = 0.125;
    double* m = met + p * MSZ;
    for (int c = 0; c < MSZ; c++) m[c] = 0.0;
    for (int c = 0; c < 6; c++) m[MG + c] = e * s[VG + c];
    fl_inverse(m + MG, m + MGI);
    m[MSQ] = sqrt(fl_det(m + MG));
    for (int c = 0; c < 6; c++) m[MK + c] = e * s[VK + c];
    m[MAL] = e * s[VAL];
    for (int a = 0; a < 3; a++) m[MBE + a] = e * s[VBE + a];
    for (int a = 0; a < 3; a++) m[MDA + a] = e * s[VDA + a];
    for (int a = 0; a < 3; a++)
        for (int b = 0; b < 3; b++) m[MDB + 3 * a + b] = e * s[VDB + 3 * a + b];
    for (int a = 0; a < 3; a++)
        for (int c = 0; c < 6; c++) m[MDG + 6 * a + c] = e * s[VDG + 6 * a + c];
}

#ifdef FOURTH_ORDER
// solver::points_to_cells: the metric from the points to cells and faces, and the stress-energy back, by cubics. FC_MID and FC_EDGE are its
// weights MID and EDGE, written before this text from the Rust.

// points_to_cells::midway: the first of the four indices in lo..hi about the place midway between i and i + 1, and their weights
__device__ __forceinline__ bool fc_midway(int i, int lo, int hi, int* first, double* w) {
    const double mid[4] = FC_MID, edge[4] = FC_EDGE;
    if (i < lo || i + 1 >= hi || hi - lo < 4) return false;
    bool low = i == lo, high = !low && i + 2 >= hi;
    *first = low ? lo : high ? hi - 4 : i - 1;
    for (int k = 0; k < 4; k++) w[k] = low ? edge[k] : high ? edge[3 - k] : mid[k];
    return true;
}

// points_to_cells::is_metric
__device__ __forceinline__ bool fc_is_metric(double alpha, const double* g) {
    bool ok = alpha > 0.0 && alpha - alpha == 0.0 && g[0] > 0.0 && g[0] * g[3] - g[1] * g[1] > 0.0 && fl_det(g) > 0.0;
    for (int c = 0; c < 6; c++) ok = ok && g[c] - g[c] == 0.0;
    return ok;
}

// From one point to the next along each axis, and the place of the first of n[0] x n[1] x n[2] points from f on; -1 where not all are stored
__device__ __forceinline__ long long fc_points(const int* f, const int* n, long long* st, BRICK int nc) {
    const long long cells[3] = FC_STRIDES(nc);
    const long long m[3] = {FC_STORED(nc) / cells[0], cells[0] / cells[1], cells[1]};
    st[0] = (m[1] + 1) * (m[2] + 1);
    st[1] = m[2] + 1;
    st[2] = 1;
    long long at = 0;
    for (int a = 0; a < 3; a++) {
        long long i = f[a] - FC_FIRST(a);
        if (i < 0 || i + n[a] > m[a] + 1) return -1;
        at += i * st[a];
    }
    return at;
}

// Quantity v of 4 x 4 x 4 points: the sums over the first two axes from +0.0, then over the third (the order of points_to_cells::cells)
__device__ __forceinline__ double fc_cubic(const double* v, const long long* st, const double w[3][4]) {
    double s = 0.0;
    for (int c = 0; c < 4; c++) {
        double t = 0.0;
        for (int a = 0; a < 4; a++)
            for (int b = 0; b < 4; b++) t += w[0][a] * w[1][b] * v[(a * st[0] + b * st[1] + c * st[2]) * VSZ];
        s += w[2][c] * t;
    }
    return s;
}

// points_to_cells::cells, after fc_metric: the cells that have a cubic get its values, and its derivatives where those exist
extern "C" __global__ void fc_metric_fourth(const double* __restrict__ vert, double* __restrict__ met, BRICK int nc) {
    long long ncells = FC_STORED(nc);
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells) return;
    const int c[3] = FC_COORDS(p, nc);
    const int four[3] = {4, 4, 4};
    int f[3], n = nc + 1;
    double w[3][4];
    long long st[3];
    for (int a = 0; a < 3; a++)
        if (!fc_midway(c[a], 0, n, f + a, w[a])) return;
    long long at = fc_points(f, four, st, FC_BOX(nc));
    if (at < 0) return;
    const double* v = vert + at * VSZ;
    double alpha = fc_cubic(v + VAL, st, w), g[6];
    for (int k = 0; k < 6; k++) g[k] = fc_cubic(v + VG + k, st, w);
    if (!fc_is_metric(alpha, g)) return;
    double* m = met + p * MSZ;
    for (int k = 0; k < 6; k++) m[MG + k] = g[k];
    fl_inverse(g, m + MGI);
    m[MSQ] = sqrt(fl_det(g));
    for (int k = 0; k < 6; k++) m[MK + k] = fc_cubic(v + VK + k, st, w);
    m[MAL] = alpha;
    for (int a = 0; a < 3; a++) m[MBE + a] = fc_cubic(v + VBE + a, st, w);
    for (int a = 0; a < 3; a++)
        if (!fc_midway(c[a], 2, n - 2, f + a, w[a])) return;
    at = fc_points(f, four, st, FC_BOX(nc));
    if (at < 0) return;
    v = vert + at * VSZ;
    for (int a = 0; a < 3; a++) m[MDA + a] = fc_cubic(v + VDA + a, st, w);
    for (int k = 0; k < 9; k++) m[MDB + k] = fc_cubic(v + VDB + k, st, w);
    for (int k = 0; k < 18; k++) m[MDG + k] = fc_cubic(v + VDG + k, st, w);
}

// points_to_cells::face: the metric at the low face of cell c along ax from the points' metric vm; the mean of the two cells' (mb, mc)
// where that is no metric
__device__ __forceinline__ void fc_face_metric(const double* vm, const double* mb, const double* mc, const int* c, int ax, double* mf, BRICK int nc) {
    int a = ax == 0 ? 1 : 0, b = ax == 2 ? 1 : 2;
    int f[3], size[3] = {4, 4, 4};
    double wa[4], wb[4];
    long long st[3], at = -1;
    f[ax] = c[ax];
    size[ax] = 1;
    if (fc_midway(c[a], 0, nc + 1, f + a, wa) && fc_midway(c[b], 0, nc + 1, f + b, wb)) at = fc_points(f, size, st, FC_BOX(nc));
    if (at >= 0) {
        for (int k = 0; k < MSZ; k++) mf[k] = 0.0;
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++) {
                double w = wa[i] * wb[j];
                const double* v = vm + (at + i * st[a] + j * st[b]) * VMSZ;
                mf[MAL] += w * v[VMAL];
                for (int k = 0; k < 3; k++) mf[MBE + k] += w * v[VMBE + k];
                for (int k = 0; k < 6; k++) mf[MG + k] += w * v[VMG + k];
            }
        if (fc_is_metric(mf[MAL], mf + MG)) {
            fl_inverse(mf + MG, mf + MGI);
            mf[MSQ] = sqrt(fl_det(mf + MG));
            return;
        }
    }
    fl_mean(mb, mc, mf);
}

// points_to_cells::stress_to_points, after fc_stress_points: the points that have a cubic get it. No atmosphere (q, with the local floor)
// may be among the 64 cells
extern "C" __global__ void fc_stress_points_fourth(const double* __restrict__ cs, double* __restrict__ stress, const double* __restrict__ q, BRICK int nc,
                                                   double h, double ox, double oy, double oz, const double* __restrict__ fp) {
    const long long st[3] = FC_STRIDES(nc);
    const long long mc[3] = {FC_STORED(nc) / st[0], st[0] / st[1], st[1]};
    long long ny = mc[1] + 1, nz = mc[2] + 1, npts = (mc[0] + 1) * ny * nz;
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npts) return;
    const long long i[3] = {p / (ny * nz), (p / nz) % ny, p % nz};
    long long at = 0;
    for (int a = 0; a < 3; a++) {
        // (point i lies between the cells i - 1 and i; all four in the box, and stored)
        long long x = i[a] + FC_FIRST(a);
        if (x < 2 || x + 2 > nc || i[a] < 2 || i[a] + 2 > mc[a]) return;
        at += (i[a] - 2) * st[a];
    }
    for (int d = 0; d < 64; d++) {
        long long c = at + (d >> 4) * st[0] + ((d >> 2) & 3) * st[1] + (d & 3) * st[2];
        if (q[c * 5] <= fc_atm_rho(FC_IN_BOX(c, nc), nc, h, ox, oy, oz, fp)) return;
    }
    const double w[4] = FC_MID;
    double s[11];
    bool ok = true;
    for (int k = 0; k < 11; k++) {
        s[k] = 0.0;
        for (int c = 0; c < 4; c++) {
            double t = 0.0;
            for (int a = 0; a < 4; a++)
                for (int b = 0; b < 4; b++) t += w[a] * w[b] * cs[(at + a * st[0] + b * st[1] + c * st[2]) * 11 + k];
            s[k] += w[c] * t;
        }
        ok = ok && s[k] - s[k] == 0.0;
    }
    if (!ok || !(s[0] > 0.0)) return;
    for (int k = 0; k < 11; k++) stress[(long long)k * npts + p] = s[k];
}
#define FC_STRESS_REACH 2                                // the stress-energy at a point needs cells that far from the owned ones
#else
#define FC_STRESS_REACH 1
#endif

// CellFluid::recover_path: hydro-excision about the global excision centre (the cell's centre within the radius,
// the same operations as CellFluid::centre_of and inside_horizon), else to_prim. Returns 0, 1 for a failed
// recovery in the matter outside the excised region, 2 when the excision acted (q is the atmosphere), 3 for a
// failed recovery in a covered cell (cov != 0, CellFluid::covered; q is the atmosphere), 4 for one in the strong
// field near a horizon (CellFluid::strong_field; q is the atmosphere).
// p is the cell's index in its box, cov its own flag.
// *why: the path of the rest-mass budget (PATH_.., fluid.cu; CellFluid::recover_path). With a table (tab = 1) the
// recovery at Y_e = D Y_e / D clamped to the table (`dye` the cell's D Y_e), and *ye_out, *lt_out the cell's
// primitive Y_e and ln T (the atmosphere's where it became atmosphere).
__device__ __forceinline__ int fc_recover(long long p, int nc, double h, double ox, double oy, double oz, const double* fp,
                                          const double* m, const double* u, const double* guess, double* q, const int* cov, int* why, bool* capped,
                                          int tab, double dye, double* ye_out, double* lt_out) {
    *why = 0;
    *capped = false;
    double ye = 0.0;
    if (tab) ye = eos_clamp_ye(u[0] > 0.0 ? dye / u[0] : 0.0);
    double gamma = tab ? ye : fp[FP_GAMMA], rho_atm = fc_atm_rho(p, nc, h, ox, oy, oz, fp), radius = fp[FP_EX_RADIUS];
    double atm_ye = tab ? eos_atm_ye(rho_atm) : 0.0;
    double atm_lt = tab ? fc_atm_lt(p, nc, h, ox, oy, oz, fp) : 0.0;
    *ye_out = atm_ye;
    *lt_out = atm_lt;
    bool inside = false, near = false;
    if (radius > 0.0) {
        int c[3] = {(int)(p / ((long long)nc * nc)), (int)((p / nc) % nc), (int)(p % nc)};
        double o[3] = {ox, oy, oz};
        double d = -0.0;
        for (int a = 0; a < 3; a++) {
            double x = o[a] + ((double)c[a] + 0.5 - 0.5 * (double)nc) * h;
            double t = x - fp[FP_EX_CENTRE + a];
            d += t * t;
        }
        inside = d < radius * radius;
        double rn = NEAR_HORIZON * radius;
        near = d < rn * rn;
    }
    // a metric that is not finite is an error, never reset (CellFluid::recover_at)
    if (!(m[MSQ] - m[MSQ] == 0.0 && m[MAL] - m[MAL] == 0.0)) return 1;
    if (m[MAL] < fp[FP_EX_LAPSE] && inside) { *why = PATH_EXCISED; fl_atm_t(gamma, rho_atm, atm_lt, q); return 2; }
    *capped = fl_momentum_capped(rho_atm, fp + FP_ATM, m, u);
    if (fl_to_prim_why_t(gamma, rho_atm, atm_lt, fp + FP_ATM, m, u, guess, q, why) != 0) {
        if (inside) { *why = PATH_EXCISED; fl_atm_t(gamma, rho_atm, atm_lt, q); return 2; }
        if (*cov != 0) { *why = PATH_COVERED; fl_atm_t(gamma, rho_atm, atm_lt, q); return 3; }
        // CellFluid::strong_field
        if (fp[FP_EX_LAPSE] > 0.0 && (m[MSQ] > fp[FP_STRONG] || near)) { *why = PATH_STRONG; fl_atm_t(gamma, rho_atm, atm_lt, q); return 4; }
        return 1;
    }
    if (q[0] <= rho_atm && q[1] == 0.0 && q[2] == 0.0 && q[3] == 0.0) {
        *ye_out = atm_ye;
        *lt_out = atm_lt;
    } else {
        *ye_out = ye;
        // (keep_density, PATH_RESET with matter: the atmosphere's temperature, fl_kept_density; CellFluid::recover_path)
        *lt_out = tab ? (*why == PATH_RESET ? atm_lt : eos_tb_lt_recovered(u[0] / m[MSQ], u[4] / m[MSQ], q[0], q[4], ye)) : 0.0;
    }
    return 0;
}

// CellFluid::recover_all: q = the primitives of u at every cell, the old q as the guess; err[6] = the lowest
// failing cell of this launch (fl_note_failure; fc_fold_failure moves it to err[0]), err[1] = 1 once the excision has acted (CellFluid::excised), err[2] counts the covered cells
// reset to the atmosphere (CellFluid::covered_resets), err[3] the strong-field ones (CellFluid::strong_resets); cov the box's covered cells (CellFluid::covered)
// (with a table, tab = 1: the cells' D Y_e `dye` and their primitive Y_e `ye` and ln T `lt`; otherwise none is read)
extern "C" __global__ void fc_to_prim(const double* __restrict__ u, double* __restrict__ q, const double* __restrict__ met, BRICK int nc,
                                      double h, double ox, double oy, double oz, const double* __restrict__ fp, int* err,
                                      const int* __restrict__ cov, const double* __restrict__ dye, double* __restrict__ ye, double* __restrict__ lt, int tab) {
    long long ncells = FC_STORED(nc);
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells || !FC_RECOVERED(p)) return;
    double guess[5], out[5], y = 0.0, t = 0.0;
    for (int k = 0; k < 5; k++) guess[k] = q[p * 5 + k];
    int why;
    bool capped;
    int r = fc_recover(FC_IN_BOX(p, nc), nc, h, ox, oy, oz, fp, met + p * MSZ, u + p * 5, guess, out, cov + p, &why, &capped, tab, tab ? dye[p] : 0.0, &y, &t);
    if (r == 1) {
        if (FC_OWNED(p)) fl_note_failure(err + 6, FC_IN_BOX(p, nc));
        return;
    }
    if (r == 2 && FC_OWNED(p)) err[1] = 1;
    if (r == 3 && FC_OWNED(p)) atomicAdd(err + 2, 1);
    if (r == 4 && FC_OWNED(p)) atomicAdd(err + 3, 1);
    for (int k = 0; k < 5; k++) q[p * 5 + k] = out[k];
    if (tab) {
        ye[p] = y;
        lt[p] = t;
    }
}

// After each recovery launch (fc_to_prim, fc_update_prim), one thread: its lowest failing cell (err[6]) becomes the
// step's (err[0]) unless an earlier launch already failed, so err[0] names the lowest failing cell of the first
// launch that failed (the processor stops at that recovery), as the sequential scan meets it, whatever order the
// threads ran in
extern "C" __global__ void fc_fold_failure(int* err) {
    if (blockIdx.x * blockDim.x + threadIdx.x != 0) return;
    if (err[0] == 0) err[0] = err[6];
    err[6] = 0;
}

// whether a path gives the atmosphere (fluid_budget::Path::resets)
__device__ __forceinline__ bool fc_resets(int why) { return why != 0 && why != PATH_COLD && why != PATH_COLD_COLLAPSED; }

// CellFluid::update_primitives: q from u at every cell; atmosphere cells made consistent; per cell the path of the
// rest-mass budget (code, counted as there: a reset when it changed the cell) and the change of D (dm)
extern "C" __global__ void fc_update_prim(double* __restrict__ u, double* __restrict__ q, const double* __restrict__ met, BRICK int nc,
                                          double h, double ox, double oy, double oz, const double* __restrict__ fp, int* err,
                                          const int* __restrict__ cov, int* __restrict__ code, double* __restrict__ dm,
                                          double* __restrict__ dye, double* __restrict__ ye, double* __restrict__ lt, int tab) {
    long long ncells = FC_STORED(nc);
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells || !FC_RECOVERED(p)) return;
    const double* m = met + p * MSZ;
    double guess[5], out[7], y = 0.0, t = 0.0;
    for (int k = 0; k < 5; k++) guess[k] = q[p * 5 + k];
    code[p] = 0;
    dm[p] = 0.0;
    int why;
    bool capped;
    int r = fc_recover(FC_IN_BOX(p, nc), nc, h, ox, oy, oz, fp, m, u + p * 5, guess, out, cov + p, &why, &capped, tab, tab ? dye[p] : 0.0, &y, &t);
    if (r == 1) {
        if (FC_OWNED(p)) fl_note_failure(err + 6, FC_IN_BOX(p, nc));
        return;
    }
    if (r == 2 && FC_OWNED(p)) err[1] = 1;
    if (r == 3 && FC_OWNED(p)) atomicAdd(err + 2, 1);
    if (r == 4 && FC_OWNED(p)) atomicAdd(err + 3, 1);
    for (int k = 0; k < 5; k++) q[p * 5 + k] = out[k];
    if (tab) {
        ye[p] = y;
        lt[p] = t;
        out[5] = y;
        out[6] = t;
    }
    if (out[0] <= fc_atm_rho(FC_IN_BOX(p, nc), nc, h, ox, oy, oz, fp) && out[1] == 0.0 && out[2] == 0.0 && out[3] == 0.0) {
        double old[5], nu[5];
        for (int k = 0; k < 5; k++) old[k] = u[p * 5 + k];
        fl_to_cons(fp[FP_GAMMA], m, out, nu);
        if (tab) dye[p] = nu[0] * y;
        bool changed = false;
        for (int k = 0; k < 5; k++) {
            changed = changed || nu[k] != old[k];
            u[p * 5 + k] = nu[k];
        }
        dm[p] = nu[0] - old[0];
        if (fc_resets(why)) why = changed ? why : 0;
        else if (changed) why = PATH_FLOOR;
    } else if (why == PATH_RESET) {
        // failed_recovery = "keep_density" (fl_to_prim_why): S and τ from the corrected primitives, D exactly as it
        // was (dm 0), counted under reset_below (fluid3d::keep_density_projection)
        double c[5];
        fl_to_cons(fp[FP_GAMMA], m, out, c);
        for (int k = 1; k < 5; k++) u[p * 5 + k] = c[k];
    } else if (fc_resets(why)) {
        why = 0;
    }
    code[p] = why | (capped ? CAPPED : 0);
}

// The rest-mass budget's rows (fluid_budget::reduce_box): thread t = (P·nc + i)·nc + j (i, j of the owned cells) sums over k the cells with
// code P + 1 (Path::matches), counted where comp (or for covered cells everywhere), their dm where comp; rows[2t] the rest mass,
// rows[2t + 1] the count, each from +0.0 with the cells skipped
extern "C" __global__ void fc_budget_rows(const int* __restrict__ code, const double* __restrict__ dm, const int* __restrict__ comp, double* __restrict__ rows, BRICK int nc) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    const int ni = FC_SIDE(0, nc), nj = FC_SIDE(1, nc), nk = FC_SIDE(2, nc);
    if (t >= (long long)PATHS * ni * nj) return;
    int path = t / ((long long)ni * nj) + 1, i = (t / nj) % ni, j = t % nj;
    double rm = 0.0, rc = 0.0;
    for (int k = 0; k < nk; k++) {
        long long p = FC_OWN(i, j, k, nc);
        // fluid_budget::Path::matches: the cap by its bit, the other paths by the low bits
        if (path == PATH_MCAP ? (code[p] & CAPPED) == 0 : (code[p] & (CAPPED - 1)) != path) continue;
        bool c = comp[p] != 0;
        if (c || path == PATH_COVERED) rc += 1.0;
        if (c && path != PATH_MCAP) rm += dm[p];
    }
    rows[2 * t] = rm;
    rows[2 * t + 1] = rc;
}

// ... and the planes: thread t = P·nc + i sums the rows over j (from +0.0)
extern "C" __global__ void fc_budget_planes(const double* __restrict__ rows, double* __restrict__ planes, int nc) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= (long long)PATHS * nc) return;
    double pm = 0.0, pc = 0.0;
    for (int j = 0; j < nc; j++) {
        pm += rows[2 * (t * nc + j)];
        pc += rows[2 * (t * nc + j) + 1];
    }
    planes[2 * t] = pm;
    planes[2 * t + 1] = pc;
}

// The rows of the outflow through the faces of the active region (fluid_budget::boundary_rows): thread
// t = (a·2 + side)·m + i sums over j the rest-mass flux through the face (from +0.0)
extern "C" __global__ void fc_boundary_rows(const double* __restrict__ faces, double* __restrict__ rows, int nc, int ghost) {
    int m = nc - 2 * ghost;
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= 6LL * m) return;
    int a = t / (2LL * m), side = (t / m) % 2, i = t % m;
    int b = (a + 1) % 3, d = (a + 2) % 3;
    long long ncells = (long long)nc * nc * nc;
    double s = 0.0;
    for (int j = 0; j < m; j++) {
        int c[3];
        c[a] = side == 0 ? ghost : nc - ghost;
        c[b] = ghost + i;
        c[d] = ghost + j;
        s += faces[((long long)a * ncells + ((long long)c[0] * nc + c[1]) * nc + c[2]) * 5];
    }
    rows[t] = s;
}

// CellFluid::face_flux for every face of the active cells (CellFluid::rhs's `faces`): thread t = axis·ncells + p
// computes the flux through the low face of cell p along the axis (the scheme's reconstruction from cells p − 3e ..
// p + 2e, MC p − 2e .. p + e; the metric at the face, between the two cells or by fc_face_metric; its Riemann solver and positivity limiter:
// fl_face_flux), zero for the other faces; `ghost` the box's ghost layers, λ = Δt/h
// A zeroed flux (not finite) is counted in err[4], and err[5] keeps the largest 3·nc³ − t (the lowest face
// index t in the box)
// (with a table, tab = 1: also the flux of D Y_e into faces_ye, [axis][cell], from the cells' Y_e `ye`)
extern "C" __global__ void fc_faces(const double* __restrict__ u, const double* __restrict__ q, const double* __restrict__ met, double* __restrict__ faces,
                                    BRICK int nc, double gamma, int ghost, int rec, int riemann, int pp, double lambda, int* err,
                                    const double* __restrict__ ye, const double* __restrict__ lt, double* __restrict__ faces_ye, int tab) { // FOURTH_ORDER: and vm
    long long ncells = FC_STORED(nc);
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= 3 * ncells) return;
    int ax = t / ncells;
    long long p = t % ncells;
    int c[3] = FC_COORDS(p, nc);
    int lo = ghost, hi = nc - ghost;
    bool ok = true;
    for (int a = 0; a < 3; a++) ok = ok && (a == ax ? (c[a] >= lo && c[a] <= hi) : (c[a] >= lo && c[a] < hi));
    double* out = faces + t * 5;
    if (!ok) {
        for (int v = 0; v < 5; v++) out[v] = 0.0;
        if (tab) faces_ye[t] = 0.0;
        return;
    }
    if (!FC_OWN_FACE(c, ax)) return;
    long long st[3] = FC_STRIDES(nc);
    long long idx[6];
    for (int kk = 0; kk < 6; kk++) {
        int k = rec == REC_MC ? (kk < 1 ? 1 : (kk > 4 ? 4 : kk)) : kk;
        idx[kk] = p + (long long)(k - 3) * st[ax];
    }
    const double* s[6];
    for (int kk = 0; kk < 6; kk++) s[kk] = q + idx[kk] * 5;
    double ys[6], ts[6];
    for (int kk = 0; kk < 6; kk++) {
        ys[kk] = tab ? ye[idx[kk]] : 0.0;
        ts[kk] = tab ? lt[idx[kk]] : 0.0;
    }
    double fy = 0.0;
    double mf[MSZ];
#ifdef FOURTH_ORDER
    fc_face_metric(vm, met + idx[2] * MSZ, met + idx[3] * MSZ, c, ax, mf, FC_BOX(nc));
#else
    fl_mean(met + idx[2] * MSZ, met + idx[3] * MSZ, mf);
#endif
    if (fl_face_flux(gamma, rec, riemann, pp, mf, s, tab ? ys : 0, tab ? ts : 0, u + idx[2] * 5, u + idx[3] * 5, ax, lambda, out, &fy) && FC_OWNED(p)) {
        atomicAdd(err + 4, 1);
        atomicMax(err + 5, (int)((long long)(3 - ax) * nc * nc * nc - FC_IN_BOX(p, nc)));
    }
    if (tab) faces_ye[t] = fy;
}

// CellFluid::rhs after the faces: d u/dt on the active cells (the flux differences, then the sources), zero on
// the ghost cells
// (with a table, tab = 1: also d(D Y_e)/dt into kye from faces_ye, no source; the sources at the cell's Y_e)
extern "C" __global__ void fc_rhs(const double* __restrict__ u, const double* __restrict__ q, const double* __restrict__ met,
                                  const double* __restrict__ faces, double* __restrict__ k, BRICK int nc, double h, double gamma, int ghost,
                                  const double* __restrict__ ye, const double* __restrict__ lt, const double* __restrict__ faces_ye, double* __restrict__ kye, int tab) {
    long long ncells = FC_STORED(nc);
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells || !FC_OWNED(p)) return;
    int c[3] = FC_COORDS(p, nc);
    int lo = ghost, hi = nc - ghost;
    double o[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
    double oy = 0.0;
    if (c[0] >= lo && c[0] < hi && c[1] >= lo && c[1] < hi && c[2] >= lo && c[2] < hi) {
        long long st[3] = FC_STRIDES(nc);
        for (int ax = 0; ax < 3; ax++) {
            const double* f0 = faces + ((long long)ax * ncells + p) * 5;
            const double* f1 = faces + ((long long)ax * ncells + p + st[ax]) * 5;
            for (int v = 0; v < 5; v++) o[v] -= (f1[v] - f0[v]) / h;
            if (tab) oy -= (faces_ye[(long long)ax * ncells + p + st[ax]] - faces_ye[(long long)ax * ncells + p]) / h;
        }
        double s[5], qq[7];
        for (int v = 0; v < 5; v++) qq[v] = q[p * 5 + v];
        qq[5] = tab ? ye[p] : 0.0;
        qq[6] = tab ? lt[p] : 0.0;
        fl_source(gamma, met + p * MSZ, qq, u + p * 5, s);
        for (int v = 0; v < 5; v++) o[v] += s[v];
    }
    for (int v = 0; v < 5; v++) k[p * 5 + v] = o[v];
    if (tab) kye[p] = oy;
}

// fluid_tree's `accumulate`: acc += c·f (a flux register and a stage's face fluxes)
extern "C" __global__ void fc_acc(double* __restrict__ acc, const double* __restrict__ f, double c, long long len) {
    long long i = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= len) return;
    acc[i] += c * f[i];
}

// CellFluid::stress_energy_points, first half: ρ, S_i, S_ij, S at every cell (11 per cell)
extern "C" __global__ void fc_stress_cells(const double* __restrict__ q, const double* __restrict__ met, double* __restrict__ cs, BRICK int nc, double gamma,
                                           const double* __restrict__ ye, const double* __restrict__ lt, int tab) {
    long long ncells = FC_STORED(nc);
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells) return;
    const double* m = met + p * MSZ;
    const double* qq = q + p * 5;
    double v[3] = {qq[1], qq[2], qq[3]};
    double vl[3];
    fl_lower(m + MG, v, vl);
    double v2 = -0.0;
    for (int i = 0; i < 3; i++) v2 += v[i] * vl[i];
    double hh = tab ? eos_h_t(qq[0], qq[4], ye[p], lt[p]) : eos_enthalpy(gamma, qq[0], qq[4]);
    double e = qq[0] * hh / (1.0 - v2);
    const int ci[6] = {0, 0, 0, 1, 1, 2}, cj[6] = {0, 1, 2, 1, 2, 2};
    double* o = cs + p * 11;
    o[0] = e - qq[4];
    for (int i = 0; i < 3; i++) o[1 + i] = e * vl[i];
    for (int c = 0; c < 6; c++) o[4 + c] = e * vl[ci[c]] * vl[cj[c]] + qq[4] * m[MG + c];
    o[10] = e * v2 + 3.0 * qq[4];
}

// CellFluid::stress_energy_points, second half: at every point the mean of its eight neighbouring cells (the
// nearest inside the box on its faces), one quantity after another
extern "C" __global__ void fc_stress_points(const double* __restrict__ cs, double* __restrict__ stress, BRICK int nc) {
    const long long cells[3] = FC_STRIDES(nc);
    // the cells stored per axis; the points are one more (in a brick the outermost ones lack a cell: no rate reads them)
    const long long mc[3] = {FC_STORED(nc) / cells[0], cells[0] / cells[1], cells[1]};
    long long ny = mc[1] + 1, nz = mc[2] + 1, npts = (mc[0] + 1) * ny * nz;
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npts) return;
    int ix = p / (ny * nz), iy = (p / nz) % ny, iz = p % nz;
    // (i + d).saturating_sub(1).min(nc − 1)
#define CL(i, d, a) ((i) + (d) < 1 ? 0 : ((i) + (d) - 1 > mc[a] - 1 ? mc[a] - 1 : (i) + (d) - 1))
    double s[11];
    for (int k = 0; k < 11; k++) s[k] = 0.0;
    for (int d = 0; d < 8; d++) {
        const double* c = cs + (CL(ix, d >> 2, 0) * cells[0] + CL(iy, (d >> 1) & 1, 1) * cells[1] + CL(iz, d & 1, 2)) * 11;
        for (int k = 0; k < 11; k++) s[k] += c[k];
    }
#undef CL
    for (int k = 0; k < 11; k++) stress[(long long)k * npts + p] = 0.125 * s[k];
}

// Whether one of the eight children of cell c's parent cell has `bit` in `code` (solver::prolong_fallback's groups); p: the place
// of c, st: from a cell to the next along each axis
__device__ __forceinline__ bool fc_group_has(const int* code, long long p, const int* c, const long long* st, int bit) {
    long long first = p - c[0] % 2 * st[0] - c[1] % 2 * st[1] - c[2] % 2 * st[2];
    for (int d = 0; d < 8; d++) {
        if ((code[first + (d >> 2) * st[0] + ((d >> 1) & 1) * st[1] + (d & 1) * st[2]] & bit) != 0) return true;
    }
    return false;
}

// The ghost cell c of this thread and its place; −1 without one. The whole box: one thread per ghost cell (band.cu)
#ifndef FLUID_BLOCKS
#define FC_NEW_CODE(code, bit)                           // `code` is zero before bit 1
__device__ __forceinline__ long long fc_ghost_cell(int nc, int ghost, int* c) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= band_count(nc, nc, nc, ghost)) return -1;
    band_point(t, nc, nc, nc, ghost, c);
    return ((long long)c[0] * nc + c[1]) * nc + c[2];
}
#else // a block: one thread per stored cell
#define FC_NEW_CODE(code, bit) { long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x; if (bit == 1 && t < FC_STORED(nc)) code[t] = 0; }
__device__ __forceinline__ long long fc_ghost_cell(BRICK int nc, int ghost, int* c) {
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= FC_STORED(nc) || !FC_OWNED(p)) return -1;
    const int at[3] = FC_COORDS(p, nc);
    bool active = true;
    for (int a = 0; a < 3; a++) {
        c[a] = at[a];
        active = active && at[a] >= ghost && at[a] < nc - ghost;
    }
    return active ? -1 : p;
}
#endif

// Whether ghost cell c, at place p, is to be tried for `bit` (1: every ghost cell; 2: the ghost cells of the parent cells
// that fell back to minmod; 4: those that took the parent's value)
__device__ __forceinline__ bool fc_try_ghost(const int* code, long long p, const int* c, const long long* st, int bit) {
    return bit == 1 || fc_group_has(code, p, c, st, bit >> 1);
}

// solver::prolong_fallback, first half: sets `bit` in code[p] for a ghost cell that has no primitives without a repair
// (CellFluid::val_for, Valencia::recovers; the pressure's first guess the cell's)
extern "C" __global__ void fc_ghost_check(const double* __restrict__ u, const double* __restrict__ q, const double* __restrict__ met, BRICK int nc,
                                          double h, double ox, double oy, double oz, const double* __restrict__ fp, int ghost,
                                          const double* __restrict__ dye, int tab, int* code, int bit) {
    FC_NEW_CODE(code, bit)
    int c[3];
    long long p = fc_ghost_cell(FC_BOX(nc), ghost, c);
    if (p < 0) return;
    const long long st[3] = FC_STRIDES(nc);
    if (!fc_try_ghost(code, p, c, st, bit)) return;
    const double* up = u + p * 5;
    double gamma = tab ? eos_clamp_ye(up[0] > 0.0 ? dye[p] / up[0] : 0.0) : fp[FP_GAMMA];
    if (!fl_recovers(gamma, fc_atm_rho(FC_IN_BOX(p, nc), nc, h, ox, oy, oz, fp), fp + FP_ATM, met + p * MSZ, up, q[p * 5 + 4])) code[p] |= bit;
}

// FluidTree::fill_ghosts: every ghost cell of a refined box from its parent's cells at the time weights
// (w_old, w_new), by the limited linear prolongation of fluid_cells::prolong (the parent cell's value plus ±¼ of a
// limited slope along each axis): mode 0 the minmod slopes (Prolongation::Minmod, the releases before 0.10), mode 1
// the MC slopes scaled by one factor α so that no child leaves the range of the parent cell and its 26 neighbours
// (Prolongation::Mc; AMReX's mf_cell_cons_lin_interp_mcslope), the operations of fluid_cells::prolong_one in its
// order. The parent cell of child cell c is off + c/2 per axis. nv values per cell: 5 (u), 1 (D Y_e:
// fluid_cells::prolong_scalar, the same operations on one component), 6 (the optical depths of the neutrino
// leakage, with w_old = 1, w_new = 0: the parent's values as they are) or 15 (the M1 radiation; at most 15).
// bit 0: every ghost cell. Else the fall-back of solver::prolong_fallback: only the ghost cells of a parent cell one of
// whose children has `bit` in `code` (fc_ghost_check, mh_ghost_check); mode 2 gives the parent's value.
extern "C" __global__ void fc_ghosts(double* __restrict__ u, BRICK int nc, const double* __restrict__ u_old, const double* __restrict__ u_new,
                                     PATCH int pnc, int offx, int offy, int offz, double w_old, double w_new, int ghost, int nv, int mode, const int* __restrict__ code, int bit) {
    int c[3];
    long long p = fc_ghost_cell(FC_BOX(nc), ghost, c);
    if (p < 0) return;
    const long long st[3] = FC_STRIDES(nc);
    if (bit != 0 && !fc_group_has(code, p, c, st, bit)) return;
    int off[3] = {offx, offy, offz};
    int pc[3];
    for (int a = 0; a < 3; a++) pc[a] = off[a] + c[a] / 2;
#define PIDX(x) (FC_IN_PARENT(x, pnc) * nv)
#define PAT(x, v) (w_old * u_old[PIDX(x) + (v)] + w_new * u_new[PIDX(x) + (v)])
    double out[15];
    for (int v = 0; v < nv; v++) {
        double cv = PAT(pc, v);
        if (mode == 2) {
            out[v] = cv;
            continue;
        }
        double d[3];
        for (int a = 0; a < 3; a++) {
            int lo[3] = {pc[0], pc[1], pc[2]}, hi[3] = {pc[0], pc[1], pc[2]};
            lo[a] -= 1;
            hi[a] += 1;
            double l = PAT(lo, v), r = PAT(hi, v);
            if (mode == 0) {
                double x = cv - l, y = r - cv;
                d[a] = x * y <= 0.0 ? 0.0 : (fabs(x) < fabs(y) ? x : y);
            } else {
                double df = 2.0 * (r - cv), db = 2.0 * (cv - l), dc = 0.5 * (r - l);
                if (df * db <= 0.0) {
                    d[a] = 0.0;
                } else {
                    double m = fmin(fmin(fabs(df), fabs(db)), fabs(dc));
                    d[a] = dc < 0.0 ? -m : m;
                }
            }
        }
        if (mode != 0) {
            double dumax = 0.25 * (fabs(d[0]) + fabs(d[1]) + fabs(d[2]));
            if (dumax > 0.0) {
                double umin = cv, umax = cv;
                for (int i = 0; i < 3; i++)
                    for (int j = 0; j < 3; j++)
                        for (int k = 0; k < 3; k++) {
                            int q[3] = {pc[0] + i - 1, pc[1] + j - 1, pc[2] + k - 1};
                            double x = PAT(q, v);
                            umin = fmin(umin, x);
                            umax = fmax(umax, x);
                        }
                double alpha = 1.0;
                if (cv + dumax > umax) alpha = fmin(alpha, (umax - cv) / dumax);
                if (cv - dumax < umin) alpha = fmin(alpha, (cv - umin) / dumax);
                for (int a = 0; a < 3; a++) d[a] *= alpha;
            }
        }
        double o = cv;
        for (int a = 0; a < 3; a++) o += c[a] % 2 == 1 ? 0.25 * d[a] : -0.25 * d[a];
        out[v] = o;
    }
#undef PAT
#undef PIDX
    for (int v = 0; v < nv; v++) u[p * nv + v] = out[v];
}

// FluidTree::restrict: the m³ parent cells under a child's active cells (parent index off + g/2 + i per axis, g the
// child's ghost layers) take the mean of their eight children (summed from +0.0 in the order d = 0..7, times 0.125)
// (nv values per cell: 5, 1 for D Y_e, 6 for the optical depths, 15 and 3 for the M1 radiation and χ; at most 15)
extern "C" __global__ void fc_restrict(double* __restrict__ pu, const double* __restrict__ cu, int pnc, int cnc, int offx, int offy, int offz, int m, int ghost, int nv) {
    long long cnt = (long long)m * m * m;
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= cnt) return;
    int i = t / ((long long)m * m), j = (t / m) % m, k = t % m;
    double s[15];
    for (int v = 0; v < 15; v++) s[v] = 0.0;
    for (int d = 0; d < 8; d++) {
        long long q = ((long long)(ghost + 2 * i + (d >> 2)) * cnc + ghost + 2 * j + ((d >> 1) & 1)) * cnc + ghost + 2 * k + (d & 1);
        for (int v = 0; v < nv; v++) s[v] += cu[q * nv + v];
    }
    int b = ghost / 2;
    long long pi = ((long long)(offx + b + i) * pnc + offy + b + j) * pnc + offz + b + k;
    for (int v = 0; v < nv; v++) pu[pi * nv + v] = 0.125 * s[v];
}

// FluidTree::reflux_into_parent (off: the parent cell of the child's cell 0, g/2 parent cells under its ghosts): the parent cell outside each coarse face of the child's active region is
// corrected by sign·(Φ_coarse − ¼ Σ Φ_fine)/H (the four fine faces summed from +0.0 in the order (0,0), (0,1),
// (1,0), (1,1)). Thread t = ((a·2 + side)·m + i)·m + j; every thread corrects a different parent cell.
// (nv values per cell: 5, 1 for D Y_e with its registers, 15 for the M1 radiation; at most 15)
extern "C" __global__ void fc_reflux(double* __restrict__ pu, const double* __restrict__ coarse, const double* __restrict__ fine,
                                     int pnc, int cnc, int offx, int offy, int offz, int m, double hp, int ghost, int nv) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= 6LL * m * m) return;
    int a = t / (2LL * m * m), side = (t / ((long long)m * m)) % 2, i = (t / m) % m, j = t % m;
    int b = (a + 1) % 3, d = (a + 2) % 3;
    int off[3] = {offx, offy, offz};
    long long pncells = (long long)pnc * pnc * pnc, cncells = (long long)cnc * cnc * cnc;
    int gb = ghost / 2; // parent cells under the ghost layers
    int pa_face = side == 0 ? off[a] + gb : off[a] + gb + m;
    int pa_out = side == 0 ? off[a] + gb - 1 : off[a] + gb + m;
    int fa = side == 0 ? ghost : cnc - ghost;
    int pc[3];
    pc[a] = pa_face;
    pc[b] = off[b] + gb + i;
    pc[d] = off[d] + gb + j;
    const double* phi_c = coarse + ((long long)a * pncells + ((long long)pc[0] * pnc + pc[1]) * pnc + pc[2]) * nv;
    double s[15];
    for (int v = 0; v < 15; v++) s[v] = 0.0;
    for (int e = 0; e < 4; e++) {
        int fc[3];
        fc[a] = fa;
        fc[b] = ghost + 2 * i + (e >> 1);
        fc[d] = ghost + 2 * j + (e & 1);
        const double* f = fine + ((long long)a * cncells + ((long long)fc[0] * cnc + fc[1]) * cnc + fc[2]) * nv;
        for (int v = 0; v < nv; v++) s[v] += f[v];
    }
    pc[a] = pa_out;
    long long q = ((long long)pc[0] * pnc + pc[1]) * pnc + pc[2];
    double sign = side == 0 ? 1.0 : -1.0;
    for (int v = 0; v < nv; v++) pu[q * nv + v] += sign * (phi_c[v] - 0.25 * s[v]) / hp;
}

// D and ρ of every cell (u[·][0], q[·][0]), for the stars' centres of rest mass summed on the processor
extern "C" __global__ void fc_density(const double* __restrict__ u, const double* __restrict__ q, double* __restrict__ out, long long ncells) {
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells) return;
    out[2 * p] = u[5 * p];
    out[2 * p + 1] = q[5 * p];
}
