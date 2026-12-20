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
#define FP_GAMMA 0
#define FP_RHO_ATM 1
#define FP_EX_LAPSE 2
#define FP_EX_RADIUS 3
#define FP_EX_CENTRE 4 // (3)
#define FP_ATM 7       // the atmosphere's treatment (ATM_LEN values, fluid.cu)
#define FP_STRONG (FP_ATM + ATM_LEN) // CellFluid::strong_sqrt_gamma
#define FP_LEN (FP_STRONG + 1)
#define NEAR_HORIZON 1.2 // fluid_cells.rs NEAR_HORIZON

// CellFluid::rho_atm_at: the floor at cell p (its centre as CellFluid::centre_of)
__device__ __forceinline__ double fc_atm_rho(long p, int nc, double h, double ox, double oy, double oz, const double* fp) {
    const double* atm = fp + FP_ATM;
    if (atm[ATM_R0] <= 0.0) return fp[FP_RHO_ATM];
    int c[3] = {(int)(p / ((long)nc * nc)), (int)((p / nc) % nc), (int)(p % nc)};
    double o[3] = {ox, oy, oz};
    double x[3];
    for (int a = 0; a < 3; a++) x[a] = o[a] + ((double)c[a] + 0.5 - 0.5 * (double)nc) * h;
    return fl_atm_rho(fp[FP_RHO_ATM], atm, x[0], x[1], x[2]);
}

// CellFluid::val_at's atmosphere temperature: y = ln T at cell p (a table; Atmosphere::lt_at at its centre)
__device__ __forceinline__ double fc_atm_lt(long p, int nc, double h, double ox, double oy, double oz, const double* fp) {
    const double* atm = fp + FP_ATM;
    if (atm[ATM_TPOW] <= 0.0) return EOS_TAB[1];
    int c[3] = {(int)(p / ((long)nc * nc)), (int)((p / nc) % nc), (int)(p % nc)};
    double o[3] = {ox, oy, oz};
    double x[3];
    for (int a = 0; a < 3; a++) x[a] = o[a] + ((double)c[a] + 0.5 - 0.5 * (double)nc) * h;
    return fl_atm_lt(atm, x[0], x[1], x[2]);
}

// CellFluid::metric_from, first half: the vertex quantities at every point of the box (Z4cGrid::adm_gauge_at
// everywhere; the derivatives of adm_with_derivatives and gauge_with_derivatives at points two or more from the
// edge, zero elsewhere).
extern "C" __global__ void fc_vertex(const double* __restrict__ zu, double* __restrict__ vert, int n, double h) {
    long npts = (long)n * n * n;
    long p = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npts) return;
    int iz = p % n, iy = (p / n) % n, ix = p / ((long)n * n);
    double* v = vert + p * VSZ;
#define Z(f, off) zu[(long)(f) * npts + p + (off)]
    double chi = Z(F_CHI, 0) < 1e-6 ? 1e-6 : Z(F_CHI, 0);  // z4c_grid::floored_chi (z4c::CHI_FLOOR)
    double ktr = Z(F_KHAT, 0) + 2.0 * Z(F_THETA, 0);
    for (int c = 0; c < 6; c++) v[VG + c] = Z(F_GT + c, 0) / chi;
    for (int c = 0; c < 6; c++) v[VK + c] = Z(F_AT + c, 0) / chi + v[VG + c] * ktr / 3.0;
    v[VAL] = Z(F_ALPHA, 0);
    for (int i = 0; i < 3; i++) v[VBE + i] = Z(F_BETA + i, 0);
    bool inner = ix >= 2 && ix + 2 < n && iy >= 2 && iy + 2 < n && iz >= 2 && iz + 2 < n;
    if (inner) {
        long st[3] = {(long)n * n, (long)n, 1};
#define D1(f, a) ((-Z(f, 2 * st[a]) + 8.0 * Z(f, st[a]) - 8.0 * Z(f, -st[a]) + Z(f, -2 * st[a])) / (12.0 * h))
        for (int a = 0; a < 3; a++) {
            double dchi = D1(F_CHI, a);
            for (int c = 0; c < 6; c++) v[VDG + 6 * a + c] = D1(F_GT + c, a) / chi - Z(F_GT + c, 0) * dchi / (chi * chi);
        }
        for (int a = 0; a < 3; a++) v[VDA + a] = D1(F_ALPHA, a);
        for (int j = 0; j < 3; j++)
            for (int i = 0; i < 3; i++) v[VDB + 3 * j + i] = D1(F_BETA + i, j);
#undef D1
    } else {
        for (int k = VDA; k < VSZ; k++) v[k] = 0.0;
    }
#undef Z
}

// CellFluid::metric_from, second half: each cell's metric the mean of its eight corners (each quantity summed
// from +0.0 over the corners in the order d = 0..7, then times 0.125); γ^ij and √γ from the mean γ_ij.
extern "C" __global__ void fc_metric(const double* __restrict__ vert, double* __restrict__ met, int nc) {
    long ncells = (long)nc * nc * nc;
    long p = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells) return;
    int n = nc + 1;
    int i = p / ((long)nc * nc), j = (p / nc) % nc, k = p % nc;
    double s[VSZ];
    for (int c = 0; c < VSZ; c++) s[c] = 0.0;
    for (int d = 0; d < 8; d++) {
        const double* v = vert + (((long)(i + (d >> 2)) * n + j + ((d >> 1) & 1)) * n + k + (d & 1)) * VSZ;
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

// CellFluid::recover_path: hydro-excision about the global excision centre (the cell's centre within the radius,
// the same operations as CellFluid::centre_of and inside_horizon), else to_prim. Returns 0, 1 for a failed
// recovery in the matter outside the excised region, 2 when the excision acted (q is the atmosphere), 3 for a
// failed recovery in a covered cell (cov[p] != 0, CellFluid::covered; q is the atmosphere), 4 for one in the strong
// field near a horizon (CellFluid::strong_field; q is the atmosphere).
// *why: the path of the rest-mass budget (PATH_.., fluid.cu; CellFluid::recover_path). With a table (tab = 1) the
// recovery at Y_e = D Y_e / D clamped to the table (`dye` the cell's D Y_e), and *ye_out, *lt_out the cell's
// primitive Y_e and ln T (the atmosphere's where it became atmosphere).
__device__ __forceinline__ int fc_recover(long p, int nc, double h, double ox, double oy, double oz, const double* fp,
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
        int c[3] = {(int)(p / ((long)nc * nc)), (int)((p / nc) % nc), (int)(p % nc)};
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
        if (cov[p] != 0) { *why = PATH_COVERED; fl_atm_t(gamma, rho_atm, atm_lt, q); return 3; }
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
extern "C" __global__ void fc_to_prim(const double* __restrict__ u, double* __restrict__ q, const double* __restrict__ met, int nc,
                                      double h, double ox, double oy, double oz, const double* __restrict__ fp, int* err,
                                      const int* __restrict__ cov, const double* __restrict__ dye, double* __restrict__ ye, double* __restrict__ lt, int tab) {
    long ncells = (long)nc * nc * nc;
    long p = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells) return;
    double guess[5], out[5], y = 0.0, t = 0.0;
    for (int k = 0; k < 5; k++) guess[k] = q[p * 5 + k];
    int why;
    bool capped;
    int r = fc_recover(p, nc, h, ox, oy, oz, fp, met + p * MSZ, u + p * 5, guess, out, cov, &why, &capped, tab, tab ? dye[p] : 0.0, &y, &t);
    if (r == 1) {
        fl_note_failure(err + 6, p);
        return;
    }
    if (r == 2) err[1] = 1;
    if (r == 3) atomicAdd(err + 2, 1);
    if (r == 4) atomicAdd(err + 3, 1);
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
extern "C" __global__ void fc_update_prim(double* __restrict__ u, double* __restrict__ q, const double* __restrict__ met, int nc,
                                          double h, double ox, double oy, double oz, const double* __restrict__ fp, int* err,
                                          const int* __restrict__ cov, int* __restrict__ code, double* __restrict__ dm,
                                          double* __restrict__ dye, double* __restrict__ ye, double* __restrict__ lt, int tab) {
    long ncells = (long)nc * nc * nc;
    long p = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells) return;
    const double* m = met + p * MSZ;
    double guess[5], out[7], y = 0.0, t = 0.0;
    for (int k = 0; k < 5; k++) guess[k] = q[p * 5 + k];
    code[p] = 0;
    dm[p] = 0.0;
    int why;
    bool capped;
    int r = fc_recover(p, nc, h, ox, oy, oz, fp, m, u + p * 5, guess, out, cov, &why, &capped, tab, tab ? dye[p] : 0.0, &y, &t);
    if (r == 1) {
        fl_note_failure(err + 6, p);
        return;
    }
    if (r == 2) err[1] = 1;
    if (r == 3) atomicAdd(err + 2, 1);
    if (r == 4) atomicAdd(err + 3, 1);
    for (int k = 0; k < 5; k++) q[p * 5 + k] = out[k];
    if (tab) {
        ye[p] = y;
        lt[p] = t;
        out[5] = y;
        out[6] = t;
    }
    if (out[0] <= fc_atm_rho(p, nc, h, ox, oy, oz, fp) && out[1] == 0.0 && out[2] == 0.0 && out[3] == 0.0) {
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

// The rest-mass budget's rows (fluid_budget::reduce_box): thread t = (P·nc + i)·nc + j sums over k the cells with
// code P + 1 (Path::matches), counted where comp (or for covered cells everywhere), their dm where comp; rows[2t] the rest mass,
// rows[2t + 1] the count, each from +0.0 with the cells skipped
extern "C" __global__ void fc_budget_rows(const int* __restrict__ code, const double* __restrict__ dm, const int* __restrict__ comp, double* __restrict__ rows, int nc) {
    long t = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= (long)PATHS * nc * nc) return;
    int path = t / ((long)nc * nc) + 1, i = (t / nc) % nc, j = t % nc;
    double rm = 0.0, rc = 0.0;
    for (int k = 0; k < nc; k++) {
        long p = ((long)i * nc + j) * nc + k;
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
    long t = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= (long)PATHS * nc) return;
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
    long t = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= 6L * m) return;
    int a = t / (2L * m), side = (t / m) % 2, i = t % m;
    int b = (a + 1) % 3, d = (a + 2) % 3;
    long ncells = (long)nc * nc * nc;
    double s = 0.0;
    for (int j = 0; j < m; j++) {
        int c[3];
        c[a] = side == 0 ? ghost : nc - ghost;
        c[b] = ghost + i;
        c[d] = ghost + j;
        s += faces[((long)a * ncells + ((long)c[0] * nc + c[1]) * nc + c[2]) * 5];
    }
    rows[t] = s;
}

// CellFluid::face_flux for every face of the active cells (CellFluid::rhs's `faces`): thread t = axis·ncells + p
// computes the flux through the low face of cell p along the axis (the scheme's reconstruction from cells p − 3e ..
// p + 2e, MC p − 2e .. p + e; the metric averaged to the face; its Riemann solver and positivity limiter:
// fl_face_flux), zero for the other faces; `ghost` the box's ghost layers, λ = Δt/h
// A zeroed flux (not finite) is counted in err[4], and err[5] keeps the largest 3·ncells − t (the lowest face index t)
// (with a table, tab = 1: also the flux of D Y_e into faces_ye, [axis][cell], from the cells' Y_e `ye`)
extern "C" __global__ void fc_faces(const double* __restrict__ u, const double* __restrict__ q, const double* __restrict__ met, double* __restrict__ faces,
                                    int nc, double gamma, int ghost, int rec, int riemann, int pp, double lambda, int* err,
                                    const double* __restrict__ ye, const double* __restrict__ lt, double* __restrict__ faces_ye, int tab) {
    long ncells = (long)nc * nc * nc;
    long t = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= 3 * ncells) return;
    int ax = t / ncells;
    long p = t % ncells;
    int c[3] = {(int)(p / ((long)nc * nc)), (int)((p / nc) % nc), (int)(p % nc)};
    int lo = ghost, hi = nc - ghost;
    bool ok = true;
    for (int a = 0; a < 3; a++) ok = ok && (a == ax ? (c[a] >= lo && c[a] <= hi) : (c[a] >= lo && c[a] < hi));
    double* out = faces + t * 5;
    if (!ok) {
        for (int v = 0; v < 5; v++) out[v] = 0.0;
        if (tab) faces_ye[t] = 0.0;
        return;
    }
    long st[3] = {(long)nc * nc, (long)nc, 1};
    long idx[6];
    for (int kk = 0; kk < 6; kk++) {
        int k = rec == REC_MC ? (kk < 1 ? 1 : (kk > 4 ? 4 : kk)) : kk;
        idx[kk] = p + (long)(k - 3) * st[ax];
    }
    const double* s[6];
    for (int kk = 0; kk < 6; kk++) s[kk] = q + idx[kk] * 5;
    double ys[6], ts[6];
    for (int kk = 0; kk < 6; kk++) {
        ys[kk] = tab ? ye[idx[kk]] : 0.0;
        ts[kk] = tab ? lt[idx[kk]] : 0.0;
    }
    double fy = 0.0;
    if (fl_face_flux(gamma, rec, riemann, pp, met + idx[2] * MSZ, met + idx[3] * MSZ, s, tab ? ys : 0, tab ? ts : 0, u + idx[2] * 5, u + idx[3] * 5, ax, lambda, out, &fy)) {
        atomicAdd(err + 4, 1);
        atomicMax(err + 5, (int)(3 * ncells - t));
    }
    if (tab) faces_ye[t] = fy;
}

// CellFluid::rhs after the faces: d u/dt on the active cells (the flux differences, then the sources), zero on
// the ghost cells
// (with a table, tab = 1: also d(D Y_e)/dt into kye from faces_ye, no source; the sources at the cell's Y_e)
extern "C" __global__ void fc_rhs(const double* __restrict__ u, const double* __restrict__ q, const double* __restrict__ met,
                                  const double* __restrict__ faces, double* __restrict__ k, int nc, double h, double gamma, int ghost,
                                  const double* __restrict__ ye, const double* __restrict__ lt, const double* __restrict__ faces_ye, double* __restrict__ kye, int tab) {
    long ncells = (long)nc * nc * nc;
    long p = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells) return;
    int c[3] = {(int)(p / ((long)nc * nc)), (int)((p / nc) % nc), (int)(p % nc)};
    int lo = ghost, hi = nc - ghost;
    double o[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
    double oy = 0.0;
    if (c[0] >= lo && c[0] < hi && c[1] >= lo && c[1] < hi && c[2] >= lo && c[2] < hi) {
        long st[3] = {(long)nc * nc, (long)nc, 1};
        for (int ax = 0; ax < 3; ax++) {
            const double* f0 = faces + ((long)ax * ncells + p) * 5;
            const double* f1 = faces + ((long)ax * ncells + p + st[ax]) * 5;
            for (int v = 0; v < 5; v++) o[v] -= (f1[v] - f0[v]) / h;
            if (tab) oy -= (faces_ye[(long)ax * ncells + p + st[ax]] - faces_ye[(long)ax * ncells + p]) / h;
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
extern "C" __global__ void fc_acc(double* __restrict__ acc, const double* __restrict__ f, double c, long len) {
    long i = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= len) return;
    acc[i] += c * f[i];
}

// CellFluid::stress_energy_points, first half: ρ, S_i, S_ij, S at every cell (11 per cell)
extern "C" __global__ void fc_stress_cells(const double* __restrict__ q, const double* __restrict__ met, double* __restrict__ cs, int nc, double gamma,
                                           const double* __restrict__ ye, const double* __restrict__ lt, int tab) {
    long ncells = (long)nc * nc * nc;
    long p = (long)blockIdx.x * blockDim.x + threadIdx.x;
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
// nearest inside the box on its faces), into the Z4c state's source fields src, src + 1, … (field-major)
extern "C" __global__ void fc_stress_points(const double* __restrict__ cs, double* __restrict__ zu, int nc, int src) {
    int n = nc + 1;
    long npts = (long)n * n * n;
    long p = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npts) return;
    int ix = p / ((long)n * n), iy = (p / n) % n, iz = p % n;
    // (i + d).saturating_sub(1).min(nc − 1)
#define CL(i, d) ((i) + (d) < 1 ? 0 : ((i) + (d) - 1 > nc - 1 ? nc - 1 : (i) + (d) - 1))
    double s[11];
    for (int k = 0; k < 11; k++) s[k] = 0.0;
    for (int d = 0; d < 8; d++) {
        const double* c = cs + (((long)CL(ix, d >> 2) * nc + CL(iy, (d >> 1) & 1)) * nc + CL(iz, d & 1)) * 11;
        for (int k = 0; k < 11; k++) s[k] += c[k];
    }
#undef CL
    for (int k = 0; k < 11; k++) zu[(long)(src + k) * npts + p] = 0.125 * s[k];
}

// Whether one of the eight children of cell c's parent cell has `bit` in `code` (solver::prolong_fallback's groups)
__device__ __forceinline__ bool fc_group_has(const int* code, const int* c, int nc, int bit) {
    for (int d = 0; d < 8; d++) {
        long q = ((long)(c[0] / 2 * 2 + (d >> 2)) * nc + c[1] / 2 * 2 + ((d >> 1) & 1)) * nc + c[2] / 2 * 2 + (d & 1);
        if ((code[q] & bit) != 0) return true;
    }
    return false;
}

// Whether cell p is to be tried for `bit` (1: every ghost cell, the others' code cleared; 2: the ghost cells of the
// parent cells that fell back to minmod; 4: those that took the parent's value)
__device__ __forceinline__ bool fc_try_ghost(long p, int nc, int ghost, int* code, int bit) {
    int c[3] = {(int)(p / ((long)nc * nc)), (int)((p / nc) % nc), (int)(p % nc)};
    if (bit == 1) code[p] = 0;
    bool active = true;
    for (int a = 0; a < 3; a++) active = active && c[a] >= ghost && c[a] < nc - ghost;
    return !active && (bit == 1 || fc_group_has(code, c, nc, bit >> 1));
}

// solver::prolong_fallback, first half: sets `bit` in code[p] for a ghost cell that has no primitives without a repair
// (CellFluid::val_for, Valencia::recovers; the pressure's first guess the cell's)
extern "C" __global__ void fc_ghost_check(const double* __restrict__ u, const double* __restrict__ q, const double* __restrict__ met, int nc,
                                          double h, double ox, double oy, double oz, const double* __restrict__ fp, int ghost,
                                          const double* __restrict__ dye, int tab, int* code, int bit) {
    long ncells = (long)nc * nc * nc;
    long p = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells) return;
    if (!fc_try_ghost(p, nc, ghost, code, bit)) return;
    const double* up = u + p * 5;
    double gamma = tab ? eos_clamp_ye(up[0] > 0.0 ? dye[p] / up[0] : 0.0) : fp[FP_GAMMA];
    if (!fl_recovers(gamma, fc_atm_rho(p, nc, h, ox, oy, oz, fp), fp + FP_ATM, met + p * MSZ, up, q[p * 5 + 4])) code[p] |= bit;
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
extern "C" __global__ void fc_ghosts(double* __restrict__ u, int nc, const double* __restrict__ u_old, const double* __restrict__ u_new,
                                     int pnc, int offx, int offy, int offz, double w_old, double w_new, int ghost, int nv, int mode, const int* __restrict__ code, int bit) {
    long ncells = (long)nc * nc * nc;
    long p = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells) return;
    int c[3] = {(int)(p / ((long)nc * nc)), (int)((p / nc) % nc), (int)(p % nc)};
    bool active = true;
    for (int a = 0; a < 3; a++) active = active && c[a] >= ghost && c[a] < nc - ghost;
    if (active) return;
    if (bit != 0 && !fc_group_has(code, c, nc, bit)) return;
    int off[3] = {offx, offy, offz};
    int pc[3];
    for (int a = 0; a < 3; a++) pc[a] = off[a] + c[a] / 2;
#define PIDX(x) ((((long)(x)[0] * pnc + (x)[1]) * pnc + (x)[2]) * nv)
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
    long cnt = (long)m * m * m;
    long t = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= cnt) return;
    int i = t / ((long)m * m), j = (t / m) % m, k = t % m;
    double s[15];
    for (int v = 0; v < 15; v++) s[v] = 0.0;
    for (int d = 0; d < 8; d++) {
        long q = ((long)(ghost + 2 * i + (d >> 2)) * cnc + ghost + 2 * j + ((d >> 1) & 1)) * cnc + ghost + 2 * k + (d & 1);
        for (int v = 0; v < nv; v++) s[v] += cu[q * nv + v];
    }
    int b = ghost / 2;
    long pi = ((long)(offx + b + i) * pnc + offy + b + j) * pnc + offz + b + k;
    for (int v = 0; v < nv; v++) pu[pi * nv + v] = 0.125 * s[v];
}

// FluidTree::reflux_into_parent (off: the parent cell of the child's cell 0, g/2 parent cells under its ghosts): the parent cell outside each coarse face of the child's active region is
// corrected by sign·(Φ_coarse − ¼ Σ Φ_fine)/H (the four fine faces summed from +0.0 in the order (0,0), (0,1),
// (1,0), (1,1)). Thread t = ((a·2 + side)·m + i)·m + j; every thread corrects a different parent cell.
// (nv values per cell: 5, 1 for D Y_e with its registers, 15 for the M1 radiation; at most 15)
extern "C" __global__ void fc_reflux(double* __restrict__ pu, const double* __restrict__ coarse, const double* __restrict__ fine,
                                     int pnc, int cnc, int offx, int offy, int offz, int m, double hp, int ghost, int nv) {
    long t = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= 6L * m * m) return;
    int a = t / (2L * m * m), side = (t / ((long)m * m)) % 2, i = (t / m) % m, j = t % m;
    int b = (a + 1) % 3, d = (a + 2) % 3;
    int off[3] = {offx, offy, offz};
    long pncells = (long)pnc * pnc * pnc, cncells = (long)cnc * cnc * cnc;
    int gb = ghost / 2; // parent cells under the ghost layers
    int pa_face = side == 0 ? off[a] + gb : off[a] + gb + m;
    int pa_out = side == 0 ? off[a] + gb - 1 : off[a] + gb + m;
    int fa = side == 0 ? ghost : cnc - ghost;
    int pc[3];
    pc[a] = pa_face;
    pc[b] = off[b] + gb + i;
    pc[d] = off[d] + gb + j;
    const double* phi_c = coarse + ((long)a * pncells + ((long)pc[0] * pnc + pc[1]) * pnc + pc[2]) * nv;
    double s[15];
    for (int v = 0; v < 15; v++) s[v] = 0.0;
    for (int e = 0; e < 4; e++) {
        int fc[3];
        fc[a] = fa;
        fc[b] = ghost + 2 * i + (e >> 1);
        fc[d] = ghost + 2 * j + (e & 1);
        const double* f = fine + ((long)a * cncells + ((long)fc[0] * cnc + fc[1]) * cnc + fc[2]) * nv;
        for (int v = 0; v < nv; v++) s[v] += f[v];
    }
    pc[a] = pa_out;
    long q = ((long)pc[0] * pnc + pc[1]) * pnc + pc[2];
    double sign = side == 0 ? 1.0 : -1.0;
    for (int v = 0; v < nv; v++) pu[q * nv + v] += sign * (phi_c[v] - 0.25 * s[v]) / hp;
}

// D and ρ of every cell (u[·][0], q[·][0]), for the stars' centres of rest mass summed on the processor
extern "C" __global__ void fc_density(const double* __restrict__ u, const double* __restrict__ q, double* __restrict__ out, long ncells) {
    long p = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells) return;
    out[2 * p] = u[5 * p];
    out[2 * p + 1] = q[5 * p];
}
