// The relativistic perfect fluid on the GPU (release 0.4): the kernels of solver::fluid3d, written
// line by line from the Rust so that every result equals the processor's bit for bit. Rust `.sum()`
// starts at -0.0, an explicit `let mut x = 0.0` at +0.0; f64::min/max are fmin/fmax (a NaN argument
// gives the other one); expressions keep the Rust evaluation order (left to right, no contraction:
// compiled with fmad off / -ffp-contract=off).
//
// Layouts (point p = (ix·n + iy)·n + iz): fluid u and q point-major, 5 per point; the metric 53 per
// point (MG.. offsets below); the Z4c state field-major (field f at f·npts + p), as in z4c.cu.
// The host prepends the Z4c field indices (F_CHI, F_GT, F_KHAT, F_AT, F_THETA, F_ALPHA, F_BETA).

// Every device function is inlined: on AMD a separate call with these per-point arrays can overflow the
// default stack without an error (found on an RX 9070 XT for the Z4c low-storage stage, 12 Dec 2026).
#define COLLAPSED_LAPSE 0.2 // fluid3d::COLLAPSED_LAPSE
#define COLD_MAX_W 10.0     // fluid3d::COLD_RECOVERY_MAX_LORENTZ
#define MSZ 53
#define MG 0      // γ_ij (6)
#define MGI 6     // γ^ij (6)
#define MSQ 12    // √γ
#define MK 13     // K_ij (6)
#define MAL 19    // α
#define MBE 20    // β^i (3)
#define MDA 23    // ∂_i α (3)
#define MDB 26    // ∂_j β^i at 26 + 3j + i
#define MDG 35    // ∂_a γ_c at 35 + 6a + c

__constant__ int SYMF[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};

__device__ __forceinline__ double fl_det(const double* s) {
    double xx = s[0], xy = s[1], xz = s[2], yy = s[3], yz = s[4], zz = s[5];
    return xx * (yy * zz - yz * yz) - xy * (xy * zz - yz * xz) + xz * (xy * yz - yy * xz);
}

__device__ __forceinline__ void fl_inverse(const double* s, double* o) {
    double xx = s[0], xy = s[1], xz = s[2], yy = s[3], yz = s[4], zz = s[5];
    double d = fl_det(s);
    o[0] = (yy * zz - yz * yz) / d;
    o[1] = (xz * yz - xy * zz) / d;
    o[2] = (xy * yz - xz * yy) / d;
    o[3] = (xx * zz - xz * xz) / d;
    o[4] = (xy * xz - xx * yz) / d;
    o[5] = (xx * yy - xy * xy) / d;
}

// lower(g, v): v_i = Σ_j g_{ij} v^j (sum from -0.0)
__device__ __forceinline__ void fl_lower(const double* g, const double* v, double* vl) {
    for (int i = 0; i < 3; i++) {
        double s = -0.0;
        for (int j = 0; j < 3; j++) s += g[SYMF[i][j]] * v[j];
        vl[i] = s;
    }
}

// mhd::tau_em: the electromagnetic part of a cell's densitized τ, √γ (½B² + ½(B²v² − (B·v)²)) (the sums from +0.0
// as the Rust's loops in mhd::invariants); the neutrinos' τ ≥ 0 limits apply to τ less this (review 4.5)
__device__ __forceinline__ double fl_tau_em(const double* m, const double* q, const double* b) {
    double v[3] = {q[1], q[2], q[3]};
    double vl[3], bl[3];
    fl_lower(m + MG, v, vl);
    double v2 = 0.0;
    for (int i = 0; i < 3; i++) v2 += v[i] * vl[i];
    fl_lower(m + MG, b, bl);
    double b2 = 0.0, bv = 0.0;
    for (int i = 0; i < 3; i++) {
        b2 += b[i] * bl[i];
        bv += b[i] * vl[i];
    }
    return m[MSQ] * (0.5 * b2 + 0.5 * (b2 * v2 - bv * bv));
}

// The equation of state: eos.cu (prepended by the host), with `gamma` the Γ-law's index. A tabulated EOS
// (EOS_TAB[0] = 2, the cell-centred fluid only) needs each state's Y_e and y = ln T: such states carry them in
// q[5], q[6] (seven values; Valencia's ye and lt on the processor).
__device__ __forceinline__ double fl_enthalpy(double gamma, const double* q) {
    if (EOS_TAB[0] == 2.0) return eos_h_t(q[0], q[4], q[5], q[6]);
    return eos_enthalpy(gamma, q[0], q[4]);
}

__device__ __forceinline__ double fl_cs2(double gamma, const double* q, double h) {
    if (EOS_TAB[0] == 2.0) return eos_cs2_t(q[0], q[4], h, q[5], q[6]);
    return eos_cs2(gamma, q[0], q[4], h);
}

__device__ __forceinline__ void fl_to_cons(double gamma, const double* m, const double* q, double* u) {
    double v[3] = {q[1], q[2], q[3]};
    double vl[3];
    fl_lower(m + MG, v, vl);
    double v2 = -0.0;
    for (int i = 0; i < 3; i++) v2 += v[i] * vl[i];
    double w2 = 1.0 / (1.0 - v2);
    double h = fl_enthalpy(gamma, q);
    double rhw2 = q[0] * h * w2;
    double d = q[0] * sqrt(w2);
    double sg = m[MSQ];
    u[0] = sg * d;
    u[1] = sg * rhw2 * vl[0];
    u[2] = sg * rhw2 * vl[1];
    u[3] = sg * rhw2 * vl[2];
    u[4] = sg * (rhw2 - q[4] - d);
}

__device__ __forceinline__ double fl_atm_pressure(double gamma, double rho_atm) {
    return eos_atm_pressure(gamma, rho_atm);
}

// Eos::to_prim (solver::eos): Newton–Raphson on the pressure. Returns 0 on success.
__device__ __forceinline__ int fl_eos_to_prim(double gamma, double d, double s, double tau, double p_guess, double p_min, double* rho, double* vv, double* pp) {
    return eos_to_prim(gamma, d, s, tau, p_guess, p_min, rho, vv, pp);
}

__device__ __forceinline__ void fl_atm(double gamma, double rho_atm, double* q) {
    q[0] = rho_atm; q[1] = 0.0; q[2] = 0.0; q[3] = 0.0; q[4] = fl_atm_pressure(gamma, rho_atm);
}

// fl_atm with the atmosphere at y = ln T `lt` (a table's local T_atm(x), Atmosphere::lt_at)
__device__ __forceinline__ void fl_atm_t(double gamma, double rho_atm, double lt, double* q) {
    q[0] = rho_atm; q[1] = 0.0; q[2] = 0.0; q[3] = 0.0; q[4] = eos_atm_pressure_t(gamma, rho_atm, lt);
}

// The atmosphere's treatment (fluid3d::Atmosphere), 5 values: the threshold, the fallbacks' densities
// reset_below and cold_below (≤ 0: not given, 10⁴ and 10⁶ ρ_atm(x)), the profile's r0 (≤ 0: none) and power, the
// recovery's lowest pressure (≤ 0: not given, 10⁻¹⁶), the failed recovery's treatment below reset_below (0: the
// atmosphere, 1: keep density, fluid3d::FailedRecovery), the profile's lower bound rho_floor and the temperature's
// power temperature_power (≤ 0: not given; 0.10)
#define ATM_THR 0
#define ATM_RESET 1
#define ATM_COLD 2
#define ATM_R0 3
#define ATM_POWER 4
#define ATM_PFLOOR 5
#define ATM_KEEP 6
#define ATM_FLOOR 7
#define ATM_TPOW 8
#define ATM_LEN 9
#define KEEP_DENSITY_ITERATIONS 3 // fluid3d::KEEP_DENSITY_ITERATIONS

// Atmosphere::rho_at: the floor at the point (x, y, z)
__device__ __forceinline__ double fl_atm_rho(double rho_atm, const double* atm, double x, double y, double z) {
    if (atm[ATM_R0] <= 0.0) return rho_atm;
    double r = sqrt(x * x + y * y + z * z);
    if (r <= atm[ATM_R0]) return rho_atm;
    double v = rho_atm * eos_pow(atm[ATM_R0] / r, atm[ATM_POWER]);
    return atm[ATM_FLOOR] > 0.0 ? fmax(v, atm[ATM_FLOOR]) : v;
}

// Atmosphere::lt_at: the atmosphere's y = ln T at the point (x, y, z) for a table (EOS_TAB[1] the EOS's; with
// temperature_power beyond r0 ln T_atm + n_T ln(r0/r), at least the table's lowest ln T, EOS_TB[6] = Table H_Y0)
__device__ __forceinline__ double fl_atm_lt(const double* atm, double x, double y, double z) {
    if (atm[ATM_TPOW] <= 0.0 || atm[ATM_R0] <= 0.0) return EOS_TAB[1];
    double r = sqrt(x * x + y * y + z * z);
    if (r <= atm[ATM_R0]) return EOS_TAB[1];
    return fmax(EOS_TAB[1] + atm[ATM_TPOW] * eos_ln(atm[ATM_R0] / r), EOS_TB[6]);
}

// The paths of the rest-mass budget (fluid_budget::Path::code; 0: the plain recovery)
#define PATH_COVERED 1
#define PATH_STRONG 2
#define PATH_EXCISED 3
#define PATH_TAU 4
#define PATH_RESET 5
#define PATH_COLD 6
#define PATH_COLD_COLLAPSED 7
#define PATH_MCAP 8
#define PATH_FLOOR 9
#define PATHS 9
#define CAPPED 16 // fluid_budget::CAPPED: the recovery capped |S|

// Valencia::momentum_capped: whether fl_to_prim caps |S| for u (the same operations)
__device__ __forceinline__ bool fl_momentum_capped(double rho_atm, const double* atm, const double* m, const double* u) {
    double sg = m[MSQ];
    double s[3] = {u[1] / sg, u[2] / sg, u[3] / sg};
    double d = u[0] / sg, tau = u[4] / sg;
    if (!(d - d == 0.0 && tau - tau == 0.0 && s[0] - s[0] == 0.0 && s[1] - s[1] == 0.0 && s[2] - s[2] == 0.0)) return false;
    if (d <= atm[ATM_THR] * rho_atm || tau <= eos_tau_min(d)) return false;
    double su[3];
    for (int i = 0; i < 3; i++) {
        double a = -0.0;
        for (int j = 0; j < 3; j++) a += m[MGI + SYMF[i][j]] * s[j];
        su[i] = a;
    }
    double s2 = -0.0;
    for (int i = 0; i < 3; i++) s2 += s[i] * su[i];
    return sqrt(s2) > (1.0 - 1e-10) * (tau + d);
}

// Valencia::kept_density: the keep-density correction of a failed recovery (D, |S| = smag): ρ = D/W, ε at its minimum
// (the cold recovery's pressure at ρ; a table, `gamma` the cell's Y_e: at T_atm), u = W v = |S|/(D h), W at most
// COLD_MAX_W; the same operations
__device__ __forceinline__ void fl_kept_density(double gamma, double lt, double d, double smag, double* rho, double* v, double* p) {
    double wmax = COLD_MAX_W;
    double h = eos_cold_recovery_enthalpy_t(gamma, d, lt);
    for (int it = 0; it < KEEP_DENSITY_ITERATIONS; it++) {
        double u = smag / (d * h);
        double w = fmin(sqrt(1.0 + u * u), wmax);
        double r = d / w;
        h = eos_cold_recovery_enthalpy_t(gamma, r, lt);
    }
    double u = smag / (d * h);
    double w = sqrt(1.0 + u * u);
    if (w > wmax) {
        w = wmax;
        u = sqrt(wmax * wmax - 1.0);
    }
    *rho = d / w;
    *v = u / w;
    *p = eos_cold_recovery_pressure_t(gamma, *rho, lt);
}

// Valencia::recovers up to the solve (the state must have primitives without a repair): 0 no, 1 yes, 2 the solve decides,
// with D, τ, S_i and S² of the cell
__device__ __forceinline__ int fl_recovers_first(double rho_atm, const double* atm, const double* m, const double* u, double* d, double* tau, double* s, double* s2) {
    double sg = m[MSQ];
    for (int i = 0; i < 3; i++) s[i] = u[1 + i] / sg;
    *d = u[0] / sg;
    *tau = u[4] / sg;
    if (!(*d - *d == 0.0 && *tau - *tau == 0.0 && s[0] - s[0] == 0.0 && s[1] - s[1] == 0.0 && s[2] - s[2] == 0.0)) return 0;
    if (*d <= atm[ATM_THR] * rho_atm) return 1;
    if (*tau <= eos_tau_min(*d)) return 0;
    double t = -0.0;
    for (int i = 0; i < 3; i++) {
        double a = -0.0;
        for (int j = 0; j < 3; j++) a += m[MGI + SYMF[i][j]] * s[j];
        t += s[i] * a;
    }
    *s2 = t;
    return sqrt(t) > (1.0 - 1e-10) * (*tau + *d) ? 0 : 2;
}

// Valencia::recovers without a field (a table: `gamma` the cell's Y_e)
__device__ __forceinline__ bool fl_recovers(double gamma, double rho_atm, const double* atm, const double* m, const double* u, double p_guess) {
    double d, tau, s[3], s2, rho, v, p;
    int r = fl_recovers_first(rho_atm, atm, m, u, &d, &tau, s, &s2);
    if (r != 2) return r == 1;
    return fl_eos_to_prim(gamma, d, sqrt(s2), tau, p_guess, atm[ATM_PFLOOR] > 0.0 ? atm[ATM_PFLOOR] : 1e-16, &rho, &v, &p) == 0;
}

// Fluid3d::to_prim (Valencia::to_prim_path) with the local floor rho_atm and the treatment atm. Returns 0, or 1 for a
// failed recovery inside the matter (an error on the CPU); *why the path that acted (PATH_.., 0: none).
__device__ __forceinline__ int fl_to_prim_why_t(double gamma, double rho_atm, double atm_lt, const double* atm, const double* m, const double* u, const double* guess, double* q, int* why) {
    *why = 0;
    double reset_below = atm[ATM_RESET] > 0.0 ? atm[ATM_RESET] : 1e4 * rho_atm;
    double cold_below = atm[ATM_COLD] > 0.0 ? atm[ATM_COLD] : 1e6 * rho_atm;
    double sg = m[MSQ];
    double s[3] = {u[1] / sg, u[2] / sg, u[3] / sg};
    double d = u[0] / sg, tau = u[4] / sg;
    // not finite: a failed recovery (Valencia::to_prim); x − x is 0 only for finite x
    if (!(d - d == 0.0 && tau - tau == 0.0 && s[0] - s[0] == 0.0 && s[1] - s[1] == 0.0 && s[2] - s[2] == 0.0)) return 1;
    if (d <= atm[ATM_THR] * rho_atm || tau <= eos_tau_min(d)) { *why = d <= atm[ATM_THR] * rho_atm ? PATH_FLOOR : PATH_TAU; fl_atm_t(gamma, rho_atm, atm_lt, q); return 0; }
    double su[3];
    for (int i = 0; i < 3; i++) {
        double a = -0.0;
        for (int j = 0; j < 3; j++) a += m[MGI + SYMF[i][j]] * s[j];
        su[i] = a;
    }
    double s2 = -0.0;
    for (int i = 0; i < 3; i++) s2 += s[i] * su[i];
    double smag = sqrt(s2);
    // |S| ≥ τ + D has no primitives: cap it just below, keeping the direction (as Fluid3d::to_prim)
    double lim = (1.0 - 1e-10) * (tau + d);
    int cold = 0;
    if (smag > lim) {
        double f = lim / smag;
        smag = lim;
        for (int i = 0; i < 3; i++) su[i] = su[i] * f;
    }
    double rho, v, p;
    double capped = -1.0;  // the cold recovery's capped speed (Valencia::to_prim), else −1
    if (fl_eos_to_prim(gamma, d, smag, tau, guess[4], atm[ATM_PFLOOR] > 0.0 ? atm[ATM_PFLOOR] : 1e-16, &rho, &v, &p) != 0) {
        // failed_recovery = "keep_density": corrected with D kept, reported as PATH_RESET (S and τ are then
        // recomputed from these primitives, fc_update_prim / fluid_update_prim)
        if (d < reset_below && atm[ATM_KEEP] > 0.0) {
            fl_kept_density(gamma, atm_lt, d, smag, &rho, &v, &p);
            if (rho < rho_atm) { *why = PATH_FLOOR; fl_atm_t(gamma, rho_atm, atm_lt, q); return 0; }
            double f = smag > 0.0 ? v / smag : 0.0;
            *why = PATH_RESET;
            q[0] = rho; q[1] = su[0] * f; q[2] = su[1] * f; q[3] = su[2] * f; q[4] = p;
            return 0;
        }
        if (d < reset_below) { *why = PATH_RESET; fl_atm_t(gamma, rho_atm, atm_lt, q); return 0; }
        if (d < cold_below || m[MAL] < COLLAPSED_LAPSE) {
            cold = d < cold_below ? PATH_COLD : PATH_COLD_COLLAPSED;
            // cold recovery of a surface cell or inside a collapse (as Fluid3d::to_prim)
            p = eos_cold_recovery_pressure_t(gamma, d, atm_lt);
            double e0 = tau + d + p;
            double vmax = sqrt(1.0 - 1.0 / (COLD_MAX_W * COLD_MAX_W));  // fluid3d::COLD_RECOVERY_MAX_LORENTZ
            v = fmin(smag / e0, vmax);
            if (smag / e0 > vmax) capped = v;
            rho = d * sqrt(1.0 - v * v);
        } else {
            return 1;
        }
    }
    if (rho < rho_atm) { *why = PATH_FLOOR; fl_atm_t(gamma, rho_atm, atm_lt, q); return 0; }
    *why = cold;
    if (capped >= 0.0) {
        double f = capped / smag;
        q[0] = rho; q[1] = su[0] * f; q[2] = su[1] * f; q[3] = su[2] * f; q[4] = p;
        return 0;
    }
    double e = tau + d + p;
    q[0] = rho; q[1] = su[0] / e; q[2] = su[1] / e; q[3] = su[2] / e; q[4] = p;
    return 0;
}

// fl_to_prim_why_t with the atmosphere at the EOS's temperature (EOS_TAB[1]; read by a table only)
__device__ __forceinline__ int fl_to_prim_why(double gamma, double rho_atm, const double* atm, const double* m, const double* u, const double* guess, double* q, int* why) {
    return fl_to_prim_why_t(gamma, rho_atm, EOS_TAB[1], atm, m, u, guess, q, why);
}

__device__ __forceinline__ int fl_to_prim(double gamma, double rho_atm, const double* atm, const double* m, const double* u, const double* guess, double* q) {
    int why;
    return fl_to_prim_why(gamma, rho_atm, atm, m, u, guess, q, &why);
}

// Fluid3d::inside_horizon: point p within excision_radius of the grid centre (the same operations as
// Fluid3d::coords, so the same decision)
__device__ __forceinline__ bool fl_inside(long long p, int n, double h, double excision_radius) {
    double c = (double)(n - 1) / 2.0;
    double x = ((double)(p / ((long long)n * n)) - c) * h, y = ((double)((p / n) % n) - c) * h, z = ((double)(p % n) - c) * h;
    return x * x + y * y + z * z < excision_radius * excision_radius;
}

// Fluid3d::rho_atm_at: the floor at point p (its coordinates as Fluid3d::coords)
__device__ __forceinline__ double fl_point_atm_rho(long long p, int n, double h, double rho_atm, const double* atm) {
    if (atm[ATM_R0] <= 0.0) return rho_atm;
    double c = (double)(n - 1) / 2.0;
    double x = ((double)(p / ((long long)n * n)) - c) * h, y = ((double)((p / n) % n) - c) * h, z = ((double)(p % n) - c) * h;
    return fl_atm_rho(rho_atm, atm, x, y, z);
}

// Fluid3d::recover: hydro-excision inside the apparent horizon (the atmosphere where the lapse is below
// excision_lapse, and where the recovery fails), else to_prim. Returns 0, 1 for a failed recovery in the matter
// outside it, 2 when the excision acted (q is the atmosphere). *why: the path of to_prim (Fluid3d::recover_path; 0
// for the excision).
__device__ __forceinline__ int fl_recover(double gamma, double rho_atm0, const double* atm, double excision_lapse, double excision_radius, long long p, int n,
                                          double h, const double* m, const double* u, const double* guess, double* q, int* why) {
    double rho_atm = fl_point_atm_rho(p, n, h, rho_atm0, atm);
    bool inside = fl_inside(p, n, h, excision_radius);
    *why = 0;
    if (m[MAL] < excision_lapse && inside) { fl_atm(gamma, rho_atm, q); return 2; }
    if (fl_to_prim_why(gamma, rho_atm, atm, m, u, guess, q, why) != 0) {
        *why = 0;
        if (inside) { fl_atm(gamma, rho_atm, q); return 2; }
        return 1;
    }
    return 0;
}

// Fluid3d::mean: the metric of a face (only γ, γ^-1, √γ, K, α, β are used by the flux)
__device__ __forceinline__ void fl_mean(const double* a, const double* b, double* o) {
    for (int c = 0; c < 6; c++) o[MG + c] = 0.5 * (a[MG + c] + b[MG + c]);
    fl_inverse(o + MG, o + MGI);
    o[MSQ] = sqrt(fl_det(o + MG));
    for (int c = 0; c < 6; c++) o[MK + c] = 0.5 * (a[MK + c] + b[MK + c]);
    o[MAL] = 0.5 * (a[MAL] + b[MAL]);
    for (int i = 0; i < 3; i++) o[MBE + i] = 0.5 * (a[MBE + i] + b[MBE + i]);
}

// Fluid3d::flux: flux through a face normal to `ax`, and the speeds
__device__ __forceinline__ void fl_flux(double gamma, const double* m, const double* q, int ax, double* f, double* lm, double* lp) {
    double u[5];
    fl_to_cons(gamma, m, q, u);
    double v[3] = {q[1], q[2], q[3]};
    double vt = m[MAL] * v[ax] - m[MBE + ax];
    for (int k = 0; k < 5; k++) f[k] = u[k] * vt;
    f[1 + ax] += m[MSQ] * m[MAL] * q[4];
    f[4] += m[MSQ] * m[MAL] * q[4] * v[ax];
    double vl[3];
    fl_lower(m + MG, v, vl);
    double v2 = -0.0;
    for (int i = 0; i < 3; i++) v2 += v[i] * vl[i];
    v2 = fmin(v2, 1.0 - 1e-15);
    double h = fl_enthalpy(gamma, q);
    double c2 = fmin(fl_cs2(gamma, q, h), 1.0);
    double gaa = m[MGI + SYMF[ax][ax]];
    double root = sqrt(fmax(c2 * (1.0 - v2) * (gaa * (1.0 - v2 * c2) - v[ax] * v[ax] * (1.0 - c2)), 0.0));
    double den = 1.0 - v2 * c2;
    *lm = m[MAL] / den * (v[ax] * (1.0 - c2) - root) - m[MBE + ax];
    *lp = m[MAL] / den * (v[ax] * (1.0 - c2) + root) - m[MBE + ax];
}

// Fluid3d::source
__device__ __forceinline__ void fl_source(double gamma, const double* m, const double* q, const double* u, double* out) {
    double v[3] = {q[1], q[2], q[3]};
    double vl[3];
    fl_lower(m + MG, v, vl);
    double v2 = -0.0;
    for (int i = 0; i < 3; i++) v2 += v[i] * vl[i];
    double w2 = 1.0 / (1.0 - v2);
    double h = fl_enthalpy(gamma, q);
    double rhw2 = q[0] * h * w2;
    double sg = m[MSQ];
    double d = u[0] / sg, tau = u[4] / sg;
    double s[3] = {u[1] / sg, u[2] / sg, u[3] / sg};
#define SUP(j, k) (rhw2 * v[j] * v[k] + q[4] * m[MGI + SYMF[j][k]])
    out[0] = 0.0;
    for (int i = 0; i < 3; i++) {
        double val = -(tau + d) * m[MDA + i];
        for (int k = 0; k < 3; k++) val += s[k] * m[MDB + 3 * i + k];
        for (int j = 0; j < 3; j++)
            for (int k = 0; k < 3; k++) val += 0.5 * m[MAL] * SUP(j, k) * m[MDG + 6 * i + SYMF[j][k]];
        out[1 + i] = sg * val;
    }
    double st = 0.0;
    for (int j = 0; j < 3; j++) {
        for (int k = 0; k < 3; k++) st += m[MAL] * SUP(j, k) * m[MK + SYMF[j][k]];
        double sj = -0.0;
        for (int k = 0; k < 3; k++) sj += m[MGI + SYMF[j][k]] * s[k];
        st -= sj * m[MDA + j];
    }
    out[4] = sg * st;
#undef SUP
}

__device__ __forceinline__ double fl_mc(double a, double b, double c) {
    double dl = b - a, dr = c - b;
    if (dl * dr <= 0.0) return 0.0;
    double sgn = dl > 0.0 ? 1.0 : -1.0;
    return sgn * fmin(fmin(2.0 * fabs(dl), 2.0 * fabs(dr)), 0.5 * fabs(dl + dr));
}

// ---- the face numerics of solver::fluid_scheme (reconstruction, Riemann solver, positivity limiter) ----

#define REC_MC 0    // Reconstruction::code
#define REC_WENOZ 1
#define REC_PPM 2
#define REC_MP5 3
#define RS_HLLE 0   // Riemann::code
#define RS_HLLC 1

__device__ __forceinline__ double fl_minmod(double a, double b) {
    if (a > 0.0 && b > 0.0) return fmin(a, b);
    if (a < 0.0 && b < 0.0) return fmax(a, b);
    return 0.0;
}

__device__ __forceinline__ double fl_minmod4(double a, double b, double c, double d) {
    if (a > 0.0 && b > 0.0 && c > 0.0 && d > 0.0) return fmin(fmin(fmin(a, b), c), d);
    if (a < 0.0 && b < 0.0 && c < 0.0 && d < 0.0) return fmax(fmax(fmax(a, b), c), d);
    return 0.0;
}

// fluid_scheme::weno_z: the value at the right face of the middle cell
__device__ __forceinline__ double fl_weno_z(double fm2, double fm1, double f0, double fp1, double fp2) {
    double p0 = (2.0 * fm2 - 7.0 * fm1 + 11.0 * f0) / 6.0;
    double p1 = (-fm1 + 5.0 * f0 + 2.0 * fp1) / 6.0;
    double p2 = (2.0 * f0 + 5.0 * fp1 - fp2) / 6.0;
    double t0 = fm2 - 2.0 * fm1 + f0, s0 = fm2 - 4.0 * fm1 + 3.0 * f0;
    double t1 = fm1 - 2.0 * f0 + fp1, s1 = fm1 - fp1;
    double t2 = f0 - 2.0 * fp1 + fp2, s2 = 3.0 * f0 - 4.0 * fp1 + fp2;
    double b0 = 13.0 / 12.0 * (t0 * t0) + 0.25 * (s0 * s0);
    double b1 = 13.0 / 12.0 * (t1 * t1) + 0.25 * (s1 * s1);
    double b2 = 13.0 / 12.0 * (t2 * t2) + 0.25 * (s2 * s2);
    double tau = fabs(b0 - b2);
    double eps = 1e-40;
    double a0 = 0.1 * (1.0 + tau / (b0 + eps));
    double a1 = 0.6 * (1.0 + tau / (b1 + eps));
    double a2 = 0.3 * (1.0 + tau / (b2 + eps));
    return (a0 * p0 + a1 * p1 + a2 * p2) / (a0 + a1 + a2);
}

// fluid_scheme::mp5
__device__ __forceinline__ double fl_mp5(double fm2, double fm1, double f0, double fp1, double fp2) {
    double alpha = 4.0;
    double v = (2.0 * fm2 - 13.0 * fm1 + 47.0 * f0 + 27.0 * fp1 - 3.0 * fp2) / 60.0;
    double f_mp = f0 + fl_minmod(fp1 - f0, alpha * (f0 - fm1));
    if ((v - f0) * (v - f_mp) < 0.0) return v;
    double dm1 = fm2 - 2.0 * fm1 + f0;
    double d0 = fm1 - 2.0 * f0 + fp1;
    double d1 = f0 - 2.0 * fp1 + fp2;
    double dp = fl_minmod4(4.0 * d0 - d1, 4.0 * d1 - d0, d0, d1);
    double dm = fl_minmod4(4.0 * d0 - dm1, 4.0 * dm1 - d0, d0, dm1);
    double f_ul = f0 + alpha * (f0 - fm1);
    double f_md = 0.5 * (f0 + fp1) - 0.5 * dp;
    double f_lc = f0 + 0.5 * (f0 - fm1) + 4.0 / 3.0 * dm;
    double f_min = fmax(fmin(fmin(f0, fp1), f_md), fmin(fmin(f0, f_ul), f_lc));
    double f_max = fmin(fmax(fmax(f0, fp1), f_md), fmax(fmax(f0, f_ul), f_lc));
    return v + fl_minmod(f_min - v, f_max - v);
}

// fluid_scheme::ppm_flattening: χ of the middle cell from the pressures p[0..5], its and the next normal velocity
__device__ __forceinline__ double fl_ppm_flattening(double p0, double p1, double p2, double p3, double p4, double v0, double vp1) {
    double w = fabs(p4 - p0);
    double dp = fabs(p3 - p1);
    double beta = w > 0.0 ? dp / w : 0.0;
    double chi_min = fmax(fmin((0.85 - beta) / (0.85 - 0.75), 1.0), 0.0);
    if (vp1 < v0) {
        double z = dp / fmin(p1, p3);
        return fmax(chi_min, fmin(fmax((0.75 - z) / (0.75 - 0.25), 0.0), 1.0));
    }
    return 1.0;
}

// fluid_scheme::ppm: the left (qm) and right (qp) face values of the middle cell
__device__ __forceinline__ void fl_ppm(double fm2, double fm1, double f0, double fp1, double fp2, double chi, double* qm_out, double* qp_out) {
    double dm1 = fl_mc(fm2, fm1, f0);
    double d0 = fl_mc(fm1, f0, fp1);
    double d1 = fl_mc(f0, fp1, fp2);
    double qm = 0.5 * (fm1 + f0) - (d0 - dm1) / 6.0;
    double qp = 0.5 * (f0 + fp1) - (d1 - d0) / 6.0;
    qm = chi * qm + (1.0 - chi) * f0;
    qp = chi * qp + (1.0 - chi) * f0;
    if ((qp - f0) * (f0 - qm) <= 0.0) {
        *qm_out = f0;
        *qp_out = f0;
        return;
    }
    double dq = qp - qm;
    double m6 = dq * (f0 - 0.5 * (qp + qm));
    double d2 = dq * dq / 6.0;
    if (m6 > d2) {
        qm = 3.0 * f0 - 2.0 * qp;
    } else if (m6 < -d2) {
        qp = 3.0 * f0 - 2.0 * qm;
    }
    *qm_out = qm;
    *qp_out = qp;
}

// fluid_scheme::reconstruct: the left and right states at the face between cells s[2] and s[3] (s: six cells'
// primitives, 5 each; MC reads s[1..5] only)
__device__ __forceinline__ void fl_reconstruct(int rec, const double* const* s, int ax, double* l, double* r) {
    if (rec == REC_MC) {
        for (int v = 0; v < 5; v++) l[v] = s[2][v] + 0.5 * fl_mc(s[1][v], s[2][v], s[3][v]);
        for (int v = 0; v < 5; v++) r[v] = s[3][v] - 0.5 * fl_mc(s[2][v], s[3][v], s[4][v]);
    } else if (rec == REC_WENOZ) {
        for (int v = 0; v < 5; v++) {
            l[v] = fl_weno_z(s[0][v], s[1][v], s[2][v], s[3][v], s[4][v]);
            r[v] = fl_weno_z(s[5][v], s[4][v], s[3][v], s[2][v], s[1][v]);
        }
    } else if (rec == REC_MP5) {
        for (int v = 0; v < 5; v++) {
            l[v] = fl_mp5(s[0][v], s[1][v], s[2][v], s[3][v], s[4][v]);
            r[v] = fl_mp5(s[5][v], s[4][v], s[3][v], s[2][v], s[1][v]);
        }
    } else {
        int a = 1 + ax;
        double chi_l = fl_ppm_flattening(s[0][4], s[1][4], s[2][4], s[3][4], s[4][4], s[2][a], s[3][a]);
        double chi_r = fl_ppm_flattening(s[1][4], s[2][4], s[3][4], s[4][4], s[5][4], s[3][a], s[4][a]);
        for (int v = 0; v < 5; v++) {
            double qm, qp;
            fl_ppm(s[0][v], s[1][v], s[2][v], s[3][v], s[4][v], chi_l, &qm, &qp);
            l[v] = qp;
            fl_ppm(s[1][v], s[2][v], s[3][v], s[4][v], s[5][v], chi_r, &qm, &qp);
            r[v] = qm;
        }
    }
}

// fluid_scheme::subluminal: v_i v^i < 1 in the metric m
__device__ __forceinline__ bool fl_subluminal(const double* m, const double* q) {
    double v[3] = {q[1], q[2], q[3]};
    double vl[3];
    fl_lower(m + MG, v, vl);
    double v2 = 0.0;
    for (int i = 0; i < 3; i++) v2 += v[i] * vl[i];
    return v2 < 1.0;
}

// Valencia::hlle (`gright`: the right state's `gamma`, the processor's Valencia::ye_r; for a table its Y_e)
__device__ __forceinline__ void fl_hlle(double gamma, double gright, const double* m, const double* l, const double* r, int ax, double* out) {
    double fl[5], fr[5], lml, lpl, lmr, lpr;
    fl_flux(gamma, m, l, ax, fl, &lml, &lpl);
    fl_flux(gright, m, r, ax, fr, &lmr, &lpr);
    double sl = fmin(fmin(lml, lmr), 0.0), sr = fmax(fmax(lpl, lpr), 0.0);
    double ul[5], ur[5];
    fl_to_cons(gamma, m, l, ul);
    fl_to_cons(gright, m, r, ur);
    for (int v = 0; v < 5; v++) out[v] = sr - sl > 0.0 ? (sr * fl[v] - sl * fr[v] + sl * sr * (ur[v] - ul[v])) / (sr - sl) : 0.0;
}

// Valencia::hllc_side: (D, S_j, E) and their normal fluxes in the face's Eulerian frame, v_n, S_n
__device__ __forceinline__ void fl_hllc_side(double gamma, const double* m, const double* q, int ax, double sqa, double* uu, double* g, double* vn_out, double* sn_out) {
    double u[5];
    fl_to_cons(gamma, m, q, u);
    double d = u[0] / m[MSQ];
    double s[3] = {u[1] / m[MSQ], u[2] / m[MSQ], u[3] / m[MSQ]};
    double e = u[4] / m[MSQ] + d;
    double vn = q[1 + ax] / sqa;
    double sn = 0.0;
    for (int j = 0; j < 3; j++) sn += m[MGI + SYMF[ax][j]] * s[j];
    sn /= sqa;
    g[0] = d * vn; g[1] = s[0] * vn; g[2] = s[1] * vn; g[3] = s[2] * vn; g[4] = sn;
    g[1 + ax] += q[4] / sqa;
    uu[0] = d; uu[1] = s[0]; uu[2] = s[1]; uu[3] = s[2]; uu[4] = e;
    *vn_out = vn;
    *sn_out = sn;
}

// Valencia::hllc: the relativistic HLLC flux of Mignone & Bodo 2005 in the face's Eulerian frame
__device__ __forceinline__ void fl_hllc(double gamma, double gright, const double* m, const double* l, const double* r, int ax, double* out) {
    double fl[5], fr[5], lml, lpl, lmr, lpr;
    fl_flux(gamma, m, l, ax, fl, &lml, &lpl);
    fl_flux(gright, m, r, ax, fr, &lmr, &lpr);
    double sl = fmin(lml, lmr), sr = fmax(lpl, lpr);
    if (sl >= 0.0) { for (int v = 0; v < 5; v++) out[v] = fl[v]; return; }
    if (sr <= 0.0) { for (int v = 0; v < 5; v++) out[v] = fr[v]; return; }
    double sqa = sqrt(m[MGI + SYMF[ax][ax]]);
    double an = m[MAL] * sqa;
    double vface = m[MBE + ax] / an;
    double lam_l = (sl + m[MBE + ax]) / an;
    double lam_r = (sr + m[MBE + ax]) / an;
    double ul[5], gl[5], ur[5], gr[5], vnl, snl, vnr, snr;
    fl_hllc_side(gamma, m, l, ax, sqa, ul, gl, &vnl, &snl);
    fl_hllc_side(gright, m, r, ax, sqa, ur, gr, &vnr, &snr);
    double pl = l[4], pr = r[4];
    double fml = snl * vnl + pl, fmr = snr * vnr + pr;
    double dl = lam_r - lam_l;
    double e_hll = (lam_r * ur[4] - lam_l * ul[4] + gl[4] - gr[4]) / dl;
    double m_hll = (lam_r * snr - lam_l * snl + fml - fmr) / dl;
    double fe_hll = (lam_r * gl[4] - lam_l * gr[4] + lam_r * lam_l * (ur[4] - ul[4])) / dl;
    double fm_hll = (lam_r * fml - lam_l * fmr + lam_r * lam_l * (snr - snl)) / dl;
    double b = e_hll + fm_hll;
    double disc = b * b - 4.0 * fe_hll * m_hll;
    double lc = 2.0 * m_hll / (b + sqrt(fmax(disc, 0.0)));
    double ps = -lc * fe_hll + fm_hll;
    bool left = vface <= lc;
    double lam = left ? lam_l : lam_r, vn = left ? vnl : vnr, p = left ? pl : pr;
    const double* u = left ? ul : ur;
    const double* g = left ? gl : gr;
    double den = lam - lc;
    double w = lam - vn;
    double us[5];
    us[0] = u[0] * w / den;
    for (int j = 0; j < 3; j++) {
        double t = u[1 + j] * w;
        if (j == ax) t += (ps - p) / sqa;
        us[1 + j] = t / den;
    }
    us[4] = (u[4] * w + ps * lc - p * vn) / den;
    double gs[5];
    for (int k = 0; k < 5; k++) gs[k] = g[k] + lam * (us[k] - u[k]) - vface * us[k];
    double c = m[MSQ] * an;
    for (int k = 0; k < 4; k++) out[k] = c * gs[k];
    out[4] = c * (gs[4] - gs[0]);
}

// Valencia::limit_positivity: f blended with the Lax–Friedrichs flux of the cell values so that both cells'
// half-updates of D by 2λ stay at or above 1e-13 of their D
__device__ __forceinline__ double fl_theta(double lo, double hi, double eps) {
    if (hi >= eps) return 1.0;
    if (lo < eps) return 0.0;
    return (lo - eps) / (lo - hi);
}

__device__ __forceinline__ void fl_positivity(double gamma, double gright, const double* m, const double* qb, const double* qc, const double* ub, const double* uc,
                                              int ax, double lambda, double* f) {
    double fb[5], fc[5], lmb, lpb, lmc, lpc;
    fl_flux(gamma, m, qb, ax, fb, &lmb, &lpb);
    fl_flux(gright, m, qc, ax, fc, &lmc, &lpc);
    double amax = fmax(fmax(fmax(fabs(lmb), fabs(lpb)), fabs(lmc)), fabs(lpc));
    double flf[5];
    for (int v = 0; v < 5; v++) flf[v] = 0.5 * (fb[v] + fc[v] - amax * (uc[v] - ub[v]));
    double lam2 = 2.0 * lambda;
    double tb = fl_theta(ub[0] - lam2 * flf[0], ub[0] - lam2 * f[0], 1e-13 * ub[0]);
    double tc = fl_theta(uc[0] + lam2 * flf[0], uc[0] + lam2 * f[0], 1e-13 * uc[0]);
    double th = fmin(tb, tc);
    if (th < 1.0) {
        for (int v = 0; v < 5; v++) f[v] = th * f[v] + (1.0 - th) * flf[v];
    }
}

// Valencia::face_flux_ye: the flux through the face between cells s[2] and s[3] (their metric mb, mc and conserved
// variables ub, uc) along ax by the scheme (rec, riemann, positivity pp), λ = Δt/Δx. With a table, `ys` and `ts`
// the six cells' Y_e and ln T (else NULL): both reconstructed in the density's place
// (fluid_scheme::reconstruct_scalar), each side's state carrying its own (q[5], q[6]), and *fy = F_D · Y_e of the
// upwind side. Returns 1 when the flux was zeroed (not finite; Valencia::face_flux_zeroed; *fy then 0), else 0.
__device__ __forceinline__ int fl_face_flux(double gamma, int rec, int riemann, int pp, const double* mb, const double* mcell, const double* const* s,
                                            const double* ys, const double* ts, const double* ub, const double* uc, int ax, double lambda, double* out, double* fy) {
    double l[7], r[7];
    fl_reconstruct(rec, s, ax, l, r);
    double yl = 0.0, yr = 0.0, tl = 0.0, tr = 0.0;
    if (ys) {
        double t[6][5];
        const double* tp[6];
        double sl[5], sr[5];
        for (int k = 0; k < 6; k++) {
            for (int v = 0; v < 5; v++) t[k][v] = s[k][v];
            t[k][0] = ys[k];
            tp[k] = t[k];
        }
        fl_reconstruct(rec, tp, ax, sl, sr);
        yl = sl[0];
        yr = sr[0];
        for (int k = 0; k < 6; k++) t[k][0] = ts[k];
        fl_reconstruct(rec, tp, ax, sl, sr);
        tl = sl[0];
        tr = sr[0];
    }
    double mf[MSZ];
    fl_mean(mb, mcell, mf);
    bool lin = rec == REC_MC;
    bool lok = l[0] > 0.0 && l[4] > 0.0 && (lin || fl_subluminal(mf, l));
    bool rok = r[0] > 0.0 && r[4] > 0.0 && (lin || fl_subluminal(mf, r));
    if (!lok) for (int v = 0; v < 5; v++) l[v] = s[2][v];
    if (!rok) for (int v = 0; v < 5; v++) r[v] = s[3][v];
    if (ys) {
        if (!lok) { yl = ys[2]; tl = ts[2]; }
        if (!rok) { yr = ys[3]; tr = ts[3]; }
        l[5] = yl; l[6] = tl;
        r[5] = yr; r[6] = tr;
    }
    if (riemann == RS_HLLC) fl_hllc(gamma, gamma, mf, l, r, ax, out);
    else fl_hlle(gamma, gamma, mf, l, r, ax, out);
    if (pp) {
        if (ys) {
            double qb[7], qc[7];
            for (int v = 0; v < 5; v++) { qb[v] = s[2][v]; qc[v] = s[3][v]; }
            qb[5] = ys[2]; qb[6] = ts[2];
            qc[5] = ys[3]; qc[6] = ts[3];
            fl_positivity(gamma, gamma, mf, qb, qc, ub, uc, ax, lambda, out);
        } else {
            fl_positivity(gamma, gamma, mf, s[2], s[3], ub, uc, ax, lambda, out);
        }
    }
    // a flux that is not finite (a state faster than light in the face's metric) is zero (Valencia::face_flux)
    bool finite = true;
    for (int v = 0; v < 5; v++) finite = finite && out[v] - out[v] == 0.0;
    if (!finite) {
        for (int v = 0; v < 5; v++) out[v] = 0.0;
        if (ys) *fy = 0.0;
        return 1;
    }
    if (ys) *fy = out[0] * (out[0] >= 0.0 ? yl : yr);
    return 0;
}

// ---- kernels ----

// The metric quantities at every point from the Z4c state zu (nz fields, field-major); flat in the
// outer two layers (Fluid3d::metric_from with Z4cGrid::adm_with_derivatives / gauge_with_derivatives).
extern "C" __global__ void fluid_metric(const double* __restrict__ zu, double* __restrict__ met, int n, double h) {
    long long npts = (long long)n * n * n;
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npts) return;
    int iz = p % n, iy = (p / n) % n, ix = p / ((long long)n * n);
    double* m = met + p * MSZ;
    bool inner = ix >= 2 && ix + 2 < n && iy >= 2 && iy + 2 < n && iz >= 2 && iz + 2 < n;
    for (int k = 0; k < MSZ; k++) m[k] = 0.0;
    if (inner) {
        long long st[3] = {(long long)n * n, (long long)n, 1};
#define Z(f, off) zu[(long long)(f) * npts + p + (off)]
#define D1(f, a) ((-Z(f, 2 * st[a]) + 8.0 * Z(f, st[a]) - 8.0 * Z(f, -st[a]) + Z(f, -2 * st[a])) / (12.0 * h))
        double chi = Z(F_CHI, 0) < 1e-6 ? 1e-6 : Z(F_CHI, 0);  // z4c_grid::floored_chi (z4c::CHI_FLOOR)
        double ktr = Z(F_KHAT, 0) + 2.0 * Z(F_THETA, 0);
        for (int c = 0; c < 6; c++) m[MG + c] = Z(F_GT + c, 0) / chi;
        for (int c = 0; c < 6; c++) m[MK + c] = Z(F_AT + c, 0) / chi + m[MG + c] * ktr / 3.0;
        for (int a = 0; a < 3; a++) {
            double dchi = D1(F_CHI, a);
            for (int c = 0; c < 6; c++) m[MDG + 6 * a + c] = D1(F_GT + c, a) / chi - Z(F_GT + c, 0) * dchi / (chi * chi);
        }
        m[MAL] = Z(F_ALPHA, 0);
        for (int i = 0; i < 3; i++) m[MBE + i] = Z(F_BETA + i, 0);
        for (int a = 0; a < 3; a++) m[MDA + a] = D1(F_ALPHA, a);
        for (int j = 0; j < 3; j++)
            for (int i = 0; i < 3; i++) m[MDB + 3 * j + i] = D1(F_BETA + i, j);
#undef D1
#undef Z
    } else {
        m[MG + 0] = 1.0; m[MG + 3] = 1.0; m[MG + 5] = 1.0;
        m[MAL] = 1.0;
    }
    fl_inverse(m + MG, m + MGI);
    m[MSQ] = sqrt(fl_det(m + MG));
}

// A failed recovery at point (cell) p, for the error message: the slot keeps the largest 2³¹ − 1 − p, i.e. the
// lowest failing p, the one the processor's scan in index order meets first, whatever order the threads ran in
// (0: none; read back with fluid.rs's failed_point)
__device__ __forceinline__ void fl_note_failure(int* slot, long long p) { atomicMax(slot, (int)(0x7fffffffLL - p)); }

// q = to_prim(u) at every point, the old q as the guess (the atmosphere where excised); err[0] = the lowest
// point of a failed recovery in the matter (fl_note_failure), err[1] = 1 once the excision has acted (Fluid3d::excised)
extern "C" __global__ void fluid_to_prim(const double* __restrict__ u, double* __restrict__ q, const double* __restrict__ met,
                                         int n, double h, double gamma, double rho_atm, const double* __restrict__ atm, double excision_lapse, double excision_radius, int* err) {
    long long npts = (long long)n * n * n;
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npts) return;
    double guess[5], out[5];
    for (int k = 0; k < 5; k++) guess[k] = q[p * 5 + k];
    int why;
    int r = fl_recover(gamma, rho_atm, atm, excision_lapse, excision_radius, p, n, h, met + p * MSZ, u + p * 5, guess, out, &why);
    if (r == 1) {
        fl_note_failure(err, p);
        return;
    }
    if (r == 2) err[1] = 1;
    for (int k = 0; k < 5; k++) q[p * 5 + k] = out[k];
}

// k = du/dt from the primitives q (Fluid3d::rhs after the recovery): interior points 3 .. n − 3; the faces by the
// scheme (rec, riemann, pp: Reconstruction::code, Riemann::code, positivity), λ = Δt/h
extern "C" __global__ void fluid_rhs(const double* __restrict__ u, const double* __restrict__ q, const double* __restrict__ met,
                                     double* __restrict__ k, int n, double h, double gamma, int rec, int riemann, int pp, double lambda) {
    long long npts = (long long)n * n * n;
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npts) return;
    int iz = p % n, iy = (p / n) % n, ix = p / ((long long)n * n);
    double out[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
    int lo = 3, hi = n - 3;
    if (ix >= lo && ix < hi && iy >= lo && iy < hi && iz >= lo && iz < hi) {
        long long st[3] = {(long long)n * n, (long long)n, 1};
        for (int ax = 0; ax < 3; ax++) {
            double face[2][5];
            for (int fi = 0; fi < 2; fi++) {
                int off = fi;
                // cells off − 3 .. off + 2 about the face (MC: off − 2 .. off + 1, the outer two repeated)
                long long idx[6];
                for (int kk = 0; kk < 6; kk++) {
                    int c = rec == REC_MC ? (kk < 1 ? 1 : (kk > 4 ? 4 : kk)) : kk;
                    idx[kk] = p + (long long)(off - 3 + c) * st[ax];
                }
                const double* s[6];
                for (int kk = 0; kk < 6; kk++) s[kk] = q + idx[kk] * 5;
                fl_face_flux(gamma, rec, riemann, pp, met + idx[2] * MSZ, met + idx[3] * MSZ, s, 0, 0, u + idx[2] * 5, u + idx[3] * 5, ax, lambda, face[fi], 0);
            }
            for (int v = 0; v < 5; v++) out[v] -= (face[1][v] - face[0][v]) / h;
        }
        double s[5];
        fl_source(gamma, met + p * MSZ, q + p * 5, u + p * 5, s);
        for (int v = 0; v < 5; v++) out[v] += s[v];
    }
    for (int v = 0; v < 5; v++) k[p * 5 + v] = out[v];
}

// The fluid's stress-energy into the Z4c state's source fields (ρ, S_i, S_ij, S at src, src + 1, …)
extern "C" __global__ void fluid_stress(const double* __restrict__ q, const double* __restrict__ met, double* __restrict__ zu,
                                        int n, int src, double gamma) {
    long long npts = (long long)n * n * n;
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npts) return;
    const double* m = met + p * MSZ;
    const double* qq = q + p * 5;
    double v[3] = {qq[1], qq[2], qq[3]};
    double vl[3];
    fl_lower(m + MG, v, vl);
    double v2 = -0.0;
    for (int i = 0; i < 3; i++) v2 += v[i] * vl[i];
    double h = fl_enthalpy(gamma, qq);
    double e = qq[0] * h / (1.0 - v2);
    const int ci[6] = {0, 0, 0, 1, 1, 2}, cj[6] = {0, 1, 2, 1, 2, 2};
    zu[(long long)src * npts + p] = e - qq[4];
    for (int i = 0; i < 3; i++) zu[(long long)(src + 1 + i) * npts + p] = e * vl[i];
    for (int c = 0; c < 6; c++) zu[(long long)(src + 4 + c) * npts + p] = e * vl[ci[c]] * vl[cj[c]] + qq[4] * m[MG + c];
    zu[(long long)(src + 10) * npts + p] = e * v2 + 3.0 * qq[4];
}

// Fluid3d::update_primitives: q from u at every point; atmosphere cells made consistent
extern "C" __global__ void fluid_update_prim(double* __restrict__ u, double* __restrict__ q, const double* __restrict__ met,
                                             int n, double h, double gamma, double rho_atm, const double* __restrict__ atm, double excision_lapse,
                                             double excision_radius, int* err) {
    long long npts = (long long)n * n * n;
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npts) return;
    const double* m = met + p * MSZ;
    double guess[5], out[5];
    for (int k = 0; k < 5; k++) guess[k] = q[p * 5 + k];
    int why;
    int r = fl_recover(gamma, rho_atm, atm, excision_lapse, excision_radius, p, n, h, m, u + p * 5, guess, out, &why);
    if (r == 1) {
        fl_note_failure(err, p);
        return;
    }
    if (r == 2) err[1] = 1;
    for (int k = 0; k < 5; k++) q[p * 5 + k] = out[k];
    if (out[0] <= fl_point_atm_rho(p, n, h, rho_atm, atm) && out[1] == 0.0 && out[2] == 0.0 && out[3] == 0.0) fl_to_cons(gamma, m, out, u + p * 5);
    else if (why == PATH_RESET) {
        // keep density (fluid3d::keep_density_projection): S and τ from the corrected primitives, D as it was
        double c[5];
        fl_to_cons(gamma, m, out, c);
        for (int k = 1; k < 5; k++) u[p * 5 + k] = c[k];
    }
}

// out = a·x + b·y + c·k (the TVD RK3 combinations of Fluid3d::step and FluidZ4c::step)
extern "C" __global__ void fluid_lin(double* __restrict__ out, const double* __restrict__ x, double a, const double* __restrict__ y,
                                     double b, const double* __restrict__ k, double c, long long len) {
    long long i = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= len) return;
    out[i] = a * x[i] + b * y[i] + c * k[i];
}
