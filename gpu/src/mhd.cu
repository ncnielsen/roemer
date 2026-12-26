// The magnetic field of the cell-centred fluid on the GPU (roadmap 0.10): the kernels of solver::mhd (pointwise
// physics, Palenzuela et al. 2015's recovery with Brent's method) and solver::mhd::block (the staggered field: curl,
// cell fields, faces with the field, electric fields at the edges, the generalized Lorenz gauge), and of
// FluidTree's prolongation and restriction of the magnetic state, written line by line from the Rust so that every
// result equals the processor's bit for bit. Compiled after fluid.cu and fluid_cells.cu, whose device functions and
// layouts it uses. Same rules: Rust `.sum()` starts at -0.0, `let mut x = 0.0` at +0.0, no contraction (fmad off).
//
// A tabulated EOS (EOS_TAB[0] = 2, roadmap 0.10) enters as in fluid_cells.cu: the recovery's `gamma` is the cell's
// Y_e, the states carry Y_e and y = ln T in q[5], q[6] (fl_enthalpy, fl_cs2), D Y_e is advected with the upwind
// face value of Y_e (fl_face_flux), and every kernel that touches it takes (ye, lt, tab).
//
// Layouts (a box of nc cells, n = nc + 1 points per side, nv = n³): the magnetic state [A_x | A_y | A_z | Φ̃], each
// on the vertex lattice (entry (i·n + j)·n + k); the face fields B̃ 3 per vertex-lattice entry; the cell fields 3 per
// cell; the vertex metric VMSZ per point; the face data [axis][cell][FDSZ].

#define VMSZ 11   // VMetric: γ_ij (6), √γ, α, β^i (3)
#define VMG 0
#define VMSQ 6
#define VMAL 7
#define VMBE 8
#define FDSZ 8    // FaceData after the flux: vl (3), vr (3), c+, c-

// Where the points of a box of nc cells (n = nc + 1 points) per side are, as fluid_cells.cu's FC_ macros say it of the cells. With
// FLUID_BLOCKS the numbers after nc are those of the block's cells; it stores one point more per axis than cells, and it owns the
// points of its cells and, beside one of those, the box's last. Where PATCH_IN stands, the numbers of the patch of the parent's points come before
// pnc, the parent's cells per side.
#ifndef FLUID_BLOCKS
#define MH_STORED(n) ((long long)n * n * n)
#define MH_COORDS(p, n) {(int)(p / ((long long)n * n)), (int)((p / n) % n), (int)(p % n)}
#define MH_STRIDES(n) {(long long)n * n, (long long)n, 1}
#define MH_SIDE(a, n) n                                  // stored along axis a
#define MH_FIRST(a) 0                                    // the first of them
#define MH_OWNED(c) true
#define MH_HAS(c, a) true                                // whether the two points above point c across axis a are stored
#define MH_ABOVE_FIRST(c) true                           // whether the points below point c are stored
#define MH_FACE(c, a, w) true                            // whether an owned rate or edge needs the low face of cell c, w cells to the side
#define MH_BOX(n) n                                      // the box as the argument of a function
#define PATCH_IN
#define MH_PARENTS(pn) ((long long)pn * pn * pn)
#define MH_IN_PARENT(i, j, k, pn) (((long long)i * pn + j) * pn + k)
#define VIDX(c) (((long long)(c)[0] * n + (c)[1]) * n + (c)[2])
#define CIDX(c) (((long long)(c)[0] * nc + (c)[1]) * nc + (c)[2])
#else
#define MH_STORED(n) ((long long)(mx + 1) * (my + 1) * (mz + 1))
#define MH_COORDS(p, n) {(int)(p / ((long long)(my + 1) * (mz + 1))) + sx, (int)((p / (mz + 1)) % (my + 1)) + sy, (int)(p % (mz + 1)) + sz}
#define MH_STRIDES(n) {(long long)(my + 1) * (mz + 1), (long long)(mz + 1), 1}
#define MH_SIDE(a, n) (((a) == 0 ? mx : (a) == 1 ? my : mz) + 1)
#define MH_FIRST(a) ((a) == 0 ? sx : (a) == 1 ? sy : sz)
#define MH_OWNED(c) fc_within((c)[0], (c)[1], (c)[2], 0, lx, ly, lz, px + (lx + px == n - 1), py + (ly + py == n - 1), pz + (lz + pz == n - 1))
#define MH_HAS(c, a) (((a) == 0 || (c)[0] < sx + mx) && ((a) == 1 || (c)[1] < sy + my) && ((a) == 2 || (c)[2] < sz + mz))
#define MH_ABOVE_FIRST(c) ((c)[0] > sx && (c)[1] > sy && (c)[2] > sz)
#define MH_FACE(c, a, w) fc_within((c)[0], (c)[1], (c)[2], 0, lx - ((a) == 0 ? 0 : w), ly - ((a) == 1 ? 0 : w), lz - ((a) == 2 ? 0 : w), \
                                   px + ((a) == 0 ? 1 : 2 * w - 1), py + ((a) == 1 ? 1 : 2 * w - 1), pz + ((a) == 2 ? 1 : 2 * w - 1))
#define MH_BOX(n) n, sx, sy, sz, mx, my, mz, lx, ly, lz, px, py, pz
#define MH_PARENTS(pn) ((long long)rx * ry * rz)
#define MH_IN_PARENT(i, j, k, pn) (((long long)((i) - qx) * ry + (j) - qy) * rz + (k) - qz)
#define VIDX(c) (((long long)((c)[0] - sx) * (my + 1) + (c)[1] - sy) * (mz + 1) + (c)[2] - sz)
#define CIDX(c) (((long long)((c)[0] - sx) * my + (c)[1] - sy) * mz + (c)[2] - sz)
#endif

// --- pointwise physics (solver::mhd) ---

// invariants: B_i, B², B·v, v² (sums from +0.0 as the Rust's loops)
__device__ __forceinline__ void mh_invariants(const double* m, const double* q, const double* b, double* vl, double* bl, double* b2, double* bv, double* v2) {
    double v[3] = {q[1], q[2], q[3]};
    fl_lower(m + MG, v, vl);
    double s = 0.0;
    for (int i = 0; i < 3; i++) s += v[i] * vl[i];
    *v2 = s;
    fl_lower(m + MG, b, bl);
    double x = 0.0, y = 0.0;
    for (int i = 0; i < 3; i++) {
        x += b[i] * bl[i];
        y += b[i] * vl[i];
    }
    *b2 = x;
    *bv = y;
}

// Eos::pressure_y: P(ρ, ε) (a table: P(ρ, ε, Y_e), `gamma` the Y_e)
__device__ __forceinline__ double mh_pressure(double gamma, double rho, double eps) {
    if (EOS_TAB[0] == 0.0) return (gamma - 1.0) * rho * eps;
    if (EOS_TAB[0] == 2.0) return eos_tb_pressure_of_eps(rho, eps, gamma);
    double cs2h;
    return eos_hyb_p_cs2h(rho, eps, 0.0, &cs2h);
}

// Valencia::to_cons_mhd
__device__ __forceinline__ void mh_to_cons(double gamma, const double* m, const double* q, const double* b, double* u) {
    double vl[3], bl[3], b2, bv, v2;
    mh_invariants(m, q, b, vl, bl, &b2, &bv, &v2);
    double w2 = 1.0 / (1.0 - v2);
    double h = fl_enthalpy(gamma, q);
    double rhw2 = q[0] * h * w2;
    double d = q[0] * sqrt(w2);
    double em = 0.5 * b2 + 0.5 * (b2 * v2 - bv * bv);
    double sg = m[MSQ];
    u[0] = sg * d;
    for (int j = 0; j < 3; j++) u[1 + j] = sg * (rhw2 + b2) * vl[j] - sg * bv * bl[j];
    u[4] = sg * (rhw2 - q[4] - d + em);
}

// Valencia::flux_mhd
__device__ __forceinline__ void mh_flux(double gamma, const double* m, const double* q, const double* b, int a, double* f, double* lm, double* lp) {
    double u[5];
    mh_to_cons(gamma, m, q, b, u);
    double v[3] = {q[1], q[2], q[3]};
    double vl[3], bl[3], b2, bv, v2r;
    mh_invariants(m, q, b, vl, bl, &b2, &bv, &v2r);
    double vt = m[MAL] * v[a] - m[MBE + a];
    double w2 = 1.0 / (1.0 - v2r);
    double bsq = b2 / w2 + bv * bv;
    double pstar = q[4] + 0.5 * bsq;
    for (int k = 0; k < 5; k++) f[k] = u[k] * vt;
    f[1 + a] += m[MSQ] * m[MAL] * pstar;
    for (int j = 0; j < 3; j++) f[1 + j] -= m[MSQ] * m[MAL] * (bl[j] / w2 + bv * vl[j]) * b[a];
    f[4] += m[MSQ] * m[MAL] * pstar * v[a];
    f[4] -= m[MSQ] * m[MAL] * bv * b[a];
    double v2 = fmin(v2r, 1.0 - 1e-15);
    double h = fl_enthalpy(gamma, q);
    double c2 = fmin(fl_cs2(gamma, q, h), 1.0);
    double va2 = bsq / (q[0] * h + bsq);
    c2 = va2 + c2 * (1.0 - va2);
    double gaa = m[MGI + SYMF[a][a]];
    double root = sqrt(fmax(c2 * (1.0 - v2) * (gaa * (1.0 - v2 * c2) - v[a] * v[a] * (1.0 - c2)), 0.0));
    double den = 1.0 - v2 * c2;
    *lm = m[MAL] / den * (v[a] * (1.0 - c2) - root) - m[MBE + a];
    *lp = m[MAL] / den * (v[a] * (1.0 - c2) + root) - m[MBE + a];
}

// mhd::finite: neither NaN nor ±∞ (x − x == 0; isfinite is not in every device compiler's scope)
__device__ __forceinline__ bool mh_finite(double x) { return x - x == 0.0; }

// mhd::finite_face: the face's flux and speeds all finite
__device__ __forceinline__ bool mh_finite_face(const double* f, double cp, double cm) {
    bool ok = true;
    for (int v = 0; v < 5; v++) ok = ok && mh_finite(f[v]);
    return ok && mh_finite(cp) && mh_finite(cm);
}

// Valencia::hlle_mhd: the flux and the face's speeds (c+, c-)
__device__ __forceinline__ void mh_hlle(double gamma, const double* m, const double* l, const double* r, const double* bl, const double* br, int a, double* out, double* cp, double* cm) {
    double fl[5], fr[5], lml, lpl, lmr, lpr;
    mh_flux(gamma, m, l, bl, a, fl, &lml, &lpl);
    mh_flux(gamma, m, r, br, a, fr, &lmr, &lpr);
    double sl = fmin(fmin(lml, lmr), 0.0), sr = fmax(fmax(lpl, lpr), 0.0);
    double ul[5], ur[5];
    mh_to_cons(gamma, m, l, bl, ul);
    mh_to_cons(gamma, m, r, br, ur);
    for (int v = 0; v < 5; v++) out[v] = sr - sl > 0.0 ? (sr * fl[v] - sl * fr[v] + sl * sr * (ur[v] - ul[v])) / (sr - sl) : 0.0;
    *cp = sr;
    *cm = -sl;
}

// Valencia::limit_positivity_mhd
__device__ __forceinline__ void mh_positivity(double gamma, const double* m, const double* qb, const double* qc, const double* bb, const double* bc, const double* ub,
                                              const double* uc, int a, double lambda, double* f) {
    double fb[5], fc[5], lmb, lpb, lmc, lpc;
    mh_flux(gamma, m, qb, bb, a, fb, &lmb, &lpb);
    mh_flux(gamma, m, qc, bc, a, fc, &lmc, &lpc);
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

// Valencia::stress_up: S^{jk} of fluid and field (9 values, row-major)
__device__ __forceinline__ void mh_stress_up(const double* m, const double* q, const double* b, double rhw2, double w2, double b2, double bv, double* sup) {
    double v[3] = {q[1], q[2], q[3]};
    double w = sqrt(w2);
    double bsq = b2 / w2 + bv * bv;
    double pstar = q[4] + 0.5 * bsq;
    double bp[3];
    for (int j = 0; j < 3; j++) bp[j] = b[j] / w + w * bv * v[j];
    double inert = rhw2 + bsq * w2;
    for (int j = 0; j < 3; j++)
        for (int k = 0; k < 3; k++) sup[3 * j + k] = inert * v[j] * v[k] + pstar * m[MGI + SYMF[j][k]] - bp[j] * bp[k];
}

// Valencia::source_mhd
__device__ __forceinline__ void mh_source(double gamma, const double* m, const double* q, const double* b, const double* u, double* out) {
    double vl[3], bl[3], b2, bv, v2;
    mh_invariants(m, q, b, vl, bl, &b2, &bv, &v2);
    double w2 = 1.0 / (1.0 - v2);
    double h = fl_enthalpy(gamma, q);
    double rhw2 = q[0] * h * w2;
    double sup[9];
    mh_stress_up(m, q, b, rhw2, w2, b2, bv, sup);
    double sg = m[MSQ];
    double d = u[0] / sg, tau = u[4] / sg;
    double s[3] = {u[1] / sg, u[2] / sg, u[3] / sg};
    out[0] = 0.0;
    for (int i = 0; i < 3; i++) {
        double val = -(tau + d) * m[MDA + i];
        for (int k = 0; k < 3; k++) val += s[k] * m[MDB + 3 * i + k];
        for (int j = 0; j < 3; j++)
            for (int k = 0; k < 3; k++) val += 0.5 * m[MAL] * sup[3 * j + k] * m[MDG + 6 * i + SYMF[j][k]];
        out[1 + i] = sg * val;
    }
    double st = 0.0;
    for (int j = 0; j < 3; j++) {
        for (int k = 0; k < 3; k++) st += m[MAL] * sup[3 * j + k] * m[MK + SYMF[j][k]];
        double sj = -0.0;
        for (int k = 0; k < 3; k++) sj += m[MGI + SYMF[j][k]] * s[k];
        st -= sj * m[MDA + j];
    }
    out[4] = sg * st;
}

// Valencia::stress_energy_mhd: E, S_i, S_ij, S (11 values)
__device__ __forceinline__ void mh_stress_energy(double gamma, const double* m, const double* q, const double* b, double* o) {
    double vl[3], bl[3], b2, bv, v2;
    mh_invariants(m, q, b, vl, bl, &b2, &bv, &v2);
    double h = fl_enthalpy(gamma, q);
    double e = q[0] * h / (1.0 - v2);
    double w2 = 1.0 / (1.0 - v2);
    double w = sqrt(w2);
    double bsq = b2 / w2 + bv * bv;
    double pstar = q[4] + 0.5 * bsq;
    double em = 0.5 * b2 + 0.5 * (b2 * v2 - bv * bv);
    double inert = e + bsq * w2;
    double bpl[3];
    for (int j = 0; j < 3; j++) bpl[j] = bl[j] / w + w * bv * vl[j];
    const int ci[6] = {0, 0, 0, 1, 1, 2}, cj[6] = {0, 1, 2, 1, 2, 2};
    o[0] = e - q[4] + em;
    for (int i = 0; i < 3; i++) o[1 + i] = (e + b2) * vl[i] - bv * bl[i];
    for (int c = 0; c < 6; c++) o[4 + c] = inert * vl[ci[c]] * vl[cj[c]] + pstar * m[MG + c] - bpl[ci[c]] * bpl[cj[c]];
    double bp2 = b2 / w2 + 2.0 * bv * bv + w2 * bv * bv * v2;
    o[10] = inert * v2 + 3.0 * pstar - bp2;
}

// The recovery's state at x: (Ŵ, ρ̂, ε̂) (mhd::palenzuela_state)
__device__ __forceinline__ void mh_pstate(double x, double d, double q, double r, double s, double t, double* w, double* rho, double* eps) {
    double xs = x + s;
    double v2 = (x * x * r + (2.0 * x + s) * t * t) / (x * x * xs * xs);
    double hi = 1.0 - 1e-16;
    v2 = v2 < 0.0 ? 0.0 : (v2 > hi ? hi : v2);
    double ww = 1.0 / sqrt(1.0 - v2);
    *w = ww;
    *rho = d / ww;
    *eps = ww - 1.0 + x / ww * (1.0 - ww * ww) + ww * (q - s + t * t / (2.0 * x * x) + s / (2.0 * ww * ww));
}

// Eos::cold_recovery_eps_y (a table: ε(ρ, T_atm, Y_e), `gamma` the Y_e)
__device__ __forceinline__ double mh_cold_eps(double gamma, double rho, double alt) {
    if (EOS_TAB[0] == 0.0) return 1e-6;
    if (EOS_TAB[0] == 2.0) return eos_exp(eos_tb_interp(EOS_Q_LNE, eos_tb_lnpos(rho), alt, gamma)) - EOS_TB[12];
    double ec;
    int i;
    eos_cold(rho, &ec, &i);
    return ec;
}

// the closure eos_at of mhd::palenzuela: (ε, p) at ρ̂ when τ gives ε̂ (cold: the cold recovery's, τ not used)
__device__ __forceinline__ void mh_eos_at(double gamma, int cold, double alt, double rho, double et, double* eps, double* p) {
    if (cold) {
        *eps = mh_cold_eps(gamma, rho, alt);
        *p = eos_cold_recovery_pressure_t(gamma, rho, alt);
    } else {
        *eps = et;
        *p = mh_pressure(gamma, rho, et);
    }
}

// f(x) = x − (1 + ε + p/ρ̂) Ŵ
__device__ __forceinline__ double mh_pf(double gamma, int cold, double alt, double x, double d, double q, double r, double s, double t) {
    double w, rho, et, eps, p;
    mh_pstate(x, d, q, r, s, t, &w, &rho, &et);
    mh_eos_at(gamma, cold, alt, rho, et, &eps, &p);
    return x - (1.0 + eps + p / rho) * w;
}

// mhd::brent on mh_pf; returns 0 and the root in *x, 1 after 200 iterations
__device__ __forceinline__ int mh_brent(double gamma, int cold, double alt, double d, double q, double r, double s, double t, double a0, double b0, double fa0, double fb0, double tol, double* x) {
    double a = a0, b = b0, fa = fa0, fb = fb0;
    double c = b, fc = fb;
    double dd = 0.0, e = 0.0;
    for (int it = 0; it < 200; it++) {
        if ((fb > 0.0 && fc > 0.0) || (fb < 0.0 && fc < 0.0)) {
            c = a;
            fc = fa;
            dd = b - a;
            e = dd;
        }
        if (fabs(fc) < fabs(fb)) {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        double tol1 = 2.0 * 2.220446049250313e-16 * fabs(b) + 0.5 * tol;
        double xm = 0.5 * (c - b);
        if (fabs(xm) <= tol1 || fb == 0.0) {
            *x = b;
            return 0;
        }
        if (fabs(e) >= tol1 && fabs(fa) > fabs(fb)) {
            double ss = fb / fa;
            double p, qq;
            if (a == c) {
                p = 2.0 * xm * ss;
                qq = 1.0 - ss;
            } else {
                double q0 = fa / fc;
                double rr = fb / fc;
                p = ss * (2.0 * xm * q0 * (q0 - rr) - (b - a) * (rr - 1.0));
                qq = (q0 - 1.0) * (rr - 1.0) * (ss - 1.0);
            }
            if (p > 0.0) qq = -qq;
            p = fabs(p);
            double min1 = 3.0 * xm * qq - fabs(tol1 * qq);
            double min2 = fabs(e * qq);
            if (2.0 * p < fmin(min1, min2)) {
                e = dd;
                dd = p / qq;
            } else {
                dd = xm;
                e = dd;
            }
        } else {
            dd = xm;
            e = dd;
        }
        a = b;
        fa = fb;
        b += fabs(dd) > tol1 ? dd : (xm >= 0.0 ? tol1 : -tol1);
        fb = mh_pf(gamma, cold, alt, b, d, q, r, s, t);
    }
    return 1;
}

// mhd::palenzuela: returns 0 with (ρ, ε, p, x), 1 when no root is bracketed or found
__device__ __forceinline__ int mh_palenzuela(double gamma, int cold, double alt, double d, double tau, double s2, double b2, double bs, double* rho, double* eps, double* p, double* xo) {
    double q = tau / d;
    double r = s2 / (d * d);
    double s = b2 / d;
    double t = bs / (d * sqrt(d));
    double least = 1.0 + eos_tau_min(1.0); // Valencia::least_x
    double lo = fmax(1.0 + q - s, least);
    double hi = 2.0 + 2.0 * q - s;
    if (hi <= lo) hi = 2.0 * lo;
    double flo = mh_pf(gamma, cold, alt, lo, d, q, r, s, t);
    double fhi = mh_pf(gamma, cold, alt, hi, d, q, r, s, t);
    int k = 0;
    while (flo * fhi > 0.0 && k < 60) {
        if (flo > 0.0 && lo > least) {
            lo = fmax(0.5 * lo, least);
            flo = mh_pf(gamma, cold, alt, lo, d, q, r, s, t);
        } else {
            hi *= 2.0;
            fhi = mh_pf(gamma, cold, alt, hi, d, q, r, s, t);
        }
        k++;
    }
    // finite: x − x == 0 (false for ±∞ and NaN; isfinite is not in every device compiler's scope)
    if (flo * fhi > 0.0 || !(flo - flo == 0.0) || !(fhi - fhi == 0.0)) return 1;
    double x;
    if (mh_brent(gamma, cold, alt, d, q, r, s, t, lo, hi, flo, fhi, 1e-14 * hi, &x) != 0) return 1;
    double w, et;
    mh_pstate(x, d, q, r, s, t, &w, rho, &et);
    mh_eos_at(gamma, cold, alt, *rho, et, eps, p);
    *xo = x;
    return 0;
}

// Valencia::limit_mhd: IllinoisGRMHD's Lorentz factor cap and pressure limits about P_cold (MhdParams: w_max, plim,
// k_cold); returns whether q changed
__device__ __forceinline__ int mh_limit(double gamma, double rho_atm, const double* m, double* q, double w_max, int plim, double k_cold) {
    int changed = 0;
    double v[3] = {q[1], q[2], q[3]};
    double vl[3];
    fl_lower(m + MG, v, vl);
    double v2 = 0.0;
    for (int i = 0; i < 3; i++) v2 += v[i] * vl[i];
    double v2max = 1.0 - 1.0 / (w_max * w_max);
    if (v2 > v2max) {
        double f = sqrt(v2max / v2);
        for (int i = 1; i < 4; i++) q[i] *= f;
        changed = 1;
    }
    if (plim) {
        double pc = 0.0;
        if (EOS_TAB[0] == 0.0 && k_cold > 0.0) pc = k_cold * eos_pow(q[0], gamma);
        else if (EOS_TAB[0] == 1.0) {
            double ec;
            int i;
            pc = eos_cold(q[0], &ec, &i);
        }
        if (pc > 0.0) {
            if (q[4] < 0.9 * pc) {
                q[4] = 0.9 * pc;
                changed = 1;
            } else if ((q[0] < 100.0 * rho_atm || m[MAL] < COLLAPSED_LAPSE) && q[4] > 100.0 * pc) {
                q[4] = 100.0 * pc;
                changed = 1;
            }
        }
    }
    return changed;
}

// Valencia::to_prim_mhd_t with the local floor rho_atm (a table: `gamma` the cell's Y_e, *lt the y = ln T of the
// result; 0 otherwise). Returns 0, or 1 for a failed recovery inside the matter.
__device__ __forceinline__ int mh_to_prim(double gamma, double rho_atm, double atm_lt0, const double* atm, const double* m, const double* u, const double* b, const double* guess, double* q,
                                          double* lt, double w_max, int plim, double k_cold, int* changed) {
    *changed = 0;
    *lt = 0.0;
    // a state or a field that is not finite has no primitives (mhd::to_prim_mhd_t, review 4.2)
    bool fin = mh_finite(m[MSQ]);
    for (int v = 0; v < 5; v++) fin = fin && mh_finite(u[v]);
    for (int i = 0; i < 3; i++) fin = fin && mh_finite(b[i]);
    if (!fin) return 1;
    double bl[3];
    fl_lower(m + MG, b, bl);
    double b2 = 0.0;
    for (int i = 0; i < 3; i++) b2 += b[i] * bl[i];
    int tab = EOS_TAB[0] == 2.0;
    double atm_lt = tab ? atm_lt0 : 0.0;
    *lt = 0.0;
    if (b2 == 0.0) {
        int why;
        int r = fl_to_prim_why_t(gamma, rho_atm, atm_lt0, atm, m, u, guess, q, &why);
        if (r == 0 && tab && q[0] > 0.0) *lt = eos_tb_lt_recovered(u[0] / m[MSQ], u[4] / m[MSQ], q[0], q[4], gamma);
        return r;
    }
    double reset_below = atm[ATM_RESET] > 0.0 ? atm[ATM_RESET] : 1e4 * rho_atm;
    double cold_below = atm[ATM_COLD] > 0.0 ? atm[ATM_COLD] : 1e6 * rho_atm;
    double p_min = atm[ATM_PFLOOR] > 0.0 ? atm[ATM_PFLOOR] : 1e-16;
    double sg = m[MSQ];
    double s[3] = {u[1] / sg, u[2] / sg, u[3] / sg};
    double d = u[0] / sg, tau = u[4] / sg;
    if (d <= atm[ATM_THR] * rho_atm || tau <= eos_tau_min(d)) { fl_atm_t(gamma, rho_atm, atm_lt0, q); *lt = atm_lt; return 0; }
    double su[3];
    for (int i = 0; i < 3; i++) {
        double a = -0.0;
        for (int j = 0; j < 3; j++) a += m[MGI + SYMF[i][j]] * s[j];
        su[i] = a;
    }
    double s2 = -0.0;
    for (int i = 0; i < 3; i++) s2 += s[i] * su[i];
    double lim = (1.0 - 1e-10) * (tau + d);
    double scale = 1.0;
    if (s2 > lim * lim) {
        scale = lim / sqrt(s2);
        s2 = lim * lim;
    }
    for (int i = 0; i < 3; i++) su[i] = su[i] * scale;
    double bs = 0.0;
    for (int i = 0; i < 3; i++) bs += b[i] * s[i] * scale;
    double rho, eps, p, x;
    int bad = mh_palenzuela(gamma, 0, atm_lt0, d, tau, s2, b2, bs, &rho, &eps, &p, &x);
    double y = 0.0;
    if (bad == 0 && p > 0.0 && (eps >= 0.0 || EOS_TAB[0] != 0.0)) {
        if (tab) y = eos_tb_y_of_eps(rho, eps, gamma);
        p = fmax(p, p_min);
    } else {
        if (d < reset_below) { fl_atm_t(gamma, rho_atm, atm_lt0, q); *lt = atm_lt; return 0; }
        if (d < cold_below || m[MAL] < COLLAPSED_LAPSE) {
            if (mh_palenzuela(gamma, 1, atm_lt0, d, tau, s2, b2, bs, &rho, &eps, &p, &x) != 0) return 1;
            y = atm_lt;
        } else {
            return 1;
        }
    }
    if (rho < rho_atm) { fl_atm_t(gamma, rho_atm, atm_lt0, q); *lt = atm_lt; return 0; }
    *lt = y;
    double z = x * d;
    double e = z + b2;
    double c = bs / z;
    q[0] = rho;
    for (int i = 0; i < 3; i++) q[1 + i] = (su[i] + c * b[i]) / e;
    q[4] = p;
    *changed = mh_limit(gamma, rho_atm, m, q, w_max, plim, k_cold);
    return 0;
}

// --- the staggered field on a box (solver::mhd::block, a cube of nc cells, active lo..hi = g..nc − g) ---

// Block::face_fields: B̃ at every face from A (3 per vertex-lattice entry)
extern "C" __global__ void mh_face_fields(const double* __restrict__ mag, double* __restrict__ bt, BRICK int nc, double h) {
    int n = nc + 1;
    long long nv = MH_STORED(n);
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= nv) return;
    const double* ax = mag;
    const double* ay = mag + nv;
    const double* az = mag + 2 * nv;
    int c[3] = MH_COORDS(p, n);
    double b[3] = {0.0, 0.0, 0.0};
    long long st[3] = MH_STRIDES(n);
    long long u0 = p + st[0], u1 = p + st[1], u2 = p + st[2]; // the entries one up along x, y, z
    if (c[1] < nc && c[2] < nc && MH_HAS(c, 0)) b[0] = (az[u1] - az[p]) / h - (ay[u2] - ay[p]) / h;
    if (c[0] < nc && c[2] < nc && MH_HAS(c, 1)) b[1] = (ax[u2] - ax[p]) / h - (az[u0] - az[p]) / h;
    if (c[0] < nc && c[1] < nc && MH_HAS(c, 2)) b[2] = (ay[u0] - ay[p]) / h - (ax[u1] - ax[p]) / h;
    // (a block leaves out what it cannot know; what the box does not have is 0)
    for (int a = 0; a < 3; a++) {
        bool none = (a != 0 && c[0] >= nc) || (a != 1 && c[1] >= nc) || (a != 2 && c[2] >= nc);
        if (none || MH_HAS(c, a)) bt[p * 3 + a] = b[a];
    }
}

// Block::cell_fields: B^i at every cell (the mean of its two faces over √γ)
extern "C" __global__ void mh_cell_fields(const double* __restrict__ bt, const double* __restrict__ met, double* __restrict__ bc, BRICK int nc) {
    int n = nc + 1;
    long long ncells = FC_STORED(nc);
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells) return;
    int c[3] = FC_COORDS(p, nc);
    double s = met[p * MSZ + MSQ];
    long long v = VIDX(c);
    long long st[3] = MH_STRIDES(n);
    long long up[3] = {v + st[0], v + st[1], v + st[2]};
    for (int a = 0; a < 3; a++) bc[p * 3 + a] = 0.5 * (bt[v * 3 + a] + bt[up[a] * 3 + a]) / s;
}

// CellFluid::vmetric_from (VMSZ per point) from fluid_cells.cu's vertex quantities
extern "C" __global__ void mh_vmetric(const double* __restrict__ vert, double* __restrict__ vm, BRICK int n) {
    long long npts = FC_STORED(n);
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npts) return;
    const double* v = vert + p * VSZ;
    double* o = vm + p * VMSZ;
    for (int c = 0; c < 6; c++) o[VMG + c] = v[VG + c];
    o[VMSQ] = sqrt(fl_det(v + VG));
    o[VMAL] = v[VAL];
    for (int i = 0; i < 3; i++) o[VMBE + i] = v[VBE + i];
}

// CellFluid::recover_at_ye with the field (mh_to_prim in fc_recover's frame; a table, tab = 1: the recovery at
// Y_e = D Y_e / D clamped, *ye_out and *lt_out the cell's primitive Y_e and ln T, the atmosphere's where it became
// atmosphere)
__device__ __forceinline__ int mh_recover(long long p, int nc, double h, double ox, double oy, double oz, const double* fp, const double* m, const double* u, const double* b,
                                          const double* guess, double* q, int tab, double dye, double* ye_out, double* lt_out, const double* lim, int* changed,
                                          const int* cov) { // (p: the cell's index in its box, cov: its own flag)
    *changed = 0;
    double ye = 0.0;
    if (tab) ye = eos_clamp_ye(u[0] > 0.0 ? dye / u[0] : 0.0);
    double gamma = tab ? ye : fp[FP_GAMMA], rho_atm = fc_atm_rho(p, nc, h, ox, oy, oz, fp), radius = fp[FP_EX_RADIUS];
    double atm_ye = tab ? eos_atm_ye(rho_atm) : 0.0;
    double atm_lt = tab ? fc_atm_lt(p, nc, h, ox, oy, oz, fp) : 0.0;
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
    // a metric that is not finite is an error, never reset (CellFluid::recover_path, fc_recover)
    if (!(m[MSQ] - m[MSQ] == 0.0 && m[MAL] - m[MAL] == 0.0)) return 1;
    if (m[MAL] < fp[FP_EX_LAPSE] && inside) { fl_atm_t(gamma, rho_atm, atm_lt, q); *ye_out = atm_ye; *lt_out = atm_lt; return 2; }
    double lt;
    int ch;
    if (mh_to_prim(gamma, rho_atm, atm_lt, fp + FP_ATM, m, u, b, guess, q, &lt, lim[0], (int)lim[1], lim[2], &ch) != 0) {
        if (inside) { fl_atm_t(gamma, rho_atm, atm_lt, q); *ye_out = atm_ye; *lt_out = atm_lt; return 2; }
        // CellFluid::covered (3) and CellFluid::strong_field (4): the atmosphere, counted (main's resets of 16 Dec 2026)
        if (*cov != 0) { fl_atm_t(gamma, rho_atm, atm_lt, q); *ye_out = atm_ye; *lt_out = atm_lt; return 3; }
        if (fp[FP_EX_LAPSE] > 0.0 && (m[MSQ] > fp[FP_STRONG] || near)) { fl_atm_t(gamma, rho_atm, atm_lt, q); *ye_out = atm_ye; *lt_out = atm_lt; return 4; }
        return 1;
    }
    if (q[0] <= rho_atm && q[1] == 0.0 && q[2] == 0.0 && q[3] == 0.0) {
        *ye_out = atm_ye;
        *lt_out = atm_lt;
    } else {
        *ye_out = ye;
        *lt_out = lt;
        *changed = ch;
    }
    return 0;
}

// fc_to_prim with the field (the failing cell as fc_to_prim: fl_note_failure into err[6], folded after the launch); err[2], err[3] count the covered and strong-field resets (cov: CellFluid::covered)
extern "C" __global__ void mh_to_prim_cells(const double* __restrict__ u, double* __restrict__ q, const double* __restrict__ met, const double* __restrict__ bc, BRICK int nc,
                                            double h, double ox, double oy, double oz, const double* __restrict__ fp, int* err,
                                            const double* __restrict__ dye, double* __restrict__ ye, double* __restrict__ lt, int tab, const double* __restrict__ lim,
                                            const int* __restrict__ cov) {
    long long ncells = FC_STORED(nc);
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells || !FC_RECOVERED(p)) return;
    double guess[5], out[5], y = 0.0, t = 0.0;
    for (int k = 0; k < 5; k++) guess[k] = q[p * 5 + k];
    int ch;
    int r = mh_recover(FC_IN_BOX(p, nc), nc, h, ox, oy, oz, fp, met + p * MSZ, u + p * 5, bc + p * 3, guess, out, tab, tab ? dye[p] : 0.0, &y, &t, lim, &ch, cov + p);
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

// fc_ghost_check with the field (Valencia::recovers with `b`)
extern "C" __global__ void mh_ghost_check(const double* __restrict__ u, const double* __restrict__ q, const double* __restrict__ met, const double* __restrict__ bc, BRICK int nc,
                                          double h, double ox, double oy, double oz, const double* __restrict__ fp, int ghost,
                                          const double* __restrict__ dye, int tab, int* code, int bit) {
    FC_NEW_CODE(code, bit)
    int c[3];
    long long p = fc_ghost_cell(FC_BOX(nc), ghost, c);
    if (p < 0) return;
    const long long st[3] = FC_STRIDES(nc);
    if (!fc_try_ghost(code, p, c, st, bit)) return;
    const double *up = u + p * 5, *b = bc + p * 3, *m = met + p * MSZ;
    double gamma = tab ? eos_clamp_ye(up[0] > 0.0 ? dye[p] / up[0] : 0.0) : fp[FP_GAMMA];
    double rho_atm = fc_atm_rho(FC_IN_BOX(p, nc), nc, h, ox, oy, oz, fp);
    double bl[3], b2 = 0.0, bs = 0.0;
    fl_lower(m + MG, b, bl);
    for (int i = 0; i < 3; i++) b2 += b[i] * bl[i];
    bool ok;
    if (b2 != 0.0) {
        double d, tau, s[3], s2, rho, eps, pr, x;
        int r = fl_recovers_first(rho_atm, fp + FP_ATM, m, up, &d, &tau, s, &s2);
        ok = r == 1;
        if (r == 2) {
            for (int i = 0; i < 3; i++) bs += b[i] * s[i];
            ok = mh_palenzuela(gamma, 0, 0.0, d, tau, s2, b2, bs, &rho, &eps, &pr, &x) == 0 && pr > 0.0 && (eps >= 0.0 || EOS_TAB[0] != 0.0);
        }
    } else {
        ok = fl_recovers(gamma, rho_atm, fp + FP_ATM, m, up, q[p * 5 + 4]);
    }
    if (!ok) code[p] |= bit;
}

// fc_update_prim with the field (atmosphere cells made consistent with their field)
extern "C" __global__ void mh_update_prim(double* __restrict__ u, double* __restrict__ q, const double* __restrict__ met, const double* __restrict__ bc, BRICK int nc,
                                          double h, double ox, double oy, double oz, const double* __restrict__ fp, int* err,
                                          double* __restrict__ dye, double* __restrict__ ye, double* __restrict__ lt, int tab, const double* __restrict__ lim,
                                          const int* __restrict__ cov) {
    long long ncells = FC_STORED(nc);
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells || !FC_RECOVERED(p)) return;
    const double* m = met + p * MSZ;
    double guess[5], out[7], y = 0.0, t = 0.0;
    for (int k = 0; k < 5; k++) guess[k] = q[p * 5 + k];
    int ch;
    int r = mh_recover(FC_IN_BOX(p, nc), nc, h, ox, oy, oz, fp, m, u + p * 5, bc + p * 3, guess, out, tab, tab ? dye[p] : 0.0, &y, &t, lim, &ch, cov + p);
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
    if (ch || (out[0] <= fc_atm_rho(FC_IN_BOX(p, nc), nc, h, ox, oy, oz, fp) && out[1] == 0.0 && out[2] == 0.0 && out[3] == 0.0)) {
        mh_to_cons(fp[FP_GAMMA], m, out, bc + p * 3, u + p * 5);
        if (tab) dye[p] = u[p * 5] * y;
    }
}

// block::reconstruct_scalar
__device__ __forceinline__ void mh_rec1(int rec, const double* f, double chi_l, double chi_r, double* l, double* r) {
    if (rec == REC_MC) {
        *l = f[2] + 0.5 * fl_mc(f[1], f[2], f[3]);
        *r = f[3] - 0.5 * fl_mc(f[2], f[3], f[4]);
    } else if (rec == REC_WENOZ) {
        *l = fl_weno_z(f[0], f[1], f[2], f[3], f[4]);
        *r = fl_weno_z(f[5], f[4], f[3], f[2], f[1]);
    } else if (rec == REC_MP5) {
        *l = fl_mp5(f[0], f[1], f[2], f[3], f[4]);
        *r = fl_mp5(f[5], f[4], f[3], f[2], f[1]);
    } else {
        double qm, qp;
        fl_ppm(f[0], f[1], f[2], f[3], f[4], chi_l, &qm, &qp);
        *l = qp;
        fl_ppm(f[1], f[2], f[3], f[4], f[5], chi_r, &qm, &qp);
        *r = qm;
    }
}

// Block::faces_along for every axis: thread t = axis·ncells + p, the face below cell p along the axis, in the
// range the electric fields need; the flux into faces [axis][cell][5] (zero elsewhere), the rest into fd
extern "C" __global__ void mh_faces(const double* __restrict__ u, const double* __restrict__ q, const double* __restrict__ met, const double* __restrict__ bc,
                                    const double* __restrict__ bt, double* __restrict__ faces, double* __restrict__ fd, BRICK int nc, double gamma, int ghost, int rec, int pp, double lambda,
                                    const double* __restrict__ ye, const double* __restrict__ lt, double* __restrict__ faces_ye, int tab) {
    int n = nc + 1;
    long long ncells = FC_STORED(nc);
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= 3 * ncells) return;
    int a = t / ncells;
    long long p = t % ncells;
    int c[3] = FC_COORDS(p, nc);
    int lo = ghost, hi = nc - ghost;
    int w = rec == REC_MC ? 2 : 3;
    bool lin = rec == REC_MC;
    if (!MH_FACE(c, a, w)) return;
    bool ok = true;
    for (int x = 0; x < 3; x++) ok = ok && (x == a ? (c[x] >= lo && c[x] <= hi) : (c[x] + w >= lo && c[x] < hi + w));
    double* out = faces + t * 5;
    double* o2 = fd + t * FDSZ;
    if (!ok) {
        for (int v = 0; v < 5; v++) out[v] = 0.0;
        for (int v = 0; v < FDSZ; v++) o2[v] = 0.0;
        if (tab) faces_ye[t] = 0.0;
        return;
    }
    long long st[3] = FC_STRIDES(nc);
    long long idx[6];
    for (int kk = 0; kk < 6; kk++) {
        int k = lin ? (kk < 1 ? 1 : (kk > 4 ? 4 : kk)) : kk;
        idx[kk] = p + (long long)k * st[a] - 3 * st[a];
    }
    const double* s[6];
    for (int kk = 0; kk < 6; kk++) s[kk] = q + idx[kk] * 5;
    double l[7], r[7];
    fl_reconstruct(rec, s, a, l, r);
    // a table: Y_e and ln T reconstructed in the density's place (fluid_scheme::reconstruct_scalar, as fl_face_flux)
    double ys[6], ts[6], yl = 0.0, yr = 0.0, tl = 0.0, tr = 0.0;
    if (tab) {
        double tt[6][5];
        const double* tp[6];
        double sl[5], sr[5];
        for (int k = 0; k < 6; k++) {
            ys[k] = ye[idx[k]];
            ts[k] = lt[idx[k]];
            for (int v = 0; v < 5; v++) tt[k][v] = s[k][v];
            tt[k][0] = ys[k];
            tp[k] = tt[k];
        }
        fl_reconstruct(rec, tp, a, sl, sr);
        yl = sl[0];
        yr = sr[0];
        for (int k = 0; k < 6; k++) tt[k][0] = ts[k];
        fl_reconstruct(rec, tp, a, sl, sr);
        tl = sl[0];
        tr = sr[0];
    }
    double chl = 1.0, chr = 1.0;
    if (rec == REC_PPM) {
        int ax1 = 1 + a;
        chl = fl_ppm_flattening(s[0][4], s[1][4], s[2][4], s[3][4], s[4][4], s[2][ax1], s[3][ax1]);
        chr = fl_ppm_flattening(s[1][4], s[2][4], s[3][4], s[4][4], s[5][4], s[3][ax1], s[4][ax1]);
    }
    double mf[MSZ];
    fl_mean(met + idx[2] * MSZ, met + idx[3] * MSZ, mf);
    bool lok = l[0] > 0.0 && l[4] > 0.0 && (lin || fl_subluminal(mf, l));
    bool rok = r[0] > 0.0 && r[4] > 0.0 && (lin || fl_subluminal(mf, r));
    if (!lok) for (int v = 0; v < 5; v++) l[v] = s[2][v];
    if (!rok) for (int v = 0; v < 5; v++) r[v] = s[3][v];
    if (tab) {
        if (!lok) { yl = ys[2]; tl = ts[2]; }
        if (!rok) { yr = ys[3]; tr = ts[3]; }
        l[5] = yl; l[6] = tl;
        r[5] = yr; r[6] = tr;
    }
    double bn = bt[VIDX(c) * 3 + a] / mf[MSQ];
    double fl[3], fr[3];
    for (int x = 0; x < 3; x++) {
        if (x == a) {
            fl[x] = bn;
            fr[x] = bn;
        } else {
            double vals[6];
            for (int k = 0; k < 6; k++) vals[k] = bc[idx[k] * 3 + x];
            double xl, xr;
            mh_rec1(rec, vals, chl, chr, &xl, &xr);
            fl[x] = lok ? xl : bc[idx[2] * 3 + x];
            fr[x] = rok ? xr : bc[idx[3] * 3 + x];
        }
    }
    double cp, cm;
    mh_hlle(gamma, mf, l, r, fl, fr, a, out, &cp, &cm);
    if (pp) {
        double qb[7], qc[7];
        for (int v = 0; v < 5; v++) { qb[v] = s[2][v]; qc[v] = s[3][v]; }
        qb[5] = tab ? ys[2] : 0.0; qb[6] = tab ? ts[2] : 0.0;
        qc[5] = tab ? ys[3] : 0.0; qc[6] = tab ? ts[3] : 0.0;
        mh_positivity(gamma, mf, qb, qc, bc + idx[2] * 3, bc + idx[3] * 3, u + idx[2] * 5, u + idx[3] * 5, a, lambda, out);
    }
    // a face whose flux or speeds are not finite: no flux, nothing for the electric fields (Block::faces_along)
    if (!mh_finite_face(out, cp, cm)) {
        for (int v = 0; v < 5; v++) out[v] = 0.0;
        for (int v = 0; v < FDSZ; v++) o2[v] = 0.0;
        if (tab) faces_ye[t] = 0.0;
        return;
    }
    if (tab) faces_ye[t] = out[0] * (out[0] >= 0.0 ? yl : yr);
    for (int k = 0; k < 3; k++) {
        o2[k] = l[1 + k];
        o2[3 + k] = r[1 + k];
    }
    o2[6] = cp;
    o2[7] = cm;
}

// Block::rates, the conserved variables: flux differences and the sources with the field, on the active cells
extern "C" __global__ void mh_rhs(const double* __restrict__ u, const double* __restrict__ q, const double* __restrict__ met, const double* __restrict__ bc,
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
        mh_source(gamma, met + p * MSZ, qq, bc + p * 3, u + p * 5, s);
        for (int v = 0; v < 5; v++) o[v] += s[v];
    }
    for (int v = 0; v < 5; v++) k[p * 5 + v] = o[v];
    if (tab) kye[p] = oy;
}

// Block::rates, the scalar G = αΦ − β^j A_j at the active vertices (zero elsewhere)
extern "C" __global__ void mh_gauge(const double* __restrict__ mag, const double* __restrict__ vm, double* __restrict__ g, BRICK int nc, int ghost) {
    int n = nc + 1;
    long long nv = MH_STORED(n);
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= nv) return;
    int c[3] = MH_COORDS(p, n);
    int lo = ghost, hi = nc - ghost;
    bool act = true;
    for (int a = 0; a < 3; a++) act = act && c[a] >= lo && c[a] <= hi;
    if (!act) {
        g[p] = 0.0;
        return;
    }
    if (!MH_ABOVE_FIRST(c)) return;
    const double* m = vm + p * VMSZ;
    double s = m[VMAL] * mag[3 * nv + p] / m[VMSQ];
    long long st[3] = MH_STRIDES(n);
    for (int j = 0; j < 3; j++) s -= m[VMBE + j] * (0.5 * (mag[j * nv + p - st[j]] + mag[j * nv + p]));
    g[p] = s;
}

// Block::rates, the electric fields: thread t = c·nv + p, the rate of A_c at the active c-edge p (zero elsewhere)
extern "C" __global__ void mh_emf(const double* __restrict__ fd, const double* __restrict__ bt, const double* __restrict__ vm, const double* __restrict__ g,
                                  double* __restrict__ kmag, BRICK int nc, double h, int ghost, int rec) {
    int n = nc + 1;
    long long nv = MH_STORED(n);
    long long ncells = FC_STORED(nc);
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= 3 * nv) return;
    int cax = t / nv;
    long long p = t % nv;
    int e[3] = MH_COORDS(p, n);
    if (!MH_OWNED(e)) return;
    int lo = ghost, hi = nc - ghost;
    bool ok = true;
    for (int x = 0; x < 3; x++) ok = ok && (x == cax ? (e[x] >= lo && e[x] < hi) : (e[x] >= lo && e[x] <= hi));
    if (!ok) {
        kmag[t] = 0.0;
        return;
    }
    int a = (cax + 1) % 3, b = (cax + 2) % 3;
    bool lin = rec == REC_MC;
    // the entry e shifted by (da, db) along (a, b)
#define AT(o, da, db) do { o[0] = e[0]; o[1] = e[1]; o[2] = e[2]; o[a] += (da); o[b] += (db); } while (0)
    double vel[2][2][2]; // [X][Y][component a or b]
    for (int xi = 0; xi < 2; xi++) {
        for (int ci = 0; ci < 2; ci++) {
            int comp = ci == 0 ? a : b;
            double vals[6];
            for (int k = 0; k < 6; k++) {
                int kk = (lin ? (k < 1 ? 1 : (k > 4 ? 4 : k)) : k) - 3;
                int x[3];
                AT(x, 0, kk);
                const double* f = fd + ((long long)a * ncells + CIDX(x)) * FDSZ;
                vals[k] = xi == 0 ? f[comp] : f[3 + comp];
            }
            double yl, yr;
            mh_rec1(rec, vals, 1.0, 1.0, &yl, &yr);
            vel[xi][0][ci] = yl;
            vel[xi][1][ci] = yr;
        }
    }
    double bb[6], ba[6];
    for (int k = 0; k < 6; k++) {
        int kk = (lin ? (k < 1 ? 1 : (k > 4 ? 4 : k)) : k) - 3;
        int x[3];
        AT(x, kk, 0);
        bb[k] = bt[VIDX(x) * 3 + b];
        AT(x, 0, kk);
        ba[k] = bt[VIDX(x) * 3 + a];
    }
    double bb_l, bb_r, ba_l, ba_r;
    mh_rec1(rec, bb, 1.0, 1.0, &bb_l, &bb_r);
    mh_rec1(rec, ba, 1.0, 1.0, &ba_l, &ba_r);
    int x1[3], x2[3];
    AT(x1, 0, -1);
    AT(x2, 0, 0);
    const double* f1 = fd + ((long long)a * ncells + CIDX(x1)) * FDSZ;
    const double* f2 = fd + ((long long)a * ncells + CIDX(x2)) * FDSZ;
    double cpa = fmax(f1[6], f2[6]), cma = fmax(f1[7], f2[7]);
    AT(x1, -1, 0);
    const double* g1 = fd + ((long long)b * ncells + CIDX(x1)) * FDSZ;
    const double* g2 = fd + ((long long)b * ncells + CIDX(x2)) * FDSZ;
    double cpb = fmax(g1[6], g2[6]), cmb = fmax(g1[7], g2[7]);
#undef AT
    long long st[3] = MH_STRIDES(n);
    long long pu = p + st[cax];
    const double* m0 = vm + p * VMSZ;
    const double* m1 = vm + pu * VMSZ;
    double alpha = 0.5 * (m0[VMAL] + m1[VMAL]);
    double beta_a = 0.5 * (m0[VMBE + a] + m1[VMBE + a]), beta_b = 0.5 * (m0[VMBE + b] + m1[VMBE + b]);
    double bsx[2] = {bb_l, bb_r}, bsy[2] = {ba_l, ba_r};
    double ex[2][2];
    for (int x = 0; x < 2; x++)
        for (int y = 0; y < 2; y++) {
            double va = alpha * vel[x][y][0] - beta_a;
            double vb = alpha * vel[x][y][1] - beta_b;
            ex[x][y] = -(va * bsx[x] - vb * bsy[y]);
        }
    double sa = cpa + cma, sb = cpb + cmb;
    double emf;
    if (sa > 0.0 && sb > 0.0)
        emf = (cpa * cpb * ex[0][0] + cpa * cmb * ex[0][1] + cma * cpb * ex[1][0] + cma * cmb * ex[1][1]) / (sa * sb) + cpa * cma / sa * (bb_r - bb_l) - cpb * cmb / sb * (ba_r - ba_l);
    else
        emf = 0.25 * (ex[0][0] + ex[0][1] + ex[1][0] + ex[1][1]);
    if (!mh_finite(emf)) emf = 0.0;
    double rate = -emf - (g[pu] - g[p]) / h;
    kmag[t] = mh_finite(rate) ? rate : 0.0;
}

// the flux α√γ γ^{jm} A_m at the j-edge e (Block::rates' edge_flux)
__device__ __forceinline__ double mh_edge_flux(const double* mag, const double* vm, BRICK int n, long long nv, int j, const int* e) {
    long long st[3] = MH_STRIDES(n);
    long long pe = VIDX(e);
    const double* m0 = vm + pe * VMSZ;
    const double* m1 = vm + (pe + st[j]) * VMSZ;
    double gm[6], gi[6];
    for (int k = 0; k < 6; k++) gm[k] = 0.5 * (m0[VMG + k] + m1[VMG + k]);
    fl_inverse(gm, gi);
    double sq = sqrt(fl_det(gm));
    double alpha = 0.5 * (m0[VMAL] + m1[VMAL]);
    double s = 0.0;
    for (int mm = 0; mm < 3; mm++) {
        double am;
        if (mm == j) {
            am = mag[mm * nv + pe];
        } else {
            double tt = 0.0;
            for (int dm = 0; dm < 2; dm++)
                for (int dj = 0; dj < 2; dj++) {
                    int x[3] = {e[0], e[1], e[2]};
                    x[mm] = x[mm] + dm - 1;
                    x[j] += dj;
                    tt += mag[mm * nv + VIDX(x)];
                }
            am = 0.25 * tt;
        }
        s += gi[SYMF[j][mm]] * am;
    }
    return alpha * sq * s;
}

// Block::rates, the gauge: the rate of Φ̃ at the active vertices (zero elsewhere), into kmag + 3 nv
extern "C" __global__ void mh_phi(const double* __restrict__ mag, const double* __restrict__ vm, double* __restrict__ kmag, BRICK int nc, double h, int ghost, double xi) {
    int n = nc + 1;
    long long nv = MH_STORED(n);
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= nv) return;
    int c[3] = MH_COORDS(p, n);
    if (!MH_OWNED(c)) return;
    int lo = ghost, hi = nc - ghost;
    bool act = true;
    for (int a = 0; a < 3; a++) act = act && c[a] >= lo && c[a] <= hi;
    if (!act) {
        kmag[3 * nv + p] = 0.0;
        return;
    }
    const double* m = vm + p * VMSZ;
    double r = 0.0;
    for (int j = 0; j < 3; j++) {
        int le[3] = {c[0], c[1], c[2]};
        le[j] -= 1;
        r -= (mh_edge_flux(mag, vm, MH_BOX(n), nv, j, c) - mh_edge_flux(mag, vm, MH_BOX(n), nv, j, le)) / h;
    }
    long long st[3] = MH_STRIDES(n);
#define FB(j, d) (vm[(p + (long long)(d) * st[j]) * VMSZ + VMBE + (j)] * mag[3 * nv + p + (long long)(d) * st[j]])
    for (int j = 0; j < 3; j++) {
        double d = m[VMBE + j] < 0.0 ? (FB(j, -2) - 4.0 * FB(j, -1) + 3.0 * FB(j, 0)) / (2.0 * h) : (-FB(j, 2) + 4.0 * FB(j, 1) - 3.0 * FB(j, 0)) / (2.0 * h);
        r += d;
    }
#undef FB
    kmag[3 * nv + p] = r - xi * m[VMAL] * mag[3 * nv + p];
}

// CellFluid::stress_energy_points with the field, first half (11 per cell)
extern "C" __global__ void mh_stress_cells(const double* __restrict__ q, const double* __restrict__ met, const double* __restrict__ bc, double* __restrict__ cs, BRICK int nc, double gamma,
                                           const double* __restrict__ ye, const double* __restrict__ lt, int tab) {
    long long ncells = FC_STORED(nc);
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells) return;
    double qq[7];
    for (int v = 0; v < 5; v++) qq[v] = q[p * 5 + v];
    qq[5] = tab ? ye[p] : 0.0;
    qq[6] = tab ? lt[p] : 0.0;
    mh_stress_energy(gamma, met + p * MSZ, qq, bc + p * 3, cs + p * 11);
}

// fluid_tree::mag_weights: along A_k's axis the line-averaged third-order weights, on vertices injection or the cubic
// Lagrange weights (linear where the four points would leave the parent); returns their number
__device__ __forceinline__ int mh_weights(int ci, int base, int staggered, int n, int* wi, double* ww) {
    if (staggered) {
        double sgn = ci % 2 == 1 ? 0.125 : -0.125;
        wi[0] = base; ww[0] = 1.0;
        wi[1] = base + 1; ww[1] = sgn;
        wi[2] = base - 1; ww[2] = -sgn;
        return 3;
    }
    if (ci % 2 == 0) {
        wi[0] = base; ww[0] = 1.0;
        return 1;
    }
    if (base >= 1 && base + 2 < n) {
        wi[0] = base - 1; ww[0] = -1.0 / 16.0;
        wi[1] = base; ww[1] = 9.0 / 16.0;
        wi[2] = base + 1; ww[2] = 9.0 / 16.0;
        wi[3] = base + 2; ww[3] = -1.0 / 16.0;
        return 4;
    }
    wi[0] = base; ww[0] = 0.5;
    wi[1] = base + 1; ww[1] = 0.5;
    return 2;
}

// The entry of this thread: component k (0–2: A_k, 3: Φ̃), point c and its place; −1 without one. Component k has nc entries
// along axis k and nc + 1 along the others (fluid_tree's mag_entry); wanted are the inactive ones. The whole box: one thread for each
#ifndef FLUID_BLOCKS
__device__ __forceinline__ long long mh_ghost_entry(int nc, int ghost, int* k, int* c) {
    int n = nc + 1;
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    long long edges = band_count(nc, n, n, ghost); // the inactive entries of each A_a; the rest of the threads are Φ̃'s
    if (t >= 3 * edges + band_count(n, n, n, ghost)) return -1;
    *k = t < 3 * edges ? (int)(t / edges) : 3;
    band_point(t - *k * edges, *k == 0 ? nc : n, *k == 1 ? nc : n, *k == 2 ? nc : n, ghost, c);
    return ((long long)c[0] * n + c[1]) * n + c[2];
}
#else // a block: one thread per stored point and component
__device__ __forceinline__ long long mh_ghost_entry(BRICK int nc, int ghost, int* k, int* c) {
    int n = nc + 1;
    long long nv = MH_STORED(n), t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= 4 * nv) return -1;
    *k = t / nv;
    long long p = t % nv;
    const int at[3] = MH_COORDS(p, n);
    bool exists = true, active = true;
    for (int a = 0; a < 3; a++) {
        c[a] = at[a];
        int last = a == *k ? nc - 1 : nc;
        exists = exists && at[a] <= last;
        active = active && at[a] >= ghost && at[a] <= last - ghost;
    }
    return !exists || active || !MH_OWNED(c) ? -1 : p;
}
#endif

// FluidTree::fill_ghosts for the magnetic state: every existing, inactive entry (k·nv + p) of a refined box from its
// parent's state at the time weights (fluid_tree::prolong_mag)
extern "C" __global__ void mh_ghosts(double* __restrict__ mag, BRICK int nc, const double* __restrict__ m_old, const double* __restrict__ m_new, PATCH_IN int pnc, int offx, int offy, int offz,
                                     double w_old, double w_new, int ghost) {
    int n = nc + 1, pn = pnc + 1;
    long long nv = MH_STORED(n), pnv = MH_PARENTS(pn);
    int k, c[3];
    long long p = mh_ghost_entry(FC_BOX(nc), ghost, &k, c);
    if (p < 0) return;
    int off[3] = {offx, offy, offz};
    int wi[3][4];
    double ww[3][4];
    int len[3];
    for (int a = 0; a < 3; a++) len[a] = mh_weights(c[a], off[a] + c[a] / 2, a == k, pn, wi[a], ww[a]);
    double s = 0.0;
    for (int x = 0; x < len[0]; x++)
        for (int y = 0; y < len[1]; y++)
            for (int z = 0; z < len[2]; z++) {
                long long q = MH_IN_PARENT(wi[0][x], wi[1][y], wi[2][z], pn);
                double pm = w_old * m_old[k * pnv + q] + w_new * m_new[k * pnv + q];
                s += ww[0][x] * ww[1][y] * ww[2][z] * pm;
            }
    mag[k * nv + p] = s;
}

// FluidTree::restrict for the magnetic state: thread t over the (m + 1)³ parent vertices the child covers (index
// base + 1 + i per axis, base = off + g/2 − 1): Φ̃ by injection, A_a the mean of the two child edges (not at i = m)
extern "C" __global__ void mh_restrict(double* __restrict__ pmag, const double* __restrict__ cmag, int pnc, int cnc, int offx, int offy, int offz, int m, int ghost) {
    long long cnt = (long long)(m + 1) * (m + 1) * (m + 1);
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= cnt) return;
    int ii[3] = {(int)(t / ((long long)(m + 1) * (m + 1))), (int)((t / (m + 1)) % (m + 1)), (int)(t % (m + 1))};
    int n = cnc + 1, pn = pnc + 1;
    long long nv = (long long)n * n * n, pnv = (long long)pn * pn * pn;
    int b = ghost / 2;
    int off[3] = {offx, offy, offz};
    int ci[3], pc[3];
    for (int a = 0; a < 3; a++) {
        ci[a] = ghost + 2 * ii[a];
        pc[a] = off[a] + b + ii[a];
    }
    long long pv = ((long long)pc[0] * pn + pc[1]) * pn + pc[2];
    long long cv = ((long long)ci[0] * n + ci[1]) * n + ci[2];
    pmag[3 * pnv + pv] = cmag[3 * nv + cv];
    long long st[3] = {(long long)n * n, (long long)n, 1};
    for (int a = 0; a < 3; a++) {
        if (ii[a] == m) continue;
        pmag[a * pnv + pv] = 0.5 * (cmag[a * nv + cv] + cmag[a * nv + cv + st[a]]);
    }
}

// fluid_tree::extrapolate_mag, one step: layer m of side (0: +, 1: −) along axis a, every component; thread
// t = (k·n + jb)·n + jc over the face (entries outside a component's lattice skip); gradient: A_a itself constant
extern "C" __global__ void mh_extrapolate(double* __restrict__ mag, BRICK int nc, int g, int m, int side, int a, int gradient) {
    int n = nc + 1;
    long long nv = MH_STORED(n);
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    int b = (a + 1) % 3, c = (a + 2) % 3;
    const int nb = MH_SIDE(b, n), nd = MH_SIDE(c, n);
    if (t >= 4LL * nb * nd) return;
    int k = t / ((long long)nb * nd), jb = MH_FIRST(b) + (t / nd) % nb, jc = MH_FIRST(c) + t % nd;
    int la = a == k ? nc : n, lb = b == k ? nc : n, lc = c == k ? nc : n;
    if (jb >= lb || jc >= lc) return;
    int dst, i1, i2;
    if (side == 0) {
        int last = la - 1 - g;
        dst = last + m; i1 = last + m - 1; i2 = last + m - 2;
    } else {
        dst = g - m; i1 = g - m + 1; i2 = g - m + 2;
    }
    int x[3];
    x[b] = jb;
    x[c] = jc;
    x[a] = dst;
    if (!MH_OWNED(x)) return;
    long long pd = k * nv + VIDX(x);
    x[a] = i1;
    long long p1 = k * nv + VIDX(x);
    x[a] = i2;
    long long p2 = k * nv + VIDX(x);
    mag[pd] = gradient && k == a ? mag[p1] : 2.0 * mag[p1] - mag[p2];
}

#undef VIDX
#undef CIDX
