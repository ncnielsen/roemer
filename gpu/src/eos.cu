// The fluid's equation of state on the GPU (roadmap 5e): the device functions of numerical_relativity::eos, written
// line by line from the Rust so that every value equals the processor's bit for bit (no contraction: fmad off /
// -ffp-contract=off). The fluid kernels (fluid.cu) call them with their `gamma` argument: for the Γ-law (EOS_TAB[0]
// = 0, the default of a freshly loaded module) they are the expressions of fluid.cu before 0.9; for a piecewise
// polytrope with a thermal part (EOS_TAB[0] = 1) they read the table, which the host writes with the kernel eos_set
// (Eos::table: kind, pieces, Γ_th, dividing densities, K_i, Γ_i, a_i).
//
// The powers ρ^Γ use eos_pow (a logarithm by the atanh series and an exponential by its Taylor series, from
// additions, multiplications, divisions and bit operations only), as eos::pow: the library pow functions of the
// processor and the GPU differ in the last bits.
//
// A tabulated nuclear EOS (EOS_TAB[0] = 2, roadmap 0.10; numerical_relativity::eos::tabulated): EOS_TAB[1] = ln T
// of the atmosphere, EOS_TAB[2] its Y_e (negative: β-equilibrium); the table itself (Table::data: header, axes,
// node values, Y_e^β) is a device array whose address the host writes with eos_set_table. A table has no Γ: the
// functions here that take `gamma` read it as the state's electron fraction (the recovery and the cold recovery,
// called with the cell's Y_e), and the fluid's states carry Y_e and y = ln T in q[5], q[6] (fluid.cu's
// fl_enthalpy, fl_cs2 call eos_h_t, eos_cs2_t: ε from (ρ, T, Y_e), no inversion).
//
// This file also compiles as C++ (EOS_HOST defined), to check the arithmetic against the Rust on the processor
// (the test eos_cuda_source_matches_the_rust_on_the_processor, gpu/src/eos.rs).

#define EOS_MAXP 8
#define EOS_TAB_LEN (3 + (EOS_MAXP - 1) + 3 * EOS_MAXP)
#define EOS_RHO 3
#define EOS_K (3 + EOS_MAXP - 1)
#define EOS_G (EOS_K + EOS_MAXP)
#define EOS_A (EOS_G + EOS_MAXP)

#ifndef EOS_HOST
#define EOS_FN __device__ __forceinline__
#define EOS_BITS(x) __double_as_longlong(x)
#define EOS_DOUBLE(i) __longlong_as_double(i)
__device__ double EOS_TAB[EOS_TAB_LEN];

__device__ const double* EOS_TB;

// Write the table (one thread).
extern "C" __global__ void eos_set(const double* __restrict__ tab) {
    if (blockIdx.x == 0 && threadIdx.x == 0)
        for (int i = 0; i < EOS_TAB_LEN; i++) EOS_TAB[i] = tab[i];
}

// The address of a tabulated EOS's data (one thread).
extern "C" __global__ void eos_set_table(const double* tb) {
    if (blockIdx.x == 0 && threadIdx.x == 0) EOS_TB = tb;
}
#endif

// eos::ln
EOS_FN double eos_ln(double x) {
    long long bits = EOS_BITS(x);
    long long e = ((bits >> 52) & 0x7ff) - 1023;
    double m = EOS_DOUBLE((bits & 0x000fffffffffffffLL) | 0x3ff0000000000000LL);
    if (m > 1.4142135623730951) {
        m *= 0.5;
        e += 1;
    }
    double s = (m - 1.0) / (m + 1.0);
    double t = s * s;
    double poly = 1.0 / 25.0;
    for (int k = 11; k >= 0; k--) poly = poly * t + 1.0 / (double)(2 * k + 1);
    double ef = (double)e;
    return ef * 0.6931471803691238 + (2.0 * s * poly + ef * 1.9082149292705877e-10);
}

// eos::exp (round: halfway cases away from zero, as Rust's f64::round)
EOS_FN double eos_exp(double y) {
    if (y < -708.0) return 0.0;
    if (y > 709.0) return EOS_DOUBLE(0x7ff0000000000000LL); // +inf
    double k = round(y * 1.4426950408889634);
    double r = (y - k * 0.6931471803691238) - k * 1.9082149292705877e-10;
    double acc = 1.0;
    for (int i = 17; i >= 1; i--) acc = 1.0 + r * acc / (double)i;
    return acc * EOS_DOUBLE(((long long)k + 1023) << 52);
}

// eos::pow (x ≥ 0)
EOS_FN double eos_pow(double x, double y) {
    if (x < 2.2250738585072014e-308) return 0.0;
    return eos_exp(y * eos_ln(x));
}

// PiecewisePolytrope::piece
EOS_FN int eos_piece(double rho) {
    int n = (int)EOS_TAB[1];
    int i = 0;
    while (i + 1 < n && rho > EOS_TAB[EOS_RHO + i]) i++;
    return i;
}

// PiecewisePolytrope::cold: the cold pressure and ε at ρ, and the piece
EOS_FN double eos_cold(double rho, double* eps, int* piece) {
    int i = eos_piece(rho);
    double p = EOS_TAB[EOS_K + i] * eos_pow(rho, EOS_TAB[EOS_G + i]);
    *eps = EOS_TAB[EOS_A + i] + p / ((EOS_TAB[EOS_G + i] - 1.0) * rho);
    *piece = i;
    return p;
}

// Hybrid::eps
EOS_FN double eos_hyb_eps(double rho, double p) {
    double ec;
    int i;
    double pc = eos_cold(rho, &ec, &i);
    double th = p - pc;
    if (th > 0.0) return ec + th / ((EOS_TAB[2] - 1.0) * rho);
    return ec;
}

// Hybrid::pressure_and_cs2h: p(ρ, ε), and c_s² h at the pressure p_at
EOS_FN double eos_hyb_p_cs2h(double rho, double eps, double p_at, double* cs2h) {
    double ec;
    int i;
    double pc = eos_cold(rho, &ec, &i);
    double gt = EOS_TAB[2] - 1.0;
    double th = eps - ec;
    if (th > 0.0) {
        double p = pc + gt * rho * th;
        double chi = (EOS_TAB[EOS_G + i] - gt) * pc / rho + gt * th;
        *cs2h = chi + p_at * gt / rho;
        return p;
    }
    *cs2h = EOS_TAB[EOS_G + i] * pc / rho;
    return pc;
}

// ---- tabulated (eos::tabulated::Table, the same operations) ----
#define EOS_TB_HEADER 16
#define EOS_TB_NQ 4
#define EOS_Q_LNP 0
#define EOS_Q_LNE 1
#define EOS_Q_CHI 2
#define EOS_Q_KAPPA 3

// tabulated::lerp
EOS_FN double eos_lerp(double a, double b, double f) { return a + f * (b - a); }

// Table::locate: the interval and fraction of v along axis a (0: ln ρ, 1: ln T, 2: Y_e), clamped
EOS_FN void eos_tb_locate(int a, double v, long long* i_out, double* f_out) {
    int h = a == 0 ? 3 : (a == 1 ? 6 : 9);
    long long n = (long long)EOS_TB[a];
    double v0 = EOS_TB[h], dvi = EOS_TB[h + 1], vl = EOS_TB[h + 2];
    v = fmin(fmax(v, v0), vl);
    long long i = (long long)floor((v - v0) * dvi);
    if (i < 0) i = 0;
    if (i > n - 2) i = n - 2;
    long long off = a == 0 ? 0 : (a == 1 ? (long long)EOS_TB[0] : (long long)EOS_TB[0] + (long long)EOS_TB[1]);
    *i_out = i;
    *f_out = (v - EOS_TB[EOS_TB_HEADER + off + i]) * dvi;
}

// Table::node
EOS_FN double eos_tb_node(int q, long long i, long long j, long long k) {
    long long nr = (long long)EOS_TB[0], nt = (long long)EOS_TB[1], ny = (long long)EOS_TB[2];
    return EOS_TB[EOS_TB_HEADER + nr + nt + ny + EOS_TB_NQ * (i + nr * (j + nt * k)) + q];
}

// Table::bxz: quantity q linear in (x, z) at the temperature node j
EOS_FN double eos_tb_bxz(int q, long long i, double fx, long long j, long long k, double fz) {
    double a = eos_lerp(eos_tb_node(q, i, j, k), eos_tb_node(q, i + 1, j, k), fx);
    double b = eos_lerp(eos_tb_node(q, i, j, k + 1), eos_tb_node(q, i + 1, j, k + 1), fx);
    return eos_lerp(a, b, fz);
}

// Table::interp
EOS_FN double eos_tb_interp(int q, double x, double y, double z) {
    long long i, j, k;
    double fx, fy, fz;
    eos_tb_locate(0, x, &i, &fx);
    eos_tb_locate(1, y, &j, &fy);
    eos_tb_locate(2, z, &k, &fz);
    return eos_lerp(eos_tb_bxz(q, i, fx, j, k, fz), eos_tb_bxz(q, i, fx, j + 1, k, fz), fy);
}

// Table::invert: y = ln T where quantity q (at x, z) equals target (bisection over the temperature nodes, then the
// linear solve)
EOS_FN double eos_tb_invert(int q, double x, double z, double target) {
    long long i, k;
    double fx, fz;
    eos_tb_locate(0, x, &i, &fx);
    eos_tb_locate(2, z, &k, &fz);
    long long nr = (long long)EOS_TB[0], nt = (long long)EOS_TB[1];
    const double* ys = EOS_TB + EOS_TB_HEADER + nr;
    double b0 = eos_tb_bxz(q, i, fx, 0, k, fz);
    if (!(target > b0)) return ys[0];
    double bl = eos_tb_bxz(q, i, fx, nt - 1, k, fz);
    if (target >= bl) return ys[nt - 1];
    long long lo = 0, hi = nt - 1;
    double blo = b0, bhi = bl;
    while (hi - lo > 1) {
        long long mid = (lo + hi) / 2;
        double bm = eos_tb_bxz(q, i, fx, mid, k, fz);
        if (bm < target) {
            lo = mid;
            blo = bm;
        } else {
            hi = mid;
            bhi = bm;
        }
    }
    double ylo = ys[lo], yhi = ys[hi];
    return ylo + (target - blo) / (bhi - blo) * (yhi - ylo);
}

// Table::ln_pos
EOS_FN double eos_tb_lnpos(double v) { return v > 1e-300 ? eos_ln(v) : -1e300; }

// Table::pressure_at: p at (ρ, y = ln T, Y_e)
EOS_FN double eos_tb_pressure_at(double rho, double y, double ye) { return eos_exp(eos_tb_interp(EOS_Q_LNP, eos_tb_lnpos(rho), y, ye)); }

// Table::state: ε, χ, κ at (ρ, p, Y_e)
EOS_FN double eos_tb_state(double rho, double p, double ye, double* chi, double* kappa) {
    double x = eos_tb_lnpos(rho);
    double y = eos_tb_invert(EOS_Q_LNP, x, ye, eos_tb_lnpos(p));
    long long i, j, k;
    double fx, fy, fz;
    eos_tb_locate(0, x, &i, &fx);
    eos_tb_locate(1, y, &j, &fy);
    eos_tb_locate(2, ye, &k, &fz);
    double lne = eos_lerp(eos_tb_bxz(EOS_Q_LNE, i, fx, j, k, fz), eos_tb_bxz(EOS_Q_LNE, i, fx, j + 1, k, fz), fy);
    *chi = eos_lerp(eos_tb_bxz(EOS_Q_CHI, i, fx, j, k, fz), eos_tb_bxz(EOS_Q_CHI, i, fx, j + 1, k, fz), fy);
    *kappa = eos_lerp(eos_tb_bxz(EOS_Q_KAPPA, i, fx, j, k, fz), eos_tb_bxz(EOS_Q_KAPPA, i, fx, j + 1, k, fz), fy);
    return eos_exp(lne) - EOS_TB[12];
}

// Table::state_t: ε, χ, κ at (ρ, y = ln T, Y_e), no inversion
EOS_FN double eos_tb_state_t(double rho, double y, double ye, double* chi, double* kappa) {
    double x = eos_tb_lnpos(rho);
    long long i, j, k;
    double fx, fy, fz;
    eos_tb_locate(0, x, &i, &fx);
    eos_tb_locate(1, y, &j, &fy);
    eos_tb_locate(2, ye, &k, &fz);
    double lne = eos_lerp(eos_tb_bxz(EOS_Q_LNE, i, fx, j, k, fz), eos_tb_bxz(EOS_Q_LNE, i, fx, j + 1, k, fz), fy);
    *chi = eos_lerp(eos_tb_bxz(EOS_Q_CHI, i, fx, j, k, fz), eos_tb_bxz(EOS_Q_CHI, i, fx, j + 1, k, fz), fy);
    *kappa = eos_lerp(eos_tb_bxz(EOS_Q_KAPPA, i, fx, j, k, fz), eos_tb_bxz(EOS_Q_KAPPA, i, fx, j + 1, k, fz), fy);
    return eos_exp(lne) - EOS_TB[12];
}

// Eos::enthalpy_t (a table: ε at (ρ, T, Y_e))
EOS_FN double eos_h_t(double rho, double p, double ye, double lt) {
    double chi, kappa;
    return 1.0 + eos_tb_state_t(rho, lt, ye, &chi, &kappa) + p / rho;
}

// the c_s² of Eos::enthalpy_cs2_t with enthalpy h (a table)
EOS_FN double eos_cs2_t(double rho, double p, double h, double ye, double lt) {
    double chi, kappa;
    eos_tb_state_t(rho, lt, ye, &chi, &kappa);
    return (chi + p * kappa / (rho * rho)) / h;
}

// Table::pressure_of_eps
EOS_FN double eos_tb_pressure_of_eps(double rho, double eps, double ye) {
    double x = eos_tb_lnpos(rho);
    double y = eos_tb_invert(EOS_Q_LNE, x, ye, eos_tb_lnpos(eps + EOS_TB[12]));
    return eos_exp(eos_tb_interp(EOS_Q_LNP, x, y, ye));
}

// Table::cold_ye (Y_e^β at density ρ)
EOS_FN double eos_tb_cold_ye(double rho) {
    long long i;
    double fx;
    eos_tb_locate(0, eos_tb_lnpos(rho), &i, &fx);
    long long nr = (long long)EOS_TB[0], nt = (long long)EOS_TB[1], ny = (long long)EOS_TB[2];
    const double* c = EOS_TB + EOS_TB_HEADER + nr + nt + ny + EOS_TB_NQ * nr * nt * ny;
    return eos_lerp(c[i], c[i + 1], fx);
}

// Table::y_of_eps
EOS_FN double eos_tb_y_of_eps(double rho, double eps, double ye) {
    return eos_tb_invert(EOS_Q_LNE, eos_tb_lnpos(rho), ye, eos_tb_lnpos(eps + EOS_TB[12]));
}

// Eos::tau_min: the lowest τ a cell of conserved density d can have, 0 except with a table: −s d, s its energy shift (at most 1)
EOS_FN double eos_tau_min(double d) {
    return EOS_TAB[0] == 2.0 ? -(EOS_TB[12] < 1.0 ? EOS_TB[12] : 1.0) * d : 0.0;
}

// Table::lt_recovered: y = ln T of a recovered cell from ε = (τ + D + p) ρ/D² − 1 − p/ρ
EOS_FN double eos_tb_lt_recovered(double d, double tau, double rho, double p, double ye) {
    double eps = (tau + d + p) * rho / (d * d) - 1.0 - p / rho;
    return eos_tb_y_of_eps(rho, eps, ye);
}

// Table::comp_bxz: composition value c linear in (x, z) at the temperature node j (the block at EOS_TB[14],
// 5 values per node: μ_e, μ_p, μ_n, X_n, X_p)
EOS_FN double eos_tb_cbxz(int c, long long i, double fx, long long j, long long k, double fz) {
    long long nr = (long long)EOS_TB[0], nt = (long long)EOS_TB[1];
    const double* o = EOS_TB + (long long)EOS_TB[14];
#define EOS_CAT(ii, kk) o[5 * ((ii) + nr * (j + nt * (kk))) + c]
    double a = eos_lerp(EOS_CAT(i, k), EOS_CAT(i + 1, k), fx);
    double b = eos_lerp(EOS_CAT(i, k + 1), EOS_CAT(i + 1, k + 1), fx);
#undef EOS_CAT
    return eos_lerp(a, b, fz);
}

// Table::composition_at: μ_e, μ_p, μ_n (MeV), X_n, X_p at (ρ, y = ln T, Y_e) (the neutrino leakage, leakage.cu)
EOS_FN void eos_tb_comp(double rho, double y, double ye, double* out) {
    long long i, j, k;
    double fx, fy, fz;
    eos_tb_locate(0, eos_tb_lnpos(rho), &i, &fx);
    eos_tb_locate(1, y, &j, &fy);
    eos_tb_locate(2, ye, &k, &fz);
    for (int c = 0; c < 5; c++) out[c] = eos_lerp(eos_tb_cbxz(c, i, fx, j, k, fz), eos_tb_cbxz(c, i, fx, j + 1, k, fz), fy);
}

// Tabulated::atm_ye
EOS_FN double eos_atm_ye(double rho_atm) { return EOS_TAB[2] >= 0.0 ? EOS_TAB[2] : eos_tb_cold_ye(rho_atm); }

// Tabulated::clamp_ye
EOS_FN double eos_clamp_ye(double ye) { return fmin(fmax(ye, EOS_TB[9]), EOS_TB[11]); }

// the residual x − hW of Table::recover
EOS_FN double eos_tb_resid(double x, double d, double r, double q, double ye) {
    double rx = r / x;
    double w = 1.0 / sqrt(1.0 - rx * rx);
    double rho = d / w;
    double eps = -1.0 + x * (1.0 - w * w) / w + w * (1.0 + q);
    double p = eos_tb_pressure_of_eps(rho, eps, ye);
    return x - (1.0 + eps + p / rho) * w;
}

// tabulated::brent on eos_tb_resid
EOS_FN double eos_tb_brent(double a, double b, double fa, double fb, double tol, double d0, double r0, double q0, double ye) {
    const double EPS = 2.220446049250313e-16;
    double c = b, fc = fb;
    double d = b - a, e = b - a;
    for (int it = 0; it < 100; it++) {
        if ((fb > 0.0 && fc > 0.0) || (fb < 0.0 && fc < 0.0)) {
            c = a;
            fc = fa;
            d = b - a;
            e = d;
        }
        if (fabs(fc) < fabs(fb)) {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        double tol1 = 2.0 * EPS * fabs(b) + 0.5 * tol;
        double xm = 0.5 * (c - b);
        if (fabs(xm) <= tol1 || fb == 0.0) return b;
        if (fabs(e) >= tol1 && fabs(fa) > fabs(fb)) {
            double s = fb / fa;
            double p, q;
            if (a == c) {
                p = 2.0 * xm * s;
                q = 1.0 - s;
            } else {
                double qq = fa / fc;
                double r = fb / fc;
                p = s * (2.0 * xm * qq * (qq - r) - (b - a) * (r - 1.0));
                q = (qq - 1.0) * (r - 1.0) * (s - 1.0);
            }
            if (p > 0.0) q = -q;
            p = fabs(p);
            double min1 = 3.0 * xm * q - fabs(tol1 * q);
            double min2 = fabs(e * q);
            if (2.0 * p < fmin(min1, min2)) {
                e = d;
                d = p / q;
            } else {
                d = xm;
                e = d;
            }
        } else {
            d = xm;
            e = d;
        }
        a = b;
        fa = fb;
        if (fabs(d) > tol1) b += d;
        else b += xm >= 0.0 ? fabs(tol1) : -fabs(tol1);
        fb = eos_tb_resid(b, d0, r0, q0, ye);
    }
    return b;
}

// Table::recover (Palenzuela et al. 2015): 0 on success
EOS_FN int eos_tb_to_prim(double d, double s, double tau, double ye, double* rho_out, double* v_out, double* p_out) {
    double q = tau / d;
    double r = s / d;
    double lo = 1.0 + q;
    double flo = eos_tb_resid(lo, d, r, q, ye);
    double hi = 2.0 * lo;
    double fhi = eos_tb_resid(hi, d, r, q, ye);
    int n = 0;
    while (!(flo * fhi < 0.0)) {
        n += 1;
        if (n > 30 || !(fhi - fhi == 0.0) || !(flo - flo == 0.0)) return 1;
        hi *= 2.0;
        fhi = eos_tb_resid(hi, d, r, q, ye);
    }
    double x = eos_tb_brent(lo, hi, flo, fhi, 1e-14 * lo, d, r, q, ye);
    double rx = r / x;
    double w = 1.0 / sqrt(1.0 - rx * rx);
    double rho = d / w;
    double eps = -1.0 + x * (1.0 - w * w) / w + w * (1.0 + q);
    *p_out = eos_tb_pressure_of_eps(rho, eps, ye);
    *rho_out = rho;
    *v_out = rx;
    return 0;
}

// Eos::enthalpy (for a table `gamma` is Y_e)
EOS_FN double eos_enthalpy(double gamma, double rho, double p) {
    if (EOS_TAB[0] == 2.0) {
        double chi, kappa;
        return 1.0 + eos_tb_state(rho, p, gamma, &chi, &kappa) + p / rho;
    }
    if (EOS_TAB[0] == 0.0) return 1.0 + gamma / (gamma - 1.0) * p / rho;
    return 1.0 + eos_hyb_eps(rho, p) + p / rho;
}

// Eos::cs2 (not capped)
EOS_FN double eos_cs2(double gamma, double rho, double p, double h) {
    if (EOS_TAB[0] == 0.0) return gamma * p / (rho * h);
    if (EOS_TAB[0] == 2.0) {
        double chi, kappa;
        eos_tb_state(rho, p, gamma, &chi, &kappa);
        return (chi + p * kappa / (rho * rho)) / h;
    }
    double cs2h;
    eos_hyb_p_cs2h(rho, eos_hyb_eps(rho, p), p, &cs2h);
    return cs2h / h;
}

// Eos::atm_pressure_lt: the atmosphere's pressure, a table's at y = ln T `lt` (the local T_atm(x); unused otherwise)
EOS_FN double eos_atm_pressure_t(double gamma, double rho_atm, double lt) {
    if (EOS_TAB[0] == 0.0) return (gamma - 1.0) * rho_atm * 1e-6;
    if (EOS_TAB[0] == 2.0) return eos_tb_pressure_at(rho_atm, lt, eos_atm_ye(rho_atm));
    double ec;
    int i;
    return eos_cold(rho_atm, &ec, &i);
}

// Eos::atm_pressure
EOS_FN double eos_atm_pressure(double gamma, double rho_atm) { return eos_atm_pressure_t(gamma, rho_atm, EOS_TAB[1]); }

// Eos::cold_recovery_pressure_lt (a table at the atmosphere's y = ln T `lt`)
EOS_FN double eos_cold_recovery_pressure_t(double gamma, double d, double lt) {
    if (EOS_TAB[0] == 0.0) return (gamma - 1.0) * d * 1e-6;
    if (EOS_TAB[0] == 2.0) return eos_tb_pressure_at(d, lt, gamma);
    double ec;
    int i;
    return eos_cold(d, &ec, &i);
}

// Eos::cold_recovery_pressure
EOS_FN double eos_cold_recovery_pressure(double gamma, double d) { return eos_cold_recovery_pressure_t(gamma, d, EOS_TAB[1]); }

// Eos::cold_recovery_enthalpy_lt: h at the cold recovery's pressure (a table, `gamma` the Y_e: ε(ρ, T_atm, Y_e)
// without an inversion, T_atm = exp(lt))
EOS_FN double eos_cold_recovery_enthalpy_t(double gamma, double rho, double lt) {
    double p = eos_cold_recovery_pressure_t(gamma, rho, lt);
    if (EOS_TAB[0] == 2.0) return 1.0 + (eos_exp(eos_tb_interp(EOS_Q_LNE, eos_tb_lnpos(rho), lt, gamma)) - EOS_TB[12]) + p / rho;
    return eos_enthalpy(gamma, rho, p);
}

// Eos::cold_recovery_enthalpy_y
EOS_FN double eos_cold_recovery_enthalpy(double gamma, double rho) { return eos_cold_recovery_enthalpy_t(gamma, rho, EOS_TAB[1]); }

// Eos::residual: P(ρ, ε) − p, and the derivative v² c_s² − 1 (in *df)
EOS_FN double eos_residual(double gamma, double rho, double eps, double p, double h, double v, double* df) {
    if (EOS_TAB[0] == 0.0) {
        double f = (gamma - 1.0) * rho * eps - p;
        double cs2 = gamma * p / (rho * h);
        *df = v * v * cs2 - 1.0;
        return f;
    }
    double cs2h;
    double pp = eos_hyb_p_cs2h(rho, eps, p, &cs2h);
    double cs2 = cs2h / h;
    *df = v * v * cs2 - 1.0;
    return pp - p;
}

// Eos::recovery_tolerance
EOS_FN double eos_recovery_tolerance() {
    return EOS_TAB[0] == 0.0 ? 1e-14 : 1e-12;
}

// Eos::to_prim (1D): Newton–Raphson on the pressure. Returns 0 on success.
EOS_FN int eos_to_prim(double gamma, double d, double s, double tau, double p_guess, double p_min, double* rho, double* vv, double* pp) {
    if (EOS_TAB[0] == 2.0) return eos_tb_to_prim(d, s, tau, gamma, rho, vv, pp);
    double p = fmax(p_guess, 1e-15);
    double last = 1e300; // the last correction relative to p (Eos::to_prim's `last`, there infinity: only compared)
    for (int it = 0; it < 100; it++) {
        double e = tau + d + p;
        double v = s / e;
        if (fabs(v) >= 1.0) {
            p *= 2.0;
            continue;
        }
        double w = 1.0 / sqrt(1.0 - v * v);
        double r = d / w;
        double eps = (tau + d * (1.0 - w) + p * (1.0 - w * w)) / (d * w);
        double h = 1.0 + eps + p / r;
        double df;
        double f = eos_residual(gamma, r, eps, p, h, v, &df);
        double dp = -f / df;
        p = fmax(p + dp, p_min);
        if (fabs(dp) <= eos_recovery_tolerance() * p) {
            double e2 = tau + d + p;
            double v2 = s / e2;
            *rho = d * sqrt(1.0 - v2 * v2);
            *vv = v2;
            *pp = p;
            return 0;
        }
        last = fabs(dp) / p;
    }
    // roadmap 5d: after the iterations a correction of at most 1e-10 p is accepted
    if (last <= 1e-10) {
        double e2 = tau + d + p;
        double v2 = s / e2;
        *rho = d * sqrt(1.0 - v2 * v2);
        *vv = v2;
        *pp = p;
        return 0;
    }
    return 1;
}
