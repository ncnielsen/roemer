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

// Write the table (one thread).
extern "C" __global__ void eos_set(const double* __restrict__ tab) {
    if (blockIdx.x == 0 && threadIdx.x == 0)
        for (int i = 0; i < EOS_TAB_LEN; i++) EOS_TAB[i] = tab[i];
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

// Eos::enthalpy
EOS_FN double eos_enthalpy(double gamma, double rho, double p) {
    if (EOS_TAB[0] == 0.0) return 1.0 + gamma / (gamma - 1.0) * p / rho;
    return 1.0 + eos_hyb_eps(rho, p) + p / rho;
}

// Eos::cs2 (not capped)
EOS_FN double eos_cs2(double gamma, double rho, double p, double h) {
    if (EOS_TAB[0] == 0.0) return gamma * p / (rho * h);
    double cs2h;
    eos_hyb_p_cs2h(rho, eos_hyb_eps(rho, p), p, &cs2h);
    return cs2h / h;
}

// Eos::atm_pressure
EOS_FN double eos_atm_pressure(double gamma, double rho_atm) {
    if (EOS_TAB[0] == 0.0) return (gamma - 1.0) * rho_atm * 1e-6;
    double ec;
    int i;
    return eos_cold(rho_atm, &ec, &i);
}

// Eos::cold_recovery_pressure
EOS_FN double eos_cold_recovery_pressure(double gamma, double d) {
    if (EOS_TAB[0] == 0.0) return (gamma - 1.0) * d * 1e-6;
    double ec;
    int i;
    return eos_cold(d, &ec, &i);
}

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
