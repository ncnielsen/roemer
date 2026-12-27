// Neutrino leakage on the GPU (roadmap 0.10): the device functions and kernels of numerical_relativity::neutrinos,
// written line by line from the Rust so that every value equals the processor's bit for bit (no contraction: fmad
// off). The rates' constants come from the host (Leakage::params, LK_ indices below, the array `lp`), every
// exponential is eos_exp (eos.cu), the composition is eos_tb_comp (the table's μ_e, μ_p, μ_n, X_n, X_p).
// The device functions (lk_fermi .. lk_rates) also compile as C++ (EOS_HOST, the check in gpu/src/leakage.rs); the
// kernels need fluid.cu and fluid_cells.cu before them (the metric layout MSZ, MG, MSQ, MAL; fl_lower; fc_atm_rho).

// Q = (m_n - m_p) c^2 in MeV (neutrinos::Q_NP)
#define LK_Q_NP 1.2935
#define LK_ON_BETA 0
#define LK_ON_PAIR 1
#define LK_ON_PLASMON 2
#define LK_ON_BREMS 3
#define LK_DIFF_C 4
#define LK_RHO_CGS 5
#define LK_KAPPA_CODE 6
#define LK_R_CODE 7
#define LK_Q_CODE 8
#define LK_K0 9
#define LK_CSN 10
#define LK_CSP 11
#define LK_CA4 12
#define LK_CB 13
#define LK_PRE8 14
#define LK_PRE4 15
#define LK_PAIR_E 16
#define LK_PAIR_X 17
#define LK_PL0 18
#define LK_CV2 19
#define LK_CVM12 20
#define LK_G0 21
#define LK_PI2 22
#define LK_BR1 23
#define LK_BR21 24
#define LK_BOTH 25
#define LK_PER_STATE 26
#define LK_NP 27
#define LK_NTAU 6

// neutrinos::small: k!, a_k, b_k
EOS_FN void lk_small(int k, double* f, double* a, double* b) {
    if (k == 2) { *f = 2.0; *a = 0.1092; *b = 0.8908; }
    else if (k == 3) { *f = 6.0; *a = 0.0559; *b = 0.9069; }
    else if (k == 4) { *f = 24.0; *a = 0.0287; *b = 0.9257; }
    else { *f = 120.0; *a = 0.0147; *b = 0.9431; }
}

// neutrinos::fermi (Takahashi et al. 1978 as NRPyLeakage)
EOS_FN double lk_fermi(int k, double z) {
    if (z > 1e-3) {
        double z2 = z * z;
        if (k == 2) return (z2 * z / 3.0 + 3.2899 * z) / (1.0 - eos_exp(-1.8246 * z));
        if (k == 3) return (z2 * z2 / 4.0 + 4.9348 * z2 + 11.3644) / (1.0 + eos_exp(-1.9039 * z));
        if (k == 4) return (z2 * z2 * z / 5.0 + 6.5797 * z2 * z + 45.4576 * z) / (1.0 - eos_exp(-1.9484 * z));
        return (z2 * z2 * z2 / 6.0 + 8.2247 * z2 * z2 + 113.6439 * z2 + 236.5323) / (1.0 + eos_exp(-1.9727 * z));
    }
    double f, a, b;
    lk_small(k, &f, &a, &b);
    return f * eos_exp(z) / (a * eos_exp(b * z) + 1.0);
}

// neutrinos::fermi_ratio
EOS_FN double lk_fermi_ratio(int m, int n, double z) {
    if (z > 1e-3) return lk_fermi(m, z) / lk_fermi(n, z);
    double fm, am, bm, fn, an, bn;
    lk_small(m, &fm, &am, &bm);
    lk_small(n, &fn, &an, &bn);
    return fm / fn * (an * eos_exp(bn * z) + 1.0) / (am * eos_exp(bm * z) + 1.0);
}

// neutrinos::effective
EOS_FN double lk_eff(double free_, double tau, double kappa, double n, double diff_c) {
    if (free_ == 0.0) return 0.0;
    if (tau == 0.0) return free_;
    if (kappa == 0.0) return 0.0;
    return free_ / (tau * tau * diff_c * free_ / (kappa * fmax(n, 1e-15)) + 1.0);
}

// neutrinos::block
EOS_FN double lk_block(double x) { return 1.0 / (1.0 + eos_exp(x)); }

// f64::clamp(0, 1)
EOS_FN double lk_unit(double x) { return x < 0.0 ? 0.0 : (x > 1.0 ? 1.0 : x); }

// neutrinos::nucleons::ideal_excess (poly: Horner's rule, written out)
EOS_FN double lk_ideal_excess(double r) {
    double l = eos_ln(r);
    if (r <= 60.0) {
        double s = eos_exp(l / 3.0);
        double a = (((((0.00019310885062233423 * s + -0.0003679669728403619) * s + 0.005170973204440143) * s + -0.016898746772656428) * s + 0.09032754158854203) * s + -0.18035719236683226) * s + 0.3535531798637815;
        double b = ((((((0.0001533795051589753 * s + -7.98065386837153e-05) * s + 0.0022353092162789687) * s + 0.007718262233659153) * s + -0.03391897597469364) * s + 0.25552569889194127) * s + -0.5101347953160558) * s + 1.0;
        return r * (a / b);
    }
    double e = eos_exp((l + 0.2846828704729192) * 2.0 / 3.0);
    double x = 1.0 / (e * e);
    return e * ((((-309.63477373053723 * x + -8.853528316721192) * x + -1.2179065193636323) * x + -0.8224669594357742) * x + 0.9999999999998401) - l;
}

// neutrinos::nucleons::final_states
EOS_FN void lk_final_states(double d, double delta, double ratio, double* y_np, double* y_pn) {
    if (fabs(delta) < 1e-3) {
        double even = 1.0 + delta * delta / 12.0;
        *y_np = ratio * (even - 0.5 * delta);
        *y_pn = ratio * (even + 0.5 * delta);
    } else {
        *y_np = d / (eos_exp(delta) - 1.0);
        *y_pn = d / (1.0 - eos_exp(-delta));
    }
}

// neutrinos::nucleons::factors
EOS_FN void lk_nucleons(double c, double rho, double t, double ye, double* y_np, double* y_pn) {
    double yn = 1.0 - ye, yp = ye;
    double x = c * rho / (t * sqrt(t));
    double d = 2.0 * ye - 1.0;
    double delta, ratio;
    if (fabs(d) < 1e-4) {
        double slope = (lk_ideal_excess(0.50005 * x) - lk_ideal_excess(0.49995 * x)) / 1e-4 + (2.0 + 2.0 / 3.0 * d * d);
        delta = slope * d;
        ratio = 1.0 / slope;
    } else {
        delta = eos_ln(yp / yn) + (lk_ideal_excess(yp * x) - lk_ideal_excess(yn * x));
        ratio = d / delta;
    }
    double a, b;
    lk_final_states(d, delta, ratio, &a, &b);
    *y_np = a > yn ? yn : a;
    *y_pn = b > yp ? yp : b;
}

// neutrinos::cell_rates: out[0..6] κ (code units), out[6..9] R_free, out[9..12] Q_free, out[12..15] R_eff,
// out[15..18] Q_eff, out[18] R (code), out[19] Q (code), out[20..26] κ_a, out[26..32] κ_s (the absorption and
// scattering parts, for the M1 transport, m1.cu); only the opacities when opac_only
#define LK_KA_OUT 20
#define LK_KS_OUT 26
#define LK_OUT 32
EOS_FN void lk_rates(const double* p, double rho, double y, double ye, const double* comp, const double* tau, int opac_only, double* out) {
    double t = eos_exp(y);
    double rho_cgs = rho * p[LK_RHO_CGS];
    double eta_e = comp[0] / t;
    double eta_hat = (comp[2] - comp[1]) / t;
    double eta_n = comp[2] / t;
    double eta_p = (comp[1] + LK_Q_NP) / t; // without the rest mass: the table's mu_p contains -Q
    double eta_eq = eta_e - eta_hat;
    double eta_nue = (1.0 - eos_exp(-tau[0])) * eta_eq;
    double eta_anue = (1.0 - eos_exp(-tau[1])) * -eta_eq;
    double etas[3] = {eta_nue, eta_anue, 0.0};
    double em = eos_exp(eta_p - eta_n); // A13-A14: the kinetic difference, (muhat - Q)/T
    double y_np = ye < 0.5 ? (2.0 * ye - 1.0) / (em - 1.0) : 1.0 - ye;
    double y_pn = ye > 0.5 ? em * (2.0 * ye - 1.0) / (em - 1.0) : ye;
    if (!(y_np >= 0.0) || y_np > 1.0 - ye) y_np = 1.0 - ye;
    if (!(y_pn >= 0.0) || y_pn > ye) y_pn = ye;
    if (p[LK_BOTH] != 0.0) lk_nucleons(p[LK_PER_STATE], rho_cgs, t, ye, &y_np, &y_pn); // A13 and A14, both
    double kk = p[LK_K0] * rho_cgs * t * t;
    double ynn = (1.0 - ye) / (1.0 + 2.0 / 3.0 * fmax(eta_n, 0.0));
    double ypp = ye / (1.0 + 2.0 / 3.0 * fmax(eta_p, 0.0));
    double ks = kk * (p[LK_CSN] * ynn + p[LK_CSP] * ypp);
    double ka_e = kk * p[LK_CA4] * y_np * lk_block(eta_e - lk_fermi_ratio(5, 4, eta_nue));
    double ka_a = kk * p[LK_CA4] * y_pn * lk_block(-eta_e - lk_fermi_ratio(5, 4, eta_anue));
    double kab[3] = {ks + ka_e, ks + ka_a, ks};
    double kabs[3] = {ka_e, ka_a, 0.0};
    double kcgs[LK_NTAU];
    for (int s = 0; s < 3; s++) {
        double r42 = lk_fermi_ratio(4, 2, etas[s]), r53 = lk_fermi_ratio(5, 3, etas[s]);
        kcgs[s] = kab[s] * r42;
        kcgs[3 + s] = kab[s] * r53;
        out[LK_KA_OUT + s] = kabs[s] * r42 * p[LK_KAPPA_CODE];
        out[LK_KA_OUT + 3 + s] = kabs[s] * r53 * p[LK_KAPPA_CODE];
        out[LK_KS_OUT + s] = ks * r42 * p[LK_KAPPA_CODE];
        out[LK_KS_OUT + 3 + s] = ks * r53 * p[LK_KAPPA_CODE];
    }
    for (int j = 0; j < LK_NTAU; j++) out[j] = kcgs[j] * p[LK_KAPPA_CODE];
    for (int j = LK_NTAU; j < LK_KA_OUT; j++) out[j] = 0.0;
    if (opac_only) return;
    double t2 = t * t;
    double t4 = t2 * t2;
    double t5 = t4 * t;
    double t8 = t4 * t4;
    double em_tilde = p[LK_PRE8] * t5 * lk_fermi(4, eta_e);
    double ep_tilde = p[LK_PRE8] * t5 * lk_fermi(4, -eta_e);
    double r54e = lk_fermi_ratio(5, 4, eta_e);
    double r54p = lk_fermi_ratio(5, 4, -eta_e);
    double rb_e = p[LK_CB] * rho_cgs * y_pn * em_tilde * lk_block(eta_nue - r54e);
    double rb_a = p[LK_CB] * rho_cgs * y_np * ep_tilde * lk_block(eta_anue - r54p);
    double qb_e = rb_e * t * r54e;
    double qb_a = rb_a * t * r54p;
    double e_m = p[LK_PRE8] * t4 * lk_fermi(3, eta_e);
    double e_p = p[LK_PRE8] * t4 * lk_fermi(3, -eta_e);
    double x = 0.5 * lk_fermi_ratio(4, 3, eta_e) + 0.5 * lk_fermi_ratio(4, 3, -eta_e);
    double ee = e_m * e_p;
    double ree_e = p[LK_PAIR_E] * ee * lk_block(eta_nue - x) * lk_block(eta_anue - x);
    double ree_x = p[LK_PAIR_X] * ee * lk_block(-x) * lk_block(-x);
    double qee_e = ree_e * t * x;
    double qee_x = ree_x * t * x;
    double g = p[LK_G0] * sqrt((p[LK_PI2] + 3.0 * eta_e * eta_e) / 3.0);
    double gg = g * g;
    double yg = gg / (1.0 + g);
    double base = p[LK_PL0] * t8 * (gg * gg * gg) * eos_exp(-g) * (1.0 + g);
    double shift = 1.0 + 0.5 * yg;
    double rg_e = p[LK_CV2] * base * lk_block(eta_nue - shift) * lk_block(eta_anue - shift);
    double rg_x = p[LK_CVM12] * base * lk_block(-shift) * lk_block(-shift);
    double fq = 0.5 * t * (2.0 + yg);
    double qg_e = rg_e * fq;
    double qg_x = rg_x * fq;
    double xn = lk_unit(comp[3]);
    double xp = lk_unit(comp[4]);
    double rbr = p[LK_BR1] * t4 * sqrt(t) * rho_cgs * rho_cgs * (xn * xn + xp * xp + 28.0 / 3.0 * xn * xp);
    double qbr = p[LK_BR21] * t * rbr;
    double ob = p[LK_ON_BETA], op = p[LK_ON_PAIR], ol = p[LK_ON_PLASMON], orr = p[LK_ON_BREMS];
    double* rf = out + 6;
    double* qf = out + 9;
    double* re = out + 12;
    double* qe = out + 15;
    rf[0] = ob * rb_e + op * ree_e + ol * rg_e + orr * rbr;
    rf[1] = ob * rb_a + op * ree_e + ol * rg_e + orr * rbr;
    rf[2] = op * ree_x + ol * rg_x + orr * rbr;
    qf[0] = ob * qb_e + op * qee_e + ol * qg_e + orr * qbr;
    qf[1] = ob * qb_a + op * qee_e + ol * qg_e + orr * qbr;
    qf[2] = op * qee_x + ol * qg_x + orr * qbr;
    for (int s = 0; s < 3; s++) {
        double n = p[LK_PRE4] * t2 * t * lk_fermi(2, etas[s]);
        double e = p[LK_PRE4] * t4 * lk_fermi(3, etas[s]);
        re[s] = lk_eff(rf[s], tau[s], kcgs[s], n, p[LK_DIFF_C]);
        qe[s] = lk_eff(qf[s], tau[3 + s], kcgs[3 + s], e, p[LK_DIFF_C]);
    }
    out[18] = p[LK_R_CODE] * (re[1] - re[0]);
    out[19] = -p[LK_Q_CODE] * (qe[0] + qe[1] + 4.0 * qe[2]);
}

// neutrinos::advance_positive
EOS_FN double lk_advance(double u, double f, double dt) { return (f < 0.0 && u > 0.0) ? u / (1.0 - f / u * dt) : u + dt * f; }

#ifndef EOS_HOST
// neutrinos::opacities: κ of every cell from its primitives, Y_e, ln T and optical depths (6 per cell)
extern "C" __global__ void lk_kappa(const double* __restrict__ q, const double* __restrict__ ye, const double* __restrict__ lt, const double* __restrict__ tau,
                                    double* __restrict__ kap, BRICK int nc, const double* __restrict__ lp) {
    long long ncells = FC_STORED(nc);
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells) return;
    int c[3] = FC_COORDS(p, nc);
    if (!FC_NEAR(c, 1)) return;
    double comp[5], out[LK_OUT];
    eos_tb_comp(q[p * 5], lt[p], ye[p], comp);
    lk_rates(lp, q[p * 5], lt[p], ye[p], comp, tau + p * LK_NTAU, 1, out);
    for (int j = 0; j < LK_NTAU; j++) kap[p * LK_NTAU + j] = out[j];
}

// neutrinos::sweep: the new optical depths (out) of every active cell, the least over the six face neighbours of
// τ_neighbour + h [½(γ_aa + γ_aa,neighbour)]^½ ½(κ + κ_neighbour); the ghost cells copied
extern "C" __global__ void lk_sweep(const double* __restrict__ tau, const double* __restrict__ kap, const double* __restrict__ met, double* __restrict__ out,
                                    BRICK int nc, double h, int ghost) {
    long long ncells = FC_STORED(nc);
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells) return;
    int c[3] = FC_COORDS(p, nc);
    bool active = true;
    for (int a = 0; a < 3; a++) active = active && c[a] >= ghost && c[a] < nc - ghost;
    if (!active || !FC_OWNED(p)) {
        for (int j = 0; j < LK_NTAU; j++) out[p * LK_NTAU + j] = tau[p * LK_NTAU + j];
        return;
    }
    long long st[3] = FC_STRIDES(nc);
    const int gi[3] = {0, 3, 5};
    double best[LK_NTAU];
    for (int j = 0; j < LK_NTAU; j++) best[j] = EOS_DOUBLE(0x7ff0000000000000LL);
    for (int a = 0; a < 3; a++) {
        double gc = met[p * MSZ + MG + gi[a]];
        for (int sd = 0; sd < 2; sd++) {
            long long nb = sd == 0 ? p - st[a] : p + st[a];
            double ds = h * sqrt(0.5 * (gc + met[nb * MSZ + MG + gi[a]]));
            for (int j = 0; j < LK_NTAU; j++) {
                double cand = tau[nb * LK_NTAU + j] + ds * (0.5 * (kap[p * LK_NTAU + j] + kap[nb * LK_NTAU + j]));
                best[j] = fmin(best[j], cand);
            }
        }
    }
    for (int j = 0; j < LK_NTAU; j++) out[p * LK_NTAU + j] = best[j];
}

// neutrinos::apply_sources: the leakage's sources over dt on the active cells above the atmosphere; with mag the cells'
// field bc (3 per cell) and the positivity of the fluid's part of τ (fl_tau_em)
extern "C" __global__ void lk_source(double* __restrict__ u, double* __restrict__ dye, const double* __restrict__ q, const double* __restrict__ ye,
                                     const double* __restrict__ lt, const double* __restrict__ tau, const double* __restrict__ met, BRICK int nc, double h,
                                     double ox, double oy, double oz, const double* __restrict__ fp, const double* __restrict__ lp, double dt, int ghost,
                                     const double* __restrict__ bc, int mag) {
    long long ncells = FC_STORED(nc);
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells || !FC_OWNED(p)) return;
    int c[3] = FC_COORDS(p, nc);
    bool active = true;
    for (int a = 0; a < 3; a++) active = active && c[a] >= ghost && c[a] < nc - ghost;
    const double* qq = q + p * 5;
    if (!active || !(qq[0] > fc_atm_rho(FC_IN_BOX(p, nc), nc, h, ox, oy, oz, fp))) return;
    double comp[5], out[LK_OUT];
    eos_tb_comp(qq[0], lt[p], ye[p], comp);
    lk_rates(lp, qq[0], lt[p], ye[p], comp, tau + p * LK_NTAU, 0, out);
    double r_src = out[18], q_src = out[19];
    if (r_src == 0.0 && q_src == 0.0) return;
    const double* m = met + p * MSZ;
    double v[3] = {qq[1], qq[2], qq[3]};
    double vl[3];
    fl_lower(m + MG, v, vl);
    double v2 = -0.0;
    for (int i = 0; i < 3; i++) v2 += v[i] * vl[i];
    double w = 1.0 / sqrt(1.0 - v2);
    double a = m[MAL] * m[MSQ];
    double fe = a * w * q_src;
    double* uu = u + p * 5;
    if (mag) {
        double em = fl_tau_em(m, qq, bc + p * 3);
        uu[4] = em + lk_advance(uu[4] - em, fe, dt);
    } else {
        uu[4] = lk_advance(uu[4], fe, dt);
    }
    for (int j = 0; j < 3; j++) uu[1 + j] += dt * (fe * vl[j]);
    dye[p] = lk_advance(dye[p], a * r_src, dt);
}
#endif
