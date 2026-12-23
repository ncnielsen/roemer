// The M1 neutrino transport on the GPU (roadmap 0.10): the device functions and kernels of numerical_relativity::m1,
// written line by line from the Rust so that every value equals the processor's bit for bit (no contraction: fmad
// off; sums from +0.0 where the Rust starts them at 0.0; f64::min/max as fmin/fmax). The constants come from the host
// (M1::params: the leakage's LK_ values, then M1_ below, the array `prm`); the rates are leakage.cu's lk_rates.
// The device functions (m1_contract .. m1_coefficients) also compile as C++ (EOS_HOST, the check in gpu/src/m1.rs);
// the kernels need fluid.cu, fluid_cells.cu and leakage.cu before them (the metric layout, fc_atm_rho, lk_rates).

#ifndef MSZ
#define MSZ 53
#define MG 0
#define MGI 6
#define MSQ 12
#define MK 13
#define MAL 19
#define MBE 20
#define MDA 23
#define MDB 26
#define MDG 35
#endif

#define M1_NS 3
#define M1_NV 5
#define M1_NR 15
#define M1_NK 5
#define M1_NCOEF 15
#define M1_NMOM 14 // per species: chi, dthin, p[6], j, h[3], hn, gam
#define M1_K_ETA 0
#define M1_K_KA 1
#define M1_K_KS 2
#define M1_K_ETA0 3
#define M1_K_KA0 4
#define M1_E_CODE (LK_NP + 0)
#define M1_N_CODE (LK_NP + 1)
#define M1_CORR (LK_NP + 2)
#define M1_CORR_MAX (LK_NP + 3)
#define M1_EDD (LK_NP + 4)
#define M1_TOL (LK_NP + 5)
#define M1_ITER (LK_NP + 6)
#define M1_YE_MIN (LK_NP + 7)
#define M1_YE_MAX (LK_NP + 8)
#define M1_WEQ (LK_NP + 9)
#define M1_NMP (LK_NP + 10)
#define M1_WEQ_ITER 40
#define M1_WEQ_TOL_Y 1e-11
#define M1_WEQ_TOL_YE 1e-12
// the moments' layout
#define MO_CHI 0
#define MO_DTHIN 1
#define MO_P 2
#define MO_J 8
#define MO_H 9
#define MO_HN 12
#define MO_GAM 13

// fluid3d::SYM: the index of (i, j) in the symmetric storage
EOS_FN int m1_sym(int i, int j) {
    int a = i < j ? i : j, b = i < j ? j : i;
    return a == 0 ? b : (a == 1 ? 2 + b : 5);
}

// m1::contract: o_i = Σ_j g[SYM[i][j]] x_j, from +0.0
EOS_FN void m1_contract(const double* g, const double* x, double* o) {
    for (int i = 0; i < 3; i++) {
        double s = 0.0;
        for (int j = 0; j < 3; j++) s += g[m1_sym(i, j)] * x[j];
        o[i] = s;
    }
}

// m1::dot
EOS_FN double m1_dot(const double* x, const double* y) {
    double s = 0.0;
    for (int i = 0; i < 3; i++) s += x[i] * y[i];
    return s;
}

// m1::Frame: v^i, v_i, v², W (fr[0..3], fr[3..6], fr[6], fr[7])
EOS_FN void m1_frame(const double* m, const double* v, double* fr) {
    for (int i = 0; i < 3; i++) fr[i] = v[i];
    m1_contract(m + MG, v, fr + 3);
    fr[6] = m1_dot(v, fr + 3);
    fr[7] = 1.0 / sqrt(1.0 - fr[6]);
}

// m1::PAIRS and MULT
EOS_FN int m1_pi(int c) { return c < 3 ? 0 : (c < 5 ? 1 : 2); }
EOS_FN int m1_pj(int c) { return c < 3 ? c : (c < 5 ? c - 2 : 2); }
EOS_FN double m1_mult(int c) { return (c == 0 || c == 3 || c == 5) ? 1.0 : 2.0; }

// m1::limits: the thin and thick P^ij of undensitized (E, F_i); returns F_i v^i
EOS_FN double m1_limits(double e, const double* f, const double* fr, const double* gi, double* thin, double* thick) {
    double fu[3];
    m1_contract(gi, f, fu);
    double f2 = m1_dot(f, fu);
    double fv = m1_dot(f, fr);
    double w = fr[7];
    double w2 = w * w;
    double jt = 3.0 * (e * (2.0 * w2 - 1.0) - 2.0 * w2 * fv) / (2.0 * w2 + 1.0);
    double x = w * (fv - e - jt / 3.0);
    double ht[3];
    for (int i = 0; i < 3; i++) ht[i] = fu[i] / w + fr[i] * x;
    for (int c = 0; c < 6; c++) {
        int i = m1_pi(c), j = m1_pj(c);
        thin[c] = f2 > 0.0 ? e * (fu[i] * fu[j]) / f2 : e / 3.0 * gi[c];
        thick[c] = 4.0 / 3.0 * jt * w2 * (fr[i] * fr[j]) + w * (ht[i] * fr[j] + ht[j] * fr[i]) + jt / 3.0 * gi[c];
    }
    return fv;
}

// m1::fluid_frame: J, H_i, H_n, H_α H^α
EOS_FN void m1_fluid_frame(double e, const double* f, double fv, const double* fr, const double* m, const double* p, double* j, double* h, double* hn, double* h2) {
    double w = fr[7];
    double pvv = 0.0;
    for (int c = 0; c < 6; c++) {
        int i = m1_pi(c), jj = m1_pj(c);
        pvv += m1_mult(c) * (p[c] * (fr[3 + i] * fr[3 + jj]));
    }
    double jv = w * w * (e - 2.0 * fv + pvv);
    double pv[3], pvl[3], hu[3];
    m1_contract(p, fr + 3, pv);
    m1_contract(m + MG, pv, pvl);
    for (int i = 0; i < 3; i++) h[i] = w * f[i] - w * pvl[i] - jv * w * fr[3 + i];
    *hn = w * (fv - e + jv);
    m1_contract(m + MGI, h, hu);
    *h2 = m1_dot(h, hu) - *hn * *hn;
    *j = jv;
}

// m1::dthin_of
EOS_FN double m1_dthin_of(double z) { return z * z * (6.0 - 2.0 * z + 6.0 * z * z) / 10.0; }

// m1::closure_at: the moments at guess z (into mo); returns ξ_c − z
EOS_FN double m1_closure_at(double z, double e, const double* f, double fv, const double* fr, const double* m, const double* thin, const double* thick, double* mo) {
    double dthin = m1_dthin_of(z);
    double dthick = 1.0 - dthin;
    double* p = mo + MO_P;
    for (int c = 0; c < 6; c++) p[c] = dthin * thin[c] + dthick * thick[c];
    double j, hn, h2;
    m1_fluid_frame(e, f, fv, fr, m, p, &j, mo + MO_H, &hn, &h2);
    double xi = (j > 0.0 && h2 > 0.0) ? sqrt(h2) / j : 0.0;
    double gam = j > 0.0 ? fr[7] * (e - fv) / j : 0.0;
    gam = gam > 0.0 ? gam : fr[7];
    mo[MO_CHI] = 1.0 / 3.0 + 2.0 / 3.0 * dthin;
    mo[MO_DTHIN] = dthin;
    mo[MO_J] = j;
    mo[MO_HN] = hn;
    mo[MO_GAM] = gam;
    return xi - z;
}

EOS_FN void m1_copy_mom(const double* a, double* b) {
    for (int k = 0; k < M1_NMOM; k++) b[k] = a[k];
}

// m1::closure (Illinois on [0, 1])
EOS_FN void m1_closure(double e, const double* f, const double* fr, const double* m, int eddington, double* mo) {
    if (!(e > 0.0)) {
        for (int k = 0; k < M1_NMOM; k++) mo[k] = 0.0;
        mo[MO_CHI] = 1.0 / 3.0;
        mo[MO_GAM] = fr[7];
        return;
    }
    double thin[6], thick[6];
    double fv = m1_limits(e, f, fr, m + MGI, thin, thick);
    double ma[M1_NMOM], mb[M1_NMOM], mz[M1_NMOM];
    double fa0 = m1_closure_at(0.0, e, f, fv, fr, m, thin, thick, ma);
    if (eddington || !(fa0 > 0.0)) { m1_copy_mom(ma, mo); return; }
    double fb0 = m1_closure_at(1.0, e, f, fv, fr, m, thin, thick, mb);
    if (!(fb0 < 0.0)) { m1_copy_mom(mb, mo); return; }
    double a = 0.0, fa = fa0, b = 1.0, fb = fb0;
    int side = 0;
    m1_copy_mom(mb, mo);
    for (int it = 0; it < 64; it++) {
        double z = (a * fb - b * fa) / (fb - fa);
        double fz = m1_closure_at(z, e, f, fv, fr, m, thin, thick, mz);
        m1_copy_mom(mz, mo);
        if (fabs(fz) <= 1e-13) break;
        if (fz < 0.0) {
            b = z;
            fb = fz;
            if (side == -1) fa *= 0.5;
            side = -1;
        } else {
            a = z;
            fa = fz;
            if (side == 1) fb *= 0.5;
            side = 1;
        }
        if (b - a <= 1e-15) break;
    }
}

// m1::pressure
EOS_FN void m1_pressure(double e, const double* f, const double* fr, const double* gi, double chi, double* p) {
    if (!(e > 0.0)) {
        for (int c = 0; c < 6; c++) p[c] = 0.0;
        return;
    }
    double thin[6], thick[6];
    m1_limits(e, f, fr, gi, thin, thick);
    double dthick = 1.5 * (1.0 - chi);
    double dthin = 1.0 - dthick;
    for (int c = 0; c < 6; c++) p[c] = dthin * thin[c] + dthick * thick[c];
}

// m1::stress: o[11] = the radiation's ρ, S_i, S_ij, S
EOS_FN void m1_stress(const double* r, const double* chi, const double* fr, const double* m, double* o) {
    for (int k = 0; k < 11; k++) o[k] = 0.0;
    double sg = m[MSQ];
    for (int s = 0; s < M1_NS; s++) {
        int b = s * M1_NV;
        double e = r[b + 1] / sg;
        if (!(e > 0.0)) continue;
        double f[3] = {r[b + 2] / sg, r[b + 3] / sg, r[b + 4] / sg};
        double p[6];
        m1_pressure(e, f, fr, m + MGI, chi[s], p);
        o[0] += e;
        for (int i = 0; i < 3; i++) o[1 + i] += f[i];
        double tr = 0.0;
        for (int c = 0; c < 6; c++) {
            int i = m1_pi(c), j = m1_pj(c);
            double s2 = 0.0;
            for (int k = 0; k < 3; k++)
                for (int l = 0; l < 3; l++) s2 += m[MG + m1_sym(i, k)] * p[m1_sym(k, l)] * m[MG + m1_sym(l, j)];
            o[4 + c] += s2;
            tr += m1_mult(c) * (m[MG + c] * p[c]);
        }
        o[10] += tr;
    }
}

// m1::sources
EOS_FN void m1_sources(double e, double fv, const double* mo, const double* fr, double alpha, double eta, double ka, double ks, double* s) {
    double kas = ka + ks;
    double w = fr[7];
    s[0] = alpha * w * (eta + ks * mo[MO_J] - kas * (e - fv));
    double a = alpha * w * (eta - ka * mo[MO_J]);
    for (int i = 0; i < 3; i++) s[1 + i] = a * fr[3 + i] - alpha * kas * mo[MO_H + i];
}

// m1::jacobian (jm[4k + l] = ∂S_k/∂U_l)
EOS_FN void m1_jacobian(double e, const double* f, const double* fr, const double* m, double dthin, double alpha, double ka, double ks, double* jm) {
    double dthick = 1.0 - dthin;
    double kas = ka + ks;
    double w = fr[7], v2 = fr[6];
    double w2 = w * w;
    double w3 = w2 * w;
    double fu[3];
    m1_contract(m + MGI, f, fu);
    double fm = sqrt(m1_dot(f, fu));
    double fv = m1_dot(f, fr);
    double vf = 0.0, ef = 0.0, fl[3] = {0.0, 0.0, 0.0}, fh[3] = {0.0, 0.0, 0.0};
    if (fm > 0.0) {
        vf = fv / fm;
        ef = e / fm;
        for (int i = 0; i < 3; i++) {
            fl[i] = f[i] / fm;
            fh[i] = fu[i] / fm;
        }
    }
    double q = 1.0 + 2.0 * w2;
    double djde = w2 + dthin * vf * vf * w2 + dthick * (3.0 - 2.0 * w2) * (w2 - 1.0) / q;
    double jfv = 2.0 * w2 * (-1.0 + dthin * ef * vf + 2.0 * dthick * (w2 - 1.0) / q);
    double jff = -2.0 * dthin * w2 * ef * vf * vf;
    double hev = w3 * (-1.0 - dthin * vf * vf + dthick * (2.0 * w2 - 3.0) / q);
    double hef = -dthin * w * vf;
    double hfd = w * (1.0 - dthick * v2 - dthin * ef * vf);
    double hfvv = 2.0 * w3 * (1.0 - dthin * ef * vf - dthick * (v2 + 1.0 / (2.0 * w2 * q)));
    double hfff = 2.0 * dthin * w * ef * vf;
    double hfvf = 2.0 * dthin * w3 * ef * vf * vf;
    double hffv = -dthin * w * ef;
    const double* v = fr;
    const double* vl = fr + 3;
    double djdf[3];
    for (int j = 0; j < 3; j++) djdf[j] = jfv * v[j] + jff * fh[j];
    jm[0] = -alpha * w * (kas - ks * djde);
    for (int j = 0; j < 3; j++) jm[1 + j] = alpha * w * ks * djdf[j] + alpha * w * kas * v[j];
    for (int i = 0; i < 3; i++) {
        double dhde = hev * vl[i] + hef * fl[i];
        jm[4 * (1 + i)] = -alpha * (kas * dhde + w * ka * djde * vl[i]);
        for (int j = 0; j < 3; j++) {
            double d = i == j ? hfd : 0.0;
            double dhdf = d + hfvv * vl[i] * v[j] + hfff * fl[i] * fh[j] + hfvf * vl[i] * fh[j] + hffv * fl[i] * v[j];
            jm[4 * (1 + i) + 1 + j] = -alpha * (kas * dhdf + w * ka * vl[i] * djdf[j]);
        }
    }
}

// m1::solve4 (Gaussian elimination, partial pivoting: the first largest pivot); 0 if singular
EOS_FN int m1_solve4(double* a, double* b, double* x) {
    for (int col = 0; col < 4; col++) {
        int piv = col;
        for (int r = col + 1; r < 4; r++)
            if (fabs(a[4 * r + col]) > fabs(a[4 * piv + col])) piv = r;
        if (!(a[4 * piv + col] != 0.0)) return 0;
        if (piv != col) {
            for (int c = 0; c < 4; c++) {
                double t = a[4 * piv + c];
                a[4 * piv + c] = a[4 * col + c];
                a[4 * col + c] = t;
            }
            double t = b[piv];
            b[piv] = b[col];
            b[col] = t;
        }
        for (int r = col + 1; r < 4; r++) {
            double fct = a[4 * r + col] / a[4 * col + col];
            for (int c = col; c < 4; c++) a[4 * r + c] -= fct * a[4 * col + c];
            b[r] -= fct * b[col];
        }
    }
    for (int r = 3; r >= 0; r--) {
        double s = b[r];
        for (int c = r + 1; c < 4; c++) s -= a[4 * r + c] * x[c];
        x[r] = s / a[4 * r + r];
    }
    return 1;
}

// m1::newton; returns 1 when converged (x the solution)
EOS_FN int m1_newton(const double* x0, const double* xw, double dt, const double* fr, const double* m, const double* co, int eddington, double tol, int iters, double* x) {
    double eta = co[M1_K_ETA], ka = co[M1_K_KA], ks = co[M1_K_KS];
    for (int k = 0; k < 4; k++) x[k] = x0[k];
    double mo[M1_NMOM];
    for (int it = 0; it < iters; it++) {
        double f[3] = {x[1], x[2], x[3]};
        m1_closure(x[0], f, fr, m, eddington, mo);
        double fv = m1_dot(f, fr);
        double s[4];
        m1_sources(x[0], fv, mo, fr, m[MAL], eta, ka, ks, s);
        double r[4];
        for (int k = 0; k < 4; k++) r[k] = x[k] - xw[k] - dt * s[k];
        double err = fabs(r[0]) + fabs(r[1]) + fabs(r[2]) + fabs(r[3]);
        if (err <= tol * (fabs(x[0]) + fabs(xw[0]))) return 1;
        if (!(err < EOS_DOUBLE(0x7ff0000000000000LL))) return 0;
        double jm[16];
        m1_jacobian(x[0], f, fr, m, mo[MO_DTHIN], m[MAL], ka, ks, jm);
        double a[16];
        for (int k = 0; k < 4; k++)
            for (int l = 0; l < 4; l++) a[4 * k + l] = k == l ? 1.0 - dt * jm[4 * k + l] : -(dt * jm[4 * k + l]);
        double b[4] = {-r[0], -r[1], -r[2], -r[3]}, d[4];
        if (!m1_solve4(a, b, d)) return 0;
        for (int k = 0; k < 4; k++) x[k] += d[k];
    }
    return 0;
}

// m1::initial_guess
EOS_FN void m1_initial_guess(const double* xw, double dt, const double* fr, const double* m, const double* co, int eddington, double* x) {
    double f[3] = {xw[1], xw[2], xw[3]};
    double mo[M1_NMOM];
    m1_closure(xw[0], f, fr, m, eddington, mo);
    double w = fr[7];
    double kas = co[M1_K_KA] + co[M1_K_KS];
    double jh = (mo[MO_J] + dt / w * co[M1_K_ETA]) / (1.0 + dt / w * co[M1_K_KA]);
    double hh[3];
    for (int i = 0; i < 3; i++) hh[i] = mo[MO_H + i] / (1.0 + dt / w * kas);
    double hn = -m1_dot(fr, hh);
    x[0] = 4.0 / 3.0 * jh * w * w - 2.0 * w * hn - jh / 3.0;
    for (int i = 0; i < 3; i++) x[1 + i] = 4.0 / 3.0 * jh * w * w * fr[3 + i] + w * hh[i] - w * hn * fr[3 + i];
}

// m1::limit
EOS_FN void m1_limit(double* x, const double* gi) {
    if (!(x[0] > 0.0)) {
        for (int k = 0; k < 4; k++) x[k] = 0.0;
        return;
    }
    double f[3] = {x[1], x[2], x[3]}, fu[3];
    m1_contract(gi, f, fu);
    double f2 = m1_dot(f, fu);
    if (f2 > x[0] * x[0]) {
        double s = x[0] / sqrt(f2);
        for (int i = 0; i < 3; i++) x[1 + i] = f[i] * s;
    }
}

// m1::limit_cell
EOS_FN void m1_limit_cell(double* r, const double* gi) {
    for (int s = 0; s < M1_NS; s++) {
        int b = s * M1_NV;
        if (!(r[b] > 0.0)) r[b] = 0.0;
        m1_limit(r + b + 1, gi);
    }
}

// m1::update_cell: out (15), delta (15); returns the flags m1::FELL_BACK (1: Newton fell back to χ = 1/3 for some
// species) and m1::FAILED (2: it failed with χ = 1/3 too; the species takes the fluid-frame estimate x0)
EOS_FN int m1_update_cell(const double* prm, const double* base, const double* rate, double dt, const double* co, const double* fr, const double* m, double* out, double* delta) {
    int eddington = prm[M1_EDD] != 0.0;
    double tol = prm[M1_TOL];
    int iters = (int)prm[M1_ITER];
    double sg = m[MSQ];
    int fell_back = 0;
    for (int k = 0; k < M1_NR; k++) {
        out[k] = 0.0;
        delta[k] = 0.0;
    }
    for (int s = 0; s < M1_NS; s++) {
        int b = s * M1_NV;
        const double* c = co + s * M1_NK;
        double w[M1_NV];
        for (int k = 0; k < M1_NV; k++) w[k] = base[b + k] + dt * rate[b + k];
        int passive = c[M1_K_ETA] == 0.0 && c[M1_K_KA] == 0.0 && c[M1_K_KS] == 0.0 && c[M1_K_ETA0] == 0.0 && c[M1_K_KA0] == 0.0;
        if (passive) {
            double x[4] = {w[1], w[2], w[3], w[4]};
            m1_limit(x, m + MGI);
            out[b] = w[0] > 0.0 ? w[0] : 0.0;
            for (int k = 0; k < 4; k++) out[b + 1 + k] = x[k];
            continue;
        }
        double xw[4] = {w[1] / sg, w[2] / sg, w[3] / sg, w[4] / sg};
        m1_limit(xw, m + MGI);
        double x0[4], x[4];
        m1_initial_guess(xw, dt, fr, m, c, eddington, x0);
        if (!m1_newton(x0, xw, dt, fr, m, c, eddington, tol, iters, x)) {
            fell_back |= 1;
            if (!m1_newton(x0, xw, dt, fr, m, c, 1, tol, iters, x)) {
                fell_back |= 2;
                for (int k = 0; k < 4; k++) x[k] = x0[k];
            }
        }
        m1_limit(x, m + MGI);
        double mo[M1_NMOM];
        double fx[3] = {x[1], x[2], x[3]};
        m1_closure(x[0], fx, fr, m, eddington, mo);
        double n = (w[0] / sg + dt * m[MAL] * c[M1_K_ETA0]) / (1.0 + dt * m[MAL] * c[M1_K_KA0] / mo[MO_GAM]);
        out[b] = n > 0.0 ? n * sg : 0.0;
        for (int k = 0; k < 4; k++) out[b + 1 + k] = x[k] * sg;
        for (int k = 0; k < M1_NV; k++) delta[b + k] = out[b + k] - w[k];
    }
    return fell_back;
}

// m1::exchange_of
EOS_FN void m1_exchange_of(const double* delta, double* o) {
    for (int k = 0; k < 5; k++) o[k] = 0.0;
    for (int s = 0; s < M1_NS; s++) {
        int b = s * M1_NV;
        o[0] -= delta[b + 1];
        for (int i = 0; i < 3; i++) o[1 + i] -= delta[b + 2 + i];
    }
    o[4] = -(delta[0] - delta[M1_NV]);
}

// m1::theta: th[0] = θ_E (energy, momentum; τ ≥ 0), th[1] = θ_N (lepton number; Y_e in the table)
EOS_FN void m1_theta(const double* prm, const double* ex, double tau, double d, double dye, double* th) {
    double te = 1.0;
    if (ex[0] < 0.0 && tau + ex[0] < 0.0) te = tau > 0.0 ? tau / -ex[0] : 0.0;
    double tn = 1.0;
    double lo = d * prm[M1_YE_MIN], hi = d * prm[M1_YE_MAX];
    if (ex[4] < 0.0 && dye + ex[4] < lo) tn = dye > lo ? (dye - lo) / -ex[4] : 0.0;
    if (ex[4] > 0.0 && dye + ex[4] > hi) tn = dye < hi ? (hi - dye) / ex[4] : 0.0;
    th[0] = te;
    th[1] = tn;
}

// m1::theta_of: E, F_i θ_E; N of ν_e, ν̄_e θ_N; N of ν_x 1
EOS_FN double m1_theta_of(const double* th, int s, int k) {
    return k > 0 ? th[0] : (s == 2 ? 1.0 : th[1]);
}

// m1::cell_flux (mo: 3 × M1_NMOM)
EOS_FN void m1_cell_flux(const double* u, const double* mos, const double* fr, const double* m, int a, double* o) {
    double sg = m[MSQ];
    double alpha = m[MAL], ba = m[MBE + a];
    for (int s = 0; s < M1_NS; s++) {
        int b = s * M1_NV;
        const double* mo = mos + s * M1_NMOM;
        double e = u[b + 1] / sg;
        double f[3] = {u[b + 2] / sg, u[b + 3] / sg, u[b + 4] / sg};
        double fu[3];
        m1_contract(m + MGI, f, fu);
        o[b + 1] = sg * (alpha * fu[a] - ba * e);
        for (int k = 0; k < 3; k++) {
            double pak = 0.0;
            for (int j = 0; j < 3; j++) pak += mo[MO_P + m1_sym(a, j)] * m[MG + m1_sym(j, k)];
            o[b + 2 + k] = sg * (alpha * pak - ba * f[k]);
        }
        double w = fr[7];
        double af = alpha * w * fr[a] - w * ba;
        if (mo[MO_J] > 0.0) {
            double hu[3];
            m1_contract(m + MGI, mo + MO_H, hu);
            af += (alpha * hu[a] + mo[MO_HN] * ba) / mo[MO_J];
        }
        o[b] = u[b] / mo[MO_GAM] * af;
    }
}

// m1::metric_terms
EOS_FN void m1_metric_terms(const double* u, const double* mos, const double* m, double* o) {
    double sg = m[MSQ];
    for (int s = 0; s < M1_NS; s++) {
        int b = s * M1_NV;
        const double* p = mos + s * M1_NMOM + MO_P;
        double e = u[b + 1] / sg;
        double f[3] = {u[b + 2] / sg, u[b + 3] / sg, u[b + 4] / sg};
        double fu[3];
        m1_contract(m + MGI, f, fu);
        double pk = 0.0;
        for (int c = 0; c < 6; c++) pk += m1_mult(c) * (p[c] * m[MK + c]);
        o[b] = 0.0;
        o[b + 1] = sg * (m[MAL] * pk - m1_dot(fu, m + MDA));
        for (int k = 0; k < 3; k++) {
            double fb = 0.0;
            for (int i = 0; i < 3; i++) fb += f[i] * m[MDB + 3 * k + i];
            double pg = 0.0;
            for (int c = 0; c < 6; c++) pg += m1_mult(c) * (p[c] * m[MDG + 6 * k + c]);
            o[b + 2 + k] = sg * (fb - e * m[MDA + k] + 0.5 * m[MAL] * pg);
        }
    }
}

// m1::face
EOS_FN double m1_face(double ull, double ul, double ur, double urr, double fl, double fr, double c, double a0) {
    double ho = 0.5 * (fl + fr);
    double du = ur - ul;
    if (du == 0.0) return ho;
    double dl = ul - ull, dr = urr - ur;
    double phi = fmax(fmin(fmin(dl / du, dr / du), 1.0), 0.0);
    double a = (dl * du < 0.0 && du * dr < 0.0) ? 1.0 : a0;
    return ho - a * (1.0 - phi) * (0.5 * c * du);
}

// m1::a_coefficient
EOS_FN double m1_a_coefficient(double kl, double kr, double h) {
    double x = h * (0.5 * (kl + kr));
    return x > 1.0 ? 1.0 / x : 1.0;
}

// m1::speed
EOS_FN double m1_speed(const double* m, int a) { return m[MAL] * sqrt(m[MGI + m1_sym(a, a)]) + fabs(m[MBE + a]); }

// m1::equilibrium: eq[2s] = B, eq[2s + 1] = 𝓑 (comp: μ_e, μ_p, μ_n, X_n, X_p)
EOS_FN void m1_equilibrium(const double* prm, double y, const double* comp, double* eq) {
    double t = eos_exp(y);
    double eta_e = comp[0] / t;
    double eta_hat = (comp[2] - comp[1]) / t;
    double eta_eq = eta_e - eta_hat;
    double etas[3] = {eta_eq, -eta_eq, 0.0};
    double t2 = t * t;
    double t4 = t2 * t2;
    double mult[3] = {1.0, 1.0, 4.0};
    for (int s = 0; s < M1_NS; s++) {
        double b = prm[LK_PRE4] * t4 * lk_fermi(3, etas[s]) * prm[M1_E_CODE];
        double nb = prm[LK_PRE4] * t2 * t * lk_fermi(2, etas[s]) * prm[M1_N_CODE];
        eq[2 * s] = mult[s] * b;
        eq[2 * s + 1] = mult[s] * nb;
    }
}

// Table::eps_at: ε at (ρ, y = ln T, Y_e)
EOS_FN double m1_eps_at(double rho, double y, double ye) { return eos_exp(eos_tb_interp(EOS_Q_LNE, eos_tb_lnpos(rho), y, ye)) - EOS_TB[12]; }

// the residuals of m1::weak_equilibrium at (y, z): lepton fraction, energy over ρ
EOS_FN void m1_weq_res(const double* prm, double rho, double yl, double u, double y, double z, double* f) {
    double comp[5], eq[6];
    eos_tb_comp(rho, y, z, comp);
    m1_equilibrium(prm, y, comp, eq);
    f[0] = z + (eq[1] - eq[3]) / rho - yl;
    f[1] = (rho * m1_eps_at(rho, y, z) + (eq[0] + eq[2] + eq[4]) - u) / rho;
}

// m1::weak_equilibrium: 1 and (y_eq, Y_e,eq) in out, or 0 (not converged)
EOS_FN int m1_weak_equilibrium(const double* prm, double rho, double y, double ye, const double* nj, double* out) {
    double ylo = EOS_TB[6], yhi = EOS_TB[8], zlo = EOS_TB[9], zhi = EOS_TB[11];
    double yl = ye + (nj[0] - nj[2]) / rho;
    double u = rho * m1_eps_at(rho, y, ye) + (nj[1] + nj[3] + nj[5]);
    double etol = 1e-9 * (1.0 + fabs(u / rho));
    double x = fmin(fmax(y, ylo), yhi), z = fmin(fmax(ye, zlo), zhi);
    for (int it = 0; it < M1_WEQ_ITER; it++) {
        double f[2], fy[2], fz[2];
        m1_weq_res(prm, rho, yl, u, x, z, f);
        double hy = x + 1e-6 <= yhi ? 1e-6 : -1e-6;
        double hz = z + 1e-7 <= zhi ? 1e-7 : -1e-7;
        m1_weq_res(prm, rho, yl, u, x + hy, z, fy);
        m1_weq_res(prm, rho, yl, u, x, z + hz, fz);
        double a = (fy[0] - f[0]) / hy, b = (fz[0] - f[0]) / hz, c = (fy[1] - f[1]) / hy, e = (fz[1] - f[1]) / hz;
        double det = a * e - b * c;
        if (!(det != 0.0) || !(fabs(det) <= 1.7976931348623157e308)) return 0;
        double sy = -(e * f[0] - b * f[1]) / det;
        double sz = -(a * f[1] - c * f[0]) / det;
        double k = fmax(fabs(sy) / 0.5, fabs(sz) / 0.05);
        if (k > 1.0) {
            sy /= k;
            sz /= k;
        }
        double xn = fmin(fmax(x + sy, ylo), yhi);
        double zn = fmin(fmax(z + sz, zlo), zhi);
        int small = fabs(xn - x) < M1_WEQ_TOL_Y && fabs(zn - z) < M1_WEQ_TOL_YE;
        x = xn;
        z = zn;
        if (small) {
            m1_weq_res(prm, rho, yl, u, x, z, f);
            if (fabs(f[0]) <= 1e-9 && fabs(f[1]) <= etol) {
                out[0] = x;
                out[1] = z;
                return 1;
            }
            return 0;
        }
    }
    return 0;
}

// m1::coefficients (nj[2s] = n, nj[2s + 1] = J; the table: EOS_TB)
EOS_FN void m1_coefficients(const double* prm, double rho, double y, double ye, const double* comp, const double* nj, double dt, double* co) {
    double tau100[6] = {100.0, 100.0, 100.0, 100.0, 100.0, 100.0};
    double r[LK_OUT];
    lk_rates(prm, rho, y, ye, comp, tau100, 0, r);
    double eq1[6];
    m1_equilibrium(prm, y, comp, eq1);
    double on = prm[LK_ON_BETA];
    double wt[3] = {0.0, 0.0, 0.0};
    int any = 0;
    if (prm[M1_WEQ] != 0.0) {
        for (int s = 0; s < M1_NS; s++) {
            double ka;
            if (s == 2) ka = eq1[2 * s] > 0.0 ? 4.0 * r[9 + 2] * prm[LK_Q_CODE] / eq1[2 * s] : 0.0;
            else ka = on * r[LK_KA_OUT + 3 + s];
            double k2 = ka * (ka + r[LK_KS_OUT + 3 + s]);
            if (k2 > 0.0) {
                double tau = 1.0 / sqrt(k2);
                wt[s] = tau <= 0.5 * dt ? 1.0 : (tau < dt ? (dt - tau) / (0.5 * dt) : 0.0);
                any |= wt[s] > 0.0;
            }
        }
    }
    double eq[6];
    for (int k = 0; k < 6; k++) eq[k] = eq1[k];
    double yz[2];
    if (any && m1_weak_equilibrium(prm, rho, y, ye, nj, yz)) {
        double comp2[5], eq2[6];
        eos_tb_comp(rho, yz[0], yz[1], comp2);
        m1_equilibrium(prm, yz[0], comp2, eq2);
        for (int s = 0; s < M1_NS; s++)
            if (wt[s] > 0.0)
                for (int k = 0; k < 2; k++) eq[2 * s + k] = eq1[2 * s + k] + wt[s] * (eq2[2 * s + k] - eq1[2 * s + k]);
    }
    for (int s = 0; s < M1_NS; s++) {
        double b = eq[2 * s], nb = eq[2 * s + 1];
        double ka = on * r[LK_KA_OUT + 3 + s], ks = r[LK_KS_OUT + 3 + s], ka0 = on * r[LK_KA_OUT + s];
        if (prm[M1_CORR] != 0.0) {
            double n = nj[2 * s], j = nj[2 * s + 1];
            if (n > 0.0 && j > 0.0 && b > 0.0 && nb > 0.0) {
                double x = (j / n) / (b / nb);
                double cmax = prm[M1_CORR_MAX];
                double c = fmax(fmin(x * x, cmax), 1.0 / cmax);
                ka *= c;
                ks *= c;
                ka0 *= c;
            }
        }
        double* o = co + s * M1_NK;
        if (s == 2) {
            double eta = 4.0 * r[9 + 2] * prm[LK_Q_CODE];
            double eta0 = 4.0 * r[6 + 2] * prm[LK_R_CODE];
            o[M1_K_ETA] = eta;
            o[M1_K_KA] = b > 0.0 ? eta / b : 0.0;
            o[M1_K_KS] = ks;
            o[M1_K_ETA0] = eta0;
            o[M1_K_KA0] = nb > 0.0 ? eta0 / nb : 0.0;
        } else {
            o[M1_K_ETA] = ka * b;
            o[M1_K_KA] = ka;
            o[M1_K_KS] = ks;
            o[M1_K_ETA0] = ka0 * nb;
            o[M1_K_KA0] = ka0;
        }
    }
}

#ifndef EOS_HOST
// m1::closures: the moments (3 × 14 per cell) of every cell's radiation; with want_chi the χ of each species
extern "C" __global__ void m1_closures(const double* __restrict__ rad, const double* __restrict__ q, const double* __restrict__ met, double* __restrict__ mo,
                                       double* __restrict__ chi, BRICK int nc, int eddington, int want_mo, int want_chi) {
    long ncells = FC_STORED(nc);
    long p = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells) return;
    int c[3] = FC_COORDS(p, nc);
    if (!FC_NEAR(c, 1)) return;
    const double* m = met + p * MSZ;
    double fr[8];
    m1_frame(m, q + p * 5 + 1, fr);
    const double* u = rad + p * M1_NR;
    double sg = m[MSQ];
    for (int s = 0; s < M1_NS; s++) {
        int b = s * M1_NV;
        double f[3] = {u[b + 2] / sg, u[b + 3] / sg, u[b + 4] / sg};
        double ms[M1_NMOM];
        m1_closure(u[b + 1] / sg, f, fr, m, eddington, ms);
        if (want_mo)
            for (int k = 0; k < M1_NMOM; k++) mo[(p * M1_NS + s) * M1_NMOM + k] = ms[k];
        if (want_chi) chi[p * M1_NS + s] = ms[MO_CHI];
    }
}

// The coefficients of every cell (zero at and below the atmosphere), as FluidTree's m1_box
extern "C" __global__ void m1_coef(const double* __restrict__ rad, const double* __restrict__ mo, const double* __restrict__ q, const double* __restrict__ ye,
                                   const double* __restrict__ lt, const double* __restrict__ met, double* __restrict__ co, BRICK int nc, double h, double ox, double oy,
                                   double oz, const double* __restrict__ fp, const double* __restrict__ prm, double dt) {
    long ncells = FC_STORED(nc);
    long p = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells) return;
    int c[3] = FC_COORDS(p, nc);
    if (!FC_NEAR(c, 1)) return;
    double* o = co + p * M1_NCOEF;
    double rho = q[p * 5];
    if (!(rho > fc_atm_rho(FC_IN_BOX(p, nc), nc, h, ox, oy, oz, fp))) {
        for (int k = 0; k < M1_NCOEF; k++) o[k] = 0.0;
        return;
    }
    double comp[5];
    eos_tb_comp(rho, lt[p], ye[p], comp);
    const double* u = rad + p * M1_NR;
    double sg = met[p * MSZ + MSQ];
    double nj[6];
    for (int s = 0; s < M1_NS; s++) {
        const double* ms = mo + (p * M1_NS + s) * M1_NMOM;
        nj[2 * s] = u[s * M1_NV] / (sg * ms[MO_GAM]);
        nj[2 * s + 1] = ms[MO_J];
    }
    m1_coefficients(prm, rho, lt[p], ye[p], comp, nj, dt, o);
}

// m1::faces: thread t = a·cells + p, the flux through the low face along a of cell p (zero off the active faces)
extern "C" __global__ void m1_faces(const double* __restrict__ rad, const double* __restrict__ mo, const double* __restrict__ co, const double* __restrict__ q,
                                    const double* __restrict__ met, double* __restrict__ faces, BRICK int nc, int ghost, double h) {
    long ncells = FC_STORED(nc);
    long t = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= 3 * ncells) return;
    int a = t / ncells;
    long p = t % ncells;
    int c[3] = FC_COORDS(p, nc);
    bool ok = true;
    for (int b = 0; b < 3; b++) ok = ok && (b == a ? (c[b] >= ghost && c[b] <= nc - ghost) : (c[b] >= ghost && c[b] < nc - ghost));
    double* o = faces + t * M1_NR;
    if (!ok || !FC_OWN_FACE(c, a)) {
        for (int v = 0; v < M1_NR; v++) o[v] = 0.0;
        return;
    }
    long st[3] = FC_STRIDES(nc);
    long l = p - st[a], r = p;
    double frl[8], frr[8], fl[M1_NR], fr[M1_NR];
    m1_frame(met + l * MSZ, q + l * 5 + 1, frl);
    m1_frame(met + r * MSZ, q + r * 5 + 1, frr);
    m1_cell_flux(rad + l * M1_NR, mo + l * M1_NS * M1_NMOM, frl, met + l * MSZ, a, fl);
    m1_cell_flux(rad + r * M1_NR, mo + r * M1_NS * M1_NMOM, frr, met + r * MSZ, a, fr);
    double cs = fmax(m1_speed(met + l * MSZ, a), m1_speed(met + r * MSZ, a));
    for (int s = 0; s < M1_NS; s++) {
        const double* cl = co + l * M1_NCOEF + s * M1_NK;
        const double* cr = co + r * M1_NCOEF + s * M1_NK;
        double a0 = m1_a_coefficient(cl[M1_K_KA] + cl[M1_K_KS], cr[M1_K_KA] + cr[M1_K_KS], h);
        for (int k = 0; k < M1_NV; k++) {
            int v = s * M1_NV + k;
            o[v] = m1_face(rad[(l - st[a]) * M1_NR + v], rad[l * M1_NR + v], rad[r * M1_NR + v], rad[(r + st[a]) * M1_NR + v], fl[v], fr[v], cs, a0);
        }
    }
}

// m1::rates and m1::update_cell of every active cell: out = the new state (base on the ghosts); with final, the
// limits of the exchange (m1::theta, on CellFluid::tau_fluid) and the exchange applied to the fluid (u, D Y_e), as
// FluidTree's m1_box
extern "C" __global__ void m1_update(const double* __restrict__ base, const double* cur, const double* __restrict__ mo, const double* __restrict__ faces,
                                     const double* __restrict__ co, const double* __restrict__ q, const double* __restrict__ met, double* out, BRICK int nc, int ghost,
                                     double h, double dt, const double* __restrict__ prm, int fin, double* __restrict__ u, double* __restrict__ dye,
                                     int* __restrict__ fallbacks, const double* __restrict__ bc, int mag) {
    long ncells = FC_STORED(nc);
    long p = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells) return;
    int c[3] = FC_COORDS(p, nc);
    bool active = true;
    for (int a = 0; a < 3; a++) active = active && c[a] >= ghost && c[a] < nc - ghost;
    if (!active || !FC_OWNED(p)) {
        for (int v = 0; v < M1_NR; v++) out[p * M1_NR + v] = base[p * M1_NR + v];
        return;
    }
    const double* m = met + p * MSZ;
    long st[3] = FC_STRIDES(nc);
    double gm[M1_NR], rate[M1_NR];
    m1_metric_terms(cur + p * M1_NR, mo + p * M1_NS * M1_NMOM, m, gm);
    for (int v = 0; v < M1_NR; v++) {
        double r = 0.0;
        for (int a = 0; a < 3; a++) r -= (faces[((long)a * ncells + p + st[a]) * M1_NR + v] - faces[((long)a * ncells + p) * M1_NR + v]) / h;
        rate[v] = r + gm[v];
    }
    double fr[8];
    m1_frame(m, q + p * 5 + 1, fr);
    double x[M1_NR], delta[M1_NR];
    int fb = m1_update_cell(prm, base + p * M1_NR, rate, dt, co + p * M1_NCOEF, fr, m, x, delta);
    if (fb & 1) atomicAdd(fallbacks, 1);
    if (fb & 2) atomicAdd(fallbacks + 1, 1);
    if (fin) {
        double ex[5];
        m1_exchange_of(delta, ex);
        double* uu = u + p * 5;
        double th[2];
        // the fluid's part of τ (with a field, mag: τ less the field's energy from the cells' bc; review 4.5)
        double tf = mag ? uu[4] - fl_tau_em(m, q + p * 5, bc + p * 3) : uu[4];
        m1_theta(prm, ex, tf, uu[0], dye[p], th);
        if (th[0] < 1.0 || th[1] < 1.0) {
            for (int v = 0; v < M1_NR; v++) {
                double w = base[p * M1_NR + v] + dt * rate[v];
                x[v] = w + m1_theta_of(th, v / M1_NV, v % M1_NV) * delta[v];
            }
            m1_limit_cell(x, m + MGI);
            double d2[M1_NR];
            for (int v = 0; v < M1_NR; v++) d2[v] = x[v] - (base[p * M1_NR + v] + dt * rate[v]);
            m1_exchange_of(d2, ex);
        }
        bool zero = true;
        for (int k = 0; k < 5; k++) zero = zero && ex[k] == 0.0;
        if (!zero) {
            uu[4] += ex[0];
            for (int k = 0; k < 3; k++) uu[1 + k] += ex[1 + k];
            dye[p] += ex[4];
        }
    }
    for (int v = 0; v < M1_NR; v++) out[p * M1_NR + v] = x[v];
}

// m1::outflow: every ghost cell of level 0 the copy of the nearest active cell, inward flux components zeroed
extern "C" __global__ void m1_outflow(double* __restrict__ rad, BRICK int nc, int ghost) {
    long ncells = FC_STORED(nc);
    long p = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells || !FC_OWNED(p)) return;
    int c[3] = FC_COORDS(p, nc);
    bool active = true;
    for (int a = 0; a < 3; a++) active = active && c[a] >= ghost && c[a] < nc - ghost;
    if (active) return;
    const long st[3] = FC_STRIDES(nc);
    long from = p; // (in the same block: the plan of the blocks checks it)
    for (int a = 0; a < 3; a++) from += ((c[a] < ghost ? ghost : (c[a] > nc - ghost - 1 ? nc - ghost - 1 : c[a])) - c[a]) * st[a];
    const double* r = rad + from * M1_NR;
    double o[M1_NR];
    for (int v = 0; v < M1_NR; v++) o[v] = r[v];
    for (int a = 0; a < 3; a++)
        for (int s = 0; s < M1_NS; s++) {
            int k = s * M1_NV + 2 + a;
            if ((c[a] < ghost && o[k] > 0.0) || (c[a] >= nc - ghost && o[k] < 0.0)) o[k] = 0.0;
        }
    for (int v = 0; v < M1_NR; v++) rad[p * M1_NR + v] = o[v];
}

// m1::limit_cell on every ghost cell (after fc_ghosts' prolongation of the radiation)
extern "C" __global__ void m1_limit_ghosts(double* __restrict__ rad, const double* __restrict__ met, BRICK int nc, int ghost) {
    long ncells = FC_STORED(nc);
    long p = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells || !FC_OWNED(p)) return;
    int c[3] = FC_COORDS(p, nc);
    bool active = true;
    for (int a = 0; a < 3; a++) active = active && c[a] >= ghost && c[a] < nc - ghost;
    if (active) return;
    m1_limit_cell(rad + p * M1_NR, met + p * MSZ + MGI);
}

// FluidTree's m1_left: what leaves through level 0's outer boundary this step, summed by one thread in the
// processor's order (axes, then cells), into left[5]; faces = the fluxes of the second substep (Δt times them)
extern "C" __global__ void m1_left(const double* __restrict__ faces, int nc, int ghost, double h, double dt, double* __restrict__ left) {
    if (blockIdx.x * blockDim.x + threadIdx.x != 0) return;
    long ncells = (long)nc * nc * nc;
    double area = h * h;
    for (int a = 0; a < 3; a++)
        for (long q = 0; q < ncells; q++) {
            int c[3] = {(int)(q / ((long)nc * nc)), (int)((q / nc) % nc), (int)(q % nc)};
            double sign;
            if (c[a] == ghost) sign = -1.0;
            else if (c[a] == nc - ghost) sign = 1.0;
            else continue;
            bool ok = true;
            for (int b = 0; b < 3; b++) ok = ok && (b == a || (c[b] >= ghost && c[b] < nc - ghost));
            if (!ok) continue;
            const double* f = faces + ((long)a * ncells + q) * M1_NR;
            double fx[M1_NR];
            for (int v = 0; v < M1_NR; v++) fx[v] = dt * f[v];
            for (int s = 0; s < M1_NS; s++) {
                left[0] += sign * area * fx[s * M1_NV + 1];
                for (int k = 0; k < 3; k++) left[1 + k] += sign * area * fx[s * M1_NV + 2 + k];
            }
            left[4] += sign * area * (fx[0] - fx[M1_NV]);
        }
}

// CellFluid::stress_energy_points with M1: the radiation's stress-energy added to every cell's (cs, 11 per cell)
extern "C" __global__ void m1_stress_add(const double* __restrict__ rad, const double* __restrict__ chi, const double* __restrict__ q, const double* __restrict__ met,
                                         double* __restrict__ cs, BRICK int nc) {
    long ncells = FC_STORED(nc);
    long p = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= ncells) return;
    int c[3] = FC_COORDS(p, nc);
    if (!FC_NEAR(c, 1)) return;
    const double* m = met + p * MSZ;
    double fr[8], o[11];
    m1_frame(m, q + p * 5 + 1, fr);
    m1_stress(rad + p * M1_NR, chi + p * M1_NS, fr, m, o);
    for (int k = 0; k < 11; k++) cs[p * 11 + k] += o[k];
}
#endif
