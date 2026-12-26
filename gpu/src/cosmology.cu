// Cosmology on the GPU (roadmap 7g): periodic boundaries by ghost points, the radiation fluid p = rho/3 and the
// cosmological lapse, written line by line from numerical_relativity::cosmology (fluid.rs, CosmoEvolver::rhs_of) so
// that every value agrees bit for bit (no fused multiply-add; sqrt is correctly rounded on both sides).
//
// Layout: field-major on the padded box of np = n + 2*CG points per side (CG = 3 ghost layers), point index
// (ix*np + iy)*np + iz; the interior (the periodic box's n^3 points) is [CG, CG + n)^3.
//
// The host prepends the Z4c field offsets (F_CHI, F_GT, F_KHAT, F_AT, F_THETA, F_ALPHA, F_BETA, NZ4C) and, for this
// module, the helpers RAD_HELPERS (sym6, det6, inverse6, as in z4c.cu); RAD_COMMON (below the marker) is also
// appended to the Z4c kernels for the fluid's stress-energy. The rates at one point are functions of the point's place and the
// strides of its storage; the kernels of a whole padded box call them here, those of a block in multi/periodic.cu (which takes
// this file with Z4C_BLOCKS, without the part between the marks).

#define CG 3

// ---- RAD_COMMON begin ----
#define RAD_CS2 (1.0 / 3.0)
#define RAD_WENO_EPS 1e-12

// cosmology::fluid::con2prim
__device__ void rad_con2prim(const double* u, const double* gi, double sqrtg, double* q) {
    double e = u[0] / sqrtg;
    double s[3] = {u[1] / sqrtg, u[2] / sqrtg, u[3] / sqrtg};
    double su[3];
    for (int i = 0; i < 3; i++) su[i] = gi[sym6(i, 0)] * s[0] + gi[sym6(i, 1)] * s[1] + gi[sym6(i, 2)] * s[2];
    double s2 = su[0] * s[0] + su[1] * s[1] + su[2] * s[2];
    double smax = (1.0 - 1e-12) * (e * e);
    double s2c = s2, scale = 1.0;
    if (s2 > smax) { s2c = smax; scale = sqrt(smax / s2); }
    double rho = sqrt(4.0 * (e * e) - 3.0 * s2c) - e;
    double p = rho * RAD_CS2;
    double w = scale / (e + p);
    q[0] = rho; q[1] = su[0] * w; q[2] = su[1] * w; q[3] = su[2] * w;
}

// z4c_grid::at_least: chi, at least the run's floor (CosmoGauge::chi_floor)
__device__ __forceinline__ double rad_chi(double chi, double floor) { return chi < floor ? floor : chi; }

// cosmology::fluid::metric
__device__ void rad_metric(double chi, const double* gt, double* g, double* gi, double* sqrtg) {
    for (int c = 0; c < 6; c++) g[c] = gt[c] / chi;
    inverse6(g, gi);
    *sqrtg = sqrt(det6(g));
}
// ---- RAD_COMMON end ----

// cosmology::fluid::prim2con: (Ẽ, S̃_i) into u, returns v_i v^i
__device__ double rad_prim2con(const double* q, const double* g, double sqrtg, double* u) {
    double vl[3];
    for (int i = 0; i < 3; i++) vl[i] = g[sym6(i, 0)] * q[1] + g[sym6(i, 1)] * q[2] + g[sym6(i, 2)] * q[3];
    double vsq = vl[0] * q[1] + vl[1] * q[2] + vl[2] * q[3];
    double p = q[0] * RAD_CS2;
    double hw2 = (q[0] + p) / (1.0 - vsq);
    double e = hw2 - p;
    u[0] = sqrtg * e; u[1] = sqrtg * (hw2 * vl[0]); u[2] = sqrtg * (hw2 * vl[1]); u[3] = sqrtg * (hw2 * vl[2]);
    return vsq;
}

// cosmology::fluid::weno_z5
__device__ double rad_weno(double fm2, double fm1, double f0, double fp1, double fp2) {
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
    double r0 = tau / (b0 + RAD_WENO_EPS), r1 = tau / (b1 + RAD_WENO_EPS), r2 = tau / (b2 + RAD_WENO_EPS);
    double a0 = 0.1 * (1.0 + r0 * r0);
    double a1 = 0.6 * (1.0 + r1 * r1);
    double a2 = 0.3 * (1.0 + r2 * r2);
    return (a0 * p0 + a1 * p1 + a2 * p2) / (a0 + a1 + a2);
}

// cosmology::fluid::side
__device__ void rad_side(const double* q, int a, const double* g, const double* gi, double sqrtg, double alpha, const double* beta,
                         double* f, double* u, double* lm, double* lp) {
    double vsq = rad_prim2con(q, g, sqrtg, u);
    double p = q[0] * RAD_CS2;
    double va = q[1 + a];
    double adv = alpha * va - beta[a];
    double ap = alpha * sqrtg * p;
    f[0] = u[0] * adv + ap * va; f[1] = u[1] * adv; f[2] = u[2] * adv; f[3] = u[3] * adv;
    f[1 + a] += ap;
    double gaa = gi[sym6(a, a)];
    double disc = (1.0 - vsq) * (gaa * (1.0 - vsq * RAD_CS2) - va * va * (1.0 - RAD_CS2));
    double sq = sqrt(RAD_CS2) * sqrt(fmax(disc, 0.0));
    double fac = alpha / (1.0 - vsq * RAD_CS2);
    *lp = fac * (va * (1.0 - RAD_CS2) + sq) - beta[a];
    *lm = fac * (va * (1.0 - RAD_CS2) - sq) - beta[a];
}

// cosmology::fluid::physical
__device__ bool rad_physical(const double* q, const double* g) {
    double vsq = 0.0;
    for (int i = 0; i < 3; i++) vsq += (g[sym6(i, 0)] * q[1] + g[sym6(i, 1)] * q[2] + g[sym6(i, 2)] * q[3]) * q[1 + i];
    return q[0] > 0.0 && vsq < 1.0;
}

__device__ __forceinline__ double rad_mid(const double* u, long long q, long long s) {
    return (-u[q - s] + 7.0 * u[q] + 7.0 * u[q + s] - u[q + 2 * s]) / 12.0;
}

// cosmology::fluid::face_flux for the face between padded points b and b + s (s: the axis' point stride)
__device__ void rad_face(const double* __restrict__ u, const double* __restrict__ qv, long long npts, long long b, long long s, int a, double chi_floor, double* out) {
    const int GF[11] = {F_CHI, F_GT, F_GT + 1, F_GT + 2, F_GT + 3, F_GT + 4, F_GT + 5, F_ALPHA, F_BETA, F_BETA + 1, F_BETA + 2};
    double geom[11];
    for (int c = 0; c < 11; c++) geom[c] = rad_mid(u, (long long)GF[c] * npts + b, s);
    double gt[6];
    for (int c = 0; c < 6; c++) gt[c] = geom[1 + c];
    double g[6], gi[6], sqrtg;
    rad_metric(rad_chi(geom[0], chi_floor), gt, g, gi, &sqrtg);
    double alpha = geom[7];
    double beta[3] = {geom[8], geom[9], geom[10]};
    double ql[4], qr[4];
    for (int c = 0; c < 4; c++) {
        const double* v = qv + (long long)c * npts + b;
        ql[c] = rad_weno(v[-2 * s], v[-s], v[0], v[s], v[2 * s]);
        qr[c] = rad_weno(v[3 * s], v[2 * s], v[s], v[0], v[-s]);
    }
    if (!rad_physical(ql, g))
        for (int c = 0; c < 4; c++) ql[c] = qv[(long long)c * npts + b];
    if (!rad_physical(qr, g))
        for (int c = 0; c < 4; c++) qr[c] = qv[(long long)c * npts + b + s];
    double fl[4], ul[4], fr[4], ur[4], lml, lpl, lmr, lpr;
    rad_side(ql, a, g, gi, sqrtg, alpha, beta, fl, ul, &lml, &lpl);
    rad_side(qr, a, g, gi, sqrtg, alpha, beta, fr, ur, &lmr, &lpr);
    double sp = fmax(0.0, fmax(lpl, lpr));
    double sm = fmin(0.0, fmin(lml, lmr));
    for (int c = 0; c < 4; c++) out[c] = (sp * fl[c] - sm * fr[c] + sp * sm * (ur[c] - ul[c])) / (sp - sm);
}

// the primitive states (rho, v^i) at place p of a storage of npts points
__device__ __forceinline__ void rad_primitives(const double* __restrict__ u, double* __restrict__ q, long long npts, long long p, double chi_floor) {
    double gt[6];
    for (int c = 0; c < 6; c++) gt[c] = u[(long long)(F_GT + c) * npts + p];
    double g[6], gi[6], sqrtg;
    rad_metric(rad_chi(u[(long long)F_CHI * npts + p], chi_floor), gt, g, gi, &sqrtg);
    double uf[4], qq[4];
    for (int c = 0; c < 4; c++) uf[c] = u[(long long)(NZ4C + c) * npts + p];
    rad_con2prim(uf, gi, sqrtg, qq);
    for (int c = 0; c < 4; c++) q[(long long)c * npts + p] = qq[c];
}

// cosmology::fluid::fluid_rhs at place p (S: the storage's stride along each axis) into out[0..4)
__device__ __forceinline__ void rad_rates(const double* __restrict__ u, const double* __restrict__ qv, long long npts, long long p, const long long* S,
                                          double h, double chi_floor, double* out) {
#define U(f) u[(long long)(f) * npts + p]
    // fluxes: the face +½ and the face −½ along each axis
    double fp[3][4], fm[3][4];
    for (int a = 0; a < 3; a++) {
        rad_face(u, qv, npts, p, S[a], a, chi_floor, fp[a]);
        rad_face(u, qv, npts, p - S[a], S[a], a, chi_floor, fm[a]);
    }
    // the source (cosmology::fluid::source)
    const int DF[11] = {F_CHI, F_GT, F_GT + 1, F_GT + 2, F_GT + 3, F_GT + 4, F_GT + 5, F_ALPHA, F_BETA, F_BETA + 1, F_BETA + 2};
    double dz[3][11];
    for (int k = 0; k < 3; k++)
        for (int c = 0; c < 11; c++) {
            long long q0 = (long long)DF[c] * npts + p, s = S[k];
            dz[k][c] = (-u[q0 + 2 * s] + 8.0 * u[q0 + s] - 8.0 * u[q0 - s] + u[q0 - 2 * s]) / (12.0 * h);
        }
    double chi = rad_chi(U(F_CHI), chi_floor);
    double gt[6];
    for (int c = 0; c < 6; c++) gt[c] = U(F_GT + c);
    double g[6], gi[6], sqrtg;
    rad_metric(chi, gt, g, gi, &sqrtg);
    double ktr = U(F_KHAT) + 2.0 * U(F_THETA);
    double kk[6];
    for (int c = 0; c < 6; c++) kk[c] = U(F_AT + c) / chi + g[c] * ktr / 3.0;
    double alpha = U(F_ALPHA);
    double uf[4], q[4];
    for (int c = 0; c < 4; c++) { uf[c] = U(NZ4C + c); q[c] = qv[(long long)c * npts + p]; }
    double pr = q[0] * RAD_CS2;
    double s[3] = {uf[1] / sqrtg, uf[2] / sqrtg, uf[3] / sqrtg};
    double su[3];
    for (int i = 0; i < 3; i++) su[i] = gi[sym6(i, 0)] * s[0] + gi[sym6(i, 1)] * s[1] + gi[sym6(i, 2)] * s[2];
    double sk = 0.0, sup[6];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            double v = su[i] * q[1 + j] + pr * gi[sym6(i, j)];
            sk += v * kk[sym6(i, j)];
            if (i <= j) sup[sym6(i, j)] = v;
        }
    double sda = 0.0;
    for (int i = 0; i < 3; i++) sda += su[i] * dz[i][7];
    double src[4];
    src[0] = alpha * sqrtg * sk - sqrtg * sda;
    for (int i = 0; i < 3; i++) {
        double sdg = 0.0;
        for (int j = 0; j < 3; j++)
            for (int l = 0; l < 3; l++) {
                int c = sym6(j, l);
                double dg = dz[i][1 + c] / chi - gt[c] * dz[i][0] / (chi * chi);
                sdg += sup[c] * dg;
            }
        double sdb = 0.0;
        for (int j = 0; j < 3; j++) sdb += uf[1 + j] * dz[i][8 + j];
        src[1 + i] = -uf[0] * dz[i][7] + sdb + 0.5 * alpha * sqrtg * sdg;
    }
    for (int c = 0; c < 4; c++) {
        double div = 0.0;
        for (int a = 0; a < 3; a++) div += (fp[a][c] - fm[a][c]) / h;
        out[c] = src[c] - div;
    }
#undef U
}

// cosmology::lapse_rhs at place p: ℋα − (μa)α(K − K_ref)
__device__ __forceinline__ double lapse_rate(const double* __restrict__ u, long long npts, long long p, double hc, double mua, double kref) {
    double al = u[(long long)F_ALPHA * npts + p];
    double k = u[(long long)F_KHAT * npts + p] + 2.0 * u[(long long)F_THETA * npts + p];
    return hc * al - mua * al * (k - kref);
}

#ifndef Z4C_BLOCKS  // kernels of a whole padded box
// copy the n^3 interior to the ghost layers (periodic), all nf fields
extern "C" __global__ void cosmo_periodic_fill(double* __restrict__ u, int n, int nf) {
    int np = n + 2 * CG;
    long long npts = (long long)np * np * np;
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npts) return;
    int iz = p % np, iy = (p / np) % np, ix = p / ((long long)np * np);
    bool ghost = ix < CG || ix >= n + CG || iy < CG || iy >= n + CG || iz < CG || iz >= n + CG;
    if (!ghost) return;
    int jx = (ix - CG + n) % n + CG, jy = (iy - CG + n) % n + CG, jz = (iz - CG + n) % n + CG;
    long long src = ((long long)jx * np + jy) * np + jz;
    for (int f = 0; f < nf; f++) u[(long long)f * npts + p] = u[(long long)f * npts + src];
}

// the primitive states at every padded point
extern "C" __global__ void cosmo_prim(const double* __restrict__ u, double* __restrict__ q, int n, double chi_floor) {
    int np = n + 2 * CG;
    long long npts = (long long)np * np * np;
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npts) return;
    rad_primitives(u, q, npts, p, chi_floor);
}

// at each interior point: the fluid's right-hand side (written over r's fluid rows) if fluid != 0, and the cosmological lapse
// added to r's α row if lapse != 0
extern "C" __global__ void cosmo_rhs(const double* __restrict__ u, const double* __restrict__ qv, double* __restrict__ r,
                                     int n, double h, int fluid, int lapse, double hc, double mua, double kref, double chi_floor) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= (long long)n * n * n) return;
    int iz = CG + t % n, iy = CG + (t / n) % n, ix = CG + t / ((long long)n * n);
    int np = n + 2 * CG;
    long long npts = (long long)np * np * np;
    long long p = ((long long)ix * np + iy) * np + iz;
    const long long S[3] = {(long long)np * np, (long long)np, 1};
    if (fluid) {
        double rates[4];
        rad_rates(u, qv, npts, p, S, h, chi_floor, rates);
        for (int c = 0; c < 4; c++) r[(long long)(NZ4C + c) * npts + p] = rates[c];
    }
    if (lapse) {
        long long qa = (long long)F_ALPHA * npts + p;
        r[qa] = r[qa] + lapse_rate(u, npts, p, hc, mua, kref);
    }
}

extern "C" __global__ void cosmo_copy(const double* __restrict__ a, double* __restrict__ b, long long len) {
    long long i = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (i < len) b[i] = a[i];
}
#endif  // Z4C_BLOCKS
