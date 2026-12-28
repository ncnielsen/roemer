//! The printed kernels of the Weyl fields against the processor and against the kernels by hand that they replace (with the floor of χ, which came later).

use super::*;
use crate::printed_equations_tests::{different, fields, Random};
use crate::{GpuZ4c, RamExpansionZ4c};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

impl Weyl {
    /// The same with the functions by hand.
    fn by_hand(&self) -> Self {
        let new = Self::new(&self.ctx, self.slab);
        *new.compiled.lock().unwrap() = Some(new.compile(&program_by_hand(self.slab)).unwrap());
        new
    }
}

/// The indices of the fields, the algebra of symmetric tensors and the first difference, as the other kernels have them.
fn helpers() -> &'static str {
    crate::Z4C_SRC.split("#define CHI_FLOOR").next().unwrap()
}

fn program_by_hand(slab: bool) -> String {
    let define = if slab { "#define WEYL_SLAB\n" } else { "" };
    format!("{define}{}\n{}\n{BY_HAND}", helpers(), include_str!("weyl.cu"))
}

#[test]
fn weyl_fields_have_the_bits_of_the_processor() {
    if !crate::gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let (mut all, mut differ) = (0, 0);
    let mut add = |what: &str, a: &[f64], b: &[f64]| {
        let (d, n) = different(a, b);
        println!("{what}: {d} of {n} differ, {} not zero", a.iter().filter(|a| **a != 0.0).count());
        (all, differ) = (all + n, differ + d);
    };
    let mut r = Random(0x2545_f491_4f6c_dd1d);
    for (n, nf, far) in [(21, 22, false), (21, 22, true), (25, 28, true)] {
        let (h, data) = (0.37, fields(&mut r, n, nf, far));
        let mut cpu = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
        if nf == 22 {
            cpu.raw_mut().copy_from_slice(&data);
        } else {
            cpu.raw_mut().chunks_mut(22).zip(data.chunks(nf)).for_each(|(to, from)| to.copy_from_slice(&from[..22]));
        }
        let right = cpu.weyl_fields();
        let mut card = GpuZ4c::new(n, h, nf, &data).unwrap();
        for text in ["printed", "by hand"] {
            card.weyl().unwrap();
            add(&format!("{n}³, {nf} fields, far {far}, {text}"), &right, &card.download_weyl().unwrap());
            card.weyl_fns = card.weyl_fns.by_hand();
        }
        let mut slabs = RamExpansionZ4c::new(n, h, nf, &data, 5).unwrap();
        for text in ["printed", "by hand"] {
            slabs.weyl().unwrap();
            add(&format!("{n}³ in slabs, {nf} fields, far {far}, {text}"), &right, slabs.weyl_fields());
            slabs.weyl_fns = slabs.weyl_fns.by_hand();
        }
    }
    println!("{all} values, {differ} differ");
    assert_eq!(differ, 0);
}

/// On a real card: the time of the Weyl fields, by hand and printed in turns, and of the compilations before a run.
#[test]
#[ignore = "a measurement on a real card, about a minute"]
fn weyl_speed() {
    let median = |v: &mut Vec<f64>| {
        v.sort_by(f64::total_cmp);
        v[v.len() / 2]
    };
    let mut r = Random(0x2545_f491_4f6c_dd1d);
    for n in [65, 129] {
        let data = fields(&mut r, n, 22, false);
        let mut card = GpuZ4c::new(n, 0.37, 22, &data).unwrap();
        let kernels = [card.weyl_fns.by_hand(), card.weyl_fns.clone()];
        let (mut times, mut bits) = ([vec![], vec![]], vec![]);
        for turn in 0..22 {
            let k = turn % 2;
            card.weyl_fns = kernels[k].clone();
            let run = |card: &mut GpuZ4c, calls: usize| {
                let start = std::time::Instant::now();
                (0..calls).for_each(|_| card.weyl().unwrap());
                card.gpu.stream.synchronize().unwrap();
                start.elapsed().as_secs_f64() / calls as f64
            };
            // (the first call of each compiles; then so many that a turn takes about 0.2 s)
            let one = run(&mut card, if turn < 2 { 1 } else { 3 });
            if turn < 2 {
                bits.push(card.download_weyl().unwrap());
                continue;
            }
            times[k].push(run(&mut card, ((0.2 / one) as usize).clamp(1, 5000)));
        }
        let (differ, all) = different(&bits[0], &bits[1]);
        let [hand, printed] = [0, 1].map(|k| median(&mut times[k]) / (n * n * n) as f64 * 1e9);
        println!("{n}³: by hand {hand:.3} ns, printed {printed:.3} ns a point: ratio {:.3} (O5: at least 0.90); {differ} of {all} values differ", hand / printed);
        assert_eq!(differ, 0);
    }
    // what a run with waves compiles beside its stage: before, one program with the kernels of a whole grid and of slabs
    let card = GpuZ4c::new(9, 0.37, 22, &fields(&mut r, 9, 22, false)).unwrap();
    let slab_kernels = include_str!("weyl.cu").split("#else").nth(1).unwrap().split("#endif").next().unwrap();
    let base = crate::default_z4c_source();
    let before = format!("{base}\n{}\n{slab_kernels}\n{BY_HAND}", include_str!("weyl.cu"));
    let seconds = |program: &str, names: &[&str]| {
        let start = std::time::Instant::now();
        device::compile(&card.weyl_fns.ctx, program, names).unwrap();
        start.elapsed().as_secs_f64()
    };
    for turn in 1..=3 {
        println!(
            "compilation {turn}: before {:.2} s, now {:.2} s and, once waves are asked for, {:.2} s",
            seconds(&before, &["z4c_rhs_band", "weyl_kernel"]),
            seconds(&base, &["z4c_rhs_band"]),
            seconds(&program(false), &["weyl_kernel"])
        );
    }
}

const BY_HAND: &str = r#"
__device__ void k_physical_point(const double* __restrict__ u, double* __restrict__ kp, long long npl, long long p) {
    double chi = u[CHI * npl + p] < 1e-6 ? 1e-6 : u[CHI * npl + p];
    double ktr = u[KHAT * npl + p] + 2.0 * u[THETA * npl + p];
    for (int c = 0; c < 6; c++)
        kp[c * npl + p] = u[(AT + c) * npl + p] / chi + u[(GT + c) * npl + p] / chi * ktr / 3.0;
}
__device__ void full6(const double* s, double* m) {
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) m[i * 3 + j] = s[sym6(i, j)];
}

__device__ double d2(const double* u, long long q, long long sa, long long sb, double h) {
    double h2 = h * h;
    if (sa == sb)
        return (-u[q + 2 * sa] + 16.0 * u[q + sa] - 30.0 * u[q] + 16.0 * u[q - sa] - u[q - 2 * sa]) / (12.0 * h2);
    const double w[5] = {1.0, -8.0, 0.0, 8.0, -1.0};
    double s = 0.0;
    for (int i = 0; i < 5; i++) {
        if (w[i] == 0.0) continue;
        long long bi = q + (i - 2) * sa;
        for (int j = 0; j < 5; j++) {
            if (w[j] == 0.0) continue;
            s += w[i] * w[j] * u[bi + (j - 2) * sb];
        }
    }
    return s / (144.0 * h2);
}

// ---- Ricci tensor of γ = γ̃/χ (solver::z4c::ricci_conformal) ----
__device__ void ricci_conformal(double chi, const double* dchi, const double* ddchi, const double* gt,
                                const double (*dgt)[6], const double (*ddgt)[6], const double* gam,
                                const double (*dgam)[3], double* out) {
    double gi[6];
    inverse6(gt, gi);
    double gm[9], gim[9], dgm[3][9];
    full6(gt, gm);
    full6(gi, gim);
    for (int k = 0; k < 3; k++) full6(dgt[k], dgm[k]);
#define G(i, j) gm[3 * (i) + (j)]
#define GI(i, j) gim[3 * (i) + (j)]
#define DG(k, i, j) dgm[k][3 * (i) + (j)]
    double c_low[3][3][3], c_up[3][3][3];
    for (int k = 0; k < 3; k++)
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) c_low[k][i][j] = 0.5 * (DG(i, k, j) + DG(j, k, i) - DG(k, i, j));
    for (int k = 0; k < 3; k++)
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) {
                double s = -0.0;
                for (int l = 0; l < 3; l++) s += GI(k, l) * c_low[l][i][j];
                c_up[k][i][j] = s;
            }
    double dd_chi[3][3];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            double s = -0.0;
            for (int k = 0; k < 3; k++) s += c_up[k][i][j] * dchi[k];
            dd_chi[i][j] = ddchi[i * 3 + j] - s;
        }
    double lap_chi = -0.0, grad2 = -0.0;
    for (int l = 0; l < 3; l++) {
        double s = -0.0;
        for (int m = 0; m < 3; m++) s += GI(l, m) * dd_chi[l][m];
        lap_chi += s;
    }
    for (int l = 0; l < 3; l++) {
        double s = -0.0;
        for (int m = 0; m < 3; m++) s += GI(l, m) * dchi[l] * dchi[m];
        grad2 += s;
    }
    for (int c = 0; c < 6; c++) {
        const int I[6] = {0, 0, 0, 1, 1, 2}, J[6] = {0, 1, 2, 1, 2, 2};
        int i = I[c], j = J[c];
        double r = 0.0;
        for (int l = 0; l < 3; l++)
            for (int m = 0; m < 3; m++) r -= 0.5 * GI(l, m) * ddgt[l * 3 + m][c];
        for (int k = 0; k < 3; k++) {
            r += 0.5 * (G(k, i) * dgam[j][k] + G(k, j) * dgam[i][k]);
            r += gam[k] * 0.5 * (c_low[i][j][k] + c_low[j][i][k]);
        }
        for (int l = 0; l < 3; l++)
            for (int m = 0; m < 3; m++) {
                double s = 0.0;
                for (int k = 0; k < 3; k++) {
                    s += c_up[k][l][i] * c_low[j][k][m] + c_up[k][l][j] * c_low[i][k][m];
                    s += c_up[k][i][m] * c_low[k][l][j];
                }
                r += GI(l, m) * s;
            }
        double r_chi = (dd_chi[i][j] + G(i, j) * lap_chi) / (2.0 * chi)
                     - (dchi[i] * dchi[j] + 3.0 * G(i, j) * grad2) / (4.0 * chi * chi);
        out[c] = r + r_chi;
    }
#undef G
#undef GI
#undef DG
}

__device__ void weyl_eb(const double* gamma, const double (*dgamma)[6], const double* ricci, const double* k,
                        const double (*dk)[6], double* e, double* b) {
    double gi[6];
    inverse6(gamma, gi);
#define Gm(i, j) gamma[sym6(i, j)]
#define GU(i, j) gi[sym6(i, j)]
#define KK(i, j) k[sym6(i, j)]
#define DGm(c, i, j) dgamma[c][sym6(i, j)]
    double ktr = -0.0;
    for (int i = 0; i < 3; i++) {
        double t = -0.0;
        for (int j = 0; j < 3; j++) t += GU(i, j) * KK(i, j);
        ktr += t;
    }
    double chr[3][3][3];
    for (int m = 0; m < 3; m++)
        for (int a = 0; a < 3; a++)
            for (int bb = 0; bb < 3; bb++) {
                double s = -0.0;
                for (int l = 0; l < 3; l++) s += GU(m, l) * (DGm(a, l, bb) + DGm(bb, l, a) - DGm(l, a, bb));
                chr[m][a][bb] = 0.5 * s;
            }
    double sqrt_g = sqrt(det6(gamma));
    double bm[3][3];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            double s = 0.0;
            for (int m = 0; m < 3; m++)
                for (int kx = 0; kx < 3; kx++)
                    for (int l = 0; l < 3; l++) {
                        double lv;
                        if ((m == 0 && kx == 1 && l == 2) || (m == 1 && kx == 2 && l == 0) || (m == 2 && kx == 0 && l == 1)) lv = 1.0;
                        else if ((m == 0 && kx == 2 && l == 1) || (m == 2 && kx == 1 && l == 0) || (m == 1 && kx == 0 && l == 2)) lv = -1.0;
                        else lv = 0.0;
                        if (lv != 0.0) {
                            double t = -0.0;
                            for (int mm = 0; mm < 3; mm++) t += chr[mm][kx][l] * KK(mm, j) + chr[mm][kx][j] * KK(l, mm);
                            double dkk = dk[kx][sym6(l, j)] - t;
                            s += Gm(i, m) * lv * dkk;
                        }
                    }
            bm[i][j] = s / sqrt_g;
        }
    const int I[6] = {0, 0, 0, 1, 1, 2}, J[6] = {0, 1, 2, 1, 2, 2};
    for (int c = 0; c < 6; c++) {
        int i = I[c], j = J[c];
        double kkj = -0.0;
        for (int a = 0; a < 3; a++) {
            double t = -0.0;
            for (int l = 0; l < 3; l++) t += KK(i, a) * GU(a, l) * KK(l, j);
            kkj += t;
        }
        e[c] = ricci[c] + ktr * KK(i, j) - kkj;
        b[c] = 0.5 * (bm[i][j] + bm[j][i]);
    }
#undef Gm
#undef GU
#undef KK
#undef DGm
}

// Weyl E_ij, B_ij at one point into out[0..12]; u and kp hold npl points per field,
// pl is the point's local index, S the strides.
__device__ void weyl_point(const double* __restrict__ u, const double* __restrict__ kp, long long npl, long long pl,
                           const long long* S, double h, double* out) {
#define Q(f) ((long long)(f) * npl + pl)
    double chi = u[Q(CHI)] < 1e-6 ? 1e-6 : u[Q(CHI)];
    double gt[6], gam[3];
    for (int c = 0; c < 6; c++) gt[c] = u[Q(GT + c)];
    for (int i = 0; i < 3; i++) gam[i] = u[Q(GAM + i)];
    double dchi[3], ddchi[9], dgt[3][6], ddgt[9][6], dgam[3][3], dk[3][6];
    for (int k = 0; k < 3; k++) {
        dchi[k] = d1(u, Q(CHI), S[k], h);
        for (int c = 0; c < 6; c++) dgt[k][c] = d1(u, Q(GT + c), S[k], h);
        for (int i = 0; i < 3; i++) dgam[k][i] = d1(u, Q(GAM + i), S[k], h);
        for (int l = 0; l < 3; l++) {
            ddchi[k * 3 + l] = d2(u, Q(CHI), S[k], S[l], h);
            for (int c = 0; c < 6; c++) ddgt[k * 3 + l][c] = d2(u, Q(GT + c), S[k], S[l], h);
        }
        for (int c = 0; c < 6; c++) dk[k][c] = d1(kp, (long long)c * npl + pl, S[k], h);
    }
    double ric[6];
    ricci_conformal(chi, dchi, ddchi, gt, dgt, ddgt, gam, dgam, ric);
    double gamma[6], dgamma[3][6], kk[6];
    for (int c = 0; c < 6; c++) gamma[c] = gt[c] / chi;
    for (int k = 0; k < 3; k++)
        for (int c = 0; c < 6; c++) dgamma[k][c] = dgt[k][c] / chi - gt[c] * dchi[k] / (chi * chi);
    for (int c = 0; c < 6; c++) kk[c] = kp[(long long)c * npl + pl];
    weyl_eb(gamma, dgamma, ric, kk, dk, out, out + 6);
#undef Q
}
"#;
