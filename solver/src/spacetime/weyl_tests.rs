//! The list against the functions as they were before it (with the floor of χ, which came later), point by point: the same bits.

use super::*;
use crate::spacetime::z4c::{det, inverse, sym6};

/// A cube of numbers without any smoothness.
struct Cube {
    data: Vec<f64>,
    stride: usize,
    n: usize,
    h: f64,
}

fn shifted(mut p: [usize; 3], a: usize, k: isize) -> [usize; 3] {
    p[a] = p[a].wrapping_add_signed(k);
    p
}

impl Cube {
    /// With χ of zero and below; `far`: also with numbers of 10^−310 to 10^290 and blocks of zeros of either sign.
    fn random(n: usize, stride: usize, far: bool) -> Self {
        let mut x = 0x2545_f491_4f6c_dd1du64;
        let mut random = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut data: Vec<f64> = (0..n * n * n * stride).map(|_| 0.2 * random() - 0.1).collect();
        for u in data.chunks_mut(stride) {
            for diagonal in [1, 4, 6] {
                u[diagonal] += 1.0;
            }
            u[Z_CHI] = 0.1 + 0.8 * random();
            match (random() * 20.0) as usize {
                0 => u[Z_CHI] = -0.01 * random(),
                1 => u[Z_CHI] = 0.0,
                2 => u[Z_CHI] = 1e-9 * random(),
                _ => {}
            }
            if far && random() < 0.02 {
                u[(random() * 22.0) as usize] *= [1e-290, 1e-310, 1e200, 1e290][(random() * 4.0) as usize];
            }
        }
        if far {
            for (f, value) in [(Z_THETA, 0.0), (Z_GAM, -0.0), (Z_GT + 1, 1e-295)] {
                data.chunks_mut(stride).take(n * n * n / 2).for_each(|u| u[f] = value);
            }
        }
        Self { data, stride, n, h: 0.37 }
    }
    fn base(&self, p: [usize; 3]) -> usize {
        ((p[0] * self.n + p[1]) * self.n + p[2]) * self.stride
    }
    fn d1(&self, p: [usize; 3], a: usize, f: usize) -> f64 {
        d1(|k| self.data[self.base(shifted(p, a, k)) + f], self.h)
    }
    fn d2(&self, p: [usize; 3], a: usize, b: usize, f: usize) -> f64 {
        if a == b {
            return d2(|k| self.data[self.base(shifted(p, a, k)) + f], self.h);
        }
        d2_mixed(|i, j| self.data[self.base(shifted(shifted(p, a, i), b, j)) + f], self.h)
    }
    fn k_physical(&self, p: [usize; 3]) -> [f64; 6] {
        let u = &self.data[self.base(p)..][..Z4C_FIELDS];
        let chi = if u[Z_CHI] < 1e-6 { 1e-6 } else { u[Z_CHI] };
        let ktr = u[Z_KHAT] + 2.0 * u[Z_THETA];
        std::array::from_fn(|c| u[Z_AT + c] / chi + u[Z_GT + c] / chi * ktr / 3.0)
    }
}

fn point_before(g: &Cube, p: [usize; 3], kphys: impl Fn([usize; 3]) -> [f64; 6]) -> ([f64; 6], [f64; 6]) {
    let u = &g.data[g.base(p)..][..Z4C_FIELDS];
    let chi = if u[Z_CHI] < 1e-6 { 1e-6 } else { u[Z_CHI] };
    let gt: [f64; 6] = std::array::from_fn(|c| u[Z_GT + c]);
    let gam = [u[Z_GAM], u[Z_GAM + 1], u[Z_GAM + 2]];
    let mut dchi = [0.0; 3];
    let mut ddchi = [0.0; 9];
    let mut dgt = [[0.0; 6]; 3];
    let mut ddgt = [[0.0; 6]; 9];
    let mut dgam = [[0.0; 3]; 3];
    let mut dk = [[0.0; 6]; 3];
    for k in 0..3 {
        dchi[k] = g.d1(p, k, Z_CHI);
        for c in 0..6 {
            dgt[k][c] = g.d1(p, k, Z_GT + c);
        }
        for i in 0..3 {
            dgam[k][i] = g.d1(p, k, Z_GAM + i);
        }
        for l in 0..3 {
            ddchi[k * 3 + l] = g.d2(p, k, l, Z_CHI);
            for c in 0..6 {
                ddgt[k * 3 + l][c] = g.d2(p, k, l, Z_GT + c);
            }
        }
        let kat = |s: isize| kphys(shifted(p, k, s));
        let (m2, m1, p1, p2) = (kat(-2), kat(-1), kat(1), kat(2));
        for c in 0..6 {
            dk[k][c] = (-p2[c] + 8.0 * p1[c] - 8.0 * m1[c] + m2[c]) / (12.0 * g.h);
        }
    }
    let ricci = ricci_conformal(chi, &dchi, &ddchi, &gt, &dgt, &ddgt, &gam, &dgam);
    let gamma: [f64; 6] = std::array::from_fn(|c| gt[c] / chi);
    let mut dgamma = [[0.0; 6]; 3];
    for k in 0..3 {
        for c in 0..6 {
            dgamma[k][c] = dgt[k][c] / chi - gt[c] * dchi[k] / (chi * chi);
        }
    }
    weyl_eb(&gamma, &dgamma, &ricci, &kphys(p), &dk)
}

fn weyl_eb(gamma: &[f64; 6], dgamma: &[[f64; 6]; 3], ricci: &[f64; 6], k: &[f64; 6], dk: &[[f64; 6]; 3]) -> ([f64; 6], [f64; 6]) {
    let gi = inverse(gamma);
    let g = |i: usize, j: usize| gamma[sym6(i, j)];
    let gu = |i: usize, j: usize| gi[sym6(i, j)];
    let kk = |i: usize, j: usize| k[sym6(i, j)];
    let ktr: f64 = (0..3).map(|i| (0..3).map(|j| gu(i, j) * kk(i, j)).sum::<f64>()).sum();
    // Christoffel symbols Γ^m_kl
    let dg = |c: usize, i: usize, j: usize| dgamma[c][sym6(i, j)];
    let mut chr = [[[0.0; 3]; 3]; 3];
    for m in 0..3 {
        for a in 0..3 {
            for b in 0..3 {
                chr[m][a][b] = 0.5 * (0..3).map(|l| gu(m, l) * (dg(a, l, b) + dg(b, l, a) - dg(l, a, b))).sum::<f64>();
            }
        }
    }
    // D_k K_lj
    let dkk = |kk_: usize, l: usize, j: usize| {
        dk[kk_][sym6(l, j)] - (0..3).map(|m| chr[m][kk_][l] * kk(m, j) + chr[m][kk_][j] * kk(l, m)).sum::<f64>()
    };
    let sqrt_g = (det(gamma)).sqrt();
    let levi = |a: usize, b: usize, c: usize| -> f64 {
        match (a, b, c) {
            (0, 1, 2) | (1, 2, 0) | (2, 0, 1) => 1.0,
            (0, 2, 1) | (2, 1, 0) | (1, 0, 2) => -1.0,
            _ => 0.0,
        }
    };
    let mut e = [0.0; 6];
    let mut bm = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            // ε_i^kl D_k K_lj = γ_im [mkl]/√γ D_k K_lj
            let mut s = 0.0;
            for m in 0..3 {
                for kx in 0..3 {
                    for l in 0..3 {
                        let lv = levi(m, kx, l);
                        if lv != 0.0 {
                            s += g(i, m) * lv * dkk(kx, l, j);
                        }
                    }
                }
            }
            bm[i][j] = s / sqrt_g;
        }
    }
    let mut b = [0.0; 6];
    for (c, (i, j)) in [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)].into_iter().enumerate() {
        // K_ik K^k_j = K_ik γ^kl K_lj
        let kkj: f64 = (0..3).map(|a| (0..3).map(|l| kk(i, a) * gu(a, l) * kk(l, j)).sum::<f64>()).sum();
        e[c] = ricci[c] + ktr * kk(i, j) - kkj;
        b[c] = 0.5 * (bm[i][j] + bm[j][i]);
    }
    (e, b)
}

fn before(g: &Cube, [lo, hi]: [usize; 2]) -> Vec<f64> {
    use rayon::prelude::*;
    let n = g.n;
    let k: Vec<[f64; 6]> = (0..n * n * n).into_par_iter().map(|p| g.k_physical([p / (n * n), p / n % n, p % n])).collect();
    let mut out = vec![0.0; n * n * n * 12];
    out.par_chunks_mut(12).enumerate().for_each(|(i, out)| {
        let p = [i / (n * n), i / n % n, i % n];
        if p.iter().all(|i| (lo..hi).contains(i)) {
            let (e, b) = point_before(g, p, |p| k[(p[0] * n + p[1]) * n + p[2]]);
            out[..6].copy_from_slice(&e);
            out[6..].copy_from_slice(&b);
        }
    });
    out
}

#[test]
fn e_and_b_have_the_bits_of_the_functions_before() {
    let (mut all, mut differ, mut finite) = (0, 0, 0);
    for (n, stride, lo) in [(11, 22, 5), (13, 28, 2), (LANES + 9, 22, 5), (4, 22, 2), (9, 22, 5)] {
        for far in [false, true] {
            let g = Cube::random(n, stride, far);
            let range = [lo, n - lo];
            let (a, b) = (before(&g, range), of_cube(&g.data, stride, g.h, &StencilPoints::cube(n, range[0]..range[1]), range[0]..range[1]));
            assert_eq!(a.len(), b.len());
            all += a.len();
            finite += a.iter().filter(|a| a.is_finite() && **a != 0.0).count();
            differ += a.iter().zip(&b).filter(|(a, b)| a.to_bits() != b.to_bits() && !(a.is_nan() && b.is_nan())).count();
        }
    }
    println!("{differ} of {all} values differ ({finite} finite and not zero)");
    assert!(differ == 0 && finite > 100_000);
}

/// Seconds on one thread, both in turns.
#[test]
#[ignore = "a measurement: run it alone, with RAYON_NUM_THREADS=1"]
fn e_and_b_speed() {
    let g = Cube::random(65, 22, false);
    let mut t = [vec![], vec![]];
    for _ in 0..7 {
        for (k, t) in t.iter_mut().enumerate() {
            let start = std::time::Instant::now();
            std::hint::black_box(if k == 0 { before(&g, [5, 60]) } else { of_cube(&g.data, 22, g.h, &StencilPoints::cube(65, 5..60), 5..60) });
            t.push(start.elapsed().as_secs_f64());
        }
    }
    let [a, b] = t.map(|mut t| {
        t.sort_by(f64::total_cmp);
        t[3]
    });
    println!("before {:.0} ns, list {:.0} ns a point: {:.2} times", a / 55f64.powi(3) * 1e9, b / 55f64.powi(3) * 1e9, a / b);
}
