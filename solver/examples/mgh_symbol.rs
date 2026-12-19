//! The linear stability of the space differences in the modified generalized harmonic gauge (Kovács & Reall 2020): flat space, λ = 0, one
//! plane wave (θx, θy, θz) = k h. The right-hand side of the code is given the differences' symbols in place of the derivatives,
//! the linear map u' = M u of the 20 values (g_ab, ∂_t g_ab) is read off, and the largest growth rate × h is found from ‖exp(M 2^m)‖.
//! Polynomial growth gives 0; a positive number is an instability whose rate rises as 1/h.
//!
//!     mgh_symbol A_TILDE A_HAT DISSIPATION
use numerical_relativity::spacetime::gh::grid::{PointDerivs, PointKernel, MAX_FIELDS, MAX_SECOND};
use numerical_relativity::spacetime::sgb::equations::MghParams;
use numerical_relativity::spacetime::sgb::grid::{flat, SgbKernel, G, NF, Q};

type M = Vec<[[f64; 2]; 20]>;

fn mul(a: &M, b: &M) -> M {
    (0..20).map(|i| std::array::from_fn(|j| (0..20).fold([0.0, 0.0], |s, k| { let (x, y) = (a[i][k], b[k][j]); [s[0] + x[0] * y[0] - x[1] * y[1], s[1] + x[0] * y[1] + x[1] * y[0]] }))).collect()
}
fn norm(a: &M) -> f64 {
    a.iter().flatten().map(|v| v[0] * v[0] + v[1] * v[1]).sum::<f64>().sqrt()
}

/// Largest growth rate × h of the mode θ; `mixed`: ∂_a∂_b (a ≠ b) and ∂_a² as in the code (false: ∂_a² too by the first difference twice).
fn rate(k: &SgbKernel, eps: f64, th: [f64; 3], compact: bool) -> f64 {
    let s1 = th.map(|t| (8.0 * t.sin() - (2.0 * t).sin()) / 6.0); // D1 -> i s1
    let s2 = th.map(|t| (30.0 - 32.0 * t.cos() + 2.0 * (2.0 * t).cos()) / 12.0); // D2 -> -s2
    let ko: f64 = -eps * th.iter().map(|t| (0.5 * t).sin().powi(6)).sum::<f64>();
    let idx = [[0, 1, 2], [1, 3, 4], [2, 4, 5]];
    let d2: [f64; 6] = {
        let mut v = [0.0; 6];
        for a in 0..3 {
            for b in 0..3 {
                v[idx[a][b]] = if a == b && compact { -s2[a] } else { -s1[a] * s1[b] };
            }
        }
        v
    };
    let f0 = flat();
    let e = 1e-5;
    // the response to a real perturbation with real second derivatives (part 0) and to its imaginary first derivatives (part 1)
    let run = |c: usize, part: usize, sign: f64| {
        let mut u = f0.clone();
        let mut d = PointDerivs { d1: [[0.0; MAX_FIELDS]; 3], d2: [[0.0; MAX_SECOND]; 6] };
        let f = if c < 10 { G + c } else { Q + c - 10 };
        if part == 0 {
            u[f] += sign * e;
            if c < 10 {
                for m in 0..6 {
                    d.d2[m][f] = sign * e * d2[m];
                }
            }
        } else {
            for a in 0..3 {
                d.d1[a][f] = sign * e * s1[a];
            }
        }
        let mut o = vec![0.0; NF];
        k.rhs(&u, &d, &mut o);
        o
    };
    let mut m: M = vec![[[0.0; 2]; 20]; 20];
    for c in 0..20 {
        for part in 0..2 {
            let (p, n) = (run(c, part, 1.0), run(c, part, -1.0));
            for r in 0..20 {
                let f = if r < 10 { G + r } else { Q + r - 10 };
                m[r][c][part] = (p[f] - n[f]) / (2.0 * e);
            }
        }
        m[c][c][0] += ko;
    }
    // exp(M/64) by its series, then squared
    let x: M = m.iter().map(|r| r.map(|v| [v[0] / 64.0, v[1] / 64.0])).collect();
    let mut s: M = (0..20).map(|i| std::array::from_fn(|j| [f64::from(u8::from(i == j)), 0.0])).collect();
    let mut t = s.clone();
    for q in 1..16 {
        t = mul(&t, &x).iter().map(|r| r.map(|v| [v[0] / q as f64, v[1] / q as f64])).collect();
        for i in 0..20 {
            for j in 0..20 {
                s[i][j] = [s[i][j][0] + t[i][j][0], s[i][j][1] + t[i][j][1]];
            }
        }
    }
    let (mut time, mut log) = (1.0 / 64.0, 0.0);
    for _ in 0..20 {
        let n = norm(&s);
        s = s.iter().map(|r| r.map(|v| [v[0] / n, v[1] / n])).collect();
        s = mul(&s, &s);
        log = 2.0 * (log + n.ln());
        time *= 2.0;
    }
    (log + norm(&s).ln()) / time
}

fn main() {
    let a: Vec<f64> = std::env::args().skip(1).map(|s| s.parse().expect("a number")).collect();
    assert!(a.len() == 3, "usage: mgh_symbol A_TILDE A_HAT DISSIPATION");
    let k = SgbKernel { lambda: 0.0, params: MghParams { a_tilde: a[0], a_hat: a[1], kappa: 0.0, rho: 0.0 }, velocity: [0.0; 3] };
    for compact in [true, false] {
        let mut best = (f64::MIN, [0.0; 3]);
        for i in 0..=16 {
            for j in 0..=i {
                for l in [0, j / 2, j] {
                    let th = [i, j, l].map(|v| v as f64 * std::f64::consts::PI / 16.0);
                    let r = if i == 0 { 0.0 } else { rate(&k, a[2], th, compact) };
                    if r > best.0 {
                        best = (r, th);
                    }
                }
            }
        }
        println!("A = ({}, {}), KO {}, second derivatives {}: largest growth rate x h = {:.5} at theta/pi = {:?}", a[0], a[1], a[2], if compact { "as in the code" } else { "all from first differences" }, best.0, best.1.map(|v| v / std::f64::consts::PI));
    }
}
