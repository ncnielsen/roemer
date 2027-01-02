//! The linear stability of the space differences in the modified generalized harmonic gauge (Kovács & Reall 2020):
//! flat space with a constant ∂_i∂_jφ, one plane wave (θx, θy, θz) = k h. The right-hand side of the code is given the differences' symbols in place of the derivatives,
//! the linear map u' = M u of the 22 values (g_ab, φ and their time derivatives) is read off, and the largest growth rate × h is found from ‖exp(M 2^m)‖.
//! Polynomial growth gives 0; a positive number is an instability whose rate rises as 1/h.
//!
//!     mgh_symbol A_TILDE A_HAT DISSIPATION LAMBDA DDPHI
use roemer_core::spacetime::gh::grid::{PointDerivs, PointKernel, MAX_FIELDS, MAX_SECOND};
use roemer_core::spacetime::sgb::equations::MghParams;
use roemer_core::spacetime::sgb::grid::{flat, ScalarScheme, SgbKernel, G, NF, PHI, Q};

#[derive(Clone, Copy, Debug, PartialEq)]
enum Differences {
    Code,
    FirstTwice,
    Exact,
}

type M = Vec<[[f64; 2]; 22]>;

fn mul(a: &M, b: &M) -> M {
    (0..22).map(|i| std::array::from_fn(|j| (0..22).fold([0.0, 0.0], |s, k| { let (x, y) = (a[i][k], b[k][j]); [s[0] + x[0] * y[0] - x[1] * y[1], s[1] + x[0] * y[1] + x[1] * y[0]] }))).collect()
}
fn norm(a: &M) -> f64 {
    a.iter().flatten().map(|v| v[0] * v[0] + v[1] * v[1]).sum::<f64>().sqrt()
}

/// Largest growth rate × h of the mode θ; `kind`: the code's differences (∂_a² its own stencil, ∂_a∂_b the first
/// difference twice), ∂_a² by the first difference twice as well, or exact derivatives; `ddphi`: the background's ∂_i∂_jφ.
fn rate(k: &SgbKernel, eps: f64, th: [f64; 3], kind: Differences, ddphi: [f64; 6]) -> f64 {
    let s1 = if kind == Differences::Exact { th } else { th.map(|t| (8.0 * t.sin() - (2.0 * t).sin()) / 6.0) }; // D1 -> i s1
    let s2 = th.map(|t| (30.0 - 32.0 * t.cos() + 2.0 * (2.0 * t).cos()) / 12.0); // D2 -> -s2
    let ko: f64 = -eps * th.iter().map(|t| (0.5 * t).sin().powi(6)).sum::<f64>();
    let idx = [[0, 1, 2], [1, 3, 4], [2, 4, 5]];
    let d2: [f64; 6] = {
        let mut v = [0.0; 6];
        for a in 0..3 {
            for b in 0..3 {
                v[idx[a][b]] = if a == b && kind == Differences::Code { -s2[a] } else { -s1[a] * s1[b] };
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
        for m in 0..6 {
            d.d2[m][PHI] = ddphi[m];
        }
        let f = if c < 11 { G + c } else { Q + c - 11 };
        if part == 0 {
            u[f] += sign * e;
            if c < 11 {
                for m in 0..6 {
                    d.d2[m][f] += sign * e * d2[m];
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
    let mut m: M = vec![[[0.0; 2]; 22]; 22];
    for c in 0..22 {
        for part in 0..2 {
            let (p, n) = (run(c, part, 1.0), run(c, part, -1.0));
            for r in 0..22 {
                let f = if r < 11 { G + r } else { Q + r - 11 };
                m[r][c][part] = (p[f] - n[f]) / (2.0 * e);
            }
        }
        m[c][c][0] += ko;
    }
    // exp(M/64) by its series, then squared
    let x: M = m.iter().map(|r| r.map(|v| [v[0] / 64.0, v[1] / 64.0])).collect();
    let mut s: M = (0..22).map(|i| std::array::from_fn(|j| [f64::from(u8::from(i == j)), 0.0])).collect();
    let mut t = s.clone();
    for q in 1..16 {
        t = mul(&t, &x).iter().map(|r| r.map(|v| [v[0] / q as f64, v[1] / q as f64])).collect();
        for i in 0..22 {
            for j in 0..22 {
                s[i][j] = [s[i][j][0] + t[i][j][0], s[i][j][1] + t[i][j][1]];
            }
        }
    }
    let (mut time, mut log) = (1.0 / 64.0, 0.0);
    for _ in 0..28 {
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
    assert!(a.len() == 5, "usage: mgh_symbol A_TILDE A_HAT DISSIPATION LAMBDA DDPHI");
    let k = SgbKernel { lambda: a[3], params: MghParams { a_tilde: a[0], a_hat: a[1], kappa: 0.0, rho: 0.0 }, velocity: [0.0; 3], scalar: ScalarScheme::Centred };
    // xx, xy, xz, yy, yz, zz: an extremum of sin x sin y, a saddle, and half way
    let f = a[4];
    let points = [[-f, 0.0, 0.0, -f, 0.0, 0.0], [f, 0.0, 0.0, f, 0.0, 0.0], [0.0, f, 0.0, 0.0, 0.0, 0.0], [-0.5 * f, 0.5 * f, 0.0, -0.5 * f, 0.0, 0.0]];
    for kind in [Differences::Exact, Differences::Code, Differences::FirstTwice] {
        print!("A = ({}, {}), KO {}, lambda {}, {kind:?}:", a[0], a[1], a[2], a[3]);
        for dd in points {
            let mut best = (f64::MIN, [0.0; 3]);
            for i in -8..=8i32 {
                for j in 0..=8i32 {
                    if (i, j) == (0, 0) {
                        continue;
                    }
                    let th = [i, j, 0].map(|v| f64::from(v) * std::f64::consts::PI / 8.0);
                    let r = rate(&k, a[2], th, kind, dd);
                    if r > best.0 {
                        best = (r, th);
                    }
                }
            }
            print!("  {:.1e} at ({:.2},{:.2})pi", best.0, best.1[0] / std::f64::consts::PI, best.1[1] / std::f64::consts::PI);
        }
        println!();
    }
}
