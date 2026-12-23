//! Are the Proca equations, as the code has them, strongly hyperbolic round a Kerr hole? At a point of the Kerr–Schild background the derivatives' matrix
//! A^k n_k of u' = A^k ∂_k u + B u is read off the code's right-hand side (one complex component: 11 values), and for waves of wavenumber K along n the largest growth
//! rate of exp(t (i K A^n + B)) is found. Strongly hyperbolic: bounded as K grows. Weakly: it rises like a root of K.
//!
//!     proca_symbol SPIN X Y Z [NO_SHIFT]
use numerical_relativity::fields::proca::{ProcaField, P_FIELDS};
use numerical_relativity::fields::superradiance::{metric, Background};
use numerical_relativity::spacetime::gh::data::{metric_derivatives, KerrSchild};
use numerical_relativity::spacetime::matter::{Matter, MatterDerivs, MatterPoint};

const N: usize = P_FIELDS;
type M = Vec<[[f64; 2]; N]>;

fn mul(a: &M, b: &M) -> M {
    (0..N).map(|i| std::array::from_fn(|j| (0..N).fold([0.0, 0.0], |s, k| { let (x, y) = (a[i][k], b[k][j]); [s[0] + x[0] * y[0] - x[1] * y[1], s[1] + x[0] * y[1] + x[1] * y[0]] }))).collect()
}
fn norm(a: &M) -> f64 {
    a.iter().flatten().map(|v| v[0] * v[0] + v[1] * v[1]).sum::<f64>().sqrt()
}
/// ln‖exp(M t)‖/t for large t.
fn growth(m: &M) -> f64 {
    let size = norm(m).max(1.0);
    let t0 = 0.25 / size;
    let x: M = m.iter().map(|r| r.map(|v| [v[0] * t0, v[1] * t0])).collect();
    let mut s: M = (0..N).map(|i| std::array::from_fn(|j| [f64::from(u8::from(i == j)), 0.0])).collect();
    let mut t = s.clone();
    for q in 1..18 {
        t = mul(&t, &x).iter().map(|r| r.map(|v| [v[0] / q as f64, v[1] / q as f64])).collect();
        for i in 0..N {
            for j in 0..N {
                s[i][j] = [s[i][j][0] + t[i][j][0], s[i][j][1] + t[i][j][1]];
            }
        }
    }
    let (mut time, mut log) = (t0, 0.0);
    for _ in 0..34 {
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
    let ks = KerrSchild { mass: 1.0, spin: a[0], position: [0.0; 3], velocity: [0.0; 3] };
    let x = [a[1], a[2], a[3]];
    let d = metric_derivatives(&ks, 0.0, x);
    let mut b = Background::new(&metric(&ks, x), &[d[1], d[2], d[3]]);
    if a.len() > 4 {
        b.beta = [0.0; 3];
    }
    let f = ProcaField::new(0.4, std::env::var("PROCA_KAPPA").map_or(1.0, |v| v.parse().unwrap()));
    let rhs = |u: &[f64; N], du: &[[f64; 3]; N]| {
        let mut o = vec![0.0; N];
        let (mut p, mut d) = (MatterPoint::flat(u), MatterDerivs::flat(du));
        (p.gamma, p.alpha, p.beta, p.ktr, p.x) = (b.gamma, b.alpha, b.beta, b.ktr, x);
        (d.dgamma, d.dalpha, d.dbeta) = (b.dgamma, b.dalpha, b.dbeta);
        f.rhs(&p, &d, &mut o);
        o
    };
    let r = x.iter().map(|v| v * v).sum::<f64>().sqrt();
    let dirs = [("radial", x.map(|v| v / r)), ("x", [1.0, 0.0, 0.0]), ("y", [0.0, 1.0, 0.0]), ("z", [0.0, 0.0, 1.0]), ("diagonal", [0.6, 0.48, 0.64]), ("other", [0.6, -0.48, -0.64])];
    println!("point {x:?}, |x| = {r:.3}, shift {:?}", b.beta);
    for (name, n) in dirs {
        print!("{name:>9}:");
        for kk in [0.0, 10.0, 100.0, 1e3, 1e4] {
            let mut m: M = vec![[[0.0; 2]; N]; N];
            for c in 0..N {
                let (mut u, z) = ([0.0; N], [[0.0; 3]; N]);
                u[c] = 1.0;
                let b0 = rhs(&u, &z);
                let mut du = z;
                du[c] = n.map(|v| v * kk);
                let a1 = rhs(&[0.0; N], &du);
                for q in 0..N {
                    m[q][c] = [b0[q], a1[q]];
                }
            }
            print!("  K={kk:.0}: {:.4}", growth(&m));
        }
        println!();
    }
}
