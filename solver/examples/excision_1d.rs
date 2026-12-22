//! The stability of excision with a shift faster than light, in one dimension: the numbers of the guide's chapter on the
//! generalized harmonic formulation. `cargo run --release -p numerical-relativity --example excision_1d`
//!
//! The moving-excision research project's 1D model, psi_tt = -2w psi_xt + (1 - w^2) psi_xx, h = 1, RK4 at C = 0.25, both speeds w +- 1 < 0: outflow
//! at the left end, zero data beyond the right end. Simple excision: the first `reach` points copy the time derivatives of
//! the first point with `reach` points on its left.
fn rhs(u: &[f64], n: usize, w: f64, sig: f64, shift: bool, reach: usize, o: &mut [f64]) {
    let g = |f: usize, i: i64| -> f64 {
        if i < 0 || i >= n as i64 {
            0.0
        } else {
            u[f * n + i as usize]
        }
    };
    for i in reach..n {
        let i = i as i64;
        let d1 = |f| (g(f, i - 2) - 8.0 * g(f, i - 1) + 8.0 * g(f, i + 1) - g(f, i + 2)) / 12.0;
        let d2 = |f| (-g(f, i - 2) + 16.0 * g(f, i - 1) - 30.0 * g(f, i) + 16.0 * g(f, i + 1) - g(f, i + 2)) / 12.0;
        let d6 = |f| {
            if i >= 3 {
                g(f, i - 3) - 6.0 * g(f, i - 2) + 15.0 * g(f, i - 1) - 20.0 * g(f, i) + 15.0 * g(f, i + 1) - 6.0 * g(f, i + 2) + g(f, i + 3)
            } else {
                0.0
            }
        };
        let k = i as usize;
        o[k] = g(1, i) + sig * d6(0) / 64.0;
        o[n + k] = -2.0 * w * d1(1) + (1.0 - w * w) * d2(0) + if shift { w * w * d6(0) / 12.0 } else { 0.0 } + sig * d6(1) / 64.0;
    }
    for f in 0..2 {
        for i in 0..reach {
            o[f * n + i] = o[f * n + reach];
        }
    }
}
fn run(n: usize, w: f64, sig: f64, shift: bool, reach: usize, steps: usize) -> (f64, f64) {
    let m = 2 * n;
    let c = 0.25;
    let mut x = 12345u64;
    let mut u: Vec<f64> = (0..m)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x as f64 / u64::MAX as f64) - 0.5
        })
        .collect();
    let (mut k, mut s, mut v) = (vec![0.0; m], vec![0.0; m], vec![0.0; m]);
    let mut lg = 0.0f64;
    let mut half = 0.0;
    let mut mx = 0.0f64;
    let n0 = u.iter().map(|a| a * a).sum::<f64>().sqrt();
    for t in 0..steps {
        v.copy_from_slice(&u);
        s.copy_from_slice(&u);
        for (a, b) in [(0.5, 1.0 / 6.0), (0.5, 1.0 / 3.0), (1.0, 1.0 / 3.0), (0.0, 1.0 / 6.0)] {
            rhs(&s, n, w, sig, shift, reach, &mut k);
            for j in 0..m {
                v[j] += c * b * k[j];
                s[j] = u[j] + c * a * k[j];
            }
        }
        let r = v.iter().map(|a| a * a).sum::<f64>().sqrt();
        if r < 1e-250 {
            return (0.0, mx);
        }
        let b = r / if t == 0 { n0 } else { 1.0 };
        lg += b.ln();
        mx = mx.max(lg);
        for j in 0..m {
            u[j] = v[j] / r;
        }
        if t + 1 == steps / 2 {
            half = lg;
        }
    }
    (((lg - half) / (steps - steps / 2) as f64).exp(), mx.exp())
}
fn main() {
    println!("growth per step over the second half of 40000 steps (largest norm reached / initial)");
    for n in [64usize, 256] {
        println!("N = {n}");
        for w in [-1.05, -1.2, -1.5, -2.0, -3.0] {
            for (sh, re) in [(false, 2), (true, 2), (true, 3)] {
                print!("  w={w:5} shift term {:5} copy reach {re}:", sh);
                for sig in [0.0, 0.1, 0.5] {
                    let (r, m) = run(n, w, sig, sh, re, 40000);
                    print!("  sigma {sig}: {r:.5} ({m:.1e})");
                }
                println!();
            }
        }
    }
}
