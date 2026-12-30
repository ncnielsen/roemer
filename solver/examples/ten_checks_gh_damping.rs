//! Constraint-damping rates of the generalised harmonic equations on one Fourier mode against Gundlach et al. 2005
//! (gr-qc/0504114), eq. (20), (21); used by `verification/ten-checks`, row 9. The constraint of the evolved grid is projected on
//! its Fourier mode at equal intervals τ; for a linear system that series is a sum of M exponentials, and M = 2 (transverse) or 4
//! (C_t, driven by C_x) of them are found from the linear recursion (Prony's method, least squares).
use roemer_core::spacetime::gh::{data, equations::{G, H}, GhGrid, GhParams};
use std::f64::consts::PI;

/// Solves the least-squares problem a x = b by Householder-free normal equations with scaling, pivoted.
fn least_squares(a: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let m = a[0].len();
    let mut n = vec![vec![0.0; m + 1]; m];
    for (row, y) in a.iter().zip(b) {
        for i in 0..m {
            for j in 0..m {
                n[i][j] += row[i] * row[j];
            }
            n[i][m] += row[i] * y;
        }
    }
    for c in 0..m {
        let p = (c..m).max_by(|&i, &j| n[i][c].abs().total_cmp(&n[j][c].abs())).unwrap();
        n.swap(c, p);
        for r in 0..m {
            if r != c {
                let f = n[r][c] / n[c][c];
                for k in c..=m {
                    n[r][k] -= f * n[c][k];
                }
            }
        }
    }
    (0..m).map(|i| n[i][m] / n[i][i]).collect()
}

/// Roots of z^m = c[0] z^(m−1) + … + c[m−1] (Durand–Kerner).
fn roots(c: &[f64]) -> Vec<(f64, f64)> {
    let m = c.len();
    let mul = |a: (f64, f64), b: (f64, f64)| (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0);
    let mut z: Vec<(f64, f64)> = (0..m).map(|k| (0.9 * (1.0 + k as f64).cos(), 0.9 * (1.0 + k as f64).sin())).collect();
    for _ in 0..2000 {
        for i in 0..m {
            let mut p = (1.0, 0.0);
            for ck in c {
                p = mul(p, z[i]);
                p.0 -= ck;
            }
            let mut q = (1.0, 0.0);
            for j in 0..m {
                if j != i {
                    q = mul(q, (z[i].0 - z[j].0, z[i].1 - z[j].1));
                }
            }
            let d = q.0 * q.0 + q.1 * q.1;
            let w = mul(p, (q.0 / d, -q.1 / d));
            z[i] = (z[i].0 - w.0, z[i].1 - w.1);
        }
    }
    z
}

fn main() {
    let mut worst = 0.0f64;
    println!("kappa,omega,perturbed,constraint,Re_s,Im_s,exact_Re,exact_Im,error_of_s");
    // the damping rates to test: those of the check, or KAPPA ... from the command line, each on the first Fourier mode
    let own: Vec<(f64, usize)> = std::env::args().skip(1).map(|k| (k.parse().expect("a damping rate"), 1)).collect();
    for (kappa, modes) in if own.is_empty() { vec![(20.0, 1usize), (2.0, 1), (2.0, 0)] } else { own } {
        let omega = 2.0 * PI * modes as f64;
        // (perturbed metric component, constraint component, exponentials): g_xy → C_y, g_xx → C_x, g_tx → C_t
        for (comp, cc, m, name) in [(5usize, 2usize, 2usize, "C_y"), (4, 1, 2, "C_x"), (1, 0, 4, "C_t")] {
            let n = 100;
            let m = if modes == 0 { 1 } else { m }; // see the README: only one of the two exponentials can be excited
            let mut g = GhGrid::new_box([n, 1, 1], 1.0 / n as f64);
            g.fill(|x| {
                let mut u = data::fields(&data::Flat, 0.0, x);
                // the constant mode is excited through the gauge source: C_a = H_a at t = 0
                if modes == 0 {
                    u[H + cc] += 1e-8;
                } else {
                    u[G + comp] += 1e-8 * ((omega * x[0]).sin() + 0.3 * (omega * x[0]).cos());
                }
                u
            });
            let p = GhParams { gamma0: kappa, ..GhParams::default() };
            let dt = 0.25 / n as f64;
            let project = |g: &GhGrid| {
                let c = g.constraint_field(&p);
                let (mut re, mut im) = (0.0, 0.0);
                for (i, v) in c.iter().skip(cc).step_by(4).enumerate() {
                    let ph = omega * g.point(i, 0, 0)[0];
                    re += v * ph.cos();
                    im += v * ph.sin();
                }
                (re / n as f64, im / n as f64)
            };
            // τ short against every rate; the series spans a few decay times
            let per = if kappa > 10.0 { 8 } else { 16 };
            let tau = per as f64 * dt;
            let mut series = vec![project(&g)];
            for _ in 0..if kappa > 10.0 { 100 } else { 60 } {
                for _ in 0..per {
                    g.step_rk4(dt, &p, 0.0);
                }
                series.push(project(&g));
            }
            let (mut a, mut b) = (Vec::new(), Vec::new());
            let size = series.iter().fold(0.0f64, |s, v| s.max(v.0.abs()).max(v.1.abs()));
            for part in [0, 1] {
                let v: Vec<f64> = series.iter().map(|s| if part == 0 { s.0 } else { s.1 } / size).collect();
                for k in m..v.len() {
                    a.push((1..=m).map(|j| v[k - j]).collect::<Vec<_>>());
                    b.push(v[k]);
                }
            }
            let half = kappa / 2.0;
            let pair = |c: f64| {
                let d = c * c - omega * omega;
                if d >= 0.0 { [(-c + d.sqrt(), 0.0), (-c - d.sqrt(), 0.0)] } else { [(-c, (-d).sqrt()), (-c, -(-d).sqrt())] }
            };
            // every root of the fit is printed beside the nearest exact one of the constraint's own pair (C_t: the pair of C_x too)
            let mut exact = pair(if cc == 0 { kappa } else { half }).to_vec();
            if cc == 0 && modes > 0 {
                exact.extend(pair(half));
            }
            for z in roots(&least_squares(&a, &b)) {
                let s = (z.0.hypot(z.1).ln() / tau, z.1.atan2(z.0) / tau);
                let e = exact.iter().copied().min_by(|p, q| (p.0 - s.0).hypot(p.1 - s.1).total_cmp(&(q.0 - s.0).hypot(q.1 - s.1))).unwrap();
                println!("{kappa},{omega:.6},{},{name},{:.6},{:.6},{:.6},{:.6},{:.2e}", if modes == 0 { "H".into() } else { comp.to_string() }, s.0, s.1, e.0, e.1, (s.0 - e.0).hypot(s.1 - e.1));
                worst = worst.max((s.0 - e.0).hypot(s.1 - e.1));
            }
        }
    }
    println!("# largest error of any root {worst:e}");
}
