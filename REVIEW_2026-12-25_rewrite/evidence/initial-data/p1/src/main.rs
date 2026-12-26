//! Bowen-York / TwoPunctures checks (initial-data reviewer)
use numerical_relativity::initial_data::punctures::{bowen_york_curvature, BowenYork};
use numerical_relativity::initial_data::two_punctures::{SpectralResolution, TwoPunctures};
use std::f64::consts::PI;
use std::time::Instant;

type V = [f64; 3];
fn dot(a: V, b: V) -> f64 { a[0] * b[0] + a[1] * b[1] + a[2] * b[2] }
fn cross(a: V, b: V) -> V { [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]] }
fn sub(a: V, b: V) -> V { [a[0] - b[0], a[1] - b[1], a[2] - b[2]] }

/// independent: A_ij = 3/(2r^2)[P_i n_j + P_j n_i - (d_ij - n_i n_j) P.n] + 3/r^3 [(S x n)_i n_j + (S x n)_j n_i]
fn aij(ps: &[BowenYork], x: V) -> [[f64; 3]; 3] {
    let mut a = [[0.0; 3]; 3];
    for p in ps {
        let d = sub(x, p.position);
        let r = dot(d, d).sqrt();
        let n = d.map(|v| v / r);
        let sn = cross(p.spin, n);
        let pn = dot(p.momentum, n);
        for i in 0..3 { for j in 0..3 {
            let del = (i == j) as u8 as f64;
            a[i][j] += 1.5 / (r * r) * (p.momentum[i] * n[j] + p.momentum[j] * n[i] - (del - n[i] * n[j]) * pn) + 3.0 / r.powi(3) * (sn[i] * n[j] + sn[j] * n[i]);
        } }
    }
    a
}
fn aa(ps: &[BowenYork], x: V) -> f64 { aij(ps, x).iter().flatten().map(|v| v * v).sum() }
fn psi0(ps: &[BowenYork], x: V) -> f64 { 1.0 + ps.iter().map(|p| { let d = sub(x, p.position); p.mass / (2.0 * dot(d, d).sqrt()) }).sum::<f64>() }

fn gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut x = vec![0.0; n]; let mut w = vec![0.0; n];
    for i in 0..n {
        let mut z = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        let mut dp = 0.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, z);
            for k in 2..=n { let p2 = ((2 * k - 1) as f64 * z * p1 - (k - 1) as f64 * p0) / k as f64; p0 = p1; p1 = p2; }
            dp = n as f64 * (z * p1 - p0) / (z * z - 1.0);
            let dz = p1 / dp; z -= dz; if dz.abs() < 1e-15 { break; }
        }
        x[i] = z; w[i] = 2.0 / ((1.0 - z * z) * dp * dp);
    }
    (x, w)
}

/// residual of Laplace u + A A /8 psi^-7 by 8th-order central differences of u with step d, relative to |source| and absolute
fn residual(tp: &TwoPunctures, x: V, d: f64) -> (f64, f64) {
    let c = [-205.0 / 72.0, 8.0 / 5.0, -1.0 / 5.0, 8.0 / 315.0, -1.0 / 560.0];
    let u0 = tp.u(x);
    let mut lap = 3.0 * c[0] * u0;
    for a in 0..3 { for k in 1..=4 { for s in [-1.0, 1.0] { let mut y = x; y[a] += s * k as f64 * d; lap += c[k] * tp.u(y); } } }
    lap /= d * d;
    let src = aa(&tp.punctures, x) / 8.0 * (psi0(&tp.punctures, x) + u0).powi(-7);
    (lap + src, src)
}
fn dirs() -> Vec<V> {
    let v: Vec<V> = vec![[0.36, 0.48, 0.8], [-0.6, 0.64, 0.48], [0.48, -0.8, 0.36], [-0.8, -0.36, -0.48], [0.05, 0.03, 0.9983], [0.99, 0.1, 0.09]];
    v.into_iter().map(|a| { let r = dot(a, a).sqrt(); a.map(|q| q / r) }).collect()
}
fn bh(m: f64, x: V, p: V, s: V) -> BowenYork { BowenYork { mass: m, position: x, momentum: p, spin: s } }

fn check_curvature() {
    println!("== a. curvature against an independent formula; P and J on spheres");
    let ps = vec![bh(0.7, [2.0, 0.3, -0.4], [0.11, -0.23, 0.31], [0.2, -0.1, 0.35]), bh(0.4, [-1.5, 0.8, 0.9], [-0.3, 0.05, -0.12], [-0.05, 0.15, 0.1])];
    let mut worst = 0.0f64;
    for i in 0..200 {
        let t = i as f64;
        let x = [4.0 * (1.3 * t).sin(), 4.0 * (2.1 * t + 0.3).cos(), 4.0 * (0.7 * t + 1.0).sin()];
        let a = aij(&ps, x); let b = bowen_york_curvature(&ps, x);
        let big = a.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
        for (c, (i, j)) in [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)].into_iter().enumerate() { worst = worst.max((a[i][j] - b[c]).abs() / big); }
    }
    println!("  largest relative difference at 200 points {worst:.1e}");
    let (gx, gw) = gauss_legendre(40);
    for r in [6.0, 20.0] {
        let (mut p, mut j) = ([0.0; 3], [0.0; 3]);
        for (z, w) in gx.iter().zip(&gw) { for k in 0..80 {
            let ph = 2.0 * PI * k as f64 / 80.0; let s = (1.0 - z * z).sqrt();
            let n = [s * ph.cos(), s * ph.sin(), *z]; let x = n.map(|v| v * r);
            let b = bowen_york_curvature(&ps, x);
            let m = [[b[0], b[1], b[2]], [b[1], b[3], b[4]], [b[2], b[4], b[5]]];
            let f: V = std::array::from_fn(|i| dot(m[i], n));
            let t = cross(x, f);
            for i in 0..3 { p[i] += w * 2.0 * PI / 80.0 * r * r * f[i] / (8.0 * PI); j[i] += w * 2.0 * PI / 80.0 * r * r * t[i] / (8.0 * PI); }
        } }
        let pe: V = std::array::from_fn(|i| ps.iter().map(|q| q.momentum[i]).sum());
        let je: V = std::array::from_fn(|i| ps.iter().map(|q| q.spin[i] + cross(q.position, q.momentum)[i]).sum());
        println!("  R = {r}: P {p:.10?} expected {pe:.10?}\n          J {j:.10?} expected {je:.10?}");
    }
}

fn check_masses() {
    println!("== b. ADM mass of one puncture against the analytic small-S and small-P limits");
    let res = SpectralResolution { n_a: 40, n_b: 40, n_phi: 8 };
    for s in [0.02, 0.04, 0.08] {
        let tp = TwoPunctures::solve(&[bh(1.0, [0.0; 3], [0.0; 3], [0.0, 0.0, s])], res).unwrap();
        println!("  S = {s}: (M - m) m^3/S^2 = {:.8} (0.4 as S -> 0)", (tp.adm_mass() - 1.0) / (s * s));
    }
    for p in [0.02, 0.04, 0.08] {
        let tp = TwoPunctures::solve(&[bh(1.0, [0.0; 3], [0.0, p, 0.0], [0.0; 3])], res).unwrap();
        println!("  P = {p}: (M - m) m/P^2 = {:.8} (0.625 as P -> 0)", (tp.adm_mass() - 1.0) / (p * p));
    }
    // a different scale: m = 3: the same in units of m
    let tp = TwoPunctures::solve(&[bh(3.0, [0.3, 0.2, 0.1], [0.0; 3], [0.0, 0.0, 0.08 * 9.0])], res).unwrap();
    println!("  S = 0.08 m^2, m = 3, off centre: (M - m) m^3/S^2 = {:.8}", (tp.adm_mass() - 3.0) * 27.0 / (0.08f64 * 9.0).powi(2));
    // strongly nonlinear single punctures (compare with scripts/single_puncture.py)
    for (name, s, p) in [("P = 1", 0.0, 1.0), ("P = 5", 0.0, 5.0)] {
        for (ax, v, np) in [("x", [1.0, 0.0, 0.0], 4), ("oblique", [0.6, 0.48, 0.64], 16)] {
            let t = Instant::now();
            match TwoPunctures::solve(&[bh(1.0, [0.0; 3], v.map(|a| a * p), v.map(|a| a * s))], SpectralResolution { n_a: 40, n_b: 40, n_phi: np }) {
                Ok(tp) => { let (m, sp) = tp.adm_mass_and_spread(); println!("   {name:<8} along {ax:<8} 40x40x{np:<3}: M_ADM = {m:.10} (spread {sp:.1e}), J/M^2 = {:.6}, puncture mass {:.8}, Newton {}, residual {:.1e}, {:.1} s", s / (m * m), tp.puncture_masses()[0], tp.newton_iterations, tp.residual, t.elapsed().as_secs_f64()) }
                Err(e) => println!("   {name} along {ax} 40x40x{np}: ERROR {e} ({:.1} s)", t.elapsed().as_secs_f64()),
            }
        }
    }
}

fn r1() -> Vec<BowenYork> { vec![bh(0.483, [3.257, 0.0, 0.0], [0.0, 0.133, 0.0], [0.0; 3]), bh(0.483, [-3.257, 0.0, 0.0], [0.0, -0.133, 0.0], [0.0; 3])] }

fn check_residual() {
    println!("== c. independent finite-difference residual of the Hamiltonian constraint, against the number of modes");
    let generic = {
        // axis along (1,2,2)/3, unequal masses, generic spins and momenta
        let e = [1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0];
        vec![bh(0.75, e.map(|v| 2.0 * v + 0.1), [0.05, -0.1, 0.07], [0.2, -0.1, 0.3]), bh(0.25, e.map(|v| -5.0 * v + 0.1), [-0.05, 0.1, -0.07], [0.02, 0.03, -0.025])]
    };
    for (name, ps) in [("R1", r1()), ("generic axis, q = 3, spins", generic)] {
        println!("  {name}");
        for (n, np) in [(12, 8), (20, 12), (30, 16), (40, 16)] {
            let t = Instant::now();
            let tp = match TwoPunctures::solve(&ps, SpectralResolution { n_a: n, n_b: n, n_phi: np }) { Ok(t) => t, Err(e) => { println!("   {n}: ERROR {e}"); continue } };
            let dt = t.elapsed().as_secs_f64();
            let mut out = String::new();
            for r in [0.05, 0.2, 1.0, 3.0, 30.0] {
                let mut worst = 0.0f64;
                for q in 0..2 { for n in dirs() {
                    let x = std::array::from_fn(|i| ps[q].position[i] + r * n[i]);
                    let near = ps.iter().map(|p| { let d = sub(x, p.position); dot(d, d).sqrt() }).fold(f64::MAX, f64::min);
                    let (e, s) = residual(&tp, x, 0.04 * near);
                    worst = worst.max(e.abs() / s);
                } }
                out += &format!(" r={r}: {worst:.1e}");
            }
            println!("   {n}x{n}x{np}: M_ADM {:.12} spread {:.1e}, puncture masses {:.8?}, Newton {}, {dt:.1} s; |residual|/source{out}", tp.adm_mass(), tp.adm_mass_and_spread().1, tp.puncture_masses(), tp.newton_iterations);
        }
    }
}

fn sweep() {
    println!("== d. hard cases: 24x24x12, default 40x40x16 and 52x52x16: does it converge, and how good is it");
    let y = |d: f64, m: f64, m2: f64, p: f64, s1: V, s2: V| vec![bh(m, [0.0, d * m2 / (m + m2), 0.0], [-p, 0.0, 0.0], s1), bh(m2, [0.0, -d * m / (m + m2), 0.0], [p, 0.0, 0.0], s2)];
    let z = [0.0; 3];
    let cases: Vec<(&str, Vec<BowenYork>)> = vec![
        ("equal, D = 1, P = 0.3", y(1.0, 0.5, 0.5, 0.3, z, z)),
        ("equal, D = 0.2, P = 0.3", y(0.2, 0.5, 0.5, 0.3, z, z)),
        ("equal, D = 12, P = 0.085", y(12.0, 0.5, 0.5, 0.085, z, z)),
        ("equal, D = 50, P = 0.04", y(50.0, 0.5, 0.5, 0.04, z, z)),
        ("equal, D = 200, P = 0.02", y(200.0, 0.5, 0.5, 0.02, z, z)),
        ("q = 4, D = 10, P = 0.06, chi ~0.6 generic", y(10.0, 0.8, 0.2, 0.06, [0.2, 0.3, -0.1], [0.01, -0.02, 0.01])),
        ("q = 10, D = 10, P = 0.036", y(10.0, 1.0 / 1.1, 0.1 / 1.1, 0.036, z, z)),
        ("q = 100, D = 7, P = 0.0067", y(7.0, 1.0 / 1.01, 0.01 / 1.01, 0.0067, z, z)),
        ("equal, D = 8, spins 0.9 (bare mass 0.2)", y(8.0, 0.2, 0.2, 0.11, [0.0, 0.0, 0.225], [0.0, 0.0, 0.225])),
        ("one hole, P = 1 m", vec![bh(1.0, z, [0.0, 0.6, 0.8], z)]),
        ("one hole, P = 5 m", vec![bh(1.0, z, [0.0, 3.0, 4.0], z)]),
        ("one hole, S = 0.5 m^2 along x", vec![bh(1.0, z, z, [0.5, 0.0, 0.0])]),
    ];
    for (name, ps) in cases {
        println!("  {name}");
        let mut prev: Option<(f64, Vec<f64>)> = None;
        for (n, np) in [(24, 12), (40, 16)] {
            let t = Instant::now();
            match TwoPunctures::solve(&ps, SpectralResolution { n_a: n, n_b: n, n_phi: np }) {
                Err(e) => println!("   {n}x{n}x{np}: ERROR {e}"),
                Ok(tp) => {
                    let mut us = vec![]; let mut worst = 0.0f64; let mut umax = 0.0f64;
                    for q in 0..ps.len() { for r in [0.02, 0.1, 0.5, 2.0, 10.0] { for n in dirs() {
                        let x = std::array::from_fn(|i| ps[q].position[i] + r * n[i]);
                        let near = ps.iter().map(|p| { let d = sub(x, p.position); dot(d, d).sqrt() }).fold(f64::MAX, f64::min);
                        let (e, s) = residual(&tp, x, 0.04 * near);
                        worst = worst.max(e.abs() / s); let u = tp.u(x); umax = umax.max(u.abs()); us.push(u);
                    } } }
                    let (m, sp) = tp.adm_mass_and_spread();
                    let diff = prev.as_ref().map_or(f64::NAN, |(_, v)| v.iter().zip(&us).fold(0.0f64, |m, (a, b)| m.max((a - b).abs())));
                    let dm = prev.as_ref().map_or(f64::NAN, |(pm, _)| m - pm);
                    println!("   {n}x{n}x{np}: M_ADM {m:.10} (spread {sp:.1e}, change {dm:.1e}); u max {umax:.2e}, change of u {diff:.1e}; residual/source {worst:.1e}; Newton {}, solver's residual {:.1e}, {:.1} s", tp.newton_iterations, tp.residual, t.elapsed().as_secs_f64());
                    prev = Some((m, us));
                }
            }
        }
    }
}

fn main() {
    let a = std::env::args().nth(1).unwrap_or_default();
    if a.is_empty() || a == "a" { check_curvature(); }
    if a.is_empty() || a == "b" { check_masses(); }
    if a.is_empty() || a == "c" { check_residual(); }
    if a == "d" { sweep(); }
}
