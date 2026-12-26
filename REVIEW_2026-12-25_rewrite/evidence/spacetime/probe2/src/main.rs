//! Grid-level probes of the spacetime module. Sub-commands: gamma-layers, frozen, schemes
use numerical_relativity::spacetime::z4c::*;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
const F: usize = Z4C_FIELDS;
const S6: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];
type Adm = ([f64; 6], [f64; 6], f64, [f64; 3]);

/// Schwarzschild in Kerr-Schild coordinates with r replaced by (r^8 + r0^8)^(1/8); K_ij from d_t gamma_ij = 0.
fn ks(m: f64, r0: f64) -> impl Fn([f64; 3]) -> Adm + Sync + Copy {
    let gb = move |x: [f64; 3]| -> ([f64; 6], [f64; 3]) {
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        let q = (r.powi(8) + r0.powi(8)).powf(0.125);
        let mut g = [0.0; 6];
        for (c, &(i, j)) in S6.iter().enumerate() { g[c] = if i == j { 1.0 } else { 0.0 } + 2.0 * m * x[i] * x[j] / q.powi(3); }
        (g, x.map(|v| 2.0 * m * v / (q * q) / (1.0 + 2.0 * m / q)))
    };
    move |x: [f64; 3]| {
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        let q = (r.powi(8) + r0.powi(8)).powf(0.125);
        let (g, b) = gb(x);
        let alpha = 1.0 / (1.0 + 2.0 * m / q).sqrt();
        let e = 2e-3;
        let mut dg = [[0.0; 6]; 3];
        let mut db = [[0.0; 3]; 3];
        for a in 0..3 {
            for (s, w) in [(-2.0, 1.0 / 12.0), (-1.0, -8.0 / 12.0), (1.0, 8.0 / 12.0), (2.0, -1.0 / 12.0)] {
                let mut y = x; y[a] += s * e;
                let (gg, bb) = gb(y);
                for c in 0..6 { dg[a][c] += w * gg[c] / e; }
                for c in 0..3 { db[a][c] += w * bb[c] / e; }
            }
        }
        let full = |i: usize, j: usize| g[S6.iter().position(|&p| p == (i.min(j), i.max(j))).unwrap()];
        let mut k = [0.0; 6];
        for (c, &(i, j)) in S6.iter().enumerate() {
            let mut v = 0.0;
            for l in 0..3 { v += b[l] * dg[l][c] + full(l, j) * db[i][l] + full(i, l) * db[j][l]; }
            k[c] = v / (2.0 * alpha);
        }
        (g, k, alpha, b)
    }
}

fn inv6(g: &[f64]) -> [f64; 6] {
    let (a, b, c, d, e, f) = (g[0], g[1], g[2], g[3], g[4], g[5]);
    let det = a * (d * f - e * e) - b * (b * f - c * e) + c * (b * e - c * d);
    [(d * f - e * e) / det, (c * e - b * f) / det, (b * e - c * d) / det, (a * f - c * c) / det, (b * c - a * e) / det, (a * d - b * b) / det]
}

/// The two outer layers of the conformal connection from the grid's own metric, with one-sided and biased fourth-order differences.
fn fill_layers(g: &mut Z4cGrid) {
    let n = g.n();
    let h = g.h();
    let inv: Vec<[f64; 6]> = g.raw().chunks(g.fields_per_point()).map(|p| inv6(&p[1..7])).collect();
    let d1 = |u: &dyn Fn(usize) -> f64, i: usize| -> f64 {
        let c = 1.0 / (12.0 * h);
        match i {
            0 => c * (-25.0 * u(0) + 48.0 * u(1) - 36.0 * u(2) + 16.0 * u(3) - 3.0 * u(4)),
            1 => c * (-3.0 * u(0) - 10.0 * u(1) + 18.0 * u(2) - 6.0 * u(3) + u(4)),
            _ if i == n - 1 => -c * (-25.0 * u(n - 1) + 48.0 * u(n - 2) - 36.0 * u(n - 3) + 16.0 * u(n - 4) - 3.0 * u(n - 5)),
            _ if i == n - 2 => -c * (-3.0 * u(n - 1) - 10.0 * u(n - 2) + 18.0 * u(n - 3) - 6.0 * u(n - 4) + u(n - 5)),
            _ => c * (-u(i + 2) + 8.0 * u(i + 1) - 8.0 * u(i - 1) + u(i - 2)),
        }
    };
    for ix in 0..n { for iy in 0..n { for iz in 0..n {
        if [ix, iy, iz].iter().all(|&i| i >= 2 && i < n - 2) { continue; }
        let mut gam = [0.0; 3];
        for i in 0..3 { for j in 0..3 {
            let c = S6.iter().position(|&p| p == (i.min(j), i.max(j))).unwrap();
            let at = |k: usize| { let (x, y, z) = match j { 0 => (k, iy, iz), 1 => (ix, k, iz), _ => (ix, iy, k) }; inv[(x * n + y) * n + z][c] };
            gam[i] -= d1(&at, [ix, iy, iz][j]);
        } }
        let b = g.index(ix, iy, iz);
        g.raw_mut()[b + Z_GAM..b + Z_GAM + 3].copy_from_slice(&gam);
    } } }
}

fn shells(g: &Z4cGrid, edges: &[f64]) -> Vec<(f64, f64)> {
    let (ham, mom) = g.constraint_fields(None);
    let n = g.n();
    let mut out = vec![(0.0f64, 0.0f64); edges.len() - 1];
    let nm = mom.len() / ham.len();
    for ix in 0..n { for iy in 0..n { for iz in 0..n {
        let x = g.point(ix, iy, iz);
        // the box's own coordinate: distance to the nearest face, so that shells are cubes
        let q = x.iter().fold(0.0f64, |a, v| a.max(v.abs()));
        let p = (ix * n + iy) * n + iz;
        for s in 0..edges.len() - 1 {
            if q >= edges[s] && q < edges[s + 1] {
                out[s].0 = out[s].0.max(ham[p].abs());
                for c in 0..nm { out[s].1 = out[s].1.max(mom[p * nm + c].abs()); }
            }
        }
    } } }
    out
}

fn gamma_layers() {
    let adm = ks(1.0, 0.7);
    let (n, h) = (41usize, 0.6); // half-width 12 M
    let only: Vec<Option<f64>> = match std::env::args().nth(2).as_deref() { Some("newrad") => vec![Some(1.0)], _ => vec![None] };
    for radpower in only {
        for (name, fix) in [("as filled by the code (0 on two layers)", false), ("filled one-sided", true)] {
            let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            g.set_radpower(radpower);
            g.fill_from_adm(adm);
            if fix { fill_layers(&mut g); }
            let c = n / 2;
            println!("radpower {radpower:?}, {name}: Gamma^x at x-layers 0..4 on the axis: {:?}", (0..5).map(|i| (g.get(i, c, c, Z_GAM) * 1e5).round() / 1e5).collect::<Vec<_>>());
            let p = Z4cParams::default();
            let r = g.rhs(&p, 0.1);
            let st = g.fields_per_point();
            let at = |i: usize, f: usize| r[((i * n + c) * n + c) * st + f];
            println!("   rates at layers 0..5 on the axis: d_t A_xx {:?}", (0..6).map(|i| (at(i, Z_AT) * 1e6).round() / 1e6).collect::<Vec<_>>());
            println!("                                     d_t Theta {:?}", (0..6).map(|i| (at(i, Z_THETA) * 1e6).round() / 1e6).collect::<Vec<_>>());
            println!("                                     d_t beta^x {:?}", (0..6).map(|i| (at(i, Z_BETA) * 1e6).round() / 1e6).collect::<Vec<_>>());
            let dt = 0.25 * h;
            let mut t = 0.0;
            for k in 0..=64 {
                if [0, 4, 8, 16, 32, 64].contains(&k) {
                    let s = shells(&g, &[2.9, 5.0, 7.0, 9.0, 10.3]);
                    println!("   t = {t:5.1}: max|H|, max|M| in cube shells 3-5, 5-7, 7-9, 9-10.3: {}", s.iter().map(|(a, b)| format!("{a:.2e} {b:.2e}")).collect::<Vec<_>>().join(" | "));
                }
                g.step_rk4(dt, &p, 0.1);
                t += dt;
            }
        }
    }
}

fn frozen() {
    // flat space with a bump in the lapse and the shift; the lapse and shift are "not evolved"
    for (bname, b) in [("periodic", Z4cBoundary::Periodic), ("Sommerfeld", Z4cBoundary::Sommerfeld)] {
        for eps in [0.0, 0.1] {
            let n = 33;
            let mut g = Z4cGrid::new(n, 0.5, b);
            if bname == "periodic" { g.set_centred(); }
            g.fill_from_adm(|x| {
                let r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
                ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 0.9 - 0.2 * (-r2 / 4.0).exp(), [0.05 * (-r2 / 4.0).exp(), 0.0, 0.02])
            });
            let before = g.raw().to_vec();
            let p = Z4cParams::default().with_gauge(Gauge::frozen());
            let steps: usize = std::env::args().nth(2).map_or(8, |s| s.parse().unwrap());
            if bname == "Sommerfeld" { g.set_radpower(Some(1.0)); }
            for _ in 0..steps { g.step_rk4(0.125, &p, eps); }
            let mut m = [0.0f64; 2];
            for (q, (a, b)) in g.raw().iter().zip(&before).enumerate() {
                let f = q % F;
                if f == Z_ALPHA { m[0] = m[0].max((a - b).abs()); }
                if f >= Z_BETA { m[1] = m[1].max((a - b).abs()); }
            }
            println!("{bname:10} dissipation {eps}: after {steps} steps of 0.125 the frozen lapse has changed by {:.3e}, the frozen shift by {:.3e}", m[0], m[1]);
        }
    }
}

/// A spherical lapse pulse in flat space with harmonic slicing and no shift: what comes back from the radiative faces.
fn harmonic_echo() {
    use numerical_relativity::spacetime::boundary::{sommerfeld_rhs, sommerfeld_rhs_newrad, RadiativeField};
    let (n, h, eps) = (25usize, 0.8, 0.1);
    let p = Z4cParams::default().with_lapse(Lapse::Harmonic).with_shift(Shift::Frozen);
    for newrad in [false, true] {
        for speed_one in [false, true] {
            let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            g.set_radpower(if newrad { Some(1.0) } else { None });
            g.fill_from_adm(|x| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0 + 1e-3 * (-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]) / 4.0).exp(), [0.0; 3]));
            let rhs = |g: &Z4cGrid| {
                let mut r = g.rhs(&p, eps);
                if speed_one {
                    let f = [RadiativeField { offset: Z_ALPHA, asymptotic: 1.0, speed: 1.0 }];
                    if newrad { sommerfeld_rhs_newrad(g.raw(), &mut r, n, h, F, 3, &f, 1.0) } else { sommerfeld_rhs(g.raw(), &mut r, n, h, F, 3, &f) }
                }
                r
            };
            let dt = 0.25 * h;
            let c = n / 2;
            let mut echo = (0.0f64, 0.0f64);
            let mut t = 0.0;
            while t < 27.0 {
                let y = g.raw().to_vec();
                let k1 = rhs(&g);
                let set = |g: &mut Z4cGrid, k: &[f64], a: f64| g.raw_mut().iter_mut().zip(&y).zip(k).for_each(|((s, y), k)| *s = y + a * k);
                set(&mut g, &k1, 0.5 * dt); let k2 = rhs(&g);
                set(&mut g, &k2, 0.5 * dt); let k3 = rhs(&g);
                set(&mut g, &k3, dt); let k4 = rhs(&g);
                for (i, v) in g.raw_mut().iter_mut().enumerate() { *v = y[i] + dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]); }
                t += dt;
                let a = (g.get(c, c, c, Z_ALPHA) - 1.0) / 1e-3;
                if t > 12.0 && a.abs() > echo.1.abs() { echo = (t, a); }
            }
            println!("harmonic slicing, {}, lapse speed in the band {}: largest lapse perturbation at the centre after t = 12, in units of the initial one: {:.4} at t = {:.1}", if newrad { "NewRad (power 1, as runs use)" } else { "plain Sommerfeld" }, if speed_one { "1 (probe)" } else { "sqrt 2 (the code)" }, echo.1, echo.0);
        }
    }
}

/// A Maxwell field at a point where chi is zero or slightly negative: which chi does its metric take?
fn matter_floor() {
    let n = 13;
    let p = Z4cParams::default();
    for chi in [1e-3, 1e-7, 0.0, -1e-7] {
        let mut g = Z4cGrid::new_with_maxwell(n, 0.1, Z4cBoundary::Periodic);
        g.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 0.5, [0.0; 3]));
        g.fill_em(|x| ([0.1 + 0.01 * x[1], 0.0, 0.0], [0.0, 0.05, 0.0]));
        let c = n / 2;
        let b = g.index(c, c, c);
        g.raw_mut()[b + Z_CHI] = chi;
        let st = g.fields_per_point();
        let r = g.rhs(&p, 0.0);
        let q = ((c * n + c) * n + c) * st;
        let row = &r[q..q + st];
        let big = row.iter().fold(0.0f64, |a, v| a.max(v.abs()));
        println!("chi = {chi:e}: rates at the point: d_t Khat {:.3e}, d_t Theta {:.3e}, d_t E,B {:?}, all finite: {}, largest {:.2e}", row[Z_KHAT], row[Z_THETA], row[F..].iter().map(|v| format!("{v:.2e}")).collect::<Vec<_>>(), row.iter().all(|v| v.is_finite()), big);
    }
}

/// The rates of a frozen lapse and shift (they should be 0) for a hole in Kerr-Schild coordinates.
fn frozen_ks() {
    let (n, h) = (41usize, 0.5);
    for (name, power) in [("plain", None), ("NewRad, power 1", Some(1.0))] {
        for eps in [0.0, 0.1, 0.5] {
            let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            g.set_radpower(power);
            g.fill_from_adm(ks(1.0, 0.7));
            let r = g.rhs(&Z4cParams::default().with_gauge(Gauge::frozen()), eps);
            let mut m = [[0.0f64; 2]; 3];
            for ix in 0..n { for iy in 0..n { for iz in 0..n {
                let x = g.point(ix, iy, iz);
                let band = [ix, iy, iz].iter().any(|&i| i < 3 || i >= n - 3);
                let z = if band { 2 } else if x[0] * x[0] + x[1] * x[1] + x[2] * x[2] < 4.0 { 0 } else { 1 };
                let b = g.index(ix, iy, iz);
                m[z][0] = m[z][0].max(r[b + Z_ALPHA].abs());
                for i in 0..3 { m[z][1] = m[z][1].max(r[b + Z_BETA + i].abs()); }
            } } }
            println!("Kerr-Schild hole, h = 0.5 M, {name}, dissipation {eps}: largest rate of the frozen lapse / shift: inside the horizon {:.1e} / {:.1e}, outside {:.1e} / {:.1e}, outer band {:.1e} / {:.1e}", m[0][0], m[0][1], m[1][0], m[1][1], m[2][0], m[2][1]);
        }
    }
}

/// A constant metric that is not the unit metric, and a scalar field at a point with chi <= 0.
fn small() {
    for (name, power) in [("plain", None), ("NewRad, power 1", Some(1.0))] {
        let mut g = Z4cGrid::new(17, 1.0, Z4cBoundary::Sommerfeld);
        g.set_radpower(power);
        g.fill_from_adm(|_| ([0.94, 0.0, 0.0, 0.96, 0.0, 0.96], [0.0; 6], 0.97, [0.0; 3]));
        let r = g.rhs(&Z4cParams::default(), 0.1);
        println!("constant far metric diag(0.94, 0.96, 0.96), lapse 0.97, {name}: largest rate {:.2e} (exact: 0)", r.iter().fold(0.0f64, |a, v| a.max(v.abs())));
    }
    use numerical_relativity::fields::complex_scalar::{ComplexScalarField, Potential};
    for chi in [1e-3, 0.0, -1e-7] {
        let mut g = Z4cGrid::new_with_matter(13, 0.1, Z4cBoundary::Periodic, std::sync::Arc::new(ComplexScalarField::new(Potential::Mini)));
        g.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 0.5, [0.0; 3]));
        let st = g.fields_per_point();
        for (i, v) in g.raw_mut().iter_mut().enumerate() { if i % st >= F { *v = 0.05 + 0.01 * ((i % st) as f64) * ((i / st) as f64 * 0.1).sin(); } }
        let c = 6;
        let b = g.index(c, c, c);
        g.raw_mut()[b + Z_CHI] = chi;
        let r = g.rhs(&Z4cParams::default(), 0.0);
        let row = &r[b..b + st];
        println!("complex scalar, chi = {chi:e} at one point: rates that are not finite there: geometry {}, field {}", row[..F].iter().filter(|v| !v.is_finite()).count(), row[F..].iter().filter(|v| !v.is_finite()).count());
    }
}

fn main() {
    match std::env::args().nth(1).as_deref() {
        Some("gamma-layers") => gamma_layers(),
        Some("small") => small(),
        Some("frozen-ks") => frozen_ks(),
        Some("frozen") => frozen(),
        Some("harmonic-echo") => harmonic_echo(),
        Some("matter-floor") => matter_floor(),
        _ => panic!("which?"),
    }
}
