//! Linear plane waves crossing a refinement boundary. State (phi, pi).
use crate::bo::*;

/// f(n.x - t - x0), Gaussian of width w: (phi, pi) and three time derivatives
pub fn pulse(x: [f64; 3], t: f64, x0: f64, w: f64, dir: [f64; 3]) -> [Vec<f64>; 4] {
    let z = (x[0] * dir[0] + x[1] * dir[1] + x[2] * dir[2] - t - x0) / w;
    let g = (-z * z).exp();
    let f = [g, -2.0 * z / w * g, (4.0 * z * z - 2.0) / (w * w) * g, (-8.0 * z.powi(3) + 12.0 * z) / w.powi(3) * g, (16.0 * z.powi(4) - 48.0 * z * z + 12.0) / w.powi(4) * g];
    std::array::from_fn(|m| {
        let s = if m % 2 == 0 { 1.0 } else { -1.0 };
        vec![s * f[m], -s * f[m + 1]]
    })
}

pub fn schemes() -> Vec<(&'static str, Scheme)> {
    let s = |t, sp, margin| Scheme { t, sp, margin, reset_every: 0 };
    vec![
        ("linear, 4 pt, m6", s(T::Linear, 4, 6)),
        ("quadratic, 4 pt, m6 (now)", s(T::Quad, 4, 6)),
        ("quadratic stages, 4 pt, m6", s(T::QuadStages, 4, 6)),
        ("Hermite, 4 pt, m6", s(T::Hermite, 4, 6)),
        ("dense output, 4 pt, m6", s(T::Dense, 4, 6)),
        ("RK4 stages, 4 pt, m6", s(T::Stages, 4, 6)),
        ("quadratic, 6 pt, m6", s(T::Quad, 6, 6)),
        ("quadratic stages, 6 pt, m6", s(T::QuadStages, 6, 6)),
        ("Hermite, 6 pt, m6", s(T::Hermite, 6, 6)),
        ("dense output, 6 pt, m6", s(T::Dense, 6, 6)),
        ("RK4 stages, 6 pt, m6", s(T::Stages, 6, 6)),
        ("RK4 stages, 8 pt, m6", s(T::Stages, 8, 6)),
        ("exact values, m6", s(T::Exact, 4, 6)),
        ("exact stage values, m6", s(T::ExactStages, 4, 6)),
        ("24-point buffer, 4 pt", s(T::Taper, 4, 6)),
        ("24-point buffer, 6 pt", s(T::Taper, 6, 6)),
        ("quadratic, 4 pt, m4", s(T::Quad, 4, 4)),
        ("quadratic, 4 pt, m10", s(T::Quad, 4, 10)),
        ("RK4 stages, 6 pt, m4", s(T::Stages, 6, 4)),
        ("RK4 stages, 6 pt, m10", s(T::Stages, 6, 10)),
        ("now, reset every 2", Scheme { reset_every: 2, ..s(T::Quad, 4, 6) }),
        ("now, reset every 4", Scheme { reset_every: 4, ..s(T::Quad, 4, 6) }),
        ("now, reset every 8", Scheme { reset_every: 8, ..s(T::Quad, 4, 6) }),
        ("now, reset every 16", Scheme { reset_every: 16, ..s(T::Quad, 4, 6) }),
        ("now, reset every 32", Scheme { reset_every: 32, ..s(T::Quad, 4, 6) }),
        ("now, reset every 64", Scheme { reset_every: 64, ..s(T::Quad, 4, 6) }),
    ]
}

/// one dimension: pulse of width 1; "in": from the coarse region into the box; "out": from the box outwards
pub fn one_d(kind: &str, res: &[usize], courant: f64, eps: f64, only: Option<&str>) {
    let dir = [1.0, 0.0, 0.0];
    let (lf, lc) = (8.0, 32.0);
    let (start, t_end) = match kind {
        "in" => (-12.0, 12.0),
        _ => (0.0, 16.0),
    };
    let ex = move |x: [f64; 3], t: f64| pulse(x, t, start, 1.0, dir);
    let sys = Scalar { eps };
    let mut list: Vec<(String, Option<Scheme>, usize)> = vec![("uniform coarse".into(), None, 1), ("uniform fine".into(), None, 2)];
    list.extend(schemes().into_iter().map(|(n, s)| (n.to_string(), Some(s), 1)));
    println!("# 1D linear wave '{kind}', width 1, Courant {courant}, eps {eps}; errors relative to the amplitude; w/H = {res:?}");
    println!("# iface = max |error| over all times in the first 8 fine cells inside the crossed face; inside = max |error| at the end over the box (8 fine cells off its faces);");
    println!("# back = reflected signal at the end: 'in' max |q| at x in [-20,-10], 'out' max |q| in the box, |x| < 7");
    for (name, sc, fac) in list {
        if only.is_some_and(|o| !o.split(';').any(|o| name.contains(o))) {
            continue;
        }
        let mut rows: Vec<[f64; 3]> = vec![];
        for &r in res {
            let hc = 1.0 / (r * fac) as f64;
            let nc = (2.0 * lc / hc).round() as usize + 1;
            let mut levs = vec![Lev::new(2, [nc, 1, 1], hc, [0.0; 3])];
            if let Some(s) = sc {
                let hf = 0.5 * hc;
                let extra = if s.t == T::Taper { 48 } else { 0 };
                let nf = (2.0 * lf / hf).round() as usize + 1 + extra;
                levs.push(Lev::new(2, [nf, 1, 1], hf, [0.0; 3]));
            }
            levs.iter_mut().for_each(|l| l.set(&ex, 0.0));
            let mut run = Run { levs, sc: sc.unwrap_or(Scheme { t: T::Quad, sp: 4, margin: 6, reset_every: 0 }), sys: &sys, t: 0.0, outer: None, exact: Some(&ex) };
            let dt = courant * hc;
            let steps = (t_end / dt).round() as usize;
            let mut iface: f64 = 0.0;
            let face = if kind == "in" { -lf } else { lf };
            let hf = 1.0 / (2 * r) as f64;
            for _ in 0..steps {
                run.step(dt);
                let l = run.levs.last().unwrap();
                l.each(|i| {
                    let x = l.x(i);
                    let d = (face - x[0]) * face.signum();
                    if d >= 3.0 * hf - 1e-9 && d <= 10.0 * hf + 1e-9 {
                        iface = iface.max((l.u[l.base(i)] - ex(x, run.t)[0][0]).abs());
                    }
                });
            }
            let (mut inside, mut back) = (0.0f64, 0.0f64);
            let l = run.levs.last().unwrap();
            l.each(|i| {
                let x = l.x(i);
                let v = l.u[l.base(i)];
                if x[0].abs() <= lf - 8.0 * hf + 1e-9 {
                    inside = inside.max((v - ex(x, run.t)[0][0]).abs());
                }
                if kind == "out" && x[0].abs() <= 7.0 {
                    back = back.max(v.abs());
                }
            });
            if kind == "in" {
                let l = &run.levs[0];
                l.each(|i| {
                    let x = l.x(i);
                    if x[0] >= -20.0 && x[0] <= -10.0 {
                        back = back.max(l.u[l.base(i)].abs());
                    }
                });
            }
            rows.push([iface, inside, back]);
        }
        let col = |m: usize| {
            let mut s = String::new();
            for (k, r) in rows.iter().enumerate() {
                s += &format!(" {:8.2e}", r[m]);
                if k > 0 {
                    s += &format!("({:5.2})", (rows[k - 1][m] / r[m]).log2() / (res[k] as f64 / res[k - 1] as f64).log2());
                }
            }
            s
        };
        println!("{name:27}|{} |{} |{}", col(0), col(1), col(2));
    }
}

/// two dimensions: a plane pulse of width 1 at `deg` degrees crosses a square box (half-width 4) in a coarse square (half-width 10) whose
/// outer band holds the exact Runge-Kutta stage values
pub fn two_d(res: &[usize], deg: f64, eps: f64, only: Option<&str>, reset: usize) {
    let th = deg.to_radians();
    let dir = [th.cos(), th.sin(), 0.0];
    let (lf, lc) = (4.0, 10.0);
    let (start, t_mid, t_end) = (-9.0, 9.0, 21.0);
    let ex = move |x: [f64; 3], t: f64| pulse(x, t, start, 1.0, dir);
    let sys = Scalar { eps };
    let mut list: Vec<(String, Option<Scheme>, usize)> = vec![("uniform coarse".into(), None, 1), ("uniform fine".into(), None, 2)];
    list.extend(schemes().into_iter().map(|(n, s)| (n.to_string(), Some(s), 1)));
    println!("# 2D plane pulse at {deg} degrees, width 1, box half-width 4, Courant 0.25, eps {eps}, history dropped every {reset} parent steps (0: never); w/H = {res:?}");
    println!("# mid = rms (max) error in the box when the pulse is in its middle; left = rms (max) of the field left in the box after the pulse has gone (pulse 12 past the middle)");
    for (name, sc, fac) in list {
        if only.is_some_and(|o| !o.split(';').any(|o| name == o)) {
            continue;
        }
        let mut rows: Vec<[f64; 4]> = vec![];
        for &r in res {
            let hc = 1.0 / (r * fac) as f64;
            let nc = (2.0 * lc / hc).round() as usize + 1;
            let mut levs = vec![Lev::new(2, [nc, nc, 1], hc, [0.0; 3])];
            if let Some(s) = sc {
                let hf = 0.5 * hc;
                let extra = if s.t == T::Taper { 48 } else { 0 };
                let nf = (2.0 * lf / hf).round() as usize + 1 + extra;
                levs.push(Lev::new(2, [nf, nf, 1], hf, [0.0; 3]));
            }
            levs.iter_mut().for_each(|l| l.set(&ex, 0.0));
            let mut sc = sc.unwrap_or(Scheme { t: T::Quad, sp: 4, margin: 6, reset_every: 0 });
            if reset > 0 {
                sc.reset_every = reset;
            }
            let mut run = Run { levs, sc, sys: &sys, t: 0.0, outer: Some(&ex), exact: Some(&ex) };
            let dt = 0.25 * hc;
            let mut out = [0.0; 4];
            for (m, t) in [(0, t_mid), (1, t_end)] {
                let steps = ((t - run.t) / dt).round() as usize;
                for _ in 0..steps {
                    run.step(dt);
                }
                let l = run.levs.last().unwrap();
                let (mut s, mut c, mut mx) = (0.0, 0usize, 0.0f64);
                l.each(|i| {
                    let x = l.x(i);
                    if x[0].abs() <= lf - 1.5 * hc + 1e-9 && x[1].abs() <= lf - 1.5 * hc + 1e-9 {
                        let e = l.u[l.base(i)] - ex(x, run.t)[0][0];
                        s += e * e;
                        c += 1;
                        mx = mx.max(e.abs());
                    }
                });
                out[2 * m] = (s / c as f64).sqrt();
                out[2 * m + 1] = mx;
            }
            rows.push(out);
        }
        let col = |m: usize| {
            let mut s = String::new();
            for (k, r) in rows.iter().enumerate() {
                s += &format!(" {:8.2e}", r[m]);
                if k > 0 {
                    s += &format!("({:5.2})", (rows[k - 1][m] / r[m]).log2() / (res[k] as f64 / res[k - 1] as f64).log2());
                }
            }
            s
        };
        println!("{name:27}| mid{} | max{} | left{} | max{}", col(0), col(1), col(2), col(3));
    }
}

/// two dimensions: a round pulse phi = exp(-r^2) at rest starts at `c` in a square box (half-width 4) inside a coarse square (half-width 10); the two-level
/// field in the box minus that of the fine grid everywhere, after the pulse has left the box (t = 8 .. 12): what the interface sent back
pub fn round(res: &[usize], c: [f64; 2], eps: f64, only: Option<&str>) {
    let (lf, lc) = (4.0, 10.0);
    let ex = move |x: [f64; 3], _t: f64| -> [Vec<f64>; 4] { std::array::from_fn(|_| vec![(-(x[0] - c[0]).powi(2) - (x[1] - c[1]).powi(2)).exp(), 0.0]) };
    let sys = Scalar { eps };
    println!("# 2D round pulse of width 1 from {c:?}, box half-width 4, Courant 0.25, eps {eps}; w/H = {res:?}");
    println!("# back = rms (max) over the box and t = 8, 9, .. 12 of (two levels - fine grid everywhere); now = field itself on the fine grid, rms");
    let refs: Vec<Vec<Vec<f64>>> = res
        .iter()
        .map(|&r| {
            let hf = 0.5 / r as f64;
            let n = (2.0 * lc / hf).round() as usize + 1;
            let mut l = Lev::new(2, [n, n, 1], hf, [0.0; 3]);
            l.set(&ex, 0.0);
            let mut run = Run { levs: vec![l], sc: Scheme { t: T::Quad, sp: 4, margin: 6, reset_every: 0 }, sys: &sys, t: 0.0, outer: None, exact: None };
            let mut out = vec![];
            for t in 8..=12 {
                while run.t < t as f64 - 1e-9 {
                    run.step(0.25 * hf);
                }
                let l = &run.levs[0];
                let mut v = vec![];
                l.each(|i| {
                    let x = l.x(i);
                    if x[0].abs() <= lf + 1e-9 && x[1].abs() <= lf + 1e-9 {
                        v.push(l.u[l.base(i)]);
                    }
                });
                out.push(v);
            }
            out
        })
        .collect();
    for (k, r) in refs.iter().enumerate() {
        let s: f64 = r.iter().flatten().map(|v| v * v).sum::<f64>() / r.iter().flatten().count() as f64;
        println!("# w/H = {}: rms of the field itself {:.3e}", res[k], s.sqrt());
    }
    for (name, sc) in schemes() {
        if only.is_some_and(|o| !o.split(';').any(|o| name == o)) {
            continue;
        }
        let mut rows: Vec<[f64; 2]> = vec![];
        for (m, &r) in res.iter().enumerate() {
            let hc = 1.0 / r as f64;
            let nc = (2.0 * lc / hc).round() as usize + 1;
            let hf = 0.5 * hc;
            let extra = if sc.t == T::Taper { 48 } else { 0 };
            let nf = (2.0 * lf / hf).round() as usize + 1 + extra;
            let mut levs = vec![Lev::new(2, [nc, nc, 1], hc, [0.0; 3]), Lev::new(2, [nf, nf, 1], hf, [0.0; 3])];
            levs.iter_mut().for_each(|l| l.set(&ex, 0.0));
            let mut run = Run { levs, sc, sys: &sys, t: 0.0, outer: None, exact: Some(&ex) };
            let (mut s, mut c, mut mx) = (0.0, 0usize, 0.0f64);
            for t in 8..=12 {
                while run.t < t as f64 - 1e-9 {
                    run.step(0.25 * hc);
                }
                let l = &run.levs[1];
                let mut at = 0;
                l.each(|i| {
                    let x = l.x(i);
                    if x[0].abs() <= lf + 1e-9 && x[1].abs() <= lf + 1e-9 {
                        let e = l.u[l.base(i)] - refs[m][t - 8][at];
                        at += 1;
                        if x[0].abs() <= lf - 1.5 * hc + 1e-9 && x[1].abs() <= lf - 1.5 * hc + 1e-9 {
                            s += e * e;
                            c += 1;
                            mx = mx.max(e.abs());
                        }
                    }
                });
            }
            rows.push([(s / c as f64).sqrt(), mx]);
        }
        let col = |m: usize| {
            let mut s = String::new();
            for (k, r) in rows.iter().enumerate() {
                s += &format!(" {:8.2e}", r[m]);
                if k > 0 {
                    s += &format!("({:5.2})", (rows[k - 1][m] / r[m]).log2() / (res[k] as f64 / res[k - 1] as f64).log2());
                }
            }
            s
        };
        println!("{name:27}| back{} | max{}", col(0), col(1));
    }
}

/// one dimension, the program's full Z4c right-hand side: a lapse pulse 1 + 0.1 exp(-x^2) on flat space (1+log, Gamma driver, eta 2) splits and leaves a
/// box of half-width 8 in a coarse grid of half-width 32; difference from the fine grid everywhere, in the box, t = 11 .. 14
pub fn gauge(res: &[usize], eps: f64) {
    use numerical_relativity::spacetime::z4c::{Z4cParams, Z_ALPHA, Z_CHI, Z_GAM, Z_GT, Z_KHAT};
    let (lf, lc) = (8.0, 32.0);
    let ex = |x: [f64; 3], _t: f64| -> [Vec<f64>; 4] {
        std::array::from_fn(|m| {
            let mut v = vec![0.0; 22];
            if m == 0 {
                v[Z_CHI] = 1.0;
                v[Z_GT] = 1.0;
                v[Z_GT + 3] = 1.0;
                v[Z_GT + 5] = 1.0;
                v[Z_ALPHA] = 1.0 + 0.1 * (-x[0] * x[0]).exp();
            }
            v
        })
    };
    let sys = Z4c { params: Z4cParams::default(), eps, grids: std::cell::RefCell::new(vec![]) };
    let watch = [Z_ALPHA, Z_KHAT, Z_CHI, Z_GAM];
    let sample = |l: &Lev, step: usize| -> Vec<f64> {
        let mut v = vec![];
        l.each(|i| {
            if l.x(i)[0].abs() <= 7.0 + 1e-9 && i[0] % step == 0 {
                let b = l.base(i);
                v.extend(watch.iter().map(|f| l.u[b + f]));
            }
        });
        v
    };
    println!("# 1D lapse pulse (0.1 high, width 1) with the program's right-hand side; max over |x| < 7, t = 11..14 of |two levels - fine grid|, for lapse, Khat, chi, Gamma; w/H = {res:?}");
    let run_one = |sc: Option<Scheme>, r: usize| -> Vec<Vec<f64>> {
        let hc = 1.0 / r as f64;
        let hf = 0.5 * hc;
        let n = |l: f64, h: f64| (2.0 * l / h).round() as usize + 1;
        let mut levs = match sc {
            None => vec![Lev::new(22, [n(lc, hf), 1, 1], hf, [0.0; 3])],
            Some(_) => vec![Lev::new(22, [n(lc, hc), 1, 1], hc, [0.0; 3]), Lev::new(22, [n(lf, hf), 1, 1], hf, [0.0; 3])],
        };
        levs.iter_mut().for_each(|l| l.set(&ex, 0.0));
        let dt = 0.25 * levs[0].h;
        let mut run = Run { levs, sc: sc.unwrap_or(Scheme { t: T::Quad, sp: 4, margin: 6, reset_every: 0 }), sys: &sys, t: 0.0, outer: None, exact: None };
        (11..=14)
            .map(|t| {
                while run.t < t as f64 - 1e-9 {
                    run.step(dt);
                }
                sample(run.levs.last().unwrap(), 1)
            })
            .collect()
    };
    let refs: Vec<_> = res.iter().map(|&r| run_one(None, r)).collect();
    for (name, sc) in schemes() {
        if !["linear, 4 pt, m6", "quadratic, 4 pt, m6 (now)", "dense output, 4 pt, m6", "dense output, 6 pt, m6", "RK4 stages, 6 pt, m6", "now, reset every 16"].contains(&name) {
            continue;
        }
        let rows: Vec<[f64; 4]> = res
            .iter()
            .enumerate()
            .map(|(m, &r)| {
                let mut mx = [0.0f64; 4];
                for (a, b) in run_one(Some(sc), r).iter().zip(&refs[m]) {
                    assert_eq!(a.len(), b.len());
                    for (i, (x, y)) in a.iter().zip(b).enumerate() {
                        mx[i % 4] = mx[i % 4].max((x - y).abs());
                    }
                }
                mx
            })
            .collect();
        let col = |m: usize| rows.iter().enumerate().map(|(k, r)| format!(" {:8.2e}{}", r[m], if k > 0 { format!("({:4.2})", (rows[k - 1][m] / r[m]).log2()) } else { String::new() })).collect::<String>();
        println!("{name:27}|{} |{} |{} |{}", col(0), col(1), col(2), col(3));
    }
}

/// three dimensions, long run: noise in a small refined box (25 points of spacing 1 in 25 points of spacing 2, outer band held at zero), Courant 0.25,
/// dissipation 0.1; rms of phi in the box, for the growth or decay of the waves the box traps
pub fn trap(t_end: usize, only: &str) {
    let sys = Scalar { eps: 0.1 };
    println!("# 3D scalar wave, noise in a 25-point box (h = 1) in a 25-point grid (h = 2), dissipation 0.1; rms of phi in the box and rate over the second half");
    for (name, sc) in schemes() {
        if !only.split(';').any(|o| o == name) {
            continue;
        }
        let mut levs = vec![Lev::new(2, [25, 25, 25], 2.0, [0.0; 3]), Lev::new(2, [25, 25, 25], 1.0, [0.0; 3])];
        let mut st = 7u64;
        let mut ran = move || {
            st = st.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (st >> 33) as f64 / (1u64 << 30) as f64 - 1.0
        };
        let l = &mut levs[1];
        let mut u = l.u.clone();
        l.each(|i| {
            if i.iter().all(|k| (6..19).contains(k)) {
                u[l.base(i)] = ran();
            }
        });
        l.u = u;
        let (lo, hi) = levs.split_at_mut(1);
        restrict(&mut lo[0], &hi[0], 6);
        let mut run = Run { levs, sc, sys: &sys, t: 0.0, outer: None, exact: None };
        let mut line = String::new();
        let mut v = vec![];
        for k in 1..=8 {
            while run.t < (t_end * k) as f64 / 8.0 - 1e-9 {
                run.step(0.5);
            }
            let l = &run.levs[1];
            // the short waves: the field minus the mean of its neighbours one point away
            let (mut s, mut c, mut hi) = (0.0, 0, 0.0);
            l.each(|i| {
                if !l.is_band(i, 4) {
                    let b = l.base(i);
                    let w = [625 * 2, 25 * 2, 2];
                    s += l.u[b] * l.u[b];
                    let m: f64 = w.iter().map(|w| l.u[b + w] + l.u[b - w]).sum::<f64>() / 6.0;
                    hi += (l.u[b] - m).powi(2);
                    c += 1;
                }
            });
            v.push((hi / c as f64).sqrt());
            line += &format!(" {:.0}: {:.2e} ({:.2e})", run.t, (s / c as f64).sqrt(), (hi / c as f64).sqrt());
        }
        println!("{name:27}| t: rms (short waves){line} | rate of the short waves {:+.4} per unit time", (v[7] / v[3]).ln() / (0.5 * t_end as f64));
    }
}
