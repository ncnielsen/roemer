//! What the characteristic evolution does with worldtube content at high l (5 to 8): exact for solutions of Einstein's
//! equations, amplified for data that are none, such as the short waves a Cauchy grid does not resolve.

use super::analytic::*;
use super::complex::C64;
use super::evolve::{mode_list, scri_modes, Cce, CceParams, ScriModes};
use super::swsh::{mode_index, Grid};
use super::worldtube::{AdmFn, AnalyticWorldtube};

/// The Legendre polynomial P₈ and its derivative.
fn p8(c: f64) -> (f64, f64) {
    let c2 = c * c;
    (
        (6435.0 * c2.powi(4) - 12012.0 * c2.powi(3) + 6930.0 * c2 * c2 - 1260.0 * c2 + 35.0) / 128.0,
        c * (51480.0 * c2.powi(3) - 72072.0 * c2 * c2 + 27720.0 * c2 - 2520.0) / 128.0,
    )
}

fn run(src: &AnalyticWorldtube, l_max: usize, n_radial: usize, dt: f64, t_end: f64) -> ScriModes {
    let mut cce = Cce::new(CceParams::new(l_max, n_radial, dt, 0.0, t_end), src).unwrap();
    let samples = cce.run().unwrap();
    scri_modes(&cce.grid, &samples, dt, 8, 8)
}

/// The rms over u ≥ `from` of the news of each l (all m), l = 2 … 8.
fn news_by_l(m: &ScriModes, from: f64) -> [f64; 7] {
    let modes = mode_list(8);
    let rows: Vec<&Vec<C64>> = m.u.iter().zip(&m.news).filter(|(u, _)| **u >= from).map(|(_, v)| v).collect();
    std::array::from_fn(|i| {
        let s: f64 = rows.iter().map(|v| modes.iter().zip(v.iter()).filter(|((l, _), _)| *l == i + 2).map(|(_, c)| c.norm_sqr()).sum::<f64>()).sum();
        (s / rows.len() as f64).sqrt()
    })
}

fn show(a: &[f64]) -> String {
    a.iter().map(|x| format!("{x:.1e}")).collect::<Vec<_>>().join(" ")
}

fn show_pairs(a: &[(f64, f64)]) -> String {
    a.iter().map(|x| format!("{:.1e} ({:.0e})", x.0, x.1)).collect::<Vec<_>>().join(" ")
}

/// `base` seen from coordinates displaced radially by ε cos(t) P₈(cos θ) (a pure coordinate effect).
fn shaken(base: Box<AdmFn>, eps: f64) -> Box<AdmFn> {
    Box::new(move |t, x| {
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        let c = x[2] / r;
        let (p, dp) = p8(c);
        let (e, de) = (eps * t.cos(), -eps * t.sin());
        let n: [f64; 3] = std::array::from_fn(|i| x[i] / r);
        // X^i = x^i + e p n^i, dc/dx^j = (δ_jz − c n_j)/r
        let xx: [f64; 3] = std::array::from_fn(|i| x[i] + e * p * n[i]);
        let (gam, alpha, beta) = base(t, xx);
        let gm = |i: usize, j: usize| gam[crate::spacetime::z4c::sym6(i, j)];
        let low: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| gm(i, j) * beta[j]).sum());
        let mut g = [[0.0; 4]; 4];
        g[0][0] = -alpha * alpha + (0..3).map(|i| beta[i] * low[i]).sum::<f64>();
        for i in 0..3 {
            g[0][i + 1] = low[i];
            g[i + 1][0] = low[i];
            for j in 0..3 {
                g[i + 1][j + 1] = gm(i, j);
            }
        }
        let mut lam = [[0.0; 4]; 4];
        lam[0][0] = 1.0;
        for i in 0..3 {
            lam[i + 1][0] = de * p * n[i];
            for j in 0..3 {
                let d = if i == j { 1.0 } else { 0.0 };
                let dc = ((if j == 2 { 1.0 } else { 0.0 }) - c * n[j]) / r;
                lam[i + 1][j + 1] = d + e * p * (d - n[i] * n[j]) / r + e * dp * dc * n[i];
            }
        }
        let mut gp = [[0.0; 4]; 4];
        for m in 0..4 {
            for k in 0..4 {
                gp[m][k] = (0..4).map(|a| (0..4).map(|b| lam[a][m] * lam[b][k] * g[a][b]).sum::<f64>()).sum();
            }
        }
        adm_from_4metric(&gp)
    })
}

/// The relative error of the news in each l = 2 … 8 for the l = 2 wave centred `d` off the worldtube's centre (R = 10): an exact
/// solution with content in every l. The retarded time at infinity is u + d cos θ.
fn off_centre_wave_errors(d: f64, l_max: usize, dt: f64, t_end: f64) -> [(f64, f64); 7] {
    let amp = 1e-6;
    let src = AnalyticWorldtube { radius: 10.0, metric: Box::new(move |t, x| teukolsky_metric(amp, 1.0, t, [x[0], x[1], x[2] - d], false)), t_range: (0.0, t_end + 2.0), fd: 0.005 };
    let m = run(&src, l_max, 12, dt, t_end);
    let g = Grid::new(20);
    let modes = mode_list(8);
    let (mut e2, mut s2) = ([0.0f64; 9], [0.0f64; 9]);
    for (i, &u) in m.u.iter().enumerate() {
        let f: Vec<C64> = g.theta.iter().map(|&t| C64::real(0.75 * t.sin().powi(2) * gaussian_derivative(amp, 1.0, u - 10.0 + d * t.cos(), 5))).collect();
        let a = g.forward(-2, &f);
        for (k, &(l, mm)) in modes.iter().enumerate() {
            let x = a[mode_index(l, mm)];
            e2[l] += (m.news[i][k] - x).norm_sqr();
            s2[l] += x.norm_sqr();
        }
    }
    std::array::from_fn(|i| ((e2[i + 2] / s2[i + 2]).sqrt(), (s2[i + 2] / m.u.len() as f64).sqrt()))
}

/// A solution of Einstein's equations is carried to null infinity as well in l = 5 … 8 as in l = 2: the energy found there on a
/// binary's record is not made by the characteristic evolution.
#[test]
fn an_off_centre_wave_is_exact_in_every_l() {
    let e = off_centre_wave_errors(2.0, 16, 0.1, 15.0);
    println!("off-centre wave: relative error of the news (rms of the exact news) by l = 2–8: {}", show_pairs(&e));
    assert!(e.iter().all(|x| x.0 < 1e-4), "{e:?}");
}

/// A ripple of the coordinates at l = 8 and ω = 1 is no radiation: after the transient of the first hypersurface the news dies.
#[test]
fn a_coordinate_ripple_at_high_l_dies_away() {
    let src = AnalyticWorldtube { radius: 15.0, metric: shaken(schwarzschild(1.0, 0.0), 1e-4), t_range: (0.0, 42.0), fd: 0.02 };
    let m = run(&src, 11, 10, 0.2, 40.0);
    let k = mode_list(8).iter().position(|&x| x == (8, 0)).unwrap();
    let rms = |a: f64| {
        let v: Vec<f64> = m.u.iter().zip(&m.news).filter(|(u, _)| **u >= a && **u < a + 10.0).map(|(_, n)| n[k].norm_sqr()).collect();
        (v.iter().sum::<f64>() / v.len() as f64).sqrt()
    };
    let (first, last) = (rms(0.0), rms(29.0));
    println!("coordinate ripple at l = 8: rms N(8,0) {first:.1e} over the first 10, {last:.1e} over the last 10");
    assert!(first > 1e-3 && last < 2e-3 * first, "{first:e} {last:e}");
}

/// The command on a record of the coordinate ripple at l = 8: with the record to l + 2 and l_filter above l + 1 the (8,0) news dies.
/// Cut at l = 8, the record lacks the l = 9 and 10 of the mode's Cartesian components, is no solution any more, and radiates for
/// ever (6e-3): the command's note on unreliable modes.
#[test]
fn a_mode_needs_a_record_two_modes_higher() {
    let src = AnalyticWorldtube { radius: 15.0, metric: shaken(schwarzschild(1.0, 0.0), 1e-4), t_range: (0.0, 42.0), fd: 0.02 };
    let late_news = |l_rec: usize| {
    let rec = Grid::new(l_rec);
    let mut o = crate::run::output::RunOutput::new();
    let cols = super::worldtube::columns(l_rec);
    o.declare("cce_worldtube", &cols.iter().map(String::as_str).collect::<Vec<_>>());
    o.set_attr("cce_worldtube.radius", "15");
    for i in 0..=140 {
        let t = i as f64 * 0.3;
        let mut row = vec![t];
        row.extend(src.record_row(t, &rec));
        o.push("cce_worldtube", &row);
    }
    let dir = std::env::temp_dir().join(format!("nr_cce_edge_{l_rec}_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let (input, out) = (dir.join("run.h5"), dir.join("out.h5"));
    o.write(&input).unwrap();
    let args: Vec<String> = [input.to_str().unwrap(), "--l-max", "13", "--radial", "10", "--l-out", "8", "--out", out.to_str().unwrap()].iter().map(|s| s.to_string()).collect();
    super::cli::run(&args).unwrap();
    let r = crate::run::output::RunOutput::read(&out).unwrap();
    let s = r.series("news").unwrap();
    let (re, im) = (s.columns.iter().position(|c| c == "l8m0_re").unwrap(), s.columns.iter().position(|c| c == "l8m0_im").unwrap());
    let late = s.rows.iter().filter(|x| x[0] >= 30.0).map(|x| x[re].hypot(x[im])).fold(0.0, f64::max);
    let _ = std::fs::remove_dir_all(&dir);
    late
    };
    let (cut, whole) = (late_news(8), late_news(10));
    println!("max |N(8,0)| after u = 30: {cut:.1e} with the record to l = 8, {whole:.1e} to l = 10");
    assert!(whole < 1e-5 && cut > 1e-3, "{cut:e} {whole:e}");
}

/// The energy by l of known news, and the note on spurious high l.
#[test]
fn the_energy_by_l_and_its_note() {
    let modes = mode_list(8);
    let row = |high: f64| -> Vec<C64> { modes.iter().map(|&(l, m)| if (l, m) == (2, 2) { C64::real(1.0) } else if (l, m) == (8, 0) { C64::new(0.0, high) } else { C64::ZERO }).collect() };
    let of = |high: f64| {
        let u: Vec<f64> = (0..11).map(|i| i as f64).collect();
        let z = vec![vec![C64::ZERO; modes.len()]; u.len()];
        super::energy::energy_by_l(&ScriModes { l_max: 8, news: vec![row(high); u.len()], strain: z.clone(), psi4: z, u })
    };
    let e = of(0.5);
    let unit = 10.0 / (16.0 * std::f64::consts::PI);
    assert!((e[0] - unit).abs() < 1e-14 && (e[6] - 0.25 * unit).abs() < 1e-14 && e[1..6].iter().all(|x| *x == 0.0), "{e:?}");
    assert!(super::energy::report(&e).contains("25 %"), "{}", super::energy::report(&e));
    assert!(!super::energy::report(&of(0.1)).contains("note"));
}

/// The numbers of the diagnosis (verification/orbiting-binary/results/cce/high_modes.md): prints only.
#[test]
#[ignore]
fn high_mode_gains() {
    for (l_max, dt) in [(16usize, 0.1), (24, 0.1), (24, 0.05)] {
        println!("off-centre wave, l_max {l_max}, du {dt}: {}", show_pairs(&off_centre_wave_errors(2.0, l_max, dt, 20.0)));
    }
    // (A) a pure coordinate effect at l = 8, ω = 1; (C) the same size of ripple that solves nothing
    for r in [15.0, 30.0] {
        for (l_max, dt) in [(16usize, 0.2), (24, 0.2), (24, 0.1)] {
            let eps = 1e-4;
            let src = AnalyticWorldtube { radius: r, metric: shaken(schwarzschild(1.0, 0.0), eps), t_range: (0.0, 45.0), fd: 0.02 };
            let a = news_by_l(&run(&src, l_max, 12, dt, 40.0), 15.0);
            println!("coordinate ripple ε {eps:.0e}, R {r}, l_max {l_max}, du {dt}: news rms by l = 2–8 {}", show(&a));
        }
        for (dg, l_max) in [(1e-5, 16usize), (1e-5, 24), (1e-4, 24)] {
            let metric: Box<AdmFn> = {
                let base = schwarzschild(1.0, 0.0);
                Box::new(move |t, x| {
                    let (mut g, a, b) = base(t, x);
                    let rr = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
                    g[0] += dg * p8(x[2] / rr).0 * (t - rr).cos();
                    (g, a, b)
                })
            };
            let src = AnalyticWorldtube { radius: r, metric, t_range: (0.0, 45.0), fd: 0.02 };
            let a = news_by_l(&run(&src, l_max, 12, 0.2, 40.0), 15.0);
            println!("unphysical ripple δγ_xx {dg:.0e}, R {r}, l_max {l_max}: news rms by l = 2–8 {}, l ≥ 5 over δγ R: {:.1}", show(&a), (a[3..].iter().map(|x| x * x).sum::<f64>()).sqrt() / (dg * r));
        }
    }
}

/// The coordinate ripple's residual against its amplitude, the mass, the radius, the radial points and time: prints only.
#[test]
#[ignore]
fn ripple_residual() {
    for (label, m, r, eps, nr, dt) in [
        ("base", 1.0, 15.0, 1e-4, 12, 0.2),
        ("half the ripple", 1.0, 15.0, 5e-5, 12, 0.2),
        ("flat", 0.0, 15.0, 1e-4, 12, 0.2),
        ("20 radial points", 1.0, 15.0, 1e-4, 20, 0.2),
        ("R 30", 1.0, 30.0, 1e-4, 12, 0.2),
        ("R 30, 20 radial points", 1.0, 30.0, 1e-4, 20, 0.2),
    ] {
        let src = AnalyticWorldtube { radius: r, metric: shaken(schwarzschild(m, 0.0), eps), t_range: (0.0, 65.0), fd: 0.02 };
        let mut cce = Cce::new(CceParams::new(12, nr, dt, 0.0, 60.0), &src).unwrap();
        let samples = cce.run().unwrap();
        let out = scri_modes(&cce.grid, &samples, dt, 8, 8);
        let k = mode_list(8).iter().position(|&x| x == (8, 0)).unwrap();
        let w: Vec<String> = (0..6).map(|i| {
            let v: Vec<f64> = out.u.iter().zip(&out.news).filter(|(u, _)| **u >= 10.0 * i as f64 && **u < 10.0 * (i + 1) as f64).map(|(_, n)| n[k].norm_sqr()).collect();
            format!("{:.1e}", (v.iter().sum::<f64>() / v.len().max(1) as f64).sqrt())
        }).collect();
        println!("ripple, {label}: rms N(8,0) over windows of 10: {}", w.join(" "));
    }
}
