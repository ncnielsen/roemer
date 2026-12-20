//! Tests of the characteristic evolution on analytic worldtube data with known answers at null infinity
//! (Barkett et al. 2019, arXiv:1910.09677, Sec. VI; Moxon et al. 2021, arXiv:2110.08635, Sec. V).

use super::analytic::*;
use super::complex::C64;
use super::evolve::{scri_modes, Cce, CceParams, ScriModes};
use super::swsh::{mode_index, Grid};
use super::worldtube::AnalyticWorldtube;

/// The largest difference over time and modes (2 ≤ l ≤ l_out) between computed modes and the modes of `exact`
/// (a spin −2 function of (ů, θ, φ)) on the times of `m`, skipping `skip` at each end.
fn mode_error(m: &ScriModes, field: &[Vec<C64>], exact: &dyn Fn(f64, f64, f64) -> C64, skip: usize) -> (f64, f64) {
    let g = Grid::new(m.l_max + 4);
    let modes = super::evolve::mode_list(m.l_max);
    let (mut err, mut scale) = (0.0f64, 0.0f64);
    for (ti, &u) in m.u.iter().enumerate().skip(skip).take(m.u.len().saturating_sub(2 * skip)) {
        let f: Vec<C64> = g.theta.iter().zip(&g.phi).map(|(t, p)| exact(u, *t, *p)).collect();
        let a = g.forward(-2, &f);
        for (k, &(l, mm)) in modes.iter().enumerate() {
            let e = a[mode_index(l, mm)];
            err = err.max((field[ti][k] - e).abs());
            scale = scale.max(e.abs());
        }
    }
    (err, scale)
}

fn run(params: CceParams, src: &AnalyticWorldtube, init: Option<&dyn Fn(f64, f64, f64) -> C64>) -> ScriModes {
    let mut cce = Cce::new(params, src).unwrap();
    if let Some(f) = init {
        cce.set_initial_j(f);
    }
    let samples = cce.run().unwrap();
    let du = cce.params.dt;
    scri_modes(&cce.grid, &samples, du, 4, 8)
}

/// Schwarzschild seen from a rotating frame (Barkett et al. Sec. VI C: M = 1, ω = 0.1, worldtube r = 3M; here in
/// Kerr–Schild rather than Eddington–Finkelstein form, and to u = 10M rather than 0.5M): no radiation, so h, N and Ψ₄
/// vanish (Barkett et al. report every news mode below 1e-12). The residual does not depend on l_max (the angular
/// resolution is ample) and falls at the 4th order of the Runge–Kutta time step.
#[test]
fn rotating_schwarzschild_radiates_nothing() {
    let src = AnalyticWorldtube { radius: 3.0, metric: schwarzschild(1.0, 0.1), t_range: (0.0, 20.0), fd: 0.01 };
    let mut worst = Vec::new();
    for (l, n, dt) in [(8usize, 8usize, 0.1), (12, 10, 0.1), (12, 10, 0.05)] {
        let m = run(CceParams::new(l, n, dt, 0.0, 10.0), &src, None);
        let zero = |_: f64, _: f64, _: f64| C64::ZERO;
        let (eh, _) = mode_error(&m, &m.strain, &zero, 0);
        let (en, _) = mode_error(&m, &m.news, &zero, 0);
        let (ep, _) = mode_error(&m, &m.psi4, &zero, 4);
        println!("rotating Schwarzschild, l_max = {l}, N_r = {n}, du = {dt}: max |h| = {eh:.2e}, |N| = {en:.2e}, |Ψ₄| = {ep:.2e}");
        worst.push(eh.max(en).max(ep));
    }
    let order = (worst[1] / worst[2]).log2();
    println!("time step convergence: order {order:.2}");
    assert!(worst[2] < 3e-9, "radiation from Schwarzschild: {worst:?}");
    assert!(order > 3.5, "4th-order convergence in the time step: {worst:?}");
}

/// The outgoing Teukolsky wave (Barkett et al. Sec. VI B: worldtube r = 5, width τ = 1, the wave at the origin at
/// t = 0): the strain ¾ sin²θ F⁽⁴⁾(u) in the (2,0) mode, the news its derivative and Ψ₄ = −∂²_u h (SXS convention),
/// all other modes zero. Reproduces their Fig. 4: the difference from the linear solution falls as α² (the nonlinear
/// terms it lacks); at α = 10⁻³ … 10⁻⁵ their |ΔN₂₀| peaks at about 10⁻⁵, 10⁻⁷, 10⁻⁹ (their news is half ours:
/// ∂_u h = 2N̄ there). Then, at α = 10⁻⁶ where the nonlinear part is negligible, the time step's error falls at the
/// 4th order of the Runge–Kutta scheme.
#[test]
fn teukolsky_wave_strain_and_news() {
    let case = |amp: f64, dt: f64| {
        let src = AnalyticWorldtube { radius: 5.0, metric: teukolsky_outgoing(amp, 1.0), t_range: (0.0, 10.0), fd: 0.005 };
        let m = run(CceParams::new(10, 10, dt, 0.0, 9.0), &src, None);
        let h = move |u: f64, t: f64, _: f64| teukolsky_strain(amp, 1.0, u - 5.0, t);
        let n = move |u: f64, t: f64, _: f64| C64::real(0.75 * t.sin().powi(2) * gaussian_derivative(amp, 1.0, u - 5.0, 5));
        let p = move |u: f64, t: f64, _: f64| C64::real(-0.75 * t.sin().powi(2) * gaussian_derivative(amp, 1.0, u - 5.0, 6));
        let (eh, sh) = mode_error(&m, &m.strain, &h, 0);
        let (en, sn) = mode_error(&m, &m.news, &n, 0);
        let (ep, sp) = mode_error(&m, &m.psi4, &p, 4);
        println!("Teukolsky wave α = {amp:e}, du = {dt}: |Δh| = {eh:.2e} (of {sh:.2e}), |ΔN| = {en:.2e} (of {sn:.2e}), |ΔΨ₄| = {ep:.2e} (of {sp:.2e})");
        (eh / sh, en / sn, ep / sp)
    };
    let (a3, a4) = (case(1e-3, 0.05), case(1e-4, 0.05));
    assert!(a3.1 < 1e-3 && a4.1 < 1e-4, "relative news errors {a3:?} {a4:?}");
    assert!((a3.0 / a4.0 - 10.0).abs() < 2.0 && (a3.1 / a4.1 - 10.0).abs() < 2.0, "relative error ∝ α: {a3:?} {a4:?}");
    let (c1, c2) = (case(1e-6, 0.2), case(1e-6, 0.1));
    let order = (c1.1 / c2.1).log2();
    println!("time step convergence of the news: order {order:.2}");
    assert!(order > 3.5, "order {order}");
}

/// The linearized Bondi–Sachs solution (Barkett et al. Sec. VI A, ν = 1, C_ℓa = 1.5α, with the asymptotic-flatness
/// constraints of the SpECTRE test), J on the first hypersurface exact (as in Barkett et al.): the strain
/// conj(lim rJ) in the (2,±2) and (3,±3) modes; the difference falls as α².
#[test]
fn linearized_bondi_sachs_solution() {
    for amp in [1e-4, 1e-6] {
        let sol = LinearizedBondiSachs { c2a: C64::real(1.5 * amp), c3a: C64::real(1.5 * amp), nu: 1.0 };
        let src = AnalyticWorldtube { radius: 5.0, metric: linearized_bondi_sachs(sol), t_range: (0.0, 12.0), fd: 0.005 };
        // the first hypersurface leaves the worldtube r = 5 at t = 0: Bondi u = −5 on it
        let init = move |r: f64, t: f64, p: f64| if r.is_finite() { sol.bondi(-5.0, r, t, p).0 } else { C64::ZERO };
        let m = run(CceParams::new(10, 14, 0.05, 0.0, 10.0), &src, Some(&init));
        let h = move |u: f64, t: f64, p: f64| sol.strain(u - 5.0, t, p);
        let (eh, sh) = mode_error(&m, &m.strain, &h, 0);
        println!("linearized Bondi–Sachs α = {amp:e}: |Δh| = {eh:.2e} (of {sh:.2e})");
        assert!(eh / sh < 1e-3, "relative strain error {:e}", eh / sh);
    }
}

/// A short run: timing per step and the strain of non-rotating Schwarzschild (zero).
#[test]
fn smoke_schwarzschild() {
    let src = AnalyticWorldtube { radius: 10.0, metric: schwarzschild(1.0, 0.0), t_range: (0.0, 5.0), fd: 0.01 };
    let mut cce = Cce::new(CceParams::new(8, 8, 0.2, 0.0, 2.0), &src).unwrap();
    let clock = std::time::Instant::now();
    let s = cce.run().unwrap();
    let hmax = s.iter().flat_map(|x| x.strain.iter()).map(|v| v.abs()).fold(0.0, f64::max);
    let nmax = s.iter().flat_map(|x| x.news.iter()).map(|v| v.abs()).fold(0.0, f64::max);
    println!("smoke: {} steps in {:.2} s, max |h| = {hmax:.2e}, max |N| = {nmax:.2e}", s.len() - 1, clock.elapsed().as_secs_f64());
    assert!(hmax < 1e-10 && nmax < 1e-10);
}

/// The worldtube record and its time interpolation reproduce the analytic data (pack, unpack, Lagrange in time).
#[test]
fn recorded_worldtube_matches_analytic() {
    let src = AnalyticWorldtube { radius: 5.0, metric: teukolsky_outgoing(1e-3, 1.0), t_range: (0.0, 12.0), fd: 0.005 };
    let rec = Grid::new(12);
    let times: Vec<f64> = (0..121).map(|i| i as f64 * 0.1).collect();
    let rows: Vec<Vec<f64>> = times.iter().map(|&t| src.record_row(t, &rec)).collect();
    let wt = super::worldtube::ModalWorldtube { radius: 5.0, l_max: 12, times, rows, order: 8 };
    use super::evolve::WorldtubeSource;
    let g = Grid::new(10);
    let (a, b) = (src.slice(5.03, &g), wt.slice(5.03, &g));
    let scale = a.dt_g.iter().flat_map(|v| v.iter()).fold(0.0f64, |m, x| m.max(x.abs()));
    let e_g = a.g.iter().zip(&b.g).flat_map(|(x, y)| x.iter().zip(y).map(|(p, q)| (p - q).abs())).fold(0.0, f64::max);
    let e_dt = a.dt_g.iter().zip(&b.dt_g).flat_map(|(x, y)| x.iter().zip(y).map(|(p, q)| (p - q).abs())).fold(0.0, f64::max);
    println!("recorded worldtube: |Δγ| = {e_g:.2e}, |Δ∂_t γ| = {e_dt:.2e} (of {scale:.2e})");
    assert!(e_g < 1e-7 * 1e-3 * 100.0 && e_dt < 1e-3 * scale);
}

/// The `cce_worldtube` observer through a run file: a Schwarzschild puncture (Brill–Lindquist, M = 0.5, isotropic
/// coordinates) recorded on a sphere of coordinate radius 6. At t = 0 the Bondi radius of the worldtube is the areal
/// radius r(1 + M/2r)² = 6.5104 and J and U vanish; the record converges to these at 4th order.
#[test]
fn worldtube_observer_records_a_puncture() {
    let text = |spacing: f64, points: usize| {
        format!(
            "format = 2\n[grid]\nspacing = {spacing}\npoints = {points}\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nmass = 0.5\nposition = [0.0, 0.0, 0.125]\n[gauge]\ninitial_lapse = \"pre-collapsed\"\n[evolution]\nt_end = {}\n[[observe]]\nkind = \"cce_worldtube\"\nevery = {}\nradius = 6.0\nl_max = 8\ncentre = [0.0, 0.0, 0.125]\n",
            2.0 * spacing,
            spacing
        )
    };
    let areal = 6.0 * (1.0f64 + 0.5 / 12.0).powi(2);
    let (mut errs, mut ejs) = (Vec::new(), Vec::new());
    for (h, n) in [(0.5, 33usize), (0.25, 65)] {
        let rf = crate::run::runfile::parse(&text(h, n)).unwrap();
        let dir = std::env::temp_dir().join(format!("nr_cce_obs_{}_{n}", std::process::id()));
        crate::run::runner::run_with(&rf, "bh", &dir, &[], &crate::run::runner::RunOptions::default(), |_| {}).unwrap();
        let o = crate::run::output::RunOutput::read(&dir.join("bh.h5")).unwrap();
        let s = o.series("cce_worldtube").unwrap();
        assert_eq!(o.attr("cce_worldtube.radius"), Some("6"));
        assert!(s.rows.len() >= 3, "{} rows", s.rows.len());
        let wt = super::worldtube::ModalWorldtube { radius: 6.0, l_max: 8, times: s.rows.iter().map(|r| r[0]).collect(), rows: s.rows.iter().map(|r| r[1..].to_vec()).collect(), order: 3 };
        let g = Grid::new(8);
        use super::evolve::WorldtubeSource;
        let bb = super::boundary::bondi_boundary(&g, &wt.slice(0.0, &g));
        let er = bb.r.iter().map(|r| (r - areal).abs()).fold(0.0, f64::max);
        let ej = bb.j.iter().chain(&bb.u).map(|v| v.abs()).fold(0.0, f64::max);
        println!("puncture worldtube h = {h}: max |R − {areal:.5}| = {er:.2e}, max |J|, |U| = {ej:.2e}");
        errs.push(er);
        ejs.push(ej);
        let _ = std::fs::remove_dir_all(&dir);
    }
    assert!(errs[1] < 2e-4 && errs[0] / errs[1] > 8.0, "Bondi radius errors {errs:?}");
    assert!(ejs[1] < 1e-6 && ejs[0] / ejs[1] > 8.0, "J, U {ejs:?}");
}

/// The whole pipeline on a wave whose waveform at null infinity is known: the Teukolsky wave regular at the origin
/// (F(u) = 10⁻⁶ e^{−u²}) evolved by the Z4c code (frozen lapse and shift, the gauge in which it is exact; the setup
/// of the Cauchy code's test `teukolsky_wave_converges`), recorded on a worldtube of radius 4 by the observer's
/// sampling, then extracted. At null infinity h = ¾ sin²θ F⁽⁴⁾(ů − 4) in the (2,0) mode. Returns the largest
/// error of h and of Ψ₄ over the modes l ≤ 4 and the peak of h.
fn teukolsky_cauchy_pipeline(h: f64) -> (f64, f64, f64) {
    use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
    let (amp, rad, half, t_end) = (1e-6, 4.0, 7.0, 9.0);
    // an even number of points keeps the origin (where the formula is 0/0) off the grid
    let n = 2 * (half / h).round() as usize;
    let mut z = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
    z.fill_from_adm(|x| {
        let (g, _, _) = teukolsky_metric(amp, 1.0, 0.0, x, true);
        // K_ij = −½ ∂_t h_ij (α = 1, β = 0), ∂_t by 8th-order differences
        let e = 1e-3;
        let mut k = [0.0; 6];
        for (j, c) in [4.0 / 5.0, -1.0 / 5.0, 4.0 / 105.0, -1.0 / 280.0].iter().enumerate() {
            let s = (j + 1) as f64 * e;
            let (p, m) = (teukolsky_metric(amp, 1.0, s, x, true).0, teukolsky_metric(amp, 1.0, -s, x, true).0);
            for i in 0..6 {
                k[i] -= 0.5 * c * (p[i] - m[i]) / e;
            }
        }
        (g, k, 1.0, [0.0; 3])
    });
    let params = crate::spacetime::z4c::Z4cParams::default().with_damping(0.0, 0.0).with_gauge(crate::spacetime::z4c::Gauge::frozen());
    let dt = 0.25 * h;
    let rec = Grid::new(10);
    let (mut times, mut rows) = (Vec::new(), Vec::new());
    // Ψ₄ (2,0) on the worldtube sphere as the `waves` observer measures it, for the sign convention
    let sphere = crate::analysis::sphere::SphereQuadrature::new(rad, 12);
    let mut waves = Vec::new();
    let steps = (t_end / dt).round() as usize;
    for s in 0..=steps {
        if s % 2 == 0 {
            times.push(s as f64 * dt);
            rows.push(super::worldtube::pack(&rec, &super::observer::sample_grid(&z, [0.0; 3], [0.0; 3], rad, &rec)));
            let p4 = crate::analysis::psi4::sample_psi4(&z.weyl_fields(), n, h, &sphere);
            waves.push(rad * crate::analysis::psi4::psi4_mode(&sphere, &p4, 2, 0)[0]);
        }
        if s < steps {
            z.step_rk4(dt, &params, 0.0);
        }
    }
    let wt = super::worldtube::ModalWorldtube { radius: rad, l_max: 10, times, rows, order: 8 };
    let mut cce = Cce::new(CceParams::new(10, 10, 0.05, 0.0, t_end - 0.5), &wt).unwrap();
    let samples = cce.run().unwrap();
    let m = scri_modes(&cce.grid, &samples, 0.05, 4, 8);
    let hx = move |u: f64, t: f64, _: f64| teukolsky_strain(amp, 1.0, u - rad, t);
    let px = move |u: f64, t: f64, _: f64| C64::real(-0.75 * t.sin().powi(2) * gaussian_derivative(amp, 1.0, u - rad, 6));
    let (eh, sh) = mode_error(&m, &m.strain, &hx, 0);
    let (ep, _) = mode_error(&m, &m.psi4, &px, 4);
    // r Ψ₄ of `waves` at r = 4 against Ψ₄ of CCE at the same time (û = t at the worldtube): the sign of the conventions
    let k20 = super::evolve::mode_list(4).iter().position(|&lm| lm == (2, 0)).unwrap();
    let (mut ab, mut aa, mut bb) = (0.0, 0.0, 0.0);
    for (i, &t) in m.u.iter().enumerate().skip(4) {
        let j = ((t / (2.0 * dt)).round() as usize).min(waves.len() - 1);
        let (a, b) = (waves[j], m.psi4[i][k20].re);
        ab += a * b;
        aa += a * a;
        bb += b * b;
    }
    println!("correlation of r Ψ₄ (waves, r = {rad}) with Ψ₄ (CCE), (2,0) mode: {:.3}", ab / (aa * bb).sqrt());
    println!("Teukolsky wave through Z4c and CCE, h = {h}: |Δh| = {eh:.3e} (peak {sh:.3e}), |ΔΨ₄| = {ep:.3e}");
    (eh, ep, sh)
}

/// The pipeline at the coarse resolution (part of the suite): the waveform within a few per cent.
#[test]
fn teukolsky_wave_through_cauchy_and_cce() {
    let (eh, _, sh) = teukolsky_cauchy_pipeline(0.25);
    assert!(eh / sh < 0.05, "relative strain error {:e}", eh / sh);
}

/// The pipeline converges at the order of the Cauchy code's finite differences (4) as the spacing halves (long:
/// cargo test --release -- --ignored teukolsky_pipeline_converges).
#[test]
#[ignore]
fn teukolsky_pipeline_converges() {
    let (e1, p1, _) = teukolsky_cauchy_pipeline(0.25);
    let (e2, p2, _) = teukolsky_cauchy_pipeline(0.125);
    let (oh, op) = ((e1 / e2).log2(), (p1 / p2).log2());
    println!("convergence orders: strain {oh:.2}, Ψ₄ {op:.2}");
    assert!(oh > 3.3 && op > 3.0, "orders {oh} {op}");
}

/// `roemer cce` end to end on a file with a recorded worldtube (the Teukolsky wave of Barkett et al., α = 10⁻⁴): the
/// output's strain series carries the (2,0) mode ¾√(32π/15) F⁽⁴⁾(u − 5) (∮ sin²θ ₋₂Y₂₀ dΩ = √(32π/15)).
/// A file with the Teukolsky wave's worldtube (r = 5, α = `amp`) recorded every 0.1 for t = 0 … 9, for the command's tests.
fn teukolsky_record(amp: f64, dir: &std::path::Path) -> std::path::PathBuf {
    let src = AnalyticWorldtube { radius: 5.0, metric: teukolsky_outgoing(amp, 1.0), t_range: (0.0, 10.0), fd: 0.005 };
    let rec = Grid::new(8);
    let mut o = crate::run::output::RunOutput::new();
    let cols = super::worldtube::columns(8);
    o.declare("cce_worldtube", &cols.iter().map(String::as_str).collect::<Vec<_>>());
    o.set_attr("cce_worldtube.radius", "5");
    for i in 0..=90 {
        let t = i as f64 * 0.1;
        let mut row = vec![t];
        row.extend(src.record_row(t, &rec));
        o.push("cce_worldtube", &row);
    }
    std::fs::create_dir_all(dir).unwrap();
    let input = dir.join("run.h5");
    o.write(&input).unwrap();
    input
}

/// `roemer cce --t-start T`: the evolution starts at the first recorded sample at or after T. Without the option, or
/// with T at the record's start, the output is the same bit for bit as before the option (the default path is
/// unchanged); a later T starts the output at that sample.
#[test]
fn roemer_cce_t_start() {
    use super::cli::start_time;
    let times: Vec<f64> = (0..=90).map(|i| i as f64 * 0.1).collect();
    assert_eq!(start_time(&times, None).unwrap(), 0.0);
    assert_eq!(start_time(&times, Some(-3.0)).unwrap(), 0.0);
    assert_eq!(start_time(&times, Some(4.0)).unwrap(), times[40]);
    assert_eq!(start_time(&times, Some(4.05)).unwrap(), times[41]);
    assert!(start_time(&times, Some(9.5)).is_err());
    let dir = std::env::temp_dir().join(format!("nr_cce_tstart_{}", std::process::id()));
    let input = teukolsky_record(1e-4, &dir);
    let run = |extra: &[&str], out: &str| {
        let mut args: Vec<String> = [input.to_str().unwrap(), "--l-max", "8", "--radial", "8", "--dt", "0.1", "--l-out", "4", "--t-end", "3"]
            .iter()
            .map(|s| s.to_string())
            .collect();
        args.extend(extra.iter().map(|s| s.to_string()));
        args.extend(["--out".to_string(), dir.join(out).to_str().unwrap().to_string()]);
        super::cli::run(&args).unwrap();
        crate::run::output::RunOutput::read(&dir.join(out)).unwrap()
    };
    let (a, b, c) = (run(&[], "a.h5"), run(&["--t-start", "0"], "b.h5"), run(&["--t-start", "1.05"], "c.h5"));
    for name in ["strain", "news", "psi4"] {
        let (sa, sb) = (a.series(name).unwrap(), b.series(name).unwrap());
        assert_eq!(sa.rows.len(), sb.rows.len());
        for (x, y) in sa.rows.iter().zip(&sb.rows) {
            assert!(x.iter().zip(y).all(|(p, q)| p.to_bits() == q.to_bits()), "{name}: default and --t-start 0 differ");
        }
    }
    let u0 = c.series("strain").unwrap().rows[0][0];
    assert!((u0 - 1.1).abs() < 1e-12, "the evolution starts at {u0}, not at the sample 1.1");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn roemer_cce_command_end_to_end() {
    let amp = 1e-4;
    let src = AnalyticWorldtube { radius: 5.0, metric: teukolsky_outgoing(amp, 1.0), t_range: (0.0, 10.0), fd: 0.005 };
    let rec = Grid::new(8);
    let mut o = crate::run::output::RunOutput::new();
    let cols = super::worldtube::columns(8);
    o.declare("cce_worldtube", &cols.iter().map(String::as_str).collect::<Vec<_>>());
    o.set_attr("cce_worldtube.radius", "5");
    for i in 0..=90 {
        let t = i as f64 * 0.1;
        let mut row = vec![t];
        row.extend(src.record_row(t, &rec));
        o.push("cce_worldtube", &row);
    }
    let dir = std::env::temp_dir().join(format!("nr_cce_cli_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let (input, output) = (dir.join("run.h5"), dir.join("run_cce.h5"));
    o.write(&input).unwrap();
    let args: Vec<String> = [input.to_str().unwrap(), "--l-max", "8", "--radial", "8", "--dt", "0.1", "--l-out", "4"].iter().map(|s| s.to_string()).collect();
    super::cli::run(&args).unwrap();
    let r = crate::run::output::RunOutput::read(&output).unwrap();
    let s = r.series("strain").unwrap();
    let k = s.columns.iter().position(|c| c == "l2m0_re").unwrap();
    let factor = 0.75 * (32.0 * std::f64::consts::PI / 15.0).sqrt();
    let (mut err, mut peak) = (0.0f64, 0.0f64);
    for row in &s.rows {
        let exact = factor * gaussian_derivative(amp, 1.0, row[0] - 5.0, 4);
        err = err.max((row[k] - exact).abs());
        peak = peak.max(exact.abs());
    }
    println!("roemer cce: {} rows, h20 error {err:.2e} of {peak:.2e}", s.rows.len());
    assert!(r.series("news").is_some() && r.series("psi4").is_some());
    assert!(err < 1e-3 * peak, "h20 error {err:e}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// `roemer cce` without `--series`: a run's single worldtube series is found whatever its number; of several, the one
/// at `--radius`; otherwise the error lists them with their radii (the first gate run had `cce_worldtube_6` and `_7`
/// while the command looked for `cce_worldtube`).
#[test]
fn roemer_cce_finds_the_worldtube_series() {
    use super::cli::{default_output, pick_series};
    use crate::run::output::RunOutput;
    let mut o = RunOutput::new();
    o.declare("waves", &["t", "x"]);
    o.declare("cce_worldtube_6", &["t", "x"]);
    o.set_attr("cce_worldtube_6.radius", "30");
    assert_eq!(pick_series(&o, None, None).unwrap(), "cce_worldtube_6");
    o.declare("cce_worldtube_7", &["t", "x"]);
    o.set_attr("cce_worldtube_7.radius", "50");
    let e = pick_series(&o, None, None).unwrap_err();
    assert!(e.contains("cce_worldtube_6 (r = 30)") && e.contains("cce_worldtube_7 (r = 50)"), "{e}");
    assert_eq!(pick_series(&o, None, Some(50.0)).unwrap(), "cce_worldtube_7");
    assert!(pick_series(&o, None, Some(40.0)).is_err());
    assert_eq!(pick_series(&o, Some("cce_worldtube_6"), None).unwrap(), "cce_worldtube_6");
    let e = pick_series(&o, Some("cce_worldtube"), None).unwrap_err();
    assert!(e.contains("cce_worldtube_6 (r = 30)"), "{e}");
    assert!(pick_series(&RunOutput::new(), None, None).is_err());
    assert_eq!(default_output("run.h5", "cce_worldtube"), std::path::PathBuf::from("run_cce.h5"));
    assert_eq!(default_output("run.h5", "cce_worldtube_7"), std::path::PathBuf::from("run_cce_7.h5"));
}

/// Diagnosis of the CCE gate (plan_cce_gate.md, section 9, step 2): long evolutions on smooth analytic worldtube data
/// to u = 300 at the gate's settings (l_max 16, 12 radial points, du 0.2). Prints the largest |h| over all modes and the
/// odd-m part at u = 50 … 300. Ignored: about a minute per case in release.
#[test]
#[ignore]
fn long_evolutions_on_smooth_data() {
    let report = |name: &str, m: &ScriModes| {
        let modes = super::evolve::mode_list(m.l_max);
        let mut line = String::new();
        let mut worst = 0.0f64;
        for (ti, &u) in m.u.iter().enumerate() {
            let all = m.strain[ti].iter().map(|c| c.norm_sqr()).sum::<f64>().sqrt();
            worst = worst.max(all);
            if [50.0, 100.0, 150.0, 200.0, 250.0, 299.0].iter().any(|t| (u - t).abs() < 0.099) {
                let odd = modes.iter().zip(&m.strain[ti]).filter(|((_, mm), _)| mm % 2 != 0).map(|(_, c)| c.norm_sqr()).sum::<f64>().sqrt();
                line += &format!(" u={u:.0}: {all:.2e} (odd m {odd:.2e});");
            }
        }
        println!("{name}: largest |h| {worst:.2e};{line}");
        worst
    };
    let p = CceParams::new(16, 12, 0.2, 0.0, 300.0);
    let rs = AnalyticWorldtube { radius: 3.0, metric: schwarzschild(1.0, 0.1), t_range: (0.0, 310.0), fd: 0.01 };
    let m = run(p.clone(), &rs, None);
    let w1 = report("rotating Schwarzschild, r = 3M", &m);
    let rs30 = AnalyticWorldtube { radius: 30.0, metric: schwarzschild(1.0, 0.1), t_range: (0.0, 310.0), fd: 0.01 };
    let m = run(p.clone(), &rs30, None);
    let w2 = report("rotating Schwarzschild, r = 30M", &m);
    let tk = AnalyticWorldtube { radius: 5.0, metric: teukolsky_outgoing(1e-4, 1.0), t_range: (0.0, 310.0), fd: 0.005 };
    let m = run(p, &tk, None);
    let w3 = report("Teukolsky wave α = 1e-4", &m);
    assert!(w1 < 1e-6 && w2 < 1e-6, "{w1:e} {w2:e}");
    assert!(w3.is_finite());
}
