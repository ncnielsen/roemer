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
            "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = {spacing}\npoints = {points}\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = 0.5\nposition = [0.0, 0.0, 0.125]\n[gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n[evolution]\nt_end = {}\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"cce_worldtube\"\nevery = {}\nradius = 6.0\nl_max = 8\ncentre = [0.0, 0.0, 0.125]\n",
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
            let p4 = crate::analysis::psi4::sample_psi4(&z.weyl_fields(), z.metric_fields(), n, h, &sphere);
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
pub(super) fn teukolsky_record(amp: f64, dir: &std::path::Path) -> std::path::PathBuf {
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
/// with T at the record's start, the output is computationally equivalent (identical to the last bit) to that before
/// the option (the default path is unchanged); a later T starts the output at that sample.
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

/// `--radius` against the radius in the file: another one is refused, the command as a whole too; without a recorded one it is taken.
#[test]
fn a_radius_that_contradicts_the_file_is_refused() {
    use super::cli::{run, worldtube_radius};
    let mut o = crate::run::output::RunOutput::new();
    o.declare("cce_worldtube", &["t"]);
    assert!(worldtube_radius(&o, "cce_worldtube", None).unwrap_err().contains("give --radius"));
    assert_eq!(worldtube_radius(&o, "cce_worldtube", Some(50.0)), Ok(50.0));
    o.set_attr("cce_worldtube.radius", "30");
    assert_eq!(worldtube_radius(&o, "cce_worldtube", None), Ok(30.0));
    assert_eq!(worldtube_radius(&o, "cce_worldtube", Some(30.0)), Ok(30.0));
    let path = std::env::temp_dir().join(format!("nr_cce_radius_{}.h5", std::process::id()));
    o.write(&path).unwrap();
    for series in [&[][..], &["--series", "cce_worldtube"]] {
        let args: Vec<String> = [path.to_str().unwrap(), "--radius", "50"].iter().chain(series).map(|s| s.to_string()).collect();
        let e = run(&args).unwrap_err().to_string();
        assert!(e.contains("--radius 50") && e.contains("recorded at r = 30"), "{e}");
    }
    std::fs::remove_file(&path).unwrap();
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
    // observers with names of their own, as a run with two worldtubes must give them
    let mut o = RunOutput::new();
    o.declare("waves", &["t", "x"]);
    o.declare("inner", &["t", "x"]);
    o.set_attr("inner.radius", "30");
    assert_eq!(pick_series(&o, None, None).unwrap(), "inner");
    o.declare("outer", &["t", "x"]);
    o.set_attr("outer.radius", "50");
    let e = pick_series(&o, None, None).unwrap_err();
    assert!(e.contains("inner (r = 30), outer (r = 50)") && !e.contains("waves"), "{e}");
    assert_eq!(pick_series(&o, None, Some(50.0)).unwrap(), "outer");
    assert_eq!(default_output("run.h5", "outer"), std::path::PathBuf::from("run_outer.h5"));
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
    // 21 Dec 2026: rotating Schwarzschild's |h| grows linearly, about 1.4e-7 per M at r = 3M and 4.7e-8 at 30M, to
    // 4.2e-5 and 1.4e-5 at u = 300 (odd m below 1e-9); the Teukolsky wave stays at 1.5e-8 after the pulse. Whether the
    // linear growth is the time step's truncation error accumulating is not yet checked (du 0.1 against 0.2).
    assert!(w1 < 1e-4 && w2 < 1e-4, "{w1:e} {w2:e}");
    assert!(w3.is_finite());
}

/// A static metric seen from coordinates rotating with angular velocity `omega` about the z axis through the origin
/// (x = R_z(Ωt) X), as `schwarzschild` does about its own centre.
pub(super) fn rotating_about_origin(base: Box<super::worldtube::AdmFn>, omega: f64) -> Box<super::worldtube::AdmFn> {
    Box::new(move |t, x| {
        let (c, s) = ((omega * t).cos(), (omega * t).sin());
        let xx = [c * x[0] + s * x[1], -s * x[0] + c * x[1], x[2]];
        let dxdt = [omega * (-s * x[0] + c * x[1]), omega * (-c * x[0] - s * x[1]), 0.0];
        let rot = [[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]];
        let (gam, alpha, beta) = base(t, xx);
        let gm = |i: usize, j: usize| gam[crate::spacetime::z4c::sym6(i, j)];
        let beta_low: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| gm(i, j) * beta[j]).sum());
        let mut g = [[0.0; 4]; 4];
        g[0][0] = -alpha * alpha + (0..3).map(|i| beta[i] * beta_low[i]).sum::<f64>();
        for i in 0..3 {
            g[0][i + 1] = beta_low[i];
            g[i + 1][0] = beta_low[i];
            for j in 0..3 {
                g[i + 1][j + 1] = gm(i, j);
            }
        }
        let mut lam = [[0.0; 4]; 4];
        lam[0][0] = 1.0;
        for i in 0..3 {
            lam[i + 1][0] = dxdt[i];
            for j in 0..3 {
                lam[i + 1][j + 1] = rot[i][j];
            }
        }
        let mut gp = [[0.0; 4]; 4];
        for m in 0..4 {
            for n in 0..4 {
                gp[m][n] = (0..4).map(|a| (0..4).map(|b| lam[a][m] * lam[b][n] * g[a][b]).sum::<f64>()).sum();
            }
        }
        adm_from_4metric(&gp)
    })
}

/// The CCE gate's defect (plan_cce_gate.md, section 9) on known data: a static Schwarzschild black hole off the
/// worldtube's centre, seen from coordinates rotating about that centre, so that the worldtube data are time
/// dependent and carry every l while the worldtube sphere does not move. With only H filtered (`filter_state` off, the
/// first version) J keeps its first hypersurface's modes above l_filter while everything else moves, and the evolution
/// runs away (not finite at u = 60.5 here); with the whole state filtered it stays finite to the end. The strain does
/// not stay at zero: an off-centre mass gives the inertial time a direction-dependent rate ∝ M d/R², independent of
/// resolution (|h| of order 4–7 here, with d = 2M at R = 10M), a separate open defect (plan_cce_gate.md section 9);
/// hence only finiteness and a loose bound are asserted. Also: the evolved J has no modes above l_filter.
#[test]
fn off_centre_schwarzschild_in_a_rotating_frame_stays_bounded() {
    fn p_lf(c: &Cce) -> usize {
        c.params.l_filter
    }
    let base = schwarzschild(1.0, 0.0);
    let shifted: Box<super::worldtube::AdmFn> = Box::new(move |t, x| base(t, [x[0] - 2.0, x[1], x[2]]));
    let src = AnalyticWorldtube { radius: 10.0, metric: rotating_about_origin(shifted, 0.05), t_range: (0.0, 125.0), fd: 0.01 };
    let largest = |filter_state: bool| {
        let mut p = CceParams::new(10, 8, 0.5, 0.0, 120.0);
        p.filter_state = filter_state;
        let mut cce = Cce::new(p, &src).unwrap();
        if filter_state {
            for _ in 0..3 {
                cce.step().unwrap();
            }
            let (g, na) = (&cce.grid, cce.grid.size());
            let top = cce.state.j.chunks(na).map(|sh| {
                let a = g.forward(2, sh);
                ((p_lf(&cce) + 1)..=g.l_max).flat_map(|l| (-(l as i64)..=l as i64).map(move |m| (l, m))).map(|(l, m)| a[mode_index(l, m)].abs()).fold(0.0, f64::max)
            }).fold(0.0, f64::max);
            assert!(top < 1e-14, "J has modes above l_filter: {top:e}");
        }
        let samples = match cce.run() {
            Ok(s) => s,
            Err(e) => return (f64::NAN, f64::INFINITY, e),
        };
        let m = scri_modes(&cce.grid, &samples, 0.5, 4, 8);
        let at = |u0: f64| m.u.iter().zip(&m.strain).filter(|(u, _)| (**u - u0).abs() < 5.0).map(|(_, v)| v.iter().map(|c| c.norm_sqr()).sum::<f64>().sqrt()).fold(0.0, f64::max);
        (at(30.0), at(110.0), String::new())
    };
    let (early, late, err) = largest(true);
    println!("off-centre Schwarzschild, rotating frame, whole state filtered: |h| {early:.2e} near u = 30, {late:.2e} near u = 110 {err}");
    let (early0, late0, err0) = largest(false);
    println!("  only H filtered (the first version): |h| {early0:.2e} near u = 30, {late0:.2e} near u = 110 {err0}");
    assert!(late.is_finite() && late < 20.0, "the evolution runs away: {early:e} → {late:e} {err}");
    assert!(!(late0 < 10.0 * late), "the first version's runaway is not reproduced: {late0:e} against {late:e}");
}

/// A static Schwarzschild black hole off the worldtube's centre (d = 0.5M, R = 10M): a stationary spacetime, so the
/// frame the characteristic evolution settles into must be stationary too. The first hypersurface's cut at I⁺ is
/// aberrated and supertranslated by the off-centre mass (∝ M d/R²); the l = 1 part of ů − û may grow linearly (a
/// constant boost, which ð² removes from h); h must settle to a constant as the gauge transient dies
/// (plan_cce_gate.md sections 10 and 12).
/// The l ≥ 2 part of ů is reported only; h is judged. Failed (3.5 % over [80, 100]) until the volume's angular
/// derivatives got the Jacobian from constant y to constant Bondi radius (21 Dec 2026); passes since (0.09 %).
#[test]
fn off_centre_schwarzschild_settles() {
    let base = schwarzschild(1.0, 0.0);
    let metric: Box<super::worldtube::AdmFn> = Box::new(move |t, x| base(t, [x[0] - 0.5, x[1], x[2]]));
    let src = AnalyticWorldtube { radius: 10.0, metric, t_range: (0.0, 105.0), fd: 0.01 };
    let mut cce = Cce::new(CceParams::new(10, 8, 0.5, 0.0, 100.0), &src).unwrap();
    let samples = cce.run().unwrap();
    let g = &cce.grid;
    let parts = |k: usize| {
        let s = &samples[k];
        let a = g.forward(0, &s.u_inertial.iter().map(|&v| C64::real(v - s.u)).collect::<Vec<_>>());
        let mut v = vec![C64::ZERO; a.len()];
        for l in 2..=g.l_max {
            for m in -(l as i64)..=l as i64 {
                v[mode_index(l, m)] = a[mode_index(l, m)];
            }
        }
        (s.u, v)
    };
    let at = |u: f64| samples.iter().position(|s| (s.u - u).abs() < 1e-9).unwrap();
    let change = |u0: f64, u1: f64| {
        let (a, b) = (parts(at(u0)).1, parts(at(u1)).1);
        a.iter().zip(&b).map(|(x, y)| (*x - *y).norm_sqr()).sum::<f64>().sqrt()
    };
    let (early, late) = (change(0.0, 20.0), change(80.0, 100.0));
    let m = scri_modes(g, &samples, 0.5, 4, 8);
    let hmax = |u0: f64| m.u.iter().zip(&m.strain).filter(|(u, _)| (**u - u0).abs() < 0.26).map(|(_, v)| v.iter().map(|c| c.norm_sqr()).sum::<f64>().sqrt()).fold(0.0, f64::max);
    let u_last = *m.u.last().unwrap();
    let (h80, h99) = (hmax(80.0), hmax(u_last));
    println!("off-centre Schwarzschild: l ≥ 2 part of ů − û changes by {early:.3e} over [0, 20], {late:.3e} over [80, 100]; |h| {h80:.4e} at u = 80, {h99:.4e} at u = 99");
    // 21 Dec 2026 (plan_cce_gate.md section 12): the l ≥ 2 part of ů − û is reported, not judged: in the boosted frame
    // of an off-centre mass it must grow linearly; only h has to settle.
    assert!((h99 - h80).abs() < 0.02 * h99, "h does not settle: {h80:e} → {h99:e}");
}

/// Diagnostic of the open defect (plan_cce_gate.md section 10): the off-centre static Schwarzschild to u = 300 at
/// R = 10 and 20, the change per 20 M of the l = 1 and l ≥ 2 parts of ů − û and max |h|. Ignored: prints only.
#[test]
#[ignore]
fn off_centre_schwarzschild_long() {
    for (off, rad) in [(0.5, 10.0), (0.5, 20.0)] {
    let base = schwarzschild(1.0, 0.0);
    let metric: Box<super::worldtube::AdmFn> = Box::new(move |t, x| base(t, [x[0] - off, x[1], x[2]]));
    let src = AnalyticWorldtube { radius: rad, metric, t_range: (0.0, 305.0), fd: 0.01 };
    let mut cce = Cce::new(CceParams::new(10, 8, 0.5, 0.0, 300.0), &src).unwrap();
    let samples = cce.run().unwrap();
    let g = &cce.grid;
    let part = |k: usize, lo: usize, hi: usize| {
        let s = &samples[k];
        let a = g.forward(0, &s.u_inertial.iter().map(|&v| C64::real(v - s.u)).collect::<Vec<_>>());
        let mut v = vec![C64::ZERO; a.len()];
        for l in lo..=hi { for m in -(l as i64)..=l as i64 { v[mode_index(l, m)] = a[mode_index(l, m)]; } }
        v
    };
    let m = scri_modes(g, &samples, 0.5, 4, 8);
    let mut line = format!("off {off} R {rad}:");
    for w in 0..15 {
        let (k0, k1) = (w * 40, (w + 1) * 40);
        let d = |lo, hi| part(k0, lo, hi).iter().zip(&part(k1, lo, hi)).map(|(x, y)| (*x - *y).norm_sqr()).sum::<f64>().sqrt();
        let u1 = samples[k1].u;
        let h = m.u.iter().zip(&m.strain).filter(|(u, _)| (**u - u1).abs() < 0.26).map(|(_, v)| v.iter().map(|c| c.norm_sqr()).sum::<f64>().sqrt()).fold(0.0, f64::max);
        line += &format!(" [{:.0},{u1:.0}] l1 {:.1e} l2+ {:.1e} h {h:.3e};", samples[k0].u, d(1, 1), d(2, g.l_max));
    }
    println!("{line}");
    }
}

/// Diagnosis (plan_cce_gate.md section 12): the late growth of h for the off-centre static Schwarzschild against the
/// number of radial points. Ignored: prints only.
#[test]
#[ignore]
fn off_centre_schwarzschild_radial_series() {
    for nr in [8usize, 12, 16, 20] {
        let base = schwarzschild(1.0, 0.0);
        let metric: Box<super::worldtube::AdmFn> = Box::new(move |t, x| base(t, [x[0] - 0.5, x[1], x[2]]));
        let src = AnalyticWorldtube { radius: 10.0, metric, t_range: (0.0, 210.0), fd: 0.01 };
        let mut cce = Cce::new(CceParams::new(10, nr, 0.5, 0.0, 205.0), &src).unwrap();
        let samples = cce.run().unwrap();
        let m = scri_modes(&cce.grid, &samples, 0.5, 4, 8);
        let h = |u0: f64| m.u.iter().zip(&m.strain).filter(|(u, _)| (**u - u0).abs() < 0.26).map(|(_, v)| v.iter().map(|c| c.norm_sqr()).sum::<f64>().sqrt()).fold(0.0, f64::max);
        println!("radial points {nr}: |h| 100: {:.5e}, 160: {:.5e}, 200: {:.5e}; growth over [160, 200] {:.4e}", h(100.0), h(160.0), h(200.0), h(200.0) - h(160.0));
    }
}

/// A static metric seen from coordinates displaced along x by a(t): x_static = x + a(t) e_x.
fn displaced_along_x(base: Box<super::worldtube::AdmFn>, a: impl Fn(f64) -> (f64, f64) + Send + Sync + 'static) -> Box<super::worldtube::AdmFn> {
    Box::new(move |t, x| {
        let (d, dd) = a(t);
        let (gam, alpha, beta) = base(t, [x[0] + d, x[1], x[2]]);
        let gm = |i: usize, j: usize| gam[crate::spacetime::z4c::sym6(i, j)];
        let beta_low: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| gm(i, j) * beta[j]).sum());
        let mut g = [[0.0; 4]; 4];
        g[0][0] = -alpha * alpha + (0..3).map(|i| beta[i] * beta_low[i]).sum::<f64>();
        for i in 0..3 {
            g[0][i + 1] = beta_low[i];
            g[i + 1][0] = beta_low[i];
            for j in 0..3 {
                g[i + 1][j + 1] = gm(i, j);
            }
        }
        // Λ^α_μ = ∂X^α/∂x^μ: X^0 = t, X^1 = x + a(t)
        let mut lam = [[0.0; 4]; 4];
        for i in 0..4 {
            lam[i][i] = 1.0;
        }
        lam[1][0] = dd;
        let mut gp = [[0.0; 4]; 4];
        for m in 0..4 {
            for n in 0..4 {
                gp[m][n] = (0..4).map(|a| (0..4).map(|b| lam[a][m] * lam[b][n] * g[a][b]).sum::<f64>()).sum();
            }
        }
        adm_from_4metric(&gp)
    })
}

/// SpECTRE's `BouncingBlackHole` analytic worldtube (Schwarzschild in Kerr–Schild coordinates oscillating along x,
/// x_KS = x + A sin⁴(2πt/P); A = 2, R = 20, M = 1, P = 40): a pure coordinate effect, so no news; and at the end of every
/// period, where the coordinates are back at rest, the frame and so h must be the same (plan_cce_gate.md section 12;
/// pass mark fixed before the first run).
#[test]
fn bouncing_black_hole_radiates_no_news() {
    let (amp, w) = (2.0, 2.0 * std::f64::consts::PI / 40.0);
    let metric = displaced_along_x(schwarzschild(1.0, 0.0), move |t| (amp * (w * t).sin().powi(4), 4.0 * amp * w * (w * t).cos() * (w * t).sin().powi(3)));
    let src = AnalyticWorldtube { radius: 20.0, metric, t_range: (0.0, 125.0), fd: 0.005 };
    let mut cce = Cce::new(CceParams::new(12, 12, 0.2, 0.0, 120.0), &src).unwrap();
    let samples = cce.run().unwrap();
    let m = scri_modes(&cce.grid, &samples, 0.2, 4, 8);
    let nmax = m.news.iter().flat_map(|v| v.iter().map(|c| c.abs())).fold(0.0, f64::max);
    let h = |u0: f64| {
        let i = m.u.iter().position(|u| *u >= u0 - 1e-9).unwrap_or(m.u.len() - 1);
        (m.u[i], m.strain[i].iter().map(|c| c.norm_sqr()).sum::<f64>().sqrt())
    };
    let (h0, h40, h80, h120) = (h(0.0), h(40.0), h(80.0), h(*m.u.last().unwrap()));
    println!("bouncing black hole: max |N| {nmax:.3e}; |h| at u = {:.1}: {:.4e}, {:.1}: {:.4e}, {:.1}: {:.4e}, {:.1}: {:.4e}", h0.0, h0.1, h40.0, h40.1, h80.0, h80.1, h120.0, h120.1);
    assert!(nmax < 1e-5, "news {nmax:e}");
    assert!((h120.1 - h40.1).abs() < 1e-4 && (h120.1 - h80.1).abs() < 1e-4, "h differs between period ends: {h40:?} {h80:?} {h120:?}");
}

#[test]
#[ignore]
fn scratch_bounce_variants() {
    for (name, mass, amp, rad) in [("flat, A 2", 0.0, 2.0, 20.0), ("M 1, A 0.5", 1.0, 0.5, 20.0), ("M 1, A 2, R 40", 1.0, 2.0, 40.0), ("M 0.5, A 2", 0.5, 2.0, 20.0)] {
        let w = 2.0 * std::f64::consts::PI / 40.0;
        let base: Box<super::worldtube::AdmFn> = if mass > 0.0 { schwarzschild(mass, 0.0) } else { Box::new(|_t, _x| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], 1.0, [0.0; 3])) };
        let metric = displaced_along_x(base, move |t| (amp * (w * t).sin().powi(4), 4.0 * amp * w * (w * t).cos() * (w * t).sin().powi(3)));
        let src = AnalyticWorldtube { radius: rad, metric, t_range: (0.0, 45.0), fd: 0.005 };
        let mut cce = Cce::new(CceParams::new(12, 12, 0.2, 0.0, 40.0), &src).unwrap();
        let samples = cce.run().unwrap();
        let m = scri_modes(&cce.grid, &samples, 0.2, 4, 8);
        let modes = super::evolve::mode_list(4);
        let (mut best, mut at, mut lm) = (0.0, 0.0, (0, 0));
        for (u, v) in m.u.iter().zip(&m.news) {
            for (k, c) in v.iter().enumerate() {
                if c.abs() > best { best = c.abs(); at = *u; lm = modes[k]; }
            }
        }
        println!("{name}: max |N| {best:.3e} at u = {at:.1} in {lm:?}");
    }
}

/// `roemer cce` uses the recorded modes up to l_filter by default (plan_cce_gate.md section 13): the default output
/// equals the one with `--l-record` at l_filter.
#[test]
fn roemer_cce_uses_the_record_up_to_the_filter() {
    let dir = std::env::temp_dir().join(format!("nr_cce_lrec_{}", std::process::id()));
    let input = teukolsky_record(1e-4, &dir);
    let run = |extra: &[&str], out: &str| {
        let mut args: Vec<String> = [input.to_str().unwrap(), "--l-max", "8", "--radial", "8", "--dt", "0.1", "--l-out", "4", "--t-end", "2"]
            .iter()
            .map(|s| s.to_string())
            .collect();
        args.extend(extra.iter().map(|s| s.to_string()));
        args.extend(["--out".to_string(), dir.join(out).to_str().unwrap().to_string()]);
        super::cli::run(&args).unwrap();
        crate::run::output::RunOutput::read(&dir.join(out)).unwrap()
    };
    let (a, b) = (run(&[], "a.h5"), run(&["--l-record", "6"], "b.h5"));
    let (sa, sb) = (a.series("strain").unwrap(), b.series("strain").unwrap());
    assert!(sa.rows.iter().zip(&sb.rows).all(|(x, y)| x.iter().zip(y).all(|(p, q)| p.to_bits() == q.to_bits())));
    let _ = std::fs::remove_dir_all(&dir);
}

/// Diagnostic (plan_memory.md step 1, candidate A): Kerr in Kerr–Schild coordinates, M = 1, R = 20, a = 0 and 0.7:
/// max |N| over u ≥ 20, the change of h20, h40, h60 over [40, 100], and N against dh/du in those modes. Prints only.
#[test]
#[ignore]
fn kerr_diagnostic() {
    let a_list: Vec<f64> = std::env::var("KERR_A").ok().map(|v| v.split(',').map(|x| x.parse().unwrap()).collect()).unwrap_or(vec![0.0, 0.7]);
    let rad: f64 = std::env::var("KERR_R").ok().and_then(|v| v.parse().ok()).unwrap_or(20.0);
    let (lmax, nr, dt, tend): (usize, usize, f64, f64) = (12, 12, 0.2, std::env::var("KERR_T").ok().and_then(|v| v.parse().ok()).unwrap_or(100.0));
    for a in a_list {
        let src = AnalyticWorldtube { radius: rad, metric: kerr(1.0, a), t_range: (0.0, tend + 5.0), fd: 0.01 };
        let mut cce = Cce::new(CceParams::new(lmax, nr, dt, 0.0, tend), &src).unwrap();
        let samples = cce.run().unwrap();
        let m = scri_modes(&cce.grid, &samples, dt, 6, 8);
        let modes = super::evolve::mode_list(6);
        let k = |l: usize, mm: i64| modes.iter().position(|&x| x == (l, mm)).unwrap();
        let nmax = m.u.iter().zip(&m.news).filter(|(u, _)| **u >= 20.0).flat_map(|(_, v)| v.iter().map(|c| c.abs())).fold(0.0, f64::max);
        let at = |u0: f64| m.u.iter().position(|u| *u >= u0 - 1e-9).unwrap_or(m.u.len() - 1);
        let (i0, i1) = (at(40.0), m.u.len() - 1);
        print!("Kerr a = {a}, R = {rad}: max |N| (u ≥ 20) {nmax:.3e}; u {:.1} … {:.1}:", m.u[i0], m.u[i1]);
        for l in [2usize, 4, 6] {
            let kk = k(l, 0);
            let dh = m.strain[i1][kk] - m.strain[i0][kk];
            let int_n: C64 = (i0..i1).map(|i| (m.news[i][kk] + m.news[i + 1][kk]) * (0.5 * (m.u[i + 1] - m.u[i]))).fold(C64::ZERO, |s, x| s + x);
            print!("  Δh{l}0 {:+.3e}, ∫N {:+.3e};", dh.re, int_n.re);
        }
        println!();
        let k20 = k(2, 0);
        let prof: Vec<String> = m.u.iter().zip(&m.news).zip(&m.strain).enumerate().filter(|(i, _)| i % 100 == 0).map(|(_, ((u, n), h))| format!("{u:.0}: N {:+.2e} h {:+.3e}", n[k20].re, h[k20].re)).collect();
        println!("  (2,0): {}", prof.join(" | "));
    }
}

/// The angular derivatives at constant Bondi radius ([`super::evolve::BondiEths`]) on a known answer: F = r⁻ⁿ g(x̂)
/// with r = 2R/(1 − y) and an angle-dependent worldtube radius R(x̂), so that at constant r every ð acts on g alone:
/// ð…F = r⁻ⁿ ð…g, for spin 0 and spin 2 and every first and second derivative the hypersurface equations use (ðð
/// of spin 2 is never taken). Before
/// 21 Dec 2026 the (1 − y)² term of the second derivatives had the wrong sign (plan_memory.md step 1): off by
/// 2 (1 − y)² (ðR/R)² ∂²_y F, about 4 (ðR/R)² of F.
#[test]
fn angular_derivatives_at_constant_bondi_radius() {
    use super::radial::Radial;
    let grid = Grid::new(16);
    let rad = Radial::new(10, 35.0, 64);
    let na = grid.size();
    // R(θ, φ) = 10 (1 + 0.05 cos θ + 0.03 sin²θ cos 2φ + 0.02 sin θ sin φ)
    let r_b: Vec<C64> = grid.theta.iter().zip(&grid.phi).map(|(t, p)| C64::real(10.0 * (1.0 + 0.05 * t.cos() + 0.03 * t.sin().powi(2) * (2.0 * p).cos() + 0.02 * t.sin() * p.sin()))).collect();
    let ratio = |v: Vec<C64>| -> Vec<C64> { v.iter().zip(&r_b).map(|(e, r)| *e / *r).collect() };
    let (eth_r, eth_eth_r, eth_ethbar_r) = (ratio(grid.eth(0, &r_b)), ratio(grid.eths(0, &[1, 1], &r_b)), ratio(grid.eths(0, &[-1, 1], &r_b)));
    let jac = super::evolve::BondiEths { grid: &grid, rad: &rad, eth_r: &eth_r, eth_eth_r: &eth_eth_r, eth_ethbar_r: &eth_ethbar_r };
    let mut worst = 0.0f64;
    for (s, power) in [(0i64, 2i32), (0, 3), (2, 2), (2, 3)] {
        // g: a few modes of spin s
        let mut a = vec![C64::ZERO; grid.n_modes()];
        a[mode_index(2, 0)] = C64::real(1.0);
        a[mode_index(3, 1)] = C64::new(0.3, -0.2);
        a[mode_index(4, -2)] = C64::new(-0.1, 0.25);
        if s == 0 {
            a[mode_index(0, 0)] = C64::real(2.0);
        }
        let g = grid.inverse(s, &a);
        let rinv = |i: usize, p: usize| ((1.0 - rad.y[i]) / (2.0 * r_b[p].re)).powi(power);
        let f: Vec<C64> = (0..rad.n * na).map(|k| g[k % na] * rinv(k / na, k % na)).collect();
        let all: &[&[i8]] = if s == 0 { &[&[1], &[-1], &[1, 1], &[-1, -1], &[-1, 1]] } else { &[&[1], &[-1], &[-1, -1], &[-1, 1]] };
        for &ops in all {
            let got = jac.eths(s, ops, &f);
            let dg = grid.eths(s, ops, &g);
            let (mut err, mut scale) = (0.0f64, 0.0f64);
            for k in 0..rad.n * na {
                let exact = dg[k % na] * rinv(k / na, k % na);
                err = err.max((got[k] - exact).abs());
                scale = scale.max(exact.abs());
            }
            println!("spin {s}, r^-{power}, ops {ops:?}: max error {:.2e} of {:.2e}", err, scale);
            worst = worst.max(err / scale);
        }
    }
    assert!(worst < 1e-9, "derivatives at constant Bondi radius: relative error {worst:e}");
}

/// Diagnostic (plan_memory.md step 1): Kerr a = 0.7, R = 20 to u = 120, Δh − ∫N du over [40, 120] in (2,0), (4,0),
/// (6,0) for variants of the evolution (KERR_VARIANT = base, nofilter, lfilter_max, dt01, nphi_odd). Prints only.
#[test]
#[ignore]
fn kerr_scri_consistency() {
    let variants: Vec<String> = std::env::var("KERR_VARIANT").unwrap_or("base".into()).split(',').map(String::from).collect();
    for v in variants {
        let src = AnalyticWorldtube { radius: 20.0, metric: kerr(1.0, 0.7), t_range: (0.0, 125.0), fd: 0.01 };
        let mut p = CceParams::new(12, 12, 0.2, 0.0, 120.0);
        match v.as_str() {
            "nofilter" => p.filter_state = false,
            "lfilter_max" => p.l_filter = 12,
            "dt01" => p.dt = 0.1,
            "nphi_odd" => p.n_phi = 25,
            _ => {}
        }
        let dt = p.dt;
        let mut cce = Cce::new(p, &src).unwrap();
        let samples = cce.run().unwrap();
        let m = scri_modes(&cce.grid, &samples, dt, 6, 8);
        let modes = super::evolve::mode_list(6);
        let at = |u0: f64| m.u.iter().position(|u| *u >= u0 - 1e-9).unwrap_or(m.u.len() - 1);
        let (i0, i1) = (at(40.0), m.u.len() - 1);
        print!("{v}: u {:.1} … {:.1}:", m.u[i0], m.u[i1]);
        for l in [2usize, 4, 6] {
            let kk = modes.iter().position(|&x| x == (l, 0)).unwrap();
            let dh = m.strain[i1][kk] - m.strain[i0][kk];
            let int_n: C64 = (i0..i1).map(|i| (m.news[i][kk] + m.news[i + 1][kk]) * (0.5 * (m.u[i + 1] - m.u[i]))).fold(C64::ZERO, |s, x| s + x);
            print!("  ({l},0) Δh {:+.3e} ∫N {:+.3e};", dh.re, int_n.re);
        }
        // the l = 6 part of ů − û at the end
        let g = &cce.grid;
        let s = samples.last().unwrap();
        let a = g.forward(0, &s.u_inertial.iter().map(|&x| C64::real(x - s.u)).collect::<Vec<_>>());
        println!("  ů − û at the end: l=2 {:+.3e}, l=4 {:+.3e}, l=6 {:+.3e}", a[mode_index(2, 0)].re, a[mode_index(4, 0)].re, a[mode_index(6, 0)].re);
    }
}

/// Diagnostic (plan_memory.md step 1): the binary's stage 0 record at r = 30 (BINARY_RECORD, default
/// /home/ncn/fr_xfer/ccegate/binary_r1_cce.h5) evolved to BINARY_T (default 150); at each point of null infinity the
/// news against ∂_ů h from the samples (4th-order differences in û divided by ∂_û ů), the same with the news' angular
/// term swapped between e^{−2β} ð̄ð̄ e^{2β} (the code's since 21 Dec 2026) and 2 ð̄ð̄β + 4 (ð̄β)², and the part of
/// J⁽¹⁾ = conj(h) − ð̄ð̄ů; the mismatches' (2,0), (4,0), (6,0), (2,2) modes averaged over windows. Prints only.
#[test]
#[ignore]
fn binary_scri_consistency() {
    let path = std::env::var("BINARY_RECORD").unwrap_or("/home/ncn/fr_xfer/ccegate/binary_r1_cce.h5".into());
    let t_end: f64 = std::env::var("BINARY_T").ok().and_then(|v| v.parse().ok()).unwrap_or(150.0);
    let series = std::env::var("BINARY_SERIES").unwrap_or("cce_worldtube_6".into());
    let o = crate::run::output::RunOutput::read(std::path::Path::new(&path)).unwrap();
    let radius: f64 = o.attr(&format!("{series}.radius")).unwrap().parse().unwrap();
    let mut wt = super::worldtube::ModalWorldtube::from_series(o.series(&series).unwrap(), radius).unwrap();
    let mut p = CceParams::new(16, 12, 0.2, 0.0, t_end);
    if std::env::var("BINARY_NOFILTER").is_ok() {
        p.filter_state = false;
    }
    wt.truncate(p.l_filter);
    let clock = std::time::Instant::now();
    let mut cce = Cce::new(p, &wt).unwrap();
    let samples = cce.run().unwrap();
    println!("r = {radius}: {} samples in {:.0} s", samples.len(), clock.elapsed().as_secs_f64());
    let g = &cce.grid;
    let na = g.size();
    let du = 0.2;
    let modes = [(2usize, 0i64), (4, 0), (6, 0), (2, 2)];
    let windows = [(40.0, 80.0), (80.0, 120.0), (120.0, t_end - 2.0), (80.0, 150.0)];
    let mut acc = vec![[[C64::ZERO; 4]; 3]; windows.len()];
    let mut cnt = vec![0usize; windows.len()];
    for i in 2..samples.len().saturating_sub(3) {
        let s = &samples[i];
        let dh: Vec<C64> = (0..na).map(|q| (samples[i - 2].strain[q] - samples[i - 1].strain[q] * 8.0 + samples[i + 1].strain[q] * 8.0 - samples[i + 2].strain[q]) / (12.0 * du)).collect();
        let beta: Vec<C64> = s.du_inertial.iter().map(|e| C64::real(0.5 * e.ln())).collect();
        let eb = g.eths(0, &[1], &beta);
        let eeb = g.eths(0, &[1, 1], &beta);
        let e2b: Vec<C64> = s.du_inertial.iter().map(|&e| C64::real(e)).collect();
        let ee2b = g.eths(0, &[1, 1], &e2b);
        let m1: Vec<C64> = (0..na).map(|q| s.news[q] - dh[q] / s.du_inertial[q]).collect();
        // the split: J⁽¹⁾ = conj(h) − ððů at the samples; its part of the mismatch, N − conj(ðð-part) − e^{−2β} ∂_û conj(J⁽¹⁾)
        let j1 = |k: usize| -> Vec<C64> {
            let ee = g.eths(0, &[1, 1], &samples[k].u_inertial.iter().map(|&v| C64::real(v)).collect::<Vec<_>>());
            (0..na).map(|q| samples[k].strain[q].conj() - ee[q]).collect()
        };
        let (jm2, jm1, jp1, jp2) = (j1(i - 2), j1(i - 1), j1(i + 1), j1(i + 2));
        let mj: Vec<C64> = (0..na)
            .map(|q| s.news[q] - (ee2b[q] / e2b[q]).conj() - ((jm2[q] - jm1[q] * 8.0 + jp1[q] * 8.0 - jp2[q]) / (12.0 * du)).conj() / s.du_inertial[q])
            .collect();
        let aj = g.forward(-2, &mj);
        let m2: Vec<C64> = (0..na).map(|q| m1[q] + (eeb[q] * 2.0 + eb[q] * eb[q] * 4.0).conj() - (ee2b[q] / e2b[q]).conj()).collect();
        let (a1, a2) = (g.forward(-2, &m1), g.forward(-2, &m2));
        for (w, &(lo, hi)) in windows.iter().enumerate() {
            if s.u >= lo && s.u < hi {
                for (k, &(l, m)) in modes.iter().enumerate() {
                    acc[w][0][k] += a1[mode_index(l, m)];
                    acc[w][1][k] += a2[mode_index(l, m)];
                    acc[w][2][k] += aj[mode_index(l, m)];
                }
                cnt[w] += 1;
            }
        }
    }
    for (w, &(lo, hi)) in windows.iter().enumerate() {
        let n = cnt[w].max(1) as f64;
        let f = |v: &[C64; 4]| v.iter().zip(&modes).map(|(c, (l, m))| format!("({l},{m}) {:+.2e}{:+.2e}i", c.re / n, c.im / n)).collect::<Vec<_>>().join(", ");
        println!("û in [{lo}, {hi}): N − ∂_ů h: {}\n                  with 2ððβ + 4(ðβ)²: {}\n                  J⁽¹⁾ part: {}", f(&acc[w][0]), f(&acc[w][1]), f(&acc[w][2]));
    }
}

/// The evolution ends at `t_end` exactly with no last step of rounding size (plan_memory.md step 1): accumulating
/// du = 0.1 for 930 steps falls 1e-12 short of 93, which before 21 Dec 2026 gave a 931st step of that size and two
/// samples at almost the same time, spoiling the output's interpolation at its end (as in the gate's extractions to
/// u = 250 and 320.2 with du = 0.2).
#[test]
fn the_last_step_ends_at_t_end() {
    for (dt, t_end) in [(0.1, 93.0), (0.2, 250.0), (0.2, 320.2), (0.2, 120.0)] {
        let (mut t, mut n) = (0.0f64, 0usize);
        while t < t_end - 1e-6 * dt {
            let d = super::evolve::step_size(t, t_end, dt);
            t = if d == t_end - t { t_end } else { t + d };
            n += 1;
        }
        assert_eq!((n, t), ((t_end / dt).round() as usize, t_end), "du = {dt} to {t_end}");
    }
    let src = AnalyticWorldtube { radius: 10.0, metric: schwarzschild(1.0, 0.0), t_range: (0.0, 94.0), fd: 0.01 };
    let mut cce = Cce::new(CceParams::new(4, 4, 0.1, 0.0, 93.0), &src).unwrap();
    let samples = cce.run().unwrap();
    let gap = samples.windows(2).map(|w| w[1].u - w[0].u).fold(f64::MAX, f64::min);
    assert_eq!(samples.len(), 931, "930 steps and the final sample");
    assert!(gap > 0.099 && cce.time() == 93.0, "smallest step {gap:e}, end {}", cce.time());
}

/// The energy-flux memory on a known answer: a constant news N = c ₋₂Y₂₂ has |N|² = |c|² (5/64π)(1 + cos θ)⁴, whose
/// projections onto Y₂₀ and Y₄₀ are |c|² (4/7)√(5/16π) and |c|²/(84√π); so J_E,₂₀ = |c|² (4/7)√(5/16π) u/√24 and
/// J_E,₄₀ = |c|² u/(84√π √360), and every m ≠ 0 mode vanishes.
#[test]
fn energy_flux_memory_of_a_single_mode() {
    use super::memory::energy_flux_memory;
    let c = C64::new(0.3, -0.4);
    let modes = super::evolve::mode_list(4);
    let u: Vec<f64> = (0..11).map(|i| i as f64 * 0.5).collect();
    let news: Vec<Vec<C64>> = u.iter().map(|_| modes.iter().map(|&lm| if lm == (2, 2) { c } else { C64::ZERO }).collect()).collect();
    let je = energy_flux_memory(&u, &news, 4, 4);
    let pi = std::f64::consts::PI;
    let (k20, k40) = (modes.iter().position(|&x| x == (2, 0)).unwrap(), modes.iter().position(|&x| x == (4, 0)).unwrap());
    let last = je.last().unwrap();
    let e20 = c.norm_sqr() * 4.0 / 7.0 * (5.0 / (16.0 * pi)).sqrt() * 5.0 / 24f64.sqrt();
    let e40 = c.norm_sqr() / (84.0 * pi.sqrt()) * 5.0 / 360f64.sqrt();
    assert!((last[k20] - C64::real(e20)).abs() < 1e-14 && (last[k40] - C64::real(e40)).abs() < 1e-14, "{:?} {e20} {:?} {e40}", last[k20], last[k40]);
    for (k, &(_, m)) in modes.iter().enumerate() {
        if m != 0 {
            assert!(last[k].abs() < 1e-15, "mode {:?}: {:?}", modes[k], last[k]);
        }
    }
}

/// The balance-law report reproduces the reference's numbers (plan_memory.md step 2) on an excerpt of
/// SXS:BBH_ExtCCE:0001 (Lev5, R0292; even m, l ≤ 8, every 0.5 M; `solver/tests/fixtures/
/// sxs_extcce0001_memory_excerpt.csv`): about the (2,2) strain peak ΔJ_E,₂₀ = 0.06234 and the residual
/// (Δh₂₀ − ΔJ_E,₂₀)/ΔJ_E,₂₀ = −1.1 % (the numbers computed from the full reference on its own 0.05 M grid with means of the
/// samples); with this report's window means of the interpolant 0.062405 and −1.116 %. About the news peak, the window of
/// the memory marks: 0.062008 and −1.21 %; there h and ∫N agree to 1e-4 (the reference's h and N are consistent).
#[test]
fn balance_report_reproduces_the_reference() {
    use super::memory::*;
    let text = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/sxs_extcce0001_memory_excerpt.csv")).unwrap();
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    let header: Vec<&str> = lines.next().unwrap().split(',').collect();
    let rows: Vec<Vec<f64>> = lines.map(|l| l.split(',').map(|x| x.parse().unwrap()).collect()).collect();
    let col = |name: &str| header.iter().position(|h| *h == name).unwrap_or_else(|| panic!("column {name}"));
    let modes = super::evolve::mode_list(8);
    let u: Vec<f64> = rows.iter().map(|r| r[0]).collect();
    let news: Vec<Vec<C64>> = rows
        .iter()
        .map(|r| modes.iter().map(|&(l, m)| if m % 2 == 0 { C64::new(r[col(&format!("N_l{l}m{m}_re"))], r[col(&format!("N_l{l}m{m}_im"))]) } else { C64::ZERO }).collect())
        .collect();
    let je = energy_flux_memory(&u, &news, 8, 2);
    let k20 = modes.iter().position(|&x| x == (2, 0)).unwrap();
    let k22 = modes.iter().position(|&x| x == (2, 2)).unwrap();
    let je20: Vec<f64> = je.iter().map(|v| v[k20].re).collect();
    let h20: Vec<f64> = rows.iter().map(|r| r[col("h20_re")]).collect();
    let n20: Vec<f64> = news.iter().map(|v| v[k20].re).collect();
    let h22: Vec<C64> = rows.iter().map(|r| C64::new(r[col("h22_re")], r[col("h22_im")])).collect();
    let n22: Vec<C64> = news.iter().map(|v| v[k22]).collect();
    let at_strain = balance_report_at(&u, &h20, &n20, &je20, peak_time(&u, &h22, 4.0), 1.0).unwrap();
    let at_news = balance_report(&u, &h20, &n20, &je20, &n22, 1.0).unwrap();
    for (name, r) in [("strain peak", at_strain), ("news peak", at_news)] {
        println!("about the {name} ({:+.3} M): Δh20 {:.6}, Δ∫N20 {:.6}, ΔJ_E,20 {:.6}; h against N {:+.3e}, balance residual {:+.4} %", r.peak, r.dh20, r.d_int_news20, r.d_je20, r.strain_against_news(), 100.0 * r.balance_residual());
    }
    assert!((at_strain.d_je20 / 0.06234 - 1.0).abs() < 2e-3 && (at_strain.d_je20 / 0.062405 - 1.0).abs() < 2e-4, "ΔJ_E,20 {}", at_strain.d_je20);
    assert!((at_strain.balance_residual() + 0.0112).abs() < 5e-4, "residual {}", at_strain.balance_residual());
    assert!((at_news.d_je20 / 0.062008 - 1.0).abs() < 2e-4 && (at_news.balance_residual() + 0.0121).abs() < 5e-4, "{at_news:?}");
    assert!(at_news.strain_against_news().abs() < 1e-4, "{at_news:?}");
}

/// `roemer cce` writes the energy-flux memory (series `memory`, the columns of `strain`), and `roemer cce memory` on its
/// output computes the same series again from the news.
#[test]
fn roemer_cce_writes_the_memory() {
    let dir = std::env::temp_dir().join(format!("nr_cce_mem_{}", std::process::id()));
    let input = teukolsky_record(1e-3, &dir);
    let out = dir.join("out.h5");
    let args: Vec<String> = [input.to_str().unwrap(), "--l-max", "8", "--radial", "8", "--dt", "0.1", "--l-out", "4", "--t-end", "2", "--out", out.to_str().unwrap()].iter().map(|s| s.to_string()).collect();
    super::cli::run(&args).unwrap();
    let a = crate::run::output::RunOutput::read(&out).unwrap();
    let (mem, strain) = (a.series("memory").unwrap(), a.series("strain").unwrap());
    assert_eq!((&mem.columns, mem.rows.len()), (&strain.columns, strain.rows.len()));
    let again = dir.join("again.h5");
    super::cli::run(&["memory".to_string(), out.to_str().unwrap().to_string(), "--out".to_string(), again.to_str().unwrap().to_string()]).unwrap();
    let b = crate::run::output::RunOutput::read(&again).unwrap();
    let m2 = b.series("memory").unwrap();
    assert!(mem.rows.iter().zip(&m2.rows).all(|(x, y)| x.iter().zip(y).all(|(p, q)| p.to_bits() == q.to_bits())));
    // the Teukolsky wave's (2,0) news gives J_E,20 < 0 (|₋₂Y₂₀|² ∝ sin⁴θ projects negatively onto Y₂₀)
    let k = mem.columns.iter().position(|c| c == "l2m0_re").unwrap();
    assert!(mem.rows.last().unwrap()[k] < 0.0 && mem.rows[0][k] == 0.0, "J_E,20 {} … {}", mem.rows[0][k], mem.rows.last().unwrap()[k]);
    let _ = std::fs::remove_dir_all(&dir);
}

/// The largest mode (2 ≤ l ≤ 6) over the interior samples of N − ∂_ů h at the points of null infinity, from the raw
/// samples (4th-order differences in û divided by ∂_û ů), and the largest mode of N, for scale.
fn strain_news_mismatch(grid: &Grid, samples: &[super::evolve::ScriSample], du: f64, skip: usize) -> (f64, f64) {
    let na = grid.size();
    let (mut worst, mut scale) = (0.0f64, 0.0f64);
    for i in (2 + skip)..samples.len().saturating_sub(3) {
        let s = &samples[i];
        let m: Vec<C64> = (0..na)
            .map(|q| s.news[q] - (samples[i - 2].strain[q] - samples[i - 1].strain[q] * 8.0 + samples[i + 1].strain[q] * 8.0 - samples[i + 2].strain[q]) / (12.0 * du * s.du_inertial[q]))
            .collect();
        let (a, n) = (grid.forward(-2, &m), grid.forward(-2, &s.news));
        for l in 2..=6usize {
            for mm in -(l as i64)..=(l as i64) {
                worst = worst.max(a[mode_index(l, mm)].abs());
                scale = scale.max(n[mode_index(l, mm)].abs());
            }
        }
    }
    (worst, scale)
}

/// Strain and news consistent at null infinity: N = ∂_ů h at every point, sample by sample (plan_memory.md step 1), on
/// the data that exercise every part of the evolution, a static black hole off the worldtube's centre seen from rotating
/// coordinates (every l in the worldtube data, a moving angular frame, filtering active). Before 21 Dec 2026 the angular
/// coordinates and the inertial time were filtered every step while the news assumed them unfiltered, and the news'
/// angular term 2ð̄ð̄β + 4(ð̄β)² differed from the ∂_ů of the strain's ð̄ð̄ů by the aliasing of the product rule: the
/// binary's h₂₀ and ∫N₂₀ du drifted apart by 10 % of the memory at r = 30.
#[test]
fn strain_and_news_are_consistent() {
    let base = schwarzschild(1.0, 0.0);
    let shifted: Box<super::worldtube::AdmFn> = Box::new(move |t, x| base(t, [x[0] - 2.0, x[1], x[2]]));
    let src = AnalyticWorldtube { radius: 10.0, metric: rotating_about_origin(shifted, 0.05), t_range: (0.0, 45.0), fd: 0.01 };
    let mut cce = Cce::new(CceParams::new(10, 8, 0.25, 0.0, 40.0), &src).unwrap();
    let samples = cce.run().unwrap();
    let (worst, scale) = strain_news_mismatch(&cce.grid, &samples, 0.25, 8);
    println!("off-centre Schwarzschild, rotating frame: max |N − ∂_ů h| over l ≤ 6 {worst:.3e} (max |N| {scale:.3e})");
    assert!(worst < 1e-6 * scale.max(1e-3), "N − ∂_ů h {worst:e} against |N| {scale:e}");
}

/// A metric seen from coordinates deformed radially by an angle pattern that changes slowly in time:
/// X = x (1 + ε(t) F(x/|x|)), F = `c4` K₄ + `c2` (z²/r² − 1/3), with K₄ = (x⁴ + y⁴ + z⁴)/r⁴ − 3/5 the cubic harmonic of
/// l = 4 (m = 0 and ±4 in the ratio √(5/14)); `eps(t)` = (ε, dε/dt). A pure coordinate effect: no news, h constant.
fn deformed_radially(base: Box<super::worldtube::AdmFn>, c4: f64, c2: f64, eps: impl Fn(f64) -> (f64, f64) + Send + Sync + 'static) -> Box<super::worldtube::AdmFn> {
    Box::new(move |t, x| {
        let (e, de) = eps(t);
        let r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
        let q4 = x[0].powi(4) + x[1].powi(4) + x[2].powi(4);
        let f = c4 * (q4 / (r2 * r2) - 0.6) + c2 * (x[2] * x[2] / r2 - 1.0 / 3.0);
        let df: [f64; 3] = std::array::from_fn(|j| {
            c4 * (4.0 * x[j].powi(3) / (r2 * r2) - 4.0 * q4 * x[j] / (r2 * r2 * r2)) + c2 * (if j == 2 { 2.0 * x[2] / r2 } else { 0.0 } - 2.0 * x[2] * x[2] * x[j] / (r2 * r2))
        });
        let xx: [f64; 3] = std::array::from_fn(|i| x[i] * (1.0 + e * f));
        let (gam, alpha, beta) = base(t, xx);
        let gm = |i: usize, j: usize| gam[crate::spacetime::z4c::sym6(i, j)];
        let beta_low: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| gm(i, j) * beta[j]).sum());
        let mut g = [[0.0; 4]; 4];
        g[0][0] = -alpha * alpha + (0..3).map(|i| beta[i] * beta_low[i]).sum::<f64>();
        for i in 0..3 {
            g[0][i + 1] = beta_low[i];
            g[i + 1][0] = beta_low[i];
            for j in 0..3 {
                g[i + 1][j + 1] = gm(i, j);
            }
        }
        // Λ^α_μ = ∂X^α/∂x^μ
        let mut lam = [[0.0; 4]; 4];
        lam[0][0] = 1.0;
        for i in 0..3 {
            lam[i + 1][0] = x[i] * de * f;
            for j in 0..3 {
                lam[i + 1][j + 1] = if i == j { 1.0 + e * f } else { 0.0 } + x[i] * e * df[j];
            }
        }
        let mut gp = [[0.0; 4]; 4];
        for m in 0..4 {
            for n in 0..4 {
                gp[m][n] = (0..4).map(|a| (0..4).map(|b| lam[a][m] * lam[b][n] * g[a][b]).sum::<f64>()).sum();
            }
        }
        adm_from_4metric(&gp)
    })
}

/// A pure coordinate effect with the shape of a non-round, slowly changing worldtube (plan_memory.md, 0.13, test G):
/// Schwarzschild (M = 1, R = 20) seen from coordinates deformed radially by ε(t) (K₄ + z²/r² − 1/3), ε rising from 0
/// to 0.02 over 120 M; no news and a constant h. At `roemer cce`'s default resolution, to u = 70, judged on the output's
/// modes (l ≤ 8): the news below 1e-6 and h's (2,0), (4,0), (6,0) changes below 1e-6. Before 0.13 (l_max 16) the
/// evolution grew spurious news from the filter's edge, l ≤ 8 news 8.3e-6 and h60 2.8e-5 by u = 70; at l_max 20,
/// 3.9e-8 and 1.3e-7 (the default since 0.13 is 24). It still grows later, at the filter's edge: by u = 110 4.5e-6 at
/// l_max 20.
#[test]
fn deformed_worldtube_radiates_no_news() {
    deformed_worldtube(super::evolve::StateFilter::Replace);
}

/// The same hole and the same limits with the state filtered by removal (`roemer cce --filter remove`).
#[test]
fn deformed_worldtube_radiates_no_news_filtered_by_removal() {
    deformed_worldtube(super::evolve::StateFilter::Remove);
}

fn deformed_worldtube(state_filter: super::evolve::StateFilter) {
    let lmax = super::cli::DEFAULT_L_MAX;
    let w = std::f64::consts::PI / 120.0;
    let metric = deformed_radially(schwarzschild(1.0, 0.0), 1.0, 1.0, move |t| (0.01 * (1.0 - (w * t).cos()), 0.01 * w * (w * t).sin()));
    let src = AnalyticWorldtube { radius: 20.0, metric, t_range: (0.0, 75.0), fd: 0.01 };
    let mut cce = Cce::new(CceParams { state_filter, ..CceParams::new(lmax, 12, 0.2, 0.0, 70.0) }, &src).unwrap();
    let samples = cce.run().unwrap();
    let m = scri_modes(&cce.grid, &samples, 0.2, 8, 8);
    let modes = super::evolve::mode_list(8);
    let nmax = m.u.iter().zip(&m.news).filter(|(u, _)| **u >= 20.0).flat_map(|(_, v)| v.iter().map(|c| c.abs())).fold(0.0, f64::max);
    let k = |l: usize| modes.iter().position(|&x| x == (l, 0)).unwrap();
    let dh = [2usize, 4, 6].map(|l| (m.strain.last().unwrap()[k(l)] - m.strain[0][k(l)]).abs());
    println!("deformed worldtube, l_max {lmax}, filter {state_filter:?}: max |N| (l ≤ 8, u ≥ 20) {nmax:.3e}; |Δh| (2,0) {:.2e} (4,0) {:.2e} (6,0) {:.2e}", dh[0], dh[1], dh[2]);
    assert!(nmax < 1e-6, "news {nmax:e}");
    assert!(dh.iter().all(|d| *d < 1e-6), "h changes {dh:?}");
}

/// Diagnostic (plan_memory.md, 0.13 step 1, test G): Schwarzschild or Kerr (DEFORM_A, default 0 and 0.7) at R = 20
/// seen from radially deformed coordinates whose even-l, m = 0 and cubic content changes slowly over the whole run
/// (ε = ε₀ (1 − cos(πt/T))/2, T = DEFORM_T): max |N| and the change of h in (2,0), (4,0), (4,4), (6,0) against the same
/// spacetime undeformed. Prints only.
#[test]
#[ignore]
fn deformed_gauge_diagnostic() {
    let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
    let a_list: Vec<f64> = std::env::var("DEFORM_A").ok().map(|v| v.split(',').map(|x| x.parse().unwrap()).collect()).unwrap_or(vec![0.0, 0.7]);
    let eps_list: Vec<f64> = std::env::var("DEFORM_EPS").ok().map(|v| v.split(',').map(|x| x.parse().unwrap()).collect()).unwrap_or(vec![0.0, 0.05]);
    let (tend, rad, c4, c2) = (env("DEFORM_T", 160.0), env("DEFORM_R", 20.0), env("DEFORM_C4", 1.0), env("DEFORM_C2", 1.0));
    let (lmax, nr, dt) = (env("DEFORM_LMAX", 12.0) as usize, env("DEFORM_NR", 12.0) as usize, env("DEFORM_DT", 0.2));
    let filter_state = std::env::var("DEFORM_NOFILTER").is_err();
    for &a in &a_list {
        for &eps in &eps_list {
            let w = std::f64::consts::PI / tend;
            let base: Box<super::worldtube::AdmFn> = if a == 0.0 { schwarzschild(1.0, 0.0) } else { kerr(1.0, a) };
            let metric = deformed_radially(base, c4, c2, move |t| (eps * 0.5 * (1.0 - (w * t).cos()), eps * 0.5 * w * (w * t).sin()));
            let src = AnalyticWorldtube { radius: rad, metric, t_range: (0.0, tend + 5.0), fd: 0.01 };
            let mut p = CceParams::new(lmax, nr, dt, 0.0, tend);
            p.filter_state = filter_state;
            p.bondi_radius_derivatives = std::env::var("DEFORM_NO_JACOBIAN").is_err();
            if let Ok(v) = std::env::var("DEFORM_LFILTER") {
                p.l_filter = v.parse().unwrap();
            }
            let mut cce = Cce::new(p, &src).unwrap();
            let mut samples = Vec::new();
            let mut fail = None;
            let spectra = std::env::var("DEFORM_SPECTRA").is_ok();
            let mut k = 0usize;
            while cce.time() < tend - 1e-6 {
                if spectra && k % (10.0 / dt) as usize == 0 {
                    let (g, na) = (&cce.grid, cce.grid.size());
                    let nrad = cce.radial.n;
                    let per_l = |a: &[C64]| -> String { (0..=lmax).map(|l| format!("{:.0e}", (-(l as i64)..=(l as i64)).map(|m| a[mode_index(l, m)].abs()).fold(0.0, f64::max))).collect::<Vec<_>>().join(" ") };
                    let jw = g.forward(2, &cce.state.j[..na]);
                    let js = g.forward(2, &cce.state.j[(nrad - 1) * na..]);
                    println!("  u {:.0}: J worldtube by l: {}\n         J scri by l: {}", cce.time(), per_l(&jw), per_l(&js));
                    if let Some(last) = samples.last() {
                        let last: &super::evolve::ScriSample = last;
                        let e = g.forward(0, &last.du_inertial.iter().map(|&v| C64::real(v)).collect::<Vec<_>>());
                        let ui = g.forward(0, &last.u_inertial.iter().map(|&v| C64::real(v - last.u)).collect::<Vec<_>>());
                        println!("         e^2β scri by l: {}\n         ů − û by l: {}", per_l(&e), per_l(&ui));
                    }
                }
                k += 1;
                match cce.step() {
                    Ok(s) => samples.push(s),
                    Err(e) => {
                        fail = Some(e);
                        break;
                    }
                }
            }
            let g = &cce.grid;
            let prof: Vec<String> = samples
                .iter()
                .step_by((10.0 / dt) as usize)
                .map(|s| {
                    let n = g.forward(-2, &s.news);
                    let h = g.forward(-2, &s.strain);
                    let (nm, lm) = (2..=lmax).flat_map(|l| (-(l as i64)..=(l as i64)).map(move |m| (l, m))).map(|(l, m)| (n[mode_index(l, m)].abs(), (l, m))).fold((0.0, (0, 0)), |a, b| if b.0 > a.0 { b } else { a });
                    let n8 = (2..=8usize.min(lmax)).flat_map(|l| (-(l as i64)..=(l as i64)).map(move |m| (l, m))).map(|(l, m)| n[mode_index(l, m)].abs()).fold(0.0, f64::max);
                    format!("{:.0}: |N| {nm:.1e} in {lm:?}, l ≤ 8 {n8:.1e}; h20 {:+.1e} h40 {:+.1e} h44 {:+.1e} h60 {:+.1e}", s.u, h[mode_index(2, 0)].re, h[mode_index(4, 0)].re, h[mode_index(4, 4)].re, h[mode_index(6, 0)].re)
                })
                .collect();
            println!("a = {a}, ε₀ = {eps}, c4 = {c4}, c2 = {c2}, R = {rad}, l_max {lmax}, l_filter {}, {nr} radial, du {dt}, filter_state {filter_state}, volume Jacobian {}: {}", cce.params.l_filter, cce.params.bondi_radius_derivatives, fail.unwrap_or("finite to the end".into()));
            for l in prof {
                println!("    {l}");
            }
        }
    }
}

/// Diagnostic (plan_memory.md, 0.13 step 1, test R): the binary record's own content on the worldtube against time:
/// the Bondi-like boundary values R (as R/R₀₀ − 1), J and ∂_u J of the record (BINARY_RECORD, series BINARY_SERIES,
/// truncated to l ≤ 14 as `roemer cce` does), modes (2,0), (4,0), (4,4), (6,0), (6,4), averaged over windows of
/// 20 M (the orbital oscillation largely averaged out). Prints only.
#[test]
#[ignore]
fn record_content_diagnostic() {
    let path = std::env::var("BINARY_RECORD").unwrap_or("/home/ncn/fr_xfer/ccegate/binary_r1_cce.h5".into());
    let o = crate::run::output::RunOutput::read(std::path::Path::new(&path)).unwrap();
    for series in std::env::var("BINARY_SERIES").unwrap_or("cce_worldtube_6,cce_worldtube_7".into()).split(',') {
        let radius: f64 = o.attr(&format!("{series}.radius")).unwrap().parse().unwrap();
        let mut wt = super::worldtube::ModalWorldtube::from_series(o.series(series).unwrap(), radius).unwrap();
        wt.truncate(14);
        let grid = Grid::new(16);
        let (t0, t1) = super::evolve::WorldtubeSource::time_range(&wt);
        println!("{series} (r = {radius}), t = {t0} … {t1}");
        let modes = [(2usize, 0i64), (4, 0), (4, 4), (6, 0), (6, 4), (8, 0)];
        let mut w0 = t0;
        while w0 + 20.0 <= t1 + 1e-9 {
            let mut acc = [[C64::ZERO; 6]; 4];
            let mut sq = [0.0f64; 6];
            let mut n = 0.0;
            let mut t = w0 + 0.25;
            while t < w0 + 20.0 {
                let bb = super::boundary::bondi_boundary(&grid, &super::evolve::WorldtubeSource::slice(&wt, t, &grid));
                let ar = grid.forward(0, &bb.r.iter().map(|&v| C64::real(v)).collect::<Vec<_>>());
                let r00 = ar[mode_index(0, 0)].re;
                let aj = grid.forward(2, &bb.j);
                let adj = grid.forward(2, &bb.du_j);
                let ab = grid.forward(0, &bb.beta.iter().map(|&v| C64::real(v)).collect::<Vec<_>>());
                for (q, &(l, mm)) in modes.iter().enumerate() {
                    acc[0][q] += ar[mode_index(l, mm)] / r00;
                    acc[1][q] += aj[mode_index(l, mm)] * radius;
                    acc[2][q] += adj[mode_index(l, mm)] * radius;
                    sq[q] += (adj[mode_index(l, mm)] * radius).norm_sqr();
                    acc[3][q] += ab[mode_index(l, mm)];
                }
                n += 1.0;
                t += 0.5;
            }
            let f = |v: &[C64; 6]| v.iter().zip(&modes).map(|(c, (l, mm))| format!("{l}{mm} {:+.2e}", (*c / n).re)).collect::<Vec<_>>().join(" ");
            let rms = sq.iter().zip(&modes).map(|(v, (l, mm))| format!("{l}{mm} {:.1e}", (v / n).sqrt())).collect::<Vec<_>>().join(" ");
            println!("  [{w0:5.1}, +20): R/R00 {} | rJ {} | r∂uJ {} | β {} | rms r∂uJ {}", f(&acc[0]), f(&acc[1]), f(&acc[2]), f(&acc[3]), rms);
            w0 += 20.0;
        }
    }
}

/// A recorded value that is not a number, and a time step that is not positive, are refused (the first went into the
/// strain at infinity).
#[test]
fn nonsense_is_refused() {
    let columns = super::worldtube::columns(2);
    let rows: Vec<Vec<f64>> = (0..12).map(|k| std::iter::once(k as f64).chain(std::iter::repeat_n(0.0, columns.len() - 1)).collect()).collect();
    let mut s = crate::run::output::Series { columns, rows };
    super::worldtube::ModalWorldtube::from_series(&s, 50.0).unwrap();
    s.rows[5][7] = f64::NAN;
    let e = super::worldtube::ModalWorldtube::from_series(&s, 50.0).err().unwrap();
    assert!(e.contains("t = 5 "), "{e}");
    let src = AnalyticWorldtube { radius: 10.0, metric: schwarzschild(1.0, 0.0), t_range: (0.0, 5.0), fd: 0.01 };
    for dt in [0.0, -0.1, f64::NAN] {
        assert!(Cce::new(CceParams::new(8, 8, dt, 0.0, 2.0), &src).err().unwrap().contains("must be positive"));
    }
}
