//! Tests of the cosmology module (roadmap 7g).

#![allow(clippy::needless_range_loop)] // index loops over points and tensor components

use super::fluid::{con2prim, metric, prim2con, CS2};
use super::gw::{lattice_momentum, spectrum, tt_power};
use super::random_field::{zeta_field, zeta_modes, Lognormal};
use super::*;
use crate::spacetime::z4c::{Formulation as Scheme, Z_CHI, Z_GT};
use rustfft::num_complex::Complex64;
use std::f64::consts::PI;

/// A generic positive-definite metric and a state: the recovery returns the primitive state it came from, to
/// round-off, for speeds up to 0.99.
#[test]
fn con2prim_round_trip() {
    let gt = [1.1, 0.05, -0.02, 0.95, 0.03, 0.97];
    let chi = 0.8;
    let (g, gi, sqrtg) = metric(chi, &gt);
    let mut worst = 0.0f64;
    for (rho, v) in [(1.0, [0.0, 0.0, 0.0]), (3.7e2, [0.1, -0.2, 0.05]), (1e-3, [0.5, 0.3, -0.4]), (2.0, [0.7, 0.0, 0.6])] {
        // scale v to a set of speeds below 1 with this metric
        for target in [0.0, 0.3, 0.9, 0.99] {
            let mut vv = v;
            let vsq: f64 = (0..3).map(|i| (0..3).map(|j| g[crate::spacetime::z4c::sym6(i, j)] * v[i] * v[j]).sum::<f64>()).sum();
            if vsq > 0.0 {
                let s = (target * target / vsq).sqrt();
                vv = [v[0] * s, v[1] * s, v[2] * s];
            }
            let q = [rho, vv[0], vv[1], vv[2]];
            let (u, _) = prim2con(&q, &g, sqrtg);
            let back = con2prim(&u, &gi, sqrtg);
            worst = worst.max(((back[0] - rho) / rho).abs());
            for i in 0..3 {
                worst = worst.max((back[1 + i] - vv[i]).abs());
            }
        }
    }
    println!("C1 radiation recovery round trip: largest error {worst:.2e} (relative ρ, absolute v^i; speeds to 0.99)");
    assert!(worst < 2e-13, "round trip error {worst}");
}

/// The homogeneous radiation-dominated universe in the cosmological gauge: a = a_ref = H₀τ (α = a, χ = a⁻²),
/// K = −3H₀/a², ρ a⁴ constant, from a = 1 to a = 100; the error falls at fourth order with C_H.
#[test]
fn flrw_reproduces_radiation_domination() {
    let gauge = CosmoGauge { h0: 100.0, mu_l: 4.0 };
    let run = |scheme: Scheme, c_h: f64| -> ([f64; 4], usize, f64, f64) {
        let mut ev = initial::build(8, 80.0, None, cosmo_params(scheme, 0.02, 0.0), 0.0, gauge);
        let tau_end = 1.0; // a = 100
        while ev.tau < tau_end - 1e-14 {
            let dt = ev.time_step(0.25, c_h, tau_end);
            ev.step(dt);
        }
        let d = ev.grid.raw();
        let a = gauge.a_ref(ev.tau);
        let p = ev.primitives();
        let mut err = [0.0f64; 4];
        for q in 0..ev.layout().points() {
            let b = q * COSMO_FIELDS;
            err[0] = err[0].max((d[b + crate::spacetime::z4c::Z_ALPHA] / a - 1.0).abs());
            err[1] = err[1].max((d[b + Z_CHI].powf(-0.5) / a - 1.0).abs());
            err[2] = err[2].max((d[b + crate::spacetime::z4c::Z_KHAT] / gauge.k_ref(ev.tau) - 1.0).abs());
            err[3] = err[3].max((p[q][0] * a.powi(4) / gauge.rho_ref(gauge.tau_ini()) - 1.0).abs());
        }
        let m = gw::volume_measures(&ev);
        (err, ev.steps, m.a_v / a - 1.0, m.hubble_v / gauge.hubble(ev.tau) - 1.0)
    };
    for scheme in [Scheme::Bssn, Scheme::Z4c] {
        let (e1, s1, av, hv) = run(scheme, 0.01);
        let (e2, s2, _, _) = run(scheme, 0.005);
        let order = (e1[3] / e2[3]).log2();
        println!(
            "C2 FLRW {scheme:?}, a = 1 → 100, C_H = 0.01 ({s1} steps): |α/a − 1| {:.1e}, |χ^(−1/2)/a − 1| {:.1e}, |K/K_ref − 1| {:.1e}, |ρa⁴/ρ₀ − 1| {:.1e}, a_V/a − 1 = {av:.1e}, H_V/H_ref − 1 = {hv:.1e}; C_H = 0.005 ({s2} steps): |ρa⁴/ρ₀ − 1| {:.1e}, order {order:.2}",
            e1[0], e1[1], e1[2], e1[3], e2[3]
        );
        assert!(e1.iter().all(|e| *e < 3e-5), "{e1:?}");
        assert!(order > 3.8 && order < 4.3, "order {order}");
    }
}

/// A linear sound wave in the radiation fluid on flat space (Cowling: the fluid's right-hand side alone, α = 1,
/// β = 0, γ = δ) along x on a periodic line: its error against the linear solution
/// E = ρ₀ + δ cos(kx − c_s k t), S_x = (δ/√3) cos(kx − c_s k t) falls at fourth order.
#[test]
fn sound_wave_converges() {
    let rho0 = 1.0;
    let amp = 1e-6;
    let mut errs = Vec::new();
    for n in [16usize, 32, 64] {
        let h = 1.0 / n as f64;
        let lay = fluid::PeriodicLayout { dims: [n, 1, 1], h };
        let mut geom = vec![0.0; n * 22];
        for p in 0..n {
            geom[p * 22 + Z_CHI] = 1.0;
            for c in [0, 3, 5] {
                geom[p * 22 + Z_GT + c] = 1.0;
            }
            geom[p * 22 + crate::spacetime::z4c::Z_ALPHA] = 1.0;
        }
        let k = 2.0 * PI;
        let cs = CS2.sqrt();
        let exact = |x: f64, t: f64| {
            let c = (k * x - cs * k * t).cos();
            [rho0 + amp * c, amp * cs * c]
        };
        let mut u = vec![0.0; n * 4];
        for p in 0..n {
            let e = exact(p as f64 * h, 0.0);
            u[p * 4] = e[0];
            u[p * 4 + 1] = e[1];
        }
        let t_end = 0.5;
        let steps = (t_end / (0.2 * h)).round() as usize;
        let dt = t_end / steps as f64;
        let rhs = |u: &[f64]| {
            let mut r = vec![0.0; n * 4];
            fluid::fluid_rhs(&lay, &geom, 22, u, 4, 0, &mut r, 4, 0, crate::spacetime::z4c::CHI_FLOOR);
            r
        };
        for _ in 0..steps {
            let k1 = rhs(&u);
            let s: Vec<f64> = u.iter().zip(&k1).map(|(a, b)| a + 0.5 * dt * b).collect();
            let k2 = rhs(&s);
            let s: Vec<f64> = u.iter().zip(&k2).map(|(a, b)| a + 0.5 * dt * b).collect();
            let k3 = rhs(&s);
            let s: Vec<f64> = u.iter().zip(&k3).map(|(a, b)| a + dt * b).collect();
            let k4 = rhs(&s);
            for i in 0..u.len() {
                u[i] += dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
            }
        }
        let mut e = 0.0f64;
        for p in 0..n {
            let x = exact(p as f64 * h, t_end);
            e = e.max((u[p * 4] - x[0]).abs()).max((u[p * 4 + 1] - x[1]).abs());
        }
        errs.push(e / amp);
    }
    let o1 = (errs[0] / errs[1]).log2();
    let o2 = (errs[1] / errs[2]).log2();
    println!("C3 radiation sound wave, N = 16, 32, 64: relative errors {:.2e} {:.2e} {:.2e}, orders {o1:.2} {o2:.2}", errs[0], errs[1], errs[2]);
    assert!(o2 > 3.5 && o1 > 3.0, "orders {o1} {o2}");
}

/// The TT projector with the lattice momentum on an analytic plane wave: a transverse-traceless wave along x
/// (h₊, h×) keeps all its power, a longitudinal or trace part none, and Ω_GW of the plane wave sits in its bin.
#[test]
fn tt_projection_of_a_plane_wave() {
    let one = Complex64::new(1.0, 0.0);
    let z = Complex64::new(0.0, 0.0);
    let kl = [lattice_momentum(3.0, 0.1), 0.0, 0.0];
    // plus and cross along x: yy = −zz, yz
    let plus = [z, z, z, one, z, -one];
    let cross = [z, z, z, z, one, z];
    let long = [one, one, one, z, z, z];
    let trace = [one, z, z, one, z, one];
    let tp = tt_power(&plus, kl);
    let tc = tt_power(&cross, kl);
    let tl = tt_power(&long, kl);
    let ttr = tt_power(&trace, kl);
    assert!((tp - 2.0).abs() < 1e-14 && (tc - 2.0).abs() < 1e-14, "{tp} {tc}");
    assert!(tl < 1e-28 && ttr < 1e-28, "{tl} {ttr}");
    // an oblique wave on the lattice: D_ij = (e_ij + kL_i kL_j/kL² + δ_ij) cos(k·x) with e transverse-traceless with
    // respect to the lattice momentum of k = (2, 1, 0)·2π/L; the longitudinal and trace parts project out
    let n = 16;
    let length = 2.0 * PI;
    let h = length / n as f64;
    let m = [2.0, 1.0, 0.0];
    let kl = m.map(|c| lattice_momentum(c, h));
    let kn2 = kl[0] * kl[0] + kl[1] * kl[1];
    let kn = kn2.sqrt();
    let e1 = [kl[1] / kn, -kl[0] / kn, 0.0];
    let e2 = [0.0, 0.0, 1.0];
    let amp: [f64; 6] = std::array::from_fn(|c| {
        let (i, j) = crate::spacetime::z4c::SYM6[c];
        let delta = if i == j { 1.0 } else { 0.0 };
        e1[i] * e1[j] - e2[i] * e2[j] + kl[i] * kl[j] / kn2 + delta
    });
    let d: Vec<[f64; 6]> = (0..n * n * n)
        .map(|p| {
            let (ix, iy) = ((p / (n * n)) as f64, ((p / n) % n) as f64);
            let ph = (m[0] * ix + m[1] * iy) * h;
            amp.map(|e| e * ph.cos())
        })
        .collect();
    let s = spectrum(&d, n, length, 1.0);
    // the TT part's power: the modes ±k each carry |D̂|² summed = (L³/2)² Σ_ij e_ij² = 2 (L³/2)²; bin round(√5) = 2
    let bin = &s[1];
    let others: f64 = s.iter().enumerate().filter(|(i, _)| *i != 1).map(|(_, b)| b.omega).sum();
    let omega_expect = bin.k.powi(3) / (24.0 * PI * PI * length.powi(3)) * (2.0 * 2.0 * (length.powi(3) / 2.0).powi(2)) / bin.modes as f64;
    println!(
        "C4 TT projection: ++ and × waves keep 2 of 2, longitudinal and trace parts {tl:.0e}, {ttr:.0e}; oblique lattice wave (with longitudinal and trace parts): Ω/expected = 1 {:+.1e}, other bins {:.1e} of it",
        bin.omega / omega_expect - 1.0,
        others / bin.omega
    );
    assert!((bin.omega / omega_expect - 1.0).abs() < 1e-10 && others < 1e-20 * bin.omega);
}

/// The random field: real, zero mean, variance ≈ A_ζ, the same mode values at different N, scaling √A_ζ.
#[test]
fn random_field_statistics() {
    // narrow enough that the modes 16³ lacks (|n| ≥ 8 = 2k⋆) carry no power: the two fields agree to round-off
    let spec = Lognormal { amplitude: 1e-3, width: 0.1, k_star: 4.0 };
    let length = 2.0 * PI;
    let (z16, _, _) = zeta_field(&zeta_modes(&spec, 16, length, 7), 16, length);
    let (z32, _, _) = zeta_field(&zeta_modes(&spec, 32, length, 7), 32, length);
    let var = |z: &[f64]| z.iter().map(|v| v * v).sum::<f64>() / z.len() as f64;
    let mean = |z: &[f64]| z.iter().sum::<f64>() / z.len() as f64;
    // the field at the 16³ points of the 32³ grid (every second point) equals the 16³ field up to the modes N = 16 lacks
    let mut diff = 0.0f64;
    for ix in 0..16 {
        for iy in 0..16 {
            for iz in 0..16 {
                diff = diff.max((z16[(ix * 16 + iy) * 16 + iz] - z32[((2 * ix) * 32 + 2 * iy) * 32 + 2 * iz]).abs());
            }
        }
    }
    let spec4 = Lognormal { amplitude: 4e-3, ..spec };
    let (z4, _, _) = zeta_field(&zeta_modes(&spec4, 16, length, 7), 16, length);
    let ratio = z4.iter().zip(&z16).map(|(a, b)| (a - 2.0 * b).abs()).fold(0.0, f64::max);
    println!(
        "C5 random field (A = 1e-3, σ = 0.1, k⋆ = 4): variance {:.3e} (16³), {:.3e} (32³); mean {:.1e}; 16³ vs 32³ at common points: {diff:.1e} (rms {:.1e}); √A scaling {ratio:.1e}",
        var(&z16),
        var(&z32),
        mean(&z32),
        var(&z32).sqrt()
    );
    assert!(mean(&z32).abs() < 1e-15);
    assert!(var(&z32) > 0.3e-3 && var(&z32) < 3e-3);
    assert!(diff < 1e-5 * var(&z32).sqrt(), "{diff}");
    assert!(ratio < 1e-15);
}

/// The initial data satisfy the constraints with the fluid: H and M vanish to round-off (the fluid is solved from
/// them), the velocity is small and the density close to 3H²/8π.
#[test]
fn initial_data_satisfy_the_constraints() {
    let gauge = CosmoGauge { h0: 20.0, mu_l: 4.0 };
    let spec = initial::CurvatureSpec { spectrum: Lognormal { amplitude: 1e-2, width: 0.05, k_star: 4.0 }, seed: 3 };
    let ev = initial::build(16, 2.0 * PI, Some(&spec), cosmo_params(Scheme::Bssn, 0.0, 0.0), 0.0, gauge);
    let (h, m) = run::constraint_norms(&ev);
    let p = ev.primitives();
    let rho0 = gauge.rho_ref(gauge.tau_ini());
    let drho = p.iter().map(|q| (q[0] / rho0 - 1.0).abs()).fold(0.0, f64::max);
    let vmax = p.iter().map(|q| q[1].abs().max(q[2].abs()).max(q[3].abs())).fold(0.0, f64::max);
    println!("C6 initial data (A = 1e-2, k⋆ = 4, H₀ = 20, 16³): ‖H‖ {h:.1e}, ‖M‖ {m:.1e} (16πρ = {:.1e}); max |δρ/ρ| {drho:.2e}, max |v| {vmax:.2e}", 16.0 * PI * rho0);
    assert!(h < 1e-9 * 16.0 * PI * rho0 && m < 1e-9 * 16.0 * PI * rho0);
    assert!(drho > 1e-4 && drho < 0.2 && vmax < 0.05);
}

/// The papers' Fig. 1 logic at reduced size: in the perturbative regime the full-GR spectrum (metric estimator, Letter
/// Eq. 4, and the Ã_ij variant, companion Eq. 42) agrees with the realization-matched second-order spectrum (SM Eqs.
/// S18–S20) at the final epoch k⋆τ = 40π: the peak heights over k < 3k⋆ (Letter Eq. 6) and the integrated power to
/// 3k⋆ (Eq. 8). Parameters scaled from SM Eq. S17 (H₀/k⋆ = 5, σ = 0.05, L = 2π).
///
/// Why k⋆ = 2 and A_ζ = 1e-4 on 32³ (env `SIGW_N`, `SIGW_KSTAR`, `SIGW_A` change them): the linear scalar modes leak
/// into the TT projection on the lattice, since the evolution's diagonal second derivatives (symbol ≈ k² − k⁶Δx⁴/90)
/// are not the products of first derivatives whose symbol k_L² ≈ k² − k⁶Δx⁴/15 the projector uses; the leaked
/// power relative to the induced one is about (k⋆Δx)⁸/324/A_ζ. That is 2 % here, 4 % at the papers' 512³ with
/// A_ζ = 1e-6 (their "percent-level agreement" on the finer grids), but 30 at 32³ with k⋆ = 4 and A_ζ = 1e-6 (a
/// 10-minute run there gave R_p = 7.6, the excess in the bin k = k⋆).
///
/// Measured (16 Dec 2026, 1572 steps, 23 min on 3 threads): the spectra have the same shape and peak bin, metric and
/// Ã estimators agree to 1 %, but full GR lies above second order by R_p = 1.23, R_E = 1.22 (bins k/k⋆ = 0.5, 1, 1.5,
/// 2: ratios 0.87, 1.23, 1.29, 1.74). The excess is truncation error of the full-GR run (17 Dec 2026, test
/// `sigw_excess_is_truncation` and the diagnostics `sigw_excess_diagnostics`): independent of A_ζ, of the box (16³
/// with k⋆L/2π = 1, the same k⋆Δx = 0.39, gives the same 22 %), and falling at about second order in Δx (k⋆τ = 10π,
/// k⋆L/2π = 1: 22 %, 9 %, 4 % at 16³, 24³, 32³) while the second-order reference changes by less than 1 %. The
/// bound here stays 30 %.
#[test]
#[ignore = "about 25 minutes on 3 threads: cargo test --release -p numerical-relativity --lib sigw -- --ignored --nocapture"]
fn sigw_matches_second_order() {
    let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse::<f64>().ok()).unwrap_or(d);
    let n = env("SIGW_N", 32.0) as usize;
    let k_star = env("SIGW_KSTAR", 2.0);
    let gauge = CosmoGauge { h0: 5.0 * k_star, mu_l: 4.0 };
    let length = 2.0 * PI;
    let spec = initial::CurvatureSpec { spectrum: Lognormal { amplitude: env("SIGW_A", 1e-4), width: 0.05, k_star }, seed: 1 };
    let tau_end = 40.0 * PI / k_star;
    let t0 = std::time::Instant::now();
    let mut ev = initial::build(n, length, Some(&spec), cosmo_params(Scheme::Bssn, 0.0, 0.0), 0.0, gauge);
    let (h0c, m0c) = run::constraint_norms(&ev);
    while ev.tau < tau_end - 1e-12 {
        let dt = ev.time_step(0.25, 0.01, tau_end);
        ev.step(dt);
    }
    let t_gr = t0.elapsed().as_secs_f64();
    let (hc, mc) = run::constraint_norms(&ev);
    let (s_met, s_at, m) = gw::gr_spectra(&ev);
    let (zeta, _, _) = zeta_field(&zeta_modes(&spec.spectrum, n, length, spec.seed), n, length);
    let mut so = second_order::SecondOrder::new(&zeta, n, length, gauge);
    so.evolve_to(tau_end, 0.25, 0.01);
    let s2 = so.spectrum();
    let a2 = spec.spectrum.amplitude.powi(2);
    let kmax = 3.0 * k_star;
    let peak = |s: &[gw::SpectrumBin]| s.iter().filter(|b| b.k < kmax).fold((0.0f64, 0.0), |acc, b| if b.omega > acc.0 { (b.omega, b.k) } else { acc });
    let (p_met, k_met) = peak(&s_met);
    let (p_at, _) = peak(&s_at);
    let (p_2, k_2) = peak(&s2);
    let (e_met, e_at, e_2) = (gw::integrated(&s_met, kmax), gw::integrated(&s_at, kmax), gw::integrated(&s2, kmax));
    println!("C7 SIGW at A_ζ = {:e}, {n}³, k⋆ = {k_star}, H₀ = {}, τ = {:.4} (k⋆τ = 40π), {} steps in {t_gr:.0} s", spec.spectrum.amplitude, gauge.h0, ev.tau, ev.steps);
    println!("   a_V = {:.3} (a_ref {:.3}), H_V/H_ref − 1 = {:.2e}; ‖H‖ {h0c:.1e} → {hc:.1e}, ‖M‖ {m0c:.1e} → {mc:.1e}", m.a_v, gauge.a_ref(ev.tau), m.hubble_v / gauge.hubble(ev.tau) - 1.0);
    println!("   k/k⋆   Ω_GR/A²      Ω_Ã/A²       Ω_(2)/A²     modes");
    for ((a, b), c) in s_met.iter().zip(&s_at).zip(&s2) {
        if a.k <= 3.0 * k_star + 1e-9 {
            println!("   {:5.2}  {:.4e}  {:.4e}  {:.4e}  {}", a.k / k_star, a.omega / a2, b.omega / a2, c.omega / a2, a.modes);
        }
    }
    println!(
        "   peak k/k⋆ {:.2} (GR) {:.2} (2nd; 2/√3 = {:.2}); R_p = {:.4} (metric), {:.4} (Ã); R_E = {:.4} (metric), {:.4} (Ã)",
        k_met / k_star,
        k_2 / k_star,
        2.0 / 3f64.sqrt(),
        p_met / p_2,
        p_at / p_2,
        e_met / e_2,
        e_at / e_2
    );
    assert!((p_met / p_2 - 1.0).abs() < 0.3 && (e_met / e_2 - 1.0).abs() < 0.3, "R_p {} R_E {}", p_met / p_2, e_met / e_2);
    assert!((p_at / p_met - 1.0).abs() < 0.05);
    assert!((k_met - k_2).abs() < 1e-9);
}

/// Diagnostics of the full-GR excess over second order (resolution, amplitude and epoch dependence): the run of
/// `sigw_matches_second_order` with R_p and R_E printed at the epochs k⋆τ/π of SIGW_EPOCHS (default 10,20,30,40),
/// and the spectra at the last.
/// Env: SIGW_N, SIGW_A, SIGW_KSTAR as there; SIGW_SO_ONLY=1 evolves only the second-order reference (its own
/// convergence); SIGW_H0K (default 5) H₀/k⋆, SIGW_MUL (default 4) μ_L; SIGW_KMAX (default 3) the upper limit of the peak and band in units of k⋆.
#[test]
#[ignore = "diagnostic, 30 min to hours: SIGW_N=48 cargo test --release -p numerical-relativity --lib sigw_excess -- --ignored --nocapture"]
fn sigw_excess_diagnostics() {
    let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse::<f64>().ok()).unwrap_or(d);
    let n = env("SIGW_N", 32.0) as usize;
    let k_star = env("SIGW_KSTAR", 2.0);
    let so_only = env("SIGW_SO_ONLY", 0.0) != 0.0;
    let gauge = CosmoGauge { h0: env("SIGW_H0K", 5.0) * k_star, mu_l: env("SIGW_MUL", 4.0) };
    let length = 2.0 * PI;
    let amp = env("SIGW_A", 1e-4);
    let spec = initial::CurvatureSpec { spectrum: Lognormal { amplitude: amp, width: 0.05, k_star }, seed: 1 };
    let a2 = amp * amp;
    let kmax = env("SIGW_KMAX", 3.0) * k_star;
    let peak = |s: &[gw::SpectrumBin]| s.iter().filter(|b| b.k < kmax).fold((0.0f64, 0.0), |acc, b| if b.omega > acc.0 { (b.omega, b.k) } else { acc });
    let t0 = std::time::Instant::now();
    let (zeta, _, _) = zeta_field(&zeta_modes(&spec.spectrum, n, length, spec.seed), n, length);
    let mut so = second_order::SecondOrder::new(&zeta, n, length, gauge);
    let mut ev = if so_only { None } else { Some(initial::build(n, length, Some(&spec), cosmo_params(Scheme::Bssn, 0.0, 0.0), 0.0, gauge)) };
    println!("D SIGW diagnostics: {n}³, A_ζ = {amp:e}, k⋆ = {k_star}, k⋆Δx = {:.3}, second order only: {so_only}", k_star * length / n as f64);
    let epochs: Vec<f64> = std::env::var("SIGW_EPOCHS").unwrap_or("10,20,30,40".into()).split(',').map(|e| e.trim().parse().unwrap()).collect();
    let last = epochs.len() - 1;
    for (q, &ep) in epochs.iter().enumerate() {
        let tau_e = ep * PI / k_star;
        so.evolve_to(tau_e, 0.25, 0.01);
        let s2 = so.spectrum();
        let (p2, k2) = peak(&s2);
        let e2 = gw::integrated(&s2, kmax);
        let s2a = so.spectrum_phase_averaged();
        let (p2a, _) = peak(&s2a);
        let e2a = gw::integrated(&s2a, kmax);
        print!("   k⋆τ = {ep:>4}π: 2nd peak {:.4e} at k/k⋆ {:.2}, E {:.4e}", p2 / a2, k2 / k_star, e2 / a2);
        if let Some(ev) = ev.as_mut() {
            while ev.tau < tau_e - 1e-12 {
                let dt = ev.time_step(0.25, 0.01, tau_e);
                ev.step(dt);
            }
            let (s_met, s_at, m) = gw::gr_spectra(ev);
            let (pm, km) = peak(&s_met);
            let (pa, _) = peak(&s_at);
            let (hc, mc) = run::constraint_norms(ev);
            let (dm, _) = gw::d_metric(ev);
            let sga = gw::spectrum_phase_averaged(&dm, &gw::strain_metric(ev, &m), n, length, m.hubble_v);
            let (pga, _) = peak(&sga);
            print!("; phase-averaged: 2nd peak {:.4e}, R_p {:.4}, R_E {:.4}", p2a / a2, pga / p2a, gw::integrated(&sga, kmax) / e2a);
            print!(
                "; GR peak at {:.2}: R_p {:.4} (Ã {:.4}), R_E {:.4} (Ã {:.4}); H_V/H_ref−1 {:.1e}, a_V/a_ref−1 {:.1e}, ‖H‖ {hc:.1e} ‖M‖ {mc:.1e}",
                km / k_star,
                pm / p2,
                pa / p2,
                gw::integrated(&s_met, kmax) / e2,
                gw::integrated(&s_at, kmax) / e2,
                m.hubble_v / gauge.hubble(ev.tau) - 1.0,
                m.a_v / gauge.a_ref(ev.tau) - 1.0
            );
            if q == last {
                println!();
                println!("   k/k⋆   Ω_GR/A²      Ω_Ã/A²       Ω_(2)/A²     modes");
                for ((a, b), c) in s_met.iter().zip(&s_at).zip(&s2) {
                    if a.k <= 4.0 * k_star + 1e-9 {
                        println!("   {:5.2}  {:.4e}  {:.4e}  {:.4e}  {}", a.k / k_star, a.omega / a2, b.omega / a2, c.omega / a2, a.modes);
                    }
                }
            }
        }
        println!("   [{:.0} s]", t0.elapsed().as_secs_f64());
    }
    if so_only {
        println!("   k/k⋆   Ω_(2)/A²");
        for b in so.spectrum().iter().filter(|b| b.k <= 4.0 * k_star + 1e-9) {
            println!("   {:5.2}  {:.4e}", b.k / k_star, b.omega / a2);
        }
    }
}

/// Full GR against second order at one epoch: (R_p of the metric estimator, the second-order peak Ω/A²), the
/// setup of `sigw_matches_second_order` (σ = 0.05, H₀ = 5k⋆, L = 2π, seed 1, BSSN) on n³ to k⋆τ = `epoch_pi`·π.
fn sigw_peak_ratio(n: usize, k_star: f64, amp: f64, epoch_pi: f64) -> (f64, f64) {
    let gauge = CosmoGauge { h0: 5.0 * k_star, mu_l: 4.0 };
    let length = 2.0 * PI;
    let spec = initial::CurvatureSpec { spectrum: Lognormal { amplitude: amp, width: 0.05, k_star }, seed: 1 };
    let tau_end = epoch_pi * PI / k_star;
    let mut ev = initial::build(n, length, Some(&spec), cosmo_params(Scheme::Bssn, 0.0, 0.0), 0.0, gauge);
    while ev.tau < tau_end - 1e-12 {
        let dt = ev.time_step(0.25, 0.01, tau_end);
        ev.step(dt);
    }
    let (s_met, _, _) = gw::gr_spectra(&ev);
    let (zeta, _, _) = zeta_field(&zeta_modes(&spec.spectrum, n, length, spec.seed), n, length);
    let mut so = second_order::SecondOrder::new(&zeta, n, length, gauge);
    so.evolve_to(tau_end, 0.25, 0.01);
    let s2 = so.spectrum();
    let peak = |s: &[gw::SpectrumBin]| s.iter().filter(|b| b.k < 3.0 * k_star).map(|b| b.omega).fold(0.0f64, f64::max);
    (peak(&s_met) / peak(&s2), peak(&s2) / (amp * amp))
}

/// The full-GR excess over second order is truncation error, not physics or a normalization: on one physical box
/// (k⋆L/2π = 1, k⋆τ = 10π) it falls from about 22 % at k⋆Δx = 0.39 (16³) to 9 % at 0.26 (24³), close to second order
/// in Δx (the fluid's WENO reconstruction of point values with a plain flux difference, the papers' scheme, is fourth
/// order only for the linear part of the fluxes), while the second-order reference changes by less than 1 %; and it
/// does not depend on A_ζ (a third-order correction would scale with A_ζ, a leak of the linear scalar modes with
/// 1/A_ζ). The 32³ values of the test above (k⋆Δx = 0.39, 22 %) are the same excess.
#[test]
#[ignore = "about 10 minutes on 2 threads: cargo test --release -p numerical-relativity --lib sigw_excess_is_truncation -- --ignored --nocapture"]
fn sigw_excess_is_truncation() {
    let (r16, p16) = sigw_peak_ratio(16, 1.0, 1e-4, 10.0);
    let (r16q, _) = sigw_peak_ratio(16, 1.0, 2.5e-5, 10.0);
    let (r24, p24) = sigw_peak_ratio(24, 1.0, 1e-4, 10.0);
    println!(
        "C9 SIGW excess at k⋆τ = 10π (k⋆L/2π = 1): 16³ R_p − 1 = {:.4} (A_ζ = 1e-4), {:.4} (A_ζ = 2.5e-5); 24³ {:.4}; order {:.2}; second order 16³ → 24³: {:.2e}",
        r16 - 1.0,
        r16q - 1.0,
        r24 - 1.0,
        ((r16 - 1.0) / (r24 - 1.0)).ln() / 1.5f64.ln(),
        p24 / p16 - 1.0
    );
    assert!(r16 - 1.0 > 0.1 && r16 - 1.0 < 0.35, "16³ excess {}", r16 - 1.0);
    assert!(((r16q - 1.0) / (r16 - 1.0) - 1.0).abs() < 0.02, "excess depends on A_ζ: {} {}", r16 - 1.0, r16q - 1.0);
    assert!((r24 - 1.0).abs() < 0.55 * (r16 - 1.0), "24³ excess {} not below 16³ {}", r24 - 1.0, r16 - 1.0);
    assert!((p24 / p16 - 1.0).abs() < 0.01);
}

const RUN_FILE: &str = r#"
format = 4
defaults = "0.16"
system = "cosmology"
[grid]
points = 10
spacing = 0.6283185307179586
[boundary]
kind = "periodic"
[initial_data]
kind = "curvature_perturbation"
a_zeta = 1e-3
sigma = 0.3
k_star = 1.0
h0 = 5.0
seed = 4
[gauge]
mu_l = 4.0
[evolution]
t_end = 0.4
dissipation = 0.0
formulation = "bssn"
[[observe]]
kind = "gw_spectrum"
every = 0.1
[[observe]]
kind = "flrw"
every = 0.05
[[observe]]
kind = "constraints"
every = 0.1
"#;

/// A cosmological run file (the registry's pieces): read, checked, run through the one run loop; stopped
/// and resumed from its checkpoint it gives output computationally equivalent (identical to the last bit) to the
/// uninterrupted run's, and its state equals the evolver stepped by hand (the papers' Δτ schedule). Keys and settings
/// outside the cosmological set are refused.
#[test]
fn cosmology_run_file_and_resume() {
    let rf = crate::run::runfile::parse(RUN_FILE).unwrap();
    assert!(run::is_cosmological(&rf));
    assert_eq!(crate::run::registry::Registry::system_of(&rf), crate::run::SystemKind::Cosmology);
    let line = crate::run::runner::describe(&rf);
    assert!(line.contains("10³") && line.contains("RK4 steps"), "{line}");
    crate::run::runner::check_layout(&rf).unwrap();
    // a peak that the grid does not hold (10 points a side: 1 to 4 waves), and a plane beside the box
    for (a, b, why) in [
        ("k_star = 1.0", "k_star = 5.0", "this grid holds 1 to 4"),
        ("k_star = 1.0", "k_star = 0.5", "this grid holds 1 to 4"),
        ("[[observe]]\nkind = \"flrw\"", "[[observe]]\nkind = \"fields\"\nevery = 0.1\nplane = \"xy\"\nplane_at = 7.0\n[[observe]]\nkind = \"flrw\"", "plane_at = 7 lies outside the box"),
    ] {
        assert!(RUN_FILE.contains(a));
        let e = crate::run::runfile::parse(&RUN_FILE.replace(a, b)).and_then(|rf| crate::run::runner::validate(&rf)).unwrap_err();
        assert!(e.contains(why), "{b}: {e}");
    }
    // the initial state through the registry's InitialData equals the evolver's
    let tree = crate::run::runner::build(&rf).unwrap();
    let spec = run::CosmologySpec::of(&rf).unwrap();
    let mut ev = run::initial_state(&rf, &spec);
    assert_eq!(tree.levels[0][0].grid.raw(), ev.grid.raw());
    let dir = std::env::temp_dir().join(format!("nr_cosmo_run_{}", std::process::id()));
    let (a, b) = (dir.join("straight"), dir.join("resumed"));
    crate::run::runner::run(&rf, "u", &a, &[], |_| {}).unwrap();
    let opts = crate::run::runner::RunOptions::default().checkpoint_minutes(1e9).stop_after_steps(Some(40));
    crate::run::runner::run_with(&rf, "u", &b, &[], &opts, |_| {}).unwrap();
    assert!(b.join("checkpoints/u.ckpt").exists());
    crate::run::runner::run(&rf, "u", &b, &[], |_| {}).unwrap();
    let (x, mut y) = (crate::run::output::RunOutput::read(&a.join("u.h5")).unwrap(), crate::run::output::RunOutput::read(&b.join("u.h5")).unwrap());
    assert!(y.attr(crate::run::RESUMED_BY).is_some());
    y.set_attr(crate::run::RESUMED_BY, x.attr(crate::run::RESUMED_BY).unwrap_or(""));
    for (name, s) in x.all_series() {
        assert_eq!(Some(s), y.series(name), "series {name}");
    }
    // the evolver stepped by hand with the same schedule: the last flrw row's a_V equal bit for bit
    let (taus, dts) = run::schedule(&spec.gauge, ev.grid.h(), rf.evolution.courant, spec.hubble_courant, rf.evolution.t_end);
    for dt in &dts {
        ev.step(*dt);
    }
    assert_eq!(ev.tau, *taus.last().unwrap());
    let f = x.series("flrw").unwrap();
    let last = f.rows.last().unwrap();
    assert_eq!(last[0], ev.tau, "the last row is at the final time");
    assert_eq!(last[1], gw::volume_measures(&ev).a_v);
    let g = x.series("gw_spectrum").unwrap();
    assert_eq!(x.series("gw_spectrum_at").unwrap().rows.len(), g.rows.len());
    assert_eq!(x.series("gw_spectrum_k").unwrap().rows.len(), 1);
    println!(
        "C8 cosmological run file (10³, {} steps, {} flrw rows, {} spectra): stopped at step 40 and resumed = uninterrupted, bit for bit; τ = {:.3}: a_V/a_ref = {:.6}, H_V/H_ref = {:.6}",
        dts.len(),
        f.rows.len(),
        g.rows.len(),
        last[0],
        last[1] / last[5],
        last[2] / last[6]
    );
    // the perturbation (A_ζ = 1e-3) changes the volume average at O(ζ²)
    assert!((last[1] / last[5] - 1.0).abs() < 1e-2);
    std::fs::remove_dir_all(&dir).ok();
    // refused: levels, a gauge of its own, an end before τ_ini, an unknown key, a fluid table, another
    // boundary, an observer of black holes, μ_L on another system, cosmological observers on another kind
    for (from, to, why) in [
        ("points = 10", "points = 10\nlevels = 2", "levels"),
        ("mu_l = 4.0", "mu_l = 4.0\nshift = \"frozen\"", "[gauge] shift"),
        ("t_end = 0.4", "t_end = 0.1", "t_end"),
        ("seed = 4", "seed = 4\nrho_atm = 1.0", "rho_atm"),
        ("[gauge]", "[fluid]\nriemann = \"hllc\"\n[gauge]", "[fluid]"),
        ("kind = \"periodic\"", "kind = \"interior_rate\"", "[boundary] kind"),
        ("kind = \"constraints\"", "kind = \"horizon\"", "horizon"),
    ] {
        assert!(RUN_FILE.contains(from), "{from}");
        let e = crate::run::runfile::parse(&RUN_FILE.replace(from, to)).unwrap_err();
        println!("C8 refused: {e}");
        assert!(e.contains(why), "{to}: {e}");
    }
    let flat = "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.5\npoints = 17\n[initial_data]\nkind = \"flat\"\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n";
    assert!(crate::run::runfile::parse(&flat.replace("eta = 2.0", "eta = 2.0\nmu_l = 4.0")).unwrap_err().contains("[gauge] mu_l"));
    assert!(crate::run::runfile::parse(&format!("{flat}[[observe]]\nkind = \"gw_spectrum\"\nevery = 0.5\n")).is_err());
}

/// The reproduction's production run files (verification/scalar-induced-gw/runs) read and describe themselves.
#[test]
fn study_run_files_parse() {
    for text in [
        include_str!("../../../../verification/scalar-induced-gw/runs/sigw_n256_a1e-6.toml"),
        include_str!("../../../../verification/scalar-induced-gw/runs/sigw_n256_a1e-3.toml"),
        include_str!("../../../../verification/scalar-induced-gw/runs/sigw_n512_a1e-6.toml"),
        include_str!("../../../../verification/scalar-induced-gw/runs/sigw_n256_a1e-3_film.toml"),
    ] {
        let rf = crate::run::runfile::parse(text).unwrap();
        println!("C9 {}", crate::run::runner::describe(&rf));
    }
}
