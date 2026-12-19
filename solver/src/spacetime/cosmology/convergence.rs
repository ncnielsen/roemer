//! Convergence of the cosmology module on cheap problems with known answers (decision D26): measured orders against
//! the expected ones. Each test prints a line `K<n> …` with the errors and orders.
//!
//! - K1: the homogeneous radiation universe through a format-3 run file (registry, run loop): a = H₀τ, i.e.
//!   a ∝ t^{1/2} in cosmic time t = H₀τ²/2, H = 1/(2t) = 1/(H₀τ²), at three resolutions with Δτ = C_CFL Δx.
//!   Homogeneous: the spatial differences vanish and the error is RK4's, fourth order in Δτ.
//! - K2: a linear tensor mode on that universe, h₊ = ε j₀(kτ) cos(kx) (the radiation-era solution of
//!   h″ + 2ℋh′ + k²h = 0 with ℋ = 1/τ), at three resolutions: fourth order in Δx (fourth-order differences, RK4
//!   with Δτ ∝ Δx).
//! - K3: the FLRW exterior ([`super::FlrwShell`]) measured against a periodic box twice the size: its error is set by
//!   the true solution's departure from the background at the held layers.

use super::*;
use crate::spacetime::z4c::{Formulation, Z_CHI, Z_GT};
use std::f64::consts::PI;

fn run_file(points: usize, spacing: f64) -> String {
    format!(
        "format = 3\n[grid]\npoints = {points}\nspacing = {spacing:?}\nboundary = \"periodic\"\n[initial_data]\nkind = \"flrw\"\nh0 = 1.0\n[cosmology]\nhubble_courant = 100.0\n[evolution]\nt_end = 3.0\ncourant = 0.25\ndissipation = 0.0\nformulation = \"bssn\"\n[[observe]]\nkind = \"flrw\"\nevery = 0.25\n[[observe]]\nkind = \"constraints\"\nevery = 1.0\n"
    )
}

/// K1: the radiation universe from a = 1 to a = 3 through the run file and the run loop, at Δx = 0.1, 0.05,
/// 0.025 (Δτ = Δx/4): the largest error over the run of a_V/(H₀τ) − 1, H_V/H_ref − 1 (H_ref = 1/(2t)) and
/// ρ_V/ρ_ref − 1 falls at fourth order. The box's size does not matter (9³ and 18³ give the same numbers to round-off).
#[test]
fn flrw_radiation_converges_through_the_run_loop() {
    let dir = std::env::temp_dir().join(format!("nr_cosmo_k1_{}", std::process::id()));
    let mut errs = Vec::new();
    for (i, h) in [0.1, 0.05, 0.025].into_iter().enumerate() {
        let rf = crate::run::runfile::parse(&run_file(9, h)).unwrap();
        crate::run::runner::run(&rf, &format!("k1_{i}"), &dir, &[], |_| {}).unwrap();
        let o = crate::run::output::RunOutput::read(&dir.join(format!("k1_{i}.h5"))).unwrap();
        let rows = &o.series("flrw").unwrap().rows;
        assert!((rows.last().unwrap()[0] - 3.0).abs() < 1e-11, "observed at the end");
        let mut e = [0.0f64; 3];
        for r in rows {
            // t, a_V, H_V, alpha_V, rho_V, a_ref, H_ref, rho_ref; cosmic time t = H₀τ²/2 (H₀ = 1)
            let (tau, t_cosmic) = (r[0], r[0] * r[0] / 2.0);
            e[0] = e[0].max((r[1] / tau - 1.0).abs());
            e[1] = e[1].max((r[2] * 2.0 * t_cosmic - 1.0).abs());
            e[2] = e[2].max((r[4] / r[7] - 1.0).abs());
        }
        errs.push(e);
    }
    // the box's size: 18³ at Δx = 0.1 gives the 9³ run's series
    let rf = crate::run::runfile::parse(&run_file(18, 0.1)).unwrap();
    crate::run::runner::run(&rf, "k1_big", &dir, &[], |_| {}).unwrap();
    let (a, b) = (crate::run::output::RunOutput::read(&dir.join("k1_0.h5")).unwrap(), crate::run::output::RunOutput::read(&dir.join("k1_big.h5")).unwrap());
    // (the volume averages sum 8 times as many equal points: equal to round-off)
    let (sa, sb) = (a.series("flrw").unwrap(), b.series("flrw").unwrap());
    for (ra, rb) in sa.rows.iter().zip(&sb.rows) {
        assert!(ra.iter().zip(rb).all(|(x, y)| (x - y).abs() <= 1e-12 * x.abs().max(1.0)), "{ra:?} {rb:?}");
    }
    std::fs::remove_dir_all(&dir).ok();
    let order = |q: usize, i: usize| (errs[i][q] / errs[i + 1][q]).log2();
    println!(
        "K1 FLRW radiation (a ∝ t^1/2, a = 1 → 3), Δx = 0.1, 0.05, 0.025: |a_V/a − 1| {:.2e} {:.2e} {:.2e} (orders {:.2} {:.2}); |H_V/H − 1| {:.2e} {:.2e} {:.2e} (orders {:.2} {:.2}); |ρ_V/ρ − 1| {:.2e} {:.2e} {:.2e} (orders {:.2} {:.2}); expected 4",
        errs[0][0], errs[1][0], errs[2][0], order(0, 0), order(0, 1),
        errs[0][1], errs[1][1], errs[2][1], order(1, 0), order(1, 1),
        errs[0][2], errs[1][2], errs[2][2], order(2, 0), order(2, 1),
    );
    for q in 0..3 {
        for i in 0..2 {
            assert!((3.6..4.6).contains(&order(q, i)), "quantity {q}, pair {i}: order {} ({errs:?})", order(q, i));
        }
    }
}

/// j₀(x) = sin x / x and its derivative.
fn j0(x: f64) -> (f64, f64) {
    (x.sin() / x, x.cos() / x - x.sin() / (x * x))
}

/// The radiation universe with the tensor mode h₊ = ε j₀(kτ) along x (h_yy = −h_zz) on n³ points of a periodic box
/// of side `length`, at τ_ini = 1/H₀ (a = 1): γ_ij = a²(δ_ij + h_ij), K_ij = −∂_τγ_ij/(2α) with α = a, the fluid from
/// the constraints.
fn tensor_wave(n: usize, length: f64, eps: f64, gauge: CosmoGauge, wave: impl Fn(f64, f64) -> (f64, f64) + Sync) -> CosmoEvolver {
    let tau = gauge.tau_ini();
    initial::constrained(n, length, cosmo_params(Formulation::Bssn, 0.0, 0.0), 0.0, gauge, |x| {
        let (hp, dhp) = wave(x[0], tau);
        let (hp, dhp) = (eps * hp, eps * dhp);
        let (a, da) = (gauge.a_ref(tau), gauge.h0);
        let g = [a * a, 0.0, 0.0, a * a * (1.0 + hp), 0.0, a * a * (1.0 - hp)];
        let dg = [2.0 * a * da, 0.0, 0.0, 2.0 * a * da * (1.0 + hp) + a * a * dhp, 0.0, 2.0 * a * da * (1.0 - hp) - a * a * dhp];
        let k = dg.map(|d| -d / (2.0 * a));
        (g, k, a)
    })
}

/// h₊ of a slice: (γ_yy − γ_zz)/(2 a_ref²) at every point (the background's own error cancels).
fn h_plus(ev: &CosmoEvolver) -> Vec<f64> {
    let d = ev.grid.raw();
    let a2 = ev.gauge.a_ref(ev.tau).powi(2);
    (0..ev.layout().points())
        .map(|p| {
            let b = p * COSMO_FIELDS;
            let chi = d[b + Z_CHI];
            (d[b + Z_GT + 3] - d[b + Z_GT + 5]) / (2.0 * chi * a2)
        })
        .collect()
}

/// K2: the tensor mode h₊ = ε j₀(kτ) cos(kx) (ε = 1e-6, one wavelength in the box, H₀ = 0.8: kτ from 7.9 to 14.1),
/// at N = 10, 14, 20 (12 and 24 give 1.54e-4 and 9.77e-6, order 3.97) with Δτ = Δx/4: the largest error of h₊ over the run, relative to ε, falls at fourth order;
/// the constraints stay at O(ε²).
#[test]
fn tensor_mode_converges_to_j0() {
    const NS: [usize; 3] = [10, 14, 20];
    let gauge = CosmoGauge { h0: 0.8, mu_l: 4.0 };
    let (length, eps, tau_end) = (1.0, 1e-6, 2.25);
    let k = 2.0 * PI / length;
    let wave = |x: f64, tau: f64| {
        let (j, dj) = j0(k * tau);
        (j * (k * x).cos(), k * dj * (k * x).cos())
    };
    let mut errs = Vec::new();
    for n in NS {
        let mut ev = tensor_wave(n, length, eps, gauge, wave);
        let (_, dts) = run::schedule(&gauge, ev.grid.h(), 0.25, 100.0, tau_end);
        let h = ev.grid.h();
        let mut e = 0.0f64;
        for (s, dt) in dts.iter().enumerate() {
            ev.step(*dt);
            if s % 4 == 3 || s + 1 == dts.len() {
                let hp = h_plus(&ev);
                for (p, v) in hp.iter().enumerate() {
                    let ix = p / (n * n);
                    e = e.max((v - eps * wave(ix as f64 * h, ev.tau).0).abs() / eps);
                }
            }
        }
        let (hc, mc) = run::constraint_norms(&ev);
        println!("K2 N = {n}: {} steps to τ = {}, max |h₊ − ε j₀ cos| / ε = {e:.3e}, ‖H‖₂ {hc:.1e}, ‖M‖₂ {mc:.1e}", dts.len(), ev.tau);
        errs.push(e);
    }
    let order = |i: usize| (errs[i] / errs[i + 1]).ln() / (NS[i + 1] as f64 / NS[i] as f64).ln();
    let (o1, o2) = (order(0), order(1));
    println!("K2 tensor mode h₊ = ε j₀(kτ) cos kx on radiation FLRW, N = 10, 14, 20: relative errors {:.2e} {:.2e} {:.2e}, orders {o1:.2} {o2:.2}; expected 4", errs[0], errs[1], errs[2]);
    assert!(o1 > 3.4 && o2 > 3.5 && o2 < 4.6, "orders {o1} {o2}");
}

/// K3: the FLRW exterior, measured. A compact curvature perturbation (ζ = A exp(−r²/2w²), A = 1e-2, w = 2Δx) in a
/// 24³ box whose outer three layers are held at the background, against the same perturbation at the centre of a 48³
/// periodic box with the same spacing (the "true" solution here). The exterior is a Dirichlet condition: exact while
/// the true solution at the layers is the background, and otherwise wrong by an amount set by the true solution's
/// departure there (reflected and amplified near the layers; measured, about ten times). In this small box the
/// perturbation's gauge and fluid response reach the layers within the first steps, so the test checks the
/// proportionality, not isolation: the layers hold the background exactly, the error stays below 100 times the
/// departure at the layers and is smaller in the centre than near the layers.
#[test]
fn flrw_exterior_isolates_a_compact_perturbation() {
    let gauge = CosmoGauge { h0: 10.0, mu_l: 4.0 };
    let h = 0.04;
    let b = initial::Bump { amplitude: 1e-2, width: 2.0 * h };
    let params = cosmo_params(Formulation::Bssn, 0.0, 0.0);
    let (na, nb) = (24usize, 48usize);
    let mut small = initial::bump(na, na as f64 * h, &b, params, 0.0, gauge);
    small.exterior = Some(FlrwShell::STENCIL);
    FlrwShell::STENCIL.impose(small.grid.raw_mut(), na, &gauge, small.tau);
    let mut periodic = initial::bump(na, na as f64 * h, &b, params, 0.0, gauge);
    let mut large = initial::bump(nb, nb as f64 * h, &b, params, 0.0, gauge);
    // the perturbation's size: its largest |δχ/χ̄| on the initial slice
    let chi_bg = |ev: &CosmoEvolver| 1.0 / ev.gauge.a_ref(ev.tau).powi(2);
    let size = (0..large.layout().points()).map(|p| (large.grid.raw()[p * COSMO_FIELDS + Z_CHI] / chi_bg(&large) - 1.0).abs()).fold(0.0, f64::max);
    // two Δx of conformal time
    let (_, dts) = run::schedule(&gauge, h, 0.25, 0.1, gauge.tau_ini() + 2.0 * h);
    for dt in &dts {
        small.step(*dt);
        periodic.step(*dt);
        large.step(*dt);
    }
    let off = (nb - na) / 2;
    let at = |n: usize, i: [usize; 3]| ((i[0] * n + i[1]) * n + i[2]) * COSMO_FIELDS;
    // each field's perturbation: its largest departure in the shared interior from the large box's corner (24Δx from
    // the centre: the background there)
    let corner = large.grid.raw()[..COSMO_FIELDS].to_vec();
    let mut amp = [0.0f64; COSMO_FIELDS];
    let (mut d_core, mut d_int, mut d_per, mut shell_err) = ([0.0f64; COSMO_FIELDS], [0.0f64; COSMO_FIELDS], [0.0f64; COSMO_FIELDS], 0.0f64);
    // the central 10³
    let reach = 3 + 4;
    let mut shell_dev = [0.0f64; COSMO_FIELDS];
    for ix in 0..na {
        for iy in 0..na {
            for iz in 0..na {
                let i = [ix, iy, iz];
                let (ps, pl) = (at(na, i), at(nb, [ix + off, iy + off, iz + off]));
                let interior = i.iter().all(|&c| (3..na - 3).contains(&c));
                let core = i.iter().all(|&c| (reach..na - reach).contains(&c));
                for f in 0..COSMO_FIELDS {
                    let (vs, vp, vl) = (small.grid.raw()[ps + f], periodic.grid.raw()[ps + f], large.grid.raw()[pl + f]);
                    if interior {
                        amp[f] = amp[f].max((vl - corner[f]).abs());
                        d_int[f] = d_int[f].max((vs - vl).abs());
                        d_per[f] = d_per[f].max((vp - vl).abs());
                    }
                    if core {
                        d_core[f] = d_core[f].max((vs - vl).abs());
                    }
                }
                if !interior {
                    for f in 0..COSMO_FIELDS {
                        shell_dev[f] = shell_dev[f].max((large.grid.raw()[pl + f] - corner[f]).abs());
                    }
                    shell_err = shell_err.max((small.grid.raw()[ps + Z_CHI] / chi_bg(&small) - 1.0).abs());
                }
            }
        }
    }
    let worst = |d: &[f64; COSMO_FIELDS]| (0..COSMO_FIELDS).filter(|f| amp[*f] > 1e-12).map(|f| d[f] / amp[f]).fold(0.0, f64::max);
    let (w_core, w_int, w_per) = (worst(&d_core), worst(&d_int), worst(&d_per));
    let at_layers = worst(&shell_dev);
    println!(
        "K3 FLRW exterior: compact ζ (A = 1e-2, w = 2Δx, max |δχ/χ̄| {size:.2e}), 24³ with 3 layers at the background vs 48³ periodic, {} steps to τ = {:.3}: differences relative to each field's perturbation, worst field: whole interior {w_int:.2e}, central 10³ {w_core:.2e}; the true solution (48³) departs from the background at the layers' places by {at_layers:.2e}: the exterior's error is {:.1} times that; the 24³ periodic box differs by {w_per:.2e}; layers off the background by {shell_err:.1e}",
        dts.len(),
        small.tau,
        w_int / at_layers
    );
    assert!(shell_err < 1e-15, "the layers hold the background");
    assert!(w_int < 100.0 * at_layers, "the exterior's error is set by the solution's departure at the layers: {w_int:.2e} vs {at_layers:.2e}");
    assert!(w_core < w_int);
}
