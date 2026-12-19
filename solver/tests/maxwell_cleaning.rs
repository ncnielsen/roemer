//! Divergence cleaning of the Maxwell matter (rotating-light study, item S4): the constraint diagnostics
//! (`maxwell::em_constraints`) and the damped cleaning fields (`matter::MaxwellCleaning`), on periodic
//! flat-space grids coupled to Z4c. Amplitudes are 10⁻⁶ so that the field's back-reaction on the metric
//! (of order A² ≈ 10⁻¹²) stays far below the tolerances.

use numerical_relativity::spacetime::matter::{Matter, Maxwell, MaxwellCleaning};
use numerical_relativity::fields::maxwell::em_constraints;
use numerical_relativity::spacetime::z4c::{Z4cParams, Z4C_FIELDS};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::f64::consts::PI;
use std::sync::Arc;

const N: usize = 16;
const H: f64 = 0.5;
const A: f64 = 1e-6;

/// Flat periodic grid with `matter`, its fields set by `f(x)` (all matter fields of the point).
fn grid(matter: Arc<dyn Matter>, f: impl Fn([f64; 3]) -> Vec<f64>) -> Z4cGrid {
    let nm = matter.field_names().len();
    let mut g = Z4cGrid::new_with_matter(N, H, Z4cBoundary::Periodic, matter);
    g.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
    for ix in 0..N {
        for iy in 0..N {
            for iz in 0..N {
                let v = f(g.point(ix, iy, iz));
                let b = g.index(ix, iy, iz) + Z4C_FIELDS;
                g.raw_mut()[b..b + nm].copy_from_slice(&v);
            }
        }
    }
    g
}

fn max_field(g: &Z4cGrid, f: usize) -> f64 {
    let mut m = 0.0f64;
    for ix in 0..N {
        for iy in 0..N {
            for iz in 0..N {
                m = m.max(g.get(ix, iy, iz, Z4C_FIELDS + f).abs());
            }
        }
    }
    m
}

/// An exact plane wave along (1, 1, 0) (E along z, B = k̂ × E) keeps D_iE^i and D_iB^i at round-off, with
/// plain Maxwell and with cleaning (κ = 1): the discrete divergence of the discrete curl vanishes, and the
/// cleaning fields stay at round-off.
#[test]
fn plane_wave_keeps_divergences_at_round_off() {
    let l = N as f64 * H;
    let k = 2.0 * PI / l;
    let s = std::f64::consts::FRAC_1_SQRT_2;
    let wave = |x: [f64; 3]| {
        let c = A * (k * (x[0] + x[1])).cos();
        [0.0, 0.0, c, s * c, -s * c, 0.0]
    };
    let ks = k * 2f64.sqrt();
    let (dt, steps) = (0.25 * H, 32);
    for (name, matter) in [("Maxwell", Arc::new(Maxwell) as Arc<dyn Matter>), ("Maxwell + cleaning κ = 1", Arc::new(MaxwellCleaning { kappa: 1.0 }))] {
        let nm = matter.field_names().len();
        let mut g = grid(matter, |x| {
            let mut v = wave(x).to_vec();
            v.resize(nm, 0.0);
            v
        });
        let c0 = em_constraints(&g, [0.0; 3], 1e9);
        for _ in 0..steps {
            g.step_rk4(dt, &Z4cParams::default(), 0.0);
        }
        let c = em_constraints(&g, [0.0; 3], 1e9);
        println!("{name}: |D·E| max {:.2e} → {:.2e}, |D·B| max {:.2e} → {:.2e} (scale A k = {:.2e}), |E| max {:.3e}, {} points", c0.div_e_max, c.div_e_max, c0.div_b_max, c.div_b_max, A * ks, c.e_max, c.points);
        assert_eq!(c.points, (N - 4).pow(3));
        for d in [c0.div_e_max, c0.div_b_max, c.div_e_max, c.div_b_max] {
            assert!(d < 1e-12 * A * ks, "{name}: divergence {d:.2e} is not round-off");
        }
        assert!((c.e_max - A).abs() < 0.01 * A, "{name}: the wave lost amplitude");
        if nm == 8 {
            let (psi, phi) = (max_field(&g, 6), max_field(&g, 7));
            println!("  cleaning fields: |Ψ| max {psi:.2e}, |φ| max {phi:.2e}");
            assert!(psi < 1e-12 * A && phi < 1e-12 * A);
        }
    }
}

/// A deliberately divergent field, E_x = A cos kx and B_x = ½A cos kx (curl-free, D·E = −kA sin kx), with
/// Ψ = φ = 0. With D the fourth-order derivative's eigenvalue k̃ = (8 sin kh − sin 2kh)/(6h), the
/// semi-discrete system is a′ = −k̃ p, p′ = k̃ a − κ p (E_x = a cos kx, Ψ = p sin kx), so
/// a(t) = a₀ e^{−κt/2} (cos ωt + κ/(2ω) sin ωt), ω = (k̃² − κ²/4)^{1/2}: the violation oscillates and its
/// envelope falls as e^{−κt/2}. The grid follows this to the time-stepping error, the diagnostic reads
/// max|D·E| = k̃|a|, and without cleaning (plain Maxwell) the violation stays.
#[test]
fn divergent_field_is_damped_at_the_expected_rate() {
    let l = N as f64 * H;
    let k = 2.0 * PI / l;
    let kt = (8.0 * (k * H).sin() - (2.0 * k * H).sin()) / (6.0 * H);
    let (dt, steps) = (0.125 * H, 128);
    let t = dt * steps as f64;
    let exact = |a0: f64, kappa: f64| {
        let w = (kt * kt - 0.25 * kappa * kappa).sqrt();
        a0 * (-0.5 * kappa * t).exp() * ((w * t).cos() + 0.5 * kappa / w * (w * t).sin())
    };
    // amplitude of cos kx in field f
    let amp = |g: &Z4cGrid, f: usize| {
        let (mut s, mut c) = (0.0, 0.0);
        for ix in 0..N {
            let w = (k * g.point(ix, 0, 0)[0]).cos();
            s += w * g.get(ix, 3, 5, Z4C_FIELDS + f);
            c += w * w;
        }
        s / c
    };
    for kappa in [0.0, 0.5, 1.0] {
        let mut g = grid(Arc::new(MaxwellCleaning { kappa }), |x| {
            let c = A * (k * x[0]).cos();
            vec![c, 0.0, 0.0, 0.5 * c, 0.0, 0.0, 0.0, 0.0]
        });
        let c0 = em_constraints(&g, [0.0; 3], 1e9);
        assert!((c0.div_e_max - kt * A).abs() < 1e-9 * kt * A, "diagnostic: {:.6e} vs k̃A = {:.6e}", c0.div_e_max, kt * A);
        assert!((c0.div_b_max - 0.5 * kt * A).abs() < 1e-9 * kt * A);
        for _ in 0..steps {
            g.step_rk4(dt, &Z4cParams::default(), 0.0);
        }
        let c = em_constraints(&g, [0.0; 3], 1e9);
        let (ae, ab) = (amp(&g, 0), amp(&g, 3));
        let (xe, xb) = (exact(A, kappa), exact(0.5 * A, kappa));
        println!(
            "κ = {kappa}: t = {t}, E_x amplitude {ae:+.8e} (exact {xe:+.8e}), B_x {ab:+.8e} (exact {xb:+.8e}); envelope e^(−κt/2) = {:.4e}; max|D·E| {:.3e} → {:.3e}, max|D·B| {:.3e} → {:.3e}",
            (-0.5 * kappa * t).exp(),
            c0.div_e_max,
            c.div_e_max,
            c0.div_b_max,
            c.div_b_max
        );
        assert!((ae - xe).abs() < 1e-6 * A, "κ = {kappa}: E amplitude {ae:.8e} vs exact {xe:.8e}");
        assert!((ab - xb).abs() < 1e-6 * A, "κ = {kappa}: B amplitude {ab:.8e} vs exact {xb:.8e}");
        // the diagnostic follows the amplitude: max|D·E| = k̃ |a| (the grid has a point with |sin kx| = 1)
        assert!((c.div_e_max - kt * ae.abs()).abs() < 1e-6 * kt * A);
        assert!((c.div_b_max - kt * ab.abs()).abs() < 1e-6 * kt * A);
        // and the envelope bound holds: |a| ≤ a₀ e^{−κt/2} (1 + κ/2ω)
        let w = (kt * kt - 0.25 * kappa * kappa).sqrt();
        assert!(ae.abs() <= A * (-0.5 * kappa * t).exp() * (1.0 + 0.5 * kappa / w) * (1.0 + 1e-6));
    }
    // plain Maxwell: the violation stays (∂_t D·E = D·curl B = 0)
    let mut g = grid(Arc::new(Maxwell), |x| {
        let c = A * (k * x[0]).cos();
        vec![c, 0.0, 0.0, 0.5 * c, 0.0, 0.0]
    });
    let c0 = em_constraints(&g, [0.0; 3], 1e9);
    for _ in 0..steps {
        g.step_rk4(dt, &Z4cParams::default(), 0.0);
    }
    let c = em_constraints(&g, [0.0; 3], 1e9);
    println!("plain Maxwell: max|D·E| {:.6e} → {:.6e}", c0.div_e_max, c.div_e_max);
    assert!((c.div_e_max - c0.div_e_max).abs() < 1e-9 * c0.div_e_max);
}

/// The region of the diagnostic: a ball about `centre`, the two outer layers left out.
#[test]
fn diagnostic_region() {
    let g = grid(Arc::new(Maxwell), |_| vec![A, 0.0, 0.0, 0.0, 0.0, 0.0]);
    let all = em_constraints(&g, [0.0; 3], 1e9);
    assert_eq!(all.points, (N - 4).pow(3));
    assert!(all.div_e_max < 1e-15 * A, "constant field: round-off only");
    assert!((all.e_max - A).abs() < 1e-20 && (all.e_rms - A).abs() < 1e-18);
    let c = [4.0, 4.0, 4.0];
    let ball = em_constraints(&g, c, 1.01 * H);
    assert_eq!(ball.points, 7, "the centre and its six neighbours");
    assert!(all.relative_to(1.0) < 1e-15);
}
