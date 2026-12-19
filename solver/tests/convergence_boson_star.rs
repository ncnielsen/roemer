//! Convergence of the complex scalar field's evolution equations (boson stars) on exact solutions (D30; convergence
//! audit of 19 Dec 2026, gap 5):
//!
//! - the exact stationary boson star: φ = A(r) e^{i(ωt + phase)} on a static metric, so every field of the star
//!   rotates at ω: ∂_t X_R = −ω X_I, ∂_t X_I = ω X_R for X = φ, Π, Ψ_i (the code's sign, Liebling & Palenzuela eq. 32:
//!   ∂_t φ = iωφ; with the opposite convention φ ∝ e^{−iωt} it reads ∂_t φ = −iωφ). The right-hand side computed on the
//!   grid against this, at n = 41, 61 (the port of Proca's `right_hand_side_rotates_the_star`); expected 4.
//! - a massive Klein–Gordon plane wave on flat periodic space, φ = A e^{i(kx − ωt)} with ω² = k² + 1 (mini potential,
//!   μ = 1), evolved coupled to Z4c for a quarter period at n = 16, 32; expected 4. A = 10⁻⁶: the field's stress-energy (A²)
//!   changes the metric far below the truncation error.
//!
//! `cargo test --release -p numerical-relativity --test convergence_boson_star -- --nocapture`

use numerical_relativity::initial_data::boson_star::{BosonStar, BosonStarData, PlacedStar, SolveOptions, Superposition};
use numerical_relativity::fields::complex_scalar::{ComplexScalarField, Potential, CS_FIELDS, CS_PHI, CS_PI, CS_PSI};
use numerical_relativity::spacetime::z4c::{Z4cParams, Z4C_FIELDS};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::f64::consts::PI;
use std::sync::Arc;

/// The stable mini boson star A_ctr = 0.07 (the star of `boson_star::tests::stable_star_stays_in_equilibrium`):
/// the right-hand side of the field equations against the rotation at ω, within r ≤ 6 on a box of half-width 8.
#[test]
fn right_hand_side_rotates_the_boson_star() {
    let st = Arc::new(BosonStar::solve(Potential::Mini, 0.07, SolveOptions::default()).unwrap());
    let w = st.omega;
    let mut res = Vec::new();
    for n in [41usize, 61] {
        let h = 16.0 / (n - 1) as f64;
        let mut g = Z4cGrid::new_with_matter(n, h, Z4cBoundary::Sommerfeld, Arc::new(ComplexScalarField::new(Potential::Mini)));
        BosonStarData::new(vec![PlacedStar { star: st.clone(), position: [0.0; 3], velocity: [0.0; 3], phase: 0.4 }], Superposition::Plain).unwrap().fill_grid(&mut g, [0.0; 3]);
        let rhs = g.rhs(&Z4cParams::default(), 0.0);
        let stride = g.raw().len() / n.pow(3);
        assert_eq!(stride, Z4C_FIELDS + CS_FIELDS);
        let (mut err, mut scale) = (0.0f64, 0.0f64);
        for ix in 4..n - 4 {
            for iy in 4..n - 4 {
                for iz in 4..n - 4 {
                    let x = g.point(ix, iy, iz);
                    if (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt() > 6.0 {
                        continue;
                    }
                    let b = g.index(ix, iy, iz) + Z4C_FIELDS;
                    let f = &g.raw()[b..b + CS_FIELDS];
                    let d = &rhs[b..b + CS_FIELDS];
                    // (real part, imaginary part, components): φ, Π, Ψ_i
                    for (re, im, len) in [(CS_PHI, CS_PHI + 1, 1), (CS_PI, CS_PI + 1, 1), (CS_PSI, CS_PSI + 3, 3)] {
                        for i in 0..len {
                            err = err.max((d[re + i] + w * f[im + i]).abs()).max((d[im + i] - w * f[re + i]).abs());
                            scale = scale.max((w * f[im + i]).abs()).max((w * f[re + i]).abs());
                        }
                    }
                }
            }
        }
        res.push((h, err, scale));
    }
    let order = (res[0].1 / res[1].1).ln() / (res[0].0 / res[1].0).ln();
    println!(
        "boson star (mini, A_ctr = 0.07, omega = {w:.5}): |d_t X - i omega X| {:.2e} -> {:.2e} (scale {:.2e}), n = 41/61, order {order:.2} (expected 4)",
        res[0].1, res[1].1, res[0].2
    );
    assert!(order > 3.5, "the right-hand side's error falls at order {order:.2}");
    assert!(res[1].1 < 1e-3 * res[1].2);
}

/// The Klein–Gordon plane wave on a periodic box of side 1 with n points per side, a quarter period (the cube's 3D
/// right-hand side costs about 40 s at n = 32 for a whole one): the largest error of φ_R, φ_I relative to A.
fn plane_wave_error(n: usize) -> f64 {
    let (amp, k) = (1e-6, 2.0 * PI);
    let w = (k * k + 1.0f64).sqrt();
    let field = move |x: [f64; 3], t: f64| {
        let ph = k * x[0] - w * t;
        let (s, c) = ph.sin_cos();
        // φ = A e^{iph}: φ_R = A cos, φ_I = A sin; Π = ∂_t φ (α = 1, β = 0); Ψ_x = ∂_x φ
        let mut v = [0.0; CS_FIELDS];
        v[CS_PHI] = amp * c;
        v[CS_PHI + 1] = amp * s;
        v[CS_PI] = amp * w * s;
        v[CS_PI + 1] = -amp * w * c;
        v[CS_PSI] = -amp * k * s;
        v[CS_PSI + 3] = amp * k * c;
        v
    };
    let h = 1.0 / n as f64;
    let mut g = Z4cGrid::new_with_matter(n, h, Z4cBoundary::Periodic, Arc::new(ComplexScalarField::new(Potential::Mini)));
    g.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
    for ix in 0..n {
        for iy in 0..n {
            for iz in 0..n {
                let v = field(g.point(ix, iy, iz), 0.0);
                let b = g.index(ix, iy, iz) + Z4C_FIELDS;
                g.raw_mut()[b..b + CS_FIELDS].copy_from_slice(&v);
            }
        }
    }
    let params = Z4cParams::default().with_damping(0.0, 0.0).with_gauge(numerical_relativity::spacetime::z4c::Gauge::frozen());
    let dt = 0.25 * h;
    let steps = (0.5 * PI / w / dt).round() as usize;
    for _ in 0..steps {
        g.step_rk4(dt, &params, 0.0);
    }
    let t = steps as f64 * dt;
    let mut err = 0.0f64;
    for ix in 0..n {
        for iy in 0..n {
            for iz in 0..n {
                let ex = field(g.point(ix, iy, iz), t);
                let b = g.index(ix, iy, iz) + Z4C_FIELDS;
                for c in [CS_PHI, CS_PHI + 1] {
                    err = err.max((g.raw()[b + c] - ex[c]).abs());
                }
            }
        }
    }
    err / amp
}

/// The Klein–Gordon plane wave converges at 4th order (n = 16, 32; seconds).
#[test]
fn klein_gordon_plane_wave_converges() {
    let (e1, e2) = (plane_wave_error(16), plane_wave_error(32));
    let order = (e1 / e2).log2();
    println!("Klein-Gordon plane wave (mini, k = 2 pi, omega^2 = k^2 + 1, a quarter period), n = 16/32: relative error {e1:.3e} -> {e2:.3e}, order {order:.2} (expected 4)");
    assert!(order > 3.5, "order {order:.2}");
}
