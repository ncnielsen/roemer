//! Plane waves of the vector fields with mass, or with the constraints broken, evolved together with the spacetime (Z4c, periodic, amplitude 1e-6 so
//! that gravity's answer, of order 1e-12, stays out of sight): fourth order against the exact solution. The light field without cleaning, the scalar
//! fields and the massive field on a stored background have such tests already.

use super::proca::ProcaField;
use crate::spacetime::matter::{Matter, MaxwellCleaning};
use crate::spacetime::z4c::{Lapse, Shift, Z4cParams, Z4C_FIELDS};
use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::f64::consts::PI;
use std::sync::Arc;

const A: f64 = 1e-6;

/// The largest error over all fields and points, relative to the wave's amplitude, at time `t` on a periodic box of side 1.
fn error(n: usize, t: f64, matter: Arc<dyn Matter>, exact: &dyn Fn(f64, [f64; 3]) -> Vec<f64>) -> f64 {
    let (h, nm) = (1.0 / n as f64, matter.field_names().len());
    let mut g = Z4cGrid::new_with_matter(n, h, Z4cBoundary::Periodic, matter);
    g.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
    let nf = Z4C_FIELDS + nm;
    let points: Vec<[f64; 3]> = (0..n.pow(3)).map(|p| g.point(p / (n * n), (p / n) % n, p % n)).collect();
    for (row, x) in g.raw_mut().chunks_exact_mut(nf).zip(&points) {
        row[Z4C_FIELDS..].copy_from_slice(&exact(0.0, *x));
    }
    let params = Z4cParams::default().with_damping(0.02, 0.0).with_lapse(Lapse::Harmonic).with_shift(Shift::Frozen);
    let steps = (t / (0.2 * h)).round() as usize;
    for _ in 0..steps {
        g.step_rk4(t / steps as f64, &params, 0.0);
    }
    let mut worst = 0.0f64;
    for (row, x) in g.raw().chunks_exact(nf).zip(&points) {
        for (got, want) in row[Z4C_FIELDS..].iter().zip(exact(t, *x)) {
            worst = worst.max((got - want).abs());
        }
    }
    worst / A
}

fn fourth_order(name: &str, e: [f64; 2]) {
    let order = (e[0] / e[1]).log2();
    println!("{name}: {:.2e} {:.2e}, order {order:.2}", e[0], e[1]);
    assert!((3.6..4.6).contains(&order), "{name}: {e:?}, order {order:.2}");
}

/// The massive complex field: A_i = e_i cos θ, θ = k·x − ωt + δ, ω² = k² + μ², with e neither along nor across k; then the Lorenz condition
/// ∂_a A^a = 0 gives Φ = (k·e/ω) cos θ, and F = dA gives E = (k Φ₀ − ω e) sin θ and curl A = −k × e sin θ (the conventions of Zilhão, Witek &
/// Cardoso 2015, arXiv:1505.00797: Φ = −n^a A_a, E_i = F_ab n^b). The imaginary part is another such wave.
#[test]
fn a_massive_vector_wave_with_gravity() {
    let mu = 5.0;
    let exact = move |t: f64, x: [f64; 3]| {
        let mut v = vec![0.0; 22];
        for (c, k, e, delta) in [(0usize, [1.0, 1.0, 0.0], [0.6, -0.2, 0.7], 0.3), (1, [0.0, 1.0, -1.0], [0.5, 0.4, 0.3], 1.1)] {
            let k = k.map(|k| 2.0 * PI * k);
            let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
            let w = (dot(k, k) + mu * mu).sqrt();
            let (sin, cos) = (dot(k, x) - w * t + delta).sin_cos();
            let phi = dot(k, e) / w;
            v[c] = A * phi * cos;
            for i in 0..3 {
                let (p, q) = ((i + 1) % 3, (i + 2) % 3);
                v[2 + 3 * c + i] = A * e[i] * cos;
                v[8 + 3 * c + i] = A * (k[i] * phi - w * e[i]) * sin;
                v[14 + 3 * c + i] = -A * (k[p] * e[q] - k[q] * e[p]) * sin;
            }
        }
        v
    };
    fourth_order("massive vector field", [12, 24].map(|n| error(n, 0.2, Arc::new(ProcaField::new(mu, 1.0)), &exact)));
}

/// Light with cleaning and a divergence. In flat space ∂_t E = −∇Ψ and ∂_t Ψ = −∇·E − κΨ for a field without curl, and the same for B and φ
/// (Palenzuela, Lehner & Yoshida 2010, arXiv:0911.3889, eqs 23–30). E = k̂ a cos θ and Ψ = p sin θ, θ = k·x, give a′ = −kp, p′ = ka − κp:
/// a = e^(−κt/2) (cos wt + κ/(2w) sin wt), p = e^(−κt/2) (k/w) sin wt, w² = k² − κ²/4. A true light wave runs on top and must not notice.
#[test]
fn a_light_wave_with_a_divergence_and_cleaning() {
    let kappa = 3.0;
    let exact = move |t: f64, x: [f64; 3]| {
        let kk = 2.0 * PI * 2f64.sqrt();
        let s = std::f64::consts::FRAC_1_SQRT_2;
        let along = 2.0 * PI * (x[0] + x[1]);
        let w = (kk * kk - 0.25 * kappa * kappa).sqrt();
        let fall = (-0.5 * kappa * t).exp();
        let a = A * fall * ((w * t).cos() + 0.5 * kappa / w * (w * t).sin()) * along.cos();
        let p = A * fall * kk / w * (w * t).sin() * along.sin();
        let light = A * (along - kk * t + 0.4).cos();
        // E = k̂ a + z light, B = 0.6 k̂ a + (k̂ × z) light
        vec![s * a, s * a, light, 0.6 * s * a + s * light, 0.6 * s * a - s * light, 0.0, p, 0.6 * p]
    };
    let e = |n: usize| error(n, 0.2, Arc::new(MaxwellCleaning::new(kappa)), &exact);
    fourth_order("light with cleaning", [12, 24].map(e));
}
