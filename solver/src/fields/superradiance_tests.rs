use super::*;
use crate::fields::proca::{P_E, P_PHI};
use crate::spacetime::gh::data::metric_derivatives;

/// Schwarzschild in Kerr–Schild coordinates: α = (1 + 2M/r)^{−1/2}, K = 2Mα³(1 + 3M/r)/r²; and for Kerr the first derivatives
/// of α and β^i against differences of the functions themselves.
#[test]
fn background_of_kerr_schild() {
    for (ks, x) in [(KerrSchild::schwarzschild(1.0), [1.3, 0.7, -0.9]), (KerrSchild { mass: 1.0, spin: 0.9, position: [0.0; 3], velocity: [0.0; 3] }, [1.4, -0.8, 0.6])] {
        let at = |y: [f64; 3]| {
            let d = metric_derivatives(&ks, 0.0, y);
            Background::new(&metric(&ks, y), &[d[1], d[2], d[3]])
        };
        let b = at(x);
        if ks.spin == 0.0 {
            let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2] as f64).sqrt();
            let al = (1.0 + 2.0 / r).powf(-0.5);
            let k = 2.0 * al.powi(3) * (1.0 + 3.0 / r) / (r * r);
            assert!((b.alpha - al).abs() < 1e-12 && (b.ktr - k).abs() < 1e-9, "{} {al}, {} {k}", b.alpha, b.ktr);
        }
        for k in 0..3 {
            let e = 1e-3;
            let s = |m: f64| {
                let mut y = x;
                y[k] += m * e;
                at(y)
            };
            let (p1, m1, p2, m2) = (s(1.0), s(-1.0), s(2.0), s(-2.0));
            let dd = |f: &dyn Fn(&Background) -> f64| (8.0 * (f(&p1) - f(&m1)) - (f(&p2) - f(&m2))) / (12.0 * e);
            assert!((dd(&|b| b.alpha) - b.dalpha[k]).abs() < 1e-9);
            for i in 0..3 {
                assert!((dd(&|b| b.beta[i]) - b.dbeta[k][i]).abs() < 1e-9);
            }
        }
    }
}

/// A transverse massive plane wave on flat space, a_y = e^{i(kx − ωt)}, ω² = k² + μ²: fourth order; its energy is constant.
#[test]
fn massive_plane_wave_converges_at_fourth_order() {
    let (k, mu) = (2.0 * std::f64::consts::PI, 4.0);
    let w = f64::sqrt(k * k + mu * mu);
    let field = ProcaField::new(mu, 1.0);
    let kernel = ProcaKernel(field.clone());
    let wave = |x: f64, t: f64, u: &mut [f64]| {
        u.copy_from_slice(&flat());
        let (s, c) = (k * x - w * t).sin_cos();
        u[P_A + 1] = c;
        u[P_A + 4] = s;
        u[P_E + 1] = -w * s; // E = −∂_t a
        u[P_E + 4] = w * c;
        u[P_B + 2] = -k * s; // b_z = ∂_x a_y
        u[P_B + 5] = k * c;
    };
    let mut err = Vec::new();
    for n in [16usize, 32, 64] {
        let h = 1.0 / n as f64;
        let mut g = GhGrid::new_box([n, 1, 1], h).with_fields(flat());
        g.fill_with(|x, u| wave(x[0], 0.0, u));
        let e0 = energy_and_spin(&g, &field, |_| true)[0];
        for _ in 0..4 * n {
            g.step_kernel_with(0.25 * h, &kernel, 0.0, |_, _| {});
        }
        let mut e = 0.0f64;
        let mut want = vec![0.0; NF];
        for i in 0..n {
            wave(g.point(i, 0, 0)[0], 1.0, &mut want);
            e = e.max(g.at(i, 0, 0).iter().zip(&want).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max));
        }
        let drift = energy_and_spin(&g, &field, |_| true)[0] / e0 - 1.0;
        assert!(drift.abs() < 10.0 * e, "the energy changed by {drift}");
        assert!(g.at(0, 0, 0)[P_PHI].abs() < 1e-12);
        err.push(e);
    }
    let o: Vec<f64> = err.windows(2).map(|p| (p[0] / p[1]).log2()).collect();
    println!("plane wave: {err:?}, orders {o:?}");
    assert!(o.iter().all(|v| (3.7..4.4).contains(v)), "{o:?}");
}

/// The amplitude of a ∝ (1, i, 0) e^{−r/r₀} e^{−iωt} set on a tree gives back ω.
#[test]
fn amplitude_gives_the_frequency() {
    let (wr, wi, dt) = (0.359, 2.4e-4, 1.6);
    let c: Vec<[f64; 2]> = (0..20)
        .map(|k| {
            let t = k as f64 * dt;
            let mut tree = GhTree::nested_with(25, 2.0, 2, [0.0; 3], crate::spacetime::gh::GhBoundary::Fixed, &flat()).unwrap();
            tree.fill_with(|x, u| {
                u.copy_from_slice(&flat());
                let f = (wi * t - (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt() / 6.25).exp();
                let (s, c) = (-wr * t).sin_cos();
                (u[P_A], u[P_A + 3], u[P_A + 1], u[P_A + 4]) = (f * c, f * s, -f * s, f * c);
            });
            amplitude_tree(&tree, 6.25, 3.0)
        })
        .collect();
    let w = single_mode(&c, dt);
    assert!((w[0] - wr).abs() < 1e-10 && (w[1] - wi).abs() < 1e-10, "{w:?}");
}
