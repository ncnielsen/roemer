//! Differences of sixth order ([`GhGrid::set_sixth_order`]): the criteria S1, S2, S3 and S6 of
//! `verification/sixth-order-0.20/PLAN.md`, and the refusals.

use super::Excision;
use super::data::{self, GaugeWave, KerrSchild, Spacetime};
use super::equations::{G, GhParams, H, NF, SYM3};
use super::grid::{GhBoundary, GhGrid, PointDerivs, SIXTH_ORDER};
use super::testbeds::{GhTestbed, initial_grid};
use super::tree::GhTree;
use std::f64::consts::PI;

/// The settings of check 8.
fn params() -> GhParams {
    GhParams {
        gamma0: 1.0,
        ..GhParams::default()
    }
}

fn sixth(mut g: GhGrid) -> GhGrid {
    g.set_sixth_order(true).unwrap();
    g
}

/// The root mean square error of one derivative, and the largest value of all those that must vanish, for a wave of length 1 along
/// each axis of `axes` in every field.
fn derivative_error(
    n: usize,
    axes: &[usize],
    value: impl Fn(&PointDerivs) -> f64,
    exact: impl Fn([f64; 3]) -> f64,
) -> f64 {
    let dims = std::array::from_fn(|a| if axes.contains(&a) { n } else { 1 });
    let mut g = sixth(GhGrid::new_box(dims, 1.0 / n as f64));
    g.fill(|x| [wave(axes, x, None); NF]);
    let mut squares = 0.0;
    for p in 0..g.npts() {
        let [ix, iy, iz] = [
            p / (dims[1] * dims[2]),
            (p / dims[2]) % dims[1],
            p % dims[2],
        ];
        let d = g.point_derivs(ix, iy, iz, 10);
        // nothing depends on the other axes
        for a in (0..3).filter(|a| !axes.contains(a)) {
            assert!(d.d1[a].iter().all(|v| *v == 0.0));
            assert!((0..3).all(|b| d.d2[SYM3[a][b]].iter().all(|v| *v == 0.0)));
        }
        squares += (value(&d) - exact(g.point(ix, iy, iz))).powi(2);
    }
    (squares / g.npts() as f64).sqrt()
}

/// Π sin(2π x_a + phase) over `axes`; the axes in `derived` have their sine replaced by 2π times the cosine.
fn wave(axes: &[usize], x: [f64; 3], derived: Option<&[usize]>) -> f64 {
    let phase = [0.3, 0.7, 1.1];
    axes.iter()
        .map(|&a| {
            let y = 2.0 * PI * x[a] + phase[a];
            if derived.is_some_and(|d| d.contains(&a)) {
                2.0 * PI * y.cos()
            } else {
                y.sin()
            }
        })
        .product()
}

/// S2: each derivative alone, on a sine, is of order 5.8 to 6.2 between 32 and 64 points a wavelength.
#[test]
fn s2_each_derivative_is_of_sixth_order() {
    let judge = |name: String, error: &dyn Fn(usize) -> f64| {
        let (coarse, fine) = (error(32), error(64));
        let order = (coarse / fine).log2();
        eprintln!("S2 {name}: {coarse:.4e}, {fine:.4e}, order {order:.3}");
        assert!((5.8..=6.2).contains(&order), "{name}: order {order}");
    };
    for a in 0..3 {
        // the first field and the last one that has the derivative
        for f in [0, NF - 1] {
            judge(format!("first along {a}, field {f}"), &|n| {
                derivative_error(n, &[a], |d| d.d1[a][f], |x| wave(&[a], x, Some(&[a])))
            });
        }
        for f in [0, 9] {
            judge(format!("second along {a}, field {f}"), &|n| {
                let exact = |x| -4.0 * PI * PI * wave(&[a], x, None);
                derivative_error(n, &[a], |d| d.d2[SYM3[a][a]][f], exact)
            });
        }
    }
    for (a, b) in [(0, 1), (0, 2), (1, 2)] {
        for f in [0, 9] {
            judge(format!("mixed along {a} and {b}, field {f}"), &|n| {
                let exact = |x| wave(&[a, b], x, Some(&[a, b]));
                derivative_error(n, &[a, b], |d| d.d2[SYM3[a][b]][f], exact)
            });
        }
    }
}

/// The dissipation multiplies a wave of `waves` periods on n points by −(σ/h) sin⁸(π waves/n), and leaves H_a alone.
#[test]
fn the_dissipation_has_its_symbol_and_damps() {
    let (n, sigma) = (32usize, 0.3);
    let h = 1.0 / n as f64;
    for axis in 0..3 {
        for waves in [1, 5, n / 2] {
            let mut g = sixth(GhGrid::new_box(
                std::array::from_fn(|a| if a == axis { n } else { 1 }),
                h,
            ));
            let amplitude = 1e-3;
            g.fill(|x| {
                let mut u: [f64; NF] = std::array::from_fn(GhGrid::flat);
                let wave = amplitude * (2.0 * PI * waves as f64 * x[axis] + 0.4).cos();
                u.iter_mut().for_each(|u| *u += wave);
                u
            });
            let (with, without) = (g.rhs(&params(), sigma), g.rhs(&params(), 0.0));
            let rate = -sigma / h * (PI * waves as f64 / n as f64).sin().powi(8);
            for (k, (a, b)) in with.iter().zip(&without).enumerate() {
                let f = k % NF;
                if f >= H {
                    assert_eq!(a.to_bits(), b.to_bits());
                } else {
                    let exact = rate * (g.raw()[k] - GhGrid::flat(f));
                    assert!(
                        (a - b - exact).abs() < 1e-12,
                        "axis {axis}, {waves} waves, field {f}: {} and {exact}",
                        a - b
                    );
                }
            }
        }
    }
}

/// The gauge wave of amplitude 0.1 to t = `t_end` with a time step of 1/16 of the spacing: the error of g_xx falls at an order of
/// at least 5.5 from ρ = 1 to 2, as root mean square and as largest value.
fn gauge_wave_converges(t_end: usize) {
    let wave = GaugeWave { amplitude: 0.1 };
    let errors = [1usize, 2].map(|rho| {
        let mut g = sixth(initial_grid(GhTestbed::GaugeWave { amplitude: 0.1 }, rho));
        let n = g.n();
        for _ in 0..16 * n * t_end {
            g.step_rk4(g.h() / 16.0, &params(), 0.1);
        }
        let errors: Vec<f64> = (0..n)
            .map(|i| g.at(i, 0, 0)[G + 4] - wave.metric(t_end as f64, g.point(i, 0, 0))[4])
            .collect();
        let rms = (errors.iter().map(|e| e * e).sum::<f64>() / n as f64).sqrt();
        [rms, errors.iter().fold(0.0, |m: f64, e| m.max(e.abs()))]
    });
    for (k, name) in ["root mean square", "largest"].into_iter().enumerate() {
        let order = (errors[0][k] / errors[1][k]).log2();
        eprintln!(
            "S3 {name}: {:.4e}, {:.4e}, order {order:.3}",
            errors[0][k], errors[1][k]
        );
        assert!(order >= 5.5, "{name}: order {order}");
    }
}

/// S3 to t = 1.
#[test]
fn gauge_wave_converges_at_sixth_order_over_one_crossing() {
    gauge_wave_converges(1);
}

/// S3: to t = 10.
#[test]
#[ignore = "one to two minutes on four threads"]
fn s3_gauge_wave_converges_at_sixth_order() {
    gauge_wave_converges(10);
}

/// Noise of 10⁻¹⁰ on flat space, 50 × 4 × 4 points, with the settings of check 8: the largest departure from flat space, of the
/// metric and of all evolved fields, is at no step more than 10 times the largest within the first crossing.
fn noise_does_not_grow(crossings: usize) {
    let h = 1.0 / 50.0;
    let mut g = sixth(GhGrid::new_box([50, 4, 4], h));
    g.fill(|_| std::array::from_fn(GhGrid::flat));
    data::add_noise(g.raw_mut(), 1);
    let largest = |g: &GhGrid| {
        let mut m = [0.0f64; 2];
        for (k, v) in g.raw().iter().enumerate() {
            let f = k % NF;
            let v = (v - GhGrid::flat(f)).abs();
            assert!(v.is_finite());
            m[1] = m[1].max(v);
            if f < G + 10 {
                m[0] = m[0].max(v);
            }
        }
        m
    };
    let (mut first, mut all) = (largest(&g), largest(&g));
    let steps_a_crossing = 200;
    for step in 1..=crossings * steps_a_crossing {
        g.step_rk4(0.25 * h, &params(), 0.1);
        let now = largest(&g);
        for k in 0..2 {
            all[k] = all[k].max(now[k]);
            if step <= steps_a_crossing {
                first[k] = first[k].max(now[k]);
            }
        }
        if step % (crossings / 5 * steps_a_crossing) == 0 {
            eprintln!(
                "S6 t = {}: metric {:.3e}, all fields {:.3e}",
                step / steps_a_crossing,
                now[0],
                now[1]
            );
        }
    }
    for (k, name) in ["metric", "all fields"].into_iter().enumerate() {
        eprintln!(
            "S6 {name}: first crossing {:.4e}, whole run {:.4e}, ratio {:.3}",
            first[k],
            all[k],
            all[k] / first[k]
        );
        assert!(
            all[k] <= 10.0 * first[k],
            "{name}: {} after {}",
            all[k],
            first[k]
        );
    }
}

/// The first 10 of the 100 crossings of S6.
#[test]
fn noise_does_not_grow_over_ten_crossings() {
    noise_does_not_grow(10);
}

/// S6: over 100 crossings.
#[test]
#[ignore = "about three minutes on four threads"]
fn s6_noise_does_not_grow() {
    noise_does_not_grow(100);
}

/// S1: a grid whose option was set and taken back has the bits of one that never had it; with the option the values differ.
#[test]
fn the_option_taken_back_leaves_no_trace() {
    let start = initial_grid(GhTestbed::GaugeWave { amplitude: 0.1 }, 1);
    assert!(!start.sixth_order());
    let mut back = sixth(start.clone());
    back.set_sixth_order(false).unwrap();
    let run = |mut g: GhGrid| {
        (0..5).for_each(|_| g.step_rk4(0.25 * g.h(), &params(), 0.1));
        g.raw().iter().map(|v| v.to_bits()).collect::<Vec<_>>()
    };
    let plain = run(start.clone());
    assert_eq!(plain, run(back));
    assert_ne!(plain, run(sixth(start)));
}

#[test]
fn an_outer_edge_is_refused() {
    for boundary in [GhBoundary::Radiative, GhBoundary::Fixed] {
        let mut g = GhGrid::new(13, 0.5, boundary, [0.0; 3]);
        let error = g.set_sixth_order(true).unwrap_err();
        assert!(
            error.contains(SIXTH_ORDER) && error.contains("outer edge"),
            "{error}"
        );
        assert!(!g.sixth_order());
    }
}

#[test]
fn excision_is_refused() {
    let hole = KerrSchild::schwarzschild(1.0);
    let sphere = Excision::sphere([0.0; 3], 1.5);
    let mut g = GhGrid::new(25, 0.4, GhBoundary::Radiative, [0.0; 3]);
    g.fill(|x| data::fields(&hole, 0.0, x));
    g.set_excision(Some(sphere)).unwrap();
    let error = g.set_sixth_order(true).unwrap_err();
    assert!(
        error.contains(SIXTH_ORDER) && error.contains("excised"),
        "{error}"
    );
    let mut periodic = sixth(GhGrid::new_box([25; 3], 0.4));
    let error = periodic.set_excision(Some(sphere)).unwrap_err();
    assert!(
        error.contains(SIXTH_ORDER) && error.contains("excised"),
        "{error}"
    );
}

#[test]
fn the_shift_term_is_refused() {
    let mut g = GhGrid::new_box([8, 1, 1], 0.1);
    g.set_shift_term(true);
    let error = g.set_sixth_order(true).unwrap_err();
    assert!(
        error.contains(SIXTH_ORDER) && error.contains("shift term"),
        "{error}"
    );
}

#[test]
#[should_panic(expected = "differences of sixth order have no form with the shift term")]
fn the_shift_term_is_refused_afterwards() {
    sixth(GhGrid::new_box([8, 1, 1], 0.1)).set_shift_term(true);
}

#[test]
fn a_refined_tree_is_refused() {
    let error = GhTree::new(vec![vec![sixth(GhGrid::new_box([17; 3], 0.5))]])
        .err()
        .unwrap();
    assert!(
        error.contains(SIXTH_ORDER) && error.contains("refined tree"),
        "{error}"
    );
}
