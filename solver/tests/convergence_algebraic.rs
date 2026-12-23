//! Convergence with the algebraic constraints det γ̃ = 1 and tr Ã = 0 imposed after every step (run-file key `[evolution]
//! impose_algebraic_constraints`, `spacetime::algebraic`): the problems of `convergence_formulations.rs` for all four
//! formulations with the same thresholds, each beside the run without the option, and the stars' third-order integrator, whose
//! order the same operation after every substep would lower to 2.
//!
//! `cargo test --release -p numerical-relativity --test convergence_algebraic -- --nocapture`

use numerical_relativity::spacetime::testbeds::{run_with, Testbed, TestbedGauge, TestbedRun};
use numerical_relativity::spacetime::z4c::{Formulation, Gauge, Z4cParams, Z_CHI, Z_GT};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

#[path = "common/teukolsky.rs"]
mod teukolsky;
use teukolsky::teukolsky_data;

/// The error of the last output (T = 1) of a testbed run.
fn testbed_error(test: Testbed, rho: usize, formulation: Formulation, kappa1: f64, divide_by_lapse: bool, impose: bool) -> f64 {
    let r = TestbedRun { test, rho, t_end: 1.0, every: 1.0, eps_ko: 0.0, kappa1, divide_by_lapse, gauge: TestbedGauge::Specified, formulation };
    let mut last = None;
    run_with(&r, |p| p.with_impose_algebraic_constraints(impose), |row| last = Some(*row)).unwrap_or_else(|t| panic!("{formulation:?} {test:?}: not finite at t = {t}"));
    last.unwrap().error.abs()
}

/// The errors at ρ = 1 and 2 and the order, with the option; the order without it is printed beside it.
fn order(name: &str, test: Testbed, formulation: Formulation, kappa1: f64) -> (f64, f64) {
    let errors = |impose| (testbed_error(test, 1, formulation, kappa1, false, impose), testbed_error(test, 2, formulation, kappa1, false, impose));
    let ((e1, e2), (p1, p2)) = (errors(true), errors(false));
    let (o, plain) = ((e1 / e2).log2(), (p1 / p2).log2());
    println!("{formulation:?}: {name}, T = 1, imposed: {e1:.3e} -> {e2:.3e}, order {o:.2}; not imposed: {p1:.3e} -> {p2:.3e}, order {plain:.2} (expected 4)");
    (e2, o)
}

/// Gauge wave (undamped and damped), shifted gauge wave, Gowdy expanding (whose lapse is prescribed) and collapsing.
#[test]
fn testbeds_converge_for_every_formulation() {
    let mut fails = Vec::new();
    for f in Formulation::ALL {
        for (name, test, kappa1) in [
            ("gauge wave A = 0.1", Testbed::GaugeWave { amplitude: 0.1 }, 0.0),
            ("gauge wave A = 0.1, kappa1 = 0.1", Testbed::GaugeWave { amplitude: 0.1 }, 0.1),
            ("shifted gauge wave A = 0.1", Testbed::ShiftedGaugeWave { amplitude: 0.1 }, 0.0),
            ("Gowdy, expanding", Testbed::GowdyExpanding, 0.0),
            ("Gowdy, collapsing", Testbed::GowdyCollapsing, 0.0),
        ] {
            // BSSN has no constraint damping: the damped run is the undamped one
            if f == Formulation::Bssn && kappa1 != 0.0 {
                continue;
            }
            let (_, o) = order(name, test, f, kappa1);
            if o < 3.5 {
                fails.push(format!("{f:?} {name}: order {o:.2}"));
            }
        }
    }
    assert!(fails.is_empty(), "{fails:?}");
}

/// With the constraint damping κ₁/α as well, for the formulations that have a damping.
#[test]
fn the_gauge_wave_converges_with_the_damping_divided_by_the_lapse() {
    for f in Formulation::ALL.into_iter().filter(|f| f.has_damping()) {
        let [e1, e2] = [1, 2].map(|rho| testbed_error(Testbed::GaugeWave { amplitude: 0.1 }, rho, f, 1.0, true, true));
        let o = (e1 / e2).log2();
        println!("{f:?}: gauge wave A = 0.1, kappa1 = 1 divided by the lapse, imposed: {e1:.3e} -> {e2:.3e}, order {o:.2} (expected 4)");
        assert!(o > 3.5, "{f:?}: order {o:.2}");
    }
}

/// The linear wave: to round-off, with the bounds of `linear_wave_converges_for_every_formulation`.
#[test]
fn the_linear_wave_converges_for_every_formulation() {
    let mut fails = Vec::new();
    for f in Formulation::ALL {
        let (e2, o) = order("linear wave A = 1e-8", Testbed::LinearWave, f, 0.0);
        if o < 2.8 || e2 > 2e-14 {
            fails.push(format!("{f:?}: order {o:.2}, error {e2:e}"));
        }
    }
    assert!(fails.is_empty(), "{fails:?}");
}

/// Noise on flat space to T = 100 (ρ = 1, no damping, no dissipation): imposing both constraints takes away most of the metric error's growth.
#[test]
fn noise_grows_less() {
    let growth = |f: Formulation, impose: bool| {
        let r = TestbedRun { test: Testbed::RobustStability, rho: 1, t_end: 100.0, every: 10.0, eps_ko: 0.0, kappa1: 0.0, divide_by_lapse: false, gauge: TestbedGauge::Specified, formulation: f };
        let mut rows = Vec::new();
        run_with(&r, |p| p.with_impose_algebraic_constraints(impose), |row| rows.push(row.error)).unwrap_or_else(|t| panic!("{f:?}: not finite at t = {t}"));
        (rows[1], rows[10])
    };
    for f in Formulation::ALL {
        let ((a10, a100), (b10, b100)) = (growth(f, true), growth(f, false));
        println!("{f:?}: noise, max |gamma_xx - 1| at T = 10, 100: imposed {a10:.2e}, {a100:.2e}; not imposed {b10:.2e}, {b100:.2e}");
        assert!(a100 < b100, "{f:?}: {a100:e} against {b100:e}");
    }
}

/// The relative metric error of the Teukolsky wave within r ≤ 1.5 at t = 0.5 (box half-width 3, n points).
fn teukolsky_error(n: usize, formulation: Formulation) -> f64 {
    let (half, t_end) = (3.0, 0.5);
    let h = 2.0 * half / (n - 1) as f64;
    let mut z = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
    z.fill_from_adm(teukolsky_data(0.0));
    let params = Z4cParams::default().with_damping(0.0, 0.0).with_gauge(Gauge::frozen()).with_formulation(formulation).with_impose_algebraic_constraints(true);
    let dt = 0.25 * h;
    let steps = (t_end / dt).round() as usize;
    for _ in 0..steps {
        z.step_rk4(dt, &params, 0.0);
    }
    let exact = teukolsky_data(steps as f64 * dt);
    let (mut e, mut scale): (f64, f64) = (0.0, 0.0);
    for ix in 0..n {
        for iy in 0..n {
            for iz in 0..n {
                let x = z.point(ix, iy, iz);
                if x[0] * x[0] + x[1] * x[1] + x[2] * x[2] > 1.5 * 1.5 {
                    continue;
                }
                let (ge, _, _, _) = exact(x);
                let chi = z.get(ix, iy, iz, Z_CHI);
                for c in 0..6 {
                    e = e.max((z.get(ix, iy, iz, Z_GT + c) / chi - ge[c]).abs());
                    let flat = if c == 0 || c == 3 || c == 5 { 1.0 } else { 0.0 };
                    scale = scale.max((ge[c] - flat).abs());
                }
            }
        }
    }
    e / scale
}

/// The Teukolsky wave on a Sommerfeld box (three dimensions, outer band), n = 30 and 60: Z4c and BSSN.
#[test]
fn teukolsky_wave_converges() {
    for f in [Formulation::Z4c, Formulation::Bssn] {
        let (e1, e2) = (teukolsky_error(30, f), teukolsky_error(60, f));
        let o = (e1 / e2).log2();
        println!("{f:?}, imposed: Teukolsky wave A = 1e-8, t = 0.5, n = 30/60: relative metric error {e1:.3e} -> {e2:.3e}, order {o:.2} (expected 4)");
        assert!(o > 3.5 && e2 < 1e-2, "{f:?}: order {o:.2}, error {e2:e}");
    }
}

/// Flat space in distorted coordinates with a lapse and a shift, on 25³ points: every field varies.
fn distorted_grid() -> Z4cGrid {
    let mut grid = Z4cGrid::new(25, 0.5, Z4cBoundary::Sommerfeld);
    grid.fill_from_adm(|x| {
        let r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
        let f = 0.1 * (-r2 / 4.0).exp();
        let d = [-0.5 * x[0] * f, -0.5 * x[1] * f, -0.5 * x[2] * f];
        let g = [1.0 + 2.0 * d[0] + d[0] * d[0], d[1] + d[0] * d[1], d[2] + d[0] * d[2], 1.0 + d[1] * d[1], d[1] * d[2], 1.0 + d[2] * d[2]];
        (g, [0.5 * f, 0.2 * f, 0.0, -0.3 * f, 0.1 * f, 0.1 * f], 1.0 - f, [f, -0.5 * f, 0.2 * f])
    });
    grid
}

/// The largest differences (times 10⁶) between the states at t = 0.4 with 2, 4, 8 and 16 steps, and the orders in time they show.
fn orders_in_time(run: impl Fn(usize) -> Vec<f64>) -> (Vec<f64>, [f64; 2]) {
    let r: Vec<_> = [2, 4, 8, 16].into_iter().map(run).collect();
    let d: Vec<f64> = r.windows(2).map(|w| w[0].iter().zip(&w[1]).fold(0.0f64, |m, (x, y)| m.max((x - y).abs()))).collect();
    let o = [(d[0] / d[1]).log2(), (d[1] / d[2]).log2()];
    (d.iter().map(|d| d * 1e6).collect(), o)
}

/// The order in time of the stars' TVD RK3 with the option (`FluidZ4c::step`, an atmosphere almost without weight).
#[test]
fn the_stars_integrator_keeps_its_order_in_time() {
    use numerical_relativity::hydro::eos::GammaLaw;
    use numerical_relativity::hydro::fluid3d::{Fluid3d, FluidZ4c};
    use numerical_relativity::hydro::fluid_options::FluidOptions;
    let (d, o) = orders_in_time(|steps| {
        let grid = distorted_grid();
        let fluid = Fluid3d::new(&grid, FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-14), |_| [1e-14, 0.0, 0.0, 0.0, 1e-20]);
        let mut both = FluidZ4c { grid, fluid, params: Z4cParams::default().with_impose_algebraic_constraints(true), eps_ko: 0.1 };
        (0..steps).for_each(|_| both.step(0.4 / steps as f64).unwrap());
        both.grid.raw().to_vec()
    });
    println!("stars' TVD RK3, imposed after every step: differences {d:.3?}e-6, orders in time {o:.2?} (expected 3)");
    assert!(o[1] > 2.7, "{o:?}");
}

/// Why after a step and not after a substep: the TVD RK3's stages enter its later sums, and a stage that has been projected is off by
/// O(Δt²), so the operation after every substep leaves second order. Shown on a homogeneous slice (one periodic point), where only the
/// error in time is left. RK4 forms its stages from the start of the step alone and keeps its order either way.
///
/// (On a grid the discretised equations violate the constraints by O(h⁴) per unit of time, and the two choices then differ by a further term of
/// size Δt h⁴, which hides this one at coarse spacings.)
#[test]
fn imposing_after_every_substep_would_lower_the_stars_order_in_time() {
    type Step = fn(&mut Z4cGrid, f64, bool);
    let rk3: Step = |g, dt, every| {
        let start = g.raw().to_vec();
        for (k, (a, b, c)) in [(1.0, 0.0, 1.0), (0.75, 0.25, 0.25), (1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0)].into_iter().enumerate() {
            let rate = g.rhs(&undamped(), 0.0);
            g.raw_mut().iter_mut().zip(&start).zip(&rate).for_each(|((u, s), r)| *u = a * s + b * *u + c * dt * r);
            if every || k == 2 {
                g.impose_algebraic_constraints();
            }
        }
    };
    let rk4: Step = |g, dt, every| {
        let (start, mut sum) = (g.raw().to_vec(), vec![0.0; g.raw().len()]);
        for (weight, next) in [(1.0, 0.5), (2.0, 0.5), (2.0, 1.0), (1.0, 0.0)] {
            let rate = g.rhs(&undamped(), 0.0);
            sum.iter_mut().zip(&rate).for_each(|(s, r)| *s += weight * r);
            g.raw_mut().iter_mut().zip(&start).zip(&rate).for_each(|((u, s), r)| *u = s + next * dt * r);
            if every {
                g.impose_algebraic_constraints();
            }
        }
        g.raw_mut().iter_mut().zip(&start).zip(&sum).for_each(|((u, s), r)| *u = s + dt / 6.0 * r);
        g.impose_algebraic_constraints();
    };
    for (name, step, every, expected) in [("TVD RK3, after every step", rk3, false, 3.0), ("TVD RK3, after every substep", rk3, true, 2.0), ("RK4, after every step", rk4, false, 4.0), ("RK4, after every substep", rk4, true, 4.0)] {
        let end = |steps: usize| {
            let mut g = Z4cGrid::new_box([1, 1, 1], 1.0);
            g.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.3 - 0.5 / 3.0, 0.1, 0.0, -0.2 - 0.5 / 3.0, 0.05, -0.1 - 0.5 / 3.0], 1.0, [0.0; 3]));
            (0..steps).for_each(|_| step(&mut g, 1.0 / steps as f64, every));
            g.raw().to_vec()
        };
        let r = [16, 32, 64, 128].map(end);
        let d: Vec<f64> = r.windows(2).map(|w| w[0].iter().zip(&w[1]).fold(0.0f64, |m, (x, y)| m.max((x - y).abs()))).collect();
        let o = (d[1] / d[2]).log2();
        println!("homogeneous slice, {name}: differences {:.2e}, {:.2e}, {:.2e}, order in time {o:.2} (expected {expected})", d[0], d[1], d[2]);
        assert!((o - expected).abs() < 0.3, "{name}: order {o:.2}");
    }
}

/// Z4c without damping, lapse and shift fixed.
fn undamped() -> Z4cParams {
    Z4cParams::default().with_damping(0.0, 0.0).with_gauge(Gauge::frozen())
}
