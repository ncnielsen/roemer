use super::*;
use crate::hydro::fluid3d::{Fluid3d, FluidZ4c};
use crate::mesh::refinement::{nested_cubes, Refined};
use crate::mesh::refinement_tree::RefinedTree;
use crate::spacetime::testbeds::{initial_grid, Testbed, TestbedGauge};
use crate::spacetime::z4c::{Formulation, Z4C_FIELDS, Z_CHI, Z_KHAT};
use crate::spacetime::z4c_grid::Z4cBoundary;

/// Both constraints hold to this after a step (values of γ̃ of order 1; Ã no larger than about 1).
const ROUND_OFF: f64 = 1e-13;

/// Numbers in (−1, 1), the same every time.
struct Noise(u64);

impl Noise {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        2.0 * (self.0 >> 11) as f64 / (1u64 << 53) as f64 - 1.0
    }
}

fn holds(g: &Z4cGrid) -> bool {
    let v = g.algebraic_violation();
    v.det < ROUND_OFF && v.trace < ROUND_OFF
}

/// A slice of flat space in distorted coordinates with a lapse and a shift: every field varies.
fn distorted(x: [f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) {
    let r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
    let f = 0.1 * (-r2).exp();
    let d = [-2.0 * x[0] * f, -2.0 * x[1] * f, -2.0 * x[2] * f];
    let g = [1.0 + 2.0 * d[0] + d[0] * d[0], d[1] + d[0] * d[1], d[2] + d[0] * d[2], 1.0 + d[1] * d[1], d[1] * d[2], 1.0 + d[2] * d[2]];
    (g, [0.3 * f, 0.1 * f, 0.0, -0.2 * f, 0.1 * f, 0.05 * f], 1.0 - f, [f, -0.5 * f, 0.2 * f])
}

/// d^(−1/3) against `powf`, over the whole range of doubles; exact at d = 1.
#[test]
fn the_inverse_cube_root() {
    assert_eq!(inverse_cube_root(1.0), 1.0);
    let mut worst = 0.0f64;
    for k in -3000..=3000 {
        let d = 10f64.powf(k as f64 * 0.1).min(1e300) * 1.000123;
        worst = worst.max((inverse_cube_root(d) / d.powf(-1.0 / 3.0) - 1.0).abs());
    }
    println!("d^(-1/3) by Newton against powf: largest relative difference {worst:.1e}");
    // (powf rounds the exponent −1/3: over 600 decades that alone gives up to 2·10⁻¹⁴)
    assert!(worst < 5e-14, "{worst:e}");
    for d in [0.25, 0.3, 0.999, 1.001, 1.5, 1.9999999999999998, 2.0] {
        let y = inverse_cube_root(d);
        assert!((d * y * y * y - 1.0).abs() < 9e-16, "d = {d}: {:e}", d * y * y * y - 1.0);
    }
}

/// Random positive definite metrics with determinants over six decades: both constraints hold afterwards, all other fields keep their
/// bits, and γ̃ keeps its direction.
#[test]
fn a_point_with_any_determinant() {
    let mut noise = Noise(0x9E37_79B9_7F4A_7C15);
    for k in 0..2000 {
        let mut u: Vec<f64> = (0..Z4C_FIELDS + 3).map(|_| noise.next()).collect();
        // L Lᵀ, L unit lower triangular, times a scale
        let (a, b, c, s) = (0.5 * noise.next(), 0.5 * noise.next(), 0.5 * noise.next(), 10f64.powf((k % 7) as f64 / 3.0 - 1.0));
        for (f, v) in [1.0, a, b, a * a + 1.0, a * b + c, b * b + c * c + 1.0].into_iter().enumerate() {
            u[Z_GT + f] = s * v;
        }
        let before = u.clone();
        impose_at(&mut u);
        let g: [f64; 6] = u[Z_GT..Z_GT + 6].try_into().unwrap();
        assert!((det(&g) - 1.0).abs() < 2e-14, "{k}: det {:e}", det(&g) - 1.0);
        assert!(trace_with_cofactors(&g, &u[Z_AT..Z_AT + 6]).abs() < 2e-14, "{k}: trace");
        for f in (0..u.len()).filter(|f| !(Z_GT..Z_KHAT).contains(f) && !(Z_AT..Z_AT + 6).contains(f)) {
            assert_eq!(u[f].to_bits(), before[f].to_bits(), "{k}: field {f}");
        }
        for f in 0..6 {
            assert!((g[f] / g[0] - before[Z_GT + f] / before[Z_GT]).abs() < 1e-14, "{k}: γ̃ keeps its direction");
        }
    }
}

/// A broken point is left as it is, whatever is wrong with it.
#[test]
fn a_broken_point_is_not_touched() {
    for (component, value) in [(0, -1.0), (0, 0.0), (3, f64::NAN), (5, f64::INFINITY)] {
        let mut u: Vec<f64> = (0..Z4C_FIELDS).map(|f| 0.1 * f as f64).collect();
        for (f, v) in [1.0, 0.0, 0.0, 1.0, 0.0, 1.0].into_iter().enumerate() {
            u[Z_GT + f] = v;
        }
        u[Z_GT + component] = value;
        let before: Vec<u64> = u.iter().map(|v| v.to_bits()).collect();
        impose_at(&mut u);
        assert_eq!(before, u.iter().map(|v| v.to_bits()).collect::<Vec<_>>(), "{component} = {value}");
    }
}

/// Points that satisfy both constraints exactly keep their bits.
#[test]
fn flat_space_keeps_its_bits() {
    let mut g = Z4cGrid::new(9, 0.5, Z4cBoundary::Sommerfeld);
    g.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
    let before = g.raw().to_vec();
    g.impose_algebraic_constraints();
    assert_eq!(before, g.raw());
}

/// One grid, every formulation: without the option the noise's violation stays, with it both constraints hold after each step; the
/// step is the plain one followed by the operation.
#[test]
fn both_hold_after_a_step_on_one_grid() {
    let test = Testbed::RobustStability;
    for f in Formulation::ALL {
        let params = test.params(0.0, TestbedGauge::Specified).with_formulation(f);
        let on = params.with_impose_algebraic_constraints(true);
        let start = initial_grid(test, 1);
        let (mut off, mut imposed) = (start.clone(), start.clone());
        let (h, violated) = (start.h(), start.algebraic_violation());
        off.step_rk4(0.5 * h, &params, 0.1);
        imposed.step_rk4(0.5 * h, &on, 0.1);
        let left = off.algebraic_violation();
        assert!(left.det > 0.1 * violated.det && left.trace > 0.1 * violated.trace, "{f:?}: {left:?}");
        assert!(holds(&imposed), "{f:?}: {:?}", imposed.algebraic_violation());
        off.impose_algebraic_constraints();
        assert_eq!(off.raw(), imposed.raw(), "{f:?}");
        for _ in 0..5 {
            imposed.step_rk4(0.5 * h, &on, 0.1);
            assert!(holds(&imposed), "{f:?}");
        }
    }
}

/// Fixed refinement: every point of both levels, bands and restricted points included. A tree with one box per level steps to the same
/// bits; without the option the interpolation alone violates the constraints.
#[test]
fn both_hold_after_a_step_on_refined_levels() {
    let params = Z4cParams::default();
    let on = params.with_impose_algebraic_constraints(true);
    let levels = || nested_cubes(21, 0.4, 2);
    let mut chain = Refined::new(levels());
    let mut tree = RefinedTree::new(levels().into_iter().map(|g| vec![(g, [0.0; 3])]).collect()).unwrap();
    let mut off = Refined::new(levels());
    chain.fill_from_adm(distorted);
    tree.fill_from_adm(distorted);
    off.fill_from_adm(distorted);
    for _ in 0..2 {
        chain.step(0.1, &on, 0.1);
        tree.step(0.1, &on, 0.1);
        off.step(0.1, &params, 0.1);
        for (g, node) in chain.levels.iter().zip(tree.levels.iter().flatten()) {
            assert!(holds(g), "{:?}", g.algebraic_violation());
            assert_eq!(g.raw(), node.grid.raw());
        }
    }
    let left = off.levels[1].algebraic_violation();
    println!("without the option, after two steps on the fine level: {left:?}");
    assert!(left.det > 1e-9, "{left:?}");
}

/// Boxes that move: new points are interpolated, so they violate the constraints until the end of the next step.
#[test]
fn both_hold_after_the_step_that_follows_a_move() {
    let on = Z4cParams::default().with_impose_algebraic_constraints(true);
    let mut tree = RefinedTree::new(nested_cubes(29, 0.4, 2).into_iter().map(|g| vec![(g, [0.0; 3])]).collect()).unwrap();
    tree.fill_from_adm(distorted);
    tree.step(0.1, &on, 0.1);
    assert!(tree.follow_target(1, [0.4, -0.4, 0.0]).unwrap());
    let moved = tree.levels[1][0].grid.algebraic_violation();
    println!("after the move: {moved:?}");
    assert!(moved.det > ROUND_OFF && moved.det < 1e-3, "{moved:?}");
    tree.step(0.1, &on, 0.1);
    assert!(tree.levels.iter().flatten().all(|n| holds(&n.grid)));
}

/// A star on one grid: after a step both constraints hold, and the fluid's metric is that of the imposed state. The rest mass is not
/// touched by the operation.
#[test]
fn a_star_sees_the_imposed_metric() {
    use crate::hydro::fluid_options::FluidOptions;
    let (n, h) = (17, 0.5);
    let mut grid = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
    grid.fill_from_adm(distorted);
    let blob = |x: [f64; 3]| [1e-3 * (-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2])).exp() + 1e-8, 0.0, 0.0, 0.0, 1e-6];
    let fluid = || Fluid3d::new(&grid, FluidOptions::new(crate::hydro::eos::GammaLaw { gamma: 2.0 }, 1e-10), blob);
    let step = |on: bool| {
        let mut both = FluidZ4c { grid: grid.clone(), fluid: fluid(), params: Z4cParams::default().with_impose_algebraic_constraints(on), eps_ko: 0.1 };
        both.step(0.1).unwrap();
        both
    };
    let (off, mut on) = (step(false), step(true));
    assert!(holds(&on.grid) && !holds(&off.grid), "{:?} {:?}", on.grid.algebraic_violation(), off.grid.algebraic_violation());
    // χ is the plain step's
    let chi = |g: &Z4cGrid| g.raw().iter().skip(Z_CHI).step_by(Z4C_FIELDS).copied().collect::<Vec<_>>();
    assert_eq!(chi(&on.grid), chi(&off.grid));
    let seen = format!("{:?}", on.fluid.stress_energy());
    on.fluid.refresh_metric(&on.grid);
    assert_eq!(seen, format!("{:?}", on.fluid.stress_energy()), "the fluid's metric is not the grid's");
}
