//! The constraint-preserving outer edge ([`super::edge`]): its conditions on random numbers, its differences, its given solution.

use super::data::{self, KerrSchild};
use super::edge::{Face, FacePoint};
use super::equations::{GhDerivs, GhParams, G, NF, Q};
use super::grid::{GhBoundary, GhGrid};
use super::stencils::{at_edge, through_edge, EDGE_DISSIPATION, EDGE_ROWS, EDGE_WEIGHTS};

/// Numbers in [−1, 1), always the same ones.
struct Random(u64);

impl Random {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 52) as f64 - 1.0
    }
    fn fill(&mut self, size: f64, v: &mut [f64]) {
        v.iter_mut().for_each(|v| *v = size * self.next());
    }
}

fn largest(v: &[f64]) -> f64 {
    v.iter().fold(0.0, |a: f64, b| if b.is_nan() { f64::INFINITY } else { a.max(b.abs()) })
}

/// With the derivative through the face that the edge asks for, all ten conditions hold, on strong random fields and on every face.
#[test]
fn the_conditions_hold_with_the_derivative_asked_for() {
    let p = GhParams { gamma0: 0.7, ..GhParams::default() };
    for seed in 1..40 {
        for axis in 0..3 {
            for upper in [false, true] {
                let mut random = Random(seed);
                let mut u = [0.0; NF];
                random.fill(0.1, &mut u);
                (0..10).for_each(|c| u[G + c] += GhGrid::flat(G + c));
                let mut d = GhDerivs::default();
                d.dg.iter_mut().chain(&mut d.dq).chain(&mut d.ddg).for_each(|v| random.fill(0.3, v));
                let mut given = [0.0; 10];
                random.fill(0.3, &mut given);
                let mut at = FacePoint { u: &u, d, face: Face { axis, upper }, r: 5.0 };
                let change = at.missing_for_tests(&p, &given);
                assert!(largest(&change) > 1e-2);
                change.iter().enumerate().for_each(|(c, v)| at.d.dg[axis][c] += v);
                let (constraints, along, wave) = at.left(&p, &given);
                assert!(largest(&constraints) < 1e-12 && largest(&along) < 1e-12 && largest(&wave) < 1e-12, "{seed} {axis} {upper}: {constraints:?} {along:?} {wave:?}");
                assert!(largest(&at.missing_for_tests(&p, &given)) < 1e-12);
            }
        }
    }
}

/// Row i of a difference on `n` points, as weights of all points (spacing 1).
fn row(s: &super::stencils::Stencil, i: usize, n: usize) -> Vec<f64> {
    let mut w = vec![0.0; n];
    (0..s.len).for_each(|k| w[(i as i32 + s.off[k]) as usize] += s.w[k] / 12.0);
    w
}

/// The differences sum by parts: with the weights H of the points, H D₁ + (H D₁)ᵀ and the part of H D₂ without the edge's derivative are
/// what they have to be; and both are exact for polynomials of the degree they claim.
#[test]
fn the_differences_sum_by_parts() {
    const N: usize = 13;
    let weight = |i: usize| EDGE_WEIGHTS.get(i.min(N - 1 - i)).copied().unwrap_or(1.0);
    let scaled = |w: Vec<f64>, i: usize| -> Vec<f64> { w.iter().map(|v| v * weight(i)).collect() };
    let first: Vec<Vec<f64>> = (0..N).map(|i| scaled(row(&at_edge(i, N).0, i, N), i)).collect();
    let mut second: Vec<Vec<f64>> = (0..N).map(|i| scaled(row(&at_edge(i, N).1, i, N), i)).collect();
    for (i, upper, sign) in [(0, false, 1.0), (N - 1, true, -1.0)] {
        row(&through_edge(upper), i, N).iter().zip(&mut second[i]).for_each(|(s, v)| *v += sign * s);
    }
    for i in 0..N {
        for j in 0..N {
            let edge = if i != j { 0.0 } else if i == 0 { -1.0 } else if i == N - 1 { 1.0 } else { 0.0 };
            assert!((first[i][j] + first[j][i] - edge).abs() < 1e-14, "first {i} {j}");
            assert!((second[i][j] - second[j][i]).abs() < 1e-14, "second {i} {j}");
        }
    }
    let mut random = Random(5);
    for _ in 0..200 {
        let mut u = [0.0; N];
        random.fill(1.0, &mut u);
        let energy: f64 = (0..N).map(|i| (0..N).map(|j| u[i] * second[i][j] * u[j]).sum::<f64>()).sum();
        assert!(energy < 0.0, "{energy}");
    }
    for i in 0..N {
        let inner = i >= EDGE_ROWS && i + EDGE_ROWS < N;
        let of = |w: &[f64], degree: i32| -> f64 { w.iter().enumerate().map(|(j, w)| w * (j as f64 - i as f64).powi(degree)).sum() };
        let (d1, d2) = (row(&at_edge(i, N).0, i, N), row(&at_edge(i, N).1, i, N));
        for degree in 0..=if inner { 4 } else { 2 } {
            assert!((of(&d1, degree) - (degree == 1) as u8 as f64).abs() < 1e-12, "first {i} {degree}");
            assert!((of(&d2, degree) - 2.0 * (degree == 2) as u8 as f64).abs() < 1e-12, "second {i} {degree}");
        }
    }
    for (i, upper) in [(0, false), (N - 1, true)] {
        let w = row(&through_edge(upper), i, N);
        for degree in 0..4 {
            let v: f64 = w.iter().enumerate().map(|(j, w)| w * (j as f64 - i as f64).powi(degree)).sum();
            assert!((v - (degree == 1) as u8 as f64).abs() < 1e-12, "{i} {degree}");
        }
    }
}

/// The weights of the edge's dissipation are −ΔᵀΔ over the points' weights, Δ the third differences that fit on the grid.
#[test]
fn the_dissipation_takes_third_differences() {
    const POINTS: usize = 14;
    let third = |u: &[f64]| -> Vec<f64> { u.windows(4).map(|w| w[3] - 3.0 * w[2] + 3.0 * w[1] - w[0]).collect() };
    for (i, row) in EDGE_DISSIPATION.iter().enumerate() {
        for (j, weight) in row.iter().enumerate() {
            let unit = |k: usize| -> Vec<f64> { (0..POINTS).map(|q| (q == k) as u8 as f64).collect() };
            let product: f64 = third(&unit(i)).iter().zip(third(&unit(j))).map(|(a, b)| a * b).sum();
            assert!((weight * EDGE_WEIGHTS[i] + product).abs() < 1e-14, "{i} {j}");
        }
    }
}

/// Flat space stays; a state that is held is met again, except for the error of its differences, which falls with the spacing.
#[test]
fn a_given_solution_is_met_at_the_start() {
    let p = GhParams { gamma0: 1.0, ..GhParams::default() };
    let mut g = GhGrid::new(13, 0.5, GhBoundary::ConstraintPreserving, [0.0; 3]);
    g.fill(|_| std::array::from_fn(GhGrid::flat));
    // (the weights are fractions, so their sum is zero to rounding only)
    assert!(largest(&g.rhs(&p, 0.1)) < 1e-12 && g.edge_shift() == 0.0);

    let hole = KerrSchild { spin: 0.5, ..KerrSchild::schwarzschild(1.0) };
    let error = |n: usize| {
        // (far from the hole, which lies outside this box)
        let mut g = GhGrid::new(n, 8.0 / (n - 1) as f64, GhBoundary::ConstraintPreserving, [20.0, 0.0, 0.0]);
        g.fill(|x| data::fields(&hole, 0.0, x));
        g.hold_edge();
        // β^r/α = 2M/r (1 + 2M/r)^(−1/2) of a hole without spin, nearest at r = 16M; with this spin hardly different
        assert!((g.edge_shift() - 0.125 / 1.125f64.sqrt()).abs() < 1e-3, "{}", g.edge_shift());
        largest(&g.rhs(&p, 0.0))
    };
    let (coarse, fine) = (error(17), error(33));
    // (the penalty divides an error of second order by the spacing)
    assert!(coarse / fine > 1.7, "{coarse:e} {fine:e}");
}

/// Differences at the edge: those of a polynomial of degree 2 in every coordinate are exact at every point, mixed ones too.
#[test]
fn differences_reach_the_edge() {
    let mut g = GhGrid::new(13, 0.5, GhBoundary::ConstraintPreserving, [0.0; 3]);
    g.fill(|[x, y, z]| {
        let mut u: [f64; NF] = std::array::from_fn(GhGrid::flat);
        u[G + 5] = x * x * y * y + z * z * y;
        u[Q + 2] = x * z;
        u
    });
    for p in 0..g.npts() {
        let idx = [p / 169, (p / 13) % 13, p % 13];
        let ([x, y, z], d) = (g.point(idx[0], idx[1], idx[2]), g.derivs(idx[0], idx[1], idx[2]));
        let want = [2.0 * y * y, 4.0 * x * y, 0.0, 2.0 * x * x, 2.0 * z, 2.0 * y];
        for (k, want) in want.iter().enumerate() {
            assert!((d.ddg[k][5] - want).abs() < 1e-9 * (1.0 + want.abs()), "{idx:?} {k}: {} {want}", d.ddg[k][5]);
        }
        assert!((d.dq[0][2] - z).abs() < 1e-11 && (d.dq[2][2] - x).abs() < 1e-11);
    }
}
