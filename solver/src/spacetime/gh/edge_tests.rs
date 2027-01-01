//! The constraint-preserving outer edge ([`super::edge`]): its formulas on random numbers, its differences, its given solution.

use super::data::{self, KerrSchild};
use super::edge::EdgePoint;
use super::equations::{constraint, rhs_point, split, GhDerivs, GhParams, G, H, NF, PAIRS, Q, SYM3, SYM4};
use super::grid::{EdgeWave, GhBoundary, GhGrid};
use super::stencils::EDGE_DISSIPATION;

const WAVES: [EdgeWave; 2] = [EdgeWave::Weyl, EdgeWave::Metric];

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

/// Strong random fields about flat space, with the rates of the equations.
fn random_point(seed: u64, p: &GhParams) -> ([f64; NF], GhDerivs, [f64; 10], [f64; 3]) {
    let mut random = Random(seed);
    let mut u = [0.0; NF];
    random.fill(0.1, &mut u);
    (0..10).for_each(|c| u[G + c] += GhGrid::flat(G + c));
    let mut d = GhDerivs::default();
    d.dg.iter_mut().chain(&mut d.dq).chain(&mut d.ddg).for_each(|v| random.fill(0.3, v));
    d.dh.iter_mut().for_each(|v| random.fill(0.3, v));
    let mut x = [0.0; 3];
    random.fill(8.0, &mut x);
    (u, d, rates(&u, &d, p), x)
}

fn rates(u: &[f64], d: &GhDerivs, p: &GhParams) -> [f64; 10] {
    rhs_point(u, d, p)[Q..Q + 10].try_into().unwrap()
}

fn largest(v: &[f64]) -> f64 {
    v.iter().fold(0.0, |a: f64, b| if b.is_nan() { f64::INFINITY } else { a.max(b.abs()) })
}

/// With the second normal derivative that belongs to the change, the equations give the changed rates, and nothing is left to change.
#[test]
fn the_change_sets_every_part_of_the_condition() {
    let p = GhParams { gamma0: 0.7, ..GhParams::default() };
    for wave in WAVES {
        for seed in 1..50 {
            let (u, mut d, mut rate, x) = random_point(seed, &p);
            let mut given = [0.0; 10];
            Random(seed + 1000).fill(0.3, &mut given);
            let change = EdgePoint { u: &u, d, rate, x }.change(&p, wave, &given);
            let s = split(&u[G..G + 10]);
            let norm = (0..3).map(|i| (0..3).map(|j| s.gup[i][j] * x[i] * x[j]).sum::<f64>()).sum::<f64>().sqrt();
            let n = x.map(|x| x / norm);
            let b: f64 = (0..3).map(|i| s.beta_up[i] * n[i]).sum();
            for (c, change) in change.iter().enumerate() {
                let normal = change / (s.alpha2 - b * b);
                for i in 0..3 {
                    for j in i..3 {
                        d.ddg[SYM3[i][j]][c] += n[i] * n[j] * normal;
                    }
                }
                rate[c] += change;
            }
            let again: Vec<f64> = rates(&u, &d, &p).iter().zip(&rate).map(|(a, b)| a - b).collect();
            assert!(largest(&again) < 1e-12 && largest(&change) > 1e-2, "{wave:?} {seed}: {again:?}");
            let at = EdgePoint { u: &u, d, rate, x };
            let (left, _) = at.left(&p, wave);
            assert!(largest(&left) < 1e-12, "{wave:?} {seed}: {left:?}");
            let rest = at.change(&p, wave, &given);
            assert!(largest(&rest) < 1e-12, "{wave:?} {seed}: {rest:?}");
        }
    }
}

/// The condition on the constraints against the constraint of the equations at two places along d^a; the wave's part against the curvature
/// tensor written out.
#[test]
fn the_parts_are_the_constraint_and_the_curvature() {
    let p = GhParams { gamma0: 0.7, ..GhParams::default() };
    for seed in 1..20 {
        let (u, d, rate, x) = random_point(seed, &p);
        let (k, w) = EdgePoint { u: &u, d, rate, x }.left(&p, EdgeWave::Weyl);
        let s = split(&u[G..G + 10]);
        let sum = |f: &dyn Fn(usize) -> f64| (0..4).map(f).sum::<f64>();
        // directions
        let up: Vec<f64> = (0..3).map(|i| (0..3).map(|j| s.gup[i][j] * x[j]).sum()).collect();
        let norm = (0..3).map(|i| up[i] * x[i]).sum::<f64>().sqrt();
        let n: [f64; 4] = std::array::from_fn(|a| if a == 0 { 0.0 } else { up[a - 1] / norm });
        let t: [f64; 4] = std::array::from_fn(|a| if a == 0 { 1.0 } else { -s.beta_up[a - 1] } / s.alpha);
        let out: [f64; 4] = std::array::from_fn(|a| t[a] + n[a]);
        let low = |v: &[f64; 4]| -> [f64; 4] { std::array::from_fn(|a| sum(&|b| s.g[a][b] * v[b])) };
        let (t_low, n_low) = (low(&t), low(&n));
        // derivatives
        let first = |c: usize, k: usize| if c == 0 { u[Q + k] } else { d.dg[c - 1][k] };
        let second = |c: usize, e: usize, k: usize| match (c, e) {
            (0, 0) => rate[k],
            (0, i) | (i, 0) => d.dq[i - 1][k],
            (i, j) => d.ddg[SYM3[i - 1][j - 1]][k],
        };
        let along = |f: &dyn Fn(usize) -> f64| sum(&|c| out[c] * f(c));
        // C_a a little further along d^a and a little before
        let c_at = |step: f64| {
            let (mut v, mut e) = (u, d);
            for k in 0..10 {
                v[G + k] += step * along(&|c| first(c, k));
                v[Q + k] += step * along(&|c| second(c, 0, k));
                (0..3).for_each(|i| e.dg[i][k] += step * along(&|c| second(c, i + 1, k)));
            }
            (0..4).for_each(|a| v[H + a] += step * (0..3).map(|i| out[i + 1] * d.dh[i][a]).sum::<f64>());
            constraint(&v, &e, &p)
        };
        let (before, here, after) = (c_at(-1e-4), c_at(0.0), c_at(1e-4));
        let r = x.iter().map(|x| x * x).sum::<f64>().sqrt();
        let outward = along(&|b| here[b]);
        for a in 0..4 {
            let want = (after[a] - before[a]) / 2e-4 + here[a] / r + 0.5 * p.gamma0 * (here[a] - t_low[a] * outward);
            assert!((k[a] - want).abs() < 1e-5 * (1.0 + want.abs()), "{seed} {a}: {} {want}", k[a]);
        }
        // R_acbe d^c d^e
        let gam = |f: usize, a: usize, b: usize| 0.5 * (first(a, SYM4[f][b]) + first(b, SYM4[f][a]) - first(f, SYM4[a][b]));
        let riemann = |a: usize, b: usize, c: usize, e: usize| {
            let mut v = 0.5 * (second(b, c, SYM4[a][e]) + second(a, e, SYM4[b][c]) - second(a, c, SYM4[b][e]) - second(b, e, SYM4[a][c]));
            for f in 0..4 {
                for h in 0..4 {
                    v += s.gi[f][h] * (gam(f, b, c) * gam(h, a, e) - gam(f, b, e) * gam(h, a, c));
                }
            }
            v
        };
        let curvature = PAIRS.map(|(a, b)| sum(&|c| sum(&|e| out[c] * out[e] * riemann(a, c, b, e))));
        let mixed = |a: usize, c: usize| (a == c) as u8 as f64 + t_low[a] * t[c] - n_low[a] * n[c];
        let wave = |v: &[f64; 10]| -> [f64; 10] {
            let trace = sum(&|a| sum(&|b| (s.gi[a][b] + t[a] * t[b] - n[a] * n[b]) * v[SYM4[a][b]]));
            PAIRS.map(|(a, b)| {
                let p_low = s.g[a][b] + t_low[a] * t_low[b] - n_low[a] * n_low[b];
                sum(&|c| sum(&|e| mixed(a, c) * mixed(b, e) * v[SYM4[c][e]])) - 0.5 * p_low * trace
            })
        };
        let (have, want) = (wave(&w), wave(&curvature));
        let miss: Vec<f64> = have.iter().zip(&want).map(|(a, b)| a - 2.0 * b).collect();
        assert!(largest(&miss) < 1e-12 && largest(&want) > 1e-2, "{seed}: {miss:?}");
    }
}

/// The weights of the edge's dissipation are −ΔᵀΔ, Δ the third differences that fit on the grid.
#[test]
fn the_dissipation_takes_third_differences() {
    const POINTS: usize = 12;
    let third = |u: &[f64]| -> Vec<f64> { u.windows(4).map(|w| w[3] - 3.0 * w[2] + 3.0 * w[1] - w[0]).collect() };
    for (i, row) in EDGE_DISSIPATION.iter().enumerate() {
        for (j, weight) in row.iter().enumerate() {
            let unit = |k: usize| -> Vec<f64> { (0..POINTS).map(|q| (q == k) as u8 as f64).collect() };
            let product: f64 = third(&unit(i)).iter().zip(third(&unit(j))).map(|(a, b)| a * b).sum();
            assert_eq!(*weight, -product, "{i} {j}");
        }
    }
}

/// Flat space stays to the last bit; a state that is held gives the same numbers again, so nothing is changed for it at the start except by
/// its error in the constraints, which falls with the spacing.
#[test]
fn a_given_solution_is_met_at_the_start() {
    let p = GhParams { gamma0: 1.0, ..GhParams::default() };
    for wave in WAVES {
        let mut g = GhGrid::new(13, 0.5, GhBoundary::ConstraintPreserving, [0.0; 3]);
        g.set_edge_wave(wave);
        g.fill(|_| std::array::from_fn(GhGrid::flat));
        assert!(g.rhs(&p, 0.1).iter().all(|r| *r == 0.0));

        let hole = KerrSchild { spin: 0.5, ..KerrSchild::schwarzschild(1.0) };
        let error = |n: usize| {
            // (far from the hole, which lies outside this box)
            let mut g = GhGrid::new(n, 8.0 / (n - 1) as f64, GhBoundary::ConstraintPreserving, [20.0, 0.0, 0.0]);
            g.set_edge_wave(wave);
            g.fill(|x| data::fields(&hole, 0.0, x));
            g.hold_edge(&p);
            let given = g.edge_given().to_vec();
            g.hold_edge(&p);
            assert!(given == g.edge_given() && given.len() == g.edge_points().len());
            assert!(given.iter().flatten().any(|v| v.abs() > 1e-6));
            largest(&g.rhs(&p, 0.0))
        };
        let (coarse, fine) = (error(17), error(33));
        assert!(coarse / fine > 6.0, "{wave:?}: {coarse:e} {fine:e}");
    }
}

/// One-sided differences at the edge: those of a polynomial of degree 4 are exact at every point, mixed ones too.
#[test]
fn differences_reach_the_edge() {
    let mut g = GhGrid::new(13, 0.5, GhBoundary::ConstraintPreserving, [0.0; 3]);
    g.fill(|[x, y, z]| {
        let mut u: [f64; NF] = std::array::from_fn(GhGrid::flat);
        u[G + 5] = x.powi(4) * y.powi(3) + z.powi(4) * y;
        u
    });
    for p in g.edge_points() {
        let idx = [p / 169, (p / 13) % 13, p % 13];
        let ([x, y, z], d) = (g.point(idx[0], idx[1], idx[2]), g.derivs(idx[0], idx[1], idx[2]));
        let want = [12.0 * x * x * y.powi(3), 12.0 * x.powi(3) * y * y, 0.0, 6.0 * x.powi(4) * y, 4.0 * z.powi(3), 12.0 * z * z * y];
        for (k, want) in want.iter().enumerate() {
            assert!((d.ddg[k][5] - want).abs() < 1e-8 * (1.0 + want.abs()), "{idx:?} {k}: {} {want}", d.ddg[k][5]);
        }
    }
}
