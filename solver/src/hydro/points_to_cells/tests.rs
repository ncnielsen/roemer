use super::*;
use crate::hydro::eos::GammaLaw;
use crate::hydro::fluid3d::Tov;
use crate::hydro::fluid_cells::CellFluid;
use crate::hydro::fluid_options::FluidOptions;
use crate::hydro::fluid_scheme::FaceMetric;
use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

/// The weights are exact for cubics wherever the four values lie, and refuse places outside the range.
#[test]
fn the_weights_are_exact_for_cubics() {
    let f = |x: f64| 1.0 - 2.0 * x + 0.5 * x * x + 0.25 * x * x * x;
    for i in 2..8 {
        let (first, w) = midway(i, 2, 9).unwrap();
        assert!(first >= 2 && first + 4 <= 9);
        let v: f64 = (0..4).map(|k| w[k] * f((first + k) as f64)).sum();
        assert!((v - f(i as f64 + 0.5)).abs() < 1e-12, "{i}: {v}");
    }
    assert!(midway(1, 2, 9).is_none() && midway(8, 2, 9).is_none() && midway(3, 2, 5).is_none());
}

type Adm = ([f64; 6], [f64; 6], f64, [f64; 3]);

/// A metric with every component other than zero and each depending on all three coordinates.
fn wavy(x: [f64; 3]) -> Adm {
    let s = |a: f64, b: f64, c: f64, d: f64| (a * x[0] + b * x[1] + c * x[2] + d).sin();
    (
        [1.5 + 0.2 * s(1.0, 0.5, 0.3, 0.0), 0.1 * s(0.4, 1.0, 0.2, 1.0), 0.05 * s(0.3, 0.3, 1.0, 2.0), 1.4 + 0.2 * s(0.7, 1.0, 0.5, 3.0), 0.08 * s(1.0, 0.2, 0.7, 4.0), 1.6 + 0.2 * s(0.2, 0.6, 1.0, 5.0)],
        std::array::from_fn(|c| 0.1 * s(0.5, 0.6, 0.7, c as f64)),
        0.8 + 0.1 * s(1.0, 0.8, 0.6, 0.5),
        std::array::from_fn(|a| 0.1 * s(0.9, 0.4, 0.8, a as f64)),
    )
}

/// ∂_a of `f` at `x`, by sixth-order differences.
fn slope<const N: usize>(f: impl Fn([f64; 3]) -> [f64; N], x: [f64; 3], a: usize) -> [f64; N] {
    let d = 0.02;
    let mut o = [0.0; N];
    for (s, w) in [(-3.0, -1.0), (-2.0, 9.0), (-1.0, -45.0), (1.0, 45.0), (2.0, -9.0), (3.0, 1.0)] {
        let mut y = x;
        y[a] += s * d;
        for (o, v) in o.iter_mut().zip(f(y)) {
            *o += w * v / (60.0 * d);
        }
    }
    o
}

fn fluid(n: usize, h: f64, how: FaceMetric, adm: impl Fn([f64; 3]) -> Adm + Sync) -> (Z4cGrid, CellFluid) {
    let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
    g.fill_from_adm(adm);
    let f = CellFluid::new(&g, [0.0; 3], FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10).with_face_metric(how), |_| [1e-3, 0.0, 0.0, 0.0, 1e-5]);
    (g, f)
}

fn far(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max)
}

/// The largest errors of the cells' values, of their derivatives, and of the faces' values, over every cell that takes a
/// force (with two ghost layers) and every face of them, those next to the edge included.
fn errors(n: usize, how: FaceMetric) -> [f64; 3] {
    let (_, f) = fluid(n, 1.6 / (n - 1) as f64, how, wavy);
    let nc = n - 1;
    let mut e = [0.0f64; 3];
    for p in 0..nc * nc * nc {
        let c = [p / (nc * nc), (p / nc) % nc, p % nc];
        let (x, m) = (f.centre_of(p), f.metric_at(p));
        let (g, k, alpha, beta) = wavy(x);
        e[0] = e[0].max(far(&m.g, &g)).max(far(&m.k, &k)).max(far(&m.beta, &beta)).max((m.alpha - alpha).abs());
        if c.iter().any(|&i| i < 2 || i + 2 >= nc) {
            continue;
        }
        for a in 0..3 {
            e[1] = e[1].max(far(&m.dg[a], &slope(|x| wavy(x).0, x, a))).max(far(&m.dbeta[a], &slope(|x| wavy(x).3, x, a))).max((m.dalpha[a] - slope(|x| [wavy(x).2], x, a)[0]).abs());
            let mut y = x;
            y[a] -= 0.5 * f.h;
            let (g, _, alpha, beta) = wavy(y);
            let m = f.metric_at_face(p, a);
            e[2] = e[2].max(far(&m.g, &g)).max(far(&m.beta, &beta)).max((m.alpha - alpha).abs()).max((m.sqrtg - crate::spacetime::z4c::det(&g).sqrt()).abs());
        }
    }
    e
}

/// Cells, their derivatives and faces: fourth order from the points, second as means, over the whole box with its edge.
#[test]
fn cells_and_faces_are_of_fourth_order() {
    for (how, order) in [(FaceMetric::FromPoints, 4.0), (FaceMetric::Mean, 2.0)] {
        let (a, b) = (errors(17, how), errors(33, how));
        let o: [f64; 3] = std::array::from_fn(|k| (a[k] / b[k]).log2());
        println!("{}: values, derivatives, faces {} then {}, orders {o:.2?}", how.name(), a.map(|v| format!("{v:.2e}")).join(" "), b.map(|v| format!("{v:.2e}")).join(" "));
        assert!(o.iter().all(|o| (o - order).abs() < 0.45), "{o:?}");
    }
}

/// In flat space the cubics give flat space to the last bit.
#[test]
fn flat_space_stays_flat() {
    let (_, f) = fluid(13, 0.3, FaceMetric::FromPoints, |_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
    for p in 0..f.q.len() {
        let m = f.metric_at(p);
        assert!(m.g == [1.0, 0.0, 0.0, 1.0, 0.0, 1.0] && m.alpha == 1.0 && m.sqrtg == 1.0 && m.dg.iter().flatten().all(|v| *v == 0.0));
    }
    assert!(f.metric_at_face(f.idx(5, 5, 5), 1).alpha == 1.0);
}

/// Where the cubic is no metric the mean stays: a lapse that falls to nearly nothing in one layer of cells.
#[test]
fn where_the_cubic_is_no_metric_the_mean_stays() {
    let deep = |x: [f64; 3]| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], if x[0].abs() < 0.6 { 0.01 } else { 1.0 }, [0.0; 3]);
    // points at −1, 0, 1 (spacing 0.5): the layer |x| < 0.6 has the points −0.5, 0, 0.5
    let ((_, f), (_, m)) = (fluid(13, 0.5, FaceMetric::FromPoints, deep), fluid(13, 0.5, FaceMetric::Mean, deep));
    let mut fell = 0;
    for p in 0..f.q.len() {
        assert!(f.metric_at(p).alpha > 0.0);
        if f.centre_of(p)[0].abs() < 0.5 {
            fell += 1;
            assert_eq!(f.metric_at(p).alpha.to_bits(), m.metric_at(p).alpha.to_bits());
        }
        for a in 0..3 {
            if (0..3).all(|b| (2..10).contains(&([p / 144, (p / 12) % 12, p % 12][b]))) {
                assert!(f.metric_at_face(p, a).alpha > 0.0);
            }
        }
    }
    assert!(fell > 0);
}

/// The stress-energy at the points: fourth order inside a star, today's mean wherever atmosphere is near, never a
/// negative energy.
#[test]
fn the_stress_energy_comes_back_to_fourth_order() {
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let run = |h: f64, how: FaceMetric| {
        let n = (20.0 / h) as usize + 1;
        let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
        g.fill_from_adm(|x| tov.at(x).0);
        let f = CellFluid::new(&g, [0.0; 3], FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10).with_face_metric(how), |x| tov.at(x).1);
        let (mut worst, mut outside) = (0.0f64, Vec::new());
        for (p, m) in f.stress_energy_points().iter().enumerate() {
            let x = [p / (n * n), (p / n) % n, p % n].map(|i| (i as f64 - 0.5 * (n - 1) as f64) * h);
            let r = x.iter().map(|v| v * v).sum::<f64>().sqrt();
            assert!(m.rho > 0.0, "{x:?}: {}", m.rho);
            let q = tov.at(x).1;
            if r < 5.0 {
                worst = worst.max((m.rho - q[0] - q[4]).abs());
            } else if r > 8.2 + 3.0 * h {
                outside.push(m.rho);
            }
        }
        (worst, outside)
    };
    let (a, b) = (run(1.0, FaceMetric::FromPoints), run(0.5, FaceMetric::FromPoints));
    let (c, d) = (run(1.0, FaceMetric::Mean), run(0.5, FaceMetric::Mean));
    let (o4, o2) = ((a.0 / b.0).log2(), (c.0 / d.0).log2());
    println!("energy density at the points, r < 5: cubics {:.2e} {:.2e} (order {o4:.2}), means {:.2e} {:.2e} ({o2:.2})", a.0, b.0, c.0, d.0);
    assert!(o4 > 3.5 && (1.7..2.3).contains(&o2));
    assert_eq!(b.1.iter().map(|v| v.to_bits()).collect::<Vec<_>>(), d.1.iter().map(|v| v.to_bits()).collect::<Vec<_>>());
}
