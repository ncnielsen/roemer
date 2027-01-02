//! The spinning hole of check 5 of `verification/new-checks-0.16c`: its data, boxes, settings and measures, shared by the examples
//! `new_checks_spin` (GPU crate) and `harmonic_edge_spin`.
use rayon::prelude::*;
use roemer_core::analysis::horizon::{find_horizon, HorizonSettings};
use roemer_core::spacetime::gh::data::{fields, metric_derivatives, KerrSchild, Spacetime};
use roemer_core::spacetime::gh::equations::{GhParams, PAIRS};
use roemer_core::spacetime::gh::excision::Excision;
use roemer_core::spacetime::gh::grid::GhBoundary;
use roemer_core::spacetime::gh::tree::GhTree;

pub const SPIN: [f64; 3] = [0.1, 0.2, 0.3];
pub const CUT_OUT: f64 = 1.5;
pub const LEVELS: usize = 4;
pub const DISSIPATION: f64 = 0.1;
/// The measures take the points outside this radius.
const INNER: f64 = 2.1;

/// Kerr's solution of mass 1 at rest at the origin with the spin vector a: g = η + 2H l l, H = r³/(r⁴ + (a·x)²),
/// l = (1, (r x − a × x + (a·x) a/r)/(r² + a²)) and r⁴ − (x² − a²) r² − (a·x)² = 0.
pub struct Kerr {
    pub a: [f64; 3],
}

impl Spacetime for Kerr {
    fn metric(&self, _t: f64, x: [f64; 3]) -> [f64; 10] {
        let a = self.a;
        let dot = |u: [f64; 3], v: [f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
        let (a2, ax) = (dot(a, a), dot(a, x));
        let b = dot(x, x) - a2;
        let r2 = 0.5 * b + (0.25 * b * b + ax * ax).sqrt();
        let r = r2.sqrt();
        let h = r * r2 / (r2 * r2 + ax * ax);
        let cross = [a[1] * x[2] - a[2] * x[1], a[2] * x[0] - a[0] * x[2], a[0] * x[1] - a[1] * x[0]];
        let mut l = [1.0; 4];
        for i in 0..3 {
            l[i + 1] = (r * x[i] - cross[i] + ax * a[i] / r) / (r2 + a2);
        }
        std::array::from_fn(|k| {
            let (p, q) = PAIRS[k];
            let eta = if p != q { 0.0 } else if p == 0 { -1.0 } else { 1.0 };
            eta + 2.0 * h * l[p] * l[q]
        })
    }
}

/// The formula against the run file's data for a spin along z.
pub fn agrees_with_the_run_file() {
    let (mine, theirs) = (Kerr { a: [0.0, 0.0, 0.374] }, KerrSchild { spin: 0.374, ..KerrSchild::schwarzschild(1.0) });
    for x in [[1.7, -0.4, 0.9], [-3.0, 2.0, -5.0], [0.3, 0.2, 2.0]] {
        for (p, q) in mine.metric(0.0, x).iter().zip(theirs.metric(0.0, x)) {
            assert!((p - q).abs() < 1e-13, "the formula of the tilted hole is wrong");
        }
    }
}

/// √∫|C|² divided by √∫(∂_i g_ab)² (exact metric), and √∫(g − g_exact)² divided by the same, over the points outside [`INNER`] that no finer
/// box covers (four points or more from the faces of their box).
fn measures(tree: &GhTree, exact: &Kerr, params: &GhParams) -> (f64, f64) {
    let mut sum = [0.0; 3];
    for (l, level) in tree.levels.iter().enumerate() {
        let g = &level[0].grid;
        let half = (g.n() as f64 - 1.0) / 2.0 * g.h() - 4.0 * g.h();
        let covered = tree.levels.get(l + 1).map_or(0.0, |c| (c[0].grid.n() as f64 - 1.0) / 2.0 * c[0].grid.h() - 4.0 * c[0].grid.h());
        let c = g.constraint_field(params);
        let n = g.n();
        let s = (0..g.npts())
            .into_par_iter()
            .map(|p| {
                let (i, j, k) = (p / (n * n), (p / n) % n, p % n);
                let x = g.point(i, j, k);
                let far = x.iter().fold(0.0f64, |m, v| m.max(v.abs()));
                if far > half + 1e-9 || far <= covered + 1e-9 || x.iter().map(|v| v * v).sum::<f64>() <= INNER * INNER {
                    return [0.0; 3];
                }
                let (now, truth) = (g.at(i, j, k), exact.metric(0.0, x));
                let d = metric_derivatives(exact, 0.0, x);
                let mut s = [(0..4).map(|q| c[4 * p + q].powi(2)).sum::<f64>(), 0.0, 0.0];
                for (q, &(a, b)) in PAIRS.iter().enumerate() {
                    let w = if a == b { 1.0 } else { 2.0 };
                    s[1] += w * (now[q] - truth[q]).powi(2);
                    s[2] += w * (1..4).map(|e| d[e][q].powi(2)).sum::<f64>();
                }
                s
            })
            .collect::<Vec<_>>();
        let cell = g.h().powi(3);
        for v in s {
            (0..3).for_each(|q| sum[q] += cell * v[q]);
        }
    }
    ((sum[0] / sum[2]).sqrt(), (sum[1] / sum[2]).sqrt())
}

/// The columns that [`row`] gives.
pub const COLUMNS: &str = "t,constraint,metric_error,irreducible_mass";

/// A row of the output; the irreducible mass is looked for if `horizon`, else not a number.
pub fn row(tree: &GhTree, exact: &Kerr, params: &GhParams, t: f64, horizon: bool) -> String {
    let (c, e) = measures(tree, exact, params);
    let m = if horizon {
        find_horizon(&tree.levels[LEVELS - 1][0].grid.to_z4c(), [0.0; 3], 2.2, &HorizonSettings::default()).map_or(f64::NAN, |h| h.irreducible_mass)
    } else {
        f64::NAN
    };
    format!("{t},{c:.8e},{e:.8e},{m:.8}")
}

pub fn params() -> GhParams {
    GhParams { gamma0: 1.0, ..GhParams::default() }
}

/// The boxes of `n` points a side with the hole in them; `coarse`: the spacing of the largest.
pub fn boxes(exact: &Kerr, n: usize, coarse: f64, edge: GhBoundary) -> GhTree {
    let mut tree = GhTree::nested(n, coarse, LEVELS, [0.0; 3], edge).expect("the boxes");
    tree.fill(|x| fields(exact, 0.0, x));
    tree.set_shift_term(true);
    tree.set_copy_rhs(true).unwrap();
    tree.set_copy_reach(3).unwrap();
    tree.set_excision(Some(Excision::sphere([0.0; 3], CUT_OUT))).expect("the sphere");
    tree
}

/// The steps between two rows `every` apart, and their size: at most `fraction` of the spacing `coarse`.
pub fn steps(every: f64, fraction: f64, coarse: f64) -> (usize, f64) {
    let per_row = (every / (fraction * coarse)).ceil() as usize;
    (per_row, every / per_row as f64)
}
