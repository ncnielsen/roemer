//! Checks 5 and 6 of `verification/new-checks-0.16c`. Prints numbers; judges nothing (that is `judge.py`).
//!
//!     new_checks_spin spin POINTS SPACING T_END EVERY [processor]
//!     new_checks_spin star CENTRAL_AMPLITUDE
//!     new_checks_spin moving FILE.h5
//!
//! `spin`: a hole of spin (0.1, 0.2, 0.3)M in Kerr–Schild coordinates (Lindblom et al. 2006, arXiv:gr-qc/0512093, Sec. 5), cut out of the
//! grid at r = 1.5M, in the generalized harmonic formulation with the settings of a run file. Four nested cubes of POINTS points a side,
//! the finest of the given SPACING. A run file has the spin along z only; the start data here are the same solution with the spin in any direction.
//! `star`: the mass, boson number, frequency and size of a mini boson star, from the start data's own solver.
//! `moving`: the boson number, the largest |φ| and the place of the star from the output of a run.
use numerical_relativity::analysis::horizon::{find_horizon, HorizonSettings};
use numerical_relativity::fields::complex_scalar::Potential;
use numerical_relativity::initial_data::boson_star::{BosonStar, SolveOptions};
use numerical_relativity::run::output::RunOutput;
use numerical_relativity::spacetime::gh::data::{fields, metric_derivatives, KerrSchild, Spacetime};
use numerical_relativity::spacetime::gh::equations::{GhParams, PAIRS};
use numerical_relativity::spacetime::gh::excision::Excision;
use numerical_relativity::spacetime::gh::grid::GhBoundary;
use numerical_relativity::spacetime::gh::run::GhDevice;
use numerical_relativity::spacetime::gh::tree::GhTree;
use numerical_relativity_gpu::gh::GhGpu;
use rayon::prelude::*;

const SPIN: [f64; 3] = [0.1, 0.2, 0.3];
const CUT_OUT: f64 = 1.5;
const LEVELS: usize = 4;
/// The measures take the points outside this radius.
const INNER: f64 = 2.1;

/// Kerr's solution of mass 1 at rest at the origin with the spin vector a: g = η + 2H l l, H = r³/(r⁴ + (a·x)²),
/// l = (1, (r x − a × x + (a·x) a/r)/(r² + a²)) and r⁴ − (x² − a²) r² − (a·x)² = 0.
struct Kerr {
    a: [f64; 3],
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
fn agrees_with_the_run_file() {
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

fn row(tree: &GhTree, exact: &Kerr, params: &GhParams, t: f64, horizon: bool) {
    let (c, e) = measures(tree, exact, params);
    let m = if horizon {
        find_horizon(&tree.levels[LEVELS - 1][0].grid.to_z4c(), [0.0; 3], 2.2, &HorizonSettings::default()).map_or(f64::NAN, |h| h.irreducible_mass)
    } else {
        f64::NAN
    };
    println!("{t},{c:.8e},{e:.8e},{m:.8}");
}

fn spinning_hole(a: &[String]) {
    agrees_with_the_run_file();
    let number = |i: usize| a[i].parse::<f64>().unwrap();
    let (n, h, t_end, every) = (number(0) as usize, number(1), number(2), number(3));
    let coarse = h * (1 << (LEVELS - 1)) as f64;
    let exact = Kerr { a: SPIN };
    let mut tree = GhTree::nested(n, coarse, LEVELS, [0.0; 3], GhBoundary::Fixed).expect("the boxes");
    tree.fill(|x| fields(&exact, 0.0, x));
    tree.set_shift_term(true);
    tree.set_copy_rhs(true).unwrap();
    tree.set_copy_reach(3).unwrap();
    tree.set_excision(Some(Excision::sphere([0.0; 3], CUT_OUT))).expect("the sphere");
    let params = GhParams { gamma0: 1.0, ..GhParams::default() };
    let dissipation = 0.1;
    let per_row = (every / (0.25 * coarse)).ceil() as usize;
    let dt = every / per_row as f64;
    println!("t,constraint,metric_error,irreducible_mass");
    row(&tree, &exact, &params, 0.0, true);
    let mut card = if a.get(4).is_some_and(|s| s == "processor") { None } else { Some(GhGpu.stepper(&tree, &params, dissipation).expect("a graphics card")) };
    let rows = (t_end / every).round() as usize;
    for k in 1..=rows {
        for _ in 0..per_row {
            match &mut card {
                Some(c) => c.step(dt).expect("a step on the card"),
                None => tree.step(dt, &params, dissipation),
            }
        }
        if let Some(c) = &mut card {
            c.download(&mut tree).expect("the state");
        }
        let t = k as f64 * every;
        if !tree.finite() {
            println!("# not finite at t = {t}");
            return;
        }
        row(&tree, &exact, &params, t, k % 10 == 0 || k == rows);
    }
}

/// The series `noether` and `track` of a run file's output, side by side.
fn moving_star(path: &str) {
    let o = RunOutput::read(std::path::Path::new(path)).expect("the run's output");
    let series = |name: &str| o.series(name).unwrap_or_else(|| panic!("no series {name}"));
    let (n, p, c) = (series("noether"), series("track"), series("constraints"));
    assert_eq!(p.columns, ["t", "x1", "y1", "z1"]);
    assert!(n.rows.len() == p.rows.len() && n.rows.len() == c.rows.len(), "the series have different lengths");
    println!("t,number,amplitude,x,y,z,hamiltonian");
    for ((a, b), c) in n.rows.iter().zip(&p.rows).zip(&c.rows) {
        assert!((a[0] - b[0]).abs() < 1e-9 && (a[0] - c[0]).abs() < 1e-9, "the series have different times");
        println!("{:.6},{:.10},{:.10},{:.8},{:.8},{:.8},{:.6e}", a[0], a[1], a[2], b[1], b[2], b[3], c[1]);
    }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    match a.first().map(|s| s.as_str()) {
        Some("spin") if a.len() >= 5 => spinning_hole(&a[1..]),
        Some("star") if a.len() == 2 => {
            let s = BosonStar::solve(Potential::Mini, a[1].parse().unwrap(), SolveOptions::default()).expect("the star");
            let (p, q) = (s.isotropic(0.0), s.isotropic(0.24));
            println!("mass,number,omega,r99,centre,at_024");
            println!("{:.10},{:.10},{:.10},{:.6},{:.10},{:.10}", s.mass, s.number, s.omega, s.r99, p[0], q[0]);
        }
        Some("moving") if a.len() == 2 => moving_star(&a[1]),
        _ => {
            eprintln!("see the head of gpu/examples/new_checks_spin.rs");
            std::process::exit(2);
        }
    }
}
