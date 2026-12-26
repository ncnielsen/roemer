//! Where does the spike near the ends of the boxes come from in the first coarsest step of the stationary trumpet?
//! (`verification/stationary-trumpet/FIRST_STEP.md`.) On the processor only:
//!
//!     first_step step LEVELS             the error of γ̃_xx on the axis after one coarsest step, as the comparison printed it
//!     first_step operations LEVELS       every operation of that step in its order, and how far each variable is from the exact slice after it
//!     add `zero-ends`                    the same with Γ̃ = 0 on the outer two layers of every box, as `Z4cGrid::fill_from_adm` left it before the repair
//!     add `exact-ends`                   the same with initial data cut out of wider boxes, so that no difference is taken at an end
//!
//! LEVELS boxes of 65³ points, spacings 6, 3, 1.5, ... The hole stands at 0.0234375 on every axis, as in `runs/low.toml`.
#[path = "shared/trumpet.rs"]
#[allow(dead_code)]
mod trumpet;

use numerical_relativity::analysis::sphere::interpolate;
use numerical_relativity::mesh::refinement::RESTRICT_MARGIN;
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::spacetime::boundary::OuterEdge;
use numerical_relativity::spacetime::z4c::{DriverCoefficient, Shift, Z4cParams, Z4C_FIELDS as F, Z_ALPHA, Z_AT, Z_BETA, Z_CHI, Z_GAM, Z_GT, Z_KHAT, Z_THETA};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use trumpet::Trumpet;

const N: usize = 65;
const HOLE: f64 = 0.0234375;
const DISSIPATION: f64 = 0.1;
/// The steps of `runs/low.toml`: a quarter of the spacing.
const COURANT: f64 = 0.25;
const GROUPS: [(&str, usize, usize); 8] = [("chi", Z_CHI, 1), ("gt", Z_GT, 6), ("K", Z_KHAT, 1), ("At", Z_AT, 6), ("Theta", Z_THETA, 1), ("Gamma", Z_GAM, 3), ("alpha", Z_ALPHA, 1), ("beta", Z_BETA, 3)];

fn filled(slice: &Trumpet, n: usize, h: f64) -> Z4cGrid {
    let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
    g.fill_from_adm(|x| slice.adm(1.0, x.map(|v| v - HOLE)).expect("a point on the hole"));
    g
}

/// The middle `n` points a side of the values of a box of `n + 8`.
fn cut(wide: &[f64], n: usize) -> Vec<f64> {
    let m = n + 8;
    let mut out = Vec::with_capacity(n * n * n * F);
    for ix in 4..n + 4 {
        for iy in 4..n + 4 {
            let b = ((ix * m + iy) * m + 4) * F;
            out.extend_from_slice(&wide[b..b + n * F]);
        }
    }
    out
}

fn params() -> Z4cParams {
    let mut p = Z4cParams::default();
    p.gauge.shift = Shift::GammaDriver { eta: 1.0, coefficient: DriverCoefficient::ThreeQuarters };
    p
}

struct Trace {
    /// The exact values on each box, with Γ̃ from the same differences, taken where a wider box has points on both sides.
    exact: Vec<Vec<f64>>,
    on: bool,
}

impl Trace {
    /// The largest |value − reference| over the axis points 26 to 32 of each group of variables, times 10⁶, and the point where it is.
    fn line(&self, what: &str, l: usize, values: &[f64], reference: &[f64]) {
        if !self.on {
            return;
        }
        let mid = N / 2;
        let mut out = format!("{what:<34} {:>5}", 6.0 / f64::from(1u32 << l));
        for (_, first, count) in GROUPS {
            let (mut worst, mut at) = (0.0, 0);
            for p in 26..=mid {
                let b = (((mid + p) * N + mid) * N + mid) * F + first;
                for c in 0..count {
                    let d = (values[b + c] - reference[b + c]).abs();
                    if d > worst {
                        (worst, at) = (d, p);
                    }
                }
            }
            out += &if worst > 1e-8 { format!(" {:>9.3}@{at:<2}", worst * 1e6) } else { format!(" {:>12}", "-") };
        }
        println!("{out}");
    }
}

/// The outer three points of a box from its parent, cubic in space, quadratic in time (linear in the parent's first step): `Refined::fill_band`
/// for concentric boxes.
fn fill_band(g: &mut Z4cGrid, (older, from, to, _): Parent, s: f64) {
    let [w_older, w_from, w_to] = if older.is_some() { [0.5 * s * (s - 1.0), 1.0 - s * s, 0.5 * s * (s + 1.0)] } else { [0.0, 1.0 - s, s] };
    let edge = |i: usize| !(3..N - 3).contains(&i);
    for i in (0..N * N * N).filter(|i| edge(i / (N * N)) || edge(i / N % N) || edge(i % N)) {
        let x = [i / (N * N), i / N % N, i % N].map(|j| g.coord(j));
        for f in 0..F {
            let at = |state: &[f64]| interpolate(state, N, 2.0 * g.h(), F, f, x).unwrap();
            g.raw_mut()[i * F + f] = w_from * at(from) + w_to * at(to) + older.map_or(0.0, |o| w_older * at(o));
        }
    }
}

/// The parent's points that lie well inside the box take its values: `Refined::restrict` for concentric boxes.
fn hand_back(parent: &mut Z4cGrid, g: &Z4cGrid) {
    let inside = || (RESTRICT_MARGIN..N - RESTRICT_MARGIN).step_by(2);
    for ix in inside() {
        for iy in inside() {
            for iz in inside() {
                let (from, to) = (g.index(ix, iy, iz), parent.index(16 + ix / 2, 16 + iy / 2, 16 + iz / 2));
                parent.raw_mut()[to..to + F].copy_from_slice(&g.raw()[from..from + F]);
            }
        }
    }
}

/// The parent one step before (if it has taken one), at the start and at the end of its step, and which part of that step this one begins at.
type Parent<'a> = (Option<&'a [f64]>, &'a [f64], &'a [f64], f64);

/// One step of box `l` and of all inside it: the operations of `RefinedTree::step` in its order.
fn advance(boxes: &mut [Z4cGrid], older: &mut [Option<Vec<f64>>], l: usize, dt: f64, p: &Z4cParams, parent: Option<Parent>, t: &Trace, when: &str) {
    let zero = vec![0.0; N * N * N * F];
    let old = boxes[l].raw().to_vec();
    let mut sum = vec![0.0; old.len()];
    let g = &mut boxes[l];
    for (stage, (weight, next, frac)) in [(1.0, 0.5, 0.5), (2.0, 0.5, 0.5), (2.0, 1.0, 1.0), (1.0, 0.0, 1.0)].into_iter().enumerate() {
        let k = g.rhs(p, DISSIPATION);
        t.line(&format!("{when}stage {} right-hand side", stage + 1), l, &k, &zero);
        sum.iter_mut().zip(&k).for_each(|(s, k)| *s += weight * k);
        if stage < 3 {
            g.raw_mut().iter_mut().zip(&old).zip(&k).for_each(|((v, y), k)| *v = y + next * dt * k);
        } else {
            g.raw_mut().iter_mut().zip(&old).zip(&sum).for_each(|((v, y), s)| *v = y + dt / 6.0 * s);
        }
        t.line(&format!("{when}stage {} new values", stage + 1), l, g.raw(), &t.exact[l]);
        if let Some(from) = parent {
            fill_band(g, from, from.3 + 0.5 * frac);
            t.line(&format!("{when}stage {} band filled", stage + 1), l, g.raw(), &t.exact[l]);
        }
    }
    g.end_step(p);
    t.line(&format!("{when}algebraic constraints"), l, g.raw(), &t.exact[l]);
    if l + 1 < boxes.len() {
        let new = boxes[l].raw().to_vec();
        let before = older[l].take();
        for half in 0..2 {
            advance(boxes, older, l + 1, 0.5 * dt, p, Some((before.as_deref(), &old, &new, 0.5 * half as f64)), t, &format!("{when}{}.", half + 1));
        }
        older[l] = Some(old);
        let (outer, inner) = boxes.split_at_mut(l + 1);
        hand_back(&mut outer[l], &inner[0]);
        t.line(&format!("{when}finer box handed back"), l, outer[l].raw(), &t.exact[l]);
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let levels: usize = args.get(1).and_then(|v| v.parse().ok()).filter(|l| (1..=8).contains(l)).expect("first_step step|operations LEVELS [zero-ends | exact-ends]");
    let slice = Trumpet::driver(1.0).unwrap();
    let h = |l: usize| 6.0 / f64::from(1u32 << l);
    let exact: Vec<Vec<f64>> = (0..levels).map(|l| cut(filled(&slice, N + 8, h(l)).raw(), N)).collect();
    let mut boxes: Vec<Z4cGrid> = (0..levels).map(|l| filled(&slice, N, h(l))).collect();
    if args.iter().any(|a| a == "exact-ends") {
        boxes.iter_mut().zip(&exact).for_each(|(g, e)| g.raw_mut().copy_from_slice(e));
    }
    if args.iter().any(|a| a == "zero-ends") {
        let end = |i: usize| !(2..N - 2).contains(&i);
        for g in &mut boxes {
            for (i, u) in g.raw_mut().chunks_exact_mut(F).enumerate() {
                if end(i / (N * N)) || end(i / N % N) || end(i % N) {
                    u[Z_GAM..Z_GAM + 3].fill(0.0);
                }
            }
        }
    }
    boxes[0].set_radpower(OuterEdge::default().radpower());
    boxes.iter_mut().skip(1).for_each(|g| g.set_prescribed_boundary(true));
    let (p, dt) = (params(), COURANT * 6.0);
    let trace = Trace { exact, on: args[0] == "operations" };
    if trace.on {
        println!("|value - exact| x 1e6 @ point, the largest over the points 26 to 32 of the axis; '-': at most 1e-8. Exact right-hand side: 0");
        println!("{:<34} {:>5}{}", "operation", "h", GROUPS.map(|(g, ..)| format!(" {g:>12}")).concat());
        for (l, g) in boxes.iter().enumerate() {
            trace.line("initial data", l, g.raw(), &trace.exact[l]);
        }
    }
    let mut tree = RefinedTree::new(boxes.iter().map(|g| vec![(g.clone(), [0.0; 3])]).collect()).unwrap();
    advance(&mut boxes, &mut vec![None; levels], 0, dt, &p, None, &trace, "");
    if !trace.on {
        tree.step(dt, &p, DISSIPATION);
        let apart = tree.levels.iter().zip(&boxes).flat_map(|(a, b)| a[0].grid.raw().iter().zip(b.raw())).fold(0.0f64, |m, (x, y)| m.max((x - y).abs()));
        println!("gt_xx minus the exact slice at t = {dt}, in 1e-6, by the point's number from the middle; the box ends at 32. Largest difference of any variable from the program's own step: {apart:e}");
        println!("{:>7}{}", "h", (20..=32).map(|p| format!("{p:>8}")).collect::<String>());
        for l in (0..levels).rev() {
            let v = (20..=32).map(|p| (((32 + p) * N + 32) * N + 32) * F + Z_GT).map(|i| format!("{:>8.2}", 1e6 * (boxes[l].raw()[i] - trace.exact[l][i])));
            println!("{:>7.4}{}", h(l), v.collect::<String>());
        }
    }
}
