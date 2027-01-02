//! What passes between the levels of a tree of boxes, against functions known exactly: the values a box's band takes from its parent, in
//! time and (for the generalized harmonic system, whose tree has its own operators) in space, and the values the parent takes back. The
//! interpolation in space of the Z4 family's tree is tested in [`super::join`].

use super::join::JoinOrder;
use super::refinement::{Refined, RESTRICT_MARGIN};
use crate::spacetime::gh::grid::{GhBoundary, GhGrid, BAND};
use crate::spacetime::gh::tree::GhTree;
use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

type V = [f64; 3];

const PARENT: usize = 25;
const CHILD: usize = 17;

/// Two trees' operators behind one interface: the grids as flat arrays of points and fields.
#[derive(Clone, Copy, Debug)]
enum Tree {
    Z4(JoinOrder),
    /// (with differences of sixth order: a band of four points)
    Harmonic(JoinOrder, bool),
}

const HARMONIC: [Tree; 4] = [
    Tree::Harmonic(JoinOrder::Four, false),
    Tree::Harmonic(JoinOrder::Six, false),
    Tree::Harmonic(JoinOrder::Four, true),
    Tree::Harmonic(JoinOrder::Six, true),
];
const TREES: [Tree; 6] = [Tree::Z4(JoinOrder::Four), Tree::Z4(JoinOrder::Six), HARMONIC[0], HARMONIC[1], HARMONIC[2], HARMONIC[3]];

impl Tree {
    fn fields(self) -> usize {
        match self {
            Tree::Z4(_) => 22,
            Tree::Harmonic(..) => 24,
        }
    }

    fn band_points(self) -> usize {
        match self {
            Tree::Harmonic(_, true) => BAND + 1,
            _ => BAND,
        }
    }

    /// The child's array after its band is filled at fraction `s` of a parent step from the parent's states before the last step (if given),
    /// before and after this one. The parent is centred on the origin, the child on `o`.
    fn band(self, h: f64, o: V, older: Option<&[f64]>, old: &[f64], new: &[f64], s: f64) -> Vec<f64> {
        match self {
            Tree::Z4(join) => {
                let mut c = Z4cGrid::new(CHILD, 0.5 * h, Z4cBoundary::Sommerfeld);
                c.raw_mut().fill(f64::NAN);
                Refined::fill_band(&mut c, PARENT, h, o, old, new, older, s, join);
                c.raw().to_vec()
            }
            Tree::Harmonic(join, sixth) => {
                let mut c = GhGrid::new(CHILD, 0.5 * h, GhBoundary::Fixed, o);
                c.set_sixth_order(sixth).unwrap();
                c.raw_mut().fill(f64::NAN);
                GhTree::fill_band(&mut c, (old, new, older, PARENT, h, [0.0; 3]), s, join);
                c.raw().to_vec()
            }
        }
    }

    /// The parent's array after the child gave its values back.
    fn restricted(self, h: f64, o: V, parent: &[f64], child: &[f64]) -> Vec<f64> {
        match self {
            Tree::Z4(_) => {
                let mut p = Z4cGrid::new(PARENT, h, Z4cBoundary::Sommerfeld);
                let mut c = Z4cGrid::new(CHILD, 0.5 * h, Z4cBoundary::Sommerfeld);
                p.raw_mut().copy_from_slice(parent);
                c.raw_mut().copy_from_slice(child);
                Refined::restrict(&mut p, &c, crate::mesh::place::nearest([0.0; 3], o, h), crate::mesh::nested::RESTRICT_MARGIN);
                p.raw().to_vec()
            }
            Tree::Harmonic(..) => {
                let mut p = GhGrid::new(PARENT, h, GhBoundary::Fixed, [0.0; 3]);
                let mut c = GhGrid::new(CHILD, 0.5 * h, GhBoundary::Fixed, o);
                p.raw_mut().copy_from_slice(parent);
                c.raw_mut().copy_from_slice(child);
                GhTree::restrict(&mut p, &c);
                p.raw().to_vec()
            }
        }
    }
}

/// `f(x, field)` on `n`³ points about `o`.
fn sampled(n: usize, h: f64, o: V, fields: usize, f: impl Fn(V, usize) -> f64) -> Vec<f64> {
    let x = |i: usize, a: usize| (i as f64 - 0.5 * (n as f64 - 1.0)) * h + o[a];
    (0..n.pow(3) * fields).map(|q| (q / fields, q % fields)).map(|(p, k)| f([x(p / (n * n), 0), x((p / n) % n, 1), x(p % n, 2)], k)).collect()
}

/// The largest error of a filled band against `f`; every point outside the band must be as it was.
fn band_error(tree: Tree, h: f64, o: V, got: &[f64], f: impl Fn(V, usize) -> f64) -> f64 {
    let (n, nf) = (CHILD, tree.fields());
    let want = sampled(n, 0.5 * h, o, nf, f);
    let band = tree.band_points();
    let near = |i: usize| i < band || i >= n - band;
    let mut worst = 0.0f64;
    for (q, (g, w)) in got.iter().zip(&want).enumerate() {
        let p = q / nf;
        if near(p / (n * n)) || near((p / n) % n) || near(p % n) {
            assert!(g.is_finite(), "{tree:?}: a band point was left out");
            worst = worst.max((g - w).abs());
        } else {
            assert!(g.is_nan(), "{tree:?}: a point inside the band was written");
        }
    }
    worst
}

/// Linear in space (every order reproduces it), different in every field.
fn plane(x: V, k: usize) -> f64 {
    1.0 + 0.1 * k as f64 + 0.3 * x[0] - 0.2 * x[1] + (0.5 - 0.02 * k as f64) * x[2]
}

/// The band in time: with the state before the last step the parabola through three states (exact for t², third order), without it the straight
/// line (exact for t, second order); at the fractions of a step the stages of the child's two steps use.
#[test]
fn the_band_follows_the_parent_in_time() {
    let (h, o) = (0.3, [0.3, -0.6, 0.0]);
    for tree in TREES {
        for (with_older, order) in [(true, 3usize), (false, 2)] {
            for s in [0.0, 0.25, 0.5, 0.75, 1.0] {
                let error = |dt: f64, g: &dyn Fn(f64) -> f64| {
                    let at = |t: f64| sampled(PARENT, h, [0.0; 3], tree.fields(), |x, k| g(t) * plane(x, k));
                    let older = with_older.then(|| at(-dt));
                    let got = tree.band(h, o, older.as_deref(), &at(0.0), &at(dt), s);
                    band_error(tree, h, o, &got, |x, k| g(s * dt) * plane(x, k))
                };
                // the highest power it keeps, and the next, which it must miss between the states
                let kept = error(0.4, &|t| 0.7 - 1.1 * t + if with_older { 2.3 * t * t } else { 0.0 });
                assert!(kept < 1e-13, "{tree:?}, s = {s}: {kept:.1e}");
                if s == 0.0 || s == 1.0 {
                    continue;
                }
                let wave = |t: f64| (1.3 * t + 0.4).sin();
                let e = [0.2, 0.1, 0.05].map(|dt| error(dt, &wave));
                let rates = [(e[0] / e[1]).log2(), (e[1] / e[2]).log2()];
                println!("{tree:?}, three states {with_older}, s = {s}: {:.2e} {:.2e} {:.2e}, orders {:.2} {:.2}", e[0], e[1], e[2], rates[0], rates[1]);
                assert!(rates.iter().all(|r| (r - order as f64).abs() < 0.25), "{tree:?}, s = {s}: orders {rates:?}, not {order}");
            }
        }
    }
}

/// The harmonic tree's band in space, at faces, edges and corners: 4 points per axis are exact for cubic functions and of fourth order on a
/// smooth one, 6 points for degree 5 and of sixth order; one degree more is missed. So with a band of three points and of four.
#[test]
fn the_harmonic_band_has_the_order_of_its_join_in_space() {
    for tree in HARMONIC {
        let Tree::Harmonic(join, _) = tree else { unreachable!() };
        let degree = join.points() as i32 - 1;
        let error = |h: f64, f: &dyn Fn(V, usize) -> f64| {
            let o = [h, -2.0 * h, 0.0];
            let p = sampled(PARENT, h, [0.0; 3], tree.fields(), f);
            band_error(tree, h, o, &tree.band(h, o, None, &p, &p, 0.0), f)
        };
        let power = |d: i32| move |x: V, k: usize| (0..3).map(|a| 1.0 + (0.2 + 0.01 * k as f64) * x[a] + (0.3 * x[a]).powi(d)).product::<f64>();
        let (kept, missed) = (error(0.4, &power(degree)), error(0.4, &power(degree + 1)));
        let wave = |x: V, k: usize| (1.3 * x[0] + 0.7).sin() * (0.9 * x[1] + 0.1 * k as f64).cos() * (0.7 * x[2]).exp();
        let e = [0.1, 0.05, 0.025].map(|h| error(h, &wave));
        let rates = [(e[0] / e[1]).log2(), (e[1] / e[2]).log2()];
        println!("{tree:?}: degree {degree} {kept:.1e}, {} {missed:.1e}; {e:?}, orders {rates:.2?}", degree + 1);
        assert!(kept < 1e-12 && missed > 1e-6);
        // (the boxes shrink with the spacing, so the derivatives at the band differ a little)
        assert!(rates.iter().all(|r| (r - join.points() as f64).abs() < 0.4), "{rates:?}");
    }
}

/// The parent takes the child's own value at every point they share inside the child's margin, bit for bit, and nothing else changes.
#[test]
fn the_parent_takes_the_childs_values() {
    let h = 0.25;
    for tree in TREES {
        for cells in [[0i64, 0, 0], [3, -2, 1], [-4, 4, 4]] {
            let o = cells.map(|c| c as f64 * h);
            let nf = tree.fields();
            let parent: Vec<f64> = (0..PARENT.pow(3) * nf).map(|q| -1.0 - q as f64).collect();
            let child: Vec<f64> = (0..CHILD.pow(3) * nf).map(|q| 1.0 + q as f64).collect();
            let got = tree.restricted(h, o, &parent, &child);
            let mut taken = 0;
            for (q, v) in got.iter().enumerate() {
                let (p, k) = (q / nf, q % nf);
                let i = [p / (PARENT * PARENT), (p / PARENT) % PARENT, p % PARENT];
                // the shared point's index in the child, two child cells to a parent cell, counted from the centres
                let c: [i64; 3] = std::array::from_fn(|a| (CHILD as i64 - 1) / 2 + 2 * (i[a] as i64 - (PARENT as i64 - 1) / 2 - cells[a]));
                let margin = RESTRICT_MARGIN as i64;
                let inside = c.iter().all(|&c| c >= margin && c < CHILD as i64 - margin);
                let want = if inside { 1.0 + (((c[0] as usize * CHILD + c[1] as usize) * CHILD + c[2] as usize) * nf + k) as f64 } else { parent[q] };
                assert_eq!(*v, want, "{tree:?}, child at {cells:?}: parent point {i:?} (child {c:?}), field {k}");
                taken += (inside && k == 0) as usize;
            }
            assert!(taken >= 27, "{taken}");
        }
    }
}
