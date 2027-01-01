//! What each order reproduces exactly, how fast its error falls, and that a tree uses it wherever it takes values from a parent.

use super::{Edges, JoinOrder};
use crate::mesh::refinement::Refined;
use crate::mesh::refinement_tree::{RefineCriterion, RefinedTree, RegridSettings};
use crate::spacetime::z4c::Z_ALPHA;
use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::collections::BTreeMap;

type V = [f64; 3];

/// A polynomial of degree `d` in each coordinate, with every power and mixed terms.
fn poly(d: i32) -> impl Fn(V) -> f64 + Sync + Copy {
    move |x: V| {
        let p = |v: f64, s: f64| (0..=d).map(|k| (s + 0.3 * k as f64) * (0.4 * v).powi(k)).sum::<f64>();
        p(x[0], 1.0) * p(x[1], -0.7) * p(x[2], 0.4)
    }
}

fn filled(n: usize, h: f64, o: V, f: impl Fn(V) -> f64 + Sync) -> Z4cGrid {
    let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
    g.fill_from_adm(|x| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], f([x[0] + o[0], x[1] + o[1], x[2] + o[2]]), [0.0; 3]));
    g
}

/// The band of a box of 17 points filled from a parent of 25 with `f`: per kind of point (faces it is near: 1 a face's band, 2 an edge's, 3 a
/// corner's; and along how many axes it lies between parent points) the largest error, over the largest |f| in the band.
fn band_errors(join: JoinOrder, h: f64, f: impl Fn(V) -> f64 + Sync + Copy) -> BTreeMap<(usize, usize), f64> {
    let (o, pn, n) = ([h, -2.0 * h, 0.0], 25, 17);
    let parent = filled(pn, h, [0.0; 3], f);
    let mut child = filled(n, 0.5 * h, o, |_| 0.0);
    Refined::fill_band(&mut child, pn, h, o, parent.raw(), parent.raw(), None, 0.0, join);
    let near = |i: usize| i < 3 || i >= n - 3;
    let mut largest = 0.0f64;
    let mut all = BTreeMap::new();
    for i in (0..n.pow(3)).map(|p| [p / (n * n), (p / n) % n, p % n]) {
        let faces = i.iter().filter(|&&v| near(v)).count();
        if faces > 0 {
            let x = child.point(i[0], i[1], i[2]);
            let want = f([x[0] + o[0], x[1] + o[1], x[2] + o[2]]);
            let e = (child.get(i[0], i[1], i[2], Z_ALPHA) - want).abs();
            largest = largest.max(want.abs());
            let worst = all.entry((faces, i.iter().filter(|&&v| v % 2 == 1).count())).or_insert(0.0f64);
            *worst = worst.max(e);
        }
    }
    all.values_mut().for_each(|e| *e /= largest);
    all
}

/// Order 6 reproduces degree 5, order 4 degree 3, at every kind of band point: faces, edges and corners, coincident with parent points and
/// between them along one, two and three axes. One degree more is reproduced at coincident points only.
#[test]
fn the_band_is_exact_to_the_orders_degree() {
    for (join, degree) in [(JoinOrder::Four, 3), (JoinOrder::Six, 5)] {
        let (exact, not) = (band_errors(join, 0.4, poly(degree)), band_errors(join, 0.4, poly(degree + 1)));
        println!("{join:?}: degree {degree}: {exact:?}\n   degree {}: {not:?}", degree + 1);
        assert_eq!(exact.keys().copied().collect::<Vec<_>>(), (1..=3).flat_map(|f| (0..=3).map(move |b| (f, b))).collect::<Vec<_>>());
        assert!(exact.values().all(|&e| e < 1e-13));
        assert!(not.iter().all(|(&(_, between), &e)| if between == 0 { e < 1e-13 } else { e > 1e-7 }));
    }
}

/// On a smooth function the errors fall as h⁴ and h⁶, and order 6 has the smaller one.
#[test]
fn the_error_falls_with_the_order() {
    let f = |x: V| (1.3 * x[0]).sin() * (0.9 * x[1] + 0.2).cos() * (0.7 * x[2]).exp();
    let worst = |join, h| band_errors(join, h, f).into_values().fold(0.0, f64::max);
    let [four, six] = [JoinOrder::Four, JoinOrder::Six].map(|j| [0.2, 0.1].map(|h| worst(j, h)));
    let rate = |e: [f64; 2]| (e[0] / e[1]).log2();
    println!("order 4: {:.2e}, {:.2e} (rate {:.2}); order 6: {:.2e}, {:.2e} (rate {:.2})", four[0], four[1], rate(four), six[0], six[1], rate(six));
    // (the box is twice as small too, so the function's derivatives at the band differ a little)
    assert!((rate(four) - 4.0).abs() < 0.5 && (rate(six) - 6.0).abs() < 0.6);
    assert!(six[0] < 0.1 * four[0] && six[1] < 0.03 * four[1]);
}

/// The weights at a parent point are 0 and 1 to the bit, they add up to 1, and a stencil never leaves the box.
#[test]
fn the_weights_at_a_point_and_at_the_ends() {
    for join in [JoinOrder::Four, JoinOrder::Six] {
        let (n, h, w) = (13, 0.25, join.points());
        for k in 0..=48 {
            let x = (k as f64 / 4.0 - 6.0) * h;
            let Some((base, wt)) = join.stencil(x, n, h) else { continue };
            assert!(base + w <= n && (wt.iter().sum::<f64>() - 1.0).abs() < 1e-14 && wt[w..].iter().all(|v| *v == 0.0));
            if k % 4 == 0 {
                assert!(wt.iter().enumerate().all(|(j, v)| *v == ((base + j) * 4 == k) as u8 as f64), "{join:?} {k}: {base} {wt:?}");
            }
        }
        let found = |k: f64| join.stencil((k - 6.0) * h, n, h).is_some();
        let reach = (w / 2 - 1) as f64;
        assert!(found(reach) && !found(reach - 0.25) && found(12.0 - reach - 0.75) && !found(12.5 - reach));
        // a box at the margin does not read the outer three points on the low side
        assert_eq!(join.stencil((join.margin() as f64 - 6.0) * h, n, h).map(|s| s.0), Some(3));
        assert_eq!((JoinOrder::of(w), JoinOrder::of(5)), (Some(join), None));
    }
}

fn boxes(cells: [i64; 3], n: usize) -> Vec<Vec<(Z4cGrid, V)>> {
    let g = |n, h| Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
    vec![vec![(g(33, 0.4), [0.0; 3])], vec![(g(n, 0.2), cells.map(|c| c as f64 * 0.4))]]
}

/// Order 6 needs five cells to the parent's faces, one more than order 4: a tree without that room is refused by name and stays as it is; one with
/// it takes it, and a move that would use the room up is refused.
#[test]
fn a_box_without_room_is_refused() {
    // a box of 17 points covers 4 cells to each side; the parent 16
    let mut near = RefinedTree::new(boxes([8, 0, 0], 17)).unwrap();
    let e = near.set_join_order(JoinOrder::Six).unwrap_err().to_string();
    println!("{e}");
    assert!(e.contains("join_order = 6") && e.contains("must lie 5 cells") && e.contains("the box of level 1"));
    assert_eq!(near.join_order(), JoinOrder::Four);
    near.set_join_order(JoinOrder::Four).unwrap();
    let mut room = RefinedTree::new(boxes([7, 0, 0], 17)).unwrap();
    room.set_join_order(JoinOrder::Six).unwrap();
    assert!(room.follow_target(1, [3.2, 0.0, 0.0]).unwrap_err().contains("would leave its parent"));
    let place = |x: f64| vec![vec![(33, [0.0; 3], 0)], vec![(17, [x, 0.0, 0.0], 0)]];
    assert!(room.set_layout(&place(3.2)).unwrap_err().contains("join_order = 6"));
    room.set_layout(&place(2.8)).unwrap();
}

/// Points a box newly covers when it moves, when two merge and when it is made anew are filled in the tree's order: data of degree 5 stay
/// exact with 6 and not with 4.
#[test]
fn moved_merged_and_new_boxes_take_the_order() {
    let f = poly(5);
    let error = |t: &RefinedTree| {
        let of = |b: &crate::mesh::refinement_tree::Node| {
            let (n, g) = (b.grid.n(), &b.grid);
            (0..n.pow(3)).map(|p| [p / (n * n), (p / n) % n, p % n]).fold(0.0f64, |m, i| {
                let x = g.point(i[0], i[1], i[2]);
                m.max((g.get(i[0], i[1], i[2], Z_ALPHA) - f(std::array::from_fn(|a| x[a] + b.origin[a]))).abs())
            })
        };
        t.levels[1].iter().map(of).fold(0.0, f64::max)
    };
    let tree = |layout, join| {
        let mut t = RefinedTree::new(layout).unwrap();
        t.fill_from_adm(|x| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], f(x), [0.0; 3]));
        t.set_join_order(join).unwrap();
        t
    };
    let [four, six] = [JoinOrder::Four, JoinOrder::Six].map(|join| {
        let mut moved = tree(boxes([0; 3], 17), join);
        assert!(moved.follow_target(1, [1.2, -0.8, 0.4]).unwrap());
        let mut two = boxes([-5, 0, 0], 17);
        two[1].push((Z4cGrid::new(17, 0.2, Z4cBoundary::Sommerfeld), [2.0, 0.0, 0.0]));
        let mut merged = tree(two, join);
        assert!(merged.follow(1, &[[-1.2, 0.4, 0.0], [1.2, -0.4, 0.0]]).unwrap() && merged.levels[1].len() == 1);
        let mut new = tree(boxes([0; 3], 17), join);
        let tags = |_: usize, x: V, _: f64| (x[0] - 1.6).abs() < 0.9 && x[1].abs() < 0.9 && x[2].abs() < 0.9;
        let s = RegridSettings { criterion: RefineCriterion::None, ..Default::default() };
        assert!(new.regrid(&s, Some(&tags)).unwrap().changed);
        [error(&moved), error(&merged), error(&new)]
    });
    println!("moved, merged, new: order 4 {four:?}, order 6 {six:?}");
    assert!(four.iter().all(|&e| e > 1e-4) && six.iter().all(|&e| e < 1e-11));
}

/// A regrid keeps order 6's five cells between a box and its parent's faces.
#[test]
fn a_regrid_keeps_the_wider_margin() {
    let tags = |_: usize, x: V, _: f64| x[0] > 4.0;
    let s = RegridSettings { criterion: RefineCriterion::None, ..Default::default() };
    let gap = [JoinOrder::Four, JoinOrder::Six].map(|join| {
        let mut t = RefinedTree::new(boxes([0; 3], 17)).unwrap();
        t.set_join_order(join).unwrap();
        let r = t.regrid(&s, Some(&tags)).unwrap();
        assert!(r.changed && r.clipped > 0);
        t.levels[1].iter().map(|b| ((6.4 - b.origin[0].abs() - b.half_width()) / 0.4).round() as usize).min().unwrap()
    });
    assert_eq!(gap, [4, 5]);
}

/// Where the parent's copies begin, and when filling the edge again can change it: counted from the stencils themselves. At every filled
/// point of a box the innermost parent point with a weight is found; the edge feels the copies if that point is one of them.
#[test]
fn the_edge_is_filled_again_where_that_can_change_it() {
    let (pn, h) = (41usize, 0.5);
    for join in [JoinOrder::Four, JoinOrder::Six] {
        for uncopied in 0..=Edges::MOST_UNCOPIED {
            let edges = Edges { uncopied, ..Edges::default() };
            assert_eq!(edges.copied_from(), 4 + 2 * uncopied);
            let n = 45usize;
            let deepest = (0..edges.width())
                .flat_map(|i| {
                    let (base, w) = join.stencil((i as f64 - (n - 1) as f64 / 2.0) * 0.5 * h, pn, h).unwrap();
                    w.into_iter().enumerate().filter(|(_, w)| *w != 0.0).map(move |(k, _)| base + k).collect::<Vec<_>>()
                })
                .max()
                .unwrap();
            // the parent's point on which the box's point 0 lies
            let first = (pn - 1) / 2 - (n - 1) / 4;
            let reads = 2 * (deepest - first) >= edges.copied_from();
            assert_eq!(edges.refill_acts(join), reads, "{join:?}, {uncopied}");
            let refill = Edges { refill: true, ..edges };
            assert_eq!(refill.check(join).is_ok(), reads);
        }
    }
    let e = Edges { refill: true, ..Edges::default() }.check(JoinOrder::Four).unwrap_err();
    assert!(e.contains("join_refill = true has no effect with join_order = 4 and join_uncopied = 1") && e.ends_with("use join_uncopied = 0, or join_order = 6"), "{e}");
    let e = Edges { uncopied: 9, ..Edges::default() }.check(JoinOrder::Four).unwrap_err();
    assert!(e.contains("join_uncopied = 9") && e.contains("0 to 8"), "{e}");
}
