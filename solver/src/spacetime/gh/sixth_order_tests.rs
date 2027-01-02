//! Differences of sixth order ([`GhGrid::set_sixth_order`]): the criteria S1, S2, S3 and S6 of
//! `verification/sixth-order-0.20/PLAN.md`, and the refusals.

use super::Excision;
use super::data::{self, GaugeWave, KerrSchild, Spacetime};
use super::equations::{G, GhParams, H, NF, Q, SYM3};
use super::grid::{GhBoundary, GhGrid, PointDerivs, PointKernel, SIXTH_ORDER};
use super::testbeds::{GhTestbed, initial_grid};
use super::run::refuse_copies;
use super::tree::GhTree;
use crate::mesh::join::JoinOrder;
use std::f64::consts::PI;

/// The settings of check 8.
fn params() -> GhParams {
    GhParams {
        gamma0: 1.0,
        ..GhParams::default()
    }
}

fn sixth(mut g: GhGrid) -> GhGrid {
    g.set_sixth_order(true).unwrap();
    g
}

/// The root mean square error of one derivative, and the largest value of all those that must vanish, for a wave of length 1 along
/// each axis of `axes` in every field.
fn derivative_error(
    n: usize,
    axes: &[usize],
    value: impl Fn(&PointDerivs) -> f64,
    exact: impl Fn([f64; 3]) -> f64,
) -> f64 {
    let dims = std::array::from_fn(|a| if axes.contains(&a) { n } else { 1 });
    let mut g = sixth(GhGrid::new_box(dims, 1.0 / n as f64));
    g.fill(|x| [wave(axes, x, None); NF]);
    let mut squares = 0.0;
    for p in 0..g.npts() {
        let [ix, iy, iz] = [
            p / (dims[1] * dims[2]),
            (p / dims[2]) % dims[1],
            p % dims[2],
        ];
        let d = g.point_derivs(ix, iy, iz, 10);
        // nothing depends on the other axes
        for a in (0..3).filter(|a| !axes.contains(a)) {
            assert!(d.d1[a].iter().all(|v| *v == 0.0));
            assert!((0..3).all(|b| d.d2[SYM3[a][b]].iter().all(|v| *v == 0.0)));
        }
        squares += (value(&d) - exact(g.point(ix, iy, iz))).powi(2);
    }
    (squares / g.npts() as f64).sqrt()
}

/// Π sin(2π x_a + phase) over `axes`; the axes in `derived` have their sine replaced by 2π times the cosine.
fn wave(axes: &[usize], x: [f64; 3], derived: Option<&[usize]>) -> f64 {
    let phase = [0.3, 0.7, 1.1];
    axes.iter()
        .map(|&a| {
            let y = 2.0 * PI * x[a] + phase[a];
            if derived.is_some_and(|d| d.contains(&a)) {
                2.0 * PI * y.cos()
            } else {
                y.sin()
            }
        })
        .product()
}

/// S2: each derivative alone, on a sine, is of order 5.8 to 6.2 between 32 and 64 points a wavelength.
#[test]
fn s2_each_derivative_is_of_sixth_order() {
    let judge = |name: String, error: &dyn Fn(usize) -> f64| {
        let (coarse, fine) = (error(32), error(64));
        let order = (coarse / fine).log2();
        eprintln!("S2 {name}: {coarse:.4e}, {fine:.4e}, order {order:.3}");
        assert!((5.8..=6.2).contains(&order), "{name}: order {order}");
    };
    for a in 0..3 {
        // the first field and the last one that has the derivative
        for f in [0, NF - 1] {
            judge(format!("first along {a}, field {f}"), &|n| {
                derivative_error(n, &[a], |d| d.d1[a][f], |x| wave(&[a], x, Some(&[a])))
            });
        }
        for f in [0, 9] {
            judge(format!("second along {a}, field {f}"), &|n| {
                let exact = |x| -4.0 * PI * PI * wave(&[a], x, None);
                derivative_error(n, &[a], |d| d.d2[SYM3[a][a]][f], exact)
            });
        }
    }
    for (a, b) in [(0, 1), (0, 2), (1, 2)] {
        for f in [0, 9] {
            judge(format!("mixed along {a} and {b}, field {f}"), &|n| {
                let exact = |x| wave(&[a, b], x, Some(&[a, b]));
                derivative_error(n, &[a, b], |d| d.d2[SYM3[a][b]][f], exact)
            });
        }
    }
}

/// The dissipation multiplies a wave of `waves` periods on n points by −(σ/h) sin⁸(π waves/n), and leaves H_a alone.
#[test]
fn the_dissipation_has_its_symbol_and_damps() {
    let (n, sigma) = (32usize, 0.3);
    let h = 1.0 / n as f64;
    for axis in 0..3 {
        for waves in [1, 5, n / 2] {
            let mut g = sixth(GhGrid::new_box(
                std::array::from_fn(|a| if a == axis { n } else { 1 }),
                h,
            ));
            let amplitude = 1e-3;
            g.fill(|x| {
                let mut u: [f64; NF] = std::array::from_fn(GhGrid::flat);
                let wave = amplitude * (2.0 * PI * waves as f64 * x[axis] + 0.4).cos();
                u.iter_mut().for_each(|u| *u += wave);
                u
            });
            let (with, without) = (g.rhs(&params(), sigma), g.rhs(&params(), 0.0));
            let rate = -sigma / h * (PI * waves as f64 / n as f64).sin().powi(8);
            for (k, (a, b)) in with.iter().zip(&without).enumerate() {
                let f = k % NF;
                if f >= H {
                    assert_eq!(a.to_bits(), b.to_bits());
                } else {
                    let exact = rate * (g.raw()[k] - GhGrid::flat(f));
                    assert!(
                        (a - b - exact).abs() < 1e-12,
                        "axis {axis}, {waves} waves, field {f}: {} and {exact}",
                        a - b
                    );
                }
            }
        }
    }
}

/// The gauge wave of amplitude 0.1 to t = `t_end` with a time step of 1/16 of the spacing: the error of g_xx falls at an order of
/// at least 5.5 from ρ = 1 to 2, as root mean square and as largest value.
fn gauge_wave_converges(t_end: usize) {
    let wave = GaugeWave { amplitude: 0.1 };
    let errors = [1usize, 2].map(|rho| {
        let mut g = sixth(initial_grid(GhTestbed::GaugeWave { amplitude: 0.1 }, rho));
        let n = g.n();
        for _ in 0..16 * n * t_end {
            g.step_rk4(g.h() / 16.0, &params(), 0.1);
        }
        let errors: Vec<f64> = (0..n)
            .map(|i| g.at(i, 0, 0)[G + 4] - wave.metric(t_end as f64, g.point(i, 0, 0))[4])
            .collect();
        let rms = (errors.iter().map(|e| e * e).sum::<f64>() / n as f64).sqrt();
        [rms, errors.iter().fold(0.0, |m: f64, e| m.max(e.abs()))]
    });
    for (k, name) in ["root mean square", "largest"].into_iter().enumerate() {
        let order = (errors[0][k] / errors[1][k]).log2();
        eprintln!(
            "S3 {name}: {:.4e}, {:.4e}, order {order:.3}",
            errors[0][k], errors[1][k]
        );
        assert!(order >= 5.5, "{name}: order {order}");
    }
}

/// S3 to t = 1.
#[test]
fn gauge_wave_converges_at_sixth_order_over_one_crossing() {
    gauge_wave_converges(1);
}

/// S3: to t = 10.
#[test]
#[ignore = "one to two minutes on four threads"]
fn s3_gauge_wave_converges_at_sixth_order() {
    gauge_wave_converges(10);
}

/// Noise of 10⁻¹⁰ on flat space, 50 × 4 × 4 points, with the settings of check 8: the largest departure from flat space, of the
/// metric and of all evolved fields, is at no step more than 10 times the largest within the first crossing.
fn noise_does_not_grow(crossings: usize) {
    let h = 1.0 / 50.0;
    let mut g = sixth(GhGrid::new_box([50, 4, 4], h));
    g.fill(|_| std::array::from_fn(GhGrid::flat));
    data::add_noise(g.raw_mut(), 1);
    let largest = |g: &GhGrid| {
        let mut m = [0.0f64; 2];
        for (k, v) in g.raw().iter().enumerate() {
            let f = k % NF;
            let v = (v - GhGrid::flat(f)).abs();
            assert!(v.is_finite());
            m[1] = m[1].max(v);
            if f < G + 10 {
                m[0] = m[0].max(v);
            }
        }
        m
    };
    let (mut first, mut all) = (largest(&g), largest(&g));
    let steps_a_crossing = 200;
    for step in 1..=crossings * steps_a_crossing {
        g.step_rk4(0.25 * h, &params(), 0.1);
        let now = largest(&g);
        for k in 0..2 {
            all[k] = all[k].max(now[k]);
            if step <= steps_a_crossing {
                first[k] = first[k].max(now[k]);
            }
        }
        if step % (crossings / 5 * steps_a_crossing) == 0 {
            eprintln!(
                "S6 t = {}: metric {:.3e}, all fields {:.3e}",
                step / steps_a_crossing,
                now[0],
                now[1]
            );
        }
    }
    for (k, name) in ["metric", "all fields"].into_iter().enumerate() {
        eprintln!(
            "S6 {name}: first crossing {:.4e}, whole run {:.4e}, ratio {:.3}",
            first[k],
            all[k],
            all[k] / first[k]
        );
        assert!(
            all[k] <= 10.0 * first[k],
            "{name}: {} after {}",
            all[k],
            first[k]
        );
    }
}

/// The first 10 of the 100 crossings of S6.
#[test]
fn noise_does_not_grow_over_ten_crossings() {
    noise_does_not_grow(10);
}

/// S6: over 100 crossings.
#[test]
#[ignore = "about three minutes on four threads"]
fn s6_noise_does_not_grow() {
    noise_does_not_grow(100);
}

/// S1: a grid whose option was set and taken back has the bits of one that never had it; with the option the values differ.
#[test]
fn the_option_taken_back_leaves_no_trace() {
    let start = initial_grid(GhTestbed::GaugeWave { amplitude: 0.1 }, 1);
    assert!(!start.sixth_order());
    let mut back = sixth(start.clone());
    back.set_sixth_order(false).unwrap();
    let run = |mut g: GhGrid| {
        (0..5).for_each(|_| g.step_rk4(0.25 * g.h(), &params(), 0.1));
        g.raw().iter().map(|v| v.to_bits()).collect::<Vec<_>>()
    };
    let plain = run(start.clone());
    assert_eq!(plain, run(back));
    assert_ne!(plain, run(sixth(start)));
}

/// Kerr–Schild data of a hole without spin on a cube with a fixed band, the hole's centre between the points.
fn hole_on_a_cube(n: usize, h: f64, place: [f64; 3]) -> GhGrid {
    let hole = KerrSchild::schwarzschild(1.0);
    let mut g = GhGrid::new(n, h, GhBoundary::Fixed, place.map(|b| b * h));
    g.fill(|x| data::fields(&hole, 0.0, x));
    g
}

/// The shift term multiplies a wave of g_tt by −(17/720)(β^i)² 256 sin⁸(kh/2)/h², and changes nothing else.
#[test]
fn the_shift_term_has_its_symbol() {
    let (n, h) = (24usize, 0.1);
    let (shift, gtt) = ([0.3, -0.5, 1.2], G);
    for axis in 0..3 {
        for waves in [1, 7, n / 2] {
            let dims = std::array::from_fn(|a| if a == axis { n } else { 1 });
            let mut g = sixth(GhGrid::new_box(dims, h));
            let wave = |x: [f64; 3]| {
                1e-3 * (2.0 * PI * waves as f64 * x[axis] / (n as f64 * h) + 0.4).cos()
            };
            g.fill(|x| {
                let mut u: [f64; NF] = std::array::from_fn(GhGrid::flat);
                u[gtt] += wave(x);
                (0..3).for_each(|a| u[G + 1 + a] = shift[a]);
                u
            });
            let without = g.rhs(&params(), 0.0);
            g.set_shift_term(true);
            let with = g.rhs(&params(), 0.0);
            let symbol = 256.0 * (PI * waves as f64 / n as f64).sin().powi(8);
            for (k, (a, b)) in with.iter().zip(&without).enumerate() {
                let i = k / NF;
                let exact = if k % NF == Q + gtt {
                    let x = g.point(
                        if axis == 0 { i } else { 0 },
                        if axis == 1 { i } else { 0 },
                        if axis == 2 { i } else { 0 },
                    );
                    -17.0 / 720.0 * shift[axis].powi(2) * symbol * wave(x) / (h * h)
                } else {
                    0.0
                };
                assert!(
                    (a - b - exact).abs() < 1e-11,
                    "axis {axis}, {waves} waves, field {}: {} and {exact}",
                    k % NF,
                    a - b
                );
            }
        }
    }
}

/// Next to the sphere no point with time derivatives of its own reads an excised one: with the excised points not a number, every
/// rate is a number. Every other evolved point has one source, which is such a point and lies farther out.
#[test]
fn no_rate_reads_an_excised_point() {
    for (h, place) in [
        (0.25, [0.0; 3]),
        (0.2, [0.3, 0.2, 0.1]),
        (0.2, [0.5, 0.5, 0.5]),
    ] {
        let mut g = sixth(hole_on_a_cube(37, h, place));
        g.set_shift_term(true);
        g.set_excision(Some(Excision::sphere([0.0; 3], 1.5)))
            .unwrap();
        let n = g.n();
        let radius = |p: usize| {
            let x = g.point(p / (n * n), (p / n) % n, p % n);
            (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt()
        };
        let mut copied = vec![false; g.npts()];
        for c in g.copy_list() {
            assert!(!copied[c.point] && c.src[0] == c.src[1]);
            copied[c.point] = true;
            assert!(radius(c.src[0]) > radius(c.point));
        }
        assert!(
            g.copy_list()
                .iter()
                .all(|c| !copied[c.src[0]] && g.active(c.src[0]))
        );
        let largest = (0..g.npts())
            .filter(|p| copied[*p])
            .map(radius)
            .fold(0.0, f64::max);
        assert_eq!(largest, g.copied_radius());
        assert!(
            largest > 1.5 + 2.0 * h && largest < 1.5 + 4.3 * h,
            "{largest}"
        );
        let excised: Vec<usize> = (0..g.npts()).filter(|p| !g.active(*p)).collect();
        for p in &excised {
            g.raw_mut()[p * NF..][..NF].fill(f64::NAN);
        }
        let rates = g.rhs(&params(), 0.5);
        assert!(rates.iter().all(|v| v.is_finite()));
        // every evolved point away from the band has rates, of its own or copied
        let band = g.band();
        assert_eq!(band, 4);
        for p in (0..g.npts()).filter(|p| g.active(*p)) {
            let inside = [p / (n * n), (p / n) % n, p % n]
                .iter()
                .all(|i| *i >= band && i + band < n);
            assert_eq!(rates[p * NF..][..H].iter().any(|v| *v != 0.0), inside);
        }
    }
}

/// The option on a grid with a sphere gives the same grid as the sphere on a grid with the option, and taken back it leaves no trace.
#[test]
fn the_order_of_sphere_and_option_does_not_matter() {
    let sphere = Some(Excision::sphere([0.0; 3], 1.5));
    let bits = |g: &GhGrid| {
        g.rhs(&params(), 0.5)
            .iter()
            .map(|v| v.to_bits())
            .collect::<Vec<_>>()
    };
    let plain = {
        let mut g = hole_on_a_cube(37, 0.2, [0.3, 0.2, 0.1]);
        g.set_excision(sphere).unwrap();
        g
    };
    let mut first = sixth(hole_on_a_cube(37, 0.2, [0.3, 0.2, 0.1]));
    first.set_excision(sphere).unwrap();
    let mut after = sixth(plain.clone());
    assert_eq!(bits(&first), bits(&after));
    assert_ne!(bits(&first), bits(&plain));
    after.set_sixth_order(false).unwrap();
    assert_eq!(bits(&after), bits(&plain));
}

#[test]
fn copies_beyond_the_horizon_are_refused() {
    let sphere = Some(Excision::sphere([0.0; 3], 1.5));
    let mut coarse = sixth(hole_on_a_cube(37, 0.2, [0.3, 0.2, 0.1]));
    coarse.set_excision(sphere).unwrap();
    let error = coarse.check_copied_radius(2.0).unwrap_err();
    assert!(error.contains("the horizon is at 2.000"), "{error}");
    let mut fine = sixth(hole_on_a_cube(61, 0.1, [0.3, 0.2, 0.1]));
    fine.set_excision(sphere).unwrap();
    fine.check_copied_radius(2.0).unwrap();
}

/// The edge that holds the constraints has differences of its own, made for fourth order.
#[test]
fn a_constraint_preserving_edge_is_refused() {
    let mut g = GhGrid::new(13, 0.5, GhBoundary::ConstraintPreserving, [0.0; 3]);
    let error = g.set_sixth_order(true).unwrap_err();
    assert!(
        error.contains(SIXTH_ORDER) && error.contains("constraint-preserving edge"),
        "{error}"
    );
    assert!(!g.sixth_order());
}

/// A run looks at the layer when it begins and when the sphere changes: the same tree passes for a horizon outside the layer, and with the
/// option off for every horizon.
#[test]
fn a_run_looks_at_the_layer() {
    let mut tree = GhTree::nested(61, 0.1, 1, [0.03, 0.02, 0.01], GhBoundary::Fixed).unwrap();
    tree.set_sixth_order(true).unwrap();
    tree.set_excision(Some(Excision::sphere([0.0; 3], 1.5)))
        .unwrap();
    refuse_copies(&tree, Some(2.0)).unwrap();
    refuse_copies(&tree, None).unwrap();
    let error = refuse_copies(&tree, Some(1.6)).unwrap_err();
    assert!(
        error.contains("difference_order = 6") && error.contains("the horizon is at 1.600"),
        "{error}"
    );
    tree.set_sixth_order(false).unwrap();
    refuse_copies(&tree, Some(1.6)).unwrap();
}

#[test]
fn a_radiative_edge_is_refused() {
    let mut g = GhGrid::new(13, 0.5, GhBoundary::Radiative, [0.0; 3]);
    let error = g.set_sixth_order(true).unwrap_err();
    assert!(
        error.contains(SIXTH_ORDER) && error.contains("radiative edge"),
        "{error}"
    );
    assert!(!g.sixth_order());
}

#[test]
#[should_panic(expected = "differences of sixth order have neither a radiative")]
fn a_radiative_edge_is_refused_afterwards() {
    sixth(GhGrid::new(13, 0.5, GhBoundary::Fixed, [0.0; 3])).set_boundary(GhBoundary::Radiative);
}

#[test]
fn one_sided_differences_are_refused() {
    let mut g = hole_on_a_cube(37, 0.2, [0.0; 3]);
    g.set_copy_rhs(false).unwrap();
    for error in [
        g.set_sixth_order(true).unwrap_err(),
        sixth(hole_on_a_cube(37, 0.2, [0.0; 3]))
            .set_copy_rhs(false)
            .unwrap_err(),
    ] {
        assert!(
            error.contains(SIXTH_ORDER) && error.contains("one-sided"),
            "{error}"
        );
    }
}

#[test]
fn a_spinning_hole_is_refused() {
    let sphere = Some(Excision::spheroid([0.0; 3], 1.5, 0.5));
    let mut before = hole_on_a_cube(37, 0.2, [0.0; 3]);
    before.set_excision(sphere).unwrap();
    let mut after = sixth(hole_on_a_cube(37, 0.2, [0.0; 3]));
    for error in [
        before.set_sixth_order(true).unwrap_err(),
        after.set_excision(sphere).unwrap_err(),
    ] {
        assert!(
            error.contains(SIXTH_ORDER) && error.contains("spinning"),
            "{error}"
        );
    }
    assert!(!before.sixth_order());
}

/// The option belongs to a whole tree: a tree is not made from boxes that have it already.
#[test]
fn a_tree_of_boxes_with_the_option_is_refused() {
    let error = GhTree::new(vec![vec![sixth(GhGrid::new_box([17; 3], 0.5))]])
        .err()
        .unwrap();
    assert!(
        error.contains(SIXTH_ORDER) && error.contains("whole refined tree"),
        "{error}"
    );
}

/// Two boxes, the finer one `cells` of the coarser one's points beside its middle, which has 16 cells to each side.
fn two_boxes(cells: i64) -> GhTree {
    let new = |h, x| GhGrid::new(17, h, GhBoundary::Fixed, [x, 0.0, 0.0]);
    let coarse = GhGrid::new(33, 0.4, GhBoundary::Fixed, [0.0; 3]);
    GhTree::new(vec![vec![coarse], vec![new(0.2, 0.4 * cells as f64)]]).unwrap()
}

/// The finer box reaches 4 cells to each side. Order 4 needs 4 cells beyond it, order 6 needs 5, and each one more with a band of four
/// points. A tree without that room is refused by name and keeps its settings; a move that would use it up is refused.
#[test]
fn a_box_without_room_is_refused() {
    use JoinOrder::{Four, Six};
    for (join, sixth, room) in [
        (Four, false, 4),
        (Six, false, 5),
        (Four, true, 5),
        (Six, true, 6),
    ] {
        let set = |cells| {
            let mut tree = two_boxes(cells);
            tree.set_join_order(join)?;
            tree.set_sixth_order(sixth)?;
            Ok::<_, String>(tree)
        };
        let mut tree = set(12 - room).unwrap();
        assert_eq!((tree.join_order(), tree.sixth_order()), (join, sixth));
        let error = tree
            .follow_target(1, [0.4 * (13 - room) as f64, 0.0, 0.0])
            .unwrap_err();
        assert!(error.contains("would leave its parent"), "{error}");
        if room > 4 {
            let error = set(13 - room).err().unwrap();
            let wanted = format!("join_order = {}", join.points());
            assert!(
                error.contains(&wanted) && error.contains(&format!("must lie {room} cells")),
                "{error}"
            );
        }
    }
    let mut tree = two_boxes(8);
    assert!(tree.set_sixth_order(true).is_err() && !tree.sixth_order());
    assert!(tree.set_join_order(Six).is_err() && tree.join_order() == Four);
}

/// Nothing changes in time.
struct Still;

impl PointKernel for Still {
    fn nf(&self) -> usize {
        NF
    }
    fn second_order(&self) -> usize {
        0
    }
    fn dissipated(&self) -> usize {
        0
    }
    fn rhs(&self, _: &[f64], _: &PointDerivs, out: &mut [f64]) {
        out.fill(0.0);
    }
}

/// Values of degree 5 stay exact in a step, which fills the finer boxes' bands, and where a box moves to, if the joins are of order 6.
#[test]
fn steps_and_moves_take_the_order_of_the_joins() {
    let power = |x: [f64; 3]| -> f64 {
        x.iter()
            .map(|x| 1.0 + 0.2 * x + (0.3 * x).powi(5))
            .product()
    };
    let fields = |x| std::array::from_fn(|f| (1.0 + f as f64) * power(x));
    let error = |tree: &GhTree| {
        let of = |g: &GhGrid| {
            let n = g.n();
            (0..n.pow(3))
                .map(|p| {
                    let exact: [f64; NF] = fields(g.point(p / (n * n), (p / n) % n, p % n));
                    let of = |f: usize| (g.raw()[p * NF + f] - exact[f]).abs();
                    (0..NF).map(of).fold(0.0, f64::max)
                })
                .fold(0.0, f64::max)
        };
        tree.levels
            .iter()
            .flatten()
            .map(|b| of(&b.grid))
            .fold(0.0, f64::max)
    };
    for (join, exact) in [(JoinOrder::Four, false), (JoinOrder::Six, true)] {
        for sixth in [false, true] {
            let mut tree = two_boxes(0);
            tree.set_join_order(join).unwrap();
            tree.set_sixth_order(sixth).unwrap();
            tree.fill(fields);
            tree.step_kernel_with(0.1, &Still, 0.0, &|_, _| {});
            let stepped = error(&tree);
            tree.fill(fields);
            assert!(tree.follow_target(1, [1.2, -0.8, 0.4]).unwrap());
            let moved = error(&tree);
            eprintln!(
                "{join:?}, band {}: step {stepped:.1e}, move {moved:.1e}",
                if sixth { 4 } else { 3 }
            );
            for e in [stepped, moved] {
                assert!(if exact { e < 1e-11 } else { e > 1e-5 }, "{join:?}: {e:e}");
            }
        }
    }
}

/// A hole at rest on two boxes: both options set and taken back leave the bits of a tree that never had them, and each changes the values.
#[test]
fn a_tree_whose_options_are_taken_back_has_the_old_bits() {
    let hole = KerrSchild::schwarzschild(1.0);
    let run = |settings: &[(JoinOrder, bool)]| {
        let mut tree = GhTree::nested(33, 0.4, 2, [0.06, 0.04, 0.02], GhBoundary::Fixed).unwrap();
        tree.fill(|x| data::fields(&hole, 0.0, x));
        for (join, sixth) in settings {
            tree.set_join_order(*join).unwrap();
            tree.set_sixth_order(*sixth).unwrap();
        }
        tree.set_excision(Some(Excision::sphere([0.0; 3], 1.2)))
            .unwrap();
        (0..2).for_each(|_| tree.step(0.1, &params(), 0.5));
        assert!(tree.finite());
        let values = tree.levels.iter().flatten().flat_map(|b| b.grid.raw());
        values.map(|v| v.to_bits()).collect::<Vec<_>>()
    };
    use JoinOrder::{Four, Six};
    let plain = run(&[]);
    assert!(plain == run(&[(Six, true), (Four, false)]));
    assert!(plain != run(&[(Six, false)]));
    assert!(plain != run(&[(Four, true)]));
}

/// On the coarser box the copies reach beyond the horizon, which does no harm where the finer box gives the values, and is refused without it.
#[test]
fn copies_beyond_the_horizon_need_a_finer_box() {
    let tree = |fine: usize| {
        let place = [0.03, 0.02, 0.01];
        let coarse = GhGrid::new(65, 0.2, GhBoundary::Fixed, place);
        let fine = GhGrid::new(fine, 0.1, GhBoundary::Fixed, place);
        let mut tree = GhTree::new(vec![vec![coarse], vec![fine]]).unwrap();
        tree.set_sixth_order(true).unwrap();
        tree.set_excision(Some(Excision::sphere([0.0; 3], 1.5)))
            .unwrap();
        tree
    };
    tree(65).check_copied_radius(2.0).unwrap();
    // (this box gives its values up to 1.8 only)
    let error = tree(49).check_copied_radius(2.0).unwrap_err();
    assert!(
        error.contains("level 0") && error.contains("the horizon is at 2.000"),
        "{error}"
    );
}
