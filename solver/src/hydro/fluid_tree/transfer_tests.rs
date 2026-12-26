//! What passes between a box of cells and its parent, against functions whose averages over cells, edges and points are known exactly: the ghost
//! cells' values in space and time, and the parent's values under the child, for every quantity a cell carries.

use super::*;
use crate::hydro::eos::GammaLaw;
use crate::hydro::fluid_options::FluidOptions;
use crate::hydro::mhd::MhdParams;
use crate::hydro::neutrinos::NTAU;
use crate::hydro::m1::{NR, NS};
use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

type V = [f64; 3];

/// Average of e^(k·x) over a box of sides `w` about `x` (0: a point along that axis): the product of sinh(k w/2)/(k w/2).
fn average(k: V, x: V, w: V) -> f64 {
    (0..3).map(|a| (k[a] * x[a]).exp() * if w[a] == 0.0 || k[a] == 0.0 { 1.0 } else { let y = 0.5 * k[a] * w[a]; y.sinh() / y }).product()
}

/// Quantity `q`'s wave vector: every one another function, all of one sign along each axis (a limiter leaves a slope alone only where the
/// function neither rises nor falls to a turning point).
fn wave(q: usize) -> V {
    let s = |b: usize| if q >> b & 1 == 0 { 1.0 } else { -1.0 };
    [(0.5 + 0.02 * q as f64) * s(0), (0.8 - 0.015 * q as f64) * s(1), 0.4 * s(2)]
}

/// Quantity `q` over a cell of side `h` about `x`: about a constant that keeps the fluid physical.
fn cell(q: usize, x: V, h: f64) -> f64 {
    [1.0, 0.0, 0.0, 0.0, 2.0].get(q).copied().unwrap_or(1.0) + 0.02 * average(wave(q), x, [h; 3])
}

/// The size of the potential: small, so that its field, however steep where ghosts meet cells, weighs nothing beside the gas.
const SMALL: f64 = 1e-6;

/// Component `k` of the magnetic state at vertex `c`: A_k over its edge, Φ̃ at the vertex.
fn magnetic(f: &CellFluid, c: [usize; 3], k: usize) -> f64 {
    let (mut half, mut w) = ([0.0; 3], [0.0; 3]);
    if k < 3 {
        half[k] = 1.0;
        w[k] = f.h;
    }
    SMALL * average(wave(k + 2), f.vertex_at(c, half), w)
}

/// A gas at rest on two boxes of 25 and 17 points, the finer one off the centre.
fn two_boxes(h: f64, how: Prolongation) -> FluidTree {
    let g = |n, h| Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
    let mut t = RefinedTree::new(vec![vec![(g(25, h), [0.0; 3])], vec![(g(17, 0.5 * h), [2.0 * h, -h, 0.0])]]).unwrap();
    t.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
    let mut o = FluidOptions::new(GammaLaw { gamma: 5.0 / 3.0 }, 1e-10);
    o.prolongation = how;
    let mut ft = FluidTree::new(t, o, |_| [1.0, 0.0, 0.0, 0.0, 1.3], Z4cParams::default(), 0.1, true).unwrap();
    ft.enable_mhd(MhdParams::new(0.0), |_, _| [0.0; 3]).unwrap();
    ft
}

fn index(n: usize, p: usize) -> [usize; 3] {
    [p / (n * n), (p / n) % n, p % n]
}

/// The errors of the ghost cells (conserved variables, D Y_e, and the radiation's), and of the ghost edges and vertices, after a fill at fraction
/// `s` of a parent step of length `dt` during which everything is multiplied by g(t).
fn ghost_errors(h: f64, how: Prolongation, s: f64, dt: f64, g: &dyn Fn(f64) -> f64) -> [f64; 2] {
    let mut ft = two_boxes(h, how);
    let (coarse, fine) = ft.fluids.split_at_mut(1);
    let (p, c) = (&coarse[0][0], &mut fine[0][0]);
    let (cells, points) = (p.nc.pow(3), (p.nc + 1).pow(3));
    let u = |t: f64| (0..cells).map(|q| std::array::from_fn(|v| g(t) * cell(v, p.centre_of(q), p.h))).collect::<Vec<Cons5>>();
    let dye = |t: f64| (0..cells).map(|q| g(t) * cell(5, p.centre_of(q), p.h)).collect::<Vec<f64>>();
    let mag = |t: f64| (0..4 * points).map(|q| g(t) * magnetic(p, index(p.nc + 1, q % points), q / points)).collect::<Vec<f64>>();
    let (u0, u1, y0, y1, m0, m1) = (u(0.0), u(dt), dye(0.0), dye(dt), mag(0.0), mag(dt));
    c.dye = vec![f64::NAN; c.nc.pow(3)];
    c.u.fill([f64::NAN; 5]);
    // the box's own edges hold the same potential (the trial of the filled cells takes the field from both)
    let (now, n) = (g(s * dt), c.nc + 1);
    let own = |q: usize| (q / n.pow(3), index(n, q % n.pow(3)));
    c.mag = (0..4 * n.pow(3)).map(|q| own(q)).map(|(k, at)| if mag_entry(c.nc, c.ghost(), at, k).1 { now * magnetic(c, at, k) } else { f64::NAN }).collect();
    let parent = Parent {
        z_old: &[],
        z_new: &[],
        z_older: None,
        pn: 25,
        ph: h,
        u_old: &u0,
        u_new: &u1,
        m_old: &m0,
        m_new: &m1,
        dye_old: &y0,
        dye_new: &y1,
        rad_old: &[],
        rad_new: &[],
        pnc: p.nc,
        off: cell_offset(p, c),
        s0: 0.0,
        ds: 1.0,
    };
    FluidTree::fill_ghosts(c, &parent, s).unwrap();
    assert_eq!(c.budget.fell_back, 0);
    let mut e = [0.0f64; 2];
    let mut ghosts = 0;
    for q in 0..c.nc.pow(3) {
        if index(c.nc, q).iter().all(|&i| c.active(i)) {
            assert!(c.u[q][0].is_nan() && c.dye[q].is_nan(), "an active cell was written");
            continue;
        }
        ghosts += 1;
        for v in 0..6 {
            let got = if v < 5 { c.u[q][v] } else { c.dye[q] };
            assert!(got.is_finite(), "a ghost cell was left out");
            e[0] = e[0].max((got - now * cell(v, c.centre_of(q), c.h)).abs() / 0.02);
        }
    }
    assert_eq!(ghosts, c.nc.pow(3) - (c.nc - 2 * c.ghost()).pow(3));
    for q in 0..4 * n.pow(3) {
        let (k, at) = own(q);
        if let (true, false) = mag_entry(c.nc, c.ghost(), at, k) {
            assert!(c.mag[q].is_finite(), "a ghost edge was left out");
            e[1] = e[1].max((c.mag[q] - now * magnetic(c, at, k)).abs() / SMALL);
        }
    }
    e
}

/// In space the ghost cells are of second order with both limiters where the fluid is smooth and has no turning point, and the vector potential
/// of third order.
#[test]
fn ghosts_in_space() {
    for how in [Prolongation::Minmod, Prolongation::Mc] {
        let e = [0.04, 0.02, 0.01].map(|h| ghost_errors(h, how, 0.0, 1.0, &|_| 1.0));
        for (i, (name, order)) in [("cells", 2.0), ("potential", 3.0)].into_iter().enumerate() {
            let rates = [(e[0][i] / e[1][i]).log2(), (e[1][i] / e[2][i]).log2()];
            println!("{how:?}, {name}: {:.2e} {:.2e} {:.2e}, orders {:.2} {:.2}", e[0][i], e[1][i], e[2][i], rates[0], rates[1]);
            // (the boxes shrink with the spacing: the function at the ghosts tends to that at the centre)
            assert!(rates.iter().all(|r| (r - order).abs() < 0.25), "{how:?}, {name}: {rates:?}");
        }
    }
}

/// In time the ghosts lie on the straight line between the parent's two states: exact for a linear change, second order otherwise.
#[test]
fn ghosts_in_time() {
    let h = 1e-3; // the error in space (below 1e-7) out of the way
    for how in [Prolongation::Minmod, Prolongation::Mc] {
        for s in [0.25, 0.5, 0.75] {
            let still = ghost_errors(h, how, s, 0.4, &|_| 1.0);
            let line = ghost_errors(h, how, s, 0.4, &|t| 1.0 + 0.7 * t);
            let e = [0.4, 0.2, 0.1].map(|dt| ghost_errors(h, how, s, dt, &|t| (0.9 * t).exp()));
            for i in 0..2 {
                assert!(line[i] < 2.0 * still[i] + 1e-12, "{how:?}, s = {s}: {line:?} against {still:?} at rest");
                let rates = [(e[0][i] / e[1][i]).log2(), (e[1][i] / e[2][i]).log2()];
                println!("{how:?}, s = {s}, {}: {:.2e} {:.2e} {:.2e}, orders {:.2} {:.2}", ["cells", "potential"][i], e[0][i], e[1][i], e[2][i], rates[0], rates[1]);
                assert!(rates.iter().all(|r| (r - 2.0).abs() < 0.2), "{how:?}, s = {s}: {rates:?}");
            }
        }
    }
}

/// The parent's cells under the child's active ones take the averages of the same function over the larger cells, to round-off (the average over
/// a cell is the mean over its eight parts; the line average over an edge the mean over its two halves; a shared vertex has one value): the
/// conserved variables, D Y_e, the optical depths, the radiation and its closure, A_i and Φ̃. Every other value stays.
#[test]
fn the_parent_takes_the_averages() {
    let mut ft = two_boxes(0.25, Prolongation::Mc);
    for (l, sign) in [(0usize, -1.0), (1, 1.0)] {
        let f = &mut ft.fluids[l][0];
        let (cells, points) = (f.nc.pow(3), (f.nc + 1).pow(3));
        let at: Vec<V> = (0..cells).map(|q| f.centre_of(q)).collect();
        let h = f.h;
        let of = |q: usize, first: usize, v: usize| sign * cell(first + v, at[q], h);
        f.u = (0..cells).map(|q| std::array::from_fn(|v| of(q, 0, v))).collect();
        f.dye = (0..cells).map(|q| of(q, 5, 0)).collect();
        f.tau = (0..cells).map(|q| std::array::from_fn(|v| of(q, 6, v))).collect();
        f.rad = (0..cells).map(|q| std::array::from_fn(|v| of(q, 12, v))).collect();
        f.chi = (0..cells).map(|q| std::array::from_fn(|v| of(q, 27, v))).collect();
        f.mag = (0..4 * points).map(|q| sign * magnetic(f, index(f.nc + 1, q % points), q / points)).collect();
    }
    assert_eq!((NTAU, NR, NS), (6, 15, 3));
    ft.restrict(1, 0).unwrap();
    let (p, c) = (&ft.fluids[0][0], &ft.fluids[1][0]);
    // the child's active region in space
    let reach = (0.5 * c.nc as f64 - c.ghost() as f64) * c.h;
    let under = |x: V, room: f64| (0..3).all(|a| (x[a] - c.origin[a]).abs() < reach + room);
    let mut taken = [0usize; 2];
    let mut worst = 0.0f64;
    for q in 0..p.nc.pow(3) {
        let x = p.centre_of(q);
        let sign = if under(x, 0.0) { 1.0 } else { -1.0 };
        taken[0] += (sign > 0.0) as usize;
        let got = p.u[q].iter().chain([&p.dye[q]]).chain(&p.tau[q]).chain(&p.rad[q]).chain(&p.chi[q]);
        for (v, g) in got.enumerate() {
            worst = worst.max((g - sign * cell(v, x, p.h)).abs());
        }
    }
    let n = p.nc + 1;
    for q in 0..4 * n.pow(3) {
        let (k, at) = (q / n.pow(3), index(n, q % n.pow(3)));
        if k < 3 && at[k] == p.nc {
            continue;
        }
        let mut half = [0.0; 3];
        if k < 3 {
            half[k] = 1.0;
        }
        // the child's boundary belongs to it
        let sign = if under(p.vertex_at(at, half), 1e-9) { 1.0 } else { -1.0 };
        taken[1] += (sign > 0.0) as usize;
        worst = worst.max((p.mag[q] - sign * magnetic(p, at, k)).abs() / SMALL);
    }
    let m = c.nc / 2 - c.ghost();
    println!("largest error {worst:.1e}; {taken:?} values taken");
    assert_eq!(taken, [m.pow(3), 3 * m * (m + 1).pow(2) + (m + 1).pow(3)]);
    assert!(worst < 1e-13, "{worst}");
}
