use super::*;
use crate::fluid::GammaLaw;
use crate::fluid3d::Tov;
use crate::z4c_grid::{Z4cBoundary, Z4cGrid};

const FLAT: ([f64; 6], [f64; 6], f64, [f64; 3]) = ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]);

/// A tree of boxes (per level: points, spacing, centre), its spacetime from `adm`.
fn tree(boxes: &[Vec<(usize, f64, [f64; 3])>], adm: impl Fn([f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) + Sync) -> RefinedTree {
    let mut t = RefinedTree::new(boxes.iter().map(|lv| lv.iter().map(|&(n, h, o)| (Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), o)).collect()).collect()).unwrap();
    t.fill_from_adm(adm);
    t
}

/// A blob of matter (radius 0.3, compact: the background is exactly uniform at the outer boundary, so nothing
/// crosses it on balance) on a uniform background, everything moving with `v`, the pressure uniform.
fn blob(centre: [f64; 3], v: [f64; 3]) -> impl Fn([f64; 3]) -> Prim5 + Sync {
    move |x: [f64; 3]| {
        let r: f64 = (0..3).map(|a| (x[a] - centre[a]).powi(2)).sum::<f64>().sqrt();
        let bump = if r < 0.3 { 2.0 * (std::f64::consts::FRAC_PI_2 * r / 0.3).cos().powi(2) } else { 0.0 };
        [1.0 + bump, v[0], v[1], v[2], 1.0]
    }
}

/// The relative change of the five conserved totals (of a total near zero, relative to the rest mass).
fn drift(a: &[f64; 5], b: &[f64; 5]) -> [f64; 5] {
    std::array::from_fn(|v| ((b[v] - a[v]) / a[v].abs().max(1e-3 * a[0].abs())).abs())
}

fn sci(v: &[f64]) -> String {
    v.iter().map(|x| format!("{x:.2e}")).collect::<Vec<_>>().join(", ")
}

fn totals(f: &FluidTree) -> [f64; 5] {
    std::array::from_fn(|v| f.total(v))
}

/// Test 1, flat space: a blob crossing the edge of a refined box. With refluxing the rest mass, the momentum and
/// the energy summed over the composite grid stay what they were to round-off; without, the interface leaks.
#[test]
fn refluxing_conserves_mass_momentum_and_energy_in_flat_space() {
    // level 0: half-width 1.6 (h = 0.1); level 1: half-width 0.4 (h = 0.05) at x = 0.2: the blob starts at
    // x = −0.4 (outside the box) and moves through it
    let boxes = vec![vec![(33, 0.1, [0.0; 3])], vec![(17, 0.05, [0.2, 0.0, 0.0])]];
    let run = |reflux: bool| {
        let mut f = FluidTree::new(tree(&boxes, |_| FLAT), GammaLaw { gamma: 5.0 / 3.0 }, 1e-10, blob([-0.4, 0.0, 0.0], [0.4, 0.05, 0.0]), Z4cParams::default(), 0.1, true).unwrap();
        f.reflux = reflux;
        let t0 = totals(&f);
        for _ in 0..16 {
            f.step(0.025).unwrap();
        }
        (drift(&t0, &totals(&f)), f)
    };
    let (with, f) = run(true);
    let (without, _) = run(false);
    println!("flat space, 16 coarse steps: relative change of (D, S_x, S_y, S_z, tau) with refluxing {}, without {}", sci(&with), sci(&without));
    // the blob has entered the box
    assert!(f.fluids[1][0].q.iter().any(|q| q[0] > 1.5));
    for v in [0, 1, 2, 4] {
        assert!(with[v] < 1e-13, "component {v}: {:e}", with[v]);
        assert!(without[v] > 1e3 * with[v].max(1e-16), "component {v} without refluxing: {:e}", without[v]);
    }
}

/// Test 1 on a fixed curved spacetime (Cowling): a compact well (lapse and conformal factor perturbed within
/// r < 0.8, flat outside) under the box's edge; a blob falls through it and crosses the edge. Level 0 is wide
/// enough that the sound waves the well sets off in the background do not reach its outer boundary. The rest mass has
/// no source and stays what it was to round-off with refluxing; without, the interface leaks.
#[test]
fn refluxing_conserves_rest_mass_on_a_curved_spacetime() {
    let well = |x: [f64; 3]| {
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        let b = if r < 0.8 { (std::f64::consts::FRAC_PI_2 * r / 0.8).cos().powi(2) } else { 0.0 };
        let psi4 = 1.0 + 0.3 * b;
        ([psi4, 0.0, 0.0, psi4, 0.0, psi4], [0.0; 6], 1.0 - 0.2 * b, [0.0; 3])
    };
    let boxes = vec![vec![(49, 0.1, [0.0; 3])], vec![(17, 0.05, [0.3, 0.0, 0.0])]];
    let run = |reflux: bool| {
        let mut f = FluidTree::new(tree(&boxes, well), GammaLaw { gamma: 5.0 / 3.0 }, 1e-10, blob([-0.35, 0.05, 0.0], [0.5, 0.0, 0.0]), Z4cParams::default(), 0.1, true).unwrap();
        f.reflux = reflux;
        let m0 = f.rest_mass();
        for _ in 0..16 {
            f.step(0.025).unwrap();
        }
        ((f.rest_mass() / m0 - 1.0).abs(), f)
    };
    let ((with, f), (without, _)) = (run(true), run(false));
    println!("curved fixed spacetime, 16 coarse steps: relative change of the rest mass with refluxing {with:.2e}, without {without:.2e}");
    assert!(f.fluids[1][0].q.iter().any(|q| q[0] > 1.5));
    assert!(with < 1e-13, "{with:e}");
    assert!(without > 1e3 * with.max(1e-16), "{without:e}");
}

/// Test 1 with moving boxes on three levels: the boxes of levels 1 and 2 follow a blob's centre of rest mass
/// (whole parent cells at a time, the fluid rebuilt: kept cells copied, new ones prolonged); the conserved totals
/// stay what they were to round-off through the moves.
#[test]
fn boxes_following_a_blob_conserve_mass_momentum_and_energy() {
    let boxes = vec![vec![(33, 0.1, [0.0; 3])], vec![(21, 0.05, [-0.5, 0.0, 0.0])], vec![(13, 0.025, [-0.5, 0.0, 0.0])]];
    let mut f = FluidTree::new(tree(&boxes, |_| FLAT), GammaLaw { gamma: 5.0 / 3.0 }, 1e-10, blob([-0.5, 0.0, 0.0], [0.5, 0.0, 0.0]), Z4cParams::default(), 0.1, true).unwrap();
    let t0 = totals(&f);
    let mut centre = [-0.5, 0.0, 0.0];
    let mut moves = 0;
    for _ in 0..24 {
        f.step(0.025).unwrap();
        centre = f.centre_of_mass(centre, 0.5, 1.2).unwrap();
        let before = f.tree.levels[2][0].origin;
        f.follow_to(1, FollowTarget::Point(centre)).unwrap();
        moves += (f.tree.levels[2][0].origin != before) as usize;
    }
    let d = drift(&t0, &totals(&f));
    println!("three levels following a blob ({moves} moves of the finest box, centre now {centre:.3?}): relative change of (D, S_x, S_y, S_z, tau) {}", sci(&d));
    assert!(moves >= 4 && centre[0] > -0.35, "{moves} moves, centre {centre:?}");
    for v in [0, 1, 4] {
        assert!(d[v] < 1e-13, "component {v}: {:e}", d[v]);
    }
}

/// Test 2: a relativistic shock tube (Marti & Müller's problem 1 as in `fluid3d`'s test: ρ 10 | 1, p 13.33 | 10⁻⁶,
/// Γ = 5/3) whose shock runs into a refined box. Against the 1D solver at the fine spacing: in the box the refined
/// run is closer than one level at the coarse spacing, the shock where the fine 1D solution has it (within one and
/// a half fine cells: it lies one cell ahead), and behind the box (the coarse region upstream) the refined run differs from the coarse one by
/// less than the coarse run's own error: no spurious reflections from the interface.
#[test]
fn a_shock_tube_crosses_a_refined_box() {
    use crate::fluid::{Fluid1d, Prim};
    let eos = GammaLaw { gamma: 5.0 / 3.0 };
    let left = |x: [f64; 3]| if x[0] < 0.0 { [10.0, 0.0, 0.0, 0.0, 13.33] } else { [1.0, 0.0, 0.0, 0.0, 1e-6] };
    let (h0, n0) = (0.025, 41);
    let refined = vec![vec![(n0, h0, [0.0; 3])], vec![(17, h0 / 2.0, [0.25, 0.0, 0.0])]];
    let (dt, steps) = (0.25 * h0, 32);
    let evolve = |boxes: &[Vec<(usize, f64, [f64; 3])>]| {
        let mut f = FluidTree::new(tree(boxes, |_| FLAT), eos, 1e-12, left, Z4cParams::default(), 0.1, true).unwrap();
        for _ in 0..steps {
            f.step(dt).unwrap();
        }
        f
    };
    let (r, c) = (evolve(&refined), evolve(&refined[..1]));
    // the 1D reference on the fine cells of the coarse box's x range
    let hf = h0 / 2.0;
    let nf = 2 * (n0 - 1);
    let xs: Vec<f64> = (0..nf).map(|i| (i as f64 + 0.5 - 0.5 * nf as f64) * hf).collect();
    let mut one = Fluid1d::new(eos, hf, false, xs.iter().map(|&x| { let q = left([x, 0.0, 0.0]); Prim { rho: q[0], v: q[1], p: q[4] } }).collect());
    for _ in 0..2 * steps {
        one.step(0.5 * dt).unwrap();
    }
    let reference = |x: f64| one.q[((x / hf + 0.5 * nf as f64).floor() as usize).min(nf - 1)].rho;
    // along the row of cells just above the axis
    let row = |f: &CellFluid| -> Vec<(f64, f64)> {
        let j = f.nc / 2;
        (f.ghost()..f.nc - f.ghost()).map(|i| { let q = f.idx(i, j, j); (f.centre_of(q)[0], f.q[q][0]) }).collect()
    };
    let fine_row = row(&r.fluids[1][0]);
    let err = |pts: &[(f64, f64)], from: f64, to: f64| {
        let sel: Vec<f64> = pts.iter().filter(|(x, _)| *x > from && *x < to).map(|(x, v)| (v - reference(*x)).abs()).collect();
        sel.iter().sum::<f64>() / sel.len() as f64
    };
    let (lo, hi) = (fine_row[0].0, fine_row.last().unwrap().0);
    // the coarse run compared at the fine cells' positions (its cell holding each)
    let coarse_at = |x: f64| { let f = &c.fluids[0][0]; f.q[f.cell_at([x, 0.5 * f.h, 0.5 * f.h]).unwrap()][0] };
    let coarse_pts: Vec<(f64, f64)> = fine_row.iter().map(|(x, _)| (*x, coarse_at(*x))).collect();
    let (e_ref, e_coarse) = (err(&fine_row, lo, hi), err(&coarse_pts, lo, hi));
    // the shock: the first cell from the right whose density exceeds the mean of the states on either side
    // the shock: the rightmost cell above the mean of the pre-shock density (1) and the density on the box's left edge
    let shock = |pts: &[(f64, f64)]| pts.iter().rev().find(|(_, v)| *v > 0.5 * (1.0 + pts[0].1)).map(|p| p.0);
    let ref_pts: Vec<(f64, f64)> = fine_row.iter().map(|(x, _)| (*x, reference(*x))).collect();
    let (s_ref, s_one) = (shock(&fine_row).unwrap(), shock(&ref_pts).unwrap());
    // upstream of the box: refined against one level
    // (left of the box's active cells, where the shocked gas flows in and a reflection would run back)
    let up_r = row(&r.fluids[0][0]).into_iter().filter(|(x, _)| *x < lo).collect::<Vec<_>>();
    let up_c = row(&c.fluids[0][0]).into_iter().filter(|(x, _)| *x < lo).collect::<Vec<_>>();
    let refl = up_r.iter().zip(&up_c).map(|(a, b)| (a.1 - b.1).abs()).sum::<f64>() / up_r.len() as f64;
    let e_up = err(&up_c, -1.0, lo);
    println!("shock tube into a refined box: mean |ρ − ρ_1D| in the box {e_ref:.4} refined, {e_coarse:.4} one coarse level; shock at x = {s_ref:.4} (1D fine: {s_one:.4}); upstream: refined − coarse {refl:.2e}, coarse error {e_up:.4}");
    assert!(e_ref < 0.75 * e_coarse, "{e_ref} vs {e_coarse}");
    assert!((s_ref - s_one).abs() <= 1.5 * hf, "shock at {s_ref}, 1D {s_one}");
    assert!(refl < 0.2 * e_up, "{refl} vs {e_up}");
}

/// A TOV star (K = 100, Γ = 2, ρ_c = 1.28e-3) on fixed boxes centred on it, Cowling, to `t_end`: the largest
/// |ρ_c(t)/ρ_c(0) − 1| (ρ_c in the cell above the centre, sampled every coarse step) and the rest mass at the start
/// and the end.
fn tov_drift(boxes: &[Vec<(usize, f64, [f64; 3])>], t_end: f64) -> (f64, f64, f64) {
    tov_drift_with(boxes, t_end, crate::fluid_scheme::FluidScheme::default())
}

fn tov_drift_with(boxes: &[Vec<(usize, f64, [f64; 3])>], t_end: f64, scheme: crate::fluid_scheme::FluidScheme) -> (f64, f64, f64) {
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let mut f = FluidTree::with_scheme(tree(boxes, |x| tov.at(x).0), GammaLaw { gamma: 2.0 }, 1e-10, |x| tov.at(x).1, Z4cParams::default(), 0.1, true, scheme).unwrap();
    let (rho0, m0) = (f.density_at([0.0; 3]), f.rest_mass());
    let dt = 0.25 * boxes[0][0].1;
    let mut dev = 0.0f64;
    for _ in 0..(t_end / dt).round() as usize {
        f.step(dt).unwrap();
        dev = dev.max((f.density_at([0.0; 3]) / rho0 - 1.0).abs());
    }
    (dev, m0, f.rest_mass())
}

/// Test 3: the static TOV star on two and three levels (Cowling) keeps its central density at least as well as one
/// level at the finest spacing (h = 0.25 at the centre), and the drift of two levels converges as both levels are
/// refined. About five minutes with 6 threads.
#[test]
#[ignore = "about five minutes; run with --ignored"]
fn a_tov_star_on_refined_levels_stays_in_equilibrium() {
    let t_end = 10.0;
    let o = [0.0; 3];
    let one = tov_drift(&[vec![(81, 0.25, o)]], t_end);
    let two = tov_drift(&[vec![(41, 0.5, o)], vec![(41, 0.25, o)]], t_end);
    let three = tov_drift(&[vec![(25, 1.0, o)], vec![(25, 0.5, o)], vec![(33, 0.25, o)]], t_end);
    let fine = tov_drift(&[vec![(81, 0.25, o)], vec![(81, 0.125, o)]], t_end);
    for (what, (d, m0, m1)) in [("one level, h = 0.25", one), ("two levels, h = 0.5, 0.25", two), ("three levels, h = 1, 0.5, 0.25", three), ("two levels, h = 0.25, 0.125", fine)] {
        println!("TOV Cowling to t = {t_end}, {what}: max |ρ_c/ρ_c(0) − 1| = {d:.3e}, rest mass {m0:.6} → {m1:.6} ({:.1e})", m1 / m0 - 1.0);
    }
    assert!(two.0 <= 1.05 * one.0 && three.0 <= 1.05 * one.0, "refined {} / {} against one level {}", two.0, three.0, one.0);
    println!("convergence of the central density drift (two levels): {:.3e} → {:.3e}, order {:.2}", two.0, fine.0, (two.0 / fine.0).log2());
    assert!(fine.0 < 0.5 * two.0, "{} → {}", two.0, fine.0);
    for (d, m0, m1) in [one, two, three, fine] {
        assert!(d < 0.05 && (m1 / m0 - 1.0).abs() < 1e-3);
    }
}

/// A SLy star (piecewise polytrope of Read et al. 2009 with the SLy crust, thermal part Γ_th = 1.75; ρ_c = 1.45e-3,
/// about 1.4 M_sun, areal radius 11.7 km) on two fixed levels (h = 0.5, 0.25 at the centre), Cowling, to t = 2: it
/// stays in equilibrium (central density within a per cent, rest mass to 10⁻⁶) on this short, coarse run.
#[test]
fn a_sly_star_on_refined_levels_stays_in_equilibrium() {
    use crate::eos::{Eos, Hybrid, PiecewisePolytrope};
    let cold = PiecewisePolytrope::builtin("sly").unwrap();
    let tov = Tov::solve_cold(&cold, 1.45e-3);
    let eos = Eos::Hybrid(Hybrid { cold, gamma_th: 1.75 });
    let o = [0.0; 3];
    let boxes = [vec![(41, 0.5, o)], vec![(41, 0.25, o)]];
    let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), eos, 1e-10, |x| tov.at(x).1, Z4cParams::default(), 0.1, true).unwrap();
    let (rho0, m0) = (f.density_at([0.0; 3]), f.rest_mass());
    let (t_end, dt) = (2.0, 0.125);
    let mut dev = 0.0f64;
    for _ in 0..(t_end / dt) as usize {
        f.step(dt).unwrap();
        dev = dev.max((f.density_at([0.0; 3]) / rho0 - 1.0).abs());
    }
    let m1 = f.rest_mass();
    println!("SLy star (M = {:.4}, R = {:.3} km, isotropic radius {:.3}), two levels, Cowling, to t = {t_end}: max |rho_c/rho_c(0) - 1| = {dev:.3e}, rest mass {m0:.6} -> {m1:.6} ({:.1e})", tov.mass, tov.radius * crate::eos::LENGTH_UNIT_CGS / 1e5, tov.radius_isotropic, m1 / m0 - 1.0);
    assert!(dev < 0.01, "{dev}");
    assert!((m1 / m0 - 1.0).abs() < 1e-6, "rest mass {m0} -> {m1}");
}

/// Test 4: a boosted TOV star (v = 0.2 along x, coupled to Z4c) with the finer box following its centre of rest
/// mass: the box follows, the rest mass is conserved and the star stays intact (its largest density within a few per
/// cent). With the lapse and shift held at the boosted star's (frozen gauge, exact to first order in the displacement
/// near the star) the star moves at v; with the moving-puncture gauge (1+log, Gamma driver with η = 2) its coordinate
/// speed is lower, because the driver's damping −ηβ removes the boost's shift (β^x ≈ −0.13 at the centre), and
/// the coordinate speed α v_E − β falls accordingly: a gauge effect, the box follows the star either way. About three
/// minutes with 6 threads.
#[test]
#[ignore = "about three minutes; run with --ignored"]
fn a_boosted_star_is_followed_by_its_box() {
    use super::stars::MovingStar;
    let v = 0.2;
    let star = MovingStar { tov: Tov::solve(100.0, 2.0, 1.28e-3), position: [0.0; 3], velocity: [v, 0.0, 0.0] };
    let boxes = vec![vec![(49, 0.5, [0.0; 3])], vec![(33, 0.25, [0.0; 3])]];
    let t_end = 5.0;
    for frozen in [true, false] {
        let params = if frozen { Z4cParams { evolve_lapse: false, evolve_shift: false, ..Default::default() } } else { Z4cParams::default() };
        let mut f = FluidTree::new(tree(&boxes, |x| star.at(x).0), GammaLaw { gamma: 2.0 }, 1e-10, |x| star.at(x).1, params, 0.1, false).unwrap();
        let (m0, rho0) = (f.rest_mass(), f.max_density());
        let dt = 0.125;
        let mut centre = [0.0; 3];
        let (mut moves, mut rho_dev) = (0, 0.0f64);
        for s in 1..=(t_end / dt) as usize {
            f.step(dt).unwrap();
            centre = f.centre_of_mass(centre, 8.0, 1.28e-6).unwrap();
            let before = f.tree.levels[1][0].origin;
            f.follow_to(1, FollowTarget::Point(centre)).unwrap();
            moves += (f.tree.levels[1][0].origin != before) as usize;
            rho_dev = rho_dev.max((f.max_density() / rho0 - 1.0).abs());
            if s % 8 == 0 {
                println!("{} gauge, t = {}: centre {centre:.4?}, box at {:?}, rest mass {:.6}, ρ_max {:.5e}", if frozen { "frozen" } else { "moving-puncture" }, s as f64 * dt, f.tree.levels[1][0].origin, f.rest_mass(), f.max_density());
            }
        }
        let m1 = f.rest_mass();
        let box_x = f.tree.levels[1][0].origin[0];
        println!(
            "boosted star, {} gauge, to t = {t_end}: centre x = {:.4} (v t = {:.4}), box at x = {box_x}, {moves} moves; rest mass {m0:.6} → {m1:.6} ({:.1e}); max |ρ_max/ρ_max(0) − 1| = {rho_dev:.3e}",
            if frozen { "frozen" } else { "moving-puncture" },
            centre[0],
            v * t_end,
            m1 / m0 - 1.0
        );
        if frozen {
            assert!((centre[0] / (v * t_end) - 1.0).abs() < 0.1, "centre {centre:?}");
        }
        assert!(moves >= 1 && (box_x - centre[0]).abs() <= 0.25 + 1e-12, "{moves} moves, box at {box_x}");
        assert!((m1 / m0 - 1.0).abs() < 1e-3, "rest mass {m0} → {m1}");
        assert!(rho_dev < 0.05, "{rho_dev}");
    }
}

/// The higher-order schemes (roadmap 5d) on refined boxes: the TOV star (Cowling) on two levels (h = 0.5, 0.25 at the
/// centre) to t = 5 for MC–HLLE (the default) and WENO-Z, PPM, MP5 with HLLC and the positivity limiter (4 ghost
/// layers): the central density drift and the rest mass (conserved by the refluxing to 10⁻³ as the atmosphere
/// allows). About four minutes with 4 threads.
#[test]
#[ignore = "about four minutes; run with --ignored"]
fn a_tov_star_on_refined_levels_with_the_higher_order_schemes() {
    use crate::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
    let o = [0.0; 3];
    let boxes = vec![vec![(41, 0.5, o)], vec![(41, 0.25, o)]];
    let mut devs = Vec::new();
    for (rec, riemann, pp) in [(Reconstruction::Mc, Riemann::Hlle, false), (Reconstruction::WenoZ, Riemann::Hllc, true), (Reconstruction::Ppm, Riemann::Hllc, true), (Reconstruction::Mp5, Riemann::Hllc, true)] {
        let (d, m0, m1) = tov_drift_with(&boxes, 5.0, FluidScheme { reconstruction: rec, riemann, positivity: pp });
        println!("TOV Cowling, two levels h = 0.5, 0.25, to t = 5, {}+{}{}: max |ρ_c/ρ_c(0) − 1| = {d:.3e}, rest mass {m0:.6} → {m1:.6} ({:.1e})", rec.name(), riemann.name(), if pp { "+pp" } else { "" }, m1 / m0 - 1.0);
        assert!(d < 0.05 && (m1 / m0 - 1.0).abs() < 1e-3);
        devs.push(d);
    }
    assert!(devs[1] < devs[0] && devs[3] < devs[0], "{devs:?}");
}

/// Refluxing stays exact with the 4 ghost layers of the higher-order schemes: on flat space a blob crossing a fine
/// box's interface conserves D, S_i and τ on the composite grid to round-off, for each reconstruction with HLLC and
/// the positivity limiter.
#[test]
fn refluxing_is_exact_with_the_higher_order_schemes() {
    use crate::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
    let boxes = vec![vec![(25, 0.1, [0.0; 3])], vec![(25, 0.05, [0.2, 0.0, 0.0])]];
    for rec in [Reconstruction::WenoZ, Reconstruction::Ppm, Reconstruction::Mp5] {
        let scheme = FluidScheme { reconstruction: rec, riemann: Riemann::Hllc, positivity: true };
        let mut f = FluidTree::with_scheme(tree(&boxes, |_| FLAT), GammaLaw { gamma: 5.0 / 3.0 }, 1e-10, blob([-0.4, 0.0, 0.0], [0.4, 0.05, 0.0]), Z4cParams::default(), 0.1, true, scheme).unwrap();
        assert_eq!(f.fluids[1][0].ghost(), 4);
        let a = totals(&f);
        for _ in 0..12 {
            f.step(0.025).unwrap();
        }
        let d = drift(&a, &totals(&f));
        println!("refluxing with {}+hllc+pp, 4 ghost layers: relative change of D, S_i, τ: {}", rec.name(), sci(&d));
        assert!(d.iter().all(|x| *x < 1e-13), "{d:?}");
    }
}

/// A boosted TOV star (v = 0.2 along x, coupled to Z4c, frozen gauge as in test 4) with WENO-Z, HLLC and the
/// positivity limiter, its finer box following it: it moves at v, the rest mass is conserved and the star stays
/// intact, as with the default scheme. About three minutes with 4 threads.
#[test]
#[ignore = "about three minutes; run with --ignored"]
fn a_boosted_star_with_the_higher_order_schemes() {
    use super::stars::MovingStar;
    use crate::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
    let v = 0.2;
    let star = MovingStar { tov: Tov::solve(100.0, 2.0, 1.28e-3), position: [0.0; 3], velocity: [v, 0.0, 0.0] };
    let boxes = vec![vec![(49, 0.5, [0.0; 3])], vec![(41, 0.25, [0.0; 3])]];
    let t_end = 5.0;
    let params = Z4cParams { evolve_lapse: false, evolve_shift: false, ..Default::default() };
    let scheme = FluidScheme { reconstruction: Reconstruction::WenoZ, riemann: Riemann::Hllc, positivity: true };
    let mut f = FluidTree::with_scheme(tree(&boxes, |x| star.at(x).0), GammaLaw { gamma: 2.0 }, 1e-10, |x| star.at(x).1, params, 0.1, false, scheme).unwrap();
    let (m0, rho0) = (f.rest_mass(), f.max_density());
    let dt = 0.125;
    let mut centre = [0.0; 3];
    let (mut moves, mut rho_dev) = (0, 0.0f64);
    for _ in 1..=(t_end / dt) as usize {
        f.step(dt).unwrap();
        centre = f.centre_of_mass(centre, 8.0, 1.28e-6).unwrap();
        let before = f.tree.levels[1][0].origin;
        f.follow_to(1, FollowTarget::Point(centre)).unwrap();
        moves += (f.tree.levels[1][0].origin != before) as usize;
        rho_dev = rho_dev.max((f.max_density() / rho0 - 1.0).abs());
    }
    let m1 = f.rest_mass();
    println!("boosted star, wenoz+hllc+pp, frozen gauge, to t = {t_end}: centre x = {:.4} (v t = {:.4}), {moves} box moves; rest mass {m0:.6} → {m1:.6} ({:.1e}); max |ρ_max/ρ_max(0) − 1| = {rho_dev:.3e}", centre[0], v * t_end, m1 / m0 - 1.0);
    assert!((centre[0] / (v * t_end) - 1.0).abs() < 0.1, "centre {centre:?}");
    assert!(moves >= 1 && (m1 / m0 - 1.0).abs() < 1e-3 && rho_dev < 0.05);
}

/// A synthetic ideal-gas table (p = (Γ − 1) ρ ε, ε = a T e^{Y_e}, [`crate::eos::tabulated::ideal_gas`]) as the
/// fluid's EOS, the atmosphere at 10⁻³ MeV in β-equilibrium.
fn ideal_gas_eos(gamma: f64) -> crate::eos::Eos {
    let t: &'static crate::eos::tabulated::Table = Box::leak(Box::new(crate::eos::tabulated::ideal_gas(gamma, 1e-2, [61, 41, 13])));
    crate::eos::Eos::Tabulated(crate::eos::Tabulated::new(t, 1e-3, -1.0))
}

/// A dilute blob for the tables (ρ 10⁻³ … 3 × 10⁻³, p = 10⁻⁴: T of a few MeV).
fn table_blob(centre: [f64; 3], v: [f64; 3]) -> impl Fn([f64; 3]) -> Prim5 + Sync {
    let b = blob(centre, v);
    move |x| {
        let q = b(x);
        [1e-3 * q[0], q[1], q[2], q[3], 1e-4]
    }
}

/// Y_e advected on refined levels (roadmap 0.10): a blob with a Y_e of its own (0.1 outside, up to 0.45 inside)
/// crosses the edge of a refined box in flat space. With refluxing ∫ D Y_e d³x over the composite grid stays what
/// it was to round-off (as D, S_i, τ, which are also checked with the tabulated EOS); without, the interface leaks.
/// A uniform Y_e stays uniform to round-off (the flux of D Y_e is the flux of D times the upwind Y_e).
#[test]
fn ye_advection_conserves_d_ye_on_refined_levels() {
    let boxes = vec![vec![(33, 0.1, [0.0; 3])], vec![(17, 0.05, [0.2, 0.0, 0.0])]];
    let run = |reflux: bool, uniform: bool| {
        let mut f = FluidTree::new(tree(&boxes, |_| FLAT), ideal_gas_eos(5.0 / 3.0), 1e-10, table_blob([-0.4, 0.0, 0.0], [0.4, 0.05, 0.0]), Z4cParams::default(), 0.1, true).unwrap();
        f.reflux = reflux;
        if uniform {
            f.set_ye(|_| 0.3).unwrap();
        } else {
            f.set_ye(|x| {
                let r: f64 = (0..3).map(|a| (x[a] - [-0.4, 0.0, 0.0][a]).powi(2)).sum::<f64>().sqrt();
                0.1 + if r < 0.3 { 0.35 * (std::f64::consts::FRAC_PI_2 * r / 0.3).cos().powi(2) } else { 0.0 }
            })
            .unwrap();
        }
        let (y0, t0) = (f.total_ye(), totals(&f));
        for _ in 0..16 {
            f.step(0.025).unwrap();
        }
        (((f.total_ye() - y0) / y0).abs(), drift(&t0, &totals(&f)), f)
    };
    let (with, d, f) = run(true, false);
    let (without, _, _) = run(false, false);
    println!("Y_e on two levels, 16 coarse steps: relative change of the integral of D Ye with refluxing {with:.2e}, without {without:.2e}; of (D, S_x, S_y, S_z, tau) {}", sci(&d));
    assert!(f.fluids[1][0].ye.iter().any(|y| *y > 0.3), "the Y_e of the blob has entered the box");
    assert!(with < 1e-13, "{with:e}");
    assert!(without > 1e3 * with.max(1e-16), "{without:e}");
    for v in [0, 1, 2, 4] {
        assert!(d[v] < 1e-13, "component {v}: {:e}", d[v]);
    }
    let (_, _, u) = run(true, true);
    let worst = u.fluids.iter().flatten().flat_map(|f| f.ye.iter().zip(&f.q).filter(|(_, q)| q[0] > 1e-8).map(|(y, _)| (y - 0.3).abs())).fold(0.0f64, f64::max);
    println!("uniform Y_e = 0.3 after 16 coarse steps: largest deviation {worst:.1e}");
    assert!(worst < 1e-13, "{worst:e}");
}

/// A TOV star from a table (the synthetic model: cold polytrope K = 100, Γ = 2 with an ideal-gas thermal part,
/// β-equilibrium Y_e(ρ), cold slice at 10⁻³ MeV; [`crate::eos::tabulated::synthetic`]) on two fixed levels,
/// Cowling, to t = 2: it stays in equilibrium (central density within a per cent, rest mass and ∫ D Y_e to 10⁻⁵:
/// the atmosphere's resets at the surface).
#[test]
fn a_tov_star_from_a_table_stays_in_equilibrium() {
    use crate::eos::tabulated::{model::IdealModel, synthetic};
    let m = IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 };
    let table: &'static crate::eos::tabulated::Table = Box::leak(Box::new(synthetic(m, [241, 41, 31], 1e-3)));
    let eos = crate::eos::Eos::Tabulated(crate::eos::Tabulated::new(table, 1e-3, -1.0));
    let tov = Tov::solve_eos(&eos, 0.0, 1.28e-3);
    let o = [0.0; 3];
    let boxes = [vec![(41, 0.5, o)], vec![(41, 0.25, o)]];
    let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), eos, 1e-10, |x| tov.at(x).1, Z4cParams::default(), 0.1, true).unwrap();
    let (rho0, m0, y0) = (f.density_at([0.0; 3]), f.rest_mass(), f.total_ye());
    let (t_end, dt) = (2.0, 0.125);
    let mut dev = 0.0f64;
    for _ in 0..(t_end / dt) as usize {
        f.step(dt).unwrap();
        dev = dev.max((f.density_at([0.0; 3]) / rho0 - 1.0).abs());
    }
    let (m1, y1) = (f.rest_mass(), f.total_ye());
    println!(
        "table star (M = {:.4}, R = {:.3}, the polytrope's 1.400 and 9.59 with a thermal part), two levels, Cowling, to t = {t_end}: max |rho_c/rho_c(0) - 1| = {dev:.3e}, rest mass {m0:.6} -> {m1:.6} ({:.1e}), integral of D Ye {y0:.6e} -> {y1:.6e} ({:.1e})",
        tov.mass,
        tov.radius,
        m1 / m0 - 1.0,
        y1 / y0 - 1.0
    );
    assert!((tov.mass - 1.400).abs() < 0.01, "{}", tov.mass);
    assert!(dev < 0.01, "{dev}");
    assert!((m1 / m0 - 1.0).abs() < 1e-5 && (y1 / y0 - 1.0).abs() < 1e-5, "rest mass {m0} -> {m1}, D Ye {y0} -> {y1}");
}
