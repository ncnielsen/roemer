use super::*;
use crate::hydro::eos::GammaLaw;
use crate::hydro::fluid3d::Tov;
use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use crate::hydro::fluid_options::{FluidOptions, Prolongation};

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
        let mut f = FluidTree::new(tree(&boxes, |_| FLAT), FluidOptions::new(GammaLaw { gamma: 5.0 / 3.0 }, 1e-10), blob([-0.4, 0.0, 0.0], [0.4, 0.05, 0.0]), Z4cParams::default(), 0.1, true).unwrap();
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
        let mut f = FluidTree::new(tree(&boxes, well), FluidOptions::new(GammaLaw { gamma: 5.0 / 3.0 }, 1e-10), blob([-0.35, 0.05, 0.0], [0.5, 0.0, 0.0]), Z4cParams::default(), 0.1, true).unwrap();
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
    let mut f = FluidTree::new(tree(&boxes, |_| FLAT), FluidOptions::new(GammaLaw { gamma: 5.0 / 3.0 }, 1e-10), blob([-0.5, 0.0, 0.0], [0.5, 0.0, 0.0]), Z4cParams::default(), 0.1, true).unwrap();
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
    use crate::hydro::fluid::{Fluid1d, Prim};
    let eos = GammaLaw { gamma: 5.0 / 3.0 };
    let left = |x: [f64; 3]| if x[0] < 0.0 { [10.0, 0.0, 0.0, 0.0, 13.33] } else { [1.0, 0.0, 0.0, 0.0, 1e-6] };
    let (h0, n0) = (0.025, 41);
    let refined = vec![vec![(n0, h0, [0.0; 3])], vec![(17, h0 / 2.0, [0.25, 0.0, 0.0])]];
    let (dt, steps) = (0.25 * h0, 32);
    // (with either prolongation: minmod, the releases' before 0.10, and MC, the run files' default since)
    for how in [Prolongation::Minmod, Prolongation::Mc] {
        let evolve = |boxes: &[Vec<(usize, f64, [f64; 3])>]| {
            let mut f = FluidTree::new(tree(boxes, |_| FLAT), FluidOptions::new(eos, 1e-12).with_prolongation(how), left, Z4cParams::default(), 0.1, true).unwrap();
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
        println!("shock tube into a refined box, prolongation {}: mean |ρ − ρ_1D| in the box {e_ref:.4} refined, {e_coarse:.4} one coarse level; shock at x = {s_ref:.4} (1D fine: {s_one:.4}); upstream: refined − coarse {refl:.2e}, coarse error {e_up:.4}", how.name());
        assert!(e_ref < 0.75 * e_coarse, "{e_ref} vs {e_coarse}");
        assert!((s_ref - s_one).abs() <= 1.5 * hf, "shock at {s_ref}, 1D {s_one}");
        assert!(refl < 0.2 * e_up, "{refl} vs {e_up}");
        assert!(r.fluids.iter().flatten().all(|f| f.q.iter().all(|q| q[0] > 0.0 && q[4] > 0.0)), "positive density and pressure");
    }
}

/// A TOV star (K = 100, Γ = 2, ρ_c = 1.28e-3) on fixed boxes centred on it, Cowling, to `t_end`: the largest
/// |ρ_c(t)/ρ_c(0) − 1| (ρ_c in the cell above the centre, sampled every coarse step) and the rest mass at the start
/// and the end.
fn tov_drift(boxes: &[Vec<(usize, f64, [f64; 3])>], t_end: f64) -> (f64, f64, f64) {
    tov_drift_with(boxes, t_end, crate::hydro::fluid_scheme::FluidScheme::default())
}

fn tov_drift_with(boxes: &[Vec<(usize, f64, [f64; 3])>], t_end: f64, scheme: crate::hydro::fluid_scheme::FluidScheme) -> (f64, f64, f64) {
    tov_drift_prolonged(boxes, t_end, scheme, Prolongation::Minmod)
}

fn tov_drift_prolonged(boxes: &[Vec<(usize, f64, [f64; 3])>], t_end: f64, scheme: crate::hydro::fluid_scheme::FluidScheme, how: Prolongation) -> (f64, f64, f64) {
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let mut f = FluidTree::new(tree(boxes, |x| tov.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10).with_scheme(scheme).with_prolongation(how), |x| tov.at(x).1, Z4cParams::default(), 0.1, true).unwrap();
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
    use crate::hydro::eos::{Eos, Hybrid, PiecewisePolytrope};
    let cold = PiecewisePolytrope::builtin("sly").unwrap();
    let tov = Tov::solve_cold(&cold, 1.45e-3);
    let eos = Eos::Hybrid(Hybrid { cold, gamma_th: 1.75 });
    let o = [0.0; 3];
    let boxes = [vec![(41, 0.5, o)], vec![(41, 0.25, o)]];
    let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(eos, 1e-10), |x| tov.at(x).1, Z4cParams::default(), 0.1, true).unwrap();
    let (rho0, m0) = (f.density_at([0.0; 3]), f.rest_mass());
    let (t_end, dt) = (2.0, 0.125);
    let mut dev = 0.0f64;
    for _ in 0..(t_end / dt) as usize {
        f.step(dt).unwrap();
        dev = dev.max((f.density_at([0.0; 3]) / rho0 - 1.0).abs());
    }
    let m1 = f.rest_mass();
    println!("SLy star (M = {:.4}, R = {:.3} km, isotropic radius {:.3}), two levels, Cowling, to t = {t_end}: max |rho_c/rho_c(0) - 1| = {dev:.3e}, rest mass {m0:.6} -> {m1:.6} ({:.1e})", tov.mass, tov.radius * crate::hydro::eos::LENGTH_UNIT_CGS / 1e5, tov.radius_isotropic, m1 / m0 - 1.0);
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
        let params = if frozen { Z4cParams::default().with_gauge(crate::spacetime::z4c::Gauge::frozen()) } else { Z4cParams::default() };
        let mut f = FluidTree::new(tree(&boxes, |x| star.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10), |x| star.at(x).1, params, 0.1, false).unwrap();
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
    use crate::hydro::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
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

/// The MC prolongation (`[fluid] prolongation = "mc"`, the run files' default since 0.10) against minmod (before) on
/// the static TOV star (Cowling) on two levels (h = 0.5, 0.25 at the centre) to t = 5, MC–HLLE and WENO-Z–HLLC with
/// the positivity limiter: the star stays in equilibrium (central density within 5 %, rest mass to 10⁻³) and its
/// central density drifts no more than with minmod (within 10 %). Measured 19 Dec 2026: the same to four digits
/// with either (MC–HLLE 8.077e-4, rest mass −3.6e-6; WENO-Z 2.715e-4, −8.2e-5): the box's faces lie inside the star
/// at r = 5, but nothing changes near the centre by t = 5. About three minutes with 4 threads.
#[test]
#[ignore = "about three minutes; run with --ignored"]
fn a_tov_star_on_refined_levels_with_the_mc_prolongation() {
    use crate::hydro::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
    let o = [0.0; 3];
    let boxes = vec![vec![(41, 0.5, o)], vec![(41, 0.25, o)]];
    for scheme in [FluidScheme::default(), FluidScheme { reconstruction: Reconstruction::WenoZ, riemann: Riemann::Hllc, positivity: true }] {
        let mut devs = Vec::new();
        for how in [Prolongation::Minmod, Prolongation::Mc] {
            let (d, m0, m1) = tov_drift_prolonged(&boxes, 5.0, scheme, how);
            println!("TOV Cowling, two levels h = 0.5, 0.25, to t = 5, {}+{}, prolongation {}: max |ρ_c/ρ_c(0) − 1| = {d:.3e}, rest mass {m0:.6} → {m1:.6} ({:.1e})", scheme.reconstruction.name(), scheme.riemann.name(), how.name(), m1 / m0 - 1.0);
            assert!(d < 0.05 && (m1 / m0 - 1.0).abs() < 1e-3);
            devs.push(d);
        }
        assert!(devs[1] <= 1.1 * devs[0], "{}: MC {} against minmod {}", scheme.reconstruction.name(), devs[1], devs[0]);
    }
}

/// Refluxing stays exact with the 4 ghost layers of the higher-order schemes: on flat space a blob crossing a fine
/// box's interface conserves D, S_i and τ on the composite grid to round-off, for each reconstruction with HLLC and
/// the positivity limiter.
#[test]
fn refluxing_is_exact_with_the_higher_order_schemes() {
    use crate::hydro::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
    let boxes = vec![vec![(25, 0.1, [0.0; 3])], vec![(25, 0.05, [0.2, 0.0, 0.0])]];
    for rec in [Reconstruction::WenoZ, Reconstruction::Ppm, Reconstruction::Mp5] {
        let scheme = FluidScheme { reconstruction: rec, riemann: Riemann::Hllc, positivity: true };
        let mut f = FluidTree::new(tree(&boxes, |_| FLAT), FluidOptions::new(GammaLaw { gamma: 5.0 / 3.0 }, 1e-10).with_scheme(scheme), blob([-0.4, 0.0, 0.0], [0.4, 0.05, 0.0]), Z4cParams::default(), 0.1, true).unwrap();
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
    use crate::hydro::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
    let v = 0.2;
    let star = MovingStar { tov: Tov::solve(100.0, 2.0, 1.28e-3), position: [0.0; 3], velocity: [v, 0.0, 0.0] };
    let boxes = vec![vec![(49, 0.5, [0.0; 3])], vec![(41, 0.25, [0.0; 3])]];
    let t_end = 5.0;
    let params = Z4cParams::default().with_gauge(crate::spacetime::z4c::Gauge::frozen());
    let scheme = FluidScheme { reconstruction: Reconstruction::WenoZ, riemann: Riemann::Hllc, positivity: true };
    let mut f = FluidTree::new(tree(&boxes, |x| star.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10).with_scheme(scheme), |x| star.at(x).1, params, 0.1, false).unwrap();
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

/// Test 7: a failed recovery in a parent cell under a child's active cells (Berger–Oliger evolves those cells too,
/// then the restriction replaces them) does not stop the run: the cell, its conserved variables made NaN, is reset to
/// the atmosphere and counted, and after the step every value of every box equals that of the run without the NaN
/// (the restriction has replaced it, and nothing it touched reached the child or the uncovered cells). A NaN in an
/// uncovered parent cell still stops the run. A blob in flat space (spacetime fixed), and the unstable star coupled
/// to Z4c (the NaN cell then also sources the parent's spacetime for a step, which the restriction replaces too).
#[test]
fn a_failed_recovery_in_a_covered_cell_is_reset_not_fatal() {
    let tov = Tov::solve(100.0, 2.0, 7.993e-3);
    for coupled in [false, true] {
        // level 0: 40 cells (h = 0.1), level 1: 64 cells (h = 0.05) about the centre, its 60 active cells covering parent
        // cells 5 ..= 34; the star scaled into the box when coupled
        let (boxes, h0) = if coupled { (vec![vec![(41, 0.5, [0.0; 3])], vec![(65, 0.25, [0.0; 3])]], 0.5) } else { (vec![vec![(41, 0.1, [0.0; 3])], vec![(65, 0.05, [0.0; 3])]], 0.1) };
        let make = || {
            if coupled {
                FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10), |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap()
            } else {
                FluidTree::new(tree(&boxes, |_| FLAT), FluidOptions::new(GammaLaw { gamma: 5.0 / 3.0 }, 1e-10), blob([0.0; 3], [0.2, 0.1, 0.0]), Z4cParams::default(), 0.1, true).unwrap()
            }
        };
        let (mut clean, mut broken) = (make(), make());
        let nc = broken.fluids[0][0].nc;
        assert_eq!(nc, 40);
        let mask = broken.covered_mask(0, 0);
        // parent cells 5 ..= 34 covered, 9 ..= 30 at least COVERED_MARGIN inside
        assert_eq!(mask.iter().filter(|&&c| c).count(), 22 * 22 * 22);
        let centre = broken.fluids[0][0].idx(20, 19, 21);
        assert!(mask[centre] && !mask[broken.fluids[0][0].idx(8, 20, 20)] && mask[broken.fluids[0][0].idx(9, 20, 20)]);
        broken.fluids[0][0].u[centre] = [f64::NAN; 5];
        let dt = 0.25 * h0;
        for step in 0..3 {
            clean.step(dt).unwrap();
            broken.step(dt).unwrap();
            for l in 0..2 {
                let (a, b) = (&clean.fluids[l][0], &broken.fluids[l][0]);
                assert!(a.u.iter().flatten().zip(b.u.iter().flatten()).all(|(x, y)| x.to_bits() == y.to_bits()), "coupled {coupled}, step {step}, level {l}: u differs");
                // (the primitives of the covered cells are recovered from the same conserved variables, but from the
                // reset cells' atmosphere as the guess: they may differ in the last bits; they are only guesses and the
                // sources of the parent's own step there, which the restriction replaces)
                let same_q = (0..a.q.len()).filter(|&p| l == 1 || !clean.is_covered(0, 0, p)).all(|p| a.q[p].map(f64::to_bits) == b.q[p].map(f64::to_bits));
                assert!(same_q, "coupled {coupled}, step {step}, level {l}: q differs outside the covered cells");
                let (ga, gb) = (clean.tree.levels[l][0].grid.raw(), broken.tree.levels[l][0].grid.raw());
                assert!(ga.iter().zip(gb).all(|(x, y)| x.to_bits() == y.to_bits()), "coupled {coupled}, step {step}, level {l}: spacetime differs");
            }
        }
        let nq = (0..clean.fluids[0][0].q.len()).filter(|&p| clean.fluids[0][0].q[p].map(f64::to_bits) != broken.fluids[0][0].q[p].map(f64::to_bits)).count();
        println!("covered primitives differing in their bits after 3 steps (recovered from other guesses): {nq}");
        assert_eq!(clean.covered_resets(), 0);
        let resets = broken.covered_resets();
        println!("covered cell made NaN (coupled {coupled}): {resets} recoveries reset in covered cells, the state after 3 steps equal to the clean run's bit for bit");
        assert!(resets > 0);
        // a NaN in an uncovered cell is still an error
        let mut outside = make();
        let p = outside.fluids[0][0].idx(3, 20, 20);
        outside.fluids[0][0].u[p] = [f64::NAN; 5];
        let e = outside.step(dt).expect_err("an uncovered NaN stops the run");
        println!("uncovered NaN: {e}");
    }
}

/// A failed recovery in the strong field near a horizon (the 0.9 BNS benchmark at t = 3960: √γ ≈ 41, α ≈ 0.20, just
/// outside the excised radius) is reset to the atmosphere and counted, not fatal: a cell made unrecoverable (|S| far
/// above τ + D) just outside the excision radius R, within 1.2 R, stops the run when it lies beyond 1.2 R, and is reset
/// within it; and one where √γ exceeds `strong_sqrt_gamma` is reset (the threshold lowered below flat space's 1 here),
/// while with the default threshold it stops the run. A blob in flat space, the lapse 1 above the excision lapse.
#[test]
fn a_failed_recovery_in_the_strong_field_is_reset_not_fatal() {
    use crate::hydro::fluid_cells::NEAR_HORIZON;
    let boxes = vec![vec![(41, 0.1, [0.0; 3])]];
    let make = || FluidTree::new(tree(&boxes, |_| FLAT), FluidOptions::new(GammaLaw { gamma: 5.0 / 3.0 }, 1e-10), blob([0.0; 3], [0.2, 0.1, 0.0]), Z4cParams::default(), 0.1, true).unwrap();
    let r_exc = 0.6;
    // cell (i, 20, 20) at x = (i + 0.5 − 20) · 0.1: i = 26 at x = 0.65 (R < r < 1.2 R = 0.72), i = 28 at 0.85 (> 1.2 R)
    let run = |i: usize, strong: Option<f64>| -> (Result<(), String>, u64) {
        let mut f = make();
        f.set_excision(0.2, r_exc, [0.0; 3]);
        if let Some(s) = strong {
            for b in f.fluids.iter_mut().flatten() {
                b.strong_sqrt_gamma = s;
            }
        }
        let p = f.fluids[0][0].idx(i, 20, 20);
        f.fluids[0][0].u[p] = [1e-3, 10.0, 0.0, 0.0, 1e-3];
        let r = f.step(0.025).map_err(String::from);
        (r, f.strong_field_resets())
    };
    assert!(0.65 > r_exc && 0.65 < NEAR_HORIZON * r_exc && 0.85 > NEAR_HORIZON * r_exc);
    let (near, n_near) = run(26, None);
    assert!(near.is_ok() && n_near > 0, "{near:?}");
    let (far, _) = run(28, None);
    let e = far.expect_err("a failure beyond 1.2 R stops the run");
    println!("near the horizon: {n_near} reset; beyond 1.2 R: {e}");
    assert!(e.contains("con2prim") || e.contains("failed"), "{e}");
    let (strong, n_strong) = run(36, Some(0.5));
    assert!(strong.is_ok() && n_strong > 0, "{strong:?}");
    let (weak, _) = run(36, None);
    assert!(weak.is_err());
    println!("√γ above the threshold: {n_strong} reset; below it: stops");
}

/// The failure snapshot with a constructed failure (roadmap 0.9): a static TOV star on two levels coupled to Z4c, the
/// ring on; after two coarse steps (four fine steps) the lapse of one point of the finest box is made NaN, the next
/// step stops or leaves a non-finite state, and the snapshot holds the failed box (the NaN at its point, x, y, z
/// read back in the XDMF order), its parent and the last three fine steps with their times.
#[test]
fn a_failure_snapshot_holds_the_box_its_parent_and_the_last_fine_steps() {
    use crate::hydro::failure::{snapshot_failure, FailureRing};
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let o = [0.0; 3];
    let boxes = vec![vec![(25, 1.0, o)], vec![(25, 0.5, o)]];
    let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10), |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
    f.ring = Some(FailureRing::new(3));
    let dt = 0.25;
    for _ in 0..2 {
        f.step(dt).unwrap();
    }
    let times: Vec<f64> = f.ring.as_ref().unwrap().entries.iter().map(|e| e.t).collect();
    assert_eq!(times, vec![0.25, 0.375, 0.5]);
    let n = f.tree.levels[1][0].grid.n();
    let (ix, iy, iz) = (14, 11, 13);
    let st = f.tree.levels[1][0].grid.raw().len() / (n * n * n);
    let p = (ix * n + iy) * n + iz;
    f.tree.levels[1][0].grid.raw_mut()[p * st + crate::spacetime::z4c::Z_ALPHA] = f64::NAN;
    let (msg, named) = match f.step(dt) {
        Err(e) => (e.to_string(), e.offending_box()),
        Ok(()) => ("non-finite state".to_string(), None),
    };
    let dir = std::env::temp_dir().join(format!("nr_failure_snapshot_{}", std::process::id()));
    let ring: Vec<_> = f.ring.as_ref().unwrap().entries.iter().cloned().collect();
    let mut lines = Vec::new();
    let path = snapshot_failure(&dir, "star", 0.5, &msg, named, &f, &ring, &mut |l| lines.push(l.to_string())).unwrap().expect("a box named");
    println!("{msg}\n{}", lines.join("\n"));
    assert!(lines.iter().any(|l| l.contains("box (1, 0)") && l.contains("min alpha")), "{lines:?}");
    let h = hdf5_pure::File::open(&path).unwrap();
    assert!(matches!(h.root().attrs().unwrap()["output_format"], hdf5_pure::AttrValue::I64(1)));
    let alpha = h.dataset("failed_level2_box1/alpha").unwrap();
    assert_eq!(alpha.shape().unwrap(), vec![n as u64; 3]);
    let a = alpha.read_f64().unwrap();
    assert!(a.iter().any(|v| !v.is_finite()));
    assert!(h.dataset("parent_level1_box1/chi").unwrap().read_f64().unwrap().iter().all(|v| v.is_finite()) || msg.contains("box (0"));
    assert_eq!(h.dataset("parent_level1_box1/rho").unwrap().shape().unwrap(), vec![24; 3]);
    // the ring: the most recent fine step first, the NaN not yet there
    let r1 = h.dataset("ring1_level2_box1/alpha").unwrap().read_f64().unwrap();
    assert!(r1.iter().all(|v| v.is_finite()));
    assert_eq!(r1[(iz * n + iy) * n + ix].to_bits(), ring[2].z[p * st + crate::spacetime::z4c::Z_ALPHA].to_bits(), "z slowest in the file");
    assert!(h.dataset("ring3_level2_box1/D").is_ok());
    let xmf = std::fs::read_to_string(path.with_extension("xmf")).unwrap();
    assert!(xmf.contains("failed_level2_box1/alpha") && xmf.contains("ring3_level2_box1/tau") && xmf.contains("Center=\"Cell\""));
    let _ = std::fs::remove_dir_all(&dir);
}

/// A cell faster than light at a face (roadmap 0.9): the unstable star of the unstable-star reproduction on three levels coupled to Z4c, a
/// cell of the finest box given W = 10 toward the centre, superluminal in the metric averaged to the face with its
/// inner neighbour. Before 0.9 that face's flux was NaN and the next recovery of the neighbour failed (the run
/// stopped with D = NaN, as the medium benchmark did next to its black hole); now the face's flux is zero and the
/// steps go on with every value finite.
#[test]
fn a_cell_faster_than_light_at_a_face_does_not_stop_the_run() {
    let tov = Tov::solve(100.0, 2.0, 7.993e-3);
    let o = [0.0; 3];
    let boxes = vec![vec![(25, 1.0, o)], vec![(25, 0.5, o)], vec![(25, 0.25, o)]];
    let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10), |x| tov.at(x).1, Z4cParams::default().with_shift(crate::spacetime::z4c::Shift::gamma_driver(0.25)), 0.5, false).unwrap();
    let b = &mut f.fluids[2][0];
    let (p, inner) = (b.idx(6, 12, 12), b.idx(7, 12, 12));
    let sg = b.sqrt_gamma(p);
    let gxx = sg.powf(2.0 / 3.0);
    let (w, rho, pr) = (10.0f64, 1e-4, 1e-6);
    let vx = (1.0 - 1.0 / (w * w)).sqrt() / gxx.sqrt();
    let rhw2 = rho * (1.0 + 2.0 * pr / rho) * w * w;
    b.u[p] = [sg * rho * w, sg * rhw2 * gxx * vx, 0.0, 0.0, sg * (rhw2 - pr - rho * w)];
    let g_face = 0.5 * (gxx + b.sqrt_gamma(inner).powf(2.0 / 3.0));
    println!("v² at the face: {}", g_face * vx * vx);
    assert!(g_face * vx * vx > 1.0);
    for step in 0..3 {
        f.step(0.25).unwrap_or_else(|e| panic!("step {step}: {e}"));
    }
    assert!(f.fluids.iter().flatten().all(|c| c.u.iter().chain(c.q.iter()).flatten().all(|v| v.is_finite())));
    assert!(f.tree.levels.iter().flatten().all(|nd| nd.grid.raw().iter().all(|v| v.is_finite())));
}

/// The rest-mass budget (release 0.9.1, `crate::hydro::fluid_budget`) closes to round-off: on the small refined star of
/// `fluid_budget::scenario` with every path forced (τ < 0, failures below `reset_below` and `cold_below`, the cold
/// recovery where α < 0.2, the cap on |S|, the excision, a strong-field and a covered reset, a zeroed face flux,
/// inflow through the outer boundary, a box moved), coupled to Z4c and in Cowling, each coarse step's change of the
/// composite rest mass equals −outflow + Σ paths + regrid to round-off, and every path is counted. The counters only
/// observe: the state is that of a run without them (the existing tests of computational equivalence, results identical
/// to the last bit).
///
/// With `failed_recovery = "keep_density"` (0.9.3) the same: the failures below `reset_below` are counted under
/// `reset_below` with no rest mass (D kept, S and τ recomputed), and the budget closes as before.
#[test]
fn the_rest_mass_budget_closes() {
    use crate::hydro::fluid3d::FailedRecovery;
    use crate::hydro::fluid_budget::{interval, scenario, Path};
    for (cowling, failed) in [(true, FailedRecovery::Atmosphere), (false, FailedRecovery::Atmosphere), (true, FailedRecovery::KeepDensity), (false, FailedRecovery::KeepDensity)] {
        let keep = failed == FailedRecovery::KeepDensity;
        let mut ft = scenario::tree_with(cowling, failed);
        scenario::force(&mut ft);
        let m_start = ft.rest_mass();
        let mut worst = 0.0f64;
        // (coupled: two steps; the gauge lifts the lowered lapse above 0.2 in the third, and the cold-collapsed matter
        // spread into the coarse level then fails to recover there)
        for step in 0..scenario::steps(cowling) {
            let (m0, b0) = (ft.rest_mass(), ft.budget.clone());
            ft.step(0.25).unwrap_or_else(|e| panic!("cowling {cowling}, step {step}: {e}"));
            if step == 1 {
                assert!(ft.follow_to(2, FollowTarget::Point([0.5, 0.0, 0.0])).unwrap(), "the finest box moves");
            }
            let m1 = ft.rest_mass();
            let d = interval(&ft.budget, &b0);
            let rem = (m1 - m0) - (-d.outflow + d.interventions() + d.regrid);
            println!("{failed:?}, cowling {cowling}, step {step}: ΔM = {:+.6e}, outflow {:+.3e}, paths {:+.3e}, regrid {:+.3e}, remainder {rem:+.2e}", m1 - m0, d.outflow, d.interventions(), d.regrid);
            worst = worst.max(rem.abs());
        }
        let b = &ft.budget;
        println!("{failed:?}, cowling {cowling}: {}\nremainder at most {worst:.2e} of the rest mass {m_start:.6}", b.summary());
        assert!(worst < 1e-13 * m_start, "the budget does not close: {worst:e}");
        for p in Path::ALL {
            assert!(b.cells[p as usize] > 0, "cowling {cowling}: {} not counted", p.name());
        }
        // the paths that reset change the rest mass, the others not (with keep_density neither does reset_below); the
        // inflow is an outflow < 0; the move changed it
        for p in [Path::Excised, Path::TauNonPositive, Path::ResetBelow, Path::Strong, Path::Floor] {
            if !(keep && p == Path::ResetBelow) {
                assert!(b.mass[p as usize] != 0.0, "{}", p.name());
            }
        }
        for p in [Path::Cold, Path::ColdCollapsed, Path::MomentumCap, Path::Covered] {
            assert_eq!(b.mass[p as usize], 0.0, "{}", p.name());
        }
        if keep {
            assert_eq!(b.mass[Path::ResetBelow as usize], 0.0, "keep_density: reset_below keeps the rest mass");
        }
        assert!(b.outflow < 0.0 && b.zero_fluxes > 0 && b.first_zero_flux.is_some() && b.regrid != 0.0, "{b:?}");
    }
}

/// A synthetic ideal-gas table (p = (Γ − 1) ρ ε, ε = a T e^{Y_e}, [`crate::hydro::eos::tabulated::ideal_gas`]) as the
/// fluid's EOS, the atmosphere at 10⁻³ MeV in β-equilibrium.
fn ideal_gas_eos(gamma: f64) -> crate::hydro::eos::Eos {
    let t: &'static crate::hydro::eos::tabulated::Table = Box::leak(Box::new(crate::hydro::eos::tabulated::ideal_gas(gamma, 1e-2, [61, 41, 13])));
    crate::hydro::eos::Eos::Tabulated(crate::hydro::eos::Tabulated::new(t, 1e-3, -1.0))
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
        let mut f = FluidTree::new(tree(&boxes, |_| FLAT), FluidOptions::new(ideal_gas_eos(5.0 / 3.0), 1e-10), table_blob([-0.4, 0.0, 0.0], [0.4, 0.05, 0.0]), Z4cParams::default(), 0.1, true).unwrap();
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
/// β-equilibrium Y_e(ρ), cold slice at 10⁻³ MeV; [`crate::hydro::eos::tabulated::synthetic`]) on two fixed levels,
/// Cowling, to t = 2: it stays in equilibrium (central density within a per cent, rest mass and ∫ D Y_e to 10⁻⁵:
/// the atmosphere's resets at the surface).
#[test]
fn a_tov_star_from_a_table_stays_in_equilibrium() {
    use crate::hydro::eos::tabulated::{model::IdealModel, synthetic};
    let m = IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 };
    let table: &'static crate::hydro::eos::tabulated::Table = Box::leak(Box::new(synthetic(m, [241, 41, 31], 1e-3)));
    let eos = crate::hydro::eos::Eos::Tabulated(crate::hydro::eos::Tabulated::new(table, 1e-3, -1.0));
    let tov = Tov::solve_eos(&eos, 0.0, 1.28e-3);
    let o = [0.0; 3];
    let boxes = [vec![(41, 0.5, o)], vec![(41, 0.25, o)]];
    let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(eos, 1e-10), |x| tov.at(x).1, Z4cParams::default(), 0.1, true).unwrap();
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

/// The star of [`a_tov_star_from_a_table_stays_in_equilibrium`] made of bound matter (ε lowered by 0.009, the 8.4 MeV per baryon of iron,
/// so τ < 0 in its cold layers): no cell is taken for one without energy, and no matter is lost.
#[test]
fn a_star_of_bound_matter_loses_none_of_it() {
    use crate::hydro::eos::tabulated::{bound, model::IdealModel, Table};
    use crate::hydro::fluid_budget::Path;
    let m = IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 };
    let run = |bind: f64| {
        let table: &'static Table = Box::leak(Box::new(bound(m, [241, 41, 31], 1e-3, bind)));
        let eos = crate::hydro::eos::Eos::Tabulated(crate::hydro::eos::Tabulated::new(table, 1e-3, -1.0));
        let tov = Tov::solve_eos(&eos, 0.0, 1.28e-3);
        let o = [0.0; 3];
        let boxes = [vec![(25, 1.0, o)], vec![(33, 0.5, o)]];
        let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(eos, 1e-10), |x| tov.at(x).1, Z4cParams::default(), 0.1, true).unwrap();
        let negative = f.fluids.iter().flatten().flat_map(|f| f.u.iter().zip(&f.q)).filter(|(u, q)| u[4] < 0.0 && q[0] > 1e-8).count();
        let m0 = f.rest_mass();
        for _ in 0..4 {
            f.step(0.25).unwrap();
        }
        let k = Path::TauNonPositive as usize;
        println!("eps lowered by {bind}: M = {:.4}, {negative} cells of the star with tau < 0; {} reset for it, rest mass in them {:.2e}; rest mass {m0:.6}, change {:.2e}", tov.mass, f.budget.cells[k], f.budget.mass[k], f.rest_mass() / m0 - 1.0);
        (negative, f.budget.cells[k], (f.rest_mass() / m0 - 1.0).abs())
    };
    let (negative, reset, lost) = run(0.009);
    assert!(negative > 500, "{negative}: the test needs matter with tau < 0");
    assert!(reset == 0 && lost < 1e-5, "{reset} cells, {lost:e}");
}

/// `failed_recovery = "keep_density"` with a tabulated EOS (0.10). The correction itself (`Valencia::kept_density`
/// at the cell's Y_e): ρ = D/W with ε and p of the table at (ρ, T_atm, Y_e), the velocity from S and D; the cell
/// that takes it keeps D computationally equivalent (the projection) and D Y_e (not written), its Y_e is D Y_e / D, its
/// T the atmosphere's, and S and τ recomputed from its primitives give ρW = D again and τ raised.
///
/// Then the table star of `fluid_budget::scenario::table_tree` with three cells of |S| ten times τ + D below
/// `reset_below` (Y_e 0.35), coupled and Cowling, four coarse steps: the rest-mass budget closes and `reset_below`
/// removes no rest mass. (With the table's recovery, Palenzuela et al.'s with ε clamped to the table, those cells do
/// not fail: after the cap on |S| they recover with W of about 10⁵ and ρ below the floor, so they take the floor's
/// path; a failure below `reset_below` is rare with a table.)
#[test]
fn keep_density_with_a_table_keeps_the_rest_mass_and_d_ye() {
    use crate::hydro::fluid3d::{Atmosphere, FailedRecovery, Metric};
    use crate::hydro::fluid_budget::{interval, scenario, Path};
    let ft = scenario::table_tree(true, FailedRecovery::KeepDensity);
    let f = &ft.fluids[0][0];
    let crate::hydro::eos::Eos::Tabulated(t) = f.eos else { panic!("a table") };
    let eos = f.eos;
    let atm = Atmosphere { reset_below: Some(1e-6), cold_below: Some(1e-4), failed_recovery: FailedRecovery::KeepDensity, ..Atmosphere::default() };
    let ye = scenario::TABLE_YE;
    let lt = t.y_atm;
    let v = atm.valencia(&eos, 1e-10).with_state(ye, lt, ye, lt);
    let flat = Metric { g: [1.0, 0.0, 0.0, 1.0, 0.0, 1.0], gi: [1.0, 0.0, 0.0, 1.0, 0.0, 1.0], sqrtg: 1.0, k: [0.0; 6], alpha: 1.0, beta: [0.0; 3], dalpha: [0.0; 3], dbeta: [[0.0; 3]; 3], dg: [[0.0; 6]; 3] };
    let g = [1.3, 0.1, 0.0, 1.2, -0.05, 1.1];
    let curved = Metric { g, gi: crate::spacetime::z4c::inverse(&g), sqrtg: crate::spacetime::z4c::det(&g).sqrt(), ..flat };
    for m in [flat, curved] {
        for (d, smag) in [(5e-7, 4e-7), (5e-7, 1e-5), (2e-8, 1e-9), (5e-7, 2.5e-5)] {
            let (rho, vv, p) = v.kept_density(d, smag);
            assert_eq!(p, t.table.pressure_at(rho, lt, ye), "p at (ρ, T_atm, Y_e)");
            assert_eq!(eos.cold_recovery_enthalpy_y(rho, ye), 1.0 + t.table.eps_at(rho, lt, ye) + p / rho);
            let w = 1.0 / (1.0 - vv * vv).sqrt();
            assert!((rho * w / d - 1.0).abs() < 1e-13 || (w - crate::hydro::fluid3d::COLD_RECOVERY_MAX_LORENTZ).abs() < 1e-9, "ρW = D: {rho:e} {w} {d:e}");
            // the cell's state: the corrected primitives along x in the metric's norm, S and τ from them
            let gxx = m.g[0];
            let q = [rho, vv / gxx.sqrt(), 0.0, 0.0, p];
            let sg = m.sqrtg;
            let u0: crate::hydro::fluid3d::Cons5 = [d * sg, smag * gxx.sqrt() * sg, 0.0, 0.0, 1e-3 * d * sg];
            let c = v.to_cons(&m, &q);
            let mut u = u0;
            crate::hydro::fluid3d::keep_density_projection(&mut u, &c);
            assert_eq!(u[0].to_bits(), u0[0].to_bits(), "D kept");
            assert!((c[0] / u0[0] - 1.0).abs() < 1e-13 || w >= crate::hydro::fluid3d::COLD_RECOVERY_MAX_LORENTZ - 1e-9, "ρW = D in the metric");
            assert!(u[4] > u0[4], "τ raised");
        }
    }
    // the tree: the budget closes, reset_below removes no rest mass
    for cowling in [true, false] {
        let mut ft = scenario::table_tree(cowling, FailedRecovery::KeepDensity);
        let cells = scenario::force_table(&mut ft);
        let (m_start, y_start) = (ft.rest_mass(), ft.total_ye());
        let mut worst = 0.0f64;
        for step in 0..4 {
            let (m0, b0) = (ft.rest_mass(), ft.budget.clone());
            ft.step(0.25).unwrap_or_else(|e| panic!("cowling {cowling}, step {step}: {e}"));
            let d = interval(&ft.budget, &b0);
            worst = worst.max(((ft.rest_mass() - m0) - (-d.outflow + d.interventions() + d.regrid)).abs());
        }
        let b = &ft.budget;
        println!(
            "table star with keep_density, cowling {cowling}, {} forced cells, 4 steps: {}; budget remainder at most {worst:.1e}; rest mass {m_start:.9} -> {:.9}, integral of D Ye {y_start:.9e} -> {:.9e}",
            cells.len(),
            b.summary(),
            ft.rest_mass(),
            ft.total_ye()
        );
        assert_eq!(b.mass[Path::ResetBelow as usize], 0.0);
        assert!(worst < 1e-13 * m_start, "the budget does not close: {worst:e}");
    }
}
