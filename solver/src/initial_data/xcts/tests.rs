use super::*;
use crate::initial_data::punctures::{staggered, BowenYorkData, InitialLapse};
use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

fn norm(x: [f64; 3]) -> f64 {
    (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt()
}

/// Largest errors of ψ, α and β over the solved points against an exact solution.
fn errors(sol: &XctsSolution, unknown: impl Fn([f64; 3]) -> bool, exact: impl Fn([f64; 3]) -> (f64, f64, [f64; 3])) -> [f64; 3] {
    let n = sol.n;
    let mut e = [0.0f64; 3];
    for p in 0..n * n * n {
        let (ix, iy, iz) = split(n, p);
        let r = DIRICHLET..n - DIRICHLET;
        let xg = [coord(ix, n, sol.h), coord(iy, n, sol.h), coord(iz, n, sol.h)];
        if !(r.contains(&ix) && r.contains(&iy) && r.contains(&iz) && unknown(xg)) {
            continue;
        }
        let pt = sol.at_index(p);
        let (psi, alpha, beta) = exact(xg);
        e[0] = e[0].max((pt.psi - psi).abs());
        e[1] = e[1].max((pt.lapse - alpha).abs());
        e[2] = e[2].max((0..3).map(|i| (pt.shift[i] - beta[i]).abs()).fold(0.0, f64::max));
    }
    e
}

fn order(e1: f64, e2: f64, h1: f64, h2: f64) -> f64 {
    (e1 / e2).ln() / (h1 / h2).ln()
}

/// Schwarzschild in isotropic coordinates as free data (flat conformal metric, K = 0, ū = 0), the interior
/// r < M held at the exact values, exact values on the outer layers: ψ = 1 + M/2r, αψ = 1 − M/2r, β = 0
/// come out at 4th order.
#[test]
fn schwarzschild_isotropic_converges_at_fourth_order() {
    let m = 1.0;
    let exact_reg = move |x: [f64; 3]| {
        let r = norm(x).max(0.05);
        [m / (2.0 * r), -m / (2.0 * r), 0.0, 0.0, 0.0]
    };
    let fixed = move |x: [f64; 3]| if norm(x) < 1.0 { Some(exact_reg(x)) } else { None };
    let boundary = move |x: [f64; 3]| Some(exact_reg(x));
    let run = |n: usize| {
        let h = 8.0 / (n - 1) as f64;
        let grid = XctsGrid { n, h, origin: [0.0; 3], boundary: Some(&boundary), fixed: Some(&fixed), initial: None };
        let sol = solve(&XctsProblem::default(), &grid, &XctsOptions::default()).unwrap();
        let e = errors(&sol, |x| norm(x) >= 1.0, |x| {
            let s = 1.0 + m / (2.0 * norm(x));
            (s, (2.0 - s) / s, [0.0; 3])
        });
        println!("Schwarzschild isotropic n={n}: |ψ| {:.2e}, |α| {:.2e}, |β| {:.1e}; {} Newton, {} linear iterations, residual {:.1e}", e[0], e[1], e[2], sol.newton_iterations, sol.linear_iterations, sol.residual);
        (e, h)
    };
    let ((e1, h1), (e2, h2)) = (run(33), run(65));
    let (o_psi, o_alpha) = (order(e1[0], e2[0], h1, h2), order(e1[1], e2[1], h1, h2));
    println!("Schwarzschild isotropic: orders ψ {o_psi:.2}, α {o_alpha:.2}");
    assert!(o_psi > 3.6 && o_alpha > 3.6, "orders {o_psi:.2}, {o_alpha:.2}");
    assert!(e2[2] < 1e-12, "shift {}", e2[2]);
}

/// Schwarzschild in Kerr–Schild coordinates as free data: γ̄_ij = δ_ij + 2H l_i l_j (H = M/r), ū = 0,
/// K = 2Mα³(1 + 3M/r)/r², ∂_tK = 0, the inside of the horizon (r < 2M) held at the exact values. The solve
/// must give ψ = 1, α = (1 + 2H)^−½, β^i = 2Hα² l^i: a curved conformal metric, a non-zero K and a non-zero
/// shift, all at 4th order.
#[test]
fn kerr_schild_free_data_reproduce_schwarzschild() {
    let m = 1.0;
    let ks = move |x: [f64; 3]| {
        let r = norm(x).max(1e-3);
        let hh = m / r;
        let alpha = 1.0 / (1.0 + 2.0 * hh).sqrt();
        let l = x.map(|v| v / r);
        (r, hh, alpha, l)
    };
    let metric = move |x: [f64; 3]| {
        let (_, hh, _, l) = ks(x);
        std::array::from_fn(|a| {
            let (i, j) = SYM6[a];
            (if i == j { 1.0 } else { 0.0 }) + 2.0 * hh * l[i] * l[j]
        })
    };
    let kfield = move |x: [f64; 3]| {
        let (r, _, alpha, _) = ks(x);
        2.0 * m * alpha.powi(3) / (r * r) * (1.0 + 3.0 * m / r)
    };
    let exact = move |x: [f64; 3]| {
        let (_, hh, alpha, l) = ks(x);
        (1.0, alpha, l.map(|v| 2.0 * hh * alpha * alpha * v))
    };
    let exact_reg = move |x: [f64; 3]| {
        let (_, alpha, b) = exact(x);
        [0.0, alpha - 1.0, b[0], b[1], b[2]]
    };
    let r_ex = 2.0;
    let fixed = move |x: [f64; 3]| if norm(x) < r_ex { Some(exact_reg(x)) } else { None };
    let boundary = move |x: [f64; 3]| Some(exact_reg(x));
    let problem = XctsProblem { conformal_metric: Some(&metric), mean_curvature: Some(&kfield), ..Default::default() };
    let run = |n: usize| {
        let h = 10.0 / (n - 1) as f64;
        let grid = XctsGrid { n, h, origin: [0.0; 3], boundary: Some(&boundary), fixed: Some(&fixed), initial: None };
        let t = std::time::Instant::now();
        let sol = solve(&problem, &grid, &XctsOptions::default()).unwrap();
        let e = errors(&sol, |x| norm(x) >= r_ex, exact);
        println!(
            "Kerr–Schild n={n}: |ψ − 1| {:.2e}, |α| {:.2e}, |β| {:.2e}; {} Newton, {} linear iterations, residual {:.1e}, {:.1} s",
            e[0], e[1], e[2], sol.newton_iterations, sol.linear_iterations, sol.residual, t.elapsed().as_secs_f64()
        );
        (e, h)
    };
    let ((e1, h1), (e2, h2)) = (run(41), run(65));
    let o: Vec<f64> = (0..3).map(|c| order(e1[c], e2[c], h1, h2)).collect();
    println!("Kerr–Schild: orders ψ {:.2}, α {:.2}, β {:.2}", o[0], o[1], o[2]);
    assert!(o.iter().all(|&v| v > 3.5), "orders {o:?}");
    assert!(e2.iter().all(|&v| v < 1e-4), "errors {e2:?}");
}

/// A TOV star (K = 100, Γ = 2, ρ_c = 1.28e-3) as the matter of an XCTS solve with flat conformal metric,
/// K = 0, ∂_tK = 0: ψ and α must be the TOV solution's in isotropic coordinates. The density has a kink at
/// the surface (ρ ∝ distance to the surface for Γ = 2), so the convergence is about 2nd order there.
/// With far-field boundary values (no exact ones) it converges as well: outside the star the exact ψ − 1 and
/// αψ − 1 are pure monopoles, which the far-field solution reproduces.
#[test]
fn tov_star_reproduces_the_tov_solution() {
    let tov = crate::hydro::fluid3d::Tov::solve(100.0, 2.0, 1.28e-3);
    let matter = TovMatter(&tov);
    let exact = |x: [f64; 3]| {
        let (g, _, alpha, _) = tov.at(x).0;
        let psi = g[0].powf(0.25);
        (psi, alpha, [0.0; 3])
    };
    let exact_reg = |x: [f64; 3]| {
        let (psi, alpha, _) = exact(x);
        Some([psi - 1.0, alpha * psi - 1.0, 0.0, 0.0, 0.0])
    };
    let problem = XctsProblem { matter: Some(&matter), ..Default::default() };
    let run = |n: usize, far_field: bool| {
        let h = 20.0 / (n - 1) as f64;
        let grid = XctsGrid { n, h, origin: [0.0; 3], boundary: if far_field { None } else { Some(&exact_reg) }, fixed: None, initial: None };
        let sol = solve(&problem, &grid, &XctsOptions::default()).unwrap();
        let e = errors(&sol, |_| true, exact);
        println!(
            "TOV n={n} ({}): |ψ| {:.2e}, |α| {:.2e}, |β| {:.1e}; {} Newton, {} linear iterations, residual {:.1e}",
            if far_field { "far-field boundary" } else { "exact boundary" },
            e[0], e[1], e[2], sol.newton_iterations, sol.linear_iterations, sol.residual
        );
        (e, h)
    };
    let ((e1, h1), (e2, h2)) = (run(41, false), run(81, false));
    let (o_psi, o_alpha) = (order(e1[0], e2[0], h1, h2), order(e1[1], e2[1], h1, h2));
    println!("TOV: orders ψ {o_psi:.2}, α {o_alpha:.2} (ψ ≈ {:.3}, α ≈ {:.3} at the centre)", exact([0.0; 3]).0, exact([0.0; 3]).1);
    assert!(o_psi > 1.8 && o_alpha > 1.8, "orders {o_psi:.2}, {o_alpha:.2}");
    assert!(e2[0] < 2e-4 && e2[1] < 2e-4, "errors {e2:?}");
    // far-field boundary values: the same convergence, errors within a few times those with exact values
    let ((f1, _), (f2, _)) = (run(41, true), run(81, true));
    let (of_psi, of_alpha) = (order(f1[0], f2[0], h1, h2), order(f1[1], f2[1], h1, h2));
    println!("TOV, far-field boundary: orders ψ {of_psi:.2}, α {of_alpha:.2}");
    assert!(of_psi > 1.8 && of_alpha > 1.8 && f2[0] < 3e-6 && f2[1] < 3e-6, "far-field boundary: {f1:?} → {f2:?}");
}

/// Compact stars too come out as the stars asked for (K = 100, Γ = 2): just above the central density of the largest mass (3.4e-3) and far
/// beyond it (7.993e-3). With the physical density as the source the solver finds another solution of the same density, with 16 % and 61 % less
/// rest mass.
#[test]
fn compact_stars_are_the_stars_asked_for() {
    for (rho_c, points) in [(3.4e-3, 41), (7.993e-3, 41)] {
        let tov = crate::hydro::fluid3d::Tov::solve(100.0, 2.0, rho_c);
        let matter = TovMatter(&tov);
        let h = 2.5 * tov.radius_isotropic / (points - 1) as f64;
        let sol = solve(&XctsProblem { matter: Some(&matter), ..Default::default() }, &XctsGrid::new(points, h, [0.0; 3]), &XctsOptions::default()).unwrap();
        // the rest mass ∫ρψ⁶ d³x of the star's density in the metric found, and the largest difference of ψ
        let (mut mass, mut worst) = (0.0, 0.0f64);
        for p in 0..points.pow(3) {
            let (ix, iy, iz) = split(points, p);
            let ((g, ..), q) = tov.at([coord(ix, points, h), coord(iy, points, h), coord(iz, points, h)]);
            let psi = sol.at_index(p).psi;
            mass += q[0] * psi.powi(6) * h.powi(3);
            worst = worst.max((psi / g[0].powf(0.25) - 1.0).abs());
        }
        println!("rho_c = {rho_c}: rest mass {mass:.4}, of the star asked for {:.4}; ψ within {worst:.1e}; {} Newton iterations", tov.rest_mass, sol.newton_iterations);
        assert!((mass / tov.rest_mass - 1.0).abs() < 0.01, "rest mass {mass}, not {}", tov.rest_mass);
        assert!(worst < 5e-3, "ψ differs by {worst}");
    }
}

/// Flat-space ADM-type data of one grid (constraints, angular momentum), at resolution n.
fn z4c_from(sol: &XctsSolution) -> Z4cGrid {
    let mut g = Z4cGrid::new(sol.n, sol.h, Z4cBoundary::Sommerfeld);
    g.fill_from_adm(sol.adm(None));
    g
}

/// The Bowen–York puncture solve of `punctures` with u on the outer layers taken from the XCTS solution:
/// the same discrete equation for u when the shift part of Ā vanishes, so the two must agree to the
/// solvers' tolerances. (With its own far-field values they differ by a few 10⁻⁷: `punctures` sums the
/// source's moments over all points, the XCTS solve over the unknowns.)
fn bowen_york_with_our_boundary(sol: &XctsSolution, bhs: Vec<BowenYork>) -> BowenYorkData {
    let (n, h) = (sol.n, sol.h);
    let u = |x: [f64; 3]| {
        let i = |c: f64| ((c / h) + (n - 1) as f64 / 2.0).round() as usize;
        sol.fields[idx(n, i(x[0]), i(x[1]), i(x[2]))]
    };
    BowenYorkData::solve_with_boundary(bhs, n, h, 1e-12, Some(&u)).unwrap()
}

/// A spinning puncture (m = 1, S = 0.2 ẑ): ψ is the Bowen–York puncture solution of `punctures` (the same
/// discrete equation), the XCTS lapse is positive and vanishes at the puncture, the shift is zero, both
/// constraints converge at 4th order away from the puncture, and the angular momentum equals the spin.
#[test]
fn spinning_puncture() {
    let half = 8.0;
    let spin = 0.2;
    let run = |n: usize| {
        let h = 2.0 * half / (n - 1) as f64;
        let pos = staggered([0.0; 3], h);
        let bh = BowenYork { mass: 1.0, position: pos, momentum: [0.0; 3], spin: [0.0, 0.0, spin] };
        let problem = XctsProblem { black_holes: vec![bh], ..Default::default() };
        let sol = solve(&problem, &XctsGrid::new(n, h, [0.0; 3]), &XctsOptions::default()).unwrap();
        let by = bowen_york_with_our_boundary(&sol, vec![bh]);
        let big = n * n * n;
        let du = (0..big).map(|p| (sol.fields[p] - by.u[p]).abs()).fold(0.0, f64::max);
        let shift = sol.fields[2 * big..].iter().fold(0.0f64, |m, v| m.max(v.abs()));
        let alpha: Vec<f64> = (0..big).map(|p| sol.at_index(p).lapse).collect();
        let (amin, amax) = alpha.iter().fold((f64::MAX, f64::MIN), |(a, b), &v| (a.min(v), b.max(v)));
        let g = z4c_from(&sol);
        let c = g.constraints_in_shell(pos, 2.0, 5.0);
        let (_, j3) = sol.momentum_fluxes(pos, 3.0, 24).unwrap();
        let (p6, j6) = sol.momentum_fluxes(pos, 6.0, 24).unwrap();
        let komar = g.komar_angular_momentum_z(4.0, 16);
        println!(
            "spinning puncture n={n}: |u − u_BY| {du:.1e}, |β| {shift:.1e}, α in [{amin:.4}, {amax:.4}], H {:.2e}, M {:.2e}, J_z(3) {:.6}, J_z(6) {:.6}, |P(6)| {:.1e}, Komar J_z {komar:.5}; {} Newton, {} linear iterations",
            c.hamiltonian_rms, c.momentum_rms, j3[2], j6[2], norm(p6), sol.newton_iterations, sol.linear_iterations
        );
        assert!(du < 1e-9, "u differs from Bowen–York by {du:e}");
        // α = η/ψ → 0 at the puncture (lapse_at_puncture = 0)
        let at_puncture = sol.at([pos[0] + 1e-6, pos[1], pos[2]]).unwrap().lapse;
        assert!(shift < 1e-12 && amin > 0.0 && amax < 1.0 && at_puncture < 1e-5, "β {shift:e}, α {amin} … {amax}, at the puncture {at_puncture:e}");
        assert!((j3[2] / spin - 1.0).abs() < 1e-3 && (j6[2] / spin - 1.0).abs() < 1e-3 && norm(p6) < 1e-6, "J {j3:?} {j6:?}, P {p6:?}");
        (c.hamiltonian_rms, c.momentum_rms, komar)
    };
    let ((h1, m1, _), (h2, m2, komar)) = (run(49), run(97));
    let (oh, om) = ((h1 / h2).log2(), (m1 / m2).log2());
    println!("spinning puncture: orders H {oh:.2}, M {om:.2}");
    assert!(oh > 3.0 && om > 3.0, "orders {oh:.2}, {om:.2}");
    assert!((komar / spin - 1.0).abs() < 2e-3, "Komar J = {komar}");
    // a lapse of 0.5 at the puncture: α → 0.5 there, ψ unchanged (the shift part of Ā vanishes)
    let (n, h) = (49, 2.0 * half / 48.0);
    let pos = staggered([0.0; 3], h);
    let bh = BowenYork { mass: 1.0, position: pos, momentum: [0.0; 3], spin: [0.0, 0.0, spin] };
    let a = solve(&XctsProblem { black_holes: vec![bh], ..Default::default() }, &XctsGrid::new(n, h, [0.0; 3]), &XctsOptions::default()).unwrap();
    let b = solve(&XctsProblem { black_holes: vec![bh], lapse_at_puncture: 0.5, ..Default::default() }, &XctsGrid::new(n, h, [0.0; 3]), &XctsOptions::default()).unwrap();
    let du = (0..n * n * n).map(|p| (a.fields[p] - b.fields[p]).abs()).fold(0.0, f64::max);
    let at = b.at([pos[0] + 1e-6, pos[1], pos[2]]).unwrap().lapse;
    println!("lapse_at_puncture 0.5: α at the puncture {at:.6}, |Δu| {du:.1e}");
    assert!((at - 0.5).abs() < 1e-5 && du < 1e-12, "{at} {du:e}");
}

/// A binary: two punctures (m = 0.5 each) with opposite momenta and one spin, in a frame corotating with
/// Ω = 0.05: the momentum flux around each hole is its momentum, the total angular momentum is the orbital
/// one plus the spin, the shift is Ω × r, ψ is the Bowen–York solution, and the constraints converge.
#[test]
fn boosted_binary_in_a_corotating_frame() {
    let half = 8.0;
    let omega = 0.05;
    let run = |n: usize| {
        let h = 2.0 * half / (n - 1) as f64;
        let p1 = staggered([2.5, 0.0, 0.0], h);
        let p2 = staggered([-2.5, 0.0, 0.0], h);
        let bhs = vec![
            BowenYork { mass: 0.5, position: p1, momentum: [0.0, 0.1, 0.0], spin: [0.0, 0.0, 0.05] },
            BowenYork { mass: 0.5, position: p2, momentum: [0.0, -0.1, 0.0], spin: [0.0; 3] },
        ];
        let problem = XctsProblem { black_holes: bhs.clone(), omega: [0.0, 0.0, omega], ..Default::default() };
        let sol = solve(&problem, &XctsGrid::new(n, h, [0.0; 3]), &XctsOptions::default()).unwrap();
        let by = bowen_york_with_our_boundary(&sol, bhs);
        let big = n * n * n;
        let du = (0..big).map(|p| (sol.fields[p] - by.u[p]).abs()).fold(0.0, f64::max);
        let dshift = (0..big)
            .map(|p| {
                let pt = sol.at_index(p);
                let (ix, iy, _) = split(n, p);
                let (x, y) = (coord(ix, n, h), coord(iy, n, h));
                (pt.shift[0] + omega * y).abs().max((pt.shift[1] - omega * x).abs()).max(pt.shift[2].abs())
            })
            .fold(0.0, f64::max);
        let (pa, ja) = sol.momentum_fluxes(p1, 1.5, 24).unwrap();
        let (pt, jt) = sol.momentum_fluxes([0.0; 3], 6.0, 24).unwrap();
        // L_z = x P_y − y P_x about the origin: 2 × 2.5 × 0.1 = 0.5 (to the staggering), plus the spin 0.05
        let jz = p1[0] * 0.1 - p1[1] * 0.0 + p2[0] * -0.1 + 0.05;
        let g = z4c_from(&sol);
        let c = g.constraints_in_shell([0.0; 3], 4.5, 6.5);
        println!(
            "binary n={n}: |u − u_BY| {du:.1e}, |β − Ω×r| {dshift:.1e}, P(hole 1) {:.6} {:.6} {:.6}, J_z(hole 1) {:.6}, P total {:.1e}, J_z total {:.6} (expected {jz:.6}), H {:.2e}, M {:.2e}; {} Newton, {} linear iterations",
            pa[0], pa[1], pa[2], ja[2], norm(pt), jt[2], c.hamiltonian_rms, c.momentum_rms, sol.newton_iterations, sol.linear_iterations
        );
        assert!(du < 1e-9 && dshift < 1e-12, "{du:e} {dshift:e}");
        assert!((pa[1] - 0.1).abs() < 1e-4 && pa[0].abs() < 1e-4 && (ja[2] - 0.05).abs() < 1e-4, "hole 1: {pa:?} {ja:?}");
        assert!(norm(pt) < 1e-4 && (jt[2] - jz).abs() < 1e-4, "total: {pt:?} {jt:?}");
        (c.hamiltonian_rms, c.momentum_rms)
    };
    let ((h1, m1), (h2, m2)) = (run(49), run(97));
    let (oh, om) = ((h1 / h2).log2(), (m1 / m2).log2());
    println!("binary: orders H {oh:.2}, M {om:.2}");
    assert!(oh > 3.0 && om > 3.0, "orders {oh:.2}, {om:.2}");
    let _ = InitialLapse::One;
}

/// The solution does not depend on the number of threads: pools of 1, 2 and 7 threads give the same bits (every sum
/// of the solver has a fixed order, [`crate::initial_data::poisson::dot`]). Three solves, as the run files make
/// them: a binary with far-field boundary values, a finer box round one hole with its boundary values and first
/// guess from the binary's solution, and a TOV star (matter, more Newton iterations).
#[test]
fn the_solution_is_the_same_on_any_number_of_threads() {
    let tov = crate::hydro::fluid3d::Tov::solve(100.0, 2.0, 1.28e-3);
    let solves = || {
        let bhs = vec![
            BowenYork { mass: 0.5, position: [2.55, 0.05, 0.05], momentum: [0.0, 0.1, 0.0], spin: [0.0, 0.0, 0.05] },
            BowenYork { mass: 0.5, position: [-2.45, 0.05, 0.05], momentum: [0.0, -0.1, 0.0], spin: [0.0; 3] },
        ];
        let binary = XctsProblem { black_holes: bhs, omega: [0.0, 0.0, 0.05], ..Default::default() };
        let opts = XctsOptions::default();
        let coarse = solve(&binary, &XctsGrid::new(33, 0.5, [0.0; 3]), &opts).unwrap();
        let from_parent = |x: [f64; 3]| coarse.regular_at(x);
        let box_grid = XctsGrid { n: 25, h: 0.25, origin: [2.5, 0.0, 0.0], boundary: Some(&from_parent), fixed: None, initial: Some(&from_parent) };
        let fine = solve(&binary, &box_grid, &opts).unwrap();
        let matter = TovMatter(&tov);
        let star = solve(&XctsProblem { matter: Some(&matter), ..Default::default() }, &XctsGrid::new(33, 0.625, [0.0; 3]), &opts).unwrap();
        [("binary", coarse), ("finer box", fine), ("star", star)]
    };
    let on = |threads: usize| rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap().install(solves);
    let one = on(1);
    let mut differing = Vec::new();
    for threads in [2, 7] {
        for ((name, a), (_, b)) in one.iter().zip(&on(threads)) {
            // the unknowns, the shift's Ā^ij, and the residual reported
            let values = |s: &XctsSolution| -> Vec<f64> { s.fields.iter().chain(&s.a_shift).copied().chain([s.residual]).collect() };
            let (va, vb) = (values(a), values(b));
            assert_eq!(va.len(), vb.len());
            let count = va.iter().zip(&vb).filter(|(x, y)| x.to_bits() != y.to_bits()).count();
            let largest = a.fields.iter().zip(&b.fields).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
            let iterations = [(a.newton_iterations, a.linear_iterations), (b.newton_iterations, b.linear_iterations)];
            println!("{name}, 1 and {threads} threads: {count} of {} values differ, the unknowns by at most {largest:.1e}; (Newton, linear) iterations {iterations:?}", va.len());
            if count > 0 || iterations[0] != iterations[1] {
                differing.push(format!("{name} on {threads} threads"));
            }
        }
    }
    assert!(differing.is_empty(), "not the bits of one thread: {}", differing.join(", "));
}
