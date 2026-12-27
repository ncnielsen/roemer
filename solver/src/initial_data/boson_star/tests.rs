use super::*;
use crate::fields::complex_scalar::{max_amplitude_tree, noether_charge_tree, ComplexScalarField};
use crate::spacetime::z4c::{Z4cParams, Z_ALPHA};
use crate::spacetime::z4c_grid::Z4cBoundary;

fn grid(n: usize, h: f64, pot: Potential) -> Z4cGrid {
    Z4cGrid::new_with_matter(n, h, Z4cBoundary::Sommerfeld, Arc::new(ComplexScalarField::new(pot)))
}

fn rel(a: f64, b: f64) -> f64 {
    (a / b - 1.0).abs()
}

/// The equilibrium solve against published models: Helfer et al. 2021 Table 1 (mini A_ctr = 0.0124; solitonic σ₀ =
/// 0.2, A_ctr = 0.17) and Evstafyeva et al. 2023 Table 1 (solitonic σ₀ = 0.2, A_ctr = 0.16, 0.147, 0.1): mass, frequency,
/// r₉₉ and compactness within the tolerances asserted below (0.1 % for mass and frequency, which is wider than the last
/// printed digit), and the same results with half the radial step.
#[test]
fn equilibrium_matches_published_models() {
    let soli = Potential::Solitonic { sigma0: 0.2 };
    // (potential, A_ctr, M, ω, r99, max m/r)
    let models = [
        (Potential::Mini, 0.0124, 0.395, 0.971, 22.31, 0.0249),
        (soli, 0.17, 0.7134, 0.4392, 3.97, 0.222),
        (soli, 0.16, 0.5368, 0.5375, 4.18, 0.166),
        (soli, 0.147, 0.3606, 0.6784, 4.48, 0.115),
        (soli, 0.1, 0.2701, 0.8506, 6.21, 0.070),
    ];
    for (pot, a, m, w, r99, c) in models {
        let s = BosonStar::solve(pot, a, SolveOptions::default()).unwrap();
        let fine = BosonStar::solve(pot, a, SolveOptions { dr: 5e-4, ..Default::default() }).unwrap();
        println!(
            "{} A_ctr = {a}: M = {:.5} (published {m}), ω = {:.5} ({w}), r99 = {:.3} ({r99}), max m/r = {:.4} ({c}), N = {:.5}; dr/2: ΔM = {:.1e}, Δω = {:.1e}",
            pot.name(),
            s.mass,
            s.omega,
            s.r99,
            s.compactness,
            s.number,
            (s.mass - fine.mass).abs(),
            (s.omega - fine.omega).abs()
        );
        // the published values are themselves numerical (their own solvers, a few parts in 10⁴): mass and frequency
        // to 0.1 %, r99 to 0.01, the compactness to 0.001
        assert!(rel(s.mass, m) < 1e-3, "M = {} vs {m}", s.mass);
        assert!(rel(s.omega, w) < 1e-3, "ω = {} vs {w}", s.omega);
        assert!((s.r99 - r99).abs() < 0.01, "r99 = {} vs {r99}", s.r99);
        assert!((s.compactness - c).abs() < 1e-3, "C = {} vs {c}", s.compactness);
        assert!((s.mass - fine.mass).abs() < 1e-6 && (s.omega - fine.omega).abs() < 1e-6, "not converged in dr");
    }
}

/// The mass from the matter alone, which the solve does not use: for a static star M = 4π ∫ e^Φ X r² (ρ + S) dr with ρ + S = 2 ω² e^(−2Φ) A² − V.
fn komar_mass(s: &BosonStar) -> f64 {
    let term = |k: usize| {
        let (r, y) = (k as f64 * s.dr, &s.areal[k]);
        if k == 0 {
            return 0.0;
        }
        let a2 = y[2] * y[2];
        4.0 * PI * y[1].exp() / (1.0 - 2.0 * y[0] / r).sqrt() * r * r * (2.0 * s.omega * s.omega * (-2.0 * y[1]).exp() * a2 - s.potential.eval(a2).0)
    };
    (0..(s.areal.len() - 1) / 2).map(|i| s.dr / 3.0 * (term(2 * i) + 4.0 * term(2 * i + 1) + term(2 * i + 2))).sum()
}

/// Stars that shooting in double precision cannot reach: solitonic stars with a thin wall and strongly self-interacting stars. Until 0.15 the solver
/// returned a wrong star for the solitonic ones, without an error. Each is bound, has no node, has the mass its matter gives, and stays the same with
/// half the step.
#[test]
fn thin_wall_and_strongly_interacting_stars() {
    let soli = |sigma0| Potential::Solitonic { sigma0 };
    let strong = |lambda| Potential::SelfInteracting { lambda };
    let cases = [(soli(0.1), 0.08), (soli(0.1), 0.1), (soli(0.08), 0.096), (soli(0.07), 0.0532), (soli(0.05), 0.04), (strong(1257.0), 0.4), (strong(2500.0), 0.03545), (strong(5000.0), 0.05), (strong(1e4), 0.03)];
    for (pot, a) in cases {
        let s = BosonStar::solve(pot, a, SolveOptions::default()).unwrap();
        let fine = BosonStar::solve(pot, a, SolveOptions { dr: 5e-4, ..Default::default() }).unwrap();
        let komar = rel(komar_mass(&fine), fine.mass);
        println!("{pot:?} A_ctr = {a}: ω = {:.6}, M = {:.6}, N = {:.6}, r99 = {:.4}; dr/2: ΔM/M = {:.1e}, Δr99/r99 = {:.1e}; mass from the matter: {komar:.1e}", fine.omega, fine.mass, fine.number, fine.r99, rel(s.mass, fine.mass), rel(s.r99, fine.r99));
        assert!(rel(s.mass, fine.mass) < 1e-7 && rel(s.omega, fine.omega) < 1e-7 && rel(s.number, fine.number) < 1e-7 && rel(s.r99, fine.r99) < 1e-5);
        assert!(komar < 1e-6, "the mass from the matter differs by {komar:.1e}");
        assert!(fine.omega < 1.0 && fine.areal.iter().all(|y| y[2] > 0.0));
        assert!(fine.areal[(fine.r_match / fine.dr).round() as usize][2] < 1e-4 * a, "matched inside the star");
    }
}

/// Several solitonic stars can share one central amplitude. `solve_all` returns them all, `solve` the first. The third star here is the one tabulated in
/// arXiv:1307.4812 (their σ₀ = 0.05 is 0.05 √2 here): M = 7.3696, ω = 0.12203, R = 22.86; the second case is their other star, the only one at its amplitude.
/// The numbers were known when this test was written.
#[test]
fn several_stars_at_one_central_amplitude() {
    let pot = Potential::Solitonic { sigma0: 0.05 * 2f64.sqrt() };
    let o = SolveOptions::default();
    let all = BosonStar::solve_all(pot, 0.0525, o).unwrap();
    println!("{:?}", all.iter().map(|s| (s.omega, s.mass, s.r99)).collect::<Vec<_>>());
    assert_eq!(all.len(), 3);
    assert!(all.windows(2).all(|w| w[0].mass < w[1].mass));
    assert!(all.iter().all(|s| rel(komar_mass(s), s.mass) < 1e-6));
    let first = BosonStar::solve(pot, 0.0525, o).unwrap();
    assert!(rel(first.mass, all[0].mass) < 1e-8);
    assert!((all[2].mass - 7.3696).abs() < 1e-4 && (all[2].omega - 0.12203).abs() < 1e-5 && (all[2].r99 - 22.86).abs() < 0.01);
    let one = BosonStar::solve_all(pot, 0.055, o).unwrap();
    assert_eq!(one.len(), 1);
    assert!((one[0].mass - 6.7765).abs() < 1e-4 && (one[0].omega - 0.12362).abs() < 1e-5 && (one[0].r99 - 20.29).abs() < 0.01);
}

/// All stars at `amplitude` × 0.05 of the potential with σ₀ = 0.05 √2: solutions, no two the same, the lightest first, and `solve` gives that one.
fn thin_wall_stars(amplitude: f64) -> Vec<BosonStar> {
    let pot = Potential::Solitonic { sigma0: 0.05 * 2f64.sqrt() };
    let a = 0.05 * amplitude;
    let all = BosonStar::solve_all(pot, a, SolveOptions::default()).unwrap();
    println!("{amplitude}: {:?}", all.iter().map(|s| (s.omega, s.mass, s.r99)).collect::<Vec<_>>());
    assert!(all.iter().all(|s| s.a_ctr == a && rel(komar_mass(s), s.mass) < 1e-6), "no solution at {amplitude}");
    assert!(all.windows(2).all(|w| w[1].mass > w[0].mass * (1.0 + 1e-4)), "a star twice, or not in the order of the family, at {amplitude}");
    let first = BosonStar::solve(pot, a, SolveOptions::default()).unwrap();
    assert!(rel(first.mass, all[0].mass) < 1e-8 && rel(first.omega, all[0].omega) < 1e-8, "solve gives M = {} at {amplitude}, not the lightest star", first.mass);
    all
}

/// Along the family the central amplitude rises to a largest value (here at 1.0704 × 0.05), falls to a smallest (1.0247) and rises again. Next to those two
/// places two of the stars lie close together. None may be left out there and none returned twice.
#[test]
fn no_star_is_left_out_near_a_turning_point() {
    for amplitude in [1.0248, 1.025, 1.0251, 1.0252, 1.0254, 1.0256, 1.026, 1.0264, 1.0266, 1.0268, 1.0696, 1.07, 1.0702, 1.0703] {
        assert_eq!(thin_wall_stars(amplitude).len(), 3, "at {amplitude}");
    }
}

/// Stars appear and disappear in pairs: across a turning point their number changes by two, once, and the other star goes on.
#[test]
fn the_number_of_stars_changes_by_two_at_a_turning_point() {
    for (from, to, count) in [(1.0238, 1.0258, [1, 3]), (1.0694, 1.0714, [3, 1])] {
        let stars: Vec<Vec<BosonStar>> = (0..=6).map(|i| thin_wall_stars(from + (to - from) * i as f64 / 6.0)).collect();
        let mut numbers: Vec<usize> = stars.iter().map(|s| s.len()).collect();
        numbers.dedup();
        assert_eq!(numbers, count, "from {from} to {to}");
        // the star that does not take part: the lightest at the smallest amplitude, the heaviest at the largest
        let other = |s: &Vec<BosonStar>| if count[0] == 1 { s[0].mass } else { s[s.len() - 1].mass };
        assert!(stars.windows(2).all(|w| rel(other(&w[0]), other(&w[1])) < 0.01));
    }
}

/// At the turning points themselves (found by bisection) it cannot be told whether two stars are there or none: an error, for `solve` where the lightest star
/// is one of the two. A millionth to either side the number is known.
#[test]
fn at_a_turning_point_the_solver_says_so() {
    let pot = Potential::Solitonic { sigma0: 0.05 * 2f64.sqrt() };
    for (turn, below, above) in [(1.024694921875, 1, 3), (1.070409375, 3, 1)] {
        let e = BosonStar::solve_all(pot, 0.05 * turn, SolveOptions::default()).unwrap_err().to_string();
        assert!(e.contains("where the family of stars turns"), "{e}");
        assert_eq!(BosonStar::solve(pot, 0.05 * turn, SolveOptions::default()).is_err(), below == 3);
        assert_eq!(thin_wall_stars(turn * (1.0 - 1e-6)).len(), below);
        assert_eq!(thin_wall_stars(turn * (1.0 + 1e-6)).len(), above);
    }
}

/// The star of compactness 0.18 in the table of isolated stars of arXiv:2201.06113 (σ₀ = 0.05 there is 0.05 √2 here; masses and radii times Λ = √(8π) 0.05, the
/// charge times Λ², the frequency over Λ). It lies next to the smallest central amplitude and was left out before. The numbers were known when this test was
/// written. The amplitude is printed as 1.025 and is found here from the printed frequency; then every printed number agrees within one unit of its last digit.
#[test]
fn a_published_star_next_to_a_turning_point() {
    let l = (8.0 * PI).sqrt() * 0.05;
    let omega = 0.790449025;
    let star = |amplitude: f64| {
        let all = thin_wall_stars(amplitude);
        assert_eq!(all.len(), 3);
        all.into_iter().min_by(|a, b| (a.omega / l - omega).abs().total_cmp(&(b.omega / l - omega).abs())).unwrap()
    };
    let (mut x0, mut x) = (1.0251, 1.025);
    let (mut s0, mut s) = (star(x0), star(x));
    for _ in 0..6 {
        if (s.omega / l - omega).abs() < 1e-8 {
            break;
        }
        let next = x - (s.omega / l - omega) * (x - x0) / ((s.omega - s0.omega) / l);
        (x0, s0) = (x, s);
        (x, s) = (next, star(next));
    }
    // the radius that holds 99 % of the charge
    let density = |k: usize| {
        let (r, y) = (k as f64 * s.dr, &s.areal[k]);
        if k == 0 { 0.0 } else { r * r * y[2] * y[2] * (-y[1]).exp() / (1.0 - 2.0 * y[0] / r).sqrt() }
    };
    let mut charge = vec![0.0];
    for k in 1..s.areal.len() {
        charge.push(charge[k - 1] + 0.5 * s.dr * (density(k - 1) + density(k)));
    }
    let part = 0.99 * charge[charge.len() - 1];
    let k = charge.iter().position(|q| *q >= part).unwrap();
    let r_n = (k as f64 - (charge[k] - part) / (charge[k] - charge[k - 1])) * s.dr;
    let row = [("centre", x, 1.025, 1e-3), ("omega", s.omega / l, omega, 1e-6), ("M", s.mass * l, 0.7835, 1e-4), ("N", s.number * l * l, 0.7193, 1e-4), ("R_M", s.r99 * l, 4.2572, 1e-4), ("R_N", r_n * l, 3.9960, 1e-4)];
    for (name, ours, printed, unit) in row {
        println!("{name}: {ours:.8}, printed {printed}: {:.2} units", (ours - printed) / unit);
    }
    for (name, ours, printed, unit) in row {
        assert!((ours - printed).abs() < unit, "{name}: {ours} is not {printed}");
    }
}

/// What cannot be solved is refused, with the amplitude and what to try.
#[test]
fn a_star_that_is_not_found_is_an_error() {
    for (a, o) in [(0.8, SolveOptions::default()), (0.0002, SolveOptions::default()), (0.07, SolveOptions { dr: 0.2, ..Default::default() })] {
        let e = BosonStar::solve(Potential::Mini, a, o).unwrap_err().to_string();
        println!("{e}");
        assert!(e.contains(&format!("central amplitude {a}")), "{e}");
    }
}

/// The mini-boson-star sequence: its maximum mass is M_max = 0.633 M_Pl²/μ (Liebling & Palenzuela sec. 2.4, after
/// Kaup 1968 and Breit et al. 1984), reached at σ = √(4π) A_ctr ≈ 0.27 in L&P's rescaling (their eq. 45; Seidel &
/// Suen 1990 quote σ(0) ≈ 0.27 for the critical star), where the stable branch (lower amplitudes) meets the unstable
/// one. Golden-section search on M(A_ctr).
#[test]
fn mini_maximum_mass() {
    let mass = |a: f64| BosonStar::solve(Potential::Mini, a, SolveOptions { dr: 2e-3, ..Default::default() }).unwrap().mass;
    let (mut lo, mut hi) = (0.06, 0.10);
    let g = 0.5 * (5f64.sqrt() - 1.0);
    let (mut x1, mut x2) = (hi - g * (hi - lo), lo + g * (hi - lo));
    let (mut f1, mut f2) = (mass(x1), mass(x2));
    while hi - lo > 2e-4 {
        if f1 > f2 {
            hi = x2;
            (x2, f2) = (x1, f1);
            x1 = hi - g * (hi - lo);
            f1 = mass(x1);
        } else {
            lo = x1;
            (x1, f1) = (x2, f2);
            x2 = lo + g * (hi - lo);
            f2 = mass(x2);
        }
    }
    let a_max = 0.5 * (lo + hi);
    let s = BosonStar::solve(Potential::Mini, a_max, SolveOptions::default()).unwrap();
    let sigma = (4.0 * PI).sqrt() * a_max;
    println!("mini M_max = {:.5} at A_ctr = {a_max:.4} (σ = √(4π) A = {sigma:.4}), ω = {:.4}, N = {:.4}, r99 = {:.3}, max m/r = {:.4}", s.mass, s.omega, s.number, s.r99, s.compactness);
    assert!((s.mass - 0.633).abs() < 1e-3, "M_max = {}", s.mass);
    assert!((sigma - 0.27).abs() < 0.01, "σ at M_max = {sigma}");
    // the critical star's frequency, boson number and r99 as tabulated in arXiv:2404.07257 (Table 2): 0.853, 0.653, 7.86
    assert!((s.omega - 0.853).abs() < 1e-3 && (s.number - 0.653).abs() < 1e-3 && (s.r99 - 7.86).abs() < 0.02, "ω = {}, N = {}, r99 = {}", s.omega, s.number, s.r99);
    // on the sequence's two sides the mass is lower
    assert!(mass(0.5 * a_max) < s.mass && mass(1.5 * a_max) < s.mass);
}

/// The 3D initial data (isotropic profile, interpolation, Lorentz boost) satisfy the Hamiltonian and momentum
/// constraints up to the grid's fourth-order truncation error: a mini star at rest and boosted to v = 0.3, at two
/// resolutions.
#[test]
fn initial_data_constraints_converge() {
    let st = Arc::new(BosonStar::solve(Potential::Mini, 0.05, SolveOptions::default()).unwrap());
    for v in [0.0, 0.3] {
        let mut res = Vec::new();
        for n in [49usize, 73] {
            let h = 24.0 / (n - 1) as f64;
            let mut g = grid(n, h, Potential::Mini);
            let d = BosonStarData::new(vec![PlacedStar { star: st.clone(), position: [0.3, 0.0, 0.0], velocity: [v, 0.0, 0.0], phase: 0.2 }], Superposition::Plain).unwrap();
            d.fill_grid(&mut g, [0.0; 3]);
            let c = g.constraints_in_shell([0.0; 3], 0.0, 9.0);
            res.push((h, c.hamiltonian_rms, c.momentum_rms));
        }
        let order_h = (res[0].1 / res[1].1).ln() / (res[0].0 / res[1].0).ln();
        println!("boson-star data, v = {v}: H_rms {:.2e} → {:.2e} (order {order_h:.2}), M_rms {:.2e} → {:.2e}", res[0].1, res[1].1, res[0].2, res[1].2);
        assert!(order_h > 3.5, "Hamiltonian constraint converges at order {order_h}");
        if v > 0.0 {
            let order_m = (res[0].2 / res[1].2).ln() / (res[0].0 / res[1].0).ln();
            assert!(order_m > 3.5, "momentum constraint converges at order {order_m}");
        }
    }
}

/// Helfer et al.'s remedy (their eq. 45, Fig. 3): for an equal-mass head-on binary (v = 0.1 each, toward each other)
/// the Hamiltonian constraint inside a star, normalised by 16πρ_ctr, is far smaller with the adjusted superposition
/// than with the plain one (their maxima drop by over an order of magnitude): mini stars at d = 101 M and solitonic
/// stars at d = 22.3 M, as in their figure (M the binary's mass). Measured on a fine grid around star A (its own truncation error is
/// shown for comparison, the isolated boosted star).
#[test]
fn adjusted_superposition_reduces_hamiltonian() {
    let cases: [(Potential, f64, f64, f64, f64); 2] = [(Potential::Mini, 0.0124, 101.0, 0.5, 8.0), (Potential::Solitonic { sigma0: 0.2 }, 0.17, 22.3, 0.05, 2.0)];
    for (pot, a, d_over_m, h, r_in) in cases {
        let star = Arc::new(BosonStar::solve(pot, a, SolveOptions::default()).unwrap());
        // M of d/M is the binary's ADM mass, about twice the star's (Helfer et al.: d = 101 M for the mini stars of
        // r99 = 22.3 is d ≈ 80)
        let d = d_over_m * 2.0 * star.mass;
        let xa = [-0.5 * d, 0.0, 0.0];
        let place = |x: [f64; 3], v: f64| PlacedStar { star: star.clone(), position: x, velocity: [v, 0.0, 0.0], phase: 0.0 };
        let rho_c = {
            let [a0, _, al, _, psi, _] = star.isotropic(0.0);
            let (vv, _) = pot.eval(a0 * a0);
            let _ = psi;
            0.5 * (star.omega * star.omega * a0 * a0 / (al * al)) + 0.5 * vv
        };
        let n = 2 * (r_in / h).round() as usize + 9;
        let measure = |data: &BosonStarData| {
            let mut g = grid(n, h, pot);
            data.fill_grid(&mut g, xa);
            g.constraints_in_shell([0.0; 3], 0.0, r_in).hamiltonian_rms / (16.0 * PI * rho_c)
        };
        let single = measure(&BosonStarData::new(vec![place(xa, 0.1)], Superposition::Plain).unwrap());
        let plain = measure(&BosonStarData::new(vec![place(xa, 0.1), place([0.5 * d, 0.0, 0.0], -0.1)], Superposition::Plain).unwrap());
        let adjusted = measure(&BosonStarData::new(vec![place(xa, 0.1), place([0.5 * d, 0.0, 0.0], -0.1)], Superposition::Adjusted).unwrap());
        println!("{} binary, d = {d_over_m} M: |H|_rms/(16πρ_ctr) inside star A: plain {plain:.2e}, adjusted {adjusted:.2e} (ratio {:.1}); the isolated star {single:.2e}", pot.name(), plain / adjusted);
        assert!(plain > 10.0 * adjusted, "the adjusted superposition must reduce H by over 10× (plain {plain:.2e}, adjusted {adjusted:.2e})");
    }
}

/// The run file's `[initial_data] kind = "boson_star"`: parsed, checked, and run (two levels) with the `noether`
/// observer: the boson number on the boxes equals the equilibrium star's N to the grid's accuracy.
#[test]
fn boson_star_run_file() {
    let text = "format = 4\ndefaults = \"0.16\"\nsystem = \"complex_scalar\"\n[grid]\nspacing = 1.2\npoints = 25\nlevels = 2\n[complex_scalar]\npotential = \"mini\"\n[initial_data]\nkind = \"boson_star\"\n[[initial_data.star]]\ncentral_amplitude = 0.07\nvelocity = [0.05, 0.0, 0.0]\nposition = [0.0, 0.0, 0.0]\n[gauge]\neta = 2.0\n[evolution]\nt_end = 0.6\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"noether\"\nevery = 0.3\n";
    let rf = crate::run::runfile::parse(text).unwrap();
    match &rf.initial_data {
        crate::run::runfile::InitialDataSpec::Other { kind, table } => {
            assert_eq!(kind, "boson_star");
            let b = BosonStarSpec::from_table(table).unwrap();
            assert_eq!(b.potential, Potential::Mini);
            assert_eq!(b.stars.len(), 1);
            assert_eq!(b.stars[0].velocity, [0.05, 0.0, 0.0]);
        }
        other => panic!("{other:?}"),
    }
    for (bad, why) in [
        ("potential = \"mini\"", "potential = \"quartic\""),
        ("potential = \"mini\"", "potential = \"solitonic\""),
        ("potential = \"mini\"", "potential = \"mini\"\nsigma0 = 0.2"),
        ("central_amplitude = 0.07", "central_amplitude = -0.07"),
        ("velocity = [0.05, 0.0, 0.0]", "velocity = [0.95, 0.0, 0.0]"),
        ("potential = \"mini\"", "potential = \"mini\"\nsuperposition = \"adjusted\""),
    ] {
        assert!(crate::run::runfile::parse(&text.replace(bad, why)).is_err(), "{why} must be refused");
    }
    let out = std::env::temp_dir().join(format!("nr_boson_star_{}", std::process::id()));
    crate::run::runner::run(&rf, "bs", &out, &[], |_| {}).unwrap();
    let o = crate::run::output::RunOutput::read(&out.join("bs.h5")).unwrap();
    let rows = &o.series("noether").unwrap().rows;
    let star = BosonStar::solve(Potential::Mini, 0.07, SolveOptions::default()).unwrap();
    // a moving star's boson number is the rest frame's (a Lorentz scalar)
    println!("run file: N = {:.5} → {:.5} (equilibrium N = {:.5}), max |φ| = {:.5}", rows[0][1], rows.last().unwrap()[1], star.number, rows[0][2]);
    assert_eq!(rows.len(), 3);
    assert!(rel(rows[0][1], star.number) < 0.02, "N on the boxes {} vs the star's {}", rows[0][1], star.number);
    assert!(rel(rows.last().unwrap()[1], rows[0][1]) < 1e-3);
    let _ = std::fs::remove_dir_all(&out);
}

/// Evolve one star (two levels, `n` points, coarsest spacing `h0`) to `t_end`; returns (t, N, max |φ|, α at the centre).
fn evolve(pot: Potential, amp: f64, n: usize, h0: f64, t_end: f64, scale: f64, every: usize) -> Vec<[f64; 4]> {
    let text = format!("format = 4\ndefaults = \"0.16\"\nsystem = \"complex_scalar\"\n[grid]\nspacing = {h0}\npoints = {n}\nlevels = 2\n[complex_scalar]\npotential = \"{}\"\n[initial_data]\nkind = \"boson_star\"\n{}[[initial_data.star]]\ncentral_amplitude = {amp}\nposition = [0.0, 0.0, 0.0]\n[gauge]\neta = 2.0\n[evolution]\nt_end = {t_end}\n[evolution.damping]\nkappa1 = 0.02\n", pot.name(), match pot { Potential::Solitonic { sigma0 } => format!("sigma0 = {sigma0}\n"), Potential::SelfInteracting { lambda } => format!("lambda = {lambda}\n"), Potential::Mini => String::new() });
    let rf = crate::run::runfile::parse(&text).unwrap();
    let mut r = crate::run::runner::build(&rf).unwrap();
    if scale != 1.0 {
        // a perturbation: the field (and its momenta and gradients) scaled, as Seidel & Suen perturb the mass
        for node in r.levels.iter_mut().flatten() {
            let st = node.grid.raw().len() / node.grid.n().pow(3);
            for row in node.grid.raw_mut().chunks_mut(st) {
                for v in &mut row[crate::spacetime::z4c::Z4C_FIELDS..] {
                    *v *= scale;
                }
            }
        }
    }
    let (p, dt) = (Z4cParams::default(), 0.25 * h0);
    let c = n / 2;
    let row = |r: &RefinedTree, t: f64| [t, noether_charge_tree(r), max_amplitude_tree(r), r.levels[1][0].grid.get(c, c, c, Z_ALPHA)];
    let mut out = vec![row(&r, 0.0)];
    let steps = (t_end / dt).round() as usize;
    for s in 1..=steps {
        r.step(dt, &p, 0.1);
        if s % every == 0 || s == steps {
            out.push(row(&r, s as f64 * dt));
            if out.last().unwrap()[3] < 0.1 {
                break;
            }
        }
    }
    out
}

/// A star on the stable branch (mini, A_ctr = 0.07 < 0.077 of the maximum mass) stays in equilibrium in 3D on two
/// levels: its central amplitude within 3 % and its boson number within 0.3 % over t = 12 (about 20 M), the central
/// lapse within 0.5 %.
#[test]
fn stable_star_stays_in_equilibrium() {
    let s = evolve(Potential::Mini, 0.07, 25, 1.2, 12.0, 1.0, 10);
    let (n0, a0, al0) = (s[0][1], s[0][2], s[0][3]);
    let da = s.iter().map(|r| rel(r[2], a0)).fold(0.0f64, f64::max);
    let dn = s.iter().map(|r| rel(r[1], n0)).fold(0.0f64, f64::max);
    let dal = s.iter().map(|r| rel(r[3], al0)).fold(0.0f64, f64::max);
    println!("stable mini star A_ctr = 0.07, t = 12 (h = 0.6 on the star): max |ΔA/A| = {da:.2e}, max |ΔN/N| = {dn:.2e}, max |Δα_c/α_c| = {dal:.2e}");
    assert!(da < 0.03 && dn < 3e-3 && dal < 5e-3);
}

/// The stable star's drift falls with resolution (h = 0.6 and 0.45 on the star, same domain, to t = 12): the largest
/// change of the central amplitude and of the boson number. Long (about 3 minutes): run with `--ignored`.
#[test]
#[ignore]
fn stable_star_converges() {
    let mut res = Vec::new();
    for (n, h0) in [(25usize, 1.2), (33, 0.9)] {
        let s = evolve(Potential::Mini, 0.07, n, h0, 12.0, 1.0, 10);
        let da = s.iter().map(|r| rel(r[2], s[0][2])).fold(0.0f64, f64::max);
        let dn = s.iter().map(|r| rel(r[1], s[0][1])).fold(0.0f64, f64::max);
        println!("stable star, h = {}: max |ΔA/A| = {da:.2e}, max |ΔN/N| = {dn:.2e}", h0 / 2.0);
        res.push((da, dn));
    }
    let order = (res[0].0 / res[1].0).ln() / (4.0f64 / 3.0).ln();
    println!("central-amplitude drift falls at order {order:.2}");
    assert!(res[1].0 < res[0].0 / 1.7, "drift must fall with resolution");
}

/// A star on the unstable branch (mini, A_ctr = 0.12 > 0.077), its field raised by 1 %, collapses as in Seidel & Suen
/// 1990: the central amplitude grows and the central lapse falls below 0.1 (a black hole forms) within t = 40, while
/// the boson number stays put until the collapse.
#[test]
fn unstable_star_collapses() {
    let s = evolve(Potential::Mini, 0.12, 25, 1.2, 40.0, 1.01, 8);
    let last = s.last().unwrap();
    let a_peak = s.iter().map(|r| r[2]).fold(0.0f64, f64::max);
    println!("unstable mini star A_ctr = 0.12 (+1 %): α_c {:.3} → {:.3} at t = {:.1}, peak |φ| {:.3} (from {:.3}), N {:.4} at t = {:.1}", s[0][3], last[3], last[0], a_peak, s[0][2], s[s.len() / 2][1], s[s.len() / 2][0]);
    assert!(last[3] < 0.1, "the unstable star must collapse (α_c = {})", last[3]);
    assert!(a_peak > 1.3 * s[0][2]);
}

