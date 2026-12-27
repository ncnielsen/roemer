use super::star::*;
use super::*;
use crate::spacetime::z4c::{Z4cParams, Z_ALPHA};
use crate::spacetime::z4c_grid::Z4cBoundary;
use std::sync::Arc;

const SQRT_4PI: f64 = 3.5449077018110318;

fn grid(n: usize, h: f64) -> Z4cGrid {
    Z4cGrid::new_with_matter(n, h, Z4cBoundary::Sommerfeld, Arc::new(ProcaField::new(1.0, 1.0)))
}

fn rel(a: f64, b: f64) -> f64 {
    (a / b - 1.0).abs()
}

fn opts(dr: f64) -> SolveOptions {
    SolveOptions { dr, ..Default::default() }
}

/// The equilibrium solve against Sanchis-Gual et al. 2017 (arXiv:1702.04532) Table I, the five spherical Proca stars
/// of their evolutions: ω, M, Q and the central potential |Φ_c| (their 4πG = 1 scaling: √(4π) times ours). PS1–PS3
/// are found from their frequency on the branch from the Newtonian limit, PS4 and PS5 (on the spiral beyond the
/// smallest frequency) from their central potential. Mass within 0.001 (one unit of the last printed digit), charge
/// within 0.3 % (PS1's misses the last printed digit), |Φ_c| to 0.5 %; the solve is converged in its radial step.
#[test]
fn equilibrium_matches_published_models() {
    // (ω, M, Q, Φ_c scaled)
    let by_frequency = [(0.95, 0.849, 0.864, 0.0214), (0.90, 1.036, 1.063, 0.0779), (0.85, 1.039, 1.065, 0.2121)];
    for (i, (w, m, q, pc)) in by_frequency.into_iter().enumerate() {
        let s = ProcaStar::with_frequency(w, SolveOptions::default()).unwrap();
        let fine = ProcaStar::solve(s.phi_c, opts(5e-4)).unwrap();
        println!(
            "PS{}: ω = {:.5} ({w}), M = {:.5} ({m}), Q = {:.5} ({q}), √(4π)|Φ_c| = {:.5} ({pc}), r99 = {:.3}, max m/r = {:.4}; dr/2: ΔM = {:.1e}, Δω = {:.1e}",
            i + 1,
            s.omega,
            s.mass,
            s.charge,
            s.phi_c * SQRT_4PI,
            s.r99,
            s.compactness,
            (s.mass - fine.mass).abs(),
            (s.omega - fine.omega).abs()
        );
        assert!((s.omega - w).abs() < 1e-9);
        assert!((s.mass - m).abs() < 1e-3, "M = {} vs {m}", s.mass);
        assert!(rel(s.charge, q) < 3e-3, "Q = {} vs {q}", s.charge);
        assert!(rel(s.phi_c * SQRT_4PI, pc) < 5e-3, "Φ_c = {} vs {pc}", s.phi_c * SQRT_4PI);
        assert!((s.mass - fine.mass).abs() < 1e-6 && (s.omega - fine.omega).abs() < 1e-6, "not converged in dr");
    }
    let by_potential = [(2.2547, 0.85, 0.576, 0.504), (5.6473, 0.90, 0.496, 0.412)];
    for (i, (pc, w, m, q)) in by_potential.into_iter().enumerate() {
        let s = ProcaStar::solve(pc / SQRT_4PI, opts(5e-4)).unwrap();
        println!("PS{}: √(4π)|Φ_c| = {pc}: ω = {:.5} ({w}), M = {:.5} ({m}), Q = {:.5} ({q}), r99 = {:.3}, max m/r = {:.4}", i + 4, s.omega, s.mass, s.charge, s.r99, s.compactness);
        // the published frequencies are given to two digits
        assert!((s.omega - w).abs() < 1e-3, "ω = {} vs {w}", s.omega);
        assert!((s.mass - m).abs() < 1e-3, "M = {} vs {m}", s.mass);
        assert!((s.charge - q).abs() < 1e-3, "Q = {} vs {q}", s.charge);
    }
}

/// Central potentials at which the scan for the frequency meets a false bracket: until 0.15 the solver returned a wrong star there (frequency below 0.2),
/// without an error. The star must lie on the smooth curve through its neighbours and stay the same with half the step.
#[test]
fn no_false_star_above_the_smallest_frequency() {
    for (p, dr) in [(0.35, 1e-3), (0.45, 2e-3), (0.6, 1e-3), (0.9, 2e-3), (1.4, 1e-3), (8.2517081, 1e-3)] {
        let s = ProcaStar::solve(p, opts(dr)).unwrap();
        let fine = ProcaStar::solve(p, opts(0.5 * dr)).unwrap();
        let (a, b) = (ProcaStar::solve(0.99 * p, opts(dr)).unwrap(), ProcaStar::solve(1.01 * p, opts(dr)).unwrap());
        println!("Φ_c = {p}: ω = {:.6}, M = {:.6}, Q = {:.6}; dr/2: {:.1e}; neighbours' mean mass: {:.1e}", s.omega, s.mass, s.charge, rel(s.mass, fine.mass), rel(s.mass, 0.5 * (a.mass + b.mass)));
        assert!(s.omega > 0.81 && s.omega < 1.0);
        assert!(rel(s.mass, fine.mass) < 1e-6 && rel(s.omega, fine.omega) < 1e-6);
        assert!(rel(s.mass, 0.5 * (a.mass + b.mass)) < 1e-4);
    }
}

/// A frequency below the smallest of the branch is refused; 0.8 used to give a star of frequency 0.90.
#[test]
fn a_frequency_without_a_star_is_an_error() {
    let e = ProcaStar::with_frequency(0.8, opts(2e-3)).unwrap_err().to_string();
    println!("{e}");
    assert!(e.contains("0.8 ") && e.contains("0.814"), "{e}");
}

/// Golden-section search for the maximum of f on [lo, hi]; returns the argument.
fn golden(mut lo: f64, mut hi: f64, tol: f64, f: impl Fn(f64) -> f64) -> f64 {
    let g = 0.5 * (5f64.sqrt() - 1.0);
    let (mut x1, mut x2) = (hi - g * (hi - lo), lo + g * (hi - lo));
    let (mut f1, mut f2) = (f(x1), f(x2));
    while hi - lo > tol {
        if f1 > f2 {
            hi = x2;
            (x2, f2) = (x1, f1);
            x1 = hi - g * (hi - lo);
            f1 = f(x1);
        } else {
            lo = x1;
            (x1, f1) = (x2, f2);
            x2 = lo + g * (hi - lo);
            f2 = f(x2);
        }
    }
    0.5 * (lo + hi)
}

/// The spherical Proca-star sequence: the maximum mass M_max ≈ 1.058 M_Pl²/μ at ω ≈ 0.875 μ, with Q_max ≈ 1.088
/// (Brito et al. 2016, arXiv:1508.05395, abstract and Fig. 1), the smallest frequency ω_min ≈ 0.814 with M ≈ 0.82
/// (Sanchis-Gual et al. 2017, appendix A), and the Newtonian limit, where μQ/M → 1 (Brito et al.); along the branch
/// from it to the maximum the binding energy μQ − M is positive.
#[test]
fn sequence_maximum_mass_and_minimum_frequency() {
    let o = opts(2e-3);
    let pm = golden(0.02, 0.06, 1e-4, |p| ProcaStar::solve(p, o).unwrap().mass);
    let s = ProcaStar::solve(pm, SolveOptions::default()).unwrap();
    let pq = golden(0.02, 0.06, 1e-4, |p| ProcaStar::solve(p, o).unwrap().charge);
    let sq = ProcaStar::solve(pq, SolveOptions::default()).unwrap();
    println!("M_max = {:.5} at ω = {:.5} (√(4π)Φ_c = {:.4}), Q there = {:.5}; Q_max = {:.5} at ω = {:.5}; r99 = {:.3}, max m/r = {:.4}", s.mass, s.omega, pm * SQRT_4PI, s.charge, sq.charge, sq.omega, s.r99, s.compactness);
    assert!((s.mass - 1.058).abs() < 1e-3, "M_max = {}", s.mass);
    assert!((s.omega - 0.875).abs() < 2e-3, "ω at M_max = {}", s.omega);
    assert!((sq.charge - 1.088).abs() < 1e-3, "Q_max = {}", sq.charge);
    assert!((sq.omega - 0.875).abs() < 2e-3, "ω at Q_max = {}", sq.omega);
    // ω(Φ_c) is flat at its minimum: a scan in √(4π)Φ_c from 0.4 to 1.2, then golden section around the smallest
    let om = |p: f64| ProcaStar::solve(p, SolveOptions::default()).unwrap().omega;
    let scan: Vec<(f64, f64)> = (0..=16).map(|i| (0.4 + 0.05 * i as f64) / SQRT_4PI).map(|p| (p, om(p))).collect();
    let i0 = (1..scan.len() - 1).min_by(|&a, &b| scan[a].1.total_cmp(&scan[b].1)).unwrap();
    let pw = golden(scan[i0 - 1].0, scan[i0 + 1].0, 1e-5, |p| -om(p));
    let sw = ProcaStar::solve(pw, SolveOptions::default()).unwrap();
    println!("ω_min = {:.5} at √(4π)Φ_c = {:.4}, M = {:.4}, Q = {:.4}", sw.omega, pw * SQRT_4PI, sw.mass, sw.charge);
    assert!((sw.omega - 0.814).abs() < 1e-3, "ω_min = {}", sw.omega);
    assert!((sw.mass - 0.82).abs() < 0.01, "M at ω_min = {}", sw.mass);
    let weak = ProcaStar::solve(2e-4, o).unwrap();
    println!("Newtonian limit, Φ_c = 2e-4: ω = {:.5}, M = {:.5}, μQ/M = {:.6}", weak.omega, weak.mass, weak.charge / weak.mass);
    assert!(weak.charge / weak.mass - 1.0 < 2e-3 && weak.charge > weak.mass);
    for p in [1e-3, 5e-3, 0.02, pm] {
        let st = ProcaStar::solve(p, o).unwrap();
        assert!(st.charge > st.mass, "binding energy at Φ_c = {p}");
    }
}

/// A sample of the M(ω) curve of Brito et al.'s Fig. 1 (the branch from the Newtonian limit to the maximum), against
/// a smooth fit through Sanchis-Gual et al.'s PS1, PS2 and M_max: monotonic in ω, and Brito et al.'s virial relation
/// ∫ r² σ [μ² (g² − f²(4N − 1)/(σ² N²)) − (ωg − f′)²/σ²] dr = 0 holds to the solve's accuracy.
#[test]
fn curve_is_monotonic_and_virial_holds() {
    let mut prev = (1.0, 0.0);
    for p in [2e-3, 5e-3, 1e-2, 2e-2, 3e-2] {
        let s = ProcaStar::solve(p, SolveOptions::default()).unwrap();
        // the virial integral (physical fields; f, g of the table are in the σ(∞) = 1 gauge)
        let (mut vir, mut scale) = (0.0, 0.0);
        for (k, row) in s.areal.iter().enumerate().skip(1) {
            let r = k as f64 * s.dr;
            let [m, sg, f, g, fp, _, _] = *row;
            let n = 1.0 - 2.0 * m / r;
            let a = g * g - f * f * (4.0 * n - 1.0) / (sg * sg * n * n);
            let b = (s.omega * g - fp) * (s.omega * g - fp) / (sg * sg);
            vir += r * r * sg * (a - b) * s.dr;
            scale += r * r * sg * (a.abs() + b) * s.dr;
        }
        println!("Φ_c = {p}: ω = {:.5}, M = {:.5}, Q = {:.5}, virial {:.1e} (relative)", s.omega, s.mass, s.charge, vir / scale);
        assert!((vir / scale).abs() < 1e-4, "virial relation violated: {}", vir / scale);
        assert!(s.omega < prev.0 && s.mass > prev.1, "M(ω) must rise as ω falls on this branch");
        prev = (s.omega, s.mass);
    }
}

/// The 3D initial data (isotropic profile, interpolation, Lorentz boost, the 3+1 split of the potential) satisfy the
/// Hamiltonian, momentum and Gauss constraints up to the grid's fourth-order truncation error: a star at rest and
/// boosted to v = 0.3, at two resolutions.
#[test]
fn initial_data_constraints_converge() {
    let st = Arc::new(ProcaStar::solve(0.02, SolveOptions::default()).unwrap());
    for v in [0.0, 0.3] {
        let mut res = Vec::new();
        for n in [49usize, 73] {
            let h = 24.0 / (n - 1) as f64;
            let mut g = grid(n, h);
            let d = ProcaStarData::new(vec![PlacedStar { star: st.clone(), position: [0.3, 0.0, 0.0], velocity: [v, 0.0, 0.0], phase: 0.2 }]).unwrap();
            d.fill_grid(&mut g, [0.0; 3]);
            let c = g.constraints_in_shell([0.0; 3], 0.0, 9.0);
            let gc = gauss_constraint_rms(&g, 1.0, 9.0);
            res.push((h, c.hamiltonian_rms, c.momentum_rms, gc[0].hypot(gc[1])));
        }
        let ord = |a: f64, b: f64| (a / b).ln() / (res[0].0 / res[1].0).ln();
        let (oh, om, og) = (ord(res[0].1, res[1].1), ord(res[0].2, res[1].2), ord(res[0].3, res[1].3));
        println!(
            "Proca-star data, v = {v}: H_rms {:.2e} → {:.2e} (order {oh:.2}), M_rms {:.2e} → {:.2e} (order {om:.2}), Gauss {:.2e} → {:.2e} (order {og:.2})",
            res[0].1, res[1].1, res[0].2, res[1].2, res[0].3, res[1].3
        );
        assert!(oh > 3.5, "Hamiltonian constraint converges at order {oh}");
        // at rest the momentum density vanishes identically (b = 0, Φ_R a_R + Φ_I a_I = 0): M_i is round-off
        if v > 0.0 {
            assert!(om > 3.5, "momentum constraint converges at order {om}");
        } else {
            assert!(res[1].2 < 1e-15);
        }
        assert!(og > 3.5, "Gauss constraint converges at order {og}");
    }
}

/// The field equations (the right-hand side of the 22 fields) against the exact time dependence of a star at rest,
/// A ∝ e^{−iωt}: ∂_t X_R = ω X_I and ∂_t X_I = −ω X_R for every field X (Φ, a_i, E^i, b^i; Z stays zero), the
/// difference falling at fourth order with the spacing. Checks every term of the equations that a static, curved
/// background exercises (lapse gradients, the curvature of the metric, K = 0, the curl and the divergence terms).
#[test]
fn right_hand_side_rotates_the_star() {
    let st = Arc::new(ProcaStar::solve(0.03, SolveOptions::default()).unwrap());
    let w = st.omega;
    let mut res = Vec::new();
    for n in [41usize, 61] {
        let h = 16.0 / (n - 1) as f64;
        let mut g = grid(n, h);
        ProcaStarData::new(vec![PlacedStar { star: st.clone(), position: [0.0; 3], velocity: [0.0; 3], phase: 0.4 }]).unwrap().fill_grid(&mut g, [0.0; 3]);
        let rhs = g.rhs(&Z4cParams::default(), 0.0);
        let stride = g.raw().len() / n.pow(3);
        let (mut err, mut scale) = (0.0f64, 0.0f64);
        for ix in 4..n - 4 {
            for iy in 4..n - 4 {
                for iz in 4..n - 4 {
                    let x = g.point(ix, iy, iz);
                    if (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt() > 6.0 {
                        continue;
                    }
                    let b = g.index(ix, iy, iz);
                    let f = &g.raw()[b + Z4C_FIELDS..b + stride];
                    let d = &rhs[b + Z4C_FIELDS..b + stride];
                    let pairs = [(P_PHI, P_PHI + 1, 1)].into_iter().chain([(P_A, P_A + 3, 3), (P_E, P_E + 3, 3), (P_B, P_B + 3, 3)]);
                    for (re, im, len) in pairs {
                        for i in 0..len {
                            err = err.max((d[re + i] - w * f[im + i]).abs()).max((d[im + i] + w * f[re + i]).abs());
                            scale = scale.max((w * f[im + i]).abs());
                        }
                    }
                    err = err.max(d[P_Z].abs()).max(d[P_Z + 1].abs());
                }
            }
        }
        res.push((h, err, scale));
    }
    let order = (res[0].1 / res[1].1).ln() / (res[0].0 / res[1].0).ln();
    println!("∂_t X − (rotation by ω): {:.2e} → {:.2e} (scale {:.2e}), order {order:.2}", res[0].1, res[1].1, res[0].2);
    assert!(order > 3.5, "the right-hand side's error falls at order {order}");
    assert!(res[1].1 < 1e-3 * res[1].2);
}

/// The run file's `[initial_data] kind = "proca_star"`: parsed, checked, and run (two levels) with the `noether`
/// observer: the charge on the boxes equals the equilibrium star's Q to the grid's accuracy, also for a moving star
/// (Q is a Lorentz scalar).
#[test]
fn proca_star_run_file() {
    let text = "format = 4\ndefaults = \"0.16\"\nsystem = \"proca\"\n[grid]\nspacing = 1.6\npoints = 25\nlevels = 2\n[initial_data]\nkind = \"proca_star\"\ndr = 0.002\n[[initial_data.star]]\ncentral_potential = 0.02\nvelocity = [0.05, 0.0, 0.0]\nposition = [0.0, 0.0, 0.0]\n[gauge]\neta = 2.0\n[evolution]\nt_end = 0.8\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"noether\"\nevery = 0.4\n";
    let rf = crate::run::runfile::parse(text).unwrap();
    match &rf.initial_data {
        crate::run::runfile::InitialDataSpec::Other { kind, table } => {
            assert_eq!(kind, "proca_star");
            let p = ProcaStarSpec::from_table(table).unwrap();
            assert_eq!(p.stars.len(), 1);
            assert_eq!(p.stars[0].choice, StarChoice::CentralPotential(0.02));
            assert_eq!(p.kappa, 1.0);
        }
        other => panic!("{other:?}"),
    }
    for (bad, why) in [
        ("central_potential = 0.02", "central_potential = -0.02"),
        ("central_potential = 0.02", "central_potential = 0.02\nfrequency = 0.9"),
        ("central_potential = 0.02", "frequency = 1.2"),
        ("central_potential = 0.02", "phase = 0.0"),
        ("velocity = [0.05, 0.0, 0.0]", "velocity = [0.95, 0.0, 0.0]"),
        ("dr = 0.002", "dr = 0.002\nkappa = -1.0"),
        ("dr = 0.002", "dr = 0.002\npotential = \"mini\""),
    ] {
        assert!(crate::run::runfile::parse(&text.replace(bad, why)).is_err(), "{why} must be refused");
    }
    assert!(crate::run::runfile::parse(&text.replace("central_potential = 0.02", "frequency = 0.9")).is_ok());
    let out = std::env::temp_dir().join(format!("nr_proca_star_{}", std::process::id()));
    crate::run::runner::run(&rf, "ps", &out, &[], |_| {}).unwrap();
    let o = crate::run::output::RunOutput::read(&out.join("ps.h5")).unwrap();
    let rows = &o.series("noether").unwrap().rows;
    let star = ProcaStar::solve(0.02, opts(2e-3)).unwrap();
    println!("run file: Q = {:.5} → {:.5} (equilibrium Q = {:.5}), max |Φ| = {:.5} (Φ_c = 0.02)", rows[0][1], rows.last().unwrap()[1], star.charge, rows[0][2]);
    assert_eq!(rows.len(), 3);
    assert!(rel(rows[0][1], star.charge) < 0.02, "Q on the boxes {} vs the star's {}", rows[0][1], star.charge);
    assert!(rel(rows.last().unwrap()[1], rows[0][1]) < 2e-3);
    let _ = std::fs::remove_dir_all(&out);
}

/// Evolve one star (two levels, `n` points, coarsest spacing `h0`) to `t_end`; returns (t, Q, max |Φ|, α at the
/// centre, Gauss constraint rms on the fine level).
fn evolve(phi_c: f64, n: usize, h0: f64, t_end: f64, every: usize) -> Vec<[f64; 5]> {
    let text = format!("format = 4\ndefaults = \"0.16\"\nsystem = \"proca\"\n[grid]\nspacing = {h0}\npoints = {n}\nlevels = 2\n[initial_data]\nkind = \"proca_star\"\ndr = 0.002\n[[initial_data.star]]\ncentral_potential = {phi_c}\nposition = [0.0, 0.0, 0.0]\n[gauge]\neta = 2.0\n[evolution]\nt_end = {t_end}\n[evolution.damping]\nkappa1 = 0.02\n");
    let rf = crate::run::runfile::parse(&text).unwrap();
    let mut r = crate::run::runner::build(&rf).unwrap();
    let (p, dt) = (Z4cParams::default(), 0.25 * h0);
    let c = n / 2;
    let row = |r: &RefinedTree, t: f64| {
        let gc = gauss_constraint_rms(&r.levels[1][0].grid, 1.0, 0.5 * h0 * (n - 1) as f64 / 2.0 - 2.0 * h0);
        [t, noether_charge_tree(r), max_abs_phi_tree(r), r.levels[1][0].grid.get(c, c, c, Z_ALPHA), gc[0].hypot(gc[1])]
    };
    let mut out = vec![row(&r, 0.0)];
    let steps = (t_end / dt).round() as usize;
    for s in 1..=steps {
        r.step(dt, &p, 0.1);
        if s % every == 0 || s == steps {
            out.push(row(&r, s as f64 * dt));
        }
    }
    out
}

/// A star on the stable branch (Φ_c = 0.02, ω = 0.904, M = 1.027 below M_max) stays in equilibrium in 3D on two levels,
/// the Proca field coupled to Z4c with its damped Gauss constraint: over t = 16 (more than two oscillation periods
/// 2π/ω of the field) its charge within 0.5 %, its central potential within 3 %, its central lapse within 1 %, and the
/// Gauss constraint stays at its initial (truncation-error) size.
#[test]
fn stable_star_stays_in_equilibrium() {
    let s = evolve(0.02, 33, 1.6, 16.0, 10);
    let (q0, p0, al0, g0) = (s[0][1], s[0][2], s[0][3], s[0][4]);
    let dq = s.iter().map(|r| rel(r[1], q0)).fold(0.0f64, f64::max);
    let dp = s.iter().map(|r| rel(r[2], p0)).fold(0.0f64, f64::max);
    let dal = s.iter().map(|r| rel(r[3], al0)).fold(0.0f64, f64::max);
    let gmax = s.iter().map(|r| r[4]).fold(0.0f64, f64::max);
    println!("stable Proca star Φ_c = 0.02, t = 16 (h = 0.8 on the star): max |ΔQ/Q| = {dq:.2e}, max |Δ|Φ_c|/|Φ_c|| = {dp:.2e}, max |Δα_c/α_c| = {dal:.2e}, Gauss rms {g0:.2e} → max {gmax:.2e}");
    assert!(dq < 5e-3 && dp < 0.03 && dal < 0.01, "drift too large");
    assert!(gmax < 5.0 * g0.max(1e-12), "the Gauss constraint grows");
}

/// The stable star's drift falls with resolution (h = 0.8 and 0.58 on the star, same domain, to t = 16): the largest
/// change of the central potential (0.29 % → 0.085 %, order 3.9) and of the charge. Long (about 20 minutes on two
/// threads): run with `--ignored`.
#[test]
#[ignore]
fn stable_star_converges() {
    let mut res = Vec::new();
    for (n, h0) in [(33usize, 1.6), (45, 25.6 / 22.0)] {
        let s = evolve(0.02, n, h0, 16.0, 10);
        let dp = s.iter().map(|r| rel(r[2], s[0][2])).fold(0.0f64, f64::max);
        let dq = s.iter().map(|r| rel(r[1], s[0][1])).fold(0.0f64, f64::max);
        println!("stable Proca star, h = {}: max |Δ|Φ_c|/|Φ_c|| = {dp:.2e}, max |ΔQ/Q| = {dq:.2e}", h0 / 2.0);
        res.push((dp, dq));
    }
    let order = (res[0].0 / res[1].0).ln() / (1.6f64 * 22.0 / 25.6).ln();
    println!("central-potential drift falls at order {order:.2}");
    assert!(res[1].0 < res[0].0 / 1.7 && res[1].1 < res[0].1, "drift must fall with resolution");
}
