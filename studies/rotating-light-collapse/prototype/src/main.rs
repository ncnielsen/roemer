//! cargo run --release -- flat N H0 LEVELS                 a very weak pulse through nested boxes against the exact solution
//! cargo run --release -- data N H KAPPA SIGMA A...        constraint-solved data: mass and J/M² against the strength A
//! cargo run --release -- published N H ETA...             the dipole data of Baumgarte, Gundlach & Hilditch 2019 (σ = 1)
//! cargo run --release -- evolve A KAPPA SIGMA N_SOLVE H_SOLVE N0 H0 N LEVELS T_END     slow: processor only
mod evolve;
mod packet;
mod trapped;
use numerical_relativity::{initial_data::einstein_maxwell::solve_with_momentum, initial_data::poisson::PoissonMethod, mesh::refinement::Refined, spacetime::z4c::*, spacetime::z4c_grid::*};
use packet::Packet;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let v: Vec<f64> = a.iter().skip(1).map(|s| s.parse().expect("a number")).collect();
    match a.first().map(String::as_str) {
        Some("flat") => flat(v[0] as usize, v[1], v[2] as usize),
        Some("data") => for &amplitude in &v[4..] {
            let p = Packet { amplitude, omega: 1.0, sigma: v[3], r0: 4.0 * v[3], kappa: v[2] };
            let (u, j) = p.energy_and_spin();
            let d = solve_with_momentum(v[0] as usize, v[1], |x| p.fields(0.0, x), 1e-9, 200, PoissonMethod::Multigrid);
            println!("κ {} σ {} A {amplitude}: U {u:.4} M {:.4} J {j:.4} J/M² {:.3} M/U {:.3} ψ_max {:.3} iterations {}", v[2], v[3], d.adm_mass, j / d.adm_mass.powi(2), d.adm_mass / u, d.psi.iter().cloned().fold(0.0, f64::max), d.iterations);
        },
        Some("published") => for &eta in &v[2..] {
            // conformal field Ē^φ = −8η exp(−r²), B = 0, at a moment of time symmetry; published threshold η* = 0.912895
            let field = |x: [f64; 3]| { let f = -8.0 * eta * (-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2])).exp(); ([-x[1] * f, x[0] * f, 0.0], [0.0; 3]) };
            let d = solve_with_momentum(v[0] as usize, v[1], field, 1e-10, 400, PoissonMethod::Multigrid);
            println!("η {eta}: M {:.5} ψ_max {:.4} iterations {}", d.adm_mass, d.psi.iter().cloned().fold(0.0, f64::max), d.iterations);
        },
        Some("evolve") => evolve::run(&v),
        _ => eprintln!("see the first lines of src/main.rs"),
    }
}

/// Errors of E and B against the exact solution on every level, and energy and spin on the coarsest.
fn flat(n: usize, h0: f64, levels: usize) {
    let p = Packet { amplitude: 1e-3, omega: 1.0, sigma: 2.0, r0: 8.0, kappa: 1.0 };
    let mut r = Refined::new((0..levels).map(|l| Z4cGrid::new_with_maxwell(n, h0 / (1 << l) as f64, Z4cBoundary::Sommerfeld)).collect());
    r.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
    for g in r.levels.iter_mut() { g.fill_em(|x| p.fields(0.0, x)); }
    let params = Z4cParams::default().with_damping(0.02, 0.0).with_shift(numerical_relativity::spacetime::z4c::Shift::gamma_driver(2.0));
    let (u, j) = p.energy_and_spin();
    let dt = 0.25 * h0;
    let (steps, every) = ((14.0 / dt).round() as usize, (2.0 / dt).round() as usize);
    for s in 0..=steps {
        if s % every == 0 {
            let t = s as f64 * dt;
            let mut line = format!("t {t:5.2}:");
            for (l, g) in r.levels.iter().enumerate() {
                let (st, h) = (g.raw().len() / n.pow(3), g.h());
                let c = |i: usize| (i as f64 - 0.5 * (n as f64 - 1.0)) * h;
                let (mut err, mut all, mut uu, mut jj) = (0.0, 0.0, 0.0, 0.0);
                for i in 0..n { for k in 0..n { for m in 0..n {
                    let q = &g.raw()[((i * n + k) * n + m) * st + Z_E..][..6];
                    let x = [c(i), c(k), c(m)];
                    let (rho, mom) = packet::density([q[0], q[1], q[2]], [q[3], q[4], q[5]]);
                    uu += rho; jj += x[0] * mom[1] - x[1] * mom[0];
                    if [i, k, m].iter().all(|z| (6..n - 6).contains(z)) {
                        let (e, b) = p.fields(t, x);
                        for z in 0..3 { err += (q[z] - e[z]).powi(2) + (q[z + 3] - b[z]).powi(2); all += e[z] * e[z] + b[z] * b[z]; }
                    }
                } } }
                line += &format!("  level {l} error {:.1e}", (err / all).sqrt());
                if l == 0 { line += &format!(" U {:.4} J {:.4}", uu * h.powi(3) / u, jj * h.powi(3) / j); }
            }
            println!("{line}");
        }
        if s < steps { r.step(dt, &params, 0.1); }
    }
}
