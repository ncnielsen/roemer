//! Martí & Müller's Problem 1 (ρ, p = 10, 13.33 | 1, 10⁻⁶ at rest, Γ = 5/3) on a grid of N zones to t = 0.4, set up as the test
//! `hydro::fluid::tests::shock_tube_is_conservative_and_bounded` (MC limiter, HLLE, Δt = 0.25 Δx): prints the profile x, ρ, v, p for
//! verification/soft-checks/tools/judge.py (check 4).
//!
//!     cargo run --release -p roemer-core --example shock_tube_shell -- [N, default 400 [RHO_L P_L RHO_R P_R]]
use roemer_core::hydro::eos::GammaLaw;
use roemer_core::hydro::fluid::{Fluid1d, Prim};

fn main() {
    let n: usize = std::env::args().nth(1).map_or(400, |a| a.parse().expect("the number of zones"));
    let own: Vec<f64> = std::env::args().skip(2).map(|a| a.parse().expect("a density or a pressure")).collect();
    let s = if own.is_empty() { vec![10.0, 13.33, 1.0, 1e-6] } else { own };
    let dx = 1.0 / n as f64;
    let prims = (0..n).map(|i| if (i as f64 + 0.5) * dx < 0.5 { Prim { rho: s[0], v: 0.0, p: s[1] } } else { Prim { rho: s[2], v: 0.0, p: s[3] } }).collect();
    let mut f = Fluid1d::new(GammaLaw { gamma: 5.0 / 3.0 }, dx, false, prims);
    let dt = 0.25 * dx;
    let steps = (0.4 / dt).round() as usize;
    for _ in 0..steps {
        f.step(dt).expect("a step of the shock tube");
    }
    println!("# left {} {}, right {} {}, {n} zones, t = {}", s[0], s[1], s[2], s[3], steps as f64 * dt);
    println!("x,rho,v,p");
    for (i, q) in f.q.iter().enumerate() {
        println!("{},{:e},{:e},{:e}", (i as f64 + 0.5) * dx, q.rho, q.v, q.p);
    }
}
