//! The realization-matched second-order spectrum of scalar-induced gravitational waves (arXiv:2612.13329, SM Sec. II)
//! for the run files in verification/scalar-induced-gw/runs: L = 2π, k⋆ = 20, H₀ = 100, σ = 0.05, seed 1, to k⋆τ = 40π.
//! Ω/A_ζ² does not depend on A_ζ, so one run serves every amplitude.
//!
//!     cargo run --release -p numerical-relativity --example sigw_second_order -- 256 1 > second_order_n256.csv
use numerical_relativity::spacetime::cosmology::{
    gw,
    random_field::{zeta_field, zeta_modes, Lognormal},
    second_order::SecondOrder,
    CosmoGauge,
};
use std::f64::consts::PI;

fn main() {
    let arg = |i: usize, d: u64| std::env::args().nth(i).map_or(d, |s| s.parse().expect("usage: sigw_second_order [N] [seed]"));
    let (n, seed) = (arg(1, 256) as usize, arg(2, 1));
    let (length, k_star, amplitude) = (2.0 * PI, 20.0, 1e-3);
    let gauge = CosmoGauge { h0: 5.0 * k_star, mu_l: 4.0 };
    let spectrum = Lognormal { amplitude, width: 0.05, k_star };
    let (zeta, _, _) = zeta_field(&zeta_modes(&spectrum, n, length, seed), n, length);
    let mut so = SecondOrder::new(&zeta, n, length, gauge);
    println!("# second order, N = {n}, seed = {seed}; k, k/k_star, Omega/A^2, modes per epoch k_star*tau/pi");
    println!("epoch_pi,k,k_over_kstar,omega_over_a2,modes");
    for epoch in [10.0, 20.0, 30.0, 40.0] {
        so.evolve_to(epoch * PI / k_star, 0.25, 0.01);
        let s = so.spectrum();
        for b in &s {
            println!("{epoch},{},{},{:e},{}", b.k, b.k / k_star, b.omega / (amplitude * amplitude), b.modes);
        }
        eprintln!("k*tau = {epoch} pi done; E(3 k*)/A^2 = {:e}", gw::integrated(&s, 3.0 * k_star) / (amplitude * amplitude));
    }
}
