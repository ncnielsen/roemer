//! All solitonic boson stars of one central amplitude, with the number of their light rings; used by `verification/blind-stars-0.16`.
//! Usage: blind_thin_wall SIGMA0 A_CTR DR
use numerical_relativity::fields::complex_scalar::Potential;
use numerical_relativity::initial_data::boson_star::{BosonStar, SolveOptions};

/// Circular light orbits: extrema of e^(2Φ)/r², that is r Φ′ = 1.
fn light_rings(s: &BosonStar) -> usize {
    let g = |k: usize| k as f64 * 0.5 * (s.areal[k + 1][1] - s.areal[k - 1][1]) - 1.0;
    (1..s.areal.len() - 2).filter(|&k| (g(k) < 0.0) != (g(k + 1) < 0.0)).count()
}

fn main() {
    let v: Vec<f64> = std::env::args().skip(1).map(|a| a.parse().expect("a number")).collect();
    let [sigma0, a, dr] = v[..] else { panic!("usage: blind_thin_wall SIGMA0 A_CTR DR") };
    let stars = BosonStar::solve_all(Potential::Solitonic { sigma0 }, a, SolveOptions { dr, ..Default::default() }).unwrap_or_else(|e| {
        eprintln!("{e}");
        std::process::exit(1)
    });
    println!("star,omega,M,N,r99,C,light_rings");
    for (i, s) in stars.iter().enumerate() {
        println!("{},{:.12},{:.12},{:.12},{:.12},{:.12},{}", i + 1, s.omega, s.mass, s.number, s.r99, s.mass / s.r99, light_rings(s));
    }
}
