//! Boson and Proca stars in equilibrium against the printed digits of Helfer et al. 2021 (arXiv:2108.11995), Evstafyeva et al.
//! (arXiv:2212.08023) and Sanchis-Gual et al. 2017 (arXiv:1702.04532); used by `verification/ten-checks`, row 10.
use numerical_relativity::fields::proca::star::{ProcaStar, SolveOptions as ProcaOptions};
use numerical_relativity::initial_data::boson_star::{BosonStar, SolveOptions};
use numerical_relativity::fields::complex_scalar::Potential;

fn main() {
    println!("star,setting,input,M,omega,charge,r99,max_m_over_r");
    let soli = Potential::Solitonic { sigma0: 0.2 };
    let stars = [("mini", Potential::Mini, 0.0124), ("mini", Potential::Mini, 0.01235), ("mini", Potential::Mini, 0.01245), ("S-170", soli, 0.17), ("S-160", soli, 0.16), ("S-147", soli, 0.147), ("S-100", soli, 0.1)];
    for (name, pot, a) in stars {
        for (set, dr, r_max) in [("default", 1e-3, 400.0), ("half step", 5e-4, 400.0), ("double radius", 1e-3, 800.0)] {
            match BosonStar::solve(pot, a, SolveOptions { dr, r_max }) {
                Ok(s) => println!("{name},{set},{a},{:.7},{:.7},{:.7},{:.4},{:.5}", s.mass, s.omega, s.number, s.r99, s.compactness),
                Err(e) => println!("{name},{set},{a},error {e}"),
            }
        }
    }
    for (name, w) in [("PS1", 0.95), ("PS2", 0.90), ("PS3", 0.85)] {
        for (set, dr, r_max) in [("default", 1e-3, 400.0), ("half step", 5e-4, 400.0), ("double radius", 1e-3, 800.0)] {
            match ProcaStar::with_frequency(w, ProcaOptions { dr, r_max }) {
                Ok(s) => println!("{name},{set},{w},{:.7},{:.7},{:.7},{:.4},{:.5}", s.mass, s.omega, s.charge, s.r99, s.compactness),
                Err(e) => println!("{name},{set},{w},error {e}"),
            }
        }
    }
}
