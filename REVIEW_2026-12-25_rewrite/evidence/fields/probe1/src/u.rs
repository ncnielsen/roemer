use numerical_relativity::fields::{complex_scalar::*, maxwell::em_constraints, proca::star as ps};
use numerical_relativity::initial_data::boson_star as bs;
use numerical_relativity::run::{runfile::parse, runner::run};
use numerical_relativity::spacetime::matter::Maxwell;
use numerical_relativity::spacetime::z4c::Z4C_FIELDS;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::time::Instant;
pub fn main() {
    println!("Komar mass from the solver's own radial profile, 4 pi int e^Phi X r^2 (2 omega^2 A^2 e^(-2 Phi) - V) dr, against M");
    for (pot, a) in [(Potential::Mini, 0.07), (Potential::Mini, 0.4331), (Potential::Solitonic { sigma0: 0.2 }, 0.17), (Potential::Solitonic { sigma0: 0.12 }, 0.144), (Potential::SelfInteracting { lambda: 600.0 }, 0.1), (Potential::SelfInteracting { lambda: 2500.0 }, 0.03), (Potential::Solitonic { sigma0: 0.1 }, 0.1), (Potential::Solitonic { sigma0: 0.08 }, 0.07)] {
        let t = Instant::now();
        let s = bs::BosonStar::solve(pot, a, Default::default()).unwrap();
        let t1 = t.elapsed().as_secs_f64(); let t = Instant::now();
        let n = (s.areal.len() - 1) / 2 * 2;
        let f = |k: usize| { if k == 0 { return 0.0; } let (r, p) = (k as f64 * s.dr, &s.areal[k]); let x = 1.0 / (1.0 - 2.0 * p[0] / r).sqrt(); p[1].exp() * x * r * r * (2.0 * (s.omega * p[2]).powi(2) * (-2.0 * p[1]).exp() - pot.eval(p[2] * p[2]).0) };
        let mut q = f(0) + f(n); for k in 1..n { q += f(k) * if k % 2 == 1 { 4.0 } else { 2.0 }; }
        println!("  {pot:?} A {a}: M {:.6}, Komar/ADM - 1 = {:.1e}; integral {:.1e} of the solver's time", s.mass, 4.0 * std::f64::consts::PI * q * s.dr / 3.0 / s.mass - 1.0, t.elapsed().as_secs_f64() / t1);
    }
    println!("values that are no numbers, through a whole run (t = 0.6)");
    let dir = std::path::PathBuf::from(std::env::args().nth(2).unwrap());
    for (i, (id, st)) in [("potential = \"mini\"", "velocity = [nan, 0.0, 0.0]"), ("potential = \"mini\"", "phase = nan"), ("potential = \"mini\"", "position = [inf, 0.0, 0.0]"), ("potential = \"solitonic\"\nsigma0 = nan", "")].iter().enumerate() {
        let t = format!("format = 3\n[grid]\nspacing = 1.2\npoints = 25\nlevels = 2\n[initial_data]\nkind = \"boson_star\"\n{id}\n[[initial_data.star]]\ncentral_amplitude = 0.07\n{st}\n[evolution]\nt_end = 0.6\n[[observe]]\nkind = \"noether\"\nevery = 0.3\n");
        let r = parse(&t).map_err(|e| e.to_string()).and_then(|rf| std::panic::catch_unwind(|| run(&rf, &format!("n{i}"), &dir, &[], |_| {}).map_err(|e| e.to_string())).unwrap_or(Err("PANIC".into())));
        println!("  {} {st}: {r:?}", id.replace('\n', " "));
    }
    let mut g = Z4cGrid::new_with_matter(16, 0.5, Z4cBoundary::Periodic, std::sync::Arc::new(Maxwell));
    g.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
    for c in g.raw_mut().chunks_mut(Z4C_FIELDS + 6) { c[Z4C_FIELDS + 5] = 1e-6; }
    println!("purely magnetic field without divergence: relative_to(1) = {}", em_constraints(&g, [0.0; 3], 1e9).relative_to(1.0));
    let t = Instant::now(); ps::ProcaStar::solve(0.05, Default::default()).unwrap(); let a = t.elapsed().as_secs_f64();
    let t = Instant::now(); let s = ps::ProcaStar::with_frequency(0.9, Default::default()).unwrap(); println!("a Proca star by frequency costs {:.0} times one by its central potential (omega {:.6})", t.elapsed().as_secs_f64() / a, s.omega);
}
