// Are the stars solutions? Komar mass (volume integral of alpha (rho + S)) against the ADM mass: equal for a static solution only.
use numerical_relativity::fields::complex_scalar::*;
use numerical_relativity::fields::proca::{star as ps, ProcaField};
use numerical_relativity::initial_data::boson_star as bs;
use numerical_relativity::spacetime::matter::*;
use std::sync::Arc;
use std::time::Instant;
fn komar(m: &dyn Matter, at: &dyn Fn(f64) -> ([f64; 6], f64, Vec<f64>), rm: f64) -> f64 {
    let n = 12000; let h = rm / n as f64;
    let f = |k: usize| { if k == 0 { return 0.0; } let r = k as f64 * h; let (g, a, u) = at(r); let mut p = MatterPoint::flat(&u); p.gamma = g; p.alpha = a; let t = m.stress_energy(&p); 4.0 * std::f64::consts::PI * r * r * a * (t.rho + t.s) * (g[0] * g[3] * g[5]).sqrt() };
    let mut s = f(0) + f(n); for k in 1..n { s += f(k) * if k % 2 == 1 { 4.0 } else { 2.0 }; } s * h / 3.0
}
fn boson(pot: Potential, a: f64) -> Result<[f64; 5], String> {
    let s = bs::BosonStar::solve(pot, a, Default::default()).map_err(|e| e.to_string())?;
    let (w, m, r99, rm, q) = (s.omega, s.mass, s.r99, (s.iso.len() - 4) as f64 * s.d_iso, s.areal[(s.r_match / s.dr).round() as usize][2] / a);
    let p = bs::PlacedStar { star: Arc::new(s), position: [0.0; 3], velocity: [0.0; 3], phase: 0.0 };
    let k = komar(&ComplexScalarField::new(pot), &|r| { let d = p.at([r, 0.0, 0.0]); (d.gamma, d.alpha, d.fields.to_vec()) }, rm.min(150.0));
    Ok([w, m, k / m - 1.0, q, r99])
}
fn proca(s: ps::ProcaStar) -> [f64; 4] {
    let (w, m, r99, rm) = (s.omega, s.mass, s.r99, (s.iso.len() - 4) as f64 * s.d_iso);
    let p = ps::PlacedStar { star: Arc::new(s), position: [0.0; 3], velocity: [0.0; 3], phase: 0.0 };
    let k = komar(&ProcaField::new(1.0, 1.0), &|r| { let d = p.at([r, 0.0, 0.0]); (d.gamma, d.alpha, d.fields.to_vec()) }, rm.min(150.0));
    [w, m, k / m - 1.0, r99]
}
fn show(l: &str, r: Result<[f64; 5], String>) { match r { Ok(v) => println!("  {l:<44} omega {:.5} M {:.6} Komar/ADM-1 {:9.1e} |phi|(match)/|phi|(0) {:8.1e} r99 {:.2}", v[0], v[1], v[2], v[3], v[4]), Err(e) => println!("  {l:<44} refused: {e}") } }
pub fn boson_main() {
    let t0 = Instant::now();
    let mut x = 12345u64;
    let mut u = move || { x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (x >> 33) as f64 / (1u64 << 31) as f64 };
    println!("documented as wrong or inexact");
    for (s, a) in [(0.1, 0.08), (0.1, 0.1), (0.1, 0.12), (0.08, 0.07), (0.08, 0.09)] { show(&format!("solitonic sigma0 {s} A {a}"), boson(Potential::Solitonic { sigma0: s }, a)); }
    for (l, a) in [(1300.0, 0.1), (2500.0, 0.03), (2500.0, 0.07)] { show(&format!("self-interacting lambda {l} A {a}"), boson(Potential::SelfInteracting { lambda: l }, a)); }
    println!("documented as right, drawn at random ({:.0} s)", t0.elapsed().as_secs_f64());
    let (mut n, mut worst) = (0, 0.0f64);
    while t0.elapsed().as_secs() < 100 && n < 40 {
        let (l, p, a) = match n % 4 {
            0 => { let s = 0.12 + 0.28 * u(); (format!("solitonic sigma0 {s:.3}"), Potential::Solitonic { sigma0: s }, s * (0.1 + 1.1 * u())) }
            1 => { let s = 0.05 + 0.07 * u(); (format!("solitonic sigma0 {s:.3}"), Potential::Solitonic { sigma0: s }, s * (0.1 + 0.65 * u())) }
            2 => { let s = 600.0 * u(); (format!("self-interacting lambda {s:.0}"), Potential::SelfInteracting { lambda: s }, 0.02 + 0.38 * u()) }
            _ => ("mini".into(), Potential::Mini, 0.02 + 0.5 * u()),
        };
        n += 1;
        let r = boson(p, a);
        match &r { Ok(v) => { worst = worst.max(v[2].abs()); if v[2].abs() > 1e-4 || v[3] > 1e-3 { show(&format!("{l} A {a:.4}"), r); } } Err(_) => show(&format!("{l} A {a:.4}"), r) }
    }
    println!("  {n} stars, largest |Komar/ADM - 1| {worst:.1e}; listed are those above 1e-4 or matched above 1e-3 of the centre ({:.0} s)", t0.elapsed().as_secs_f64());
}
pub fn proca_main() {
    let t0 = Instant::now();
    std::panic::set_hook(Box::new(|i| println!("    PANIC: {}", i.to_string().replace('\n', " "))));
    println!("amplitudes far outside: error or panic");
    for a in [3.0, 30.0, 300.0, 3000.0] { let r = std::panic::catch_unwind(|| boson(Potential::Mini, a)); if let Ok(r) = r { show(&format!("mini A {a}"), r); } else { println!("  mini A {a}: panicked"); } }
    for c in [100.0, 1000.0, 1e4] { match std::panic::catch_unwind(|| ps::ProcaStar::solve(c, Default::default()).map(proca).map_err(|e| e.to_string())) { Ok(r) => println!("  Proca Phi_c {c}: {r:?}"), Err(_) => println!("  Proca Phi_c {c}: panicked") } }
    println!("by frequency ({:.0} s): [omega, M, Komar/ADM-1, r99]", t0.elapsed().as_secs_f64());
    for w in [0.801, 0.81, 0.82] { println!("  asked {w}: {:?} ({:.0} s)", ps::ProcaStar::with_frequency(w, Default::default()).map(proca).map_err(|e| e.to_string()), t0.elapsed().as_secs_f64()); }
    println!("by central potential, 0.02 to 60, evenly in the logarithm; listed: omega below 0.8 or |Komar/ADM-1| above 1e-4");
    let (mut n, mut bad, mut worst) = (0, 0, 0.0f64);
    let mut k = 0u64;
    while t0.elapsed().as_secs() < 170 && n < 90 {
        k = (k + 37) % 101; n += 1;
        let c = 0.02 * (3000f64).powf(k as f64 / 100.0);
        match ps::ProcaStar::solve(c, Default::default()).map(proca) { Ok(v) => { if v[0] < 0.8 || v[2].abs() > 1e-4 { bad += 1; println!("  Phi_c {c:.4}: {v:?}"); } else { worst = worst.max(v[2].abs()); } } Err(e) => println!("  Phi_c {c:.4}: refused: {e}") }
    }
    println!("  {n} stars, {bad} listed; largest |Komar/ADM-1| of the others {worst:.1e} ({:.0} s)", t0.elapsed().as_secs_f64());
}
pub fn parse_main() {
    let f = |star: &str, id: &str| format!("format = 3\n[grid]\nspacing = 1.2\npoints = 25\nlevels = 2\n[initial_data]\n{id}\n[[initial_data.star]]\n{star}\n[evolution]\nt_end = 1.0\n");
    let (m, p) = ("kind = \"boson_star\"\npotential = \"mini\"", "kind = \"proca_star\"");
    for (s, id) in [("central_amplitude = 0.07\nvelocity = [nan, 0.0, 0.0]", m), ("central_amplitude = 0.07\nphase = nan", m), ("central_amplitude = 0.07\nposition = [inf, 0.0, 0.0]", m), ("central_amplitude = 0.07\nvelocity = [1.0, 0.0, 0.0]", m),
        ("central_amplitude = nan", m), ("central_amplitude = 0.07", "kind = \"boson_star\"\npotential = \"self-interacting\"\nlambda = -50.0"), ("central_amplitude = 0.07", "kind = \"boson_star\"\npotential = \"solitonic\"\nsigma0 = nan"),
        ("central_amplitude = 0.07", "kind = \"boson_star\"\npotential = \"mini\"\ndr = 0.5"), ("central_amplitude = 0.07", "kind = \"boson_star\"\npotential = \"mini\"\nsuperposition = \"plain\""),
        ("frequency = 0.9", "kind = \"proca_star\"\nkappa = -1.0"), ("frequency = 0.9", "kind = \"proca_star\"\nkappa = nan"), ("frequency = 0.9", "kind = \"proca_star\"\nkappa = 50.0"), ("frequency = 0.9\nvelocity = [nan, 0.0, 0.0]", p), ("central_potential = 5.0", p), ("frequency = 0.801", p)] {
        println!("  {:<62} {}", format!("{} | {}", id.replace("kind = ", "").replace('\n', "; ").replace("potential = \"mini\"", "mini"), s.replace('\n', "; ")), match numerical_relativity::run::runfile::parse(&f(s, id)) { Ok(r) => format!("ACCEPTED, warnings {:?}", r.warnings()), Err(e) => format!("refused: {e}") });
    }
}
pub fn quadrature() {
    println!("Komar/ADM - 1 with 12000, 48000, 192000 points (is the mismatch of strongly bound stars the quadrature's?)");
    let one = |m: &dyn Matter, at: &dyn Fn(f64) -> ([f64; 6], f64, Vec<f64>), rm: f64, mass: f64| -> Vec<String> {
        [12000usize, 48000, 192000].iter().map(|&n| { let h = rm / n as f64; let f = |k: usize| { if k == 0 { return 0.0; } let r = k as f64 * h; let (g, a, u) = at(r); let mut p = MatterPoint::flat(&u); p.gamma = g; p.alpha = a; let t = m.stress_energy(&p); 4.0 * std::f64::consts::PI * r * r * a * (t.rho + t.s) * (g[0] * g[3] * g[5]).sqrt() };
            let mut s = f(0) + f(n); for k in 1..n { s += f(k) * if k % 2 == 1 { 4.0 } else { 2.0 }; } format!("{:9.1e}", s * h / 3.0 / mass - 1.0) }).collect() };
    for (pot, a, dr) in [(Potential::Mini, 0.4331, 1e-3), (Potential::Mini, 0.4331, 5e-4), (Potential::SelfInteracting { lambda: 308.0 }, 0.3446, 1e-3), (Potential::Solitonic { sigma0: 0.1 }, 0.1, 1e-3)] {
        let mut o = bs::SolveOptions::default(); o.dr = dr;
        let s = bs::BosonStar::solve(pot, a, o).unwrap(); let (m, d) = (s.mass, s.d_iso);
        let p = bs::PlacedStar { star: Arc::new(s), position: [0.0; 3], velocity: [0.0; 3], phase: 0.0 };
        println!("  {pot:?} A {a} dr {dr}: M {m:.7}, profile spacing {d:.1e}: {}", one(&ComplexScalarField::new(pot), &|r| { let d = p.at([r, 0.0, 0.0]); (d.gamma, d.alpha, d.fields.to_vec()) }, 60.0, m).join(" "));
    }
    for (c, dr) in [(7.4834, 1e-3), (7.4834, 5e-4), (4.2727, 1e-3), (4.2727, 5e-4)] {
        let mut o = ps::SolveOptions::default(); o.dr = dr;
        let s = ps::ProcaStar::solve(c, o).unwrap(); let (m, w) = (s.mass, s.omega);
        let p = ps::PlacedStar { star: Arc::new(s), position: [0.0; 3], velocity: [0.0; 3], phase: 0.0 };
        println!("  Proca Phi_c {c} dr {dr}: omega {w:.5} M {m:.7}: {}", one(&ProcaField::new(1.0, 1.0), &|r| { let d = p.at([r, 0.0, 0.0]); (d.gamma, d.alpha, d.fields.to_vec()) }, 60.0, m).join(" "));
    }
}
