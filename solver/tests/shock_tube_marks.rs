//! Martí & Müller's Problem 1 at 400 zones against the marks of verification/soft-checks/plan_marks.md (check 4; from
//! arXiv:astro-ph/9906333, Sec. 6.2.1 and Table 7): the constant state between rarefaction and shock within 0.1 % of the exact
//! solution, the shell's density within 5 %, the contact discontinuity at most 14 zones wide.
use numerical_relativity::hydro::eos::GammaLaw;
use numerical_relativity::hydro::fluid::{Fluid1d, Prim};

/// The exact solution, from benchmarks/tools/srhd_riemann_exact.py.
const P: f64 = 1.447685806;
const V: f64 = 0.7139902529;
const RHO_LEFT: f64 = 2.639407827;
const RHO_SHELL: f64 = 5.070617602;
const V_SHOCK: f64 = 0.8283727383;

fn median(mut x: Vec<f64>) -> f64 {
    x.sort_by(f64::total_cmp);
    0.5 * (x[(x.len() - 1) / 2] + x[x.len() / 2])
}

#[test]
fn shock_tube_meets_the_published_accuracy_at_400_zones() {
    let (n, gamma) = (400, 5.0 / 3.0);
    let dx = 1.0 / n as f64;
    let x = |i: usize| (i as f64 + 0.5) * dx;
    let prims = (0..n).map(|i| if x(i) < 0.5 { Prim { rho: 10.0, v: 0.0, p: 13.33 } } else { Prim { rho: 1.0, v: 0.0, p: 1e-6 } }).collect();
    let mut f = Fluid1d::new(GammaLaw { gamma }, dx, false, prims);
    for _ in 0..4 * n * 2 / 5 {
        f.step(0.25 * dx).unwrap();
    }
    let cs = (gamma * P / (RHO_LEFT * (1.0 + gamma / (gamma - 1.0) * P / RHO_LEFT))).sqrt();
    let (tail, contact, shock) = (0.5 + 0.4 * (V - cs) / (1.0 - V * cs), 0.5 + 0.4 * V, 0.5 + 0.4 * V_SHOCK);
    let quarter = 0.25 * (shock - tail);
    let middle: Vec<Prim> = (0..n).filter(|&i| x(i) > tail + quarter && x(i) < shock - quarter).map(|i| f.q[i]).collect();
    let (v, p) = (median(middle.iter().map(|q| q.v).collect()), median(middle.iter().map(|q| q.p).collect()));
    let rho = (0..n).filter(|&i| x(i) > tail).map(|i| f.q[i].rho).fold(0.0, f64::max);
    let jump = |r: f64| (r - RHO_LEFT) / (RHO_SHELL - RHO_LEFT);
    let zones = (0..n).filter(|&i| x(i) > tail && x(i) < 0.5 * (contact + shock) && jump(f.q[i].rho) > 0.1 && jump(f.q[i].rho) < 0.9).count();
    println!("shell velocity {v:.5} (exact {V:.5}), pressure {p:.5} ({P:.5}), density {rho:.4} ({RHO_SHELL:.4}), contact {zones} zones");
    assert!((v / V - 1.0).abs() <= 1e-3, "velocity {v}");
    assert!((p / P - 1.0).abs() <= 1e-3, "pressure {p}");
    assert!((rho / RHO_SHELL - 1.0).abs() <= 0.05, "density {rho}");
    assert!((1..=14).contains(&zones), "contact {zones} zones");
}
