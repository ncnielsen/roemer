// Constraints of the first-order forms in star runs; quadrature check of the Komar mass; a strong Gauss damping.
use numerical_relativity::fields::{complex_scalar::*, proca::*};
use numerical_relativity::spacetime::matter::*;
use numerical_relativity::spacetime::z4c::{Gauge, Z4cParams, Z4C_FIELDS};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::sync::Arc;
use std::time::Instant;
fn d(g: &Z4cGrid, i: [usize; 3], a: usize, f: usize) -> f64 {
    let v = |s: i64| { let mut j = i; j[a] = (j[a] as i64 + s) as usize; g.get(j[0], j[1], j[2], Z4C_FIELDS + f) };
    (8.0 * (v(1) - v(-1)) - (v(2) - v(-2))) / (12.0 * g.h())
}
/// rms of the constraint and of the field it belongs to, |x| < rc, three cells from the faces.
fn norm(g: &Z4cGrid, rc: f64, proca: bool) -> (f64, f64) {
    let (mut c2, mut f2, mut n) = (0.0, 0.0, 0.0);
    for ix in 3..g.n() - 3 { for iy in 3..g.n() - 3 { for iz in 3..g.n() - 3 {
        let x = g.point(ix, iy, iz);
        if x.iter().map(|v| v * v).sum::<f64>().sqrt() > rc { continue; }
        n += 1.0;
        let u = |f: usize| g.get(ix, iy, iz, Z4C_FIELDS + f);
        for q in 0..2 { for a in 0..3 {
            if proca { let (j, k) = ((a + 1) % 3, (a + 2) % 3); let c = u(14 + 3 * q + a) - (d(g, [ix, iy, iz], j, 2 + 3 * q + k) - d(g, [ix, iy, iz], k, 2 + 3 * q + j)); c2 += c * c; f2 += u(8 + 3 * q + a).powi(2); }
            else { let c = u(4 + 3 * q + a) - d(g, [ix, iy, iz], a, q); c2 += c * c; f2 += u(4 + 3 * q + a).powi(2); }
        } }
    } } }
    ((c2 / n as f64).sqrt(), (f2 / n as f64).sqrt())
}
pub fn main() {
    let p = Z4cParams::default().with_gauge(Gauge::frozen());
    println!("strong Gauss damping, flat space, spacing 1.2, dt 0.3: factor per step of the largest value");
    for kappa in [1.0, 9.0, 10.0, 50.0] {
        let mut g = Z4cGrid::new_with_matter(12, 1.2, Z4cBoundary::Periodic, Arc::new(ProcaField::new(1.0, kappa)));
        g.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
        for a in 0..1728 { let b = a * (Z4C_FIELDS + 22) + Z4C_FIELDS; g.raw_mut()[b + 8] = 1e-9 * (2.0 * std::f64::consts::PI * (a / 144) as f64 / 12.0).sin(); }
        let big = |g: &Z4cGrid| g.raw().chunks(Z4C_FIELDS + 22).flat_map(|c| c[Z4C_FIELDS..].iter()).fold(0.0f64, |m, v| if v.is_finite() { m.max(v.abs()) } else { f64::INFINITY });
        let mut v = Vec::new(); for _ in 0..8 { g.step_rk4(0.3, &p, 0.1); v.push(big(&g)); }
        println!("  kappa {kappa}: kappa dt {:.1}: {:.3}; after 8 steps {:.1e} of 1e-9", 0.3 * kappa, (v[7] / v[3]).powf(0.25), v[7]);
    }
    crate::s::quadrature();
    let text = |id: &str| format!("format = 3\n[grid]\nspacing = 1.2\npoints = 25\nlevels = 2\n[initial_data]\n{id}\n[evolution]\nt_end = 12.0\n");
    for (name, id, proca) in [("boson star, A 0.07: Psi - grad phi", "kind = \"boson_star\"\npotential = \"mini\"\n[[initial_data.star]]\ncentral_amplitude = 0.07", false), ("Proca star, Phi_c 0.05: b - curl a, relative to E", "kind = \"proca_star\"\n[[initial_data.star]]\ncentral_potential = 0.05", true)] {
        let rf = numerical_relativity::run::runfile::parse(&text(id)).unwrap();
        let t0 = Instant::now();
        let mut r = numerical_relativity::run::runner::build(&rf).unwrap();
        println!("{name}: rms(constraint)/rms(field) within r = 6, per level; and Gauss's law for Proca (rms, real part). build {:.1} s", t0.elapsed().as_secs_f64());
        let dt = rf.evolution.courant * rf.grid.spacing;
        for s in 0..=40 {
            if s % 8 == 0 {
                let v: Vec<String> = r.levels.iter().map(|l| { let g = &l[0].grid; let (c, f) = norm(g, 6.0, proca); let gs = if proca { format!(" Gauss {:.1e}", gauss_constraint_rms(g, 1.0, 5.0)[0]) } else { String::new() }; format!("{:.2e} ({c:.1e} of {f:.1e}){gs}", c / f) }).collect();
                println!("  t {:5.1}: {}   [{:.0} s]", s as f64 * dt, v.join(" | "), t0.elapsed().as_secs_f64());
            }
            if t0.elapsed().as_secs() > 130 { break; }
            r.step(dt, &rf.gauge.params, rf.evolution.dissipation);
        }
        let _ = max_amplitude_tree;
    }
}
