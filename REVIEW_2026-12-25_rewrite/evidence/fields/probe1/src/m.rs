// The field's mass against the coarse time step: flat space with frozen metric, then a run file as a user would write it.
use numerical_relativity::fields::{complex_scalar::*, proca::*};
use numerical_relativity::spacetime::matter::*;
use numerical_relativity::spacetime::z4c::{Gauge, Z4cParams, Z4C_FIELDS};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::sync::Arc;
pub fn main() {
    let p = Z4cParams::default().with_gauge(Gauge::frozen());
    println!("factor per step of the largest field value (steps 13 to 24), flat space, frozen gauge, dt = 0.25 h, dissipation 0.1; integrator alone: |R(i mu dt)|");
    for h in [4.0, 5.6, 8.0, 10.0, 11.0, 11.5, 12.0, 14.0, 16.0] {
        let z: f64 = 0.25 * h;
        let r = ((1.0 - z * z / 2.0 + z.powi(4) / 24.0).powi(2) + (z - z.powi(3) / 6.0).powi(2)).sqrt();
        let mut s = String::new();
        for (m, i) in [(Arc::new(ComplexScalarField::new(Potential::Mini)) as Arc<dyn Matter>, 0usize), (Arc::new(ProcaField::new(1.0, 1.0)), 3), (Arc::new(ProcaField::new(1.0, 1.0)), 8)] {
            let nm = m.field_names().len();
            let mut g = Z4cGrid::new_with_matter(12, h, Z4cBoundary::Periodic, m);
            g.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
            for a in 0..1728 { let b = a * (Z4C_FIELDS + nm) + Z4C_FIELDS; g.raw_mut()[b + i] = 1e-9 * (2.0 * std::f64::consts::PI * (a / 144) as f64 / 12.0).sin(); }
            let big = |g: &Z4cGrid| { let mut b = 0.0f64; for c in g.raw().chunks(Z4C_FIELDS + nm) { for v in &c[Z4C_FIELDS..] { if !v.is_finite() { return f64::NAN; } b = b.max(v.abs()); } } b };
            let mut v = Vec::new();
            for _ in 0..24 { g.step_rk4(0.25 * h, &p, 0.1); v.push(big(&g)); }
            s += &format!(" {:7.3}", (v[23] / v[11]).powf(1.0 / 12.0));
        }
        println!("  h = {h:4.1}, mu dt = {z:4.2}: |R| = {r:6.3}; complex scalar, Proca wave, Proca Gauss mode (kappa 1): {s}");
    }
    let text = |eta: &str| format!("format = 3\n[grid]\nspacing = 12.0\npoints = 17\nlevels = 5\n[initial_data]\nkind = \"boson_star\"\npotential = \"mini\"\n[[initial_data.star]]\ncentral_amplitude = 0.07\n{eta}[evolution]\nt_end = 120.0\n");
    match numerical_relativity::run::runfile::parse(&text("")) { Err(e) => println!("run file, spacing 12, five levels, gauge as it comes: refused: {e}"), Ok(_) => println!("accepted") }
    let rf = match numerical_relativity::run::runfile::parse(&text("[gauge]\neta = 0.6\n")) { Ok(r) => r, Err(e) => return println!("refused: {e}") };
    println!("with eta = 0.6: accepted; warnings: {:?}", rf.warnings());
    let t0 = std::time::Instant::now();
    let mut r = numerical_relativity::run::runner::build(&rf).unwrap();
    let dt = rf.evolution.courant * rf.grid.spacing;
    let hw = r.levels[1][0].half_width();
    let far = |r: &numerical_relativity::mesh::refinement_tree::RefinedTree| {
        let g = &r.levels[0][0].grid; let mut b = 0.0f64;
        for ix in 0..g.n() { for iy in 0..g.n() { for iz in 0..g.n() { let x = g.point(ix, iy, iz); if x.iter().any(|v| v.abs() > hw) { let (a, c) = (g.get(ix, iy, iz, Z4C_FIELDS), g.get(ix, iy, iz, Z4C_FIELDS + 1)); let v = (a * a + c * c).sqrt(); if !v.is_finite() { return f64::NAN; } b = b.max(v); } } } }
        b
    };
    println!("  t = 0: largest |phi| on level 0 outside level 1 (|x| > {hw}): {:.2e}; at the centre {:.4}", far(&r), max_amplitude_tree(&r));
    for s in 1..=60 {
        r.step(dt, &rf.gauge.params, rf.evolution.dissipation);
        let f = far(&r);
        if s % 4 == 0 || !f.is_finite() { println!("  t = {:5.0}: {f:.2e}; centre {:.4}; {:.0} s", s as f64 * dt, max_amplitude_tree(&r), t0.elapsed().as_secs_f64()); }
        if !f.is_finite() || t0.elapsed().as_secs() > 100 { break; }
    }
}

/// The run file of a user who follows the program's hint for eta: spacing 12 (mu dt = 3) beside spacing 8 (mu dt = 2), four levels.
pub fn long() {
    for h in [12.0f64, 8.0] {
        let text = format!("format = 3\n[grid]\nspacing = {h:.1}\npoints = 17\nlevels = 4\n[initial_data]\nkind = \"boson_star\"\npotential = \"mini\"\n[[initial_data.star]]\ncentral_amplitude = 0.05\n[gauge]\neta = 0.6\n[evolution]\nt_end = 400.0\n");
        let rf = numerical_relativity::run::runfile::parse(&text).unwrap();
        let t0 = std::time::Instant::now();
        let mut r = numerical_relativity::run::runner::build(&rf).unwrap();
        let dt = rf.evolution.courant * rf.grid.spacing;
        let hw = r.levels[1][0].half_width();
        print!("spacing {h}, dt {dt}, warnings {:?}; largest |phi| on the coarsest level outside the next, every second step:", rf.warnings());
        for s in 1..=60 {
            r.step(dt, &rf.gauge.params, rf.evolution.dissipation);
            let g = &r.levels[0][0].grid; let mut b = 0.0f64;
            for ix in 0..g.n() { for iy in 0..g.n() { for iz in 0..g.n() { if g.point(ix, iy, iz).iter().any(|v| v.abs() > hw) { let v = g.get(ix, iy, iz, Z4C_FIELDS).hypot(g.get(ix, iy, iz, Z4C_FIELDS + 1)); b = if v.is_finite() { b.max(v) } else { f64::INFINITY }; } } } }
            if s % 2 == 0 || !b.is_finite() { print!(" {b:.1e}"); }
            if !b.is_finite() || t0.elapsed().as_secs() > 105 { println!("; stopped at step {s}, t = {} ({:.0} s)", s as f64 * dt, t0.elapsed().as_secs_f64()); break; }
        }
    }
}
