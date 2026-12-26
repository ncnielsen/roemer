// Do chains of boxes follow a moving Proca star? And the cost of a field beside vacuum, as ratios.
use numerical_relativity::fields::{complex_scalar::*, proca::*};
use numerical_relativity::spacetime::matter::*;
use numerical_relativity::spacetime::z4c::{Z4cParams, Z4C_FIELDS};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::sync::Arc;
use std::time::Instant;
pub fn follow() {
    let text = "format = 3\n[grid]\nspacing = 2.0\npoints = 25\nlevels = 4\n[grid.chains]\nfrom = 3\npoints = 17\ncommon_points = 25\n[initial_data]\nkind = \"proca_star\"\n[[initial_data.star]]\ncentral_potential = 0.12\nposition = [-2.0, 0.0, 0.0]\nvelocity = [0.5, 0.0, 0.0]\n[evolution]\nt_end = 12.0\n[[observe]]\nkind = \"noether\"\nevery = 2.0\nTRACK[[observe]]\nkind = \"fields\"\nevery = 6.0\nfields = [\"alpha\"]\nplane = \"xy\"\nprecision = \"single\"\n";
    let with = numerical_relativity::run::runfile::parse(&text.replace("TRACK", "[[observe]]\nkind = \"track\"\nevery = 2.0\n"));
    println!("run file with chains, a moving Proca star and the observer track: {}", match &with { Ok(r) => format!("accepted, warnings {:?}", r.warnings()), Err(e) => format!("refused: {e}") });
    let rf = with.or_else(|_| numerical_relativity::run::runfile::parse(&text.replace("TRACK", ""))).unwrap();
    println!("{}", numerical_relativity::run::runner::describe(&rf).lines().filter(|l| l.contains("chain") || l.contains("follow") || l.contains("track") || l.contains("star")).collect::<Vec<_>>().join("\n"));
    let dir = std::path::PathBuf::from(std::env::args().nth(2).unwrap());
    let t0 = Instant::now();
    let r = numerical_relativity::run::runner::run(&rf, "ps", &dir, &[], |l| if l.contains("follow") || l.contains("box") || l.contains("track") || l.contains("error") { println!("  log: {l}") });
    println!("run: {:?} ({:.0} s)", r.map_err(|e| e.to_string()), t0.elapsed().as_secs_f64());
    let o = numerical_relativity::run::output::RunOutput::read(&dir.join("ps.h5")).unwrap();
    for n in ["track", "noether"] { if let Some(s) = o.series(n) { println!("  {n}: {:?}", s.columns); for r in &s.rows { println!("    {}", r.iter().map(|v| format!("{v:10.5}")).collect::<Vec<_>>().join(" ")); } } else { println!("  no series {n}"); } }
    if let Some(b) = o.series("fields_blocks") { for r in b.rows.iter().filter(|r| r[1] == 4.0) { println!("  finest box at t = {}: centre x = {:.2}", r[0], r[3] + r[6] * (r[7] - 1.0) / 2.0); } }
}
pub fn cost() {
    let p = Z4cParams::default();
    let mk = |m: Option<Arc<dyn Matter>>| {
        let nm = m.as_ref().map_or(0, |m| m.field_names().len());
        let mut g = match m { Some(m) => Z4cGrid::new_with_matter(24, 0.5, Z4cBoundary::Periodic, m), None => Z4cGrid::new(24, 0.5, Z4cBoundary::Periodic) };
        g.fill_from_adm(|x| { let s = 0.01 * (x[0] * 0.5236).sin(); ([1.0 + s, 0.0, s, 1.0, 0.0, 1.0 - s], [s, 0.0, 0.0, 0.0, s, 0.0], 1.0 - s, [0.1 + s, 0.05, 0.02]) });
        for (i, c) in g.raw_mut().chunks_mut(Z4C_FIELDS + nm).enumerate() { for (f, v) in c[Z4C_FIELDS..].iter_mut().enumerate() { *v = 1e-3 * ((i * 7 + f) as f64).sin(); } }
        g
    };
    let models: Vec<(&str, Option<Arc<dyn Matter>>)> = vec![("vacuum", None), ("real scalar (5)", Some(Arc::new(ScalarField))), ("Maxwell (6)", Some(Arc::new(Maxwell))), ("Maxwell, cleaning (8)", Some(Arc::new(MaxwellCleaning::new(1.0)))), ("complex scalar (10)", Some(Arc::new(ComplexScalarField::new(Potential::Mini)))), ("Proca (22)", Some(Arc::new(ProcaField::new(1.0, 1.0))))];
    let grids: Vec<Z4cGrid> = models.iter().map(|(_, m)| mk(m.clone())).collect();
    let mut best = vec![f64::MAX; grids.len()];
    for _ in 0..12 { for (g, b) in grids.iter().zip(best.iter_mut()) { let t = Instant::now(); std::hint::black_box(g.rhs(&p, 0.1)); *b = b.min(t.elapsed().as_secs_f64()); } }
    println!("cost of one right-hand side per point, processor, one thread, best of 12, as a ratio to vacuum; then the model's two calls alone");
    for ((n, m), b) in models.iter().zip(&best) {
        let mut own = [0.0; 2];
        if let Some(m) = m {
            let nf = m.field_names().len();
            let f: Vec<f64> = (0..nf).map(|i| (i as f64).sin()).collect(); let df: Vec<[f64; 3]> = (0..nf).map(|i| [(i as f64).cos(), 0.2, 0.3]).collect();
            let mut mp = MatterPoint::flat(&f); mp.gamma = [1.1, 0.02, 0.03, 1.2, 0.01, 0.9]; let d = MatterDerivs::flat(&df); let mut o = vec![0.0; nf];
            for (k, w) in own.iter_mut().enumerate() { let mut bb = f64::MAX; for _ in 0..5 { let t = Instant::now(); for _ in 0..100_000 { if k == 0 { std::hint::black_box(m.stress_energy(std::hint::black_box(&mp))); } else { m.rhs(std::hint::black_box(&mp), &d, &mut o); std::hint::black_box(&o); } } bb = bb.min(t.elapsed().as_secs_f64()); } *w = bb / 1e5; }
        }
        let v = best[0] / 13824.0;
        println!("  {n:<24} {:.2}   stress-energy {:.3}, rhs {:.3} of a vacuum point", b / best[0], own[0] / v, own[1] / v);
    }
}
/// The same run file stepped by hand: where is the star (centroid of |Phi|^2 on the common level), where is the finest box?
pub fn follow2() {
    let text = "format = 3\n[grid]\nspacing = 2.0\npoints = 25\nlevels = 4\n[grid.chains]\nfrom = 3\npoints = 17\ncommon_points = 25\n[initial_data]\nkind = \"proca_star\"\n[[initial_data.star]]\ncentral_potential = 0.12\nposition = [-2.0, 0.0, 0.0]\nvelocity = [0.5, 0.0, 0.0]\n[evolution]\nt_end = 12.0\n";
    let rf = numerical_relativity::run::runfile::parse(text).unwrap();
    let mut r = numerical_relativity::run::runner::build(&rf).unwrap();
    let dt = rf.evolution.courant * rf.grid.spacing;
    for s in 0..=24 {
        if s % 4 == 0 {
            let n = &r.levels[1][0]; let g = &n.grid; let (mut a, mut b, mut big, mut at) = (0.0, 0.0, 0.0f64, 0.0);
            for ix in 0..g.n() { for iy in 0..g.n() { for iz in 0..g.n() { let w = g.get(ix, iy, iz, Z4C_FIELDS).powi(2) + g.get(ix, iy, iz, Z4C_FIELDS + 1).powi(2); let x = g.point(ix, iy, iz)[0] + n.origin[0]; a += w * w * x; b += w * w; if w > big { big = w; at = x; } } } }
            println!("  t = {:4.1}: star at x = {:.2} (largest |Phi| at the point x = {at:.1}); finest box around x = {:.2}, half-width {:.2}", s as f64 * dt, a / b, r.levels[3][0].origin[0], r.levels[3][0].half_width());
        }
        r.step(dt, &rf.gauge.params, rf.evolution.dissipation);
    }
}
