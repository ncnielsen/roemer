// P4: Kerr-Schild black hole on one GH grid: what the radiative band does to the stored gauge source.
// args: key=value ... ; prints the constraint and the departure from the exact static solution against time.
#[path = "<SCRATCH>/areas/gh-sgb-cosmo/p9_perf/src/fast.rs"]
mod fast;
use numerical_relativity::spacetime::gh::{data::{fields, KerrSchild}, equations::{GhParams, H, NF}, excision::Excision, grid::{GhBoundary, GhGrid, BAND}};
use std::collections::HashMap;
fn main() {
    let mut o: HashMap<String, String> = HashMap::new();
    for a in std::env::args().skip(1) { let (k, v) = a.split_once('=').unwrap(); o.insert(k.into(), v.into()); }
    let f = |k: &str, d: f64| o.get(k).map_or(d, |v| v.parse().unwrap());
    let s = |k: &str, d: &str| o.get(k).cloned().unwrap_or(d.into());
    let (n, h) = (f("n", 41.0) as usize, f("h", 0.4));
    let (rex, eps, t_end, every) = (f("rex", 1.5), f("eps", 0.1), f("t", 10.0), f("every", 1.0));
    let ks = KerrSchild { mass: 1.0, spin: f("spin", 0.0), position: [f("x0", 0.0), 0.0, 0.0], velocity: [f("v", 0.0), 0.0, 0.0] };
    let mut p = GhParams { gamma0: f("gamma0", 1.0), ..Default::default() };
    p.velocity = ks.velocity;
    // mode: as_is | freeze_h (the band's H put back to the initial values at every stage) | exact (band = exact solution, fixed) | hold (all of the band held)
    let mode = s("mode", "as_is");
    let b = if mode == "exact" || mode == "hold" { GhBoundary::Fixed } else { GhBoundary::Radiative };
    let mut g = GhGrid::new(n, h, b, [0.0; 3]);
    g.fill(|x| fields(&ks, 0.0, x));
    let shift = f("shift", 1.0) != 0.0;
    g.set_shift_term(shift);
    g.set_copy_reach(if shift { 3 } else { 2 }).unwrap();
    g.set_excision(Some(Excision::sphere([f("x0", 0.0), 0.0, 0.0], rex))).unwrap();
    let init = g.raw().to_vec();
    let band: Vec<usize> = (0..n * n * n).filter(|p| { let i = [p / (n * n), (p / n) % n, p % n]; i.iter().any(|&c| c < BAND || c >= n - BAND) }).collect();
    let dt = 0.25 * h;
    let steps = (t_end / dt).round() as usize;
    let rin = f("rin", 2.5);
    let out = (n as f64 - 1.0) / 2.0 * h;
    let measure = |g: &GhGrid, t: f64| {
        let keep = |x: [f64; 3], m: f64| x.iter().map(|v| v * v).sum::<f64>() > rin * rin && x.iter().all(|v| v.abs() <= out - m * h + 1e-9);
        // |C| in the inner part (more than 3 M from the faces) and next to the band
        let c = g.constraint_field(&p);
        let (mut si, mut ki, mut sb, mut kb, mut dg, mut dh, mut dhb) = (0.0, 0, 0.0, 0, 0.0f64, 0.0f64, 0.0f64);
        for q in 0..n * n * n {
            let i = [q / (n * n), (q / n) % n, q % n];
            let x = g.point(i[0], i[1], i[2]);
            for a in 0..4 { dhb = dhb.max((g.raw()[q * NF + H + a] - init[q * NF + H + a]).abs() * if x.iter().map(|v| v * v).sum::<f64>() > rin * rin { 1.0 } else { 0.0 }); }
            if c[q * 4].is_nan() || !keep(x, BAND as f64) { continue; }
            let v = (0..4).map(|a| c[q * 4 + a].powi(2)).sum::<f64>();
            if keep(x, BAND as f64 + 2.0) { si += v; ki += 1; for a in 0..10 { dg = dg.max((g.raw()[q * NF + a] - init[q * NF + a]).abs()); } } else { sb += v; kb += 1; }
            let _ = &mut dh;
        }
        if o.contains_key("horizon") { use numerical_relativity::analysis::horizon::{find_horizon, HorizonSettings}; match find_horizon(&g.to_z4c(), [0.0; 3], 2.4, &HorizonSettings::default()) { Some(z) => println!("{mode:9} t {t:7.2}  horizon: M_irr {:.5}  mean radius {:.4}", z.irreducible_mass, z.mean_radius), None => println!("{mode:9} t {t:7.2}  horizon: not found") } }
        println!("{mode:9} t {t:7.2}  |C| inner {:.3e}  next to band {:.3e}  max|g-exact| inner {dg:.3e}  max|H-H0| anywhere outside {dhb:.3e}", (si / ki as f64).sqrt(), (sb / kb as f64).sqrt());
    };
    measure(&g, 0.0);
    let t0 = std::time::Instant::now();
    let mut next = every;
    // the bit-equal fast stepper of P9 (slow=1: the crate's own)
    let (fp, mut w, slow) = (fast::fast_points(&g), fast::Work::new(&g), f("slow", 0.0) != 0.0);
    let minus = mode == "minus";
    let r0 = { let mut r = vec![0.0; n * n * n * NF]; if minus { fast::rhs_into(&g, &fp, &p, eps, &mut r); } r };
    for st in 1..=steps {
        let freeze = mode == "freeze_h";
        let set = |g: &mut GhGrid, _: f64| if freeze { for &q in &band { for a in 0..4 { let k = q * NF + H + a; g.raw_mut()[k] = init[k]; } } };
        if minus { fast::step_minus(&mut g, &mut w, &fp, dt, &p, eps, &band, &r0) } else if slow { g.step_rk4_with(dt, &p, eps, set) } else { fast::step(&mut g, &mut w, &fp, dt, &p, eps, set) }
        let t = st as f64 * dt;
        if t + 1e-9 >= next { measure(&g, t); next += every; if !g.finite() { println!("not finite"); break; } }
    }
    eprintln!("{} steps of {} points in {:.1} s", steps, n * n * n, t0.elapsed().as_secs_f64());
}
