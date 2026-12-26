// P4s: a Kerr-Schild hole on one sGB grid (the crate's own stepper): the radiative band's treatment of the stored gauge source.
use numerical_relativity::spacetime::{gh::{data::KerrSchild, excision::Excision, grid::{GhBoundary, GhGrid, BAND}}, sgb::{equations::MghParams, grid::{self, SgbKernel, H, NF, PHI, W}}};
use std::collections::HashMap;
fn main() {
    let mut o: HashMap<String, String> = HashMap::new();
    for a in std::env::args().skip(1) { let (k, v) = a.split_once('=').unwrap(); o.insert(k.into(), v.into()); }
    let f = |k: &str, d: f64| o.get(k).map_or(d, |v| v.parse().unwrap());
    let mode = o.get("mode").cloned().unwrap_or("as_is".into());
    let (n, h, rex, eps, t_end, every, lambda) = (f("n", 29.0) as usize, f("h", 0.4), f("rex", 1.5), f("eps", 0.5), f("t", 20.0), f("every", 2.0), f("lambda", 0.0));
    let hole = KerrSchild { spin: f("spin", 0.0), ..KerrSchild::schwarzschild(1.0) };
    let params = MghParams { kappa: -1.0, rho: 0.0, ..Default::default() };
    let k = SgbKernel { lambda, params, velocity: [0.0; 3] };
    let b = if mode == "exact" { GhBoundary::Fixed } else { GhBoundary::Radiative };
    let mut g = GhGrid::new(n, h, b, [0.0; 3]).with_fields(grid::flat());
    let least = 0.5 * rex;
    g.fill_with(|x, row| {
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        let y = if r > least { x } else if r > 0.0 { x.map(|v| v * least / r) } else { [least, 0.0, 0.0] };
        row.copy_from_slice(&grid::fields(&hole, 0.0, y, [0.0; 2], params.a_tilde));
        row[W] = grid::switch_off(r, 1.55, 1.9);
    });
    g.set_copy_reach(3).unwrap();
    g.set_shift_term(true);
    g.set_excision(Some(Excision::sphere([0.0; 3], rex))).unwrap();
    let init = g.raw().to_vec();
    let band: Vec<usize> = (0..n * n * n).filter(|p| { let i = [p / (n * n), (p / n) % n, p % n]; i.iter().any(|&c| c < BAND || c >= n - BAND) }).collect();
    let dt = 0.25 * h;
    let steps = (t_end / dt).round() as usize;
    let measure = |g: &GhGrid, t: f64| {
        let (mut s, mut c, mut dg, mut dh) = (0.0, 0usize, 0.0f64, 0.0f64);
        for q in 0..n * n * n {
            let i = [q / (n * n), (q / n) % n, q % n];
            let x = g.point(i[0], i[1], i[2]);
            let r2 = x.iter().map(|v| v * v).sum::<f64>();
            if r2 <= 2.5 * 2.5 { continue; }
            for a in 0..4 { dh = dh.max((g.raw()[q * NF + H + a] - init[q * NF + H + a]).abs()); }
            if i.iter().any(|&c| c < BAND + 2 || c >= n - BAND - 2) { continue; }
            let v = k.constraint(&g.raw()[q * NF..(q + 1) * NF], &g.point_derivs(i[0], i[1], i[2], PHI + 1));
            s += v.iter().map(|v| v * v).sum::<f64>();
            c += 1;
            for a in 0..10 { dg = dg.max((g.raw()[q * NF + a] - init[q * NF + a]).abs()); }
        }
        println!("{mode:9} t {t:6.2}  |C| inner {:.3e}  max|g-g(0)| inner {dg:.3e}  max|H-H0| {dh:.3e}", (s / c as f64).sqrt());
    };
    measure(&g, 0.0);
    let mut next = every;
    for st in 1..=steps {
        let freeze = mode == "freeze_h";
        g.step_kernel_with(dt, &k, eps, |g, _| if freeze { for &q in &band { for a in 0..4 { let i = q * NF + H + a; g.raw_mut()[i] = init[i]; } } });
        let t = st as f64 * dt;
        if t + 1e-9 >= next { measure(&g, t); next += every; if !g.finite() { println!("not finite"); break; } }
    }
}
