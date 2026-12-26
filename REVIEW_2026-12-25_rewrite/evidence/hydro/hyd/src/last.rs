use crate::late::{hi, random_metric, tree, Rng, FLAT};
use numerical_relativity::hydro::eos::{tabulated, Eos, GammaLaw, Hybrid, PiecewisePolytrope, Tabulated};
use numerical_relativity::hydro::fluid::Cons;
use numerical_relativity::hydro::fluid3d::{Atmosphere, FailedRecovery, Fluid3d, Metric, Prim5, Tov};
use numerical_relativity::hydro::fluid_cells::{CellFluid, ORDER4};
use numerical_relativity::hydro::fluid_options::FluidOptions;
use numerical_relativity::hydro::fluid_scheme::FluidScheme;
use numerical_relativity::hydro::fluid_tree::FluidTree;
use numerical_relativity::spacetime::z4c::Z4cParams;
fn flat() -> Metric { Metric { g: FLAT.0, gi: FLAT.0, sqrtg: 1.0, k: [0.0; 6], alpha: 1.0, beta: [0.0; 3], dalpha: [0.0; 3], dbeta: [[0.0; 3]; 3], dg: [[0.0; 6]; 3] } }
/// p by bisection of p_eos(p) - p (Gamma-law)
fn bisect(u: &Cons, gamma: f64) -> (f64, f64) {
    let f = |p: f64| -> f64 {
        let e = u.tau + u.d + p; let v = u.s / e; if v.abs() >= 1.0 { return 1.0; }
        let w = 1.0 / (1.0 - v * v).sqrt();
        (gamma - 1.0) * (u.tau + u.d * (1.0 - w) + p * (1.0 - w * w)) / (w * w) - p
    };
    let (mut lo, mut up) = (0.0f64, 10.0 * (u.tau + u.d));
    for _ in 0..300 { let m = 0.5 * (lo + up); if f(m) > 0.0 { lo = m } else { up = m } }
    let p = 0.5 * (lo + up); let v = u.s / (u.tau + u.d + p);
    (u.d * (1.0 - v * v).max(0.0).sqrt(), p)
}
pub fn fuzz2() {
    let mut r = Rng(88172645463325252);
    let ws = [(1.0, 1.0001), (1.0001, 1.02), (1.02, 1.2), (1.5, 2.5), (3.0, 5.0), (8.0, 12.0), (30.0, 50.0), (100.0, 200.0)];
    for gamma in [2.0, 5.0 / 3.0] {
        let eos: Eos = GammaLaw { gamma }.into();
        println!("Gamma {gamma}: valid states refused, per cent (guess within a factor 2 of the answer); columns W in {ws:?}; last: worst error over E of p and relative error of rho from a bisection, over the REFUSED states");
        for pd in (-11..=0).rev() {
            let (mut line, mut wp, mut wr) = (format!("p/rho 1e{pd:+}: "), 0.0f64, 0.0f64);
            for (a, b) in ws {
                let (n, mut bad) = (20_000, 0);
                for _ in 0..n {
                    let rho = r.e(-4.0, -2.0); let p = rho * 10f64.powf(pd as f64 + r.r(-0.5, 0.5)); let w = r.r(a, b); let v = (1.0 - 1.0 / (w * w)).sqrt();
                    let h = 1.0 + gamma / (gamma - 1.0) * p / rho;
                    let u = Cons { d: rho * w, s: rho * h * w * w * v, tau: rho * w * (w - 1.0) + p * (gamma / (gamma - 1.0) * w * w - 1.0) };
                    if eos.to_prim_with_floor_y(&u, p * r.e(-0.3, 0.3), 1e-16, 0.0).is_err() { bad += 1; let (rb, pb) = bisect(&u, gamma); wp = wp.max((pb - p).abs() / (u.tau + u.d)); wr = wr.max((rb / rho - 1.0).abs()); }
                }
                line += &format!("{:7.2}", 100.0 * bad as f64 / n as f64);
            }
            println!("{line}   {wp:.1e} {wr:.1e}");
        }
    }
    println!("polytropic matter p = 100 rho^2 (Gamma 2), floor 1e-16: refused, per cent; columns W as above (first four)");
    let eos: Eos = GammaLaw { gamma: 2.0 }.into();
    for rd in -9..=-4 {
        let mut line = format!("rho 1e{rd}: ");
        for (a, b) in &ws[..4] {
            let mut bad = 0;
            for _ in 0..20_000 { let rho = r.e(rd as f64 - 0.5, rd as f64 + 0.5); let p = 100.0 * rho * rho; let w = r.r(*a, *b); let v = (1.0 - 1.0 / (w * w)).sqrt(); let h = 1.0 + 2.0 * p / rho;
                let u = Cons { d: rho * w, s: rho * h * w * w * v, tau: rho * w * (w - 1.0) + p * (2.0 * w * w - 1.0) };
                if eos.to_prim_with_floor_y(&u, p * r.e(-0.3, 0.3), 1e-16, 0.0).is_err() { bad += 1; } }
            line += &format!("{:7.2}", bad as f64 / 200.0);
        }
        println!("{line}");
    }
    for name in ["sly", "apr4", "h4", "ms1"] {
        let Ok(cold) = PiecewisePolytrope::builtin(name) else { println!("no built-in {name}"); continue };
        let hy = Hybrid { cold, gamma_th: 1.75 };
        let eos = Eos::Hybrid(hy.clone());
        for (gname, gm) in [("guess within a factor 2", 0), ("guess at the floor", 1), ("guess 1e3 too high", 2)] {
            let (mut n, mut err, mut other, mut wrong) = (0, 0, 0, 0);
            let (mut e1, mut e2, mut e3) = (String::new(), String::new(), String::new());
            while n < 200_000 {
                let m = random_metric(&mut r);
                let rho = r.e(-9.0, -2.4);
                let pc = hy.cold.pressure(rho);
                let p = pc * (1.0 + r.e(-6.0, 1.0));
                let val = Atmosphere::default().valencia(&eos, 1e-30);
                let eps = val.to_cons(&flat(), &[rho, 0.0, 0.0, 0.0, p])[4] / rho;
                let dpc = (hy.cold.pressure(rho * 1.0001) - hy.cold.pressure(rho * 0.9999)) / (2e-4 * rho);
                let cs2 = (dpc + 1.75 * (p - pc) / rho) / (1.0 + eps + p / rho);
                if !(cs2 < 1.0) { continue; }
                let w = 1.0 + r.e(-6.0, 0.3);
                let s = (1.0 - 1.0 / (w * w)).sqrt();
                let d = [r.r(-1.0, 1.0), r.r(-1.0, 1.0), r.r(-1.0, 1.0)];
                let dl = numerical_relativity::hydro::fluid3d::lower(&m.g, d);
                let nn = (0..3).map(|k| d[k] * dl[k]).sum::<f64>().sqrt();
                let q: Prim5 = [rho, s * d[0] / nn, s * d[1] / nn, s * d[2] / nn, p];
                let u = val.to_cons(&m, &q);
                let g = match gm { 0 => p * r.e(-0.3, 0.3), 1 => 1e-16, _ => 1e3 * p };
                n += 1;
                let what = format!("rho {rho:.2e} p/p_cold {:.2} W {w:.3} cs2 {cs2:.2}", p / pc);
                match val.to_prim_path(&m, &u, &[rho, 0.0, 0.0, 0.0, g]) {
                    Err(_) => { err += 1; if e1.is_empty() { e1 = what; } }
                    Ok((b, _)) => if (b[0] / rho - 1.0).abs() > 1e-6 {
                        let ub = val.to_cons(&m, &b);
                        let res = (0..5).map(|v| (ub[v] - u[v]).abs()).fold(0.0, f64::max) / (u[0] + u[4]);
                        let t = format!("{what} -> rho {:.2e} p/p {:.2e} residual {res:.1e}", b[0], b[4] / p);
                        if res < 1e-9 { other += 1; if e2.is_empty() { e2 = t; } } else { wrong += 1; if e3.is_empty() { e3 = t; } }
                    }
                }
            }
            println!("{name} + 1.75, {gname}: {n} causal states, W to 3: refused {err} [{e1}]; another root {other} [{e2}]; accepted but not a solution {wrong} [{e3}]");
        }
    }
}
/// a star of a table whose energy per baryon is lowered: drain <offset> <t_end> <h>
pub fn drain(a: &[String]) {
    let (off, t_end, h): (f64, f64, f64) = (a[0].parse().unwrap(), a[1].parse().unwrap(), a[2].parse().unwrap());
    let m = tabulated::model::IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 };
    let axes = [((1e-14f64).ln(), (1e-2f64).ln(), 241), ((1e-2f64).ln(), (100f64).ln(), 41), (0.01, 0.6, 13)];
    let t = tabulated::Table::from_fn(axes, 0.02, 1e-2, "polytrope with binding energy", |rho, t, ye| {
        let (p, eps) = m.p_eps(rho, t, ye); let (chi, kappa) = m.chi_kappa(rho, t, ye);
        tabulated::NodeValues { p, eps: eps - off, chi, kappa, mu_nu: m.mu_nu(rho, ye) }
    }).unwrap();
    let eos = Eos::Tabulated(Tabulated::new(Box::leak(Box::new(t)), 1e-2, -1.0));
    let tov = Tov::solve_eos(&eos, 0.0, 1.28e-3);
    let atm = Atmosphere { failed_recovery: FailedRecovery::KeepDensity, ..Atmosphere::default() };
    let half: f64 = a.get(3).map_or(10.0, |v| v.parse().unwrap());
    let n = 2 * (half / h).round() as usize + 1;
    let mut f = FluidTree::new(tree(&[vec![(n, h, [0.0; 3])]], |x| tov.at(x).0), FluidOptions::new(eos, 1e-12).with_atmosphere(atm).with_scheme(hi()), |x| tov.at(x).1, Z4cParams::default(), 0.1, true).unwrap();
    let b = &f.fluids[0][0];
    let exact: f64 = (0..b.u.len()).map(|p| tov.at(b.centre_of(p)).1[0] * b.metric[p].sqrtg * h * h * h).filter(|d| *d > 1e-10 * h * h * h).sum();
    let m0 = f.rest_mass();
    println!("offset {off}, h {h}, HYD_MUT {}: star M {:.4}; rest mass of the initial data {exact:.6}, after the first recovery {m0:.6} ({:+.2e})", numerical_relativity::hydro::fluid3d::mutation(), tov.mass, m0 - exact);
    let dt = 0.25 * h;
    let steps = (t_end / dt).round() as usize;
    for s in 1..=steps {
        if let Err(e) = f.step(dt) { println!("  step {s} (t {:.2}) failed: {}", s as f64 * dt, e.to_string().chars().take(200).collect::<String>()); break; }
        if s % (steps / 5).max(1) == 0 { let c = f.fluids[0][0].nc / 2; let q = f.fluids[0][0].q[f.fluids[0][0].idx(c, c, c)][0]; println!("  t {:6.2}: rest mass {:+.3e}, of it by tau <= 0 {:+.3e} ({} cells); rho_c {q:.6e}", s as f64 * dt, f.rest_mass() - m0, f.budget.mass[3], f.budget.cells[3]); }
    }
    println!("  budget: {}", f.budget.summary().chars().take(300).collect::<String>());
}
pub fn sib2() {
    for (what, c1, c2) in [("gap of one parent cell", -0.5, 0.4), ("touching", -0.4, 0.4)] {
        let t = tree(&[vec![(49, 0.1, [0.0; 3])], vec![(17, 0.05, [c1, 0.0, 0.0]), (17, 0.05, [c2, 0.0, 0.0])]], |_| FLAT);
        println!("{what}: level 1 has {} boxes: {:?}", t.levels[1].len(), t.levels[1].iter().map(|b| (b.grid.n(), b.origin)).collect::<Vec<_>>());
    }
    let tov = Tov::solve(100.0, 2.0, 7.993e-3);
    let boxes = [vec![(25, 0.5, [0.0; 3])], vec![(25, 0.25, [0.0; 3])]];
    let mk = || FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10), |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
    let (mut a, mut b) = (mk(), mk());
    let mut stale = 0.0f64;
    for _ in 0..8 {
        a.step(0.125).unwrap(); b.step(0.125).unwrap();
        let old = b.fluids[0][0].q.clone(); let g = b.tree.levels[0][0].grid.clone(); let fl = &mut b.fluids[0][0];
        fl.refresh_metric(&g); fl.update_primitives().unwrap();
        for (x, y) in old.iter().zip(&fl.q) { if y[0] > 1e-6 { stale = stale.max((x[0] / y[0] - 1.0).abs()); } }
    }
    let mut d = [0.0f64; 2];
    for l in 0..2 { for (x, y) in a.fluids[l][0].u.iter().zip(&b.fluids[l][0].u) { if x[0] > 1e-6 { d[l] = d[l].max((x[0] / y[0] - 1.0).abs()); } } }
    println!("covered cells recovered with the metric of before the restriction (unstable star, coupled, 8 coarse steps): largest relative error of the reported density {stale:.1e}; effect on the evolved D: level 0 {:.1e}, level 1 {:.1e}", d[0], d[1]);
}
fn cpu() -> f64 { let s = std::fs::read_to_string("/proc/self/stat").unwrap(); let v: Vec<&str> = s[s.rfind(')').unwrap() + 2..].split(' ').collect(); (v[11].parse::<f64>().unwrap() + v[12].parse::<f64>().unwrap()) / 100.0 }
pub fn perf() {
    let star = crate::star::Star::new(1.28e-3);
    let t = tree(&[vec![(65, 0.3, [0.0; 3])]], |x| star.at(x).0);
    let g = &t.levels[0][0].grid;
    let mk = |s: FluidScheme| CellFluid::new(g, [0.0; 3], FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10).with_scheme(s), |x| star.at(x).1);
    let (mut a, mut b) = (mk(FluidScheme::default()), mk(hi()));
    let mut c = Fluid3d::new(g, FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10), |x| star.at(x).1);
    let (ua, uc) = (a.u.clone(), c.u.clone());
    let mut best = [f64::MAX; 8];
    for _ in 0..3 {
        let mut run = |k: usize, n: usize, f: &mut dyn FnMut()| { let t0 = cpu(); for _ in 0..n { f(); } best[k] = best[k].min((cpu() - t0) / n as f64); };
        run(0, 6, &mut || { std::hint::black_box(CellFluid::metric_from(g)); });
        run(1, 3, &mut || { std::hint::black_box(a.rhs(&ua).unwrap()); });
        run(2, 3, &mut || { std::hint::black_box(b.rhs(&ua).unwrap()); });
        run(3, 8, &mut || { a.update_primitives().unwrap(); });
        run(4, 8, &mut || { std::hint::black_box(a.stress_energy_points()); });
        run(5, 3, &mut || { std::hint::black_box(c.rhs(&uc).unwrap()); });
        ORDER4.store(true, std::sync::atomic::Ordering::Relaxed);
        run(6, 3, &mut || { std::hint::black_box(CellFluid::metric_from(g)); });
        let m = CellFluid::metric_from(g);
        run(7, 3, &mut || { std::hint::black_box(CellFluid::faces_from(g, &m)); });
        ORDER4.store(false, std::sync::atomic::Ordering::Relaxed);
    }
    let nc = 64f64.powi(3);
    for (k, w) in ["metric at the cells (mean of 8)", "rhs MC-HLLE", "rhs WENO-Z-HLLC-positivity", "update_primitives", "stress-energy at the points", "Fluid3d::rhs MC-HLLE", "metric at the cells, 4th order", "metric at the faces, 4th order"].iter().enumerate() { println!("{w}: {:.3} us of one core per cell", best[k] * 1e6 / nc); }
}
/// cold matter whose pressure lies below the floor
pub fn floor(a: &[String]) {
    let lawsly: Eos = Hybrid { cold: PiecewisePolytrope::builtin("sly").unwrap(), gamma_th: 1.75 }.into();
    for (name, eos, ra) in [("Gamma-law 2, K = 100, floor density 1e-12", GammaLaw { gamma: 2.0 }.into(), 1e-12), ("SLy + 1.75, floor density 1e-15", lawsly, 1e-15)] {
        for rho in [3e-13, 1e-12, 2e-12, 5e-12, 1e-11, 5e-10, 9e-10, 1.1e-9, 5e-9] {
            if rho < 3.0 * ra { continue; }
            let p = match &eos { Eos::Hybrid(h) => h.cold.pressure(rho) * 1.0001, _ => 100.0 * rho * rho };
            let mut line = format!("{name}: rho {rho:.1e} p {p:.1e}, v = 0.1:");
            for keep in [false, true] {
                let atm = Atmosphere { failed_recovery: if keep { FailedRecovery::KeepDensity } else { Atmosphere::default().failed_recovery }, ..Atmosphere::default() };
                let val = atm.valencia(&eos, ra);
                let u = val.to_cons(&flat(), &[rho, 0.1, 0.0, 0.0, p]);
                match val.to_prim_path(&flat(), &u, &[rho, 0.1, 0.0, 0.0, p]) { Ok((q, w)) => line += &format!(" {} -> rho {:.1e} v {:.3} p {:.1e} path {w:?};", if keep { "keep_density" } else { "default" }, q[0], q[1], q[4]), Err(_) => line += " error;" }
            }
            println!("{line}");
        }
    }
    let t_end: f64 = a[0].parse().unwrap();
    let star = crate::star::Star::new(1.28e-3);
    for (what, ra, atm) in [
        ("default", 1e-10, Atmosphere::default()),
        ("pressure floor 1e-30", 1e-10, Atmosphere { pressure_floor: Some(1e-30), ..Atmosphere::default() }),
        ("default, floor density 1e-13", 1e-13, Atmosphere::default()),
        ("pressure floor 1e-30, floor density 1e-13", 1e-13, Atmosphere { pressure_floor: Some(1e-30), ..Atmosphere::default() }),
    ] {
        let boxes = [vec![(33, 1.0, [0.0; 3])], vec![(41, 0.5, [0.0; 3])]];
        let mut f = FluidTree::new(tree(&boxes, |x| star.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, ra).with_atmosphere(atm), |x| star.at(x).1, Z4cParams::default(), 0.1, true).unwrap();
        let m0 = f.rest_mass();
        for _ in 0..(t_end / 0.25).round() as usize { f.step(0.25).unwrap(); }
        println!("star, MC-HLLE, h 0.5, t {t_end}, {what}: rest mass {:+.3e}; {}", f.rest_mass() - m0, f.budget.summary().chars().take(420).collect::<String>());
    }
}

/// where the hybrid recovery returns another state
pub fn apr() {
    let mut r = Rng(88172645463325252);
    for name in ["apr4", "sly"] {
        let hy = Hybrid { cold: PiecewisePolytrope::builtin(name).unwrap(), gamma_th: 1.75 };
        let eos = Eos::Hybrid(hy.clone());
        let val = Atmosphere::default().valencia(&eos, 1e-30);
        for fac in [3.0, 10.0, 100.0, 1000.0] {
            let (mut n, mut bad, mut refused, mut c0, mut r0, mut w0) = (0, 0, 0, 9.0f64, 9.0f64, 9.0f64);
            while n < 500_000 {
                let rho = r.e(-3.3, -2.4); let pc = hy.cold.pressure(rho); let p = pc * (1.0 + r.e(-6.0, 1.0));
                let eps = val.to_cons(&flat(), &[rho, 0.0, 0.0, 0.0, p])[4] / rho;
                let dpc = (hy.cold.pressure(rho * 1.0001) - hy.cold.pressure(rho * 0.9999)) / (2e-4 * rho);
                let cs2 = (dpc + 1.75 * (p - pc) / rho) / (1.0 + eps + p / rho);
                if !(cs2 < 1.0) { continue; }
                let w = 1.0 + r.e(-3.0, 0.3); let v = (1.0 - 1.0 / (w * w)).sqrt();
                let u = val.to_cons(&flat(), &[rho, v, 0.0, 0.0, p]);
                n += 1;
                match val.to_prim_path(&flat(), &u, &[rho, 0.0, 0.0, 0.0, fac * p]) { Err(_) => refused += 1, Ok((b, _)) => if (b[0] / rho - 1.0).abs() > 1e-6 { bad += 1; c0 = c0.min(cs2); r0 = r0.min(rho); w0 = w0.min(w); } }
            }
            println!("{name}, rho 5e-4 to 4e-3, guess {fac} times too high: {n} states, refused {refused}, another state {bad} (lowest c_s^2 {c0:.2}, rho {r0:.2e}, W {w0:.2})");
        }
    }
}
