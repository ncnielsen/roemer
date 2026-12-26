use numerical_relativity::hydro::eos::{tabulated, Eos, GammaLaw, Tabulated};
use numerical_relativity::hydro::fluid::{Cons, Prim};
use numerical_relativity::hydro::fluid3d::{Atmosphere, FailedRecovery, Metric, Prim5, Tov};
use numerical_relativity::hydro::fluid_cells::ORDER4;
use numerical_relativity::hydro::fluid_options::FluidOptions;
use numerical_relativity::hydro::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
use numerical_relativity::hydro::fluid_tree::FluidTree;
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::spacetime::z4c::{det, inverse, Z4cParams};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
pub type Adm = ([f64; 6], [f64; 6], f64, [f64; 3]);
pub const FLAT: Adm = ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]);
pub fn tree(boxes: &[Vec<(usize, f64, [f64; 3])>], adm: impl Fn([f64; 3]) -> Adm + Sync) -> RefinedTree {
    let mut t = RefinedTree::new(boxes.iter().map(|lv| lv.iter().map(|&(n, h, o)| (Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), o)).collect()).collect()).unwrap();
    t.fill_from_adm(adm);
    t
}
pub fn hi() -> FluidScheme { FluidScheme { reconstruction: Reconstruction::WenoZ, riemann: Riemann::Hllc, positivity: true } }
/// star at rest, Cowling, one level: rest <h> <t_end> <mc|wenoz> <code|four> [half]
pub fn rest(a: &[String]) {
    let (h, t_end): (f64, f64) = (a[0].parse().unwrap(), a[1].parse().unwrap());
    let sch = if a[2] == "mc" { FluidScheme::default() } else { hi() };
    ORDER4.store(a[3] == "four", std::sync::atomic::Ordering::Relaxed);
    let half: f64 = a.get(4).map_or(10.0, |v| v.parse().unwrap());
    let n = 2 * (half / h).round() as usize + 1;
    let star = crate::star::Star::new(1.28e-3);
    let mut f = FluidTree::new(tree(&[vec![(n, h, [0.0; 3])]], |x| star.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10).with_scheme(sch), |x| star.at(x).1, Z4cParams::default(), 0.1, true).unwrap();
    let dt = 0.25 * h;
    let meas = |f: &FluidTree| {
        let b = &f.fluids[0][0];
        let c = b.nc / 2;
        let q = b.q[b.idx(c, c, c)];
        let (mut m, mut r2, mut kin) = (0.0, 0.0, 0.0);
        for p in 0..b.u.len() { let x = b.centre_of(p); let d = b.u[p][0]; m += d; r2 += d * (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]); let v = &b.q[p]; kin += d * (v[1] * v[1] + v[2] * v[2] + v[3] * v[3]); }
        (q[0], q[4] / (100.0 * q[0] * q[0]), m * h * h * h, (r2 / m).sqrt(), (kin / m).sqrt())
    };
    let s0 = meas(&f);
    println!("# h {h} n {n} {} {}: t, rho_c/rho_c0 - 1, entropy K_c/K - 1, rest mass change, rms radius change, rms v", a[2], a[3]);
    let every = (6.25 / dt).round() as usize;
    let steps = (t_end / dt).round() as usize;
    let t0 = std::time::Instant::now();
    let mut series = Vec::new();
    for s in 1..=steps {
        f.step(dt).unwrap();
        let m = meas(&f);
        series.push((s as f64 * dt, m.0 / s0.0 - 1.0, m.3 / s0.3 - 1.0, m.1 / s0.1 - 1.0));
        if s % every == 0 { println!("{:8.3} {:+.4e} {:+.4e} {:+.3e} {:+.4e} {:.3e}", s as f64 * dt, m.0 / s0.0 - 1.0, m.1 / s0.1 - 1.0, m.2 / s0.2 - 1.0, m.3 / s0.3 - 1.0, m.4); }
    }
    let cells = f.fluids[0][0].u.len() as f64;
    println!("# {:.2} us per cell and stage (wall)", t0.elapsed().as_secs_f64() * 1e6 / (cells * 3.0 * steps as f64));
    for (lo, hi) in [(0.0, 0.5), (0.5, 1.0)] {
        let w: Vec<_> = series.iter().filter(|x| x.0 > lo * t_end && x.0 <= hi * t_end).collect();
        let st = |k: usize| { let v: Vec<f64> = w.iter().map(|x| [x.1, x.2, x.3][k]).collect(); let mean = v.iter().sum::<f64>() / v.len() as f64; let (mn, mx) = v.iter().fold((f64::MAX, f64::MIN), |a, &b| (a.0.min(b), a.1.max(b))); (mean, 0.5 * (mx - mn)) };
        println!("# window {:.0}-{:.0}: rho_c mean {:+.3e} half range {:.3e}; radius mean {:+.3e} half range {:.3e}; entropy mean {:+.3e}", lo * t_end, hi * t_end, st(0).0, st(0).1, st(1).0, st(1).1, st(2).0);
    }
}
/// tables with a binding energy
pub fn binding() {
    let m = tabulated::model::IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 };
    let make = |off: f64| -> Eos {
        let axes = [((1e-14f64).ln(), (1e-2f64).ln(), 241), ((1e-2f64).ln(), (100f64).ln(), 41), (0.01, 0.6, 13)];
        let t = tabulated::Table::from_fn(axes, 0.02, 1e-2, "polytrope with binding energy", |rho, t, ye| {
            let (p, eps) = m.p_eps(rho, t, ye);
            let (chi, kappa) = m.chi_kappa(rho, t, ye);
            tabulated::NodeValues { p, eps: eps - off, chi, kappa, mu_nu: m.mu_nu(rho, ye) }
        }).unwrap();
        Eos::Tabulated(Tabulated::new(Box::leak(Box::new(t)), 1e-2, -1.0))
    };
    for off in [0.0, 0.0012, 0.009] {
        let eos = make(off);
        println!("== energy per baryon lowered by {off} c^2 ({:.1} MeV)", off * 931.494);
        let Eos::Tabulated(tb) = &eos else { unreachable!() };
        for (rho, v) in [(1e-7, 0.0), (1e-6, 0.0), (1e-5, 0.0), (8e-5, 0.0), (1e-5, 0.1), (1e-5, 0.14)] {
            let ye = tb.table.cold_ye(rho);
            let p = tb.table.cold_pressure(rho);
            let q = Prim { rho, v, p };
            let w = 1.0 / (1.0f64 - v * v).sqrt();
            let e = rho * (1.0 + tb.table.cold_eps(rho)) + p;
            let u = Cons { d: rho * w, s: e * w * w * v, tau: e * w * w - p - rho * w };
            let atm = Atmosphere { failed_recovery: FailedRecovery::KeepDensity, ..Atmosphere::default() };
            let val = atm.valencia(&eos, 1e-12).with_state(ye, tb.y_atm, ye, tb.y_atm);
            let fm = Metric { g: FLAT.0, gi: FLAT.0, sqrtg: 1.0, k: [0.0; 6], alpha: 1.0, beta: [0.0; 3], dalpha: [0.0; 3], dbeta: [[0.0; 3]; 3], dg: [[0.0; 6]; 3] };
            let r = val.to_prim_path(&fm, &[u.d, u.s, 0.0, 0.0, u.tau], &[rho, v, 0.0, 0.0, p]);
            let direct = eos.to_prim_with_floor_y(&u, p, 1e-16, ye);
            println!("rho {:.1e} ({:.1e} g/cm3) v {v}: eps {:+.2e}, tau/D {:+.2e} -> code (keep_density): rho {:.2e} path {:?}; the table's own recovery without the check: rho error {:.1e}, v error {:.1e}", rho, rho * 6.176e17, tb.table.cold_eps(rho), u.tau / u.d, r.as_ref().map_or(f64::NAN, |x| x.0[0]), r.as_ref().ok().and_then(|x| x.1), direct.as_ref().map_or(f64::NAN, |x| (x.rho / q.rho - 1.0).abs()), direct.as_ref().map_or(f64::NAN, |x| (x.v - q.v).abs()));
        }
        let tov = Tov::solve_eos(&eos, 0.0, 1.28e-3);
        let boxes = [vec![(41, 0.5, [0.0; 3])], vec![(41, 0.25, [0.0; 3])]];
        let atm = Atmosphere { failed_recovery: FailedRecovery::KeepDensity, ..Atmosphere::default() };
        // the analytic share of the matter with eps < 0
        let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(eos, 1e-12).with_atmosphere(atm).with_scheme(hi()), |x| tov.at(x).1, Z4cParams::default(), 0.1, true).unwrap();
        let m0 = f.rest_mass();
        let neg = f.composite_sum(|b, q, vol| if b.u[q][4] <= 0.0 && b.q[q][0] > 1e-9 { b.u[q][0] * vol } else { 0.0 });
        let mut line = format!("star M {:.4} rest mass on the grid {m0:.6}, of it in cells with tau <= 0: {neg:.3e}; rest mass after steps", tov.mass);
        for s in 1..=16 {
            if let Err(e) = f.step(0.125) { line += &format!(" step {s} failed: {}", e.to_string().chars().take(160).collect::<String>()); break; }
            if [1, 2, 4, 8, 16].contains(&s) { line += &format!(" {s}: {:+.3e}", f.rest_mass() - m0); }
        }
        println!("{line}\n   budget: {}", f.budget.summary().chars().take(400).collect::<String>());
    }
}
pub struct Rng(pub u64);
impl Rng { pub fn u(&mut self) -> f64 { self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; (self.0 >> 11) as f64 / (1u64 << 53) as f64 } pub fn r(&mut self, a: f64, b: f64) -> f64 { a + (b - a) * self.u() } pub fn e(&mut self, a: f64, b: f64) -> f64 { 10f64.powf(self.r(a, b)) } }
pub fn random_metric(r: &mut Rng) -> Metric {
    // lower-triangular square root: positive definite
    let l = [r.e(-0.3, 0.7), r.r(-1.0, 1.0), r.e(-0.3, 0.7), r.r(-1.0, 1.0), r.r(-1.0, 1.0), r.e(-0.3, 0.7)];
    let g = [l[0] * l[0], l[0] * l[1], l[0] * l[3], l[1] * l[1] + l[2] * l[2], l[1] * l[3] + l[2] * l[4], l[3] * l[3] + l[4] * l[4] + l[5] * l[5]];
    Metric { g, gi: inverse(&g), sqrtg: det(&g).sqrt(), k: [0.0; 6], alpha: 0.8, beta: [0.0; 3], dalpha: [0.0; 3], dbeta: [[0.0; 3]; 3], dg: [[0.0; 6]; 3] }
}
pub fn fuzz() {
    use numerical_relativity::hydro::eos::{Hybrid, PiecewisePolytrope};
    let hyb = Eos::Hybrid(Hybrid { cold: PiecewisePolytrope::builtin("sly").unwrap(), gamma_th: 1.75 });
    let mut r = Rng(88172645463325252);
    for (name, eos) in [("Gamma-law 2", GammaLaw { gamma: 2.0 }.into()), ("Gamma-law 4/3", GammaLaw { gamma: 4.0 / 3.0 }.into()), ("SLy + 1.75", hyb)] {
        for (lo, hi_) in [(0.0, 0.05), (0.05, 1.0), (1.0, 2.0), (2.0, 3.0), (3.0, 4.0)] {
            let (mut n, mut err, mut nan, mut atm, mut wr, mut wp, mut wt) = (0, 0, 0, 0, 0.0f64, 0.0f64, 0.0f64);
            let mut worst = String::new();
            let t0 = std::time::Instant::now();
            for i in 0..200_000 {
                let m = random_metric(&mut r);
                let rho = r.e(-9.0, -2.0);
                let pr = match &eos { Eos::Hybrid(h) => h.cold.pressure(rho) * (1.0 + r.e(-6.0, 3.0)), _ => rho * r.e(-6.0, 2.0) };
                let w = 1.0 + r.e(lo - 8.0 * (lo == 0.0) as i32 as f64, hi_) - (lo > 0.0) as i32 as f64;
                let w = w.max(1.0);
                let s = (1.0 - 1.0 / (w * w)).sqrt();
                let d = [r.r(-1.0, 1.0), r.r(-1.0, 1.0), r.r(-1.0, 1.0)];
                let dl = numerical_relativity::hydro::fluid3d::lower(&m.g, d);
                let nn = (0..3).map(|k| d[k] * dl[k]).sum::<f64>().sqrt();
                let q: Prim5 = [rho, s * d[0] / nn, s * d[1] / nn, s * d[2] / nn, pr];
                let val = Atmosphere::default().valencia(&eos, 1e-30);
                let u = val.to_cons(&m, &q);
                if !u.iter().all(|v| v.is_finite()) { continue; }
                let guess = [rho, 0.0, 0.0, 0.0, match i % 4 { 0 => pr, 1 => 1e-16, 2 => pr * 1e6, _ => pr * r.e(-6.0, 6.0) }];
                n += 1;
                match val.to_prim_path(&m, &u, &guess) {
                    Err(_) => { err += 1; if worst.is_empty() { worst = format!("rho {rho:.2e} p/rho {:.2e} W {w:.3e} guess/p {:.1e} tau/D {:.1e}", pr / rho, guess[4] / pr, u[4] / u[0]); } }
                    Ok((b, path)) => {
                        if !b.iter().all(|v| v.is_finite()) { nan += 1; continue; }
                        if path.is_some() { atm += 1; continue; }
                        // the condition of the problem: p from tau, measured against the round-off of tau + D
                        let e0 = (u[4] + u[0]) / m.sqrtg;
                        wr = wr.max((b[0] / rho - 1.0).abs());
                        wp = wp.max((b[4] - pr).abs() / pr);
                        wt = wt.max((b[4] - pr).abs() / e0);
                    }
                }
            }
            println!("{name:14} W-1 about 1e{lo}..1e{hi_}: {n} states, errors {err}, NaN {nan}, other paths {atm}; worst rho {wr:.1e}, p {wp:.1e} (of E {wt:.1e}); {:.2} us each; first failure: {worst}", t0.elapsed().as_secs_f64() * 1e6 / n as f64);
        }
        // unphysical inputs: must end, never NaN
        let (mut ok, mut err, mut nan, mut max) = (0, 0, 0, 0.0f64);
        for _ in 0..200_000 {
            let m = random_metric(&mut r);
            let d = r.e(-14.0, 0.0);
            let tau = d * r.e(-16.0, 4.0) * if r.u() < 0.1 { -1.0 } else { 1.0 };
            let k = (tau + d).abs() * r.e(-6.0, 3.0);
            let u = [m.sqrtg * d, m.sqrtg * k * r.r(-1.0, 1.0), m.sqrtg * k * r.r(-1.0, 1.0), m.sqrtg * k * r.r(-1.0, 1.0), m.sqrtg * tau];
            let val = Atmosphere::default().valencia(&eos, 1e-12);
            match val.to_prim_path(&m, &u, &[1e-3, 0.0, 0.0, 0.0, r.e(-20.0, 0.0)]) {
                Err(_) => err += 1,
                Ok((b, _)) => { if !b.iter().all(|v| v.is_finite()) || b[0] <= 0.0 || b[4] <= 0.0 { nan += 1 } else { ok += 1 }
                    let vl = numerical_relativity::hydro::fluid3d::lower(&m.g, [b[1], b[2], b[3]]); max = max.max(b[1] * vl[0] + b[2] * vl[1] + b[3] * vl[2]); }
            }
        }
        println!("{name:14} arbitrary inputs: ok {ok}, reported errors {err}, NaN or non-positive {nan}, largest v^2 {max:.15}");
    }
}
fn blob(c: [f64; 3], v: [f64; 3]) -> impl Fn([f64; 3]) -> Prim5 + Sync {
    move |x| { let r: f64 = (0..3).map(|a| (x[a] - c[a]).powi(2)).sum::<f64>().sqrt(); let b = if r < 0.3 { 2.0 * (std::f64::consts::FRAC_PI_2 * r / 0.3).cos().powi(2) } else { 0.0 }; [1.0 + b, v[0], v[1], v[2], 1.0] }
}
pub fn sib() {
    for (what, c1, c2) in [("gap of one parent cell", -0.5, 0.4), ("touching", -0.4, 0.4)] {
        for sch in [FluidScheme::default(), hi()] {
            let boxes = [vec![(49, 0.1, [0.0; 3])], vec![(17, 0.05, [c1, 0.0, 0.0]), (17, 0.05, [c2, 0.0, 0.0])]];
            let mut f = FluidTree::new(tree(&boxes, |_| FLAT), FluidOptions::new(GammaLaw { gamma: 5.0 / 3.0 }, 1e-10).with_scheme(sch), blob([-0.35, 0.02, 0.0], [0.5, 0.05, 0.0]), Z4cParams::default(), 0.1, true).unwrap();
            let t = |f: &FluidTree| -> [f64; 5] { std::array::from_fn(|v| f.total(v)) };
            let a = t(&f);
            for _ in 0..48 { f.step(0.025).unwrap(); }
            let b = t(&f);
            println!("{what}, {:?}: boxes per level {:?}, change of (D, Sx, Sy, Sz, tau) over D after 48 steps: {}", f.fluids[1][0].scheme.reconstruction, f.fluids.iter().map(|l| l.len()).collect::<Vec<_>>(), (0..5).map(|v| format!("{:+.1e}", (b[v] - a[v]) / a[0])).collect::<Vec<_>>().join(" "));
        }
    }
    // covered cells recovered with the metric of before the restriction
    let tov = Tov::solve(100.0, 2.0, 7.993e-3);
    let boxes = [vec![(33, 0.5, [0.0; 3])], vec![(33, 0.25, [0.0; 3])]];
    let mk = || FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10), |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
    let (mut a, mut b) = (mk(), mk());
    let mut stale = 0.0f64;
    for _ in 0..12 {
        a.step(0.125).unwrap();
        b.step(0.125).unwrap();
        let old = b.fluids[0][0].q.clone();
        let g = b.tree.levels[0][0].grid.clone();
        let fl = &mut b.fluids[0][0];
        fl.refresh_metric(&g);
        fl.update_primitives().unwrap();
        for (x, y) in old.iter().zip(&fl.q) { if y[0] > 1e-6 { stale = stale.max((x[0] / y[0] - 1.0).abs()); } }
    }
    let mut d = [0.0f64; 2];
    for l in 0..2 { for (x, y) in a.fluids[l][0].u.iter().zip(&b.fluids[l][0].u) { if x[0] > 1e-6 { d[l] = d[l].max((x[0] / y[0] - 1.0).abs()); } } }
    println!("covered cells with the old metric (collapsing star, 12 coarse steps): largest relative error of the reported density {stale:.1e}; largest effect on D after 12 steps: level 0 {:.1e}, level 1 {:.1e}", d[0], d[1]);
}
