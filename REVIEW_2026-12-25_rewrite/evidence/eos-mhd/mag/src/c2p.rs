use crate::{write, Rng};
use numerical_relativity::hydro::eos::{tabulated as tb, Eos, GammaLaw, Tabulated};
use numerical_relativity::hydro::fluid3d::{Atmosphere, Metric};
use numerical_relativity::hydro::mhd::MhdParams;
fn flat() -> Metric {
    let g = [1.0, 0.0, 0.0, 1.0, 0.0, 1.0];
    Metric { g, gi: g, sqrtg: 1.0, k: [0.0; 6], alpha: 1.0, beta: [0.0; 3], dalpha: [0.0; 3], dbeta: [[0.0; 3]; 3], dg: [[0.0; 6]; 3] }
}
fn dir(r: &mut Rng) -> [f64; 3] {
    loop {
        let v = [r.r(-1.0, 1.0), r.r(-1.0, 1.0), r.r(-1.0, 1.0)];
        let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        if n > 0.1 && n < 1.0 { return v.map(|x| x / n); }
    }
}
pub fn run(a: &[String]) {
    let m = flat();
    let mut r = Rng(20261225);
    let gl: Eos = GammaLaw { gamma: 5.0 / 3.0 }.into();
    let (g, ag) = (5.0 / 3.0, 1e-3);
    let tab = Eos::Tabulated(Tabulated::new(Box::leak(Box::new(tb::ideal_gas(g, ag, [121, 81, 9]))), 1e-3, -1.0));
    let mut dump = vec![];
    for (name, eos) in [("Gamma-law 5/3", gl), ("table of the same gas", tab)] {
        println!("{name}: errors relative to the state put in, p/rho 1e-4 to 1, rho 1e-6 to 1e-2; per line 3000 states\n B2/rho     W |  p: median  99 %    worst | W v: median  99 %    worst | refused, atmosphere, p wrong by > 1 %, > 100 %");
        for s in [1e-2, 1.0, 1e2, 1e3, 1e4, 1e5, 1e6] {
            for w in [1.01, 2.0, 10.0, 100.0] {
                let val = Atmosphere::default().valencia(&eos, 1e-12);
                let (mut ep, mut eu, mut c) = (vec![], vec![], [0usize; 4]);
                for i in 0..3000 {
                    let rho = r.l(1e-6, 1e-2);
                    let ye = 0.2;
                    // the table's temperatures: eps = a T e^Ye from 1e-6 to 0.1
                    let p = rho * r.l(1e-4, if eos.is_tabulated() { 0.05 } else { 1.0 });
                    let lt = if eos.is_tabulated() { (p / ((g - 1.0) * rho) / (ag * (ye as f64).exp())).ln() } else { 0.0 };
                    let v0 = (1.0 - 1.0 / (w * w) as f64).sqrt();
                    let (v, b) = (dir(&mut r).map(|x| x * v0), dir(&mut r).map(|x| x * (s * rho).sqrt()));
                    let q = [rho, v[0], v[1], v[2], p];
                    let vs = val.with_state(ye, lt, ye, lt);
                    let u = vs.to_cons_mhd(&m, &q, &b);
                    let mut o = [0.0; 6];
                    match vs.to_prim_mhd_t(&m, &u, &b, &q, None) {
                        Err(_) => { c[0] += 1; o[5] = 1.0; }
                        Ok((z, _, _)) if z[0] == 1e-12 => { c[1] += 1; o[5] = 2.0; }
                        Ok((z, _, _)) => {
                            let e = (z[4] / p - 1.0).abs();
                            ep.push(e);
                            let w1 = 1.0 / (1.0 - z[1] * z[1] - z[2] * z[2] - z[3] * z[3]).sqrt();
                            eu.push((0..3).map(|k| (w1 * z[1 + k] - w * v[k]).abs()).fold(0.0, f64::max) / (w * v0));
                            if !(e <= 0.01) { c[2] += 1; }
                            if !(e <= 1.0) { c[3] += 1; }
                            o[..5].copy_from_slice(&z);
                        }
                    }
                    if i < 60 && !eos.is_tabulated() {
                        dump.extend_from_slice(&[s, w]);
                        dump.extend_from_slice(&q);
                        dump.extend_from_slice(&b);
                        dump.extend_from_slice(&u);
                        dump.extend_from_slice(&o);
                    }
                }
                let f = |v: &mut Vec<f64>| { v.sort_by(|a, b| a.total_cmp(b)); if v.is_empty() { [f64::NAN; 3] } else { [v[v.len() / 2], v[v.len() * 99 / 100], v[v.len() - 1]] } };
                let (x, y) = (f(&mut ep), f(&mut eu));
                println!("{s:7.0e} {w:5} | {:.1e} {:.1e} {:.1e} | {:.1e} {:.1e} {:.1e} | {} {} {} {}", x[0], x[1], x[2], y[0], y[1], y[2], c[0], c[1], c[2], c[3]);
            }
        }
    }
    write(&a[0], &dump);
    // states no gas has: what comes back, without and with the limits of a run file's defaults
    for (lname, lim) in [("without limits", None), ("with the run files' limits (W <= 10)", Some(MhdParams::new(1.0))), ("with w_max = 0 (none)", Some(MhdParams { w_max: f64::INFINITY, ..MhdParams::new(1.0) }))] {
        let (mut c, mut k, mut shown) = ([0usize; 5], [0usize; 4], 0);
        let val = Atmosphere::default().valencia(&gl, 1e-12);
        let mut r = Rng(77);
        for _ in 0..200000 {
            let d = r.l(1e-9, 1e-1);
            let (s, b) = (r.l(1e-8, 1e8) * d, (r.l(1e-8, 1e8) * d).sqrt());
            let (sv, bv) = (dir(&mut r).map(|x| x * s), dir(&mut r).map(|x| x * b));
            let u = [d, sv[0], sv[1], sv[2], r.l(1e-8, 1e8) * d];
            match std::panic::catch_unwind(|| val.to_prim_mhd_t(&m, &u, &bv, &[d, 0.0, 0.0, 0.0, d], lim.as_ref())) {
                Err(_) => c[0] += 1,
                Ok(Err(_)) => c[1] += 1,
                Ok(Ok((q, _, _))) => {
                    let v2 = q[1] * q[1] + q[2] * q[2] + q[3] * q[3];
                    let bad = [!q.iter().all(|x| x.is_finite()), !(v2 < 1.0), !(q[0] > 0.0), !(q[4] > 0.0)];
                    if bad.iter().any(|x| *x) {
                        c[2] += 1;
                        for i in 0..4 { k[i] += bad[i] as usize; }
                        if shown < 3 { shown += 1; println!("   e.g. U = {u:?}, B = {bv:?} -> q = {q:?}, v^2 - 1 = {:.2e}", v2 - 1.0); }
                    } else if q[0] == 1e-12 { c[3] += 1; } else { c[4] += 1; }
                }
            }
        }
        println!("200000 random conserved states {lname} (most of no gas): panics {}, refused {}, broken primitives {} (not finite {}, v >= 1 {}, rho <= 0 {}, p <= 0 {}), atmosphere {}, accepted {}", c[0], c[1], c[2], k[0], k[1], k[2], k[3], c[3], c[4]);
    }
    // the rest mass that the cap and the resets take, and what the budget says
    let mut ft = crate::table::tree(gl, 17, |_| [1e-3, 0.0, 0.0, 0.0, 1e-4]).unwrap();
    ft.enable_mhd(MhdParams::new(1.0), |x, _| [0.0, 0.0, 0.1 * x[0]]).unwrap();
    let f = &mut ft.fluids[0][0];
    let (c1, c2) = (f.cell_at([0.05, 0.05, 0.05]).unwrap(), f.cell_at([-0.3, 0.05, 0.05]).unwrap());
    f.u[c1] = f.val().to_cons_mhd(&f.metric[c1].clone(), &[1e-3, 0.0, 0.0, (1.0f64 - 1.0 / 400.0).sqrt(), 1e-4], &f.bc[c1].clone());
    f.u[c2] = [5e-7, 0.0, 0.0, 0.0, 1e-3];
    let before = (f.u[c1], f.u[c2]);
    let res = f.update_primitives();
    println!("update_primitives: {res:?}; cell with W = 20: D {:.4e} -> {:.4e}, tau {:.4e} -> {:.4e} (B^2 = {:.1e}); thin cell with tau < B^2/2: D {:.2e} -> {:.2e}, q = {:?}", before.0[0], f.u[c1][0], before.0[4], f.u[c1][4], f.bc[c1].iter().map(|x| x * x).sum::<f64>(), before.1[0], f.u[c2][0], f.q[c2]);
    println!("budget: cells {:?}, mass {:?}", f.budget.cells, f.budget.mass);
}
