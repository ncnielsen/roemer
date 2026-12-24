//! Diagnosis of the failed rows of `verification/ten-checks` (see `DIAGNOSIS.md` there): the testbeds on a line of points, stepped with the
//! solver's own pointwise right-hand sides, with one difference of set-up from the papers switched on at a time. Not a product: the judged
//! program is `ten_checks_testbeds`, and with no switch this one repeats it.
//!
//! `ten_checks_diagnosis TEST RHO SCHEME KO KAPPA COURANT T_END GAUGE [KEY=VALUE ...]`
//! - SCHEME: z4c | ccz4 | d18 (the system of Daverio, Dirian & Mitsou 2018 with (s, c) = (1, 0), which they call Z4c)
//! - GAUGE: specified | puncture-ch | log-zero (1+log slicing, zero shift) | harmonic (slicing and shift) | algebraic
//! - eta=2 (puncture-ch); order=4 or 2 (all stencils); diss=6 (σ/64) or 4 (Cao & Hilditch 2012: −σ dx³ (D₊D₋)², no 1/16)
//! - project=none | step (det γ̃ = 1, tr Ã = 0 after a step) | trace (tr Ã = 0 after every substep) | both (det and trace after every substep)
//! - ktheta=2 (Θ damped at ktheta·κα); kgam=1 (factor on the damping of Γ̂); kscale=alpha | none (κ/α in place of κ, by dividing here) | option (the same with the solver's own
//!   `divide_by_lapse`); ric=metric (the solver's own `ricci_gamma = "from-metric"`)
//! - theta=kept | zero (Θ = 0 after every step, K = K̂ + 2Θ unchanged) | zero-khat (the same with K̂ unchanged); kkeep=1 (d18: `ktheta` leaves K unchanged, as for ccz4)
//! - gdiv=1 (d18 only: Γ̃ from differences of the inverse metric in place of the contracted Christoffel symbols)
//! - gam=grid | exact | zero (Γ̂ at the start: differences, exact derivative, 0); every=1; dump=T,T,... (profiles, lines starting with "P")
use numerical_relativity::spacetime::testbeds::{initial_grid, measure, Testbed, TestbedGauge};
use numerical_relativity::spacetime::z4c::{
    advect_upwind4, z4_sc_rhs, z4c_rhs, DriverCoefficient, Formulation, Gauge, Lapse, RicciGamma, Shift, Z4cDerivs, Z4cMatter, Z4cParams, Z4C_FIELDS as F, Z_ALPHA, Z_AT, Z_BETA, Z_CHI, Z_GAM, Z_GT, Z_KHAT,
    Z_THETA,
};
use numerical_relativity::spacetime::z4c_grid::Z4cGrid;

#[derive(Clone, Copy, PartialEq)]
enum Project {
    None,
    Step,
    Trace,
    Both,
}

struct Setup {
    test: Testbed,
    p: Z4cParams,
    d18: bool,
    ko: f64,
    order: usize,
    diss: usize,
    project: Project,
    /// Θ = 0 after every step, with this share of 2Θ added to K̂ (1: K kept, 0: K̂ kept).
    zero_theta: Option<f64>,
    /// The extra damping of Θ keeps K in D18's system too.
    keep_k: bool,
    ktheta: f64,
    kgam: f64,
    kscale_alpha: bool,
    algebraic: bool,
    exact_lapse: bool,
    gdiv: bool,
}

impl Setup {
    fn set_lapse(&self, g: &mut Z4cGrid, t: f64) {
        if !(self.algebraic || self.exact_lapse) {
            return;
        }
        for ix in 0..g.dims()[0] {
            let x = g.point(ix, 0, 0)[0];
            let b = g.index(ix, 0, 0);
            let u = g.raw_mut();
            u[b + Z_ALPHA] = if self.exact_lapse { self.test.exact(x, t).2 } else { (u[b + Z_GT] / u[b + Z_CHI]).sqrt() };
        }
    }

    fn rhs(&self, g: &Z4cGrid, out: &mut [f64]) {
        let (n, h, data) = (g.dims()[0], g.h(), g.raw());
        let matter = Z4cMatter::default();
        for ix in 0..n {
            let base: [usize; 7] = std::array::from_fn(|k| (ix + n + k - 3) % n * F);
            let at = |k: isize, f: usize| data[base[(k + 3) as usize] + f];
            let d1 = |f: usize| {
                if self.order == 4 {
                    (-at(2, f) + 8.0 * at(1, f) - 8.0 * at(-1, f) + at(-2, f)) / (12.0 * h)
                } else {
                    (at(1, f) - at(-1, f)) / (2.0 * h)
                }
            };
            let d2 = |f: usize| {
                if self.order == 4 {
                    (-at(2, f) + 16.0 * at(1, f) - 30.0 * at(0, f) + 16.0 * at(-1, f) - at(-2, f)) / (12.0 * h * h)
                } else {
                    (at(1, f) - 2.0 * at(0, f) + at(-1, f)) / (h * h)
                }
            };
            let mut u = [0.0; F];
            u.copy_from_slice(&data[ix * F..(ix + 1) * F]);
            let mut d = Z4cDerivs::default();
            d.dchi[0] = d1(Z_CHI);
            d.dkhat[0] = d1(Z_KHAT);
            d.dtheta[0] = d1(Z_THETA);
            d.dalpha[0] = d1(Z_ALPHA);
            d.ddchi[0] = d2(Z_CHI);
            d.ddalpha[0] = d2(Z_ALPHA);
            for c in 0..6 {
                d.dgt[0][c] = d1(Z_GT + c);
                d.ddgt[0][c] = d2(Z_GT + c);
            }
            for i in 0..3 {
                d.dgam[0][i] = d1(Z_GAM + i);
                d.dbeta[0][i] = d1(Z_BETA + i);
                d.ddbeta[0][i] = d2(Z_BETA + i);
            }
            let mut adv = [0.0; F];
            let b = u[Z_BETA];
            if b != 0.0 {
                for (f, a) in adv.iter_mut().enumerate() {
                    *a = if self.order == 4 {
                        advect_upwind4(|k| at(k, f), b, h)
                    } else {
                        let s: isize = if b > 0.0 { 1 } else { -1 };
                        b * s as f64 * (-3.0 * at(0, f) + 4.0 * at(s, f) - at(2 * s, f)) / (2.0 * h)
                    };
                }
            }
            let mut p = self.p;
            if !self.kscale_alpha {
                p.damping.kappa1 /= u[Z_ALPHA];
            }
            let mut r = if self.d18 { z4_sc_rhs(&u, &d, &adv, &matter, &p) } else { z4c_rhs(&u, &d, &adv, &matter, &p) };
            let ak = u[Z_ALPHA] * p.damping.kappa1;
            let ccz4 = p.formulation == Formulation::Ccz4;
            // damping of Θ at ktheta·κα; K̂ = K − 2Θ, so for CCZ4 (whose K keeps its own damping) K̂ takes −2 of the change
            let dt = (2.0 - self.ktheta) * ak * u[Z_THETA];
            r[Z_THETA] += dt;
            if ccz4 || self.keep_k {
                r[Z_KHAT] -= 2.0 * dt;
            }
            // damping of Γ̂ times kgam: the solver has −2ακ(Γ̂ − Γ̃) for Z4c, −ακ(Γ̂ − Γ̃) for CCZ4, none for d18
            if self.kgam != 1.0 && !self.d18 {
                r[Z_GAM] += (1.0 - self.kgam) * ak * if ccz4 { 1.0 } else { 2.0 } * (u[Z_GAM] - gamma_d(&u, &d));
            }
            if self.gdiv && self.d18 {
                // Γ̃^x = −∂_x γ̃^xx by differences of the inverse metric, wherever D18's system with c = 0 has Γ̃ (diagonal metric, x only)
                let inv = |k: isize| 1.0 / at(k, Z_GT);
                let div = -(-inv(2) + 8.0 * inv(1) - 8.0 * inv(-1) + inv(-2)) / (12.0 * h);
                let e = div - gamma_d(&u, &d);
                let (chi, al, dchi, dal) = (u[Z_CHI], u[Z_ALPHA], d.dchi[0], d.dalpha[0]);
                let diag = [0, 3, 5];
                let ric = diag.map(|c| e * (0.5 * chi * d.dgt[0][c] - 0.5 * u[Z_GT + c] * dchi));
                let tr: f64 = (0..3).map(|i| ric[i] / u[Z_GT + diag[i]]).sum();
                r[Z_THETA] += 0.5 * al * tr - 0.5 * e * (al * dchi - chi * dal);
                r[Z_KHAT] += chi * e * dal;
                for i in 0..3 {
                    r[Z_AT + diag[i]] += al * (ric[i] - u[Z_GT + diag[i]] * tr / 3.0);
                }
            }
            for f in 0..F {
                let diss = if self.diss == 6 {
                    self.ko / (64.0 * h) * (at(3, f) - 6.0 * at(2, f) + 15.0 * at(1, f) - 20.0 * at(0, f) + 15.0 * at(-1, f) - 6.0 * at(-2, f) + at(-3, f))
                } else {
                    -self.ko / h * (at(2, f) - 4.0 * at(1, f) + 6.0 * at(0, f) - 4.0 * at(-1, f) + at(-2, f))
                };
                out[ix * F + f] = r[f] + diss;
            }
        }
    }

    fn step(&self, g: &mut Z4cGrid, t: f64, dt: f64, w: &mut [Vec<f64>; 3]) {
        let [y0, k, acc] = w;
        y0.copy_from_slice(g.raw());
        acc.fill(0.0);
        for (c, wt, next) in [(0.0, 1.0, 0.5), (0.5, 2.0, 0.5), (0.5, 2.0, 1.0), (1.0, 1.0, 0.0)] {
            self.set_lapse(g, t + c * dt);
            self.rhs(g, k);
            acc.iter_mut().zip(k.iter()).for_each(|(a, k)| *a += wt * k);
            if next > 0.0 {
                g.raw_mut().iter_mut().zip(y0.iter()).zip(k.iter()).for_each(|((v, y), k)| *v = y + next * dt * k);
                match self.project {
                    Project::Trace => project(g, false),
                    Project::Both => project(g, true),
                    _ => {}
                }
            }
        }
        g.raw_mut().iter_mut().zip(y0.iter()).zip(acc.iter()).for_each(|((v, y), a)| *v = y + dt / 6.0 * a);
        match self.project {
            Project::Trace => project(g, false),
            Project::Both | Project::Step => project(g, true),
            Project::None => {}
        }
        if let Some(share) = self.zero_theta {
            for u in g.raw_mut().chunks_mut(F) {
                u[Z_KHAT] += share * 2.0 * u[Z_THETA];
                u[Z_THETA] = 0.0;
            }
        }
        self.set_lapse(g, t + dt);
    }
}

/// Γ̃^x = γ̃^jk Γ̃^x_jk for a diagonal metric that depends on x only.
fn gamma_d(u: &[f64; F], d: &Z4cDerivs) -> f64 {
    let (xx, yy, zz) = (u[Z_GT], u[Z_GT + 3], u[Z_GT + 5]);
    (d.dgt[0][0] / xx - d.dgt[0][3] / yy - d.dgt[0][5] / zz) / (2.0 * xx)
}

/// tr Ã and det γ̃ of one point.
fn algebraic(u: &[f64]) -> (f64, f64, [f64; 6]) {
    let m: [f64; 6] = std::array::from_fn(|c| u[Z_GT + c]);
    let cof = [m[3] * m[5] - m[4] * m[4], m[2] * m[4] - m[1] * m[5], m[1] * m[4] - m[2] * m[3], m[0] * m[5] - m[2] * m[2], m[1] * m[2] - m[0] * m[4], m[0] * m[3] - m[1] * m[1]];
    let det = m[0] * cof[0] + m[1] * cof[1] + m[2] * cof[2];
    let w = [1.0, 2.0, 2.0, 1.0, 2.0, 1.0];
    ((0..6).map(|c| w[c] * cof[c] * u[Z_AT + c]).sum::<f64>() / det, det, m)
}

fn project(g: &mut Z4cGrid, with_det: bool) {
    for u in g.raw_mut().chunks_mut(F) {
        let (tr, det, m) = algebraic(u);
        for c in 0..6 {
            u[Z_AT + c] -= m[c] * tr / 3.0;
            if with_det {
                u[Z_GT + c] *= det.powf(-1.0 / 3.0);
            }
        }
    }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    assert!(a.len() >= 8, "usage: TEST RHO SCHEME KO KAPPA COURANT T_END GAUGE [KEY=VALUE ...]");
    let num = |i: usize| a[i].parse::<f64>().unwrap();
    let known = ["eta", "order", "diss", "project", "ktheta", "kgam", "kscale", "gam", "every", "dump", "gdiv", "theta", "kkeep", "ric"];
    for s in &a[8..] {
        assert!(s.split_once('=').is_some_and(|(k, _)| known.contains(&k)), "unknown switch {s}");
    }
    let key = |k: &str, d: &str| -> String { a[8..].iter().filter_map(|s| s.split_once('=')).find(|(q, _)| *q == k).map_or(d.into(), |(_, v)| v.into()) };
    let keyf = |k: &str, d: &str| key(k, d).parse::<f64>().unwrap();
    let test = Testbed::parse(&a[0]).expect("unknown test");
    let rho: usize = a[1].parse().unwrap();
    let (scheme, d18) = match a[2].as_str() {
        "z4c" => (Formulation::Z4c, false),
        "ccz4" => (Formulation::Ccz4, false),
        "d18" => (Formulation::Z4c, true),
        s => panic!("unknown scheme {s}"),
    };
    let one_log = |shift| Gauge { lapse: Lapse::OnePlusLog, shift };
    let gauge = match a[7].as_str() {
        "specified" | "algebraic" => TestbedGauge::Specified.gauge(test),
        "puncture-ch" => one_log(Shift::GammaDriver { eta: keyf("eta", "2"), coefficient: DriverCoefficient::One }),
        "harmonic" => Gauge::harmonic(),
        "log-zero" => one_log(Shift::Frozen),
        s => panic!("unknown gauge {s}"),
    };
    if key("kscale", "alpha") == "option" {
        assert!(key("ktheta", "2") == "2" && key("kgam", "1") == "1", "ktheta and kgam assume a damping multiplied by the lapse");
    }
    let s = Setup {
        test,
        p: Z4cParams::default().with_damping(num(4), 0.0).with_damping_divided_by_lapse(key("kscale", "alpha") == "option").with_gauge(gauge).with_formulation(scheme).with_ricci_gamma(if key("ric", "evolved") == "metric" { RicciGamma::FromMetric } else { RicciGamma::Evolved }),
        d18,
        ko: num(3),
        order: keyf("order", "4") as usize,
        diss: keyf("diss", "6") as usize,
        zero_theta: match key("theta", "kept").as_str() {
            "kept" => None,
            "zero" => Some(1.0),
            "zero-khat" => Some(0.0),
            s => panic!("unknown theta={s}"),
        },
        keep_k: key("kkeep", "0") == "1",
        project: match key("project", "none").as_str() {
            "none" => Project::None,
            "step" => Project::Step,
            "trace" => Project::Trace,
            "both" => Project::Both,
            s => panic!("unknown project={s}"),
        },
        ktheta: keyf("ktheta", "2"),
        kgam: keyf("kgam", "1"),
        kscale_alpha: key("kscale", "alpha") != "none",
        algebraic: a[7] == "algebraic",
        gdiv: key("gdiv", "0") == "1",
        exact_lapse: a[7] == "specified" && test == Testbed::GowdyExpanding,
    };
    let (courant, t_end, every) = (num(5), num(6), keyf("every", "1"));
    let mut g = initial_grid(test, rho);
    let n = g.dims()[0];
    if key("gam", "grid") == "zero" {
        for ix in 0..n {
            let b = g.index(ix, 0, 0);
            g.raw_mut()[b + Z_GAM] = 0.0;
        }
    } else if key("gam", "grid") == "exact" {
        // −∂_x γ̃^xx of the exact data, by eighth-order differences of the exact function
        let up = |x: f64| {
            let (m, ..) = test.exact(x, 0.0);
            (m[0] * m[3] * m[5]).cbrt() / m[0]
        };
        for ix in 0..n {
            let (x, e) = (g.point(ix, 0, 0)[0], 2e-3);
            let c = [4.0 / 5.0, -1.0 / 5.0, 4.0 / 105.0, -1.0 / 280.0];
            let v: f64 = (1..=4).map(|k| c[k - 1] * (up(x + k as f64 * e) - up(x - k as f64 * e)) / e).sum();
            let b = g.index(ix, 0, 0);
            g.raw_mut()[b + Z_GAM] = -v;
        }
    } else if s.order == 2 {
        let inv: Vec<f64> = (0..n).map(|ix| 1.0 / g.get(ix, 0, 0, Z_GT)).collect();
        for ix in 0..n {
            let b = g.index(ix, 0, 0);
            g.raw_mut()[b + Z_GAM] = -(inv[(ix + 1) % n] - inv[(ix + n - 1) % n]) * n as f64 / 2.0;
        }
    }
    let dt = courant / n as f64;
    let per_out = (every / dt).round() as usize;
    let dumps: Vec<f64> = key("dump", "").split(',').filter(|s| !s.is_empty()).map(|s| s.parse().unwrap()).collect();
    let mut w = [vec![0.0; n * F], vec![0.0; n * F], vec![0.0; n * F]];
    println!("T,linf_g,rel_g,alpha_min,alpha_max,gtyy_min,gtyy_max,K_mean,trA,det,Theta,Zx,H_linf");
    for out in 0..=(t_end / every).round() as usize {
        let t = (out * per_out) as f64 * dt;
        if out > 0 {
            for k in 0..per_out {
                s.step(&mut g, ((out - 1) * per_out + k) as f64 * dt, dt, &mut w);
            }
        }
        if !g.raw().iter().all(|v| v.is_finite()) {
            println!("# crash: non-finite at T = {t}");
            return;
        }
        let (mut linf, mut rel, mut tr, mut dt1, mut th, mut z, mut kmean) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0);
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for ix in 0..n {
            let mut u = [0.0; F];
            u.copy_from_slice(&g.raw()[ix * F..(ix + 1) * F]);
            let ge = test.exact(g.point(ix, 0, 0)[0], t).0[0];
            let v = u[Z_GT] / u[Z_CHI];
            linf = linf.max((v - ge).abs());
            rel = rel.max((v / ge - 1.0).abs());
            let (q, det, _) = algebraic(&u);
            tr = tr.max(q.abs());
            dt1 = dt1.max((det - 1.0).abs());
            th = th.max(u[Z_THETA].abs());
            kmean += (u[Z_KHAT] + 2.0 * u[Z_THETA]) / n as f64;
            (lo, hi) = (lo.min(u[Z_GT + 3] - 1.0), hi.max(u[Z_GT + 3] - 1.0));
            let mut d = Z4cDerivs::default();
            for c in 0..6 {
                let at = |k: usize| g.get((ix + k) % n, 0, 0, Z_GT + c);
                d.dgt[0][c] = (-at(2) + 8.0 * at(1) - 8.0 * at(n - 1) + at(n - 2)) / 12.0 * n as f64;
            }
            z = z.max(0.5 * (u[Z_GAM] - gamma_d(&u, &d)).abs());
        }
        let m = measure(test, &g, t);
        println!(
            "{t},{linf:e},{rel:e},{:.12},{:.12},{lo:e},{hi:e},{kmean:e},{tr:e},{dt1:e},{th:e},{z:e},{:e}",
            m.alpha_min, m.alpha_max, m.hamiltonian_linf
        );
        if dumps.iter().any(|q| (q - t).abs() < 0.5 * dt) {
            for ix in 0..n {
                let v = |f: usize| g.get(ix, 0, 0, f);
                println!("P,{t},{},{:e},{:e},{:e},{:e},{:e}", ix as f64 / n as f64, v(Z_GT + 3) - 1.0, v(Z_ALPHA), v(Z_KHAT) + 2.0 * v(Z_THETA), v(Z_GT) / v(Z_CHI), v(Z_BETA));
            }
        }
    }
}
