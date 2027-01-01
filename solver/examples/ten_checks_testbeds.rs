//! The "Apples with Apples" testbeds with the settings of Daverio, Dirian & Mitsou 2018 (arXiv:1810.12346), measured as
//! they measure them: once per crossing time the L∞ errors and the first two Fourier coefficients of one metric component.
//! Used by `verification/ten-checks`. Changes nothing in the solver: it starts from `testbeds::initial_grid`, steps with the solver's
//! `z4c_rhs` and stencils, and leaves out only the derivatives across the line, which vanish. At every output the right-hand side is
//! compared with `Z4cGrid::rhs` (column rhs_diff: largest difference over the largest value). conformal_gyy = max |γ̃_yy − 1|. `FULL=1` steps with `Z4cGrid::rhs` itself.
//! `PROJECT=1` (diagnosis only) sets det γ̃ = 1 and tr Ã = 0 at the start and after every step.
//! `IMPOSE=1` does it with the solver's own option, after every step (`Z4cParams::impose_algebraic_constraints`): the second judgement
//! (`verification/algebraic-constraints/SECOND_JUDGEMENT.md`).
//! `RICCI=1` takes the metric's Γ in Z4c's Ricci tensor (`Z4cParams::ricci_gamma`, `verification/published-ricci/PLAN.md`).
//! `NOISE=0.1` scales the noise of robust-stability by this factor.
//! `NOISE_SEED=1` draws another sample of that noise, of the same size and in the same fields (`verification/new-checks-0.15/PLAN.md`).
//! `NOISE_ADM=1` draws a sample (1, 2, …) that lies in the metric, the extrinsic curvature and the lapse only, as the Einstein Toolkit can put it; the evolved fields
//! follow from them, and linf_g is then the largest error of all six components of the metric (`verification/side-by-side/standard-waves/PLAN.md`, section 12).
//! `ACROSS=5` with `NOISE_ADM`: 5 × 5 points across the line, each with noise of its own, every derivative taken, and linf_g over all points (section 14
//! there). Prints only T and linf_g, after the largest mean of K_ij. `STATE=FILE` saves the fields there at every output and goes on from them.
//!
//! `ten_checks_testbeds TEST RHO SCHEME KO KAPPA COURANT T_END GAUGE [EVERY]`, GAUGE = specified | puncture | puncture-ch | algebraic
//! (algebraic: α = √g_xx at every stage, zero shift, for expanding Gowdy). CSV on standard output.
use roemer_core::spacetime::testbeds::{initial_grid, measure, Testbed, TestbedGauge};
use roemer_core::spacetime::z4c::{advect_upwind4, z4c_rhs, Formulation, RicciGamma, Z4cDerivs, Z4cMatter, Z4cParams, Z4C_FIELDS as F, Z_ALPHA, Z_AT, Z_BETA, Z_CHI, Z_GAM, Z_GT, Z_KHAT, Z_THETA};
use roemer_core::spacetime::z4c_grid::Z4cGrid;
use std::f64::consts::PI;

#[derive(Clone, Copy, PartialEq)]
enum Slicing {
    Evolved,
    Exact,
    Algebraic,
}

fn set_lapse(g: &mut Z4cGrid, test: Testbed, t: f64, s: Slicing) {
    if s == Slicing::Evolved {
        return;
    }
    for ix in 0..g.dims()[0] {
        let x = g.point(ix, 0, 0)[0];
        let b = g.index(ix, 0, 0);
        let u = g.raw_mut();
        u[b + Z_ALPHA] = if s == Slicing::Exact { test.exact(x, t).2 } else { (u[b + Z_GT] / u[b + Z_CHI]).sqrt() };
    }
}

/// `Z4cGrid::rhs` for data that depend on x only.
fn rhs_line(g: &Z4cGrid, p: &Z4cParams, ko: f64, out: &mut [f64]) {
    let (n, h, data) = (g.dims()[0], g.h(), g.raw());
    let matter = Z4cMatter::default();
    for ix in 0..n {
        let base: [usize; 7] = std::array::from_fn(|k| (ix + n + k - 3) % n * F);
        let at = |k: isize, f: usize| data[base[(k + 3) as usize] + f];
        let d1 = |f: usize| (-at(2, f) + 8.0 * at(1, f) - 8.0 * at(-1, f) + at(-2, f)) / (12.0 * h);
        let d2 = |f: usize| (-at(2, f) + 16.0 * at(1, f) - 30.0 * at(0, f) + 16.0 * at(-1, f) - at(-2, f)) / (12.0 * h * h);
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
        if u[Z_BETA] != 0.0 {
            for (f, a) in adv.iter_mut().enumerate() {
                *a = advect_upwind4(|k| at(k, f), u[Z_BETA], h);
            }
        }
        let r = z4c_rhs(&u, &d, &adv, &matter, p);
        for f in 0..F {
            let diss = at(3, f) - 6.0 * at(2, f) + 15.0 * at(1, f) - 20.0 * at(0, f) + 15.0 * at(-1, f) - 6.0 * at(-2, f) + at(-3, f);
            out[ix * F + f] = r[f] + ko / (64.0 * h) * diss;
        }
    }
}

struct Stepper {
    full: bool,
    y0: Vec<f64>,
    k: Vec<f64>,
    acc: Vec<f64>,
}

impl Stepper {
    /// One step of the classical Runge–Kutta method, as `Z4cGrid::step_rk4`.
    #[allow(clippy::too_many_arguments)]
    fn step(&mut self, g: &mut Z4cGrid, test: Testbed, t: f64, dt: f64, p: &Z4cParams, ko: f64, s: Slicing) {
        if self.full && s == Slicing::Evolved {
            g.step_rk4(dt, p, ko);
            return;
        }
        self.y0.copy_from_slice(g.raw());
        self.acc.fill(0.0);
        for (c, w, next) in [(0.0, 1.0, 0.5), (0.5, 2.0, 0.5), (0.5, 2.0, 1.0), (1.0, 1.0, 0.0)] {
            set_lapse(g, test, t + c * dt, s);
            if self.full {
                self.k = g.rhs(p, ko);
            } else {
                rhs_line(g, p, ko, &mut self.k);
            }
            self.acc.iter_mut().zip(&self.k).for_each(|(a, k)| *a += w * k);
            if next > 0.0 {
                g.raw_mut().iter_mut().zip(&self.y0).zip(&self.k).for_each(|((v, y), k)| *v = y + next * dt * k);
            }
        }
        g.raw_mut().iter_mut().zip(&self.y0).zip(&self.acc).for_each(|((v, y), a)| *v = y + dt / 6.0 * a);
        g.end_step(p);
        set_lapse(g, test, t + dt, s);
    }
}

/// det γ̃ = 1 and tr Ã = 0 at every point.
fn project(g: &mut Z4cGrid) {
    for u in g.raw_mut().chunks_mut(F) {
        let m: [f64; 6] = std::array::from_fn(|c| u[Z_GT + c]);
        let cof = [m[3] * m[5] - m[4] * m[4], m[2] * m[4] - m[1] * m[5], m[1] * m[4] - m[2] * m[3], m[0] * m[5] - m[2] * m[2], m[1] * m[2] - m[0] * m[4], m[0] * m[3] - m[1] * m[1]];
        let det = m[0] * cof[0] + m[1] * cof[1] + m[2] * cof[2];
        let w = [1.0, 2.0, 2.0, 1.0, 2.0, 1.0];
        let tr: f64 = (0..6).map(|c| w[c] * cof[c] * u[Z_AT + c]).sum::<f64>() / det;
        for c in 0..6 {
            u[Z_AT + c] -= m[c] * tr / 3.0;
            u[Z_GT + c] *= det.powf(-1.0 / 3.0);
        }
    }
}

/// Flat space with a new sample of the noise of `initial_grid`: uniform in (−a, a), a = 10⁻¹⁰/ρ², in every field but the shift.
fn new_noise(g: &mut Z4cGrid, rho: usize, seed: u64) {
    let amp = 1e-10 / (rho * rho) as f64;
    let mut state = seed << 8 | rho as u64;
    for (i, v) in g.raw_mut().iter_mut().enumerate() {
        let z = splitmix(&mut state);
        let f = i % F;
        if (Z_BETA..Z_BETA + 3).contains(&f) {
            continue;
        }
        let flat = [Z_CHI, Z_GT, Z_GT + 3, Z_GT + 5, Z_ALPHA].contains(&f) as u8 as f64;
        *v = flat + amp * z;
    }
}

/// Flat space with noise, uniform in (−a, a) with a = 10⁻¹⁰/ρ², in g_ij, K_ij and α.
fn adm_noise(g: &mut Z4cGrid, rho: usize, seed: u64) {
    let amp = 1e-10 / (rho * rho) as f64;
    let (first, n) = (g.point(0, 0, 0)[0], g.dims()[0]);
    let mut state = seed << 8 | rho as u64;
    let noise: Vec<[f64; 13]> = (0..n).map(|_| std::array::from_fn(|_| amp * splitmix(&mut state))).collect();
    g.fill_from_adm(|x| {
        let q = &noise[((x[0] - first) * n as f64).round() as usize];
        let flat = [1.0, 0.0, 0.0, 1.0, 0.0, 1.0];
        (std::array::from_fn(|c| flat[c] + q[c]), std::array::from_fn(|c| q[6 + c]), 1.0 + q[12], [0.0; 3])
    });
}

/// The noise of [`adm_noise`] with `m` × `m` points across the line, stepped with the solver's own step. The line lies along z, where the solver
/// takes many points at once; for m = 1 it is the problem of [`adm_noise`] with the axes x, y, z named z, x, y.
#[allow(clippy::too_many_arguments)]
fn noise_across(m: usize, rho: usize, seed: u64, params: &Z4cParams, ko: f64, courant: f64, t_end: f64, every: f64) {
    const FLAT: [f64; 6] = [1.0, 0.0, 0.0, 1.0, 0.0, 1.0];
    let n = 50 * rho;
    let mut g = Z4cGrid::new_box([m, m, n], 1.0 / n as f64);
    let amp = 1e-10 / (rho * rho) as f64;
    let mut state = seed << 8 | rho as u64;
    let noise: Vec<[f64; 13]> = (0..n * m * m).map(|_| std::array::from_fn(|_| amp * splitmix(&mut state))).collect();
    // where the components xx, xy, xz, yy, yz, zz of the line along x stand when it lies along z
    const TURNED: [usize; 6] = [5, 2, 4, 0, 1, 3];
    g.fill_from_adm(|x| {
        let [ix, iy, iz] = x.map(|v| (v * n as f64).round() as usize);
        let q = &noise[(iz * m + ix) * m + iy];
        let (mut metric, mut curvature) = (FLAT, [0.0; 6]);
        for (c, &to) in TURNED.iter().enumerate() {
            metric[to] += q[c];
            curvature[to] = q[6 + c];
        }
        (metric, curvature, 1.0 + q[12], [0.0; 3])
    });
    // K_ij = (Ã_ij + γ̃_ij K/3)/χ, with Θ = 0 at the start
    let mean = |c: usize| g.raw().chunks(F).map(|u| (u[Z_AT + c] + u[Z_GT + c] * u[Z_KHAT] / 3.0) / u[Z_CHI]).sum::<f64>() / (n * m * m) as f64;
    println!("# mean_K {:e}", (0..6).fold(0.0f64, |w, c| w.max(mean(c).abs())));
    println!("T,linf_g");
    let file = std::env::var("STATE").ok();
    let mut done = 0;
    if let Some(bytes) = file.as_ref().and_then(|f| std::fs::read(f).ok()) {
        let numbers: Vec<f64> = bytes.chunks_exact(8).map(|b| f64::from_le_bytes(b.try_into().unwrap())).collect();
        assert_eq!(numbers.len(), g.raw().len() + 1, "the saved fields are those of another run");
        done = numbers[0] as usize;
        g.raw_mut().copy_from_slice(&numbers[1..]);
    }
    let dt = courant / n as f64;
    let per_out = (every / dt).round() as usize;
    for out in done..=(t_end / every).round() as usize {
        if out > done {
            (0..per_out).for_each(|_| g.step_rk4(dt, params, ko));
        }
        let linf = g.raw().chunks(F).flat_map(|u| (0..6).map(move |c| (u[Z_GT + c] / u[Z_CHI] - FLAT[c]).abs())).fold(0.0f64, |w, e| if e.is_nan() { e } else { w.max(e) });
        println!("{},{linf:e}", (out * per_out) as f64 * dt);
        if let Some(f) = &file {
            let bytes: Vec<u8> = std::iter::once(&(out as f64)).chain(g.raw()).flat_map(|v| v.to_le_bytes()).collect();
            let part = format!("{f}.part");
            std::fs::write(&part, bytes).and_then(|()| std::fs::rename(&part, f)).expect("STATE");
        }
    }
}

/// The next number in (−1, 1) of the splitmix64 sequence: neighbouring seeds give unrelated numbers.
fn splitmix(state: &mut u64) -> f64 {
    *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^= z >> 31;
    2.0 * (z >> 11) as f64 / (1u64 << 53) as f64 - 1.0
}

/// F_k = (1/N) Σ v_n e^{−2πik x_n}, k = 0 (real) and 1.
fn fourier(g: &Z4cGrid, v: &[f64]) -> (f64, f64, f64) {
    let n = v.len() as f64;
    let (mut f0, mut re, mut im) = (0.0, 0.0, 0.0);
    for (ix, v) in v.iter().enumerate() {
        let ph = 2.0 * PI * g.point(ix, 0, 0)[0];
        f0 += v / n;
        re += v * ph.cos() / n;
        im -= v * ph.sin() / n;
    }
    (f0, re, im)
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    assert!(a.len() >= 8, "usage: TEST RHO SCHEME KO KAPPA COURANT T_END GAUGE [EVERY]");
    let num = |i: usize| a[i].parse::<f64>().unwrap();
    let test = Testbed::parse(&a[0]).expect("unknown test");
    let rho: usize = a[1].parse().unwrap();
    let scheme = match a[2].as_str() {
        "z4c" => Formulation::Z4c,
        "ccz4" => Formulation::Ccz4,
        s => panic!("unknown scheme {s}"),
    };
    let (ko, kappa, courant, t_end) = (num(3), num(4), num(5), num(6));
    let every = if a.len() > 8 { num(8) } else { 1.0 };
    let (gauge, slicing) = match a[7].as_str() {
        "algebraic" => (TestbedGauge::Specified, Slicing::Algebraic),
        s => {
            let g = TestbedGauge::parse(s).expect("unknown gauge");
            (g, if test == Testbed::GowdyExpanding && g == TestbedGauge::Specified { Slicing::Exact } else { Slicing::Evolved })
        }
    };
    let params = test.params(kappa, gauge).with_formulation(scheme).with_impose_algebraic_constraints(std::env::var("IMPOSE").is_ok()).with_ricci_gamma(if std::env::var("RICCI").is_ok() { RicciGamma::FromMetric } else { RicciGamma::Evolved });
    if let Ok(m) = std::env::var("ACROSS") {
        assert_eq!(test, Testbed::RobustStability, "ACROSS is for robust-stability");
        let seed = std::env::var("NOISE_ADM").ok().and_then(|s| s.parse().ok()).expect("ACROSS needs NOISE_ADM");
        noise_across(m.parse().expect("ACROSS"), rho, seed, &params, ko, courant, t_end, every);
        return;
    }
    let mut g = initial_grid(test, rho);
    if let Ok(s) = std::env::var("NOISE_SEED") {
        assert_eq!(test, Testbed::RobustStability, "NOISE_SEED is for robust-stability");
        let seed: u64 = s.parse().expect("NOISE_SEED");
        new_noise(&mut g, rho, seed);
    }
    let adm = std::env::var("NOISE_ADM").ok();
    if let Some(s) = &adm {
        assert_eq!(test, Testbed::RobustStability, "NOISE_ADM is for robust-stability");
        adm_noise(&mut g, rho, s.parse().expect("NOISE_ADM"));
    }
    if let Ok(s) = std::env::var("NOISE") {
        assert_eq!(test, Testbed::RobustStability, "NOISE is for robust-stability");
        let s: f64 = s.parse().expect("NOISE");
        for (i, v) in g.raw_mut().iter_mut().enumerate() {
            let flat = [Z_CHI, Z_GT, Z_GT + 3, Z_GT + 5, Z_ALPHA].contains(&(i % F)) as u8 as f64;
            *v = flat + s * (*v - flat);
        }
    }
    let n = g.dims()[0];
    let len = g.raw().len();
    assert_eq!(len, n * F);
    let mut stepper = Stepper { full: std::env::var("FULL").is_ok(), y0: vec![0.0; len], k: vec![0.0; len], acc: vec![0.0; len] };
    let projected = std::env::var("PROJECT").is_ok();
    let dt = courant / n as f64;
    let per_out = (every / dt).round() as usize;
    // the component looked at: g_yy for the linear wave (g_xx does not change), g_xx for the others
    let (c, amplitude) = match test {
        Testbed::LinearWave => (3, 1e-8),
        Testbed::GaugeWave { amplitude } | Testbed::ShiftedGaugeWave { amplitude } => (0, amplitude),
        _ => (0, 1.0),
    };
    println!("T,phase,dF1,F0_over_A,linf_g,rel_g,linf_gtt,alpha_min,alpha_max,H_linf,H_l2,rhs_diff,conformal_gyy");
    let (mut last, mut turns) = (0.0f64, 0.0f64);
    for out in 0..=(t_end / every).round() as usize {
        let t = (out * per_out) as f64 * dt;
        if out > 0 {
            for k in 0..per_out {
                if projected {
                    project(&mut g);
                }
                stepper.step(&mut g, test, ((out - 1) * per_out + k) as f64 * dt, dt, &params, ko, slicing);
            }
        }
        if !g.raw().iter().all(|v| v.is_finite()) {
            println!("# crash: non-finite at T = {t}");
            return;
        }
        let (mut num, mut exact) = (vec![0.0; n], vec![0.0; n]);
        let (mut linf, mut rel, mut linf_tt) = (0.0f64, 0.0f64, 0.0f64);
        for ix in 0..n {
            let (ge, _, ae, be) = test.exact(g.point(ix, 0, 0)[0], t);
            let chi = g.get(ix, 0, 0, Z_CHI);
            let v = g.get(ix, 0, 0, Z_GT + c) / chi;
            (num[ix], exact[ix]) = (v - 1.0, ge[c] - 1.0);
            linf = linf.max((v - ge[c]).abs());
            if adm.is_some() {
                linf = (0..6).fold(linf, |m, c| m.max((g.get(ix, 0, 0, Z_GT + c) / chi - ge[c]).abs()));
            }
            rel = rel.max((v / ge[c] - 1.0).abs());
            let gtt = |al: f64, gxx: f64, bx: f64| -al * al + gxx * bx * bx;
            let tt = gtt(g.get(ix, 0, 0, Z_ALPHA), g.get(ix, 0, 0, Z_GT) / chi, g.get(ix, 0, 0, Z_BETA));
            linf_tt = linf_tt.max((tt - gtt(ae, ge[0], be[0])).abs());
        }
        let ((f0, re, im), (_, er, ei)) = (fourier(&g, &num), fourier(&g, &exact));
        // arg(F1 / F1 exact), continued from one output to the next; minus as in the paper: negative = the wave lags
        let phase = -(im * er - re * ei).atan2(re * er + im * ei);
        if phase - last > PI {
            turns -= 1.0;
        } else if phase - last < -PI {
            turns += 1.0;
        }
        last = phase;
        let df1 = (re.hypot(im) / er.hypot(ei) - 1.0).abs();
        let m = measure(test, &g, t);
        let full = g.rhs(&params, ko);
        rhs_line(&g, &params, ko, &mut stepper.k);
        let largest = full.iter().fold(0.0f64, |m, v| m.max(v.abs()));
        let diff = full.iter().zip(&stepper.k).fold(0.0f64, |m, (a, b)| m.max((a - b).abs()));
        println!(
            "{t},{:e},{df1:e},{:e},{linf:e},{rel:e},{linf_tt:e},{:.12},{:.12},{:e},{:e},{:e},{:e}",
            phase + 2.0 * PI * turns,
            f0.abs() / amplitude,
            m.alpha_min,
            m.alpha_max,
            m.hamiltonian_linf,
            m.hamiltonian_l2,
            diff / largest,
            (0..n).fold(0.0f64, |w, ix| w.max((g.get(ix, 0, 0, Z_GT + 3) - 1.0).abs()))
        );
    }
}
