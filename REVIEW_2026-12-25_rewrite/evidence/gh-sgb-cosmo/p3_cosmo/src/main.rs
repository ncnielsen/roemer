// P3: independent checks of the cosmology module. Sub-commands: c2p | normals | zeta | spectrum | growing N H0/k | so N | sigw N EPOCH A
use numerical_relativity::spacetime::cosmology::{fluid, gw, initial, random_field as rf, run, second_order::SecondOrder, CosmoGauge, COSMO_FIELDS, cosmo_params};
use numerical_relativity::spacetime::z4c::{Formulation, Z_ALPHA, Z_AT, Z_CHI, Z_GT, Z_KHAT, Z_THETA};
use std::f64::consts::PI;
struct Rng(u64);
impl Rng {
    fn u(&mut self) -> f64 { self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; (self.0 >> 11) as f64 / (1u64 << 53) as f64 }
    fn s(&mut self, a: f64) -> f64 { a * (2.0 * self.u() - 1.0) }
}
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let f = |i: usize, d: f64| a.get(i).and_then(|s| s.parse().ok()).unwrap_or(d);
    match a[1].as_str() {
        "c2p" => c2p(),
        "normals" => normals(),
        "zeta" => zeta(),
        "spectrum" => spectrum(f(2, 12.0) as usize),
        "growing" => growing(f(2, 12.0) as usize, f(3, 5.0)),
        "so" => so(f(2, 16.0) as usize),
        "sigw" => sigw(f(2, 16.0) as usize, f(3, 10.0), f(4, 1e-4)),
        _ => panic!(),
    }
}
fn c2p() {
    let mut r = Rng(0x1234_5678_9abc_def1);
    let (mut worst, mut worst_fast, mut n) = (0.0f64, 0.0f64, 0);
    let mut tr = 0.0f64;
    while n < 200_000 {
        // a random positive-definite metric: identity + symmetric part, scaled
        let mut m = [1.0 + r.s(0.5), r.s(0.4), r.s(0.4), 1.0 + r.s(0.5), r.s(0.4), 1.0 + r.s(0.5)];
        let sc = 10f64.powf(r.s(2.0)); m.iter_mut().for_each(|v| *v *= sc);
        let det = m[0] * (m[3] * m[5] - m[4] * m[4]) - m[1] * (m[1] * m[5] - m[4] * m[2]) + m[2] * (m[1] * m[4] - m[3] * m[2]);
        if m[0] <= 0.0 || m[0] * m[3] - m[1] * m[1] <= 0.05 * sc * sc || det <= 0.05 * sc * sc * sc { continue; }
        let gi = [(m[3] * m[5] - m[4] * m[4]) / det, (m[2] * m[4] - m[1] * m[5]) / det, (m[1] * m[4] - m[2] * m[3]) / det, (m[0] * m[5] - m[2] * m[2]) / det, (m[1] * m[2] - m[0] * m[4]) / det, (m[0] * m[3] - m[1] * m[1]) / det];
        let rho = 10f64.powf(r.s(8.0));
        let d = [r.s(1.0), r.s(1.0), r.s(1.0)];
        let g = |i: usize, j: usize| m[[[0, 1, 2], [1, 3, 4], [2, 4, 5]][i][j]];
        let mut d2 = 0.0; for i in 0..3 { for j in 0..3 { d2 += g(i, j) * d[i] * d[j]; } }
        let fast = n % 2 == 1;
        let w = if fast { 1.0 - 10f64.powf(-1.0 - 5.0 * r.u()) } else { 0.9 * r.u() };
        let v = d.map(|x| x * w / d2.sqrt());
        // own conserved variables: E = (4W²-1)ρ/3, S_i = 4ρW² v_i/3
        let w2 = 1.0 / (1.0 - w * w); let sg = det.sqrt();
        let mut u = [sg * (4.0 * w2 - 1.0) * rho / 3.0, 0.0, 0.0, 0.0];
        for i in 0..3 { for j in 0..3 { u[1 + i] += sg * 4.0 * rho * w2 / 3.0 * g(i, j) * v[j]; } }
        let q = fluid::con2prim(&u, &gi, sg);
        let e = (q[0] / rho - 1.0).abs().max((0..3).map(|i| (q[1 + i] - v[i]).abs() * sc.sqrt()).fold(0.0, f64::max));
        if fast { worst_fast = worst_fast.max(e * (1.0 - w)) } else { worst = worst.max(e) }
        // trace of the stress tensor: -E + S = 0 for radiation
        let t = fluid::stress_energy(&u, &m, &gi, sg);
        tr = tr.max(((t.s - t.rho) / t.rho).abs());
        n += 1;
    }
    println!("con2prim against own E, S_i of {n} random states: v < 0.9: worst relative error {worst:.1e}; 0.9 < v < 1 - 1e-6: worst error x (1 - v) {worst_fast:.1e}; |S - E|/E (T = 0) {tr:.1e}");
}
fn normals() {
    // statistics over the drawn half-space |n| <= 40 of several seeds
    for seed in [1u64, 2, 7, 12345] {
        let (mut c, mut m1, mut m2, mut m3, mut m4, mut ab, mut nb, mut sd, mut ny) = (0.0, [0.0; 2], [0.0; 2], [0.0; 2], [0.0; 2], 0.0, 0.0, 0.0, 0.0);
        let mut big = 0.0f64;
        let k = 40i64;
        for x in -k..=k { for y in -k..=k { for z in 1..=k {
            let (a, b) = rf::mode_normals(seed, [x, y, z]);
            let (a2, _) = rf::mode_normals(seed, [x + 1, y, z]);
            let (a4, _) = rf::mode_normals(seed, [x, y, z + 1]);
            let (a3, _) = rf::mode_normals(seed + 1, [x, y, z]);
            c += 1.0; for (i, v) in [a, b].into_iter().enumerate() { m1[i] += v; m2[i] += v * v; m3[i] += v * v * v; m4[i] += v.powi(4); big = big.max(v.abs()); }
            ab += a * b; nb += a * a2; ny += a * a4; sd += a * a3;
        } } }
        let s = 1.0 / f64::sqrt(c);
        println!("seed {seed}: {c} modes (1 sigma = {s:.1e}): mean {:+.1e} {:+.1e}, variance-1 {:+.1e} {:+.1e} (sigma {:.1e}), <x^3> {:+.1e} {:+.1e} (sigma {:.1e}), <x^4>-3 {:+.1e} {:+.1e} (sigma {:.1e}), <ab> {:+.1e}, neighbour in x {:+.1e}, in z {:+.1e}, next seed {:+.1e}, largest {big:.2}", m1[0] / c, m1[1] / c, m2[0] / c - 1.0, m2[1] / c - 1.0, s * 1.414, m3[0] / c, m3[1] / c, s * 3.87, m4[0] / c - 3.0, m4[1] / c - 3.0, s * 9.8, ab / c, nb / c, ny / c, sd / c);
    }
    // do small shells look alike between seeds? the 6 modes of |n| = 1 (3 drawn) for seeds 0..20000: power sum of 6 normals squared
    let (mut m, mut v, mut c) = (0.0, 0.0, 0.0);
    for seed in 0..20000u64 { let mut s = 0.0; for n in [[1i64, 0, 0], [0, 1, 0], [0, 0, 1]] { let (a, b) = rf::mode_normals(seed, n); s += a * a + b * b; } m += s; v += s * s; c += 1.0; }
    let mean = m / c; println!("the 3 drawn modes of |n| = 1 over 20000 seeds: chi^2 mean {:.3} (6 expected, sigma {:.3}), variance {:.2} (12 expected)", mean, (12.0f64 / 20000.0).sqrt(), v / c - mean * mean);
}
fn zeta() {
    let l = 2.0 * PI;
    println!("variance of zeta in the box over A_zeta: exact expectation from the lattice modes (own formula P = 2 pi^2 A/(sqrt(2 pi) s) exp(-ln^2/(2 s^2))/k^3) and mean over 40 seeds");
    for (n, ks, s) in [(16usize, 1.0f64, 0.05f64), (16, 2.0, 0.05), (16, 3.0, 0.05), (24, 4.0, 0.05), (24, 5.0, 0.05), (32, 6.0, 0.05), (32, 8.0, 0.05), (32, 10.0, 0.05), (24, 4.0, 0.3), (32, 6.0, 0.3), (24, 2.0, 0.3)] {
        let spec = rf::Lognormal { amplitude: 1e-3, width: s, k_star: ks };
        let m = n as i64 / 2;
        let mut e = 0.0; let mut cnt = 0;
        for x in -m + 1..m { for y in -m + 1..m { for z in -m + 1..m { let r2 = x * x + y * y + z * z; if r2 == 0 { continue; }
            let k = (r2 as f64).sqrt(); let g = (k / ks).ln();
            let p = 1e-3 / ((2.0 * PI).sqrt() * s) * (-g * g / (2.0 * s * s)).exp() * 2.0 * PI * PI / (k * k * k);
            if (-g * g / (2.0 * s * s)).exp() > 0.01 { cnt += 1; }
            e += p / l.powi(3); } } }
        let seeds = 40; let (mut a, mut b, mut im) = (0.0, 0.0, 0.0f64);
        for sd in 0..seeds {
            let modes = rf::zeta_modes(&spec, n, l, 1000 + sd);
            let (z, dz, ddz) = rf::zeta_field(&modes, n, l);
            let v = z.iter().map(|v| v * v).sum::<f64>() / z.len() as f64; a += v; b += v * v;
            if sd == 0 {
                let mut c = modes.clone(); rf::fft3(&mut c, n, true); im = c.iter().map(|v| (v.im / l.powi(3)).abs()).fold(0.0, f64::max) / v.sqrt();
                // the derivatives against a direct sum at one point
                let p0 = [3usize, 5, 7]; let i0 = (p0[0] * n + p0[1]) * n + p0[2]; let h = l / n as f64;
                let (mut z0, mut d0, mut dd0) = (0.0, [0.0; 3], [0.0; 6]);
                for (q, md) in modes.iter().enumerate() { let kv = [q / (n * n), (q / n) % n, q % n].map(|i| rf::signed(i, n) as f64); let ph: f64 = (0..3).map(|i| kv[i] * p0[i] as f64 * h).sum(); let (sn, cs) = ph.sin_cos();
                    z0 += md.re * cs - md.im * sn; for i in 0..3 { d0[i] += -kv[i] * (md.re * sn + md.im * cs); } let mut c = 0; for i in 0..3 { for j in i..3 { dd0[c] -= kv[i] * kv[j] * (md.re * cs - md.im * sn); c += 1; } } }
                let v3 = l.powi(3); let er = ((z0 / v3 - z[i0]).abs()).max((0..3).map(|i| (d0[i] / v3 - dz[i0][i]).abs()).fold(0.0, f64::max)).max((0..6).map(|i| (dd0[i] / v3 - ddz[i0][i]).abs()).fold(0.0, f64::max)) / v.sqrt();
                assert!(er < 1e-10, "{er}");
            }
        }
        let (mean, sdv) = (a / seeds as f64, (b / seeds as f64 - (a / seeds as f64).powi(2)).sqrt());
        println!("  N = {n}, k* L/2pi = {ks}, sigma = {s}: expected {:.3}, 40 seeds {:.3} +- {:.3} (scatter of one seed {:.2}); modes carrying the spectrum {cnt}; imaginary part {im:.0e}", e / 1e-3, mean / 1e-3, sdv / 1e-3 / (seeds as f64).sqrt(), sdv / 1e-3);
    }
}
fn spectrum(n: usize) {
    let mut r = Rng(0xfeed_beef_1234_5671);
    let l = 3.7; let hub = 1.9;
    // a smooth-ish random field: the sum of random plane waves, plus white noise so that every mode is excited
    let d: Vec<[f64; 6]> = (0..n * n * n).map(|_| std::array::from_fn(|_| r.s(1.0))).collect();
    println!("{n} {l:?} {hub:?}");
    for v in &d { println!("{}", v.map(|x| format!("{x:?}")).join(" ")); }
    for b in gw::spectrum(&d, n, l, hub) { println!("{:?} {:?} {}", b.k, b.omega, b.modes); }
}
/// The long-wavelength initial data of one plane wave zeta = 1e-6 cos kx, evolved: the Bardeen potential against the growing mode -(2/3) zeta 3 (sin x - x cos x)/x^3.
fn growing(n: usize, h0k: f64) {
    let l = 1.0; let k = 2.0 * PI / l; let gauge = CosmoGauge { h0: h0k * k, mu_l: 4.0 }; let amp = 1e-6;
    let mut ev = initial::constrained(n, l, cosmo_params(Formulation::Bssn, 0.0, 0.0), 0.0, gauge, |x| {
        let (s, c) = (k * x[0]).sin_cos();
        initial::long_wavelength(amp * c, &[-amp * k * s, 0.0, 0.0], &[-amp * k * k * c, 0.0, 0.0, 0.0, 0.0, 0.0], gauge.h0)
    });
    // own extraction: gamma_ij = a^2[(1-2 psi) delta + 2 d_i d_j E], beta = 0: Psi = psi + H E' ; and the comoving density contrast's stand-in, the fluid's own energy
    let bardeen = |ev: &numerical_relativity::spacetime::cosmology::CosmoEvolver| {
        let d = ev.grid.raw(); let a = gauge.h0 * ev.tau; let h = l / n as f64;
        let (mut psi, mut dd, mut ddot) = (0.0, 0.0, 0.0);
        for ix in 0..n { let b = ix * n * n * COSMO_FIELDS; let c = (k * ix as f64 * h).cos() * 2.0 / n as f64;
            let chi = d[b + Z_CHI]; let ktr = d[b + Z_KHAT] + 2.0 * d[b + Z_THETA];
            let (gx, gy) = (d[b + Z_GT] / chi, d[b + Z_GT + 3] / chi);
            let kd = (d[b + Z_AT] - d[b + Z_AT + 3]) / chi + (gx - gy) * ktr / 3.0;
            psi += c * 0.5 * (1.0 - gy / (a * a)); dd += c * (gx - gy) / (a * a); ddot += c * (-2.0 * d[b + Z_ALPHA] * kd) / (a * a); }
        // D/a^2 = 2 E,xx = -2 k^2 E ; (D/a^2)' = D'/a^2 - 2 H D/a^2
        let hc = 1.0 / ev.tau; let ep = -(ddot - 2.0 * hc * dd) / (2.0 * k * k);
        psi + hc * ep
    };
    let exact = |tau: f64| { let x = k * tau / 3f64.sqrt(); -2.0 / 3.0 * amp * 3.0 * (x.sin() - x * x.cos()) / x.powi(3) };
    let tau_end = 10.0 / k; let mut next = ev.tau;
    let mut worst = 0.0f64;
    println!("long-wavelength data, H0/k = {h0k}, N = {n}: k tau, Psi/zeta, growing mode/zeta, difference over (2/3) zeta");
    let (_, dts) = run::schedule(&gauge, l / n as f64, 0.25, 0.02, tau_end);
    let mut i = 0;
    loop {
        if ev.tau >= next - 1e-12 || i == dts.len() { let (p, e) = (bardeen(&ev), exact(ev.tau)); worst = worst.max((p - e).abs() / amp * 1.5);
            println!("   {:8.4} {:10.6} {:10.6}  {:+.2e}", k * ev.tau, p / amp, e / amp, (p - e) / amp * 1.5); next = (next * 1.6).min(tau_end); }
        if i == dts.len() { break; } ev.step(dts[i]); i += 1;
    }
    println!("   worst difference {worst:.2e} after {} steps", dts.len());
}
/// Two crossed plane waves in the second-order reference: the TT amplitude at K = k1 + k2 (own reference: so_check.py)
fn so(n: usize) {
    let l = 2.0 * PI; let h = l / n as f64; let gauge = CosmoGauge { h0: 2.0, mu_l: 4.0 };
    let z: Vec<f64> = (0..n * n * n).map(|p| { let (x, y) = ((p / (n * n)) as f64 * h, ((p / n) % n) as f64 * h); 0.03 * x.cos() + 0.02 * (2.0 * y + 0.4).cos() }).collect();
    let mut s = SecondOrder::new(&z, n, l, gauge);
    for tau in [1.0, 2.0, 4.0, 8.0] {
        s.evolve_to(tau, 0.25, 0.01);
        // Fourier amplitude (cos and sin part) of h_ij and h'_ij at K = (1, 2, 0)
        let mut c = [[0.0f64; 2]; 12];
        for p in 0..n * n * n { let (x, y) = ((p / (n * n)) as f64 * h, ((p / n) % n) as f64 * h); let ph = x + 2.0 * y; for f in 0..12 { let v = s.data[p * 14 + 2 + f] * 2.0 / (n * n * n) as f64; c[f][0] += v * ph.cos(); c[f][1] += v * ph.sin(); } }
        println!("{n} {tau:?} {}", c.iter().map(|v| format!("{:?} {:?}", v[0], v[1])).collect::<Vec<_>>().join(" "));
    }
}
fn sigw(n: usize, epoch: f64, amp: f64) {
    let t0 = std::time::Instant::now();
    let k_star = 1.0; let gauge = CosmoGauge { h0: 5.0 * k_star, mu_l: 4.0 }; let length = 2.0 * PI;
    let spec = initial::CurvatureSpec { spectrum: rf::Lognormal { amplitude: amp, width: 0.05, k_star }, seed: 1 };
    let tau_end = epoch * PI / k_star;
    let mut ev = initial::build(n, length, Some(&spec), cosmo_params(Formulation::Bssn, 0.0, 0.0), 0.0, gauge);
    while ev.tau < tau_end - 1e-12 { let dt = ev.time_step(0.25, 0.01, tau_end); ev.step(dt); }
    let (s_met, s_at, _) = gw::gr_spectra(&ev);
    let (zeta, _, _) = rf::zeta_field(&rf::zeta_modes(&spec.spectrum, n, length, spec.seed), n, length);
    let mut so = SecondOrder::new(&zeta, n, length, gauge); so.evolve_to(tau_end, 0.25, 0.01);
    let s2 = so.spectrum();
    let peak = |s: &[gw::SpectrumBin]| s.iter().filter(|b| b.k < 3.0 * k_star).map(|b| b.omega).fold(0.0f64, f64::max);
    println!("SIGW N = {n}, k* tau = {epoch} pi, A = {amp:e}: R_p - 1 = {:+.4} (metric), {:+.4} (A_ij); second-order peak/A^2 {:.4e}; {} steps, {:.0} s", peak(&s_met) / peak(&s2) - 1.0, peak(&s_at) / peak(&s2) - 1.0, peak(&s2) / (amp * amp), ev.steps, t0.elapsed().as_secs_f64());
    for i in 0..4.min(s2.len()) { println!("   k = {} : GR {:.4e}  A_ij {:.4e}  2nd {:.4e}  ratio {:.4}", s2[i].k, s_met[i].omega / amp / amp, s_at[i].omega / amp / amp, s2[i].omega / amp / amp, s_met[i].omega / s2[i].omega); }
}
