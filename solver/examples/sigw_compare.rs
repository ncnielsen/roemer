//! Compare a scalar-induced-GW run with the curves of Fig. S2 of arXiv:2612.13329 and with the realization-matched
//! second-order reference (example `sigw_second_order`):
//!
//!     sigw_compare RUN.h5 A_ZETA second_order.csv verification/scalar-induced-gw/reference/fig_s2.csv
//!
//! The paper's realization is another one, so single shells differ by the sample variance, most at small k.
use numerical_relativity::spacetime::cosmology::gw::{integrated, SpectrumBin};
use numerical_relativity::run::output::RunOutput;

const K_STAR: f64 = 20.0;

/// log-log interpolation at k (the PDF leaves out points on straight pieces).
fn at(c: &[(f64, f64)], k: f64) -> Option<f64> {
    let i = c.windows(2).position(|w| w[0].0 <= k + 1e-9 && k <= w[1].0 + 1e-9)?;
    let ((k0, w0), (k1, w1)) = (c[i], c[i + 1]);
    Some((w0.ln() + (w1 / w0).ln() * (k / k0).ln() / (k1 / k0).ln()).exp())
}

fn rows(path: &str) -> Vec<Vec<String>> {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    text.lines().filter(|l| !l.starts_with('#')).skip(1).map(|l| l.split(',').map(String::from).collect()).collect()
}

fn peak(s: &[SpectrumBin]) -> (f64, f64) {
    s.iter().filter(|b| b.k < 3.0 * K_STAR - 1e-9).fold((0.0, 0.0), |p, b| if b.omega > p.1 { (b.k / K_STAR, b.omega) } else { p })
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    assert!(a.len() == 5, "usage: sigw_compare RUN.h5 A_ZETA second_order.csv fig_s2.csv");
    let amp: f64 = a[2].parse().expect("A_ZETA");
    let out = RunOutput::read(std::path::Path::new(&a[1])).expect("run output");
    let ks = out.series("gw_spectrum_k").expect("gw_spectrum_k").rows[0].clone();
    let last = |name: &str| -> (f64, Vec<SpectrumBin>) {
        let r = out.series(name).expect("spectrum").rows.last().expect("a row").clone();
        (r[0], ks.iter().zip(&r[3..]).map(|(&k, &w)| SpectrumBin { k, omega: w / (amp * amp), modes: 0 }).collect())
    };
    let (tau, met) = last("gw_spectrum");
    let (_, atij) = last("gw_spectrum_at");
    let f = |s: &str| s.parse::<f64>().expect("a number");
    let so: Vec<SpectrumBin> = rows(&a[3]).iter().filter(|r| f(&r[0]) == 40.0).map(|r| SpectrumBin { k: f(&r[1]), omega: f(&r[3]), modes: 0 }).collect();
    let fig = rows(&a[4]);
    let curve = |name: &str| -> Vec<(f64, f64)> { fig.iter().filter(|r| f(&r[0]) == amp && r[1] == name).map(|r| (f(&r[2]), f(&r[3]))).collect() };
    let (p256, p512, p1024) = (curve("N256"), curve("N512"), curve("N1024"));
    println!("A_zeta = {amp:e}, N = {}, k_star*tau = {:.3} pi", 2 * ks.len(), K_STAR * tau / std::f64::consts::PI);
    println!("k/k*   metric      A_ij        2nd order   paper N256  N512        N1024       metric/N256");
    for (i, b) in met.iter().enumerate().filter(|(_, b)| b.k <= 3.0 * K_STAR + 1e-9) {
        let q = b.k / K_STAR;
        let p = |c: &[(f64, f64)]| at(c, q).unwrap_or(f64::NAN);
        println!("{q:4.2}  {:.4e}  {:.4e}  {:.4e}  {:.4e}  {:.4e}  {:.4e}  {:.3}", b.omega, atij[i].omega, so[i].omega, p(&p256), p(&p512), p(&p1024), b.omega / p(&p256));
    }
    let bins = |c: &[(f64, f64)]| -> Vec<SpectrumBin> { ks.iter().filter_map(|&k| at(c, k / K_STAR).map(|omega| SpectrumBin { k, omega, modes: 0 })).collect() };
    println!("curve         peak k/k*  peak       E(3k*)");
    for (n, s) in [("metric", met.clone()), ("A_ij", atij), ("2nd order", so.clone()), ("paper N256", bins(&p256)), ("paper N512", bins(&p512)), ("paper N1024", bins(&p1024))] {
        let (k, w) = peak(&s);
        println!("{n:<12}  {k:.2}       {w:.4}     {:.4}", integrated(&s, 3.0 * K_STAR));
    }
    let spread = (peak(&bins(&p256)).1 / peak(&bins(&p1024)).1 - 1.0).abs();
    let diff = peak(&met).1 / peak(&bins(&p256)).1 - 1.0;
    println!("R_p = {:.4}, R_E = {:.4}", peak(&met).1 / peak(&so).1, integrated(&met, 3.0 * K_STAR) / integrated(&so, 3.0 * K_STAR));
    println!("peak against the paper's N = 256: {:+.2} %; the paper's own spread N = 256 to 1024: {:.2} % -> {}", 100.0 * diff, 100.0 * spread, if diff.abs() <= spread { "PASS" } else { "MISS" });
}
