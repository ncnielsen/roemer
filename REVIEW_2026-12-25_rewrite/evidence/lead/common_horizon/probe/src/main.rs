//! Which of the two common surfaces does the library's finder return for two holes at rest, and which one do wider starting surfaces give?
//! Data: Brill-Lindquist, masses 1/2, 97 points a side, spacing 0.03, l up to 8, as in the project's own (ignored) test.
use numerical_relativity::analysis::horizon::*;
use numerical_relativity::initial_data::punctures::{brill_lindquist, InitialLapse, Puncture};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
/// The radius in the direction (theta, 0): on the axis and in the equator only the terms with m = 0 (and cos(m phi) at phi = 0) count, so the sum is written out here.
fn radius(h: &Horizon, th: f64) -> f64 {
    // real harmonics at phi = 0: m = 0 and m > 0 (cosines); associated Legendre functions by recursion
    let (ct, st) = (th.cos(), th.sin());
    let lm = h.l_max;
    let mut p = vec![vec![0.0; lm + 1]; lm + 1];
    p[0][0] = 1.0;
    for m in 1..=lm { p[m][m] = -((2 * m - 1) as f64) * st * p[m - 1][m - 1]; }
    for m in 0..lm { p[m + 1][m] = ct * (2 * m + 1) as f64 * p[m][m]; }
    for m in 0..=lm { for l in m + 2..=lm { p[l][m] = (ct * (2 * l - 1) as f64 * p[l - 1][m] - (l + m - 1) as f64 * p[l - 2][m]) / (l - m) as f64; } }
    let mut r = 0.0;
    let mut i = 0;
    for l in 0..=lm { for m in -(l as i64)..=(l as i64) {
        if m == 0 { r += h.coefficients[i] * ((2 * l + 1) as f64 / (4.0 * std::f64::consts::PI)).sqrt() * p[l][0]; }
        i += 1;
    } }
    r
}
fn main() {
    let (n, h) = (97, 0.03);
    let off = 0.5 * h;
    let s = HorizonSettings { l_max: 8, n_theta: 20, tol: 1e-7, ..Default::default() };
    println!("half separation | start (beyond the holes, waist) | r(pole) r(equator) | irreducible mass | largest expansion | steps");
    for d in [0.25, 0.30, 0.35, 0.37, 0.38] {
        let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
        let p = [[off, off, d + off], [off, off, -d + off]];
        g.fill_from_adm(brill_lindquist(p.iter().map(|&position| Puncture { mass: 0.5, position }).collect(), InitialLapse::PreCollapsed));
        let show = |name: String, x: Option<Horizon>| match x {
            Some(x) => println!("{d:.2} | {name} | {:.4} {:.4} | {:.5} | {:.1e} | {}", radius(&x, 0.0), radius(&x, std::f64::consts::FRAC_PI_2), x.irreducible_mass, x.max_expansion, x.iterations),
            None => println!("{d:.2} | {name} | none"),
        };
        show("as the library does it".into(), find_common_horizon(&g, [off; 3], &p, 1.0, &s));
        for (da, b) in [(0.25, 0.25), (0.35, 0.4), (0.3, 0.45), (0.3, 0.5), (0.7, 0.8)] {
            let c = ellipsoid_coefficients([0.0, 0.0, 1.0], d + da, b, s.l_max, s.n_theta);
            show(format!("({da}, {b})"), find_horizon_from(&g, [off; 3], c, &s));
        }
    }
}
