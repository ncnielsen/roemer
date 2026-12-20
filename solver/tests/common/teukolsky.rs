//! The Teukolsky (1982) even-parity ℓ = 2, m = 0 linearised wave (the data of `z4c_grid`'s `teukolsky_wave_converges`),
//! shared by the convergence tests of the formulations (`convergence_formulations.rs`) and of the GPU path
//! (`gpu/src/convergence_tests.rs`).

#![allow(dead_code)]

/// n-th derivative of F(x) = x e^{−x²} (Hermite polynomials).
fn teukolsky_f(x: f64, n: usize) -> f64 {
    let hermite = |k: usize| {
        let (mut h0, mut h1) = (1.0, 2.0 * x);
        if k == 0 {
            return h0;
        }
        for i in 1..k {
            (h0, h1) = (h1, 2.0 * x * h1 - 2.0 * i as f64 * h0);
        }
        h1
    };
    let g = |k: usize| if k % 2 == 0 { 1.0 } else { -1.0 } * hermite(k) * (-x * x).exp();
    x * g(n) + if n > 0 { n as f64 * g(n - 1) } else { 0.0 }
}

/// Teukolsky (1982) even-parity ℓ = 2, m = 0 wave in TT gauge (α = 1, β = 0), regular at the origin; h_ij at
/// (t, x), or ∂_t h_ij with `dt_order` = 1.
pub fn teukolsky_h(amp: f64, t: f64, x: [f64; 3], dt_order: usize) -> [f64; 6] {
    let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
    let f: Vec<f64> = (0..5)
        .map(|k| {
            let n = k + dt_order;
            let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
            amp * (teukolsky_f(t - r, n) - sign * teukolsky_f(t + r, n))
        })
        .collect();
    let (r2, r3, r4, r5) = (r * r, r * r * r, r.powi(4), r.powi(5));
    let a = 3.0 * (f[2] / r3 + 3.0 * f[1] / r4 + 3.0 * f[0] / r5);
    let b = -(f[3] / r2 + 3.0 * f[2] / r3 + 6.0 * f[1] / r4 + 6.0 * f[0] / r5);
    let c = 0.25 * (f[4] / r + 2.0 * f[3] / r2 + 9.0 * f[2] / r3 + 21.0 * f[1] / r4 + 21.0 * f[0] / r5);
    let rho = (x[0] * x[0] + x[1] * x[1]).sqrt();
    let (st, ct) = (rho / r, x[2] / r);
    let (cp, sp) = if rho > 0.0 { (x[0] / rho, x[1] / rho) } else { (1.0, 0.0) };
    let er = [x[0] / r, x[1] / r, x[2] / r];
    let et = [ct * cp, ct * sp, -st];
    let ep = [-sp, cp, 0.0];
    let hrr = a * (2.0 - 3.0 * st * st);
    let hrt = b * (-3.0 * st * ct);
    let htt = 3.0 * c * st * st - a;
    let hpp = -3.0 * c * st * st + a * (3.0 * st * st - 1.0);
    let comp = |i: usize, j: usize| hrr * er[i] * er[j] + hrt * (er[i] * et[j] + et[i] * er[j]) + htt * et[i] * et[j] + hpp * ep[i] * ep[j];
    [comp(0, 0), comp(0, 1), comp(0, 2), comp(1, 1), comp(1, 2), comp(2, 2)]
}

/// The ADM data of the Teukolsky wave at time t (A = 10⁻⁸).
pub fn teukolsky_data(t: f64) -> impl Fn([f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) + Sync {
    move |x: [f64; 3]| {
        let hij = teukolsky_h(1e-8, t, x, 0);
        let hd = teukolsky_h(1e-8, t, x, 1);
        ([1.0 + hij[0], hij[1], hij[2], 1.0 + hij[3], hij[4], 1.0 + hij[5]], hd.map(|v| -0.5 * v), 1.0, [0.0; 3])
    }
}


/// The same wave centred on `c` (a grid with a point at the wave's centre would evaluate 0/0 there).
pub fn teukolsky_data_about(t: f64, c: [f64; 3]) -> impl Fn([f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) + Sync {
    let d = teukolsky_data(t);
    move |x: [f64; 3]| d([x[0] - c[0], x[1] - c[1], x[2] - c[2]])
}
