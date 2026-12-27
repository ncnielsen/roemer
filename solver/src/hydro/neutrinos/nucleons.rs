//! The nucleons' final states in the beta processes, both counted (`[neutrinos] nucleon_blocking = "both"`,
//! [`Leakage::both_nucleons`](super::Leakage)).
//!
//! A reaction that turns a neutron into a proton needs a free place for the proton, and the reverse. Integrated over the
//! momenta (f_N the Fermi–Dirac distributions of an ideal gas), per baryon and with Y_p = Y_e, Y_n = 1 − Y_e
//! (Ruffert, Janka & Schäfer 1996, arXiv:astro-ph/9509006, A13 and A14):
//!
//! Y_np = ∫ f_n (1 − f_p) d³p / … = (2Y_e − 1)/(e^{η_p − η_n} − 1),   Y_pn = e^{η_p − η_n} Y_np = (2Y_e − 1)/(1 − e^{η_n − η_p}).
//!
//! The second form of Y_pn is that of Ardevol-Pulpillo et al. 2019 (ILEAS, arXiv:1808.00006, B4 and B5). The degeneracies
//! (without rest masses) are those of the ideal gas at the nucleons' densities (their B6),
//! n_N = 4π/(hc)³ (2 m c² T)^{3/2} F_{1/2}(η_N), n_N = N_A ρ Y_N: those of an equation of state hold the nucleons'
//! interaction, and with them the factors can be negative or above the free fractions (their section 2.2). They serve
//! for these two factors only.
//!
//! One mass m for both nucleons, the mean of the two: the integrals give A13 for equal masses only, and with two
//! masses the denominator would vanish beside Y_e = ½ and not at it.
//!
//! The same operations stand in `gpu/src/leakage.cu` (`lk_ideal_excess`, `lk_final_states`, `lk_nucleons`).

use super::{HC_MEV_CM, N_A};
use crate::hydro::eos::{exp, ln};

/// The mean of the nucleons' masses, ½(m_n + m_p) c² in MeV (CODATA 2018: 939.56542052 and 938.27208816).
pub const M_N_C2: f64 = 938.91875434;
/// Γ(3/2) = ½ √π.
const GAMMA_32: f64 = 0.886_226_925_452_758;
/// ln(3/2 Γ(3/2)).
const LN_DEGENERATE: f64 = 0.2846828704729192;
/// The two formulas of [`ideal_excess`] meet here.
const R_MEET: f64 = 60.0;

/// [`ideal_excess`] up to [`R_MEET`]: numerator and denominator in r^{1/3} (fitted here to F_{1/2}; the first number is 2^{−3/2}
/// of the expansion at small r, to the fit's accuracy).
const LOW_P: [f64; 7] = [0.3535531798637815, -0.18035719236683226, 0.09032754158854203, -0.016898746772656428, 0.005170973204440143, -0.0003679669728403619, 0.00019310885062233423];
const LOW_Q: [f64; 8] = [1.0, -0.5101347953160558, 0.25552569889194127, -0.03391897597469364, 0.007718262233659153, 0.0022353092162789687, -7.98065386837153e-05, 0.0001533795051589753];
/// η/E above: in 1/E² (fitted; the exact expansion begins with 1 − π²/12 E⁻²).
const HIGH: [f64; 5] = [0.9999999999998401, -0.8224669594357742, -1.2179065193636323, -8.853528316721192, -309.63477373053723];

/// Horner's rule, the coefficients from the constant one on.
#[inline]
fn poly<const N: usize>(c: &[f64; N], x: f64) -> f64 {
    let mut a = c[N - 1];
    for k in (0..N - 1).rev() {
        a = a * x + c[k];
    }
    a
}

/// N_A (hc)³/(4π Γ(3/2) (2 m c²)^{3/2}): times ρ Y_N/T^{3/2} (g/cm³, MeV) the r of [`ideal_excess`].
pub fn per_state() -> f64 {
    let m2 = 2.0 * M_N_C2;
    N_A * (HC_MEV_CM * HC_MEV_CM * HC_MEV_CM) / (4.0 * std::f64::consts::PI * GAMMA_32 * (m2 * m2.sqrt()))
}

/// η − ln r for an ideal gas of non-relativistic fermions of degeneracy η, from r = F_{1/2}(η)/Γ(3/2) > 0, which is e^η where r is small
/// (`lk_ideal_excess`): r P(r^{1/3})/Q(r^{1/3}), above r = 60 E H(1/E²) − ln r with E = (3/2 Γ(3/2) r)^{2/3}, the Fermi energy over T.
/// The error is below 10⁻⁹ (tested against the integral).
pub fn ideal_excess(r: f64) -> f64 {
    let l = ln(r);
    if r <= R_MEET {
        let s = exp(l / 3.0);
        r * (poly(&LOW_P, s) / poly(&LOW_Q, s))
    } else {
        let e = exp((l + LN_DEGENERATE) * 2.0 / 3.0);
        e * poly(&HIGH, 1.0 / (e * e)) - l
    }
}

/// A13 and A14, [Y_np, Y_pn], from d = Y_p − Y_n, Δ = η_p − η_n and d/Δ, which has a limit where both vanish
/// (`lk_final_states`).
pub fn final_states(d: f64, delta: f64, ratio: f64) -> [f64; 2] {
    if delta.abs() < 1e-3 {
        // x/(e^x − 1) = 1 − x/2 + x²/12 − x⁴/720 …
        let even = 1.0 + delta * delta / 12.0;
        [ratio * (even - 0.5 * delta), ratio * (even + 0.5 * delta)]
    } else {
        [d / (exp(delta) - 1.0), d / (1.0 - exp(-delta))]
    }
}

/// [Y_np, Y_pn] at ρ (g/cm³), T (MeV) and Y_e, with `c` = [`per_state`] (`lk_nucleons`).
pub fn factors(c: f64, rho: f64, t: f64, ye: f64) -> [f64; 2] {
    let (yn, yp) = (1.0 - ye, ye);
    let x = c * rho / (t * t.sqrt());
    let d = 2.0 * ye - 1.0;
    // η_p − η_n = ln(Y_p/Y_n) + the difference of the excesses, so that dilute matter keeps its digits; beside Y_e = ½ the slope of
    // both, that of the excess from Y_e = ½ ± 5·10⁻⁵
    let (delta, ratio) = if d.abs() < 1e-4 {
        let slope = (ideal_excess(0.50005 * x) - ideal_excess(0.49995 * x)) / 1e-4 + (2.0 + 2.0 / 3.0 * d * d);
        (slope * d, 1.0 / slope)
    } else {
        let delta = ln(yp / yn) + (ideal_excess(yp * x) - ideal_excess(yn * x));
        (delta, d / delta)
    };
    let [a, b] = final_states(d, delta, ratio);
    // (in exact numbers never above the free fractions; rounding and the fit's error may lead there in dilute matter)
    [if a > yn { yn } else { a }, if b > yp { yp } else { b }]
}
