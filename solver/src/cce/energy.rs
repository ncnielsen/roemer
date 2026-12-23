//! The energy radiated to null infinity in each l, E_l = 1/(16π) Σ_m ∫ |N_lm|² du, and the check for spurious energy at
//! high l. A Cauchy grid leaves short waves it does not resolve (ω h ≈ 1, h the spacing at the worldtube) on the worldtube, about
//! equally strong in every l; they solve no equation, and the news carries them to null infinity times about l²R. On an
//! equal-mass binary at M/32 they made a quarter of the summed energy, all of it in l ≥ 5.

use super::evolve::{mode_list, ScriModes};

/// The share of the energy of l ≤ [`TRUSTED_L`] above which the energy of the higher l is reported as suspect.
pub const SUSPECT_SHARE: f64 = 0.02;
/// The l up to which sums over modes held on the equal-mass binary (guide, "Which modes to trust").
pub const TRUSTED_L: usize = 4;

/// E_l for l = 2 … l_max of the output (trapezoidal rule in the inertial time).
pub fn energy_by_l(m: &ScriModes) -> Vec<f64> {
    let modes = mode_list(m.l_max);
    let mut e = vec![0.0; m.l_max.saturating_sub(1)];
    for i in 1..m.u.len() {
        let w = 0.5 * (m.u[i] - m.u[i - 1]) / (16.0 * std::f64::consts::PI);
        for (k, &(l, _)) in modes.iter().enumerate() {
            e[l - 2] += w * (m.news[i][k].norm_sqr() + m.news[i - 1][k].norm_sqr());
        }
    }
    e
}

/// The lines `roemer cce` prints about the energy, the second only when the high l look spurious.
pub fn report(e: &[f64]) -> String {
    let mut s = format!("  radiated energy by l: {}", e.iter().enumerate().map(|(i, v)| format!("l = {} {v:.3e}", i + 2)).collect::<Vec<_>>().join(", "));
    let split = (TRUSTED_L - 1).min(e.len());
    let (low, high) = (e[..split].iter().sum::<f64>(), e[split..].iter().sum::<f64>());
    if high > SUSPECT_SHARE * low {
        s += &format!(
            "\n  note: l > {TRUSTED_L} hold {:.0} % of the energy of l ≤ {TRUSTED_L}: on an equal-mass binary that was noise of the Cauchy grid, not radiation; check it, or sum over l ≤ {TRUSTED_L} (guide, Waveforms at null infinity, \"Which modes to trust\")",
            100.0 * high / low
        );
    }
    s
}
