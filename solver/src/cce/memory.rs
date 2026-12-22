//! Validated on the R1 binary at the worldtube r = 30 only; at r = 50 it misses one mark by 0.0003
//! (`verification/orbiting-binary/results/memory/README.md`).
//!
//! Displacement memory from the energy flux, and the balance law that checks it (Mitman et al. 2021,
//! arXiv:2011.01309, eqs. 13–15a; the reference SXS:BBH_ExtCCE:0001 is their system q1_nospin).
//!
//! The energy-flux term of the BMS balance law for the strain is, mode by mode,
//!
//! J_E,lm(u) = (1/√((l − 1) l (l + 1) (l + 2))) ∫ du ∮ |N|² Ȳ_lm dΩ,
//!
//! the spin-0 projection of the news' square, integrated over the retarded time and taken to spin weight −2 by ð̄²
//! (which multiplies ₀Y_lm by √((l − 1) l (l + 1) (l + 2))) and the inverse of the operator 𝔇 of the balance law. In
//! this normalisation (h = r(h₊ − i h×) and N = ∂_u h as `roemer cce` writes them) the balance law reads
//! h = J_E + (the angular-momentum flux term and the frame terms), and across a merger the growth of h₂₀ and of
//! J_E,₂₀ agree within a few per cent: −1.1 % for the reference on [−50, +80] M about the (2,2) strain peak.
//!
//! [`balance_report`] measures the three growths that the balance law and N = ∂_u h relate: Δh₂₀, Δ∫N₂₀ du and
//! ΔJ_E,₂₀, each as the mean over [+70, +80] M minus the mean over [−50, −40] M about the peak of |N₂₂|.

use super::complex::C64;
use super::evolve::mode_list;
use super::swsh::{mode_index, Grid};
use rayon::prelude::*;

/// J_E(u) for every mode (l, m), 2 ≤ l ≤ `l_max`, in [`mode_list`] order, from the news modes `news[time][k]` (k in
/// [`mode_list`] order up to `l_news`) at the times `u`; J_E = 0 at the first time (the trapezoidal rule in u). The
/// square |N|² is formed on the points of a Gauss–Legendre grid of 2 l_news, on which the projection of a product of
/// two modes of l ≤ l_news onto l ≤ l_news is exact.
pub fn energy_flux_memory(u: &[f64], news: &[Vec<C64>], l_news: usize, l_max: usize) -> Vec<Vec<C64>> {
    assert!(l_max <= l_news, "J_E up to l = {l_max} from the news up to l = {l_news}");
    assert_eq!(u.len(), news.len());
    let grid = Grid::new(2 * l_news);
    let modes_in = mode_list(l_news);
    let modes_out = mode_list(l_max);
    let proj: Vec<Vec<C64>> = news
        .par_iter()
        .map(|v| {
            let mut a = vec![C64::ZERO; grid.n_modes()];
            for (k, &(l, m)) in modes_in.iter().enumerate() {
                a[mode_index(l, m)] = v[k];
            }
            let sq: Vec<C64> = grid.inverse(-2, &a).iter().map(|x| C64::real(x.norm_sqr())).collect();
            let c = grid.forward(0, &sq);
            modes_out
                .iter()
                .map(|&(l, m)| {
                    let lf = l as f64;
                    c[mode_index(l, m)] / ((lf - 1.0) * lf * (lf + 1.0) * (lf + 2.0)).sqrt()
                })
                .collect()
        })
        .collect();
    let mut out = Vec::with_capacity(u.len());
    let mut acc = vec![C64::ZERO; modes_out.len()];
    for i in 0..u.len() {
        if i > 0 {
            let half = 0.5 * (u[i] - u[i - 1]);
            for (k, a) in acc.iter_mut().enumerate() {
                *a += (proj[i][k] + proj[i - 1][k]) * half;
            }
        }
        out.push(acc.clone());
    }
    out
}

/// ∫ y du from the first time (the trapezoidal rule).
pub fn cumulative_integral(u: &[f64], y: &[f64]) -> Vec<f64> {
    let mut out = Vec::with_capacity(u.len());
    let mut acc = 0.0;
    for i in 0..u.len() {
        if i > 0 {
            acc += 0.5 * (y[i] + y[i - 1]) * (u[i] - u[i - 1]);
        }
        out.push(acc);
    }
    out
}

/// The time of the peak of |x|: the vertex of the least-squares parabola through |x| at the samples within ±`half` of
/// the largest one.
pub fn peak_time(u: &[f64], x: &[C64], half: f64) -> f64 {
    let k = (0..x.len()).max_by(|&a, &b| x[a].abs().total_cmp(&x[b].abs())).expect("samples");
    let (mut s, mut b) = ([[0.0f64; 3]; 3], [0.0f64; 3]);
    for (t, v) in u.iter().zip(x) {
        let d = t - u[k];
        if d.abs() > half {
            continue;
        }
        let p = [1.0, d, d * d];
        for i in 0..3 {
            b[i] += p[i] * v.abs();
            for j in 0..3 {
                s[i][j] += p[i] * p[j];
            }
        }
    }
    // Cramer's rule for c = s⁻¹ b; the vertex at −c₁/(2c₂)
    let det = |m: &[[f64; 3]; 3]| m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    let with = |col: usize| {
        let mut m = s;
        for i in 0..3 {
            m[i][col] = b[i];
        }
        det(&m)
    };
    let d0 = det(&s);
    if d0.abs() < 1e-300 {
        return u[k];
    }
    let (c1, c2) = (with(1) / d0, with(2) / d0);
    if c2 >= 0.0 {
        return u[k];
    }
    u[k] - c1 / (2.0 * c2)
}

/// The mean of the piecewise-linear interpolant of y(u) over [a, b] (inside the samples).
pub fn window_mean(u: &[f64], y: &[f64], a: f64, b: f64) -> f64 {
    let mut s = 0.0;
    for i in 1..u.len() {
        let (t0, t1) = (u[i - 1].max(a), u[i].min(b));
        if t1 <= t0 {
            continue;
        }
        let at = |t: f64| y[i - 1] + (y[i] - y[i - 1]) * (t - u[i - 1]) / (u[i] - u[i - 1]);
        s += 0.5 * (at(t0) + at(t1)) * (t1 - t0);
    }
    s / (b - a)
}

/// The windows of the balance-law report, in units of the mass: the mean over `late` minus the mean over `early`,
/// both about the peak of |N₂₂| (Mitman et al.'s window [−50, +80] M).
pub const EARLY: (f64, f64) = (-50.0, -40.0);
pub const LATE: (f64, f64) = (70.0, 80.0);

/// The growths across the window of h₂₀, of ∫N₂₀ du and of J_E,₂₀ (real parts), in the units of h.
#[derive(Clone, Copy, Debug)]
pub struct BalanceReport {
    /// The peak of |N₂₂| (the window's origin).
    pub peak: f64,
    pub dh20: f64,
    pub d_int_news20: f64,
    pub d_je20: f64,
}

impl BalanceReport {
    /// (Δh₂₀ − Δ∫N₂₀ du)/Δh₂₀: zero if h and N agree (N = ∂_u h, mode by mode).
    pub fn strain_against_news(&self) -> f64 {
        (self.dh20 - self.d_int_news20) / self.dh20
    }
    /// (Δh₂₀ − ΔJ_E,₂₀)/ΔJ_E,₂₀: the residual of the energy-flux balance law.
    pub fn balance_residual(&self) -> f64 {
        (self.dh20 - self.d_je20) / self.d_je20
    }
}

/// The balance-law report on modes at the times `u` (h₂₀, N₂₀, J_E,₂₀ and N₂₂; `mass` sets the windows' unit), about
/// the peak of |N₂₂|, or `None` if the samples do not cover the window.
pub fn balance_report(u: &[f64], h20: &[f64], news20: &[f64], je20: &[f64], news22: &[C64], mass: f64) -> Option<BalanceReport> {
    balance_report_at(u, h20, news20, je20, peak_time(u, news22, 4.0 * mass), mass)
}

/// [`balance_report`] about a given time `peak`.
pub fn balance_report_at(u: &[f64], h20: &[f64], news20: &[f64], je20: &[f64], peak: f64, mass: f64) -> Option<BalanceReport> {
    let (lo, hi) = (peak + EARLY.0 * mass, peak + LATE.1 * mass);
    if u.is_empty() || u[0] > lo || *u.last().unwrap() < hi {
        return None;
    }
    let delta = |y: &[f64]| window_mean(u, y, peak + LATE.0 * mass, peak + LATE.1 * mass) - window_mean(u, y, peak + EARLY.0 * mass, peak + EARLY.1 * mass);
    let int_n = cumulative_integral(u, news20);
    Some(BalanceReport { peak, dh20: delta(h20), d_int_news20: delta(&int_n), d_je20: delta(je20) })
}
