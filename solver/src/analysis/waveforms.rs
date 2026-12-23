//! Waveforms: the (l, m) modes of Ψ₄ on extraction spheres, their extrapolation to infinity,
//! the strain, and the radiated energy and momentum from the modes.
//!
//! **Modes.** ψ_lm(t, r) = ∮ Ψ₄ conj(₋₂Y_lm) dΩ ([`crate::analysis::psi4::psi4_mode`]), recorded by the run-file
//! observer `waves` at several coordinate radii.
//!
//! **Extrapolation.** At each radius the areal radius R = r (1 + M/2r)² (isotropic coordinates far out, as
//! puncture runs are), the tortoise coordinate r* = R + 2M ln(R/2M − 1) and the retarded time u = t − r*; the
//! quantity R ψ_lm, interpolated to common values of u, is fitted at every u by a polynomial in 1/R of the
//! chosen order across the radii (least squares); its constant term is the value at null infinity (as in
//! Boyle & Mroué, Phys. Rev. D 80, 124045, 2009).
//!
//! **Strain.** h = h₊ − i h× = ∬ Ψ₄ dt dt, by fixed-frequency integration ([`crate::analysis::psi4::ffi_integrals`]):
//! frequencies below a cut-off ω₀ are not amplified, so slow offsets do not grow into drifts. The integration takes the
//! series as periodic, so the wave must have come and gone within the run; [`WaveAnalysis::notes`] says when it has not.

use crate::analysis::psi4::{ffi_integrals, psi4_mode};
use crate::analysis::sphere::SphereQuadrature;

/// The modes (l, m), 2 ≤ l ≤ `l_max`, −l ≤ m ≤ l, in that order.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn mode_list(l_max: i64) -> Vec<(i64, i64)> {
    (2..=l_max).flat_map(|l| (-l..=l).map(move |m| (l, m))).collect()
}

/// Every mode of [`mode_list`] of Ψ₄ sampled at the nodes of `sphere`.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn modes(sphere: &SphereQuadrature, psi4: &[[f64; 2]], l_max: i64) -> Vec<[f64; 2]> {
    mode_list(l_max).into_iter().map(|(l, m)| psi4_mode(sphere, psi4, l, m)).collect()
}

/// Areal radius of an isotropic coordinate radius `r` around mass `m`: R = r (1 + m/2r)².
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn areal_radius(r: f64, m: f64) -> f64 {
    let q = 1.0 + m / (2.0 * r);
    r * q * q
}

/// Tortoise coordinate r* = R + 2m ln(R/2m − 1) of an areal radius R > 2m.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn tortoise(areal: f64, m: f64) -> f64 {
    if m == 0.0 {
        areal
    } else {
        areal + 2.0 * m * (areal / (2.0 * m) - 1.0).ln()
    }
}

/// A complex series sampled at `times`, evaluated at `t` by 4-point Lagrange interpolation (None outside).
fn sample(times: &[f64], v: &[[f64; 2]], t: f64) -> Option<[f64; 2]> {
    if times.len() < 4 || t < times[0] || t > *times.last().unwrap() {
        return None;
    }
    let j = times.partition_point(|&x| x <= t).clamp(2, times.len() - 2) - 2;
    let mut out = [0.0; 2];
    for a in 0..4 {
        let mut w = 1.0;
        for b in 0..4 {
            if a != b {
                w *= (t - times[j + b]) / (times[j + a] - times[j + b]);
            }
        }
        out[0] += w * v[j + a][0];
        out[1] += w * v[j + a][1];
    }
    Some(out)
}

/// Samples `rows` (each row: t, then values) taken at uneven times, resampled onto an even grid from the first to
/// the last time with the same number of samples, by 4-point Lagrange interpolation (exact for cubics). The
/// observers sample at the first step at or after each output time, so when the time step does not divide the
/// output interval the times are uneven; the fixed-frequency integration ([`radiated`], [`strain`]) needs even
/// samples. Rows that are already even are returned unchanged.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn resample_even(rows: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = rows.len();
    if n < 4 {
        return rows.to_vec();
    }
    let t: Vec<f64> = rows.iter().map(|r| r[0]).collect();
    let dt = (t[n - 1] - t[0]) / (n - 1) as f64;
    if t.windows(2).all(|w| ((w[1] - w[0]) - dt).abs() <= 1e-9 * dt) {
        return rows.to_vec();
    }
    let mut j = 0;
    (0..n)
        .map(|k| {
            let tk = t[0] + k as f64 * dt;
            while j + 2 < n - 1 && t[j + 2] <= tk {
                j += 1;
            }
            // the four samples j-1..j+2 around tk, clamped to the ends
            let a = j.saturating_sub(1).min(n - 4);
            let idx = [a, a + 1, a + 2, a + 3];
            let w: Vec<f64> = idx
                .iter()
                .map(|&p| idx.iter().filter(|&&q| q != p).map(|&q| (tk - t[q]) / (t[p] - t[q])).product())
                .collect();
            let mut out = vec![tk];
            for c in 1..rows[0].len() {
                out.push(idx.iter().zip(&w).map(|(&p, wp)| wp * rows[p][c]).sum());
            }
            out
        })
        .collect()
}

/// Extrapolate one mode to null infinity. `radii` are the extraction spheres' coordinate radii, `series[k]`
/// the mode's values at radius k at `times` (the same for every radius), `mass` the total mass (for R and
/// r*), `order` the polynomial order in 1/R (1 or 2 usually; at most radii − 1). Returns the retarded times
/// u (every sample of the outermost radius whose u every radius covers) and R ψ at infinity there.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn extrapolate(radii: &[f64], times: &[f64], series: &[Vec<[f64; 2]>], mass: f64, order: usize) -> (Vec<f64>, Vec<[f64; 2]>) {
    assert!(radii.len() == series.len() && order < radii.len(), "need more radii than the order");
    let areal: Vec<f64> = radii.iter().map(|&r| areal_radius(r, mass)).collect();
    let rstar: Vec<f64> = areal.iter().map(|&r| tortoise(r, mass)).collect();
    // u at each radius: t − r*; R ψ as the quantity to fit
    let us: Vec<Vec<f64>> = rstar.iter().map(|rs| times.iter().map(|t| t - rs).collect()).collect();
    let rpsi: Vec<Vec<[f64; 2]>> = series.iter().zip(&areal).map(|(s, r)| s.iter().map(|v| [r * v[0], r * v[1]]).collect()).collect();
    let outer = radii.iter().enumerate().fold(0, |b, (k, r)| if *r > radii[b] { k } else { b });
    let (mut u_out, mut v_out) = (Vec::new(), Vec::new());
    for &u in &us[outer] {
        let vals: Option<Vec<[f64; 2]>> = (0..radii.len()).map(|k| sample(&us[k], &rpsi[k], u)).collect();
        let Some(vals) = vals else { continue };
        // least squares in x = 1/R: Σ_k (Σ_j a_j x_k^j − y_k)² → normal equations (order + 1)²
        let n = order + 1;
        let mut ata = vec![0.0; n * n];
        let mut aty = [vec![0.0; n], vec![0.0; n]];
        for (k, y) in vals.iter().enumerate() {
            let x = 1.0 / areal[k];
            let pw: Vec<f64> = (0..n).map(|j| x.powi(j as i32)).collect();
            for a in 0..n {
                for b in 0..n {
                    ata[a * n + b] += pw[a] * pw[b];
                }
                aty[0][a] += pw[a] * y[0];
                aty[1][a] += pw[a] * y[1];
            }
        }
        let sol = [solve(&ata, &aty[0], n), solve(&ata, &aty[1], n)];
        u_out.push(u);
        v_out.push([sol[0][0], sol[1][0]]);
    }
    (u_out, v_out)
}

/// Solve the small dense system `a x = b` (n × n) by Gaussian elimination with partial pivoting.
fn solve(a: &[f64], b: &[f64], n: usize) -> Vec<f64> {
    let mut m: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| a[i * n + j]).chain(std::iter::once(b[i])).collect()).collect();
    for c in 0..n {
        let p = (c..n).max_by(|&i, &j| m[i][c].abs().total_cmp(&m[j][c].abs())).unwrap();
        m.swap(c, p);
        for i in c + 1..n {
            let f = m[i][c] / m[c][c];
            for j in c..=n {
                m[i][j] -= f * m[c][j];
            }
        }
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        x[i] = (m[i][n] - (i + 1..n).map(|j| m[i][j] * x[j]).sum::<f64>()) / m[i][i];
    }
    x
}

/// The strain h = h₊ − i h× of a Ψ₄ mode sampled every `dt` (twice integrated by fixed-frequency
/// integration with cut-off `omega0`; a quarter of the mode's initial frequency is the usual choice, e.g.
/// m Ω_orbit / 4).
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn strain(psi4: &[[f64; 2]], dt: f64, omega0: f64) -> Vec<[f64; 2]> {
    ffi_integrals(psi4, dt, omega0).1
}

/// Radiated energy and z-angular momentum from Ψ₄ modes `modes[t][mode]` ([`mode_list`] order, R ψ at a
/// radius or extrapolated) sampled every `dt`, the time integrals by fixed-frequency integration (cut-off
/// `omega0`): dE/dt = (1/16π) Σ |∫ψ_lm|², dJ_z/dt = (1/16π) Σ m Im(conj(∫ψ_lm) ∬ψ_lm), the sign convention
/// of [`crate::analysis::psi4::Psi4Flux`]. Returns (E, J_z).
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn radiated(modes: &[Vec<[f64; 2]>], l_max: i64, dt: f64, omega0: f64) -> (f64, f64) {
    let list = mode_list(l_max);
    let (mut e, mut j) = (0.0, 0.0);
    for (k, &(_, m)) in list.iter().enumerate() {
        let s: Vec<[f64; 2]> = modes.iter().map(|row| row[k]).collect();
        let (i1, i2) = ffi_integrals(&s, dt, omega0);
        for (a, b) in i1.iter().zip(&i2) {
            e += (a[0] * a[0] + a[1] * a[1]) * dt;
            // Im(conj(∫ψ) · ∬ψ) = a_re b_im − a_im b_re
            j += m as f64 * (a[0] * b[1] - a[1] * b[0]) * dt;
        }
    }
    let c = 1.0 / (16.0 * std::f64::consts::PI);
    (c * e, c * j)
}

/// The modes of a `waves` series extrapolated to null infinity (see [`analyse`]).
#[derive(Clone, Debug, PartialEq)]
pub struct Extrapolated {
    /// The polynomial order in 1/R.
    pub order: usize,
    /// Radiated energy and z-angular momentum from the extrapolated modes.
    pub e_rad: f64,
    pub j_z: f64,
    /// The retarded times u.
    pub u: Vec<f64>,
    /// R ψ_lm at infinity, `psi4[mode][sample]`, [`mode_list`] order.
    pub psi4: Vec<Vec<[f64; 2]>>,
    /// R h_lm at infinity (the strain, h₊ − i h×), `strain[mode][sample]`.
    pub strain: Vec<Vec<[f64; 2]>>,
}

/// Everything `roemer waves` (and the Python `waves`) computes from a `waves` observer's series.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct WaveAnalysis {
    /// The extraction spheres' coordinate radii, in the order of the columns.
    pub radii: Vec<f64>,
    pub l_max: i64,
    /// [`mode_list`]`(l_max)`.
    pub modes: Vec<(i64, i64)>,
    /// True when the sample times were uneven and were resampled ([`resample_even`]).
    pub resampled: bool,
    /// The (even) sample times and their spacing.
    pub times: Vec<f64>,
    pub dt: f64,
    /// The cut-off of the fixed-frequency integration (given, or a quarter of the (2,2) mode's mean frequency at
    /// the outermost radius, at least 0.01; when that mode stays below a tenth of the strongest, a quarter of the
    /// strongest mode's).
    pub omega0: f64,
    /// Radiated energy and J_z at each radius (the modes scaled by the areal radius), in the order of `radii`.
    pub e_rad: Vec<f64>,
    pub j_z: Vec<f64>,
    /// None when there are not more radii than `order`, or when the radii have too few retarded times in common
    /// ([`Self::notes`] say so).
    pub extrapolated: Option<Extrapolated>,
    /// What makes the numbers doubtful, one sentence each: for the reader of the result.
    pub notes: Vec<String>,
}

/// The mean frequency of a mode sampled every `dt`: ∫|ω| |ψ̂|² dω / ∫|ψ̂|² dω, the same for a rotating and for a
/// real (linearly polarised) mode, and hardly touched by noise far below the wave. NaN for a mode that is zero.
fn spectral_mean_frequency(v: &[[f64; 2]], dt: f64) -> f64 {
    let n = v.len();
    let s = crate::analysis::psi4::dft(v);
    let (mut above, mut below) = (0.0, 0.0);
    for (k, c) in s.iter().enumerate() {
        let w = 2.0 * std::f64::consts::PI * k.min(n - k) as f64 / (n as f64 * dt);
        let p = c[0] * c[0] + c[1] * c[1];
        above += w * p;
        below += p;
    }
    above / below
}

/// The share of a mode's power at frequencies with fewer than four samples a period (the upper half of what the
/// samples can tell apart). 0 for a mode that is zero.
fn fast_share(v: &[[f64; 2]]) -> f64 {
    let n = v.len();
    let (mut above, mut all) = (0.0, 0.0);
    for (k, c) in crate::analysis::psi4::dft(v).iter().enumerate() {
        let p = c[0] * c[0] + c[1] * c[1];
        all += p;
        if 4 * k.min(n - k) > n {
            above += p;
        }
    }
    if all > 0.0 { above / all } else { 0.0 }
}

/// Analyse a `waves` observer's series (columns `t`, then `r<R>_l<l>m<m>_re/_im`): radiated energy and J_z per
/// radius, the modes extrapolated to infinity at polynomial order `order`, their strain and radiated energy and
/// J_z. `mass` is the total mass (areal radius, retarded time); `omega0` the fixed-frequency cut-off (None: a
/// quarter of the (2,2) mode's mean frequency at the outermost radius; see [`WaveAnalysis::omega0`]). An error is a
/// [`crate::Error::Waveform`].
pub fn analyse(s: &crate::run::output::Series, mass: f64, order: usize, omega0: Option<f64>) -> crate::Result<WaveAnalysis> {
    analyse_s(s, mass, order, omega0).map_err(crate::Error::waveform)
}

fn analyse_s(s: &crate::run::output::Series, mass: f64, order: usize, omega0: Option<f64>) -> Result<WaveAnalysis, String> {
    if !(mass.is_finite() && mass >= 0.0) {
        return Err(format!("the total mass {mass} must be a number, at least 0"));
    }
    if let Some(w) = omega0.filter(|w| !(w.is_finite() && *w > 0.0)) {
        return Err(format!("the cut-off omega0 = {w} must be positive"));
    }
    // columns r<R>_l<l>m<m>_re / _im: the radii and l_max
    let mut radii: Vec<f64> = Vec::new();
    let mut l_max = 2i64;
    for c in s.columns.iter().skip(1) {
        let (rad, rest) = c.get(1..).and_then(|c| c.split_once("_l")).ok_or(format!("column {c}"))?;
        let rad: f64 = rad.parse().map_err(|_| format!("column {c}"))?;
        if !radii.contains(&rad) {
            radii.push(rad);
        }
        let l: i64 = rest.split('m').next().unwrap().parse().map_err(|_| format!("column {c}"))?;
        l_max = l_max.max(l);
    }
    if radii.is_empty() {
        return Err("no mode columns (r<R>_l<l>m<m>_re/_im): not a waves series".into());
    }
    let modes = mode_list(l_max);
    if s.columns.len() != 1 + 2 * radii.len() * modes.len() {
        return Err(format!("{} columns for {} radii and l ≤ {l_max}", s.columns.len(), radii.len()));
    }
    if let Some(r) = radii.iter().find(|r| !(**r > 0.5 * mass && r.is_finite())) {
        return Err(format!("the sphere at r = {r} lies inside the horizon of the mass {mass} (r = M/2 in isotropic coordinates)"));
    }
    for (k, r) in s.rows.iter().enumerate() {
        if r.iter().any(|v| !v.is_finite()) {
            return Err(format!("the sample at t = {} holds a value that is not a number", r[0]));
        }
        if k > 0 && r[0] <= s.rows[k - 1][0] {
            return Err(format!("the sample times do not increase: {} after {}", r[0], s.rows[k - 1][0]));
        }
    }
    let mut notes = Vec::new();
    // the observers sample at the first step at or after each output time: uneven when the step does not divide
    // the interval; the time integrals need even samples
    let samples = resample_even(&s.rows);
    let resampled = samples != s.rows;
    let times: Vec<f64> = samples.iter().map(|r| r[0]).collect();
    if times.len() < 8 {
        return Err("too few samples".into());
    }
    let dt = times[1] - times[0];
    let widest = s.rows.windows(2).map(|w| (w[1][0] - w[0][0], w[0][0])).fold((0.0, 0.0), |a, b| if b.0 > a.0 { b } else { a });
    if widest.0 > 2.5 * dt {
        notes.push(format!("there is a gap of {:.4} in the samples after t = {:.4}, against {dt:.4} on average: the wave is interpolated across it", widest.0, widest.1));
    }
    // per radius and mode: the series (column 1 + 2 (k_r · modes + k_m))
    let col = |kr: usize, km: usize| 1 + 2 * (kr * modes.len() + km);
    let at = |kr: usize, km: usize| -> Vec<[f64; 2]> { samples.iter().map(|r| [r[col(kr, km)], r[col(kr, km) + 1]]).collect() };
    // ω₀: a quarter of the (2,2) mode's frequency at the outermost radius, unless given
    let k22 = modes.iter().position(|&(l, m)| l == 2 && m == 2).unwrap();
    let outer = radii.iter().enumerate().fold(0, |b, (k, r)| if *r > radii[b] { k } else { b });
    let strongest = |km: usize| at(outer, km).iter().map(|c| c[0].hypot(c[1])).fold(0.0, f64::max);
    let peaks: Vec<f64> = (0..modes.len()).map(strongest).collect();
    let kmax = (0..modes.len()).fold(k22, |b, k| if peaks[k] > peaks[b] { k } else { b });
    let ((l, m), v) = (modes[kmax], at(outer, kmax));
    // (nothing where every mode is zero: no wave, no energy)
    let ends = |c: &[f64; 2]| c[0].hypot(c[1]) / peaks[kmax].max(f64::MIN_POSITIVE);
    for (what, share) in [("begins", ends(&v[0])), ("ends", ends(&v[v.len() - 1]))] {
        if share > 0.05 {
            notes.push(format!("the ({l},{m}) mode at r = {} {what} at {:.0} % of its largest value: the time integrals take the series as periodic, which puts an error into the energy and the strain", radii[outer], 100.0 * share));
        }
    }
    let fast = fast_share(&v);
    if fast > 0.01 {
        notes.push(format!("the samples (every {dt:.4}) are too coarse for the wave: {:.0} % of the ({l},{m}) mode's power at r = {} lies at fewer than four samples a period, and what is faster than two is taken for a slower wave; record `waves` more often (every)", 100.0 * fast, radii[outer]));
    }
    // (without a wave in (2,2), as in a head-on collision along z, its phase is that of the noise, which gave a
    // cut-off far above the wave's frequency and too little energy)
    let by_22 = peaks[k22] >= 0.1 * peaks[kmax];
    let w0 = omega0.unwrap_or_else(|| {
        if !by_22 {
            notes.push(format!("the (2,2) mode stays below a tenth of the ({l},{m}) mode, whose frequency gives ω₀"));
            return (0.25 * spectral_mean_frequency(&v, dt)).max(0.01);
        }
        let v = at(outer, k22);
        let phase: Vec<f64> = v.iter().map(|c| c[1].atan2(c[0])).collect();
        let mut turns = 0.0;
        for k in 1..phase.len() {
            let mut d = phase[k] - phase[k - 1];
            d -= (d / (2.0 * std::f64::consts::PI)).round() * 2.0 * std::f64::consts::PI;
            turns += d.abs();
        }
        (0.25 * turns / (times.last().unwrap() - times[0])).max(0.01)
    });
    let quarter = 0.25 * spectral_mean_frequency(&at(outer, if by_22 { k22 } else { kmax }), dt);
    if omega0.is_none() && w0 > 1.5 * quarter.max(0.01) {
        notes.push(format!("ω₀ = {w0:.4} comes from the (2,2) mode's phase, noise and all; a quarter of its spectrum's mean frequency is {quarter:.4}: with too high a cut-off the energy and the strain are too small (compare --omega0 {quarter:.4})"));
    }
    let (mut e_rad, mut j_z) = (Vec::new(), Vec::new());
    for (kr, &rad) in radii.iter().enumerate() {
        let ra = areal_radius(rad, mass);
        let rows: Vec<Vec<[f64; 2]>> = (0..times.len())
            .map(|t| {
                (0..modes.len())
                    .map(|km| {
                        let v = &samples[t][col(kr, km)..col(kr, km) + 2];
                        [ra * v[0], ra * v[1]]
                    })
                    .collect()
            })
            .collect();
        let (e, j) = radiated(&rows, l_max, dt, w0);
        e_rad.push(e);
        j_z.push(j);
    }
    // (the retarded times that every radius covers: those of the outermost sphere, less the delay to the innermost)
    let rstar = |r: f64| tortoise(areal_radius(r, mass), mass);
    let inner = radii.iter().copied().fold(f64::INFINITY, f64::min);
    let common = ((times[times.len() - 1] - times[0]) - (rstar(radii[outer]) - rstar(inner))) / dt;
    let extrapolated = if radii.len() <= order {
        None
    } else if common < 8.0 {
        notes.push(format!("no extrapolation: the wave takes {:.1} from r = {inner} to r = {}, and the samples cover {:.1}: the radii have no or too few retarded times in common", rstar(radii[outer]) - rstar(inner), radii[outer], times[times.len() - 1] - times[0]));
        None
    } else {
        let mut ext: Vec<Vec<[f64; 2]>> = Vec::new();
        let mut u = Vec::new();
        for km in 0..modes.len() {
            let per_r: Vec<Vec<[f64; 2]>> = (0..radii.len()).map(|kr| at(kr, km)).collect();
            let (uu, v) = extrapolate(&radii, &times, &per_r, mass, order);
            u = uu;
            ext.push(v);
        }
        let rows: Vec<Vec<[f64; 2]>> = (0..u.len()).map(|t| ext.iter().map(|m| m[t]).collect()).collect();
        let (e, j) = radiated(&rows, l_max, dt, w0);
        let strain: Vec<Vec<[f64; 2]>> = ext.iter().map(|m| strain(m, dt, w0)).collect();
        Some(Extrapolated { order, e_rad: e, j_z: j, u, psi4: ext, strain })
    };
    Ok(WaveAnalysis { radii, l_max, modes, resampled, times, dt, omega0: w0, e_rad, j_z, extrapolated, notes })
}

#[cfg(test)]
mod tests {
    /// Uneven samples of a smooth signal, resampled evenly, reproduce it to the interpolation error; even samples
    /// come back unchanged.
    #[test]
    fn resample_even_samples() {
        let f = |t: f64| (0.1 * t).sin() + 0.5 * (0.05 * t).cos();
        let times: Vec<f64> = (0..200).map(|k| { let base = k as f64 * 1.0; base + if k % 3 == 1 { 0.25 } else { 0.0 } }).collect();
        let mut times = times;
        let last = *times.last().unwrap();
        times[199] = last.round();
        let rows: Vec<Vec<f64>> = times.iter().map(|&t| vec![t, f(t)]).collect();
        let out = super::resample_even(&rows);
        let dt = out[1][0] - out[0][0];
        assert!(out.windows(2).all(|w| ((w[1][0] - w[0][0]) - dt).abs() < 1e-12));
        let err = out.iter().map(|r| (r[1] - f(r[0])).abs()).fold(0.0, f64::max);
        assert!(err < 2e-5, "interpolation error {err}");
        let even: Vec<Vec<f64>> = (0..20).map(|k| vec![k as f64 * 0.5, f(k as f64 * 0.5)]).collect();
        assert_eq!(super::resample_even(&even), even);
    }

    use super::*;
    use crate::analysis::psi4::spin_weighted_ylm;

    /// A `waves` series, l ≤ 2, at `radii`: the modes `f(m, u)` at the retarded time u, over the areal radius.
    fn waves_series(radii: &[f64], times: &[f64], mass: f64, f: impl Fn(i64, f64) -> [f64; 2]) -> crate::run::output::Series {
        let mut columns = vec!["t".to_string()];
        for r in radii {
            for m in -2..=2 {
                columns.push(format!("r{r}_l2m{m}_re"));
                columns.push(format!("r{r}_l2m{m}_im"));
            }
        }
        let rows = times.iter().map(|&t| {
            let mut row = vec![t];
            for &r in radii {
                let ra = areal_radius(r, mass);
                for m in -2..=2 {
                    row.extend(f(m, t - tortoise(ra, mass)).map(|v| v / ra));
                }
            }
            row
        });
        crate::run::output::Series { rows: rows.collect(), columns }
    }

    /// Uniform noise in [−1, 1] (a linear congruential generator).
    fn noise() -> impl FnMut() -> f64 {
        let mut s = 12345u64;
        move || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (s >> 11) as f64 / (1u64 << 52) as f64 - 1.0
        }
    }

    /// A wave of frequency 0.37 in (2,0) only, noise of 10⁻¹² in the other modes: the default ω₀ is a quarter of the
    /// wave's frequency, and the energy that of the right cut-off. It came from the noise's phase: 4 to 17 times too
    /// high, and 36 to 95 % of the energy lost.
    #[test]
    fn a_wave_without_a_22_mode_sets_the_cut_off() {
        for dt in [0.25, 0.5, 1.0] {
            let n = std::cell::RefCell::new(noise());
            let f = |m: i64, u: f64| if m == 0 { [1e-2 * (-((u - 60.0) / 12.0).powi(2)).exp() * (0.37 * u).cos(), 0.0] } else { [0.0; 2].map(|_: f64| 1e-12 * n.borrow_mut()()) };
            let times: Vec<f64> = (0..(200.0 / dt) as usize).map(|k| k as f64 * dt).collect();
            let s = waves_series(&[30.0], &times, 1.0, f);
            let (a, right) = (analyse(&s, 1.0, 1, None).unwrap(), analyse(&s, 1.0, 1, Some(0.37 / 4.0)).unwrap());
            println!("dt = {dt}: ω₀ = {:.4} (right {:.4}), E = {:.6e} against {:.6e}; {:?}", a.omega0, right.omega0, a.e_rad[0], right.e_rad[0], a.notes);
            assert!((a.omega0 / right.omega0 - 1.0).abs() < 0.25, "ω₀ = {}", a.omega0);
            assert!((a.e_rad[0] / right.e_rad[0] - 1.0).abs() < 0.02, "E = {} against {}", a.e_rad[0], right.e_rad[0]);
            assert!(a.notes.len() == 1 && a.notes[0].contains("whose frequency gives ω₀"), "{:?}", a.notes);
            assert!(right.notes.is_empty(), "{:?}", right.notes);
        }
    }

    /// Samples too coarse for the wave are said: of a wave of frequency 0.37 (a period of 17), those up to every 3
    /// are not, those every 5 and more are: fewer than four a period.
    #[test]
    fn samples_too_coarse_for_the_wave_are_said() {
        let pulse = |u: f64| { let a = 1e-2 * (-((u - 150.0) / 40.0).powi(2)).exp(); [a * (0.37 * u).cos(), a * (0.37 * u).sin()] };
        for (dt, coarse) in [(0.5, false), (3.0, false), (5.0, true), (6.0, true), (8.0, true)] {
            let times: Vec<f64> = (0..(360.0 / dt) as usize).map(|k| k as f64 * dt).collect();
            let a = analyse(&waves_series(&[30.0], &times, 1.0, |m, u| if m == 2 { pulse(u) } else { [0.0; 2] }), 1.0, 1, None).unwrap();
            println!("dt = {dt}: {:?}", a.notes);
            assert_eq!(a.notes.iter().any(|n| n.contains("too coarse")), coarse, "dt = {dt}");
        }
    }

    /// The default ω₀ with a wave in (2,2) is a quarter of its phase's mean rate, as before; noise before the wave
    /// arrives raises it, and a note says so.
    #[test]
    fn a_wave_in_the_22_mode_keeps_its_cut_off() {
        let pulse = |u: f64| { let a = 1e-2 * (-((u - 60.0) / 12.0).powi(2)).exp(); [a * (0.37 * u).cos(), a * (0.37 * u).sin()] };
        let times: Vec<f64> = (0..400).map(|k| k as f64 * 0.5).collect();
        let clean = analyse(&waves_series(&[30.0], &times, 1.0, |m, u| if m == 2 { pulse(u) } else { [0.0; 2] }), 1.0, 1, None).unwrap();
        assert!((clean.omega0 - 0.37 / 4.0).abs() < 1e-12 && clean.notes.is_empty(), "{} {:?}", clean.omega0, clean.notes);
        let n = std::cell::RefCell::new(noise());
        let noisy = analyse(&waves_series(&[30.0], &times, 1.0, |m, u| if m == 2 { pulse(u).map(|v| v + 1e-9 * n.borrow_mut()()) } else { [0.0; 2] }), 1.0, 1, None).unwrap();
        println!("noise of 1e-7 of the wave: ω₀ = {:.4}; {:?}", noisy.omega0, noisy.notes);
        assert!(noisy.omega0 > 2.0 * clean.omega0 && noisy.notes.len() == 1 && noisy.notes[0].contains("mean frequency is 0.09"), "{:?}", noisy.notes);
    }

    /// A run that ends before the wave has passed from the innermost to the outermost sphere has no value at infinity
    /// (it was E = J_z = 0), and says why; one that ends in the middle of the wave says so.
    #[test]
    fn a_run_too_short_for_its_radii_has_no_value_at_infinity() {
        let f = |m: i64, u: f64| if m == 2 { [1e-2 * (0.3 * u).cos(), 1e-2 * (0.3 * u).sin()] } else { [0.0; 2] };
        for t_end in [20usize, 42] {
            let times: Vec<f64> = (0..=2 * t_end).map(|k| k as f64 * 0.5).collect();
            let a = analyse(&waves_series(&[20.0, 40.0, 60.0], &times, 1.0, f), 1.0, 1, None).unwrap();
            assert!(a.extrapolated.is_none(), "t_end = {t_end}");
            assert!(a.notes.iter().any(|n| n.contains("no extrapolation")), "{:?}", a.notes);
            assert!(a.notes.iter().any(|n| n.contains("ends at 100 %")) && a.notes.iter().any(|n| n.contains("begins at 100 %")), "{:?}", a.notes);
        }
        let times: Vec<f64> = (0..=200).map(|k| k as f64 * 0.5).collect();
        assert!(analyse(&waves_series(&[20.0, 40.0, 60.0], &times, 1.0, f), 1.0, 1, None).unwrap().extrapolated.is_some());
    }

    /// What no analysis can be made of is refused by name; a gap in the samples is said.
    #[test]
    fn nonsense_is_refused() {
        let f = |m: i64, u: f64| if m == 2 { let a = (-((u - 20.0) / 8.0).powi(2)).exp(); [a * (0.5 * u).cos(), a * (0.5 * u).sin()] } else { [0.0; 2] };
        let times: Vec<f64> = (0..200).map(|k| k as f64 * 0.5).collect();
        let s = waves_series(&[20.0], &times, 1.0, f);
        assert!(analyse(&s, 1.0, 1, None).unwrap().notes.is_empty());
        for (mass, w, what) in [(-1.0, None, "total mass"), (f64::NAN, None, "total mass"), (1.0, Some(0.0), "omega0"), (1.0, Some(f64::NAN), "omega0"), (1.0, Some(-0.1), "omega0"), (41.0, None, "inside the horizon")] {
            let e = analyse(&s, mass, 1, w).unwrap_err();
            assert!(matches!(e, crate::Error::Waveform { .. }) && e.contains(what), "{e:?}");
        }
        let with = |change: fn(&mut Vec<Vec<f64>>)| {
            let mut s = s.clone();
            change(&mut s.rows);
            analyse(&s, 1.0, 1, None)
        };
        assert!(with(|r| r[7][3] = f64::NAN).unwrap_err().contains("t = 3.5"));
        assert!(with(|r| r[7][0] = 3.0).unwrap_err().contains("do not increase: 3 after 3"));
        let none = with(|r| r.iter_mut().for_each(|r| r[1..].fill(0.0))).unwrap();
        assert!(none.e_rad == [0.0] && none.omega0 == 0.01 && none.notes.is_empty(), "{none:?}");
        let gap = with(|r| { r.drain(150..170); }).unwrap();
        assert!(gap.notes.len() == 1 && gap.notes[0].contains("a gap of 10.5"), "{:?}", gap.notes);
    }

    /// A field made of known modes is decomposed back into them.
    #[test]
    fn modes_of_a_known_field() {
        let sphere = SphereQuadrature::new(10.0, 12);
        let coef = |l: i64, m: i64| [0.1 * l as f64 + 0.01 * m as f64, 0.02 * m as f64 - 0.05];
        let psi: Vec<[f64; 2]> = sphere
            .nodes
            .iter()
            .map(|q| {
                let mut v = [0.0; 2];
                for (l, m) in mode_list(4) {
                    let (c, y) = (coef(l, m), spin_weighted_ylm(-2, l, m, q.theta, q.phi));
                    v[0] += c[0] * y[0] - c[1] * y[1];
                    v[1] += c[0] * y[1] + c[1] * y[0];
                }
                v
            })
            .collect();
        let got = modes(&sphere, &psi, 4);
        for ((l, m), g) in mode_list(4).into_iter().zip(got) {
            let c = coef(l, m);
            assert!((g[0] - c[0]).abs() < 1e-12 && (g[1] - c[1]).abs() < 1e-12, "({l}, {m}): {g:?} vs {c:?}");
        }
    }

    /// An outgoing wave R ψ = f(u)(1 + a/R + b/R²) at four radii extrapolates to f(u); order 2 removes the
    /// 1/R² term too.
    #[test]
    fn extrapolation_recovers_the_wave_at_infinity() {
        let (mass, dt) = (1.0, 0.1);
        let f = |u: f64| [(0.3 * u).sin() * (-(u - 40.0) * (u - 40.0) / 400.0).exp(), (0.3 * u).cos() * (-(u - 40.0) * (u - 40.0) / 400.0).exp()];
        let radii = [40.0, 50.0, 60.0, 80.0];
        let times: Vec<f64> = (0..2000).map(|k| k as f64 * dt).collect();
        let series: Vec<Vec<[f64; 2]>> = radii
            .iter()
            .map(|&r| {
                let ra = areal_radius(r, mass);
                let rs = tortoise(ra, mass);
                times
                    .iter()
                    .map(|t| {
                        let v = f(t - rs);
                        let k = (1.0 + 3.0 / ra + 20.0 / (ra * ra)) / ra;
                        [k * v[0], k * v[1]]
                    })
                    .collect()
            })
            .collect();
        for (order, tol) in [(1, 1e-2), (2, 2e-5)] {
            let (u, v) = extrapolate(&radii, &times, &series, mass, order);
            assert!(u.len() > 1000);
            let err = u.iter().zip(&v).map(|(u, v)| ((v[0] - f(*u)[0]).abs()).max((v[1] - f(*u)[1]).abs())).fold(0.0, f64::max);
            assert!(err < tol, "order {order}: error {err:e}");
        }
    }

    /// The strain of ψ = e^{iωt} (a whole number of periods) is −e^{iωt}/ω².
    #[test]
    fn strain_of_a_sinusoid() {
        let (n, dt) = (256, 0.1);
        let w = 2.0 * std::f64::consts::PI * 8.0 / (n as f64 * dt);
        let psi: Vec<[f64; 2]> = (0..n).map(|k| [(w * k as f64 * dt).cos(), (w * k as f64 * dt).sin()]).collect();
        let h = strain(&psi, dt, 0.1 * w);
        for (k, v) in h.iter().enumerate() {
            let e = [-(w * k as f64 * dt).cos() / (w * w), -(w * k as f64 * dt).sin() / (w * w)];
            assert!((v[0] - e[0]).abs() < 1e-10 && (v[1] - e[1]).abs() < 1e-10);
        }
    }
}
