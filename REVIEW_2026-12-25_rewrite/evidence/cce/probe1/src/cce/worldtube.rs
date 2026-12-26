//! Worldtube data: the 3+1 metric on a coordinate sphere as a time series of spherical-harmonic coefficients (what the
//! `cce_worldtube` observer writes), and sources of worldtube data for the characteristic evolution: recorded
//! ([`ModalWorldtube`]) or analytic ([`AnalyticWorldtube`], for the tests).
//!
//! **Recorded data.** Twenty real functions on the sphere: γ_ij (xx, xy, xz, yy, yz, zz), ∂_r γ_ij, β^i, ∂_r β^i, α,
//! ∂_r α, each as the coefficients a_lm = ∮ f Ȳ_lm dΩ (l ≤ l_max, m ≥ 0: a_{l,−m} = (−1)^m conj(a_lm) for a real
//! function), real and imaginary parts. Time derivatives are not recorded: the source interpolates the coefficients
//! in time with a Lagrange polynomial through the nearest samples (8 by default) and differentiates that polynomial, so
//! any gauge and any formulation of the Cauchy evolution can supply data. (SpECTRE's worldtube files carry ∂_t from the
//! evolution equations instead; both are interpolated in time the same way.)

use super::boundary::CartesianWorldtube;
use super::complex::C64;
use super::evolve::WorldtubeSource;
use super::swsh::{mode_index, Grid};

/// The functions of a worldtube record, in order.
pub const FUNCTIONS: [&str; 20] = [
    "gxx", "gxy", "gxz", "gyy", "gyz", "gzz", "dr_gxx", "dr_gxy", "dr_gxz", "dr_gyy", "dr_gyz", "dr_gzz", "betax", "betay", "betaz", "dr_betax", "dr_betay", "dr_betaz", "alpha", "dr_alpha",
];

/// The number of real values per function of a record with `l_max`: (l_max + 1)(l_max + 2).
pub fn values_per_function(l_max: usize) -> usize {
    (l_max + 1) * (l_max + 2)
}

/// The column names of a worldtube series: t, then for each function f and mode (l, m ≥ 0): f_l{l}m{m}_re, _im.
pub fn columns(l_max: usize) -> Vec<String> {
    let mut c = vec!["t".to_string()];
    for f in FUNCTIONS {
        for l in 0..=l_max {
            for m in 0..=l {
                c.push(format!("{f}_l{l}m{m}_re"));
                c.push(format!("{f}_l{l}m{m}_im"));
            }
        }
    }
    c
}

/// Pack the nodal values of the twenty functions (each on the points of `grid`) into a record row (without t).
pub fn pack(grid: &Grid, nodal: &[Vec<f64>; 20]) -> Vec<f64> {
    let mut row = Vec::with_capacity(20 * values_per_function(grid.l_max));
    for f in nodal {
        let a = grid.forward(0, &f.iter().map(|&v| C64::real(v)).collect::<Vec<_>>());
        for l in 0..=grid.l_max {
            for m in 0..=l as i64 {
                let c = a[mode_index(l, m)];
                row.push(c.re);
                row.push(c.im);
            }
        }
    }
    row
}

/// Full complex coefficient vectors ((l_max_grid + 1)² entries, modes above the record's l_max zero) of function `f`
/// from a record row (without t).
fn unpack(row: &[f64], l_rec: usize, f: usize, l_grid: usize) -> Vec<C64> {
    let nv = values_per_function(l_rec);
    let base = f * nv;
    let mut a = vec![C64::ZERO; (l_grid + 1) * (l_grid + 1)];
    let mut k = base;
    for l in 0..=l_rec {
        for m in 0..=l as i64 {
            let c = C64::new(row[k], row[k + 1]);
            k += 2;
            if l <= l_grid {
                a[mode_index(l, m)] = c;
                if m > 0 {
                    let s = if m % 2 == 0 { 1.0 } else { -1.0 };
                    a[mode_index(l, -m)] = c.conj() * s;
                }
            }
        }
    }
    a
}

/// Recorded worldtube data (the `cce_worldtube` series), interpolated in time.
#[derive(Clone, Debug)]
pub struct ModalWorldtube {
    pub radius: f64,
    pub l_max: usize,
    pub times: Vec<f64>,
    /// One row per time (without t).
    pub rows: Vec<Vec<f64>>,
    /// Points of the Lagrange interpolation in time.
    pub order: usize,
}

impl ModalWorldtube {
    /// From a series with [`columns`] (t first) and the sphere's radius.
    pub fn from_series(series: &numerical_relativity::run::output::Series, radius: f64) -> Result<Self, String> {
        let nc = series.columns.len();
        let per = (nc - 1) / 20;
        let l_max = (0..64).find(|&l| values_per_function(l) == per).ok_or_else(|| format!("{nc} columns are not a worldtube record"))?;
        if series.columns != columns(l_max) {
            return Err("the columns are not those of a cce_worldtube series".into());
        }
        let mut times = Vec::new();
        let mut rows = Vec::new();
        for r in &series.rows {
            if r.iter().any(|v| !v.is_finite()) {
                return Err(format!("the sample at t = {} holds a value that is not a number", r[0]));
            }
            // keep strictly increasing times (a resumed run may repeat a sample)
            if times.last().is_some_and(|&t: &f64| r[0] <= t) {
                continue;
            }
            times.push(r[0]);
            rows.push(r[1..].to_vec());
        }
        if times.len() < 8 {
            return Err(format!("{} samples: the time interpolation needs at least 8", times.len()));
        }
        Ok(Self { radius, l_max, times, rows, order: 8 })
    }

    /// The widest gap between samples where it is more than 2.5 times the middle one, in words: the characteristic evolution
    /// takes the metric on the worldtube from an interpolation across it.
    pub fn gap(&self) -> Option<String> {
        let mut steps: Vec<(f64, f64)> = self.times.windows(2).map(|w| (w[1] - w[0], w[0])).collect();
        steps.sort_by(|a, b| a.0.total_cmp(&b.0));
        let (middle, (widest, after)) = (steps[steps.len() / 2].0, *steps.last()?);
        (widest > 2.5 * middle).then(|| format!("there is a gap of {widest:.4} in the worldtube samples after t = {after:.4}, against {middle:.4} in the middle: the metric is interpolated across it"))
    }

    /// Zero the recorded modes above `l` (all twenty functions, every sample).
    pub fn truncate(&mut self, l: usize) {
        let nv = values_per_function(self.l_max);
        for row in &mut self.rows {
            for f in 0..20 {
                let mut k = f * nv;
                for ll in 0..=self.l_max {
                    for _m in 0..=ll {
                        if ll > l {
                            row[k] = 0.0;
                            row[k + 1] = 0.0;
                        }
                        k += 2;
                    }
                }
            }
        }
    }
}

impl WorldtubeSource for ModalWorldtube {
    fn time_range(&self) -> (f64, f64) {
        (self.times[0], *self.times.last().unwrap())
    }

    fn slice(&self, t: f64, grid: &Grid) -> CartesianWorldtube {
        let n = self.times.len();
        let o = self.order.min(n);
        let i = self.times.partition_point(|&x| x <= t);
        let start = i.saturating_sub(o / 2).min(n - o);
        let xs = &self.times[start..start + o];
        // Lagrange weights and derivative weights
        let mut w = vec![0.0; o];
        let mut dw = vec![0.0; o];
        for a in 0..o {
            let mut p = 1.0;
            let mut s = 0.0;
            for b in 0..o {
                if b != a {
                    p *= (t - xs[b]) / (xs[a] - xs[b]);
                }
            }
            for c in 0..o {
                if c == a {
                    continue;
                }
                let mut q = 1.0 / (xs[a] - xs[c]);
                for b in 0..o {
                    if b != a && b != c {
                        q *= (t - xs[b]) / (xs[a] - xs[b]);
                    }
                }
                s += q;
            }
            w[a] = p;
            dw[a] = s;
        }
        let nv = self.rows[0].len();
        let mut val = vec![0.0; nv];
        let mut der = vec![0.0; nv];
        for a in 0..o {
            let row = &self.rows[start + a];
            for k in 0..nv {
                val[k] += w[a] * row[k];
                der[k] += dw[a] * row[k];
            }
        }
        let field = |row: &[f64], f: usize| -> Vec<f64> { grid.inverse(0, &unpack(row, self.l_max, f, grid.l_max)).iter().map(|c| c.re).collect() };
        let vals: Vec<Vec<f64>> = (0..20).map(|f| field(&val, f)).collect();
        let ders: Vec<Vec<f64>> = [0, 1, 2, 3, 4, 5, 12, 13, 14, 18].iter().map(|&f| field(&der, f)).collect();
        let np = grid.size();
        let mut wt = CartesianWorldtube { radius: self.radius, ..Default::default() };
        for p in 0..np {
            wt.g.push(std::array::from_fn(|c| vals[c][p]));
            wt.dr_g.push(std::array::from_fn(|c| vals[6 + c][p]));
            wt.dt_g.push(std::array::from_fn(|c| ders[c][p]));
            wt.shift.push(std::array::from_fn(|i| vals[12 + i][p]));
            wt.dr_shift.push(std::array::from_fn(|i| vals[15 + i][p]));
            wt.dt_shift.push(std::array::from_fn(|i| ders[6 + i][p]));
            wt.lapse.push(vals[18][p]);
            wt.dr_lapse.push(vals[19][p]);
            wt.dt_lapse.push(ders[9][p]);
        }
        wt
    }
}

/// The 3+1 metric of an analytic spacetime: (γ_ij, α, β^i) at (t, x).
pub type AdmFn = dyn Fn(f64, [f64; 3]) -> ([f64; 6], f64, [f64; 3]) + Sync + Send;

/// Analytic worldtube data: the metric at the sphere's points, its radial and time derivatives by 8th-order centred
/// differences with step `fd` (errors ~ fd⁸, far below the tests' levels for fd ≈ 0.02 of the variation scale).
pub struct AnalyticWorldtube {
    pub radius: f64,
    pub metric: Box<AdmFn>,
    pub t_range: (f64, f64),
    pub fd: f64,
}

impl AnalyticWorldtube {
    /// The worldtube data at time `t` as a record row (for testing the recorded path).
    pub fn record_row(&self, t: f64, grid: &Grid) -> Vec<f64> {
        let wt = self.slice(t, grid);
        let nodal: [Vec<f64>; 20] = std::array::from_fn(|f| match f {
            0..=5 => wt.g.iter().map(|v| v[f]).collect(),
            6..=11 => wt.dr_g.iter().map(|v| v[f - 6]).collect(),
            12..=14 => wt.shift.iter().map(|v| v[f - 12]).collect(),
            15..=17 => wt.dr_shift.iter().map(|v| v[f - 15]).collect(),
            18 => wt.lapse.clone(),
            _ => wt.dr_lapse.clone(),
        });
        pack(grid, &nodal)
    }
}

/// 8th-order centred first-derivative weights at offsets ±1 … ±4.
const FD8: [f64; 4] = [4.0 / 5.0, -1.0 / 5.0, 4.0 / 105.0, -1.0 / 280.0];

impl WorldtubeSource for AnalyticWorldtube {
    fn time_range(&self) -> (f64, f64) {
        self.t_range
    }

    fn slice(&self, t: f64, grid: &Grid) -> CartesianWorldtube {
        let mut wt = CartesianWorldtube { radius: self.radius, ..Default::default() };
        let flat = |v: &([f64; 6], f64, [f64; 3])| -> [f64; 10] { [v.0[0], v.0[1], v.0[2], v.0[3], v.0[4], v.0[5], v.1, v.2[0], v.2[1], v.2[2]] };
        for n in grid.unit_vectors() {
            let at = |tt: f64, r: f64| flat(&(self.metric)(tt, [r * n[0], r * n[1], r * n[2]]));
            let v = at(t, self.radius);
            let mut dr = [0.0; 10];
            let mut dt = [0.0; 10];
            for (k, c) in FD8.iter().enumerate() {
                let h = (k + 1) as f64 * self.fd;
                let (rp, rm) = (at(t, self.radius + h), at(t, self.radius - h));
                let (tp, tm) = (at(t + h, self.radius), at(t - h, self.radius));
                for i in 0..10 {
                    dr[i] += c * (rp[i] - rm[i]) / self.fd;
                    dt[i] += c * (tp[i] - tm[i]) / self.fd;
                }
            }
            wt.g.push(std::array::from_fn(|c| v[c]));
            wt.dr_g.push(std::array::from_fn(|c| dr[c]));
            wt.dt_g.push(std::array::from_fn(|c| dt[c]));
            wt.lapse.push(v[6]);
            wt.dr_lapse.push(dr[6]);
            wt.dt_lapse.push(dt[6]);
            wt.shift.push(std::array::from_fn(|i| v[7 + i]));
            wt.dr_shift.push(std::array::from_fn(|i| dr[7 + i]));
            wt.dt_shift.push(std::array::from_fn(|i| dt[7 + i]));
        }
        wt
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A gap in the samples is found, even or uneven sampling is none; a mass that is not positive is refused.
    #[test]
    fn a_gap_in_the_samples_is_said() {
        let tube = |times: Vec<f64>| ModalWorldtube { radius: 20.0, l_max: 2, rows: vec![Vec::new(); times.len()], times, order: 8 };
        assert_eq!(tube((0..20).map(|k| 0.5 * k as f64).collect()).gap(), None);
        assert_eq!(tube((0..20).map(|k| 0.5 * k as f64 + if k % 3 == 1 { 0.2 } else { 0.0 }).collect()).gap(), None);
        let said = tube((0..20).filter(|k| !(8..12).contains(k)).map(|k| 0.5 * k as f64).collect()).gap().unwrap();
        assert!(said.contains("gap of 2.5000") && said.contains("after t = 3.5000"), "{said}");
        for m in ["0", "-1", "NaN"] {
            for args in [vec!["--mass", m, "x.h5"], vec!["memory", "--mass", m, "x.h5"]] {
                let e = crate::cce::cli::run(&args.iter().map(|a| a.to_string()).collect::<Vec<_>>()).unwrap_err().to_string();
                assert!(e.contains("must be positive"), "{e}");
            }
        }
    }
}
