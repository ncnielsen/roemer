//! One black hole computed by FUKA, without excision here: `[initial_data] kind = "fuka_hole"`.
//!
//! FUKA 3.0 ([`crate::initial_data::fuka`]) solves a single hole (`BH_TOTAL_BC`: conformally flat, maximally sliced,
//! spinning about z, at the origin) outside a sphere, the apparent horizon at coordinate radius r_h, and has no data
//! inside it. `roemer fuka-points` writes the grid's points and, after them, those of [`SHELLS`] spheres just outside
//! r_h ([`shell_points`]); `fuka-export` evaluates the data there (format `NRFHOL01`, described at the head of
//! `tools/fuka-export/single_hole.cpp`); the run reads the values, keeps every one outside r_h as it is, and fills the
//! inside.
//!
//! # The filling
//!
//! What is inside a horizon does not reach the outside, so any smooth filling serves (Brown, Sarbach, Schnetter,
//! Tiglio, Diener, Hawke & Pollney 2007, arXiv:0707.3101; Brown, Diener, Sarbach, Schnetter & Tiglio 2009,
//! arXiv:0809.3533). The finite differences of points outside do reach in by up to four cells, so the filling has to
//! go on from the data there as the solution would. The filled fields are ln α, β^i, ln χ, K and Ã_ij (the
//! logarithms keep α and χ positive). For each:
//!
//! 1. on every sphere the field is expanded in real spherical harmonics up to l = [`L_MAX`];
//! 2. each coefficient is fitted over the spheres by a polynomial of degree [`DEGREE`] in u = r_h/r (Chebyshev, least
//!    squares), in which the fields of a hole are smooth out to infinity;
//! 3. f_lm / r^l is continued by its Taylor polynomial of order N (`filling_order`) in r² about r = r_h, from the fit.
//!
//! The filling is thus a polynomial in x, y, z inside, regular at the centre, and depends on the data only, not
//! on the grid. At r_h the value and the first N radial derivatives are the solution's (as well as the fit knows
//! them): C^N. The error a depth d inside is of order d^(N+1), so second differences across the horizon err by
//! h^(N−1): with the default N = 6 by h⁵, one order above the scheme.
//!
//! Measured on [`trumpet`], where the inside is known (`tests`): next to the horizon the constraints of the true data
//! are 4.9e-5 at h = 0.04 and 3.4e-6 at 0.02, from the differences alone. The filling changes them by 1.7e-3 and 4.2e-4 with N = 3,
//! 1.2e-4 and 7.5e-6 with N = 5, 2.3e-5 and 7.1e-7 with N = 6: the lowest order that stays below the scheme's own error. An error of the data (relative
//! size e, different on every sphere) grows to about 10 e at 0.02 inside and 300 e at 0.07, whatever N from 5 to 7. The published elliptic
//! filling (sixth derivatives, C² at the join; worked out for the same data) leaves an error in second differences that hardly falls with h.
//!
//! The lapse of 1+log slicing outruns light, so what differs deep inside between two fillings does reach the slicing outside: at t = 1 the
//! lapse just outside differs by 4e-4 between N = 3 and 6, at h = 0.12 and at 0.06 (`tests::two_fillings_evolved`). The spacetime does not.

use crate::initial_data::fuka::{km_per_unit, version_text};
use crate::initial_data::lorene::key;
use crate::initial_data::punctures::InitialLapse;
use crate::mesh::refinement_tree::RefinedTree;
use crate::run::registry::{FillCx, KeySpec, KeyType};
use crate::run::runfile::RunFile;
use rayon::prelude::*;
use std::collections::HashMap;
use std::io::Read;
use std::path::Path;

/// The run file's kind.
pub const FUKA_HOLE: &str = "fuka_hole";

const MAGIC: &[u8; 8] = b"NRFHOL01";
/// The scalars and the arrays of a values file.
pub const N_SCALARS: usize = 16;
pub const N_ARRAYS: usize = 20;

/// The spheres on which the fields are sampled for the filling, from [`INNER`] to [`OUTER`] times r_h.
pub const SHELLS: usize = 16;
const INNER: f64 = 1.001;
const OUTER: f64 = 1.8;
/// Gauss–Legendre points in cos θ on a sphere; twice as many in φ.
const N_THETA: usize = 16;
const PER_SHELL: usize = 2 * N_THETA * N_THETA;
/// The largest degree of the spherical harmonics.
pub const L_MAX: usize = 14;
const N_LM: usize = (L_MAX + 1) * (L_MAX + 1);
/// The degree in r_h/r of the fit over the spheres.
pub const DEGREE: usize = 8;
/// The filled fields: ln α, β^i, ln χ, K, Ã_ij.
const N_FIELDS: usize = 12;
/// The default of `filling_order`.
pub const FILLING_ORDER: usize = 6;

/// How closely the file's radius, mass and spin must match the run file's.
const MATCH: f64 = 1e-4;
/// The largest difference between the fit and the data just outside the horizon.
const MISFIT: f64 = 1e-3;

/// γ_ij, K_ij (xx, xy, xz, yy, yz, zz), α, β^i.
pub type Adm = ([f64; 6], [f64; 6], f64, [f64; 3]);

/// The keys of `[initial_data] kind = "fuka_hole"`.
pub const KEYS: &[KeySpec] = {
    use KeyType::*;
    &[
        KeySpec { name: "file", ty: Text, doc: "the values of fuka-export (at the points of roemer fuka-points)" },
        KeySpec { name: "horizon_radius", ty: Number, doc: "the coordinate radius of FUKA's excision sphere, the apparent horizon" },
        KeySpec { name: "mass", ty: Number, doc: "the Christodoulou mass the file must have (default: not checked)" },
        KeySpec { name: "spin", ty: Number, doc: "the dimensionless spin the file must have (default: not checked)" },
        KeySpec { name: "filling_order", ty: Integer, doc: "derivatives of the filling inside that are the data's at the horizon, 2 to 7 (default 6)" },
    ]
};

/// The parsed keys.
#[derive(Clone, Debug, PartialEq)]
pub struct HoleSpec {
    pub file: String,
    pub horizon_radius: f64,
    pub mass: Option<f64>,
    pub spin: Option<f64>,
    pub filling_order: usize,
    /// Lapse and shift from the data (`[gauge] initial = "from-data"`, the default).
    pub gauge_from_data: bool,
}

impl HoleSpec {
    /// From the `[initial_data]` table (without `kind`; `initial_gauge` put in by the parser if `[gauge] initial` is given).
    pub fn from_table(t: &toml::Table) -> Result<Self, String> {
        let num = |k: &str| t.get(k).and_then(|v| v.as_float().or(v.as_integer().map(|i| i as f64)));
        let file = t.get("file").and_then(|v| v.as_str()).filter(|f| !f.is_empty()).ok_or("file: the values file of fuka-export is needed")?;
        let horizon_radius = num("horizon_radius").ok_or("horizon_radius is needed: the radius of FUKA's excision sphere, about which roemer fuka-points puts the points for the filling")?;
        if !(horizon_radius > 0.0 && horizon_radius.is_finite()) {
            return Err(format!("horizon_radius = {horizon_radius} must be above 0"));
        }
        let (mass, spin) = (num("mass"), num("spin"));
        if mass.is_some_and(|m| m.is_nan() || m <= 0.0) {
            return Err("mass must be above 0".into());
        }
        if spin.is_some_and(|s| s.is_nan() || s.abs() >= 1.0) {
            return Err("spin: the dimensionless spin lies between -1 and 1".into());
        }
        let order = t.get("filling_order").and_then(|v| v.as_integer()).unwrap_or(FILLING_ORDER as i64);
        if !(2..=7).contains(&order) {
            return Err(format!("filling_order = {order}: use 2 to 7"));
        }
        let gauge_from_data = t.get("initial_gauge").and_then(|v| v.as_str()) != Some("standard");
        Ok(Self { file: file.into(), horizon_radius, mass, spin, filling_order: order as usize, gauge_from_data })
    }

    /// The spec of a run file of this kind.
    pub fn of(rf: &RunFile) -> Option<Self> {
        match &rf.initial_data {
            crate::run::runfile::InitialDataSpec::Other { kind, table } if kind == FUKA_HOLE => Self::from_table(table).ok(),
            _ => None,
        }
    }

    /// The points of `rf` for `fuka-export`: the grid's, then the spheres'.
    pub fn points(&self, rf: &RunFile) -> Result<Vec<[f64; 3]>, String> {
        self.check_grid(rf, &crate::run::runner::layout(rf)?)?;
        let mut p = crate::initial_data::lorene::points_of(rf)?;
        p.extend(shell_points(self.horizon_radius));
        Ok(p)
    }

    /// The boxes must be known beforehand and the finest must hold the horizon.
    fn check_grid(&self, rf: &RunFile, r: &RefinedTree) -> Result<(), String> {
        if rf.grid.adaptive.is_some() {
            return Err("[grid.adaptive]: the values are known only at the points of roemer fuka-points, so the boxes must be fixed: leave it out".into());
        }
        if rf.grid.periodic {
            return Err("[grid] boundary = \"periodic\": the hole is alone in space; use \"radiative\"".into());
        }
        let holds = r.levels.last().into_iter().flatten().any(|b| {
            let (h, half) = (b.grid.h(), 0.5 * (b.grid.n() - 1) as f64 * b.grid.h());
            b.origin.iter().all(|o| o.abs() + self.horizon_radius + 4.0 * h <= half)
        });
        if !holds {
            return Err(format!("the finest box does not hold the hole at the origin (horizon radius {}) with 4 cells to spare: FUKA's hole sits at the origin, and the finest box must cover it", self.horizon_radius));
        }
        Ok(())
    }
}

/// r_h/r on the spheres: Chebyshev points between 1/[`OUTER`] and 1/[`INNER`]; and their place ξ in (−1, 1).
fn shell_u(i: usize) -> (f64, f64) {
    let xi = (std::f64::consts::PI * (i as f64 + 0.5) / SHELLS as f64).cos();
    (0.5 * (1.0 / OUTER + 1.0 / INNER) + 0.5 * (1.0 / INNER - 1.0 / OUTER) * xi, xi)
}

/// The directions of a sphere's points and their quadrature weights.
fn directions() -> Vec<([f64; 3], f64)> {
    let (c, w) = crate::analysis::sphere::gauss_legendre(N_THETA);
    let dphi = std::f64::consts::PI / N_THETA as f64;
    c.iter()
        .zip(&w)
        .flat_map(|(&c, &w)| {
            (0..2 * N_THETA).map(move |k| {
                let (sp, cp) = ((k as f64 + 0.5) * dphi).sin_cos();
                let s = (1.0 - c * c).sqrt();
                ([s * cp, s * sp, c], w * dphi)
            })
        })
        .collect()
}

/// The points of the spheres about a horizon of radius `r_h`, sphere by sphere.
pub fn shell_points(r_h: f64) -> Vec<[f64; 3]> {
    let dirs = directions();
    (0..SHELLS)
        .flat_map(|i| {
            let r = r_h / shell_u(i).0;
            dirs.iter().map(move |(n, _)| n.map(|c| r * c)).collect::<Vec<_>>()
        })
        .collect()
}

/// The real solid harmonics r^l Y_lm(x) (orthonormal on the unit sphere) up to [`L_MAX`], at l² + l ± m: polynomials in x, y, z.
fn solid_harmonics(x: [f64; 3]) -> [f64; N_LM] {
    let mut y = [0.0; N_LM];
    let r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
    // (r sin θ)^m (cos mφ, sin mφ), times the normalisation of P̄_mm
    let (mut c, mut s) = ((0.25 / std::f64::consts::PI).sqrt(), 0.0);
    for m in 0..=L_MAX {
        if m > 0 {
            let f = ((2 * m + 1) as f64 / (2 * m) as f64).sqrt();
            (c, s) = (f * (c * x[0] - s * x[1]), f * (c * x[1] + s * x[0]));
        }
        let root2 = if m == 0 { 1.0 } else { std::f64::consts::SQRT_2 };
        let (mut p0, mut p1) = (0.0, 1.0);
        for l in m..=L_MAX {
            if l > m {
                let (lf, mf) = (l as f64, m as f64);
                let a = ((4.0 * lf * lf - 1.0) / (lf * lf - mf * mf)).sqrt();
                let b = (((lf - 1.0) * (lf - 1.0) - mf * mf) / (4.0 * (lf - 1.0) * (lf - 1.0) - 1.0)).sqrt();
                let p2 = a * (x[2] * p1 - b * r2 * p0);
                (p0, p1) = (p1, p2);
            }
            y[l * l + l + m] = root2 * c * p1;
            if m > 0 {
                y[l * l + l - m] = root2 * s * p1;
            }
        }
    }
    y
}

/// The filling of the inside (see the module's description).
pub struct Filling {
    r_h: f64,
    order: usize,
    /// Chebyshev coefficients of the fit, `[lm][field][0..=DEGREE]`.
    fit: Vec<f64>,
    /// Taylor coefficients of f_lm / (r/r_h)^l in (r/r_h)² − 1, `[lm][field][0..=order]`.
    taylor: Vec<f64>,
}

impl Filling {
    /// From the fields at the points of [`shell_points`] (`at(i)`: ln α, β^i, ln χ, K, Ã_ij at point i).
    pub fn new(r_h: f64, order: usize, at: impl Fn(usize) -> [f64; N_FIELDS]) -> Self {
        let dirs: Vec<([f64; N_LM], f64)> = directions().iter().map(|(n, w)| (solid_harmonics(*n), *w)).collect();
        let mut fit = vec![0.0; N_LM * N_FIELDS * (DEGREE + 1)];
        for i in 0..SHELLS {
            let mut c = vec![[0.0; N_FIELDS]; N_LM];
            for (j, (y, w)) in dirs.iter().enumerate() {
                let f = at(i * PER_SHELL + j);
                for (c, y) in c.iter_mut().zip(y) {
                    for (c, f) in c.iter_mut().zip(f) {
                        *c += w * y * f;
                    }
                }
            }
            // least squares on Chebyshev points: the discrete Chebyshev transform, cut off
            for k in 0..=DEGREE {
                let t = (k as f64 * std::f64::consts::PI * (i as f64 + 0.5) / SHELLS as f64).cos() * if k == 0 { 1.0 } else { 2.0 } / SHELLS as f64;
                for (lm, c) in c.iter().enumerate() {
                    for (q, c) in c.iter().enumerate() {
                        fit[(lm * N_FIELDS + q) * (DEGREE + 1) + k] += t * c;
                    }
                }
            }
        }
        let n = order + 1;
        let times = |a: &[f64], b: &[f64]| -> Vec<f64> { (0..n).map(|k| (0..=k).map(|j| a[j] * b[k - j]).sum()).collect() };
        // (1 + t)^p as a series in t = (r/r_h)² − 1
        let power = |p: f64| -> Vec<f64> { (0..n).scan(1.0, |c, k| { let v = *c; *c *= (p - k as f64) / (k + 1) as f64; Some(v) }).collect() };
        // ξ of u = (1 + t)^(−1/2), then T_k(ξ)
        let mut xi: Vec<f64> = power(-0.5).iter().map(|c| 2.0 * c / (1.0 / INNER - 1.0 / OUTER)).collect();
        xi[0] = Self::xi(1.0);
        let mut one = vec![0.0; n];
        one[0] = 1.0;
        let mut cheb = vec![one, xi.clone()];
        for k in 2..=DEGREE {
            let next = times(&xi, &cheb[k - 1]).iter().zip(&cheb[k - 2]).map(|(a, b)| 2.0 * a - b).collect();
            cheb.push(next);
        }
        let mut taylor = vec![0.0; N_LM * N_FIELDS * n];
        for l in 0..=L_MAX {
            let of_l: Vec<Vec<f64>> = cheb.iter().map(|t| times(t, &power(-0.5 * l as f64))).collect();
            for lm in l * l..(l + 1) * (l + 1) {
                for q in 0..N_FIELDS {
                    let o = lm * N_FIELDS + q;
                    for (k, t) in of_l.iter().enumerate() {
                        for j in 0..n {
                            taylor[o * n + j] += fit[o * (DEGREE + 1) + k] * t[j];
                        }
                    }
                }
            }
        }
        Self { r_h, order, fit, taylor }
    }

    fn xi(u: f64) -> f64 {
        (2.0 * u - 1.0 / INNER - 1.0 / OUTER) / (1.0 / INNER - 1.0 / OUTER)
    }

    /// The filled fields at `x` inside the horizon.
    pub fn at(&self, x: [f64; 3]) -> [f64; N_FIELDS] {
        let x = x.map(|c| c / self.r_h);
        let t = x[0] * x[0] + x[1] * x[1] + x[2] * x[2] - 1.0;
        let (y, n) = (solid_harmonics(x), self.order + 1);
        let mut f = [0.0; N_FIELDS];
        for (y, c) in y.iter().zip(self.taylor.chunks_exact(N_FIELDS * n)) {
            for (f, c) in f.iter_mut().zip(c.chunks_exact(n)) {
                *f += y * c.iter().rev().fold(0.0, |s, c| s * t + c);
            }
        }
        f
    }

    /// The fit at `x` between the innermost and the outermost sphere (to compare with the data there).
    pub fn fitted(&self, x: [f64; 3]) -> [f64; N_FIELDS] {
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        let xi = Self::xi(self.r_h / r);
        let mut t = [1.0, xi, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        const { assert!(DEGREE == 8) };
        for k in 2..=DEGREE {
            t[k] = 2.0 * xi * t[k - 1] - t[k - 2];
        }
        let mut f = [0.0; N_FIELDS];
        for (y, c) in solid_harmonics(x.map(|c| c / r)).iter().zip(self.fit.chunks_exact(N_FIELDS * (DEGREE + 1))) {
            for (f, c) in f.iter_mut().zip(c.chunks_exact(DEGREE + 1)) {
                *f += y * c.iter().zip(&t).map(|(c, t)| c * t).sum::<f64>();
            }
        }
        f
    }

    /// The values must be ones a grid can hold: α and χ between 10⁻⁶ and 2, the shift below 10, Ã below 100.
    fn check(&self) -> Result<(), String> {
        let dirs = directions();
        for i in 0..=20 {
            for (n, _) in dirs.iter().step_by(7) {
                let f = self.at(n.map(|c| c * self.r_h * i as f64 / 20.0));
                let logs = [f[0], f[4]].iter().all(|v| (1e-6f64.ln()..=2f64.ln()).contains(v));
                if !(logs && f[1..4].iter().all(|b| b.abs() < 10.0) && f[5..].iter().all(|a| a.abs() < 100.0)) {
                    return Err(format!(
                        "the filling at {:.2} of the horizon's radius is out of range (lapse {:.2e}, chi {:.2e}): the data near the horizon are not smooth enough for filling_order = {}; use a lower one, or data of a higher resolution",
                        i as f64 / 20.0, f[0].exp(), f[4].exp(), self.order
                    ));
                }
            }
        }
        Ok(())
    }
}

/// ln α, β^i, ln χ, K, Ã_ij of ADM data on a conformally flat slice.
fn fields_of(a: &Adm) -> [f64; N_FIELDS] {
    let z = crate::spacetime::z4c::from_adm(&a.0, &a.1);
    let mut f = [a.2.ln(), a.3[0], a.3[1], a.3[2], z.chi.ln(), z.k_hat, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
    f[6..].copy_from_slice(&z.a_t);
    f
}

/// The ADM data of filled fields: γ_ij = δ_ij/χ.
fn adm_of(f: &[f64; N_FIELDS]) -> Adm {
    let chi = f[4].exp();
    let flat = [1.0, 0.0, 0.0, 1.0, 0.0, 1.0];
    (flat.map(|d| d / chi), std::array::from_fn(|c| (f[6 + c] + flat[c] * f[5] / 3.0) / chi), f[0].exp(), [f[1], f[2], f[3]])
}

/// Whether `a` is within `d` of `b` (not a number: no).
fn within(a: f64, b: f64, d: f64) -> bool {
    (a - b).abs() <= d
}

/// A values file as it is on disk.
#[derive(Clone, Debug, PartialEq)]
pub struct RawHole {
    /// The km per unit of the points file, echoed.
    pub km_per_unit: f64,
    /// Smallest and largest radius of the excision surface, where the compactified domain begins, irreducible and
    /// Christodoulou mass, dimensionless spin, Ω, ADM and Komar mass, smallest and largest lapse on the excision surface,
    /// collocation points in r, θ, φ, the number of points inside, FUKA's version.
    pub scalars: [f64; N_SCALARS],
    pub info_file: String,
    /// x, y, z [km], the flag (1 outside, 0 inside), α, β^i, γ_ij, K_ij.
    pub arrays: Vec<Vec<f64>>,
}

/// Whether `path` starts as a values file of a single hole.
pub fn is_hole_values(path: &Path) -> bool {
    let mut m = [0u8; 8];
    std::fs::File::open(path).and_then(|mut f| f.read_exact(&mut m)).is_ok() && m.starts_with(b"NRFHOL")
}

impl RawHole {
    /// Write in `fuka-export`'s format.
    pub fn write(&self, path: &Path) -> Result<(), String> {
        let mut b = Vec::new();
        b.extend_from_slice(MAGIC);
        b.extend_from_slice(&(self.arrays[0].len() as u64).to_le_bytes());
        b.extend_from_slice(&self.km_per_unit.to_le_bytes());
        b.extend_from_slice(&(N_SCALARS as u64).to_le_bytes());
        for v in &self.scalars {
            b.extend_from_slice(&v.to_le_bytes());
        }
        b.extend_from_slice(&(self.info_file.len() as u64).to_le_bytes());
        b.extend_from_slice(self.info_file.as_bytes());
        for v in self.arrays.iter().flatten() {
            b.extend_from_slice(&v.to_le_bytes());
        }
        std::fs::write(path, b).map_err(|e| format!("{}: {e}", path.display()))
    }

    /// Read a values file.
    pub fn read(path: &Path) -> Result<Self, String> {
        let name = path.display();
        let file = std::fs::File::open(path).map_err(|e| format!("{name}: {e} (make it with roemer fuka-points and fuka-export: see the guide)"))?;
        let size = file.metadata().map_err(|e| format!("{name}: {e}"))?.len();
        let mut f = std::io::BufReader::new(file);
        let bad = |_| format!("{name}: truncated or not a values file of fuka-export for a single hole");
        let mut word = [0u8; 8];
        f.read_exact(&mut word).map_err(bad)?;
        match &word {
            m if m == MAGIC => {}
            m if m.starts_with(b"NRFVAL") => return Err(format!("{name}: values of a binary of neutron stars: use kind = \"fuka\"")),
            m if m.starts_with(b"NRFHOL") => return Err(format!("{name}: format {}, this version reads {}", String::from_utf8_lossy(m), String::from_utf8_lossy(MAGIC))),
            _ => return Err(format!("{name}: not a values file of fuka-export for a single hole")),
        }
        let mut next = || f.read_exact(&mut word).map(|_| word).map_err(bad);
        let n = u64::from_le_bytes(next()?);
        let km_per_unit = f64::from_le_bytes(next()?);
        let n_scalars = u64::from_le_bytes(next()?);
        if n_scalars != N_SCALARS as u64 {
            return Err(format!("{name}: {n_scalars} scalars in the header, not {N_SCALARS}"));
        }
        let mut scalars = [0.0; N_SCALARS];
        for v in scalars.iter_mut() {
            *v = f64::from_le_bytes(next()?);
        }
        let len = u64::from_le_bytes(next()?);
        // (the sizes in the header against the file's before anything of that size is allocated)
        let head = 8 * (5 + N_SCALARS as u64);
        let expected = n.checked_mul(8 * N_ARRAYS as u64).and_then(|b| b.checked_add(len)).and_then(|b| b.checked_add(head));
        if expected != Some(size) {
            return Err(format!("{name}: truncated or damaged ({size} bytes; its header, with {n} points, asks for {})", expected.map_or("more than a file can hold".into(), |e| e.to_string())));
        }
        let mut text = vec![0; len as usize];
        f.read_exact(&mut text).map_err(bad)?;
        let mut arrays = Vec::with_capacity(N_ARRAYS);
        let mut buffer = vec![0u8; 1 << 16];
        for _ in 0..N_ARRAYS {
            let mut a = Vec::with_capacity(n as usize);
            while a.len() < n as usize {
                let k = (8 * (n as usize - a.len())).min(buffer.len());
                f.read_exact(&mut buffer[..k]).map_err(bad)?;
                a.extend(buffer[..k].chunks_exact(8).map(|b| f64::from_le_bytes(b.try_into().unwrap())));
            }
            arrays.push(a);
        }
        Ok(Self { km_per_unit, scalars, info_file: String::from_utf8_lossy(&text).into(), arrays })
    }

    fn point(&self, p: usize) -> [f64; 3] {
        std::array::from_fn(|c| self.arrays[c][p] / self.km_per_unit)
    }

    fn adm(&self, p: usize) -> Adm {
        let a = &self.arrays;
        (std::array::from_fn(|c| a[8 + c][p]), std::array::from_fn(|c| a[14 + c][p]), a[4][p], std::array::from_fn(|c| a[5 + c][p]))
    }

    /// A data set with a known answer, for tests without FUKA: what `fuka-export` would write at the points of the file
    /// `points` for [`trumpet`] (mass 1), cut at its horizon [`TRUMPET_HORIZON`].
    pub fn synthetic(points: &Path, spin: f64) -> Result<Self, String> {
        let (km, n, xyz) = crate::initial_data::lorene::read_points(points)?;
        let mut arrays: Vec<Vec<f64>> = (0..N_ARRAYS).map(|_| Vec::with_capacity(n)).collect();
        let mut inside = 0;
        for x in xyz.chunks_exact(3) {
            let at = [x[0] / km, x[1] / km, x[2] / km];
            let out = at.iter().map(|c| c * c).sum::<f64>().sqrt() >= TRUMPET_HORIZON;
            let row: Vec<f64> = if out {
                let (g, k, alpha, beta) = trumpet(at, spin);
                [1.0, alpha].into_iter().chain(beta).chain(g).chain(k).collect()
            } else {
                inside += 1;
                std::iter::once(0.0).chain([f64::NAN; 16]).collect()
            };
            for (a, v) in arrays.iter_mut().zip(x.iter().copied().chain(row)) {
                a.push(v);
            }
        }
        let lapse = trumpet([TRUMPET_HORIZON, 0.0, 0.0], 0.0).2;
        let r = TRUMPET_HORIZON;
        let scalars = [r, r, 4.0 * r, 1.0, 1.0, spin, 0.0, 1.0, 1.0, lapse, lapse, 13.0, 13.0, 12.0, inside as f64, 30000.0];
        Ok(Self { km_per_unit: km, scalars, info_file: "synthetic-hole.info".into(), arrays })
    }
}

/// The isotropic radius of the horizon R = 2 of [`trumpet`].
pub const TRUMPET_HORIZON: f64 = 0.7793271080557972;

/// The maximal trumpet slice of the Schwarzschild hole of mass 1 in isotropic coordinates (Baumgarte & Naculich 2007,
/// arXiv:gr-qc/0701037): conformally flat, K = 0, unchanged in time with its own lapse and shift, known on both sides of the
/// horizon, where its lapse is 0.325. With `spin` the Bowen–York curvature of that angular momentum about z is added, ψ left as it is:
/// the Hamiltonian constraint then does not hold, but the filling of a spinning hole's tensor can be judged.
pub fn trumpet(x: [f64; 3], spin: f64) -> Adm {
    let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
    let q = std::f64::consts::SQRT_2;
    let radius = |a: f64| {
        0.25 * (2.0 * a + 1.0 + (4.0 * a * a + 4.0 * a + 3.0).sqrt())
            * ((4.0 + 3.0 * q) * (2.0 * a - 3.0) / (8.0 * a + 6.0 + 3.0 * (8.0 * a * a + 8.0 * a + 6.0).sqrt())).powf(1.0 / q)
    };
    let (mut lo, mut hi) = (1.5, r + 3.0);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if radius(mid) > r { hi = mid } else { lo = mid }
    }
    let areal = 0.5 * (lo + hi);
    let c = 0.75 * 3f64.sqrt();
    let psi2 = areal / r;
    let n = x.map(|c| c / r);
    let alpha = (1.0 - 2.0 / areal + c * c / areal.powi(4)).max(0.0).sqrt();
    let flat = [1.0, 0.0, 0.0, 1.0, 0.0, 1.0];
    let pairs = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];
    let turn = [-n[1], n[0], 0.0];
    let k = std::array::from_fn(|q| {
        let (i, j) = pairs[q];
        c / areal.powi(3) * psi2 * psi2 * (flat[q] - 3.0 * n[i] * n[j]) + 3.0 * spin / (psi2 * r.powi(3)) * (n[i] * turn[j] + n[j] * turn[i])
    });
    (flat.map(|d| d * psi2 * psi2), k, alpha, x.map(|x| c * x / areal.powi(3)))
}

/// The hole read, checked and with its inside filled.
pub struct HoleData {
    raw: RawHole,
    index: HashMap<[i64; 3], u32>,
    pub filling: Filling,
    /// The largest differences of the fit from the data at grid points between the innermost and the outermost sphere: of ln α, β^i, ln χ, K and Ã_ij.
    pub misfit: [f64; 5],
}

impl HoleData {
    /// Read the values file of `spec` and check it against the run file's keys.
    pub fn load(spec: &HoleSpec) -> Result<Self, String> {
        Self::new(RawHole::read(Path::new(&spec.file))?, spec).map_err(|e| if e.starts_with(&spec.file) { e } else { format!("{}: {e}", spec.file) })
    }

    /// From a values file's content.
    pub fn new(raw: RawHole, spec: &HoleSpec) -> Result<Self, String> {
        let s = &raw.scalars;
        let again = "write the points again with roemer fuka-points and evaluate them with fuka-export";
        if !((30000.0..40000.0).contains(&s[15])) {
            return Err(format!("written by FUKA {}: single holes are read from FUKA 3", version_text(s[15])));
        }
        if !within(raw.km_per_unit / km_per_unit(), 1.0, 1e-12) {
            return Err(format!("the points were written with {} km per unit, not the {} of this version: {again}", raw.km_per_unit, km_per_unit()));
        }
        let r_h = s[0];
        if !(r_h > 0.0 && within(s[1], r_h, 1e-9 * r_h)) {
            return Err(format!("the excision surface is not a sphere (radii {} to {}): only a hole at rest with a spherical one is read", s[0], s[1]));
        }
        if !within(spec.horizon_radius, r_h, MATCH * r_h) {
            return Err(format!("the horizon's radius is {r_h}, not the horizon_radius = {} of the run file: correct it and {again}", spec.horizon_radius));
        }
        for (what, key, value, scale) in [("Christodoulou mass", spec.mass, s[4], s[4].abs()), ("dimensionless spin", spec.spin, s[5], 1.0)] {
            if let Some(k) = key
                && !within(value, k, MATCH * scale)
            {
                return Err(format!("the hole's {what} is {value}, not the {k} of the run file"));
            }
        }
        let n = raw.arrays[0].len();
        let shells = shell_points(spec.horizon_radius);
        let first = n.saturating_sub(shells.len());
        if n < shells.len() || shells.iter().enumerate().any(|(i, x)| (0..3).any(|c| !within(raw.point(first + i)[c], x[c], 1e-9 * r_h))) {
            return Err(format!("the points on the spheres about the horizon are missing or are those of another horizon_radius: {again}"));
        }
        let mut index = HashMap::with_capacity(first);
        let mut inside = 0;
        for p in 0..n {
            let x = raw.point(p);
            let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
            match raw.arrays[3][p] {
                1.0 if r > r_h * (1.0 - 1e-6) => {
                    let (g, k, a, b) = raw.adm(p);
                    if !(g.iter().chain(&k).chain(&b).all(|v| v.is_finite()) && a.is_finite() && a > 0.0 && g[0] > 0.0) {
                        return Err(format!("no usable values at {x:?}, outside the horizon (lapse {a}, g_xx {})", g[0]));
                    }
                    if [g[1], g[2], g[4], g[3] - g[0], g[5] - g[0]].iter().any(|d| d.abs() > 1e-8 * g[0]) {
                        return Err(format!("the metric at {x:?} is not conformally flat"));
                    }
                }
                0.0 if r < r_h * (1.0 + 1e-6) && p < first => inside += 1,
                0.0 | 1.0 => return Err(format!("the point {x:?} is flagged on the wrong side of a horizon of radius {r_h} about the origin: the hole is at another place")),
                flag => return Err(format!("the point {x:?} has the flag {flag}, not 0 or 1")),
            }
            if p < first && index.insert(key(x), p as u32).is_some() {
                return Err(format!("the point {x:?} appears twice"));
            }
        }
        if inside as f64 != s[14] {
            return Err(format!("{inside} points are flagged as inside, the header says {}", s[14]));
        }
        // (about the run file's radius, on whose multiples the spheres lie)
        let filling = Filling::new(spec.horizon_radius, spec.filling_order, |i| fields_of(&raw.adm(first + i)));
        filling.check()?;
        // the fit against the data at grid points it has not seen
        let near: Vec<usize> = (0..first)
            .filter(|&p| {
                let x = raw.point(p);
                let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
                raw.arrays[3][p] == 1.0 && r > INNER * spec.horizon_radius && r < 1.5 * r_h
            })
            .collect();
        let step = near.len().div_ceil(4000).max(1);
        let group = |q: usize| [0, 1, 1, 1, 2, 3, 4, 4, 4, 4, 4, 4][q];
        let mut misfit = [0.0f64; 5];
        for &p in near.iter().step_by(step) {
            let (a, b) = (filling.fitted(raw.point(p)), fields_of(&raw.adm(p)));
            for q in 0..N_FIELDS {
                misfit[group(q)] = misfit[group(q)].max((a[q] - b[q]).abs());
            }
        }
        let data = Self { raw, index, filling, misfit };
        if misfit.iter().any(|m| *m > MISFIT) {
            return Err(format!("the fit for the filling misses the data just outside the horizon ({}); at most {MISFIT:e} is allowed: the data there are not smooth", data.misfit_text()));
        }
        Ok(data)
    }

    fn misfit_text(&self) -> String {
        let m = &self.misfit;
        format!("ln alpha {:.1e}, beta {:.1e}, ln chi {:.1e}, K {:.1e}, A~ {:.1e}", m[0], m[1], m[2], m[3], m[4])
    }

    /// The horizon's radius.
    pub fn horizon_radius(&self) -> f64 {
        self.raw.scalars[0]
    }

    /// The ADM data at grid point `x`: the file's outside the horizon, the filling inside; `None`: a point that was not evaluated.
    pub fn sample(&self, x: [f64; 3]) -> Option<Adm> {
        let p = *self.index.get(&key(x))? as usize;
        Some(if self.raw.arrays[3][p] == 1.0 { self.raw.adm(p) } else { adm_of(&self.filling.at(x)) })
    }

    /// The hole's Christodoulou mass.
    pub fn mass(&self) -> f64 {
        self.raw.scalars[4]
    }

    /// One line on the data.
    pub fn describe(&self) -> String {
        let s = &self.raw.scalars;
        format!(
            "FUKA black hole from '{}' (FUKA {}, {} x {} x {} points): Christodoulou mass {:.6}, spin {:.6}, M_ADM = {:.6}, M_Komar = {:.6}, horizon radius {:.6}, lapse there {:.4} to {:.4}; {} points, {} of them inside, filled with order {} (the fit differs from the data just outside by at most: {})",
            self.raw.info_file, version_text(s[15]), s[11], s[12], s[13], s[4], s[5], s[7], s[8], s[0], s[9], s[10],
            self.index.len(), s[14], self.filling.order, self.misfit_text()
        )
    }
}

impl crate::run::registry::InitialData for HoleSpec {
    fn describe(&self) -> String {
        let gauge = if self.gauge_from_data { "lapse and shift from the data" } else { "standard initial gauge ([gauge] initial, zero shift)" };
        match HoleData::load(self) {
            Ok(d) => format!("{}; {gauge}", d.describe()),
            Err(e) => format!("a black hole from FUKA ({e})"),
        }
    }
    fn positions(&self) -> Vec<[f64; 3]> {
        vec![[0.0; 3]]
    }
    fn fill_tree(&self, r: &mut RefinedTree, cx: &FillCx) -> crate::Result<()> {
        self.check_grid(cx.rf, r)?;
        let data = HoleData::load(self)?;
        for b in r.levels.iter_mut().flatten() {
            let (n, o) = (b.grid.n(), b.origin);
            let global = |x: [f64; 3]| [x[0] + o[0], x[1] + o[1], x[2] + o[2]];
            let missing = (0..n * n * n).into_par_iter().filter(|p| !data.index.contains_key(&key(global(b.grid.point(p / (n * n), (p / n) % n, p % n))))).count();
            if missing > 0 {
                return Err(format!("{}: the values are of another grid ({missing} points of a box missing): run roemer fuka-points and fuka-export again", self.file).into());
            }
            b.grid.fill_from_adm(|x| {
                let (g, k, alpha, beta) = data.sample(global(x)).expect("checked above");
                match (self.gauge_from_data, cx.lapse) {
                    (true, _) => (g, k, alpha, beta),
                    (false, InitialLapse::One) => (g, k, 1.0, [0.0; 3]),
                    // ψ⁻² = (det γ)^(−1/6)
                    (false, InitialLapse::PreCollapsed) => (g, k, crate::spacetime::z4c::det(&g).powf(-1.0 / 6.0), [0.0; 3]),
                }
            });
        }
        Ok(())
    }
    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }
}

#[cfg(test)]
mod tests;
