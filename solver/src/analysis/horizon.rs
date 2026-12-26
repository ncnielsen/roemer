//! Apparent-horizon finder.
//!
//! An apparent horizon is a closed surface of vanishing outgoing null expansion,
//! Θ = (γ^ij − s^i s^j)(D_i s_j − K_ij) = 0, with s the outward unit normal. For a surface
//! F = |x − c| − h(θ, φ) = 0, star-shaped about a centre c,
//! Θ = (γ^ij − s^i s^j)(∂_i∂_j F − Γ^k_ij ∂_k F)/|∂F| − (γ^ij − s^i s^j) K_ij,
//! s_i = ∂_i F/|∂F|, |∂F|² = γ^ij ∂_i F ∂_j F (the derivative of |∂F| drops out under the
//! projector). h is a sum of real spherical harmonics up to degree `l_max`; the finder flows
//! h ← h − ε Θ, damping each harmonic by 1/(1 + l(l+1)/l_damp), until the projection of Θ
//! on the harmonics up to l_max (RMS over the sphere) is below `tol`: a
//! simplified fast flow (Gundlach, PRD 57, 863, 1998). Started outside the horizon, the flow
//! moves inward to the outermost surface with Θ = 0.
//!
//! γ_ij, ∂_kγ_ij and K_ij come from the grid by 4th-order Lagrange interpolation of their
//! grid values (derivatives by 4th-order differences); ∂F and ∂∂F of the analytic surface by
//! central differences. Results: the area A, the irreducible mass √(A/16π), and the mean
//! coordinate radius.

use crate::analysis::sphere::{axis_stencil, gauss_legendre, ylm};
use crate::spacetime::z4c_grid::Z4cGrid;
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};

/// A horizon found by [`find_horizon`].
#[derive(Clone, Debug)]
pub struct Horizon {
    pub centre: [f64; 3],
    pub l_max: usize,
    /// Real harmonic coefficients of h, ordered by (l, m), m = −l..l.
    pub coefficients: Vec<f64>,
    pub area: f64,
    pub irreducible_mass: f64,
    pub mean_radius: f64,
    /// Largest |Θ| on the surface at the end: the part the surface cannot represent (grid-
    /// scale truncation error of the interpolated fields), a measure of the finder's accuracy.
    pub max_expansion: f64,
    pub iterations: usize,
}

/// Fewer cells than this from the centre to a horizon's mean radius ([`Horizon::cells`]) are too few. On known horizons (Schwarzschild in
/// isotropic coordinates, Kerr with a = 0, 0.6 and 0.9 in Kerr–Schild coordinates) the irreducible mass was wrong by at most 9 × 10⁻² with
/// 2.7 cells, 4 × 10⁻² with 4, 8 × 10⁻³ with 5.3 (1.3 × 10⁻³ without a = 0.9), 5 × 10⁻⁴ with 8 and 3 × 10⁻⁴ with 10.7.
pub const MIN_CELLS: f64 = 5.0;

/// A surface whose largest expansion times its areal radius ([`Horizon::scaled_expansion`]) is above this is not a resolved horizon. On the
/// horizons of [`MIN_CELLS`] it was at most 0.07 with 5.3 cells to the radius (0.02 without a = 0.9) and 0.008 with 8; with 2.7 cells
/// it was 0.05 to 0.8. A correct common horizon that is deeply waisted, as just after it forms, can be above it too: its `l_max` does not
/// represent it.
pub const LARGE_EXPANSION: f64 = 0.1;

impl Horizon {
    /// The mean radius in cells of a grid of `spacing`: below [`MIN_CELLS`] the mass can be wrong by some per cent.
    pub fn cells(&self, spacing: f64) -> f64 {
        self.mean_radius / spacing
    }

    /// The largest expansion left on the surface times its areal radius 2 M_irr: a number without units. The search ends when the part of
    /// the expansion that the surface's harmonics can represent vanishes; this is what is left of the rest.
    pub fn scaled_expansion(&self) -> f64 {
        self.max_expansion * 2.0 * self.irreducible_mass
    }

    /// Whether the surface keeps a large expansion (above [`LARGE_EXPANSION`]): do not rely on it.
    pub fn keeps_expansion(&self) -> bool {
        !(self.scaled_expansion() <= LARGE_EXPANSION)
    }

    /// The coordinate centroid of the region the surface encloses (in the coordinates of `centre`): for the
    /// star-shaped region r < r(θ, φ), c = centre + ∫ (r⁴/4) n dΩ / ∫ (r³/3) dΩ (exact for any such region; 32 × 64
    /// Gauss–Legendre nodes). Where the black hole moves on the grid, the next search and the fluid's excision
    /// follow it (`runner::refined_fluid`).
    pub fn centroid(&self) -> [f64; 3] {
        let n_theta = 32;
        let (mu, w) = gauss_legendre(n_theta);
        let n_phi = 2 * n_theta;
        let dphi = 2.0 * std::f64::consts::PI / n_phi as f64;
        let (mut num, mut den) = ([0.0f64; 3], 0.0f64);
        for (k, &ct) in mu.iter().enumerate() {
            let th = ct.acos();
            let st = th.sin();
            for j in 0..n_phi {
                let ph = j as f64 * dphi;
                let r = shape(&self.coefficients, self.l_max, th, ph);
                let n = [st * ph.cos(), st * ph.sin(), ct];
                let wq = w[k] * dphi;
                for a in 0..3 {
                    num[a] += wq * r.powi(4) / 4.0 * n[a];
                }
                den += wq * r.powi(3) / 3.0;
            }
        }
        std::array::from_fn(|a| self.centre[a] + num[a] / den)
    }
}

/// Settings of the finder.
#[derive(Clone, Copy, Debug)]
pub struct HorizonSettings {
    pub l_max: usize,
    /// Gauss–Legendre nodes in θ (2× in φ); must exceed l_max.
    pub n_theta: usize,
    pub tol: f64,
    pub max_iter: usize,
    /// Flow step ε (in units of the current mean radius squared).
    pub step: f64,
    pub l_damp: f64,
}

impl Default for HorizonSettings {
    fn default() -> Self {
        Self { l_max: 6, n_theta: 14, tol: 1e-6, max_iter: 2000, step: 0.5, l_damp: 6.0 }
    }
}

/// Real spherical harmonics: Y_l0, √2 Re Y_lm (m > 0), √2 Im Y_l|m| (m < 0).
fn real_ylm(l: usize, m: i64, theta: f64, phi: f64) -> f64 {
    let y = ylm(l, m.unsigned_abs() as i64, theta, phi);
    match m.cmp(&0) {
        std::cmp::Ordering::Equal => y[0],
        std::cmp::Ordering::Greater => std::f64::consts::SQRT_2 * y[0],
        std::cmp::Ordering::Less => std::f64::consts::SQRT_2 * y[1],
    }
}

/// The normalisation N_l^m = √((2l+1)/(4π) · (l−m)!/(l+m)!) of `sphere::ylm`, computed as it does there.
fn ylm_norm(l: usize, am: usize) -> f64 {
    let mut ratio = 1.0;
    for k in (l - am + 1)..=(l + am) {
        ratio /= k as f64;
    }
    ((2 * l + 1) as f64 / (4.0 * std::f64::consts::PI) * ratio).sqrt()
}

/// [`ylm_norm`] for l ≤ `NORM_TABLE_L` (at l (l + 1)/2 + m), computed once: the surface is evaluated millions of
/// times per search, and these divisions were a good part of it.
const NORM_TABLE_L: usize = 32;
fn ylm_norm_table() -> &'static [f64] {
    static TABLE: std::sync::OnceLock<Vec<f64>> = std::sync::OnceLock::new();
    TABLE.get_or_init(|| (0..=NORM_TABLE_L).flat_map(|l| (0..=l).map(move |am| ylm_norm(l, am))).collect())
}

/// All real harmonics [`real_ylm`] with l ≤ `l_max` at one point, in (l, m) order, m = −l..l. Computationally
/// equivalent (identical to the last bit) to the values of [`real_ylm`] (the same normalisation, the same Legendre
/// recurrence and the same products, see `sphere::ylm`), but each recurrence is run once per m instead of once per
/// (l, m).
fn real_ylm_all(l_max: usize, theta: f64, phi: f64) -> Vec<f64> {
    let norms = (l_max <= NORM_TABLE_L).then(ylm_norm_table);
    let x = theta.cos();
    let s = (1.0 - x * x).max(0.0).sqrt();
    let mut out = vec![0.0; (l_max + 1) * (l_max + 1)];
    let mut pmm = 1.0;
    let mut fact = 1.0;
    for am in 0..=l_max {
        if am > 0 {
            // P_m^m = (−1)^m (2m−1)!! (1−x²)^{m/2}, one more factor per m
            pmm *= -fact * s;
            fact += 2.0;
        }
        let (sn, cs) = (am as f64 * phi).sin_cos();
        let (mut p0, mut p1) = (pmm, x * (2 * am + 1) as f64 * pmm);
        for l in am..=l_max {
            let plm = match l - am {
                0 => pmm,
                1 => p1,
                _ => {
                    let pll = (x * (2 * l - 1) as f64 * p1 - (l + am - 1) as f64 * p0) / (l - am) as f64;
                    p0 = p1;
                    p1 = pll;
                    pll
                }
            };
            let norm = norms.map_or_else(|| ylm_norm(l, am), |t| t[l * (l + 1) / 2 + am]);
            let p = norm * plm;
            // (l, m) sits at l² + l + m
            if am == 0 {
                out[l * l + l] = p * cs;
            } else {
                out[l * l + l + am] = std::f64::consts::SQRT_2 * (p * cs);
                out[l * l + l - am] = std::f64::consts::SQRT_2 * (p * sn);
            }
        }
    }
    out
}

/// Σ coef_i Y_i with the harmonics `y` of [`real_ylm_all`] (summed in (l, m) order).
fn shape_from(coef: &[f64], y: &[f64]) -> f64 {
    let mut v = 0.0;
    for (c, yi) in coef.iter().zip(y) {
        v += c * yi;
    }
    v
}

fn shape(coef: &[f64], l_max: usize, theta: f64, phi: f64) -> f64 {
    shape_from(coef, &real_ylm_all(l_max, theta, phi))
}

/// γ_ij, K_ij and ∂_kγ_ij at one grid point, as [`Z4cGrid::adm_with_derivatives`] returns them.
type AdmPoint = ([f64; 6], [f64; 6], [[f64; 6]; 3]);

/// The grid values the horizon finder and diagnostics interpolate (γ_ij, K_ij, ∂_kγ_ij and, for the AKV, the
/// 3-Ricci tensor R_ij), each computed once per grid point and kept for one search or diagnostic.
/// A search evaluates the expansion at the same few thousand grid points near the surface hundreds of times;
/// computing them again each time was most of the finder's cost. The cached values are those the grid gives,
/// and they are interpolated in the same order as before, so every result is computationally equivalent.
///
/// Use: [`prepare`](Self::prepare) the points about to be interpolated (computes the missing grid values in
/// parallel), then interpolate with [`fields_at`](Self::fields_at) / [`fields_with_ricci_at`](Self::fields_with_ricci_at)
/// (read only, so from several threads). A point that was not prepared is computed on the spot (same values).
struct GridSampler<'a> {
    g: &'a Z4cGrid,
    adm: HashMap<usize, AdmPoint>,
    ricci: HashMap<usize, [f64; 6]>,
    /// Interpolation stencils (by their first point) whose 4³ points are in `adm`, resp. also in `ricci`.
    done: HashSet<usize>,
    done_ricci: HashSet<usize>,
}

impl<'a> GridSampler<'a> {
    fn new(g: &'a Z4cGrid) -> Self {
        Self { g, adm: HashMap::new(), ricci: HashMap::new(), done: HashSet::new(), done_ricci: HashSet::new() }
    }

    fn index(&self, ix: usize, iy: usize, iz: usize) -> usize {
        (ix * self.g.n() + iy) * self.g.n() + iz
    }

    /// The first point and weights of the 4×4×4 Lagrange stencil at `p`; None if it (with the two extra points
    /// on each side the derivative stencils need) leaves the grid.
    fn stencil(&self, p: [f64; 3]) -> Option<([usize; 3], [[f64; 4]; 3])> {
        let (n, h) = (self.g.n(), self.g.h());
        let (bx, wx) = axis_stencil(p[0], n, h)?;
        let (by, wy) = axis_stencil(p[1], n, h)?;
        let (bz, wz) = axis_stencil(p[2], n, h)?;
        if bx < 2 || by < 2 || bz < 2 || bx + 6 > n || by + 6 > n || bz + 6 > n {
            return None;
        }
        Some(([bx, by, bz], [wx, wy, wz]))
    }

    /// Compute (in parallel) the grid values the interpolation at `points` needs and that are not kept yet;
    /// with `ricci` also the 3-Ricci tensor there.
    fn prepare(&mut self, points: &[[f64; 3]], ricci: bool) {
        let mut bases: Vec<[usize; 3]> = points.iter().filter_map(|&p| self.stencil(p)).map(|(b, _)| b).collect();
        bases.sort_unstable();
        bases.dedup();
        let mut todo = Vec::new();
        for b in bases {
            let key = self.index(b[0], b[1], b[2]);
            let done = if ricci { &mut self.done_ricci } else { &mut self.done };
            if !done.insert(key) {
                continue;
            }
            for a in 0..4 {
                for bb in 0..4 {
                    for c in 0..4 {
                        let q = [b[0] + a, b[1] + bb, b[2] + c];
                        let k = self.index(q[0], q[1], q[2]);
                        if !(if ricci { self.ricci.contains_key(&k) } else { self.adm.contains_key(&k) }) {
                            todo.push((k, q));
                        }
                    }
                }
            }
        }
        todo.sort_unstable_by_key(|t| t.0);
        todo.dedup_by_key(|t| t.0);
        let g = self.g;
        if ricci {
            let vals: Vec<(usize, AdmPoint, [f64; 6])> = todo
                .par_iter()
                .map(|&(k, [x, y, z])| {
                    let adm = g.adm_with_derivatives(x, y, z);
                    (k, adm, ricci3(&adm.0, &adm.2, &g.adm_second_derivatives(x, y, z)))
                })
                .collect();
            for (k, adm, r) in vals {
                self.adm.insert(k, adm);
                self.ricci.insert(k, r);
            }
        } else {
            let vals: Vec<(usize, AdmPoint)> = todo.par_iter().map(|&(k, [x, y, z])| (k, g.adm_with_derivatives(x, y, z))).collect();
            self.adm.extend(vals);
        }
    }

    fn adm_point(&self, x: usize, y: usize, z: usize) -> AdmPoint {
        self.adm.get(&self.index(x, y, z)).copied().unwrap_or_else(|| self.g.adm_with_derivatives(x, y, z))
    }

    /// γ_ij, K_ij, ∂_kγ_ij interpolated to `p` (4th-order Lagrange interpolation of the grid values, the
    /// derivatives by 4th-order differences at the grid points); None if the stencil leaves the grid.
    fn fields_at(&self, p: [f64; 3]) -> Option<AdmPoint> {
        let ([bx, by, bz], [wx, wy, wz]) = self.stencil(p)?;
        let (mut gm, mut km, mut dgm) = ([0.0; 6], [0.0; 6], [[0.0; 6]; 3]);
        for a in 0..4 {
            for b in 0..4 {
                for c in 0..4 {
                    let w = wx[a] * wy[b] * wz[c];
                    let (gg, kk, dd) = self.adm_point(bx + a, by + b, bz + c);
                    for q in 0..6 {
                        gm[q] += w * gg[q];
                        km[q] += w * kk[q];
                        for k in 0..3 {
                            dgm[k][q] += w * dd[k][q];
                        }
                    }
                }
            }
        }
        Some((gm, km, dgm))
    }

    /// As [`fields_at`](Self::fields_at), and the 3-Ricci tensor R_ij interpolated likewise.
    fn fields_with_ricci_at(&self, p: [f64; 3]) -> Option<([f64; 6], [f64; 6], [[f64; 6]; 3], [f64; 6])> {
        let ([bx, by, bz], [wx, wy, wz]) = self.stencil(p)?;
        let (mut gm, mut km, mut dgm, mut ric) = ([0.0; 6], [0.0; 6], [[0.0; 6]; 3], [0.0; 6]);
        for a in 0..4 {
            for b in 0..4 {
                for c in 0..4 {
                    let w = wx[a] * wy[b] * wz[c];
                    let (x, y, z) = (bx + a, by + b, bz + c);
                    let (gg, kk, dd) = self.adm_point(x, y, z);
                    let rr = self.ricci.get(&self.index(x, y, z)).copied().unwrap_or_else(|| ricci3(&gg, &dd, &self.g.adm_second_derivatives(x, y, z)));
                    for q in 0..6 {
                        gm[q] += w * gg[q];
                        km[q] += w * kk[q];
                        ric[q] += w * rr[q];
                        for k in 0..3 {
                            dgm[k][q] += w * dd[k][q];
                        }
                    }
                }
            }
        }
        Some((gm, km, dgm, ric))
    }
}

const SYM: [[usize; 3]; 3] = [[0, 1, 2], [1, 3, 4], [2, 4, 5]];

/// A quadrature node of the finder: θ, φ, the weight, and the real harmonics up to the surface's l_max there.
struct Node {
    theta: f64,
    phi: f64,
    weight: f64,
    ylm: Vec<f64>,
}

fn finder_nodes(n_theta: usize, l_max: usize) -> Vec<Node> {
    quadrature_nodes(n_theta).into_iter().map(|(theta, phi, weight)| Node { theta, phi, weight, ylm: real_ylm_all(l_max, theta, phi) }).collect()
}

/// The surface point in direction (θ, φ) (`y` the harmonics there) and its radius.
fn surface_point(centre: [f64; 3], coef: &[f64], theta: f64, phi: f64, y: &[f64]) -> ([f64; 3], f64) {
    let r = shape_from(coef, y);
    let nv = [theta.sin() * phi.cos(), theta.sin() * phi.sin(), theta.cos()];
    ([centre[0] + r * nv[0], centre[1] + r * nv[1], centre[2] + r * nv[2]], r)
}

/// The expansion Θ at the surface point in direction (θ, φ), `y` the harmonics there.
fn expansion(sampler: &GridSampler, centre: [f64; 3], coef: &[f64], l_max: usize, theta: f64, phi: f64, y: &[f64]) -> Option<f64> {
    let (x, r) = surface_point(centre, coef, theta, phi, y);
    let fval = |y: [f64; 3]| {
        let d = [y[0] - centre[0], y[1] - centre[1], y[2] - centre[2]];
        let rr = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        let th = (d[2] / rr).clamp(-1.0, 1.0).acos();
        let ph = d[1].atan2(d[0]);
        rr - shape(coef, l_max, th, ph)
    };
    let del = 1e-4 * r.max(1e-3);
    let off = |i: usize, s: f64| {
        let mut y = x;
        y[i] += s;
        y
    };
    let mut df = [0.0; 3];
    let mut ddf = [[0.0; 3]; 3];
    let f0 = fval(x);
    for i in 0..3 {
        let (fp, fm) = (fval(off(i, del)), fval(off(i, -del)));
        df[i] = (fp - fm) / (2.0 * del);
        ddf[i][i] = (fp - 2.0 * f0 + fm) / (del * del);
        for j in 0..i {
            let pp = |si: f64, sj: f64| {
                let mut y = x;
                y[i] += si;
                y[j] += sj;
                fval(y)
            };
            let v = (pp(del, del) - pp(del, -del) - pp(-del, del) + pp(-del, -del)) / (4.0 * del * del);
            ddf[i][j] = v;
            ddf[j][i] = v;
        }
    }
    let (gm, km, dgm) = sampler.fields_at(x)?;
    let gi = crate::spacetime::z4c::inverse(&gm);
    let gu = |i: usize, j: usize| gi[SYM[i][j]];
    // Γ^k_ij ∂_k F = γ^kl Γ_lij ∂_k F, Γ_lij = ½(∂_i γ_lj + ∂_j γ_li − ∂_l γ_ij)
    let mut norm2 = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            norm2 += gu(i, j) * df[i] * df[j];
        }
    }
    let norm = norm2.sqrt();
    let mut s_up = [0.0; 3];
    for i in 0..3 {
        for j in 0..3 {
            s_up[i] += gu(i, j) * df[j] / norm;
        }
    }
    let mut dfu = [0.0; 3];
    for k in 0..3 {
        for l in 0..3 {
            dfu[l] += gu(l, k) * df[k];
        }
    }
    let mut theta_exp = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            let proj = gu(i, j) - s_up[i] * s_up[j];
            let mut gam = 0.0;
            for l in 0..3 {
                gam += dfu[l] * 0.5 * (dgm[i][SYM[l][j]] + dgm[j][SYM[l][i]] - dgm[l][SYM[i][j]]);
            }
            theta_exp += proj * ((ddf[i][j] - gam) / norm - km[SYM[i][j]]);
        }
    }
    Some(theta_exp)
}

/// Area of the surface: ∮ √det q dθ dφ, q_ab = γ_ij e_a^i e_b^j, e_a = ∂x/∂(θ, φ).
fn area(sampler: &mut GridSampler, centre: [f64; 3], coef: &[f64], l_max: usize, n_theta: usize) -> Option<(f64, f64)> {
    let (mu, w) = gauss_legendre(n_theta);
    let n_phi = 2 * n_theta;
    let dphi = 2.0 * std::f64::consts::PI / n_phi as f64;
    let pos = |th: f64, ph: f64| {
        let r = shape(coef, l_max, th, ph);
        [centre[0] + r * th.sin() * ph.cos(), centre[1] + r * th.sin() * ph.sin(), centre[2] + r * th.cos()]
    };
    let xs: Vec<[f64; 3]> = mu.iter().flat_map(|&ct| (0..n_phi).map(move |j| pos(ct.acos(), j as f64 * dphi))).collect();
    sampler.prepare(&xs, false);
    let (mut a, mut rsum, mut wsum) = (0.0, 0.0, 0.0);
    let d = 1e-5;
    for (k, &ct) in mu.iter().enumerate() {
        let th = ct.acos();
        for j in 0..n_phi {
            let ph = j as f64 * dphi;
            let x = xs[k * n_phi + j];
            let (gm, _, _) = sampler.fields_at(x)?;
            let (tp, tm, pp, pm) = (pos(th + d, ph), pos(th - d, ph), pos(th, ph + d), pos(th, ph - d));
            let et: [f64; 3] = std::array::from_fn(|i| (tp[i] - tm[i]) / (2.0 * d));
            let ep: [f64; 3] = std::array::from_fn(|i| (pp[i] - pm[i]) / (2.0 * d));
            let q = |u: &[f64; 3], v: &[f64; 3]| {
                let mut s = 0.0;
                for i in 0..3 {
                    for jj in 0..3 {
                        s += gm[SYM[i][jj]] * u[i] * v[jj];
                    }
                }
                s
            };
            let det = q(&et, &et) * q(&ep, &ep) - q(&et, &ep).powi(2);
            // dθ = dμ / sin θ
            a += det.sqrt() / th.sin() * w[k] * dphi;
            rsum += shape(coef, l_max, th, ph) * w[k] * dphi;
            wsum += w[k] * dphi;
        }
    }
    Some((a, rsum / wsum))
}

/// Angular momentum and mass of a horizon.
#[derive(Clone, Copy, Debug)]
pub struct HorizonSpin {
    /// Quasi-local angular momentum J_i = (1/8π) ∮ (K_ab − K γ_ab) φ_i^a s^b dA with the coordinate rotation
    /// vectors φ_i about the horizon's centre (exact for axisymmetric horizons in adapted coordinates, a good
    /// approximation for nearly round ones; for Bowen–York data it returns the spin put in).
    pub angular_momentum: [f64; 3],
    /// Christodoulou mass M² = M_irr² + J²/(4 M_irr²).
    pub mass: f64,
    /// Dimensionless spin |J| / M².
    pub chi: f64,
}

/// The spin of horizon `h` on grid `g` (the grid's local coordinates, as [`find_horizon`]), with `n_theta`
/// Gauss–Legendre nodes in θ (twice as many in φ); None if the surface leaves the grid.
pub fn horizon_spin(g: &Z4cGrid, h: &Horizon, n_theta: usize) -> Option<HorizonSpin> {
    let (centre, coef, l_max) = (h.centre, &h.coefficients, h.l_max);
    let (mu, w) = gauss_legendre(n_theta);
    let n_phi = 2 * n_theta;
    let dphi = 2.0 * std::f64::consts::PI / n_phi as f64;
    let pos = |th: f64, ph: f64| {
        let r = shape(coef, l_max, th, ph);
        [centre[0] + r * th.sin() * ph.cos(), centre[1] + r * th.sin() * ph.sin(), centre[2] + r * th.cos()]
    };
    // F(x) = |x − c| − r(θ, φ): its gradient is normal to the surface F = 0
    let f = |x: [f64; 3]| {
        let d = [x[0] - centre[0], x[1] - centre[1], x[2] - centre[2]];
        let r = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        r - shape(coef, l_max, (d[2] / r).clamp(-1.0, 1.0).acos(), d[1].atan2(d[0]))
    };
    let mut sampler = GridSampler::new(g);
    let xs: Vec<[f64; 3]> = mu.iter().flat_map(|&ct| (0..n_phi).map(move |j| pos(ct.acos(), j as f64 * dphi))).collect();
    sampler.prepare(&xs, false);
    let mut j = [0.0f64; 3];
    let d = 1e-5;
    for (k, &ct) in mu.iter().enumerate() {
        let th = ct.acos();
        for jj in 0..n_phi {
            let ph = jj as f64 * dphi;
            let x = xs[k * n_phi + jj];
            let (gm, km, _) = sampler.fields_at(x)?;
            let gi = crate::spacetime::z4c::inverse(&gm);
            let (tp, tm, pp, pm) = (pos(th + d, ph), pos(th - d, ph), pos(th, ph + d), pos(th, ph - d));
            let et: [f64; 3] = std::array::from_fn(|i| (tp[i] - tm[i]) / (2.0 * d));
            let ep: [f64; 3] = std::array::from_fn(|i| (pp[i] - pm[i]) / (2.0 * d));
            let q = |u: &[f64; 3], v: &[f64; 3]| (0..3).map(|a| (0..3).map(|b| gm[SYM[a][b]] * u[a] * v[b]).sum::<f64>()).sum::<f64>();
            let da = (q(&et, &et) * q(&ep, &ep) - q(&et, &ep).powi(2)).sqrt() / th.sin() * w[k] * dphi;
            // unit normal s^a = γ^ab ∂_b F / |∂F|
            let df: [f64; 3] = std::array::from_fn(|i| {
                let (mut xp, mut xm) = (x, x);
                xp[i] += d;
                xm[i] -= d;
                (f(xp) - f(xm)) / (2.0 * d)
            });
            let su: [f64; 3] = std::array::from_fn(|a| (0..3).map(|b| gi[SYM[a][b]] * df[b]).sum::<f64>());
            let norm = (0..3).map(|a| su[a] * df[a]).sum::<f64>().sqrt();
            let s_up: [f64; 3] = std::array::from_fn(|a| su[a] / norm);
            let trk: f64 = (0..3).map(|a| (0..3).map(|b| gi[SYM[a][b]] * km[SYM[a][b]]).sum::<f64>()).sum();
            let rel = [x[0] - centre[0], x[1] - centre[1], x[2] - centre[2]];
            // φ_x = (0, −z, y), φ_y = (z, 0, −x), φ_z = (−y, x, 0)
            let phis = [[0.0, -rel[2], rel[1]], [rel[2], 0.0, -rel[0]], [-rel[1], rel[0], 0.0]];
            for (i, phi) in phis.iter().enumerate() {
                let mut v = 0.0;
                for a in 0..3 {
                    for b in 0..3 {
                        v += (km[SYM[a][b]] - trk * gm[SYM[a][b]]) * phi[a] * s_up[b];
                    }
                }
                j[i] += v * da;
            }
        }
    }
    let j = j.map(|v| v / (8.0 * std::f64::consts::PI));
    let jj = (j[0] * j[0] + j[1] * j[1] + j[2] * j[2]).sqrt();
    let mi = h.irreducible_mass;
    let mass = (mi * mi + jj * jj / (4.0 * mi * mi)).sqrt();
    Some(HorizonSpin { angular_momentum: j, mass, chi: jj / (mass * mass) })
}

// ---------------------------------------------------------------------------
// Approximate Killing vector, spin and multipoles (roadmap 2k)
// ---------------------------------------------------------------------------

/// Real Y_lm (as [`real_ylm`]) for all l ≤ `l_max` in (l, m) order, each with its derivatives
/// [Y, ∂_θY, ∂_φY, ∂_θ²Y, ∂_θ∂_φY, ∂_φ²Y], analytic: ∂_θ from (1−x²) dP_l^m/dx = (l+m) P_{l−1}^m − l x P_l^m,
/// ∂_θ² from the Legendre equation, ∂_φ from the cos/sin factors. Valid off the poles (sin θ ≠ 0).
fn real_ylm_derivs(l_max: usize, theta: f64, phi: f64) -> Vec<[f64; 6]> {
    let (x, s) = (theta.cos(), theta.sin());
    let pbar = |l: usize, m: usize| ylm(l, m as i64, theta, 0.0)[0];
    let mut out = Vec::with_capacity((l_max + 1) * (l_max + 1));
    for l in 0..=l_max {
        for m in -(l as i64)..=(l as i64) {
            let am = m.unsigned_abs() as usize;
            let p = pbar(l, am);
            let dp = if l == 0 {
                0.0
            } else {
                let pm1 = if l > am { pbar(l - 1, am) } else { 0.0 };
                let c = ((2 * l + 1) as f64 * (l - am) as f64 * (l + am) as f64 / (2 * l - 1) as f64).sqrt();
                -(c * pm1 - l as f64 * x * p) / s
            };
            let d2p = -x / s * dp - ((l * (l + 1)) as f64 - (am * am) as f64 / (s * s)) * p;
            let mf = am as f64;
            let (sn, cs) = (mf * phi).sin_cos();
            let r2 = std::f64::consts::SQRT_2;
            let (f, fp, fpp) = match m.cmp(&0) {
                std::cmp::Ordering::Equal => (1.0, 0.0, 0.0),
                std::cmp::Ordering::Greater => (r2 * cs, -r2 * mf * sn, -mf * mf * r2 * cs),
                std::cmp::Ordering::Less => (r2 * sn, r2 * mf * cs, -mf * mf * r2 * sn),
            };
            out.push([p * f, dp * f, p * fp, d2p * f, dp * fp, p * fpp]);
        }
    }
    out
}

/// The 3-Ricci tensor R_ij of γ from γ, ∂γ, ∂∂γ (indexed as [`Z4cGrid::adm_second_derivatives`]):
/// R_ij = ∂_kΓ^k_ij − ∂_jΓ^k_ki + Γ^k_kl Γ^l_ij − Γ^k_jl Γ^l_ki.
fn ricci3(gm: &[f64; 6], dg: &[[f64; 6]; 3], ddg: &[[[f64; 6]; 3]; 3]) -> [f64; 6] {
    let gi = crate::spacetime::z4c::inverse(gm);
    let gu = |i: usize, j: usize| gi[SYM[i][j]];
    // Γ_lij (first index lowered) and its derivatives ∂_mΓ_lij
    let gl = |l: usize, i: usize, j: usize| 0.5 * (dg[j][SYM[l][i]] + dg[i][SYM[l][j]] - dg[l][SYM[i][j]]);
    let dgl = |m: usize, l: usize, i: usize, j: usize| 0.5 * (ddg[m][j][SYM[l][i]] + ddg[m][i][SYM[l][j]] - ddg[m][l][SYM[i][j]]);
    let mut gam = [[[0.0; 3]; 3]; 3]; // Γ^k_ij
    for k in 0..3 {
        for i in 0..3 {
            for j in 0..3 {
                gam[k][i][j] = (0..3).map(|l| gu(k, l) * gl(l, i, j)).sum();
            }
        }
    }
    // ∂_m Γ^k_ij = γ^kl ∂_mΓ_lij − γ^ka ∂_mγ_ab Γ^b_ij
    let dgam = |m: usize, k: usize, i: usize, j: usize| -> f64 {
        let mut v = 0.0;
        for l in 0..3 {
            v += gu(k, l) * dgl(m, l, i, j);
            for b in 0..3 {
                v -= gu(k, l) * dg[m][SYM[l][b]] * gam[b][i][j];
            }
        }
        v
    };
    let mut ric = [0.0; 6];
    for i in 0..3 {
        for j in i..3 {
            let mut v = 0.0;
            for k in 0..3 {
                v += dgam(k, k, i, j) - dgam(j, k, k, i);
                for l in 0..3 {
                    v += gam[k][k][l] * gam[l][i][j] - gam[k][j][l] * gam[l][k][i];
                }
            }
            ric[SYM[i][j]] = v;
        }
    }
    ric
}

/// The intrinsic and extrinsic geometry of a horizon surface at one quadrature node.
struct SurfaceNode {
    /// Area weight dA (√q dθ dφ times the quadrature weight).
    da: f64,
    sqrt_q: f64,
    /// Inverse 2-metric q^AB, A, B ∈ (θ, φ): [q^θθ, q^θφ, q^φφ].
    q_inv: [f64; 3],
    /// Christoffel symbols of q: Γ^C_AB as [C][θθ, θφ, φφ].
    gamma: [[f64; 3]; 2],
    /// Scalar curvature of q (twice the Gauss curvature).
    ricci_scalar: f64,
    /// Tangent vectors e_θ, e_φ (coordinate components).
    e: [[f64; 3]; 2],
    /// Outward unit normal s^i.
    s_up: [f64; 3],
    /// The 3-metric γ_ij and the extrinsic curvature K_ij of the slice, and K's trace.
    gm: [f64; 6],
    k: [f64; 6],
    k_trace: f64,
    /// Position relative to the horizon's centre.
    rel: [f64; 3],
    theta: f64,
    phi: f64,
}

/// The surface geometry at the Gauss–Legendre × uniform nodes. The 2-metric q_AB = γ_ij e_A^i e_B^j and its
/// Christoffel symbols Γ_C,AB = γ_ij e_C^i (∂_A e_B^j + ³Γ^j_kl e_A^k e_B^l) use the analytic embedding (e_A,
/// ∂_A e_B from the Y_lm shape) and the interpolated γ, ∂γ; the scalar curvature comes from the Gauss
/// equation R = ³R − 2 ³R_ij s^i s^j + k² − k_AB k^AB with k_AB = s_j (∂_A e_B^j + ³Γ^j_kl e_A^k e_B^l): no
/// differences of interpolated data are taken.
fn surface_nodes(g: &Z4cGrid, h: &Horizon, n_theta: usize) -> Option<Vec<SurfaceNode>> {
    let (centre, coef, l_max) = (h.centre, &h.coefficients, h.l_max);
    let (mu, w) = gauss_legendre(n_theta);
    let n_phi = 2 * n_theta;
    let dphi = 2.0 * std::f64::consts::PI / n_phi as f64;
    // the embedding at every node first, then the grid values near the surface at once (GridSampler)
    let mut embedding = Vec::with_capacity(n_theta * n_phi);
    for (kk, &ct) in mu.iter().enumerate() {
        let th = ct.acos();
        let (st, ctt) = (th.sin(), th.cos());
        for jj in 0..n_phi {
            let ph = jj as f64 * dphi;
            let (sp, cp) = ph.sin_cos();
            let y = real_ylm_derivs(l_max, th, ph);
            let mut rd = [0.0; 6];
            for (c, yy) in coef.iter().zip(&y) {
                for q in 0..6 {
                    rd[q] += c * yy[q];
                }
            }
            let [r, r_t, r_p, r_tt, r_tp, r_pp] = rd;
            let n = [st * cp, st * sp, ctt];
            let n_t = [ctt * cp, ctt * sp, -st];
            let n_p = [-st * sp, st * cp, 0.0];
            let n_tp = [-ctt * sp, ctt * cp, 0.0];
            let n_pp = [-st * cp, -st * sp, 0.0];
            let e_t: [f64; 3] = std::array::from_fn(|i| r_t * n[i] + r * n_t[i]);
            let e_p: [f64; 3] = std::array::from_fn(|i| r_p * n[i] + r * n_p[i]);
            // ∂_A e_B: [θθ, θφ, φφ]
            let de: [[f64; 3]; 3] = [
                std::array::from_fn(|i| r_tt * n[i] + 2.0 * r_t * n_t[i] - r * n[i]),
                std::array::from_fn(|i| r_tp * n[i] + r_t * n_p[i] + r_p * n_t[i] + r * n_tp[i]),
                std::array::from_fn(|i| r_pp * n[i] + 2.0 * r_p * n_p[i] + r * n_pp[i]),
            ];
            let rel: [f64; 3] = std::array::from_fn(|i| r * n[i]);
            let x: [f64; 3] = std::array::from_fn(|i| centre[i] + rel[i]);
            embedding.push((kk, th, st, ph, [e_t, e_p], de, rel, x));
        }
    }
    let mut sampler = GridSampler::new(g);
    sampler.prepare(&embedding.iter().map(|e| e.7).collect::<Vec<_>>(), true);
    let mut nodes = Vec::with_capacity(n_theta * n_phi);
    for (kk, th, st, ph, e, de, rel, x) in embedding {
        let [e_t, e_p] = e;
        let (gm, km, dgm, ric) = sampler.fields_with_ricci_at(x)?;
        let gi = crate::spacetime::z4c::inverse(&gm);
        let gu = |i: usize, j: usize| gi[SYM[i][j]];
        let dot = |u: &[f64; 3], v: &[f64; 3]| (0..3).map(|a| (0..3).map(|b| gm[SYM[a][b]] * u[a] * v[b]).sum::<f64>()).sum::<f64>();
        let e = [e_t, e_p];
        let q = [dot(&e_t, &e_t), dot(&e_t, &e_p), dot(&e_p, &e_p)];
        let det = q[0] * q[2] - q[1] * q[1];
        let sqrt_q = det.sqrt();
        let q_inv = [q[2] / det, -q[1] / det, q[0] / det];
        // ³Γ^j_kl
        let mut g3 = [[[0.0; 3]; 3]; 3];
        for j in 0..3 {
            for k in 0..3 {
                for l in 0..3 {
                    g3[j][k][l] = (0..3).map(|m| gu(j, m) * 0.5 * (dgm[k][SYM[m][l]] + dgm[l][SYM[m][k]] - dgm[m][SYM[k][l]])).sum();
                }
            }
        }
        let ab = [(0, 0), (0, 1), (1, 1)];
        let v: [[f64; 3]; 3] = std::array::from_fn(|p| {
            let (a, b) = ab[p];
            std::array::from_fn(|j| de[p][j] + (0..3).map(|k| (0..3).map(|l| g3[j][k][l] * e[a][k] * e[b][l]).sum::<f64>()).sum::<f64>())
        });
        // normal covector ∝ e_θ × e_φ (outward for a star-shaped surface)
        let sl = [e_t[1] * e_p[2] - e_t[2] * e_p[1], e_t[2] * e_p[0] - e_t[0] * e_p[2], e_t[0] * e_p[1] - e_t[1] * e_p[0]];
        let su: [f64; 3] = std::array::from_fn(|a| (0..3).map(|b| gu(a, b) * sl[b]).sum::<f64>());
        let norm = (0..3).map(|a| su[a] * sl[a]).sum::<f64>().sqrt();
        let s_up = su.map(|v| v / norm);
        let s_dn = sl.map(|v| v / norm);
        let gl: [[f64; 3]; 2] = std::array::from_fn(|c| std::array::from_fn(|p| dot(&e[c], &v[p])));
        let gamma: [[f64; 3]; 2] = [
            std::array::from_fn(|p| q_inv[0] * gl[0][p] + q_inv[1] * gl[1][p]),
            std::array::from_fn(|p| q_inv[1] * gl[0][p] + q_inv[2] * gl[1][p]),
        ];
        let kab: [f64; 3] = std::array::from_fn(|p| (0..3).map(|j| s_dn[j] * v[p][j]).sum::<f64>());
        let k2 = q_inv[0] * kab[0] + 2.0 * q_inv[1] * kab[1] + q_inv[2] * kab[2];
        // k_AB k^AB with k^A_B = q^AC k_CB
        let m00 = q_inv[0] * kab[0] + q_inv[1] * kab[1];
        let m01 = q_inv[0] * kab[1] + q_inv[1] * kab[2];
        let m10 = q_inv[1] * kab[0] + q_inv[2] * kab[1];
        let m11 = q_inv[1] * kab[1] + q_inv[2] * kab[2];
        let kk2 = m00 * m00 + 2.0 * m01 * m10 + m11 * m11;
        let r3: f64 = (0..3).map(|a| (0..3).map(|b| gu(a, b) * ric[SYM[a][b]]).sum::<f64>()).sum();
        let rss: f64 = (0..3).map(|a| (0..3).map(|b| ric[SYM[a][b]] * s_up[a] * s_up[b]).sum::<f64>()).sum();
        let k_trace: f64 = (0..3).map(|a| (0..3).map(|b| gu(a, b) * km[SYM[a][b]]).sum::<f64>()).sum();
        nodes.push(SurfaceNode {
            da: sqrt_q / st * w[kk] * dphi,
            sqrt_q,
            q_inv,
            gamma,
            ricci_scalar: r3 - 2.0 * rss + k2 * k2 - kk2,
            e,
            s_up,
            gm,
            k: km,
            k_trace,
            rel,
            theta: th,
            phi: ph,
        });
    }
    Some(nodes)
}

/// Symmetric eigenproblem by cyclic Jacobi rotations: eigenvalues and eigenvectors (columns of the result).
fn jacobi_eigen(mut a: Vec<Vec<f64>>) -> (Vec<f64>, Vec<Vec<f64>>) {
    let n = a.len();
    let mut v = vec![vec![0.0; n]; n];
    for (i, row) in v.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    for _sweep in 0..100 {
        let off: f64 = (0..n).flat_map(|i| (0..n).filter(move |&j| j != i).map(move |j| (i, j))).map(|(i, j)| a[i][j] * a[i][j]).sum();
        let scale: f64 = (0..n).map(|i| a[i][i] * a[i][i]).sum::<f64>().max(1e-300);
        if off <= 1e-30 * scale {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                if a[p][q].abs() < 1e-300 {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let (akp, akq) = (a[k][p], a[k][q]);
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let (apk, aqk) = (a[p][k], a[q][k]);
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                for row in v.iter_mut() {
                    let (vkp, vkq) = (row[p], row[q]);
                    row[p] = c * vkp - s * vkq;
                    row[q] = s * vkp + c * vkq;
                }
            }
        }
    }
    ((0..n).map(|i| a[i][i]).collect(), v)
}

/// Generalised symmetric eigenproblem A c = λ B c (B positive definite) by Cholesky reduction; eigenpairs
/// sorted by |λ|. None if B is not positive definite.
fn generalised_eigen(a: &[Vec<f64>], b: &[Vec<f64>]) -> Option<Vec<(f64, Vec<f64>)>> {
    let n = a.len();
    let mut l = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let s: f64 = b[i][j] - (0..j).map(|k| l[i][k] * l[j][k]).sum::<f64>();
            if i == j {
                if s <= 0.0 {
                    return None;
                }
                l[i][i] = s.sqrt();
            } else {
                l[i][j] = s / l[j][j];
            }
        }
    }
    // C = L⁻¹ A L⁻ᵀ: first Y = L⁻¹ A (forward substitution on each column), then C = L⁻¹ Yᵀ
    let fwd = |col: &[f64]| -> Vec<f64> {
        let mut x = vec![0.0; n];
        for i in 0..n {
            x[i] = (col[i] - (0..i).map(|k| l[i][k] * x[k]).sum::<f64>()) / l[i][i];
        }
        x
    };
    let y: Vec<Vec<f64>> = (0..n).map(|j| fwd(&(0..n).map(|i| a[i][j]).collect::<Vec<_>>())).collect(); // y[j] = column j of L⁻¹A
    // (L⁻¹A)ᵀ rows are y[j]; C = L⁻¹ (L⁻¹A)ᵀ, column i of (L⁻¹A)ᵀ is the row i of L⁻¹A = (y[j][i])_j
    let cols: Vec<Vec<f64>> = (0..n).map(|i| fwd(&(0..n).map(|j| y[j][i]).collect::<Vec<_>>())).collect();
    let mut c = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..n {
            c[j][i] = cols[i][j];
        }
    }
    for i in 0..n {
        for j in i + 1..n {
            let m = 0.5 * (c[i][j] + c[j][i]);
            c[i][j] = m;
            c[j][i] = m;
        }
    }
    let (vals, vecs) = jacobi_eigen(c);
    let mut pairs: Vec<(f64, Vec<f64>)> = (0..n)
        .map(|k| {
            // c = L⁻ᵀ y: back substitution
            let yk: Vec<f64> = (0..n).map(|i| vecs[i][k]).collect();
            let mut x = vec![0.0; n];
            for i in (0..n).rev() {
                x[i] = (yk[i] - (i + 1..n).map(|m| l[m][i] * x[m]).sum::<f64>()) / l[i][i];
            }
            (vals[k], x)
        })
        .collect();
    pairs.sort_by(|p, q| p.0.abs().total_cmp(&q.0.abs()));
    Some(pairs)
}

/// Legendre polynomial P_n(x) and its derivative P_n'(x).
fn legendre_and_derivative(n: usize, x: f64) -> (f64, f64) {
    let (mut p0, mut p1) = (1.0, x);
    let (mut d0, mut d1) = (0.0, 1.0);
    if n == 0 {
        return (1.0, 0.0);
    }
    for k in 2..=n {
        let kf = k as f64;
        let p2 = ((2.0 * kf - 1.0) * x * p1 - (kf - 1.0) * p0) / kf;
        // P_k' = P_{k−2}' + (2k − 1) P_{k−1}
        let d2 = d0 + (2.0 * kf - 1.0) * p1;
        p0 = p1;
        p1 = p2;
        d0 = d1;
        d1 = d2;
    }
    (p1, d1)
}

/// Eigenvalues (times R²) closer than this to the smallest are treated as degenerate by [`horizon_akv`]. Their
/// numerical error is ~1e-4 at the tested resolutions; the l = 1 splitting is 0.027 for Kerr with a = 0.6 M and
/// of order 1e-4 for χ = 0.19 (Bowen–York, S = 0.2).
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const AKV_DEGENERACY: f64 = 0.01;

/// Spin and multipoles of a horizon from its approximate Killing vector.
#[derive(Clone, Debug)]
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub struct HorizonAkv {
    /// Eigenvalues scaled by R_areal² (dimensionless): the AKV's (its Rayleigh quotient c·Ac / c·Bc), then the
    /// second and third smallest |λ|. 0 for an exact Killing vector (all three l = 1 modes of a round sphere), 4
    /// for the first non-Killing mode of a round sphere; Kerr with a = 0.6 M has 0 and 0.0273 (twice).
    pub lambda: [f64; 3],
    /// J = (1/8π) ∮ K_ij φ^i s^j dA with the AKV φ (tangent to the surface, so the trace term drops out).
    pub angular_momentum: f64,
    /// Unit coordinate vector of the AKV's rotation axis, ∮ (x − c) × φ dA normalised (flat cross product),
    /// oriented so that the coordinate angular momentum of [`horizon_spin`] has a non-negative component on it.
    pub axis: [f64; 3],
    /// Areal radius R = √(A/4π).
    pub areal_radius: f64,
    /// Christodoulou mass M_H² = M_irr² + J²/(4 M_irr²) with the AKV's J.
    pub mass: f64,
    /// Mass multipoles M_n = (M_H Rⁿ / 8π) ∮ ²R P_n(ζ̃) dA, n = 0..=n_max (M_0 = M_H; M_1 = 0 in the
    /// centre-of-mass sense of the invariant coordinate).
    pub mass_multipoles: Vec<f64>,
    /// Spin multipoles J_n = (Rⁿ⁻¹ / 8π) ∮ P_n'(ζ̃) K_ij φ^i s^j dA, n = 0..=n_max (J_0 = 0, J_1 = J).
    pub spin_multipoles: Vec<f64>,
}

/// The approximate Killing vector (AKV) of horizon `h` on grid `g`, its angular momentum and the horizon's
/// mass and spin multipoles.
///
/// The AKV is divergence-free, φ^A = ε^AB D_B ζ, with ζ = Σ c_i Y_i (real Y_lm, 1 ≤ l ≤ `l_akv`, in the surface's
/// angles about its centre). Minimising the Killing norm ∮ D_(A φ_B) D^(A φ^B) dA = ½ ∮ ((Δζ)² − R |Dζ|²) dA
/// (2D Bochner identity, R_AB = (R/2) q_AB) at fixed ∮ |Dζ|² dA gives A c = λ B c with
/// A_ij = ∮ (Δζ_i Δζ_j − R Dζ_i·Dζ_j) dA, B_ij = ∮ Dζ_i·Dζ_j dA (Dreyer, Krishnan, Shoemaker & Schnetter,
/// PRD 67, 024018, 2003; Cook & Whiting, PRD 76, 041501, 2007; Lovelace et al., PRD 78, 084017, 2008). The
/// eigenvector of smallest |λ| is the AKV (with nearly degenerate eigenvalues, see [`AKV_DEGENERACY`], the
/// combination of those modes with the largest J); ζ is scaled to ∮ (ζ − ζ̄)² dA = (4π/3) R⁶, which gives the
/// orbits of an exact Killing vector the period 2π (ζ = R² cos θ on a round sphere, φ = ∂_φ). With the
/// invariant coordinate ζ̃ = (ζ − ζ̄)/R² the multipoles are those of Ashtekar, Engle, Pawlowski & Van Den
/// Broeck (CQG 21, 2549, 2004) in the 3+1 form of Schnetter, Krishnan & Beyer (PRD 74, 024028, 2006):
/// M_n = (M_H Rⁿ/8π) ∮ ²R P_n(ζ̃) dA, J_n = (Rⁿ⁻¹/8π) ∮ P_n'(ζ̃) K_ij φ^i s^j dA; for Kerr M_n + i J_n = M (ia)ⁿ.
///
/// The surface geometry is described at [`surface_nodes`]: analytic embedding, interpolated γ, ∂γ, K and
/// 3-Ricci (4th-order differences at grid points), the 2D curvature by the Gauss equation. Integrals use the
/// finder's quadrature with `n_theta` Gauss–Legendre nodes in θ (2·n_theta in φ), which avoids the poles;
/// `n_theta` should exceed `l_akv` + `h.l_max`. `n_max` is the highest multipole. Accuracy: see the tests
/// (Schwarzschild, Bowen–York, Kerr–Schild with and without distorted coordinates). None if the surface leaves
/// the grid or the eigenproblem fails.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn horizon_akv(g: &Z4cGrid, h: &Horizon, n_theta: usize, l_akv: usize, n_max: usize) -> Option<HorizonAkv> {
    assert!(l_akv >= 1);
    let nodes = surface_nodes(g, h, n_theta)?;
    let nb = (l_akv + 1) * (l_akv + 1) - 1;
    let mut am = vec![vec![0.0; nb]; nb];
    let mut bm = vec![vec![0.0; nb]; nb];
    let mut basis: Vec<Vec<[f64; 4]>> = Vec::with_capacity(nodes.len()); // per node: (∂_θζ_i, ∂_φζ_i, Δζ_i, ζ_i)
    for nd in &nodes {
        let y = real_ylm_derivs(l_akv, nd.theta, nd.phi);
        let qi = nd.q_inv;
        let b: Vec<[f64; 4]> = y[1..]
            .iter()
            .map(|d| {
                let [y0, yt, yp, ytt, ytp, ypp] = *d;
                let second = [ytt, ytp, ypp];
                // Δf = q^AB (∂_A∂_B f − Γ^C_AB ∂_C f)
                let cov: [f64; 3] = std::array::from_fn(|p| second[p] - nd.gamma[0][p] * yt - nd.gamma[1][p] * yp);
                [yt, yp, qi[0] * cov[0] + 2.0 * qi[1] * cov[1] + qi[2] * cov[2], y0]
            })
            .collect();
        for i in 0..nb {
            for j in i..nb {
                let gij = qi[0] * b[i][0] * b[j][0] + qi[1] * (b[i][0] * b[j][1] + b[i][1] * b[j][0]) + qi[2] * b[i][1] * b[j][1];
                am[i][j] += nd.da * (b[i][2] * b[j][2] - nd.ricci_scalar * gij);
                bm[i][j] += nd.da * gij;
            }
        }
        basis.push(b);
    }
    for i in 0..nb {
        for j in 0..i {
            am[i][j] = am[j][i];
            bm[i][j] = bm[j][i];
        }
    }
    let pairs = generalised_eigen(&am, &bm)?;
    let area: f64 = nodes.iter().map(|n| n.da).sum();
    let rr = (area / (4.0 * std::f64::consts::PI)).sqrt();
    let r2 = rr * rr;
    // ζ = Σ c_i Y_i and its derivatives at the nodes: (∂_θζ, ∂_φζ, ζ) (the l = 0 part is fixed by subtracting the mean)
    let zeta_at = |c: &[f64]| -> Vec<[f64; 3]> { basis.iter().map(|b| b.iter().zip(c).fold([0.0; 3], |acc, (bi, ci)| [acc[0] + ci * bi[0], acc[1] + ci * bi[1], acc[2] + ci * bi[3]])).collect() };
    let centred_inner = |za: &[[f64; 3]], zb: &[[f64; 3]]| -> f64 {
        let ma = nodes.iter().zip(za).map(|(n, z)| n.da * z[2]).sum::<f64>() / area;
        let mb = nodes.iter().zip(zb).map(|(n, z)| n.da * z[2]).sum::<f64>() / area;
        nodes.iter().zip(za).zip(zb).map(|((n, x), y)| n.da * (x[2] - ma) * (y[2] - mb)).sum()
    };
    // ∮ K_ij φ^i s^j dA for φ^A = ε^AB D_B ζ (φ^θ = ∂_φζ/√q, φ^φ = −∂_θζ/√q)
    let flux = |z: &[[f64; 3]]| -> f64 {
        nodes
            .iter()
            .zip(z)
            .map(|(nd, zz)| {
                let phi: [f64; 3] = std::array::from_fn(|i| (zz[1] * nd.e[0][i] - zz[0] * nd.e[1][i]) / nd.sqrt_q);
                nd.da * (0..3).map(|a| (0..3).map(|b| nd.k[SYM[a][b]] * phi[a] * nd.s_up[b]).sum::<f64>()).sum::<f64>()
            })
            .sum()
    };
    // The AKV: the eigenvector of smallest |λ|. Eigenvalues within AKV_DEGENERACY of it (nearly round horizons,
    // whose three rotations are all nearly Killing) cannot be told apart numerically; then the AKV is the
    // combination of those modes (orthonormalised in ∮ (ζ − ζ̄)² dA) along which J is largest, the rotation
    // about the spin axis.
    let cluster: Vec<usize> = (0..pairs.len().min(3)).filter(|&k| ((pairs[k].0 - pairs[0].0) * r2).abs() < AKV_DEGENERACY).collect();
    let mut c = pairs[0].1.clone();
    if cluster.len() > 1 {
        let mut ortho: Vec<Vec<f64>> = Vec::new();
        for &k in &cluster {
            let mut v = pairs[k].1.clone();
            for u in &ortho {
                let p = centred_inner(&zeta_at(&v), &zeta_at(u));
                v.iter_mut().zip(u).for_each(|(vi, ui)| *vi -= p * ui);
            }
            let nn = centred_inner(&zeta_at(&v), &zeta_at(&v)).sqrt();
            ortho.push(v.iter().map(|x| x / nn).collect());
        }
        let js: Vec<f64> = ortho.iter().map(|u| flux(&zeta_at(u))).collect();
        if js.iter().any(|j| *j != 0.0) {
            c = (0..nb).map(|i| ortho.iter().zip(&js).map(|(u, j)| j * u[i]).sum()).collect();
        }
    }
    let quad = |m: &[Vec<f64>]| -> f64 { (0..nb).map(|i| (0..nb).map(|j| c[i] * m[i][j] * c[j]).sum::<f64>()).sum() };
    let lambda_akv = quad(&am) / quad(&bm) * r2;
    let z = zeta_at(&c);
    let zbar = nodes.iter().zip(&z).map(|(n, zz)| n.da * zz[2]).sum::<f64>() / area;
    let var: f64 = nodes.iter().zip(&z).map(|(n, zz)| n.da * (zz[2] - zbar).powi(2)).sum();
    let mut scale = (4.0 * std::f64::consts::PI / 3.0 * rr.powi(6) / var).sqrt();
    // per node: K_ij φ^i s^j, φ^i, and the coordinate spin for the orientation
    let akv_terms = |scale: f64| -> (Vec<f64>, [f64; 3]) {
        let mut ks = Vec::with_capacity(nodes.len());
        let mut axis = [0.0; 3];
        for (nd, zz) in nodes.iter().zip(&z) {
            // φ^θ = ∂_φζ/√q, φ^φ = −∂_θζ/√q
            let (pt, pp) = (scale * zz[1] / nd.sqrt_q, -scale * zz[0] / nd.sqrt_q);
            let phi: [f64; 3] = std::array::from_fn(|i| pt * nd.e[0][i] + pp * nd.e[1][i]);
            let v: f64 = (0..3).map(|a| (0..3).map(|b| nd.k[SYM[a][b]] * phi[a] * nd.s_up[b]).sum::<f64>()).sum();
            ks.push(v);
            let x = nd.rel;
            let cr = [x[1] * phi[2] - x[2] * phi[1], x[2] * phi[0] - x[0] * phi[2], x[0] * phi[1] - x[1] * phi[0]];
            for i in 0..3 {
                axis[i] += nd.da * cr[i];
            }
        }
        (ks, axis)
    };
    let (mut ks, mut axis) = akv_terms(scale);
    // the coordinate angular momentum (as horizon_spin) for the orientation
    let mut jc = [0.0; 3];
    for nd in &nodes {
        let x = nd.rel;
        let phis = [[0.0, -x[2], x[1]], [x[2], 0.0, -x[0]], [-x[1], x[0], 0.0]];
        for (i, phi) in phis.iter().enumerate() {
            jc[i] += nd.da * (0..3).map(|a| (0..3).map(|b| (nd.k[SYM[a][b]] - nd.k_trace * nd.gm[SYM[a][b]]) * phi[a] * nd.s_up[b]).sum::<f64>()).sum::<f64>();
        }
    }
    if (0..3).map(|i| axis[i] * jc[i]).sum::<f64>() < 0.0 {
        scale = -scale;
        (ks, axis) = akv_terms(scale);
    }
    let an = (axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]).sqrt();
    let axis = axis.map(|v| v / an);
    let j = nodes.iter().zip(&ks).map(|(n, v)| n.da * v).sum::<f64>() / (8.0 * std::f64::consts::PI);
    let mi = rr / 2.0;
    let mass = (mi * mi + j * j / (4.0 * mi * mi)).sqrt();
    let mut mass_multipoles = vec![0.0; n_max + 1];
    let mut spin_multipoles = vec![0.0; n_max + 1];
    for ((nd, zz), v) in nodes.iter().zip(&z).zip(&ks) {
        let zt = scale * (zz[2] - zbar) / (rr * rr);
        for n in 0..=n_max {
            let (p, dp) = legendre_and_derivative(n, zt);
            mass_multipoles[n] += nd.da * nd.ricci_scalar * p;
            spin_multipoles[n] += nd.da * dp * v;
        }
    }
    for n in 0..=n_max {
        mass_multipoles[n] *= mass * rr.powi(n as i32) / (8.0 * std::f64::consts::PI);
        spin_multipoles[n] *= rr.powi(n as i32 - 1) / (8.0 * std::f64::consts::PI);
    }
    let lambda = [lambda_akv, pairs.get(1).map_or(f64::NAN, |p| p.0 * r2), pairs.get(2).map_or(f64::NAN, |p| p.0 * r2)];
    Some(HorizonAkv { lambda, angular_momentum: j, axis, areal_radius: rr, mass, mass_multipoles, spin_multipoles })
}

/// The projections of Θ on the real harmonics up to l_max (and the largest |Θ| at the nodes) for
/// the surface `coef`; None if the surface leaves the grid. The nodes are evaluated in parallel (each on its
/// own, so the values do not depend on the number of threads).
fn projections(sampler: &mut GridSampler, centre: [f64; 3], coef: &[f64], l_max: usize, nodes: &[Node]) -> Option<(Vec<f64>, f64)> {
    let xs: Vec<[f64; 3]> = nodes.iter().map(|nd| surface_point(centre, coef, nd.theta, nd.phi, &nd.ylm).0).collect();
    sampler.prepare(&xs, false);
    let sampler = &*sampler;
    let vals: Vec<f64> = nodes.par_iter().map(|nd| expansion(sampler, centre, coef, l_max, nd.theta, nd.phi, &nd.ylm)).collect::<Option<_>>()?;
    let max = vals.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    let projs = (0..coef.len()).map(|i| nodes.iter().zip(&vals).map(|(nd, v)| nd.weight * v * nd.ylm[i]).sum::<f64>()).collect();
    Some((projs, max))
}

/// Solve A x = b (dense, partial pivoting); None if singular.
fn solve_dense(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for c in 0..n {
        let p = (c..n).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs()))?;
        if a[p][c].abs() < 1e-300 {
            return None;
        }
        a.swap(c, p);
        b.swap(c, p);
        for r in c + 1..n {
            let f = a[r][c] / a[c][c];
            if f != 0.0 {
                for k in c..n {
                    a[r][k] -= f * a[c][k];
                }
                b[r] -= f * b[c];
            }
        }
    }
    let mut x = vec![0.0; n];
    for r in (0..n).rev() {
        let s: f64 = (r + 1..n).map(|k| a[r][k] * x[k]).sum();
        x[r] = (b[r] - s) / a[r][r];
    }
    Some(x)
}

/// Why a search found no horizon.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum NoHorizon {
    /// The surface the search starts from does not fit the grid: it needs three to four cells to the faces.
    StartOutside,
    /// The surface left the grid as it moved: the horizon may be larger than the box.
    LeftGrid,
    /// The surface shrank to nothing: there is no horizon inside the start, or it is too small for the grid.
    Collapsed,
    /// The surface neither settled nor left the grid.
    NotConverged,
    /// It settled where the expansion does not vanish ([`MAX_EXPANSION`]): that is no horizon.
    LargeExpansion,
}

impl std::fmt::Display for NoHorizon {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str(match self {
            Self::StartOutside => "the search's start does not fit the box",
            Self::LeftGrid => "the surface left the box",
            Self::Collapsed => "the surface shrank to nothing",
            Self::NotConverged => "the search did not converge",
            Self::LargeExpansion => "the expansion does not vanish on the surface the search ended at",
        })
    }
}

impl NoHorizon {
    /// The reason to give after two failed searches: that a surface left the grid, if either did, since a larger box may help; else
    /// the first's.
    fn and(self, other: Self) -> Self {
        if matches!(other, Self::LeftGrid | Self::StartOutside) { other } else { self }
    }
}

fn horizon_of(sampler: &mut GridSampler, centre: [f64; 3], coef: Vec<f64>, s: &HorizonSettings, max_expansion: f64, iterations: usize) -> Result<Horizon, NoHorizon> {
    let (a, mean_radius) = area(sampler, centre, &coef, s.l_max, s.n_theta).ok_or(NoHorizon::LeftGrid)?;
    Ok(Horizon { centre, l_max: s.l_max, coefficients: coef, area: a, irreducible_mass: (a / (16.0 * std::f64::consts::PI)).sqrt(), mean_radius, max_expansion, iterations })
}

/// Newton's method on the shape coefficients: the projections of Θ up to l_max vanish. The Jacobian
/// comes from finite differences, the step is halved until the residual falls. Converges where the
/// flow cannot, e.g. for the strongly non-spherical common horizon of two close holes, provided the
/// start `coef` is near the horizon (a sphere about its size is enough there).
fn newton_horizon(sampler: &mut GridSampler, centre: [f64; 3], mut coef: Vec<f64>, s: &HorizonSettings, nodes: &[Node]) -> Result<(Vec<f64>, f64, usize), NoHorizon> {
    let norm = |p: &[f64]| p.iter().map(|v| v * v).sum::<f64>().sqrt() / (4.0 * std::f64::consts::PI).sqrt();
    let debug = std::env::var_os("ROEMER_HORIZON_DEBUG").is_some();
    let (mut p, mut max) = projections(sampler, centre, &coef, s.l_max, nodes).ok_or(NoHorizon::StartOutside)?;
    let first = norm(&p);
    for it in 1..=40 {
        let res = norm(&p);
        // a converging iteration is far below half its start after 10 steps; one that is not has
        // stalled (e.g. near the punctures, or no horizon exists yet): give up early
        if it > 10 && res > 0.5 * first {
            return Err(NoHorizon::NotConverged);
        }
        if debug {
            eprintln!("newton it {it}: mean r {:.6}, resolved Θ {res:.3e}", coef[0] / (4.0 * std::f64::consts::PI).sqrt());
        }
        if res < s.tol {
            return Ok((coef, max, it));
        }
        let rbar = coef[0] / (4.0 * std::f64::consts::PI).sqrt();
        let del = 1e-5 * rbar.max(1e-3);
        let nc = coef.len();
        let mut jac = vec![vec![0.0; nc]; nc];
        for i in 0..nc {
            let mut c2 = coef.clone();
            c2[i] += del;
            let (p2, _) = projections(sampler, centre, &c2, s.l_max, nodes).ok_or(NoHorizon::LeftGrid)?;
            for k in 0..nc {
                jac[k][i] = (p2[k] - p[k]) / del;
            }
        }
        let step = solve_dense(jac, p.iter().map(|v| -v).collect()).ok_or(NoHorizon::NotConverged)?;
        let mut lambda = 1.0;
        let mut left = false;
        loop {
            let trial: Vec<f64> = coef.iter().zip(&step).map(|(c, d)| c + lambda * d).collect();
            if trial[0] > 0.0 {
                if let Some((pt, mt)) = projections(sampler, centre, &trial, s.l_max, nodes) {
                    if norm(&pt) < res {
                        coef = trial;
                        p = pt;
                        max = mt;
                        break;
                    }
                } else {
                    left = true;
                }
            }
            lambda *= 0.5;
            if lambda < 1e-3 {
                return Err(if left { NoHorizon::LeftGrid } else { NoHorizon::NotConverged });
            }
        }
    }
    Err(NoHorizon::NotConverged)
}

/// Find an apparent horizon around `centre`, starting from a sphere of coordinate radius
/// `r0` outside it: first the flow, and if the flow does not converge, Newton's method from the
/// same sphere. Returns None if the surface leaves the grid or neither converges ([`search_horizon`] says which). A surface that is found on too coarse a grid can be
/// wrong: look at [`Horizon::cells`] and [`Horizon::keeps_expansion`].
pub fn find_horizon(g: &Z4cGrid, centre: [f64; 3], r0: f64, s: &HorizonSettings) -> Option<Horizon> {
    search_horizon(g, centre, r0, s).ok()
}

/// [`find_horizon`], which says why it found none: what became of the flow. (Newton's method may go outwards without end where there is no
/// horizon, since the expansion of ever larger spheres vanishes; that it left the grid means nothing.)
pub fn search_horizon(g: &Z4cGrid, centre: [f64; 3], r0: f64, s: &HorizonSettings) -> Result<Horizon, NoHorizon> {
    let mut sampler = GridSampler::new(g);
    let nodes = finder_nodes(s.n_theta, s.l_max);
    let why = match find_horizon_flow(&mut sampler, centre, r0, s, &nodes) {
        Ok(h) => return Ok(h),
        Err(why) => why,
    };
    let nc = (s.l_max + 1) * (s.l_max + 1);
    let mut coef = vec![0.0; nc];
    coef[0] = r0 * (4.0 * std::f64::consts::PI).sqrt();
    let (coef, max_theta, iterations) = newton_horizon(&mut sampler, centre, coef, s, &nodes).map_err(|_| why)?;
    horizon_of(&mut sampler, centre, coef, s, max_theta, iterations)
}

/// Largest |Θ| at the quadrature nodes for a surface found by Newton's method to count as a horizon.
/// Correct surfaces with l ≤ 8 reach 0.34 for the most pinched common horizon (two Brill–Lindquist holes
/// at separation 0.7 M, grid spacing 0.03) and 1.6e-4 for a round one; a spurious surface accepted in a
/// head-on evolution had 1.87.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const MAX_EXPANSION: f64 = 1.0;

fn quadrature_nodes(n_theta: usize) -> Vec<(f64, f64, f64)> {
    let (mu, w) = gauss_legendre(n_theta);
    let n_phi = 2 * n_theta;
    let dphi = 2.0 * std::f64::consts::PI / n_phi as f64;
    mu.iter().zip(&w).flat_map(|(&ct, &wk)| (0..n_phi).map(move |j| (ct.acos(), j as f64 * dphi, wk * dphi))).collect()
}

/// The spherical-harmonic coefficients (real Y_lm up to `l_max`) of the ellipsoid of revolution about
/// `axis` (a unit vector) with half-length `a` along it and `b` across, centred on the expansion centre.
/// A starting surface for a common horizon, which is elongated along the line through the punctures.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn ellipsoid_coefficients(axis: [f64; 3], a: f64, b: f64, l_max: usize, n_theta: usize) -> Vec<f64> {
    let nodes = quadrature_nodes(n_theta);
    let mut coef = vec![0.0; (l_max + 1) * (l_max + 1)];
    for &(th, ph, w) in &nodes {
        let n = [th.sin() * ph.cos(), th.sin() * ph.sin(), th.cos()];
        let c = n[0] * axis[0] + n[1] * axis[1] + n[2] * axis[2];
        let r = 1.0 / ((c / a).powi(2) + (1.0 - c * c).max(0.0) / (b * b)).sqrt();
        let mut i = 0;
        for l in 0..=l_max {
            for m in -(l as i64)..=(l as i64) {
                coef[i] += w * r * real_ylm(l, m, th, ph);
                i += 1;
            }
        }
    }
    coef
}

/// Newton's method from the surface `coef` (real Y_lm coefficients up to `s.l_max`), without the flow
/// stage of [`find_horizon`].
pub fn find_horizon_from(g: &Z4cGrid, centre: [f64; 3], coef: Vec<f64>, s: &HorizonSettings) -> Option<Horizon> {
    search_horizon_from(g, centre, coef, s).ok()
}

/// [`find_horizon_from`], which says why it found none.
pub fn search_horizon_from(g: &Z4cGrid, centre: [f64; 3], coef: Vec<f64>, s: &HorizonSettings) -> Result<Horizon, NoHorizon> {
    find_horizon_from_with(&mut GridSampler::new(g), centre, coef, s, &finder_nodes(s.n_theta, s.l_max))
}

fn find_horizon_from_with(sampler: &mut GridSampler, centre: [f64; 3], coef: Vec<f64>, s: &HorizonSettings, nodes: &[Node]) -> Result<Horizon, NoHorizon> {
    let (coef, max_theta, iterations) = newton_horizon(sampler, centre, coef, s, nodes)?;
    // the resolved residual can converge on a surface the expansion does not vanish on (under-resolved,
    // e.g. a pinched surface on a coarse grid): that is no horizon
    if max_theta > MAX_EXPANSION {
        return Err(NoHorizon::LargeExpansion);
    }
    horizon_of(sampler, centre, coef, s, max_theta, iterations)
}

/// The common horizon of several punctures (`punctures` in the grid's local coordinates, `mass` their
/// total mass): Newton's method from ellipsoids elongated along the line through the two punctures
/// farthest apart (no sphere: before a common horizon forms, the flow from a sphere would only cost
/// time). Near the critical separation the common horizon
/// is a strongly pinched peanut, which Newton does not reach from a sphere (for two equal Brill–Lindquist
/// holes at separation 0.7 M its waist is a quarter of its length); from an ellipsoid with half-length
/// about half the separation plus M/4 it converges in a few iterations.
pub fn find_common_horizon(g: &Z4cGrid, centre: [f64; 3], punctures: &[[f64; 3]], mass: f64, s: &HorizonSettings) -> Option<Horizon> {
    search_common_horizon(g, centre, punctures, mass, s).ok()
}

/// [`find_common_horizon`], which says why it found none (that a surface left the grid, if one of its starts did).
pub fn search_common_horizon(g: &Z4cGrid, centre: [f64; 3], punctures: &[[f64; 3]], mass: f64, s: &HorizonSettings) -> Result<Horizon, NoHorizon> {
    let rel: Vec<[f64; 3]> = punctures.iter().map(|p| [p[0] - centre[0], p[1] - centre[1], p[2] - centre[2]]).collect();
    let (mut best, mut axis) = (0.0, [0.0, 0.0, 1.0]);
    for i in 0..rel.len() {
        for j in i + 1..rel.len() {
            let d = [rel[i][0] - rel[j][0], rel[i][1] - rel[j][1], rel[i][2] - rel[j][2]];
            let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            if len > best {
                best = len;
                axis = [d[0] / len, d[1] / len, d[2] / len];
            }
        }
    }
    let ext = rel.iter().map(|p| (p[0] * axis[0] + p[1] * axis[1] + p[2] * axis[2]).abs()).fold(0.0, f64::max);
    // initial-data sizes first (a quarter of the mass beyond the punctures), then the larger coordinate
    // sizes of an evolution in the moving-puncture gauge (horizon radius ≈ M)
    let mut sampler = GridSampler::new(g);
    let nodes = finder_nodes(s.n_theta, s.l_max);
    let mut why: Option<NoHorizon> = None;
    for (da, b) in [(0.25, 0.25), (0.35, 0.4), (0.2, 0.15), (0.7, 0.8), (1.0, 1.1)] {
        let coef = ellipsoid_coefficients(axis, ext + da * mass, b * mass, s.l_max, s.n_theta);
        match find_horizon_from_with(&mut sampler, centre, coef, s, &nodes) {
            Ok(h) => return Ok(h),
            Err(w) => why = Some(why.map_or(w, |a| a.and(w))),
        }
    }
    Err(why.unwrap_or(NoHorizon::NotConverged))
}

/// The flow stage of [`find_horizon`].
fn find_horizon_flow(sampler: &mut GridSampler, centre: [f64; 3], r0: f64, s: &HorizonSettings, nodes: &[Node]) -> Result<Horizon, NoHorizon> {
    assert!(s.n_theta > s.l_max);
    let nc = (s.l_max + 1) * (s.l_max + 1);
    let mut coef = vec![0.0; nc];
    coef[0] = r0 * (4.0 * std::f64::consts::PI).sqrt(); // Y_00 = 1/√(4π)
    for it in 1..=s.max_iter {
        let Some((projs, max_theta)) = projections(sampler, centre, &coef, s.l_max, nodes) else {
            if std::env::var_os("ROEMER_HORIZON_DEBUG").is_some() { eprintln!("horizon it {it}: surface left the grid"); }
            return Err(if it == 1 { NoHorizon::StartOutside } else { NoHorizon::LeftGrid });
        };
        let rbar = coef[0] / (4.0 * std::f64::consts::PI).sqrt();
        // the part of Θ the surface can represent: its projection on the harmonics up to l_max
        let resolved = projs.iter().map(|p| p * p).sum::<f64>().sqrt() / (4.0 * std::f64::consts::PI).sqrt();
        if std::env::var_os("ROEMER_HORIZON_DEBUG").is_some() && (it < 10 || it % 100 == 0) {
            eprintln!("horizon it {it}: mean r {rbar:.6}, resolved Θ {resolved:.3e}, max |Θ| {max_theta:.3e}");
        }
        if resolved < s.tol {
            return horizon_of(sampler, centre, coef, s, max_theta, it);
        }
        let mut i = 0;
        for l in 0..=s.l_max {
            for _m in -(l as i64)..=(l as i64) {
                coef[i] -= s.step * rbar * rbar * projs[i] / (1.0 + (l * (l + 1)) as f64 / s.l_damp);
                i += 1;
            }
        }
        if !coef.iter().all(|c| c.is_finite()) {
            return Err(NoHorizon::NotConverged);
        }
        if coef[0] <= 0.0 {
            return Err(NoHorizon::Collapsed);
        }
    }
    // (it may shrink for ever without reaching zero: below a cell nothing is left of it)
    Err(if coef[0] / (4.0 * std::f64::consts::PI).sqrt() < sampler.g.h() { NoHorizon::Collapsed } else { NoHorizon::NotConverged })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::initial_data::punctures::{brill_lindquist, InitialLapse, Puncture};
    use crate::spacetime::z4c_grid::Z4cBoundary;

    /// Schwarzschild in isotropic coordinates (one Brill–Lindquist puncture, m = 1): the
    /// apparent horizon is the sphere r = m/2 and its irreducible mass is m. Found from a
    /// sphere twice as large; converges at 4th order in the grid spacing.
    /// The common horizon of two Brill–Lindquist holes close enough to have one (equal bare masses
    /// ½ + ½ at separation 1.2; a common horizon exists below about 1.53): found from outside, its
    /// irreducible mass between the sum of the bare masses' half and the total mass.
    /// Diagnostic: the mean expansion of spheres about the midpoint of two Brill–Lindquist holes
    /// (separation 0.8), against radius. Time-symmetric data: Θ > 0 outside the common horizon,
    /// Θ < 0 inside it (between it and the punctures).
    /// One puncture (m = 1) off the search centre: the horizon is the coordinate sphere of radius ½
    /// about the puncture, star-shaped about the centre; irreducible mass 1. Tests the expansion where
    /// the metric is not symmetric about the centre.
    #[test]
    #[ignore = "diagnostic"]
    fn off_centre_schwarzschild_horizon() {
        use crate::initial_data::punctures::{brill_lindquist, InitialLapse, Puncture};
        let (n, h) = (81, 0.03);
        let off = 0.5 * h;
        for shift in [0.0, 0.1, 0.2] {
            let mut g = Z4cGrid::new(n, h, crate::spacetime::z4c_grid::Z4cBoundary::Sommerfeld);
            g.fill_from_adm(brill_lindquist(vec![Puncture { mass: 1.0, position: [off, off, shift + off] }], InitialLapse::PreCollapsed));
            let s = HorizonSettings { l_max: 8, n_theta: 14, tol: 1e-6, step: 0.25, l_damp: 6.0, max_iter: 6000, ..Default::default() };
            let hz = find_horizon(&g, [off, off, off], 0.8, &s);
            println!("puncture at z = {shift}: {:?}", hz.as_ref().map(|h| (h.irreducible_mass, h.mean_radius, h.iterations)));
        }
    }

    #[test]
    #[ignore = "diagnostic"]
    fn brill_lindquist_expansion_of_spheres() {
        use crate::initial_data::punctures::{brill_lindquist, InitialLapse, Puncture};
        let (n, h) = (97, 0.03);
        let off = 0.5 * h;
        let mut g = Z4cGrid::new(n, h, crate::spacetime::z4c_grid::Z4cBoundary::Sommerfeld);
        g.fill_from_adm(brill_lindquist(vec![Puncture { mass: 0.5, position: [off, off, 0.4 + off] }, Puncture { mass: 0.5, position: [off, off, -0.4 + off] }], InitialLapse::PreCollapsed));
        let (mu, w) = gauss_legendre(12);
        for k in 0..12 {
            let r = 0.45 + 0.07 * k as f64;
            let coef = [r * (4.0 * std::f64::consts::PI).sqrt()];
            let mut sum = 0.0;
            let mut wsum = 0.0;
            let mut minmax = (f64::INFINITY, f64::NEG_INFINITY);
            for (&ct, &wk) in mu.iter().zip(&w) {
                for jph in 0..24 {
                    let ph = jph as f64 * std::f64::consts::PI / 12.0;
                    if let Some(v) = expansion(&GridSampler::new(&g), [off, off, off], &coef, 0, ct.acos(), ph, &real_ylm_all(0, ct.acos(), ph)) {
                        sum += wk * v;
                        wsum += wk;
                        minmax = (minmax.0.min(v), minmax.1.max(v));
                    }
                }
            }
            println!("r = {r:.2}: mean Θ {:+.4}, range [{:+.4}, {:+.4}]", sum / wsum, minmax.0, minmax.1);
        }
    }

    #[test]
    #[ignore = "validation, a few minutes"]
    fn brill_lindquist_common_horizon() {
        use crate::initial_data::punctures::{brill_lindquist, InitialLapse, Puncture};
        let (n, h) = (97, 0.03);
        let off = 0.5 * h; // keep the punctures off grid points
        // independent axisymmetric solutions (benchmarks/tools/bl_common_horizon.py: exact ψ, even
        // Legendre terms up to l = 8 as here, Newton) for r(pole), r(equator); none above ≈ 0.765
        // (= 1.532 in units of one hole's mass, as in the literature)
        let reference = [(0.25, 0.5764, 0.4452), (0.35, 0.5663, 0.1482), (0.38, 0.6189, 0.2213)];
        for (half_sep, pole, equator) in reference {
            let mut g = Z4cGrid::new(n, h, crate::spacetime::z4c_grid::Z4cBoundary::Sommerfeld);
            let p = [[off, off, half_sep + off], [off, off, -half_sep + off]];
            g.fill_from_adm(brill_lindquist(p.iter().map(|&position| Puncture { mass: 0.5, position }).collect(), InitialLapse::PreCollapsed));
            let s = HorizonSettings { l_max: 8, n_theta: 20, tol: 1e-7, ..Default::default() };
            let t0 = std::time::Instant::now();
            let hz = find_common_horizon(&g, [off, off, off], &p, 1.0, &s).expect("common horizon");
            let (rp, re) = (shape(&hz.coefficients, hz.l_max, 0.0, 0.0), shape(&hz.coefficients, hz.l_max, std::f64::consts::FRAC_PI_2, 0.0));
            println!("separation {}: M_irr {:.4}, r(pole) {rp:.4} (independent {pole}), r(equator) {re:.4} ({equator}), max|Θ| {:.3e}, {} Newton iterations, {:.0} s", 2.0 * half_sep, hz.irreducible_mass, hz.max_expansion, hz.iterations, t0.elapsed().as_secs_f64());
            assert!((rp - pole).abs() < 2e-3 && (re - equator).abs() < 2e-3, "separation {}: {rp} {re}", 2.0 * half_sep);
        }
    }



    /// Timing of the horizon observer's parts (roadmap 3v-f) at the resolutions of the R1 runs' finest levels,
    /// and every reported number written to `NR_HORIZON_TIMING_OUT` (if set) for comparisons of computational
    /// equivalence.
    #[test]
    #[ignore = "timing, a few minutes"]
    fn horizon_observer_timing() {
        use crate::initial_data::punctures::{BowenYork, BowenYorkData, InitialLapse};
        use std::fmt::Write;
        let mut dump = String::new();
        // wall-clock time, and the processor time of the whole process (Linux; the work, whatever the load)
        let cpu = || -> f64 {
            let stat = std::fs::read_to_string("/proc/self/stat").unwrap_or_default();
            let f: Vec<&str> = stat.rsplit(')').next().unwrap_or("").split_whitespace().collect();
            f.get(11..13).map_or(f64::NAN, |v| v.iter().map(|x| x.parse::<f64>().unwrap_or(f64::NAN)).sum::<f64>() / 100.0)
        };
        let c0 = std::cell::Cell::new(cpu());
        let time = |label: &str, t0: std::time::Instant| {
            let c = cpu();
            println!("{label:<52} {:8.3} s wall, {:8.2} s processor", t0.elapsed().as_secs_f64(), c - c0.get());
        };
        let start = |c0: &std::cell::Cell<f64>| {
            c0.set(cpu());
            std::time::Instant::now()
        };
        // one boosted Bowen–York puncture as in R1 (m = 0.483, P = 0.133), boxes of 45 and 89 points
        for (n, h) in [(45, 1.0 / 16.0), (89, 1.0 / 32.0)] {
            let pos = [0.31 * h, 0.27 * h, 0.23 * h];
            let data = BowenYorkData::solve(vec![BowenYork { mass: 0.483, position: pos, momentum: [0.0, 0.133, 0.0], spin: [0.0; 3] }], n, h, 1e-12).unwrap();
            let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            g.fill_from_adm(data.adm(InitialLapse::PreCollapsed));
            let hs = HorizonSettings { l_max: 6, n_theta: 14, tol: 1e-7, ..Default::default() };
            let t0 = start(&c0);
            let hz = find_horizon(&g, pos, 0.3 * 1.3, &hs).expect("horizon");
            time(&format!("h = 1/{}: find_horizon ({} iterations)", (1.0 / h) as i32, hz.iterations), t0);
            let t0 = start(&c0);
            let sp = horizon_spin(&g, &hz, hs.n_theta).unwrap();
            time("  horizon_spin", t0);
            let t0 = start(&c0);
            let _ = surface_nodes(&g, &hz, hs.n_theta).unwrap();
            time("  surface_nodes (part of horizon_akv)", t0);
            let t0 = start(&c0);
            let ak = horizon_akv(&g, &hz, hs.n_theta, hs.l_max, 4).unwrap();
            time("  horizon_akv", t0);
            writeln!(dump, "single h {h}: {:?} {:?} {:?} {:?} {:?}", hz.coefficients, hz.area, hz.mean_radius, hz.max_expansion, hz.iterations).unwrap();
            writeln!(dump, "  spin {:?} {:?} {:?}", sp.angular_momentum, sp.mass, sp.chi).unwrap();
            writeln!(dump, "  akv {:?} {:?} {:?} {:?} {:?}", ak.lambda, ak.angular_momentum, ak.axis, ak.mass_multipoles, ak.spin_multipoles).unwrap();
        }
        // a common horizon (two Brill–Lindquist holes of mass ½ at separation 0.7, l_max = 8) and a failing search
        // (separation 2: within the observer's max_separation of 3 total masses, no common horizon yet)
        let h = 1.0 / 32.0;
        let off = 0.5 * h;
        for (half_sep, n) in [(0.35, 97), (1.0, 129)] {
            let p = [[off, off, half_sep + off], [off, off, -half_sep + off]];
            let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            g.fill_from_adm(brill_lindquist(p.iter().map(|&position| Puncture { mass: 0.5, position }).collect(), InitialLapse::PreCollapsed));
            let hs = HorizonSettings { l_max: 8, n_theta: 18, tol: 1e-7, ..Default::default() };
            let t0 = start(&c0);
            let hz = find_common_horizon(&g, [off, off, off], &p, 1.0, &hs);
            time(&format!("common, separation {}: find_common_horizon ({})", 2.0 * half_sep, if hz.is_some() { "found" } else { "none" }), t0);
            if let Some(hz) = hz {
                let t0 = start(&c0);
                let warm = find_horizon_from(&g, [off, off, off], hz.coefficients.clone(), &hs).unwrap();
                time("  find_horizon_from the last surface", t0);
                let t0 = start(&c0);
                let sp = horizon_spin(&g, &hz, hs.n_theta).unwrap();
                time("  horizon_spin", t0);
                let t0 = start(&c0);
                let _ = surface_nodes(&g, &hz, hs.n_theta).unwrap();
                time("  surface_nodes (part of horizon_akv)", t0);
                let t0 = start(&c0);
                let ak = horizon_akv(&g, &hz, hs.n_theta, hs.l_max, 4).unwrap();
                time("  horizon_akv", t0);
                writeln!(dump, "common: {:?} {:?} {:?} {:?} {:?}", hz.coefficients, hz.area, hz.mean_radius, hz.max_expansion, hz.iterations).unwrap();
                writeln!(dump, "  warm {:?} {:?}", warm.coefficients, warm.area).unwrap();
                writeln!(dump, "  spin {:?} {:?} {:?}", sp.angular_momentum, sp.mass, sp.chi).unwrap();
                writeln!(dump, "  akv {:?} {:?} {:?} {:?} {:?}", ak.lambda, ak.angular_momentum, ak.axis, ak.mass_multipoles, ak.spin_multipoles).unwrap();
            }
        }
        if let Some(path) = std::env::var_os("NR_HORIZON_TIMING_OUT") {
            std::fs::write(path, dump).unwrap();
        }
    }

    /// [`real_ylm_all`] gives values computationally equivalent to those of [`real_ylm`] (the finder's results depend
    /// on it).
    #[test]
    fn all_real_harmonics_at_once_are_bit_identical() {
        for k in 0..200 {
            let (th, ph) = (0.0157 * k as f64, -3.1 + 0.0311 * k as f64);
            let all = real_ylm_all(10, th, ph);
            let mut i = 0;
            for l in 0..=10usize {
                for m in -(l as i64)..=(l as i64) {
                    assert_eq!(all[i].to_bits(), real_ylm(l, m, th, ph).to_bits(), "l {l} m {m} θ {th} φ {ph}");
                    i += 1;
                }
            }
        }
    }

    /// The analytic derivatives of the real harmonics agree with central differences of [`real_ylm`].
    #[test]
    fn real_harmonic_derivatives() {
        let (th, ph, d) = (0.7, 1.9, 1e-4);
        let y = real_ylm_derivs(6, th, ph);
        let mut i = 0;
        for l in 0..=6usize {
            for m in -(l as i64)..=(l as i64) {
                let f = |t: f64, p: f64| real_ylm(l, m, t, p);
                let fd = [
                    f(th, ph),
                    (f(th + d, ph) - f(th - d, ph)) / (2.0 * d),
                    (f(th, ph + d) - f(th, ph - d)) / (2.0 * d),
                    (f(th + d, ph) - 2.0 * f(th, ph) + f(th - d, ph)) / (d * d),
                    (f(th + d, ph + d) - f(th + d, ph - d) - f(th - d, ph + d) + f(th - d, ph - d)) / (4.0 * d * d),
                    (f(th, ph + d) - 2.0 * f(th, ph) + f(th, ph - d)) / (d * d),
                ];
                for q in 0..6 {
                    assert!((y[i][q] - fd[q]).abs() < 1e-6 * (1.0 + fd[q].abs()), "l {l} m {m} q {q}: {} vs {}", y[i][q], fd[q]);
                }
                i += 1;
            }
        }
    }

    /// Kerr in Kerr–Schild coordinates (mass `m`, spin `a` M along z, centred at `c`), seen in coordinates x'
    /// with x − c = A (x' − c): γ'_ij = A^k_i A^l_j γ_kl, K'_ij likewise. K_ij = (D_iβ_j + D_jβ_i)/2α of the
    /// stationary metric, its derivatives by 4th-order differences of the analytic functions (step 10⁻³).
    /// Lapse 1 and shift 0 are stored (the horizon diagnostics do not use them).
    fn kerr_schild(m: f64, a: f64, c: [f64; 3], amap: [[f64; 3]; 3]) -> impl Fn([f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) + Sync {
        // γ_ij and β_i (lower) in the original coordinates, relative to the hole
        let ks = move |x: [f64; 3]| -> ([f64; 6], [f64; 3], f64) {
            let rho2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
            let b = rho2 - a * a;
            let r2 = 0.5 * b + (0.25 * b * b + a * a * x[2] * x[2]).sqrt();
            let r = r2.sqrt();
            let hh = m * r * r2 / (r2 * r2 + a * a * x[2] * x[2]);
            let l = [(r * x[0] + a * x[1]) / (r2 + a * a), (r * x[1] - a * x[0]) / (r2 + a * a), x[2] / r];
            let gm: [f64; 6] = std::array::from_fn(|q| {
                let (i, j) = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)][q];
                (if i == j { 1.0 } else { 0.0 }) + 2.0 * hh * l[i] * l[j]
            });
            (gm, l.map(|v| 2.0 * hh * v), 1.0 / (1.0 + 2.0 * hh).sqrt())
        };
        move |xp: [f64; 3]| {
            let rel: [f64; 3] = std::array::from_fn(|i| xp[i] - c[i]);
            let x: [f64; 3] = std::array::from_fn(|i| (0..3).map(|k| amap[i][k] * rel[k]).sum());
            let (gm, beta, alpha) = ks(x);
            let d = 1e-3;
            let mut dg = [[0.0; 6]; 3];
            let mut db = [[0.0; 3]; 3];
            for k in 0..3 {
                let sh = |s: f64| {
                    let mut y = x;
                    y[k] += s;
                    ks(y)
                };
                let (p1, m1, p2, m2) = (sh(d), sh(-d), sh(2.0 * d), sh(-2.0 * d));
                for q in 0..6 {
                    dg[k][q] = (8.0 * (p1.0[q] - m1.0[q]) - (p2.0[q] - m2.0[q])) / (12.0 * d);
                }
                for q in 0..3 {
                    db[k][q] = (8.0 * (p1.1[q] - m1.1[q]) - (p2.1[q] - m2.1[q])) / (12.0 * d);
                }
            }
            let gi = crate::spacetime::z4c::inverse(&gm);
            let bu: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| gi[SYM[i][j]] * beta[j]).sum());
            let k: [f64; 6] = std::array::from_fn(|q| {
                let (i, j) = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)][q];
                let gb: f64 = (0..3).map(|l| bu[l] * 0.5 * (dg[j][SYM[l][i]] + dg[i][SYM[l][j]] - dg[l][SYM[i][j]])).sum();
                (db[i][j] + db[j][i] - 2.0 * gb) / (2.0 * alpha)
            });
            let tr = |t: &[f64; 6]| -> [f64; 6] {
                std::array::from_fn(|q| {
                    let (i, j) = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)][q];
                    (0..3).map(|kk| (0..3).map(|ll| amap[kk][i] * amap[ll][j] * t[SYM[kk][ll]]).sum::<f64>()).sum()
                })
            };
            (tr(&gm), tr(&k), 1.0, [0.0; 3])
        }
    }

    /// The horizon of [`kerr_schild`] data by Newton's method from the exact surface's Y_lm projection (an
    /// ellipsoid of revolution with semi-axes r₊ along the spin and √(r₊² + a²) across, mapped by A⁻¹).
    fn kerr_horizon(g: &Z4cGrid, c: [f64; 3], m: f64, a: f64, amap: [[f64; 3]; 3], hs: &HorizonSettings) -> Horizon {
        let rp = m + (m * m - a * a).sqrt();
        // radius of the mapped ellipsoid in direction n: x = A ρ n lies on the ellipsoid
        let nodes = quadrature_nodes(hs.n_theta);
        let mut coef = vec![0.0; (hs.l_max + 1) * (hs.l_max + 1)];
        for &(th, ph, w) in &nodes {
            let n = [th.sin() * ph.cos(), th.sin() * ph.sin(), th.cos()];
            let x: [f64; 3] = std::array::from_fn(|i| (0..3).map(|k| amap[i][k] * n[k]).sum());
            let r = 1.0 / ((x[0] * x[0] + x[1] * x[1]) / (rp * rp + a * a) + x[2] * x[2] / (rp * rp)).sqrt();
            let mut i = 0;
            for l in 0..=hs.l_max {
                for mm in -(l as i64)..=(l as i64) {
                    coef[i] += w * r * real_ylm(l, mm, th, ph);
                    i += 1;
                }
            }
        }
        find_horizon_from(g, c, coef, hs).expect("Kerr horizon")
    }

    /// The exact horizon multipoles of Kerr (mass m, spin a) with the definitions of [`HorizonAkv`], by 1D
    /// quadrature on the horizon (ζ̃ = cos θ in Boyer–Lindquist θ, dA = R² dζ̃ dφ, ²R = 2(r₊² + a²)(r₊² − 3a²ζ̃²)/ρ⁶,
    /// J_n through Im Ψ₂ = −m (3r₊²aζ̃ − a³ζ̃³)/ρ⁶ integrated by parts). These are not the field multipoles
    /// M(ia)ⁿ: for a = 0.6 M, M_2 = −0.3151 against −Ma² = −0.36 (Ashtekar et al. 2004 compare the two).
    fn kerr_horizon_multipoles(m: f64, a: f64, n_max: usize) -> (Vec<f64>, Vec<f64>) {
        let rp = m + (m * m - a * a).sqrt();
        let r2 = rp * rp + a * a;
        let rr = r2.sqrt();
        let (x, w) = gauss_legendre(200);
        let (mut mm, mut jj) = (vec![0.0; n_max + 1], vec![0.0; n_max + 1]);
        for (&z, &wk) in x.iter().zip(&w) {
            let rho2 = rp * rp + a * a * z * z;
            let ricci = 2.0 * r2 * (rp * rp - 3.0 * a * a * z * z) / rho2.powi(3);
            let im_psi2 = -m * (3.0 * rp * rp * a * z - a.powi(3) * z.powi(3)) / rho2.powi(3);
            for n in 0..=n_max {
                let (p, _) = legendre_and_derivative(n, z);
                // dA = R² dζ̃ dφ; J_n = −(Rⁿ⁺¹/4π) ∮ Im Ψ₂ P_n dA (equal to the K_ij φ^i s^j form, J_1 = J)
                mm[n] += wk * 2.0 * std::f64::consts::PI * r2 * m * rr.powi(n as i32) / (8.0 * std::f64::consts::PI) * ricci * p;
                jj[n] -= wk * 2.0 * std::f64::consts::PI * r2 * rr.powi(n as i32 + 1) / (4.0 * std::f64::consts::PI) * im_psi2 * p;
            }
        }
        (mm, jj)
    }

    /// Kerr (M = 1, a = 0.6) in Kerr–Schild coordinates set analytically on the grid: the AKV gives J = Ma and
    /// the horizon multipoles M_2, J_3, M_4 of the exact Kerr horizon (not the field multipoles −Ma², −Ma³),
    /// converging at about 4th order in the grid spacing.
    #[test]
    fn kerr_akv_spin_and_multipoles() {
        let (m, a) = (1.0, 0.6);
        let (me, je) = kerr_horizon_multipoles(m, a, 4);
        assert!((me[0] - 1.0).abs() < 1e-12 && (je[1] - m * a).abs() < 1e-12);
        let run = |n: usize| {
            let half = 2.8;
            let h = 2.0 * half / (n - 1) as f64;
            let c = [0.31 * h, 0.27 * h, 0.23 * h];
            let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            g.fill_from_adm(kerr_schild(m, a, c, [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]));
            let hs = HorizonSettings { l_max: 8, n_theta: 18, tol: 1e-6, ..Default::default() };
            let hz = kerr_horizon(&g, c, m, a, [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], &hs);
            (horizon_spin(&g, &hz, 18).unwrap(), horizon_akv(&g, &hz, 18, 8, 4).unwrap())
        };
        let (sa, aa) = run(53);
        let (sb, ab) = run(79);
        let err = |x: &HorizonAkv| [x.angular_momentum - m * a, x.mass_multipoles[2] - me[2], x.spin_multipoles[3] - je[3], x.mass_multipoles[4] - me[4]];
        let (ea, eb) = (err(&aa), err(&ab));
        let order: Vec<f64> = ea.iter().zip(&eb).map(|(x, y)| (x.abs() / y.abs()).ln() / 1.5f64.ln()).collect();
        println!("Kerr a = 0.6, h = 0.108 → 0.072: J_akv {:.7} → {:.7} (J_z coordinate {:.7}), lambda {:?} → {:?}", aa.angular_momentum, ab.angular_momentum, sb.angular_momentum[2], aa.lambda, ab.lambda);
        println!("  M_2 {:.7} → {:.7} (exact {:.7}), J_3 {:.7} → {:.7} ({:.7}), M_4 {:.6} → {:.6} ({:.6}); errors {ea:?} → {eb:?}, orders {order:.2?}",
            aa.mass_multipoles[2], ab.mass_multipoles[2], me[2], aa.spin_multipoles[3], ab.spin_multipoles[3], je[3], aa.mass_multipoles[4], ab.mass_multipoles[4], me[4]);
        let _ = sa;
        assert!(eb[0].abs() < 2e-6 && eb[1].abs() < 1e-5 && eb[2].abs() < 2e-5 && eb[3].abs() < 2e-4, "errors {eb:?}");
        for k in 0..4 {
            assert!(eb[k].abs() < ea[k].abs(), "error {k} grows: {ea:?} → {eb:?}");
        }
        // J_3 and M_4 converge at about the 4th order (measured 3.5, 4.1); J and M_2 (errors near 10⁻⁶, the
        // finder's tolerance) only fall
        assert!(order[2] > 3.0 && order[3] > 3.5, "orders of J_3 and M_4 {:.2}, {:.2}, expected 4", order[2], order[3]);
        assert!((ab.angular_momentum - sb.angular_momentum[2]).abs() < 1e-6);
        assert!(ab.lambda[0].abs() < 1e-5 && ab.lambda[1] > 0.02, "lambda {:?}", ab.lambda);
        assert!(ab.axis[2] > 0.999999);
        for n in [1, 3] {
            assert!(ab.mass_multipoles[n].abs() < 1e-5 && ab.spin_multipoles[n + 1].abs() < 1e-5);
        }
    }

    /// The same Kerr hole in sheared and stretched coordinates (x − c = A (x' − c), A = [[1, 0, 0.3], [0, 1, 0],
    /// [0, 0, 1.2]]): the coordinate rotation vectors are no longer Killing and the coordinate angular momentum
    /// tips over (J_x ≈ −0.09), while the AKV keeps J = Ma, λ ≈ 0 and the multipoles of the plain case (with the
    /// basis and surface at l = 10; at l = 6 the error in J is 8e-5, at l = 10 below 1e-5).
    #[test]
    fn kerr_akv_in_distorted_coordinates() {
        let (m, a) = (1.0, 0.6);
        let (me, je) = kerr_horizon_multipoles(m, a, 4);
        let amap = [[1.0, 0.0, 0.3], [0.0, 1.0, 0.0], [0.0, 0.0, 1.2]];
        let n = 53;
        let h = 5.6 / (n - 1) as f64;
        let c = [0.31 * h, 0.27 * h, 0.23 * h];
        let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
        g.fill_from_adm(kerr_schild(m, a, c, amap));
        let hs = HorizonSettings { l_max: 10, n_theta: 22, tol: 1e-6, ..Default::default() };
        let hz = kerr_horizon(&g, c, m, a, amap, &hs);
        let sp = horizon_spin(&g, &hz, 22).unwrap();
        let ak = horizon_akv(&g, &hz, 22, 10, 4).unwrap();
        let jc = sp.angular_momentum;
        let jc_norm = (jc[0] * jc[0] + jc[1] * jc[1] + jc[2] * jc[2]).sqrt();
        println!("sheared Kerr: J_coord {jc:?} (|J| {jc_norm:.5}), J_akv {:.7}, lambda {:?}, M_2 {:.7} ({:.7}), J_3 {:.7} ({:.7}), M_4 {:.6} ({:.6})",
            ak.angular_momentum, ak.lambda, ak.mass_multipoles[2], me[2], ak.spin_multipoles[3], je[3], ak.mass_multipoles[4], me[4]);
        assert!(jc[0].abs() > 0.05 && (jc_norm - m * a).abs() > 5e-3, "the coordinate J should be off here: {jc:?}");
        assert!((ak.angular_momentum - m * a).abs() < 1e-5, "J_akv {}", ak.angular_momentum);
        assert!(ak.lambda[0].abs() < 1e-4, "lambda {:?}", ak.lambda);
        assert!((ak.mass_multipoles[2] - me[2]).abs() < 2e-5 && (ak.spin_multipoles[3] - je[3]).abs() < 5e-5 && (ak.mass_multipoles[4] - me[4]).abs() < 1e-3);
    }

    /// The centroid of a horizon found about a point 0.3 M away from the puncture is the puncture (to a small
    /// fraction of the spacing): the search and the excision of a refined star run follow a black hole that drifts.
    #[test]
    fn the_centroid_of_an_off_centre_horizon_is_the_puncture() {
        let (n, half) = (61, 1.5);
        let h = 2.0 * half / (n - 1) as f64;
        let c = [0.2 + 0.3 * h, -0.15 + 0.2 * h, 0.1 * h];
        let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
        g.fill_from_adm(brill_lindquist(vec![Puncture { mass: 1.0, position: c }], InitialLapse::One));
        let hz = find_horizon(&g, [0.0; 3], 0.6, &HorizonSettings { l_max: 6, n_theta: 14, tol: 1e-7, ..Default::default() }).expect("horizon");
        let x = hz.centroid();
        let d = ((x[0] - c[0]).powi(2) + (x[1] - c[1]).powi(2) + (x[2] - c[2]).powi(2)).sqrt();
        println!("off-centre horizon: M_irr {:.5}, centroid {x:?} against the puncture {c:?}: {d:.2e}", hz.irreducible_mass);
        assert!(d < 0.05 * h, "{d}");
        assert!((hz.irreducible_mass - 1.0).abs() < 5e-3);
    }

    #[test]
    fn schwarzschild_horizon_mass() {
        let run = |n: usize| {
            let half = 2.0;
            let h = 2.0 * half / (n - 1) as f64;
            let c = [0.3 * h, 0.2 * h, 0.1 * h];
            let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            g.fill_from_adm(brill_lindquist(vec![Puncture { mass: 1.0, position: c }], InitialLapse::One));
            find_horizon(&g, c, 1.0, &HorizonSettings { l_max: 4, n_theta: 8, tol: 1e-7, ..Default::default() }).expect("horizon")
        };
        let (a, b) = (run(41), run(81));
        println!("Schwarzschild horizon: M_irr {:.6} → {:.6}, radius {:.5} → {:.5}, residual max|Θ| {:.1e} → {:.1e}, {} / {} iterations",
            a.irreducible_mass, b.irreducible_mass, a.mean_radius, b.mean_radius, a.max_expansion, b.max_expansion, a.iterations, b.iterations);
        assert!((b.irreducible_mass - 1.0).abs() < 1e-3, "M_irr {}", b.irreducible_mass);
        // the spacing halves (n = 41 → 81): the error of M_irr falls at the 4th order of the finite differences
        // (measured 3.9: 5.1e-4 → 3.3e-5)
        let order = ((a.irreducible_mass - 1.0).abs() / (b.irreducible_mass - 1.0).abs()).log2();
        println!("Schwarzschild horizon: order of M_irr {order:.2} (expected 4)");
        assert!(order > 3.5, "order of M_irr {order:.2}, expected 4");
        assert!((b.mean_radius - 0.5).abs() < 2e-3, "radius {}", b.mean_radius);
    }

    /// The AKVs of Schwarzschild (one Brill–Lindquist puncture, m = 1, off the grid points): the three l = 1
    /// modes are Killing (λ → 0), ∮ ²R dA = 8π (Gauss–Bonnet, M_0 = M_H = 1), and the higher multipoles and the
    /// spin vanish, all converging with resolution.
    #[test]
    fn schwarzschild_akv_and_multipoles() {
        let run = |n: usize| {
            let half = 2.0;
            let h = 2.0 * half / (n - 1) as f64;
            let c = [0.3 * h, 0.2 * h, 0.1 * h];
            let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            g.fill_from_adm(brill_lindquist(vec![Puncture { mass: 1.0, position: c }], InitialLapse::One));
            let hz = find_horizon(&g, c, 1.0, &HorizonSettings { l_max: 4, n_theta: 8, tol: 1e-7, ..Default::default() }).expect("horizon");
            let ak = horizon_akv(&g, &hz, 12, 4, 4).unwrap();
            let gb: f64 = surface_nodes(&g, &hz, 12).unwrap().iter().map(|n| n.da * n.ricci_scalar).sum::<f64>() / (8.0 * std::f64::consts::PI);
            (ak, gb)
        };
        let (a, ga) = run(41);
        let (b, gb) = run(81);
        println!("Schwarzschild AKV: lambda {:?} → {:?}; ∮R dA/8π {ga:.7} → {gb:.7}; J {:.2e} → {:.2e}\n  M_n {:?} → {:?}\n  J_n {:?} → {:?}",
            a.lambda, b.lambda, a.angular_momentum, b.angular_momentum, a.mass_multipoles, b.mass_multipoles, a.spin_multipoles, b.spin_multipoles);
        let worst = |x: &HorizonAkv| x.lambda.iter().fold(0.0f64, |m, v| m.max(v.abs()));
        assert!(worst(&b) < 1e-4 && worst(&b) < worst(&a), "lambda {:?}", b.lambda);
        assert!((gb - 1.0).abs() < 1e-4 && (gb - 1.0).abs() < (ga - 1.0).abs());
        assert!((b.mass_multipoles[0] - 1.0).abs() < 1e-3);
        // the higher multipoles vanish at 4th order (M_4: 1.8e-2 → 1.1e-3)
        for n in 1..=4 {
            assert!(b.mass_multipoles[n].abs() < 2e-3 && b.mass_multipoles[n].abs() < a.mass_multipoles[n].abs(), "M_{n} = {}", b.mass_multipoles[n]);
            assert!(b.spin_multipoles[n].abs() < 1e-10, "J_{n} = {}", b.spin_multipoles[n]);
        }
    }

    /// The spin of the horizon of a spinning Bowen–York puncture (S = 0.2 about z, mass parameter 1) equals the
    /// spin put in, converging with resolution; the Christodoulou mass exceeds the irreducible one.
    #[test]
    fn horizon_spin_of_a_bowen_york_puncture() {
        use crate::initial_data::punctures::{BowenYork, BowenYorkData, InitialLapse};
        let run = |n: usize| {
            let half = 3.0;
            let h = 2.0 * half / (n - 1) as f64;
            let pos = [0.31 * h, 0.27 * h, 0.23 * h];
            let data = BowenYorkData::solve(vec![BowenYork { mass: 1.0, position: pos, momentum: [0.0; 3], spin: [0.0, 0.0, 0.2] }], n, h, 1e-12).unwrap();
            let mut g = Z4cGrid::new(n, h, crate::spacetime::z4c_grid::Z4cBoundary::Sommerfeld);
            g.fill_from_adm(data.adm(InitialLapse::PreCollapsed));
            let hs = HorizonSettings { l_max: 6, n_theta: 14, tol: 1e-7, ..Default::default() };
            let hz = find_horizon(&g, pos, 0.8, &hs).expect("horizon");
            let sp = horizon_spin(&g, &hz, 16).unwrap();
            let ak = horizon_akv(&g, &hz, 16, 6, 4).unwrap();
            (sp, hz.irreducible_mass, ak)
        };
        let (a, _, aa) = run(49);
        let (b, mi, ab) = run(97);
        println!("Bowen–York S = 0.2: J = {:?} → {:?}; M_irr {mi:.5}, M_H {:.5}, chi {:.4}", a.angular_momentum, b.angular_momentum, b.mass, b.chi);
        println!("  AKV: J {:.7} → {:.7}, lambda {:?} → {:?}, axis {:?}", aa.angular_momentum, ab.angular_momentum, aa.lambda, ab.lambda, ab.axis);
        println!("  M_n {:?} → {:?}\n  J_n {:?} → {:?}", aa.mass_multipoles, ab.mass_multipoles, aa.spin_multipoles, ab.spin_multipoles);
        // the AKV's J equals the spin put in and the coordinate J_z (axisymmetric data in adapted coordinates)
        assert!((ab.angular_momentum - 0.2).abs() < 2e-5, "J_akv = {}", ab.angular_momentum);
        assert!((ab.angular_momentum - b.angular_momentum[2]).abs() < 2e-5);
        assert!((ab.angular_momentum - 0.2).abs() < (aa.angular_momentum - 0.2).abs().max(1e-6));
        assert!(ab.axis[2] > 0.9999, "axis {:?}", ab.axis);
        // χ = 0.19: the three l = 1 eigenvalues are all ~1e-4, within their numerical error (AKV_DEGENERACY)
        assert!(ab.lambda.iter().all(|l| l.abs() < 1e-3), "lambda {:?}", ab.lambda);
        assert!((ab.spin_multipoles[1] - ab.angular_momentum).abs() < 1e-12);
        assert!((ab.mass_multipoles[0] - ab.mass).abs() < 1e-3);
        assert!((b.angular_momentum[2] - 0.2).abs() < (a.angular_momentum[2] - 0.2).abs().max(1e-4));
        assert!((b.angular_momentum[2] - 0.2).abs() < 2e-3, "J_z = {}", b.angular_momentum[2]);
        assert!(b.angular_momentum[0].abs() < 1e-3 && b.angular_momentum[1].abs() < 1e-3);
        assert!(b.mass > mi);
    }

    const ONE: [[f64; 3]; 3] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

    /// The horizon of a hole of mass 1 at `off` cells from a grid point, with `cells` cells to its radius, and the relative error of its
    /// irreducible mass: Schwarzschild in isotropic coordinates (`spin` None) or Kerr in Kerr–Schild coordinates.
    fn coarse(spin: Option<f64>, cells: f64, off: [f64; 3]) -> Option<(Horizon, f64, f64)> {
        let rp = spin.map_or(0.5, |a| 1.0 + (1.0 - a * a).sqrt());
        let radius = rp * (1.0 + 0.35 * (spin.unwrap_or(0.0) / rp).powi(2));
        let h = radius / cells;
        let c = off.map(|o| o * h);
        let mut g = Z4cGrid::new(2 * (1.6 * cells + 7.0) as usize + 1, h, Z4cBoundary::Sommerfeld);
        match spin {
            None => g.fill_from_adm(brill_lindquist(vec![Puncture { mass: 1.0, position: c }], InitialLapse::One)),
            Some(a) => g.fill_from_adm(kerr_schild(1.0, a, c, ONE)),
        }
        let exact = if spin.is_none() { 1.0 } else { (0.5 * rp).sqrt() };
        let z = find_horizon(&g, c, 1.3 * radius, &HorizonSettings { l_max: 6, n_theta: 14, tol: 1e-7, ..Default::default() })?;
        let error = z.irreducible_mass / exact - 1.0;
        Some((z, h, error))
    }

    /// What [`MIN_CELLS`] and [`LARGE_EXPANSION`] rest on: known horizons read with 2.7 to 10.7 cells to the radius, at three places
    /// between the grid points.
    #[test]
    fn what_a_coarse_grid_does_to_a_horizon() {
        for spin in [None, Some(0.0), Some(0.6), Some(0.9)] {
            for cells in [2.7, 4.0, 5.3, 8.0, 10.7] {
                let (mut error, mut left, mut lost) = (0.0f64, 0.0f64, 0);
                for off in [[0.31, 0.27, 0.23], [0.5, 0.5, 0.5], [0.05, 0.02, 0.45]] {
                    let Some((z, h, e)) = coarse(spin, cells, off) else {
                        lost += 1;
                        continue;
                    };
                    (error, left) = (error.max(e.abs()), left.max(z.scaled_expansion()));
                    assert_eq!(z.cells(h) < MIN_CELLS, cells < MIN_CELLS, "{spin:?}, {cells} cells: {}", z.cells(h));
                    assert!(cells < MIN_CELLS || !z.keeps_expansion(), "{spin:?}, {cells} cells");
                }
                println!("spin {spin:?}, {cells} cells: M_irr wrong by {error:.1e}, largest expansion x 2 M_irr {left:.1e}, not found {lost} of 3");
                assert!(cells < MIN_CELLS || (lost == 0 && error < 1e-2), "{spin:?}, {cells} cells: {error}");
                assert!(cells < 8.0 || error < 1e-3, "{spin:?}, {cells} cells: {error}");
            }
        }
        // the surface that is found where the horizon has 2.7 cells is another one, and says so
        let (z, _, error) = coarse(None, 2.7, [0.5; 3]).unwrap();
        assert!(z.keeps_expansion() && z.mean_radius < 0.4 && error.abs() > 5e-3, "{} {} {error}", z.scaled_expansion(), z.mean_radius);
    }

    /// A common horizon that is not far from round is not taken for a bad surface.
    #[test]
    fn a_common_horizon_keeps_no_large_expansion() {
        let h = 0.05;
        let c = [0.31 * h, 0.27 * h, 0.23 * h];
        let p = [0.2, -0.2].map(|z| [c[0], c[1], c[2] + z]);
        let mut g = Z4cGrid::new(49, h, Z4cBoundary::Sommerfeld);
        g.fill_from_adm(brill_lindquist(p.iter().map(|&position| Puncture { mass: 0.5, position }).collect(), InitialLapse::One));
        let z = find_common_horizon(&g, c, &p, 1.0, &HorizonSettings { l_max: 6, n_theta: 14, tol: 1e-7, ..Default::default() }).unwrap();
        println!("common horizon at separation 0.4: {:.1} cells, largest expansion x 2 M_irr {:.1e}", z.cells(h), z.scaled_expansion());
        assert!(!z.keeps_expansion());
    }
}
