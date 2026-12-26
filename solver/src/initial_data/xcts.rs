//! Initial data in the extended conformal thin-sandwich (XCTS) formulation.
//!
//! # The equations
//!
//! Pfeiffer & York 2003 (gr-qc/0207095); notation of Baumgarte & Shapiro, *Numerical Relativity*, §3.3.
//! The physical metric is γ_ij = ψ⁴ γ̄_ij. Free data: the conformal metric γ̄_ij, its time derivative
//! ū_ij = ∂_t γ̄_ij (trace-free), the mean curvature K and ∂_t K, and the matter's energy density ρ, stress
//! trace S and momentum density S_i (seen by the normal observers). Unknowns: the conformal factor ψ, the
//! lapse in the combination η = αψ, and the shift β^i, from
//! ```text
//!   ∇̄²ψ − R̄ψ/8 − K²ψ⁵/12 + ψ⁻⁷ Ā_ijĀ^ij/8 = −2πψ⁵ρ
//!   ∇̄²η − η [R̄/8 + 5ψ⁴K²/12 + 7ψ⁻⁸Ā_ijĀ^ij/8 + 2πψ⁴(ρ + 2S)] = −ψ⁵(∂_tK − β^k∂_kK)
//!   (Δ̄_Lβ)^i − (L̄β − ū)^ij ∂_j ln ᾱ = D̄_jū^ij + (η/ψ) γ̄^ij [4/3 ∂_jK + 16π S_j]
//! ```
//! with ᾱ = αψ⁻⁶ = ηψ⁻⁷, (L̄β)^ij = D̄^iβ^j + D̄^jβ^i − ⅔γ̄^ij D̄_kβ^k, Δ̄_L its divergence and
//! Ā^ij = (L̄β − ū)^ij / (2ᾱ) (indices of barred quantities moved with γ̄). The data are then
//! γ_ij = ψ⁴γ̄_ij, K_ij = ψ⁻²Ā_ij + ⅓γ_ijK, α = η/ψ, β^i.
//!
//! # Discretisation
//!
//! The software's 4th-order finite differences on an n³ grid (5-point centred stencils, mixed derivatives as
//! products of first-derivative stencils); unknowns at the points `[2, n−2)³`, the two outermost layers hold
//! Dirichlet values, as in [`crate::initial_data::poisson`]. For a curved conformal metric the operators are expanded,
//! ∇̄²ψ = γ̄^jk∂_j∂_kψ − Γ̄^k∂_kψ and Δ̄_Lβ = γ̄^jk∂_j∂_kβ^i + ⅓γ̄^ik∂_k∂_jβ^j + C^ik_l∂_kβ^l + Z^i_lβ^l
//! (from Δ̄_Lβ^i = D̄^jD̄_jβ^i + ⅓D̄^iD̄_jβ^j + R̄^i_jβ^j), with the coefficients C, Z, Γ̄ and R̄ from 4th-order
//! differences of γ̄ on a grid extended by four ghost layers (the free data are functions of position, so
//! they can be sampled there). The principal parts thus use the compact second-derivative stencils.
//!
//! # Solver
//!
//! Newton–Raphson on the coupled system for (u, v, β), five unknowns per point. The Jacobian is applied
//! exactly, matrix-free, by evaluating the residual in dual numbers (value and directional derivative),
//! and each linear step is solved by BiCGSTAB, right-preconditioned with one multigrid V-cycle of the
//! Laplacian per component ([`crate::initial_data::multigrid`], the preconditioner of the Poisson solver). Its dot
//! products are summed in a fixed order ([`crate::initial_data::poisson::dot`]), so that the solution has the same bits
//! on any number of threads. Outer boundary
//! (asymptotic flatness): ψ → 1, αψ → 1, β → Ω × r. On the coarsest grid the two boundary layers take the
//! far-field solution of the current sources, updated every Newton iteration (lagged by one iteration):
//! for ψ and η the monopole and dipole of the free-space Green's function, for β the monopole of the
//! vector Laplacian's (the Kelvin solution, β^i = −(7F^i + n^i n·F)/(32πr)). A refinement box takes its
//! boundary values from its parent instead (see [`crate::run::runner`]), as the Bowen–York solve does.
//!
//! # Black holes: punctures
//!
//! Black holes are punctures: ψ = 1 + Σ_a m_a/(2r_a) + u and η = 1 + Σ_a α_p m_a/(2r_a) + v with u, v
//! regular, so the lapse at every puncture is α → α_p (`lapse_at_puncture`, between 0 and 1; 0 is the
//! default and makes α vanish there like a pre-collapsed lapse). The extrinsic curvature carries the
//! analytic Bowen–York part of each hole, Ā^ij = Σ_a Ā^ij_BY,a + (L̄β − ū)^ij/(2ᾱ): the Bowen–York part is
//! trace-free and divergence-free in the flat conformal metric, so it carries the holes' momenta P and
//! spins S exactly and drops out of the shift equation. This is a relaxation of the pure puncture
//! thin-sandwich problem, which Hannam, Evans, Cook & Baumgarte (Phys. Rev. D 68, 064003, 2003) showed to
//! need one: with the weight 1/(2ᾱ) ∝ ψ⁷/η singular at a puncture, quasi-equilibrium slices that avoid the
//! singularities and are connected by an everywhere positive lapse cannot be had. Punctures need a flat conformal metric. With K = 0,
//! ū = 0 and no matter near the holes (the run-file data), β = Ω × r solves the shift equation exactly and
//! ψ is the Bowen–York puncture solution of [`crate::initial_data::punctures`]; the lapse is the XCTS (maximal-slicing,
//! ∂_tK = 0) lapse.
//!
//! # Matter
//!
//! [`XctsMatter`] supplies ρ, S and S_i at each point, optionally scaled by a power of ψ (the conformal
//! rescaling ρ = ψ⁻ᵖρ̂ that some matter models use). [`TovMatter`] is a TOV star.
#![allow(clippy::needless_range_loop)] // tensor-index loops read as the equations do

use crate::spacetime::boundary::coord;
use crate::initial_data::multigrid::VCycle;
use crate::initial_data::poisson::dot;
use crate::initial_data::punctures::{bowen_york_curvature, BowenYork};
use crate::spacetime::z4c::{inverse, sym6, SYM6};
use rayon::prelude::*;
use std::f64::consts::PI;
use std::ops::{Add, Div, Mul, Neg, Sub};

/// Width of the Dirichlet layer (reach of the 4th-order stencils).
const DIRICHLET: usize = 2;

// ---------------------------------------------------------------------------------------------------------
// Numbers and dual numbers (for the exact Jacobian-vector product)
// ---------------------------------------------------------------------------------------------------------

trait Num:
    Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + Div<Output = Self> + Neg<Output = Self> + Add<f64, Output = Self> + Mul<f64, Output = Self>
{
    fn c(v: f64) -> Self;
    fn powi(self, n: i32) -> Self;
}

impl Num for f64 {
    fn c(v: f64) -> Self {
        v
    }
    fn powi(self, n: i32) -> Self {
        f64::powi(self, n)
    }
}

/// A value and its derivative along one direction.
#[derive(Clone, Copy, Debug)]
struct Dual {
    v: f64,
    d: f64,
}

impl Add for Dual {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Dual { v: self.v + o.v, d: self.d + o.d }
    }
}
impl Sub for Dual {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        Dual { v: self.v - o.v, d: self.d - o.d }
    }
}
impl Mul for Dual {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        Dual { v: self.v * o.v, d: self.d * o.v + self.v * o.d }
    }
}
impl Div for Dual {
    type Output = Self;
    fn div(self, o: Self) -> Self {
        Dual { v: self.v / o.v, d: (self.d * o.v - self.v * o.d) / (o.v * o.v) }
    }
}
impl Neg for Dual {
    type Output = Self;
    fn neg(self) -> Self {
        Dual { v: -self.v, d: -self.d }
    }
}
impl Add<f64> for Dual {
    type Output = Self;
    fn add(self, o: f64) -> Self {
        Dual { v: self.v + o, d: self.d }
    }
}
impl Mul<f64> for Dual {
    type Output = Self;
    fn mul(self, o: f64) -> Self {
        Dual { v: self.v * o, d: self.d * o }
    }
}
impl Num for Dual {
    fn c(v: f64) -> Self {
        Dual { v, d: 0.0 }
    }
    fn powi(self, n: i32) -> Self {
        Dual { v: self.v.powi(n), d: n as f64 * self.v.powi(n - 1) * self.d }
    }
}

// ---------------------------------------------------------------------------------------------------------
// The problem
// ---------------------------------------------------------------------------------------------------------

/// A field of the free data: a function of the (global) position.
pub type ScalarFn<'a> = &'a (dyn Fn([f64; 3]) -> f64 + Sync);

/// A symmetric tensor field (xx, xy, xz, yy, yz, zz) of the free data.
pub type TensorField<'a> = &'a (dyn Fn([f64; 3]) -> [f64; 6] + Sync);
/// Values of the unknowns' regular parts (u, v, β^x, β^y, β^z) at a position, or none.
pub type RegularField<'a> = &'a (dyn Fn([f64; 3]) -> Option<[f64; 5]> + Sync);

/// Matter sources for the XCTS equations: ρ, S = γ^ij S_ij and S_i (covariant), as measured by the normal
/// observers, at a position, as ψ^p times these: the solver uses ρ = ψ⁻ᵖ ρ̂ etc. with p = [`psi_power`]
/// (0: the values are the physical ones; 8, say, for the conformally rescaled ρ̂ = ψ⁸ρ of the uniqueness
/// arguments). Fluids and fields (TOV stars now, boson stars later) implement it.
///
/// [`psi_power`]: XctsMatter::psi_power
pub trait XctsMatter: Sync {
    /// [ρ̂, Ŝ, Ŝ_x, Ŝ_y, Ŝ_z] at the global position `x`.
    fn sources(&self, x: [f64; 3]) -> [f64; 5];
    /// p in ρ = ψ⁻ᵖ ρ̂ (the same for S and S_i).
    fn psi_power(&self) -> i32 {
        0
    }
}

/// A static TOV star centred on the origin as the matter of an XCTS solve: ρ = ρ₀(1 + ε), S = 3p, S_i = 0,
/// as functions of the isotropic radius, times ψ⁸ of the star itself (p = 8). With the physical values (p = 0) the
/// equation for ψ has two solutions, and for a compact star the solver finds the other one: a star of the same density
/// and another mass. With ψ⁸ρ given there is one.
pub struct TovMatter<'a>(pub &'a crate::hydro::fluid3d::Tov);

impl XctsMatter for TovMatter<'_> {
    fn sources(&self, x: [f64; 3]) -> [f64; 5] {
        let (metric, q) = self.0.at(x);
        let (rho0, p) = (q[0], q[4]);
        // γ_xx = ψ⁴ in isotropic coordinates
        let psi8 = metric.0[0] * metric.0[0];
        [psi8 * self.0.energy_density(rho0, p), psi8 * 3.0 * p, 0.0, 0.0, 0.0]
    }
    fn psi_power(&self) -> i32 {
        8
    }
}

/// The free data and the objects of an XCTS problem. Every field is a function of the global position;
/// left out, a field takes its default: a flat conformal metric, ū_ij = 0, K = 0, ∂_tK = 0, no matter.
#[derive(Default)]
pub struct XctsProblem<'a> {
    /// γ̄_ij. Must be flat (left out) when there are black holes.
    pub conformal_metric: Option<TensorField<'a>>,
    /// ū_ij = ∂_tγ̄_ij (lower indices, trace-free with respect to γ̄).
    pub conformal_metric_dot: Option<TensorField<'a>>,
    /// K, the mean curvature.
    pub mean_curvature: Option<ScalarFn<'a>>,
    /// ∂_tK.
    pub mean_curvature_dot: Option<ScalarFn<'a>>,
    pub matter: Option<&'a dyn XctsMatter>,
    /// Black holes as punctures with Bowen–York momentum and spin (global positions).
    pub black_holes: Vec<BowenYork>,
    /// Lapse at the punctures, 0 ≤ α_p ≤ 1 (see the module documentation).
    pub lapse_at_puncture: f64,
    /// Angular velocity of the frame: β → Ω × r at the outer boundary (corotation); zero for an inertial frame.
    pub omega: [f64; 3],
}

/// The grid of a solve and its boundary values.
pub struct XctsGrid<'a> {
    /// Points per side and spacing.
    pub n: usize,
    pub h: f64,
    /// Global position of the grid's centre (grid-centred coordinates, as [`crate::spacetime::z4c_grid::Z4cGrid`]).
    pub origin: [f64; 3],
    /// Dirichlet values of the regular parts on the two outermost layers (e.g. from a parent level); None:
    /// the far-field solution of the sources, updated as the solve goes on.
    pub boundary: Option<RegularField<'a>>,
    /// Points inside the grid whose regular parts are held at given values (Some): an excised region with known
    /// data, e.g. the interior of a black hole in a test against an exact solution.
    pub fixed: Option<RegularField<'a>>,
    /// Initial guess of the regular parts (else u = v = 0, β = Ω × r).
    pub initial: Option<RegularField<'a>>,
}

impl<'a> XctsGrid<'a> {
    /// A grid of n³ points of spacing h centred on `origin`, with far-field boundary values.
    pub fn new(n: usize, h: f64, origin: [f64; 3]) -> Self {
        Self { n, h, origin, boundary: None, fixed: None, initial: None }
    }
}

/// Settings of the Newton–Krylov solve.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct XctsOptions {
    /// Stop when the largest Newton update (and boundary change) is below this.
    pub tolerance: f64,
    pub max_newton: usize,
    /// Relative residual of each linear (BiCGSTAB) solve.
    pub linear_tolerance: f64,
    pub max_linear: usize,
}

impl Default for XctsOptions {
    fn default() -> Self {
        Self { tolerance: 1e-10, max_newton: 40, linear_tolerance: 1e-6, max_linear: 400 }
    }
}

// ---------------------------------------------------------------------------------------------------------
// Background: everything the residual needs that does not depend on the unknowns
// ---------------------------------------------------------------------------------------------------------

/// The conformal geometry at one point: γ̄_ij, γ̄^ij, Γ̄^k = γ̄^ijΓ̄^k_ij, R̄, and the coefficients of L̄β
/// (E^ij_l: (L̄β)^ij = γ̄^ik∂_kβ^j + γ̄^jk∂_kβ^i − ⅔γ̄^ij∂_kβ^k + E^ij_lβ^l) and of Δ̄_L (C^ik_l, Z^i_l).
#[derive(Clone, Copy)]
struct Geometry {
    g: [f64; 6],
    gi: [f64; 6],
    gam: [f64; 3],
    ricci: f64,
    e: [[f64; 3]; 6],
    c: [[[f64; 3]; 3]; 3],
    z: [[f64; 3]; 3],
}

const FLAT: Geometry = Geometry {
    g: [1.0, 0.0, 0.0, 1.0, 0.0, 1.0],
    gi: [1.0, 0.0, 0.0, 1.0, 0.0, 1.0],
    gam: [0.0; 3],
    ricci: 0.0,
    e: [[0.0; 3]; 6],
    c: [[[0.0; 3]; 3]; 3],
    z: [[0.0; 3]; 3],
};

/// Puncture parts at one point: ψ_s = Σ m/(2r), its gradient, η_s = Σ α_p m/(2r), its gradient, Ā_BY^ij.
#[derive(Clone, Copy, Default)]
struct PunctureParts {
    psi: f64,
    dpsi: [f64; 3],
    eta: f64,
    deta: [f64; 3],
    aby: [f64; 6],
}

fn puncture_parts(bhs: &[BowenYork], lapse_p: f64, x: [f64; 3]) -> PunctureParts {
    let mut pp = PunctureParts::default();
    for b in bhs {
        let d = [x[0] - b.position[0], x[1] - b.position[1], x[2] - b.position[2]];
        let r = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        let s = b.mass / (2.0 * r);
        pp.psi += s;
        pp.eta += lapse_p * s;
        for k in 0..3 {
            let g = -b.mass / (2.0 * r * r * r) * d[k];
            pp.dpsi[k] += g;
            pp.deta[k] += lapse_p * g;
        }
    }
    if bhs.iter().any(|b| b.momentum != [0.0; 3] || b.spin != [0.0; 3]) {
        pp.aby = bowen_york_curvature(bhs, x);
    }
    pp
}

struct Background {
    n: usize,
    h: f64,
    origin: [f64; 3],
    curved: Option<Vec<Geometry>>,
    /// ū^ij (upper) and D̄_jū^ij.
    ubar: Option<Vec<([f64; 6], [f64; 3])>>,
    /// K and ∂_iK.
    k: Option<Vec<(f64, [f64; 3])>>,
    dtk: Option<Vec<f64>>,
    punct: Option<Vec<PunctureParts>>,
    matter: Option<Vec<[f64; 5]>>,
    psi_power: i32,
    omega: [f64; 3],
    unknown: Vec<bool>,
}

#[inline]
fn idx(n: usize, ix: usize, iy: usize, iz: usize) -> usize {
    (ix * n + iy) * n + iz
}

#[inline]
fn split(n: usize, p: usize) -> (usize, usize, usize) {
    (p / (n * n), (p / n) % n, p % n)
}

/// 4th-order centred first derivative of `f` (an accessor) at flat index `p` along a stride.
#[inline]
fn d1c(f: impl Fn(usize) -> f64, p: usize, s: usize, h: f64) -> f64 {
    (f(p - 2 * s) - 8.0 * f(p - s) + 8.0 * f(p + s) - f(p + 2 * s)) / (12.0 * h)
}

/// 4th-order first derivative along `axis` at grid index `i` of a line of `n` points: centred where
/// possible, one-sided (5 points) at the two outermost points of each end.
fn d1_any(f: impl Fn(usize) -> f64, p: usize, i: usize, s: usize, n: usize, h: f64) -> f64 {
    if i >= 2 && i + 2 < n {
        d1c(f, p, s, h)
    } else if i < 2 {
        let b = p - i * s;
        let v: [f64; 6] = std::array::from_fn(|k| f(b + k * s));
        if i == 0 {
            (-25.0 * v[0] + 48.0 * v[1] - 36.0 * v[2] + 16.0 * v[3] - 3.0 * v[4]) / (12.0 * h)
        } else {
            (-3.0 * v[0] - 10.0 * v[1] + 18.0 * v[2] - 6.0 * v[3] + v[4]) / (12.0 * h)
        }
    } else {
        let j = n - 1 - i; // 0 at the last point
        let b = p + j * s;
        let v: [f64; 6] = std::array::from_fn(|k| f(b - k * s));
        if j == 0 {
            -(-25.0 * v[0] + 48.0 * v[1] - 36.0 * v[2] + 16.0 * v[3] - 3.0 * v[4]) / (12.0 * h)
        } else {
            -(-3.0 * v[0] - 10.0 * v[1] + 18.0 * v[2] - 6.0 * v[3] + v[4]) / (12.0 * h)
        }
    }
}

impl Background {
    fn new(prob: &XctsProblem, grid: &XctsGrid) -> Result<Self, String> {
        let (n, h, origin) = (grid.n, grid.h, grid.origin);
        if n < 2 * DIRICHLET + 5 {
            return Err(format!("XCTS: grid of {n} points per side is too small"));
        }
        if !prob.black_holes.is_empty() && prob.conformal_metric.is_some() {
            return Err("XCTS: black holes (punctures) need a flat conformal metric".into());
        }
        if !(0.0..=1.0).contains(&prob.lapse_at_puncture) {
            return Err(format!("XCTS: lapse_at_puncture = {}: use 0 to 1", prob.lapse_at_puncture));
        }
        let npts = n * n * n;
        let global = |p: usize| {
            let (ix, iy, iz) = split(n, p);
            [coord(ix, n, h) + origin[0], coord(iy, n, h) + origin[1], coord(iz, n, h) + origin[2]]
        };
        // the grid extended by four ghost layers: derivatives of the free data up to second order everywhere
        const G: usize = 4;
        let ne = n + 2 * G;
        let ext_global = |e: usize| {
            let (ix, iy, iz) = split(ne, e);
            [coord(ix, ne, h) + origin[0], coord(iy, ne, h) + origin[1], coord(iz, ne, h) + origin[2]]
        };
        let to_ext = |p: usize| {
            let (ix, iy, iz) = split(n, p);
            idx(ne, ix + G, iy + G, iz + G)
        };
        let inner_ext = |e: usize, m: usize| {
            let (ix, iy, iz) = split(ne, e);
            [ix, iy, iz].iter().all(|&i| i >= m && i + m < ne)
        };
        let (s1, s2, s3) = (ne * ne, ne, 1usize);
        let strides = [s1, s2, s3];

        // conformal metric, its inverse and Christoffel symbols Γ^i_jk on the extended grid
        let (curved, ginv_ext, chr_ext) = match prob.conformal_metric {
            None => (None, None, None),
            Some(metric) => {
                let g_ext: Vec<[f64; 6]> = (0..ne * ne * ne).into_par_iter().map(|e| metric(ext_global(e))).collect();
                let gi_ext: Vec<[f64; 6]> = g_ext.par_iter().map(inverse).collect();
                let chr: Vec<[[[f64; 3]; 3]; 3]> = (0..ne * ne * ne)
                    .into_par_iter()
                    .map(|e| {
                        let mut gam = [[[0.0; 3]; 3]; 3];
                        if !inner_ext(e, 2) {
                            return gam;
                        }
                        // dg[k][c] = ∂_k γ̄_c
                        let dg: [[f64; 6]; 3] = std::array::from_fn(|k| std::array::from_fn(|c| d1c(|q| g_ext[q][c], e, strides[k], h)));
                        let gi = &gi_ext[e];
                        for i in 0..3 {
                            for j in 0..3 {
                                for k in j..3 {
                                    let mut s = 0.0;
                                    for l in 0..3 {
                                        s += gi[sym6(i, l)] * (dg[j][sym6(l, k)] + dg[k][sym6(l, j)] - dg[l][sym6(j, k)]);
                                    }
                                    gam[i][j][k] = 0.5 * s;
                                    gam[i][k][j] = 0.5 * s;
                                }
                            }
                        }
                        gam
                    })
                    .collect();
                let geo: Vec<Geometry> = (0..npts)
                    .into_par_iter()
                    .map(|p| {
                        let e = to_ext(p);
                        let g = g_ext[e];
                        let gi = gi_ext[e];
                        let gm = &chr[e];
                        // dgam[m][i][j][k] = ∂_m Γ^i_jk
                        let mut dgam = [[[[0.0; 3]; 3]; 3]; 3];
                        for (m, dm) in dgam.iter_mut().enumerate() {
                            for i in 0..3 {
                                for j in 0..3 {
                                    for k in j..3 {
                                        let v = d1c(|q| chr[q][i][j][k], e, strides[m], h);
                                        dm[i][j][k] = v;
                                        dm[i][k][j] = v;
                                    }
                                }
                            }
                        }
                        let gfull = |i: usize, j: usize| gi[sym6(i, j)];
                        let contr: [f64; 3] = std::array::from_fn(|k| (0..3).map(|i| (0..3).map(|j| gfull(i, j) * gm[k][i][j]).sum::<f64>()).sum());
                        // Ricci R_kl = ∂_mΓ^m_kl − ∂_lΓ^m_km + Γ^m_mpΓ^p_kl − Γ^m_lpΓ^p_km
                        let mut ric = [[0.0; 3]; 3];
                        for k in 0..3 {
                            for l in 0..3 {
                                let mut s = 0.0;
                                for m in 0..3 {
                                    s += dgam[m][m][k][l] - dgam[l][m][k][m];
                                    for q in 0..3 {
                                        s += gm[m][m][q] * gm[q][k][l] - gm[m][l][q] * gm[q][k][m];
                                    }
                                }
                                ric[k][l] = s;
                            }
                        }
                        let ricci = (0..3).map(|k| (0..3).map(|l| gfull(k, l) * ric[k][l]).sum::<f64>()).sum();
                        // trace Γ^j_jl
                        let tr: [f64; 3] = std::array::from_fn(|l| (0..3).map(|j| gm[j][j][l]).sum());
                        let dtr: [[f64; 3]; 3] = std::array::from_fn(|k| std::array::from_fn(|l| (0..3).map(|j| dgam[k][j][j][l]).sum()));
                        let mut ec = [[0.0; 3]; 6];
                        for (a, &(i, j)) in SYM6.iter().enumerate() {
                            for l in 0..3 {
                                let mut s = -2.0 / 3.0 * gfull(i, j) * tr[l];
                                for k in 0..3 {
                                    s += gfull(i, k) * gm[j][k][l] + gfull(j, k) * gm[i][k][l];
                                }
                                ec[a][l] = s;
                            }
                        }
                        // C^ik_l = 2γ̄^kjΓ^i_jl − δ^i_l Γ^k + ⅓γ̄^ik Γ^j_jl
                        let mut cc = [[[0.0; 3]; 3]; 3];
                        for (i, ci) in cc.iter_mut().enumerate() {
                            for (k, cik) in ci.iter_mut().enumerate() {
                                for (l, v) in cik.iter_mut().enumerate() {
                                    let mut s = gfull(i, k) * tr[l] / 3.0;
                                    if i == l {
                                        s -= contr[k];
                                    }
                                    for j in 0..3 {
                                        s += 2.0 * gfull(k, j) * gm[i][j][l];
                                    }
                                    *v = s;
                                }
                            }
                        }
                        // Z^i_l = γ̄^jk∂_jΓ^i_kl + γ̄^jkΓ^i_jmΓ^m_kl − Γ^mΓ^i_ml + ⅓γ̄^ik∂_kΓ^j_jl + γ̄^ik R_kl
                        let mut zz = [[0.0; 3]; 3];
                        for (i, zi) in zz.iter_mut().enumerate() {
                            for (l, v) in zi.iter_mut().enumerate() {
                                let mut s = 0.0;
                                for j in 0..3 {
                                    for k in 0..3 {
                                        s += gfull(j, k) * dgam[j][i][k][l];
                                        for m in 0..3 {
                                            s += gfull(j, k) * gm[i][j][m] * gm[m][k][l];
                                        }
                                    }
                                }
                                for m in 0..3 {
                                    s -= contr[m] * gm[i][m][l];
                                }
                                for k in 0..3 {
                                    s += gfull(i, k) * (dtr[k][l] / 3.0 + ric[k][l]);
                                }
                                *v = s;
                            }
                        }
                        Geometry { g, gi, gam: contr, ricci, e: ec, c: cc, z: zz }
                    })
                    .collect();
                (Some(geo), Some(gi_ext), Some(chr))
            }
        };

        // ū^ij and its divergence D̄_jū^ij = ∂_jū^ij + Γ^i_jkū^jk + Γ^j_jkū^ik
        let ubar = prob.conformal_metric_dot.map(|udot| {
            let up_ext: Vec<[f64; 6]> = (0..ne * ne * ne)
                .into_par_iter()
                .map(|e| {
                    let ul = udot(ext_global(e));
                    let gi = ginv_ext.as_ref().map_or(FLAT.gi, |v| v[e]);
                    std::array::from_fn(|a| {
                        let (i, j) = SYM6[a];
                        let mut s = 0.0;
                        for k in 0..3 {
                            for l in 0..3 {
                                s += gi[sym6(i, k)] * gi[sym6(j, l)] * ul[sym6(k, l)];
                            }
                        }
                        s
                    })
                })
                .collect();
            (0..npts)
                .into_par_iter()
                .map(|p| {
                    let e = to_ext(p);
                    let u = up_ext[e];
                    let mut div = [0.0; 3];
                    for (i, d) in div.iter_mut().enumerate() {
                        for j in 0..3 {
                            *d += d1c(|q| up_ext[q][sym6(i, j)], e, strides[j], h);
                        }
                        if let Some(chr) = &chr_ext {
                            let gm = &chr[e];
                            for j in 0..3 {
                                for k in 0..3 {
                                    *d += gm[i][j][k] * u[sym6(j, k)] + gm[j][j][k] * u[sym6(i, k)];
                                }
                            }
                        }
                    }
                    (u, div)
                })
                .collect()
        });
        let k = prob.mean_curvature.map(|kf| {
            let k_ext: Vec<f64> = (0..ne * ne * ne).into_par_iter().map(|e| kf(ext_global(e))).collect();
            (0..npts)
                .into_par_iter()
                .map(|p| {
                    let e = to_ext(p);
                    (k_ext[e], std::array::from_fn(|a| d1c(|q| k_ext[q], e, strides[a], h)))
                })
                .collect()
        });
        let dtk = prob.mean_curvature_dot.map(|f| (0..npts).into_par_iter().map(|p| f(global(p))).collect());
        let punct = if prob.black_holes.is_empty() {
            None
        } else {
            let v: Vec<PunctureParts> = (0..npts).into_par_iter().map(|p| puncture_parts(&prob.black_holes, prob.lapse_at_puncture, global(p))).collect();
            if v.iter().any(|q| !q.psi.is_finite() || q.aby.iter().any(|a| !a.is_finite())) {
                return Err("XCTS: a puncture lies on a grid point: move it by half a cell".into());
            }
            Some(v)
        };
        let matter = prob.matter.map(|m| (0..npts).into_par_iter().map(|p| m.sources(global(p))).collect());
        let psi_power = prob.matter.map_or(0, |m| m.psi_power());
        let unknown: Vec<bool> = (0..npts)
            .into_par_iter()
            .map(|p| {
                let (ix, iy, iz) = split(n, p);
                let r = DIRICHLET..n - DIRICHLET;
                r.contains(&ix) && r.contains(&iy) && r.contains(&iz) && grid.fixed.is_none_or(|f| f(global(p)).is_none())
            })
            .collect();
        Ok(Self { n, h, origin, curved, ubar, k, dtk, punct, matter, psi_power, omega: prob.omega, unknown })
    }

    fn global(&self, p: usize) -> [f64; 3] {
        let (n, h) = (self.n, self.h);
        let (ix, iy, iz) = split(n, p);
        [coord(ix, n, h) + self.origin[0], coord(iy, n, h) + self.origin[1], coord(iz, n, h) + self.origin[2]]
    }

    fn local(&self, p: usize) -> [f64; 3] {
        let (n, h) = (self.n, self.h);
        let (ix, iy, iz) = split(n, p);
        [coord(ix, n, h), coord(iy, n, h), coord(iz, n, h)]
    }

    fn geometry(&self, p: usize) -> &Geometry {
        self.curved.as_ref().map_or(&FLAT, |g| &g[p])
    }

    fn punct(&self, p: usize) -> PunctureParts {
        self.punct.as_ref().map_or(PunctureParts::default(), |v| v[p])
    }
}

// ---------------------------------------------------------------------------------------------------------
// The residual
// ---------------------------------------------------------------------------------------------------------

/// Values, first derivatives and second derivatives (xx, xy, xz, yy, yz, zz) of the five unknowns at a point.
#[derive(Clone, Copy)]
struct Local<T> {
    v: [T; 5],
    d: [[T; 3]; 5],
    hs: [[T; 6]; 5],
}

/// First-derivative weights for the offsets −2 … 2 (times 1/(12h)).
const W1: [f64; 5] = [1.0, -8.0, 0.0, 8.0, -1.0];

fn gather(x: &[f64], n: usize, h: f64, p: usize) -> Local<f64> {
    let big = n * n * n;
    let s = [n * n, n, 1];
    let mut l = Local { v: [0.0; 5], d: [[0.0; 3]; 5], hs: [[0.0; 6]; 5] };
    let (c1, c2, cm) = (1.0 / (12.0 * h), 1.0 / (12.0 * h * h), 1.0 / (144.0 * h * h));
    for c in 0..5 {
        let a = &x[c * big..(c + 1) * big];
        let a0 = a[p];
        l.v[c] = a0;
        for k in 0..3 {
            let (m2, m1, p1, p2) = (a[p - 2 * s[k]], a[p - s[k]], a[p + s[k]], a[p + 2 * s[k]]);
            l.d[c][k] = (m2 - 8.0 * m1 + 8.0 * p1 - p2) * c1;
            l.hs[c][sym6(k, k)] = (-p2 + 16.0 * p1 - 30.0 * a0 + 16.0 * m1 - m2) * c2;
        }
        for (k, m) in [(0usize, 1usize), (0, 2), (1, 2)] {
            let mut sum = 0.0;
            for (i, wi) in W1.iter().enumerate() {
                if *wi == 0.0 {
                    continue;
                }
                let pi = (p + i * s[k]) - 2 * s[k];
                for (j, wj) in W1.iter().enumerate() {
                    if *wj == 0.0 {
                        continue;
                    }
                    sum += wi * wj * a[pi + j * s[m] - 2 * s[m]];
                }
            }
            l.hs[c][sym6(k, m)] = sum * cm;
        }
    }
    l
}

fn dual_local(a: &Local<f64>, b: &Local<f64>) -> Local<Dual> {
    Local {
        v: std::array::from_fn(|c| Dual { v: a.v[c], d: b.v[c] }),
        d: std::array::from_fn(|c| std::array::from_fn(|k| Dual { v: a.d[c][k], d: b.d[c][k] })),
        hs: std::array::from_fn(|c| std::array::from_fn(|k| Dual { v: a.hs[c][k], d: b.hs[c][k] })),
    }
}

/// The five residuals at grid point p (see the module documentation), and the parts of the conformal
/// extrinsic curvature: Ā^ij from the shift alone, (L̄β − ū)^ij/(2ᾱ).
fn residual_at<T: Num>(bg: &Background, p: usize, l: &Local<T>) -> ([T; 5], [T; 6]) {
    let geo = bg.geometry(p);
    let pp = bg.punct(p);
    let zero = T::c(0.0);
    let psi = l.v[0] + (1.0 + pp.psi);
    let eta = l.v[1] + (1.0 + pp.eta);
    let dpsi: [T; 3] = std::array::from_fn(|k| l.d[0][k] + pp.dpsi[k]);
    let deta: [T; 3] = std::array::from_fn(|k| l.d[1][k] + pp.deta[k]);
    let beta = [l.v[2], l.v[3], l.v[4]];
    let db = |i: usize, k: usize| l.d[2 + i][k];
    let gi = |i: usize, j: usize| geo.gi[sym6(i, j)];
    // ∇̄² of u and v
    let lap = |c: usize| {
        let mut s = zero;
        for (a, &(i, j)) in SYM6.iter().enumerate() {
            s = s + l.hs[c][a] * (geo.gi[a] * if i == j { 1.0 } else { 2.0 });
        }
        for k in 0..3 {
            s = s - l.d[c][k] * geo.gam[k];
        }
        s
    };
    let (lap_u, lap_v) = (lap(0), lap(1));
    // Δ̄_Lβ
    let grad_div: [T; 3] = std::array::from_fn(|k| (0..3).fold(zero, |s, j| s + l.hs[2 + j][sym6(k, j)]));
    let mut dl = [zero; 3];
    for (i, dli) in dl.iter_mut().enumerate() {
        let mut s = lap(2 + i) + l.d[2 + i].iter().zip(&geo.gam).fold(zero, |s, (d, g)| s + *d * *g); // principal part only
        for k in 0..3 {
            s = s + grad_div[k] * (gi(i, k) / 3.0);
            for m in 0..3 {
                s = s + db(m, k) * geo.c[i][k][m];
            }
        }
        for m in 0..3 {
            s = s + beta[m] * geo.z[i][m];
        }
        *dli = s;
    }
    // (L̄β − ū)^ij and Ā^ij
    let div = db(0, 0) + db(1, 1) + db(2, 2);
    let (ubar, divu) = bg.ubar.as_ref().map_or(([0.0; 6], [0.0; 3]), |v| v[p]);
    let mut m = [zero; 6];
    for (a, &(i, j)) in SYM6.iter().enumerate() {
        let mut s = div * (-2.0 / 3.0 * geo.gi[a]) + (-ubar[a]);
        for k in 0..3 {
            s = s + db(j, k) * gi(i, k) + db(i, k) * gi(j, k);
        }
        for q in 0..3 {
            s = s + beta[q] * geo.e[a][q];
        }
        m[a] = s;
    }
    let w = psi.powi(7) / (eta * 2.0);
    let a_shift: [T; 6] = std::array::from_fn(|a| m[a] * w);
    let abar: [T; 6] = std::array::from_fn(|a| a_shift[a] + pp.aby[a]);
    let a2 = if bg.curved.is_none() {
        (0..6).fold(zero, |s, a| s + abar[a] * abar[a] * if SYM6[a].0 == SYM6[a].1 { 1.0 } else { 2.0 })
    } else {
        // Ā_ij Ā^ij with Ā_ij = γ̄_ik γ̄_jl Ā^kl
        let g = |i: usize, j: usize| geo.g[sym6(i, j)];
        let au = |i: usize, j: usize| abar[sym6(i, j)];
        let mut s = zero;
        for i in 0..3 {
            for j in 0..3 {
                let mut low = zero;
                for k in 0..3 {
                    for q in 0..3 {
                        low = low + au(k, q) * (g(i, k) * g(j, q));
                    }
                }
                s = s + low * au(i, j);
            }
        }
        s
    };
    let (kk, dk) = bg.k.as_ref().map_or((0.0, [0.0; 3]), |v| v[p]);
    let dtk = bg.dtk.as_ref().map_or(0.0, |v| v[p]);
    let (rho, s_tr, s_i) = match &bg.matter {
        None => (zero, zero, [zero; 3]),
        Some(mt) => {
            let q = mt[p];
            let f = if bg.psi_power == 0 { T::c(1.0) } else { psi.powi(-bg.psi_power) };
            (f * q[0], f * q[1], [f * q[2], f * q[3], f * q[4]])
        }
    };
    let psi4 = psi.powi(4);
    let psi5 = psi4 * psi;
    let f_u = lap_u - psi * (geo.ricci / 8.0) - psi5 * (kk * kk / 12.0) + psi.powi(-7) * a2 * 0.125 + psi5 * rho * (2.0 * PI);
    let bdk = beta[0] * dk[0] + beta[1] * dk[1] + beta[2] * dk[2];
    let f_v = lap_v
        - eta * (T::c(geo.ricci / 8.0) + psi4 * (5.0 / 12.0 * kk * kk) + psi.powi(-8) * a2 * 0.875 + psi4 * (rho + s_tr * 2.0) * (2.0 * PI))
        + psi5 * (-bdk + dtk);
    let dln: [T; 3] = std::array::from_fn(|j| deta[j] / eta - dpsi[j] * 7.0 / psi);
    let lapse = eta / psi;
    let mut f_b = [zero; 3];
    for (i, fb) in f_b.iter_mut().enumerate() {
        let mut s = dl[i] + (-divu[i]);
        for j in 0..3 {
            s = s - m[sym6(i, j)] * dln[j] - lapse * ((s_i[j] * (16.0 * PI) + 4.0 / 3.0 * dk[j]) * gi(i, j));
        }
        *fb = s;
    }
    ([f_u, f_v, f_b[0], f_b[1], f_b[2]], a_shift)
}

// ---------------------------------------------------------------------------------------------------------
// The solver
// ---------------------------------------------------------------------------------------------------------

/// The solution of an XCTS problem on one grid.
pub struct XctsSolution {
    pub n: usize,
    pub h: f64,
    pub origin: [f64; 3],
    black_holes: Vec<BowenYork>,
    lapse_at_puncture: f64,
    /// The regular parts (u, v, β^x, β^y, β^z), component after component, n³ values each.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fields: Vec<f64>,
    /// Ā^ij of the shift, (L̄β − ū)^ij/(2ᾱ), at every point (6 per point).
    a_shift: Vec<f64>,
    gbar: Option<Vec<[f64; 6]>>,
    k: Option<Vec<f64>>,
    pub newton_iterations: usize,
    pub linear_iterations: usize,
    /// max |F| over the unknowns at the end (the residual of the discrete equations).
    pub residual: f64,
}

fn axpy(y: &mut [f64], a: f64, x: &[f64]) {
    y.par_iter_mut().zip(x).for_each(|(y, x)| *y += a * x);
}

/// The flat principal parts at a point: ∇² for u and v, ∇²β^i + ⅓∂_i∂_jβ^j for β (their far-field
/// Green's functions give the boundary values).
fn flat_principal(l: &Local<f64>) -> [f64; 5] {
    let lap = |c: usize| l.hs[c][0] + l.hs[c][3] + l.hs[c][5];
    let mut s = [lap(0), lap(1), 0.0, 0.0, 0.0];
    for i in 0..3 {
        let gd: f64 = (0..3).map(|j| l.hs[2 + j][sym6(i, j)]).sum();
        s[2 + i] = lap(2 + i) + gd / 3.0;
    }
    s
}

/// Boundary values from the sources' moments: for u and v the monopole and dipole of the free-space Green's
/// function, for β the monopole of the flat vector Laplacian's (Kelvin's solution); local coordinates.
struct FarField {
    /// The points of the two outer layers.
    points: Vec<usize>,
    /// Unknowns whose stencils reach the outer layers.
    near: Vec<usize>,
}

/// Moments of the sources over the unknowns: the monopoles of all five, the dipoles of u and v.
type Moments = ([f64; 5], [[f64; 3]; 2]);

impl FarField {
    fn moments(bg: &Background, s: &[[f64; 5]]) -> Moments {
        let h3 = bg.h.powi(3);
        let (mut mono, mut dip) = ([0.0; 5], [[0.0; 3]; 2]);
        for (p, s) in s.iter().enumerate() {
            if !bg.unknown[p] {
                continue;
            }
            let xl = bg.local(p);
            for c in 0..5 {
                mono[c] += s[c] * h3;
            }
            for c in 0..2 {
                for k in 0..3 {
                    dip[c][k] += s[c] * xl[k] * h3;
                }
            }
        }
        (mono, dip)
    }

    /// The far-field solution at local position `xl` (without the rotation Ω × r of the shift).
    fn value(m: &Moments, xl: [f64; 3]) -> [f64; 5] {
        let (mono, dip) = m;
        let r = (xl[0] * xl[0] + xl[1] * xl[1] + xl[2] * xl[2]).sqrt();
        let nv = [xl[0] / r, xl[1] / r, xl[2] / r];
        let mut v = [0.0; 5];
        for c in 0..2 {
            v[c] = -(mono[c] / r + (dip[c][0] * xl[0] + dip[c][1] * xl[1] + dip[c][2] * xl[2]) / (r * r * r)) / (4.0 * PI);
        }
        let fv = [mono[2], mono[3], mono[4]];
        let nf = nv[0] * fv[0] + nv[1] * fv[1] + nv[2] * fv[2];
        for i in 0..3 {
            v[2 + i] = -(7.0 * fv[i] + nv[i] * nf) / (32.0 * PI * r);
        }
        v
    }
}

struct Ops<'b> {
    bg: &'b Background,
    vcycle: VCycle,
    far: Option<FarField>,
}

impl Ops<'_> {
    fn npts(&self) -> usize {
        self.bg.n.pow(3)
    }

    /// F(X) on the unknowns (zero elsewhere), component-major, and the far-field sources (flat principal
    /// part minus F) per point.
    fn residual(&self, x: &[f64]) -> (Vec<f64>, Vec<[f64; 5]>) {
        let (n, h, bg) = (self.bg.n, self.bg.h, self.bg);
        let rows: Vec<([f64; 5], [f64; 5])> = (0..self.npts())
            .into_par_iter()
            .map(|p| {
                if !bg.unknown[p] {
                    return ([0.0; 5], [0.0; 5]);
                }
                let l = gather(x, n, h, p);
                let (f, _) = residual_at::<f64>(bg, p, &l);
                let fp = flat_principal(&l);
                (f, std::array::from_fn(|c| fp[c] - f[c]))
            })
            .collect();
        let big = self.npts();
        let mut out = vec![0.0; 5 * big];
        for (p, (f, _)) in rows.iter().enumerate() {
            for c in 0..5 {
                out[c * big + p] = f[c];
            }
        }
        (out, rows.into_iter().map(|r| r.1).collect())
    }

    /// J(X) V on the unknowns: the exact directional derivative of F, including (with far-field boundary
    /// values) the change of the boundary values through the sources.
    fn jvp(&self, x: &[f64], v: &[f64]) -> Vec<f64> {
        let (n, h, bg) = (self.bg.n, self.bg.h, self.bg);
        let rows: Vec<([f64; 5], [f64; 5])> = (0..self.npts())
            .into_par_iter()
            .map(|p| {
                if !bg.unknown[p] {
                    return ([0.0; 5], [0.0; 5]);
                }
                let lv = gather(v, n, h, p);
                let l = dual_local(&gather(x, n, h, p), &lv);
                let (f, _) = residual_at::<Dual>(bg, p, &l);
                let jv = f.map(|d| d.d);
                let fp = flat_principal(&lv);
                (jv, std::array::from_fn(|c| fp[c] - jv[c]))
            })
            .collect();
        let big = self.npts();
        let mut out = vec![0.0; 5 * big];
        out.par_chunks_mut(big).enumerate().for_each(|(c, o)| {
            for (p, r) in rows.iter().enumerate() {
                o[p] = r.0[c];
            }
        });
        if let Some(far) = &self.far {
            let ds: Vec<[f64; 5]> = rows.into_iter().map(|r| r.1).collect();
            let m = FarField::moments(bg, &ds);
            let mut w = vec![0.0; 5 * big];
            for &p in &far.points {
                let b = FarField::value(&m, bg.local(p));
                for c in 0..5 {
                    w[c * big + p] = b[c];
                }
            }
            let add: Vec<[f64; 5]> = far
                .near
                .par_iter()
                .map(|&p| {
                    let l = dual_local(&gather(x, n, h, p), &gather(&w, n, h, p));
                    residual_at::<Dual>(bg, p, &l).0.map(|d| d.d)
                })
                .collect();
            for (&p, a) in far.near.iter().zip(&add) {
                for c in 0..5 {
                    out[c * big + p] += a[c];
                }
            }
        }
        out
    }

    /// z ≈ J⁻¹ r: per component, minus one V-cycle of the (2nd-order) Laplacian, on the unknowns.
    fn precondition(&self, r: &[f64]) -> Vec<f64> {
        let n = self.bg.n;
        let big = self.npts();
        let mut out = vec![0.0; 5 * big];
        for c in 0..5 {
            let rc = &r[c * big..(c + 1) * big];
            let z = crate::initial_data::poisson::from_multigrid(&self.vcycle.apply(&crate::initial_data::poisson::to_multigrid(rc, n)), n);
            out[c * big..(c + 1) * big].par_iter_mut().enumerate().for_each(|(p, o)| {
                if self.bg.unknown[p] {
                    *o = -z[p];
                }
            });
        }
        out
    }

    /// Solve J δ = b (b zero off the unknowns) by right-preconditioned BiCGSTAB to relative residual `tol`.
    fn bicgstab(&self, x: &[f64], b: &[f64], tol: f64, max_iter: usize) -> (Vec<f64>, usize, f64) {
        let len = b.len();
        let bnorm = dot(b, b).sqrt().max(1e-300);
        let mut sol = vec![0.0; len];
        let mut r = b.to_vec();
        let rhat = r.clone();
        let (mut rho, mut alpha, mut omega) = (1.0, 1.0, 1.0);
        let mut v = vec![0.0; len];
        let mut p = vec![0.0; len];
        let mut it = 0;
        let mut rel = 1.0;
        while it < max_iter {
            it += 1;
            let rho_new = dot(&rhat, &r);
            if rho_new == 0.0 {
                break;
            }
            let beta = (rho_new / rho) * (alpha / omega);
            rho = rho_new;
            p.par_iter_mut().zip(&r).zip(&v).for_each(|((p, r), v)| *p = r + beta * (*p - omega * v));
            let y = self.precondition(&p);
            v = self.jvp(x, &y);
            alpha = rho / dot(&rhat, &v);
            axpy(&mut sol, alpha, &y);
            let mut s = r.clone();
            axpy(&mut s, -alpha, &v);
            rel = dot(&s, &s).sqrt() / bnorm;
            if rel < tol {
                break;
            }
            let z = self.precondition(&s);
            let t = self.jvp(x, &z);
            omega = dot(&t, &s) / dot(&t, &t);
            axpy(&mut sol, omega, &z);
            r = s;
            axpy(&mut r, -omega, &t);
            rel = dot(&r, &r).sqrt() / bnorm;
            if rel < tol || !rel.is_finite() {
                break;
            }
        }
        (sol, it, rel)
    }
}

/// Solve the XCTS equations for `problem` on `grid`.
/// An error is a [`crate::Error::InitialData`].
pub fn solve(problem: &XctsProblem, grid: &XctsGrid, opts: &XctsOptions) -> crate::Result<XctsSolution> {
    solve_s(problem, grid, opts).map_err(crate::Error::initial_data)
}

fn solve_s(problem: &XctsProblem, grid: &XctsGrid, opts: &XctsOptions) -> Result<XctsSolution, String> {
    let bg = Background::new(problem, grid)?;
    let (n, h) = (bg.n, bg.h);
    let big = n * n * n;
    // initial values, fixed points
    let mut x = vec![0.0; 5 * big];
    let rotation = |xg: [f64; 3]| {
        let w = bg.omega;
        [w[1] * xg[2] - w[2] * xg[1], w[2] * xg[0] - w[0] * xg[2], w[0] * xg[1] - w[1] * xg[0]]
    };
    let init: Vec<[f64; 5]> = (0..big)
        .into_par_iter()
        .map(|p| {
            let xg = bg.global(p);
            if let Some(v) = grid.fixed.and_then(|f| f(xg)) {
                return v;
            }
            if let Some(v) = grid.initial.and_then(|f| f(xg)) {
                return v;
            }
            let b = rotation(xg);
            [0.0, 0.0, b[0], b[1], b[2]]
        })
        .collect();
    for (p, v) in init.iter().enumerate() {
        for c in 0..5 {
            x[c * big + p] = v[c];
        }
    }
    let boundary_points: Vec<usize> = (0..big)
        .filter(|&p| {
            let (ix, iy, iz) = split(n, p);
            [ix, iy, iz].iter().any(|&i| i < DIRICHLET || i >= n - DIRICHLET)
        })
        .collect();
    if let Some(bf) = grid.boundary {
        for &p in &boundary_points {
            let v = bf(bg.global(p)).ok_or("XCTS: no boundary value at a point of the outer layers")?;
            if v.iter().any(|a| !a.is_finite()) {
                return Err("XCTS: a boundary value is not finite (does the box lie inside its parent?)".into());
            }
            for c in 0..5 {
                x[c * big + p] = v[c];
            }
        }
    }
    let far = grid.boundary.is_none().then(|| FarField {
        points: boundary_points.clone(),
        near: (0..big)
            .filter(|&p| {
                let (ix, iy, iz) = split(n, p);
                bg.unknown[p] && [ix, iy, iz].iter().any(|&i| i < 2 * DIRICHLET || i >= n - 2 * DIRICHLET)
            })
            .collect(),
    });
    let ops = Ops { bg: &bg, vcycle: VCycle::new(n - 3, h), far };
    let mut linear_iterations = 0;
    for newton in 1..=opts.max_newton {
        let (mut f, sources) = ops.residual(&x);
        // far-field boundary values from the current sources
        let mut bchange: f64 = 0.0;
        if let Some(far) = &ops.far {
            let m = FarField::moments(&bg, &sources);
            for &p in &far.points {
                let mut v = FarField::value(&m, bg.local(p));
                let rot = rotation(bg.global(p));
                for i in 0..3 {
                    v[2 + i] += rot[i];
                }
                for c in 0..5 {
                    bchange = bchange.max((x[c * big + p] - v[c]).abs());
                    x[c * big + p] = v[c];
                }
            }
            if bchange > 0.0 {
                f = ops.residual(&x).0;
            }
        }
        if f.iter().any(|v| !v.is_finite()) {
            return Err(format!("XCTS: the residual is not finite (Newton iteration {newton})"));
        }
        let b: Vec<f64> = f.iter().map(|v| -v).collect();
        let (delta, its, rel) = ops.bicgstab(&x, &b, opts.linear_tolerance, opts.max_linear);
        linear_iterations += its;
        if !rel.is_finite() {
            return Err(format!("XCTS: the linear solve failed (Newton iteration {newton})"));
        }
        // damped so that ψ and η stay positive
        let mut step = 1.0;
        for _ in 0..20 {
            let ok = (0..big).into_par_iter().all(|p| {
                if !bg.unknown[p] {
                    return true;
                }
                let pp = bg.punct(p);
                1.0 + pp.psi + x[p] + step * delta[p] > 0.0 && 1.0 + pp.eta + x[big + p] + step * delta[big + p] > 0.0
            });
            if ok {
                break;
            }
            step *= 0.5;
        }
        axpy(&mut x, step, &delta);
        let change = delta.par_iter().map(|d| (step * d).abs()).reduce(|| 0.0, f64::max);
        // (the maximum passes over what is not a number)
        if !change.is_finite() || delta.iter().any(|d| !d.is_finite()) {
            return Err(format!("XCTS: the Newton iteration diverged (iteration {newton})"));
        }
        // (a linear solve that got nowhere leaves a small change too)
        if change < opts.tolerance && bchange < opts.tolerance && rel <= 0.5 {
            let residual = ops.residual(&x).0.iter().fold(0.0f64, |m, v| m.max(v.abs()));
            return Ok(finish(problem, &bg, x, newton, linear_iterations, residual));
        }
    }
    Err(format!("XCTS: no convergence in {} Newton iterations", opts.max_newton))
}

fn finish(problem: &XctsProblem, bg: &Background, x: Vec<f64>, newton: usize, linear: usize, residual: f64) -> XctsSolution {
    let (n, h) = (bg.n, bg.h);
    let big = n * n * n;
    let s = [n * n, n, 1];
    // Ā^ij of the shift at every point (one-sided differences on the outer layers)
    let a_shift: Vec<[f64; 6]> = (0..big)
        .into_par_iter()
        .map(|p| {
            let (ix, iy, iz) = split(n, p);
            let ii = [ix, iy, iz];
            let mut l = Local { v: [0.0; 5], d: [[0.0; 3]; 5], hs: [[0.0; 6]; 5] };
            for c in 0..5 {
                l.v[c] = x[c * big + p];
                for k in 0..3 {
                    l.d[c][k] = d1_any(|q| x[c * big + q], p, ii[k], s[k], n, h);
                }
            }
            residual_at::<f64>(bg, p, &l).1
        })
        .collect();
    XctsSolution {
        n,
        h,
        origin: bg.origin,
        black_holes: problem.black_holes.clone(),
        lapse_at_puncture: problem.lapse_at_puncture,
        fields: x,
        a_shift: a_shift.into_iter().flatten().collect(),
        gbar: bg.curved.as_ref().map(|g| g.iter().map(|q| q.g).collect()),
        k: bg.k.as_ref().map(|k| k.iter().map(|q| q.0).collect()),
        newton_iterations: newton,
        linear_iterations: linear,
        residual,
    }
}

/// The data at one point: ψ, α, β^i, the conformal metric γ̄_ij and Ā^ij (upper, conformal), K.
#[derive(Clone, Copy, Debug)]
pub struct XctsPoint {
    pub psi: f64,
    pub lapse: f64,
    pub shift: [f64; 3],
    pub conformal_metric: [f64; 6],
    pub abar: [f64; 6],
    pub k: f64,
}

impl XctsPoint {
    /// ADM data (γ_ij, K_ij, α, β^i): γ = ψ⁴γ̄, K_ij = ψ⁻²Ā_ij + ⅓γ_ijK.
    pub fn adm(&self) -> ([f64; 6], [f64; 6], f64, [f64; 3]) {
        let g = self.conformal_metric;
        let p4 = self.psi.powi(4);
        let gamma = g.map(|v| p4 * v);
        let mut kij = [0.0; 6];
        for (a, &(i, j)) in SYM6.iter().enumerate() {
            let mut low = 0.0;
            for k in 0..3 {
                for l in 0..3 {
                    low += g[sym6(i, k)] * g[sym6(j, l)] * self.abar[sym6(k, l)];
                }
            }
            kij[a] = low / (self.psi * self.psi) + gamma[a] * self.k / 3.0;
        }
        (gamma, kij, self.lapse, self.shift)
    }
}

impl XctsSolution {
    fn point_from(&self, xg: [f64; 3], reg: [f64; 5], a_shift: [f64; 6], g: [f64; 6], k: f64) -> XctsPoint {
        let pp = puncture_parts(&self.black_holes, self.lapse_at_puncture, xg);
        let psi = 1.0 + pp.psi + reg[0];
        let eta = 1.0 + pp.eta + reg[1];
        XctsPoint { psi, lapse: eta / psi, shift: [reg[2], reg[3], reg[4]], conformal_metric: g, abar: std::array::from_fn(|a| a_shift[a] + pp.aby[a]), k }
    }

    /// The data at grid point p (flat index).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn at_index(&self, p: usize) -> XctsPoint {
        let (n, h) = (self.n, self.h);
        let big = n * n * n;
        let (ix, iy, iz) = split(n, p);
        let xg = [coord(ix, n, h) + self.origin[0], coord(iy, n, h) + self.origin[1], coord(iz, n, h) + self.origin[2]];
        let reg = std::array::from_fn(|c| self.fields[c * big + p]);
        let a = std::array::from_fn(|c| self.a_shift[6 * p + c]);
        self.point_from(xg, reg, a, self.gbar.as_ref().map_or(FLAT.g, |g| g[p]), self.k.as_ref().map_or(0.0, |k| k[p]))
    }

    /// The regular parts (u, v, β) at a global position by 4-point Lagrange interpolation per axis; None
    /// outside the grid's interpolation range.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn regular_at(&self, xg: [f64; 3]) -> Option<[f64; 5]> {
        let xl = [xg[0] - self.origin[0], xg[1] - self.origin[1], xg[2] - self.origin[2]];
        let big = self.n.pow(3);
        let mut out = [0.0; 5];
        for (c, o) in out.iter_mut().enumerate() {
            *o = crate::analysis::sphere::interpolate(&self.fields, self.n, self.h, 1, c * big, xl).ok()?;
        }
        Some(out)
    }

    /// The data at any global position inside the grid (interpolated regular parts, analytic puncture parts);
    /// for surface integrals. The conformal metric must be flat here.
    pub fn at(&self, xg: [f64; 3]) -> Option<XctsPoint> {
        let xl = [xg[0] - self.origin[0], xg[1] - self.origin[1], xg[2] - self.origin[2]];
        let reg = self.regular_at(xg)?;
        let mut a = [0.0; 6];
        for (c, v) in a.iter_mut().enumerate() {
            *v = crate::analysis::sphere::interpolate(&self.a_shift, self.n, self.h, 6, c, xl).ok()?;
        }
        let k = match &self.k {
            Some(k) => crate::analysis::sphere::interpolate(k, self.n, self.h, 1, 0, xl).ok()?,
            None => 0.0,
        };
        Some(self.point_from(xg, reg, a, FLAT.g, k))
    }

    /// ADM data for [`crate::spacetime::z4c_grid::Z4cGrid::fill_from_adm`] on a grid of the same n and h (its local,
    /// grid-centred coordinates): the XCTS lapse and shift, or with `standard_gauge` the given initial lapse
    /// and zero shift.
    pub fn adm(&self, standard_gauge: Option<crate::initial_data::punctures::InitialLapse>) -> impl Fn([f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) + Sync + '_ {
        move |x| {
            let (n, h) = (self.n, self.h);
            let i = |c: f64| ((c / h) + (n - 1) as f64 / 2.0).round() as usize;
            let p = idx(n, i(x[0]), i(x[1]), i(x[2]));
            let pt = self.at_index(p);
            let (g, k, alpha, beta) = pt.adm();
            match standard_gauge {
                None => (g, k, alpha, beta),
                Some(crate::initial_data::punctures::InitialLapse::One) => (g, k, 1.0, [0.0; 3]),
                Some(crate::initial_data::punctures::InitialLapse::PreCollapsed) => (g, k, 1.0 / (pt.psi * pt.psi), [0.0; 3]),
            }
        }
    }

    /// The conformal-flat momentum and angular momentum fluxes through the sphere of radius `radius` about
    /// `centre` (global): P^i = (1/8π)∮Ā^ij n_j dS and J_i = (1/8π)∮ε_ijk x^j Ā^kl n_l dS (x from `centre`).
    /// With K = 0 in vacuum they do not depend on the sphere, and they are the ADM momentum and angular
    /// momentum (ψ → 1 at infinity).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn momentum_fluxes(&self, centre: [f64; 3], radius: f64, n_theta: usize) -> Option<([f64; 3], [f64; 3])> {
        let sphere = crate::analysis::sphere::SphereQuadrature::new(radius, n_theta);
        let (mut pm, mut jm) = ([0.0; 3], [0.0; 3]);
        for q in &sphere.nodes {
            let xg = [centre[0] + q.x[0], centre[1] + q.x[1], centre[2] + q.x[2]];
            let pt = self.at(xg)?;
            let nv = q.x.map(|v| v / radius);
            let flux: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| pt.abar[sym6(i, j)] * nv[j]).sum());
            for i in 0..3 {
                pm[i] += q.weight * flux[i];
            }
            let r = q.x;
            let cross = [r[1] * flux[2] - r[2] * flux[1], r[2] * flux[0] - r[0] * flux[2], r[0] * flux[1] - r[1] * flux[0]];
            for i in 0..3 {
                jm[i] += q.weight * cross[i];
            }
        }
        let f = radius * radius / (8.0 * PI);
        Some((pm.map(|v| v * f), jm.map(|v| v * f)))
    }
}

#[cfg(test)]
mod tests;
