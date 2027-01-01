//! The characteristic evolution: hypersurface integrations, the partially flat gauge, the time step and the values at
//! null infinity.
//!
//! The algorithm is the regularity-preserving one of Moxon, Scheel & Teukolsky 2020 (arXiv:2007.01339, Sec. V C) as
//! implemented in SpECTRE (Moxon et al. 2021, arXiv:2110.08635, Sec. II C, eqs. 9–15): on each null hypersurface
//!
//! 1. the worldtube data are turned into Bondi-like boundary values in the Cauchy angles ([`super::boundary`]);
//! 2. the evolved angular coordinates x^A(x̂) give the spin-weighted Jacobians ĉ, d̂ and the conformal factor
//!    ω̂ = ½√(|d̂|² − |ĉ|²) (eqs. 13–14); the boundary values are interpolated spectrally to x^A(x̂) and transformed to
//!    the partially flat gauge (eq. 15; SpECTRE's `GaugeTransformBoundaryData`);
//! 3. the hypersurface equations for β, Q, U, W, H are integrated from the worldtube to null infinity
//!    ([`super::equations`], [`super::radial`]); after U, its value at null infinity 𝒰⁽⁰⁾ is removed (Û = 𝒰 − 𝒰⁽⁰⁾) and
//!    gives ∂_û x^i = Re(conj(𝒰⁽⁰⁾) ð̂x^i) and ∂_û ω̂ (eq. 12);
//! 4. ∂_û J = H steps J; the inertial retarded time obeys ∂_û ů = e^{2β̂} at null infinity.
//!
//! At null infinity (SpECTRE's `ScriPlusValues`): the strain h = conj(J⁽¹⁾ + ð̂ð̂ů), the news
//! N = e^{−2β⁽⁰⁾}(∂_u J̄⁽¹⁾ + ð̄ð̄ e^{2β⁽⁰⁾}) = ∂_ů h, and B with Ψ₄ = ∂_ů B, where A⁽¹⁾ = −2R ∂_y A at y = 1.
//! These are the conventions of SpECTRE and of the SXS catalogue's CCE waveforms (spin weight −2).

use super::boundary::{bondi_boundary, BondiBoundary, CartesianWorldtube};
use super::complex::C64;
use super::equations as eq;
use super::radial::Radial;
use super::swsh::{Grid, Interpolator};
use rayon::prelude::*;

/// A source of worldtube data: the 3+1 metric on the sphere at any time in its range.
pub trait WorldtubeSource: Sync {
    /// The data at time `t` on the points of `grid`.
    fn slice(&self, t: f64, grid: &Grid) -> CartesianWorldtube;
    /// The times the source covers.
    fn time_range(&self) -> (f64, f64);
}

/// The numerical parameters of a characteristic evolution.
#[derive(Clone, Debug)]
pub struct CceParams {
    /// Angular resolution (the SpECTRE default for binaries is 20; 12–16 suffices for most tests).
    pub l_max: usize,
    /// Radial Gauss–Lobatto points (SpECTRE: 12–15).
    pub n_radial: usize,
    /// The time step (classical 4th-order Runge–Kutta).
    pub dt: f64,
    /// Modes above this l are removed from H every step (SpECTRE: l_max − 2).
    pub l_filter: usize,
    pub radial_filter_alpha: f64,
    pub radial_filter_half_power: u32,
    pub t_start: f64,
    pub t_end: f64,
    /// Points per ring of the angular grid (default 2 l_max + 2: an even number keeps φ + π on the grid, so the aliasing
    /// of nonlinear products, m → m ± n_φ, keeps the parity of m; with 2 l_max + 1 it seeded odd m from even-m data).
    pub n_phi: usize,
    /// Filter the evolved J to l ≤ `l_filter` after every step and on the first hypersurface, not only H = ∂_u J
    /// (default on). Off filters H alone: J then keeps the modes above `l_filter` of its first hypersurface, which H,
    /// filtered, never changes, while the other fields have content there; on a binary's worldtube data that mismatch
    /// grows without bound. The angular coordinates are filtered too, through their velocity (without it a rotating
    /// off-centre case runs away), with ∂_û R̂ taken along the filtered motion; the inertial time is not filtered.
    pub filter_state: bool,
    /// How `filter_state` filters J and the angular coordinates after every step.
    pub state_filter: StateFilter,
    /// Convert the volume's angular derivatives from constant y to constant Bondi radius ([`BondiEths`]; default on).
    /// Off only for diagnostics: without it every worldtube with an angle-dependent Bondi radius is evolved wrongly.
    pub bondi_radius_derivatives: bool,
}

impl CceParams {
    pub fn new(l_max: usize, n_radial: usize, dt: f64, t_start: f64, t_end: f64) -> Self {
        Self { l_max, n_radial, dt, l_filter: l_max.saturating_sub(2), radial_filter_alpha: 35.0, radial_filter_half_power: 64, t_start, t_end, n_phi: 2 * l_max + 2, filter_state: true, state_filter: StateFilter::Replace, bondi_radius_derivatives: true }
    }
}

/// How a step filters the evolved state ([`CceParams::state_filter`]). The two forms differ by rounding only.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum StateFilter {
    /// A field is replaced by its modes up to `l_filter`, through a forward and an inverse transform of all of them. Their
    /// rounding error adds up with the number of steps.
    #[default]
    Replace,
    /// The modes above `l_filter` are subtracted ([`Grid::part_above`]). The modes that stay are not rewritten, so their
    /// rounding error does not add up.
    Remove,
    /// Not filtered (to find out what the filter does).
    #[doc(hidden)]
    Off,
}

/// What a step does to the state beside the equations, and its rounding (`verification/cce-rounding-0.20/PLAN.md`).
#[doc(hidden)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct StateUpdate {
    pub j: StateFilter,
    pub x: StateFilter,
    /// The digits that the sums lose are carried to the next step (compensated summation).
    pub compensated: bool,
}

/// The digits lost so far in the sums of the state.
struct Lost {
    j: Vec<C64>,
    x: Vec<[f64; 3]>,
    u_in: Vec<f64>,
}

/// Adds `b` to `a`; `lost` is what earlier sums added too much.
#[inline]
fn add_compensated(a: &mut f64, b: f64, lost: &mut f64) {
    let b = b - *lost;
    let sum = *a + b;
    *lost = (sum - *a) - b;
    *a = sum;
}

/// The values at null infinity on one hypersurface, at the evolution grid's points.
#[derive(Clone, Debug)]
pub struct ScriSample {
    /// The retarded time û of the hypersurface (the Cauchy time at the worldtube).
    pub u: f64,
    /// The asymptotically inertial retarded time ů at each point.
    pub u_inertial: Vec<f64>,
    /// ∂_û ů = e^{2β} at null infinity at each point.
    pub du_inertial: Vec<f64>,
    pub strain: Vec<C64>,
    pub news: Vec<C64>,
    /// B, with Ψ₄ = ∂_ů B (SXS convention).
    pub psi4_integral: Vec<C64>,
}

/// The evolved state.
#[derive(Clone)]
pub(crate) struct State {
    /// J on the volume (n_radial × n_angular).
    pub(crate) j: Vec<C64>,
    /// The Cauchy coordinates of the evolution grid's points, as Cartesian unit vectors x^i(x̂).
    x: Vec<[f64; 3]>,
    /// The inertial retarded time at null infinity.
    u_in: Vec<f64>,
}

struct Deriv {
    j: Vec<C64>,
    x: Vec<[f64; 3]>,
    u_in: Vec<f64>,
}

/// A characteristic evolution.
pub struct Cce<'a> {
    pub params: CceParams,
    pub grid: Grid,
    pub radial: Radial,
    source: &'a dyn WorldtubeSource,
    pub(crate) state: State,
    t: f64,
    /// How a step updates the state.
    #[doc(hidden)]
    pub update: StateUpdate,
    lost: Option<Lost>,
}

/// ð̂-type derivatives of a volume quantity, shell by shell.
fn vol_eths(grid: &Grid, s: i64, ops: &[i8], f: &[C64], n_ang: usize) -> Vec<C64> {
    let shells: Vec<Vec<C64>> = f.par_chunks(n_ang).map(|sh| grid.eths(s, ops, sh)).collect();
    shells.concat()
}


/// ð-type derivatives of a volume quantity at constant Bondi radius r = 2R/(1 − y), from the numerical ones at
/// constant y (SpECTRE's `ApplySwshJacobianInplace`, SwshDerivatives.hpp): with ð′ at constant y and the worldtube's
/// R(x̂) (`eth_r` = ðR/R, `eth_eth_r` = ððR/R, `eth_ethbar_r` = ðð̄R/R),
///
/// ðF = ð′F − (1 − y)(ðR/R) ∂_y F,
/// ððF = ð′ð′F − (1 − y)(2 (ðR/R) ð′∂_y F + (ððR/R) ∂_y F) + (1 − y)² (ðR/R)² ∂²_y F,
/// ðð̄F = ð′ð̄′F − (1 − y)((ðR/R) ð̄′∂_y F + (ð̄R/R) ð′∂_y F + (ðð̄R/R) ∂_y F) + (1 − y)² |ðR/R|² ∂²_y F,
///
/// and ð̄ð̄ as the conjugate pattern of ðð. SpECTRE writes the second derivatives with −(1 − y)² and ð∂_y F at constant
/// r (ð∂_y F = ð′∂_y F − (1 − y)(ðR/R) ∂²_y F), which is the same; with ð′∂_y F the (1 − y)² term is +.
pub(crate) struct BondiEths<'a> {
    pub grid: &'a Grid,
    pub rad: &'a Radial,
    pub eth_r: &'a [C64],
    pub eth_eth_r: &'a [C64],
    pub eth_ethbar_r: &'a [C64],
}

impl BondiEths<'_> {
    /// The derivative `ops` ([1] = ð, [-1] = ð̄, [1, 1], [-1, -1], [-1, 1] or [1, -1]) of the spin-s volume field `f`
    /// (n_radial shells of the grid's points) at constant Bondi radius.
    pub fn eths(&self, s: i64, ops: &[i8], f: &[C64]) -> Vec<C64> {
        let (grid, rad) = (self.grid, self.rad);
        let na = grid.size();
        let omy = rad.one_minus_y();
        let mut out = vol_eths(grid, s, ops, f, na);
        let dy = rad.dy(f, na);
        let er = |k: usize| self.eth_r[k % na];
        match ops {
            [1] => out.iter_mut().enumerate().for_each(|(k, o)| *o -= dy[k] * er(k) * omy[k / na]),
            [-1] => out.iter_mut().enumerate().for_each(|(k, o)| *o -= dy[k] * er(k).conj() * omy[k / na]),
            [1, 1] => {
                let dydy = rad.dy(&dy, na);
                let eth_dy = vol_eths(grid, s, &[1], &dy, na);
                out.iter_mut().enumerate().for_each(|(k, o)| {
                    let (e, w) = (er(k), omy[k / na]);
                    *o += e * e * dydy[k] * (w * w) - (e * eth_dy[k] * 2.0 + self.eth_eth_r[k % na] * dy[k]) * w;
                })
            }
            [-1, -1] => {
                let dydy = rad.dy(&dy, na);
                let ethbar_dy = vol_eths(grid, s, &[-1], &dy, na);
                out.iter_mut().enumerate().for_each(|(k, o)| {
                    let (e, w) = (er(k).conj(), omy[k / na]);
                    *o += e * e * dydy[k] * (w * w) - (e * ethbar_dy[k] * 2.0 + self.eth_eth_r[k % na].conj() * dy[k]) * w;
                })
            }
            [-1, 1] | [1, -1] => {
                let dydy = rad.dy(&dy, na);
                let eth_dy = vol_eths(grid, s, &[1], &dy, na);
                let ethbar_dy = vol_eths(grid, s, &[-1], &dy, na);
                out.iter_mut().enumerate().for_each(|(k, o)| {
                    let (e, w) = (er(k), omy[k / na]);
                    *o += e * e.conj() * dydy[k] * (w * w) - (e * ethbar_dy[k] + e.conj() * eth_dy[k] + self.eth_ethbar_r[k % na] * dy[k]) * w;
                })
            }
            _ => unreachable!("derivative {ops:?}"),
        }
        out
    }
}

/// The spin-weighted Jacobians ĉ, d̂ and the conformal factor ω̂ = ½√(|d̂|² − |ĉ|²) of the map x̂ ↦ x^A(x̂) given by the
/// Cartesian points `x` (normalised to the unit sphere), and the angles (θ, φ) of those points.
#[allow(clippy::type_complexity)]
fn jacobian(grid: &Grid, x: &[[f64; 3]]) -> (Vec<C64>, Vec<C64>, Vec<f64>, Vec<f64>, Vec<f64>) {
    let n = grid.size();
    let unit: Vec<[f64; 3]> = x.iter().map(|v| {
        let r = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        [v[0] / r, v[1] / r, v[2] / r]
    }).collect();
    let theta: Vec<f64> = unit.iter().map(|v| (v[0] * v[0] + v[1] * v[1]).sqrt().atan2(v[2])).collect();
    let phi: Vec<f64> = unit.iter().map(|v| v[1].atan2(v[0])).collect();
    // ∂_θ̂ x^i and (1/sin θ̂) ∂_φ̂ x^i from ð̂ x^i = −∂_θ̂ x^i − i (1/sin θ̂) ∂_φ̂ x^i
    let ethx: Vec<Vec<C64>> = (0..3).map(|i| grid.eth(0, &unit.iter().map(|v| C64::real(v[i])).collect::<Vec<_>>())).collect();
    let mut c = vec![C64::ZERO; n];
    let mut d = vec![C64::ZERO; n];
    for p in 0..n {
        let (st, ct, sp, cp) = (theta[p].sin(), theta[p].cos(), phi[p].sin(), phi[p].cos());
        // m[i][A]: derivative i ∈ {θ̂, φ̂/sin θ̂} of the source angle A ∈ {θ, sin θ φ}
        let mut m = [[0.0; 2]; 2];
        for (i, row) in m.iter_mut().enumerate() {
            let dx: [f64; 3] = std::array::from_fn(|k| if i == 0 { -ethx[k][p].re } else { -ethx[k][p].im });
            row[0] = cp * ct * dx[0] + ct * sp * dx[1] - st * dx[2];
            row[1] = -sp * dx[0] + cp * dx[1];
        }
        c[p] = C64::new(m[0][0] - m[1][1], m[1][0] + m[0][1]);
        d[p] = C64::new(m[0][0] + m[1][1], -m[1][0] + m[0][1]);
    }
    let omega: Vec<f64> = (0..n).map(|p| 0.5 * (d[p].norm_sqr() - c[p].norm_sqr()).sqrt()).collect();
    (c, d, omega, theta, phi)
}

/// A boundary value of the Cauchy gauge interpolated to the Cauchy coordinates x^A(x̂) of the evolution points.
struct GaugeMap {
    c: Vec<C64>,
    d: Vec<C64>,
    omega: Vec<f64>,
    eth_omega: Vec<C64>,
    interp: [Interpolator; 3],
}

impl GaugeMap {
    fn new(grid: &Grid, x: &[[f64; 3]]) -> Self {
        let (c, d, omega, theta, phi) = jacobian(grid, x);
        let eth_omega = grid.eth(0, &omega.iter().map(|&w| C64::real(w)).collect::<Vec<_>>());
        let interp = [0i64, 1, 2].map(|s| Interpolator::new(s, grid.l_max, &theta, &phi));
        Self { c, d, omega, eth_omega, interp }
    }

    /// The Cauchy-gauge spin-s field `f` (on the Cauchy grid) at the points x^A(x̂).
    fn at(&self, grid: &Grid, s: i64, f: &[C64]) -> Vec<C64> {
        self.interp[s as usize].apply(&grid.forward(s, f))
    }
}

fn real(v: &[f64]) -> Vec<C64> {
    v.iter().map(|&x| C64::real(x)).collect()
}

impl<'a> Cce<'a> {
    /// A characteristic evolution of `source`, with J on the first hypersurface from the inverse-cubic ansatz
    /// J = A(1 − y) + B(1 − y)³ matching J and ∂_r J at the worldtube (Moxon et al. 2021, method 1 of Sec. II E; no
    /// (1 − y)² part, so no logarithms arise).
    pub fn new(params: CceParams, source: &'a dyn WorldtubeSource) -> Result<Self, String> {
        let (t0, t1) = source.time_range();
        if !(params.dt.is_finite() && params.dt > 0.0) {
            return Err(format!("the time step du = {} must be positive", params.dt));
        }
        if params.t_start < t0 - 1e-12 || params.t_end > t1 + 1e-12 {
            return Err(format!("the evolution [{}, {}] lies outside the worldtube data [{t0}, {t1}]", params.t_start, params.t_end));
        }
        let grid = Grid::with_n_phi(params.l_max, params.n_phi);
        let radial = Radial::new(params.n_radial, params.radial_filter_alpha, params.radial_filter_half_power);
        let n = grid.size();
        let bb = bondi_boundary(&grid, &source.slice(params.t_start, &grid));
        let mut j = vec![C64::ZERO; params.n_radial * n];
        for (i, &y) in radial.y.iter().enumerate() {
            let omy = 1.0 - y;
            for p in 0..n {
                let a = (bb.j[p] * 3.0 + bb.dr_j[p] * bb.r[p]) * 0.25;
                let b = (bb.j[p] + bb.dr_j[p] * bb.r[p]) * -0.0625;
                j[i * n + p] = a * omy + b * omy.powi(3);
            }
        }
        if params.filter_state && params.l_filter < grid.l_max {
            j.par_chunks_mut(n).for_each(|sh| grid.filter(2, sh, params.l_filter));
        }
        let x = grid.unit_vectors();
        let u_in = vec![params.t_start; n];
        let t = params.t_start;
        let update = StateUpdate { j: params.state_filter, x: params.state_filter, compensated: false };
        Ok(Self { params, grid, radial, source, state: State { j, x, u_in }, t, update, lost: None })
    }

    /// Replace J on the first hypersurface by `f(r, θ, φ)` of the Bondi-like radius r = 2R/(1 − y) (∞ at null
    /// infinity), for tests with exact data (Barkett et al. 2019 set J from the analytic solution).
    pub fn set_initial_j(&mut self, f: &dyn Fn(f64, f64, f64) -> C64) {
        let grid = &self.grid;
        let bb = bondi_boundary(grid, &self.source.slice(self.params.t_start, grid));
        let n = grid.size();
        for (i, &y) in self.radial.y.iter().enumerate() {
            for p in 0..n {
                let r = if i + 1 == self.radial.n { f64::INFINITY } else { 2.0 * bb.r[p] / (1.0 - y) };
                self.state.j[i * n + p] = f(r, grid.theta[p], grid.phi[p]);
            }
        }
    }

    /// The current retarded time.
    pub fn time(&self) -> f64 {
        self.t
    }

    /// The right-hand side at time `t` for state `s`, and (if `scri`) the values at null infinity.
    fn rhs(&self, t: f64, s: &State, scri: bool) -> Result<(Deriv, Option<ScriSample>), String> {
        let grid = &self.grid;
        let rad = &self.radial;
        let (na, nr) = (grid.size(), rad.n);
        let last = (nr - 1) * na;
        let bb: BondiBoundary = bondi_boundary(grid, &self.source.slice(t, grid));
        let g = GaugeMap::new(grid, &s.x);
        // interpolated Cauchy-gauge boundary values
        let r_c = g.at(grid, 0, &real(&bb.r));
        let du_r_over_r_c = g.at(grid, 0, &bb.du_r.iter().zip(&bb.r).map(|(d, r)| C64::real(d / r)).collect::<Vec<_>>());
        let beta_c = g.at(grid, 0, &real(&bb.beta));
        let u_c = g.at(grid, 1, &bb.u);
        let dr_u_c = g.at(grid, 1, &bb.dr_u);
        let w_c = g.at(grid, 0, &real(&bb.w));
        let du_j_c = g.at(grid, 2, &bb.du_j);
        let eom = &g.eth_omega;
        // evolution-gauge R̂ = ω̂ R(x̂), β̂ = β(x̂) − ½ ln ω̂
        let r_hat: Vec<C64> = (0..na).map(|p| C64::real(r_c[p].re * g.omega[p])).collect();
        let beta_hat: Vec<C64> = (0..na).map(|p| C64::real(beta_c[p].re - 0.5 * g.omega[p].ln())).collect();
        // volume quantities independent of the integration
        let omy = rad.one_minus_y();
        let rv: Vec<C64> = (0..nr * na).map(|k| r_hat[k % na]).collect();
        let eth_r_b: Vec<C64> = grid.eth(0, &r_hat).iter().zip(&r_hat).map(|(e, r)| *e / *r).collect();
        let eth_r: Vec<C64> = (0..nr * na).map(|k| eth_r_b[k % na]).collect();
        // ð at constant Bondi radius from ð′ at constant y (SpECTRE `ApplySwshJacobianInplace`, SwshDerivatives.hpp):
        // ðF = ð′F − (1 − y)(ðR/R) ∂_y F, and for the second derivatives the (1 − y)² and (1 − y) terms below
        let eth_eth_r_b: Vec<C64> = grid.eths(0, &[1, 1], &r_hat).iter().zip(&r_hat).map(|(e, r)| *e / *r).collect();
        let eth_ethbar_r_b: Vec<C64> = grid.eths(0, &[-1, 1], &r_hat).iter().zip(&r_hat).map(|(e, r)| *e / *r).collect();
        let zero = vec![C64::ZERO; na];
        let jac = if self.params.bondi_radius_derivatives {
            BondiEths { grid, rad, eth_r: &eth_r_b, eth_eth_r: &eth_eth_r_b, eth_ethbar_r: &eth_ethbar_r_b }
        } else {
            BondiEths { grid, rad, eth_r: &zero, eth_eth_r: &zero, eth_ethbar_r: &zero }
        };
        let jeths = |s: i64, ops: &[i8], f: &[C64]| -> Vec<C64> { jac.eths(s, ops, f) };
        let j = &s.j;
        let kv: Vec<C64> = j.iter().map(|x| (1.0 + x.norm_sqr()).sqrt().into()).collect();
        let dy_j = rad.dy(j, na);
        let om_at = |k: usize| omy[k / na];

        // β
        let s_beta: Vec<C64> = (0..nr * na).map(|k| eq::beta_integrand(dy_j[k], j[k], om_at(k))).collect();
        let beta = rad.integrate(&s_beta, &beta_hat, na);
        let dy_beta = s_beta;
        let exp2b: Vec<C64> = beta.iter().map(|b| (*b * 2.0).exp()).collect();

        // Q: boundary value (SpECTRE GaugeAdjustedBoundaryValue<BondiQ>)
        let q_b: Vec<C64> = (0..na)
            .map(|p| {
                let (jb, djb, kb) = (j[p], dy_j[p], kv[p]);
                let (w, c, d, e) = (g.omega[p], g.c[p], g.d[p], eom[p]);
                let (rh, bh) = (r_hat[p], beta_hat[p]);
                let dru = dr_u_c[p];
                let jd = jb * djb.conj() + djb * jb.conj();
                let drhat_u = (d.conj() * dru - c * dru.conj()) * (0.5 / (w * w * w))
                    - ((e * kb - e.conj() * jb) * (djb * djb.conj() - jd * jd * 0.25 / (kb * kb) - 1.0) + (-e.conj() * djb + e * 0.5 / kb * jd) * 2.0) * (bh * 2.0).exp()
                        / (rh * rh * w);
                rh * rh * (-bh * 2.0).exp() * (jb * drhat_u.conj() + kb * drhat_u)
            })
            .collect();
        let eth_beta = jeths(0, &[1], &beta);
        let eth_dy_beta = jeths(0, &[1], &dy_beta);
        let jjbar: Vec<C64> = j.iter().map(|x| C64::real(x.norm_sqr())).collect();
        let eth_j_jbar = jeths(0, &[1], &jjbar);
        let jbar_dyj: Vec<C64> = j.iter().zip(&dy_j).map(|(a, b)| a.conj() * *b).collect();
        let eth_jbar_dy_j = jeths(0, &[1], &jbar_dyj);
        let ethbar_dy_j = jeths(2, &[-1], &dy_j);
        let ethbar_j = jeths(2, &[-1], j);
        let s_q: Vec<C64> = (0..nr * na)
            .map(|k| eq::q_pole(eth_beta[k]) + eq::q_regular(dy_beta[k], dy_j[k], j[k], eth_dy_beta[k], eth_j_jbar[k], eth_jbar_dy_j[k], ethbar_dy_j[k], ethbar_j[k], eth_r[k], kv[k]) * om_at(k))
            .collect();
        let q = rad.integrate_pole(&s_q, &q_b, na);

        // U (𝒰 first): boundary value
        let u_b: Vec<C64> = (0..na)
            .map(|p| {
                let (w, c, d, e) = (g.omega[p], g.c[p], g.d[p], eom[p]);
                (d.conj() * u_c[p] - c * u_c[p].conj()) * (0.5 / (w * w)) + (beta_hat[p] * 2.0).exp() / (r_hat[p] * w) * (e.conj() * j[p] - e * kv[p])
            })
            .collect();
        let dy_u: Vec<C64> = (0..nr * na).map(|k| eq::u_integrand(exp2b[k], j[k], q[k], kv[k], rv[k])).collect();
        let mut u = rad.integrate(&dy_u, &u_b, na);
        let u0: Vec<C64> = u[last..].to_vec();
        for k in 0..nr * na {
            u[k] -= u0[k % na];
        }
        // the gauge's time derivatives
        let ethbar_u0 = grid.ethbar(1, &u0);
        let ethx: Vec<Vec<C64>> = (0..3).map(|i| grid.eth(0, &s.x.iter().map(|v| C64::real(v[i])).collect::<Vec<_>>())).collect();
        let mut dx: Vec<[f64; 3]> = (0..na).map(|p| std::array::from_fn(|i| (u0[p].conj() * ethx[i][p]).re)).collect();
        // filtered as the evolved coordinates are, so that dx is the velocity they actually have
        if self.params.filter_state && self.params.l_filter < grid.l_max {
            for i in 0..3 {
                let mut f: Vec<C64> = dx.iter().map(|v| C64::real(v[i])).collect();
                grid.filter(0, &mut f, self.params.l_filter);
                dx.iter_mut().zip(&f).for_each(|(v, w)| v[i] = w.re);
            }
        }
        let du_om: Vec<f64> = (0..na).map(|p| 0.25 * (ethbar_u0[p] + ethbar_u0[p].conj()).re * g.omega[p] + 0.5 * (u0[p] * eom[p].conj() + u0[p].conj() * eom[p]).re).collect();
        // ∂_û R̂ / R̂ along the coordinates' actual motion dx (plan_memory.md step 1): R̂ = ω̂(x) R(n(x), û), so
        // ∂_û R̂/R̂ = (∂_û R)/R + ∇R · ṅ / R + ∂_û ω̂/ω̂, with ∇R the gradient of R's spectral interpolant at n = x/|x| and
        // ∂_û ω̂ the derivative of ω̂(x) (the formula of `jacobian`) along dx by central differences. Formulas in U⁽⁰⁾
        // assume dx = Re(conj(U⁽⁰⁾) ð̂x) unfiltered; with the filter they differ, and the news, which uses ∂_û R̂/R̂,
        // drifted away from ∂_ů of the strain, which uses R̂ itself.
        let du_om_dx: Vec<f64> = {
            let big = dx.iter().flat_map(|v| v.iter()).fold(0.0f64, |a, b| a.max(b.abs()));
            if big > 0.0 {
                let eps = 1e-4 / big;
                let at = |sg: f64| -> Vec<f64> {
                    let xs: Vec<[f64; 3]> = s.x.iter().zip(&dx).map(|(a, b)| std::array::from_fn(|i| a[i] + sg * eps * b[i])).collect();
                    jacobian(grid, &xs).2
                };
                let (wp, wm) = (at(1.0), at(-1.0));
                (0..na).map(|p| (wp[p] - wm[p]) / (2.0 * eps)).collect()
            } else {
                vec![0.0; na]
            }
        };
        let eth_r_at = g.at(grid, 1, &grid.eth(0, &real(&bb.r)));
        let r_plain: Vec<C64> = (0..na).map(|p| r_c[p]).collect();
        let du_r_b: Vec<C64> = (0..na)
            .map(|p| {
                let xv = s.x[p];
                let len = (xv[0] * xv[0] + xv[1] * xv[1] + xv[2] * xv[2]).sqrt();
                let nv: [f64; 3] = std::array::from_fn(|i| xv[i] / len);
                let along: f64 = (0..3).map(|i| nv[i] * dx[p][i]).sum();
                let nd: [f64; 3] = std::array::from_fn(|i| (dx[p][i] - nv[i] * along) / len);
                let (th, ph) = ((nv[0] * nv[0] + nv[1] * nv[1]).sqrt().atan2(nv[2]), nv[1].atan2(nv[0]));
                let e_th = [th.cos() * ph.cos(), th.cos() * ph.sin(), -th.sin()];
                let e_ph = [-ph.sin(), ph.cos(), 0.0];
                let dot = |e: [f64; 3]| (0..3).map(|i| e[i] * nd[i]).sum::<f64>();
                // ðR = −(∂_θ R + i ∂_φ R / sin θ)
                let grad_r_ndot = -(eth_r_at[p].re * dot(e_th) + eth_r_at[p].im * dot(e_ph));
                du_r_over_r_c[p] + grad_r_ndot / r_plain[p] + du_om_dx[p] / g.omega[p]
            })
            .collect();
        let du_r: Vec<C64> = (0..nr * na).map(|k| du_r_b[k % na]).collect();

        // W: boundary value (Û = 𝒰 − 𝒰⁽⁰⁾ at the worldtube)
        let w_b: Vec<C64> = (0..na)
            .map(|p| {
                let (w, e) = (g.omega[p], eom[p]);
                let uh = u_b[p] - u0[p];
                w_c[p] + (w - 1.0) / r_hat[p] - 2.0 * du_om[p] / w - (e.conj() * uh + e * uh.conj()) / w
                    + (beta_hat[p] * 2.0).exp() * 0.5 / (r_hat[p] * w * w) * (e.conj() * e.conj() * j[p] + e * e * j[p].conj() - e * e.conj() * kv[p] * 2.0)
            })
            .collect();
        let ethbar_u = jeths(1, &[-1], &u);
        let eth_eth_beta = jeths(0, &[1, 1], &beta);
        let eth_ethbar_beta = jeths(0, &[-1, 1], &beta);
        let eth_ethbar_j = jeths(2, &[-1, 1], j);
        let eth_ethbar_j_jbar = jeths(0, &[-1, 1], &jjbar);
        let ethbar_dy_u = jeths(1, &[-1], &dy_u);
        let ethbar_ethbar_j = jeths(2, &[-1, -1], j);
        let s_w: Vec<C64> = (0..nr * na)
            .map(|k| {
                eq::w_pole(ethbar_u[k])
                    + eq::w_regular(dy_u[k], exp2b[k], j[k], q[k], eth_beta[k], eth_eth_beta[k], eth_ethbar_beta[k], eth_ethbar_j[k], eth_ethbar_j_jbar[k], eth_j_jbar[k], ethbar_dy_u[k], ethbar_ethbar_j[k], ethbar_j[k], eth_r[k], kv[k], rv[k])
                        * om_at(k)
            })
            .collect();
        let w = rad.integrate_pole(&s_w, &w_b, na);
        let dy_w = rad.dy(&w, na);

        // H: boundary value (SpECTRE GaugeAdjustedBoundaryValue<BondiH>)
        let jb: Vec<C64> = j[..na].to_vec();
        let djb: Vec<C64> = dy_j[..na].to_vec();
        let u0bar_j: Vec<C64> = (0..na).map(|p| u0[p].conj() * jb[p]).collect();
        let eth_u0bar_j = grid.eth(1, &u0bar_j);
        let eth_r_hat = grid.eth(0, &r_hat);
        let eth_u0 = grid.eth(1, &u0);
        let ethbar_jb = grid.ethbar(2, &jb);
        let h_b: Vec<C64> = (0..na)
            .map(|p| {
                let (w, c, d, e) = (g.omega[p], g.c[p], g.d[p], eom[p]);
                let kb = kv[p];
                let interp_j = (d * d * jb[p] + c * c * jb[p].conj() - c * d * kb * 2.0) * (0.25 / (w * w));
                let interp_k = (1.0 + interp_j.norm_sqr()).sqrt();
                let u0bar_eth_j = eth_u0bar_j[p] - jb[p] * ethbar_u0[p].conj() - u0[p].conj() * eth_r_hat[p] * djb[p] * 2.0 / r_hat[p];
                let cauchy_du_om = du_om[p] - 0.5 * (u0[p] * e.conj() + u0[p].conj() * e).re;
                let hc = du_j_c[p];
                (u0[p] * ethbar_jb[p] - u0[p] * eth_r_hat[p].conj() / r_hat[p] * djb[p] * 2.0 + u0bar_eth_j) * 0.5 - (djb[p] - jb[p]) * (2.0 * cauchy_du_om / w)
                    - ethbar_u0[p] * jb[p]
                    + eth_u0[p] * kb
                    + (d.conj() * d.conj() * hc + c * c * hc.conj() + c * d.conj() * (hc * interp_j.conj() + interp_j * hc.conj()) / interp_k) * (0.25 / (w * w))
                    + du_r_b[p] * djb[p] * 2.0
            })
            .collect();
        let dy_dy_j = rad.dy(&dy_j, na);
        let eth_u = jeths(1, &[1], &u);
        let ethbar_jbar_u = jeths(-1, &[-1], &u.iter().zip(j).map(|(a, b)| b.conj() * *a).collect::<Vec<_>>());
        let eth_q = jeths(1, &[1], &q);
        let ethbar_q = jeths(1, &[-1], &q);
        let ubar_dyj: Vec<C64> = u.iter().zip(&dy_j).map(|(a, b)| a.conj() * *b).collect();
        let eth_ubar_dy_j = jeths(1, &[1], &ubar_dyj);
        let ethbar_jbar_dy_j = jeths(0, &[-1], &jbar_dyj);
        let jq2b: Vec<C64> = (0..nr * na).map(|k| j[k].conj() * (q[k] - eth_beta[k] * 2.0)).collect();
        let ethbar_jq2b = jeths(-1, &[-1], &jq2b);
        let mut s_h = vec![C64::ZERO; nr * na];
        let mut lin = vec![C64::ZERO; nr * na];
        let mut linc = vec![C64::ZERO; nr * na];
        for k in 0..nr * na {
            let x = eq::HInputs {
                dy_dy_j: dy_dy_j[k],
                dy_j: dy_j[k],
                dy_w: dy_w[k],
                exp_2_beta: exp2b[k],
                j: j[k],
                q: q[k],
                u: u[k],
                w: w[k],
                eth_beta: eth_beta[k],
                eth_eth_beta: eth_eth_beta[k],
                eth_ethbar_beta: eth_ethbar_beta[k],
                eth_ethbar_j: eth_ethbar_j[k],
                eth_ethbar_j_jbar: eth_ethbar_j_jbar[k],
                eth_j_jbar: eth_j_jbar[k],
                eth_q: eth_q[k],
                eth_u: eth_u[k],
                eth_ubar_dy_j: eth_ubar_dy_j[k],
                ethbar_dy_j: ethbar_dy_j[k],
                ethbar_ethbar_j: ethbar_ethbar_j[k],
                ethbar_j: ethbar_j[k],
                ethbar_jbar_dy_j: ethbar_jbar_dy_j[k],
                ethbar_jbar_q_minus_2_eth_beta: ethbar_jq2b[k],
                ethbar_q: ethbar_q[k],
                ethbar_u: ethbar_u[k],
                du_r: du_r[k],
                eth_r: eth_r[k],
                k: kv[k],
                omy: om_at(k),
                r: rv[k],
            };
            s_h[k] = eq::h_pole(j[k], u[k], w[k], eth_u[k], ethbar_j[k], ethbar_jbar_u[k], ethbar_u[k], kv[k]) + eq::h_regular(&x) * om_at(k);
            let (l, lc) = eq::h_linear_factors(dy_j[k], j[k], om_at(k));
            lin[k] = l;
            linc[k] = lc;
        }
        let mut h = rad.integrate_h(&s_h, &lin, &linc, &h_b, na);
        // filter H (SpECTRE `FilterSwshVolumeQuantity<BondiH>`)
        if self.params.l_filter < grid.l_max {
            h.par_chunks_mut(na).for_each(|sh| grid.filter(2, sh, self.params.l_filter));
        }
        rad.filter(&mut h, na);
        if !h.iter().all(|v| v.is_finite()) {
            return Err(format!("the characteristic evolution is not finite at u = {t}"));
        }
        let du_in: Vec<f64> = exp2b[last..].iter().map(|v| v.re).collect();

        let sample = if scri {
            // ∂_u J at fixed Bondi radius: H − (∂_u R/R)(1 − y) ∂_y J; its ∂_y at y = 1
            let du_j: Vec<C64> = (0..nr * na).map(|k| h[k] - du_r[k] * om_at(k) * dy_j[k]).collect();
            let dy_du_j = rad.dy(&du_j, na);
            let eth_eth_uin = grid.eths(0, &[1, 1], &real(&s.u_in));
            // the news' angular term e^{−2β} ð̄ð̄ e^{2β} (conjugated below) from the same point values of e^{2β} = ∂_û ů
            // that the strain's ð̄ð̄ů integrates: then N = ∂_ů h on the grid. SpECTRE expands it as 2 ð̄ð̄β + 4 (ð̄β)²,
            // equal in the continuum, but not under the truncation of a β with high-l content: the aliasing of the
            // product rule made h₂₀ and ∫N₂₀ du drift apart on a binary's data (plan_memory.md step 1).
            let eth_eth_e2b = grid.eths(0, &[1, 1], &real(&du_in));
            let eth_dy_u = vol_eths(grid, 1, &[1], &dy_u[last..], na);
            let mut strain = Vec::with_capacity(na);
            let mut news = Vec::with_capacity(na);
            let mut b = Vec::with_capacity(na);
            for p in 0..na {
                let k = last + p;
                let rr = r_hat[p];
                strain.push((dy_j[k] * rr * -2.0 + eth_eth_uin[p]).conj());
                news.push(((-rr * (-beta[k] * 2.0).exp() * dy_du_j[k]) * 2.0 + eth_eth_e2b[p] / du_in[p]).conj());
                b.push(rr * 2.0 * (eth_dy_u[p].conj() + eth_r[k].conj() * dy_u[k].conj() + dy_du_j[k].conj()) / exp2b[k]);
            }
            Some(ScriSample { u: t, u_inertial: s.u_in.clone(), du_inertial: du_in.clone(), strain, news, psi4_integral: b })
        } else {
            None
        };
        Ok((Deriv { j: h, x: dx, u_in: du_in }, sample))
    }

    /// One classical Runge–Kutta step; returns the values at null infinity at the step's start.
    pub fn step(&mut self) -> Result<ScriSample, String> {
        let dt = step_size(self.t, self.params.t_end, self.params.dt);
        let s0 = self.state.clone();
        let add = |s: &State, d: &Deriv, f: f64| State {
            j: s.j.iter().zip(&d.j).map(|(a, b)| *a + *b * f).collect(),
            x: s.x.iter().zip(&d.x).map(|(a, b)| std::array::from_fn(|i| a[i] + b[i] * f)).collect(),
            u_in: s.u_in.iter().zip(&d.u_in).map(|(a, b)| a + b * f).collect(),
        };
        let (k1, sample) = self.rhs(self.t, &s0, true)?;
        let (k2, _) = self.rhs(self.t + 0.5 * dt, &add(&s0, &k1, 0.5 * dt), false)?;
        let (k3, _) = self.rhs(self.t + 0.5 * dt, &add(&s0, &k2, 0.5 * dt), false)?;
        let (k4, _) = self.rhs(self.t + dt, &add(&s0, &k3, dt), false)?;
        let comb = |a: &[C64], b: &[C64], c: &[C64], d: &[C64]| -> Vec<C64> { (0..a.len()).map(|i| (a[i] + (b[i] + c[i]) * 2.0 + d[i]) * (dt / 6.0)).collect() };
        let compensated = self.update.compensated;
        if compensated {
            let lost = self.lost.get_or_insert_with(|| Lost { j: vec![C64::ZERO; s0.j.len()], x: vec![[0.0; 3]; s0.x.len()], u_in: vec![0.0; s0.x.len()] });
            for ((a, b), l) in self.state.j.iter_mut().zip(comb(&k1.j, &k2.j, &k3.j, &k4.j)).zip(&mut lost.j) {
                add_compensated(&mut a.re, b.re, &mut l.re);
                add_compensated(&mut a.im, b.im, &mut l.im);
            }
            let sixth = |a: f64, b: f64, c: f64, d: f64| (a + 2.0 * (b + c) + d) * dt / 6.0;
            for p in 0..self.state.x.len() {
                for i in 0..3 {
                    add_compensated(&mut self.state.x[p][i], sixth(k1.x[p][i], k2.x[p][i], k3.x[p][i], k4.x[p][i]), &mut lost.x[p][i]);
                }
                add_compensated(&mut self.state.u_in[p], sixth(k1.u_in[p], k2.u_in[p], k3.u_in[p], k4.u_in[p]), &mut lost.u_in[p]);
            }
        } else {
            self.state.j = self.state.j.iter().zip(comb(&k1.j, &k2.j, &k3.j, &k4.j)).map(|(a, b)| *a + b).collect();
        }
        for p in 0..if compensated { 0 } else { self.state.x.len() } {
            for i in 0..3 {
                self.state.x[p][i] += (k1.x[p][i] + 2.0 * (k2.x[p][i] + k3.x[p][i]) + k4.x[p][i]) * dt / 6.0;
            }
            self.state.u_in[p] += (k1.u_in[p] + 2.0 * (k2.u_in[p] + k3.u_in[p]) + k4.u_in[p]) * dt / 6.0;
        }
        // J and the angular coordinates (whose velocity is filtered already: this removes only round-off); not the
        // inertial time, which does not act back on the evolution and whose rate e^{2β} the news differentiates
        // unfiltered (plan_memory.md step 1)
        if self.params.filter_state && self.params.l_filter < self.grid.l_max {
            let (grid, lf, na) = (&self.grid, self.params.l_filter, self.grid.size());
            match self.update.j {
                StateFilter::Replace => self.state.j.par_chunks_mut(na).for_each(|sh| grid.filter(2, sh, lf)),
                StateFilter::Remove => self.state.j.par_chunks_mut(na).for_each(|sh| {
                    let above = grid.part_above(2, sh, lf);
                    sh.iter_mut().zip(&above).for_each(|(v, w)| *v -= *w);
                }),
                StateFilter::Off => {}
            }
            for i in 0..if self.update.x == StateFilter::Off { 0 } else { 3 } {
                let mut f: Vec<C64> = self.state.x.iter().map(|v| C64::real(v[i])).collect();
                if self.update.x == StateFilter::Remove {
                    let above = grid.part_above(0, &f, lf);
                    self.state.x.iter_mut().zip(&above).for_each(|(v, w)| v[i] -= w.re);
                    continue;
                }
                grid.filter(0, &mut f, lf);
                for (v, w) in self.state.x.iter_mut().zip(&f) {
                    v[i] = w.re;
                }
            }
        }
        // the last step ends at t_end exactly (no rounding sliver left for another step)
        self.t = if dt == self.params.t_end - self.t { self.params.t_end } else { self.t + dt };
        Ok(sample.expect("asked for the values at null infinity"))
    }

    /// The values at null infinity at the current time (no step).
    pub fn sample(&self) -> Result<ScriSample, String> {
        Ok(self.rhs(self.t, &self.state, true)?.1.expect("asked for the values at null infinity"))
    }

    /// Evolve to `t_end`, returning the values at null infinity at every step (and at the end).
    pub fn run(&mut self) -> Result<Vec<ScriSample>, String> {
        let mut out = Vec::new();
        while self.t < self.params.t_end - 1e-6 * self.params.dt {
            out.push(self.step()?);
        }
        out.push(self.sample()?);
        Ok(out)
    }
}

/// The step from `t` towards `t_end`: `dt`, or the rest when it is at most `dt` (1 + 1e-6). Without the tolerance the
/// time accumulated by repeated addition of `dt` can fall short of `t_end` by a rounding error (1e-12 after 1000 steps
/// of 0.2), and a last step of that size gave two samples at almost the same time, which spoiled the output's
/// interpolation at its end.
pub fn step_size(t: f64, t_end: f64, dt: f64) -> f64 {
    let rest = t_end - t;
    if rest <= dt * (1.0 + 1e-6) { rest } else { dt }
}

/// The (l, m) modes (2 ≤ l ≤ `l_out`) of h, N and Ψ₄ at null infinity on a uniform grid of the inertial retarded time.
#[derive(Clone, Debug, Default)]
pub struct ScriModes {
    pub l_max: usize,
    /// The inertial retarded times.
    pub u: Vec<f64>,
    /// [time][mode index of (l, m), from l = 2]: see [`mode_list`].
    pub strain: Vec<Vec<C64>>,
    pub news: Vec<Vec<C64>>,
    pub psi4: Vec<Vec<C64>>,
}

/// The modes (l, m), 2 ≤ l ≤ l_max, in output order.
pub fn mode_list(l_max: usize) -> Vec<(usize, i64)> {
    (2..=l_max).flat_map(|l| (-(l as i64)..=(l as i64)).map(move |m| (l, m))).collect()
}

/// Lagrange weights and their derivatives at `x` for nodes `xs`.
fn lagrange(xs: &[f64], x: f64) -> (Vec<f64>, Vec<f64>) {
    let n = xs.len();
    let mut w = vec![0.0; n];
    let mut dw = vec![0.0; n];
    for a in 0..n {
        let mut p = 1.0;
        for b in 0..n {
            if b != a {
                p *= (x - xs[b]) / (xs[a] - xs[b]);
            }
        }
        w[a] = p;
        let mut s = 0.0;
        for c in 0..n {
            if c == a {
                continue;
            }
            let mut q = 1.0 / (xs[a] - xs[c]);
            for b in 0..n {
                if b != a && b != c {
                    q *= (x - xs[b]) / (xs[a] - xs[b]);
                }
            }
            s += q;
        }
        dw[a] = s;
    }
    (w, dw)
}

/// The values at null infinity, interpolated at every point from its own inertial time ů onto a common uniform grid
/// (spacing `du`, `order`-point Lagrange interpolation), then decomposed into spin −2 modes up to `l_out`. Ψ₄ is the
/// derivative of the interpolant of B.
pub fn scri_modes(grid: &Grid, samples: &[ScriSample], du: f64, l_out: usize, order: usize) -> ScriModes {
    let na = grid.size();
    let ns = samples.len();
    if ns < order {
        return ScriModes { l_max: l_out, ..Default::default() };
    }
    let u_lo = (0..na).map(|p| samples[0].u_inertial[p]).fold(f64::MIN, f64::max);
    let u_hi = (0..na).map(|p| samples[ns - 1].u_inertial[p]).fold(f64::MAX, f64::min);
    let nt = ((u_hi - u_lo) / du).floor() as usize + 1;
    let us: Vec<f64> = (0..nt).map(|i| u_lo + i as f64 * du).collect();
    let modes = mode_list(l_out);
    let mut out = ScriModes { l_max: l_out, u: us.clone(), ..Default::default() };
    let per_point: Vec<Vec<[C64; 3]>> = (0..na)
        .into_par_iter()
        .map(|p| {
            let times: Vec<f64> = samples.iter().map(|s| s.u_inertial[p]).collect();
            us.iter()
                .map(|&u| {
                    let i = times.partition_point(|&t| t <= u);
                    let start = i.saturating_sub(order / 2).min(ns - order);
                    let (w, dw) = lagrange(&times[start..start + order], u);
                    let mut v = [C64::ZERO; 3];
                    for a in 0..order {
                        let s = &samples[start + a];
                        v[0] += s.strain[p] * w[a];
                        v[1] += s.news[p] * w[a];
                        v[2] += s.psi4_integral[p] * dw[a];
                    }
                    v
                })
                .collect()
        })
        .collect();
    for ti in 0..nt {
        for (q, dest) in [&mut out.strain, &mut out.news, &mut out.psi4].into_iter().enumerate() {
            let f: Vec<C64> = (0..na).map(|p| per_point[p][ti][q]).collect();
            let a = grid.forward(-2, &f);
            dest.push(modes.iter().map(|&(l, m)| a[super::swsh::mode_index(l, m)]).collect());
        }
    }
    out
}
