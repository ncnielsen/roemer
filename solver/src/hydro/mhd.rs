//! Ideal general-relativistic magnetohydrodynamics: the magnetic field of the cell-centred fluid,
//! kept divergence-free by evolving the vector potential on a staggered grid in the generalized Lorenz gauge.
//!
//! **What and why.** The frontier reproduction (`verification/frontier-bns`) repeats the work of Wen, Kalinani, Chabanov, Campanelli, Ciolfi & Zlochower
//! 2026 (arXiv:2605.30548, model 0000), who evolve the magnetised neutron stars with IllinoisGRMHD (IGM: Etienne,
//! Paschalidis, Haas, Mösta & Shapiro 2015, Class. Quantum Grav. 32, 175009, arXiv:1501.07276): "IGM evolves the
//! vector potential using the generalized Lorenz gauge [Etienne, Paschalidis, Liu & Shapiro 2012, Phys. Rev. D 85,
//! 024013, arXiv:1110.4633] and computes the magnetic field from its curl", reconstructs with PPM, and takes the
//! fluxes from the HLL(E) solver (their sec. II). The same choices are made here:
//!
//! - **Variables** (Etienne et al. 2015, eqs. 7, 14–17): the densitized field B̃^i = √γ B^i (B^i the field the
//!   Eulerian observer measures) is the curl of the covariant vector potential, B̃^i = ε̃^{ijk} ∂_j A_k; the evolved
//!   variables are A_i and the densitized scalar potential Φ̃ = √γ Φ. The induction equation becomes
//!   ∂_t A_i = ε̃_{ijk} v^j B̃^k − ∂_i(αΦ − β^j A_j) (eq. 16, v^i = u^i/u⁰ = α v^i_(n) − β^i), the gauge
//!   ∂_t Φ̃ + ∂_j(α√γ A^j − β^j Φ̃) = −ξ α Φ̃ (eq. 17), ξ "typically 1.5/Δt_max" of the coarsest level.
//! - **Staggering** (their Table 1, our cells being IGM's (i, j, k)): B̃^x on the x-faces, A_x on the x-edges
//!   (centre in x, vertices in y and z), Φ̃ on the vertices, which are the points of the box's spacetime grid.
//!   The discrete curl (their eqs. 27–30) has a discrete divergence of zero to round-off, in every cell of every
//!   box, whatever the interpolation of A between levels ("evolving the vector potential enables us to use any
//!   interpolation scheme at AMR refinement boundaries without introducing nonzero divergence", sec. 3.2).
//! - **Fluxes of D, S_i, τ** with the magnetic field: the Valencia GRMHD equations of Antón, Zanotti, Miralles,
//!   Martí, Ibáñez, Font & Pons 2006 (ApJ 637, 296, arXiv:astro-ph/0506063), in the form of Giacomazzo & Rezzolla
//!   2007 (Class. Quantum Grav. 24, S235, arXiv:gr-qc/0701109, eqs. 21–29): with b^μ the comoving field (b² its
//!   square, αb⁰ = W B^i v_i), p* = p + b²/2,
//!   D = √γ ρW, S_j = √γ [(ρhW² + B²) v_j − (B·v) B_j], τ = √γ [ρhW² − p + B²/2 + (B² v² − (B·v)²)/2] − D,
//!   F^a(S_j) = S_j (αv^a − β^a) − √γ α (B_j/W² + (B·v) v_j) B^a + √γ α p* δ^a_j,
//!   F^a(τ) = τ (αv^a − β^a) + √γ α p* v^a − √γ α (B·v) B^a.
//!   The geometric sources keep the form of [`crate::hydro::fluid3d`] with the total stress
//!   S^{jk} = (ρh + b²) W² v^j v^k + p* γ^{jk} − b_⊥^j b_⊥^k, b_⊥^j = B^j/W + W (B·v) v^j.
//! - **Speeds**: IGM's approximate dispersion relation (Etienne et al. 2015, eqs. 22–24), ω² = [v_A² + c_s²(1 − v_A²)]
//!   k² in the comoving frame, v_A² = b²/(ρh + b²): the sound speed of the hydrodynamic speeds of Font et al.
//!   replaced by v₀² = v_A² + c_s² (1 − v_A²), which solves the same isotropic dispersion relation. With B = 0 it is
//!   the sound speed, operation for operation.
//! - **Riemann solver**: HLLE (Etienne et al. 2015, eq. 25; Harten, Lax & van Leer 1983) for D, S_i, τ; for the
//!   induction equation the two-dimensional HLL formula at the edges (their eq. 33, from Del Zanna, Bucciantini &
//!   Londrillo 2003, A&A 400, 397), with the velocities reconstructed twice (first across the faces, then along
//!   them) and the speeds of the two neighbouring faces, as IGM does ([`crate::hydro::mhd::block`]).
//! - **Primitive recovery**: the paper names the inversions of Palenzuela, Liebling, Neilsen et al. 2015 (Phys.
//!   Rev. D 92, 044045, arXiv:1505.01607, appendix A) and Newman & Hamlin 2014 (SIAM J. Sci. Comput. 36, B661) for
//!   its tabulated EOS. Palenzuela et al.'s is implemented: one unknown x = hW (h the specific enthalpy), the
//!   order-unity variables q = τ/D, r = S²/D², s = B²/D, t = B·S/D^{3/2} (D, S, B undensitized), and for each x
//!   Ŵ⁻² = 1 − [x² r + (2x + s) t²]/[x² (x + s)²], ρ̂ = D/Ŵ,
//!   ε̂ = Ŵ − 1 + (x/Ŵ)(1 − Ŵ²) + Ŵ [q − s + t²/(2x²) + s/(2Ŵ²)], and the root of f(x) = x − (1 + ε̂ + P(ρ̂, ε̂)/ρ̂) Ŵ
//!   bracketed by 1 + q − s and 2 + 2q − s (their eq. A8, the order of the bounds corrected), found by Brent's
//!   method. The equation of state enters only through P(ρ, ε) ([`Eos::pressure`]): a three-parameter
//!   equation of state P(ρ, ε, Y_e) plugs in by adding its third argument (Palenzuela et al. evolve D Y_e and
//!   read Y_e = DY_e/D before the solve). A cell with B = 0 takes the hydrodynamic recovery of
//! [`crate::hydro::fluid3d`] (the same equations; so that a run with B = 0 is computationally equivalent, identical to
//! the last bit to the hydrodynamic run); the   atmosphere, the floors and the fallbacks of the hydrodynamic recovery
//! are kept.
//!
//! **Units.** As in IGM (b^μ = B^μ_(u)/√(4π), eq. 7) the field is in Heaviside–Lorentz form, magnetic pressure b²/2;
//! with G = c = M_sun = 1 a code unit of field is √(4π ρ_u) c = [`B_UNIT_GAUSS`] gauss (ρ_u =
//! [`crate::hydro::eos::DENSITY_UNIT_CGS`]).

#![allow(clippy::needless_range_loop)] // index loops follow the tensor notation

use crate::hydro::eos::Eos;
use crate::hydro::fluid3d::{lower, Cons5, Metric, Prim5, Valencia, SYM, COLLAPSED_LAPSE};

pub mod block;

/// One code unit of magnetic field in gauss: √(4π ρ_u) c with the density unit ρ_u of G = c = M_sun = 1 (the
/// field in Heaviside–Lorentz form, magnetic pressure b²/2).
pub const B_UNIT_GAUSS: f64 = 8.351_966_458e19;

/// One code unit of energy in erg: M_sun c² (G = c = M_sun = 1), 1.787 × 10⁵⁴ erg. Wen et al. 2026's initial magnetic
/// energy of 2.5 × 10⁴⁹ erg is 1.399 × 10⁻⁵ of it (`[fluid] e_mag = 1.399e-5`).
pub const ENERGY_UNIT_ERG: f64 = crate::hydro::eos::M_SUN_CGS * crate::hydro::eos::C_CGS * crate::hydro::eos::C_CGS;

/// The field B^i (Eulerian, undensitized, contravariant) at a cell or face.
pub type Field3 = [f64; 3];

/// The magnetic part of a run: the gauge damping ξ of the generalized Lorenz gauge (Etienne et al. 2015, eq. 17;
/// 1/length), and IllinoisGRMHD's limits and outer boundary (Etienne et al. 2015, secs. 3.4–3.5), each an option
/// whose default ([`MhdParams::new`]) is IllinoisGRMHD's:
/// - `w_max`: after the magnetised recovery a Lorentz factor above it is brought down to it, the direction of v kept
///   ("if the velocity is found to be superluminal, the speed is reduced to IllinoisGRMHD's default Lorentz factor
///   limit, which is set to W = 10"); ∞: off;
/// - `p_limits`: the pressure kept within 0.9 P_cold(ρ) ≤ p, and p ≤ 100 P_cold(ρ) where ρ < 100 ρ_atm or the lapse
///   is below [`crate::hydro::fluid3d::COLLAPSED_LAPSE`] ("a pressure floor of 0.9 P_cold is imposed … at densities
///   ρ0 < 100 ρ_atm or deep inside black hole horizons, a ceiling on P of 100 P_cold is enforced"). P_cold is the
///   cold curve: the piecewise polytrope's, for the Γ-law K ρ^Γ with `k_cold` = K (0: none, the limits off); a
///   tabulated EOS has no such limits here (its cold slice is not a lower bound of a hot table's pressure);
/// - `outer`: on level 0 the ghost layers of A_i and Φ̃ are extrapolated linearly from the active
///   region after every stage (their eqs. 39–40: E_{i+1} = 2E_i − E_{i−1}, layer by layer outward, +x, +y, +z, then
///   −x, −y, −z), held at their initial values, or continued as a gradient ([`OuterPotential`]).
///
/// The limits act on magnetised cells only (a cell with B = 0 takes the hydrodynamic recovery and its floors, so that
/// a run with B = 0 stays computationally equivalent to the hydrodynamic one); a cell whose primitives they changed
/// gets its conserved variables recomputed from them at the end of the step (IllinoisGRMHD recomputes them after every
/// substep).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MhdParams {
    pub xi: f64,
    pub w_max: f64,
    pub p_limits: bool,
    pub k_cold: f64,
    pub outer: OuterPotential,
}

/// The ghost layers of A_i and Φ̃ on the coarsest level (`[fluid.magnetic] outer_boundary`).
///
/// The generalized Lorenz gauge sends waves of A_i = ∂_i φ outward, which carry no field. `Extrapolate` and `Fixed`
/// both turn them into a field in the ghost layers (the extension of a gradient is not a gradient), which then
/// diffuses or is carried inward; next to matter that field can grow. `Gradient` does not: with φ continued linearly, its tangential
/// differences are continued linearly and its normal difference is constant (test
/// `a_gauge_wave_leaves_no_field_at_the_outer_boundary`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OuterPotential {
    /// `"extrapolate"`: every component linear along the normal, as IllinoisGRMHD (the default).
    Extrapolate,
    /// `"gradient"`: as `Extrapolate`, but A's component along the normal constant.
    Gradient,
    /// `"fixed"`: the initial values.
    Fixed,
}

impl OuterPotential {
    /// The run-file name.
    pub fn name(self) -> &'static str {
        match self {
            OuterPotential::Extrapolate => "extrapolate",
            OuterPotential::Gradient => "gradient",
            OuterPotential::Fixed => "fixed",
        }
    }

    /// The boundary with this run-file name.
    pub fn parse(name: &str) -> Option<Self> {
        [OuterPotential::Extrapolate, OuterPotential::Gradient, OuterPotential::Fixed].into_iter().find(|o| o.name() == name)
    }
}

impl MhdParams {
    /// ξ with IllinoisGRMHD's limits and outer boundary: W ≤ 10, the pressure limits (with `k_cold` = 0: for a Γ-law
    /// only once K is set), A_i and Φ̃ extrapolated linearly on level 0.
    pub fn new(xi: f64) -> Self {
        Self { xi, w_max: 10.0, p_limits: true, k_cold: 0.0, outer: OuterPotential::Extrapolate }
    }

    /// ξ without the limits and with the outer ghosts held at their initial values.
    pub fn plain(xi: f64) -> Self {
        Self { xi, w_max: f64::INFINITY, p_limits: false, k_cold: 0.0, outer: OuterPotential::Fixed }
    }
}

/// The initial field of `[fluid]` (run-file keys `a_b`, `b_max`, `p_cut`, `n_s`): the toroidal vector potential
/// A_φ = A_b ϖ² max(P − P_cut, 0)^{n_s} about each star's centre, ϖ the cylindrical radius about the star's axis
/// (parallel to z), P_cut a fraction of the star's largest pressure. Wen et al. 2026 (arXiv:2605.30548, eq. 2) use
/// n_s = 2 and P_cut = 0.4 max P; Etienne et al. 2015 (appendix B, eqs. B.1–B.2) n_s = 1, P_cut = 0.04 max P. The
/// Cartesian components (A = A_φ ∇φ): A_x = −(y − y_c) A_b max(P − P_cut, 0)^{n_s}, A_y = (x − x_c) A_b …, A_z = 0,
/// Φ̃ = 0. The amplitude is `a_b`, or chosen so that the largest |B| = √(B_i B^i) of the cells is `b_max`, or so
/// that the magnetic energy E_mag = ½ ∫ W b² √γ d³x over the composite grid (Wen et al. 2026, eq. 3) is `e_mag`
/// (code units, [`ENERGY_UNIT_ERG`]; B is linear in A_b, so E_mag ∝ A_b²).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct InitialField {
    pub a_b: Option<f64>,
    pub b_max: Option<f64>,
    pub e_mag: Option<f64>,
    /// P_cut as a fraction of the star's central (largest) pressure.
    pub p_cut: f64,
    pub n_s: f64,
}

/// `[fluid]` of a run file: the magnetic field.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MhdSpec {
    pub field: InitialField,
    /// ξ; None: 1.5/Δt of the coarsest level (Etienne et al. 2015, sec. 2.1).
    pub xi: Option<f64>,
    /// IllinoisGRMHD's limits and outer boundary ([`MhdParams`]): `w_max` (default 10; 0: off), `p_limits` (default
    /// true), `outer_boundary` = "extrapolate" (default), "gradient" or "fixed".
    pub w_max: f64,
    pub p_limits: bool,
    pub outer: OuterPotential,
}

/// The vertex quantities the staggered field needs (at the points of the box's grid): the 3-metric, √γ, lapse and
/// shift.
#[derive(Clone, Copy, Debug, Default)]
pub struct VMetric {
    pub g: [f64; 6],
    pub sqrtg: f64,
    pub alpha: f64,
    pub beta: [f64; 3],
}

impl Eos {
    /// The specific internal energy of the cold recovery at density ρ (with [`Eos::cold_recovery_pressure`]): the
    /// Γ-law's 10⁻⁶, the cold curve's ε for the piecewise polytrope; for a table ε(ρ, T_atm, Y_e) at the
    /// β-equilibrium Y_e of its cold slice ([`Eos::cold_recovery_eps_y`] takes the cell's).
    #[inline]
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn cold_recovery_eps(&self, rho: f64) -> f64 {
        let ye = match self {
            Eos::Tabulated(t) => t.table.cold_ye(rho),
            _ => 0.0,
        };
        self.cold_recovery_eps_y(rho, ye)
    }

    /// [`Eos::cold_recovery_eps`] at (ρ, Y_e): for a table ε at the atmosphere's temperature, the companion of
    /// [`Eos::cold_recovery_pressure_y`].
    #[inline]
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn cold_recovery_eps_y(&self, rho: f64, ye: f64) -> f64 {
        self.cold_recovery_eps_lt(rho, ye, self.atm_lt())
    }

    /// [`Eos::cold_recovery_eps_y`] at the atmosphere's y = ln T `lt` (a table's local T_atm(x)).
    #[inline]
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn cold_recovery_eps_lt(&self, rho: f64, ye: f64, lt: f64) -> f64 {
        match self {
            Eos::GammaLaw(_) => 1e-6,
            Eos::Hybrid(h) => h.cold.cold(rho).1,
            Eos::Tabulated(t) => t.table.eps_at(rho, lt, ye),
        }
    }

    /// The pressure P(ρ, ε) (the recovery's only use of the equation of state); for a table at the β-equilibrium
    /// Y_e of its cold slice ([`Eos::pressure_y`] takes the cell's).
    #[inline]
    pub fn pressure(&self, rho: f64, eps: f64) -> f64 {
        let ye = match self {
            Eos::Tabulated(t) => t.table.cold_ye(rho),
            _ => 0.0,
        };
        self.pressure_y(rho, eps, ye)
    }

    /// P(ρ, ε, Y_e): for a table T from ε by the table's inversion, then p(ρ, T, Y_e)
    /// ([`crate::hydro::eos::tabulated::Table::pressure_of_eps`], the hydrodynamic table recovery's); Y_e unused by the
    /// others.
    #[inline]
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn pressure_y(&self, rho: f64, eps: f64, ye: f64) -> f64 {
        match self {
            Eos::GammaLaw(g) => (g.gamma - 1.0) * rho * eps,
            Eos::Hybrid(h) => h.pressure_and_cs2h(rho, eps, 0.0).0,
            Eos::Tabulated(t) => t.table.pressure_of_eps(rho, eps, ye),
        }
    }
}

/// Finite (neither NaN nor ±∞; `mh_finite` on the GPU).
#[inline]
pub(crate) fn finite(x: f64) -> bool {
    x.is_finite()
}

/// Whether a magnetised face's flux and speeds are all finite (`mh_finite_face`): where not, the face has no flux and
/// hands the electric fields nothing ([`block`]). The safeguards of the collapse (review 4.2 of 16 Dec 2026) in one
/// place for the magnetised path: when merged with the hydrodynamic face flux's check of the same day
/// (`Valencia::face_flux_zeroed`, a flux that is not finite is zero), both should call one function.
#[inline]
pub(crate) fn finite_face(f: &Cons5, cp: f64, cm: f64) -> bool {
    f.iter().all(|v| finite(*v)) && finite(cp) && finite(cm)
}

/// B_i, B², B·v (= B^i v_i) and v² of a state, with the metric `m`.
#[inline]
fn invariants(m: &Metric, q: &Prim5, b: &Field3) -> ([f64; 3], [f64; 3], f64, f64, f64) {
    let v = [q[1], q[2], q[3]];
    let vl = lower(&m.g, v);
    let mut v2 = 0.0;
    for i in 0..3 {
        v2 += v[i] * vl[i];
    }
    let bl = lower(&m.g, *b);
    let mut b2 = 0.0;
    let mut bv = 0.0;
    for i in 0..3 {
        b2 += b[i] * bl[i];
        bv += b[i] * vl[i];
    }
    (vl, bl, b2, bv, v2)
}

/// The electromagnetic part of a cell's densitized τ, √γ (B² + E²)/2 = √γ (½B² + ½(B²v² − (B·v)²)) with E = −v × B
/// (the `em` of [`Valencia::to_cons_mhd`], the same operations), so that τ − `tau_em` is the fluid's part: the part
/// the neutrinos can take (review 4.5 of 16 Dec 2026: the τ ≥ 0 limits of M1's exchange, [`crate::hydro::m1::theta`], and of
/// the leakage's cooling, [`crate::hydro::neutrinos::apply_sources`], apply to the fluid's τ, never to the magnetic energy).
pub(crate) fn tau_em(m: &Metric, q: &Prim5, b: &Field3) -> f64 {
    let (_, _, b2, bv, v2) = invariants(m, q, b);
    m.sqrtg * (0.5 * b2 + 0.5 * (b2 * v2 - bv * bv))
}

/// Brent's method (Brent 1973, Algorithms for Minimization without Derivatives, ch. 4, in the form of Press,
/// Teukolsky, Vetterling & Flannery, Numerical Recipes, 3rd ed., sec. 9.3, `zbrent`): the root of `f` in [a, b]
/// with f(a) = fa, f(b) = fb of opposite signs, to the absolute tolerance `tol`; None after 200 iterations.
pub(crate) fn brent(f: impl Fn(f64) -> f64, a0: f64, b0: f64, fa0: f64, fb0: f64, tol: f64) -> Option<f64> {
    let (mut a, mut b, mut fa, mut fb) = (a0, b0, fa0, fb0);
    let (mut c, mut fc) = (b, fb);
    let (mut d, mut e) = (0.0f64, 0.0f64);
    for _ in 0..200 {
        if (fb > 0.0 && fc > 0.0) || (fb < 0.0 && fc < 0.0) {
            c = a;
            fc = fa;
            d = b - a;
            e = d;
        }
        if fc.abs() < fb.abs() {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        let tol1 = 2.0 * f64::EPSILON * b.abs() + 0.5 * tol;
        let xm = 0.5 * (c - b);
        if xm.abs() <= tol1 || fb == 0.0 {
            return Some(b);
        }
        if e.abs() >= tol1 && fa.abs() > fb.abs() {
            let s = fb / fa;
            let (mut p, mut q);
            if a == c {
                p = 2.0 * xm * s;
                q = 1.0 - s;
            } else {
                let qq = fa / fc;
                let r = fb / fc;
                p = s * (2.0 * xm * qq * (qq - r) - (b - a) * (r - 1.0));
                q = (qq - 1.0) * (r - 1.0) * (s - 1.0);
            }
            if p > 0.0 {
                q = -q;
            }
            p = p.abs();
            let min1 = 3.0 * xm * q - (tol1 * q).abs();
            let min2 = (e * q).abs();
            if 2.0 * p < min1.min(min2) {
                e = d;
                d = p / q;
            } else {
                d = xm;
                e = d;
            }
        } else {
            d = xm;
            e = d;
        }
        a = b;
        fa = fb;
        b += if d.abs() > tol1 { d } else if xm >= 0.0 { tol1 } else { -tol1 };
        fb = f(b);
    }
    None
}

/// The state of Palenzuela et al.'s recovery at x: (Ŵ, ρ̂, ε̂).
#[inline]
fn palenzuela_state(x: f64, d: f64, q: f64, r: f64, s: f64, t: f64) -> (f64, f64, f64) {
    let xs = x + s;
    let v2 = (x * x * r + (2.0 * x + s) * t * t) / (x * x * xs * xs);
    let v2 = v2.clamp(0.0, 1.0 - 1e-16);
    let w = 1.0 / (1.0 - v2).sqrt();
    let rho = d / w;
    let eps = w - 1.0 + x / w * (1.0 - w * w) + w * (q - s + t * t / (2.0 * x * x) + s / (2.0 * w * w));
    (w, rho, eps)
}

/// Palenzuela et al. 2015's recovery (appendix A) of x = hW from the undensitized D, τ, S² = S_i S^i, B² and B·S,
/// with `eos_at(ρ, ε_τ)` = (ε, p): the specific energy and pressure at density ρ when τ gives ε_τ (the recovery:
/// (ε_τ, P(ρ, ε_τ)); the cold recovery: the cold ε and p at ρ, τ not used) and `x_min` the least x of any state
/// ([`Valencia::least_x`]); returns (ρ, ε, p, x). None if no root is bracketed or found.
pub(crate) fn palenzuela(d: f64, tau: f64, s2: f64, b2: f64, bs: f64, x_min: f64, eos_at: impl Fn(f64, f64) -> (f64, f64)) -> Option<(f64, f64, f64, f64)> {
    let q = tau / d;
    let r = s2 / (d * d);
    let s = b2 / d;
    let t = bs / (d * d.sqrt());
    let f = |x: f64| {
        let (w, rho, et) = palenzuela_state(x, d, q, r, s, t);
        let (eps, p) = eos_at(rho, et);
        x - (1.0 + eps + p / rho) * w
    };
    // the bracket of their eq. A8 (written there with the inequalities reversed): x between 1 + q − s and 2 + 2q − s;
    // the lower end at least the smallest x with Ŵ ≥ 1 that makes sense (x ≥ h ≥ 1, and with bound matter below 1)
    let mut lo = (1.0 + q - s).max(x_min);
    let mut hi = 2.0 + 2.0 * q - s;
    if hi <= lo {
        hi = 2.0 * lo;
    }
    let mut flo = f(lo);
    let mut fhi = f(hi);
    let mut k = 0;
    while flo * fhi > 0.0 && k < 60 {
        // widen (the bound is a property of physical states; truncation error can leave the root just outside)
        if flo > 0.0 && lo > x_min {
            lo = (0.5 * lo).max(x_min);
            flo = f(lo);
        } else {
            hi *= 2.0;
            fhi = f(hi);
        }
        k += 1;
    }
    if flo * fhi > 0.0 || !flo.is_finite() || !fhi.is_finite() {
        return None;
    }
    let x = brent(f, lo, hi, flo, fhi, 1e-14 * hi)?;
    let (_, rho, et) = palenzuela_state(x, d, q, r, s, t);
    let (eps, p) = eos_at(rho, et);
    Some((rho, eps, p, x))
}

impl Valencia<'_> {
    /// The least x = hW of a state of the equation of state, 1 + ε + p/ρ > 1 + ε: one, and with a table one minus its energy shift.
    pub(crate) fn least_x(&self) -> f64 {
        1.0 + self.eos.tau_min(1.0)
    }

    /// Conserved from primitive variables with the field `b` (B^i): Antón et al. 2006. With B = 0 the operations of
    /// [`Valencia::to_cons`] (computationally equivalent).
    pub(crate) fn to_cons_mhd(self, m: &Metric, q: &Prim5, b: &Field3) -> Cons5 {
        let (vl, bl, b2, bv, v2) = invariants(m, q, b);
        let w2 = 1.0 / (1.0 - v2);
        let h = self.eos.enthalpy_t(q[0], q[4], self.ye, self.lt);
        let rhw2 = q[0] * h * w2;
        let d = q[0] * w2.sqrt();
        let em = 0.5 * b2 + 0.5 * (b2 * v2 - bv * bv);
        [
            m.sqrtg * d,
            m.sqrtg * (rhw2 + b2) * vl[0] - m.sqrtg * bv * bl[0],
            m.sqrtg * (rhw2 + b2) * vl[1] - m.sqrtg * bv * bl[1],
            m.sqrtg * (rhw2 + b2) * vl[2] - m.sqrtg * bv * bl[2],
            m.sqrtg * (rhw2 - q[4] - d + em),
        ]
    }

    /// Flux of the conserved variables through a face normal to axis `a` with the field `b`, and the speeds (the
    /// fast speed bounded by IGM's v₀², Etienne et al. 2015, eqs. 22–24). With B = 0 the operations of
    /// [`Valencia::flux`].
    pub(crate) fn flux_mhd(&self, m: &Metric, q: &Prim5, b: &Field3, a: usize) -> (Cons5, f64, f64) {
        let u = self.to_cons_mhd(m, q, b);
        let v = [q[1], q[2], q[3]];
        let (vl, bl, b2, bv, v2r) = invariants(m, q, b);
        let vt = m.alpha * v[a] - m.beta[a];
        let w2 = 1.0 / (1.0 - v2r);
        // b² = B²/W² + (B·v)², p* = p + b²/2
        let bsq = b2 / w2 + bv * bv;
        let pstar = q[4] + 0.5 * bsq;
        let mut f = [u[0] * vt, u[1] * vt, u[2] * vt, u[3] * vt, u[4] * vt];
        f[1 + a] += m.sqrtg * m.alpha * pstar;
        for j in 0..3 {
            f[1 + j] -= m.sqrtg * m.alpha * (bl[j] / w2 + bv * vl[j]) * b[a];
        }
        f[4] += m.sqrtg * m.alpha * pstar * v[a];
        f[4] -= m.sqrtg * m.alpha * bv * b[a];
        let v2: f64 = v2r.min(1.0 - 1e-15);
        let (h, c2) = self.eos.enthalpy_cs2_t(q[0], q[4], self.ye, self.lt);
        let c2 = c2.min(1.0);
        // v₀² = v_A² + c_s²(1 − v_A²), v_A² = b²/(ρh + b²)
        let va2 = bsq / (q[0] * h + bsq);
        let c2 = va2 + c2 * (1.0 - va2);
        let gaa = m.gi[SYM[a][a]];
        let root = (c2 * (1.0 - v2) * (gaa * (1.0 - v2 * c2) - v[a] * v[a] * (1.0 - c2))).max(0.0).sqrt();
        let den = 1.0 - v2 * c2;
        let lm = m.alpha / den * (v[a] * (1.0 - c2) - root) - m.beta[a];
        let lp = m.alpha / den * (v[a] * (1.0 - c2) + root) - m.beta[a];
        (f, lm, lp)
    }

    /// The HLLE flux with the field (left and right states `l`, `r` with fields `bl`, `br`; the normal component is
    /// the face's), and the face's speeds (c₊, c₋) = (max(0, λ₊), −min(0, λ₋)) for the induction equation.
    pub(crate) fn hlle_mhd(&self, m: &Metric, l: &Prim5, r: &Prim5, bl: &Field3, br: &Field3, a: usize) -> (Cons5, f64, f64) {
        let (fl, lml, lpl) = self.flux_mhd(m, l, bl, a);
        let (fr, lmr, lpr) = self.right().flux_mhd(m, r, br, a);
        let (sl, sr) = (lml.min(lmr).min(0.0), lpl.max(lpr).max(0.0));
        let (ul, ur) = (self.to_cons_mhd(m, l, bl), self.right().to_cons_mhd(m, r, br));
        let f = std::array::from_fn(|v| if sr - sl > 0.0 { (sr * fl[v] - sl * fr[v] + sl * sr * (ur[v] - ul[v])) / (sr - sl) } else { 0.0 });
        (f, sr, -sl)
    }

    /// The positivity limiter of [`crate::hydro::fluid_scheme`] with the field (`bb`, `bc` the cells' fields).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn limit_positivity_mhd(&self, m: &Metric, qb: &Prim5, qc: &Prim5, bb: &Field3, bc: &Field3, ub: &Cons5, uc: &Cons5, a: usize, lambda: f64, f: Cons5) -> Cons5 {
        let (fb, lmb, lpb) = self.flux_mhd(m, qb, bb, a);
        let (fc, lmc, lpc) = self.right().flux_mhd(m, qc, bc, a);
        let amax = lmb.abs().max(lpb.abs()).max(lmc.abs()).max(lpc.abs());
        let mut flf = [0.0; 5];
        for v in 0..5 {
            flf[v] = 0.5 * (fb[v] + fc[v] - amax * (uc[v] - ub[v]));
        }
        let lam2 = 2.0 * lambda;
        let theta = |lo: f64, hi: f64, eps: f64| -> f64 {
            if hi >= eps {
                1.0
            } else if lo < eps {
                0.0
            } else {
                (lo - eps) / (lo - hi)
            }
        };
        let tb = theta(ub[0] - lam2 * flf[0], ub[0] - lam2 * f[0], 1e-13 * ub[0]);
        let tc = theta(uc[0] + lam2 * flf[0], uc[0] + lam2 * f[0], 1e-13 * uc[0]);
        let th = tb.min(tc);
        if th < 1.0 {
            let mut out = [0.0; 5];
            for v in 0..5 {
                out[v] = th * f[v] + (1.0 - th) * flf[v];
            }
            out
        } else {
            f
        }
    }

    /// The contravariant total stress S^{jk} (fluid and field) the sources and the stress-energy need, as a function
    /// of (j, k), with ρhW² and the field's b² W² (so that B = 0 gives the hydrodynamic operations).
    fn stress_up(m: &Metric, q: &Prim5, b: &Field3, rhw2: f64, w2: f64, b2: f64, bv: f64) -> impl Fn(usize, usize) -> f64 {
        let v = [q[1], q[2], q[3]];
        let w = w2.sqrt();
        let bsq = b2 / w2 + bv * bv;
        let pstar = q[4] + 0.5 * bsq;
        let bp: [f64; 3] = std::array::from_fn(|j| b[j] / w + w * bv * v[j]);
        let gi = m.gi;
        let inert = rhw2 + bsq * w2;
        move |j, k| inert * v[j] * v[k] + pstar * gi[SYM[j][k]] - bp[j] * bp[k]
    }

    /// Geometric source terms with the field: [`Valencia::source`] with the total stress. With B = 0 its operations.
    pub(crate) fn source_mhd(&self, m: &Metric, q: &Prim5, b: &Field3, u: &Cons5) -> Cons5 {
        let (_, _, b2, bv, v2) = invariants(m, q, b);
        let w2 = 1.0 / (1.0 - v2);
        let h = self.eos.enthalpy_t(q[0], q[4], self.ye, self.lt);
        let rhw2 = q[0] * h * w2;
        let sup = Self::stress_up(m, q, b, rhw2, w2, b2, bv);
        let (d, tau) = (u[0] / m.sqrtg, u[4] / m.sqrtg);
        let s = [u[1] / m.sqrtg, u[2] / m.sqrtg, u[3] / m.sqrtg];
        let mut out = [0.0; 5];
        for i in 0..3 {
            let mut v = -(tau + d) * m.dalpha[i];
            for k in 0..3 {
                v += s[k] * m.dbeta[i][k];
            }
            for j in 0..3 {
                for k in 0..3 {
                    v += 0.5 * m.alpha * sup(j, k) * m.dg[i][SYM[j][k]];
                }
            }
            out[1 + i] = m.sqrtg * v;
        }
        let mut st = 0.0;
        for j in 0..3 {
            for k in 0..3 {
                st += m.alpha * sup(j, k) * m.k[SYM[j][k]];
            }
            let sj: f64 = (0..3).map(|k| m.gi[SYM[j][k]] * s[k]).sum();
            st -= sj * m.dalpha[j];
        }
        out[4] = m.sqrtg * st;
        out
    }

    /// The Eulerian stress-energy of fluid and field at a cell: (E, S_i, S_ij, S = γ^ij S_ij), as
    /// [`crate::hydro::fluid_cells::CellFluid::stress_energy_points`] takes it (11 values). With B = 0 its operations.
    pub(crate) fn stress_energy_mhd(&self, m: &Metric, q: &Prim5, b: &Field3) -> [f64; 11] {
        let (vl, bl, b2, bv, v2) = invariants(m, q, b);
        let h = self.eos.enthalpy_t(q[0], q[4], self.ye, self.lt);
        let e = q[0] * h / (1.0 - v2);
        let w2 = 1.0 / (1.0 - v2);
        let w = w2.sqrt();
        let bsq = b2 / w2 + bv * bv;
        let pstar = q[4] + 0.5 * bsq;
        let em = 0.5 * b2 + 0.5 * (b2 * v2 - bv * bv);
        let inert = e + bsq * w2;
        // b_⊥ lowered: B_j/W + W (B·v) v_j
        let bpl: [f64; 3] = std::array::from_fn(|j| bl[j] / w + w * bv * vl[j]);
        let mut o = [0.0; 11];
        o[0] = e - q[4] + em;
        for i in 0..3 {
            o[1 + i] = (e + b2) * vl[i] - bv * bl[i];
        }
        for c in 0..6 {
            let (i, j) = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)][c];
            o[4 + c] = inert * vl[i] * vl[j] + pstar * m.g[c] - bpl[i] * bpl[j];
        }
        // S = γ^ij S_ij = (ρh + b²)W² v² + 3p* − b_⊥²,  b_⊥² = B²/W² + 2(B·v)² + W²(B·v)² v² … written out:
        let bp2 = b2 / w2 + 2.0 * bv * bv + w2 * bv * bv * v2;
        o[10] = inert * v2 + 3.0 * pstar - bp2;
        o
    }

    /// Primitives from conserved variables with the field `b`: Palenzuela et al. 2015 (module notes), with the
    /// atmosphere, the cap of |S|, the floors and fallbacks of [`Valencia::to_prim`]. B = 0: [`Valencia::to_prim`].
    #[cfg_attr(not(test), allow(dead_code))]
    pub(crate) fn to_prim_mhd(self, m: &Metric, u: &Cons5, b: &Field3, guess: &Prim5) -> Result<Prim5, String> {
        self.to_prim_mhd_t(m, u, b, guess, None).map(|r| r.0)
    }

    /// [`Valencia::to_prim_mhd`] at the state's Y_e (`self.ye`; a tabulated EOS), with y = ln T of the result: for a
    /// table T(ρ, ε, Y_e) by the table's inversion from the ε of Palenzuela et al.'s root (as the hydrodynamic table
    /// recovery takes T from ε, not p: [`crate::hydro::eos::tabulated::Table::lt_recovered`]), the atmosphere's T for the
    /// cold recovery; with B = 0 the hydrodynamic recovery and its T. 0 for the other equations of state. The
    /// atmosphere's states are returned with the table's y of the atmosphere (the caller replaces them). With `limits`
    /// IllinoisGRMHD's limits of [`MhdParams`] on a magnetised cell's result ([`Valencia::limit_mhd`]); the last value
    /// returned is whether they changed it.
    pub(crate) fn to_prim_mhd_t(self, m: &Metric, u: &Cons5, b: &Field3, guess: &Prim5, limits: Option<&MhdParams>) -> Result<(Prim5, f64, bool), String> {
        // a state or a field that is not finite has no primitives: an error (the caller's resets apply, the
        // excised region's atmosphere), never the atmosphere test or the cold recovery on NaN (review 4.2 of 16 Dec
        // 2026, as the hydrodynamic recovery's check of the same day)
        if !(u.iter().all(|v| finite(*v)) && b.iter().all(|v| finite(*v)) && finite(m.sqrtg)) {
            return Err(format!("con2prim (magnetised): the conserved variables or the field are not finite (D = {:e}, tau = {:e}, B = {b:?}, sqrt(gamma) = {})", u[0], u[4], m.sqrtg));
        }
        let bl = lower(&m.g, *b);
        let mut b2 = 0.0;
        for i in 0..3 {
            b2 += b[i] * bl[i];
        }
        let tab = match self.eos {
            Eos::Tabulated(t) => Some(t),
            _ => None,
        };
        let atm_lt = self.atm_lt;
        if b2 == 0.0 {
            let q = self.to_prim(m, u, guess)?;
            let lt = match tab {
                Some(t) if q[0] > 0.0 => t.table.lt_recovered(u[0] / m.sqrtg, u[4] / m.sqrtg, q[0], q[4], self.ye),
                _ => 0.0,
            };
            return Ok((q, lt, false));
        }
        let s = [u[1] / m.sqrtg, u[2] / m.sqrtg, u[3] / m.sqrtg];
        let (d, tau) = (u[0] / m.sqrtg, u[4] / m.sqrtg);
        let atm = [self.rho_atm, 0.0, 0.0, 0.0, self.atm_pressure()];
        if d <= self.threshold * self.rho_atm || tau <= self.eos.tau_min(d) {
            return Ok((atm, atm_lt, false));
        }
        let su: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| m.gi[SYM[i][j]] * s[j]).sum());
        let mut s2 = (0..3).map(|i| s[i] * su[i]).sum::<f64>();
        // |S| ≤ τ + D (Palenzuela et al. eq. A5): a state violating it is capped, keeping its direction
        let lim = (1.0 - 1e-10) * (tau + d);
        let mut scale = 1.0;
        if s2 > lim * lim {
            scale = lim / s2.sqrt();
            s2 = lim * lim;
        }
        let su: [f64; 3] = std::array::from_fn(|i| su[i] * scale);
        let mut bs = 0.0;
        for i in 0..3 {
            bs += b[i] * s[i] * scale;
        }
        let eos = *self.eos;
        let ye = self.ye;
        let p_min = self.p_min;
        // P(ρ̂, ε̂, Y_e): for a table T from ε̂ by its inversion, then p (Palenzuela et al. read Y_e = D Y_e / D
        // before the solve and hold it fixed)
        let solved = palenzuela(d, tau, s2, b2, bs, self.least_x(), |rho, eps| (eps, eos.pressure_y(rho, eps, ye)));
        let (rho, p, x, lt) = match solved {
            Some((rho, eps, p, x)) if p > 0.0 && (eps >= 0.0 || !matches!(eos, Eos::GammaLaw(_))) => {
                let lt = match tab {
                    Some(t) => t.table.y_of_eps(rho, eps, ye),
                    None => 0.0,
                };
                (rho, p.max(p_min), x, lt)
            }
            _ => {
                if d < self.reset_below {
                    return Ok((atm, atm_lt, false));
                }
                if d < self.cold_below || m.alpha < COLLAPSED_LAPSE {
                    // the cold recovery: the energy equation dropped, the pressure set to the cold one (IllinoisGRMHD:
                    // "we set the pressure to P_cold, which guarantees a successful inversion", Etienne et al. 2015,
                    // sec. 3.4): x = h_cold(ρ̂) Ŵ from D, S and B alone, with the specific energy and pressure the
                    // hydrodynamic cold recovery takes (the atmosphere's 10⁻⁶ for the Γ-law, the cold curve's; for a
                    // table the atmosphere's temperature at the cell's Y_e)
                    let cold = |rho: f64, _eps: f64| (eos.cold_recovery_eps_lt(rho, ye, atm_lt), eos.cold_recovery_pressure_lt(rho, ye, atm_lt));
                    match palenzuela(d, tau, s2, b2, bs, self.least_x(), cold) {
                        Some((rho, _, p, x)) => (rho, p, x, atm_lt),
                        None => return Err(format!("con2prim (magnetised, cold) at D = {d:e}")),
                    }
                } else {
                    return Err(format!("con2prim (magnetised) at D = {d:e}, B^2 = {b2:e}"));
                }
            }
        };
        if rho < self.rho_atm {
            return Ok((atm, atm_lt, false));
        }
        // v^i = (S^i + (B·S/z) B^i)/(z + B²), z = ρhW² = x D
        let z = x * d;
        let e = z + b2;
        let c = bs / z;
        let q = [rho, (su[0] + c * b[0]) / e, (su[1] + c * b[1]) / e, (su[2] + c * b[2]) / e, p];
        Ok(match limits {
            Some(l) => {
                let (q, changed) = self.limit_mhd(m, q, l);
                (q, lt, changed)
            }
            None => (q, lt, false),
        })
    }

    /// IllinoisGRMHD's limits on recovered primitives ([`MhdParams`]: the Lorentz factor cap, then the pressure
    /// floor and ceiling about P_cold); returns the primitives and whether they changed.
    pub(crate) fn limit_mhd(&self, m: &Metric, q: Prim5, l: &MhdParams) -> (Prim5, bool) {
        let mut q = q;
        let mut changed = false;
        let v = [q[1], q[2], q[3]];
        let vl = lower(&m.g, v);
        let mut v2 = 0.0;
        for i in 0..3 {
            v2 += v[i] * vl[i];
        }
        // W > w_max ⇔ v² > 1 − 1/w_max²
        let v2max = 1.0 - 1.0 / (l.w_max * l.w_max);
        if v2 > v2max {
            let f = (v2max / v2).sqrt();
            for i in 1..4 {
                q[i] *= f;
            }
            changed = true;
        }
        if l.p_limits {
            let pc = match self.eos {
                Eos::GammaLaw(g) if l.k_cold > 0.0 => l.k_cold * crate::hydro::eos::pow(q[0], g.gamma),
                Eos::Hybrid(h) => h.cold.pressure(q[0]),
                _ => 0.0,
            };
            if pc > 0.0 {
                if q[4] < 0.9 * pc {
                    q[4] = 0.9 * pc;
                    changed = true;
                } else if (q[0] < 100.0 * self.rho_atm || m.alpha < COLLAPSED_LAPSE) && q[4] > 100.0 * pc {
                    q[4] = 100.0 * pc;
                    changed = true;
                }
            }
        }
        (q, changed)
    }
}

/// The initial vector potential of a star (`InitialField`) at the point `x`: (A_x, A_y), the star's centre `c`,
/// pressure `p` at x, the cut P_cut and amplitude `a_b`.
pub fn star_potential(x: [f64; 3], c: [f64; 3], p: f64, p_cut: f64, n_s: f64, a_b: f64) -> (f64, f64) {
    let dp = (p - p_cut).max(0.0);
    if dp == 0.0 {
        return (0.0, 0.0);
    }
    let amp = a_b * crate::hydro::eos::pow(dp, n_s);
    (-(x[1] - c[1]) * amp, (x[0] - c[0]) * amp)
}

#[cfg(test)]
mod tests;
