//! Two-moment (M1) gray neutrino transport, after THC_M1 (Radice, Bernuzzi, Perego & Haas 2022,
//! MNRAS 512, 1499, arXiv:2111.14858; "R22" below, equations by their number in that paper). The frontier reproduction's
//! reference (Wen et al. 2026, arXiv:2605.30548) evolves its neutrinos with THC_M1.
//!
//! **Variables** (R22 eqs. 1, 22, 23). Three species, ν_e, ν̄_e and ν_x, the last standing for the four heavy-lepton
//! neutrinos together (their emissivities and equilibrium densities are four times one species'; the opacities are
//! one species'). Per species and cell the densitized lab-frame (Eulerian) moments √γ N with N = n Γ (number),
//! √γ E (energy) and √γ F_i (momentum), energy-integrated. N and n are kept as rest-mass densities (m_u times the
//! number density, code units), so that the lepton number they carry is directly comparable with D Y_e.
//!
//! **Closure** (R22 sec. 2.1–2.3). The Minerbo closure P^ij = d_thin P^ij_thin + d_thick P^ij_thick (eq. 11) with
//! d_thin = (3χ − 1)/2, d_thick = 3(1 − χ)/2, the Eddington factor χ(ξ) = 1/3 + ξ²(6 − 2ξ + 6ξ²)/15 (eq. 12) of the
//! fluid-frame flux factor ξ² = H_α H^α/J² (eq. 13), the thin limit P^ij = E F^i F^j/F² (eq. 10; E γ^ij/3 when
//! F = 0) and the thick limit of eqs. 7–9: J from eq. (J.thick) (2W²/3 + 1/3) J = E(2W² − 1) − 2W² F_i v^i, the
//! projected H^i = F^i/W + W v^i (F_j v^j − E − J/3) (eq. h.thick), P^ij_thick = (4/3) J W² v^i v^j +
//! W (H^i v^j + H^j v^i) + (J/3) γ^ij. The fluid-frame J = W²(E − 2F_i v^i + P_ij v^i v^j) and H_i = W F_i −
//! W P_ij v^j − J W v_i, H_α n^α = W(F_i v^i − E + J) follow from T^αβ (eq. 1) projected on u^α. R22 solves eqs. 11–13
//! for χ with Brent's method; we solve the same equation, ξ_c(ξ) = ξ for ξ in [0, 1], by the Illinois variant of
//! regula falsi (bracketed, deterministic, the same steps on the GPU) to |ξ_c − ξ| ≤ 10⁻¹³. `closure = "eddington"`:
//! χ = 1/3 everywhere (R22 sec. 2.2, for comparison).
//!
//! **Number density** (R22 sec. 2.4, after Foucart et al. 2016): N^α = n (u^α + H^α/J) (eq. 15), so the flux of
//! √γ N is α√γ n f^i with f^i = W(v^i − β^i/α) + H^i/J (eq. 17) and Γ = W(E − F_i v^i)/J (eq. 18).
//!
//! **Equations** (R22 eqs. 4 and 21; Shibata et al. 2011): ∂_t U + ∂_i F^i(U) = G(U) + S(U) with
//! F^i = (α√γ n f^i, √γ(αF^i − β^i E), √γ(α P^i_k − β^i F_k)), the metric terms G = (0, α√γ[P^ik K_ik − F^i ∂_i ln α],
//! √γ[F_i ∂_k β^i − E ∂_k α + (α/2) P^ij ∂_k γ_ij]) and the collisional sources S = (α√γ(η⁰ − κ⁰_a n),
//! α√γ W[η + κ_s J − κ_as(E − F_i v^i)], α√γ[W(η − κ_a J) v_i − κ_as H_i]) (eqs. 21, 25, 26; κ_as = κ_a + κ_s).
//!
//! **Time integration** (R22 sec. 3): the implicit–explicit two-step scheme of eq. 23,
//! (U* − Uᵏ)/(Δt/2) = −∂_i F^i[Uᵏ] + G[Uᵏ] + S[U*], (Uᵏ⁺¹ − Uᵏ)/Δt = −∂_i F^i[U*] + G[U*] + S[Uᵏ⁺¹], transport and
//! metric terms explicit, the collisional sources implicit per cell, with the opacities and emissivities fixed over
//! the step (sec. 3.2.2). Per species the implicit 4 × 4 system U = W + Δt S[U] for (E, F_i) (eq. 32) is solved by
//! Newton's method with the Jacobian of eqs. 33–48 (the closure's d_thin, d_thick held at their current values, as
//! R22's Jacobian does; R22 uses Powell's hybrid method of the GSL with that Jacobian), from the initial guess of
//! sec. 3.2.4 (the fluid-frame update Ĵ = J̃ + Δt/W (η − κ_a Ĵ), Ĥ_i = H̃_i − Δt/W κ_as Ĥ_i, boosted back with χ = 1/3);
//! where it does not converge, the system is solved with χ = 1/3 (R22: "we linearize the equations by fixing
//! χ = 1/3"); where that fails too, the species takes the initial guess itself (counted apart, [`FAILED`]: an
//! estimate exact only to leading order in v, but with the matter's exchange, where before the cell kept its explicit
//! state and the radiation did not interact for that step). Then N (eq. 31): N = (N_W + Δt α√γ η⁰)/(1 + Δt α κ⁰_a/Γ), Γ from the updated (E, F_i). The fluid is
//! frozen during the radiation's step and then takes exactly what the radiation's sources gave, with the opposite
//! sign: τ −= Σ_species ΔE, S_i −= Σ ΔF_i, D Y_e −= ΔN_νe − ΔN_ν̄e, ΔU = Uᵏ⁺¹ − W the change by the sources (so
//! energy, momentum and lepton number are conserved to round-off, and floors on the radiation count as exchange);
//! where that would make τ negative, the changes of E and F_i are scaled down, and where Y_e would leave the table,
//! those of N_νe and N_ν̄e (R22: "conservation is also enforced by limiting the changes in the radiation quantities
//! that would correspond to negative matter energy density, or to electron fractions outside the boundaries of the
//! EOS table"; [`theta`]). Apart: a cell at the table's edge of Y_e (LS220's 0.035, where the cold star's outer
//! layers sit) keeps thermalizing its radiation and damping its flux; scaling all of the cell's changes together
//! switched the opacities off there, and the radiation streamed freely through matter of κΔx ~ 10², the mode that
//! grew at the LS220 star's surface next to a refined box.
//!
//! **Transport** (R22 sec. 3.1, eqs. 24–30): per variable and direction F_{i+½} = F^HO − A(1 − φ)(F^HO − F^LO),
//! F^HO the centred flux ½(f_i + f_{i+1}), F^LO the Lax–Friedrichs flux with c = max over both cells of
//! α√γ^aa + |β^a| (eq. 27), φ the minmod limiter max(0, min(1, (u_i − u_{i−1})/(u_{i+1} − u_i),
//! (u_{i+2} − u_{i+1})/(u_{i+1} − u_i))) (eq. 28), A = min(1, 1/(Δx κ_ave)), κ_ave = ½(κ_as,i + κ_as,i+1) (eqs. 29,
//! 30; the energy opacities of the species, for all its five variables), and A = 1 where the variable oscillates
//! (the odd–even check after eq. 30). Asymptotic preserving: at high optical depth the flux is the centred one.
//! Second-order differences are not needed for G: the metric derivatives are the cells' (the mean of the corners'
//! fourth-order differences, [`crate::hydro::fluid_cells`]).
//!
//! **Opacities** (R22 sec. 3.2.2–3.2.3), from the leakage layer's rates ([`crate::hydro::neutrinos::cell_rates`], Ruffert et
//! al. 1996 as NRPyLeakage) with the neutrinos in equilibrium (η_νe = η_e + η_p − η_n, η_ν̄e = −η_νe, η_νx = 0; the
//! optical depths set large): κ_a and κ_s energy-averaged (j = 1) for E and F, κ⁰_a number-averaged (j = 0) for N.
//! Equilibrium energy and number densities B = 4π/(hc)³ T⁴ F₃(η_ν), 𝓑 = 4π/(hc)³ T³ F₂(η_ν) (eq. 49 and below; ×4 for
//! ν_x). Kirchhoff (eq. 52): η = κ_a B, η⁰ = κ⁰_a 𝓑 for ν_e, ν̄_e; for ν_x the emissivities are the leakage's free rates
//! (pair annihilation, plasmon decay, bremsstrahlung) and κ_a = η/B, κ⁰_a = η⁰/𝓑. Opacity correction (sec. 3.2.3,
//! Foucart et al. 2016): κ_a, κ_s and κ⁰_a times (ε/ε_eq)², ε = J/n the radiation's mean energy in the fluid frame at
//! the start of the step, ε_eq = B/𝓑, applied before Kirchhoff's law (for ν_x then only κ_s changes); our guard: the
//! factor is kept within [1/c_max, c_max] (`correction_max`, 100) and is 1 where the cell holds no radiation.
//! R22's second blackbody (sec. 3.2.2 ii–iii; `weak_equilibrium`, default on): where a species' equilibration time
//! [κ_a(κ_a + κ_s)]^{−½} is below Δt/2, B and 𝓑 at the temperature and Y_e of matter and trapped neutrinos in weak
//! equilibrium with the cell's lepton number and energy conserved ([`weak_equilibrium`]), at the matter's own between
//! Δt and above, linearly in between ([`coefficients`]). Without it T and Y_e are held at the matter's values during a
//! step that can be far longer than the reaction time, and both can overshoot.
//! Not implemented (open): R22's explicit treatment of the sources in optically thin cells (a saving only: we solve
//! implicitly everywhere).
//!
//! **The same arithmetic on the GPU** (`gpu/src/m1.cu`): every operation of this file in the same order, no
//! contraction, the exponentials of the rates by [`crate::hydro::eos::exp`].

#![allow(clippy::needless_range_loop, clippy::too_many_arguments, clippy::neg_cmp_op_on_partial_ord, clippy::manual_clamp, clippy::type_complexity)] // index loops follow the tensor notation; !(a > b) keeps NaN on the safe side; min/max in the GPU's order

use crate::hydro::fluid3d::{Metric, SYM};
use crate::hydro::neutrinos::{cell_rates, fermi, Leakage, NP, NUX, P_PRE4, P_Q_CODE, P_R_CODE};
use rayon::prelude::*;

/// Species (ν_e, ν̄_e, ν_x for the four heavy species), values per species (N, E, F_x, F_y, F_z), per cell.
pub const NS: usize = 3;
pub const NV: usize = 5;
pub const NR: usize = NS * NV;
/// Coefficients per species: η, κ_a, κ_s (energy), η⁰, κ⁰_a (number); per cell.
pub const NK: usize = 5;
pub const NCOEF: usize = NS * NK;
pub const K_ETA: usize = 0;
pub const K_KA: usize = 1;
pub const K_KS: usize = 2;
pub const K_ETA0: usize = 3;
pub const K_KA0: usize = 4;

/// The radiation of one cell: per species √γ N, √γ E, √γ F_x, √γ F_y, √γ F_z.
pub type Rad = [f64; NR];
/// The coefficients of one cell (code units): per species η, κ_a, κ_s, η⁰, κ⁰_a.
pub type Coef = [f64; NCOEF];

/// Indices into the M1 parameter array ([`M1::params`]): the leakage's [`NP`] first, then these (shared with
/// `gpu/src/m1.cu`'s M1_ values).
/// MeV/cm³ to code energy density; 1/cm³ to code rest-mass density (m_u n).
pub const Q_E_CODE: usize = NP;
pub const Q_N_CODE: usize = NP + 1;
/// Opacity correction on (1) or off (0), and its cap c_max.
pub const Q_CORR: usize = NP + 2;
pub const Q_CORR_MAX: usize = NP + 3;
/// The Eddington closure (1) instead of Minerbo's (0).
pub const Q_EDD: usize = NP + 4;
/// Newton: relative tolerance and iterations.
pub const Q_TOL: usize = NP + 5;
pub const Q_ITER: usize = NP + 6;
/// The range of Y_e the matter may take (the table's).
pub const Q_YE_MIN: usize = NP + 7;
pub const Q_YE_MAX: usize = NP + 8;
/// R22's second blackbody (sec. 3.2.2 ii–iii, [`weak_equilibrium`]) on (1) or off (0).
pub const Q_WEQ: usize = NP + 9;
/// Length of the parameter array.
pub const NMP: usize = NP + 10;

/// The closure.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ClosureKind {
    Minerbo,
    Eddington,
}

/// The radiation at the start.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Initial {
    /// No radiation.
    Zero,
    /// Every cell above the atmosphere: trapped radiation at equilibrium with the matter (J = B, n = 𝓑, H = 0).
    Equilibrium,
}

/// The M1 transport's settings (`[neutrinos]` with `scheme = "m1"`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct M1 {
    /// The rates' processes (the leakage's settings; its optical-depth keys are not used).
    pub rates: Leakage,
    pub closure: ClosureKind,
    /// R22's opacity correction (ε/ε_eq)², and its cap.
    pub opacity_correction: bool,
    pub correction_max: f64,
    /// Newton's method for the implicit sources: relative tolerance, iterations.
    pub tolerance: f64,
    pub iterations: usize,
    pub initial: Initial,
    /// R22's second blackbody (sec. 3.2.2 ii–iii): where a species' equilibration time is below the step, the
    /// equilibrium functions at the temperature and Y_e of matter and trapped neutrinos in weak equilibrium
    /// ([`weak_equilibrium`]); run-file key `weak_equilibrium` (default true).
    pub weak_equilibrium: bool,
}

impl Default for M1 {
    fn default() -> Self {
        Self { rates: Leakage::default(), closure: ClosureKind::Minerbo, opacity_correction: true, correction_max: 100.0, tolerance: 1e-10, iterations: 30, initial: Initial::Zero, weak_equilibrium: true }
    }
}

impl M1 {
    /// The constants (the leakage's, then [`Q_E_CODE`] ..), with the Y_e range `ye` of the table.
    pub fn params(&self, ye: (f64, f64)) -> Vec<f64> {
        let mut p = self.rates.params().to_vec();
        p.resize(NMP, 0.0);
        p[Q_E_CODE] = crate::hydro::neutrinos::MEV_ERG / (crate::hydro::eos::DENSITY_UNIT_CGS * crate::hydro::eos::C_CGS * crate::hydro::eos::C_CGS);
        p[Q_N_CODE] = crate::hydro::neutrinos::M_U_CGS / crate::hydro::eos::DENSITY_UNIT_CGS;
        p[Q_CORR] = if self.opacity_correction { 1.0 } else { 0.0 };
        p[Q_CORR_MAX] = self.correction_max;
        p[Q_EDD] = if self.closure == ClosureKind::Eddington { 1.0 } else { 0.0 };
        p[Q_TOL] = self.tolerance;
        p[Q_ITER] = self.iterations as f64;
        p[Q_YE_MIN] = ye.0;
        p[Q_YE_MAX] = ye.1;
        p[Q_WEQ] = if self.weak_equilibrium { 1.0 } else { 0.0 };
        p
    }
}

/// Parameters for tests and synthetic coefficients (no table): Minerbo, the given Newton settings, no Y_e range.
pub fn plain_params(closure: ClosureKind) -> Vec<f64> {
    M1 { closure, ..Default::default() }.params((-1e300, 1e300))
}

/// The fluid's velocity at a cell: v^i, v_i, v², W.
#[derive(Clone, Copy, Debug, Default)]
pub struct Frame {
    pub v: [f64; 3],
    pub vl: [f64; 3],
    pub v2: f64,
    pub w: f64,
}

/// γ_ij x^j and γ^ij x_j with the symmetric storage (xx, xy, xz, yy, yz, zz), summed from +0.0 in index order.
#[inline]
fn contract(g: &[f64; 6], x: &[f64; 3]) -> [f64; 3] {
    let mut o = [0.0; 3];
    for i in 0..3 {
        let mut s = 0.0;
        for j in 0..3 {
            s += g[SYM[i][j]] * x[j];
        }
        o[i] = s;
    }
    o
}

/// x_i y^i, summed from +0.0.
#[inline]
fn dot(x: &[f64; 3], y: &[f64; 3]) -> f64 {
    let mut s = 0.0;
    for i in 0..3 {
        s += x[i] * y[i];
    }
    s
}

/// The frame of a cell from its metric and v^i (`m1_frame`).
pub(crate) fn frame(m: &Metric, v: [f64; 3]) -> Frame {
    let vl = contract(&m.g, &v);
    let v2 = dot(&v, &vl);
    Frame { v, vl, v2, w: 1.0 / (1.0 - v2).sqrt() }
}

/// The closure's results for one species at one cell: χ, d_thin, P^ij (upper, symmetric storage), the fluid-frame
/// J, H_i (spatial, lower), H_α n^α and Γ.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Moments {
    pub chi: f64,
    pub dthin: f64,
    pub p: [f64; 6],
    pub j: f64,
    pub h: [f64; 3],
    pub hn: f64,
    pub gam: f64,
}

/// The six (i, j) of the symmetric storage, and the multiplicity of each in a full contraction.
const PAIRS: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];
const MULT: [f64; 6] = [1.0, 2.0, 2.0, 1.0, 2.0, 1.0];

/// The thin and thick pressure tensors P^ij (eqs. 10, 7–9) of undensitized (E, F_i), and F_i v^i (`m1_limits`).
fn limits(e: f64, f: &[f64; 3], fr: &Frame, gi: &[f64; 6]) -> ([f64; 6], [f64; 6], f64) {
    let fu = contract(gi, f);
    let f2 = dot(f, &fu);
    let fv = dot(f, &fr.v);
    let w = fr.w;
    let w2 = w * w;
    let jt = 3.0 * (e * (2.0 * w2 - 1.0) - 2.0 * w2 * fv) / (2.0 * w2 + 1.0);
    let x = w * (fv - e - jt / 3.0);
    let ht: [f64; 3] = std::array::from_fn(|i| fu[i] / w + fr.v[i] * x);
    let mut thin = [0.0; 6];
    let mut thick = [0.0; 6];
    for c in 0..6 {
        let (i, j) = PAIRS[c];
        thin[c] = if f2 > 0.0 { e * (fu[i] * fu[j]) / f2 } else { e / 3.0 * gi[c] };
        thick[c] = 4.0 / 3.0 * jt * w2 * (fr.v[i] * fr.v[j]) + w * (ht[i] * fr.v[j] + ht[j] * fr.v[i]) + jt / 3.0 * gi[c];
    }
    (thin, thick, fv)
}

/// The fluid-frame moments of (E, F_i) with the pressure `p` (`m1_fluid_frame`): J, H_i, H_α n^α, H_α H^α.
fn fluid_frame(e: f64, f: &[f64; 3], fv: f64, fr: &Frame, m: &Metric, p: &[f64; 6]) -> (f64, [f64; 3], f64, f64) {
    let w = fr.w;
    let mut pvv = 0.0;
    for c in 0..6 {
        let (i, j) = PAIRS[c];
        pvv += MULT[c] * (p[c] * (fr.vl[i] * fr.vl[j]));
    }
    let j = w * w * (e - 2.0 * fv + pvv);
    let pv = contract(p, &fr.vl);
    let pvl = contract(&m.g, &pv);
    let h: [f64; 3] = std::array::from_fn(|i| w * f[i] - w * pvl[i] - j * w * fr.vl[i]);
    let hn = w * (fv - e + j);
    let hu = contract(&m.gi, &h);
    let h2 = dot(&h, &hu) - hn * hn;
    (j, h, hn, h2)
}

/// d_thin = (3χ − 1)/2 = ξ²(6 − 2ξ + 6ξ²)/10 of the Minerbo closure (eq. 12).
#[inline]
fn dthin_of(z: f64) -> f64 {
    z * z * (6.0 - 2.0 * z + 6.0 * z * z) / 10.0
}

/// The closure at flux-factor guess `z`: f(z) = ξ_c − z and the moments.
fn closure_at(z: f64, e: f64, f: &[f64; 3], fv: f64, fr: &Frame, m: &Metric, thin: &[f64; 6], thick: &[f64; 6]) -> (f64, Moments) {
    let dthin = dthin_of(z);
    let dthick = 1.0 - dthin;
    let p: [f64; 6] = std::array::from_fn(|c| dthin * thin[c] + dthick * thick[c]);
    let (j, h, hn, h2) = fluid_frame(e, f, fv, fr, m, &p);
    let xi = if j > 0.0 && h2 > 0.0 { h2.sqrt() / j } else { 0.0 };
    let gam = if j > 0.0 { fr.w * (e - fv) / j } else { 0.0 };
    let gam = if gam > 0.0 { gam } else { fr.w };
    (xi - z, Moments { chi: 1.0 / 3.0 + 2.0 / 3.0 * dthin, dthin, p, j, h, hn, gam })
}

/// The closure of undensitized (E, F_i) at a cell (`m1_closure`): χ from ξ_c(ξ) = ξ by the Illinois method on
/// [0, 1] (to 10⁻¹³, at most 64 steps), or χ = 1/3 with `eddington`. E ≤ 0: no radiation (χ = 1/3, P = 0).
pub(crate) fn closure(e: f64, f: &[f64; 3], fr: &Frame, m: &Metric, eddington: bool) -> Moments {
    if !(e > 0.0) {
        return Moments { chi: 1.0 / 3.0, gam: fr.w, ..Default::default() };
    }
    let (thin, thick, fv) = limits(e, f, fr, &m.gi);
    let (fa0, ma) = closure_at(0.0, e, f, fv, fr, m, &thin, &thick);
    if eddington || !(fa0 > 0.0) {
        return ma;
    }
    let (fb0, mb) = closure_at(1.0, e, f, fv, fr, m, &thin, &thick);
    if !(fb0 < 0.0) {
        return mb;
    }
    let (mut a, mut fa, mut b, mut fb) = (0.0, fa0, 1.0, fb0);
    let mut side = 0;
    let mut best = mb;
    for _ in 0..64 {
        let z = (a * fb - b * fa) / (fb - fa);
        let (fz, mz) = closure_at(z, e, f, fv, fr, m, &thin, &thick);
        best = mz;
        if fz.abs() <= 1e-13 {
            break;
        }
        if fz < 0.0 {
            b = z;
            fb = fz;
            if side == -1 {
                fa *= 0.5;
            }
            side = -1;
        } else {
            a = z;
            fa = fz;
            if side == 1 {
                fb *= 0.5;
            }
            side = 1;
        }
        if b - a <= 1e-15 {
            break;
        }
    }
    best
}

/// The pressure P^ij of undensitized (E, F_i) with a given χ (the stress-energy and output; `m1_pressure`).
pub fn pressure(e: f64, f: &[f64; 3], fr: &Frame, gi: &[f64; 6], chi: f64) -> [f64; 6] {
    if !(e > 0.0) {
        return [0.0; 6];
    }
    let (thin, thick, _) = limits(e, f, fr, gi);
    let dthick = 1.5 * (1.0 - chi);
    let dthin = 1.0 - dthick;
    std::array::from_fn(|c| dthin * thin[c] + dthick * thick[c])
}

/// The radiation's stress-energy at a cell (ρ, S_i, S_ij, S as the fluid's 11 values of
/// [`crate::hydro::fluid_cells::CellFluid::stress_energy_points`]): Σ over species of E, F_i, P_ij and γ_ij P^ij (species
/// without radiation, E ≤ 0, add nothing).
pub(crate) fn stress(r: &Rad, chi: &[f64; NS], fr: &Frame, m: &Metric) -> [f64; 11] {
    let mut o = [0.0; 11];
    for s in 0..NS {
        let b = s * NV;
        let e = r[b + 1] / m.sqrtg;
        if !(e > 0.0) {
            continue;
        }
        let f = [r[b + 2] / m.sqrtg, r[b + 3] / m.sqrtg, r[b + 4] / m.sqrtg];
        let p = pressure(e, &f, fr, &m.gi, chi[s]);
        o[0] += e;
        for i in 0..3 {
            o[1 + i] += f[i];
        }
        let mut tr = 0.0;
        for c in 0..6 {
            let (i, j) = PAIRS[c];
            // P_ij = γ_ik P^kl γ_lj
            let mut s2 = 0.0;
            for k in 0..3 {
                for l in 0..3 {
                    s2 += m.g[SYM[i][k]] * p[SYM[k][l]] * m.g[SYM[l][j]];
                }
            }
            o[4 + c] += s2;
            tr += MULT[c] * (m.g[c] * p[c]);
        }
        o[10] += tr;
    }
    o
}

/// The undensitized collisional sources of (E, F_i) (eqs. 25, 26 over α√γ... i.e. S/√γ).
#[inline]
fn sources(e: f64, fv: f64, mo: &Moments, fr: &Frame, alpha: f64, eta: f64, ka: f64, ks: f64) -> [f64; 4] {
    let kas = ka + ks;
    let w = fr.w;
    let se = alpha * w * (eta + ks * mo.j - kas * (e - fv));
    let a = alpha * w * (eta - ka * mo.j);
    [se, a * fr.vl[0] - alpha * kas * mo.h[0], a * fr.vl[1] - alpha * kas * mo.h[1], a * fr.vl[2] - alpha * kas * mo.h[2]]
}

/// The Jacobian ∂S/∂(E, F_j) of the undensitized sources (R22 eqs. 33–48; d_thin, d_thick held fixed).
fn jacobian(e: f64, f: &[f64; 3], fr: &Frame, m: &Metric, dthin: f64, alpha: f64, ka: f64, ks: f64) -> [[f64; 4]; 4] {
    let dthick = 1.0 - dthin;
    let kas = ka + ks;
    let (w, v2) = (fr.w, fr.v2);
    let w2 = w * w;
    let w3 = w2 * w;
    let fu = contract(&m.gi, f);
    let fm = dot(f, &fu).sqrt();
    let fv = dot(f, &fr.v);
    let (vf, ef, fl, fh): (f64, f64, [f64; 3], [f64; 3]) = if fm > 0.0 { (fv / fm, e / fm, std::array::from_fn(|i| f[i] / fm), std::array::from_fn(|i| fu[i] / fm)) } else { (0.0, 0.0, [0.0; 3], [0.0; 3]) };
    let q = 1.0 + 2.0 * w2;
    let djde = w2 + dthin * vf * vf * w2 + dthick * (3.0 - 2.0 * w2) * (w2 - 1.0) / q;
    let jfv = 2.0 * w2 * (-1.0 + dthin * ef * vf + 2.0 * dthick * (w2 - 1.0) / q);
    let jff = -2.0 * dthin * w2 * ef * vf * vf;
    let hev = w3 * (-1.0 - dthin * vf * vf + dthick * (2.0 * w2 - 3.0) / q);
    let hef = -dthin * w * vf;
    let hfd = w * (1.0 - dthick * v2 - dthin * ef * vf);
    let hfvv = 2.0 * w3 * (1.0 - dthin * ef * vf - dthick * (v2 + 1.0 / (2.0 * w2 * q)));
    let hfff = 2.0 * dthin * w * ef * vf;
    let hfvf = 2.0 * dthin * w3 * ef * vf * vf;
    let hffv = -dthin * w * ef;
    let (v, vl) = (fr.v, fr.vl);
    let djdf: [f64; 3] = std::array::from_fn(|j| jfv * v[j] + jff * fh[j]);
    let mut jm = [[0.0; 4]; 4];
    jm[0][0] = -alpha * w * (kas - ks * djde);
    for j in 0..3 {
        jm[0][1 + j] = alpha * w * ks * djdf[j] + alpha * w * kas * v[j];
    }
    for i in 0..3 {
        let dhde = hev * vl[i] + hef * fl[i];
        jm[1 + i][0] = -alpha * (kas * dhde + w * ka * djde * vl[i]);
        for j in 0..3 {
            let d = if i == j { hfd } else { 0.0 };
            let dhdf = d + hfvv * vl[i] * v[j] + hfff * fl[i] * fh[j] + hfvf * vl[i] * fh[j] + hffv * fl[i] * v[j];
            jm[1 + i][1 + j] = -alpha * (kas * dhdf + w * ka * vl[i] * djdf[j]);
        }
    }
    jm
}

/// Solve a x = b (4 × 4) by Gaussian elimination with partial pivoting (the first largest pivot); None if singular.
pub fn solve4(mut a: [[f64; 4]; 4], mut b: [f64; 4]) -> Option<[f64; 4]> {
    for col in 0..4 {
        let mut piv = col;
        for r in col + 1..4 {
            if a[r][col].abs() > a[piv][col].abs() {
                piv = r;
            }
        }
        if !(a[piv][col] != 0.0) {
            return None;
        }
        if piv != col {
            a.swap(piv, col);
            b.swap(piv, col);
        }
        for r in col + 1..4 {
            let fct = a[r][col] / a[col][col];
            for c in col..4 {
                a[r][c] -= fct * a[col][c];
            }
            b[r] -= fct * b[col];
        }
    }
    let mut x = [0.0; 4];
    for r in (0..4).rev() {
        let mut s = b[r];
        for c in r + 1..4 {
            s -= a[r][c] * x[c];
        }
        x[r] = s / a[r][r];
    }
    Some(x)
}

/// Newton's method for x = xw + dt s(x) from `x0`; Some((x, its moments)) when the residual |r_E| + Σ|r_F_i| is at
/// most tol (|E| + |E_W|) within `iters` iterations.
fn newton(x0: [f64; 4], xw: &[f64; 4], dt: f64, fr: &Frame, m: &Metric, co: &[f64], eddington: bool, tol: f64, iters: usize) -> Option<([f64; 4], Moments)> {
    let (eta, ka, ks) = (co[K_ETA], co[K_KA], co[K_KS]);
    let mut x = x0;
    for _ in 0..iters {
        let f = [x[1], x[2], x[3]];
        let mo = closure(x[0], &f, fr, m, eddington);
        let fv = dot(&f, &fr.v);
        let s = sources(x[0], fv, &mo, fr, m.alpha, eta, ka, ks);
        let r: [f64; 4] = std::array::from_fn(|k| x[k] - xw[k] - dt * s[k]);
        let err = r[0].abs() + r[1].abs() + r[2].abs() + r[3].abs();
        if err <= tol * (x[0].abs() + xw[0].abs()) {
            return Some((x, mo));
        }
        if !(err < f64::INFINITY) {
            return None;
        }
        let jm = jacobian(x[0], &f, fr, m, mo.dthin, m.alpha, ka, ks);
        let a: [[f64; 4]; 4] = std::array::from_fn(|k| std::array::from_fn(|l| if k == l { 1.0 - dt * jm[k][l] } else { -(dt * jm[k][l]) }));
        let d = solve4(a, [-r[0], -r[1], -r[2], -r[3]])?;
        for k in 0..4 {
            x[k] += d[k];
        }
    }
    None
}

/// The initial guess of the implicit step (R22 sec. 3.2.4): the fluid-frame update of (J̃, H̃_i) of the explicit
/// state, boosted back with χ = 1/3.
fn initial_guess(xw: &[f64; 4], dt: f64, fr: &Frame, m: &Metric, co: &[f64], eddington: bool) -> [f64; 4] {
    let f = [xw[1], xw[2], xw[3]];
    let mo = closure(xw[0], &f, fr, m, eddington);
    let w = fr.w;
    let kas = co[K_KA] + co[K_KS];
    let jh = (mo.j + dt / w * co[K_ETA]) / (1.0 + dt / w * co[K_KA]);
    let hh: [f64; 3] = std::array::from_fn(|i| mo.h[i] / (1.0 + dt / w * kas));
    let hn = -dot(&fr.v, &hh);
    let e = 4.0 / 3.0 * jh * w * w - 2.0 * w * hn - jh / 3.0;
    let mut x = [e, 0.0, 0.0, 0.0];
    for i in 0..3 {
        x[1 + i] = 4.0 / 3.0 * jh * w * w * fr.vl[i] + w * hh[i] - w * hn * fr.vl[i];
    }
    x
}

/// Keep (E, F_i) physical (undensitized or densitized alike): E ≥ 0 and F_i F^i ≤ E² (F scaled down).
#[inline]
fn limit(x: &mut [f64; 4], gi: &[f64; 6]) {
    if !(x[0] > 0.0) {
        *x = [0.0; 4];
        return;
    }
    let f = [x[1], x[2], x[3]];
    let f2 = dot(&f, &contract(gi, &f));
    if f2 > x[0] * x[0] {
        let s = x[0] / f2.sqrt();
        for i in 0..3 {
            x[1 + i] = f[i] * s;
        }
    }
}

/// Every species of a cell kept physical: N ≥ 0, E ≥ 0, |F| ≤ E (`m1_limit_cell`; ghost cells after prolongation).
pub fn limit_cell(r: &mut Rad, gi: &[f64; 6]) {
    for s in 0..NS {
        let b = s * NV;
        if !(r[b] > 0.0) {
            r[b] = 0.0;
        }
        let mut x = [r[b + 1], r[b + 2], r[b + 3], r[b + 4]];
        limit(&mut x, gi);
        r[b + 1..b + 5].copy_from_slice(&x);
    }
}

/// [`update_cell`]'s flags: Newton fell back to χ = 1/3 for some species (harmless: R22's linearization).
pub const FELL_BACK: u8 = 1;
/// Newton failed with χ = 1/3 too for some species, which then took the fluid-frame estimate of [`initial_guess`]
/// (review 4.3 of 16 Dec 2026: before, it kept its explicit state, i.e. no exchange with the matter for that step,
/// counted with the harmless fallbacks; in opaque matter radiation could stream through).
pub const FAILED: u8 = 2;

/// The implicit step of one cell (`m1_update_cell`): from Uᵏ (`base`), the explicit rate (−div F + G) and the cell's
/// coefficients, U = Uᵏ + dt·rate + dt S[U] for every species (E, F_i by Newton, N after them), the radiation kept
/// physical; returns the new state and the change by the sources (densitized), and the flags [`FELL_BACK`] (Newton
/// fell back to χ = 1/3 for some species) and [`FAILED`] (it failed with χ = 1/3 too: the species takes the
/// fluid-frame update of R22 sec. 3.2.4, the initial guess, which R22 uses only as a guess since it is exact only to
/// leading order in v; still the matter's absorption, emission and scattering act on it).
pub(crate) fn update_cell(prm: &[f64], base: &Rad, rate: &Rad, dt: f64, co: &Coef, fr: &Frame, m: &Metric) -> (Rad, Rad, u8) {
    let eddington = prm[Q_EDD] != 0.0;
    let (tol, iters) = (prm[Q_TOL], prm[Q_ITER] as usize);
    let sg = m.sqrtg;
    let mut out = [0.0; NR];
    let mut delta = [0.0; NR];
    let mut flags = 0u8;
    for s in 0..NS {
        let b = s * NV;
        let c = &co[s * NK..s * NK + NK];
        let w: [f64; NV] = std::array::from_fn(|k| base[b + k] + dt * rate[b + k]);
        let passive = c[K_ETA] == 0.0 && c[K_KA] == 0.0 && c[K_KS] == 0.0 && c[K_ETA0] == 0.0 && c[K_KA0] == 0.0;
        if passive {
            let mut x = [w[1], w[2], w[3], w[4]];
            limit(&mut x, &m.gi);
            out[b] = if w[0] > 0.0 { w[0] } else { 0.0 };
            out[b + 1..b + 5].copy_from_slice(&x);
            continue;
        }
        // the explicit state made physical first (E ≥ 0, |F| ≤ E: an undershoot of the transport is not solved for)
        let mut xw = [w[1] / sg, w[2] / sg, w[3] / sg, w[4] / sg];
        limit(&mut xw, &m.gi);
        let x0 = initial_guess(&xw, dt, fr, m, c, eddington);
        let mut x = match newton(x0, &xw, dt, fr, m, c, eddington, tol, iters) {
            Some((x, _)) => x,
            None => {
                flags |= FELL_BACK;
                match newton(x0, &xw, dt, fr, m, c, true, tol, iters) {
                    Some((x, _)) => x,
                    None => {
                        flags |= FAILED;
                        x0
                    }
                }
            }
        };
        limit(&mut x, &m.gi);
        let mo = closure(x[0], &[x[1], x[2], x[3]], fr, m, eddington);
        let n = (w[0] / sg + dt * m.alpha * c[K_ETA0]) / (1.0 + dt * m.alpha * c[K_KA0] / mo.gam);
        out[b] = if n > 0.0 { n * sg } else { 0.0 };
        for k in 0..4 {
            out[b + 1 + k] = x[k] * sg;
        }
        for k in 0..NV {
            delta[b + k] = out[b + k] - w[k];
        }
    }
    (out, delta, flags)
}

/// What the fluid gets from a cell's source changes `delta`: [Δτ, ΔS_x, ΔS_y, ΔS_z, Δ(D Y_e)] = −(Σ ΔE, Σ ΔF_i,
/// ΔN_νe − ΔN_ν̄e).
pub fn exchange_of(delta: &Rad) -> [f64; 5] {
    let mut o = [0.0; 5];
    for s in 0..NS {
        let b = s * NV;
        o[0] -= delta[b + 1];
        for i in 0..3 {
            o[1 + i] -= delta[b + 2 + i];
        }
    }
    o[4] = -(delta[0] - delta[NV]);
    o
}

/// The fractions [θ_E, θ_N] ≤ 1 of a cell's exchange `ex` the fluid can take given its τ, D and D Y_e (`m1_theta`):
/// θ_E of the energy and momentum (τ ≥ 0), θ_N of the lepton number (Y_e in the table's range). Apart, as R22 limits
/// "the changes in the radiation quantities that would correspond to negative matter energy density, or to electron
/// fractions outside the boundaries of the EOS table": the radiation quantity of the lepton number is N_νe − N_ν̄e,
/// so a cell at the table's edge of Y_e keeps its energy and momentum exchange (thermalization, the damping of F by
/// the opacities) and only its ν_e, ν̄_e number changes are limited.
pub fn theta(prm: &[f64], ex: &[f64; 5], tau: f64, d: f64, dye: f64) -> [f64; 2] {
    let mut te = 1.0f64;
    if ex[0] < 0.0 && tau + ex[0] < 0.0 {
        te = if tau > 0.0 { tau / -ex[0] } else { 0.0 };
    }
    let mut tn = 1.0f64;
    let (lo, hi) = (d * prm[Q_YE_MIN], d * prm[Q_YE_MAX]);
    if ex[4] < 0.0 && dye + ex[4] < lo {
        tn = if dye > lo { (dye - lo) / -ex[4] } else { 0.0 };
    }
    if ex[4] > 0.0 && dye + ex[4] > hi {
        tn = if dye < hi { (hi - dye) / ex[4] } else { 0.0 };
    }
    [te, tn]
}

/// The fraction of variable `k` (0 = N, 1.. = E, F_i) of species `s` that a cell takes of its source change, given
/// [`theta`]'s [θ_E, θ_N]: E and F_i θ_E, N of ν_e and ν̄_e θ_N, N of ν_x 1 (it carries no lepton number).
#[inline]
pub fn theta_of(th: &[f64; 2], s: usize, k: usize) -> f64 {
    if k > 0 {
        th[0]
    } else if s == NUX {
        1.0
    } else {
        th[1]
    }
}

/// The densitized flux along `a` of every variable of a cell (`m1_cell_flux`), with its closure `mo`.
pub(crate) fn cell_flux(u: &Rad, mo: &[Moments; NS], fr: &Frame, m: &Metric, a: usize) -> Rad {
    let sg = m.sqrtg;
    let (alpha, ba) = (m.alpha, m.beta[a]);
    let mut o = [0.0; NR];
    for s in 0..NS {
        let b = s * NV;
        let mo = &mo[s];
        let e = u[b + 1] / sg;
        let f = [u[b + 2] / sg, u[b + 3] / sg, u[b + 4] / sg];
        let fu = contract(&m.gi, &f);
        o[b + 1] = sg * (alpha * fu[a] - ba * e);
        for k in 0..3 {
            let mut pak = 0.0;
            for j in 0..3 {
                pak += mo.p[SYM[a][j]] * m.g[SYM[j][k]];
            }
            o[b + 2 + k] = sg * (alpha * pak - ba * f[k]);
        }
        // α f^a = αW v^a − Wβ^a + (α H^a_⊥ + H_n β^a)/J
        let w = fr.w;
        let mut af = alpha * w * fr.v[a] - w * ba;
        if mo.j > 0.0 {
            let hu = contract(&m.gi, &mo.h);
            af += (alpha * hu[a] + mo.hn * ba) / mo.j;
        }
        o[b] = u[b] / mo.gam * af;
    }
    o
}

/// The metric terms G (densitized) of every variable of a cell (`m1_metric_terms`).
pub(crate) fn metric_terms(u: &Rad, mo: &[Moments; NS], m: &Metric) -> Rad {
    let sg = m.sqrtg;
    let mut o = [0.0; NR];
    for s in 0..NS {
        let b = s * NV;
        let p = &mo[s].p;
        let e = u[b + 1] / sg;
        let f = [u[b + 2] / sg, u[b + 3] / sg, u[b + 4] / sg];
        let fu = contract(&m.gi, &f);
        let mut pk = 0.0;
        for c in 0..6 {
            pk += MULT[c] * (p[c] * m.k[c]);
        }
        o[b + 1] = sg * (m.alpha * pk - dot(&fu, &m.dalpha));
        for k in 0..3 {
            let mut fb = 0.0;
            for i in 0..3 {
                fb += f[i] * m.dbeta[k][i];
            }
            let mut pg = 0.0;
            for c in 0..6 {
                pg += MULT[c] * (p[c] * m.dg[k][c]);
            }
            o[b + 2 + k] = sg * (fb - e * m.dalpha[k] + 0.5 * m.alpha * pg);
        }
    }
    o
}

/// The flux through a face of one variable (eqs. 24–30, `m1_face`): u at the cells i − 1, i, i + 1, i + 2, f at i,
/// i + 1, the face's speed c, A from the cells' κ_as and the spacing.
#[inline]
pub fn face(ull: f64, ul: f64, ur: f64, urr: f64, fl: f64, fr: f64, c: f64, a0: f64) -> f64 {
    let ho = 0.5 * (fl + fr);
    let du = ur - ul;
    if du == 0.0 {
        return ho;
    }
    let (dl, dr) = (ul - ull, urr - ur);
    let phi = (dl / du).min(dr / du).min(1.0).max(0.0);
    let a = if dl * du < 0.0 && du * dr < 0.0 { 1.0 } else { a0 };
    ho - a * (1.0 - phi) * (0.5 * c * du)
}

/// A from the two cells' κ_as of a species and the spacing h: min(1, 1/(h κ_ave)).
#[inline]
pub fn a_coefficient(kl: f64, kr: f64, h: f64) -> f64 {
    let x = h * (0.5 * (kl + kr));
    if x > 1.0 { 1.0 / x } else { 1.0 }
}

/// The characteristic speed of a cell along `a`: α√γ^aa + |β^a|.
#[inline]
pub(crate) fn speed(m: &Metric, a: usize) -> f64 {
    m.alpha * m.gi[SYM[a][a]].sqrt() + m.beta[a].abs()
}

/// A box of cells for the transport: dimensions (cells per axis), spacing, ghost layers, the cells' metric and the
/// fluid's v^i.
pub(crate) struct Cells<'a> {
    pub dims: [usize; 3],
    pub h: f64,
    pub ghost: usize,
    pub metric: &'a [Metric],
    pub vel: &'a [[f64; 3]],
}

impl Cells<'_> {
    fn len(&self) -> usize {
        self.dims[0] * self.dims[1] * self.dims[2]
    }
    fn coords(&self, p: usize) -> [usize; 3] {
        let [_, ny, nz] = self.dims;
        [p / (ny * nz), (p / nz) % ny, p % nz]
    }
    fn strides(&self) -> [usize; 3] {
        [self.dims[1] * self.dims[2], self.dims[2], 1]
    }
    /// Whether cell `p` is active (not a ghost) along every axis.
    pub fn active(&self, p: usize) -> bool {
        let c = self.coords(p);
        (0..3).all(|a| c[a] >= self.ghost && c[a] < self.dims[a] - self.ghost)
    }
}

/// The outer boundary of level 0 (`m1_outflow`): every ghost cell the copy of the nearest active cell, with the
/// flux components that point into the box set to zero (radiation leaves, none enters).
pub(crate) fn outflow(g: &Cells, u: &mut [Rad]) {
    let lo = g.ghost;
    for p in 0..g.len() {
        if g.active(p) {
            continue;
        }
        let c = g.coords(p);
        let src: [usize; 3] = std::array::from_fn(|a| c[a].clamp(lo, g.dims[a] - lo - 1));
        let mut r = u[(src[0] * g.dims[1] + src[1]) * g.dims[2] + src[2]];
        for a in 0..3 {
            for s in 0..NS {
                let k = s * NV + 2 + a;
                if (c[a] < lo && r[k] > 0.0) || (c[a] >= g.dims[a] - lo && r[k] < 0.0) {
                    r[k] = 0.0;
                }
            }
        }
        u[p] = r;
    }
}

/// Face fluxes per axis, as [`crate::hydro::fluid_cells::Faces`]: entry p of axis a is the flux through the low face of cell
/// p along a (faces of the active cells; zero elsewhere).
pub type RadFaces = [Vec<Rad>; 3];

/// The face fluxes of a state (`m1_faces`).
fn faces(g: &Cells, u: &[Rad], mo: &[[Moments; NS]], co: &[Coef], fr: &[Frame]) -> RadFaces {
    let st = g.strides();
    let (lo, n) = (g.ghost, g.dims);
    std::array::from_fn(|a| {
        (0..g.len())
            .into_par_iter()
            .map(|p| {
                let c = g.coords(p);
                let ok = (0..3).all(|b| if b == a { c[b] >= lo && c[b] <= n[b] - lo } else { c[b] >= lo && c[b] < n[b] - lo });
                if !ok {
                    return [0.0; NR];
                }
                let (l, r) = (p - st[a], p);
                let (fl, frx) = (cell_flux(&u[l], &mo[l], &fr[l], &g.metric[l], a), cell_flux(&u[r], &mo[r], &fr[r], &g.metric[r], a));
                let cs = speed(&g.metric[l], a).max(speed(&g.metric[r], a));
                let mut o = [0.0; NR];
                for s in 0..NS {
                    let a0 = a_coefficient(co[l][s * NK + K_KA] + co[l][s * NK + K_KS], co[r][s * NK + K_KA] + co[r][s * NK + K_KS], g.h);
                    for k in 0..NV {
                        let v = s * NV + k;
                        o[v] = face(u[l - st[a]][v], u[l][v], u[r][v], u[r + st[a]][v], fl[v], frx[v], cs, a0);
                    }
                }
                o
            })
            .collect()
    })
}

/// −div F + G of every active cell (zero on the ghosts; `m1_rate`).
fn rates(g: &Cells, u: &[Rad], mo: &[[Moments; NS]], fx: &RadFaces) -> Vec<Rad> {
    let st = g.strides();
    (0..g.len())
        .into_par_iter()
        .map(|p| {
            if !g.active(p) {
                return [0.0; NR];
            }
            let gm = metric_terms(&u[p], &mo[p], &g.metric[p]);
            let mut o = [0.0; NR];
            for v in 0..NR {
                let mut r = 0.0;
                for a in 0..3 {
                    r -= (fx[a][p + st[a]][v] - fx[a][p][v]) / g.h;
                }
                o[v] = r + gm[v];
            }
            o
        })
        .collect()
}

/// The closures of every cell of a state (`m1_closures`).
pub(crate) fn closures(g: &Cells, u: &[Rad], fr: &[Frame], eddington: bool) -> Vec<[Moments; NS]> {
    (0..g.len())
        .into_par_iter()
        .map(|p| {
            let m = &g.metric[p];
            std::array::from_fn(|s| {
                let b = s * NV;
                closure(u[p][b + 1] / m.sqrtg, &[u[p][b + 2] / m.sqrtg, u[p][b + 3] / m.sqrtg, u[p][b + 4] / m.sqrtg], &fr[p], m, eddington)
            })
        })
        .collect()
}

/// A box's step of the radiation under way (R22 eq. 23): [`Transport::first`] substep, [`Transport::second`], [`Transport::closure`]. The ghost
/// cells are filled by the caller before each of them: at the start, at half and at the end of the step.
pub(crate) struct Transport {
    /// Eddington's closure instead of Minerbo's.
    eddington: bool,
    frames: Vec<Frame>,
    coefficients: Vec<Coef>,
    /// The state U* after the first substep.
    pub star: Vec<Rad>,
    /// The time integral of the face fluxes over the step (Δt times the second substep's, for refluxing).
    pub faces: RadFaces,
    /// Cell updates where Newton fell back to χ = 1/3 for some species, and where it failed with χ = 1/3 too ([`FAILED`]: the
    /// fluid-frame estimate taken).
    pub fallbacks: usize,
    pub failures: usize,
}

impl Transport {
    /// Substep 1 from the state `rad`: U* = Uᵏ + Δt/2 (−div F[Uᵏ] + G[Uᵏ] + S[U*]). `coef(p, U_p, closure_p)` gives a cell's coefficients
    /// (zero: no interaction).
    pub fn first(prm: &[f64], g: &Cells, rad: &[Rad], coef: &(dyn Fn(usize, &Rad, &[Moments; NS], &Frame) -> Coef + Sync), dt: f64) -> Self {
        let (n, eddington) = (g.len(), prm[Q_EDD] != 0.0);
        let fr: Vec<Frame> = (0..n).into_par_iter().map(|p| frame(&g.metric[p], g.vel[p])).collect();
        let mo = closures(g, rad, &fr, eddington);
        let co: Vec<Coef> = (0..n).into_par_iter().map(|p| coef(p, &rad[p], &mo[p], &fr[p])).collect();
        let r = rates(g, rad, &mo, &faces(g, rad, &mo, &co, &fr));
        let half: Vec<(Rad, u8)> = (0..n).into_par_iter().map(|p| if g.active(p) { let (x, _, fb) = update_cell(prm, &rad[p], &r[p], 0.5 * dt, &co[p], &fr[p], &g.metric[p]); (x, fb) } else { (rad[p], 0) }).collect();
        let mut t = Self { eddington, frames: fr, coefficients: co, star: half.iter().map(|h| h.0).collect(), faces: Default::default(), fallbacks: 0, failures: 0 };
        t.count(half.iter().map(|h| h.1));
        t
    }

    fn count(&mut self, flags: impl Iterator<Item = u8>) {
        for f in flags {
            self.fallbacks += (f & FELL_BACK != 0) as usize;
            self.failures += (f & FAILED != 0) as usize;
        }
    }

    /// Substep 2: Uᵏ⁺¹ = Uᵏ + Δt (−div F[U*] + G[U*] + S[Uᵏ⁺¹]) from `rad` = Uᵏ. The new state, and per cell what the fluid gets
    /// ([`exchange_of`] scaled by [`theta`]; zero on ghosts and on cells without coefficients). `fluid(p)`: the fluid's τ, D, D Y_e for the
    /// limits of the exchange (None: no limits).
    pub fn second(&mut self, prm: &[f64], g: &Cells, rad: &[Rad], fluid: Option<&(dyn Fn(usize) -> [f64; 3] + Sync)>, dt: f64) -> (Vec<Rad>, Vec<[f64; 5]>) {
        let (fr, co, star) = (&self.frames, &self.coefficients, &self.star);
        let mo = closures(g, star, fr, self.eddington);
        let fx = faces(g, star, &mo, co, fr);
        let r2 = rates(g, star, &mo, &fx);
        let full: Vec<(Rad, [f64; 5], u8)> = (0..g.len())
            .into_par_iter()
            .map(|p| {
                if !g.active(p) {
                    return (rad[p], [0.0; 5], 0);
                }
                let m = &g.metric[p];
                let (mut x, delta, fb) = update_cell(prm, &rad[p], &r2[p], dt, &co[p], &fr[p], m);
                let mut ex = exchange_of(&delta);
                if let Some(fl) = fluid {
                    let [tau, d, dye] = fl(p);
                    let th = theta(prm, &ex, tau, d, dye);
                    if th[0] < 1.0 || th[1] < 1.0 {
                        // the cell's changes scaled down: U = W + θ ΔU, θ_E for E and F_i, θ_N for N of ν_e and ν̄_e
                        for v in 0..NR {
                            let w = rad[p][v] + dt * r2[p][v];
                            x[v] = w + theta_of(&th, v / NV, v % NV) * delta[v];
                        }
                        limit_cell(&mut x, &m.gi);
                        let d2: Rad = std::array::from_fn(|v| x[v] - (rad[p][v] + dt * r2[p][v]));
                        ex = exchange_of(&d2);
                    }
                }
                (x, ex, fb)
            })
            .collect();
        self.faces = std::array::from_fn(|a| fx[a].iter().map(|f| std::array::from_fn(|v| dt * f[v])).collect());
        self.count(full.iter().map(|f| f.2));
        (full.iter().map(|f| f.0).collect(), full.iter().map(|f| f.1).collect())
    }

    /// The closure's χ of every cell of the new state.
    pub fn closure(&self, g: &Cells, rad: &[Rad]) -> Vec<[f64; NS]> {
        closures(g, rad, &self.frames, self.eddington).iter().map(|m| std::array::from_fn(|s| m[s].chi)).collect()
    }
}

/// One step of the radiation of a box by `dt` without a fluid: `fill(state, frac)` sets the ghost cells at the fraction `frac` of the step
/// (0, ½, 1). The number of fallbacks.
#[cfg(test)]
pub(crate) fn step(
    prm: &[f64],
    g: &Cells,
    rad: &mut Vec<Rad>,
    chi: &mut Vec<[f64; NS]>,
    coef: &(dyn Fn(usize, &Rad, &[Moments; NS], &Frame) -> Coef + Sync),
    dt: f64,
    fill: &mut dyn FnMut(&mut [Rad], f64),
) -> usize {
    fill(rad, 0.0);
    let mut t = Transport::first(prm, g, rad, coef, dt);
    fill(&mut t.star, 0.5);
    *rad = t.second(prm, g, rad, None, dt).0;
    fill(rad, 1.0);
    *chi = t.closure(g, rad);
    t.fallbacks
}

/// The equilibrium energy and number densities B, 𝓑 (code units) of the three species at a cell (`m1_equilibrium`;
/// ν_x four species): T = e^y, η_νe = η_e + (μ_p − μ_n)/T, η_ν̄e = −η_νe, η_νx = 0.
pub fn equilibrium(prm: &[f64], y: f64, comp: &[f64; crate::hydro::eos::tabulated::NC]) -> [[f64; 2]; NS] {
    use crate::hydro::eos::tabulated::{C_MU_E, C_MU_N, C_MU_P};
    let t = crate::hydro::eos::exp(y);
    let eta_e = comp[C_MU_E] / t;
    let eta_hat = (comp[C_MU_N] - comp[C_MU_P]) / t;
    let eta_eq = eta_e - eta_hat;
    let etas = [eta_eq, -eta_eq, 0.0];
    let t2 = t * t;
    let t4 = t2 * t2;
    let mult = [1.0, 1.0, 4.0];
    std::array::from_fn(|s| {
        let b = prm[P_PRE4] * t4 * fermi(3, etas[s]) * prm[Q_E_CODE];
        let nb = prm[P_PRE4] * t2 * t * fermi(2, etas[s]) * prm[Q_N_CODE];
        [mult[s] * b, mult[s] * nb]
    })
}

/// Newton iterations of [`weak_equilibrium`], and its convergence: steps in y = ln T and Y_e below these.
pub const WEQ_ITER: usize = 40;
pub const WEQ_TOL_Y: f64 = 1e-11;
pub const WEQ_TOL_YE: f64 = 1e-12;

/// The temperature and Y_e matter would reach in weak equilibrium with the trapped neutrinos (`m1_weak_equilibrium`;
/// R22 sec. 3.2.2 ii, after Perego et al. 2019, eqs. 90–91): at fixed ρ, the total lepton fraction
/// Y_l = Y_e + (n_νe − n_ν̄e)/ρ and the total energy density u = ρ ε(ρ, T, Y_e) + Σ_s J_s (the radiation's fluid-frame
/// n and J at the start of the step, `nj`; n as rest-mass density, so n/ρ is per baryon) are conserved, with the
/// neutrinos at their equilibrium densities 𝓑_s, B_s ([`equilibrium`], η_νe = η_e + η_p − η_n = −η_ν̄e, η_νx = 0,
/// ν_x four species): Y_e,eq + (𝓑_νe − 𝓑_ν̄e)/ρ = Y_l and ρ ε(ρ, T_eq, Y_e,eq) + Σ B_s = u. Newton's method in
/// (ln T, Y_e) from the matter's (y, Y_e), the Jacobian by forward differences (10⁻⁶ in ln T, 10⁻⁷ in Y_e; backward at
/// the table's upper edges), steps capped at 0.5 in ln T and 0.05 in Y_e (both scaled together) and kept in the table;
/// converged when the step is below [`WEQ_TOL_Y`], [`WEQ_TOL_YE`] and the residuals below 10⁻⁹ (lepton fraction; energy
/// over ρ relative to 1 + |u/ρ|). Some((y_eq, Y_e,eq)), None when it does not converge within [`WEQ_ITER`] steps.
pub fn weak_equilibrium(prm: &[f64], table: &crate::hydro::eos::tabulated::Table, rho: f64, y: f64, ye: f64, nj: &[[f64; 2]; NS]) -> Option<(f64, f64)> {
    use crate::hydro::eos::tabulated::{H_Y0, H_YL, H_Z0, H_ZL};
    let d = &table.data;
    let (ylo, yhi, zlo, zhi) = (d[H_Y0], d[H_YL], d[H_Z0], d[H_ZL]);
    let yl = ye + (nj[0][0] - nj[1][0]) / rho;
    let u = rho * table.eps_at(rho, y, ye) + (nj[0][1] + nj[1][1] + nj[2][1]);
    let res = |y: f64, z: f64| -> [f64; 2] {
        let comp = table.composition_at(rho, y, z);
        let eq = equilibrium(prm, y, &comp);
        [z + (eq[0][1] - eq[1][1]) / rho - yl, (rho * table.eps_at(rho, y, z) + (eq[0][0] + eq[1][0] + eq[2][0]) - u) / rho]
    };
    let etol = 1e-9 * (1.0 + (u / rho).abs());
    let (mut x, mut z) = (y.max(ylo).min(yhi), ye.max(zlo).min(zhi));
    for _ in 0..WEQ_ITER {
        let f = res(x, z);
        let hy = if x + 1e-6 <= yhi { 1e-6 } else { -1e-6 };
        let hz = if z + 1e-7 <= zhi { 1e-7 } else { -1e-7 };
        let fy = res(x + hy, z);
        let fz = res(x, z + hz);
        let (a, b, c, e) = ((fy[0] - f[0]) / hy, (fz[0] - f[0]) / hz, (fy[1] - f[1]) / hy, (fz[1] - f[1]) / hz);
        let det = a * e - b * c;
        if !(det != 0.0) || !(det.abs() <= f64::MAX) {
            return None;
        }
        let mut sy = -(e * f[0] - b * f[1]) / det;
        let mut sz = -(a * f[1] - c * f[0]) / det;
        let k = (sy.abs() / 0.5).max(sz.abs() / 0.05);
        if k > 1.0 {
            sy /= k;
            sz /= k;
        }
        let xn = (x + sy).max(ylo).min(yhi);
        let zn = (z + sz).max(zlo).min(zhi);
        let small = (xn - x).abs() < WEQ_TOL_Y && (zn - z).abs() < WEQ_TOL_YE;
        x = xn;
        z = zn;
        if small {
            let f = res(x, z);
            return if f[0].abs() <= 1e-9 && f[1].abs() <= etol { Some((x, z)) } else { None };
        }
    }
    None
}

/// The coefficients of a cell of matter (`m1_coefficients`; R22 sec. 3.2.2–3.2.3): ρ (code units), y = ln T, Y_e,
/// the table's composition, the radiation's n (code rest-mass density) and J of every species at the start of the
/// step (for the opacity correction and the weak equilibrium), the step `dt` and the table (None: no second
/// blackbody). The equilibrium functions B, 𝓑 per species (R22 sec. 3.2.2): (i) at the matter's T and Y_e where the
/// equilibration time τ = [κ_a(κ_a + κ_s)]^{−½} (energy opacities before the correction; ν_x: κ_a = η/B) is at least
/// Δt; (ii) at [`weak_equilibrium`]'s T_eq, Y_e,eq where τ ≤ Δt/2; (iii) between them linearly in τ. (ii) needs the
/// solve, done once per cell and only where some species needs it; where it does not converge, (i).
#[allow(clippy::too_many_arguments)]
pub fn coefficients(prm: &[f64], rho: f64, y: f64, ye: f64, comp: &[f64; crate::hydro::eos::tabulated::NC], nj: &[[f64; 2]; NS], dt: f64, table: Option<&crate::hydro::eos::tabulated::Table>) -> Coef {
    let p: &[f64; NP] = prm[..NP].try_into().unwrap();
    // the rates with the neutrinos in equilibrium (large optical depths: η_ν = η_ν^eq exactly)
    let r = cell_rates(p, rho, y, ye, comp, &[100.0; 6], false);
    let eq1 = equilibrium(prm, y, comp);
    let on = prm[crate::hydro::neutrinos::P_ON_BETA];
    // the weight of the second blackbody per species: 0 where τ ≥ Δt, 1 where τ ≤ Δt/2, linear between
    let mut wt = [0.0; NS];
    let mut any = false;
    if prm[Q_WEQ] != 0.0 && table.is_some() {
        for s in 0..NS {
            let ka = if s == NUX {
                if eq1[s][0] > 0.0 { 4.0 * r.q_free[NUX] * prm[P_Q_CODE] / eq1[s][0] } else { 0.0 }
            } else {
                on * r.kappa_a[3 + s]
            };
            let k2 = ka * (ka + r.kappa_s[3 + s]);
            if k2 > 0.0 {
                let tau = 1.0 / k2.sqrt();
                wt[s] = if tau <= 0.5 * dt {
                    1.0
                } else if tau < dt {
                    (dt - tau) / (0.5 * dt)
                } else {
                    0.0
                };
                any |= wt[s] > 0.0;
            }
        }
    }
    let mut eq = eq1;
    if any {
        match weak_equilibrium(prm, table.unwrap(), rho, y, ye, nj) {
            Some((y2, ye2)) => {
                let comp2 = table.unwrap().composition_at(rho, y2, ye2);
                let eq2 = equilibrium(prm, y2, &comp2);
                for s in 0..NS {
                    if wt[s] > 0.0 {
                        for k in 0..2 {
                            eq[s][k] = eq1[s][k] + wt[s] * (eq2[s][k] - eq1[s][k]);
                        }
                    }
                }
            }
            None => {}
        }
    }
    let mut co = [0.0; NCOEF];
    for s in 0..NS {
        let (b, nb) = (eq[s][0], eq[s][1]);
        // without the β-processes no charged-current absorption (nor, by Kirchhoff's law, emission) of ν_e, ν̄_e
        let (mut ka, mut ks, mut ka0) = (on * r.kappa_a[3 + s], r.kappa_s[3 + s], on * r.kappa_a[s]);
        if prm[Q_CORR] != 0.0 {
            let (n, j) = (nj[s][0], nj[s][1]);
            if n > 0.0 && j > 0.0 && b > 0.0 && nb > 0.0 {
                let x = (j / n) / (b / nb);
                let cmax = prm[Q_CORR_MAX];
                let c = (x * x).min(cmax).max(1.0 / cmax);
                ka *= c;
                ks *= c;
                ka0 *= c;
            }
        }
        let k = s * NK;
        if s == NUX {
            let eta = 4.0 * r.q_free[NUX] * prm[P_Q_CODE];
            let eta0 = 4.0 * r.r_free[NUX] * prm[P_R_CODE];
            co[k + K_ETA] = eta;
            co[k + K_KA] = if b > 0.0 { eta / b } else { 0.0 };
            co[k + K_KS] = ks;
            co[k + K_ETA0] = eta0;
            co[k + K_KA0] = if nb > 0.0 { eta0 / nb } else { 0.0 };
        } else {
            co[k + K_ETA] = ka * b;
            co[k + K_KA] = ka;
            co[k + K_KS] = ks;
            co[k + K_ETA0] = ka0 * nb;
            co[k + K_KA0] = ka0;
        }
    }
    co
}

/// The (n, J) of every species of a cell from its state and closure: n = N/(√γ Γ).
pub fn number_and_energy(u: &Rad, mo: &[Moments; NS], sg: f64) -> [[f64; 2]; NS] {
    std::array::from_fn(|s| [u[s * NV] / (sg * mo[s].gam), mo[s].j])
}

/// Trapped radiation in equilibrium with the matter at a cell (initial data, `Initial::Equilibrium`): J = B, n = 𝓑,
/// H = 0, so E = (4/3) B W² − B/3, F_i = (4/3) B W² v_i, N = 𝓑 W, densitized.
pub fn equilibrium_state(eq: &[[f64; 2]; NS], fr: &Frame, sg: f64) -> Rad {
    let mut r = [0.0; NR];
    let w2 = fr.w * fr.w;
    for s in 0..NS {
        let (b, nb) = (eq[s][0], eq[s][1]);
        r[s * NV] = sg * (nb * fr.w);
        r[s * NV + 1] = sg * (4.0 / 3.0 * b * w2 - b / 3.0);
        for i in 0..3 {
            r[s * NV + 2 + i] = sg * (4.0 / 3.0 * b * w2 * fr.vl[i]);
        }
    }
    r
}

/// Values per cell of the GPU's metric layout (`fluid.cu`: γ_ij, γ^ij, √γ, K_ij, α, β^i, ∂_i α, ∂_j β^i, ∂_a γ_c).
pub const GPU_MSZ: usize = 53;
/// Inputs and outputs of [`eval_reference`].
pub const EVAL_IN: usize = GPU_MSZ + 3 + NR + NS + 5 + 3 + 1 + NR;
pub const EVAL_OUT: usize = NS * 14 + 3 * NR + NR + 11 + NCOEF + 2 * NR + 1 + 5 + 2;

/// The checks of the GPU port (`gpu/src/m1.rs`, GF24): every device function of `m1.cu` at one state. `x` holds the
/// metric in the GPU's layout, v^i, the radiation, χ, the composition, ρ, y, Y_e, Δt and an explicit rate (`table`:
/// the weak equilibrium's); returns
/// the closures (14 per species: χ, d_thin, P^ij, J, H_i, H_n, Γ), the fluxes along x, y, z, the metric terms, the
/// stress-energy, the coefficients, [`update_cell`]'s new state, change and flags, the exchange and θ_E, θ_N.
#[doc(hidden)]
pub fn eval_reference(prm: &[f64], table: &crate::hydro::eos::tabulated::Table, x: &[f64]) -> Vec<f64> {
    let a = &x[..GPU_MSZ];
    let arr6 = |o: usize| -> [f64; 6] { std::array::from_fn(|k| a[o + k]) };
    let m = Metric {
        g: arr6(0),
        gi: arr6(6),
        sqrtg: a[12],
        k: arr6(13),
        alpha: a[19],
        beta: [a[20], a[21], a[22]],
        dalpha: [a[23], a[24], a[25]],
        dbeta: std::array::from_fn(|j| std::array::from_fn(|i| a[26 + 3 * j + i])),
        dg: std::array::from_fn(|k| std::array::from_fn(|c| a[35 + 6 * k + c])),
    };
    let mut o = GPU_MSZ;
    let v = [x[o], x[o + 1], x[o + 2]];
    o += 3;
    let rad: Rad = std::array::from_fn(|k| x[o + k]);
    o += NR;
    let chi: [f64; NS] = std::array::from_fn(|k| x[o + k]);
    o += NS;
    let comp: [f64; crate::hydro::eos::tabulated::NC] = std::array::from_fn(|k| x[o + k]);
    o += 5;
    let (rho, y, ye, dt) = (x[o], x[o + 1], x[o + 2], x[o + 3]);
    o += 4;
    let rate: Rad = std::array::from_fn(|k| x[o + k]);
    let eddington = prm[Q_EDD] != 0.0;
    let fr = frame(&m, v);
    let mo: [Moments; NS] = std::array::from_fn(|s| {
        let b = s * NV;
        closure(rad[b + 1] / m.sqrtg, &[rad[b + 2] / m.sqrtg, rad[b + 3] / m.sqrtg, rad[b + 4] / m.sqrtg], &fr, &m, eddington)
    });
    let mut out = Vec::with_capacity(EVAL_OUT);
    for s in 0..NS {
        let q = &mo[s];
        out.extend([q.chi, q.dthin]);
        out.extend(q.p);
        out.push(q.j);
        out.extend(q.h);
        out.extend([q.hn, q.gam]);
    }
    for ax in 0..3 {
        out.extend(cell_flux(&rad, &mo, &fr, &m, ax));
    }
    out.extend(metric_terms(&rad, &mo, &m));
    out.extend(stress(&rad, &chi, &fr, &m));
    let co = coefficients(prm, rho, y, ye, &comp, &number_and_energy(&rad, &mo, m.sqrtg), dt, Some(table));
    out.extend(co);
    let (new, delta, fb) = update_cell(prm, &rad, &rate, dt, &co, &fr, &m);
    out.extend(new);
    out.extend(delta);
    out.push(fb as f64);
    let ex = exchange_of(&delta);
    out.extend(ex);
    out.extend(theta(prm, &ex, 0.5 * rad[1].abs(), 1.0, 0.1));
    out
}

#[cfg(test)]
mod tests;

#[cfg(test)]
mod convergence_tests;
