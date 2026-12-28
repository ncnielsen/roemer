//! Neutrino leakage: the energy and lepton number neutrinos carry out of hot, dense matter, as
//! sources of the fluid's equations, for three species: electron neutrinos ν_e, electron antineutrinos ν̄_e and
//! one heavy-lepton species ν_x standing for each of ν_μ, ν̄_μ, ν_τ, ν̄_τ (the matter loses four times its energy).
//! The M1 transport ([`crate::hydro::m1`]) takes its opacities and emission rates from this layer.
//!
//! **Which scheme, and why.** The frontier reproduction's reference (Wen et al. 2026, arXiv:2605.30548, sec. II) evolves
//! neutrinos with THC_M1 (Radice et al. 2022, arXiv:2111.14858) next to IllinoisGRMHD, its weak rates from THC's
//! WeakRates library, which cites Galeazzi et al. 2013 (Phys. Rev. D 88, 064009, arXiv:1306.4953) and Radice et al.
//! 2016 (MNRAS 460, 3255, arXiv:1601.02426). Both are gray leakage schemes that "follow very closely" Ruffert,
//! Janka & Schäfer 1996 (A&A 311, 532, arXiv:astro-ph/9509006, appendices A and B), with the neutrino chemical
//! potentials of Rosswog & Liebendörfer 2003. IllinoisGRMHD's own leakage, NRPyLeakage in GRHayL (Werneck et al.
//! 2023, Phys. Rev. D 107, 044037, arXiv:2208.14487, sec. II.B and III.B), implements the same Ruffert et al.
//! rates, nucleon–nucleon bremsstrahlung after Burrows, Reddy & Thompson 2006 (as O'Connor & Ott's ZelmaniLeak),
//! and the optical depths of Neilsen et al. 2014 (Phys. Rev. D 89, 104029, arXiv:1403.3680, sec. II.D): the code
//! family of the reproduction. We implement that scheme, equation for equation (below, with Ruffert et al.'s numbers).
//!
//! **Rates** (cgs, T in MeV; η = μ/T; F_k the Fermi integrals, Takahashi, Eid & Hillebrandt 1978 approximations
//! as NRPyLeakage). From the table at (ρ, T, Y_e): μ_e (with the rest mass), μ_p, μ_n and μ̂ = μ_n − μ_p, the free
//! nucleons' mass fractions X_n, X_p ([`crate::hydro::eos::tabulated::Table::composition_at`]). Neutrino degeneracies
//! (A3–A5): η_νe = η_νe^eq (1 − e^{−τ_νe,0}), η_ν̄e = −η_νe^eq (1 − e^{−τ_ν̄e,0}), η_νx = 0, with
//! η_νe^eq = η_e − μ̂/T (β-equilibrium; the chemical potentials of the stellarcollapse tables are relative to the
//! same mass, so μ̂ contains Q = m_n − m_p) and the transparent limit η⁰ = 0. Nucleon phase-space factors: Ruffert et
//! al.'s A13 and A14 hold at every Y_e and block both nucleons' final states; `nucleon_blocking = "both"`
//! ([`Leakage::both_nucleons`], module [`nucleons`]) does that, with the degeneracies of the ideal gas. The default,
//! `"one"`, departs from the paper: it blocks one of them, with the table's degeneracies without the rest masses, η_n = μ_n/T and
//! η_p = (μ_p + Q)/T, so η_n − η_p = (μ̂ − Q)/T: Y_np = (2Y_e − 1)/(e^{η_p − η_n} − 1) for Y_e < ½, else 1 − Y_e;
//! Y_pn = e^{η_p − η_n} (2Y_e − 1)/(e^{η_p − η_n} − 1) for Y_e > ½, else Y_e; values below 0 or above the free
//! fractions (not finite included) replaced by 1 − Y_e and Y_e. In dilute matter this gives Y_np = 1 − Y_e and
//! Y_pn = Y_e exactly (with μ̂ in place of μ̂ − Q it did not, until the fix of 17 Dec 2026).
//! - Opacities (A6–A19, spectrally averaged, j = 0 number, j = 1 energy): scattering on nucleons
//!   κ_s,j = σ₀ N_A ρ (T/m_e c²)² [C_s,n Y_nn + C_s,p Y_pp] F_{4+j}(η_ν)/F_{2+j}(η_ν) with C_s,n = (1 + 5α²)/24,
//!   C_s,p = [4(C_V − 1)² + 5α²]/24, Y_nn = (1 − Y_e)/(1 + ⅔ max(η_n, 0)), Y_pp = Y_e/(1 + ⅔ max(η_p, 0)) (A7–A8, the same η_p;
//!   completely dissociated matter); absorption κ_a,j(ν_e n) = (1 + 3α²)/4 σ₀ N_A ρ Y_np (T/m_e c²)²
//!   F_{4+j}(η_νe)/F_{2+j}(η_νe) ⟨1 − f_e⁻⟩ with ⟨1 − f_e⁻⟩ = 1/(1 + exp(η_e − F₅(η_νe)/F₄(η_νe))) (A11, A15),
//!   κ_a,j(ν̄_e p) the same with Y_pn, η_ν̄e and ⟨1 − f_e⁺⟩ = 1/(1 + exp(−η_e − F₅(η_ν̄e)/F₄(η_ν̄e))) (A12, A16);
//!   κ_t(ν_e) = κ_s + κ_a(ν_e n), κ_t(ν̄_e) = κ_s + κ_a(ν̄_e p), κ_t(ν_x) = κ_s (A17–A19).
//! - β-processes (B1–B4, B14–B15): R_β(ν_e) = (1 + 3α²)/8 · σ₀c/(m_ec²)² · N_A ρ Y_pn ε̃_e⁻
//!   /(1 + exp(η_νe − F₅(η_e)/F₄(η_e))), ε̃_e∓ = 8π/(hc)³ T⁵ F₄(±η_e); R_β(ν̄_e) with Y_np, ε̃_e⁺ and
//!   F₅(−η_e)/F₄(−η_e) − η_ν̄e; Q_β = R_β T F₅(±η_e)/F₄(±η_e).
//! - e⁺e⁻ pair annihilation (B5, B8–B10, B16): R_ee(ν_e) = R_ee(ν̄_e) = (C₁ + C₂)_e/36 · σ₀c/(m_ec²)² ε_e⁻ ε_e⁺
//!   b(η_νe) b(η_ν̄e), ε_e∓ = 8π/(hc)³ T⁴ F₃(±η_e), b(η) = 1/(1 + exp(η − x)),
//!   x = ½F₄(η_e)/F₃(η_e) + ½F₄(−η_e)/F₃(−η_e); per heavy species (C₁ + C₂)_x/36 and b(0)² (Ruffert et al.'s
//!   B10, /9, is the sum of the four); Q_ee = R_ee T x. (C₁ + C₂)_e = (C_V − C_A)² + (C_V + C_A)²,
//!   (C₁ + C₂)_x = (C_V − C_A)² + (C_V + C_A − 2)².
//! - Transverse plasmon decay (B11–B13, B17): R_γ(ν_e) = R_γ(ν̄_e) = π³/(3α_fs) C_V² σ₀c/(m_ec²)² T⁸/(hc)⁶
//!   γ⁶ e^{−γ}(1 + γ) b_γ(η_νe) b_γ(η_ν̄e), γ = γ₀ [(π² + 3η_e²)/3]^½, b_γ(η) = 1/(1 + exp(η − 1 − ½γ²/(1 + γ)));
//!   per heavy species (C_V − 1)² in place of C_V² and b_γ(0)²; Q_γ = R_γ ½T(2 + γ²/(1 + γ)).
//! - Nucleon–nucleon bremsstrahlung (NRPyLeakage, Burrows et al. 2006), per species: R_br = C₁ ζ T^4.5 ρ²
//!   (X_n² + X_p² + 28/3 X_n X_p), Q_br = C₂/C₁ T R_br (C₁ = 2.9988 × 10⁷, C₂ = 6.5428 × 10⁷, ζ = ½; ρ in g/cm³).
//! - Constants (NRPyLeakage, Ruffert et al.): σ₀ = 1.76 × 10⁻⁴⁴ cm², α = 1.25, C_A = ½, sin²θ_W = 0.23
//!   (C_V = ½ + 2 sin²θ_W), γ₀ = 5.565 × 10⁻², α_fs = 1/137.036, m_ec² = 0.51099895 MeV, hc = 1.23984198 × 10⁻¹⁰
//!   MeV cm, N_A = 6.02214076 × 10²³.
//!
//! **Effective rates** (B18–B23; NRPyLeakage eqs. 9–12): the free rates are damped by the diffusion time
//! t_diff = D τ²/(c κ) (D = 6; run-file key `diffusion_factor`) against the emission time
//! t_loss = n_ν/R (number, n_ν = 4π/(hc)³ T³ F₂(η_ν)) or ε_ν/Q (energy, ε_ν = 4π/(hc)³ T⁴ F₃(η_ν)):
//! R_eff = R/(1 + t_diff/t_loss), number with τ_0, κ_0, energy with τ_1, κ_1.
//! This is not Ruffert et al.'s diffusion time. Their A21 is t_diff = 3 (Δs/c) τ, with Δs the length of the path along which τ is
//! taken; the 3 is "of order unity" and "must be adjusted" against transport calculations. Ours has τ/κ, with the cell's own κ, in place
//! of Δs: the same only where κ is uniform along the path, much shorter where κ falls outwards (the layer that shines). The length
//! τ/κ with the factor 3 is Rosswog & Liebendörfer's (2003, astro-ph/0302301); O'Connor & Ott (2010, arXiv:0912.2393) doubled that time
//! "to obtain more reasonable neutrino luminosity predictions", which gives 6, and Siegel & Metzger (2018, arXiv:1711.00868) and
//! NRPyLeakage took D = 6 and τ²/κ from there.
//!
//! **Optical depths** (Neilsen et al. 2014; NRPyLeakage sec. III.B, its eq. 21): per cell, species and moment,
//! τ = min over the six face neighbours of (τ_neighbour + Δs κ_face), Δs = h [½(γ_aa + γ_aa,neighbour)]^½ the proper
//! length to the neighbour, κ_face = ½(κ + κ_neighbour) (as NRPyLeakage's `PathOfLeastResistance`). Jacobi sweeps:
//! every cell's new τ from the old values. The outer boundary is transparent (τ = 0 in level 0's ghost cells); a
//! refined box's ghost cells take the parent's τ by the fluid's limited linear prolongation, and the parent cells
//! under a box's active cells the mean of their children, so paths leave a box through its parent. At the start the
//! sweeps are repeated over all levels (coarsest first, then the restrictions; NRPyLeakage's "V cycle") until the
//! relative change E = [Σ ((τ_new − τ_old)/τ_new)²]^½ is below `initial_tolerance` (10⁻⁸) or `initial_sweeps`
//! (2048) is reached; during the evolution each box does `sweeps` (1) per step, as Neilsen et al. ("no explicit
//! iteration"). Only face neighbours: the path of least resistance on a cubic lattice is a city-block path, so off
//! the axes τ is overestimated by up to √3 at every spacing. In a sphere whose κ falls outwards the limit for zero spacing is the least
//! depth along the axes, as Ruffert et al. take their directions (`star_tests`).
//!
//! **Coupling** (operator split, as THC: Radice et al. 2016, appendix B). Fluid-frame rates per volume and time:
//! Q = −(Q_eff(ν_e) + Q_eff(ν̄_e) + 4 Q_eff(ν_x)) (energy) and R = m_u (R_eff(ν̄_e) − R_eff(ν_e)) (lepton number as
//! rest mass, ρ = m_u n_b); the fluid loses ∇_μT^μν = Q u^ν (Galeazzi et al. eq. 4; NRPyLeakage eq. 7), so in the
//! densitized Valencia variables ∂_t(√γ τ) = α√γ W Q, ∂_t(√γ S_j) = α√γ W v_j Q, ∂_t(√γ D Y_e) = α√γ R. Each box,
//! at the start of each of its steps (Berger–Oliger: a refined box twice per parent step), sweeps its optical depths
//! and applies the sources over its Δt to its active cells above the atmosphere: momentum explicitly, τ and D Y_e
//! semi-implicitly where they decrease (u ← u/(1 − f Δt/u), Radice et al. eq. 31, positive), explicitly where they
//! grow. The face fluxes and their refluxing are unaffected (sources are not fluxes); the restriction hands the
//! children's sourced values to the parent. The leaked neutrinos are not part of the stress-energy (they stream
//! freely, Galeazzi et al. sec. II.B), so the spacetime sees what the fluid keeps: its stress-energy is computed
//! from the sourced state at every Runge–Kutta stage.
//!
//! **Luminosities** ([`FluidTree::luminosities`](crate::hydro::fluid_tree::FluidTree)): the energy and the number the
//! matter emits per coordinate time, L = ∫ α√γ W Q_eff d³x and N = ∫ α√γ R_eff d³x over the composite grid
//! (the energy measured by the Eulerian observers, so that ∫ L dt is what τ loses); ν_x for the four heavy species
//! together; the mean energy L/N.
//!
//! **The same arithmetic on the GPU.** Every exponential is [`crate::hydro::eos::exp`] (the GPU's `eos_exp`), the constants
//! are passed to the kernels from [`Leakage::params`], and the GPU's `gpu/src/leakage.cu` repeats the operations of
//! this file in the same order (no contraction), so the values are computationally equivalent (identical to the last
//! bit).

#![allow(clippy::needless_range_loop, clippy::neg_cmp_op_on_partial_ord)] // index loops over species and moments; !(a > b) keeps NaN on the safe side

use crate::hydro::eos::tabulated::{C_MU_E, C_MU_N, C_MU_P, C_XN, C_XP, NC};
use crate::hydro::eos::{exp, Eos, C_CGS, DENSITY_UNIT_CGS, LENGTH_UNIT_CGS};
use crate::hydro::fluid_cells::CellFluid;
use rayon::prelude::*;

/// Species: electron neutrinos, electron antineutrinos, one heavy-lepton species.
pub const NUE: usize = 0;
pub const ANUE: usize = 1;
pub const NUX: usize = 2;
/// Optical depths (and opacities) per cell: [ν_e, ν̄_e, ν_x] for the number (j = 0), then for the energy (j = 1).
pub const NTAU: usize = 6;

/// σ₀ (cm²), α (axial coupling), C_A, sin²θ_W, γ₀, α_fs, m_e c² (MeV), hc (MeV cm), N_A (1/g), the atomic mass
/// unit m_u (g), 1 MeV in erg, the bremsstrahlung constants C₁, C₂, ζ (NRPyLeakage, Ruffert et al. 1996).
pub const SIGMA_0: f64 = 1.76e-44;
pub const ALPHA: f64 = 1.25;
pub const C_A: f64 = 0.5;
pub const SIN2_THETA_W: f64 = 0.23;
pub const GAMMA_0: f64 = 5.565e-2;
/// Q = (m_n − m_p) c² in MeV (Ruffert et al. 1996): the stellarcollapse tables' μ_p and μ̂ contain it.
pub const Q_NP: f64 = 1.2935;
pub const ALPHA_FS: f64 = 1.0 / 137.036;
pub const M_E_C2: f64 = 0.51099895;
pub const HC_MEV_CM: f64 = 1.23984198e-10;
pub const N_A: f64 = 6.02214076e23;
pub const M_U_CGS: f64 = 1.66053906660e-24;
pub const MEV_ERG: f64 = 1.602176634e-6;
pub const BREMS_C1: f64 = 2.9988e7;
pub const BREMS_C2: f64 = 6.5428e7;
pub const BREMS_ZETA: f64 = 0.5;
/// The unit of time, G M_sun/c³, in s.
pub const TIME_UNIT_CGS: f64 = LENGTH_UNIT_CGS / C_CGS;

/// The leakage's settings (`[neutrinos]` with `scheme = "leakage"` in a run file).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Leakage {
    /// Optical-depth sweeps per box step (Neilsen et al.: 1).
    pub sweeps: usize,
    /// D in t_diff = D τ²/(c κ) (not Ruffert et al.'s A21: the module's text on the effective rates).
    pub diffusion: f64,
    /// The processes (β-processes, pair annihilation, plasmon decay, bremsstrahlung).
    pub beta: bool,
    pub pair: bool,
    pub plasmon: bool,
    pub bremsstrahlung: bool,
    /// Both nucleons' final states slow the β-processes ([`nucleons`]); false: one of them (module documentation).
    pub both_nucleons: bool,
    /// The sweeps at the start: until the relative change is below `initial_tolerance`, at most `initial_sweeps`.
    pub initial_tolerance: f64,
    pub initial_sweeps: usize,
}

impl Default for Leakage {
    fn default() -> Self {
        Self { sweeps: 1, diffusion: 6.0, beta: true, pair: true, plasmon: true, bremsstrahlung: true, both_nucleons: false, initial_tolerance: 1e-8, initial_sweeps: 2048 }
    }
}

/// Indices into [`Leakage::params`] (shared with `gpu/src/leakage.cu`'s LK_ values).
pub const P_ON_BETA: usize = 0;
pub const P_ON_PAIR: usize = 1;
pub const P_ON_PLASMON: usize = 2;
pub const P_ON_BREMS: usize = 3;
/// D/c (s/cm).
pub const P_DIFF_C: usize = 4;
/// ρ: code units to g/cm³; κ: cm⁻¹ to code units (L_unit in cm).
pub const P_RHO_CGS: usize = 5;
pub const P_KAPPA_CODE: usize = 6;
/// m_u T_unit/ρ_unit (a number rate in 1/(cm³ s) to the rest-mass rate in code units) and MeV T_unit/(ρ_unit c²)
/// (an energy rate in MeV/(cm³ s) to code units).
pub const P_R_CODE: usize = 7;
pub const P_Q_CODE: usize = 8;
/// σ₀ N_A/(m_ec²)² (opacities: times ρ T²), C_s,n, C_s,p, (1 + 3α²)/4.
pub const P_K0: usize = 9;
pub const P_CSN: usize = 10;
pub const P_CSP: usize = 11;
pub const P_CA4: usize = 12;
/// (1 + 3α²)/8 σ₀c/(m_ec²)² N_A (β-processes: times ρ), 8π/(hc)³, 4π/(hc)³.
pub const P_CB: usize = 13;
pub const P_PRE8: usize = 14;
pub const P_PRE4: usize = 15;
/// (C₁ + C₂)/36 σ₀c/(m_ec²)² for ν_e ν̄_e and per heavy species.
pub const P_PAIR_E: usize = 16;
pub const P_PAIR_X: usize = 17;
/// π³/(3α_fs) σ₀c/(m_ec²)²/(hc)⁶, C_V², (C_V − 1)², γ₀, π².
pub const P_PL0: usize = 18;
pub const P_CV2: usize = 19;
pub const P_CVM12: usize = 20;
pub const P_G0: usize = 21;
pub const P_PI2: usize = 22;
/// C₁ ζ and C₂/C₁ (bremsstrahlung).
pub const P_BR1: usize = 23;
pub const P_BR21: usize = 24;
/// Both nucleons' final states block (1) or one's (0), and [`nucleons::per_state`].
pub const P_BOTH: usize = 25;
pub const P_PER_STATE: usize = 26;
/// Length of [`Leakage::params`].
pub const NP: usize = 27;

impl Leakage {
    /// The constants of the rates, computed once (the GPU's kernels take this array, so both use the same bits).
    pub fn params(&self) -> [f64; NP] {
        let on = |b: bool| if b { 1.0 } else { 0.0 };
        let pi = std::f64::consts::PI;
        let c_v = C_A + 2.0 * SIN2_THETA_W;
        let a2 = ALPHA * ALPHA;
        let me2 = M_E_C2 * M_E_C2;
        let beta = C_CGS * SIGMA_0 / me2;
        let hc3 = HC_MEV_CM * HC_MEV_CM * HC_MEV_CM;
        let c12_e = (c_v - C_A) * (c_v - C_A) + (c_v + C_A) * (c_v + C_A);
        let c12_x = (c_v - C_A) * (c_v - C_A) + (c_v + C_A - 2.0) * (c_v + C_A - 2.0);
        let mut p = [0.0; NP];
        p[P_ON_BETA] = on(self.beta);
        p[P_ON_PAIR] = on(self.pair);
        p[P_ON_PLASMON] = on(self.plasmon);
        p[P_ON_BREMS] = on(self.bremsstrahlung);
        p[P_DIFF_C] = self.diffusion / C_CGS;
        p[P_RHO_CGS] = DENSITY_UNIT_CGS;
        p[P_KAPPA_CODE] = LENGTH_UNIT_CGS;
        p[P_R_CODE] = M_U_CGS * TIME_UNIT_CGS / DENSITY_UNIT_CGS;
        p[P_Q_CODE] = MEV_ERG * TIME_UNIT_CGS / (DENSITY_UNIT_CGS * C_CGS * C_CGS);
        p[P_K0] = SIGMA_0 * N_A / me2;
        p[P_CSN] = (1.0 + 5.0 * a2) / 24.0;
        p[P_CSP] = (4.0 * (c_v - 1.0) * (c_v - 1.0) + 5.0 * a2) / 24.0;
        p[P_CA4] = (1.0 + 3.0 * a2) / 4.0;
        p[P_CB] = (1.0 + 3.0 * a2) / 8.0 * beta * N_A;
        p[P_PRE8] = 8.0 * pi / hc3;
        p[P_PRE4] = 4.0 * pi / hc3;
        p[P_PAIR_E] = c12_e / 36.0 * beta;
        p[P_PAIR_X] = c12_x / 36.0 * beta;
        p[P_PL0] = pi * pi * pi / (3.0 * ALPHA_FS) * beta / (hc3 * hc3);
        p[P_CV2] = c_v * c_v;
        p[P_CVM12] = (c_v - 1.0) * (c_v - 1.0);
        p[P_G0] = GAMMA_0;
        p[P_PI2] = pi * pi;
        p[P_BR1] = BREMS_C1 * BREMS_ZETA;
        p[P_BR21] = BREMS_C2 / BREMS_C1;
        p[P_BOTH] = on(self.both_nucleons);
        p[P_PER_STATE] = nucleons::per_state();
        p
    }
}

/// The Fermi integral F_k(z) = ∫₀^∞ x^k/(e^{x−z} + 1) dx for k = 2 … 5, by the approximations of Takahashi, Eid &
/// Hillebrandt 1978 (A&A 67, 185) as NRPyLeakage writes them (`lk_fermi` on the GPU).
pub fn fermi(k: usize, z: f64) -> f64 {
    if z > 1e-3 {
        let z2 = z * z;
        match k {
            2 => (z2 * z / 3.0 + 3.2899 * z) / (1.0 - exp(-1.8246 * z)),
            3 => (z2 * z2 / 4.0 + 4.9348 * z2 + 11.3644) / (1.0 + exp(-1.9039 * z)),
            4 => (z2 * z2 * z / 5.0 + 6.5797 * z2 * z + 45.4576 * z) / (1.0 - exp(-1.9484 * z)),
            _ => (z2 * z2 * z2 / 6.0 + 8.2247 * z2 * z2 + 113.6439 * z2 + 236.5323) / (1.0 + exp(-1.9727 * z)),
        }
    } else {
        let (f, a, b) = small(k);
        f * exp(z) / (a * exp(b * z) + 1.0)
    }
}

/// k!, a_k, b_k of the small-argument form F_k(z) = k! e^z/(a_k e^{b_k z} + 1).
fn small(k: usize) -> (f64, f64, f64) {
    match k {
        2 => (2.0, 0.1092, 0.8908),
        3 => (6.0, 0.0559, 0.9069),
        4 => (24.0, 0.0287, 0.9257),
        _ => (120.0, 0.0147, 0.9431),
    }
}

/// F_m(z)/F_n(z) (`lk_fermi_ratio`): for z ≤ 10⁻³ with e^z cancelled, (m!/n!)(a_n e^{b_n z} + 1)/(a_m e^{b_m z} + 1),
/// which stays finite where both integrals underflow (very degenerate electrons seen from the positrons' side).
pub fn fermi_ratio(m: usize, n: usize, z: f64) -> f64 {
    if z > 1e-3 {
        fermi(m, z) / fermi(n, z)
    } else {
        let (fm, am, bm) = small(m);
        let (fn_, an, bn) = small(n);
        fm / fn_ * (an * exp(bn * z) + 1.0) / (am * exp(bm * z) + 1.0)
    }
}

/// What the leakage gives at one cell: the opacities κ (code units of 1/length; [`NTAU`] as the optical depths),
/// the free and the effective number (1/(cm³ s)) and energy (MeV/(cm³ s)) emission rates per species (ν_x: one
/// heavy species), and the fluid's sources in code units: R (rest mass of the lepton number per volume and time)
/// and Q (energy per volume and time, negative: cooling).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct CellRates {
    pub kappa: [f64; NTAU],
    /// The absorption and the scattering parts of `kappa` (the M1 transport, [`crate::hydro::m1`], needs them apart):
    /// κ_a,j = κ_a F_{4+j}/F_{2+j} and κ_s,j = κ_s F_{4+j}/F_{2+j} in code units (ν_x: no absorption).
    pub kappa_a: [f64; NTAU],
    pub kappa_s: [f64; NTAU],
    pub r_free: [f64; 3],
    pub q_free: [f64; 3],
    pub r_eff: [f64; 3],
    pub q_eff: [f64; 3],
    pub r_src: f64,
    pub q_src: f64,
}

/// NRPyLeakage's effective rate: free/(1 + t_diff/t_loss) with t_diff = D τ²/(c κ), t_loss = n/free (`lk_eff`).
#[inline]
fn effective(free: f64, tau: f64, kappa: f64, n: f64, diff_c: f64) -> f64 {
    if free == 0.0 {
        return 0.0;
    }
    if tau == 0.0 {
        return free;
    }
    if kappa == 0.0 {
        return 0.0;
    }
    free / (tau * tau * diff_c * free / (kappa * n.max(1e-15)) + 1.0)
}

/// 1/(1 + e^x) (`lk_block`).
#[inline]
fn block(x: f64) -> f64 {
    1.0 / (1.0 + exp(x))
}

/// The leakage at one cell (`lk_rates` on the GPU): ρ in code units, y = ln(T/MeV), Y_e, the table's composition
/// `comp` ([`crate::hydro::eos::tabulated::Table::composition_at`]) and the optical depths `tau`; the opacities only when
/// `opacities_only` (the sweeps need nothing else).
pub fn cell_rates(p: &[f64; NP], rho: f64, y: f64, ye: f64, comp: &[f64; NC], tau: &[f64; NTAU], opacities_only: bool) -> CellRates {
    let t = exp(y);
    let rho_cgs = rho * p[P_RHO_CGS];
    let eta_e = comp[C_MU_E] / t;
    let eta_hat = (comp[C_MU_N] - comp[C_MU_P]) / t;
    // the nucleons' own degeneracies, without the rest masses: the table's μ_p is relative to the neutron's mass
    // (it contains −Q), so η_p = (μ_p + Q)/T and η_n − η_p = (μ̂ − Q)/T (Ruffert et al.'s A5 keeps Q apart)
    let eta_n = comp[C_MU_N] / t;
    let eta_p = (comp[C_MU_P] + Q_NP) / t;
    // the neutrinos' degeneracies (Ruffert et al. A3–A5, η⁰ = 0)
    let eta_eq = eta_e - eta_hat;
    let eta_nue = (1.0 - exp(-tau[0])) * eta_eq;
    let eta_anue = (1.0 - exp(-tau[1])) * -eta_eq;
    let etas = [eta_nue, eta_anue, 0.0];
    // the nucleons' phase-space factors: A13 below Y_e = ½ and A14 above it, the other one left at the free fraction
    // (a departure from the paper, which has both at every Y_e: below, `both_nucleons`)
    // (A13–A14 take e^{η_p − η_n}, the kinetic difference: with μ̂ itself, which contains Q, Y_np falls short of
    // 1 − Y_e in dilute matter, to 0.15 of it at T = 2 MeV, Y_e = 0.48)
    let em = exp(eta_p - eta_n);
    let mut y_np = if ye < 0.5 { (2.0 * ye - 1.0) / (em - 1.0) } else { 1.0 - ye };
    let mut y_pn = if ye > 0.5 { em * (2.0 * ye - 1.0) / (em - 1.0) } else { ye };
    // at most the free fractions: with the table's degeneracies, which hold the nucleons' interaction, the formulas can give
    // more, or less than 0 (also catches the 0/0 at η_n = η_p)
    if !(y_np >= 0.0) || y_np > 1.0 - ye {
        y_np = 1.0 - ye;
    }
    if !(y_pn >= 0.0) || y_pn > ye {
        y_pn = ye;
    }
    // A13 and A14 as in the paper, with the ideal gas's degeneracies
    if p[P_BOTH] != 0.0 {
        [y_np, y_pn] = nucleons::factors(p[P_PER_STATE], rho_cgs, t, ye);
    }
    // opacities (A6–A19), cm⁻¹
    let kk = p[P_K0] * rho_cgs * t * t;
    let ynn = (1.0 - ye) / (1.0 + 2.0 / 3.0 * eta_n.max(0.0));
    let ypp = ye / (1.0 + 2.0 / 3.0 * eta_p.max(0.0));
    let ks = kk * (p[P_CSN] * ynn + p[P_CSP] * ypp);
    let ka_e = kk * p[P_CA4] * y_np * block(eta_e - fermi_ratio(5, 4, eta_nue));
    let ka_a = kk * p[P_CA4] * y_pn * block(-eta_e - fermi_ratio(5, 4, eta_anue));
    let kab = [ks + ka_e, ks + ka_a, ks];
    let kabs = [ka_e, ka_a, 0.0];
    let mut out = CellRates::default();
    let mut kcgs = [0.0; NTAU];
    for s in 0..3 {
        let (r42, r53) = (fermi_ratio(4, 2, etas[s]), fermi_ratio(5, 3, etas[s]));
        kcgs[s] = kab[s] * r42;
        kcgs[3 + s] = kab[s] * r53;
        out.kappa_a[s] = kabs[s] * r42 * p[P_KAPPA_CODE];
        out.kappa_a[3 + s] = kabs[s] * r53 * p[P_KAPPA_CODE];
        out.kappa_s[s] = ks * r42 * p[P_KAPPA_CODE];
        out.kappa_s[3 + s] = ks * r53 * p[P_KAPPA_CODE];
    }
    for j in 0..NTAU {
        out.kappa[j] = kcgs[j] * p[P_KAPPA_CODE];
    }
    if opacities_only {
        return out;
    }
    let t2 = t * t;
    let t4 = t2 * t2;
    let t5 = t4 * t;
    let t8 = t4 * t4;
    // β-processes (B1–B4, B6, B14, B15)
    let em_tilde = p[P_PRE8] * t5 * fermi(4, eta_e);
    let ep_tilde = p[P_PRE8] * t5 * fermi(4, -eta_e);
    let r54e = fermi_ratio(5, 4, eta_e);
    let r54p = fermi_ratio(5, 4, -eta_e);
    let rb_e = p[P_CB] * rho_cgs * y_pn * em_tilde * block(eta_nue - r54e);
    let rb_a = p[P_CB] * rho_cgs * y_np * ep_tilde * block(eta_anue - r54p);
    let qb_e = rb_e * t * r54e;
    let qb_a = rb_a * t * r54p;
    // pair annihilation (B5, B8–B10, B16)
    let e_m = p[P_PRE8] * t4 * fermi(3, eta_e);
    let e_p = p[P_PRE8] * t4 * fermi(3, -eta_e);
    let x = 0.5 * fermi_ratio(4, 3, eta_e) + 0.5 * fermi_ratio(4, 3, -eta_e);
    let ee = e_m * e_p;
    let ree_e = p[P_PAIR_E] * ee * block(eta_nue - x) * block(eta_anue - x);
    let ree_x = p[P_PAIR_X] * ee * block(-x) * block(-x);
    let qee_e = ree_e * t * x;
    let qee_x = ree_x * t * x;
    // plasmon decay (B11–B13, B17)
    let g = p[P_G0] * ((p[P_PI2] + 3.0 * eta_e * eta_e) / 3.0).sqrt();
    let gg = g * g;
    let yg = gg / (1.0 + g);
    let base = p[P_PL0] * t8 * (gg * gg * gg) * exp(-g) * (1.0 + g);
    let shift = 1.0 + 0.5 * yg;
    let rg_e = p[P_CV2] * base * block(eta_nue - shift) * block(eta_anue - shift);
    let rg_x = p[P_CVM12] * base * block(-shift) * block(-shift);
    let fq = 0.5 * t * (2.0 + yg);
    let qg_e = rg_e * fq;
    let qg_x = rg_x * fq;
    // nucleon–nucleon bremsstrahlung (Burrows et al. 2006 as NRPyLeakage), per species
    let xn = comp[C_XN].clamp(0.0, 1.0);
    let xp = comp[C_XP].clamp(0.0, 1.0);
    let rbr = p[P_BR1] * t4 * t.sqrt() * rho_cgs * rho_cgs * (xn * xn + xp * xp + 28.0 / 3.0 * xn * xp);
    let qbr = p[P_BR21] * t * rbr;
    let (ob, op, ol, or) = (p[P_ON_BETA], p[P_ON_PAIR], p[P_ON_PLASMON], p[P_ON_BREMS]);
    out.r_free = [ob * rb_e + op * ree_e + ol * rg_e + or * rbr, ob * rb_a + op * ree_e + ol * rg_e + or * rbr, op * ree_x + ol * rg_x + or * rbr];
    out.q_free = [ob * qb_e + op * qee_e + ol * qg_e + or * qbr, ob * qb_a + op * qee_e + ol * qg_e + or * qbr, op * qee_x + ol * qg_x + or * qbr];
    // effective rates (B18–B23 with t_diff = D τ²/(c κ))
    for s in 0..3 {
        let n = p[P_PRE4] * t2 * t * fermi(2, etas[s]);
        let e = p[P_PRE4] * t4 * fermi(3, etas[s]);
        out.r_eff[s] = effective(out.r_free[s], tau[s], kcgs[s], n, p[P_DIFF_C]);
        out.q_eff[s] = effective(out.q_free[s], tau[3 + s], kcgs[3 + s], e, p[P_DIFF_C]);
    }
    out.r_src = p[P_R_CODE] * (out.r_eff[ANUE] - out.r_eff[NUE]);
    out.q_src = -p[P_Q_CODE] * (out.q_eff[NUE] + out.q_eff[ANUE] + 4.0 * out.q_eff[NUX]);
    out
}

/// The table of a fluid with leakage (a tabulated EOS is required).
fn table_of(f: &CellFluid) -> &'static crate::hydro::eos::tabulated::Table {
    match &f.eos {
        Eos::Tabulated(t) => t.table,
        _ => panic!("neutrino leakage needs a tabulated equation of state"),
    }
}

/// The leakage at cell `p` of a box from its primitives, Y_e, T and optical depths.
pub fn rates_at(f: &CellFluid, lk: &[f64; NP], p: usize, opacities_only: bool) -> CellRates {
    let tab = table_of(f);
    let (rho, ye, y) = (f.q[p][0], f.ye[p], f.temp[p]);
    let comp = tab.composition_at(rho, y, ye);
    cell_rates(lk, rho, y, ye, &comp, &f.tau[p], opacities_only)
}

/// The opacities of every cell of a box (`lk_kappa`).
pub fn opacities(f: &CellFluid, lk: &[f64; NP]) -> Vec<[f64; NTAU]> {
    (0..f.u.len()).into_par_iter().map(|p| rates_at(f, lk, p, true).kappa).collect()
}

/// One Jacobi sweep of the optical depths of a box (`lk_sweep`): every active cell the least of τ_neighbour +
/// Δs κ_face over its six face neighbours; the ghost cells keep theirs.
pub fn sweep(f: &CellFluid, kappa: &[[f64; NTAU]]) -> Vec<[f64; NTAU]> {
    let nc = f.nc;
    let st = [nc * nc, nc, 1];
    let h = f.h;
    (0..f.u.len())
        .into_par_iter()
        .map(|p| {
            let c = [p / (nc * nc), (p / nc) % nc, p % nc];
            if !(0..3).all(|a| f.active(c[a])) {
                return f.tau[p];
            }
            let mut best = [f64::INFINITY; NTAU];
            for a in 0..3 {
                let gc = f.metric[p].g[[0, 3, 5][a]];
                for nb in [p - st[a], p + st[a]] {
                    let ds = h * (0.5 * (gc + f.metric[nb].g[[0, 3, 5][a]])).sqrt();
                    for j in 0..NTAU {
                        let cand = f.tau[nb][j] + ds * (0.5 * (kappa[p][j] + kappa[nb][j]));
                        best[j] = best[j].min(cand);
                    }
                }
            }
            best
        })
        .collect()
}

/// u ← u + Δt f, semi-implicit where the source lowers a positive u (Radice et al. 2016, eq. 31): u/(1 − f Δt/u).
#[inline]
pub fn advance_positive(u: f64, f: f64, dt: f64) -> f64 {
    if f < 0.0 && u > 0.0 { u / (1.0 - f / u * dt) } else { u + dt * f }
}

/// Apply the leakage's sources over `dt` to the active cells of a box above the atmosphere (`lk_source`); with a
/// field the positivity of τ is that of its fluid part ([`crate::hydro::mhd::tau_em`] from the cells' `bc`, which the caller
/// refreshes).
pub fn apply_sources(f: &mut CellFluid, lk: &[f64; NP], dt: f64) {
    let nc = f.nc;
    let changes: Vec<Option<([f64; 5], f64)>> = (0..f.u.len())
        .into_par_iter()
        .map(|p| {
            let c = [p / (nc * nc), (p / nc) % nc, p % nc];
            if !(0..3).all(|a| f.active(c[a])) || !(f.q[p][0] > f.rho_atm_at(p)) {
                return None;
            }
            let r = rates_at(f, lk, p, false);
            if r.r_src == 0.0 && r.q_src == 0.0 {
                return None;
            }
            let m = &f.metric[p];
            let q = &f.q[p];
            let v = [q[1], q[2], q[3]];
            let vl = crate::hydro::fluid3d::lower(&m.g, v);
            let v2: f64 = (0..3).map(|i| v[i] * vl[i]).sum();
            let w = 1.0 / (1.0 - v2).sqrt();
            let a = m.alpha * m.sqrtg;
            let fe = a * w * r.q_src;
            let mut u = f.u[p];
            if f.mhd.is_some() {
                // with a field the semi-implicit limit keeps the fluid's τ positive, not τ with the magnetic energy
                // (review 4.5)
                let em = crate::hydro::mhd::tau_em(m, q, &f.bc[p]);
                u[4] = em + advance_positive(u[4] - em, fe, dt);
            } else {
                u[4] = advance_positive(u[4], fe, dt);
            }
            for j in 0..3 {
                u[1 + j] += dt * (fe * vl[j]);
            }
            Some((u, advance_positive(f.dye[p], a * r.r_src, dt)))
        })
        .collect();
    for (p, ch) in changes.into_iter().enumerate() {
        if let Some((u, dye)) = ch {
            f.u[p] = u;
            f.dye[p] = dye;
        }
    }
}

/// Per cell of a box: the energy and number the matter emits per coordinate time and coordinate volume (code
/// volume), [L_νe, L_ν̄e, L_νx (four species), N_νe, N_ν̄e, N_νx (four)] in erg/s and 1/s per unit code volume:
/// α√γ W Q_eff and α√γ R_eff; zero at and below the atmosphere.
pub fn emission(f: &CellFluid, lk: &[f64; NP]) -> Vec<[f64; 6]> {
    let l3 = LENGTH_UNIT_CGS * LENGTH_UNIT_CGS * LENGTH_UNIT_CGS;
    (0..f.u.len())
        .into_par_iter()
        .map(|p| {
            if !(f.q[p][0] > f.rho_atm_at(p)) {
                return [0.0; 6];
            }
            let r = rates_at(f, lk, p, false);
            let m = &f.metric[p];
            let q = &f.q[p];
            let v = [q[1], q[2], q[3]];
            let vl = crate::hydro::fluid3d::lower(&m.g, v);
            let v2: f64 = (0..3).map(|i| v[i] * vl[i]).sum();
            let w = 1.0 / (1.0 - v2).sqrt();
            let a = m.alpha * m.sqrtg * l3;
            let k = [1.0, 1.0, 4.0];
            std::array::from_fn(|i| if i < 3 { a * w * r.q_eff[i] * k[i] * MEV_ERG } else { a * r.r_eff[i - 3] * k[i - 3] })
        })
        .collect()
}

/// A closed-form composition for synthetic tables ([`crate::hydro::eos::tabulated::Table::set_composition`]; tests of the
/// leakage here and on the GPU): massless electrons of density n_e = Y_e N_A ρ (μ_e from μ³ + π²T²μ =
/// 3π²(ħc)³ n_e), non-degenerate free nucleons (μ_N = T ln(n_N/n_Q), n_Q = 2 (m_N T/2π)^{3/2}/(ħc)³; μ_p with −Q,
/// both relative to the neutron's mass as in the stellarcollapse tables), X_n = 1 − Y_e, X_p = Y_e. ρ in code units,
/// T in MeV.
pub fn model_composition(rho: f64, t: f64, ye: f64) -> [f64; NC] {
    let hbarc: f64 = 1.97326980e-11; // MeV cm
    let pi = std::f64::consts::PI;
    let rho_cgs = rho * DENSITY_UNIT_CGS;
    let ne = ye * N_A * rho_cgs;
    let k = 3.0 * pi * pi * hbarc.powi(3) * ne;
    // the real root of μ³ + p μ − k = 0, p = π²T²
    let p = pi * pi * t * t;
    let d = (k * k / 4.0 + p.powi(3) / 27.0).sqrt();
    let mu_e = (k / 2.0 + d).cbrt() - (d - k / 2.0).cbrt();
    let nq = 2.0 * (939.565 * t / (2.0 * pi)).powf(1.5) / hbarc.powi(3);
    let (nn, np) = ((1.0 - ye) * N_A * rho_cgs, ye * N_A * rho_cgs);
    [mu_e, t * (np / nq).ln() - 1.2935, t * (nn / nq).ln(), 1.0 - ye, ye]
}

/// The Y_e of β-equilibrium (μ_e − μ_n + μ_p = 0) of [`model_composition`] at (ρ, T), by bisection in [10⁻⁴, 0.6].
pub fn model_beta_ye(rho: f64, t: f64) -> f64 {
    let f = |ye: f64| {
        let c = model_composition(rho, t, ye);
        c[C_MU_E] - c[C_MU_N] + c[C_MU_P]
    };
    let (mut lo, mut hi) = (1e-4, 0.6);
    if f(lo) > 0.0 {
        return lo;
    }
    if f(hi) < 0.0 {
        return hi;
    }
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if f(mid) < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

pub mod nucleons;
pub mod piece;

#[cfg(test)]
pub(crate) mod tests;
#[cfg(test)]
mod nucleons_tests;
#[cfg(test)]
mod star_tests;
