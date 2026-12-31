//! Z4c variables, conversion from and to ADM, and upwind stencils
//! (research plan, M5a).
//!
//! Z4c (Bernuzzi & Hilditch 2010) evolves the conformal decomposition of the
//! ADM variables plus the constraint-damping scalar Θ:
//! ```text
//!   χ    = (det γ)^{−1/3}            conformal factor
//!   γ̃_ij = χ γ_ij                    conformal metric, det γ̃ = 1
//!   K̂    = K − 2Θ                    trace of K, shifted by Θ
//!   Ã_ij = χ (K_ij − ⅓ γ_ij K)       trace-free extrinsic curvature
//!   Θ                                 Z4 constraint variable
//!   Γ̃^i  = γ̃^jk Γ̃^i_jk = −∂_j γ̃^ij  conformal connection functions
//! ```
//! (the last equality uses det γ̃ = 1). The gauge variables α, β^i (and the
//! Gamma-driver's B^i) are carried unchanged. The inverse map is
//! γ_ij = γ̃_ij/χ, K = K̂ + 2Θ, K_ij = Ã_ij/χ + ⅓ γ_ij K.
//!
//! Symmetric 3×3 tensors are stored as 6 components in the order
//! xx, xy, xz, yy, yz, zz ([`SYM6`]).
//!
//! The shift advection terms β^k ∂_k u of the Z4c equations are taken with
//! 4th-order *upwind* (lopsided) stencils, shifted one point in the direction
//! the information comes from, which is what keeps moving-shift evolutions
//! stable; see [`advect_upwind4`].

use super::real::Real;
use super::z4c_rates::{self, RateParams};

/// Index pairs of the 6 stored components of a symmetric 3×3 tensor.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const SYM6: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];

/// Position of (i, j) in the 6-component storage.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const fn sym6(i: usize, j: usize) -> usize {
    let (a, b) = if i <= j { (i, j) } else { (j, i) };
    match (a, b) {
        (0, 0) => 0,
        (0, 1) => 1,
        (0, 2) => 2,
        (1, 1) => 3,
        (1, 2) => 4,
        _ => 5,
    }
}

/// Expand 6 components to a full row-major 3×3 matrix.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn full<T: Real>(s: &[T; 6]) -> [T; 9] {
    let mut m = [T::c(0.0); 9];
    for i in 0..3 {
        for j in 0..3 {
            m[i * 3 + j] = s[sym6(i, j)];
        }
    }
    m
}

/// Pack the symmetric part of a row-major 3×3 matrix into 6 components.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn pack(m: &[f64; 9]) -> [f64; 6] {
    let mut s = [0.0; 6];
    for (k, &(i, j)) in SYM6.iter().enumerate() {
        s[k] = 0.5 * (m[i * 3 + j] + m[j * 3 + i]);
    }
    s
}

/// Determinant of a symmetric 3×3 tensor (6 components).
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn det<T: Real>(s: &[T; 6]) -> T {
    let (xx, xy, xz, yy, yz, zz) = (s[0], s[1], s[2], s[3], s[4], s[5]);
    xx * (yy * zz - yz * yz) - xy * (xy * zz - yz * xz) + xz * (xy * yz - yy * xz)
}

/// Inverse of a symmetric 3×3 tensor (6 components), via the adjugate.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn inverse<T: Real>(s: &[T; 6]) -> [T; 6] {
    let (xx, xy, xz, yy, yz, zz) = (s[0], s[1], s[2], s[3], s[4], s[5]);
    let d = det(s);
    [
        (yy * zz - yz * yz) / d,
        (xz * yz - xy * zz) / d,
        (xy * yz - xz * yy) / d,
        (xx * zz - xz * xz) / d,
        (xy * xz - xx * yz) / d,
        (xx * yy - xy * xy) / d,
    ]
}

/// The pointwise Z4c variables (everything except Γ̃^i, which needs
/// derivatives, and the gauge, which is unchanged).
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub struct Z4cPoint {
    pub chi: f64,
    pub gamma_t: [f64; 6],
    pub k_hat: f64,
    pub a_t: [f64; 6],
    pub theta: f64,
}

/// ADM (γ_ij, K_ij) → Z4c, with Θ = 0 (initial data satisfying the Z4
/// constraint Θ = 0).
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn from_adm(gamma: &[f64; 6], k: &[f64; 6]) -> Z4cPoint {
    let chi = det(gamma).powf(-1.0 / 3.0);
    let ginv = inverse(gamma);
    let ktr: f64 = (0..3).map(|i| (0..3).map(|j| ginv[sym6(i, j)] * k[sym6(i, j)]).sum::<f64>()).sum();
    let mut gamma_t = [0.0; 6];
    let mut a_t = [0.0; 6];
    for c in 0..6 {
        gamma_t[c] = chi * gamma[c];
        a_t[c] = chi * (k[c] - gamma[c] * ktr / 3.0);
    }
    Z4cPoint { chi, gamma_t, k_hat: ktr, a_t, theta: 0.0 }
}

/// Z4c → ADM (γ_ij, K_ij).
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn to_adm(z: &Z4cPoint) -> ([f64; 6], [f64; 6]) {
    let ktr = z.k_hat + 2.0 * z.theta;
    let mut gamma = [0.0; 6];
    let mut k = [0.0; 6];
    for c in 0..6 {
        gamma[c] = z.gamma_t[c] / z.chi;
        k[c] = z.a_t[c] / z.chi + gamma[c] * ktr / 3.0;
    }
    (gamma, k)
}

/// Γ̃^i = −∂_j γ̃^ij on an n³ grid of conformal metrics (6 components per
/// point, `gamma_t[p]`), with 4th-order central differences; zero on the two
/// outermost layers where the stencil does not fit.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn conformal_connection(gamma_t: &[[f64; 6]], n: usize, h: f64) -> Vec<[f64; 3]> {
    assert_eq!(gamma_t.len(), n * n * n);
    let inv: Vec<[f64; 6]> = gamma_t.iter().map(inverse).collect();
    let idx = |x: usize, y: usize, z: usize| (x * n + y) * n + z;
    let mut out = vec![[0.0; 3]; n * n * n];
    for ix in 2..n - 2 {
        for iy in 2..n - 2 {
            for iz in 2..n - 2 {
                let mut g = [0.0; 3];
                for i in 0..3 {
                    for j in 0..3 {
                        let c = sym6(i, j);
                        let at = |k: isize| {
                            let (x, y, z) = match j {
                                0 => ((ix as isize + k) as usize, iy, iz),
                                1 => (ix, (iy as isize + k) as usize, iz),
                                _ => (ix, iy, (iz as isize + k) as usize),
                            };
                            inv[idx(x, y, z)][c]
                        };
                        g[i] -= (-at(2) + 8.0 * at(1) - 8.0 * at(-1) + at(-2)) / (12.0 * h);
                    }
                }
                out[idx(ix, iy, iz)] = g;
            }
        }
    }
    out
}

pub use super::z4c_rates::{advect_upwind4, ricci_conformal};

// ---------------------------------------------------------------------------
// Z4c right-hand side (pointwise)
// ---------------------------------------------------------------------------

/// Number of evolved Z4c fields per point.
/// Smallest χ the right-hand side uses ([`z4c_rhs`]): χ = ψ⁻⁴ vanishes at a black-hole
/// puncture. Above it the right-hand side is unchanged; the GPU kernel uses the same value.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const CHI_FLOOR: f64 = 1e-6;

/// χ for the physical metric of the matter (γ_ij = γ̃_ij/χ and its derivatives, [`adm_gauge_at`](super::z4c_grid::Z4cGrid::adm_gauge_at),
/// [`adm_with_derivatives`](super::z4c_grid::Z4cGrid::adm_with_derivatives)) and of what the observers write: at least [`CHI_FLOOR`], as in the right-hand side. Brügmann et al.
/// 2008 (Phys. Rev. D 77, 024027, sec. II.C): "χ is consistently replaced … by max(χ, ε) … wherever divisions by χ
/// occur", against "divisions by zero or discontinuities arising out of unphysically negative values of χ" at a
/// puncture. Without it a corner with χ ≤ 0 next to a collapse's puncture gives the cell an indefinite mean metric
/// (√γ NaN); above the floor nothing changes. A NaN stays NaN (z4c.cu, fluid.cu and fluid_cells.cu alike).
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn floored_chi<T: super::real::Real>(chi: T) -> T {
    let floor = T::c(CHI_FLOOR);
    T::choose(floor.gt(chi), floor, chi)
}

pub const Z4C_FIELDS: usize = 22;
/// Field offsets: χ, γ̃ (6), K̂, Ã (6), Θ, Γ̃ (3), α, β (3).
pub const Z_CHI: usize = 0;
pub const Z_GT: usize = 1;
pub const Z_KHAT: usize = 7;
pub const Z_AT: usize = 8;
pub const Z_THETA: usize = 14;
pub const Z_GAM: usize = 15;
pub const Z_ALPHA: usize = 18;
pub const Z_BETA: usize = 19;

/// The formulation of the Einstein equations (design note `02_design/ccz4_option.md`; run-file key
/// `[evolution] formulation`). Z4c, CCZ4 and Z4cc evolve the same variables (χ, γ̃, K̂ = K − 2Θ, Ã, Θ,
/// Γ̂, α, β) and agree wherever the Z4 constraints Θ = 0, Γ̂ = Γ̃ hold; they differ in the constraint terms they keep.
/// BSSN keeps the same 22 fields with Θ held at 0.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Formulation {
    /// Z4c (Bernuzzi & Hilditch 2010; Hilditch et al. 2013), [`z4c_rhs`]. The default.
    #[default]
    Z4c,
    /// CCZ4 (Alic et al. 2012): the covariant conformal Z4 system, (s, c) = (0, 1) in the
    /// notation of Daverio, Dirian & Mitsou 2018, [`z4_sc_rhs`].
    Ccz4,
    /// Z4cc (Daverio, Dirian & Mitsou 2018): Z4c variables with the covariant terms, (s, c) = (1, 1).
    Z4cc,
    /// BSSN (BSSNOK) with the conformal factor χ, the moving-puncture form of Brügmann et al. 2008 (Phys. Rev. D
    /// 77, 024027, Sec. II.B–C, "BAMχ"), [`z4c_rhs`]: Θ ≡ 0 is not evolved (K̂ = K), there is no
    /// constraint damping, and wherever Γ̃^i appears undifferentiated the one computed from γ̃ is used.
    Bssn,
}

impl Formulation {
    /// Every formulation, in the order of the run-file names.
    pub const ALL: [Formulation; 4] = [Formulation::Z4c, Formulation::Ccz4, Formulation::Z4cc, Formulation::Bssn];

    /// The run-file name: "z4c", "ccz4", "z4cc", "bssn".
    pub fn name(self) -> &'static str {
        match self {
            Formulation::Z4c => "z4c",
            Formulation::Ccz4 => "ccz4",
            Formulation::Z4cc => "z4cc",
            Formulation::Bssn => "bssn",
        }
    }

    /// The formulation of a run-file name ([`Self::name`]).
    pub fn parse(s: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|f| f.name() == s)
    }

    /// Whether the formulation has the Z4 constraint damping κ₁, κ₂ (all but BSSN).
    pub fn has_damping(self) -> bool {
        self != Formulation::Bssn
    }
}

/// Use [`Formulation`].
#[deprecated(since = "0.10.0", note = "use `Formulation`")]
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub type Scheme = Formulation;

pub use super::damping::{Damping, DampingLimit, DampingLoad};
pub use super::dissipation_weight::DissipationWeight;

/// The lapse condition (run-file key `[gauge] lapse`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Lapse {
    /// 1+log slicing, ∂_t α = −2α K̂ (+ advection). The default.
    #[default]
    OnePlusLog,
    /// Harmonic slicing, ∂_t α = −α² K̂ (+ advection); the standard gauge-wave test problem needs it.
    Harmonic,
    /// The lapse is not evolved.
    Frozen,
}

impl Lapse {
    /// The run-file name: "1+log", "harmonic", "frozen".
    pub fn name(self) -> &'static str {
        match self {
            Lapse::OnePlusLog => "1+log",
            Lapse::Harmonic => "harmonic",
            Lapse::Frozen => "frozen",
        }
    }

    /// The lapse condition of a run-file name ([`Self::name`]).
    pub fn parse(s: &str) -> Option<Self> {
        [Lapse::OnePlusLog, Lapse::Harmonic, Lapse::Frozen].into_iter().find(|l| l.name() == s)
    }
}

/// The coefficient of Γ̃^i in the Gamma driver.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum DriverCoefficient {
    /// ∂_t β^i = ¾ Γ̃^i − η β^i (the moving-puncture gauge). The default.
    #[default]
    ThreeQuarters,
    /// ∂_t β^i = Γ̃^i − η β^i (in the notation of Cao & Hilditch 2012, ∂_t β^i = μ_S α² Γ̃^i − ηβ^i with
    /// μ_S = 1/α², as they ran Z4c).
    One,
}

/// Which Γ^k stands in the term Γ^k Γ̃_(ij)k of the conformal Ricci tensor of Z4c ([`ricci_conformal`]), the only place
/// where Γ^k appears without a derivative there (run-file key `[evolution] ricci_gamma`). Both agree where the constraint
/// Γ̃^k = γ̃^lm Γ̃^k_lm holds. BSSN always takes the metric's, CCZ4 and Z4cc the evolved one, as they are published.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum RicciGamma {
    /// The evolved Γ̃^k. The default.
    #[default]
    Evolved,
    /// γ̃^lm Γ̃^k_lm, computed from the conformal metric: Z4c as published (Bernuzzi & Hilditch 2010, arXiv:0912.2920;
    /// Cao & Hilditch 2012, arXiv:1111.2177; Hilditch et al. 2013, arXiv:1212.2901).
    FromMetric,
}

impl RicciGamma {
    /// The run-file name: "evolved", "from_metric".
    pub fn name(self) -> &'static str {
        match self {
            RicciGamma::Evolved => "evolved",
            RicciGamma::FromMetric => "from_metric",
        }
    }

    /// The choice of a run-file name ([`Self::name`]).
    pub fn parse(s: &str) -> Option<Self> {
        [RicciGamma::Evolved, RicciGamma::FromMetric].into_iter().find(|g| g.name() == s)
    }

    /// Why `formulation` has no such choice; `None` for Z4c.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn refused_with(formulation: Formulation) -> Option<&'static str> {
        match formulation {
            Formulation::Z4c => None,
            Formulation::Bssn => Some("BSSN always takes the one computed from the metric"),
            Formulation::Ccz4 | Formulation::Z4cc => Some("CCZ4 and Z4cc take the evolved one, which is their published form"),
        }
    }
}

/// The default Gamma-driver damping η.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const DEFAULT_ETA: f64 = 2.0;

/// The shift condition (run-file keys `[gauge] shift`, `eta`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Shift {
    /// The integrated Gamma driver ∂_t β^i = c Γ̃^i − η β^i (+ advection), c from `coefficient`.
    GammaDriver { eta: f64, coefficient: DriverCoefficient },
    /// The harmonic shift condition (with harmonic slicing: harmonic coordinates).
    Harmonic,
    /// The shift is not evolved.
    Frozen,
}

impl Shift {
    /// The Gamma driver ∂_t β^i = ¾ Γ̃^i − η β^i.
    pub const fn gamma_driver(eta: f64) -> Self {
        Shift::GammaDriver { eta, coefficient: DriverCoefficient::ThreeQuarters }
    }

    /// The Gamma driver's η, `None` for the other conditions.
    pub fn eta(&self) -> Option<f64> {
        match *self {
            Shift::GammaDriver { eta, .. } => Some(eta),
            Shift::Harmonic | Shift::Frozen => None,
        }
    }

    /// The run-file name: "gamma_driver", "harmonic", "frozen" (the coefficient is not part of the name).
    pub fn name(&self) -> &'static str {
        match self {
            Shift::GammaDriver { .. } => "gamma_driver",
            Shift::Harmonic => "harmonic",
            Shift::Frozen => "frozen",
        }
    }
}

impl Default for Shift {
    /// The Gamma driver with ¾ and η = 2.
    fn default() -> Self {
        Shift::gamma_driver(DEFAULT_ETA)
    }
}

/// The coordinate conditions: lapse and shift. The default is the moving-puncture gauge (1+log slicing and the
/// Gamma driver with ¾ and η = 2).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Gauge {
    pub lapse: Lapse,
    pub shift: Shift,
}

impl Gauge {
    /// The moving-puncture gauge (the default).
    pub fn moving_puncture() -> Self {
        Self::default()
    }

    /// Harmonic slicing and harmonic shift (harmonic coordinates).
    pub fn harmonic() -> Self {
        Gauge { lapse: Lapse::Harmonic, shift: Shift::Harmonic }
    }

    /// Lapse and shift not evolved.
    pub fn frozen() -> Self {
        Gauge { lapse: Lapse::Frozen, shift: Shift::Frozen }
    }
}

/// Parameters of the Einstein evolution: formulation, constraint damping, gauge, and the shift-weighted dissipation.
/// The default: Z4c, κ₁ = 0.02, κ₂ = 0, the moving-puncture gauge, no weights of the dissipation, the algebraic
/// constraints not imposed.
#[derive(Clone, Copy, PartialEq, Default)]
pub struct Z4cParams {
    /// Z4c (default), CCZ4, Z4cc or BSSN.
    pub formulation: Formulation,
    /// κ₁, κ₂, and whether κ₁ is divided by the lapse (BSSN ignores them; the run-file reader sets 0 for it).
    pub damping: Damping,
    /// Lapse and shift conditions.
    pub gauge: Gauge,
    /// Shift-weighted Kreiss–Oliger dissipation (run-file key `[evolution] dissipation_shift_weight`): with
    /// c_p ≠ 0 the dissipation along axis a has the strength σ_a = σ₀ + c_p |β^a| at each point and Runge–Kutta
    /// stage, σ₀ being the `eps_ko` of the right-hand side (Carroll et al. 2026, arXiv:2612.25040, Eq. 45 and
    /// Sec. V.5.3, which applies it per direction in three dimensions; c_p = 8/3 matches the sixth-order
    /// dissipation of fourth-order operators). 0 (default): the plain dissipation σ₀, computationally equivalent
    /// (identical to the last bit) to before.
    pub ko_shift_weight: f64,
    /// Impose det γ̃ = 1 and tr Ã = 0 after each step of each box (run-file key `[evolution]
    /// impose_algebraic_constraints`; [`crate::spacetime::algebraic`]). `false` (default): neither is imposed.
    pub impose_algebraic_constraints: bool,
    /// Γ^k in the undifferentiated term of Z4c's conformal Ricci tensor (run-file key `[evolution] ricci_gamma`): the evolved
    /// one (default) or the metric's. The other formulations ignore it ([`RicciGamma::refused_with`]).
    pub ricci_gamma: RicciGamma,
    /// What the dissipation's strength is multiplied by at each point (run-file key `[evolution] dissipation_weight`;
    /// [`crate::spacetime::dissipation_weight`]): 1 (default) or √χ.
    pub dissipation_weight: DissipationWeight,
}

/// As derived, with `impose_algebraic_constraints`, `ricci_gamma` and `dissipation_weight` only when they are not the default: texts and records of runs without it are those of
/// earlier releases.
impl std::fmt::Debug for Z4cParams {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let Self { formulation, damping, gauge, ko_shift_weight, impose_algebraic_constraints, ricci_gamma, dissipation_weight } = self;
        let mut s = f.debug_struct("Z4cParams");
        s.field("formulation", formulation).field("damping", damping).field("gauge", gauge).field("ko_shift_weight", ko_shift_weight);
        if *impose_algebraic_constraints {
            s.field("impose_algebraic_constraints", impose_algebraic_constraints);
        }
        if *ricci_gamma != RicciGamma::Evolved {
            s.field("ricci_gamma", ricci_gamma);
        }
        if *dissipation_weight != DissipationWeight::One {
            s.field("dissipation_weight", dissipation_weight);
        }
        s.finish()
    }
}

impl Z4cParams {
    /// With this formulation.
    pub fn with_formulation(self, formulation: Formulation) -> Self {
        Self { formulation, ..self }
    }

    /// With the damping κ₁, κ₂.
    pub fn with_damping(self, kappa1: f64, kappa2: f64) -> Self {
        Self { damping: Damping { kappa1, kappa2, ..self.damping }, ..self }
    }

    /// With κ₁/α in the place of κ₁ ([`Damping::divide_by_lapse`]).
    pub fn with_damping_divided_by_lapse(self, divide_by_lapse: bool) -> Self {
        Self { damping: Damping { divide_by_lapse, ..self.damping }, ..self }
    }

    /// With CCZ4's κ₃ ([`Damping::kappa3`]).
    pub fn with_kappa3(self, kappa3: f64) -> Self {
        Self { damping: Damping { kappa3, ..self.damping }, ..self }
    }

    /// With this gauge.
    pub fn with_gauge(self, gauge: Gauge) -> Self {
        Self { gauge, ..self }
    }

    /// With this lapse condition.
    pub fn with_lapse(self, lapse: Lapse) -> Self {
        Self { gauge: Gauge { lapse, ..self.gauge }, ..self }
    }

    /// With this shift condition.
    pub fn with_shift(self, shift: Shift) -> Self {
        Self { gauge: Gauge { shift, ..self.gauge }, ..self }
    }

    /// With the shift weight of the dissipation.
    pub fn with_ko_shift_weight(self, ko_shift_weight: f64) -> Self {
        Self { ko_shift_weight, ..self }
    }

    /// With det γ̃ = 1 and tr Ã = 0 imposed after every step, or not.
    pub fn with_impose_algebraic_constraints(self, impose_algebraic_constraints: bool) -> Self {
        Self { impose_algebraic_constraints, ..self }
    }

    /// With this Γ^k in the undifferentiated term of Z4c's conformal Ricci tensor.
    pub fn with_ricci_gamma(self, ricci_gamma: RicciGamma) -> Self {
        Self { ricci_gamma, ..self }
    }

    /// Whether that term takes the Γ^k computed from the metric: BSSN, and Z4c with [`RicciGamma::FromMetric`].
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn ricci_gamma_from_metric(&self) -> bool {
        self.formulation == Formulation::Bssn || (self.formulation == Formulation::Z4c && self.ricci_gamma == RicciGamma::FromMetric)
    }
    /// With this weight of the dissipation.
    pub fn with_dissipation_weight(self, dissipation_weight: DissipationWeight) -> Self {
        Self { dissipation_weight, ..self }
    }

    /// The Gamma driver's η, or [`DEFAULT_ETA`] for a shift that has none (the kernels take a number either way and
    /// use it only for the Gamma driver).
    pub fn eta_or_default(&self) -> f64 {
        self.gauge.shift.eta().unwrap_or(DEFAULT_ETA)
    }
}

/// Matter terms (ADM projections ρ, S_i, S_ij, S = γ^ij S_ij).
pub type Z4cMatter = super::z4c_rates::StressEnergy;

/// Spatial derivatives needed by the Z4c right-hand side at one point.
/// Conventions: `d*[k]` = ∂_k, `dd*[k*3+l]` = ∂_k∂_l, `dgam[j][i]` = ∂_j Γ̃^i,
/// `dbeta[j][i]` = ∂_j β^i, `ddbeta[j*3+k][i]` = ∂_j∂_k β^i.
#[derive(Debug, Clone, Copy, Default)]
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub struct Z4cDerivs<T = f64> {
    pub dchi: [T; 3],
    pub ddchi: [T; 9],
    pub dgt: [[T; 6]; 3],
    pub ddgt: [[T; 6]; 9],
    pub dkhat: [T; 3],
    pub dtheta: [T; 3],
    pub dgam: [[T; 3]; 3],
    pub dalpha: [T; 3],
    pub ddalpha: [T; 9],
    pub dbeta: [[T; 3]; 3],
    pub ddbeta: [[T; 3]; 9],
}

/// Z4c right-hand side at one point (Bernuzzi & Hilditch 2010), with 1+log
/// slicing ∂_t α = −2αK̂ and the integrated Gamma-driver
/// ∂_t β^i = ¾ Γ̃^i − η β^i. `u` holds the 22 fields; `adv[f]` is the shift
/// advection β^k ∂_k u_f (computed by the caller, normally with
/// [`advect_upwind4`]). With K = K̂ + 2Θ:
/// ```text
///  ∂_t χ    = ⅔ χ (α K − ∂_k β^k)
///  ∂_t γ̃_ij = −2α Ã_ij + γ̃_ik ∂_j β^k + γ̃_jk ∂_i β^k − ⅔ γ̃_ij ∂_k β^k
///  ∂_t K̂    = −D^iD_iα + α(Ã_ij Ã^ij + ⅓K²) + κ₁(1−κ₂)αΘ + 4πα(S + ρ)
///  ∂_t Ã_ij = χ[−D_iD_jα + α(R_ij − 8πS_ij)]^TF + α(K Ã_ij − 2Ã_ik Ã^k_j)
///             + Ã_ik ∂_j β^k + Ã_jk ∂_i β^k − ⅔ Ã_ij ∂_k β^k
///  ∂_t Θ    = ½α[R − Ã_ij Ã^ij + ⅔K² − 2κ₁(2+κ₂)Θ − 16πρ]
///  ∂_t Γ̃^i  = −2Ã^ij ∂_jα + 2α[Γ̃^i_jk Ã^jk − (3/2)Ã^ij ∂_jχ/χ − ⅓γ̃^ij ∂_j(2K̂ + Θ)
///             − 8π γ̃^ij S_j] + γ̃^jk ∂_j∂_kβ^i + ⅓γ̃^ij ∂_j∂_kβ^k
///             + ⅔Γ̃^i_d ∂_kβ^k − Γ̃^k_d ∂_kβ^i − 2ακ₁(Γ̃^i − Γ̃^i_d)
/// ```
/// plus advection on every field. Γ̃^i_d = γ̃^jk Γ̃^i_jk; R_ij from
/// [`ricci_conformal`] with the evolved Γ̃^i (in the undifferentiated term: [`Z4cParams::ricci_gamma`]); R = χ γ̃^ij R_ij.
///
/// With `formulation = Formulation::Bssn` the same function gives BSSN in the χ form of Brügmann et al. 2008 (Phys. Rev. D
/// 77, 024027, Eqs. 14–20 and 24, "BAMχ"): Θ is taken as 0 and not evolved (∂_t Θ = 0, so K̂ = K), κ₁ = κ₂ = 0,
/// and, as the paper says, "wherever Γ̃^i appears undifferentiated, we explicitly use Γ̃^i = −∂_j γ̃^ij instead of
/// the evolved variable": the Ricci tensor's term Γ̃^k Γ̃_(ij)k takes Γ̃^k_d (Eq. 19; the term γ̃_k(i ∂_j) Γ̃^k keeps
/// the evolved one). The Γ̃^i equation above with Θ = κ₁ = 0 is the paper's Eq. 17 (6Ã^ij ∂_jφ = −(3/2)Ã^ij ∂_jχ/χ;
/// its shift terms already take Γ̃^i_d). So BSSN differs from Z4c by (a) no Θ: K = K̂ in every equation and no
/// ∂_jΘ in the Γ̃^i equation, (b) no damping terms, (c) Γ̃^k_d for Γ̃^k in R_ij, which enters ∂_t Ã_ij; the
/// `bssn_differs_from_z4c_only_in_theta_damping_and_ricci` test checks exactly that. Γ̃^i_d is γ̃^jk Γ̃^i_jk,
/// which is −∂_j γ̃^ij when det γ̃ = 1.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn z4c_rhs(u: &[f64; Z4C_FIELDS], d: &Z4cDerivs, adv: &[f64; Z4C_FIELDS], m: &Z4cMatter, p: &Z4cParams) -> [f64; Z4C_FIELDS] {
    z4c_rhs_with_floor(u, d, adv, m, p, CHI_FLOOR)
}

/// [`z4c_rhs`] with χ taken no smaller than `chi_floor` in place of [`CHI_FLOOR`] (a cosmological run's follows the expansion,
/// [`crate::spacetime::cosmology::CosmoGauge::chi_floor`]).
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn z4c_rhs_with_floor(u: &[f64; Z4C_FIELDS], d: &Z4cDerivs, adv: &[f64; Z4C_FIELDS], m: &Z4cMatter, p: &Z4cParams, chi_floor: f64) -> [f64; Z4C_FIELDS] {
    z4c_rates::rates(u, d, adv, m, &RateParams::of(p), chi_floor)
}

/// The CCZ4 / Z4cc right-hand side at one point, from the (s, c) system of Daverio,
/// Dirian & Mitsou 2018 (sec. 2; CCZ4 = (0, 1), Z4cc = (1, 1)), in our variables: the paper's K is
/// K̂ for s = 1 and K = K̂ + 2Θ for s = 0, and for s = 0 this returns ∂_t K̂ = ∂_t K − 2∂_t Θ. Damping as
/// Alic et al. 2012: −κ₁(2 + κ₂)αΘ in Θ, −3κ₁(1 + κ₂)αΘ in K (s = 0) or +κ₁(1 − κ₂)αΘ in K̂ (s = 1, as
/// in Z4c), −2ακ₁Z̃^i in Γ̂^i (the paper's single κ is κ₁ with κ₂ = 0, except that its Θ equation
/// reads −κΘ). Gauge and advection as in [`z4c_rhs`]. Matter as Alic et al. (equivalently, our Z4c
/// through K̂ = K − 2Θ): −8παρ in Θ, 4πα(S − 3ρ) in K (s = 0) or 4πα(S + ρ) in K̂ (s = 1),
/// −8πα χ S_ij (trace-free) in Ã_ij, −16πα γ̃^ij S_j in Γ̂^i.
///
/// With Θ = 0 and Γ̂ = Γ̃ (the Z4 constraints) it equals [`z4c_rhs`] for every scheme; the unit test
/// `schemes_agree_where_the_z4_constraints_hold` checks that at a generic point.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn z4_sc_rhs(u: &[f64; Z4C_FIELDS], d: &Z4cDerivs, adv: &[f64; Z4C_FIELDS], m: &Z4cMatter, p: &Z4cParams) -> [f64; Z4C_FIELDS] {
    let (s, c) = match p.formulation {
        Formulation::Ccz4 => (0.0, 1.0),
        Formulation::Z4cc => (1.0, 1.0),
        Formulation::Z4c => (1.0, 0.0),
        Formulation::Bssn => panic!("z4_sc_rhs: BSSN is z4c_rhs"),
    };
    z4c_rates::z4_sc_rates(u, d, adv, m, &RateParams::of(p), CHI_FLOOR, s, c)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A smooth, non-conformally-flat metric and extrinsic curvature.
    fn metric(x: [f64; 3]) -> ([f64; 6], [f64; 6]) {
        let f = (0.7 * x[0]).sin() * (0.4 * x[1]).cos() + 0.3 * (0.5 * x[2]).sin();
        let g = [1.0 + 0.2 * f, 0.05 * x[0].cos(), 0.03 * f, 1.1 - 0.1 * f, 0.04 * x[1].sin(), 0.9 + 0.15 * f * f];
        let k = [0.1 * f, -0.02, 0.03 * x[2].cos(), 0.05, 0.01 * f, -0.07 * f];
        (g, k)
    }

    /// The Z4c fields of a smooth, generic spacetime point at x (Θ = 0, Γ̂ not yet set).
    fn generic_fields(x: [f64; 3]) -> [f64; Z4C_FIELDS] {
        let (g, k) = metric(x);
        let z = from_adm(&g, &k);
        let mut u = [0.0; Z4C_FIELDS];
        u[Z_CHI] = z.chi;
        u[Z_GT..Z_GT + 6].copy_from_slice(&z.gamma_t);
        u[Z_KHAT] = z.k_hat;
        u[Z_AT..Z_AT + 6].copy_from_slice(&z.a_t);
        u[Z_ALPHA] = 1.0 + 0.1 * (0.6 * x[0] + 0.2 * x[2]).sin();
        u[Z_BETA] = 0.05 * (0.3 * x[1]).cos();
        u[Z_BETA + 1] = 0.02 * x[0] * x[2];
        u[Z_BETA + 2] = -0.03 * (0.5 * x[0]).sin();
        u
    }

    /// κ₁/α (`Damping::divide_by_lapse`): the right-hand side is that of the constant κ₁' = κ₁/α at the point (Alic et al.
    /// 2013), for every formulation with damping, with Θ ≠ 0 and Γ̂ ≠ Γ̃; without the option κ₁/α = κ₁ only where α = 1.
    #[test]
    fn damping_divided_by_the_lapse_is_the_damping_with_kappa1_over_alpha() {
        let (mut u, mut d) = generic_point();
        u[Z_THETA] = 0.07;
        d.dtheta = [0.02, -0.05, 0.03];
        (0..3).for_each(|i| u[Z_GAM + i] += [0.11, -0.06, 0.04][i]);
        let adv = [0.0; Z4C_FIELDS];
        for f in Formulation::ALL.into_iter().filter(|f| f.has_damping()) {
            for alpha in [1.0, 0.3, 1e-6, 40.0] {
                u[Z_ALPHA] = alpha;
                let base = Z4cParams::default().with_formulation(f);
                let on = z4c_rhs(&u, &d, &adv, &Z4cMatter::default(), &base.with_damping(0.4, 0.3).with_damping_divided_by_lapse(true));
                let equal = z4c_rhs(&u, &d, &adv, &Z4cMatter::default(), &base.with_damping(0.4 / alpha, 0.3));
                let off = z4c_rhs(&u, &d, &adv, &Z4cMatter::default(), &base.with_damping(0.4, 0.3));
                let largest = equal.iter().fold(0.0f64, |m, v| m.max(v.abs()));
                let far = |a: &[f64; Z4C_FIELDS]| a.iter().zip(&equal).fold(0.0f64, |m, (a, b)| m.max((a - b).abs())) / largest;
                println!("{f:?}, lapse {alpha}: divided by the lapse {:.1e}, without {:.1e} of the largest value", far(&on), far(&off));
                assert!(far(&on) < 1e-13 && (alpha == 1.0 || far(&off) > 1e-3), "{f:?}, lapse {alpha}: {:e}", far(&on));
            }
            // where the lapse is zero nothing is divided by it, and Θ and Γ̃ⁱ decay at their full rates
            u[Z_ALPHA] = 0.0;
            let p = Z4cParams::default().with_formulation(f).with_damping(0.4, 0.3).with_damping_divided_by_lapse(true);
            let on = z4c_rhs(&u, &d, &adv, &Z4cMatter::default(), &p);
            let none = z4c_rhs(&u, &d, &adv, &Z4cMatter::default(), &p.with_damping(0.0, 0.0));
            assert!(on.iter().all(|v| v.is_finite()), "{f:?}: not finite at zero lapse");
            assert!((on[Z_THETA] - none[Z_THETA] + 0.4 * 2.3 * u[Z_THETA]).abs() < 1e-15, "{f:?}: Θ at zero lapse");
            assert!((0..3).all(|i| on[Z_GAM + i] != none[Z_GAM + i]), "{f:?}: Γ̃ at zero lapse");
        }
        // BSSN has nothing to divide
        let b = Z4cParams::default().with_formulation(Formulation::Bssn);
        u[Z_ALPHA] = 0.3;
        assert_eq!(z4c_rhs(&u, &d, &adv, &Z4cMatter::default(), &b), z4c_rhs(&u, &d, &adv, &Z4cMatter::default(), &b.with_damping_divided_by_lapse(true)));
    }

    /// CCZ4's κ₃ (Alic et al. 2012, arXiv:1106.2254): against κ₃ = 1 only ∂_t Γ̂ⁱ changes, by 2(κ₃ − 1)(⅔ γ̃^ij Z_j ∂_k β^k − γ̃^jk Z_j ∂_k βⁱ);
    /// and by nothing where Γ̂ = Γ̃ (Z_i = 0), nor in the other formulations.
    #[test]
    fn kappa3_weighs_the_terms_of_z_with_the_shifts_derivatives() {
        let (mut u, d) = generic_point();
        let off = [0.11, -0.06, 0.04];
        let still = u;
        (0..3).for_each(|i| u[Z_GAM + i] += off[i]);
        let rhs = |u: &[f64; Z4C_FIELDS], f: Formulation, k3: f64| z4c_rhs(u, &d, &[0.0; Z4C_FIELDS], &Z4cMatter::default(), &Z4cParams::default().with_formulation(f).with_damping(0.4, 0.3).with_kappa3(k3));
        for k3 in [0.0, 0.5, 2.0] {
            let (one, other) = (rhs(&u, Formulation::Ccz4, 1.0), rhs(&u, Formulation::Ccz4, k3));
            let div = d.dbeta[0][0] + d.dbeta[1][1] + d.dbeta[2][2];
            for f in 0..Z4C_FIELDS {
                // γ̃^ij Z_j = ½(Γ̂ⁱ − Γ̃ⁱ) = ½ off
                let want = match f.checked_sub(Z_GAM).filter(|i| *i < 3) {
                    Some(i) => (k3 - 1.0) * (2.0 / 3.0 * off[i] * div - (0..3).map(|k| off[k] * d.dbeta[k][i]).sum::<f64>()),
                    None => 0.0,
                };
                // (the driver's shift follows ∂_t only through Γ̂ⁱ itself, so it does not change)
                assert!((other[f] - one[f] - want).abs() < 1e-14, "κ₃ = {k3}, field {f}: {:e} for {want:e}", other[f] - one[f]);
            }
            assert!((0..3).any(|i| (other[Z_GAM + i] - one[Z_GAM + i]).abs() > 1e-4), "κ₃ = {k3} changes nothing");
            let (one, other) = (rhs(&still, Formulation::Ccz4, 1.0), rhs(&still, Formulation::Ccz4, k3));
            assert!((0..Z4C_FIELDS).all(|f| (one[f] - other[f]).abs() < 1e-7), "κ₃ = {k3} changes something where Z = 0");
            for f in [Formulation::Z4c, Formulation::Z4cc, Formulation::Bssn] {
                assert_eq!(rhs(&u, f, 1.0), rhs(&u, f, k3), "{f:?} reads κ₃");
            }
        }
    }

    /// The fields of [`generic_fields`] at a point x0 with their derivatives (central differences of the smooth
    /// fields) and Γ̂^i = γ̃^jk Γ̃^i_jk set (with its gradient from the same formula at neighbouring points).
    fn generic_point() -> ([f64; Z4C_FIELDS], Z4cDerivs) {
        let x0 = [0.3, -0.2, 0.5];
        let (h1, h2) = (1e-4, 1e-3);
        let at = |dx: [f64; 3]| generic_fields([x0[0] + dx[0], x0[1] + dx[1], x0[2] + dx[2]]);
        let e = |k: usize, s: f64| -> [f64; 3] { std::array::from_fn(|i| if i == k { s } else { 0.0 }) };
        let add = |a: [f64; 3], b: [f64; 3]| -> [f64; 3] { std::array::from_fn(|i| a[i] + b[i]) };
        let d1 = |f: usize, k: usize| (at(e(k, h1))[f] - at(e(k, -h1))[f]) / (2.0 * h1);
        let d2 = |f: usize, k: usize, l: usize| {
            if k == l {
                (at(e(k, h2))[f] - 2.0 * at([0.0; 3])[f] + at(e(k, -h2))[f]) / (h2 * h2)
            } else {
                (at(add(e(k, h2), e(l, h2)))[f] - at(add(e(k, h2), e(l, -h2)))[f] - at(add(e(k, -h2), e(l, h2)))[f] + at(add(e(k, -h2), e(l, -h2)))[f]) / (4.0 * h2 * h2)
            }
        };
        let mut u = at([0.0; 3]);
        let mut d = Z4cDerivs::default();
        for k in 0..3 {
            d.dchi[k] = d1(Z_CHI, k);
            d.dkhat[k] = d1(Z_KHAT, k);
            d.dalpha[k] = d1(Z_ALPHA, k);
            for c in 0..6 {
                d.dgt[k][c] = d1(Z_GT + c, k);
            }
            for i in 0..3 {
                d.dbeta[k][i] = d1(Z_BETA + i, k);
            }
            for l in 0..3 {
                d.ddchi[k * 3 + l] = d2(Z_CHI, k, l);
                d.ddalpha[k * 3 + l] = d2(Z_ALPHA, k, l);
                for c in 0..6 {
                    d.ddgt[k * 3 + l][c] = d2(Z_GT + c, k, l);
                }
                for i in 0..3 {
                    d.ddbeta[k * 3 + l][i] = d2(Z_BETA + i, k, l);
                }
            }
        }
        // Γ̂ = Γ̃ = γ̃^jk Γ̃^i_jk at x0, and its gradient from the same formula at neighbouring points
        let gtd = |dx: [f64; 3]| -> [f64; 3] {
            let uu = at(dx);
            let mut gt = [0.0; 6];
            gt.copy_from_slice(&uu[Z_GT..Z_GT + 6]);
            let gi = inverse(&gt);
            let dgt: [[f64; 6]; 3] = std::array::from_fn(|k| std::array::from_fn(|c| (at(add(dx, e(k, h1)))[Z_GT + c] - at(add(dx, e(k, -h1)))[Z_GT + c]) / (2.0 * h1)));
            std::array::from_fn(|i| {
                let mut v = 0.0;
                for j in 0..3 {
                    for k in 0..3 {
                        for l in 0..3 {
                            v += gi[sym6(j, k)] * gi[sym6(i, l)] * 0.5 * (dgt[j][sym6(l, k)] + dgt[k][sym6(l, j)] - dgt[l][sym6(j, k)]);
                        }
                    }
                }
                v
            })
        };
        let g0 = gtd([0.0; 3]);
        u[Z_GAM..Z_GAM + 3].copy_from_slice(&g0);
        for k in 0..3 {
            let (gp, gm) = (gtd(e(k, h2)), gtd(e(k, -h2)));
            for i in 0..3 {
                d.dgam[k][i] = (gp[i] - gm[i]) / (2.0 * h2);
            }
        }
        (u, d)
    }

    /// At a point where the Z4 constraints hold (Θ = 0, Γ̂^i = γ̃^jk Γ̃^i_jk), CCZ4, Z4cc and the
    /// paper's Z4c (the general (s, c) right-hand side) all equal our Z4c right-hand side: every
    /// geometric term, including the independently written Ricci tensor, agrees. Derivatives are
    /// central differences of a smooth field, so identities such as ∂ det γ̃ = 0 hold to ~1e-8.
    #[test]
    fn schemes_agree_where_the_z4_constraints_hold() {
        let (u, d) = generic_point();
        let adv = [0.0; Z4C_FIELDS];
        let vacuum = Z4cMatter::default();
        let fluid = Z4cMatter { rho: 0.03, s_i: [0.004, -0.002, 0.001], s_ij: [0.01, 0.001, -0.002, 0.012, 0.0005, 0.009], s: 0.031 };
        for (m, base) in [
            (vacuum, Z4cParams::default()),
            (vacuum, Z4cParams::default().with_gauge(Gauge::harmonic()).with_damping(0.3, 0.1)),
            (fluid, Z4cParams::default()),
            (fluid, Z4cParams::default().with_lapse(Lapse::Harmonic).with_damping(0.3, 0.1)),
        ] {
            let reference = z4c_rhs(&u, &d, &adv, &m, &base);
            let scale = reference.iter().fold(0.0f64, |a, v| a.max(v.abs()));
            for (name, scheme) in [("CCZ4", Formulation::Ccz4), ("Z4cc", Formulation::Z4cc)] {
                let r = z4c_rhs(&u, &d, &adv, &m, &base.with_formulation(scheme));
                let diff = r.iter().zip(&reference).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
                println!("{name} vs Z4c where the Z4 constraints hold (ρ = {}): max |Δ| = {diff:.2e} (scale {scale:.2e})", m.rho);
                assert!(diff < 1e-6 * scale, "{name}: {diff:e} (scale {scale:e}); field-wise {:?}", r.iter().zip(&reference).map(|(a, b)| a - b).collect::<Vec<_>>());
            }
            let r = z4_sc_rhs(&u, &d, &adv, &m, &base);
            let diff = r.iter().zip(&reference).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
            assert!(diff < 1e-6 * scale, "(s, c) = (1, 0): {diff:e}");
            // away from the constraints the schemes must differ (the constraint terms are active)
            let mut v = u;
            v[Z_THETA] = 0.05;
            v[Z_GAM] += 0.01;
            let (z, cc) = (z4c_rhs(&v, &d, &adv, &m, &base), z4c_rhs(&v, &d, &adv, &m, &base.with_formulation(Formulation::Ccz4)));
            assert!(z.iter().zip(&cc).any(|(a, b)| (a - b).abs() > 1e-6), "CCZ4 terms inactive");
        }
    }

    /// BSSN against Z4c, term by term (roadmap 2g-b). At a generic point with Θ ≠ 0, ∂Θ ≠ 0, Γ̂ ≠ Γ̃_d, κ ≠ 0,
    /// advection and matter, BSSN equals Z4c evaluated with Θ = 0, ∂Θ = 0 and κ₁ = κ₂ = 0, computationally equivalent,
    /// in every field but two: Θ (BSSN: ∂_t Θ = 0; Z4c: ½α(R − Ã_ijÃ^ij + ⅔K² − 16πρ), the Hamiltonian constraint) and
    /// Ã_ij, where the difference is χα[(Γ̃^k_d − Γ̃^k) Γ̃_(ij)k]^TF, the one Ricci term in which BSSN takes the
    /// Γ̃^k computed from γ̃ (Brügmann et al. 2008, Sec. II.B). Where moreover Γ̂ = Γ̃_d, the two agree (but Θ).
    #[test]
    fn bssn_differs_from_z4c_only_in_theta_damping_and_ricci() {
        let (u0, d0) = generic_point();
        let mut u = u0;
        u[Z_THETA] = 0.04;
        u[Z_GAM] += 0.02;
        u[Z_GAM + 1] -= 0.01;
        u[Z_GAM + 2] += 0.015;
        let mut d = d0;
        d.dtheta = [0.01, -0.02, 0.005];
        let adv: [f64; Z4C_FIELDS] = std::array::from_fn(|f| 1e-3 * (f as f64 + 1.0).sin());
        let fluid = Z4cMatter { rho: 0.03, s_i: [0.004, -0.002, 0.001], s_ij: [0.01, 0.001, -0.002, 0.012, 0.0005, 0.009], s: 0.031 };
        // Γ̃^i_d and Γ̃_kij (first index lowered) at the point
        let mut gt = [0.0; 6];
        gt.copy_from_slice(&u[Z_GT..Z_GT + 6]);
        let gi = inverse(&gt);
        let dg = |k: usize, i: usize, j: usize| d.dgt[k][sym6(i, j)];
        let cl = |k: usize, i: usize, j: usize| 0.5 * (dg(i, k, j) + dg(j, k, i) - dg(k, i, j));
        let gd: [f64; 3] = std::array::from_fn(|i| {
            let mut v = 0.0;
            for j in 0..3 {
                for k in 0..3 {
                    for l in 0..3 {
                        v += gi[sym6(j, k)] * gi[sym6(i, l)] * cl(l, j, k);
                    }
                }
            }
            v
        });
        let (chi, alpha) = (u[Z_CHI], u[Z_ALPHA]);
        for base in [
            Z4cParams::default().with_damping(0.3, 0.1),
            Z4cParams::default().with_gauge(Gauge::harmonic()).with_damping(0.02, 0.0),
            Z4cParams::default().with_lapse(Lapse::Frozen).with_shift(Shift::GammaDriver { eta: DEFAULT_ETA, coefficient: DriverCoefficient::One }),
        ] {
            let b = z4c_rhs(&u, &d, &adv, &fluid, &base.with_formulation(Formulation::Bssn));
            let (mut uz, mut dz) = (u, d);
            uz[Z_THETA] = 0.0;
            dz.dtheta = [0.0; 3];
            let z = z4c_rhs(&uz, &dz, &adv, &fluid, &base.with_damping(0.0, 0.0));
            for f in (0..Z4C_FIELDS).filter(|f| !(Z_AT..Z_AT + 6).contains(f) && *f != Z_THETA) {
                assert_eq!(b[f].to_bits(), z[f].to_bits(), "field {f}: BSSN {} Z4c {}", b[f], z[f]);
            }
            assert_eq!(b[Z_THETA], 0.0, "BSSN evolves no Θ");
            assert!(z[Z_THETA].abs() > 1e-3, "Z4c's Θ̇ = αH/2 at a point off the constraints: {}", z[Z_THETA]);
            // the Ricci term: ΔR_ij = (Γ̃^k_d − Γ̃^k) Γ̃_(ij)k, ΔÃ_ij = χα(ΔR_ij − ⅓γ̃_ij γ̃^kl ΔR_kl)
            let dr: [f64; 6] = std::array::from_fn(|c| {
                let (i, j) = SYM6[c];
                (0..3).map(|k| (gd[k] - u[Z_GAM + k]) * 0.5 * (cl(i, j, k) + cl(j, i, k))).sum()
            });
            let tr: f64 = (0..3).map(|k| (0..3).map(|l| gi[sym6(k, l)] * dr[sym6(k, l)]).sum::<f64>()).sum();
            for c in 0..6 {
                let want = chi * alpha * (dr[c] - gt[c] * tr / 3.0);
                let got = b[Z_AT + c] - z[Z_AT + c];
                println!("Ã[{c}]: BSSN − Z4c = {got:+.6e}, χα[(Γ̃_d − Γ̃)Γ̃_(ij)k]^TF = {want:+.6e}");
                assert!(want.abs() > 1e-6 && (got - want).abs() < 1e-12, "Ã[{c}]: {got:e} vs {want:e}");
            }
            // with Γ̂ = Γ̃_d the Ricci tensors agree as well
            let (mut ub, mut uz2) = (u, uz);
            ub[Z_GAM..Z_GAM + 3].copy_from_slice(&gd);
            uz2[Z_GAM..Z_GAM + 3].copy_from_slice(&gd);
            let b = z4c_rhs(&ub, &d, &adv, &fluid, &base.with_formulation(Formulation::Bssn));
            let z = z4c_rhs(&uz2, &dz, &adv, &fluid, &base.with_damping(0.0, 0.0));
            let scale = z.iter().fold(0.0f64, |a, v| a.max(v.abs()));
            for f in (0..Z4C_FIELDS).filter(|f| *f != Z_THETA) {
                assert!((b[f] - z[f]).abs() < 1e-13 * scale, "Γ̂ = Γ̃_d, field {f}: {} vs {}", b[f], z[f]);
            }
        }
    }

    /// [`RicciGamma::FromMetric`] (marks P2 and P3 of `verification/published-ricci/PLAN.md`): at a generic point off the constraints
    /// Z4c changes by the exchanged term and nothing else, ΔR_ij = (Γ̃^k_d − Γ̃^k) Γ̃_(ij)k: in Ã_ij by its trace-free part, in Θ by half its
    /// trace. Where the stored Γ̃^i is the metric's, nothing changes to the last bit. The other formulations ignore the choice.
    #[test]
    fn the_metrics_gamma_in_the_ricci_tensor_changes_only_that_term() {
        let (u0, mut d) = generic_point();
        // (the trace of the exchanged term is (Γ̃^k_d − Γ̃^k) ½ ∂_k ln det γ̃: it reaches Θ only where det γ̃ = 1 is violated)
        d.dgt[0][0] += 0.03;
        d.dgt[1][3] -= 0.02;
        let mut u = u0;
        u[Z_THETA] = 0.04;
        u[Z_GAM] += 0.02;
        u[Z_GAM + 1] -= 0.01;
        u[Z_GAM + 2] += 0.015;
        let adv: [f64; Z4C_FIELDS] = std::array::from_fn(|f| 1e-3 * (f as f64 + 1.0).sin());
        let fluid = Z4cMatter { rho: 0.03, s_i: [0.004, -0.002, 0.001], s_ij: [0.01, 0.001, -0.002, 0.012, 0.0005, 0.009], s: 0.031 };
        let gt: [f64; 6] = u[Z_GT..Z_GT + 6].try_into().unwrap();
        let gim = full(&inverse(&gt));
        let ginv = |i: usize, j: usize| gim[3 * i + j];
        let dg = |k: usize, i: usize, j: usize| d.dgt[k][sym6(i, j)];
        let cl = |k: usize, i: usize, j: usize| 0.5 * (dg(i, k, j) + dg(j, k, i) - dg(k, i, j));
        // Γ̃^i_d in the order of `z4c_rhs`, so that it is the same number
        let cu = |k: usize, i: usize, j: usize| (0..3).map(|l| 0.5 * ginv(k, l) * (dg(i, l, j) + dg(j, l, i) - dg(l, i, j))).sum::<f64>();
        let gd: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| (0..3).map(|k| ginv(j, k) * cu(i, j, k)).sum::<f64>()).sum());
        let (chi, alpha) = (u[Z_CHI], u[Z_ALPHA]);
        for off in [
            Z4cParams::default().with_damping(0.3, 0.1),
            Z4cParams::default().with_gauge(Gauge::harmonic()).with_damping(0.02, 0.0).with_damping_divided_by_lapse(true),
            Z4cParams::default().with_gauge(Gauge::frozen()),
        ] {
            let on = off.with_ricci_gamma(RicciGamma::FromMetric);
            let (a, b) = (z4c_rhs(&u, &d, &adv, &fluid, &off), z4c_rhs(&u, &d, &adv, &fluid, &on));
            let scale = a.iter().fold(0.0f64, |m, v| m.max(v.abs()));
            let dr: [f64; 6] = std::array::from_fn(|c| {
                let (i, j) = SYM6[c];
                (0..3).map(|k| (gd[k] - u[Z_GAM + k]) * 0.5 * (cl(i, j, k) + cl(j, i, k))).sum()
            });
            let tr: f64 = (0..3).map(|k| (0..3).map(|l| ginv(k, l) * dr[sym6(k, l)]).sum::<f64>()).sum();
            for f in 0..Z4C_FIELDS {
                let want = match f {
                    Z_THETA => 0.5 * alpha * chi * tr,
                    _ if (Z_AT..Z_AT + 6).contains(&f) => chi * alpha * (dr[f - Z_AT] - gt[f - Z_AT] * tr / 3.0),
                    _ => {
                        assert_eq!(a[f].to_bits(), b[f].to_bits(), "field {f} changed");
                        continue;
                    }
                };
                assert!(want.abs() > 1e-6 && (b[f] - a[f] - want).abs() < 1e-13 * scale, "field {f}: {:e} vs {want:e}", b[f] - a[f]);
            }
            let mut v = u;
            v[Z_GAM..Z_GAM + 3].copy_from_slice(&gd);
            let same = |x: [f64; Z4C_FIELDS], y: [f64; Z4C_FIELDS]| x.iter().zip(&y).all(|(x, y)| x.to_bits() == y.to_bits());
            assert!(same(z4c_rhs(&v, &d, &adv, &fluid, &off), z4c_rhs(&v, &d, &adv, &fluid, &on)), "with the metric's Γ stored");
            for f in [Formulation::Bssn, Formulation::Ccz4, Formulation::Z4cc] {
                assert!(same(z4c_rhs(&u, &d, &adv, &fluid, &off.with_formulation(f)), z4c_rhs(&u, &d, &adv, &fluid, &on.with_formulation(f))), "{f:?}");
            }
        }
    }

    /// Constraint damping against the damped Z4 equations (Gundlach et al. 2005): flat space at rest
    /// (frozen gauge) with a small constant Θ and Z_i is a solution of the Z4 system whose linear
    /// evolution is ∂_t Θ = −κ₁(2 + κ₂)Θ, ∂_t Z_i = −κ₁ Z_i (so ∂_t Γ̂^i = −2κ₁ Z̃^i) and
    /// ∂_t K = −3κ₁(1 + κ₂)Θ. CCZ4 and Z4cc must give exactly these rates.
    #[test]
    fn ccz4_damps_the_z4_constraints_at_the_z4_rates() {
        let (th, z) = (1e-6, [2e-6, -1e-6, 3e-6]);
        let (k1, k2) = (0.7, 0.3);
        let d = Z4cDerivs::default();
        let adv = [0.0; Z4C_FIELDS];
        let m = Z4cMatter::default();
        for scheme in [Formulation::Ccz4, Formulation::Z4cc] {
            let p = Z4cParams::default().with_damping(k1, k2).with_gauge(Gauge::frozen()).with_formulation(scheme);
            let mut u = [0.0; Z4C_FIELDS];
            u[Z_CHI] = 1.0;
            u[Z_GT..Z_GT + 6].copy_from_slice(&[1.0, 0.0, 0.0, 1.0, 0.0, 1.0]);
            u[Z_ALPHA] = 1.0;
            u[Z_THETA] = th;
            u[Z_KHAT] = -2.0 * th; // K = K̂ + 2Θ = 0: the slice is flat and at rest
            for i in 0..3 {
                u[Z_GAM + i] = 2.0 * z[i]; // Γ̂ = Γ̃ + 2Z̃ with Γ̃ = 0
            }
            let r = z4c_rhs(&u, &d, &adv, &m, &p);
            let dk = r[Z_KHAT] + 2.0 * r[Z_THETA];
            // linear in the perturbation: compare up to its square
            let tol = 1e-11;
            assert!((r[Z_THETA] + k1 * (2.0 + k2) * th).abs() < tol, "{scheme:?}: dΘ = {:e}", r[Z_THETA]);
            assert!((dk + 3.0 * k1 * (1.0 + k2) * th).abs() < tol, "{scheme:?}: dK = {dk:e}");
            for i in 0..3 {
                assert!((r[Z_GAM + i] + 2.0 * k1 * z[i]).abs() < tol, "{scheme:?}: dΓ̂ = {:e}", r[Z_GAM + i]);
            }
            assert!(r[Z_CHI].abs() < tol && r[Z_GT..Z_GT + 6].iter().chain(&r[Z_AT..Z_AT + 6]).all(|v| v.abs() < tol));
            println!("{scheme:?}: dΘ/Θ = {:.6}, dK/Θ = {:.6}, dZ/Z = {:.6} (Z4: {:.6}, {:.6}, {:.6})",
                r[Z_THETA] / th, dk / th, r[Z_GAM] / (2.0 * z[0]), -k1 * (2.0 + k2), -3.0 * k1 * (1.0 + k2), -k1);
        }
    }

    #[test]
    fn round_trip_is_exact_and_invariants_hold() {
        for x in [[0.1, 0.2, 0.3], [-1.0, 0.5, 2.0], [0.7, -0.4, -0.9]] {
            let (g, k) = metric(x);
            let z = from_adm(&g, &k);
            assert!((det(&z.gamma_t) - 1.0).abs() < 1e-13, "det γ̃ = {}", det(&z.gamma_t));
            let gi = inverse(&z.gamma_t);
            let tr: f64 = (0..3).map(|i| (0..3).map(|j| gi[sym6(i, j)] * z.a_t[sym6(i, j)]).sum::<f64>()).sum();
            assert!(tr.abs() < 1e-14, "tr Ã = {tr}");
            let (g2, k2) = to_adm(&z);
            for c in 0..6 {
                assert!((g2[c] - g[c]).abs() < 1e-14 && (k2[c] - k[c]).abs() < 1e-14);
            }
            // With Θ ≠ 0 the round trip still recovers K (K = K̂ + 2Θ).
            let mut zt = z;
            zt.theta = 0.3;
            zt.k_hat -= 0.6;
            let (_, k3) = to_adm(&zt);
            for c in 0..6 {
                assert!((k3[c] - k[c]).abs() < 1e-14);
            }
        }
    }

    #[test]
    fn inverse_and_pack_helpers() {
        let (g, _) = metric([0.3, -0.2, 0.8]);
        let gi = inverse(&g);
        let (a, b) = (full(&g), full(&gi));
        for i in 0..3 {
            for j in 0..3 {
                let s: f64 = (0..3).map(|k| a[i * 3 + k] * b[k * 3 + j]).sum();
                assert!((s - if i == j { 1.0 } else { 0.0 }).abs() < 1e-14);
            }
        }
        assert_eq!(pack(&full(&g)), g);
    }

    /// Γ̃^i = −∂_j γ̃^ij on the grid converges at 4th order to the reference
    /// computed from the analytic metric with a tiny central-difference step.
    #[test]
    fn conformal_connection_converges() {
        let gt_at = |x: [f64; 3]| {
            let (g, k) = metric(x);
            from_adm(&g, &k).gamma_t
        };
        let reference = |x: [f64; 3]| {
            let e = 1e-4;
            let mut g = [0.0; 3];
            for i in 0..3 {
                for j in 0..3 {
                    let mut xp = x;
                    let mut xm = x;
                    xp[j] += e;
                    xm[j] -= e;
                    g[i] -= (inverse(&gt_at(xp))[sym6(i, j)] - inverse(&gt_at(xm))[sym6(i, j)]) / (2.0 * e);
                }
            }
            g
        };
        let error = |n: usize| {
            let h = 4.0 / (n - 1) as f64;
            let c = |i: usize| (i as f64 - 0.5 * (n as f64 - 1.0)) * h;
            let mut grid = Vec::with_capacity(n * n * n);
            for ix in 0..n {
                for iy in 0..n {
                    for iz in 0..n {
                        grid.push(gt_at([c(ix), c(iy), c(iz)]));
                    }
                }
            }
            let gam = conformal_connection(&grid, n, h);
            let mid = (n - 1) / 2;
            let mut e: f64 = 0.0;
            for (ix, iy, iz) in [(mid, mid, mid), (mid + 2, mid - 3, mid + 1), (3, mid, n - 4)] {
                let r = reference([c(ix), c(iy), c(iz)]);
                let g = gam[(ix * n + iy) * n + iz];
                for i in 0..3 {
                    e = e.max((g[i] - r[i]).abs());
                }
            }
            e
        };
        let (e1, e2) = (error(17), error(33));
        let order = (e1 / e2).log2();
        println!("Γ̃: {e1:.2e} → {e2:.2e}, order {order:.2}");
        assert!(order > 3.5, "order {order:.2}");
    }

    /// The upwind stencil is exact for quartics, converges at 4th order for
    /// both signs of β, and leans the right way (uses u₃ for β > 0 only).
    #[test]
    fn upwind_stencil() {
        let quartic = |x: f64| 1.0 + 2.0 * x - x * x + 0.5 * x.powi(3) - 0.25 * x.powi(4);
        let dq = |x: f64| 2.0 - 2.0 * x + 1.5 * x * x - x.powi(3);
        let (x0, h) = (0.3, 0.1);
        for beta in [0.7, -1.3] {
            let v = advect_upwind4(|k| quartic(x0 + k as f64 * h), beta, h);
            assert!((v - beta * dq(x0)).abs() < 1e-12, "not exact for quartic (β = {beta})");
        }
        let f = |x: f64| (1.3 * x).sin();
        for beta in [1.0, -1.0] {
            let err = |h: f64| (advect_upwind4(|k| f(x0 + k as f64 * h), beta, h) - beta * 1.3 * (1.3 * x0).cos()).abs();
            let order = (err(0.1) / err(0.05)).log2();
            assert!(order > 3.8, "β = {beta}: order {order:.2}");
        }
        // Direction: perturbing u(3) affects β > 0 only; u(−3) affects β < 0 only.
        let spike = |at: isize| move |k: isize| if k == at { 1.0 } else { 0.0 };
        assert!(advect_upwind4(spike(3), 1.0, 1.0) != 0.0 && advect_upwind4(spike(3), -1.0, 1.0) == 0.0);
        assert!(advect_upwind4(spike(-3), -1.0, 1.0) != 0.0 && advect_upwind4(spike(-3), 1.0, 1.0) == 0.0);
    }

    /// The conformal Ricci tensor equals the Ricci tensor of the full metric
    /// γ = γ̃/χ, computed independently from its Christoffel symbols. All
    /// derivatives are central differences of the analytic fields (step e for
    /// first derivatives, nested for second), accurate to ~1e-7.
    #[test]
    fn conformal_ricci_matches_direct_ricci() {
        let e = 1e-3;
        let gamma = |x: [f64; 3]| metric(x).0;
        let z = |x: [f64; 3]| from_adm(&gamma(x), &metric(x).1);
        let shift = |x: [f64; 3], k: usize, d: f64| {
            let mut y = x;
            y[k] += d;
            y
        };
        // ∂_k of a vector-valued function, 4th-order central
        let d1 = |f: &dyn Fn([f64; 3]) -> Vec<f64>, x: [f64; 3], k: usize| -> Vec<f64> {
            let (p2, p1, m1, m2) = (f(shift(x, k, 2.0 * e)), f(shift(x, k, e)), f(shift(x, k, -e)), f(shift(x, k, -2.0 * e)));
            (0..p1.len()).map(|c| (-p2[c] + 8.0 * p1[c] - 8.0 * m1[c] + m2[c]) / (12.0 * e)).collect()
        };
        // Direct: Γ^k_ij of γ, then R_ij = ∂_kΓ^k_ij − ∂_jΓ^k_ik + Γ^k_kl Γ^l_ij − Γ^k_jl Γ^l_ik
        let christoffel = |x: [f64; 3]| -> Vec<f64> {
            let g = gamma(x);
            let gi = inverse(&g);
            let dg: Vec<Vec<f64>> = (0..3).map(|k| d1(&|y| gamma(y).to_vec(), x, k)).collect();
            let mut out = vec![0.0; 27];
            for k in 0..3 {
                for i in 0..3 {
                    for j in 0..3 {
                        let mut s = 0.0;
                        for l in 0..3 {
                            s += gi[sym6(k, l)] * (dg[i][sym6(l, j)] + dg[j][sym6(l, i)] - dg[l][sym6(i, j)]);
                        }
                        out[k * 9 + i * 3 + j] = 0.5 * s;
                    }
                }
            }
            out
        };
        for x in [[0.2, -0.3, 0.5], [1.1, 0.4, -0.7]] {
            let ch = christoffel(x);
            let dch: Vec<Vec<f64>> = (0..3).map(|k| d1(&christoffel, x, k)).collect();
            let c = |k: usize, i: usize, j: usize| ch[k * 9 + i * 3 + j];
            let mut direct = [0.0; 6];
            for (n, &(i, j)) in SYM6.iter().enumerate() {
                let mut r = 0.0;
                for k in 0..3 {
                    r += dch[k][k * 9 + i * 3 + j] - dch[j][k * 9 + i * 3 + k];
                    for l in 0..3 {
                        r += c(k, k, l) * c(l, i, j) - c(k, j, l) * c(l, i, k);
                    }
                }
                direct[n] = r;
            }
            // Conformal: derivatives of χ, γ̃, Γ̃ (Γ̃^i = −∂_j γ̃^ij, so the
            // constraint holds exactly).
            let chi_f = |y: [f64; 3]| vec![z(y).chi];
            let gt_f = |y: [f64; 3]| z(y).gamma_t.to_vec();
            let gam_f = |y: [f64; 3]| -> Vec<f64> {
                let mut g = vec![0.0; 3];
                for j in 0..3 {
                    let dinv = d1(&|w| inverse(&z(w).gamma_t).to_vec(), y, j);
                    for i in 0..3 {
                        g[i] -= dinv[sym6(i, j)];
                    }
                }
                g
            };
            let zc = z(x);
            let dchi_v: Vec<f64> = (0..3).map(|k| d1(&chi_f, x, k)[0]).collect();
            let mut ddchi = [0.0; 9];
            for k in 0..3 {
                for l in 0..3 {
                    ddchi[k * 3 + l] = d1(&|y| vec![d1(&chi_f, y, l)[0]], x, k)[0];
                }
            }
            let mut dgt = [[0.0; 6]; 3];
            let mut ddgt = [[0.0; 6]; 9];
            for k in 0..3 {
                let v = d1(&gt_f, x, k);
                dgt[k].copy_from_slice(&v);
                for l in 0..3 {
                    let w = d1(&|y| d1(&gt_f, y, l), x, k);
                    ddgt[k * 3 + l].copy_from_slice(&w);
                }
            }
            let gam_v = gam_f(x);
            let gam = [gam_v[0], gam_v[1], gam_v[2]];
            let mut dgam = [[0.0; 3]; 3];
            for j in 0..3 {
                let v = d1(&gam_f, x, j);
                dgam[j] = [v[0], v[1], v[2]];
            }
            let dchi = [dchi_v[0], dchi_v[1], dchi_v[2]];
            let conformal = ricci_conformal(zc.chi, &dchi, &ddchi, &zc.gamma_t, &dgt, &ddgt, &gam, &dgam);
            let scale = direct.iter().fold(0.0f64, |m, v| m.max(v.abs()));
            for c in 0..6 {
                println!("R[{c}]: direct {:+.9} conformal {:+.9}", direct[c], conformal[c]);
                assert!((direct[c] - conformal[c]).abs() < 1e-6 * scale.max(1.0), "component {c}");
            }
        }
    }

    /// Smooth lapse and shift for the consistency test.
    fn gauge(x: [f64; 3]) -> (f64, [f64; 3]) {
        (1.0 + 0.1 * (0.6 * x[0]).cos() * (0.3 * x[2]).sin(), [0.05 * x[1].sin(), -0.04 * (0.5 * x[0]).cos(), 0.03 * (0.7 * x[2] + x[1]).sin()])
    }

    /// Exact identity check of [`z4c_rhs`] against ADM at an instant where
    /// Θ = 0 and Γ̃^i = Γ̃^i_d (Z = 0), with κ₁ = 0, frozen gauge rates
    /// ignored, vacuum. The test fields violate the constraints, so every
    /// term is exercised:
    /// - χ̇, γ̃̇_ij, Ã̇_ij equal the chain-rule ADM rates;
    /// - K̂̇ + 2Θ̇ equals K̇ = γ^ij K̇_ij − K^ij γ̇_ij;
    /// - Θ̇ = ½ α H with H = R + K² − K_ij K^ij;
    /// - Γ̃̇^i = −∂_j(γ̃̇^ij) + 2α γ̃^ij M_j, M_j = D_k K^k_j − ∂_j K.
    ///
    /// BSSN (`Formulation::Bssn`, roadmap 2g-b) is checked at the same instant against the same ADM rates: χ̇, γ̃̇_ij,
    /// Ã̇_ij and Γ̃̇^i as above, K̇ = γ^ij K̇_ij − K^ij γ̇_ij − αH (the Hamiltonian constraint substituted, as in the
    /// BSSN equation for K) and Θ̇ = 0.
    #[test]
    fn z4c_rhs_consistent_with_adm() {
        let e = 1e-3;
        let shift = |x: [f64; 3], k: usize, dd: f64| {
            let mut y = x;
            y[k] += dd;
            y
        };
        let d1 = |f: &dyn Fn([f64; 3]) -> Vec<f64>, x: [f64; 3], k: usize| -> Vec<f64> {
            let (p2, p1, m1, m2) = (f(shift(x, k, 2.0 * e)), f(shift(x, k, e)), f(shift(x, k, -e)), f(shift(x, k, -2.0 * e)));
            (0..p1.len()).map(|c| (-p2[c] + 8.0 * p1[c] - 8.0 * m1[c] + m2[c]) / (12.0 * e)).collect()
        };
        let gamma = |x: [f64; 3]| metric(x).0;
        let kij = |x: [f64; 3]| metric(x).1;

        // ---------- ADM side ----------
        let christoffel = |x: [f64; 3]| -> Vec<f64> {
            let gi = inverse(&gamma(x));
            let dg: Vec<Vec<f64>> = (0..3).map(|k| d1(&|y| gamma(y).to_vec(), x, k)).collect();
            let mut out = vec![0.0; 27];
            for k in 0..3 {
                for i in 0..3 {
                    for j in 0..3 {
                        out[k * 9 + i * 3 + j] =
                            0.5 * (0..3).map(|l| gi[sym6(k, l)] * (dg[i][sym6(l, j)] + dg[j][sym6(l, i)] - dg[l][sym6(i, j)])).sum::<f64>();
                    }
                }
            }
            out
        };
        // ADM rates (γ̇, K̇) at x, vacuum, frozen gauge
        let adm_rates = |x: [f64; 3]| -> ([f64; 6], [f64; 6]) {
            let (g, k) = (gamma(x), kij(x));
            let gi = inverse(&g);
            let (alpha, beta) = gauge(x);
            let ch = christoffel(x);
            let dch: Vec<Vec<f64>> = (0..3).map(|kk| d1(&christoffel, x, kk)).collect();
            let c = |a: usize, i: usize, j: usize| ch[a * 9 + i * 3 + j];
            let dg: Vec<Vec<f64>> = (0..3).map(|kk| d1(&|y| gamma(y).to_vec(), x, kk)).collect();
            let dk: Vec<Vec<f64>> = (0..3).map(|kk| d1(&|y| kij(y).to_vec(), x, kk)).collect();
            let dal: Vec<f64> = (0..3).map(|kk| d1(&|y| vec![gauge(y).0], x, kk)[0]).collect();
            let mut ddal = [[0.0; 3]; 3];
            for i in 0..3 {
                for j in 0..3 {
                    ddal[i][j] = d1(&|y| vec![d1(&|w| vec![gauge(w).0], y, j)[0]], x, i)[0];
                }
            }
            let db: Vec<Vec<f64>> = (0..3).map(|kk| d1(&|y| gauge(y).1.to_vec(), x, kk)).collect(); // db[j][i] = ∂_j β^i
            let ktr: f64 = (0..3).map(|i| (0..3).map(|j| gi[sym6(i, j)] * k[sym6(i, j)]).sum::<f64>()).sum();
            let mut kmix = [[0.0; 3]; 3];
            for a in 0..3 {
                for b in 0..3 {
                    kmix[a][b] = (0..3).map(|l| gi[sym6(a, l)] * k[sym6(l, b)]).sum();
                }
            }
            let mut gdot = [0.0; 6];
            let mut kdot = [0.0; 6];
            for (n, &(i, j)) in SYM6.iter().enumerate() {
                let adv_g: f64 = (0..3).map(|l| beta[l] * dg[l][n]).sum();
                let adv_k: f64 = (0..3).map(|l| beta[l] * dk[l][n]).sum();
                let lie_g: f64 = (0..3).map(|l| g[sym6(i, l)] * db[j][l] + g[sym6(j, l)] * db[i][l]).sum();
                let lie_k: f64 = (0..3).map(|l| k[sym6(i, l)] * db[j][l] + k[sym6(l, j)] * db[i][l]).sum();
                gdot[n] = -2.0 * alpha * k[n] + adv_g + lie_g;
                let mut ric = 0.0;
                for a in 0..3 {
                    ric += dch[a][a * 9 + i * 3 + j] - dch[j][a * 9 + i * 3 + a];
                    for l in 0..3 {
                        ric += c(a, a, l) * c(l, i, j) - c(a, j, l) * c(l, i, a);
                    }
                }
                let dd = ddal[i][j] - (0..3).map(|a| c(a, i, j) * dal[a]).sum::<f64>();
                let kk: f64 = (0..3).map(|a| k[sym6(i, a)] * kmix[a][j]).sum();
                kdot[n] = -dd + alpha * (ric + ktr * k[n] - 2.0 * kk) + adv_k + lie_k;
            }
            (gdot, kdot)
        };

        // Chain rule: ADM rates → Z4c rates of (χ, γ̃, K, Ã)
        let z4c_from_adm_rates = |x: [f64; 3]| -> (f64, [f64; 6], f64, [f64; 6]) {
            let (g, k) = (gamma(x), kij(x));
            let gi = inverse(&g);
            let (gdot, kdot) = adm_rates(x);
            let z = from_adm(&g, &k);
            let tr = |a: &[f64; 6], b: &[f64; 6]| -> f64 { (0..3).map(|i| (0..3).map(|j| a[sym6(i, j)] * b[sym6(i, j)]).sum::<f64>()).sum() };
            let chidot = -z.chi / 3.0 * tr(&gi, &gdot);
            let mut kup = [0.0; 6];
            for (n, &(i, j)) in SYM6.iter().enumerate() {
                kup[n] = (0..3).map(|a| (0..3).map(|b| gi[sym6(i, a)] * k[sym6(a, b)] * gi[sym6(b, j)]).sum::<f64>()).sum();
            }
            let ktr = tr(&gi, &k);
            let ktrdot = tr(&gi, &kdot) - tr(&kup, &gdot);
            let mut gtdot = [0.0; 6];
            let mut atdot = [0.0; 6];
            for n in 0..6 {
                gtdot[n] = chidot * g[n] + z.chi * gdot[n];
                atdot[n] = chidot * (k[n] - g[n] * ktr / 3.0) + z.chi * (kdot[n] - gdot[n] * ktr / 3.0 - g[n] * ktrdot / 3.0);
            }
            (chidot, gtdot, ktrdot, atdot)
        };

        // ---------- Z4c side ----------
        let zfields = |x: [f64; 3]| -> Vec<f64> {
            let z = from_adm(&gamma(x), &kij(x));
            let (alpha, beta) = gauge(x);
            let mut u = vec![0.0; Z4C_FIELDS];
            u[Z_CHI] = z.chi;
            u[Z_GT..Z_GT + 6].copy_from_slice(&z.gamma_t);
            u[Z_KHAT] = z.k_hat;
            u[Z_AT..Z_AT + 6].copy_from_slice(&z.a_t);
            u[Z_THETA] = 0.0;
            // Γ̃^i = −∂_j γ̃^ij (constraint satisfied)
            for j in 0..3 {
                let dinv = d1(&|w| inverse(&from_adm(&gamma(w), &kij(w)).gamma_t).to_vec(), x, j);
                for i in 0..3 {
                    u[Z_GAM + i] -= dinv[sym6(i, j)];
                }
            }
            u[Z_ALPHA] = alpha;
            u[Z_BETA..Z_BETA + 3].copy_from_slice(&beta);
            u
        };
        let x = [0.4, -0.2, 0.6];
        let uv = zfields(x);
        let mut u = [0.0; Z4C_FIELDS];
        u.copy_from_slice(&uv);
        let du: Vec<Vec<f64>> = (0..3).map(|k| d1(&zfields, x, k)).collect(); // du[k][f] = ∂_k u_f
        let mut ddu = vec![vec![0.0; Z4C_FIELDS]; 9];
        for k in 0..3 {
            for l in 0..3 {
                ddu[k * 3 + l] = d1(&|y| d1(&zfields, y, l), x, k);
            }
        }
        let mut dv = Z4cDerivs::default();
        for k in 0..3 {
            dv.dchi[k] = du[k][Z_CHI];
            dv.dkhat[k] = du[k][Z_KHAT];
            dv.dtheta[k] = du[k][Z_THETA];
            dv.dalpha[k] = du[k][Z_ALPHA];
            for c in 0..6 {
                dv.dgt[k][c] = du[k][Z_GT + c];
            }
            for i in 0..3 {
                dv.dgam[k][i] = du[k][Z_GAM + i];
                dv.dbeta[k][i] = du[k][Z_BETA + i];
            }
            for l in 0..3 {
                dv.ddchi[k * 3 + l] = ddu[k * 3 + l][Z_CHI];
                dv.ddalpha[k * 3 + l] = ddu[k * 3 + l][Z_ALPHA];
                for c in 0..6 {
                    dv.ddgt[k * 3 + l][c] = ddu[k * 3 + l][Z_GT + c];
                }
                for i in 0..3 {
                    dv.ddbeta[k * 3 + l][i] = ddu[k * 3 + l][Z_BETA + i];
                }
            }
        }
        let mut adv = [0.0; Z4C_FIELDS];
        for f in 0..Z4C_FIELDS {
            adv[f] = (0..3).map(|k| u[Z_BETA + k] * du[k][f]).sum();
        }
        let params = Z4cParams { formulation: Formulation::Z4c, damping: Damping::NONE, gauge: Gauge::frozen(), ko_shift_weight: 0.0, impose_algebraic_constraints: false, ricci_gamma: RicciGamma::Evolved, dissipation_weight: DissipationWeight::One };
        let rz = z4c_rhs(&u, &dv, &adv, &Z4cMatter::default(), &params);
        let rb = z4c_rhs(&u, &dv, &adv, &Z4cMatter::default(), &params.with_formulation(Formulation::Bssn));

        let (chidot, gtdot, ktrdot, atdot) = z4c_from_adm_rates(x);
        let close = |a: f64, b: f64, what: &str| {
            println!("{what}: Z4c {a:+.9}  ADM {b:+.9}");
            assert!((a - b).abs() < 1e-6 * (1.0 + b.abs()), "{what}");
        };
        for r in [&rz, &rb] {
            close(r[Z_CHI], chidot, "χ̇");
            for c in 0..6 {
                close(r[Z_GT + c], gtdot[c], "γ̃̇");
                close(r[Z_AT + c], atdot[c], "Ã̇");
            }
        }
        close(rz[Z_KHAT] + 2.0 * rz[Z_THETA], ktrdot, "K̂̇ + 2Θ̇");

        // Θ̇ = ½ α H
        let (g, k) = (gamma(x), kij(x));
        let gi = inverse(&g);
        let ch = christoffel(x);
        let dch: Vec<Vec<f64>> = (0..3).map(|kk| d1(&christoffel, x, kk)).collect();
        let c = |a: usize, i: usize, j: usize| ch[a * 9 + i * 3 + j];
        let mut rs = 0.0;
        for i in 0..3 {
            for j in 0..3 {
                let mut ric = 0.0;
                for a in 0..3 {
                    ric += dch[a][a * 9 + i * 3 + j] - dch[j][a * 9 + i * 3 + a];
                    for l in 0..3 {
                        ric += c(a, a, l) * c(l, i, j) - c(a, j, l) * c(l, i, a);
                    }
                }
                rs += gi[sym6(i, j)] * ric;
            }
        }
        let ktr: f64 = (0..3).map(|i| (0..3).map(|j| gi[sym6(i, j)] * k[sym6(i, j)]).sum::<f64>()).sum();
        let kk: f64 = (0..3)
            .map(|i| (0..3).map(|j| (0..3).map(|a| (0..3).map(|b| gi[sym6(i, a)] * gi[sym6(j, b)] * k[sym6(a, b)] * k[sym6(i, j)]).sum::<f64>()).sum::<f64>()).sum::<f64>())
            .sum();
        let alpha = gauge(x).0;
        close(rz[Z_THETA], 0.5 * alpha * (rs + ktr * ktr - kk), "Θ̇ = αH/2");
        close(rb[Z_KHAT], ktrdot - alpha * (rs + ktr * ktr - kk), "BSSN: K̇ = (ADM K̇) − αH");
        assert_eq!(rb[Z_THETA], 0.0, "BSSN: Θ̇");

        // Γ̃̇^i = −∂_j(γ̃̇^ij) + 2α γ̃^ij M_j
        let gt_up_dot = |y: [f64; 3]| -> Vec<f64> {
            let gti = inverse(&from_adm(&gamma(y), &kij(y)).gamma_t);
            let (_, gtd, _, _) = z4c_from_adm_rates(y);
            let mut out = vec![0.0; 6];
            for (n, &(i, j)) in SYM6.iter().enumerate() {
                out[n] = -(0..3).map(|a| (0..3).map(|b| gti[sym6(i, a)] * gtd[sym6(a, b)] * gti[sym6(b, j)]).sum::<f64>()).sum::<f64>();
            }
            out
        };
        let dgud: Vec<Vec<f64>> = (0..3).map(|j| d1(&gt_up_dot, x, j)).collect();
        // M_j = ∂_k K^k_j + Γ^k_kl K^l_j − Γ^l_kj K^k_l − ∂_j K
        let kmix_f = |y: [f64; 3]| -> Vec<f64> {
            let (gg, kk2) = (gamma(y), kij(y));
            let gii = inverse(&gg);
            (0..9).map(|n| { let (a, b) = (n / 3, n % 3); (0..3).map(|l| gii[sym6(a, l)] * kk2[sym6(l, b)]).sum::<f64>() }).collect()
        };
        let km = kmix_f(x);
        let dkm: Vec<Vec<f64>> = (0..3).map(|kk2| d1(&kmix_f, x, kk2)).collect();
        let dktr: Vec<f64> = (0..3).map(|j| dkm[j][0] + dkm[j][4] + dkm[j][8]).collect();
        let mut mom = [0.0; 3];
        for j in 0..3 {
            let mut v = 0.0;
            for a in 0..3 {
                v += dkm[a][a * 3 + j];
                for l in 0..3 {
                    v += c(a, a, l) * km[l * 3 + j] - c(l, a, j) * km[a * 3 + l];
                }
            }
            mom[j] = v - dktr[j];
        }
        let gti = inverse(&from_adm(&g, &k).gamma_t);
        for i in 0..3 {
            let div: f64 = (0..3).map(|j| dgud[j][sym6(i, j)]).sum();
            let expected = -div + 2.0 * alpha * (0..3).map(|j| gti[sym6(i, j)] * mom[j]).sum::<f64>();
            close(rz[Z_GAM + i], expected, "Γ̃̇");
            close(rb[Z_GAM + i], expected, "BSSN: Γ̃̇");
        }
    }
}
