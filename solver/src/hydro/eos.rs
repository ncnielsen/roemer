//! Equations of state for the relativistic fluid: the Γ-law ideal gas p = (Γ − 1)ρε, nuclear tables
//! ([`tabulated`]), and piecewise polytropes with a thermal Γ-law part, the standard of binary-neutron-star merger
//! benchmarks.
//!
//! **Piecewise polytropes** (Read, Lackey, Owen & Friedman 2009, Phys. Rev. D 79, 124032, arXiv:0812.2163, sec.
//! III). On density intervals ρ_{i−1} ≤ ρ ≤ ρ_i the cold pressure is p(ρ) = K_i ρ^Γ_i (their eq. 5); the K_i follow
//! from continuity of the pressure, K_{i+1} = p(ρ_i)/ρ_i^Γ_{i+1} (eq. 11). The first law at zero temperature fixes the
//! specific internal energy, ε(ρ) = a_i + K_i/(Γ_i − 1) ρ^(Γ_i − 1) (eq. 8 with e = ε/ρ − 1), continuous with
//! a_i = ε(ρ_{i−1}) − K_i/(Γ_i − 1) ρ_{i−1}^(Γ_i − 1) (eq. 7, written for the specific energy) and a_0 = 0
//! (ε → 0 as ρ → 0, their eq. 3–4).
//!
//! **Thermal part.** Shock heating is carried by an ideal-gas part on top of the cold curve:
//! p(ρ, ε) = p_cold(ρ) + (Γ_th − 1) ρ (ε − ε_cold(ρ)), the form used for the CoRe database's piecewise-polytropic
//! runs (Bernuzzi & Dietrich 2016 used Γ_th = 1.75). The thermal energy ε − ε_cold is not allowed to become negative
//! (a state below the cold curve has the cold pressure), so the pressure never falls under the cold pressure.
//!
//! For the fluid's equations the EOS gives p(ρ, ε), ε(ρ, p), the enthalpy h = 1 + ε + p/ρ and the sound speed
//! c_s² h = χ + (p/ρ²) κ with χ = ∂p/∂ρ|_ε and κ = ∂p/∂ε|_ρ; in the primitive recovery the derivative of the
//! residual P(ρ(p), ε(p)) − p is v² c_s² − 1 for any EOS (with ∂ρ/∂p = v²/h and ∂ε/∂p = p v²/(ρ² h) along the
//! recovery's curve; Aloy, Ibáñez, Martí & Müller 1999, ApJS 122, 151).
//!
//! **The same arithmetic on the GPU.** The powers ρ^Γ are evaluated by [`pow`], written here with additions,
//! multiplications, divisions and bit operations only (a logarithm by the atanh series, an exponential by its Taylor
//! series after range reduction), so that the GPU's device function of the same operations (`gpu/src/eos.cu`) gives
//! the same bits; the library pow functions of the processor and the GPU differ in the last bits. Its relative
//! error is below 10⁻¹³ (the rounding of y ln x; tested against `f64::powf`).
//!
//! **Units.** The fits of Read et al. are in cgs (K_i such that K_i ρ^Γ_i is p/c² in g/cm³, ρ in g/cm³); the
//! fluid works in G = c = M_sun = 1, where a density is measured in M_sun/(G M_sun/c²)³ = 6.176 × 10¹⁷ g/cm³
//! ([`DENSITY_UNIT_CGS`]).

/// Equation of state p = (Γ − 1) ρ₀ ε, the ideal gas.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GammaLaw {
    pub gamma: f64,
}

impl GammaLaw {
    /// The Γ-law of index `gamma`.
    pub fn new(gamma: f64) -> Self {
        Self { gamma }
    }
}

#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub mod isentrope;
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub mod tabulated;

/// Largest number of polytropic pieces (the SLy crust's four and three in the core: seven).
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const MAX_PIECES: usize = 8;

/// c in cm/s.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const C_CGS: f64 = 2.99792458e10;
/// G in cm³ g⁻¹ s⁻² (CODATA 2018).
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const G_CGS: f64 = 6.67430e-8;
/// G M_sun in cm³/s² (IAU 2015 Resolution B3, the nominal solar mass parameter).
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const GM_SUN_CGS: f64 = 1.3271244e26;
/// The solar mass in g: G M_sun / G.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const M_SUN_CGS: f64 = GM_SUN_CGS / G_CGS;
/// The unit of length, G M_sun/c², in cm (1.4766 km).
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const LENGTH_UNIT_CGS: f64 = GM_SUN_CGS / (C_CGS * C_CGS);
/// The unit of (rest-mass and energy) density, M_sun / (G M_sun/c²)³, in g/cm³.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const DENSITY_UNIT_CGS: f64 = M_SUN_CGS / (LENGTH_UNIT_CGS * LENGTH_UNIT_CGS * LENGTH_UNIT_CGS);

/// ln 2 split in two (fdlibm): the high part has 32 significant bits, so k · LN2_HI is exact.
const LN2_HI: f64 = 0.693_147_180_369_123_8;
const LN2_LO: f64 = 1.908_214_929_270_587_7e-10;
const INV_LN2: f64 = std::f64::consts::LOG2_E;
const SQRT2: f64 = std::f64::consts::SQRT_2;
/// The smallest positive normal double.
const MIN_NORMAL: f64 = 2.225_073_858_507_201_4e-308;

/// ln x for a positive normal x, with the operations of `eos_ln` in `gpu/src/eos.cu`.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn ln(x: f64) -> f64 {
    let bits = x.to_bits();
    let mut e = ((bits >> 52) & 0x7ff) as i64 - 1023;
    let mut m = f64::from_bits((bits & 0x000f_ffff_ffff_ffff) | 0x3ff0_0000_0000_0000);
    if m > SQRT2 {
        m *= 0.5;
        e += 1;
    }
    // ln m = 2 atanh s = 2 (s + s³/3 + s⁵/5 + …), s = (m − 1)/(m + 1), |s| ≤ 0.172: to s²⁵ the rest is below 10⁻¹⁹
    let s = (m - 1.0) / (m + 1.0);
    let t = s * s;
    let mut poly = 1.0 / 25.0;
    let mut k = 11;
    while k >= 0 {
        poly = poly * t + 1.0 / (2 * k + 1) as f64;
        k -= 1;
    }
    let ef = e as f64;
    ef * LN2_HI + (2.0 * s * poly + ef * LN2_LO)
}

/// e^y, with the operations of `eos_exp` in `gpu/src/eos.cu`: y = k ln 2 + r with |r| ≤ ½ ln 2, e^r by its Taylor
/// series to r¹⁷ (the rest below 10⁻²⁰), times 2^k built from its bits.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn exp(y: f64) -> f64 {
    if y < -708.0 {
        return 0.0;
    }
    if y > 709.0 {
        return f64::INFINITY;
    }
    let k = (y * INV_LN2).round();
    let r = (y - k * LN2_HI) - k * LN2_LO;
    let mut acc = 1.0;
    let mut i = 17;
    while i >= 1 {
        acc = 1.0 + r * acc / i as f64;
        i -= 1;
    }
    acc * f64::from_bits(((k as i64 + 1023) as u64) << 52)
}

/// x^y for x ≥ 0 (0 for x below the smallest normal double), with the operations of `eos_pow` in `gpu/src/eos.cu`.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn pow(x: f64, y: f64) -> f64 {
    if x < MIN_NORMAL {
        return 0.0;
    }
    exp(y * ln(x))
}

/// A cold piecewise-polytropic EOS (G = c = M_sun = 1): `n` pieces, piece i with p = k[i] ρ^gamma[i] and
/// ε = a[i] + p/((gamma[i] − 1) ρ), between the dividing densities rho[i − 1] and rho[i].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PiecewisePolytrope {
    pub n: usize,
    /// Dividing densities, increasing (the first n − 1 used).
    pub rho: [f64; MAX_PIECES - 1],
    pub k: [f64; MAX_PIECES],
    pub gamma: [f64; MAX_PIECES],
    pub a: [f64; MAX_PIECES],
    /// The pressures at the dividing densities (for the density of a pressure).
    pub p_div: [f64; MAX_PIECES - 1],
}

/// The SLy crust of Read et al. 2009, their Table II: (K_i in cgs, p/c² in g/cm³; Γ_i; upper dividing density in
/// g/cm³). The last piece ends where it meets the core's first piece.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const SLY_CRUST: [(f64, f64, f64); 4] = [
    (6.80110e-09, 1.58425, 2.44034e+07),
    (1.06186e-06, 1.28733, 3.78358e+11),
    (5.32697e+01, 0.62223, 2.62780e+12),
    (3.99874e-08, 1.35692, f64::NAN),
];

/// The fixed dividing densities of the core in the fits of Read et al. 2009 (sec. IV): ρ₁ = 10^14.7 and
/// ρ₂ = 10^15.0 g/cm³.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const READ_RHO1_CGS: f64 = 5.011_872_336_272_715e14;
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const READ_RHO2_CGS: f64 = 1.0e15;

/// One core fit of Read et al. 2009, Table III, and the table's maximum mass and radius of a 1.4 M_sun star for the
/// tabulated EOS with the per-cent difference of the fit (their columns M_max, %, R_1.4, %).
#[derive(Clone, Copy, Debug)]
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub struct ReadFit {
    pub name: &'static str,
    /// log₁₀(p₁ / dyne cm⁻²) at ρ₁ = 10^14.7 g/cm³.
    pub log_p1: f64,
    pub gammas: [f64; 3],
    pub m_max: f64,
    pub m_max_fit_pc: f64,
    pub r14_km: f64,
    pub r14_fit_pc: f64,
}

/// The built-in core fits (Read et al. 2009, Table III).
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const READ_FITS: [ReadFit; 10] = [
    ReadFit { name: "sly", log_p1: 34.384, gammas: [3.005, 2.988, 2.851], m_max: 2.049, m_max_fit_pc: 0.02, r14_km: 11.736, r14_fit_pc: -0.21 },
    ReadFit { name: "apr4", log_p1: 34.269, gammas: [2.830, 3.445, 3.348], m_max: 2.213, m_max_fit_pc: -1.08, r14_km: 11.428, r14_fit_pc: -0.90 },
    ReadFit { name: "fps", log_p1: 34.283, gammas: [2.985, 2.863, 2.600], m_max: 1.799, m_max_fit_pc: -0.03, r14_km: 10.850, r14_fit_pc: 0.12 },
    ReadFit { name: "wff1", log_p1: 34.031, gammas: [2.519, 3.791, 3.660], m_max: 2.133, m_max_fit_pc: -0.29, r14_km: 10.414, r14_fit_pc: 0.02 },
    ReadFit { name: "eng", log_p1: 34.437, gammas: [3.514, 3.130, 3.168], m_max: 2.240, m_max_fit_pc: -0.05, r14_km: 12.059, r14_fit_pc: -0.69 },
    ReadFit { name: "mpa1", log_p1: 34.495, gammas: [3.446, 3.572, 2.887], m_max: 2.461, m_max_fit_pc: -0.16, r14_km: 12.473, r14_fit_pc: -0.26 },
    ReadFit { name: "ms1", log_p1: 34.858, gammas: [3.224, 3.033, 1.325], m_max: 2.767, m_max_fit_pc: -0.54, r14_km: 14.918, r14_fit_pc: 0.06 },
    ReadFit { name: "ms1b", log_p1: 34.855, gammas: [3.456, 3.011, 1.425], m_max: 2.776, m_max_fit_pc: -1.03, r14_km: 14.583, r14_fit_pc: -0.32 },
    ReadFit { name: "h4", log_p1: 34.669, gammas: [2.909, 2.246, 2.144], m_max: 2.032, m_max_fit_pc: -0.85, r14_km: 13.774, r14_fit_pc: 1.34 },
    ReadFit { name: "alf2", log_p1: 34.616, gammas: [4.070, 2.411, 1.890], m_max: 2.086, m_max_fit_pc: -5.26, r14_km: 13.188, r14_fit_pc: -3.66 },
];

/// The names that `[fluid.eos] name` accepts.
pub fn builtin_names() -> Vec<&'static str> {
    let mut v: Vec<&str> = READ_FITS.iter().map(|f| f.name).collect();
    v.push("gamma2");
    v
}

impl PiecewisePolytrope {
    /// Pieces with indices `gammas` (at least one, at most [`MAX_PIECES`]), the first with coefficient `k0`, divided at
    /// the increasing densities `densities` (one fewer than the indices); the other K_i by continuity of the pressure
    /// and the a_i by continuity of ε (a_0 = 0). G = c = M_sun = 1.
    pub fn new(k0: f64, gammas: &[f64], densities: &[f64]) -> crate::Result<Self> {
        Self::new_s(k0, gammas, densities).map_err(crate::Error::eos)
    }

    fn new_s(k0: f64, gammas: &[f64], densities: &[f64]) -> Result<Self, String> {
        let n = gammas.len();
        if n == 0 || n > MAX_PIECES || densities.len() + 1 != n {
            return Err(format!("a piecewise polytrope needs 1 to {MAX_PIECES} indices and one dividing density fewer (got {} and {})", n, densities.len()));
        }
        if !(k0 > 0.0 && k0.is_finite()) || gammas.iter().any(|g| !(*g > 1.0 || (*g > 0.0 && n > 1)) || !g.is_finite()) {
            return Err(format!("a piecewise polytrope needs k0 > 0 and indices > 0, the first piece's index > 1 when it is the only one (got k0 = {k0}, gammas = {gammas:?})"));
        }
        if densities.iter().any(|d| !(*d > 0.0 && d.is_finite())) || densities.windows(2).any(|w| w[1] <= w[0]) {
            return Err(format!("the dividing densities must be positive and increasing (got {densities:?})"));
        }
        if gammas.iter().any(|g| (*g - 1.0).abs() < 1e-12) {
            return Err("an index of exactly 1 has a logarithmic energy: not available".into());
        }
        let mut s = Self { n, rho: [0.0; MAX_PIECES - 1], k: [0.0; MAX_PIECES], gamma: [0.0; MAX_PIECES], a: [0.0; MAX_PIECES], p_div: [0.0; MAX_PIECES - 1] };
        s.gamma[..n].copy_from_slice(gammas);
        s.rho[..n - 1].copy_from_slice(densities);
        s.k[0] = k0;
        for i in 0..n - 1 {
            let r = s.rho[i];
            let p = s.k[i] * pow(r, s.gamma[i]);
            s.p_div[i] = p;
            s.k[i + 1] = p / pow(r, s.gamma[i + 1]);
            // ε continuous at ρ_i: a_{i+1} + p/((Γ_{i+1} − 1)ρ) = a_i + p/((Γ_i − 1)ρ)
            s.a[i + 1] = s.a[i] + p / ((s.gamma[i] - 1.0) * r) - p / ((s.gamma[i + 1] - 1.0) * r);
        }
        Ok(s)
    }

    /// The SLy crust of Read et al. (Table II) joined to a three-piece core with log₁₀(p₁ / dyne cm⁻²) at ρ₁ =
    /// 10^14.7 g/cm³ and indices Γ₁, Γ₂, Γ₃ (dividing density ρ₂ = 10^15 g/cm³), as in their sec. IV: the core's first
    /// piece extended to lower densities until it meets the crust. Converted to G = c = M_sun = 1.
    pub fn read_fit(log_p1: f64, g1: f64, g2: f64, g3: f64) -> crate::Result<Self> {
        Self::read_fit_s(log_p1, g1, g2, g3).map_err(crate::Error::eos)
    }

    fn read_fit_s(log_p1: f64, g1: f64, g2: f64, g3: f64) -> Result<Self, String> {
        // the core's first piece in cgs: K₁ = (p₁/c²)/ρ₁^Γ₁
        let p1 = 10f64.powf(log_p1) / (C_CGS * C_CGS);
        let k1 = p1 / READ_RHO1_CGS.powf(g1);
        // the crust's coefficients by continuity from its first K (Table II gives all four to six digits)
        let mut kc = [SLY_CRUST[0].0, 0.0, 0.0, 0.0];
        for i in 0..3 {
            let r = SLY_CRUST[i].2;
            kc[i + 1] = kc[i] * r.powf(SLY_CRUST[i].1) / r.powf(SLY_CRUST[i + 1].1);
        }
        let (k4, g4) = (kc[3], SLY_CRUST[3].1);
        // K₄ ρ₀^Γ₄ = K₁ ρ₀^Γ₁
        let rho0 = (k4 / k1).powf(1.0 / (g1 - g4));
        if !(rho0 > SLY_CRUST[2].2 && rho0 < READ_RHO1_CGS) {
            return Err(format!("the core (log p1 = {log_p1}, Gamma1 = {g1}) does not meet the SLy crust between {:e} and {:e} g/cm^3 (it meets at {rho0:e})", SLY_CRUST[2].2, READ_RHO1_CGS));
        }
        let u = DENSITY_UNIT_CGS;
        let k0 = SLY_CRUST[0].0 * u.powf(SLY_CRUST[0].1 - 1.0);
        let gammas = [SLY_CRUST[0].1, SLY_CRUST[1].1, SLY_CRUST[2].1, g4, g1, g2, g3];
        let densities = [SLY_CRUST[0].2 / u, SLY_CRUST[1].2 / u, SLY_CRUST[2].2 / u, rho0 / u, READ_RHO1_CGS / u, READ_RHO2_CGS / u];
        Self::new(k0, &gammas, &densities).map_err(Into::into)
    }

    /// A built-in EOS by name ([`builtin_names`]): the fits of Read et al. 2009 (Table III, with the SLy crust), and
    /// `gamma2`, the single polytrope K = 100, Γ = 2 of the standard test stars.
    /// An error is a [`crate::Error::Eos`].
    pub fn builtin(name: &str) -> crate::Result<Self> {
        Self::builtin_s(name).map_err(crate::Error::eos)
    }

    fn builtin_s(name: &str) -> Result<Self, String> {
        if name == "gamma2" {
            return Self::new(100.0, &[2.0], &[]).map_err(Into::into);
        }
        match READ_FITS.iter().find(|f| f.name == name) {
            Some(f) => Self::read_fit(f.log_p1, f.gammas[0], f.gammas[1], f.gammas[2]).map_err(Into::into),
            None => Err(format!("unknown equation of state '{name}' (built in: {})", builtin_names().join(", "))),
        }
    }

    /// The piece of density ρ: the first i with ρ ≤ rho[i], else the last (as `eos_piece` in `gpu/src/eos.cu`).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn piece(&self, rho: f64) -> usize {
        let mut i = 0;
        while i + 1 < self.n && rho > self.rho[i] {
            i += 1;
        }
        i
    }

    /// The cold pressure and specific internal energy at ρ, and the piece.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn cold(&self, rho: f64) -> (f64, f64, usize) {
        let i = self.piece(rho);
        let p = self.k[i] * pow(rho, self.gamma[i]);
        (p, self.a[i] + p / ((self.gamma[i] - 1.0) * rho), i)
    }

    pub fn pressure(&self, rho: f64) -> f64 {
        self.cold(rho).0
    }

    /// The density of the cold pressure p (the inverse of [`PiecewisePolytrope::pressure`]).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn rho_of_p(&self, p: f64) -> f64 {
        let mut i = 0;
        while i + 1 < self.n && p > self.p_div[i] {
            i += 1;
        }
        pow(p / self.k[i], 1.0 / self.gamma[i])
    }

    /// The total energy density e = ρ(1 + ε) at the cold pressure p (for the TOV equations).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn energy_density_of_p(&self, p: f64) -> f64 {
        let rho = self.rho_of_p(p);
        rho * (1.0 + self.cold(rho).1)
    }
}

/// A piecewise polytrope with a thermal Γ-law part: p = p_cold(ρ) + (Γ_th − 1) ρ (ε − ε_cold(ρ)).
#[derive(Clone, Copy, Debug, PartialEq)]
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub struct Hybrid {
    pub cold: PiecewisePolytrope,
    pub gamma_th: f64,
}

impl Hybrid {
    /// ε at (ρ, p): ε_cold + (p − p_cold)/((Γ_th − 1)ρ), the thermal part at least 0.
    pub fn eps(&self, rho: f64, p: f64) -> f64 {
        let (pc, ec, _) = self.cold.cold(rho);
        let th = p - pc;
        if th > 0.0 { ec + th / ((self.gamma_th - 1.0) * rho) } else { ec }
    }

    /// p(ρ, ε), and c_s² h = χ + p κ/ρ² at (ρ, ε) for the pressure `p_at` (the Newton iterate in the recovery).
    pub fn pressure_and_cs2h(&self, rho: f64, eps: f64, p_at: f64) -> (f64, f64) {
        let (pc, ec, i) = self.cold.cold(rho);
        let gt = self.gamma_th - 1.0;
        let th = eps - ec;
        if th > 0.0 {
            let p = pc + gt * rho * th;
            // χ = Γ_i p_c/ρ − (Γ_th − 1) p_c/ρ + (Γ_th − 1)(ε − ε_c), κ = (Γ_th − 1) ρ
            let chi = (self.cold.gamma[i] - gt) * pc / rho + gt * th;
            (p, chi + p_at * gt / rho)
        } else {
            (pc, self.cold.gamma[i] * pc / rho)
        }
    }
}

/// A tabulated nuclear equation of state ([`tabulated`]) with the atmosphere's temperature and electron fraction.
/// The table is loaded once and shared (`&'static`), so that the EOS stays `Copy` like the others.
#[derive(Clone, Copy)]
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub struct Tabulated {
    pub table: &'static tabulated::Table,
    /// The atmosphere's temperature in MeV, and y = ln T of it (computed with [`ln`], the GPU's operations).
    pub t_atm: f64,
    pub y_atm: f64,
    /// The atmosphere's electron fraction; negative: the β-equilibrium value of the cold slice at the local floor
    /// density.
    pub ye_atm: f64,
}

impl PartialEq for Tabulated {
    fn eq(&self, o: &Self) -> bool {
        std::ptr::eq(self.table, o.table) && self.t_atm.to_bits() == o.t_atm.to_bits() && self.ye_atm.to_bits() == o.ye_atm.to_bits()
    }
}

impl std::fmt::Debug for Tabulated {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Tabulated({:?}, T_atm = {} MeV, Ye_atm = {})", self.table, self.t_atm, self.ye_atm)
    }
}

impl Tabulated {
    /// The table with the atmosphere at `t_atm` MeV (clamped to the table) and Y_e `ye_atm` (negative: β-equilibrium).
    pub fn new(table: &'static tabulated::Table, t_atm: f64, ye_atm: f64) -> Self {
        let [_, (t0, t1), _] = table.ranges();
        let t = t_atm.max(t0).min(t1);
        Self { table, t_atm: t, y_atm: ln(t), ye_atm }
    }

    /// The atmosphere's Y_e at the floor density ρ_atm.
    #[inline]
    pub fn atm_ye(&self, rho_atm: f64) -> f64 {
        if self.ye_atm >= 0.0 { self.ye_atm } else { self.table.cold_ye(rho_atm) }
    }

    /// Y_e clamped to the table's range (the primitive Y_e of a cell, from D Y_e / D).
    #[inline]
    pub fn clamp_ye(&self, ye: f64) -> f64 {
        let z0 = self.table.data[tabulated::H_Z0];
        let zl = self.table.data[tabulated::H_ZL];
        ye.max(z0).min(zl)
    }
}

/// The fluid's equation of state. Kept `Copy` and unboxed (the hybrid's table is a few hundred bytes): the fluids hold
/// one and lend it by reference to the pointwise physics.
#[allow(clippy::large_enum_variant)]
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Eos {
    /// p = (Γ − 1)ρε, the ideal gas.
    GammaLaw(GammaLaw),
    /// A piecewise polytrope with a thermal part.
    Hybrid(Hybrid),
    /// A nuclear table in (ρ, T, Y_e): the fluid then also evolves D Y_e.
    Tabulated(Tabulated),
}

impl From<Tabulated> for Eos {
    fn from(t: Tabulated) -> Self {
        Eos::Tabulated(t)
    }
}

impl From<GammaLaw> for Eos {
    fn from(g: GammaLaw) -> Self {
        Eos::GammaLaw(g)
    }
}

impl From<Hybrid> for Eos {
    fn from(h: Hybrid) -> Self {
        Eos::Hybrid(h)
    }
}

/// Length of the table of [`Eos::table`] (the GPU's `EOS_TAB`).
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const EOS_TABLE_LEN: usize = 3 + (MAX_PIECES - 1) + 3 * MAX_PIECES;

impl Eos {
    /// The Y_e the two-argument functions use for a tabulated EOS: the cold slice's β-equilibrium at ρ (unused by
    /// the others). The fluid passes each cell's own Y_e through the `_y` functions.
    #[inline]
    fn default_ye(&self, rho: f64) -> f64 {
        match self {
            Eos::Tabulated(t) => t.table.cold_ye(rho),
            _ => 0.0,
        }
    }

    /// The lowest energy τ a cell of conserved density `d` can have (the kernels' `eos_tau_min`, the same operations): at or below it
    /// there is no state of this EOS. Zero where ε ≥ 0. In a nuclear table bound matter has ε < 0, down to −s with s the table's energy
    /// shift, so cold matter at rest has τ = ρ ε < 0; from ε > −s follows τ + s D ≥ ρ W (W − 1)(1 − s) + p (W² − 1) ≥ 0. (s at
    /// most 1: τ + D, the cell's whole energy, is positive.)
    #[inline]
    pub(crate) fn tau_min(&self, d: f64) -> f64 {
        match self {
            Eos::Tabulated(t) => -t.table.shift().min(1.0) * d,
            _ => 0.0,
        }
    }

    /// Whether this is a tabulated EOS (the fluid then evolves D Y_e).
    pub fn is_tabulated(&self) -> bool {
        matches!(self, Eos::Tabulated(_))
    }

    /// The specific internal energy ε at (ρ, p): p/((Γ − 1)ρ) for the Γ-law, the cold part plus the thermal one
    /// (at least 0) for the hybrid; for a table at the β-equilibrium Y_e of the cold slice ([`Eos::eps_y`]).
    #[inline]
    pub fn eps(&self, rho: f64, p: f64) -> f64 {
        self.eps_y(rho, p, self.default_ye(rho))
    }

    /// ε at (ρ, p, Y_e) (Y_e used by a table only).
    #[inline]
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn eps_y(&self, rho: f64, p: f64, ye: f64) -> f64 {
        match self {
            Eos::GammaLaw(g) => p / ((g.gamma - 1.0) * rho),
            Eos::Hybrid(h) => h.eps(rho, p),
            Eos::Tabulated(t) => t.table.state(rho, p, ye).0,
        }
    }

    /// The specific enthalpy h = 1 + ε + p/ρ at (ρ, p).
    #[inline]
    pub fn enthalpy(&self, rho: f64, p: f64) -> f64 {
        self.enthalpy_y(rho, p, self.default_ye(rho))
    }

    /// h at (ρ, p, Y_e).
    #[inline]
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn enthalpy_y(&self, rho: f64, p: f64, ye: f64) -> f64 {
        match self {
            Eos::GammaLaw(g) => 1.0 + g.gamma / (g.gamma - 1.0) * p / rho,
            Eos::Hybrid(h) => 1.0 + h.eps(rho, p) + p / rho,
            Eos::Tabulated(t) => 1.0 + t.table.state(rho, p, ye).0 + p / rho,
        }
    }

    /// The squared sound speed at (ρ, p) with enthalpy `h` (not capped).
    #[inline]
    pub fn cs2(&self, rho: f64, p: f64, h: f64) -> f64 {
        self.cs2_y(rho, p, h, self.default_ye(rho))
    }

    /// c_s² at (ρ, p, Y_e) with enthalpy `h`; for a table (χ + p κ/ρ²)/h.
    #[inline]
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn cs2_y(&self, rho: f64, p: f64, h: f64, ye: f64) -> f64 {
        match self {
            Eos::GammaLaw(g) => g.gamma * p / (rho * h),
            Eos::Hybrid(e) => e.pressure_and_cs2h(rho, e.eps(rho, p), p).1 / h,
            Eos::Tabulated(t) => {
                let (_, chi, kappa) = t.table.state(rho, p, ye);
                (chi + p * kappa / (rho * rho)) / h
            }
        }
    }

    /// h and c_s² at (ρ, p, Y_e) together: for a table one temperature inversion instead of two (`eos_h_cs2`); for
    /// the others exactly [`Eos::enthalpy_y`] then [`Eos::cs2_y`].
    #[inline]
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn enthalpy_cs2_y(&self, rho: f64, p: f64, ye: f64) -> (f64, f64) {
        match self {
            Eos::Tabulated(t) => {
                let (eps, chi, kappa) = t.table.state(rho, p, ye);
                let h = 1.0 + eps + p / rho;
                (h, (chi + p * kappa / (rho * rho)) / h)
            }
            _ => {
                let h = self.enthalpy_y(rho, p, ye);
                (h, self.cs2_y(rho, p, h, ye))
            }
        }
    }

    /// h at (ρ, p, Y_e, y = ln T): a table's ε at (ρ, T, Y_e) without an inversion (the fluid's states carry T);
    /// the others exactly [`Eos::enthalpy_y`].
    #[inline]
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn enthalpy_t(&self, rho: f64, p: f64, ye: f64, lt: f64) -> f64 {
        match self {
            Eos::Tabulated(t) => 1.0 + t.table.state_t(rho, lt, ye).0 + p / rho,
            _ => self.enthalpy_y(rho, p, ye),
        }
    }

    /// h and c_s² at (ρ, p, Y_e, y = ln T) (`eos_h_cs2_t`); the others exactly [`Eos::enthalpy_cs2_y`].
    #[inline]
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn enthalpy_cs2_t(&self, rho: f64, p: f64, ye: f64, lt: f64) -> (f64, f64) {
        match self {
            Eos::Tabulated(t) => {
                let (eps, chi, kappa) = t.table.state_t(rho, lt, ye);
                let h = 1.0 + eps + p / rho;
                (h, (chi + p * kappa / (rho * rho)) / h)
            }
            _ => self.enthalpy_cs2_y(rho, p, ye),
        }
    }

    /// y = ln T of a state (ρ, p, Y_e) by inverting p (a table; 0 for the others): for initial data given by the
    /// pressure. Unique where p increases with T.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn lt_of_p(&self, rho: f64, p: f64, ye: f64) -> f64 {
        match self {
            Eos::Tabulated(t) => t.table.y_of_p(rho, p, ye),
            _ => 0.0,
        }
    }

    /// The atmosphere's pressure at density ρ_atm: the Γ-law's tiny fixed specific energy (10⁻⁶), or the cold
    /// pressure; for a table p(ρ_atm, T_atm, Y_e^atm).
    #[inline]
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn atm_pressure(&self, rho_atm: f64) -> f64 {
        self.atm_pressure_lt(rho_atm, self.atm_lt())
    }

    /// [`Eos::atm_pressure`] with the atmosphere at y = ln T `lt` (a table's local T_atm(x),
    /// [`crate::hydro::fluid3d::Atmosphere::lt_at`]; unused by the others).
    #[inline]
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn atm_pressure_lt(&self, rho_atm: f64, lt: f64) -> f64 {
        match self {
            Eos::GammaLaw(g) => (g.gamma - 1.0) * rho_atm * 1e-6,
            Eos::Hybrid(h) => h.cold.pressure(rho_atm),
            Eos::Tabulated(t) => t.table.pressure_at(rho_atm, lt, t.atm_ye(rho_atm)),
        }
    }

    /// The atmosphere's y = ln T (a table's; 0 for the others).
    #[inline]
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn atm_lt(&self) -> f64 {
        match self {
            Eos::Tabulated(t) => t.y_atm,
            _ => 0.0,
        }
    }

    /// The atmosphere's Y_e at the floor density ρ_atm (a table's; 0 for the others, which carry no Y_e).
    #[inline]
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn atm_ye(&self, rho_atm: f64) -> f64 {
        match self {
            Eos::Tabulated(t) => t.atm_ye(rho_atm),
            _ => 0.0,
        }
    }

    /// The pressure of the cold recovery of a cell with conserved density `d` (the atmosphere's specific energy, or
    /// the cold pressure at ρ = D).
    #[inline]
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn cold_recovery_pressure(&self, d: f64) -> f64 {
        self.cold_recovery_pressure_y(d, self.default_ye(d))
    }

    /// The cold recovery's pressure at (D, Y_e): for a table p(D, T_atm, Y_e).
    #[inline]
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn cold_recovery_pressure_y(&self, d: f64, ye: f64) -> f64 {
        self.cold_recovery_pressure_lt(d, ye, self.atm_lt())
    }

    /// [`Eos::cold_recovery_pressure_y`] at the atmosphere's y = ln T `lt` (a table's local T_atm(x); unused by the
    /// others).
    #[inline]
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn cold_recovery_pressure_lt(&self, d: f64, ye: f64, lt: f64) -> f64 {
        match self {
            Eos::GammaLaw(g) => (g.gamma - 1.0) * d * 1e-6,
            Eos::Hybrid(h) => h.cold.pressure(d),
            Eos::Tabulated(t) => t.table.pressure_at(d, lt, ye),
        }
    }

    /// The specific enthalpy of the cold recovery at (ρ, Y_e): h = 1 + ε + p/ρ at [`Eos::cold_recovery_pressure_y`]'s
    /// pressure; for a table ε(ρ, T_atm, Y_e) without an inversion (the companion of
    /// [`Eos::cold_recovery_eps_y`]); for the others exactly [`Eos::enthalpy_y`] (their Y_e unused). The
    /// keep-density correction's h (`fluid3d::Valencia::kept_density`; the GPU's `eos_cold_recovery_enthalpy`).
    #[inline]
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn cold_recovery_enthalpy_y(&self, rho: f64, ye: f64) -> f64 {
        self.cold_recovery_enthalpy_lt(rho, ye, self.atm_lt())
    }

    /// [`Eos::cold_recovery_enthalpy_y`] at the atmosphere's y = ln T `lt` (a table's local T_atm(x)).
    #[inline]
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn cold_recovery_enthalpy_lt(&self, rho: f64, ye: f64, lt: f64) -> f64 {
        let p = self.cold_recovery_pressure_lt(rho, ye, lt);
        match self {
            Eos::Tabulated(t) => 1.0 + t.table.eps_at(rho, lt, ye) + p / rho,
            _ => self.enthalpy_y(rho, p, ye),
        }
    }

    /// The residual P(ρ, ε) − p of the recovery and its derivative v² c_s² − 1, at the iterate p with enthalpy h.
    #[inline]
    fn residual(&self, rho: f64, eps: f64, p: f64, h: f64, v: f64) -> (f64, f64) {
        match self {
            Eos::GammaLaw(g) => {
                let f = (g.gamma - 1.0) * rho * eps - p;
                let cs2 = g.gamma * p / (rho * h);
                (f, v * v * cs2 - 1.0)
            }
            Eos::Hybrid(e) => {
                let (pp, cs2h) = e.pressure_and_cs2h(rho, eps, p);
                let cs2 = cs2h / h;
                (pp - p, v * v * cs2 - 1.0)
            }
            Eos::Tabulated(_) => unreachable!("a table recovers by Tabulated::to_prim"),
        }
    }

    /// The relative change of the pressure at which the recovery's Newton iteration stops: 10⁻¹⁴ for the Γ-law;
    /// 10⁻¹² for the piecewise polytrope, whose powers carry a rounding of a few 10⁻¹⁴ that the
    /// iteration amplifies by 1/(1 − v²c_s²) at high velocity (it would wander in the last bits instead of stopping).
    #[inline]
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn recovery_tolerance(&self) -> f64 {
        match self {
            Eos::GammaLaw(_) => 1e-14,
            Eos::Hybrid(_) | Eos::Tabulated(_) => 1e-12,
        }
    }

    /// The table the GPU's EOS device functions read (`EOS_TAB` in `gpu/src/eos.cu`): kind (0 Γ-law, 1 hybrid),
    /// pieces, Γ_th, the dividing densities, K_i, Γ_i, a_i; for a tabulated EOS kind 2, y = ln T of the atmosphere
    /// and its Y_e (negative: β-equilibrium), the table's data in a device array of its own.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn table(&self) -> [f64; EOS_TABLE_LEN] {
        let mut t = [0.0; EOS_TABLE_LEN];
        if let Eos::Hybrid(h) = self {
            let m = MAX_PIECES;
            t[0] = 1.0;
            t[1] = h.cold.n as f64;
            t[2] = h.gamma_th;
            t[3..3 + m - 1].copy_from_slice(&h.cold.rho);
            t[2 + m..2 + 2 * m].copy_from_slice(&h.cold.k);
            t[2 + 2 * m..2 + 3 * m].copy_from_slice(&h.cold.gamma);
            t[2 + 3 * m..2 + 4 * m].copy_from_slice(&h.cold.a);
        }
        if let Eos::Tabulated(tb) = self {
            // kind 2: the table itself is a separate device array (gpu/src/eos.rs, set_eos)
            t[0] = 2.0;
            t[1] = tb.y_atm;
            t[2] = tb.ye_atm;
        }
        t
    }

    /// The Γ the GPU kernels take as their `gamma` argument (the Γ-law's; for a hybrid EOS, unused, Γ_th).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn gamma_arg(&self) -> f64 {
        match self {
            Eos::GammaLaw(g) => g.gamma,
            Eos::Hybrid(h) => h.gamma_th,
            Eos::Tabulated(_) => 0.0,
        }
    }

    /// A one-line description (for `roemer check` and run attributes).
    pub fn describe(&self) -> String {
        match self {
            Eos::GammaLaw(g) => format!("ideal gas p = (Gamma - 1) rho eps, Gamma = {}", g.gamma),
            Eos::Hybrid(h) => {
                let c = &h.cold;
                let pieces: Vec<String> = (0..c.n).map(|i| format!("{:.5}", c.gamma[i])).collect();
                let divs: Vec<String> = c.rho[..c.n - 1].iter().map(|r| format!("{:.4e}", r * DENSITY_UNIT_CGS)).collect();
                format!(
                    "piecewise polytrope with {} piece(s), Gamma_i = [{}], K_0 = {:.6e}, dividing densities [{}] g/cm^3; thermal part Gamma_th = {}",
                    c.n,
                    pieces.join(", "),
                    c.k[0],
                    divs.join(", "),
                    h.gamma_th
                )
            }
            Eos::Tabulated(t) => {
                let [(r0, r1), (t0, t1), (y0, y1)] = t.table.ranges();
                let ye = if t.ye_atm >= 0.0 { format!("{}", t.ye_atm) } else { "beta_equilibrium".into() };
                format!(
                    "tabulated: {} ({} x {} x {} nodes; rho {:.3e} to {:.3e} g/cm^3, T {:.3e} to {:.3e} MeV, Ye {} to {}); cold slice at T = {} MeV in beta-equilibrium; atmosphere T = {} MeV, Ye {}",
                    t.table.source,
                    t.table.nr,
                    t.table.nt,
                    t.table.ny,
                    r0 * DENSITY_UNIT_CGS,
                    r1 * DENSITY_UNIT_CGS,
                    t0,
                    t1,
                    y0,
                    y1,
                    t.table.t_cold,
                    t.t_atm,
                    ye
                )
            }
        }
    }

    /// Conserved from primitive variables (special relativity, 1D).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn to_cons(&self, q: &crate::hydro::fluid::Prim) -> crate::hydro::fluid::Cons {
        let w2 = 1.0 / (1.0 - q.v * q.v);
        let rhw2 = q.rho * self.enthalpy(q.rho, q.p) * w2;
        crate::hydro::fluid::Cons { d: q.rho * w2.sqrt(), s: rhw2 * q.v, tau: rhw2 - q.p - q.rho * w2.sqrt() }
    }

    /// Flux of the conserved variables (1D).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn flux(&self, q: &crate::hydro::fluid::Prim) -> crate::hydro::fluid::Cons {
        let u = self.to_cons(q);
        crate::hydro::fluid::Cons { d: u.d * q.v, s: u.s * q.v + q.p, tau: (u.tau + q.p) * q.v }
    }

    /// Largest left- and right-going characteristic speeds (λ₋, λ₊) (1D).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn speeds(&self, q: &crate::hydro::fluid::Prim) -> (f64, f64) {
        let cs2 = self.cs2(q.rho, q.p, self.enthalpy(q.rho, q.p)).min(1.0);
        let v = q.v;
        let den = 1.0 - v * v * cs2;
        // λ± = (v ± c_s)/(1 ± v c_s), written over the common denominator 1 − v²c_s²
        let root = cs2.sqrt() * (1.0 - v * v);
        ((v * (1.0 - cs2) - root) / den, (v * (1.0 - cs2) + root) / den)
    }

    /// Primitive from conserved variables (1D): Newton–Raphson on the pressure, starting from `p_guess`; the
    /// derivative of the residual is v² c_s² − 1 (exact for any EOS; for the Γ-law written with c_s² = Γp/(ρh) at the
    /// iterate).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn to_prim(&self, u: &crate::hydro::fluid::Cons, p_guess: f64) -> Result<crate::hydro::fluid::Prim, String> {
        self.to_prim_with_floor(u, p_guess, 1e-16)
    }

    /// [`Eos::to_prim`] with the iteration's lowest pressure `p_min` (there 10⁻¹⁶; the run-file key
    /// `[fluid.atmosphere] pressure_floor`, [`crate::hydro::fluid3d::Atmosphere::pressure_floor`]).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn to_prim_with_floor(&self, u: &crate::hydro::fluid::Cons, p_guess: f64, p_min: f64) -> Result<crate::hydro::fluid::Prim, String> {
        self.to_prim_with_floor_y(u, p_guess, p_min, self.default_ye(u.d))
    }

    /// [`Eos::to_prim_with_floor`] with the cell's Y_e. A table recovers by the bracketed one-dimensional scheme of
    /// Palenzuela et al. (2015, Phys. Rev. D 92, 044045), the first of the recoveries IllinoisGRMHD uses with tables
    /// (Werneck et al. 2023, arXiv:2208.14487, sec. III.1; the paper of the 0.10 frontier reproduction, Wen et al. 2026, sec. II.1):
    /// the unknown x = hW, from which W = 1/√(1 − (|S|/(D x))²), ρ = D/W and (with q = τ/D)
    /// ε = −1 + x(1 − W²)/W + W(1 + q) (these follow from τ + D = ρhW² − p and |S| = ρhW²|v|, B = 0); T from (ρ, ε,
    /// Y_e) by the table's inversion, p from the table, and the residual x − hW. Its root lies above x = 1 + q (p ≥ 0)
    /// and is bracketed from 2(1 + q) upward (doubled until the residual changes sign); Brent's method to 10⁻¹⁴
    /// relative ([`tabulated::brent`]). `p_guess` and `p_min` are not used (no Newton iteration on p).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn to_prim_with_floor_y(&self, u: &crate::hydro::fluid::Cons, p_guess: f64, p_min: f64, ye: f64) -> Result<crate::hydro::fluid::Prim, String> {
        if let Eos::Tabulated(t) = self {
            let (rho, v, p) = t.table.recover(u.d, u.s, u.tau, ye)?;
            return Ok(crate::hydro::fluid::Prim { rho, v, p });
        }
        let mut p = p_guess.max(1e-15);
        // the last Newton correction relative to p (roadmap 5d): near W ~ 4 the round-off of f can keep it above the
        // tolerance for ever (Martí & Müller's blast wave 2); after the iterations a correction of at most 1e-10 p is
        // accepted. For both equations of state: a recovery that converged before stops at the same iteration with
        // the same result (bit for bit), only one that failed after 100 iterations can now succeed.
        let mut last = f64::INFINITY;
        for _ in 0..100 {
            let e = u.tau + u.d + p;
            let v = u.s / e;
            if v.abs() >= 1.0 {
                p *= 2.0;
                continue;
            }
            let w = 1.0 / (1.0 - v * v).sqrt();
            let rho = u.d / w;
            let eps = (u.tau + u.d * (1.0 - w) + p * (1.0 - w * w)) / (u.d * w);
            let h = 1.0 + eps + p / rho;
            let (f, df) = self.residual(rho, eps, p, h, v);
            let dp = -f / df;
            p = (p + dp).max(p_min);
            if dp.abs() <= self.recovery_tolerance() * p {
                let e = u.tau + u.d + p;
                let v = u.s / e;
                return Ok(crate::hydro::fluid::Prim { rho: u.d * (1.0 - v * v).sqrt(), v, p });
            }
            last = dp.abs() / p;
        }
        if last <= 1e-10 {
            let e = u.tau + u.d + p;
            let v = u.s / e;
            return Ok(crate::hydro::fluid::Prim { rho: u.d * (1.0 - v * v).sqrt(), v, p });
        }
        Err(format!("con2prim did not converge: {u:?}"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hydro::fluid::Prim;

    /// The arithmetic power function agrees with the library's to a few units in the last place over the range the
    /// fluid uses (densities 10⁻²⁰ to 10, indices 0.5 to 4, and their inverses): within 10⁻¹³, the rounding of y ln x
    /// (|y ln x| up to 200) times the double precision.
    #[test]
    fn pow_agrees_with_the_library() {
        let mut worst = 0.0f64;
        let mut x = 1e-20;
        while x < 10.0 {
            for y in [0.5, 0.62223, 1.0 / 1.35692, 1.28733, 1.58425, 2.0, 2.851, 3.005, 1.0 / 3.005, 4.07, -1.0 / 3.0] {
                let (a, b) = (pow(x, y), x.powf(y));
                worst = worst.max((a / b - 1.0).abs());
            }
            x *= 1.0137;
        }
        for y in [-700.0, -300.0, -1.0, -1e-3, 0.0, 1e-9, 0.3, 1.0, 50.0, 700.0] {
            worst = worst.max((exp(y) / y.exp() - 1.0).abs());
        }
        println!("pow, exp against the library: largest relative difference {worst:.2e}");
        assert!(worst < 1e-13, "{worst}");
        assert_eq!(pow(0.0, 2.0), 0.0);
    }

    /// The units: G M_sun/c² = 1.4766 km and M_sun/(G M_sun/c²)³ = 6.176 × 10¹⁷ g/cm³, equal to c⁶/(G³ M_sun²) from
    /// the constants directly; and the SLy core's pressure at ρ₁ converts back to Read et al.'s p₁.
    #[test]
    fn units_of_g_c_msun() {
        assert!((LENGTH_UNIT_CGS / 1.4766e5 - 1.0).abs() < 1e-4, "{LENGTH_UNIT_CGS}");
        assert!((DENSITY_UNIT_CGS / 6.176e17 - 1.0).abs() < 1e-3, "{DENSITY_UNIT_CGS:e}");
        let direct = C_CGS.powi(6) / (G_CGS.powi(3) * M_SUN_CGS * M_SUN_CGS);
        assert!((DENSITY_UNIT_CGS / direct - 1.0).abs() < 1e-14);
        // a pressure p/c² in g/cm³ converts as a density: the SLy core's p₁ = 10^34.384 dyne/cm² at ρ₁ = 10^14.7 g/cm³
        let s = PiecewisePolytrope::builtin("sly").unwrap();
        let p1 = s.pressure(READ_RHO1_CGS / DENSITY_UNIT_CGS) * DENSITY_UNIT_CGS * C_CGS * C_CGS;
        println!("SLy: p(10^14.7 g/cm^3) = 10^{:.6} dyne/cm^2 (Read et al.: 10^34.384)", p1.log10());
        assert!((p1.log10() - 34.384).abs() < 1e-9);
    }

    /// The SLy crust of Table II is continuous at its dividing densities with the table's own K_i (to 3 × 10⁻⁴, the
    /// rounding of its five-digit Γ_i), so the K_i we derive by continuity from K_0 are the table's to that accuracy; the core meets the crust between 10¹⁴ and 2 × 10¹⁴ g/cm³,
    /// below nuclear density (which shows the K_i are for p/c² in g/cm³: for p in dyne/cm² they would not meet).
    #[test]
    fn sly_crust_is_continuous_and_meets_the_core() {
        for i in 0..3 {
            let (k, g, r) = SLY_CRUST[i];
            let (k2, g2, _) = SLY_CRUST[i + 1];
            let (a, b) = (k * r.powf(g), k2 * r.powf(g2));
            assert!((a / b - 1.0).abs() < 5e-4, "crust piece {i}: {a:e} vs {b:e}");
        }
        let s = PiecewisePolytrope::builtin("sly").unwrap();
        let u = DENSITY_UNIT_CGS;
        assert_eq!(s.n, 7);
        for (i, crust) in SLY_CRUST.iter().enumerate().skip(1) {
            let k_cgs = s.k[i] / u.powf(s.gamma[i] - 1.0);
            assert!((k_cgs / crust.0 - 1.0).abs() < 5e-4, "K_{i} {k_cgs:e} vs {:e}", crust.0);
        }
        let rho0 = s.rho[3] * u;
        println!("SLy: the core meets the crust at {rho0:.4e} g/cm^3");
        assert!(rho0 > 1e14 && rho0 < 2e14, "{rho0:e}");
    }

    /// The cold EOS is continuous in p and ε across every dividing density (each built-in EOS), and ε → 0 at low density.
    #[test]
    fn cold_eos_is_continuous_across_pieces() {
        let mut worst = (0.0f64, 0.0f64);
        for name in builtin_names() {
            let s = PiecewisePolytrope::builtin(name).unwrap();
            for i in 0..s.n - 1 {
                let r = s.rho[i];
                let (lo, hi) = (r * (1.0 - 1e-13), r * (1.0 + 1e-13));
                let (pl, el, il) = s.cold(lo);
                let (ph, eh, ih) = s.cold(hi);
                assert_eq!((il, ih), (i, i + 1));
                let (dp, de) = ((ph / pl - 1.0).abs(), ((eh - el) / el.abs()).abs());
                worst = (worst.0.max(dp), worst.1.max(de));
                assert!(dp < 1e-11 && de < 1e-11, "{name} at piece {i}: p {pl:e} | {ph:e}, eps {el:e} | {eh:e}");
                assert!((s.rho_of_p(s.pressure(r * 1.5)) / (r * 1.5) - 1.0).abs() < 1e-13);
            }
            assert!(s.cold(1e-25).1 < 1e-8);
        }
        println!("cold EOS across the dividing densities (± 1e-13): largest jump in p {:.1e}, in eps {:.1e}", worst.0, worst.1);
    }

    /// The hybrid EOS: p(ρ, ε(ρ, p)) = p; c_s² h from χ + pκ/ρ² equals (Γ_i p_c + Γ_th p_th)/ρ; and χ, κ are the
    /// derivatives of p(ρ, ε) (centred differences).
    #[test]
    fn hybrid_eos_derivatives() {
        let h = Hybrid { cold: PiecewisePolytrope::builtin("sly").unwrap(), gamma_th: 1.75 };
        for &rho in &[1e-12, 3e-9, 1e-4, 4e-4, 1.2e-3, 3e-3] {
            let (pc, ec, i) = h.cold.cold(rho);
            for th in [0.0, 0.01, 0.3] {
                let eps = ec + th;
                let p = h.pressure_and_cs2h(rho, eps, 0.0).0;
                let cs2h = h.pressure_and_cs2h(rho, eps, p).1;
                assert!((h.eps(rho, p) / eps - 1.0).abs() < 1e-12, "{rho} {th}");
                let pth = p - pc;
                let want = (h.cold.gamma[i] * pc + 1.75 * pth) / rho;
                assert!((cs2h / want - 1.0).abs() < 1e-11, "{cs2h} vs {want}");
                if th > 0.0 {
                    let (dr, de) = (rho * 1e-6, eps * 1e-6);
                    let chi = (h.pressure_and_cs2h(rho + dr, eps, 0.0).0 - h.pressure_and_cs2h(rho - dr, eps, 0.0).0) / (2.0 * dr);
                    let kappa = (h.pressure_and_cs2h(rho, eps + de, 0.0).0 - h.pressure_and_cs2h(rho, eps - de, 0.0).0) / (2.0 * de);
                    let num = chi + p * kappa / (rho * rho);
                    assert!((num / cs2h - 1.0).abs() < 1e-6, "rho {rho}, th {th}: {num} vs {cs2h}");
                }
            }
        }
    }

    /// The primitive recovery inverts prim → cons with the piecewise EOS (SLy, Γ_th = 1.75) in every piece, cold and
    /// hot, at rest and at high velocity.
    #[test]
    fn con2prim_round_trip_with_the_piecewise_eos() {
        let h = Hybrid { cold: PiecewisePolytrope::builtin("sly").unwrap(), gamma_th: 1.75 };
        let eos = Eos::Hybrid(h);
        let mut worst = 0.0f64;
        let mut n = 0;
        // from 10⁻⁹ (ten times a typical atmosphere; below, the recovery's absolute pressure floors act)
        for &rho in &[1e-9, 5e-9, 3e-8, 1e-5, 2.5e-4, 6e-4, 1.2e-3, 3e-3] {
            let pc = h.cold.pressure(rho);
            for hot in [0.0, 1e-3, 0.1, 10.0] {
                let p = pc * (1.0 + hot);
                for v in [0.0, 0.3, -0.7, 0.95] {
                    let q = Prim { rho, v, p };
                    let u = eos.to_cons(&q);
                    let back = eos.to_prim(&u, 0.5 * p).unwrap();
                    let e = (back.rho / rho - 1.0).abs().max((back.p / p - 1.0).abs()).max((back.v - v).abs());
                    worst = worst.max(e);
                    n += 1;
                    assert!(e < 1e-9, "{q:?} → {back:?}");
                }
            }
        }
        println!("con2prim with SLy + thermal (Gamma_th = 1.75): {n} states, largest relative error {worst:.2e}");
    }

    /// With the Γ-law the enum gives the old GammaLaw's operations exactly.
    #[test]
    fn gamma_law_case_is_the_old_expressions() {
        let g = GammaLaw { gamma: 5.0 / 3.0 };
        let e = Eos::from(g);
        for (rho, p) in [(1.0, 1.0), (10.0, 13.33), (1e-3, 1e-6)] {
            assert_eq!(e.enthalpy(rho, p).to_bits(), (1.0 + g.gamma / (g.gamma - 1.0) * p / rho).to_bits());
        }
    }
}
