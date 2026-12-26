//! Constraint damping of the Z4 formulations ([`Damping`]) and the time step it allows ([`DampingLoad`]).

/// Constraint damping of the Z4 formulations (Gundlach et al. 2005; run-file keys `[evolution.damping] kappa1`, `kappa2`,
/// `divide_by_lapse`): κ₁ ≥ 0 damps the constraints at the rate of about ακ₁, κ₂ adjusts the Θ equation. BSSN has none
/// (both 0).
#[derive(Clone, Copy, PartialEq)]
pub struct Damping {
    pub kappa1: f64,
    pub kappa2: f64,
    /// κ₁/α in the place of κ₁ (Alic, Kastaun and Rezzolla 2013, arXiv:1307.7391): the damping has the same rate per
    /// coordinate time everywhere, in a hole (α → 0) and where the lapse is large. The right-hand sides write κ₁ for the
    /// product α · κ₁/α and never divide by α. Off by default.
    pub divide_by_lapse: bool,
}

/// `divide_by_lapse` is printed only when it is on.
impl std::fmt::Debug for Damping {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let mut s = f.debug_struct("Damping");
        s.field("kappa1", &self.kappa1).field("kappa2", &self.kappa2);
        if self.divide_by_lapse {
            s.field("divide_by_lapse", &true);
        }
        s.finish()
    }
}

impl Damping {
    /// No damping (κ₁ = κ₂ = 0), as BSSN.
    pub const NONE: Damping = Damping { kappa1: 0.0, kappa2: 0.0, divide_by_lapse: false };

    /// How the right-hand sides multiply by the lapse: (the κ₁ inside a bracket that α multiplies, the factor of κ₁ in the
    /// other terms, the κ₁ of the terms outside the bracket). Off: (κ₁, α, 0); on: (0, 1, κ₁).
    #[inline(always)]
    pub(crate) fn split(&self, alpha: f64) -> (f64, f64, f64) {
        if self.divide_by_lapse { (0.0, 1.0, self.kappa1) } else { (self.kappa1, alpha, 0.0) }
    }

    /// The fastest rate of the damping terms per unit of coordinate time where the lapse is `alpha`: κ₁ max(2, 2+κ₂) α
    /// (Θ decays with κ₁(2+κ₂)α, Γ̃ⁱ with 2κ₁α), without α with `divide_by_lapse`.
    pub fn fastest_rate(&self, alpha: f64) -> f64 {
        self.kappa1 * (2.0 + self.kappa2).max(2.0) * if self.divide_by_lapse { 1.0 } else { alpha }
    }
}

impl Default for Damping {
    /// κ₁ = 0.02, κ₂ = 0.
    fn default() -> Self {
        Damping { kappa1: 0.02, kappa2: 0.0, divide_by_lapse: false }
    }
}

/// The Runge–Kutta schemes of the evolutions, for the largest rate × Δt that each can damp: the end of its stability
/// region on the negative real axis.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DampingLimit {
    /// The classical fourth-order scheme (spacetimes without a fluid, cosmological runs).
    Rk4,
    /// The third-order scheme of the fluid (stars).
    Rk3,
    /// The five-stage fourth-order low-storage scheme of Carpenter and Kennedy.
    LowStorageRk4,
}

impl DampingLimit {
    pub fn value(self) -> f64 {
        match self {
            DampingLimit::Rk4 => 2.785,
            DampingLimit::Rk3 => 2.512,
            DampingLimit::LowStorageRk4 => 4.656,
        }
    }
}

/// The share of the limit above which [`DampingLoad::warning`] speaks: the dissipation takes a part of the same limit, and
/// where the lapse grows the rest is soon gone.
pub const DAMPING_SHARE: f64 = 0.8;

/// How much of what the time integrator can damp in one step the constraint damping asks for.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DampingLoad {
    pub damping: Damping,
    /// The largest lapse (1 when the damping is divided by it).
    pub alpha_max: f64,
    /// The largest time step (the coarsest level's).
    pub dt: f64,
    pub limit: DampingLimit,
}

impl DampingLoad {
    /// The load of `damping` with the time step `dt`; `alpha_max` (which may cost a pass over the grid) is asked only when
    /// the lapse matters. `None` without damping.
    pub fn of(damping: Damping, dt: f64, limit: DampingLimit, alpha_max: impl FnOnce() -> f64) -> Option<Self> {
        if damping.kappa1 == 0.0 {
            return None;
        }
        Some(Self { damping, alpha_max: if damping.divide_by_lapse { 1.0 } else { alpha_max() }, dt, limit })
    }

    /// Rate × Δt; the step is unstable above the limit.
    pub fn number(&self) -> f64 {
        self.damping.fastest_rate(self.alpha_max) * self.dt
    }

    /// Whether the step is unstable: the number is above the integrator's limit.
    pub fn unstable(&self) -> bool {
        self.number() > self.limit.value()
    }

    /// The warning in plain words, when the number is above [`DAMPING_SHARE`] of the limit.
    pub fn warning(&self) -> Option<String> {
        (self.number() > DAMPING_SHARE * self.limit.value()).then(|| {
            let what = if self.unstable() { "a run stops there" } else { "close to where a run stops" };
            format!("warning: {}, {what}; {}", self.what(), self.cure())
        })
    }

    /// The reason a run stops for, when [`Self::unstable`].
    pub fn stop(&self) -> Option<String> {
        self.unstable().then(|| format!("{}; {}", self.what(), self.cure()))
    }

    fn what(&self) -> String {
        let (x, limit, k) = (self.number(), self.limit.value(), self.damping.kappa1);
        let lapse = if self.damping.divide_by_lapse { String::new() } else { format!(" where the lapse is {:.4}", self.alpha_max) };
        format!("the constraint damping (kappa1 = {k}) is too strong for the time step {:.4}{lapse}: damping rate x time step is {x:.3}, the time integrator is stable up to {limit}", self.dt)
    }

    fn cure(&self) -> String {
        match self.damping.divide_by_lapse {
            true => format!("use a kappa1 below {:.3}, or a smaller [evolution] courant", self.damping.kappa1 * DAMPING_SHARE * self.limit.value() / self.number()),
            false => "use a smaller kappa1 or a smaller [evolution] courant, or, where the lapse grows, [evolution.damping] divide_by_lapse = true".into(),
        }
    }
}

