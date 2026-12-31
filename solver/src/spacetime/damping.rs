//! Constraint damping of the Z4 formulations ([`Damping`]) and the time step it allows ([`DampingLoad`]).

/// Constraint damping of the Z4 formulations (Gundlach et al. 2005; run-file keys `[evolution.damping] kappa1`, `kappa2`,
/// `divide_by_lapse`, `kappa3`): κ₁ ≥ 0 damps the constraints at the rate of about ακ₁, κ₂ adjusts the Θ equation. BSSN has none
/// (both 0).
#[derive(Clone, Copy, PartialEq)]
pub struct Damping {
    pub kappa1: f64,
    pub kappa2: f64,
    /// κ₁/α in the place of κ₁ (Alic, Kastaun and Rezzolla 2013, arXiv:1307.7391): the damping has the same rate per
    /// coordinate time everywhere, in a hole (α → 0) and where the lapse is large. The right-hand sides write κ₁ for the
    /// product α · κ₁/α and never divide by α. Off by default.
    pub divide_by_lapse: bool,
    /// CCZ4's κ₃ (Alic et al. 2012, arXiv:1106.2254): how much of Z_i there is in the terms of ∂_t Γ̂ⁱ with the shift's first
    /// derivatives, 2κ₃ (⅔ γ̃^ij Z_j ∂_k β^k − γ̃^jk Z_j ∂_k βⁱ). 1, the default, is the covariant system. The other formulations do not read it.
    pub kappa3: f64,
}

/// `divide_by_lapse` is printed only when it is on, `kappa3` only when it is not 1.
impl std::fmt::Debug for Damping {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let mut s = f.debug_struct("Damping");
        s.field("kappa1", &self.kappa1).field("kappa2", &self.kappa2);
        if self.divide_by_lapse {
            s.field("divide_by_lapse", &true);
        }
        if self.kappa3 != 1.0 {
            s.field("kappa3", &self.kappa3);
        }
        s.finish()
    }
}

impl Damping {
    /// No damping (κ₁ = κ₂ = 0), as BSSN.
    pub const NONE: Damping = Damping { kappa1: 0.0, kappa2: 0.0, divide_by_lapse: false, kappa3: 1.0 };

    /// The fastest rate of the damping terms per unit of coordinate time where the lapse is `alpha`: κ₁ max(2, 2+κ₂) α
    /// (Θ decays with κ₁(2+κ₂)α, Γ̃ⁱ with 2κ₁α), without α with `divide_by_lapse`.
    pub fn fastest_rate(&self, alpha: f64) -> f64 {
        self.kappa1 * (2.0 + self.kappa2).max(2.0) * if self.divide_by_lapse { 1.0 } else { alpha }
    }
}

impl Default for Damping {
    /// κ₁ = 0.02, κ₂ = 0, κ₃ = 1.
    fn default() -> Self {
        Damping { kappa1: 0.02, kappa2: 0.0, divide_by_lapse: false, kappa3: 1.0 }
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

#[cfg(test)]
mod tests {
    use super::*;

    /// The limits are the ends of the stability intervals of the schemes themselves: |R(−z)| ≤ 1 just below, > 1 just above.
    #[test]
    fn the_limits_are_those_of_the_schemes() {
        let taylor = |n: i32| move |z: f64| (0..=n).fold((0.0, 1.0), |(sum, term), k| (sum + term, term * -z / (k + 1) as f64)).0;
        let low_storage = |z: f64| {
            let (a, b) = (crate::run::simulation::LSRK_A, crate::run::simulation::LSRK_B);
            a.iter().zip(&b).fold((1.0, 0.0), |(u, d), (a, b)| { let d = a * d - z * u; (u + b * d, d) }).0
        };
        let check = |l: DampingLimit, r: &dyn Fn(f64) -> f64| {
            let v = l.value();
            assert!((1..=1000).all(|i| r(v * i as f64 / 1000.0).abs() <= 1.0), "{l:?}: unstable below {v}");
            assert!(r(v + 0.002).abs() > 1.0, "{l:?}: still stable at {}", v + 0.002);
        };
        check(DampingLimit::Rk4, &taylor(4));
        check(DampingLimit::Rk3, &taylor(3));
        check(DampingLimit::LowStorageRk4, &low_storage);
    }

    #[test]
    fn the_warning_speaks_above_its_share_only() {
        let load = |kappa1: f64, alpha_max: f64, divide_by_lapse: bool| DampingLoad { damping: Damping { kappa1, divide_by_lapse, ..Damping::NONE }, alpha_max, dt: 0.5, limit: DampingLimit::Rk4 };
        assert!(load(2.2, 1.0, false).warning().is_none());
        let near = load(2.3, 1.0, false).warning().unwrap();
        assert!(near.contains("close to where") && near.contains("divide_by_lapse = true"), "{near}");
        let over = load(0.1, 40.0, false).warning().unwrap();
        assert!(over.contains("where the lapse is 40") && over.contains("a run stops there"), "{over}");
        assert!(load(2.3, 1.0, false).stop().is_none() && load(0.1, 40.0, false).stop().unwrap().contains("stable up to 2.785"));
        assert!(load(0.1, 40.0, true).warning().is_none());
        assert!(load(3.0, 40.0, true).warning().unwrap().contains("a kappa1 below 2.228"));
        assert!(load(0.0, f64::MAX, false).warning().is_none() && load(0.02, f64::NAN, false).warning().is_none());
    }
}
