//! A weight of the Kreiss–Oliger dissipation by the conformal factor (run-file key `[evolution] dissipation_weight`; off by default).
//!
//! A black hole resolved by fewer than about ten cells per mass can start to move by itself: the dissipation of χ and γ̃_ij acts on its
//! unresolved inside. With [`DissipationWeight::SqrtChi`] the strength at every point is multiplied by √χ, which goes to 0 at a
//! puncture and to 1 far away (√χ is the W of arXiv:2404.01137, whose Eq. 20 weights the dissipation with it).
//! Plan, choices and checks: `verification/dissipation-weight/`.

/// What the strength of the Kreiss–Oliger dissipation is multiplied by at each point and Runge–Kutta stage. With the shift-weighted
/// dissipation (`Z4cParams::ko_shift_weight`) the whole σ_a = σ₀ + c_p |β^a| is.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum DissipationWeight {
    /// 1: the same strength everywhere (the default).
    #[default]
    One,
    /// √χ, and 0 where χ is not positive.
    SqrtChi,
}

impl DissipationWeight {
    /// The run-file name.
    pub fn name(self) -> &'static str {
        match self {
            DissipationWeight::One => "one",
            DissipationWeight::SqrtChi => "sqrt-chi",
        }
    }

    /// The weight with this run-file name.
    pub fn parse(name: &str) -> Option<Self> {
        [DissipationWeight::One, DissipationWeight::SqrtChi].into_iter().find(|w| w.name() == name)
    }

    /// The factor at a point with this χ. The kernels' `ko_weight` (gpu/src/z4c.cu) repeats it.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    #[inline]
    pub fn at(self, chi: f64) -> f64 {
        match self {
            DissipationWeight::One => 1.0,
            // (a NaN is not greater than 0 either)
            DissipationWeight::SqrtChi => {
                if chi > 0.0 {
                    chi.sqrt()
                } else {
                    0.0
                }
            }
        }
    }
}

#[cfg(test)]
#[path = "dissipation_weight_tests.rs"]
mod tests;
