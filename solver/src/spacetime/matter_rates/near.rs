//! What a matter model written over [`Real`] is given at a point ([`Near`]), and the trait of such a model ([`PointMatter`]).

use super::{Point, Slopes};
use crate::spacetime::real::Real;
use crate::spacetime::z4c::{det, inverse, sym6, SYM6};
use crate::spacetime::z4c_rates::StressEnergy;

/// A matter model as functions of a point, written once for the processor and for graphics cards.
///
/// The model names its fields and gives its stress-energy and the rates of its fields at a point, over a number type `T`. When a grid gets the
/// model, both functions are run once with a number type that writes down their operations. The processor then carries these out for many points at once, and the
/// kernels of a card are made from the same list, so that all give the same bits. Every `PointMatter` is a
/// [`Matter`](crate::spacetime::matter::Matter), and is given to a grid or a tree as one.
///
/// ```
/// use numerical_relativity::spacetime::matter::{Near, PointMatter, Real, StressEnergy};
///
/// /// ∇²φ = m²φ, with Π = (∂_t φ − β^a ∂_a φ)/α.
/// struct Scalar {
///     m: f64,
/// }
///
/// impl PointMatter for Scalar {
///     fn name(&self) -> &str {
///         "massive-scalar"
///     }
///     fn field_names(&self) -> &[&'static str] {
///         &["phi", "pi"]
///     }
///     fn stress_energy<T: Real>(&self, at: &Near<T>) -> StressEnergy<T> {
///         let (phi, pi, dphi) = (at.f(0), at.f(1), at.d(0));
///         let half = T::c(0.5);
///         let potential = T::c(self.m * self.m) * phi * phi;
///         let (kinetic, gradient) = (pi * pi, at.dot(&dphi, &dphi));
///         let l = half * (kinetic - gradient - potential);
///         let rho = half * (kinetic + gradient + potential);
///         at.stress_energy(rho, dphi.map(|d| -pi * d), |a, b| dphi[a] * dphi[b] + at.gamma(a, b) * l)
///     }
///     fn rates<T: Real>(&self, at: &Near<T>, out: &mut [T]) {
///         let (phi, pi, dphi, dpi) = (at.f(0), at.f(1), at.d(0), at.d(1));
///         out[0] = at.along_shift(&dphi) + at.alpha * pi;
///         out[1] = at.along_shift(&dpi) + at.alpha * (at.k * pi + at.laplacian(0) - T::c(self.m * self.m) * phi) + at.dot(&at.dalpha, &dphi);
///     }
/// }
/// ```
///
/// What depends on a field's value is decided with [`Real::choose`]; an `if` on it does not compile:
///
/// ```compile_fail,E0369
/// # use numerical_relativity::spacetime::matter::Real;
/// fn floor<T: Real>(x: T) -> T {
///     if x > T::c(0.0) { x } else { T::c(0.0) }
/// }
/// ```
///
/// The functions must do the same operations whenever they are called: they are run when the grid is made, not at each step.
pub trait PointMatter: Send + Sync {
    /// Short name (for logs and checks).
    fn name(&self) -> &str;
    /// Names of the evolved fields, at most [`MAX_MATTER_FIELDS`](crate::spacetime::matter::MAX_MATTER_FIELDS).
    fn field_names(&self) -> &[&'static str];
    /// ρ, S_a, S_ab and S at a point ([`Near::stress_energy`] works out S).
    fn stress_energy<T: Real>(&self, at: &Near<T>) -> StressEnergy<T>;
    /// The time derivative of every field at a point, to `out`, which holds zeros.
    fn rates<T: Real>(&self, at: &Near<T>, out: &mut [T]);
    /// Field `f` at the outer boundary: the value it tends to far away, and the speed of its outgoing waves. Default: 0, at the speed of light.
    fn radiative(&self, _f: usize) -> (f64, f64) {
        (0.0, 1.0)
    }
}

/// The spacetime and a matter model's fields at a point, with their derivatives there. Components of the metric are asked for by two indices in any order.
#[derive(Clone, Copy)]
pub struct Near<'a, T> {
    /// Lapse α.
    pub alpha: T,
    /// Shift β^a.
    pub beta: [T; 3],
    /// Trace K of the extrinsic curvature.
    pub k: T,
    /// ∂_a α.
    pub dalpha: [T; 3],
    /// ∂_a β^b, index `[a][b]`.
    pub dbeta: [[T; 3]; 3],
    metric: [T; 6],
    dmetric: [[T; 6]; 3],
    fields: &'a [T],
    first: &'a [[T; 3]],
    second: &'a [[T; 6]],
}

impl<'a, T: Real> Near<'a, T> {
    pub(crate) fn new(p: &Point<T>, d: &Slopes<T>, fields: &'a [T], first: &'a [[T; 3]], second: &'a [[T; 6]]) -> Self {
        Self { alpha: p.alpha, beta: p.beta, k: p.ktr, dalpha: d.dalpha, dbeta: d.dbeta, metric: p.gamma, dmetric: d.dgamma, fields, first, second }
    }

    /// The model's field `i`, in the order of [`PointMatter::field_names`].
    pub fn f(&self, i: usize) -> T {
        self.fields[i]
    }
    /// ∂_a of field `i`.
    pub fn d(&self, i: usize) -> [T; 3] {
        self.first[i]
    }
    /// ∂_a ∂_b of field `i`.
    pub fn dd(&self, i: usize, a: usize, b: usize) -> T {
        self.second[i][sym6(a, b)]
    }
    /// The spatial metric γ_ab.
    pub fn gamma(&self, a: usize, b: usize) -> T {
        self.metric[sym6(a, b)]
    }
    /// ∂_c γ_ab.
    pub fn dgamma(&self, c: usize, a: usize, b: usize) -> T {
        self.dmetric[c][sym6(a, b)]
    }
    /// The inverse metric γ^ab.
    pub fn up(&self, a: usize, b: usize) -> T {
        inverse(&self.metric)[sym6(a, b)]
    }
    /// √γ, γ the determinant of the metric.
    pub fn sqrt_det(&self) -> T {
        det(&self.metric).sqrt()
    }
    /// Γ^c_ab of the metric.
    pub fn christoffel(&self, c: usize, a: usize, b: usize) -> T {
        let up = inverse(&self.metric);
        (0..3).map(|e| up[sym6(c, e)] * (T::c(0.5) * (self.dgamma(a, e, b) + self.dgamma(b, e, a) - self.dgamma(e, a, b)))).sum()
    }
    /// γ^ab v_a w_b.
    pub fn dot(&self, v: &[T; 3], w: &[T; 3]) -> T {
        let up = inverse(&self.metric);
        (0..3).map(|a| (0..3).map(|b| up[sym6(a, b)] * v[a] * w[b]).sum()).sum()
    }
    /// β^a v_a: with a gradient, the derivative along the shift.
    pub fn along_shift(&self, v: &[T; 3]) -> T {
        (0..3).map(|a| self.beta[a] * v[a]).sum()
    }
    /// γ^ab D_a D_b of field `i`, a scalar.
    pub fn laplacian(&self, i: usize) -> T {
        let (up, d) = (inverse(&self.metric), self.d(i));
        let mut sum = T::c(-0.0);
        for a in 0..3 {
            for b in 0..3 {
                let turned: T = (0..3).map(|c| self.christoffel(c, a, b) * d[c]).sum();
                sum += up[sym6(a, b)] * (self.dd(i, a, b) - turned);
            }
        }
        sum
    }
    /// The sources of gravity from ρ, S_a and S_ab (asked for with a ≤ b), with S = γ^ab S_ab.
    pub fn stress_energy(&self, rho: T, s_a: [T; 3], s_ab: impl Fn(usize, usize) -> T) -> StressEnergy<T> {
        let up = inverse(&self.metric);
        let s_ij = SYM6.map(|(a, b)| s_ab(a, b));
        let s = (0..3).map(|a| (0..3).map(|b| up[sym6(a, b)] * s_ij[sym6(a, b)]).sum()).sum();
        StressEnergy { rho, s_i: s_a, s_ij, s }
    }
}
