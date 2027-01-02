//! The constraint-preserving outer edge: what the points of a face add to ∂_t Q_ab.
//!
//! Source: Seiler et al. 2008 (arXiv:0802.3341), whose conditions for a face (Eqs. 26 to 33) hold for the metric's first derivatives and are
//! set by a penalty on differences that sum by parts. The form used here, with the derivation for a shift and for curved space, is in
//! `context_ai_assisted_development/08_documentation/spec_harmonic_edge_0.20.md`, sections 11 and 12.
//!
//! On a face with the unit normal n^a, t^a the normal of the slice, d^a = t^a + n^a, D = d^a ∂_a and h_ab = ψ_ab − η_ab, ten conditions
//! ask for the derivative of ψ_ab through the face:
//!
//! - C_a = 0 (four);
//! - (D + 1/r) h_ab contracted with d^b has its value for the given solution (four);
//! - so has the part of (D + 1/r) h_ab along the face without trace (two).
//!
//! The rate of Q_ab gets the difference between the derivative asked for and the one on the grid, times the coefficient of that second
//! derivative in the equations over the weight of the last point. At edges and corners of the grid the terms of the faces are added.

use super::equations::{GhDerivs, GhParams, G, PAIRS, SYM4, point, split};
use super::grid::GhGrid;
use super::stencils::EDGE_WEIGHTS;

/// Σ_a v_a w_a.
fn dot(v: &[f64; 4], w: &[f64; 4]) -> f64 {
    v[0] * w[0] + v[1] * w[1] + v[2] * w[2] + v[3] * w[3]
}

/// S_ab v^b of a symmetric S.
fn on(s: &[f64; 10], v: &[f64; 4]) -> [f64; 4] {
    std::array::from_fn(|a| dot(&std::array::from_fn(|b| s[SYM4[a][b]]), v))
}

/// A face of the grid: the axis it is normal to, and whether it is the upper one.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Face {
    pub axis: usize,
    pub upper: bool,
}

/// A point of a face: the fields, their derivatives (the one through the face being the grid's own at the face), and the distance from the grid's centre.
pub(super) struct FacePoint<'a> {
    pub u: &'a [f64],
    pub d: GhDerivs,
    pub face: Face,
    pub r: f64,
}

/// The directions at a point of a face.
struct Frame {
    d: [f64; 4],
    d_low: [f64; 4],
    m: [f64; 4],
    m_low: [f64; 4],
    /// P_ab, P^ab, and P_a^c at `[a][c]`.
    low: [[f64; 4]; 4],
    up: [[f64; 4]; 4],
    mixed: [[f64; 4]; 4],
    /// The shift through the face over the lapse, β^i n_i/α.
    x: f64,
    /// (γ^aa)^½ of the face's axis a: ∂_c ψ changes by `root` (n_c + x t_c) times the change of the derivative along n.
    root: f64,
    /// The coefficient of ∂_a∂_a ψ in ∂_t Q.
    speed: f64,
}

impl FacePoint<'_> {
    fn frame(&self) -> Frame {
        let s = split(&self.u[G..G + 10]);
        let (a, side) = (self.face.axis, if self.face.upper { 1.0 } else { -1.0 });
        let root = s.gup[a][a].sqrt();
        let normal: [f64; 4] = std::array::from_fn(|c| if c == 0 { 0.0 } else { side * s.gup[a][c - 1] / root });
        let along = side * s.beta_up[a] / root;
        let normal_low: [f64; 4] = std::array::from_fn(|c| if c == 0 { along } else if c == a + 1 { side / root } else { 0.0 });
        let t: [f64; 4] = std::array::from_fn(|c| if c == 0 { 1.0 } else { -s.beta_up[c - 1] } / s.alpha);
        let t_low = [-s.alpha, 0.0, 0.0, 0.0];
        let one = |a: usize, b: usize| (a == b) as u8 as f64;
        Frame {
            d: std::array::from_fn(|a| t[a] + normal[a]),
            d_low: std::array::from_fn(|a| t_low[a] + normal_low[a]),
            m: std::array::from_fn(|a| t[a] - normal[a]),
            m_low: std::array::from_fn(|a| t_low[a] - normal_low[a]),
            low: std::array::from_fn(|a| std::array::from_fn(|b| s.g[a][b] + t_low[a] * t_low[b] - normal_low[a] * normal_low[b])),
            up: std::array::from_fn(|a| std::array::from_fn(|b| s.gi[a][b] + t[a] * t[b] - normal[a] * normal[b])),
            mixed: std::array::from_fn(|a| std::array::from_fn(|c| one(a, c) + t_low[a] * t[c] - normal_low[a] * normal[c])),
            x: along / s.alpha,
            root,
            speed: s.alpha2 * s.gup[a][a] - s.beta_up[a] * s.beta_up[a],
        }
    }

    /// (D + 1/r)(ψ − η)_ab.
    fn outgoing(&self, f: &Frame) -> [f64; 10] {
        std::array::from_fn(|k| {
            let first = [self.u[super::equations::Q + k], self.d.dg[0][k], self.d.dg[1][k], self.d.dg[2][k]];
            dot(&f.d, &first) + (self.u[G + k] - GhGrid::flat(G + k)) / self.r
        })
    }

    /// The same, as a given solution is asked for it.
    pub fn given(&self) -> [f64; 10] {
        self.outgoing(&self.frame())
    }

    /// What has to be added to the derivative of ψ_ab along the face's axis so that all ten conditions hold; the conditions are linear in it.
    fn missing(&self, f: &Frame, p: &GhParams, given: &[f64; 10]) -> [f64; 10] {
        let side = if self.face.upper { 1.0 } else { -1.0 };
        let pt = point(self.u, &self.d, &p.numbers());
        let c: [f64; 4] = std::array::from_fn(|a| pt.hh[a] + pt.trace[a]);
        let have = self.outgoing(f);
        let (out, more) = (f.root * (1.0 + f.x), f.root * (1.0 - f.x));
        // δ, the change of the derivative along n times 1/root: D δ-part is d^c ∂_c → (1 − x) root, as d^c (n_c + x t_c) = 1 − x
        let left: [f64; 10] = std::array::from_fn(|k| (given[k] - have[k]) / more);
        let v = on(&left, &f.d);
        let (v_d, v_m) = (dot(&v, &f.d), dot(&v, &f.m));
        let on_face = |v: &[f64; 4]| -> [f64; 4] { std::array::from_fn(|a| dot(&f.mixed[a], v)) };
        // the constraints: with w_a = m^c δ_ca and the trace τ along the face,
        // δC_a = ½ root [(1 + x) v_a − (1 − x) w_a] − ½ root (n_a + x t_a)(τ − v_m), which must be −C_a
        let trace = (2.0 * dot(&c, &f.d) + out * v_d) / more;
        let w_m = (2.0 * dot(&c, &f.m) + out * trace) / more;
        let (v_on, c_on) = (on_face(&v), on_face(&c));
        let w_on: [f64; 4] = std::array::from_fn(|a| (2.0 * c_on[a] + out * v_on[a]) / more);
        // the part along the face without trace
        let half: [[f64; 4]; 4] = std::array::from_fn(|a| std::array::from_fn(|e| dot(&f.mixed[a], &std::array::from_fn(|c| left[SYM4[c][e]]))));
        let own: f64 = (0..4).map(|a| dot(&f.up[a], &std::array::from_fn(|b| left[SYM4[a][b]]))).sum();
        let (dl, ml) = (&f.d_low, &f.m_low);
        PAIRS.map(|(a, b)| {
            let mut s = 0.25 * (w_m * dl[a] * dl[b] + v_d * ml[a] * ml[b] + v_m * (dl[a] * ml[b] + ml[a] * dl[b]));
            s -= 0.5 * (dl[a] * w_on[b] + dl[b] * w_on[a] + ml[a] * v_on[b] + ml[b] * v_on[a]);
            s += 0.5 * f.low[a][b] * trace + dot(&half[a], &f.mixed[b]) - 0.5 * f.low[a][b] * own;
            side * s
        })
    }

    /// What the face adds to ∂_t Q_ab; `given`: [`Self::given`] of the given solution.
    pub fn change(&self, p: &GhParams, given: &[f64; 10], h: f64) -> [f64; 10] {
        let f = self.frame();
        let weight = if self.face.upper { f.speed } else { -f.speed } / (EDGE_WEIGHTS[0] * h);
        self.missing(&f, p, given).map(|s| weight * s)
    }

    /// The ten conditions, for the tests: C_a, and (D + 1/r)(ψ − η)_ab with its contraction with d^b and its part along the face without trace.
    #[cfg(test)]
    pub fn left(&self, p: &GhParams, given: &[f64; 10]) -> ([f64; 4], [f64; 4], [f64; 10]) {
        let f = self.frame();
        let pt = point(self.u, &self.d, &p.numbers());
        let have = self.outgoing(&f);
        let rest: [f64; 10] = std::array::from_fn(|k| have[k] - given[k]);
        let sum = |g: &dyn Fn(usize, usize) -> f64| (0..16).map(|k| g(k / 4, k % 4)).sum::<f64>();
        let trace = sum(&|a, b| f.up[a][b] * rest[SYM4[a][b]]);
        let wave = PAIRS.map(|(a, b)| sum(&|c, e| f.mixed[a][c] * f.mixed[b][e] * rest[SYM4[c][e]]) - 0.5 * f.low[a][b] * trace);
        (std::array::from_fn(|a| pt.hh[a] + pt.trace[a]), on(&rest, &f.d), wave)
    }
    #[cfg(test)]
    pub fn missing_for_tests(&self, p: &GhParams, given: &[f64; 10]) -> [f64; 10] {
        self.missing(&self.frame(), p, given)
    }
}

/// The speed of the coordinates at a point over that of light, (γ_ij β^i β^j)^½/α.
pub(super) fn shift_speed(u: &[f64]) -> f64 {
    let s = split(&u[G..G + 10]);
    let low: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| s.g[i + 1][j + 1] * s.beta_up[j]).sum());
    ((0..3).map(|i| low[i] * s.beta_up[i]).sum::<f64>()).sqrt() / s.alpha
}

/// The largest shift over the speed of light on the faces that a run may have: half of the largest one that is stable in the linear model
/// of `verification/harmonic-edge/penalty_hole.py`, where it points outwards and falls like 1/r.
pub(super) const SHIFT_LIMIT: f64 = 0.06;

/// Why a shift at the edge is too large, if it is.
pub(super) fn refuse_shift(shift: f64) -> Option<String> {
    (shift > SHIFT_LIMIT).then(|| {
        format!(
            "{NAME}: the shift at the outer edge is {shift:.3} of the speed of light, above the limit {SHIFT_LIMIT}: with a strong shift errors grow at this edge. Move the edge farther from a \
             black hole, to 34 of its masses or more; or use kind = \"fixed\""
        )
    })
}

/// The largest Courant factor of level 1 with the damping γ₀ and its spacing h. The penalty is stiff: its fastest decay, measured in the
/// linear model, is at most (18.5 + 2.8 γ₀h)/h, and the steps of RK4 are stable up to a decay of 2.78 per step; a tenth is left as a margin.
pub(super) fn largest_courant(gamma0: f64, h: f64) -> f64 {
    2.5 / (18.5 + 2.8 * gamma0 * h)
}

/// The largest γ₀h at the edge: stable in the linear model on every grid that was tried; above 6.4 errors grow.
pub(super) const DAMPING_LIMIT: f64 = 3.2;

/// How messages name this edge.
pub(super) const NAME: &str = "[boundary] kind = \"constraint_preserving\"";
