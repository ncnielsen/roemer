//! The Kerr–Schild background (spin along z) and the exact stationary scalar field on it.
//!
//! g_ab = η_ab + 2H l_a l_b, H = M r³/(r⁴ + a²z²), l_i = ((rx + ay)/(r² + a²), (ry − ax)/(r² + a²), z/r), r the
//! Boyer–Lindquist (= Kerr–Schild) radius. Because l is null for η, g^ab = η^ab − 2H l^a l^b, so
//! α² = 1/(1 + 2H), β^i = 2H l_i/(1 + 2H), γ^ij = δ^ij − 2H l_i l_j/(1 + 2H), √γ = √(1 + 2H) and α√γ = 1.
//!
//! The hole moves by a time-dependent translation: x = ξ + c(t). This is an exact coordinate change of Kerr (the
//! slices are the Kerr–Schild slices, the lapse and spatial metric are those at ξ, the shift is β(ξ) − ċ), so every
//! stationary solution ψ_s(ξ) stays an exact solution, ψ(t, x) = ψ_s(x − c(t)).
//!
//! The scalar equation □ψ = 0 in conservative form with P = √γ (∂_tψ − β^i∂_iψ)/α:
//!   ∂_t ψ = P/(1 + 2H) + β^i ∂_iψ,
//!   ∂_t P = ∂_i(β^i P + γ^ij ∂_jψ)            (α√γ γ^ij = γ^ij because α√γ = 1).
//!
//! Stationary solutions regular on the horizon: for ω = 0 and m = 0 the radial equation is (Δ R')' = l(l + 1) R with
//! Δ = (r − M)² − κ², κ² = M² − a², i.e. Legendre's equation in X = (r − M)/κ; with the angular Legendre functions,
//! ψ = P_l(X) P_l(cos θ), cos θ = z/r. The field used here is even in z (the runs use the z → −z symmetry):
//!   ψ_s = 1 + q κ² P₂(X) P₂(cos θ),  q = 0.3.

/// A Kerr hole of mass `m` and spin parameter `a` (along z).
#[derive(Clone, Copy, Debug)]
pub struct Kerr {
    pub m: f64,
    pub a: f64,
}

/// The weight of the l = 2 part of the stationary field.
pub const Q2: f64 = 0.3;

/// The background at one point: 1/(1 + 2H), the shift (without the hole's velocity) and γ^ij (xx, xy, xz, yy, yz, zz).
#[derive(Clone, Copy, Debug, Default)]
pub struct Background {
    pub a0: f64,
    pub beta: [f64; 3],
    pub gup: [f64; 6],
}

impl Kerr {
    pub fn r_plus(&self) -> f64 {
        self.m + (self.m * self.m - self.a * self.a).sqrt()
    }

    /// Kerr–Schild radius r, H and l_i at the position ξ relative to the hole.
    #[inline]
    pub fn hl(&self, x: f64, y: f64, z: f64) -> (f64, f64, [f64; 3]) {
        let a = self.a;
        let b = x * x + y * y + z * z - a * a;
        let r2 = 0.5 * (b + (b * b + 4.0 * a * a * z * z).sqrt());
        let r = r2.sqrt();
        let h = self.m * r * r2 / (r2 * r2 + a * a * z * z);
        let den = r2 + a * a;
        (r, h, [(r * x + a * y) / den, (r * y - a * x) / den, z / r])
    }

    /// The radius r alone.
    #[inline]
    pub fn r(&self, x: f64, y: f64, z: f64) -> f64 {
        let a = self.a;
        let b = x * x + y * y + z * z - a * a;
        (0.5 * (b + (b * b + 4.0 * a * a * z * z).sqrt())).sqrt()
    }

    #[inline]
    pub fn background(&self, x: f64, y: f64, z: f64) -> Background {
        let (_, h, l) = self.hl(x, y, z);
        let f = 2.0 * h / (1.0 + 2.0 * h);
        Background {
            a0: 1.0 / (1.0 + 2.0 * h),
            beta: [f * l[0], f * l[1], f * l[2]],
            gup: [1.0 - f * l[0] * l[0], -f * l[0] * l[1], -f * l[0] * l[2], 1.0 - f * l[1] * l[1], -f * l[1] * l[2], 1.0 - f * l[2] * l[2]],
        }
    }

    /// The exact stationary field at ξ: (ψ_s, P_s), P_s = −2H l^i ∂_iψ_s (from P = √γ(∂_tψ − β·∇ψ)/α with
    /// ∂_tψ = −ċ·∇ψ_s and the shift β − ċ: the hole's velocity drops out).
    #[inline]
    pub fn exact(&self, x: f64, y: f64, z: f64) -> (f64, f64) {
        let (psi, grad) = self.exact_grad(x, y, z);
        let (_, h, l) = self.hl(x, y, z);
        (psi, -2.0 * h * (l[0] * grad[0] + l[1] * grad[1] + l[2] * grad[2]))
    }

    /// ψ_s and its gradient.
    #[inline]
    pub fn exact_grad(&self, x: f64, y: f64, z: f64) -> (f64, [f64; 3]) {
        let (m, a) = (self.m, self.a);
        let k2 = m * m - a * a;
        let b = x * x + y * y + z * z - a * a;
        let s = (b * b + 4.0 * a * a * z * z).sqrt();
        let r = (0.5 * (b + s)).sqrt();
        let c = z / r;
        let u = r - m;
        let p2c = 0.5 * (3.0 * c * c - 1.0);
        let p2x = 0.5 * (3.0 * u * u - k2);
        let psi = 1.0 + Q2 * p2x * p2c;
        let f_r = Q2 * 3.0 * u * p2c;
        let f_c = Q2 * p2x * 3.0 * c;
        // r⁴ − b r² − a² z² = 0  ⇒  ∂_i r = (r² x_i + a² z δ_iz)/(r (2r² − b)), 2r² − b = s
        let den = r * s;
        let dr = [r * r * x / den, r * r * y / den, (r * r * z + a * a * z) / den];
        let dc = [-z * dr[0] / (r * r), -z * dr[1] / (r * r), 1.0 / r - z * dr[2] / (r * r)];
        (psi, [f_r * dr[0] + f_c * dc[0], f_r * dr[1] + f_c * dc[1], f_r * dr[2] + f_c * dc[2]])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gradient_matches_finite_differences() {
        let k = Kerr { m: 1.0, a: 0.7 };
        for &(x, y, z) in &[(2.1, -0.4, 0.9), (-1.3, 1.7, -0.5), (0.4, 0.3, 2.6)] {
            let (_, g) = k.exact_grad(x, y, z);
            let e = 1e-5;
            let f = |dx: f64, dy: f64, dz: f64| k.exact_grad(x + dx, y + dy, z + dz).0;
            let fd = [(f(e, 0., 0.) - f(-e, 0., 0.)) / (2. * e), (f(0., e, 0.) - f(0., -e, 0.)) / (2. * e), (f(0., 0., e) - f(0., 0., -e)) / (2. * e)];
            for i in 0..3 {
                assert!((g[i] - fd[i]).abs() < 1e-8, "{i}: {} vs {}", g[i], fd[i]);
            }
        }
    }

    /// α√γ = 1 and γ^ij is the inverse of δ_ij + 2H l_i l_j.
    #[test]
    fn inverse_metric() {
        let k = Kerr { m: 1.0, a: 0.7 };
        let (_, h, l) = k.hl(1.4, -0.6, 0.8);
        let ll: f64 = l.iter().map(|v| v * v).sum();
        assert!((ll - 1.0).abs() < 1e-12, "l is not unit: {ll}");
        let bg = k.background(1.4, -0.6, 0.8);
        let g = |i: usize, j: usize| bg.gup[[[0, 1, 2], [1, 3, 4], [2, 4, 5]][i][j]];
        for i in 0..3 {
            for j in 0..3 {
                let mut s = 0.0;
                for m in 0..3 {
                    s += g(i, m) * (if m == j { 1.0 } else { 0.0 } + 2.0 * h * l[m] * l[j]);
                }
                assert!((s - if i == j { 1.0 } else { 0.0 }).abs() < 1e-12);
            }
        }
    }
}
