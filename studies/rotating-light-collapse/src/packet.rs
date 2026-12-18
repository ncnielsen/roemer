//! The light pulse with one knob for its rotation: an exact solution of Maxwell's equations in flat space (G = c = 1,
//! Gaussian units, energy density (E² + B²)/8π). It comes in from all sides, focuses at the origin at t ≈ r0 and leaves.
//!
//! With G(u) = (A/√2) exp(−(u − r0)²/2σ²), c = G cos ω(u − r0), s = G sin ω(u − r0), and for a profile q
//! `[q](t, r) = (q(t + r) − q(t − r))/r`, the electric and magnetic dipoles are
//!   p = ([c], κ[s], 0),   m = (0, √(1 − κ²)[s], 0),
//!   E = D(p) − n × ∂_t m′,   B = D(m) + n × ∂_t p′,   D(v) = −(v″ + v′/r) + n (n·(v″ − v′/r)),   ′ = ∂_r, n = x/r.
//! For every κ in [0, 1] the energy, the energy density at the centre as a function of time, the averaged angular
//! pattern, the total momentum (zero) and the centre of energy are the same; only J_z = κ J_max differs.
use std::f64::consts::{FRAC_1_SQRT_2, PI};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Packet { pub amplitude: f64, pub omega: f64, pub sigma: f64, pub r0: f64, pub kappa: f64 }

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] { [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]] }

impl Packet {
    /// The k-th derivatives (k = 0..=3) of c and s at u.
    pub fn profile(&self, u: f64, k: usize) -> [f64; 2] {
        let (x, s2, w) = (u - self.r0, self.sigma * self.sigma, self.omega);
        let g = self.amplitude * FRAC_1_SQRT_2 * (-x * x / (2.0 * s2)).exp();
        // G exp(−iω(u − r0)): its k-th derivative is a polynomial in q = −x/σ² − iω times itself
        let mul = |a: (f64, f64), b: (f64, f64)| (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0);
        let q = (-x / s2, -w);
        let q2 = mul(q, q);
        let poly = match k {
            0 => (1.0, 0.0),
            1 => q,
            2 => (q2.0 - 1.0 / s2, q2.1),
            3 => { let q3 = mul(q2, q); (q3.0 - 3.0 * q.0 / s2, q3.1 - 3.0 * q.1 / s2) }
            _ => panic!("derivatives up to the third"),
        };
        let v = mul(poly, ((w * x).cos(), -(w * x).sin()));
        [g * v.0, -g * v.1]
    }

    /// (E, B) at time t and point x.
    pub fn fields(&self, t: f64, x: [f64; 3]) -> ([f64; 3], [f64; 3]) {
        let (kp, km) = (self.kappa, (1.0 - self.kappa * self.kappa).max(0.0).sqrt());
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        if r < 1e-4 {
            let d3 = self.profile(t, 3);
            return ([-4.0 / 3.0 * d3[0], -4.0 / 3.0 * kp * d3[1], 0.0], [0.0, -4.0 / 3.0 * km * d3[1], 0.0]);
        }
        let n = [x[0] / r, x[1] / r, x[2] / r];
        let gp: [[f64; 2]; 3] = std::array::from_fn(|k| self.profile(t + r, k));
        let gm: [[f64; 2]; 3] = std::array::from_fn(|k| self.profile(t - r, k));
        // v′, v″ and ∂_t v′ of [c] and [s]
        let d1: [f64; 2] = std::array::from_fn(|i| (gp[1][i] + gm[1][i]) / r - (gp[0][i] - gm[0][i]) / (r * r));
        let d2: [f64; 2] = std::array::from_fn(|i| (gp[2][i] - gm[2][i]) / r - 2.0 * (gp[1][i] + gm[1][i]) / (r * r) + 2.0 * (gp[0][i] - gm[0][i]) / (r * r * r));
        let dt: [f64; 2] = std::array::from_fn(|i| (gp[2][i] + gm[2][i]) / r - (gp[1][i] - gm[1][i]) / (r * r));
        let p = |q: [f64; 2]| [q[0], kp * q[1], 0.0];
        let m = |q: [f64; 2]| [0.0, km * q[1], 0.0];
        let dip = |v1: [f64; 3], v2: [f64; 3]| {
            let nb: f64 = (0..3).map(|i| n[i] * (v2[i] - v1[i] / r)).sum();
            std::array::from_fn::<f64, 3, _>(|i| -(v2[i] + v1[i] / r) + n[i] * nb)
        };
        let (ep, bm, cm, cp) = (dip(p(d1), p(d2)), dip(m(d1), m(d2)), cross(n, m(dt)), cross(n, p(dt)));
        (std::array::from_fn(|i| ep[i] - cm[i]), std::array::from_fn(|i| bm[i] + cp[i]))
    }

    /// Flat-space energy U = ⅔∫(c″² + s″²)du and angular momentum J_z = ⅔κ∫(c′s″ − s′c″)du.
    pub fn energy_and_spin(&self) -> (f64, f64) {
        let (n, w) = (20000, 9.0 * self.sigma);
        let h = 2.0 * w / n as f64;
        let (mut u, mut j) = (0.0, 0.0);
        for i in 0..=n {
            let x = self.r0 - w + i as f64 * h;
            let (a, b) = (self.profile(x, 1), self.profile(x, 2));
            u += b[0] * b[0] + b[1] * b[1];
            j += a[0] * b[1] - a[1] * b[0];
        }
        (2.0 / 3.0 * h * u, 2.0 / 3.0 * h * self.kappa * j)
    }
}

/// Energy density and momentum density (E × B)/4π.
pub fn density(e: [f64; 3], b: [f64; 3]) -> (f64, [f64; 3]) {
    ((0..3).map(|i| e[i] * e[i] + b[i] * b[i]).sum::<f64>() / (8.0 * PI), cross(e, b).map(|v| v / (4.0 * PI)))
}

#[cfg(test)]
mod tests {
    use super::*;
    const KAPPAS: [f64; 4] = [1.0, 0.75, 0.3, 0.0];
    fn pulse(kappa: f64) -> Packet { Packet { amplitude: 1.0, omega: 1.0, sigma: 2.0, r0: 8.0, kappa } }

    /// Maxwell's equations by fourth-order differences at scattered points.
    #[test]
    fn solves_maxwell() {
        let h = 2e-3;
        for kappa in KAPPAS { for t in [0.0, 6.0, 9.5] { for q in 0..40 {
            let a = q as f64; let x = [4.0 * (1.3 * a).sin(), 5.0 * (0.7 * a + 1.0).cos(), 3.0 * (2.1 * a).sin() + 0.4];
            let p = pulse(kappa);
            let f = |t: f64, x: [f64; 3]| { let (e, b) = p.fields(t, x); [e, b] };
            let d = |g: &dyn Fn(f64) -> [[f64; 3]; 2]| { let (a, b, c, e) = (g(2.0 * h), g(h), g(-h), g(-2.0 * h)); std::array::from_fn::<[f64; 3], 2, _>(|m| std::array::from_fn(|i| (8.0 * (b[m][i] - c[m][i]) - a[m][i] + e[m][i]) / (12.0 * h))) };
            let dx: [[[f64; 3]; 2]; 3] = std::array::from_fn(|k| d(&|s| { let mut y = x; y[k] += s; f(t, y) }));
            let dt = d(&|s| f(t + s, x));
            let curl = |m: usize| [dx[1][m][2] - dx[2][m][1], dx[2][m][0] - dx[0][m][2], dx[0][m][1] - dx[1][m][0]];
            for i in 0..3 { assert!((dt[0][i] - curl(1)[i]).abs() < 1e-9 && (dt[1][i] + curl(0)[i]).abs() < 1e-9, "κ {kappa} t {t} x {x:?}"); }
            for m in 0..2 { assert!((dx[0][m][0] + dx[1][m][1] + dx[2][m][2]).abs() < 1e-9); }
        } } }
    }

    /// −κ is the mirror image y → −y of κ (E polar, B axial), so J → −J with everything else equal (plan, V3).
    #[test]
    fn minus_kappa_is_the_mirror_image() {
        for kappa in KAPPAS { for t in [0.0, 6.0, 9.5] { for q in 0..40 {
            let a = q as f64; let x = [4.0 * (1.3 * a).sin(), 5.0 * (0.7 * a + 1.0).cos(), 3.0 * (2.1 * a).sin() + 0.4];
            let (e, b) = pulse(kappa).fields(t, x);
            let (em, bm) = pulse(-kappa).fields(t, [x[0], -x[1], x[2]]);
            let (ee, bb) = ([em[0], -em[1], em[2]], [-bm[0], bm[1], -bm[2]]);
            for i in 0..3 { assert!((e[i] - ee[i]).abs() < 1e-13 && (b[i] - bb[i]).abs() < 1e-13, "κ {kappa} t {t} x {x:?}"); }
        } } }
        assert_eq!(pulse(-0.75).energy_and_spin().1, -pulse(0.75).energy_and_spin().1);
    }

    /// Energy, spin and momentum by volume integrals: U the same for every κ, J = κ J_max, P = 0.
    #[test]
    fn only_the_rotation_changes_with_kappa() {
        for kappa in KAPPAS {
            let p = pulse(kappa); let (u, j) = p.energy_and_spin();
            let (h, n) = (0.5, 40i32); let (mut uu, mut jj, mut pp) = (0.0, [0.0; 3], [0.0; 3]);
            for a in -n..=n { for b in -n..=n { for c in -n..=n {
                let x = [a as f64 * h, b as f64 * h, c as f64 * h]; let (e, b) = p.fields(0.0, x); let (rho, s) = density(e, b); let l = cross(x, s);
                uu += rho; for i in 0..3 { jj[i] += l[i]; pp[i] += s[i]; } } } }
            let w = h * h * h;
            println!("κ {kappa}: U {u:.5} ({:.5} by volume), J {j:.5} ({:.5}), |P| {:.1e}", uu * w, jj[2] * w, pp.iter().map(|v| (v * w).abs()).fold(0.0, f64::max));
            assert!((u - 2.12325).abs() < 1e-5 && (j - kappa * 1.62475).abs() < 1e-5);
            assert!((uu * w - u).abs() < 1e-6 && (jj[2] * w - j).abs() < 1e-6 && pp.iter().chain(&jj[..2]).all(|v| (v * w).abs() < 1e-9));
            let centre = |t: f64| { let (e, b) = p.fields(t, [0.0; 3]); density(e, b).0 };
            for t in [6.0, 7.0, 8.0, 9.0] { assert!((centre(t) - { let q = pulse(1.0); let (e, b) = q.fields(t, [0.0; 3]); density(e, b).0 }).abs() < 1e-12); }
        }
    }
}
