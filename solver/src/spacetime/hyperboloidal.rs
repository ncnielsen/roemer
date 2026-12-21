//! Hyperboloidal slices (roadmap 7j), **experimental**: the spherically symmetric wave equation on slices that reach
//! future null infinity, so that the wave is read off at 𝓘⁺ itself, with no extraction radius and no extrapolation.
//!
//! This is a first, minimal piece, not yet coupled to Einstein's equations. Flat spacetime, ψ = r φ for an l = 0 field
//! (φ solves □φ = 0, so −∂²_t ψ + ∂²_r ψ = 0), in hyperboloidal coordinates (τ, ρ) with a compactified radius:
//!
//! r = 2ρ / (1 − ρ²),  t = τ + (1 + ρ²) / (1 − ρ²),  0 ≤ ρ ≤ 1,
//!
//! so that ρ = 1 is 𝓘⁺ and t − r = τ + (1 − ρ)/(1 + ρ) there equals τ: the slices τ = const are the hyperboloids
//! t − τ = √(1 + r²), and τ at ρ = 1 is retarded time (the construction of hyperboloidal compactification with
//! scri-fixing, Zenginoğlu 2008, arXiv:0712.4333). With π = ∂_τ ψ and c(ρ) = (1 − ρ²)² / (2(1 + ρ²)) the equation becomes
//!
//! ∂_τ ψ = π,  ∂_τ π = ½(1 + ρ²) ∂_ρ(c ∂_ρ ψ) − (1 − ρ²)/(1 + ρ²) π − 2ρ ∂_ρ π,
//!
//! regular on the whole interval: at ρ = 1, c and c′ vanish and the equation is ∂_τ π = −2 ∂_ρ π, a wave leaving the
//! grid, so 𝓘⁺ needs no boundary condition. At the centre ψ = 0 (ψ is odd in ρ). Fourth-order differences (one-sided at
//! 𝓘⁺, by odd reflection at the centre) and the classical fourth-order Runge–Kutta step.
//!
//! The known answer ([`exact`]): every ψ = f(t − r) − f(t + r) solves it, and at 𝓘⁺ ψ = f(τ).

/// The field on N + 1 points ρ_i = i/N.
#[derive(Clone, Debug)]
pub struct HyperboloidalWave {
    pub n: usize,
    pub psi: Vec<f64>,
    pub pi: Vec<f64>,
    pub tau: f64,
}

/// c(ρ) = (1 − ρ²)² / (2(1 + ρ²)).
fn c_of(rho: f64) -> f64 {
    let a = 1.0 - rho * rho;
    a * a / (2.0 * (1.0 + rho * rho))
}

/// The Minkowski coordinates (t, r) of (τ, ρ), ρ < 1.
pub fn minkowski(tau: f64, rho: f64) -> (f64, f64) {
    let a = 1.0 - rho * rho;
    (tau + (1.0 + rho * rho) / a, 2.0 * rho / a)
}

/// ψ = f(t − r) − f(t + r) and its τ derivative at (τ, ρ), written so that ρ = 1 is exact: t − r = τ + (1 − ρ)/(1 + ρ),
/// t + r = τ + (1 + ρ)/(1 − ρ) (f must vanish at +∞, where the second term goes at 𝓘⁺).
pub fn exact(f: &dyn Fn(f64) -> f64, df: &dyn Fn(f64) -> f64, tau: f64, rho: f64) -> (f64, f64) {
    let u = tau + (1.0 - rho) / (1.0 + rho);
    if rho >= 1.0 {
        return (f(u), df(u));
    }
    let v = tau + (1.0 + rho) / (1.0 - rho);
    (f(u) - f(v), df(u) - df(v))
}

/// First derivative, fourth order: centred inside, odd reflection at i = 0, one-sided at the last two points.
fn d1(u: &[f64], h: f64, out: &mut [f64]) {
    let n = u.len() - 1;
    let at = |i: isize| -> f64 { if i < 0 { -u[(-i) as usize] } else { u[i as usize] } };
    for i in 0..=n {
        let k = i as isize;
        out[i] = if i + 2 <= n {
            (at(k - 2) - 8.0 * at(k - 1) + 8.0 * at(k + 1) - at(k + 2)) / (12.0 * h)
        } else if i + 1 == n {
            (-u[i - 3] + 6.0 * u[i - 2] - 18.0 * u[i - 1] + 10.0 * u[i] + 3.0 * u[i + 1]) / (12.0 * h)
        } else {
            (3.0 * u[i - 4] - 16.0 * u[i - 3] + 36.0 * u[i - 2] - 48.0 * u[i - 1] + 25.0 * u[i]) / (12.0 * h)
        };
    }
}

/// d1 of an even function (c ∂_ρ ψ is even when ψ is odd): even reflection at i = 0, the rest as [`d1`].
fn d1_even(u: &[f64], h: f64, out: &mut [f64]) {
    d1(u, h, out);
    let at = |i: isize| -> f64 { u[i.unsigned_abs()] };
    for (i, o) in out.iter_mut().enumerate().take(2) {
        let k = i as isize;
        *o = (at(k - 2) - 8.0 * at(k - 1) + 8.0 * at(k + 1) - at(k + 2)) / (12.0 * h);
    }
}

impl HyperboloidalWave {
    /// N + 1 points, set from `exact` with f at τ.
    pub fn from_exact(n: usize, tau: f64, f: &dyn Fn(f64) -> f64, df: &dyn Fn(f64) -> f64) -> Self {
        assert!(n >= 8, "at least 8 intervals");
        let (mut psi, mut pi) = (vec![0.0; n + 1], vec![0.0; n + 1]);
        for i in 0..=n {
            let (p, q) = exact(f, df, tau, i as f64 / n as f64);
            psi[i] = p;
            pi[i] = q;
        }
        psi[0] = 0.0;
        pi[0] = 0.0;
        HyperboloidalWave { n, psi, pi, tau }
    }

    fn rates(&self, psi: &[f64], pi: &[f64], dpsi: &mut [f64], dpi: &mut [f64]) {
        let n = self.n;
        let h = 1.0 / n as f64;
        let mut tmp = vec![0.0; n + 1];
        d1(psi, h, &mut tmp);
        for i in 0..=n {
            tmp[i] *= c_of(i as f64 * h);
        }
        let mut flux = vec![0.0; n + 1];
        d1_even(&tmp, h, &mut flux);
        let mut dpi_r = vec![0.0; n + 1];
        d1(pi, h, &mut dpi_r);
        for i in 0..=n {
            let r = i as f64 * h;
            dpsi[i] = pi[i];
            dpi[i] = 0.5 * (1.0 + r * r) * flux[i] - (1.0 - r * r) / (1.0 + r * r) * pi[i] - 2.0 * r * dpi_r[i];
        }
        dpsi[0] = 0.0;
        dpi[0] = 0.0;
    }

    /// One fourth-order Runge–Kutta step of length `dt`.
    pub fn step(&mut self, dt: f64) {
        let m = self.n + 1;
        let (p0, q0) = (self.psi.clone(), self.pi.clone());
        let mut k = [(vec![0.0; m], vec![0.0; m]), (vec![0.0; m], vec![0.0; m]), (vec![0.0; m], vec![0.0; m]), (vec![0.0; m], vec![0.0; m])];
        let (mut p, mut q) = (p0.clone(), q0.clone());
        for s in 0..4 {
            let (dp, dq) = &mut k[s];
            self.rates(&p, &q, dp, dq);
            if s < 3 {
                let w = if s == 2 { dt } else { 0.5 * dt };
                for i in 0..m {
                    p[i] = p0[i] + w * k[s].0[i];
                    q[i] = q0[i] + w * k[s].1[i];
                }
            }
        }
        for i in 0..m {
            self.psi[i] = p0[i] + dt / 6.0 * (k[0].0[i] + 2.0 * k[1].0[i] + 2.0 * k[2].0[i] + k[3].0[i]);
            self.pi[i] = q0[i] + dt / 6.0 * (k[0].1[i] + 2.0 * k[1].1[i] + 2.0 * k[2].1[i] + k[3].1[i]);
        }
        self.tau += dt;
    }

    /// ψ at 𝓘⁺ (ρ = 1): the wave as a function of retarded time τ.
    pub fn at_scri(&self) -> f64 {
        self.psi[self.n]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The largest error of ψ at 𝓘⁺ over τ in [0, 6] against the exact f(τ): an ingoing Gaussian (at τ = 0 near
    /// ρ = 1/3) runs through the centre and out to 𝓘⁺, where it arrives near τ = 2.
    fn scri_error(n: usize) -> f64 {
        let f = |x: f64| (-(x - 2.0) * (x - 2.0) / 0.25).exp();
        let df = |x: f64| -2.0 * (x - 2.0) / 0.25 * (-(x - 2.0) * (x - 2.0) / 0.25).exp();
        let mut w = HyperboloidalWave::from_exact(n, 0.0, &f, &df);
        let dt = 0.2 / n as f64;
        let steps = (6.0 / dt).round() as usize;
        let mut err: f64 = 0.0;
        for _ in 0..steps {
            w.step(dt);
            err = err.max((w.at_scri() - f(w.tau)).abs());
        }
        err
    }

    /// Long after the wave has left through 𝓘⁺ nothing is left and nothing grows (to τ = 60, 30 crossings).
    #[test]
    fn nothing_grows_after_the_wave_has_left() {
        let f = |x: f64| (-(x - 2.0) * (x - 2.0) / 0.25).exp();
        let df = |x: f64| -2.0 * (x - 2.0) / 0.25 * (-(x - 2.0) * (x - 2.0) / 0.25).exp();
        let n = 100;
        let mut w = HyperboloidalWave::from_exact(n, 0.0, &f, &df);
        let dt = 0.2 / n as f64;
        for _ in 0..(60.0 / dt).round() as usize {
            w.step(dt);
        }
        let big = w.psi.iter().chain(&w.pi).fold(0.0f64, |m, x| m.max(x.abs()));
        assert!(big < 1e-6, "left after the wave: {big:e}");
    }

    /// The exact solution satisfies the coordinate change: t − r and t + r as written equal those of (t, r).
    #[test]
    fn the_coordinates_are_the_hyperboloids() {
        for &(tau, rho) in &[(0.0, 0.0), (0.3, 0.5), (1.0, 0.9), (2.0, 0.999)] {
            let (t, r) = minkowski(tau, rho);
            assert!((t - r - (tau + (1.0 - rho) / (1.0 + rho))).abs() < 1e-9 * t.abs().max(1.0));
            assert!(((t - tau).powi(2) - r * r - 1.0).abs() < 1e-8 * (1.0 + r * r));
        }
    }

    /// Known answer and convergence (D30): the wave at 𝓘⁺ converges to f(τ) at fourth order.
    #[test]
    fn the_wave_at_scri_converges_at_fourth_order() {
        let e: Vec<f64> = [100, 200, 400].iter().map(|&n| scri_error(n)).collect();
        let (o1, o2) = ((e[0] / e[1]).log2(), (e[1] / e[2]).log2());
        eprintln!("errors at scri {e:?}, orders {o1:.2} {o2:.2}");
        assert!(e[2] < 1e-5, "error {:e}", e[2]);
        assert!(o1 > 3.5 && o2 > 3.5, "orders {o1} {o2}");
    }
}
