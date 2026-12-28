//! Matter models as an extension writes them, through the public interface only: a real scalar field with mass, and copies of two built-in models.
#![allow(dead_code, clippy::needless_range_loop)]

use numerical_relativity::spacetime::matter::{Near, PointMatter, Real, StressEnergy};

/// ∇²φ = m²φ, with Π = (∂_t φ − β^a ∂_a φ)/α.
pub struct Scalar {
    pub m: f64,
}

impl PointMatter for Scalar {
    fn name(&self) -> &str {
        "massive-scalar"
    }
    fn field_names(&self) -> &[&'static str] {
        &["phi", "pi"]
    }
    fn stress_energy<T: Real>(&self, at: &Near<T>) -> StressEnergy<T> {
        let (phi, pi, dphi) = (at.f(0), at.f(1), at.d(0));
        let half = T::c(0.5);
        let potential = T::c(self.m * self.m) * phi * phi;
        let (kinetic, gradient) = (pi * pi, at.dot(&dphi, &dphi));
        let l = half * (kinetic - gradient - potential);
        let rho = half * (kinetic + gradient + potential);
        at.stress_energy(rho, dphi.map(|d| -pi * d), |a, b| dphi[a] * dphi[b] + at.gamma(a, b) * l)
    }
    fn rates<T: Real>(&self, at: &Near<T>, out: &mut [T]) {
        let (phi, pi, dphi, dpi) = (at.f(0), at.f(1), at.d(0), at.d(1));
        out[0] = at.along_shift(&dphi) + at.alpha * pi;
        out[1] = at.along_shift(&dpi) + at.alpha * (at.k * pi + at.laplacian(0) - T::c(self.m * self.m) * phi) + at.dot(&at.dalpha, &dphi);
    }
}

/// A scalar field in the potential V = m² (1 − exp(−φ²))/2, with ln(1 + Π²) and, to reach every case of the logarithm, ln φ as fields beside it.
pub struct Exponential {
    pub m: f64,
    /// With ∇²φ in the rates.
    pub wave: bool,
}

impl PointMatter for Exponential {
    fn name(&self) -> &str {
        "exponential"
    }
    fn field_names(&self) -> &[&'static str] {
        &["phi", "pi", "log", "any"]
    }
    fn stress_energy<T: Real>(&self, at: &Near<T>) -> StressEnergy<T> {
        let v = T::c(0.5 * self.m * self.m) * (T::c(1.0) - (-(at.f(0) * at.f(0))).exp());
        at.stress_energy(v, [T::c(0.0); 3], |a, b| -v * at.gamma(a, b))
    }
    fn rates<T: Real>(&self, at: &Near<T>, out: &mut [T]) {
        let (phi, pi) = (at.f(0), at.f(1));
        out[0] = at.alpha * pi;
        out[1] = -T::c(self.m * self.m) * phi * (-(phi * phi)).exp();
        if self.wave {
            out[1] += at.laplacian(0);
        }
        out[2] = (T::c(1.0) + pi * pi).ln() / phi.exp() - at.f(2);
        let l = phi.ln();
        // (−∞ and what is not a number would spread over the box)
        out[3] = T::choose(phi.gt(T::c(0.0)), l.max(T::c(-1e3)), T::c(0.0)) - at.f(3);
    }
}

const PAIRS: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];

fn sym(i: usize, j: usize) -> usize {
    [[0, 1, 2], [1, 3, 4], [2, 4, 5]][i][j]
}

/// ∂_k γ^ij and ∂_k √γ.
fn slopes<T: Real>(at: &Near<T>) -> ([[T; 6]; 3], [T; 3]) {
    let zero = T::c(0.0);
    let (mut dgi, mut dsq) = ([[zero; 6]; 3], [zero; 3]);
    for k in 0..3 {
        for (c, (a, b)) in PAIRS.into_iter().enumerate() {
            let mut v = zero;
            for i in 0..3 {
                for j in 0..3 {
                    v -= at.up(a, i) * at.dgamma(k, i, j) * at.up(j, b);
                }
            }
            dgi[k][c] = v;
        }
        let mut tr = zero;
        for a in 0..3 {
            for b in 0..3 {
                tr += at.up(a, b) * at.dgamma(k, a, b);
            }
        }
        dsq[k] = T::c(0.5) * at.sqrt_det() * tr;
    }
    (dgi, dsq)
}

fn wave<T: Real>(pi: T, psi: &[T; 3], dpi: &[T; 3], dpsi: &[[T; 3]; 3], at: &Near<T>) -> (T, T, [T; 3]) {
    let (alpha, beta) = (at.alpha, &at.beta);
    let sqrtg = at.sqrt_det();
    let (dgi, dsq) = slopes(at);
    let phidot = alpha * pi + beta[0] * psi[0] + beta[1] * psi[1] + beta[2] * psi[2];
    let psidot = std::array::from_fn(|i| {
        let mut v = at.dalpha[i] * pi + alpha * dpi[i];
        for j in 0..3 {
            v += at.dbeta[i][j] * psi[j] + beta[j] * dpsi[j][i];
        }
        v
    });
    let mut div = T::c(0.0);
    for i in 0..3 {
        for j in 0..3 {
            let g = at.up(i, j);
            div += (at.dalpha[i] * sqrtg * g + alpha * dsq[i] * g + alpha * sqrtg * dgi[i][sym(i, j)]) * psi[j] + alpha * sqrtg * g * dpsi[j][i];
        }
    }
    (phidot, beta[0] * dpi[0] + beta[1] * dpi[1] + beta[2] * dpi[2] + div / sqrtg + alpha * at.k * pi, psidot)
}

/// The complex scalar field of boson stars with the solitonic potential, first-order form in ten fields: a copy of the built-in model.
pub struct Solitonic {
    pub sigma0: f64,
}

impl Solitonic {
    fn potential<T: Real>(&self, a2: T) -> (T, T) {
        let n = T::c;
        let s2 = n(self.sigma0 * self.sigma0);
        let f = n(1.0) - n(2.0) * a2 / s2;
        (a2 * f * f, f * f - n(4.0) * a2 * f / s2)
    }
}

impl PointMatter for Solitonic {
    fn name(&self) -> &str {
        "solitonic-copy"
    }
    fn field_names(&self) -> &[&'static str] {
        &["phi_re", "phi_im", "pi_re", "pi_im", "a1", "a2", "a3", "b1", "b2", "b3"]
    }
    fn stress_energy<T: Real>(&self, at: &Near<T>) -> StressEnergy<T> {
        let n = T::c;
        let (v, _) = self.potential(at.f(0) * at.f(0) + at.f(1) * at.f(1));
        let p2 = at.f(2) * at.f(2) + at.f(3) * at.f(3);
        let mut q2 = n(0.0);
        for c in 0..2 {
            let psi = [at.f(4 + 3 * c), at.f(5 + 3 * c), at.f(6 + 3 * c)];
            for i in 0..3 {
                for j in 0..3 {
                    q2 += at.up(i, j) * psi[i] * psi[j];
                }
            }
        }
        StressEnergy {
            rho: n(0.5) * (p2 + q2) + n(0.5) * v,
            s_i: std::array::from_fn(|i| -at.f(2) * at.f(4 + i) - at.f(3) * at.f(7 + i)),
            s_ij: std::array::from_fn(|c| {
                let (i, j) = PAIRS[c];
                at.f(4 + i) * at.f(4 + j) + at.f(7 + i) * at.f(7 + j) - n(0.5) * at.gamma(i, j) * (q2 - p2 + v)
            }),
            s: -n(0.5) * q2 + n(1.5) * p2 - n(1.5) * v,
        }
    }
    fn rates<T: Real>(&self, at: &Near<T>, out: &mut [T]) {
        let (_, dv) = self.potential(at.f(0) * at.f(0) + at.f(1) * at.f(1));
        for c in 0..2 {
            let o = 4 + 3 * c;
            let (phi, pi, psi) = wave(at.f(2 + c), &[at.f(o), at.f(o + 1), at.f(o + 2)], &at.d(2 + c), &[at.d(o), at.d(o + 1), at.d(o + 2)], at);
            out[c] = phi;
            out[2 + c] = pi - at.alpha * dv * at.f(c);
            out[o..o + 3].copy_from_slice(&psi);
        }
    }
}

const PHI: usize = 0;
const A: usize = 2;
const E: usize = 8;
const B: usize = 14;
const Z: usize = 20;

/// The complex Proca field in 22 fields: a copy of the built-in model.
pub struct Proca {
    pub mu: f64,
    pub kappa: f64,
}

impl PointMatter for Proca {
    fn name(&self) -> &str {
        "proca-copy"
    }
    fn field_names(&self) -> &[&'static str] {
        &["p1", "p2", "a1", "a2", "a3", "a4", "a5", "a6", "e1", "e2", "e3", "e4", "e5", "e6", "b1", "b2", "b3", "b4", "b5", "b6", "z1", "z2"]
    }
    fn stress_energy<T: Real>(&self, at: &Near<T>) -> StressEnergy<T> {
        let (n, zero) = (T::c, T::c(0.0));
        let sq = at.sqrt_det();
        let mu2 = n(self.mu * self.mu);
        let mut e2 = zero;
        let mut b2 = zero;
        let mut a2 = zero;
        let mut p2 = zero;
        let mut s_i = [zero; 3];
        let mut s_ij = [zero; 6];
        for c in 0..2 {
            let phi = at.f(PHI + c);
            let a = [at.f(A + 3 * c), at.f(A + 3 * c + 1), at.f(A + 3 * c + 2)];
            let e = [at.f(E + 3 * c), at.f(E + 3 * c + 1), at.f(E + 3 * c + 2)];
            let b = [at.f(B + 3 * c), at.f(B + 3 * c + 1), at.f(B + 3 * c + 2)];
            let mut el = [zero; 3];
            let mut bl = [zero; 3];
            for i in 0..3 {
                for j in 0..3 {
                    el[i] += at.gamma(i, j) * e[j];
                    bl[i] += at.gamma(i, j) * b[j];
                }
                bl[i] = bl[i] / sq;
            }
            for i in 0..3 {
                e2 += el[i] * e[i];
                b2 += bl[i] * b[i];
                for j in 0..3 {
                    a2 += at.up(i, j) * a[i] * a[j];
                }
            }
            p2 += phi * phi;
            // ε_ijk E^j B^k = [ijk] E^j b^k
            s_i[0] += e[1] * b[2] - e[2] * b[1] + mu2 * phi * a[0];
            s_i[1] += e[2] * b[0] - e[0] * b[2] + mu2 * phi * a[1];
            s_i[2] += e[0] * b[1] - e[1] * b[0] + mu2 * phi * a[2];
            for i in 0..3 {
                for j in i..3 {
                    s_ij[sym(i, j)] += -(el[i] * el[j] + bl[i] * bl[j]) + mu2 * a[i] * a[j];
                }
            }
        }
        // b2 so far sums γ_ij b^i b^j/√γ: one more 1/√γ makes B²
        b2 = b2 / sq;
        let em = n(0.5) * (e2 + b2);
        for i in 0..3 {
            for j in i..3 {
                s_ij[sym(i, j)] += at.gamma(i, j) * (em - n(0.5) * mu2 * (a2 - p2));
            }
        }
        StressEnergy { rho: em + n(0.5) * mu2 * (p2 + a2), s_i, s_ij, s: em + mu2 * (n(1.5) * p2 - n(0.5) * a2) }
    }
    fn rates<T: Real>(&self, at: &Near<T>, out: &mut [T]) {
        let (n, zero) = (T::c, T::c(0.0));
        let sq = at.sqrt_det();
        let mu2 = n(self.mu * self.mu);
        let al = at.alpha;
        let be = &at.beta;
        let (dgi, dsq) = slopes(at);
        for c in 0..2 {
            let (io_phi, io_a, io_e, io_b, io_z) = (PHI + c, A + 3 * c, E + 3 * c, B + 3 * c, Z + c);
            let phi = at.f(io_phi);
            let z = at.f(io_z);
            let a = [at.f(io_a), at.f(io_a + 1), at.f(io_a + 2)];
            let e = [at.f(io_e), at.f(io_e + 1), at.f(io_e + 2)];
            let b = [at.f(io_b), at.f(io_b + 1), at.f(io_b + 2)];
            let mut au = [zero; 3];
            let mut el = [zero; 3];
            let mut bl = [zero; 3];
            for i in 0..3 {
                for j in 0..3 {
                    au[i] += at.up(i, j) * a[j];
                    el[i] += at.gamma(i, j) * e[j];
                    bl[i] += at.gamma(i, j) * b[j];
                }
            }
            // Φ: −a^i ∂_i α + α (K Φ − D_i a^i − Z) + β^i ∂_i Φ
            let mut diva = zero;
            let mut adal = zero;
            let mut bdphi = zero;
            for i in 0..3 {
                for j in 0..3 {
                    diva += dgi[i][sym(i, j)] * a[j] + at.up(i, j) * at.d(io_a + j)[i];
                }
                diva += au[i] * dsq[i] / sq;
                adal += au[i] * at.dalpha[i];
                bdphi += be[i] * at.d(io_phi)[i];
            }
            out[io_phi] = -adal + al * (at.k * phi - diva - z) + bdphi;
            // a_i: −α (E_i + ∂_i Φ) − Φ ∂_i α + β^j ∂_j a_i + a_j ∂_i β^j
            for i in 0..3 {
                let mut v = -al * (el[i] + at.d(io_phi)[i]) - phi * at.dalpha[i];
                for j in 0..3 {
                    v += be[j] * at.d(io_a + i)[j] + a[j] * at.dbeta[i][j];
                }
                out[io_a + i] = v;
            }
            // E^i: α K E^i + α γ^ij ∂_j Z + α μ² a^i + (1/√γ)[ijk] ∂_j(α γ_kl b^l/√γ) + β^j ∂_j E^i − E^j ∂_j β^i
            let mut q = [[zero; 3]; 3]; // q[j][k] = ∂_j(α γ_kl b^l/√γ)
            for j in 0..3 {
                for k in 0..3 {
                    let mut v = at.dalpha[j] * bl[k];
                    for l in 0..3 {
                        v += al * at.dgamma(j, k, l) * b[l] + al * at.gamma(k, l) * at.d(io_b + l)[j];
                    }
                    q[j][k] = v / sq - al * bl[k] * dsq[j] / (sq * sq);
                }
            }
            let curl = [q[1][2] - q[2][1], q[2][0] - q[0][2], q[0][1] - q[1][0]];
            for i in 0..3 {
                let mut v = al * at.k * e[i] + al * mu2 * au[i] + curl[i] / sq;
                for j in 0..3 {
                    v += al * at.up(i, j) * at.d(io_z)[j] + be[j] * at.d(io_e + i)[j] - e[j] * at.dbeta[j][i];
                }
                out[io_e + i] = v;
            }
            // b^i: [ijk] ∂_j W_k, W_k = −α γ_kl E^l − (β × b)_k
            let mut dw = [[zero; 3]; 3];
            for j in 0..3 {
                let db = [at.d(io_b)[j], at.d(io_b + 1)[j], at.d(io_b + 2)[j]];
                let dbe = &at.dbeta[j];
                let cr1 = [dbe[1] * b[2] - dbe[2] * b[1], dbe[2] * b[0] - dbe[0] * b[2], dbe[0] * b[1] - dbe[1] * b[0]];
                let cr2 = [be[1] * db[2] - be[2] * db[1], be[2] * db[0] - be[0] * db[2], be[0] * db[1] - be[1] * db[0]];
                for k in 0..3 {
                    let mut v = -at.dalpha[j] * el[k];
                    for l in 0..3 {
                        v -= al * at.dgamma(j, k, l) * e[l] + al * at.gamma(k, l) * at.d(io_e + l)[j];
                    }
                    dw[j][k] = v - cr1[k] - cr2[k];
                }
            }
            out[io_b] = dw[1][2] - dw[2][1];
            out[io_b + 1] = dw[2][0] - dw[0][2];
            out[io_b + 2] = dw[0][1] - dw[1][0];
            // Z: α (D_i E^i + μ² Φ − κ Z) + β^i ∂_i Z
            let mut dive = zero;
            let mut bdz = zero;
            for i in 0..3 {
                dive += at.d(io_e + i)[i] + e[i] * dsq[i] / sq;
                bdz += be[i] * at.d(io_z)[i];
            }
            out[io_z] = al * (dive + mu2 * phi - n(self.kappa) * z) + bdz;
        }
    }
}
