//! What the grid's loop body does at one interior point (z4c_grid.rs, `rhs_with_floor`, vacuum), over a scalar `R` and a
//! way `at` to read a field near the point. The expressions are those of the project's source.
use super::physics::*;
use super::real::*;
pub use numerical_relativity::spacetime::z4c::{sym6, DriverCoefficient, Formulation, Lapse, SYM6, Z4C_FIELDS, Z_ALPHA, Z_AT, Z_BETA, Z_CHI, Z_GAM, Z_GT, Z_KHAT, Z_THETA};
const F: usize = Z4C_FIELDS;

#[derive(Clone, Copy)]
pub enum Shift<R> { Frozen, GammaDriver { eta: R, coefficient: DriverCoefficient }, Harmonic }
#[derive(Clone, Copy)]
pub struct Gauge<R> { pub lapse: Lapse, pub shift: Shift<R> }
#[derive(Clone, Copy)]
pub struct Z4cParams<R> { pub formulation: Formulation, pub damping: Damping<R>, pub gauge: Gauge<R>, pub ko_shift_weight: Option<R>, pub ricci_metric: bool, pub sqrt_chi: bool, pub dissipate: bool }
impl<R: Real> Z4cParams<R> {
    #[inline(always)]
    pub fn ricci_gamma_from_metric(&self) -> bool { self.formulation == Formulation::Bssn || self.ricci_metric }
}

/// The values of the fields near the point.
pub trait Near<R>: Copy { fn at(self, f: usize, off: [isize; 3]) -> R; }

#[inline(always)]
fn axis(a: usize, k: isize) -> [isize; 3] { let mut o = [0; 3]; o[a] = k; o }
#[inline(always)]
fn d1<R: Real>(n: impl Near<R>, a: usize, f: usize, h: R) -> R {
    let u = |k| n.at(f, axis(a, k));
    (-u(2) + R::c(8.0) * u(1) - R::c(8.0) * u(-1) + u(-2)) / (R::c(12.0) * h)
}
#[inline(always)]
fn d2<R: Real>(n: impl Near<R>, a: usize, b: usize, f: usize, h: R) -> R {
    let h2 = h * h;
    if a == b {
        let u = |k| n.at(f, axis(a, k));
        return (-u(2) + R::c(16.0) * u(1) - R::c(30.0) * u(0) + R::c(16.0) * u(-1) - u(-2)) / (R::c(12.0) * h2);
    }
    let w = [1.0, -8.0, 0.0, 8.0, -1.0];
    let mut s = R::c(0.0);
    for i in 0..5 {
        for j in 0..5 {
            if w[i] != 0.0 && w[j] != 0.0 {
                let mut o = [0; 3];
                o[a] = i as isize - 2;
                o[b] = j as isize - 2;
                s += R::c(w[i]) * R::c(w[j]) * n.at(f, o);
            }
        }
    }
    s / (R::c(144.0) * h2)
}

#[inline(always)]
pub fn rhs_point<R: Real>(n: impl Near<R>, h: R, eps_ko: R, p: &Z4cParams<R>, chi_floor: R) -> [R; F] {
    let z = R::c(0.0);
    let u: [R; F] = std::array::from_fn(|f| n.at(f, [0; 3]));
    let mut d = Z4cDerivs { dchi: [z; 3], ddchi: [z; 9], dgt: [[z; 6]; 3], ddgt: [[z; 6]; 9], dkhat: [z; 3], dtheta: [z; 3], dgam: [[z; 3]; 3], dalpha: [z; 3], ddalpha: [z; 9], dbeta: [[z; 3]; 3], ddbeta: [[z; 3]; 9] };
    for k in 0..3 {
        d.dchi[k] = d1(n, k, Z_CHI, h);
        d.dkhat[k] = d1(n, k, Z_KHAT, h);
        d.dtheta[k] = d1(n, k, Z_THETA, h);
        d.dalpha[k] = d1(n, k, Z_ALPHA, h);
        for c in 0..6 { d.dgt[k][c] = d1(n, k, Z_GT + c, h); }
        for i in 0..3 {
            d.dgam[k][i] = d1(n, k, Z_GAM + i, h);
            d.dbeta[k][i] = d1(n, k, Z_BETA + i, h);
        }
        for l in k..3 {
            let set = |arr: &mut [R; 9], v: R| { arr[k * 3 + l] = v; arr[l * 3 + k] = v; };
            set(&mut d.ddchi, d2(n, k, l, Z_CHI, h));
            set(&mut d.ddalpha, d2(n, k, l, Z_ALPHA, h));
            for c in 0..6 { let v = d2(n, k, l, Z_GT + c, h); d.ddgt[k * 3 + l][c] = v; d.ddgt[l * 3 + k][c] = v; }
            for i in 0..3 { let v = d2(n, k, l, Z_BETA + i, h); d.ddbeta[k * 3 + l][i] = v; d.ddbeta[l * 3 + k][i] = v; }
        }
    }
    let beta = [u[Z_BETA], u[Z_BETA + 1], u[Z_BETA + 2]];
    // (the source skips the advection where the shift is zero)
    let moving = R::or(R::or(beta[0].ne(z), beta[1].ne(z)), beta[2].ne(z));
    let adv: [R; F] = std::array::from_fn(|f| R::branch(moving, || (0..3).map(|k| advect_upwind4(|s| n.at(f, axis(k, s)), beta[k], h)).sum(), || z));
    let matter = Z4cMatter { rho: z, s_i: [z; 3], s_ij: [z; 6], s: z };
    let mut r = z4c_rhs_with_floor(&u, &d, &adv, &matter, p, chi_floor);
    let ko = |f: usize, a: usize| {
        let v = |k| n.at(f, axis(a, k));
        v(3) - R::c(6.0) * v(2) + R::c(15.0) * v(1) - R::c(20.0) * v(0) + R::c(15.0) * v(-1) - R::c(6.0) * v(-2) + v(-3)
    };
    let weight = if p.sqrt_chi { u[Z_CHI].sqrt() } else { R::c(1.0) };
    // (no dissipation where the weight is zero: at χ ≤ 0)
    let add = |r: R, x: R| if p.sqrt_chi { R::branch(u[Z_CHI].gt(z), || r + x, || r) } else { r + x };
    if let Some(w) = p.ko_shift_weight {
        let sig = [0, 1, 2].map(|a: usize| (eps_ko + w * beta[a].abs()) * weight);
        for f in 0..F {
            let mut s = z;
            for a in 0..3 { s += sig[a] * ko(f, a); }
            r[f] = add(r[f], s / (R::c(64.0) * h));
        }
    } else if p.dissipate {
        let scale = eps_ko / (R::c(64.0) * h) * weight;
        for f in 0..F {
            let mut s = z;
            for a in 0..3 { s += ko(f, a); }
            r[f] = add(r[f], scale * s);
        }
    }
    r
}
