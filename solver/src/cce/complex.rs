//! A minimal complex number for the characteristic evolution (the crate has no complex dependency, and the CCE needs
//! only arithmetic, conjugation, `exp`, `ln` and `sqrt` of values near the real axis).

use std::ops::{Add, AddAssign, Div, Mul, MulAssign, Neg, Sub, SubAssign};

/// A complex number re + i im.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct C64 {
    pub re: f64,
    pub im: f64,
}

/// The imaginary unit.
pub const I: C64 = C64 { re: 0.0, im: 1.0 };

impl C64 {
    pub const ZERO: C64 = C64 { re: 0.0, im: 0.0 };
    pub const ONE: C64 = C64 { re: 1.0, im: 0.0 };

    pub const fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }
    pub const fn real(re: f64) -> Self {
        Self { re, im: 0.0 }
    }
    pub fn conj(self) -> Self {
        Self { re: self.re, im: -self.im }
    }
    pub fn norm_sqr(self) -> f64 {
        self.re * self.re + self.im * self.im
    }
    pub fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }
    /// e^{iφ}.
    pub fn cis(phi: f64) -> Self {
        Self { re: phi.cos(), im: phi.sin() }
    }
    pub fn exp(self) -> Self {
        let e = self.re.exp();
        Self { re: e * self.im.cos(), im: e * self.im.sin() }
    }
    /// The principal logarithm.
    pub fn ln(self) -> Self {
        Self { re: self.abs().ln(), im: self.im.atan2(self.re) }
    }
    /// The principal square root (branch cut on the negative real axis).
    pub fn sqrt(self) -> Self {
        let r = self.abs();
        if r == 0.0 {
            return Self::ZERO;
        }
        let re = (0.5 * (r + self.re)).sqrt();
        let im = (0.5 * (r - self.re)).sqrt();
        Self { re, im: if self.im < 0.0 { -im } else { im } }
    }
    pub fn powi(self, n: i32) -> Self {
        let mut out = Self::ONE;
        for _ in 0..n.unsigned_abs() {
            out = out * self;
        }
        if n < 0 { Self::ONE / out } else { out }
    }
    pub fn is_finite(self) -> bool {
        self.re.is_finite() && self.im.is_finite()
    }
}

impl From<f64> for C64 {
    fn from(re: f64) -> Self {
        Self::real(re)
    }
}

impl Add for C64 {
    type Output = C64;
    fn add(self, o: C64) -> C64 {
        C64::new(self.re + o.re, self.im + o.im)
    }
}
impl Sub for C64 {
    type Output = C64;
    fn sub(self, o: C64) -> C64 {
        C64::new(self.re - o.re, self.im - o.im)
    }
}
impl Mul for C64 {
    type Output = C64;
    fn mul(self, o: C64) -> C64 {
        C64::new(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    }
}
impl Div for C64 {
    type Output = C64;
    fn div(self, o: C64) -> C64 {
        let d = o.norm_sqr();
        C64::new((self.re * o.re + self.im * o.im) / d, (self.im * o.re - self.re * o.im) / d)
    }
}
impl Neg for C64 {
    type Output = C64;
    fn neg(self) -> C64 {
        C64::new(-self.re, -self.im)
    }
}
impl Add<f64> for C64 {
    type Output = C64;
    fn add(self, o: f64) -> C64 {
        C64::new(self.re + o, self.im)
    }
}
impl Sub<f64> for C64 {
    type Output = C64;
    fn sub(self, o: f64) -> C64 {
        C64::new(self.re - o, self.im)
    }
}
impl Mul<f64> for C64 {
    type Output = C64;
    fn mul(self, o: f64) -> C64 {
        C64::new(self.re * o, self.im * o)
    }
}
impl Div<f64> for C64 {
    type Output = C64;
    fn div(self, o: f64) -> C64 {
        C64::new(self.re / o, self.im / o)
    }
}
impl Add<C64> for f64 {
    type Output = C64;
    fn add(self, o: C64) -> C64 {
        C64::new(self + o.re, o.im)
    }
}
impl Sub<C64> for f64 {
    type Output = C64;
    fn sub(self, o: C64) -> C64 {
        C64::new(self - o.re, -o.im)
    }
}
impl Mul<C64> for f64 {
    type Output = C64;
    fn mul(self, o: C64) -> C64 {
        C64::new(self * o.re, self * o.im)
    }
}
impl Div<C64> for f64 {
    type Output = C64;
    fn div(self, o: C64) -> C64 {
        C64::real(self) / o
    }
}
impl AddAssign for C64 {
    fn add_assign(&mut self, o: C64) {
        self.re += o.re;
        self.im += o.im;
    }
}
impl SubAssign for C64 {
    fn sub_assign(&mut self, o: C64) {
        self.re -= o.re;
        self.im -= o.im;
    }
}
impl MulAssign<f64> for C64 {
    fn mul_assign(&mut self, o: f64) {
        self.re *= o;
        self.im *= o;
    }
}
impl MulAssign for C64 {
    fn mul_assign(&mut self, o: C64) {
        *self = *self * o;
    }
}
impl std::iter::Sum for C64 {
    fn sum<It: Iterator<Item = C64>>(it: It) -> C64 {
        it.fold(C64::ZERO, |a, b| a + b)
    }
}
