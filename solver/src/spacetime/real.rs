//! The number type the equations are written in ([`Real`]).
//!
//! A right-hand side written over `Real` is one text with two uses: with `f64` it gives the rates at one point; with
//! [`Rec`](super::oplist::Rec) it writes down the list of operations that [`super::oplist::OpList`] carries out for many points at once.
//! Both do the same operations in the same order, so both give the same bits. Two rules make that so: a constant enters only through
//! [`Real::c`], and what depends on a field's value is decided with [`Real::choose`], never with `if`.

use std::iter::Sum;
use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub, SubAssign};

pub(crate) mod sealed {
    /// Only this crate's number types are a [`super::Real`], so that it can get more functions.
    pub trait Sealed {}
    impl Sealed for f64 {}
}

/// A number of the equations. Only this crate implements it.
pub trait Real:
    sealed::Sealed + Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + Div<Output = Self> + Neg<Output = Self> + AddAssign + SubAssign + Sum<Self>
{
    /// The answer to a comparison.
    type Mask: Copy;
    /// A constant.
    fn c(x: f64) -> Self;
    fn sqrt(self) -> Self;
    fn abs(self) -> Self;
    /// e^x, by the software's own function, which gives the same bits on the processor and on cards.
    fn exp(self) -> Self;
    /// The natural logarithm, by the software's own function: −∞ below the smallest normal double (2.2 × 10^−308), not a number below 0.
    fn ln(self) -> Self;
    /// The natural logarithm of a number that the caller guarantees to be positive and normal; anything else gives a finite number
    /// without meaning. For the generalized harmonic system only; a model takes [`Real::ln`].
    #[doc(hidden)]
    fn ln_of_positive(self) -> Self;
    /// The larger one; of a number and a NaN the number.
    fn max(self, o: Self) -> Self;
    fn ge(self, o: Self) -> Self::Mask;
    fn gt(self, o: Self) -> Self::Mask;
    fn ne(self, o: Self) -> Self::Mask;
    fn or(a: Self::Mask, b: Self::Mask) -> Self::Mask;
    /// `a` where the mask holds, else `b`; both are computed.
    fn choose(m: Self::Mask, a: Self, b: Self) -> Self;
}

impl Real for f64 {
    type Mask = bool;
    #[inline(always)]
    fn c(x: f64) -> f64 {
        x
    }
    #[inline(always)]
    fn sqrt(self) -> f64 {
        f64::sqrt(self)
    }
    #[inline(always)]
    fn abs(self) -> f64 {
        f64::abs(self)
    }
    #[inline(always)]
    fn exp(self) -> f64 {
        exp(self)
    }
    #[inline(always)]
    fn ln(self) -> f64 {
        ln_of_any(self)
    }
    #[inline(always)]
    fn ln_of_positive(self) -> f64 {
        ln(self)
    }
    #[inline(always)]
    fn max(self, o: f64) -> f64 {
        f64::max(self, o)
    }
    #[inline(always)]
    fn ge(self, o: f64) -> bool {
        self >= o
    }
    #[inline(always)]
    fn gt(self, o: f64) -> bool {
        self > o
    }
    #[inline(always)]
    fn ne(self, o: f64) -> bool {
        self != o
    }
    #[inline(always)]
    fn or(a: bool, b: bool) -> bool {
        a || b
    }
    #[inline(always)]
    fn choose(m: bool, a: f64, b: f64) -> f64 {
        if m { a } else { b }
    }
}

/// ln 2 split in two (fdlibm): the high part has 32 significant bits, so k · LN2_HI is exact.
const LN2_HI: f64 = 0.693_147_180_369_123_8;
const LN2_LO: f64 = 1.908_214_929_270_587_7e-10;
const INV_LN2: f64 = std::f64::consts::LOG2_E;
const SQRT2: f64 = std::f64::consts::SQRT_2;
/// ln x for a positive normal x, with the operations of `eos_ln` in `gpu/src/eos.cu`.
pub fn ln(x: f64) -> f64 {
    let bits = x.to_bits();
    let mut e = ((bits >> 52) & 0x7ff) as i64 - 1023;
    let mut m = f64::from_bits((bits & 0x000f_ffff_ffff_ffff) | 0x3ff0_0000_0000_0000);
    if m > SQRT2 {
        m *= 0.5;
        e += 1;
    }
    // ln m = 2 atanh s = 2 (s + s³/3 + s⁵/5 + …), s = (m − 1)/(m + 1), |s| ≤ 0.172: to s²⁵ the rest is below 10⁻¹⁹
    let s = (m - 1.0) / (m + 1.0);
    let t = s * s;
    let mut poly = 1.0 / 25.0;
    let mut k = 11;
    while k >= 0 {
        poly = poly * t + 1.0 / (2 * k + 1) as f64;
        k -= 1;
    }
    let ef = e as f64;
    ef * LN2_HI + (2.0 * s * poly + ef * LN2_LO)
}

/// e^y, with the operations of `eos_exp` in `gpu/src/eos.cu`: y = k ln 2 + r with |r| ≤ ½ ln 2, e^r by its Taylor
/// series to r¹⁷ (the rest below 10⁻²⁰), times 2^k built from its bits.
pub fn exp(y: f64) -> f64 {
    if y < -708.0 {
        return 0.0;
    }
    if y > 709.0 {
        return f64::INFINITY;
    }
    let k = (y * INV_LN2).round();
    let r = (y - k * LN2_HI) - k * LN2_LO;
    let mut acc = 1.0;
    let mut i = 17;
    while i >= 1 {
        acc = 1.0 + r * acc / i as f64;
        i -= 1;
    }
    acc * f64::from_bits(((k as i64 + 1023) as u64) << 52)
}

/// ln x for any number, with the operations of `ln_of_any` in the cards' text ([`super::oplist::card_text::HELPERS`]).
pub fn ln_of_any(x: f64) -> f64 {
    if x >= f64::MIN_POSITIVE && x < f64::INFINITY {
        ln(x)
    } else if x >= 0.0 {
        if x > 1.0 { f64::INFINITY } else { f64::NEG_INFINITY }
    } else {
        f64::NAN
    }
}
