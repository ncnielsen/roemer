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
