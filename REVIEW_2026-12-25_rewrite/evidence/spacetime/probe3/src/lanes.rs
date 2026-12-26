//! W numbers side by side; every operation is the scalar one on each lane, so each lane has the scalar code's bits.
use numerical_relativity::spacetime::z4c::Z4cParams;
use std::iter::Sum;
use std::ops::*;
pub const SYM6: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];
pub const fn sym6(i: usize, j: usize) -> usize { [0, 1, 2, 1, 3, 4, 2, 4, 5][3 * i + j] }
#[derive(Clone, Copy)]
#[repr(C, align(32))]
pub struct V<const W: usize>(pub [f64; W]);
impl<const W: usize> V<W> {
    pub const ZERO: Self = V([0.0; W]);
    #[inline(always)] pub fn splat(x: f64) -> Self { V([x; W]) }
    #[inline(always)] pub fn load(s: &[f64]) -> Self { let mut v = [0.0; W]; v.copy_from_slice(&s[..W]); V(v) }
    #[inline(always)] pub fn max(self, o: f64) -> Self { let mut v = self.0; for x in v.iter_mut() { *x = x.max(o); } V(v) }
    #[inline(always)] pub fn zip(self, o: Self, f: impl Fn(f64, f64) -> f64) -> Self { let mut v = self.0; for i in 0..W { v[i] = f(v[i], o.0[i]); } V(v) }
}
macro_rules! op { ($t:ident, $m:ident, $o:tt) => {
    impl<const W: usize> $t for V<W> { type Output = Self; #[inline(always)] fn $m(self, o: Self) -> Self { let mut v = self.0; for i in 0..W { v[i] = v[i] $o o.0[i]; } V(v) } }
    impl<const W: usize> $t<f64> for V<W> { type Output = Self; #[inline(always)] fn $m(self, o: f64) -> Self { let mut v = self.0; for i in 0..W { v[i] = v[i] $o o; } V(v) } }
    impl<const W: usize> $t<V<W>> for f64 { type Output = V<W>; #[inline(always)] fn $m(self, o: V<W>) -> V<W> { let mut v = o.0; for i in 0..W { v[i] = self $o v[i]; } V(v) } }
} }
op!(Add, add, +); op!(Sub, sub, -); op!(Mul, mul, *); op!(Div, div, /);
impl<const W: usize> Neg for V<W> { type Output = Self; #[inline(always)] fn neg(self) -> Self { let mut v = self.0; for x in v.iter_mut() { *x = -*x; } V(v) } }
impl<const W: usize> AddAssign for V<W> { #[inline(always)] fn add_assign(&mut self, o: Self) { *self = *self + o } }
impl<const W: usize> SubAssign for V<W> { #[inline(always)] fn sub_assign(&mut self, o: Self) { *self = *self - o } }
impl<const W: usize> Sum for V<W> { #[inline(always)] fn sum<I: Iterator<Item = Self>>(it: I) -> Self { let start: f64 = ([] as [f64; 0]).iter().copied().sum::<f64>(); it.fold(V::splat(start), |a, b| a + b) } }
#[inline(always)] pub fn full<const W: usize>(s: &[V<W>; 6]) -> [V<W>; 9] { let mut m = [V::ZERO; 9]; for i in 0..3 { for j in 0..3 { m[i * 3 + j] = s[sym6(i, j)]; } } m }
#[derive(Clone, Copy)]
pub struct Derivs<const W: usize> { pub dchi: [V<W>; 3], pub ddchi: [V<W>; 9], pub dgt: [[V<W>; 6]; 3], pub ddgt: [[V<W>; 6]; 9], pub dkhat: [V<W>; 3], pub dtheta: [V<W>; 3], pub dgam: [[V<W>; 3]; 3], pub dalpha: [V<W>; 3], pub ddalpha: [V<W>; 9], pub dbeta: [[V<W>; 3]; 3], pub ddbeta: [[V<W>; 3]; 9] }
impl<const W: usize> Derivs<W> { pub const ZERO: Self = Derivs { dchi: [V::ZERO; 3], ddchi: [V::ZERO; 9], dgt: [[V::ZERO; 6]; 3], ddgt: [[V::ZERO; 6]; 9], dkhat: [V::ZERO; 3], dtheta: [V::ZERO; 3], dgam: [[V::ZERO; 3]; 3], dalpha: [V::ZERO; 3], ddalpha: [V::ZERO; 9], dbeta: [[V::ZERO; 3]; 3], ddbeta: [[V::ZERO; 3]; 9] }; }
pub struct Matter<const W: usize> { pub rho: V<W>, pub s_i: [V<W>; 3], pub s_ij: [V<W>; 6], pub s: V<W> }
/// `Damping::split` on lanes: (k_in, k_alpha, k_out)
#[inline(always)] pub fn split<const W: usize>(p: &Z4cParams, kappa1: f64, alpha: V<W>) -> (f64, V<W>, f64) { if p.damping.divide_by_lapse { (0.0, V::splat(1.0), kappa1) } else { (kappa1, alpha, 0.0) } }
