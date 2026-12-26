//! The number the physics is written in, and three kinds of it: `f64`, four (eight) `f64` lanes, and `Rec`, which
//! records the operations and prints them as C.
use std::arch::x86_64::*;
use std::iter::Sum;
use std::ops::*;

pub trait Real: Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + Div<Output = Self> + Neg<Output = Self> + AddAssign + SubAssign + Sum<Self> {
    type Mask: Copy;
    /// A constant of the program.
    fn c(x: f64) -> Self;
    fn sqrt(self) -> Self;
    fn abs(self) -> Self;
    /// The project's own logarithm (the same operations everywhere).
    fn ln(self) -> Self;
    /// As `f64::max`: a NaN gives the other one.
    fn max(self, o: Self) -> Self;
    fn ge(self, o: Self) -> Self::Mask;
    fn gt(self, o: Self) -> Self::Mask;
    fn ne(self, o: Self) -> Self::Mask;
    fn or(a: Self::Mask, b: Self::Mask) -> Self::Mask;
    /// `a()` where the mask holds, else `b()`.
    fn branch(m: Self::Mask, a: impl FnOnce() -> Self, b: impl FnOnce() -> Self) -> Self;
}

// ---------------------------------------------------------------- f64
impl Real for f64 {
    type Mask = bool;
    #[inline(always)]
    fn c(x: f64) -> f64 { x }
    #[inline(always)]
    fn sqrt(self) -> f64 { f64::sqrt(self) }
    #[inline(always)]
    fn abs(self) -> f64 { f64::abs(self) }
    #[inline(always)]
    fn ln(self) -> f64 { numerical_relativity::spacetime::gh::equations::ln(self) }
    #[inline(always)]
    fn max(self, o: f64) -> f64 { f64::max(self, o) }
    #[inline(always)]
    fn ge(self, o: f64) -> bool { self >= o }
    #[inline(always)]
    fn gt(self, o: f64) -> bool { self > o }
    #[inline(always)]
    fn ne(self, o: f64) -> bool { self != o }
    #[inline(always)]
    fn or(a: bool, b: bool) -> bool { a || b }
    #[inline(always)]
    fn branch(m: bool, a: impl FnOnce() -> f64, b: impl FnOnce() -> f64) -> f64 { if m { a() } else { b() } }
}

// ---------------------------------------------------------------- lanes
macro_rules! assign_and_sum {
    ($t:ty) => {
        impl AddAssign for $t { #[inline(always)] fn add_assign(&mut self, o: Self) { *self = *self + o } }
        impl SubAssign for $t { #[inline(always)] fn sub_assign(&mut self, o: Self) { *self = *self - o } }
        // the sum of an iterator of f64 starts at -0.0
        impl Sum for $t { #[inline(always)] fn sum<I: Iterator<Item = Self>>(i: I) -> Self { i.fold(<$t as Real>::c(-0.0), |a, b| a + b) } }
    };
}
macro_rules! lanes {
    ($name:ident, $n:expr, $reg:ty, $set1:ident, $loadu:ident, $storeu:ident, $add:ident, $sub:ident, $mul:ident, $div:ident, $sqrt:ident) => {
        #[derive(Clone, Copy)]
        pub struct $name(pub $reg);
        #[allow(dead_code)]
        impl $name {
            pub const N: usize = $n;
            #[inline(always)]
            pub fn load(s: &[f64]) -> Self { assert!(s.len() >= $n); unsafe { Self($loadu(s.as_ptr())) } }
            #[inline(always)]
            pub fn from(a: [f64; $n]) -> Self { unsafe { Self($loadu(a.as_ptr())) } }
            #[inline(always)]
            pub fn lanes(self) -> [f64; $n] { let mut a = [0.0; $n]; unsafe { $storeu(a.as_mut_ptr(), self.0) }; a }
        }
        impl Add for $name { type Output = Self; #[inline(always)] fn add(self, o: Self) -> Self { unsafe { Self($add(self.0, o.0)) } } }
        impl Sub for $name { type Output = Self; #[inline(always)] fn sub(self, o: Self) -> Self { unsafe { Self($sub(self.0, o.0)) } } }
        impl Mul for $name { type Output = Self; #[inline(always)] fn mul(self, o: Self) -> Self { unsafe { Self($mul(self.0, o.0)) } } }
        impl Div for $name { type Output = Self; #[inline(always)] fn div(self, o: Self) -> Self { unsafe { Self($div(self.0, o.0)) } } }
        assign_and_sum!($name);
    };
}
lanes!(F4, 4, __m256d, _mm256_set1_pd, _mm256_loadu_pd, _mm256_storeu_pd, _mm256_add_pd, _mm256_sub_pd, _mm256_mul_pd, _mm256_div_pd, _mm256_sqrt_pd);
lanes!(F8, 8, __m512d, _mm512_set1_pd, _mm512_loadu_pd, _mm512_storeu_pd, _mm512_add_pd, _mm512_sub_pd, _mm512_mul_pd, _mm512_div_pd, _mm512_sqrt_pd);

impl Neg for F4 { type Output = Self; #[inline(always)] fn neg(self) -> Self { unsafe { F4(_mm256_xor_pd(self.0, _mm256_set1_pd(-0.0))) } } }
impl Real for F4 {
    type Mask = __m256d;
    #[inline(always)]
    fn c(x: f64) -> Self { unsafe { F4(_mm256_set1_pd(x)) } }
    #[inline(always)]
    fn ln(self) -> Self { F4::from(self.lanes().map(<f64 as Real>::ln)) }
    #[inline(always)]
    fn sqrt(self) -> Self { unsafe { F4(_mm256_sqrt_pd(self.0)) } }
    #[inline(always)]
    fn abs(self) -> Self { unsafe { F4(_mm256_andnot_pd(_mm256_set1_pd(-0.0), self.0)) } }
    #[inline(always)]
    fn max(self, o: Self) -> Self {
        // the machine's max gives its second operand for a NaN and for two zeros; f64::max: the other one of a NaN
        unsafe { let m = _mm256_max_pd(o.0, self.0); F4(_mm256_blendv_pd(m, o.0, _mm256_cmp_pd::<_CMP_UNORD_Q>(self.0, self.0))) }
    }
    #[inline(always)]
    fn ge(self, o: Self) -> __m256d { unsafe { _mm256_cmp_pd::<_CMP_GE_OQ>(self.0, o.0) } }
    #[inline(always)]
    fn gt(self, o: Self) -> __m256d { unsafe { _mm256_cmp_pd::<_CMP_GT_OQ>(self.0, o.0) } }
    #[inline(always)]
    fn ne(self, o: Self) -> __m256d { unsafe { _mm256_cmp_pd::<_CMP_NEQ_UQ>(self.0, o.0) } }
    #[inline(always)]
    fn or(a: __m256d, b: __m256d) -> __m256d { unsafe { _mm256_or_pd(a, b) } }
    #[inline(always)]
    fn branch(m: __m256d, a: impl FnOnce() -> Self, b: impl FnOnce() -> Self) -> Self {
        // both sides only when the lanes disagree
        unsafe {
            match _mm256_movemask_pd(m) {
                15 => a(),
                0 => b(),
                _ => { let (a, b) = (a(), b()); F4(_mm256_blendv_pd(b.0, a.0, m)) }
            }
        }
    }
}
impl Neg for F8 { type Output = Self; #[inline(always)] fn neg(self) -> Self { unsafe { F8(_mm512_castsi512_pd(_mm512_xor_si512(_mm512_castpd_si512(self.0), _mm512_set1_epi64(i64::MIN)))) } } }
impl Real for F8 {
    type Mask = __mmask8;
    #[inline(always)]
    fn c(x: f64) -> Self { unsafe { F8(_mm512_set1_pd(x)) } }
    #[inline(always)]
    fn ln(self) -> Self { F8::from(self.lanes().map(<f64 as Real>::ln)) }
    #[inline(always)]
    fn sqrt(self) -> Self { unsafe { F8(_mm512_sqrt_pd(self.0)) } }
    #[inline(always)]
    fn abs(self) -> Self { unsafe { F8(_mm512_abs_pd(self.0)) } }
    #[inline(always)]
    fn max(self, o: Self) -> Self {
        unsafe { let m = _mm512_max_pd(o.0, self.0); F8(_mm512_mask_blend_pd(_mm512_cmp_pd_mask::<_CMP_UNORD_Q>(self.0, self.0), m, o.0)) }
    }
    #[inline(always)]
    fn ge(self, o: Self) -> __mmask8 { unsafe { _mm512_cmp_pd_mask::<_CMP_GE_OQ>(self.0, o.0) } }
    #[inline(always)]
    fn gt(self, o: Self) -> __mmask8 { unsafe { _mm512_cmp_pd_mask::<_CMP_GT_OQ>(self.0, o.0) } }
    #[inline(always)]
    fn ne(self, o: Self) -> __mmask8 { unsafe { _mm512_cmp_pd_mask::<_CMP_NEQ_UQ>(self.0, o.0) } }
    #[inline(always)]
    fn or(a: __mmask8, b: __mmask8) -> __mmask8 { a | b }
    #[inline(always)]
    fn branch(m: __mmask8, a: impl FnOnce() -> Self, b: impl FnOnce() -> Self) -> Self {
        unsafe { match m { 255 => a(), 0 => b(), _ => { let (a, b) = (a(), b()); F8(_mm512_mask_blend_pd(m, b.0, a.0)) } } }
    }
}

// ---------------------------------------------------------------- the recorder
use std::cell::RefCell;
use std::collections::HashMap;

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum Node {
    Const(u64),
    /// A named number the kernel is given (`h`, `eps`, …).
    Arg(&'static str),
    /// Field `f` at the point plus an offset along each axis.
    Load(u32, [i8; 3]),
    Add(u32, u32),
    Sub(u32, u32),
    Mul(u32, u32),
    Div(u32, u32),
    Neg(u32),
    Sqrt(u32),
    Abs(u32),
    Ln(u32),
    Max(u32, u32),
    Ge(u32, u32),
    Gt(u32, u32),
    Ne(u32, u32),
    Or(u32, u32),
    Sel(u32, u32, u32),
}
#[derive(Default)]
pub struct Tape { pub nodes: Vec<Node>, pub map: HashMap<Node, u32>, pub share: bool, pub asked: usize }
thread_local! { pub static TAPE: RefCell<Tape> = RefCell::new(Tape::default()); }

#[derive(Clone, Copy, Debug)]
pub struct Rec(pub u32);

pub fn push(n: Node) -> Rec {
    TAPE.with(|t| {
        let t = &mut *t.borrow_mut();
        let leaf = matches!(n, Node::Const(_) | Node::Arg(_));
        if !leaf { t.asked += 1 }
        if (t.share || leaf) && let Some(&i) = t.map.get(&n) { return Rec(i); }
        t.nodes.push(n);
        let i = t.nodes.len() as u32 - 1;
        t.map.insert(n, i);
        Rec(i)
    })
}
fn konst(r: Rec) -> Option<f64> { TAPE.with(|t| if let Node::Const(b) = t.borrow().nodes[r.0 as usize] { Some(f64::from_bits(b)) } else { None }) }
fn two(a: Rec, b: Rec, f: impl Fn(f64, f64) -> f64, n: impl Fn(u32, u32) -> Node) -> Rec {
    // two constants: the machine would compute the same number at each point
    match (konst(a), konst(b)) { (Some(x), Some(y)) => Rec::c(f(x, y)), _ => push(n(a.0, b.0)) }
}
const NEG0: u64 = 1 << 63;
impl Add for Rec { type Output = Rec; fn add(self, o: Rec) -> Rec {
    // x + (-0.0) is x for every x (the start of an iterator's sum)
    if konst(self).is_some_and(|c| c.to_bits() == NEG0) { return o; }
    if konst(o).is_some_and(|c| c.to_bits() == NEG0) { return self; }
    // a + b is b + a
    two(self, o, |a, b| a + b, |a, b| Node::Add(a.min(b), a.max(b))) } }
impl Sub for Rec { type Output = Rec; fn sub(self, o: Rec) -> Rec {
    if konst(o).is_some_and(|c| c.to_bits() == 0) { return self; } // x - (+0.0) is x for every x
    two(self, o, |a, b| a - b, Node::Sub) } }
impl Mul for Rec { type Output = Rec; fn mul(self, o: Rec) -> Rec {
    if konst(self) == Some(1.0) { return o; }
    if konst(o) == Some(1.0) { return self; }
    two(self, o, |a, b| a * b, |a, b| Node::Mul(a.min(b), a.max(b))) } }
impl Div for Rec { type Output = Rec; fn div(self, o: Rec) -> Rec { if konst(o) == Some(1.0) { return self; } two(self, o, |a, b| a / b, Node::Div) } }
impl Neg for Rec { type Output = Rec; fn neg(self) -> Rec { match konst(self) { Some(x) => Rec::c(-x), None => push(Node::Neg(self.0)) } } }
assign_and_sum!(Rec);
impl Real for Rec {
    type Mask = Rec;
    fn c(x: f64) -> Rec { push(Node::Const(x.to_bits())) }
    fn sqrt(self) -> Rec { push(Node::Sqrt(self.0)) }
    fn ln(self) -> Rec { push(Node::Ln(self.0)) }
    fn abs(self) -> Rec { push(Node::Abs(self.0)) }
    fn max(self, o: Rec) -> Rec { push(Node::Max(self.0, o.0)) }
    fn ge(self, o: Rec) -> Rec { push(Node::Ge(self.0, o.0)) }
    fn gt(self, o: Rec) -> Rec { push(Node::Gt(self.0, o.0)) }
    fn ne(self, o: Rec) -> Rec { push(Node::Ne(self.0, o.0)) }
    fn or(a: Rec, b: Rec) -> Rec { push(Node::Or(a.0, b.0)) }
    fn branch(m: Rec, a: impl FnOnce() -> Rec, b: impl FnOnce() -> Rec) -> Rec { let (a, b) = (a(), b()); push(Node::Sel(m.0, a.0, b.0)) }
}
