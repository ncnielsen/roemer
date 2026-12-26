//! The recorded right-hand side with fewer operations, step by step, to see what the rounding rules cost. Every step but
//! the first gives other last digits than the library's (that is the point: it needs new golden digests).
//!   0 as recorded (the library's bits)
//!   1 x / c with c the same at every point (c·h, c·h², numbers): x · (1/c), 1/c made once
//!   2 also x / y with y a value of the point that divides more than once: one 1/y per point
//!   3 also a·b + c, a·b − c, c − a·b with a product used once: one fused operation
use super::emit::Traced;
use super::real::Node;
use std::collections::HashMap;

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum N { Base(Node), Fma(u32, u32, u32), Fms(u32, u32, u32), Fnma(u32, u32, u32) }

pub fn args(n: &N) -> Vec<u32> {
    match *n {
        N::Fma(a, b, c) | N::Fms(a, b, c) | N::Fnma(a, b, c) => vec![a, b, c],
        N::Base(n) => match n {
            Node::Const(_) | Node::Arg(_) | Node::Load(..) => vec![],
            Node::Neg(a) | Node::Sqrt(a) | Node::Abs(a) | Node::Ln(a) => vec![a],
            Node::Sel(m, a, b) => vec![m, a, b],
            Node::Add(a, b) | Node::Sub(a, b) | Node::Mul(a, b) | Node::Div(a, b) | Node::Max(a, b) | Node::Ge(a, b) | Node::Gt(a, b) | Node::Ne(a, b) | Node::Or(a, b) => vec![a, b],
        },
    }
}
pub struct Graph { pub v: Vec<N>, pub out: Vec<u32>, map: HashMap<N, u32> }
impl Graph {
    fn put(&mut self, n: N) -> u32 { if let Some(&i) = self.map.get(&n) { return i; } self.v.push(n); let i = self.v.len() as u32 - 1; self.map.insert(n, i); i }
    /// Same at every point: made of numbers and arguments alone.
    pub fn same(&self) -> Vec<bool> {
        let mut s = vec![false; self.v.len()];
        for i in 0..self.v.len() { s[i] = !matches!(self.v[i], N::Base(Node::Load(..))) && args(&self.v[i]).iter().all(|&a| s[a as usize]); }
        s
    }
    fn uses(&self) -> Vec<u32> {
        let need = self.needed();
        let mut u = vec![0; self.v.len()];
        for i in 0..self.v.len() { if need[i] { for a in args(&self.v[i]) { u[a as usize] += 1; } } }
        for &o in &self.out { u[o as usize] += 1; }
        u
    }
    pub fn needed(&self) -> Vec<bool> {
        let mut n = vec![false; self.v.len()];
        for &o in &self.out { n[o as usize] = true; }
        for i in (0..self.v.len()).rev() { if n[i] { for a in args(&self.v[i]) { n[a as usize] = true; } } }
        n
    }
    fn rebuild(&self, mut f: impl FnMut(&mut Graph, usize, N) -> u32) -> Graph {
        let need = self.needed();
        let mut g = Graph { v: vec![], out: vec![], map: HashMap::new() };
        let mut at = vec![u32::MAX; self.v.len()];
        for i in 0..self.v.len() {
            if !need[i] { continue; }
            let r = |a: u32| at[a as usize];
            let n = match self.v[i] {
                N::Fma(a, b, c) => N::Fma(r(a), r(b), r(c)), N::Fms(a, b, c) => N::Fms(r(a), r(b), r(c)), N::Fnma(a, b, c) => N::Fnma(r(a), r(b), r(c)),
                N::Base(n) => N::Base(match n {
                    Node::Const(_) | Node::Arg(_) | Node::Load(..) => n,
                    Node::Neg(a) => Node::Neg(r(a)), Node::Sqrt(a) => Node::Sqrt(r(a)), Node::Abs(a) => Node::Abs(r(a)), Node::Ln(a) => Node::Ln(r(a)),
                    Node::Sel(m, a, b) => Node::Sel(r(m), r(a), r(b)),
                    Node::Add(a, b) => { let (a, b) = (r(a), r(b)); Node::Add(a.min(b), a.max(b)) } Node::Mul(a, b) => { let (a, b) = (r(a), r(b)); Node::Mul(a.min(b), a.max(b)) }
                    Node::Sub(a, b) => Node::Sub(r(a), r(b)), Node::Div(a, b) => Node::Div(r(a), r(b)), Node::Max(a, b) => Node::Max(r(a), r(b)),
                    Node::Ge(a, b) => Node::Ge(r(a), r(b)), Node::Gt(a, b) => Node::Gt(r(a), r(b)), Node::Ne(a, b) => Node::Ne(r(a), r(b)), Node::Or(a, b) => Node::Or(r(a), r(b)),
                }),
            };
            at[i] = f(&mut g, i, n);
        }
        g.out = self.out.iter().map(|&o| at[o as usize]).collect();
        g
    }
    fn one(&mut self) -> u32 { self.put(N::Base(Node::Const(1f64.to_bits()))) }
    fn times(&mut self, a: u32, b: u32) -> u32 { self.put(N::Base(Node::Mul(a.min(b), a.max(b)))) }
}
pub fn start(t: &Traced) -> Graph { let g = Graph { v: t.nodes.iter().map(|n| N::Base(*n)).collect(), out: t.out.clone(), map: HashMap::new() }; g.rebuild(|g, _, n| g.put(n)) }
pub fn step(level: usize, t: &Traced) -> Graph {
    let mut g = start(t);
    if level >= 1 {
        let same = g.same();
        let mut divides: HashMap<u32, u32> = HashMap::new();
        let need = g.needed();
        for i in 0..g.v.len() { if need[i] && let N::Base(Node::Div(_, b)) = g.v[i] { *divides.entry(b).or_default() += 1; } }
        let old: Vec<N> = g.v.clone();
        g = g.rebuild(|g, i, n| {
            if let (N::Base(Node::Div(_, b0)), N::Base(Node::Div(a, b))) = (old[i], n) && !same[i] && (same[b0 as usize] || level >= 2 && divides[&b0] > 1) {
                let one = g.one();
                let r = g.put(N::Base(Node::Div(one, b)));
                return if a == one { r } else { g.times(a, r) };
            }
            g.put(n)
        });
    }
    if level >= 3 {
        let (same, uses) = (g.same(), g.uses());
        let old = g.v.clone();
        // a product that is used once and at the point disappears into the sum that uses it
        let product = |i: u32| match old[i as usize] { N::Base(Node::Mul(a, b)) if uses[i as usize] == 1 && !same[i as usize] => Some((a, b)), _ => None };
        let mut at: HashMap<u32, u32> = HashMap::new();
        g = g.rebuild(|g, i, n| {
            let r = match (old[i], n) {
                (N::Base(Node::Add(a0, b0)), N::Base(Node::Add(..))) if !same[i] => match (product(a0), product(b0)) {
                    (Some((x, y)), _) => g.put(N::Fma(at[&x], at[&y], at[&b0])),
                    (_, Some((x, y))) => g.put(N::Fma(at[&x], at[&y], at[&a0])),
                    _ => g.put(n),
                },
                (N::Base(Node::Sub(a0, b0)), N::Base(Node::Sub(..))) if !same[i] => match (product(a0), product(b0)) {
                    (Some((x, y)), _) => g.put(N::Fms(at[&x], at[&y], at[&b0])),
                    (_, Some((x, y))) => g.put(N::Fnma(at[&x], at[&y], at[&a0])),
                    _ => g.put(n),
                },
                _ => g.put(n),
            };
            at.insert(i as u32, r);
            r
        });
    }
    g
}
impl Graph {
    /// Operations of one point: loads, add/sub, mul, fused, div, sqrt, the rest.
    pub fn counts(&self) -> String {
        let (need, same) = (self.needed(), self.same());
        let n = |f: &dyn Fn(&N) -> bool| (0..self.v.len()).filter(|&i| need[i] && !same[i] && f(&self.v[i])).count();
        let base = |f: fn(&Node) -> bool| n(&move |x| matches!(x, N::Base(b) if f(b)));
        let (l, a, m, d) = (base(|b| matches!(b, Node::Load(..))), base(|b| matches!(b, Node::Add(..) | Node::Sub(..))), base(|b| matches!(b, Node::Mul(..))), base(|b| matches!(b, Node::Div(..))));
        let f = n(&|x| !matches!(x, N::Base(_)));
        let s = base(|b| matches!(b, Node::Sqrt(_) | Node::Ln(_)));
        let o = base(|b| matches!(b, Node::Neg(_) | Node::Abs(_) | Node::Sel(..) | Node::Max(..) | Node::Ge(..) | Node::Gt(..) | Node::Ne(..) | Node::Or(..)));
        format!("loads {l}, add/sub {a}, mul {m}, fused {f}, div {d}, sqrt {s}, other {o}; arithmetic {}", a + m + f + d + s)
    }
    /// Statements; `num` is the type of a value of the point.
    pub fn text(&self, num: &str, mask: &str, load: impl Fn(u32, [i8; 3]) -> String, store: impl Fn(usize, String) -> String) -> (String, String) {
        let (need, same) = (self.needed(), self.same());
        let name = |i: u32| match self.v[i as usize] {
            N::Base(Node::Const(b)) => { let x = f64::from_bits(b); if b >> 63 == 1 { format!("({x:?})") } else { format!("{x:?}") } }
            N::Base(Node::Arg(s)) => s.to_string(),
            _ => format!("t{i}"),
        };
        let (mut once, mut s) = (String::new(), String::new());
        for i in 0..self.v.len() {
            if !need[i] { continue; }
            let two = |a: u32, o: &str, b: u32| format!("{} {o} {}", name(a), name(b));
            let mut ty = num;
            let e = match self.v[i] {
                N::Fma(a, b, c) => format!("FMA({}, {}, {})", name(a), name(b), name(c)),
                N::Fms(a, b, c) => format!("FMS({}, {}, {})", name(a), name(b), name(c)),
                N::Fnma(a, b, c) => format!("FNMA({}, {}, {})", name(a), name(b), name(c)),
                N::Base(b) => match b {
                    Node::Const(_) | Node::Arg(_) => continue,
                    Node::Load(f, o) => load(f, o),
                    Node::Add(a, b) => two(a, "+", b), Node::Sub(a, b) => two(a, "-", b), Node::Mul(a, b) => two(a, "*", b), Node::Div(a, b) => two(a, "/", b),
                    Node::Neg(a) => format!("-{}", name(a)), Node::Sqrt(a) => format!("sqrt({})", name(a)), Node::Abs(a) => format!("fabs({})", name(a)), Node::Ln(a) => format!("gh_ln({})", name(a)),
                    Node::Max(a, b) => format!("fmax({}, {})", name(a), name(b)),
                    Node::Ge(a, b) => { ty = mask; two(a, ">=", b) } Node::Gt(a, b) => { ty = mask; two(a, ">", b) } Node::Ne(a, b) => { ty = mask; two(a, "!=", b) } Node::Or(a, b) => { ty = mask; two(a, "||", b) }
                    Node::Sel(m, a, b) => format!("{} ? {} : {}", name(m), name(a), name(b)),
                },
            };
            if same[i] { once += &format!("  const double t{i} = {e};\n"); } else { s += &format!("    const {ty} t{i} = {e};\n"); }
        }
        for (f, &o) in self.out.iter().enumerate() { s += &store(f, name(o)); }
        (once, s)
    }
}
/// Four or eight lanes, field-major, one function for planes x0 to x1.
pub fn lanes(g: &Graph, lanes: usize) -> String {
    let off = |o: [i8; 3]| { let mut s = String::new(); for (a, n) in o.iter().zip(["sx", "sy", "1"]) { if *a != 0 { s += &format!(" {} {}*{n}", if *a < 0 { "-" } else { "+" }, a.abs()); } } s };
    let (once, body) = g.text("V", "M", |f, o| format!("LOAD(u + {f}*np + p{})", off(o)), |f, v| format!("    STORE(r + {f}*np + p, {v});\n"));
    let body = body.replace("||", "|");
    let (ty, pre) = if lanes == 4 { ("__m256d", "_mm256") } else { ("__m512d", "_mm512") };
    let sqrt = if lanes == 4 { "_mm256_sqrt_pd" } else { "_mm512_sqrt_pd" };
    format!("#include <immintrin.h>\ntypedef {ty} V; typedef double U __attribute__((vector_size({b}), aligned(8), may_alias)); typedef long long M __attribute__((vector_size({b})));\n\
        static inline V all(double x) {{ return {pre}_set1_pd(x); }} static inline V all(V x) {{ return x; }}\n\
        #define LOAD(q) ((V)*(const U*)(q))\n#define STORE(q, x) (*(U*)(q) = (U)all(x))\n#define FMA(a, b, c) {pre}_fmadd_pd(all(a), all(b), all(c))\n#define FMS(a, b, c) {pre}_fmsub_pd(all(a), all(b), all(c))\n#define FNMA(a, b, c) {pre}_fnmadd_pd(all(a), all(b), all(c))\n\
        static inline V sqrt(V x) {{ return {sqrt}(x); }}\nstatic inline V fabs(V x) {{ return (V)((M)x & 0x7fffffffffffffffLL); }}\nstatic inline V fmax(V a, V b) {{ return a > b ? a : (b != b ? a : b); }}\nstatic inline V fmax(V a, double b) {{ return fmax(a, all(b)); }}\n\
        extern \"C\" void rows(const double* __restrict__ u, double* __restrict__ r, long n, long x0, long x1, double h, double eps, double kappa1, double kappa2, double eta, double chi_floor) {{\n  const long np = n*n*n, sx = n*n, sy = n;\n{once}\
        for (long ix = x0; ix < x1; ix++) for (long iy = 3; iy < n - 3; iy++) for (long i = 3; i < n - 3; i += {lanes}) {{\n    const long iz = i < n - 3 - {lanes} ? i : n - 3 - {lanes}; const long p = (ix*n + iy)*n + iz;\n{body}  }}\n}}\n", b = 8 * lanes)
}
/// The card's stage kernel around the recorded point: the signature and the update of `z4c_rk4_interior`.
pub fn card(g: &Graph) -> String {
    let off = |o: [i8; 3]| { let mut s = String::new(); for (a, n) in o.iter().zip(["sx", "sy", "1"]) { if *a != 0 { s += &format!(" {} {}*{n}", if *a < 0 { "-" } else { "+" }, a.abs()); } } s };
    let (once, body) = g.text("double", "bool", |f, o| format!("u[{f}*np + p{}]", off(o)), |f, v| format!("    rv[{f}] = {v};\n"));
    format!("#define FMA(a, b, c) fma(a, b, c)\n#define FMS(a, b, c) fma(a, b, -(c))\n#define FNMA(a, b, c) fma(-(a), b, c)\n\
        __device__ __forceinline__ void recorded_point(const double* __restrict__ u, long p, int n, double h, double eps, double kappa1, double kappa2, double eta, double* rv) {{\n  const long np = (long)n*n*n, sx = (long)n*n, sy = n; const double chi_floor = CHI_FLOOR;\n{once}{body}}}\n")
}
