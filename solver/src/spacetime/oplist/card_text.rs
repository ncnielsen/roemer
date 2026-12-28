//! The record printed as a function for a graphics card, in CUDA C, which NVRTC, hipRTC and the emulated card compile.
//!
//! On the cards for games an operation in double precision is what costs: they have 1/16 to 1/64 as many units for it as for the rest. So
//! the text is made for few of those, and every rewriting gives the same bits:
//! - s + 2^k·x with k ≥ 0 is one operation, `fma(2^k, x, s)`: the product is exact, so there is one rounding either way (as long as 2^k·x is
//!   a number, |x| < 2^1000);
//! - x / y is q′ = q + r·z with z = 1/y, q = x·z, r = x − q·y, the last two in one rounding each: that is x / y correctly rounded, unless a
//!   number on the way is too large or too small (P. Markstein; Theorem 1 of N. Brisebarre, J.-M. Muller and S. K. Raina, IEEE Transactions
//!   on Computers 53, 1069 (2004)). Whether it may be is asked of the exponents of x and y, in whole numbers. A point where one is outside
//!   is computed again by [`exact`](CardText::exact), which divides;
//! - of an expression and its mirror image, of which a sign chooses one (the upwind differences), the operands are chosen and the
//!   expression is computed once.
//!
//! The order is one in which few numbers are alive at a time ([`Order`]), because a thread has registers for about a hundred.

use super::{Bin, Node, OpList};
use std::collections::HashMap;
use std::fmt::Write;

/// A statement of the text; operands are places in [`Lines::all`].
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
enum Line {
    Node(Node),
    /// c·x + s, or c·x − s: a constant that is a power of two, x, s.
    Scaled(u64, u32, u32, bool),
    /// 1/y.
    Inverse(u32),
    /// x/y with the inverse of y.
    Quotient(u32, u32, u32),
}

impl Line {
    fn operands(self) -> impl Iterator<Item = u32> {
        let o = match self {
            Line::Node(n) => {
                let mut o = [None; 3];
                n.operands().zip(&mut o).for_each(|(x, o)| *o = Some(x));
                o
            }
            Line::Scaled(_, x, s, _) => [Some(x), Some(s), None],
            Line::Inverse(y) => [Some(y), None, None],
            Line::Quotient(x, y, z) => [Some(x), Some(y), Some(z)],
        };
        o.into_iter().flatten()
    }

    /// What is written where it is used and is no number of its own: a sign costs nothing.
    fn free(self) -> bool {
        matches!(self, Line::Node(Node::Const(_) | Node::Param(_) | Node::Neg(_)))
    }
}

#[derive(Default)]
struct Lines {
    all: Vec<Line>,
    place: HashMap<Line, u32>,
    outputs: Vec<u32>,
}

impl Lines {
    fn push(&mut self, l: Line) -> u32 {
        *self.place.entry(l).or_insert_with(|| {
            self.all.push(l);
            self.all.len() as u32 - 1
        })
    }

    /// The record as it stands.
    fn plain(list: &OpList) -> Lines {
        let mut l = Lines::default();
        for &n in &list.nodes {
            l.push(Line::Node(n));
        }
        l.outputs = list.outputs.clone();
        l
    }

    fn node(&self, i: u32) -> Option<Node> {
        match self.all[i as usize] {
            Line::Node(n) => Some(n),
            _ => None,
        }
    }

    fn uses(&self) -> Vec<u32> {
        let mut uses = vec![0; self.all.len()];
        self.outputs.iter().for_each(|&o| uses[o as usize] += 1);
        for i in (0..self.all.len()).rev() {
            if uses[i] > 0 {
                self.all[i].operands().for_each(|o| uses[o as usize] += 1);
            }
        }
        uses
    }

    /// The lines again, each as `change` gives it from its operands' new places.
    fn map(&self, mut change: impl FnMut(&mut Lines, u32, Line) -> u32) -> Lines {
        let uses = self.uses();
        let mut new = Lines::default();
        let mut at = vec![0; self.all.len()];
        for (i, &l) in self.all.iter().enumerate().filter(|&(i, _)| uses[i] > 0) {
            let to = |o: u32| at[o as usize];
            let l = match l {
                Line::Node(n) => Line::Node(match n {
                    Node::Bin(op, a, b) => Node::Bin(op, to(a), to(b)),
                    Node::Neg(a) => Node::Neg(to(a)),
                    Node::Sqrt(a) => Node::Sqrt(to(a)),
                    Node::Abs(a) => Node::Abs(to(a)),
                    Node::Exp(a) => Node::Exp(to(a)),
                    Node::Ln(a) => Node::Ln(to(a)),
                    Node::LnOfPositive(a) => Node::LnOfPositive(to(a)),
                    Node::Choose(m, a, b) => Node::Choose(to(m), to(a), to(b)),
                    n => n,
                }),
                Line::Scaled(c, x, s, minus) => Line::Scaled(c, to(x), to(s), minus),
                Line::Inverse(y) => Line::Inverse(to(y)),
                Line::Quotient(x, y, z) => Line::Quotient(to(x), to(y), to(z)),
            };
            at[i] = change(&mut new, i as u32, l);
        }
        new.outputs = self.outputs.iter().map(|&o| at[o as usize]).collect();
        new
    }

    /// `m ? a : −b` as an expression of chosen operands, where b is a with other fields.
    fn choose_early(&self) -> Lines {
        // what is computed whatever becomes of the choices
        let mut wanted = vec![false; self.all.len()];
        self.outputs.iter().for_each(|&o| wanted[o as usize] = true);
        for i in (0..self.all.len()).rev().filter(|&i| self.mirrored(i as u32).is_none()) {
            if wanted[i] {
                self.all[i].operands().for_each(|o| wanted[o as usize] = true);
            }
        }
        // (`map` gives the lines their new places; the two sides are found again there by what they were)
        let mut at: HashMap<u32, u32> = HashMap::new();
        self.map(|new, i, l| {
            let to = match (self.mirrored(i), l) {
                (Some((_, a, b)), Line::Node(Node::Choose(m, ..))) => {
                    let one = self.one_of(new, &at, &wanted, m, a, b).expect("the two sides were compared");
                    let other = new.push(Line::Node(Node::Neg(one)));
                    new.push(Line::Node(Node::Choose(m, one, other)))
                }
                _ => new.push(l),
            };
            at.insert(i, to);
            to
        })
    }

    /// (m, a, b) of line i, if it is m ? a : −b and a and b are the same expression of different fields.
    fn mirrored(&self, i: u32) -> Option<(u32, u32, u32)> {
        let Some(Node::Choose(m, a, minus)) = self.node(i) else { return None };
        let Some(Node::Neg(b)) = self.node(minus) else { return None };
        (a != b && self.alike(a, b)).then_some((m, a, b))
    }

    fn alike(&self, a: u32, b: u32) -> bool {
        a == b
            || match (self.node(a), self.node(b)) {
                (Some(Node::Field(..)), Some(Node::Field(..))) => true,
                (Some(Node::Bin(p, a, b)), Some(Node::Bin(q, c, d))) => p == q && self.pairs(p, [a, b], [c, d]).is_some(),
                (Some(Node::Neg(a)), Some(Node::Neg(b))) => self.alike(a, b),
                _ => false,
            }
    }

    /// The operands of two operations that belong together.
    fn pairs(&self, op: Bin, [a, b]: [u32; 2], [c, d]: [u32; 2]) -> Option<[(u32, u32); 2]> {
        if self.alike(a, c) && self.alike(b, d) {
            Some([(a, c), (b, d)])
        } else if matches!(op, Bin::Add | Bin::Mul) && self.alike(a, d) && self.alike(b, c) {
            Some([(a, d), (b, c)])
        } else {
            None
        }
    }

    /// m ? a : b with the choice as far inside as saves work: around what is computed anyway.
    fn one_of(&self, new: &mut Lines, at: &HashMap<u32, u32>, wanted: &[bool], m: u32, a: u32, b: u32) -> Option<u32> {
        if a == b {
            return Some(at[&a]);
        }
        if wanted[a as usize] && wanted[b as usize] || matches!(self.node(a), Some(Node::Field(..))) {
            return Some(new.push(Line::Node(Node::Choose(m, at[&a], at[&b]))));
        }
        let n = match (self.node(a)?, self.node(b)?) {
            (Node::Bin(op, a, b), Node::Bin(_, c, d)) => {
                let [(a, c), (b, d)] = self.pairs(op, [a, b], [c, d])?;
                Node::Bin(op, self.one_of(new, at, wanted, m, a, c)?, self.one_of(new, at, wanted, m, b, d)?)
            }
            (Node::Neg(a), Node::Neg(b)) => Node::Neg(self.one_of(new, at, wanted, m, a, b)?),
            _ => return None,
        };
        Some(new.push(Line::Node(n)))
    }

    /// The factor and x of a line 2^k·x with k ≥ 0, or −2^k·x.
    fn power_of_two(&self, i: u32) -> Option<(f64, u32)> {
        let Some(Node::Bin(Bin::Mul, a, b)) = self.node(i) else { return None };
        [(a, b), (b, a)].into_iter().find_map(|(c, x)| match self.node(c) {
            Some(Node::Const(c)) => Some((f64::from_bits(c), x)).filter(|(c, _)| c.abs() >= 1.0 && c.is_finite() && c.to_bits() << 12 == 0),
            _ => None,
        })
    }

    /// Products that are exact go into the sums.
    fn scale_in_sums(&self) -> Lines {
        self.map(|new, _, l| {
            let l = match l {
                Line::Node(Node::Bin(op @ (Bin::Add | Bin::Sub), a, b)) => match (new.power_of_two(a), new.power_of_two(b)) {
                    (_, Some((c, x))) => Line::Scaled((if op == Bin::Sub { -c } else { c }).to_bits(), x, a, false),
                    (Some((c, x)), None) => Line::Scaled(c.to_bits(), x, b, op == Bin::Sub),
                    _ => l,
                },
                l => l,
            };
            new.push(l)
        })
    }

    /// Divisions with a divisor that has another one as multiplications.
    fn divide_by_inverse(&self) -> Lines {
        let uses = self.uses();
        let mut by: HashMap<u32, u32> = HashMap::new();
        for (i, l) in self.all.iter().enumerate().filter(|&(i, _)| uses[i] > 0) {
            if let (Line::Node(Node::Bin(Bin::Div, _, y)), true) = (l, uses[i] > 0) {
                *by.entry(*y).or_default() += 1;
            }
        }
        self.map(|new, i, l| match (self.node(i), l) {
            (Some(Node::Bin(Bin::Div, _, old)), Line::Node(Node::Bin(_, x, y))) if by[&old] > 1 => {
                let z = new.push(Line::Inverse(y));
                new.push(Line::Quotient(x, y, z))
            }
            _ => new.push(l),
        })
    }

    /// The operations in double precision: a division counts for 8, as the cards' compilers write it.
    fn cost(&self) -> usize {
        let uses = self.uses();
        let cost = |l: &Line| match l {
            Line::Node(Node::Bin(Bin::Div, ..) | Node::Sqrt(_)) | Line::Inverse(_) => 8,
            Line::Node(Node::Exp(_) | Node::Ln(_) | Node::LnOfPositive(_)) => 60,
            Line::Node(Node::Bin(Bin::Or, ..)) => 0,
            Line::Node(Node::Bin(..)) | Line::Scaled(..) => 1,
            Line::Quotient(..) => 3,
            Line::Node(_) => 0,
        };
        self.all.iter().zip(&uses).filter(|&(_, &u)| u > 0).map(|(l, _)| cost(l)).sum()
    }
}

/// How the lines are put in order.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Order {
    /// Each output with all that it still needs, one after the other.
    ByOutput,
    /// From the last line to the first, always the one whose operands add the fewest numbers to those alive. A field's value that was not
    /// used for this many of the [`Lines::kept`] is read again.
    FewAlive { read_again_after: usize },
}

/// The order of the text that every point computes: the quickest measured, on an RTX 4090 and an RX 9070 XT (`rebuild_equations_card.md`).
const FAST: Order = Order::FewAlive { read_again_after: 30 };

/// The lines in order; one that comes twice is a field read again.
type Sequence = Vec<u32>;

impl Lines {
    fn is_field(&self, i: u32) -> bool {
        matches!(self.all[i as usize], Line::Node(Node::Field(..)))
    }

    /// The numbers that line i is computed from, without their signs.
    fn numbers(&self, i: u32) -> impl Iterator<Item = u32> {
        self.all[i as usize].operands().filter_map(|o| self.number(o))
    }

    /// Line i without its sign, if it is then a number of its own.
    fn number(&self, mut i: u32) -> Option<u32> {
        while let Line::Node(Node::Neg(a)) = self.all[i as usize] {
            i = a;
        }
        (!self.all[i as usize].free()).then_some(i)
    }

    /// The numbers that the outputs are.
    fn results(&self) -> impl Iterator<Item = u32> {
        self.outputs.iter().filter_map(|&o| self.number(o))
    }

    /// The lines that become statements, for each one whose result is used more than once or goes out: that result and what is used once
    /// on the way to it come together. (A field is read where it is needed.)
    fn kept(&self) -> Vec<bool> {
        let uses = self.uses();
        let mut kept: Vec<bool> = (0..self.all.len()).map(|i| uses[i] > 1).collect();
        for i in 0..self.all.len() {
            // (what is used through a sign)
            if let (true, Line::Node(Node::Neg(a))) = (kept[i], self.all[i]) {
                kept[a as usize] = true;
            }
        }
        self.results().for_each(|o| kept[o as usize] = true);
        for (i, k) in kept.iter_mut().enumerate() {
            *k &= !self.all[i].free() && !self.is_field(i as u32);
        }
        kept
    }

    /// What the kept line i is computed from: kept lines, and fields.
    fn needs(&self, i: u32, kept: &[bool]) -> [Vec<u32>; 2] {
        let (mut lines, mut fields, mut look) = (Vec::new(), Vec::new(), vec![i]);
        while let Some(i) = look.pop() {
            for o in self.all[i as usize].operands() {
                match () {
                    _ if self.is_field(o) => fields.push(o),
                    _ if kept[o as usize] => lines.push(o),
                    _ => look.push(o),
                }
            }
        }
        [lines, fields].map(|mut v| {
            v.sort_unstable();
            v.dedup();
            v
        })
    }
}

fn order(l: &Lines, how: Order) -> Sequence {
    let kept = l.kept();
    let (goals, again) = match how {
        Order::ByOutput => (l.results().collect(), usize::MAX),
        Order::FewAlive { read_again_after } => (from_the_end(l, &kept, read_again_after), read_again_after),
    };
    let mut w = Writer { l, kept, again, read: HashMap::new(), done: vec![false; l.all.len()], now: 0, out: Vec::new() };
    goals.into_iter().for_each(|g| w.line(g));
    w.out
}

struct Writer<'a> {
    l: &'a Lines,
    kept: Vec<bool>,
    again: usize,
    /// When each field's value was used last, in kept lines.
    read: HashMap<u32, usize>,
    done: Vec<bool>,
    now: usize,
    out: Sequence,
}

impl Writer<'_> {
    fn line(&mut self, i: u32) {
        if self.done[i as usize] {
            return;
        }
        if self.l.is_field(i) {
            if self.read.insert(i, self.now).is_none_or(|t| self.now - t > self.again) {
                self.out.push(i);
            }
            return;
        }
        // kept lines first, so that a field's value stays only as long as this one is made
        if self.kept[i as usize] {
            let [lines, _] = self.l.needs(i, &self.kept);
            lines.into_iter().for_each(|o| self.line(o));
        }
        self.l.numbers(i).for_each(|o| self.line(o));
        self.out.push(i);
        self.done[i as usize] = true;
        self.now += usize::from(self.kept[i as usize]);
    }
}

/// The kept lines for [`Order::FewAlive`], first to last.
fn from_the_end(l: &Lines, kept: &[bool], read_again_after: usize) -> Vec<u32> {
    let needs: HashMap<u32, [Vec<u32>; 2]> = (0..l.all.len() as u32).filter(|&i| kept[i as usize]).map(|i| (i, l.needs(i, kept))).collect();
    let mut users = vec![0; l.all.len()];
    needs.values().flat_map(|n| &n[0]).for_each(|&o| users[o as usize] += 1);
    let mut ready: Vec<u32> = needs.keys().copied().filter(|&i| users[i as usize] == 0).collect();
    // since when (from the end) a number is alive, and when a field's value was used last
    let (mut alive, mut read) = (HashMap::<u32, i64>::new(), HashMap::<u32, usize>::new());
    let mut order = Vec::new();
    while let Some(&next) = ready.iter().min_by_key(|&&i| {
        let [lines, fields] = &needs[&i];
        let more = lines.iter().filter(|o| !alive.contains_key(o)).count() as i64 - i64::from(alive.contains_key(&i));
        let reads = fields.iter().filter(|f| read.get(f).is_none_or(|t| order.len() - t > read_again_after)).count();
        (more, -alive.get(&i).unwrap_or(&0), reads, i)
    }) {
        ready.retain(|&i| i != next);
        order.push(next);
        alive.remove(&next);
        let now = order.len();
        let [lines, fields] = &needs[&next];
        read.extend(fields.iter().map(|&f| (f, now)));
        for &o in lines {
            alive.entry(o).or_insert(now as i64);
            users[o as usize] -= 1;
            if users[o as usize] == 0 {
                ready.push(o);
            }
        }
    }
    order.reverse();
    order
}

/// The most numbers alive at a time in this order, the fields' values with them.
fn alive(l: &Lines, order: &Sequence) -> usize {
    let mut last: HashMap<u32, (usize, usize)> = HashMap::new();
    let mut change = vec![0i64; order.len() + 1];
    let ended = |(from, to): (usize, usize), change: &mut Vec<i64>| {
        change[from] += 1;
        change[to] -= 1;
    };
    for (k, &i) in order.iter().enumerate() {
        for o in l.numbers(i) {
            last.entry(o).and_modify(|e| e.1 = k);
        }
        if let Some(e) = last.insert(i, (k, k + 1)) {
            ended(e, &mut change);
        }
    }
    for o in l.results() {
        last.entry(o).and_modify(|e| e.1 = order.len());
    }
    last.into_values().for_each(|e| ended(e, &mut change));
    let mut now = 0;
    change.iter().map(|c| {
        now += c;
        now
    }).max().unwrap_or(0) as usize
}

/// The names in the text of what the record leaves open.
pub struct Names<'a> {
    pub params: &'a [&'a str],
}

/// The statements of a function that computes the record's outputs.
pub struct CardText {
    /// The fast text: it sets `outside` (an `unsigned`, declared by the caller) where [`exact`](Self::exact) has to be asked instead.
    pub fast: String,
    /// The operations as recorded.
    pub exact: String,
    /// The same with the upwind side chosen early ([`print_in_pieces`]).
    pub exact_in_pieces: String,
    /// (operations in double precision, most numbers alive) of the fast text.
    pub sizes: (usize, usize),
}

/// What the text needs before it. `NOTHING(k)` declares `none<k>`, a zero that the compiler does not know for one: it would otherwise see that
/// a field is read again from the same place and keep the value, which is what the second reading is there to avoid.
///
/// The exact text stands there twice, and `IN_PIECES` chooses. AMD's compiler has to inline that text and takes most of its time to find registers for a long run of
/// statements. `PIECE(k)` opens a piece that the compiler does not know to be carried out always, so each stays a run of its own; `READS(f)` names a field in it.
/// NVIDIA's compiler takes six times as long with the pieces as without.
pub const HELPERS: &str = r#"
#if defined(__HIPRTC__) || defined(__HIP__) || defined(__AMDGPU__)
#define NOTHING(k) int none##k; asm("s_mov_b32 %0, 0 ; " #k : "=s"(none##k));
#define APART  // (every function has to be inlined there, gpu/src/device.rs)
#define IN_PIECES
#define PIECE(k) { int go##k; asm volatile("s_mov_b32 %0, 1 ; piece " #k : "=s"(go##k)); if (go##k) { const long long at = p + (go##k - 1);
#elif defined(__CUDACC__) || defined(__CUDACC_RTC__)
#define NOTHING(k) int none##k; asm("mov.u32 %0, 0; // " #k : "=r"(none##k));
#define APART __attribute__((noinline))
#else
#define NOTHING(k) const int none##k = 0;
#define APART __attribute__((noinline))
#define PIECE(k) {{ const long long at = p;
#endif
#define READS(k) const double* __restrict__ f##k = u + (k * npts + at);
// the exponents of x within 2^±900, or x = 0: else not 0
__device__ __forceinline__ unsigned far_exponent(double x) {
    union { double d; unsigned w[2]; } v;
    v.d = x;
    unsigned e = (v.w[1] >> 20) & 0x7ffu;
    return (e - 123u > 1800u) & (((v.w[1] << 1) | v.w[0]) != 0u);
}
// a divisor: positive, within 2^±60 (then nothing between x and x/y is too large or too small)
__device__ __forceinline__ unsigned far_divisor(double y) {
    union { double d; unsigned w[2]; } v;
    v.d = y;
    return (v.w[1] >> 20) - 963u > 120u;
}
// x/y with z = 1/y (card_text.rs); r with this sign so that ±0/y keeps its sign
__device__ __forceinline__ double quotient(double x, double y, double z) {
    double q = x * z;
    double r = fma(q, y, -x);
    return fma(r, -z, q);
}
"#;

/// [`exp`](crate::spacetime::real::exp) and [`ln_of_any`](crate::spacetime::real::ln_of_any) for cards, line by line: for a text that calls them.
pub const OWN_FUNCTIONS: &str = r#"
__device__ __forceinline__ double own_exp(double y) {
    if (y < -708.0) return 0.0;
    if (y > 709.0) return __longlong_as_double(0x7ff0000000000000LL);
    double k = round(y * 1.4426950408889634);
    double r = (y - k * 0.6931471803691238) - k * 1.9082149292705877e-10;
    double acc = 1.0;
    for (int i = 17; i >= 1; i--) acc = 1.0 + r * acc / (double)i;
    return acc * __longlong_as_double(((long long)k + 1023) << 52);
}
__device__ __forceinline__ double own_ln(double x) {
    if (!(x >= 2.2250738585072014e-308 && x < __longlong_as_double(0x7ff0000000000000LL))) {
        if (x >= 0.0) return __longlong_as_double(x > 1.0 ? 0x7ff0000000000000LL : (long long)0xfff0000000000000ULL);
        return __longlong_as_double(0x7ff8000000000000LL);
    }
    long long bits = __double_as_longlong(x);
    long long e = ((bits >> 52) & 0x7ff) - 1023;
    double m = __longlong_as_double((bits & 0x000fffffffffffffLL) | 0x3ff0000000000000LL);
    if (m > 1.4142135623730951) {
        m *= 0.5;
        e += 1;
    }
    double s = (m - 1.0) / (m + 1.0);
    double t = s * s;
    double poly = 1.0 / 25.0;
    for (int k = 11; k >= 0; k--) poly = poly * t + 1.0 / (double)(2 * k + 1);
    double ef = (double)e;
    return ef * 0.6931471803691238 + (2.0 * s * poly + ef * 1.9082149292705877e-10);
}
"#;

impl OpList {
    /// The record as statements that read the fields at `f<number>[offset]`, with the offsets of the neighbours along x and y in `sx`, `sy`, and
    /// write `rv[number of the output]`.
    pub fn card_text(&self, names: &Names) -> CardText {
        let plain = Lines::plain(self);
        let early = plain.choose_early();
        let fast = early.scale_in_sums().divide_by_inverse();
        let o = order(&fast, FAST);
        CardText {
            fast: print(&fast, &o, names),
            exact: self.exact_text(names),
            exact_in_pieces: print_in_pieces(&early, &order(&early, FAST), names),
            sizes: (fast.cost(), alive(&fast, &o)),
        }
    }

    /// [`CardText::exact`] alone.
    pub fn exact_text(&self, names: &Names) -> String {
        let plain = Lines::plain(self);
        print(&plain, &order(&plain, Order::ByOutput), names)
    }
}

/// The operand i as it stands in an expression; `number`: the name of a number computed before.
fn operand(l: &Lines, names: &Names, i: u32, number: &dyn Fn(u32) -> String) -> String {
    match l.all[i as usize] {
        Line::Node(Node::Const(b)) => hex(f64::from_bits(b)),
        Line::Node(Node::Param(k)) => names.params[k as usize].to_string(),
        Line::Node(Node::Neg(a)) => format!("(-{})", operand(l, names, a, number)),
        _ => number(i),
    }
}

/// Whether line i is a condition, not a number.
fn is_condition(l: &Lines, i: u32) -> bool {
    matches!(l.all[i as usize], Line::Node(Node::Bin(Bin::Ge | Bin::Gt | Bin::Ne | Bin::Or, ..)))
}

/// Line i as an expression of its operands. `again`: what is added to a field's offset.
fn expression(l: &Lines, i: u32, name: &dyn Fn(u32) -> String, again: &str) -> String {
    match l.all[i as usize] {
        Line::Node(n) => match n {
            Node::Field(f, at) => format!("f{f}[{}{again}]", place(at)),
            Node::Input(k) => format!("x[{k}]"),
            Node::Bin(Bin::Max, a, b) => format!("fmax({}, {})", name(a), name(b)),
            Node::Bin(op, a, b) => {
                let sign = match op {
                    Bin::Add => "+",
                    Bin::Sub => "-",
                    Bin::Mul => "*",
                    Bin::Div => "/",
                    Bin::Ge => ">=",
                    Bin::Gt => ">",
                    Bin::Ne => "!=",
                    // (both sides are computed, so nothing is gained by leaving one out)
                    Bin::Or | Bin::Max => "|",
                };
                format!("{} {sign} {}", name(a), name(b))
            }
            Node::Sqrt(a) => format!("sqrt({})", name(a)),
            Node::Abs(a) => format!("fabs({})", name(a)),
            Node::Exp(a) => format!("own_exp({})", name(a)),
            Node::Ln(a) => format!("own_ln({})", name(a)),
            Node::LnOfPositive(a) => format!("ln_of_positive({})", name(a)),
            Node::Choose(m, a, b) => format!("{} ? {} : {}", name(m), name(a), name(b)),
            Node::Const(_) | Node::Param(_) | Node::Neg(_) => unreachable!("written where it is used"),
        },
        Line::Scaled(c, x, s, minus) => format!("fma({}, {}, {}{})", hex(f64::from_bits(c)), name(x), if minus { "-" } else { "" }, name(s)),
        Line::Inverse(y) => format!("1.0 / {}", name(y)),
        Line::Quotient(x, y, z) => format!("quotient({}, {}, {})", name(x), name(y), name(z)),
    }
}

/// For a field that is read again: what is added to its offset, so that the compiler does not see that it is the same place.
#[derive(Default)]
struct Again(HashMap<u32, usize>);

impl Again {
    fn of(&mut self, l: &Lines, i: u32) -> String {
        if !l.is_field(i) {
            return String::new();
        }
        let n = self.0.entry(i).or_default();
        *n += 1;
        if *n > 1 { format!(" + none{}", *n - 1) } else { String::new() }
    }

    /// What the text needs before it.
    fn nothings(self) -> String {
        (1..self.0.into_values().max().unwrap_or(0)).map(|n| format!("NOTHING({n})\n")).collect()
    }
}

/// One statement for each line, with a name of its own.
fn print(l: &Lines, order: &Sequence, names: &Names) -> String {
    let mut number: HashMap<u32, usize> = HashMap::new();
    let mut again = Again::default();
    let mut c = String::new();
    for (k, &i) in order.iter().enumerate() {
        let name = |i: u32| operand(l, names, i, &|i| format!("t{}", number[&i]));
        match l.all[i as usize] {
            Line::Inverse(y) => writeln!(c, "outside |= far_divisor({});", name(y)).unwrap(),
            Line::Quotient(x, ..) => writeln!(c, "outside |= far_exponent({});", name(x)).unwrap(),
            _ => {}
        }
        writeln!(c, "const {} t{k} = {};", if is_condition(l, i) { "bool" } else { "double" }, expression(l, i, &name, &again.of(l, i))).unwrap();
        number.insert(i, k);
    }
    for (f, &o) in l.outputs.iter().enumerate() {
        writeln!(c, "rv[{f}] = {};", operand(l, names, o, &|i| format!("t{}", number[&i]))).unwrap();
    }
    again.nothings() + &c
}

/// Lines in a piece: AMD's compiler takes the same time with 50 to 400.
const PIECE: usize = 200;

/// The same in pieces of [`PIECE`] lines. Numbers that a later piece uses are kept in `v`, conditions in `m`; a place is used again when its number is not needed any more.
fn print_in_pieces(l: &Lines, order: &Sequence, names: &Names) -> String {
    // the last use of what each line computes (a field read twice is computed twice)
    let mut last: Vec<usize> = (0..order.len()).collect();
    let mut now: HashMap<u32, usize> = HashMap::new();
    for (k, &i) in order.iter().enumerate() {
        l.numbers(i).for_each(|o| last[now[&o]] = k);
        now.insert(i, k);
    }
    l.results().for_each(|o| last[now[&o]] = order.len());
    let mut ends: Vec<Vec<usize>> = vec![Vec::new(); order.len() + 1];
    last.iter().enumerate().for_each(|(k, &e)| ends[e].push(k));
    // [numbers, conditions]: the free places and how many there are
    let (mut free, mut places) = ([Vec::new(), Vec::new()], [0usize; 2]);
    let mut at: Vec<usize> = Vec::with_capacity(order.len());
    let mut now: HashMap<u32, usize> = HashMap::new();
    let mut lines = Vec::with_capacity(order.len());
    let mut again = Again::default();
    for (k, &i) in order.iter().enumerate() {
        let kind = |i: u32| is_condition(l, i) as usize;
        let kept = |at: &[usize], now: &HashMap<u32, usize>, i: u32| format!("{}[{}]", ["v", "m"][kind(i)], at[now[&i]]);
        let e = expression(l, i, &|i| operand(l, names, i, &|i| kept(&at, &now, i)), &again.of(l, i));
        ends[k].iter().filter(|&&d| d < k).for_each(|&d| free[kind(order[d])].push(at[d]));
        let place = free[kind(i)].pop().unwrap_or_else(|| {
            places[kind(i)] += 1;
            places[kind(i)] - 1
        });
        at.push(place);
        now.insert(i, k);
        if last[k] == k {
            free[kind(i)].push(place);
        }
        lines.push(format!("{} = {e};", kept(&at, &now, i)));
    }
    let mut results = String::new();
    for (f, &o) in l.outputs.iter().enumerate() {
        writeln!(results, "rv[{f}] = {};", operand(l, names, o, &|i| format!("v[{}]", at[now[&i]]))).unwrap();
    }
    let mut c = again.nothings() + &format!("double v[{}];\nbool m[{}];\n", places[0].max(1), places[1].max(1));
    let pieces = order.len().div_ceil(PIECE);
    for (k, (piece, own)) in lines.chunks(PIECE).zip(order.chunks(PIECE)).enumerate() {
        let read: std::collections::BTreeSet<_> = own.iter().filter_map(|&i| match l.all[i as usize] { Line::Node(Node::Field(f, _)) => Some(f), _ => None }).collect();
        let read: String = read.iter().map(|f| format!("READS({f})\n")).collect();
        // (the results in the last piece: after it they would all stay in registers beside those of the fast text)
        writeln!(c, "PIECE({k})\n{read}{}\n{}}}}}", piece.join("\n"), if k + 1 == pieces { &results } else { "" }).unwrap();
    }
    c
}

/// The offset of a neighbour.
fn place([x, y, z]: [i8; 3]) -> String {
    let mut s = String::new();
    for (k, along) in [(x, " * sx"), (y, " * sy"), (z, "")] {
        if k != 0 {
            write!(s, "{}{}{along}", if k < 0 { " - " } else if s.is_empty() { "" } else { " + " }, k.unsigned_abs()).unwrap();
        }
    }
    if s.is_empty() { "0".into() } else { s.trim_start().into() }
}

/// A number as C writes it exactly, in base 16.
fn hex(x: f64) -> String {
    let (bits, sign) = (x.to_bits(), if x.is_sign_negative() { "-" } else { "" });
    let (digits, exponent) = (format!("{:013x}", bits & ((1 << 52) - 1)), (bits >> 52 & 0x7ff) as i64 - 1023);
    let digits = digits.trim_end_matches('0');
    if x == 0.0 {
        return format!("{sign}0.0");
    }
    assert!(x.is_normal());
    format!("{sign}0x1{}{digits}p{exponent:+}", if digits.is_empty() { "" } else { "." })
}

#[cfg(test)]
mod tests {
    use super::super::Rec;
    use super::*;
    use crate::spacetime::real::Real;
    use crate::spacetime::z4c_rates::advect_upwind4;

    /// The upwind difference: the fields are chosen by the sign of the shift, the exact products are in the sums, the division is by the inverse.
    #[test]
    fn a_term_prints_for_a_card() {
        let list = OpList::record(|| {
            let d = |f: usize| advect_upwind4(|k| Rec::field(f, [k, 0, 0]), Rec::param(1), Rec::param(0));
            vec![d(0), Rec::c(2.0) * d(1) + Rec::field(0, [0, -1, 2])]
        });
        let text = list.card_text(&Names { params: &["h", "beta"] });
        assert_eq!(text.sizes, (35, 8), "{}", text.fast);
        for part in [" = beta >= 0.0;\n", " ? ", "f0[1 * sx]", "f0[- 1 * sx]", "f0[- 1 * sy + 2]", "outside |= far_divisor(", "quotient(", "fma(0x1p+1, "] {
            assert!(text.fast.contains(part), "{part} is not in\n{}", text.fast);
        }
        for exact in [&text.exact, &text.exact_in_pieces] {
            assert!(!exact.contains("quotient") && !exact.contains("fma") && exact.contains(" / "));
        }
    }

    /// The arithmetic of [`HELPERS`], here in Rust: x / y to the last bit, the sign of 0 included, and s + 2^k·x in one rounding.
    #[test]
    fn rewritten_operations_give_the_same_bits() {
        let mut seed = 0x9e37_79b9_7f4a_7c15u64;
        let mut number = |exponents: u64| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            // any digits, often few of them; the exponent within 2^±`exponents`
            let digits = seed >> 12 & if seed & 3 == 0 { !0 << 40 } else { !0 };
            f64::from_bits(seed << 63 | (1023 - exponents + (seed >> 3) % (2 * exponents + 1)) << 52 | digits)
        };
        let quotient = |x: f64, y: f64| {
            let z = 1.0 / y;
            let q = x * z;
            q.mul_add(y, -x).mul_add(-z, q)
        };
        for _ in 0..1_000_000 {
            let (x, y, s) = (number(899), number(59).abs(), number(300));
            assert_eq!(quotient(x, y).to_bits(), (x / y).to_bits(), "{x:e} / {y:e}");
            let near = number(1);
            assert_eq!(quotient(near, y).to_bits(), (near / y).to_bits(), "{near:e} / {y:e}");
            for c in [2.0, -8.0, 64.0] {
                assert_eq!(f64::mul_add(c, x, s).to_bits(), (s + c * x).to_bits());
                assert_eq!(f64::mul_add(c, near, y).to_bits(), (y + c * near).to_bits());
            }
        }
        for x in [0.0, -0.0] {
            assert_eq!(quotient(x, 0.3).to_bits(), (x / 0.3).to_bits());
        }
    }

    /// Every number is computed before it is used, whatever the order, and reading fields again leaves fewer alive.
    #[test]
    fn orders_are_complete() {
        use crate::spacetime::{z4c::Z4cParams, z4c_rates::{write_down, Options}};
        let l = Lines::plain(&write_down(&Options::new(&Z4cParams::default(), 0.1, false, 0, None))).choose_early().scale_in_sums().divide_by_inverse();
        let mut most = Vec::new();
        for how in [Order::ByOutput, Order::FewAlive { read_again_after: usize::MAX }, FAST] {
            let o = order(&l, how);
            let mut have = vec![false; l.all.len()];
            for &i in &o {
                assert!(l.numbers(i).all(|n| have[n as usize]) && (!have[i as usize] || l.is_field(i)));
                have[i as usize] = true;
            }
            assert!(l.results().all(|i| have[i as usize]));
            most.push(alive(&l, &o));
        }
        println!("{} operations; most alive: {most:?}", l.cost());
        assert!(most[1] < most[0] && most[2] < most[1]);
    }
}
