//! Equations as a list of operations: written down once by running them over [`Rec`], then carried out for a group of neighbouring
//! points at a time ([`OpList`]).
//!
//! The list holds +, −, ×, ÷, √, |x|, the maximum, comparisons and choices, in an order in which every operand is ready. IEEE 754 fixes
//! the result of each to the last bit, so the list gives the bits of the same text run over `f64`, on every processor and for every
//! number of points per instruction. Three things are done while it is written, none of which changes a bit:
//! - an operation asked for again on the same operands is done once (a + b and b + a are the same, a·b and b·a too);
//! - x + (−0), x − (+0), 1·x and x/1 are x; an operation on constants is done at once;
//! - what depends only on the run's parameters is computed once for each thread, not at each point.
//!
//! A sum of several terms is one step: c + a₁·b₁ + a₂·b₂ + …, from the left, each product and each sum rounded as in the text. A
//! difference is there the sum with the opposite term, and a term without a factor is multiplied by 1; both are exact. Only the sign of a
//! NaN may differ from the text's.

use super::real::Real;
use std::cell::RefCell;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub, SubAssign};

/// The most points per group.
pub const LANES: usize = 64;

/// A group has a multiple of this many points; so many are in the processor's registers at a time.
pub const PART: usize = 16;

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
enum Bin {
    Add,
    Sub,
    Mul,
    Div,
    Max,
    Ge,
    Gt,
    Ne,
    Or,
}

/// One written-down operation; operands are places in the record.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
enum Node {
    Const(u64),
    /// A parameter of the run.
    Param(u16),
    /// A field at the point plus an offset.
    Field(u16, [i8; 3]),
    /// A number the caller computes at each point.
    Input(u16),
    Bin(Bin, u32, u32),
    Neg(u32),
    Sqrt(u32),
    Abs(u32),
    Choose(u32, u32, u32),
}

impl Node {
    fn operands(self) -> impl Iterator<Item = u32> {
        let o = match self {
            Node::Const(_) | Node::Param(_) | Node::Field(..) | Node::Input(_) => [None; 3],
            Node::Bin(_, a, b) => [Some(a), Some(b), None],
            Node::Neg(a) | Node::Sqrt(a) | Node::Abs(a) => [Some(a), None, None],
            Node::Choose(m, a, b) => [Some(m), Some(a), Some(b)],
        };
        o.into_iter().flatten()
    }
}

#[derive(Default)]
struct Record {
    nodes: Vec<Node>,
    place: HashMap<Node, u32>,
}

thread_local! {
    static RECORD: RefCell<Record> = RefCell::default();
}

/// The number type that writes down what is done with it ([`OpList::record`]).
#[derive(Clone, Copy, Debug)]
pub struct Rec(u32);

fn push(n: Node) -> Rec {
    RECORD.with_borrow_mut(|r| {
        Rec(*r.place.entry(n).or_insert_with(|| {
            r.nodes.push(n);
            r.nodes.len() as u32 - 1
        }))
    })
}

impl Rec {
    /// The run's parameter number `i`.
    pub fn param(i: usize) -> Rec {
        push(Node::Param(i as u16))
    }
    /// Field `f` at the point plus `offset`.
    pub fn field(f: usize, offset: [isize; 3]) -> Rec {
        push(Node::Field(f as u16, offset.map(|o| o as i8)))
    }
    /// The caller's number `i` at the point.
    pub fn input(i: usize) -> Rec {
        push(Node::Input(i as u16))
    }
    fn constant(self) -> Option<f64> {
        RECORD.with_borrow(|r| match r.nodes[self.0 as usize] {
            Node::Const(b) => Some(f64::from_bits(b)),
            _ => None,
        })
    }
    /// Whether it is this constant, with this sign.
    fn is(self, x: f64) -> bool {
        self.constant().is_some_and(|c| c.to_bits() == x.to_bits())
    }
    fn bin(op: Bin, a: Rec, b: Rec) -> Rec {
        match (a.constant(), b.constant()) {
            (Some(x), Some(y)) => Rec::c(bin(op, x, y)),
            _ if matches!(op, Bin::Add | Bin::Mul) => push(Node::Bin(op, a.0.min(b.0), a.0.max(b.0))),
            _ => push(Node::Bin(op, a.0, b.0)),
        }
    }
}

impl Add for Rec {
    type Output = Rec;
    fn add(self, o: Rec) -> Rec {
        if self.is(-0.0) {
            return o;
        }
        if o.is(-0.0) { self } else { Rec::bin(Bin::Add, self, o) }
    }
}
impl Sub for Rec {
    type Output = Rec;
    fn sub(self, o: Rec) -> Rec {
        if o.is(0.0) { self } else { Rec::bin(Bin::Sub, self, o) }
    }
}
impl Mul for Rec {
    type Output = Rec;
    fn mul(self, o: Rec) -> Rec {
        if self.is(1.0) {
            return o;
        }
        if o.is(1.0) { self } else { Rec::bin(Bin::Mul, self, o) }
    }
}
impl Div for Rec {
    type Output = Rec;
    fn div(self, o: Rec) -> Rec {
        if o.is(1.0) { self } else { Rec::bin(Bin::Div, self, o) }
    }
}
impl Neg for Rec {
    type Output = Rec;
    fn neg(self) -> Rec {
        self.constant().map_or_else(|| push(Node::Neg(self.0)), |x| Rec::c(-x))
    }
}
impl AddAssign for Rec {
    fn add_assign(&mut self, o: Rec) {
        *self = *self + o;
    }
}
impl SubAssign for Rec {
    fn sub_assign(&mut self, o: Rec) {
        *self = *self - o;
    }
}
impl std::iter::Sum for Rec {
    /// As the sum of an iterator of `f64`, which starts at −0.
    fn sum<I: Iterator<Item = Rec>>(i: I) -> Rec {
        i.fold(Rec::c(-0.0), |a, b| a + b)
    }
}

impl Real for Rec {
    type Mask = Rec;
    fn c(x: f64) -> Rec {
        push(Node::Const(x.to_bits()))
    }
    fn sqrt(self) -> Rec {
        push(Node::Sqrt(self.0))
    }
    fn abs(self) -> Rec {
        push(Node::Abs(self.0))
    }
    fn max(self, o: Rec) -> Rec {
        Rec::bin(Bin::Max, self, o)
    }
    fn ge(self, o: Rec) -> Rec {
        Rec::bin(Bin::Ge, self, o)
    }
    fn gt(self, o: Rec) -> Rec {
        Rec::bin(Bin::Gt, self, o)
    }
    fn ne(self, o: Rec) -> Rec {
        Rec::bin(Bin::Ne, self, o)
    }
    fn or(a: Rec, b: Rec) -> Rec {
        Rec::bin(Bin::Or, a, b)
    }
    fn choose(m: Rec, a: Rec, b: Rec) -> Rec {
        match m.constant() {
            Some(m) => if m != 0.0 { a } else { b },
            None => push(Node::Choose(m.0, a.0, b.0)),
        }
    }
}

/// An answer is kept as a number: 1 for yes, 0 for no.
#[inline(always)]
fn yes(m: bool) -> f64 {
    if m { 1.0 } else { 0.0 }
}

#[inline(always)]
fn bin(op: Bin, a: f64, b: f64) -> f64 {
    match op {
        Bin::Add => a + b,
        Bin::Sub => a - b,
        Bin::Mul => a * b,
        Bin::Div => a / b,
        Bin::Max => a.max(b),
        Bin::Ge => yes(a >= b),
        Bin::Gt => yes(a > b),
        Bin::Ne => yes(a != b),
        Bin::Or => yes(a != 0.0 || b != 0.0),
    }
}

/// What a step of the list does with its operands a, b, c.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
enum Act {
    Bin(Bin),
    Neg,
    Sqrt,
    Abs,
    /// a where c holds, else b.
    Choose,
    /// c + Σ a_k·b_k over this many of the list's terms.
    Sum(u8),
    /// The same with a sign for each term.
    SignedSum(u8),
    /// The same with every a_k one of the numbers that all points share.
    Multiples(u8),
}

/// The most terms of one step; a longer sum goes on in the next one.
const TERMS: usize = 8;

/// a·b in a sum, or −a·b.
#[derive(Clone, Copy, Debug)]
struct Term {
    a: At,
    b: At,
    negative: bool,
}

/// Where an operand of the list stands: in the fields (space 1) or in the working numbers (space 0).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct At {
    space: u32,
    /// Space 0: the first of its [`LANES`] numbers. Space 1: the distance from the point.
    offset: i32,
}

#[derive(Clone, Copy, Debug)]
struct Step {
    a: At,
    b: At,
    c: At,
    to: u32,
    /// The first of a sum's terms.
    terms: u32,
}

/// The shape of the fields' array that a list reads, for its offsets: the distance between neighbours along x, y (along z it is 1) and
/// between two fields.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Strides {
    pub x: isize,
    pub y: isize,
    pub field: isize,
}

/// The operations of some equations, ready to be carried out.
pub struct OpList {
    nodes: Vec<Node>,
    outputs: Vec<u32>,
}

/// [`OpList`] with every operand's place, for arrays of one shape.
pub struct Placed {
    /// Computed once from the parameters.
    uniform: Vec<(Node, u32)>,
    /// (input, place) for the caller's numbers.
    inputs: Vec<(u16, u32)>,
    steps: Vec<Step>,
    /// How many steps of a kind follow each other: (kind, first, number).
    runs: Vec<(Act, u32, u32)>,
    terms: Vec<Term>,
    outputs: Vec<At>,
    /// Groups of working numbers.
    groups: usize,
    /// The smallest and the largest distance from the point at which a field is read.
    reach: (i32, i32),
    avx2: bool,
}

impl OpList {
    /// What `equations` does, written down.
    pub fn record(equations: impl FnOnce() -> Vec<Rec>) -> OpList {
        RECORD.take();
        let outputs = equations().iter().map(|r| r.0).collect();
        let nodes = RECORD.take().nodes;
        OpList { nodes, outputs }
    }

    /// The operations at each point (the written-down ones that an output needs, without those on parameters alone).
    #[cfg(test)]
    pub fn operations(&self) -> usize {
        let (needed, uniform) = (self.needed(), self.uniform());
        (0..self.nodes.len()).filter(|&i| needed[i] > 0 && !uniform[i] && self.nodes[i].operands().next().is_some()).count()
    }

    /// How often each node is used by what an output needs (an output counts as a use).
    fn needed(&self) -> Vec<u32> {
        let mut uses = vec![0; self.nodes.len()];
        for &o in &self.outputs {
            uses[o as usize] += 1;
        }
        for i in (0..self.nodes.len()).rev() {
            if uses[i] > 0 {
                self.nodes[i].operands().for_each(|o| uses[o as usize] += 1);
            }
        }
        uses
    }

    /// Whether each node is the same at every point.
    fn uniform(&self) -> Vec<bool> {
        let mut u: Vec<bool> = Vec::with_capacity(self.nodes.len());
        for n in &self.nodes {
            u.push(!matches!(n, Node::Field(..) | Node::Input(_)) && n.operands().all(|o| u[o as usize]));
        }
        u
    }

    /// The list for arrays of this shape.
    pub fn place(&self, s: Strides) -> Placed {
        let mut plan = Plan::new(self);
        self.outputs.iter().for_each(|&o| plan.add(o));
        let planned = plan.together();
        let Plan { nodes, uniform, .. } = plan;
        let mut at = vec![At::default(); nodes.len()];
        let mut groups = 0u32;
        let mut new_group = || {
            groups += 1;
            (groups - 1) * LANES as u32
        };
        // what the steps read: the parameters' numbers and the caller's get a group for good
        let mut read = vec![false; nodes.len()];
        planned.iter().flat_map(Planned::operands).chain(self.outputs.iter().copied()).for_each(|o| read[o as usize] = true);
        for i in (0..nodes.len()).rev() {
            if read[i] && uniform[i] {
                nodes[i].operands().for_each(|o| read[o as usize] = true);
            }
        }
        let (mut fixed, mut inputs) = (Vec::new(), Vec::new());
        for (i, &n) in nodes.iter().enumerate().filter(|&(i, _)| read[i]) {
            match n {
                Node::Field(f, [x, y, z]) => at[i] = At { space: 1, offset: i32::try_from(f as isize * s.field + x as isize * s.x + y as isize * s.y + z as isize).expect("a row of fewer than 2³¹ numbers") },
                Node::Input(k) => {
                    let g = new_group();
                    inputs.push((k, g));
                    at[i] = At { space: 0, offset: g as i32 };
                }
                _ if uniform[i] => {
                    let g = new_group();
                    let to = |o: u32| at[o as usize].offset as u32;
                    // the operands as places of working numbers
                    let placed = match n {
                        Node::Bin(op, a, b) => Node::Bin(op, to(a), to(b)),
                        Node::Neg(a) => Node::Neg(to(a)),
                        Node::Sqrt(a) => Node::Sqrt(to(a)),
                        Node::Abs(a) => Node::Abs(to(a)),
                        Node::Choose(m, a, b) => Node::Choose(to(m), to(a), to(b)),
                        n => n,
                    };
                    fixed.push((placed, g));
                    at[i] = At { space: 0, offset: g as i32 };
                }
                _ => {}
            }
        }
        // the other working numbers: a group is free again after its last use
        let mut last = vec![0; nodes.len()];
        for (k, p) in planned.iter().enumerate() {
            p.operands().for_each(|o| last[o as usize] = k);
        }
        self.outputs.iter().for_each(|&o| last[o as usize] = usize::MAX);
        let mut free: Vec<u32> = Vec::new();
        let (mut steps, mut acts, mut terms) = (Vec::new(), Vec::new(), Vec::new());
        for (k, p) in planned.iter().enumerate() {
            let [a, b, c] = p.operands.map(|o| o.map_or(At::default(), |o| at[o as usize]));
            let mut ended: Vec<u32> = p.operands().filter(|&o| last[o as usize] == k && !uniform[o as usize] && !matches!(nodes[o as usize], Node::Field(..) | Node::Input(_))).collect();
            ended.sort_unstable();
            ended.dedup();
            free.extend(ended.iter().map(|&o| at[o as usize].offset as u32));
            let to = free.pop().unwrap_or_else(&mut new_group);
            at[p.result as usize] = At { space: 0, offset: to as i32 };
            if p.terms.is_empty() {
                acts.push(p.act);
                steps.push(Step { a, b, c, to, terms: 0 });
                continue;
            }
            // (the terms may read what stood in `to`: a sum of several steps gathers elsewhere, and writes there last)
            let pieces = p.terms.len().div_ceil(TERMS);
            let gather = if pieces > 1 { new_group() } else { to };
            let mut c = c;
            for (n, piece) in p.terms.chunks(TERMS).enumerate() {
                let count = piece.len() as u8;
                let act = match p.act {
                    Act::SignedSum(_) => Act::SignedSum(count),
                    Act::Multiples(_) => Act::Multiples(count),
                    _ => Act::Sum(count),
                };
                let to = if n + 1 == pieces { to } else { gather };
                acts.push(act);
                steps.push(Step { a, b, c, to, terms: terms.len() as u32 });
                terms.extend(piece.iter().map(|&(a, b, negative)| Term { a: at[a as usize], b: at[b as usize], negative }));
                c = At { space: 0, offset: gather as i32 };
            }
            if pieces > 1 {
                free.push(gather);
            }
        }
        let mut first = 0;
        let runs = acts
            .chunk_by(|a, b| a == b)
            .map(|same| {
                first += same.len() as u32;
                (same[0], first - same.len() as u32, same.len() as u32)
            })
            .collect();
        let distances = || at.iter().filter(|a| a.space == 1).map(|a| a.offset);
        let reach = (distances().min().unwrap_or(0), distances().max().unwrap_or(0));
        #[cfg(target_arch = "x86_64")]
        let avx2 = std::arch::is_x86_feature_detected!("avx2");
        #[cfg(not(target_arch = "x86_64"))]
        let avx2 = false;
        Placed { uniform: fixed, inputs, steps, runs, terms, outputs: self.outputs.iter().map(|&o| at[o as usize]).collect(), groups: groups as usize, reach, avx2 }
    }

}

/// A step before its operands have places.
struct Planned {
    result: u32,
    act: Act,
    operands: [Option<u32>; 3],
    /// (a, b, whether −a·b)
    terms: Vec<(u32, u32, bool)>,
}

impl Planned {
    fn operands(&self) -> impl Iterator<Item = u32> {
        self.operands.iter().flatten().copied().chain(self.terms.iter().flat_map(|t| [t.0, t.1]))
    }
}

/// The steps in the order in which each output is finished as early as possible: fewer numbers wait than in the order of the text,
/// where all derivatives come first.
struct Plan {
    nodes: Vec<Node>,
    uses: Vec<u32>,
    uniform: Vec<bool>,
    done: Vec<bool>,
    /// The constants 1 and −0, and each parameter's number with the other sign, for the sums.
    constants: HashMap<Node, u32>,
    steps: Vec<Planned>,
}

impl Plan {
    fn new(l: &OpList) -> Self {
        Self { nodes: l.nodes.clone(), uses: l.needed(), uniform: l.uniform(), done: vec![false; l.nodes.len()], constants: HashMap::new(), steps: Vec::new() }
    }

    /// A number that is the same at every point.
    fn constant(&mut self, n: Node) -> u32 {
        *self.constants.entry(n).or_insert_with(|| {
            self.nodes.push(n);
            self.uniform.push(true);
            self.uses.push(1);
            self.done.push(true);
            self.nodes.len() as u32 - 1
        })
    }

    /// The factors of a product that goes into a sum's step: one that nothing else uses, or a multiple, which is sooner done again than
    /// kept.
    fn product(&self, i: u32) -> Option<(u32, u32)> {
        match self.nodes[i as usize] {
            Node::Bin(Bin::Mul, a, b) if !self.uniform[i as usize] && (self.uses[i as usize] == 1 || self.uniform[a as usize] || self.uniform[b as usize]) => Some((a, b)),
            _ => None,
        }
    }

    /// Whether `i` is a sum that can be the beginning of a longer one.
    fn begins(&self, i: u32) -> bool {
        self.uses[i as usize] == 1 && !self.uniform[i as usize] && matches!(self.nodes[i as usize], Node::Bin(Bin::Add | Bin::Sub, ..))
    }

    /// The terms of sum `i`, from the last to the first, and what they are added to.
    fn sum(&self, mut i: u32) -> (Vec<(u32, bool)>, Option<u32>) {
        let mut terms = Vec::new();
        loop {
            let (mut first, mut second, negative) = match self.nodes[i as usize] {
                Node::Bin(Bin::Add, a, b) => (a, b, false),
                Node::Bin(Bin::Sub, a, b) => (a, b, true),
                _ => unreachable!("only sums are asked for"),
            };
            if !negative && !self.begins(first) && (self.begins(second) || self.product(second).is_none()) {
                (first, second) = (second, first);
            }
            terms.push((second, negative));
            if self.begins(first) {
                i = first;
                continue;
            }
            if self.product(first).is_some() {
                terms.push((first, false));
                return (terms, None);
            }
            if let (Node::Neg(x), false) = (self.nodes[first as usize], self.uniform[first as usize]) {
                terms.push((x, true));
                return (terms, None);
            }
            return (terms, Some(first));
        }
    }

    /// The steps in an order in which many of the same kind follow each other, so that the processor guesses the next one right.
    fn together(&mut self) -> Vec<Planned> {
        let mut steps: Vec<Option<Planned>> = std::mem::take(&mut self.steps).into_iter().map(Some).collect();
        let act: Vec<Act> = steps.iter().flatten().map(|p| p.act).collect();
        let by: HashMap<u32, usize> = steps.iter().flatten().enumerate().map(|(k, p)| (p.result, k)).collect();
        let mut waits_for = vec![0; steps.len()];
        let mut then = vec![Vec::new(); steps.len()];
        for (k, p) in steps.iter().flatten().enumerate() {
            for before in p.operands().filter_map(|o| by.get(&o)) {
                waits_for[k] += 1;
                then[*before].push(k);
            }
        }
        let mut ready: BTreeMap<Act, BTreeSet<usize>> = BTreeMap::new();
        for k in (0..steps.len()).filter(|&k| waits_for[k] == 0) {
            ready.entry(act[k]).or_default().insert(k);
        }
        let mut order = Vec::with_capacity(steps.len());
        // the kind with the most steps that can be done, as long as it has any
        while let Some(kind) = ready.iter().max_by_key(|r| r.1.len()).map(|r| *r.0) {
            while let Some(k) = ready.get_mut(&kind).and_then(BTreeSet::pop_first) {
                order.extend(steps[k].take());
                for &t in &then[k] {
                    waits_for[t] -= 1;
                    if waits_for[t] == 0 {
                        ready.entry(act[t]).or_default().insert(t);
                    }
                }
            }
            ready.remove(&kind);
        }
        order
    }

    /// The steps that `i` still needs, and its own.
    fn add(&mut self, i: u32) {
        if self.done[i as usize] || self.uniform[i as usize] {
            return;
        }
        self.done[i as usize] = true;
        let mut p = Planned { result: i, act: Act::Neg, operands: [None; 3], terms: Vec::new() };
        match self.nodes[i as usize] {
            Node::Bin(op @ (Bin::Add | Bin::Sub), a, b) => {
                let (terms, start) = self.sum(i);
                if terms.len() == 1 && self.product(terms[0].0).is_none() {
                    (p.act, p.operands) = (Act::Bin(op), [Some(a), Some(b), None]);
                } else {
                    p.operands[2] = Some(start.unwrap_or_else(|| self.constant(Node::Const((-0.0f64).to_bits()))));
                    for &(t, negative) in terms.iter().rev() {
                        let (a, b) = self.product(t).unwrap_or((u32::MAX, t));
                        // a multiple takes the sign into its factor
                        let (a, b) = if a != u32::MAX && self.uniform[b as usize] { (b, a) } else { (a, b) };
                        p.terms.push(if a == u32::MAX {
                            (self.constant(Node::Const(if negative { -1.0f64 } else { 1.0 }.to_bits())), b, false)
                        } else if negative && self.uniform[a as usize] {
                            (self.constant(Node::Neg(a)), b, false)
                        } else {
                            (a, b, negative)
                        });
                    }
                    let count = p.terms.len().min(u8::MAX as usize) as u8;
                    p.act = if p.terms.iter().any(|t| t.2) {
                        Act::SignedSum(count)
                    } else if p.terms.iter().all(|t| self.uniform[t.0 as usize]) {
                        Act::Multiples(count)
                    } else {
                        Act::Sum(count)
                    };
                }
            }
            Node::Bin(op, a, b) => (p.act, p.operands) = (Act::Bin(op), [Some(a), Some(b), None]),
            Node::Neg(a) => p.operands[0] = Some(a),
            Node::Sqrt(a) => (p.act, p.operands[0]) = (Act::Sqrt, Some(a)),
            Node::Abs(a) => (p.act, p.operands[0]) = (Act::Abs, Some(a)),
            Node::Choose(m, a, b) => (p.act, p.operands) = (Act::Choose, [Some(a), Some(b), Some(m)]),
            Node::Const(_) | Node::Param(_) | Node::Field(..) | Node::Input(_) => return,
        }
        let operands: Vec<u32> = p.operands().collect();
        operands.into_iter().for_each(|o| self.add(o));
        self.steps.push(p);
    }
}

/// Numbers in a line of the processor's cache.
const LINE: usize = 8;

/// The working numbers of one thread, from `first` on, where a line of the cache begins.
pub struct Work {
    numbers: Vec<f64>,
    first: usize,
}

impl Placed {
    /// The working numbers of one thread, with what depends on the parameters computed.
    pub fn prepare(&self, params: &[f64]) -> Work {
        let mut numbers = vec![0.0; self.groups * LANES + LINE];
        let first = numbers.as_ptr().align_offset(LINE * size_of::<f64>()).min(LINE);
        let w = &mut numbers[first..];
        for &(n, to) in &self.uniform {
            let v = |o: u32| w[o as usize];
            let x = match n {
                Node::Const(b) => f64::from_bits(b),
                Node::Param(i) => params[i as usize],
                Node::Bin(op, a, b) => bin(op, v(a), v(b)),
                Node::Neg(a) => -v(a),
                Node::Sqrt(a) => v(a).sqrt(),
                Node::Abs(a) => v(a).abs(),
                Node::Choose(m, a, b) => if v(m) != 0.0 { v(a) } else { v(b) },
                Node::Field(..) | Node::Input(_) => unreachable!("not the same at every point"),
            };
            w[to as usize..to as usize + LANES].fill(x);
        }
        Work { numbers, first }
    }

    /// The equations at `points` neighbours along z from `point` on (at most [`LANES`]; a few more are read, and forgotten) in `fields`, with `work`
    /// from [`Self::prepare`]. `input(k, i)` is the caller's number k at the i-th of them. The outputs are then read with
    /// [`Self::output`].
    pub fn run(&self, fields: &mut [f64], point: usize, points: usize, work: &mut Work, input: impl Fn(usize, usize) -> f64) {
        let work = &mut work.numbers[work.first..];
        for &(k, to) in &self.inputs {
            for (i, v) in work[to as usize..to as usize + points].iter_mut().enumerate() {
                *v = input(k as usize, i);
            }
        }
        let points = points.next_multiple_of(PART);
        // every number that `carry_out` touches is inside the two arrays: the places of the working numbers are below `groups`, those of the
        // fields within `reach`
        assert!(points <= LANES && work.len() >= self.groups * LANES);
        assert!(point as isize + self.reach.0 as isize >= 0 && point as isize + self.reach.1 as isize + points as isize <= fields.len() as isize);
        // SAFETY: just asserted; and the processor has AVX2 (asked in `place`).
        unsafe {
            let spaces = [work.as_mut_ptr(), fields.as_mut_ptr().add(point)];
            #[cfg(target_arch = "x86_64")]
            if self.avx2 {
                return carry_out_avx2(self, spaces, points);
            }
            carry_out(self, spaces, points);
        }
    }

    /// Output `f` at the points of the last [`Self::run`], and what stands behind them.
    pub fn output<'a>(&self, f: usize, fields: &'a [f64], point: usize, work: &'a Work) -> &'a [f64] {
        let o = self.outputs[f];
        if o.space == 0 { &work.numbers[work.first + o.offset as usize..][..LANES] } else { &fields[(point as isize + o.offset as isize) as usize..][..LANES] }
    }
}

/// [`carry_out`] compiled for four numbers per instruction.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn carry_out_avx2(l: &Placed, spaces: [*mut f64; 2], points: usize) {
    // SAFETY: the caller's.
    unsafe { carry_out(l, spaces, points) }
}

/// [`PART`] numbers.
type Part = [f64; PART];

/// The first number at a place. Safety: as [`carry_out`], also for the next two.
#[inline(always)]
unsafe fn place(spaces: [*mut f64; 2], o: At) -> *const f64 {
    unsafe { spaces[o.space as usize & 1].offset(o.offset as isize) }
}

#[inline(always)]
unsafe fn read(group: *const f64, part: usize) -> Part {
    unsafe { group.add(part).cast::<Part>().read_unaligned() }
}

#[inline(always)]
unsafe fn write(spaces: [*mut f64; 2], to: u32, part: usize, v: Part) {
    unsafe { spaces[0].add(to as usize + part).cast::<Part>().write_unaligned(v) }
}

const PRODUCTS: u8 = 0;
const SIGNED: u8 = 1;
const MULTIPLES: u8 = 2;

/// Steps with c + Σ a_k·b_k over `N` terms. Safety: as [`carry_out`].
#[inline(always)]
unsafe fn sums<const N: usize, const KIND: u8>(l: &Placed, steps: &[Step], spaces: [*mut f64; 2], points: usize) {
    for s in steps {
        let terms: &[Term; N] = l.terms[s.terms as usize..][..N].try_into().unwrap();
        // SAFETY: the caller's; what a part needs is read before it is written
        unsafe {
            let c = place(spaces, s.c);
            // (loops, because `array::map` is not always compiled into its place)
            let (mut a, mut b, mut sign, mut factor) = ([c; N], [c; N], [0u64; N], [0.0; N]);
            for k in 0..N {
                (a[k], b[k], sign[k]) = (place(spaces, terms[k].a), place(spaces, terms[k].b), (terms[k].negative as u64) << 63);
                factor[k] = *a[k];
            }
            for part in (0..points).step_by(PART) {
                let mut v = read(c, part);
                for k in 0..N {
                    let b = read(b[k], part);
                    let a = if KIND == MULTIPLES { [factor[k]; PART] } else { read(a[k], part) };
                    for i in 0..PART {
                        let x = a[i] * b[i];
                        v[i] += if KIND == SIGNED { f64::from_bits(x.to_bits() ^ sign[k]) } else { x };
                    }
                }
                write(spaces, s.to, part, v);
            }
        }
    }
}

/// The steps of `l` at `points` points.
///
/// # Safety
/// `spaces` are the working numbers and the fields at the point; with every place of `l` and `points` numbers from there on they stay
/// inside their arrays, and `points` is a multiple of [`PART`]. (Checked once for the whole list: a check at each of its some 9,000 places
/// costs more than the arithmetic.)
#[inline(always)]
unsafe fn carry_out(l: &Placed, spaces: [*mut f64; 2], points: usize) {
    // SAFETY: the caller's
    let get = |o: At| unsafe { place(spaces, o) };
    let part_of = |group: *const f64, part: usize| unsafe { read(group, part) };
    let put = |to: u32, part: usize, v: Part| unsafe { write(spaces, to, part, v) };
    for &(act, first, count) in &l.runs {
        let steps = &l.steps[first as usize..][..count as usize];
        macro_rules! each {
            (|$a:ident $(, $b:ident $(, $c:ident)?)?| $e:expr) => {
                for s in steps {
                    let $a = get(s.a);
                    $(let $b = get(s.b); $(let $c = get(s.c);)?)?
                    for part in (0..points).step_by(PART) {
                        let $a = part_of($a, part);
                        $(let $b = part_of($b, part); $(let $c = part_of($c, part);)?)?
                        let mut v = [0.0; PART];
                        for i in 0..PART {
                            let $a = $a[i];
                            $(let $b = $b[i]; $(let $c = $c[i];)?)?
                            v[i] = $e;
                        }
                        put(s.to, part, v);
                    }
                }
            };
        }
        macro_rules! sum {
            ($n:expr, $kind:expr) => {
                match $n {
                    1 => sums::<1, { $kind }>(l, steps, spaces, points),
                    2 => sums::<2, { $kind }>(l, steps, spaces, points),
                    3 => sums::<3, { $kind }>(l, steps, spaces, points),
                    4 => sums::<4, { $kind }>(l, steps, spaces, points),
                    5 => sums::<5, { $kind }>(l, steps, spaces, points),
                    6 => sums::<6, { $kind }>(l, steps, spaces, points),
                    7 => sums::<7, { $kind }>(l, steps, spaces, points),
                    _ => sums::<TERMS, { $kind }>(l, steps, spaces, points),
                }
            };
        }
        match act {
            // SAFETY: the caller's
            Act::Sum(n) => unsafe { sum!(n, PRODUCTS) },
            Act::SignedSum(n) => unsafe { sum!(n, SIGNED) },
            Act::Multiples(n) => unsafe { sum!(n, MULTIPLES) },
            Act::Bin(Bin::Add) => each!(|a, b| a + b),
            Act::Bin(Bin::Sub) => each!(|a, b| a - b),
            Act::Bin(Bin::Mul) => each!(|a, b| a * b),
            Act::Bin(Bin::Div) => each!(|a, b| a / b),
            Act::Bin(op) => each!(|a, b| bin(op, a, b)),
            Act::Neg => each!(|a| -a),
            Act::Sqrt => each!(|a| a.sqrt()),
            Act::Abs => each!(|a| a.abs()),
            Act::Choose => each!(|a, b, m| if m != 0.0 { a } else { b }),
        }
    }
}

#[cfg(test)]
impl Placed {
    /// Take the build's own instructions from here on.
    pub fn without_avx2(&mut self) {
        self.avx2 = false;
    }
}

#[cfg(test)]
impl OpList {
    /// The record as C: `p` are the parameters, `x` the caller's numbers and `u3(1,0,0)` is field 3 at the next point along x.
    pub fn c_text(&self) -> String {
        let used = self.needed();
        let operations: Vec<usize> = (0..self.nodes.len()).filter(|&i| used[i] > 0 && self.nodes[i].operands().next().is_some()).collect();
        let name = |i: u32| match self.nodes[i as usize] {
            Node::Const(b) => hex(f64::from_bits(b)),
            Node::Param(k) => format!("p[{k}]"),
            Node::Input(k) => format!("x[{k}]"),
            Node::Field(f, [x, y, z]) => format!("u{f}({x},{y},{z})"),
            _ => format!("t{}", operations.partition_point(|&o| o < i as usize)),
        };
        let mut c = String::new();
        for (k, &i) in operations.iter().enumerate() {
            let e = match self.nodes[i] {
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
                        Bin::Or | Bin::Max => "||",
                    };
                    format!("{} {sign} {}", name(a), name(b))
                }
                Node::Neg(a) => format!("-{}", name(a)),
                Node::Sqrt(a) => format!("sqrt({})", name(a)),
                Node::Abs(a) => format!("fabs({})", name(a)),
                Node::Choose(m, a, b) => format!("{} ? {} : {}", name(m), name(a), name(b)),
                _ => unreachable!("has no operands"),
            };
            c += &format!("const double t{k} = {e};\n");
        }
        c
    }
}

/// A number as C writes it exactly, in base 16.
#[cfg(test)]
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
