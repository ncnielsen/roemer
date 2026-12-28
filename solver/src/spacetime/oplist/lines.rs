//! Operations that stand for themselves: what an [`OpList`] of inputs and constants does, done again over any number type, and as text.

use super::{Bin, Node, OpList};
use crate::spacetime::real::Real;

/// The needed operations of a list, each with operands that stand before it.
pub struct Lines {
    nodes: Vec<Node>,
    outputs: Vec<u32>,
}

/// A number, or the answer to a comparison.
#[derive(Clone, Copy)]
enum Value<T: Real> {
    Number(T),
    Answer(T::Mask),
}

impl<T: Real> Value<T> {
    fn number(self) -> T {
        match self {
            Self::Number(x) => x,
            Self::Answer(_) => unreachable!("a comparison is not a number"),
        }
    }
    fn answer(self) -> T::Mask {
        match self {
            Self::Answer(m) => m,
            Self::Number(x) => x.ne(T::c(0.0)),
        }
    }
}

const NAMES: [(Bin, char); 9] =
    [(Bin::Add, 'a'), (Bin::Sub, 's'), (Bin::Mul, 'm'), (Bin::Div, 'd'), (Bin::Max, 'x'), (Bin::Ge, 'g'), (Bin::Gt, 't'), (Bin::Ne, 'n'), (Bin::Or, 'o')];

impl OpList {
    /// Its operations that an output needs. Panics if it reads fields or parameters, or takes `ln_of_positive`, which only the harmonic system may.
    pub fn lines(&self) -> Lines {
        let needed = self.needed();
        let mut place = vec![0u32; self.nodes.len()];
        let mut nodes = Vec::new();
        for (i, n) in self.nodes.iter().enumerate().filter(|(i, _)| needed[*i] > 0) {
            assert!(!matches!(n, Node::Field(..) | Node::Param(_) | Node::LnOfPositive(_)), "a list for `Lines` has inputs and constants only, and no `ln_of_positive`");
            place[i] = nodes.len() as u32;
            nodes.push(n.moved(|o| place[o as usize]));
        }
        Lines { nodes, outputs: self.outputs.iter().map(|&o| place[o as usize]).collect() }
    }
}

impl Node {
    fn moved(self, to: impl Fn(u32) -> u32) -> Node {
        match self {
            Node::Const(_) | Node::Param(_) | Node::Field(..) | Node::Input(_) => self,
            Node::Bin(op, a, b) => Node::Bin(op, to(a), to(b)),
            Node::Neg(a) => Node::Neg(to(a)),
            Node::Sqrt(a) => Node::Sqrt(to(a)),
            Node::Abs(a) => Node::Abs(to(a)),
            Node::Exp(a) => Node::Exp(to(a)),
            Node::Ln(a) => Node::Ln(to(a)),
            Node::LnOfPositive(a) => Node::LnOfPositive(to(a)),
            Node::Choose(m, a, b) => Node::Choose(to(m), to(a), to(b)),
        }
    }
}

impl Lines {
    /// Number of results.
    pub fn outputs(&self) -> usize {
        self.outputs.len()
    }

    /// The results for these inputs, each asked for once.
    pub fn run<T: Real>(&self, input: impl Fn(usize) -> T) -> Vec<T> {
        use Value::{Answer, Number};
        let mut v: Vec<Value<T>> = Vec::with_capacity(self.nodes.len());
        for n in &self.nodes {
            let x = |o: u32| v[o as usize].number();
            let next = match *n {
                Node::Const(b) => Number(T::c(f64::from_bits(b))),
                Node::Input(i) => Number(input(i as usize)),
                Node::Bin(Bin::Add, a, b) => Number(x(a) + x(b)),
                Node::Bin(Bin::Sub, a, b) => Number(x(a) - x(b)),
                Node::Bin(Bin::Mul, a, b) => Number(x(a) * x(b)),
                Node::Bin(Bin::Div, a, b) => Number(x(a) / x(b)),
                Node::Bin(Bin::Max, a, b) => Number(x(a).max(x(b))),
                Node::Bin(Bin::Ge, a, b) => Answer(x(a).ge(x(b))),
                Node::Bin(Bin::Gt, a, b) => Answer(x(a).gt(x(b))),
                Node::Bin(Bin::Ne, a, b) => Answer(x(a).ne(x(b))),
                Node::Bin(Bin::Or, a, b) => Answer(T::or(v[a as usize].answer(), v[b as usize].answer())),
                Node::Neg(a) => Number(-x(a)),
                Node::Sqrt(a) => Number(x(a).sqrt()),
                Node::Abs(a) => Number(x(a).abs()),
                Node::Exp(a) => Number(x(a).exp()),
                Node::Ln(a) => Number(x(a).ln()),
                Node::Choose(m, a, b) => Number(T::choose(v[m as usize].answer(), x(a), x(b))),
                Node::Param(_) | Node::Field(..) | Node::LnOfPositive(_) => unreachable!("not in `Lines`"),
            };
            v.push(next);
        }
        self.outputs.iter().map(|&o| v[o as usize].number()).collect()
    }

    /// In one line of letters, digits and `:,;`.
    pub fn line(&self) -> String {
        let nodes: Vec<String> = self
            .nodes
            .iter()
            .map(|n| match *n {
                Node::Const(b) => format!("c{b:x}"),
                Node::Input(i) => format!("i{i:x}"),
                Node::Bin(op, a, b) => format!("{}{a:x}:{b:x}", NAMES.iter().find(|(o, _)| *o == op).unwrap().1),
                Node::Neg(a) => format!("u{a:x}"),
                Node::Sqrt(a) => format!("r{a:x}"),
                Node::Abs(a) => format!("b{a:x}"),
                Node::Exp(a) => format!("e{a:x}"),
                Node::Ln(a) => format!("l{a:x}"),
                Node::Choose(m, a, b) => format!("w{m:x}:{a:x}:{b:x}"),
                Node::Param(_) | Node::Field(..) | Node::LnOfPositive(_) => unreachable!("not in `Lines`"),
            })
            .collect();
        let outputs: Vec<String> = self.outputs.iter().map(|o| format!("{o:x}")).collect();
        format!("{};{}", nodes.join(","), outputs.join(","))
    }

    /// From [`Self::line`]; `None` if it is not one.
    pub fn from_line(line: &str) -> Option<Lines> {
        let (list, outputs) = line.split_once(';')?;
        let mut nodes: Vec<Node> = Vec::new();
        for word in list.split(',') {
            let kind = word.chars().next().filter(char::is_ascii)?;
            let numbers = word[1..].split(':').map(|w| u64::from_str_radix(w, 16).ok()).collect::<Option<Vec<_>>>()?;
            let before = |o: u64| (o < nodes.len() as u64).then_some(o as u32);
            let node = match (kind, &numbers[..]) {
                ('c', &[b]) => Node::Const(b),
                ('i', &[i]) => Node::Input(i.try_into().ok()?),
                ('u', &[a]) => Node::Neg(before(a)?),
                ('r', &[a]) => Node::Sqrt(before(a)?),
                ('b', &[a]) => Node::Abs(before(a)?),
                ('e', &[a]) => Node::Exp(before(a)?),
                ('l', &[a]) => Node::Ln(before(a)?),
                ('w', &[m, a, b]) => Node::Choose(before(m)?, before(a)?, before(b)?),
                (k, &[a, b]) => Node::Bin(NAMES.iter().find(|(_, name)| *name == k)?.0, before(a)?, before(b)?),
                _ => return None,
            };
            nodes.push(node);
        }
        let outputs = outputs.split(',').map(|w| u32::from_str_radix(w, 16).ok().filter(|&o| (o as usize) < nodes.len())).collect::<Option<Vec<_>>>()?;
        Some(Lines { nodes, outputs })
    }
}
