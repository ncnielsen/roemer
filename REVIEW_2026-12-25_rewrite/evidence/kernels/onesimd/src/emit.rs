//! The recorded operations as C, their counts, and how many numbers are alive at once.
use super::real::*;
use std::fmt::Write;

pub struct Traced { pub nodes: Vec<Node>, pub out: Vec<u32>, pub asked: usize }

fn args(n: &Node) -> Vec<u32> {
    match *n {
        Node::Const(_) | Node::Arg(_) | Node::Load(..) => vec![],
        Node::Neg(a) | Node::Sqrt(a) | Node::Abs(a) | Node::Ln(a) => vec![a],
        Node::Sel(m, a, b) => vec![m, a, b],
        Node::Add(a, b) | Node::Sub(a, b) | Node::Mul(a, b) | Node::Div(a, b) | Node::Max(a, b) | Node::Ge(a, b) | Node::Gt(a, b) | Node::Ne(a, b) | Node::Or(a, b) => vec![a, b],
    }
}
fn leaf(n: &Node) -> bool { matches!(n, Node::Const(_) | Node::Arg(_)) }

/// Record `f` with (`share`) or without giving the same operation on the same numbers the same name.
pub fn trace(share: bool, f: impl FnOnce() -> Vec<Rec>) -> Traced {
    TAPE.with(|t| *t.borrow_mut() = Tape { share, ..Tape::default() });
    let out = f().into_iter().map(|r| r.0).collect();
    TAPE.with(|t| { let t = std::mem::take(&mut *t.borrow_mut()); Traced { nodes: t.nodes, out, asked: t.asked } })
}

impl Traced {
    /// The nodes that a result needs, in the order recorded.
    pub fn used(&self) -> Vec<u32> {
        let mut need = vec![false; self.nodes.len()];
        for &o in &self.out { need[o as usize] = true; }
        for i in (0..self.nodes.len()).rev() { if need[i] { for a in args(&self.nodes[i]) { need[a as usize] = true; } } }
        (0..self.nodes.len() as u32).filter(|&i| need[i as usize]).collect()
    }
    /// The nodes in the order in which the results ask for them (each result's operands first, the bigger one first).
    pub fn depth_first(&self) -> Vec<u32> {
        let mut need = vec![0u32; self.nodes.len()];
        for i in 0..self.nodes.len() {
            let mut v: Vec<u32> = args(&self.nodes[i]).iter().map(|&a| need[a as usize]).collect();
            v.sort_by(|a, b| b.cmp(a));
            need[i] = if leaf(&self.nodes[i]) { 0 } else { v.iter().enumerate().map(|(k, x)| x + k as u32).max().unwrap_or(1).max(1) };
        }
        let mut done = vec![false; self.nodes.len()];
        let mut order = Vec::new();
        for &o in &self.out {
            let mut stack = vec![(o, false)];
            while let Some((i, ready)) = stack.pop() {
                if done[i as usize] { continue; }
                if ready { done[i as usize] = true; order.push(i); continue; }
                stack.push((i, true));
                let mut a = args(&self.nodes[i as usize]);
                a.sort_by_key(|&a| need[a as usize]); // the one that needs most comes off the stack first
                stack.extend(a.into_iter().map(|a| (a, false)));
            }
        }
        order
    }
    pub fn counts(&self, order: &[u32]) -> [(&'static str, usize); 8] {
        let n = |f: &dyn Fn(&Node) -> bool| order.iter().filter(|&&i| f(&self.nodes[i as usize])).count();
        [("loads", n(&|x| matches!(x, Node::Load(..)))), ("add/sub", n(&|x| matches!(x, Node::Add(..) | Node::Sub(..)))), ("mul", n(&|x| matches!(x, Node::Mul(..)))),
         ("div", n(&|x| matches!(x, Node::Div(..)))), ("neg/abs", n(&|x| matches!(x, Node::Neg(_) | Node::Abs(_)))), ("sqrt", n(&|x| matches!(x, Node::Sqrt(_) | Node::Ln(_)))),
         ("compare/select/max", n(&|x| matches!(x, Node::Sel(..) | Node::Max(..) | Node::Ge(..) | Node::Gt(..) | Node::Ne(..) | Node::Or(..)))), ("constants+arguments", n(&leaf))]
    }
    /// The largest number of values alive at once in `order` (constants and arguments not counted).
    pub fn alive(&self, order: &[u32]) -> usize {
        let mut last = vec![0usize; self.nodes.len()];
        for (t, &i) in order.iter().enumerate() { for a in args(&self.nodes[i as usize]) { last[a as usize] = t; } }
        let (mut now, mut most) = (0isize, 0isize);
        let mut ends = vec![0isize; order.len() + 1];
        for (t, &i) in order.iter().enumerate() {
            now -= ends[t]; // operands read for the last time here give their place to the result
            let k = i as usize;
            let _ = k;
            if !leaf(&self.nodes[k]) && last[k] > t { now += 1; ends[last[k]] += 1; }
            most = most.max(now);
        }
        most as usize
    }
    /// The statements: `load(f, off)` gives the text of a read.
    pub fn c(&self, order: &[u32], load: impl Fn(u32, [i8; 3]) -> String, store: impl Fn(usize) -> String) -> String {
        let name = |i: u32| match self.nodes[i as usize] {
            Node::Const(b) => { let x = f64::from_bits(b); if x < 0.0 || b >> 63 == 1 { format!("({x:?})") } else { format!("{x:?}") } }
            Node::Arg(s) => s.to_string(),
            _ => format!("t{i}"),
        };
        let mut s = String::new();
        // numbers made of constants and arguments alone are the same at every point
        let mut same = vec![false; self.nodes.len()];
        for &i in order {
            let n = &self.nodes[i as usize];
            same[i as usize] = !matches!(n, Node::Load(..)) && args(n).iter().all(|&a| leaf(&self.nodes[a as usize]) || same[a as usize]);
            let e = match *n {
                Node::Const(_) | Node::Arg(_) => continue,
                Node::Load(f, o) => load(f, o),
                Node::Add(a, b) => format!("{} + {}", name(a), name(b)),
                Node::Sub(a, b) => format!("{} - {}", name(a), name(b)),
                Node::Mul(a, b) => format!("{} * {}", name(a), name(b)),
                Node::Div(a, b) => format!("{} / {}", name(a), name(b)),
                Node::Neg(a) => format!("-{}", name(a)),
                Node::Sqrt(a) => format!("sqrt({})", name(a)),
                Node::Abs(a) => format!("fabs({})", name(a)),
                Node::Ln(a) => format!("gh_ln({})", name(a)),
                Node::Max(a, b) => format!("fmax({}, {})", name(a), name(b)),
                Node::Ge(a, b) => format!("{} >= {}", name(a), name(b)),
                Node::Gt(a, b) => format!("{} > {}", name(a), name(b)),
                Node::Ne(a, b) => format!("{} != {}", name(a), name(b)),
                Node::Or(a, b) => format!("{} || {}", name(a), name(b)),
                Node::Sel(m, a, b) => format!("{} ? {} : {}", name(m), name(a), name(b)),
            };
            let ty = if matches!(n, Node::Ge(..) | Node::Gt(..) | Node::Ne(..) | Node::Or(..)) { "Mask" } else if same[i as usize] { "double" } else { "Num" };
            writeln!(s, "    const {ty} t{i} = {e};").unwrap();
        }
        for (f, &o) in self.out.iter().enumerate() { writeln!(s, "    {} = {};", store(f), name(o)).unwrap(); }
        s
    }
}
