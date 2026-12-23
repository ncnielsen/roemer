//! One run on two computers (`plan_multi_gpu.md`, 4k). The first has the run file, the tree and the disk; it cuts the boxes, and
//! before each call of the stepper sends the second an [`Order`]. Both then walk through the same levels and stages, each
//! issuing its own cards' work, so either knows which message must come next. The second ([`assist`]) keeps no fields, only the
//! plan, its cards' blocks and the link's buffers.

use super::cuts::Cuts;
use super::layout::{BoxAt, LevelPlan, Options};
use super::link::{Kind, Link, Patience};
use super::stage::Equations;
use super::tree::{BlockedTree, Shape, Stencil, Values};
use crate::{default_z4c_source, Gpu};
use numerical_relativity::mesh::refinement_tree::BoxMove;
use std::net::TcpStream;
use std::ops::Range;

/// What the second computer does next, beside the first.
#[derive(Clone, Debug)]
pub(super) enum Order {
    /// Replace everything by these boxes; the values follow.
    Build(Shape),
    Step { dt: f64, equations: Equations },
    Move { shifts: Vec<BoxMove>, origins: Vec<Vec<[f64; 3]>> },
    /// Send these fields of a box.
    Give { level: usize, bx: usize, old: bool, fields: Range<usize> },
    /// Send the shift at these stencils.
    Shift(Vec<Stencil>),
    End,
}

/// Numbers and words as bytes, little-endian.
#[derive(Default)]
struct Writer(Vec<u8>);

impl Writer {
    fn int(&mut self, v: usize) -> &mut Self {
        self.0.extend((v as u64).to_le_bytes());
        self
    }

    fn real(&mut self, v: f64) -> &mut Self {
        self.int(v.to_bits() as usize)
    }

    fn text(&mut self, v: &str) -> &mut Self {
        self.int(v.len()).0.extend(v.as_bytes());
        self
    }

    fn list<T>(&mut self, all: &[T], each: impl Fn(&mut Self, &T)) -> &mut Self {
        self.int(all.len());
        all.iter().for_each(|v| each(self, v));
        self
    }
}

struct Reader<'a>(&'a [u8]);

impl Reader<'_> {
    fn bytes(&mut self, n: usize) -> Result<&[u8], String> {
        let (now, rest) = self.0.split_at_checked(n).ok_or("an order that ends too early")?;
        self.0 = rest;
        Ok(now)
    }

    fn int(&mut self) -> Result<usize, String> {
        Ok(u64::from_le_bytes(self.bytes(8)?.try_into().expect("8 bytes")) as usize)
    }

    fn real(&mut self) -> Result<f64, String> {
        self.int().map(|v| f64::from_bits(v as u64))
    }

    fn text(&mut self) -> Result<String, String> {
        let n = self.int()?;
        Ok(String::from_utf8_lossy(self.bytes(n)?).into_owned())
    }

    fn list<T>(&mut self, each: impl Fn(&mut Self) -> Result<T, String>) -> Result<Vec<T>, String> {
        (0..self.int()?).map(|_| each(self)).collect()
    }

    fn three<T: Copy + Default>(&mut self, each: impl Fn(&mut Self) -> Result<T, String>) -> Result<[T; 3], String> {
        let mut v = [T::default(); 3];
        for v in &mut v {
            *v = each(self)?;
        }
        Ok(v)
    }
}

fn write_plan(w: &mut Writer, p: &LevelPlan) {
    w.list(&p.boxes, |w, b| {
        w.int(b.n).real(b.h).int(b.parent);
        b.origin.iter().for_each(|v| _ = w.real(*v));
    });
    w.list(p.cuts(), |w, c| c.starts().iter().for_each(|axis| _ = w.list(axis, |w, v| _ = w.int(*v))));
    w.list(&p.cards(), |w, c| _ = w.int(*c)).int(p.in_pieces as usize);
}

fn read_plan(r: &mut Reader) -> Result<LevelPlan, String> {
    let boxes = r.list(|r| Ok(BoxAt { n: r.int()?, h: r.real()?, parent: r.int()?, origin: r.three(|r| r.real())? }))?;
    let cuts = r.list(|r| Ok(Cuts::at([r.list(|r| r.int())?, r.list(|r| r.int())?, r.list(|r| r.int())?])))?;
    let cards = r.list(|r| r.int())?;
    if cuts.len() != boxes.len() || cards.len() != cuts.iter().map(Cuts::count).sum::<usize>() {
        return Err("a plan whose blocks do not fit its boxes".into());
    }
    let mut plan = LevelPlan::on_cards(boxes, cuts, |_| cards);
    plan.in_pieces = r.int()? != 0;
    Ok(plan)
}

impl Order {
    pub fn encode(&self) -> Vec<u8> {
        let mut w = Writer::default();
        match self {
            Order::Build(s) => {
                w.int(0).real(s.t).list(&s.plans, write_plan);
                w.list(&s.has_older, |w, l| _ = w.list(l, |w, v| _ = w.int(*v as usize)));
            }
            Order::Step { dt, equations: e } => {
                w.int(1).real(*dt).real(e.eps_ko);
                e.flags.iter().for_each(|v| _ = w.int(*v as usize));
                e.numbers.iter().for_each(|v| _ = w.real(*v));
            }
            Order::Move { shifts, origins } => {
                w.int(2).list(shifts, |w, s| {
                    w.int(s.level).int(s.index);
                    s.cells.iter().for_each(|v| _ = w.int(*v as usize));
                });
                w.list(origins, |w, l| _ = w.list(l, |w, x| x.iter().for_each(|v| _ = w.real(*v))));
            }
            Order::Give { level, bx, old, fields } => _ = w.int(3).int(*level).int(*bx).int(*old as usize).int(fields.start).int(fields.end),
            Order::Shift(all) => {
                w.int(4).list(all, |w, (l, i, lo)| {
                    w.int(*l).int(*i);
                    lo.iter().for_each(|v| _ = w.int(*v));
                });
            }
            Order::End => _ = w.int(5),
        }
        w.0
    }

    fn decode(bytes: &[u8]) -> Result<Self, String> {
        let r = &mut Reader(bytes);
        let order = match r.int()? {
            0 => Order::Build(Shape { t: r.real()?, plans: r.list(read_plan)?, has_older: r.list(|r| r.list(|r| Ok(r.int()? != 0)))? }),
            1 => {
                let (dt, eps_ko, flags) = (r.real()?, r.real()?, r.three(|r| Ok(r.int()? as i32))?);
                Order::Step { dt, equations: Equations { flags, numbers: [r.real()?, r.real()?, r.real()?, r.real()?], eps_ko } }
            }
            2 => Order::Move { shifts: r.list(|r| Ok(BoxMove { level: r.int()?, index: r.int()?, cells: r.three(|r| Ok(r.int()? as i64))? }))?, origins: r.list(|r| r.list(|r| r.three(|r| r.real())))? },
            3 => Order::Give { level: r.int()?, bx: r.int()?, old: r.int()? != 0, fields: r.int()?..r.int()? },
            4 => Order::Shift(r.list(|r| Ok((r.int()?, r.int()?, r.three(|r| r.int())?)))?),
            5 => Order::End,
            k => return Err(format!("an order of the unknown kind {k}")),
        };
        if r.0.is_empty() { Ok(order) } else { Err("an order with something after its end".into()) }
    }
}

/// A card of the other computer; `seconds`: of a timed stage, if the run's cards have different names.
pub(super) struct Theirs {
    pub number: usize,
    pub name: String,
    pub seconds: f64,
}

/// The kernels a run on two computers can use; the second takes the ones with the first's hash.
fn sources() -> [String; 1] {
    [default_z4c_source()]
}

/// FNV-1a: of the kernels' text, to see that both computers have the same.
fn hash(text: &str) -> usize {
    text.bytes().chain(super::BLOCK_SRC.bytes()).chain(crate::refine::REFINE_SRC.bytes()).fold(0xcbf2_9ce4_8422_2325u64, |h, b| (h ^ b as u64).wrapping_mul(0x100_0000_01b3)) as usize
}

/// The first computer's opening: what the run needs; the answer: the other's cards, ready.
pub(super) fn invite(link: &Link, names: &[(usize, String)], nf: usize, newrad: bool, z4c: &str) -> Result<Vec<Theirs>, String> {
    if !sources().iter().any(|s| s == z4c) {
        let e = "a run on two computers evolves vacuum or Maxwell fields; this run's matter needs one computer";
        link.say_failed(e);
        return Err(e.into());
    }
    let mut w = Writer::default();
    w.text(env!("CARGO_PKG_VERSION")).int(hash(z4c)).int(nf).int(newrad as usize);
    w.list(names, |w, n| _ = w.int(n.0).text(&n.1));
    link.say(Kind::Command, w.0)?;
    let answer = link.hear(Kind::Answer, false)?;
    let theirs = Reader(&answer).list(|r| Ok(Theirs { number: r.int()?, name: r.text()?, seconds: r.real()? }))?;
    // the second numbers the cards as here
    Ok(theirs)
}

/// The second computer's part of a run that the first, at the other end of `socket`, starts; returns when the run is over.
pub fn assist(socket: TcpStream, cards: Vec<Gpu>, patience: Patience) -> Result<(), String> {
    let ctx = cards.first().ok_or("no card given")?.ctx.clone();
    let link = Link::new(socket, ctx, patience)?;
    let mut tree = match join(link, cards) {
        Ok(t) => t,
        Err((link, e)) => {
            link.say_failed(&e);
            return Err(e);
        }
    };
    let done = obey(&mut tree);
    if let (Err(e), Some(link)) = (&done, &tree.mail.link) {
        link.say_failed(e);
    }
    // (only the first gives orders)
    let _ = tree.synchronize();
    tree.mail.link = None;
    done
}

fn join(link: Link, cards: Vec<Gpu>) -> Result<BlockedTree, (Link, String)> {
    let prepare = |link: &Link| {
        let invitation = link.hear(Kind::Command, false)?;
        let r = &mut Reader(&invitation);
        let (version, own) = (r.text()?, env!("CARGO_PKG_VERSION"));
        if version != own {
            return Err(format!("the computer with the run has Roemer {version}, the other one {own}: install the same on both"));
        }
        let (kernels, nf, newrad) = (r.int()?, r.int()?, r.int()? != 0);
        let mut names = r.list(|r| Ok((r.int()?, r.text()?)))?;
        let z4c = sources().into_iter().find(|s| hash(s) == kernels).ok_or("the two programs have the same version but different kernels: install the same Roemer on both")?;
        let first = names.len();
        let cards = BlockedTree::ready(cards, &z4c, first)?;
        names.extend(cards.iter().map(|c| (c.number, c.name.clone())));
        let equal = names.iter().all(|n| n.1 == names[0].1);
        let times = cards.iter().map(|c| if equal { Ok(1.0) } else { super::stage::timed(c, nf) }).collect::<Result<Vec<_>, _>>()?;
        Ok((cards, names, nf, newrad, times))
    };
    let (cards, names, nf, newrad, times) = match prepare(&link) {
        Ok(v) => v,
        Err(e) => return Err((link, e)),
    };
    let mut w = Writer::default();
    let own: Vec<_> = names[cards.numbers().start..].iter().zip(times).collect();
    w.list(&own, |w, ((number, name), seconds)| _ = w.int(*number).text(name).real(*seconds));
    if let Err(e) = link.say(Kind::Answer, w.0) {
        return Err((link, e));
    }
    // the first alone cuts and shares, so its options and the speeds are of no use here
    let speeds = vec![1.0; names.len()];
    let mut tree = match BlockedTree::empty(cards, names, nf, newrad, Options::default(), speeds, None) {
        Ok(t) => t,
        Err(e) => return Err((link, e)),
    };
    tree.mail.link = Some(link);
    Ok(tree)
}

/// Do what the first computer orders, until the end.
fn obey(tree: &mut BlockedTree) -> Result<(), String> {
    loop {
        let order = tree.mail.link.as_ref().expect("a link").hear(Kind::Command, true)?;
        match Order::decode(&order)? {
            Order::Build(shape) => tree.build(&shape, Values::Link)?,
            Order::Step { dt, equations } => tree.whole_step(dt, equations)?,
            Order::Move { shifts, origins } => tree.move_boxes(&shifts, &origins)?,
            Order::Give { level, bx, old, fields } => tree.give_box(level, bx, old, fields)?,
            Order::Shift(stencils) => tree.give_shift(&stencils)?,
            Order::End => return Ok(()),
        }
    }
}

#[cfg(test)]
pub(super) mod tests;
