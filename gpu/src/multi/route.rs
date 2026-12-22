//! Copies of points between blocks, wherever they live: halos, parent patches, restriction, moving boxes. A [`Route`]
//! is the list of points turned into slots of each card's mail; a [`Post`] is that route on the cards.
//!
//! Every source block packs once and every target block unpacks once, whatever the number of neighbours. Points that
//! stay on their card are packed straight into its incoming mail; the others travel in one message per pair of cards.

use super::{err, Card, LeftOut};
use crate::device::{CudaEvent, CudaFunction, CudaSlice, PushKernelArg};
use crate::{blocks, Gpu};

/// One point: from storage index `at` of a source block to storage index `to_at` of a target block.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Copy {
    pub from: usize,
    pub at: usize,
    pub to: usize,
    pub to_at: usize,
}

/// Points of a block's buffer (storage indices) and their slots in its card's mail.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Slots {
    pub at: Vec<i32>,
    pub slot: Vec<i32>,
}

/// `points` slots of card `from`'s mail, from `from_slot`, to card `to`'s, from `to_slot`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Message {
    pub from: usize,
    pub to: usize,
    pub from_slot: usize,
    pub to_slot: usize,
    pub points: usize,
}

/// Where every point waits in the mail. A card's mail holds what it sends, then what it receives.
#[derive(Clone, Debug)]
pub struct Route {
    /// Per source block, per target block.
    pub pack: Vec<Slots>,
    pub unpack: Vec<Slots>,
    /// Between two cards only.
    pub messages: Vec<Message>,
    /// Slots of each card's mail.
    pub slots: Vec<usize>,
}

impl Route {
    /// The route of `copies` between source and target blocks on these cards.
    pub fn new(copies: &[Copy], source_card: &[usize], target_card: &[usize], cards: usize) -> Self {
        let pair = |c: &Copy| (source_card[c.from], target_card[c.to]);
        let mut points = vec![vec![0usize; cards]; cards]; // [from][to]
        for c in copies {
            let (a, b) = pair(c);
            points[a][b] += 1;
        }
        let sent = |a: usize| (0..cards).filter(|&b| b != a).map(|b| points[a][b]).sum::<usize>();
        // the first slot of each pair, in the sender's and in the receiver's mail
        let (mut out, mut in_) = (vec![vec![0; cards]; cards], vec![vec![0; cards]; cards]);
        let (mut slots, mut messages) = (vec![0; cards], Vec::new());
        for a in 0..cards {
            let mut next = 0;
            for b in (0..cards).filter(|&b| b != a) {
                out[a][b] = next;
                next += points[a][b];
            }
        }
        for b in 0..cards {
            let mut next = sent(b);
            for a in 0..cards {
                in_[a][b] = next;
                next += points[a][b];
                if a != b && points[a][b] > 0 {
                    messages.push(Message { from: a, to: b, from_slot: out[a][b], to_slot: in_[a][b], points: points[a][b] });
                }
            }
            slots[b] = next;
        }
        let mut route = Self { pack: vec![Slots::default(); source_card.len()], unpack: vec![Slots::default(); target_card.len()], messages, slots };
        for c in copies {
            let (a, b) = pair(c);
            let at = |s: &mut Slots, at: usize, slot: usize| {
                s.at.push(at as i32);
                s.slot.push(slot as i32);
            };
            at(&mut route.pack[c.from], c.at, if a == b { in_[a][b] } else { out[a][b] });
            at(&mut route.unpack[c.to], c.to_at, in_[a][b]);
            out[a][b] += 1;
            in_[a][b] += 1;
        }
        route
    }
}

/// [`Slots`] on a card.
struct List {
    at: CudaSlice<i32>,
    slot: CudaSlice<i32>,
    points: usize,
}

impl List {
    fn new(card: &Card, s: &Slots, what: &str) -> Result<Option<Self>, String> {
        if s.at.is_empty() {
            return Ok(None);
        }
        Ok(Some(Self { at: card.indices(&s.at, what)?, slot: card.indices(&s.slot, what)?, points: s.at.len() }))
    }

    /// Launch `f` (`block_pack` or `block_unpack`): these points of `from` into `to`; the block's buffer holds `len` values.
    fn launch(&self, gpu: &Gpu, f: &CudaFunction, to: &mut CudaSlice<f64>, from: &CudaSlice<f64>, len: usize, nf: usize) -> Result<(), String> {
        let (npts, m, nfi) = ((len / nf) as i64, self.points as i32, nf as i32);
        let mut k = gpu.stream.launch_builder(f);
        k.arg(to).arg(from).arg(&self.at).arg(&self.slot).arg(&npts).arg(&m).arg(&nfi);
        unsafe { k.launch(blocks(self.points * nf)) }.map(|_| ()).map_err(err)
    }
}

/// A route on the cards. Buffers are field-major with `nf` fields. Nothing waits on the processor: events order the
/// cards' streams.
pub(super) struct Post {
    nf: usize,
    pack: Vec<Option<List>>,
    unpack: Vec<Option<List>>,
    source_card: Vec<usize>,
    target_card: Vec<usize>,
    messages: Vec<Message>,
    mail: Vec<CudaSlice<f64>>,
    /// Per card, the other cards' copies out of its mail: done before it is packed again.
    collected: Vec<Vec<CudaEvent>>,
}

impl Post {
    /// `what`: whose memory it is, for errors.
    pub fn new(cards: &[Card], copies: &[Copy], source_card: &[usize], target_card: &[usize], nf: usize, what: &str) -> Result<Self, String> {
        let r = Route::new(copies, source_card, target_card, cards.len());
        let lists = |s: &[Slots], card: &[usize]| s.iter().zip(card).map(|(s, &c)| List::new(&cards[c], s, what)).collect::<Result<Vec<_>, _>>();
        let mail = |(c, &slots): (&Card, &usize)| c.zeros((slots * nf).max(1), what);
        Ok(Self {
            nf,
            pack: lists(&r.pack, source_card)?,
            unpack: lists(&r.unpack, target_card)?,
            source_card: source_card.to_vec(),
            target_card: target_card.to_vec(),
            messages: r.messages,
            mail: cards.iter().zip(&r.slots).map(mail).collect::<Result<_, _>>()?,
            collected: cards.iter().map(|_| Vec::new()).collect(),
        })
    }

    /// Pack the points of every source block's buffer and send the messages.
    pub fn send<'a>(&mut self, cards: &[Card], sources: impl Iterator<Item = &'a CudaSlice<f64>>, left_out: LeftOut) -> Result<(), String> {
        for (card, collected) in cards.iter().zip(&mut self.collected) {
            for copied in collected.drain(..).filter(|_| left_out != LeftOut::CopyEvent) {
                card.gpu.stream.wait(&copied).map_err(err)?;
            }
        }
        for ((list, &c), from) in self.pack.iter().zip(&self.source_card).zip(sources) {
            if let Some(list) = list {
                list.launch(&cards[c].gpu, &cards[c].pack, &mut self.mail[c], from, from.len(), self.nf)?;
            }
        }
        let packed = cards.iter().map(|c| c.gpu.stream.record_event(None).map_err(err)).collect::<Result<Vec<_>, _>>()?;
        for m in self.messages.iter().skip((left_out == LeftOut::Message) as usize) {
            let to = &cards[m.to].gpu.stream;
            if left_out != LeftOut::PackEvent {
                to.wait(&packed[m.from]).map_err(err)?;
            }
            let slots = |first: usize| first * self.nf..(first + m.points) * self.nf;
            let [from_mail, to_mail] = self.mail.get_disjoint_mut([m.from, m.to]).expect("two different cards");
            to.memcpy_dtod(&from_mail.slice(slots(m.from_slot)), &mut to_mail.slice_mut(slots(m.to_slot))).map_err(err)?;
            self.collected[m.from].push(to.record_event(None).map_err(err)?);
        }
        Ok(())
    }

    /// Unpack every target block's points into its buffer (None: a block that receives nothing).
    pub fn deliver<'a>(&self, cards: &[Card], targets: impl Iterator<Item = Option<&'a mut CudaSlice<f64>>>) -> Result<(), String> {
        for ((list, &c), to) in self.unpack.iter().zip(&self.target_card).zip(targets) {
            if let (Some(list), Some(to)) = (list, to) {
                let len = to.len();
                list.launch(&cards[c].gpu, &cards[c].unpack, to, &self.mail[c], len, self.nf)?;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every point arrives where it should, through mail in which no slot is used twice.
    #[test]
    fn every_point_arrives() {
        // 40 points from 5 blocks to 4, on 3 cards
        let copies: Vec<Copy> = (0..40).map(|k| Copy { from: k * 7 % 5, at: k, to: k * 3 % 4, to_at: 100 + k }).collect();
        let (source, target) = ([0, 1, 2, 0, 1], [2, 0, 0, 1]);
        let r = Route::new(&copies, &source, &target, 3);
        assert!(r.messages.iter().all(|m| m.from != m.to));
        let mut mail: Vec<Vec<Option<i32>>> = r.slots.iter().map(|&n| vec![None; n]).collect();
        for (s, &c) in r.pack.iter().zip(&source) {
            for (&at, &slot) in s.at.iter().zip(&s.slot) {
                assert!(mail[c][slot as usize].replace(at).is_none(), "a slot used twice");
            }
        }
        for m in &r.messages {
            for j in 0..m.points {
                let v = mail[m.from][m.from_slot + j];
                assert!(std::mem::replace(&mut mail[m.to][m.to_slot + j], v).is_none(), "a slot used twice");
            }
        }
        let arrived: usize = r.unpack.iter().zip(&target).map(|(s, &c)| s.at.iter().zip(&s.slot).filter(|x| mail[c][*x.1 as usize] == Some(x.0 - 100)).count()).sum();
        assert_eq!(arrived, copies.len());
    }
}
