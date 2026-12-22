//! Copies of points between blocks, wherever they live: halos, parent patches, restriction, new layers. A [`Route`]
//! is the list of points turned into slots of each card's mail; a [`Post`] is that route on the cards.
//!
//! Every source block packs once and every target block unpacks once, whatever the number of neighbours. Points that
//! stay on their card are packed straight into its incoming mail; the others travel in one message per pair of cards, on a
//! stream of their own, and are unpacked by themselves: what needs only the near points need not wait for the far ones.

use super::{err, Card, LeftOut};
use crate::device::{CudaEvent, CudaFunction, CudaSlice, CudaView, CudaViewMut, PushKernelArg};
use crate::{blocks, Gpu};
use std::sync::Arc;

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
    /// Per source block.
    pub pack: Vec<Slots>,
    /// Per target block: from its own card, and from the others.
    pub near: Vec<Slots>,
    pub far: Vec<Slots>,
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
        let mut route = Self { pack: vec![Slots::default(); source_card.len()], near: vec![Slots::default(); target_card.len()], far: vec![Slots::default(); target_card.len()], messages, slots };
        for c in copies {
            let (a, b) = pair(c);
            let at = |s: &mut Slots, at: usize, slot: usize| {
                s.at.push(at as i32);
                s.slot.push(slot as i32);
            };
            at(&mut route.pack[c.from], c.at, if a == b { in_[a][b] } else { out[a][b] });
            at(&mut (if a == b { &mut route.near } else { &mut route.far })[c.to], c.to_at, in_[a][b]);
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
    fn launch(&self, gpu: &Gpu, f: &CudaFunction, to: &mut CudaViewMut<f64>, from: &CudaView<f64>, len: usize, nf: usize) -> Result<(), String> {
        let (npts, m, nfi) = ((len / nf) as i64, self.points as i32, nf as i32);
        let mut k = gpu.stream.launch_builder(f);
        k.arg(to).arg(from).arg(&self.at).arg(&self.slot).arg(&npts).arg(&m).arg(&nfi);
        unsafe { k.launch(blocks(self.points * nf)) }.map(|_| ()).map_err(err)
    }
}

/// The mail of every card, in points of `nf` fields. Every exchange uses it at once and empties it, so it exists once, as large
/// as the largest exchange. Nothing waits on the processor: events order the cards' streams.
pub(super) struct Mail {
    nf: usize,
    pub buffers: Vec<CudaSlice<f64>>,
    /// Per card, the other cards' copies out of its mail: done before it is packed again.
    collected: Vec<Vec<Arc<CudaEvent>>>,
    /// Per card, the copies into its mail: done before it is unpacked.
    arriving: Vec<Vec<Arc<CudaEvent>>>,
}

impl Mail {
    /// Without room yet ([`Mail::fit`]).
    pub fn new(cards: &[Card], nf: usize) -> Result<Self, String> {
        let buffers = cards.iter().map(|c| c.zeros(1, "the exchange between blocks")).collect::<Result<_, _>>()?;
        let none = || cards.iter().map(|_| Vec::new()).collect();
        Ok(Self { nf, buffers, collected: none(), arriving: none() })
    }

    /// Make room for `slots` points on each card. The cards must have finished with the mail (`BlockedTree::synchronize`).
    pub fn fit(&mut self, cards: &[Card], slots: &[usize]) -> Result<(), String> {
        for ((card, mail), &s) in cards.iter().zip(&mut self.buffers).zip(slots) {
            if mail.len() < s * self.nf {
                // the old one goes first
                *mail = card.zeros(1, "the exchange between blocks")?;
                *mail = card.zeros(s * self.nf, "the exchange between blocks")?;
            }
        }
        Ok(())
    }

    /// Before the mail is filled: the last one has arrived everywhere.
    pub fn open(&mut self, cards: &[Card], left_out: LeftOut) -> Result<(), String> {
        (0..cards.len()).try_for_each(|c| self.arrive(cards, c, left_out))?;
        for (card, collected) in cards.iter().zip(&mut self.collected) {
            for copied in collected.drain(..).filter(|_| left_out != LeftOut::CopyEvent) {
                card.gpu.stream.wait(&copied).map_err(err)?;
            }
        }
        Ok(())
    }

    /// Before card c's mail from other cards is unpacked: it has arrived.
    pub fn arrive(&mut self, cards: &[Card], c: usize, left_out: LeftOut) -> Result<(), String> {
        self.arriving[c].drain(..).filter(|_| left_out != LeftOut::Arrival).try_for_each(|copied| cards[c].gpu.stream.wait(&copied).map_err(err))
    }

    /// Send what has been packed, beside whatever the cards are given next.
    pub fn send(&mut self, cards: &[Card], messages: &[Message], left_out: LeftOut) -> Result<(), String> {
        if messages.is_empty() {
            return Ok(());
        }
        let packed = cards.iter().map(|c| c.gpu.stream.record_event(None).map_err(err)).collect::<Result<Vec<_>, _>>()?;
        for m in messages.iter().skip((left_out == LeftOut::Message) as usize) {
            let to = &cards[m.to].copies;
            if left_out != LeftOut::PackEvent {
                to.wait(&packed[m.from]).map_err(err)?;
            }
            // and the receiver has finished with what its mail held before
            if left_out != LeftOut::MailInUse {
                to.wait(&packed[m.to]).map_err(err)?;
            }
            let slots = |first: usize| first * self.nf..(first + m.points) * self.nf;
            let [from_mail, to_mail] = self.buffers.get_disjoint_mut([m.from, m.to]).expect("two different cards");
            to.memcpy_dtod(&from_mail.slice(slots(m.from_slot)), &mut to_mail.slice_mut(slots(m.to_slot))).map_err(err)?;
            let copied = Arc::new(to.record_event(None).map_err(err)?);
            self.collected[m.from].push(copied.clone());
            self.arriving[m.to].push(copied);
        }
        Ok(())
    }
}

/// A route on the cards. Buffers are field-major with `nf` fields.
pub(super) struct Post {
    nf: usize,
    pack: Vec<Option<List>>,
    near: Vec<Option<List>>,
    far: Vec<Option<List>>,
    source_card: Vec<usize>,
    target_card: Vec<usize>,
    messages: Vec<Message>,
    /// Slots it needs in each card's mail.
    pub slots: Vec<usize>,
}

impl Post {
    /// `what`: whose memory it is, for errors.
    pub fn new(cards: &[Card], copies: &[Copy], source_card: &[usize], target_card: &[usize], nf: usize, what: &str) -> Result<Self, String> {
        let r = Route::new(copies, source_card, target_card, cards.len());
        let lists = |s: &[Slots], card: &[usize]| s.iter().zip(card).map(|(s, &c)| List::new(&cards[c], s, what)).collect::<Result<Vec<_>, _>>();
        Ok(Self {
            nf,
            pack: lists(&r.pack, source_card)?,
            near: lists(&r.near, target_card)?,
            far: lists(&r.far, target_card)?,
            source_card: source_card.to_vec(),
            target_card: target_card.to_vec(),
            messages: r.messages,
            slots: r.slots,
        })
    }

    /// Pack the points of every source block's buffer and send the messages.
    pub fn send<'a>(&self, cards: &[Card], mail: &mut Mail, sources: impl Iterator<Item = CudaView<'a, f64>>, left_out: LeftOut) -> Result<(), String> {
        mail.open(cards, left_out)?;
        for ((list, &c), from) in self.pack.iter().zip(&self.source_card).zip(sources) {
            if let Some(list) = list {
                list.launch(&cards[c].gpu, &cards[c].pack, &mut mail.buffers[c].as_view_mut(), &from, from.len(), self.nf)?;
            }
        }
        mail.send(cards, &self.messages, left_out)
    }

    /// Unpack block b's points into its buffer (for a block that receives something).
    pub fn deliver(&self, cards: &[Card], mail: &mut Mail, b: usize, to: &mut CudaViewMut<f64>, left_out: LeftOut) -> Result<(), String> {
        self.deliver_near(cards, mail, b, to)?;
        self.deliver_far(cards, mail, b, to, left_out)
    }

    /// Those from its own card only.
    pub fn deliver_near(&self, cards: &[Card], mail: &Mail, b: usize, to: &mut CudaViewMut<f64>) -> Result<(), String> {
        self.unpack(&self.near[b], cards, mail, b, to)
    }

    /// Those from other cards, once they are there.
    pub fn deliver_far(&self, cards: &[Card], mail: &mut Mail, b: usize, to: &mut CudaViewMut<f64>, left_out: LeftOut) -> Result<(), String> {
        if self.far[b].is_some() {
            mail.arrive(cards, self.target_card[b], left_out)?;
        }
        self.unpack(&self.far[b], cards, mail, b, to)
    }

    fn unpack(&self, list: &Option<List>, cards: &[Card], mail: &Mail, b: usize, to: &mut CudaViewMut<f64>) -> Result<(), String> {
        let (Some(list), c, len) = (list, self.target_card[b], to.len()) else { return Ok(()) };
        list.launch(&cards[c].gpu, &cards[c].unpack, to, &mail.buffers[c].as_view(), len, self.nf)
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
        let arrived: usize = r.near.iter().chain(&r.far).zip(target.iter().chain(&target)).map(|(s, &c)| s.at.iter().zip(&s.slot).filter(|x| mail[c][*x.1 as usize] == Some(x.0 - 100)).count()).sum();
        assert_eq!(arrived, copies.len());
    }
}
