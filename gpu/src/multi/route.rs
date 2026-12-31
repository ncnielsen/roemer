//! Copies of points between blocks, wherever they live: halos, parent patches, restriction, new layers. A [`Route`]
//! is the list of points turned into slots of each card's mail; a [`Post`] is that route on the cards.
//!
//! Every source block packs once and every target block unpacks once, whatever the number of neighbours. Points that
//! stay on their card are packed straight into its incoming mail; the others travel in one message per pair of cards, on a
//! stream of their own, and are unpacked by themselves: what needs only the near points need not wait for the far ones.

use super::here::Here;
use super::link::{Link, Tag};
use super::{bytes, err, Card, Copying, LeftOut};
use crate::device::{CudaEvent, CudaFunction, CudaSlice, CudaView, CudaViewMut, PushKernelArg};
use crate::{blocks, Gpu};
use std::collections::VecDeque;
use std::ops::Range;
use std::sync::Arc;
use std::time::Instant;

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

/// How a buffer orders the values of its points: a field after another (the spacetime), or the fields of a point together (the
/// fluid).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Major {
    Field,
    Point,
}

impl Major {
    /// From a field to the next and from a point to the next, in a buffer of `len` values with `nf` fields.
    pub fn strides(self, len: usize, nf: usize) -> [i64; 2] {
        match self {
            Major::Field => [(len / nf) as i64, 1],
            Major::Point => [1, nf as i64],
        }
    }
}

/// [`Slots`] on a card.
pub(super) struct List {
    at: CudaSlice<i32>,
    slot: CudaSlice<i32>,
    points: usize,
}

impl List {
    pub fn new(card: &Card, s: &Slots, what: &str) -> Result<Option<Self>, String> {
        if s.at.is_empty() {
            return Ok(None);
        }
        Ok(Some(Self { at: card.indices(&s.at, what)?, slot: card.indices(&s.slot, what)?, points: s.at.len() }))
    }

    fn held(&self) -> u64 {
        bytes(&self.at) + bytes(&self.slot)
    }

    /// Launch `f` (`block_pack` or `block_unpack`): these points of `from` into `to`; `strides`: of the block's buffer
    /// ([`Major::strides`]).
    pub fn launch(&self, gpu: &Gpu, f: &CudaFunction, to: &mut CudaViewMut<f64>, from: &CudaView<f64>, strides: [i64; 2], nf: usize) -> Result<(), String> {
        let (m, nfi) = (self.points as i32, nf as i32);
        let mut k = gpu.stream.launch_builder(f);
        k.arg(to).arg(from).arg(&self.at).arg(&self.slot).arg(&strides[0]).arg(&strides[1]).arg(&m).arg(&nfi);
        unsafe { k.launch(blocks(self.points * nf)) }.map(|_| ()).map_err(err)
    }
}

/// The mail of exchanges that may be under way at the same time.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Room {
    /// Halos, boxes that move, and every exchange in which no point goes to another card: it is over at once.
    Halos,
    /// The parents' states before and after their step.
    Before,
    After,
    Restricted,
}

pub(super) const ROOMS: [Room; 4] = [Room::Halos, Room::Before, Room::After, Room::Restricted];

/// What a test sees of the order in which things are given to the cards.
#[cfg(test)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Did {
    /// The inner points of a block.
    Inner { level: usize, stage: usize },
    /// A wait for copies from another card.
    Waited(Tag),
    /// The next thing to do reads restricted points: a wait that nothing can hide.
    ReadsRestricted,
}

/// A message from the other computer that has not been fetched yet: to card `to`'s slots, once `free` (the card has finished with
/// what its mail held before).
struct Due {
    room: Room,
    message: Message,
    tag: Tag,
    free: Arc<CudaEvent>,
}

/// One room of the cards' mail. Every exchange that uses it empties it before the next, so it is as large as the largest.
pub(super) struct Mailbox {
    pub buffers: Here<CudaSlice<f64>>,
    /// Per card, the copies out of its mail to other cards: done before it is packed again.
    collected: Here<Vec<Arc<CudaEvent>>>,
    /// Per card, the copies into its mail, and what they bring: done before it is unpacked.
    arriving: Here<Vec<(Tag, Arc<CudaEvent>)>>,
}

/// The mail of this computer's cards, in points of `nf` fields. Between cards of one computer nothing waits on the processor: events order the cards'
/// streams. What crosses the cable is sent in the order of the messages, and fetched when a card is about to need it.
pub(super) struct Mail {
    nf: usize,
    rooms: [Mailbox; 4],
    /// From the other computer, in the order in which they come.
    due: VecDeque<Due>,
    pub link: Option<Link>,
    /// While they are timed, the copies between the cards so far ([`Mail::timed`]).
    copying: Option<Copying>,
    /// Points sent to other cards so far, by what they were (`link::What`).
    #[cfg(test)]
    pub crossed: [usize; 10],
    /// The messages over the cable, slice by slice.
    #[cfg(test)]
    pub slices: usize,
    #[cfg(test)]
    pub did: Vec<Did>,
}

impl Mail {
    /// Without room yet ([`Mail::fit`]).
    pub fn new(cards: &Here<Card>, nf: usize, link: Option<Link>) -> Result<Self, String> {
        let room = || Ok::<_, String>(Mailbox { buffers: cards.try_map(|c| cards[c].zeros(1, "the exchange between blocks"))?, collected: cards.map(|_| Vec::new()), arriving: cards.map(|_| Vec::new()) });
        Ok(Self {
            nf,
            rooms: [room()?, room()?, room()?, room()?],
            due: VecDeque::new(),
            link,
            copying: None,
            #[cfg(test)]
            crossed: [0; 10],
            #[cfg(test)]
            slices: 0,
            #[cfg(test)]
            did: Vec::new(),
        })
    }

    /// The bytes of the mail on card c.
    pub fn held(&self, c: usize) -> u64 {
        self.rooms.iter().map(|r| bytes(&r.buffers[c])).sum()
    }

    /// Time every exchange from now on by itself (true), or no more; what was timed until now.
    pub fn timed(&mut self, on: bool) -> Copying {
        std::mem::replace(&mut self.copying, on.then(Copying::default)).unwrap_or_default()
    }

    pub fn buffers(&self, room: Room) -> &Here<CudaSlice<f64>> {
        &self.rooms[room as usize].buffers
    }

    pub fn buffers_mut(&mut self, room: Room) -> &mut Here<CudaSlice<f64>> {
        &mut self.rooms[room as usize].buffers
    }

    /// Make room for `slots` points on each card. The cards must have finished with the mail (`BlockedTree::synchronize`).
    pub fn fit(&mut self, cards: &Here<Card>, room: Room, slots: &[usize]) -> Result<(), String> {
        for c in cards.numbers() {
            let (card, mail, len) = (&cards[c], &mut self.rooms[room as usize].buffers[c], slots[c] * self.nf);
            if mail.len() < len {
                // the old one goes first
                *mail = card.zeros(1, "the exchange between blocks")?;
                *mail = card.zeros(len, "the exchange between blocks")?;
            }
        }
        Ok(())
    }

    /// Whether some card's mail for halos has less room than these `slots` of `nf` fields.
    pub fn too_small(&self, slots: &[usize], nf: usize) -> bool {
        let buffers = self.buffers(Room::Halos);
        buffers.numbers().any(|c| buffers[c].len() < slots[c] * nf)
    }

    /// Before the mail in `room` is filled: the last one has arrived everywhere.
    pub fn open(&mut self, cards: &Here<Card>, room: Room, left_out: LeftOut) -> Result<(), String> {
        for c in cards.numbers() {
            self.arrive(cards, room, c, left_out)?;
        }
        for c in cards.numbers() {
            for copied in self.rooms[room as usize].collected[c].drain(..).filter(|_| left_out != LeftOut::CopyEvent) {
                cards[c].gpu.stream.wait(&copied).map_err(err)?;
            }
        }
        Ok(())
    }

    /// Before card c's mail from other cards in `room` is unpacked: it has arrived. (The cable brings messages in one order: those
    /// before it are fetched too.)
    pub fn arrive(&mut self, cards: &Here<Card>, room: Room, c: usize, left_out: LeftOut) -> Result<(), String> {
        while self.due.iter().any(|d| d.room == room && d.message.to == c) {
            let Due { room: into, message: m, tag, free } = self.due.pop_front().expect("one that is due");
            let to = &cards[m.to].copies;
            to.wait(&free).map_err(err)?;
            let slots = m.to_slot * self.nf..(m.to_slot + m.points) * self.nf;
            self.link.as_ref().expect("a link").receive(tag, to, &mut self.rooms[into as usize].buffers[m.to].slice_mut(slots))?;
            #[cfg(test)]
            self.did.push(Did::Waited(tag));
            self.rooms[into as usize].arriving[m.to].push((tag, Arc::new(to.record_event(None).map_err(err)?)));
        }
        for (_tag, copied) in self.rooms[room as usize].arriving[c].drain(..) {
            #[cfg(test)]
            self.did.push(Did::Waited(_tag));
            if left_out != LeftOut::Arrival && left_out != LeftOut::ArrivalIn(room) {
                cards[c].gpu.stream.wait(&copied).map_err(err)?;
            }
        }
        Ok(())
    }

    /// Send what has been packed, beside whatever the cards are given next. `tag`: what it is, for the other computer.
    pub fn send(&mut self, cards: &Here<Card>, room: Room, messages: &[Message], tag: Tag, left_out: LeftOut) -> Result<(), String> {
        if messages.is_empty() {
            return Ok(());
        }
        #[cfg(test)]
        {
            self.crossed[tag.what as usize] += messages.iter().map(|m| m.points).sum::<usize>();
            self.slices += messages.iter().filter(|m| cards.has(m.from) != cards.has(m.to)).map(|m| (m.points * self.nf).div_ceil(super::link::SLICE)).sum::<usize>();
        }
        let packed = cards.try_map(|c| cards[c].gpu.stream.record_event(None).map(Arc::new).map_err(err))?;
        let start = match self.copying {
            Some(_) => {
                cards.iter().try_for_each(Card::synchronize)?;
                Some(Instant::now())
            }
            None => None,
        };
        for m in messages.iter().skip((left_out == LeftOut::Message) as usize) {
            let slots = |first: usize| first * self.nf..(first + m.points) * self.nf;
            match (cards.has(m.from), cards.has(m.to)) {
                (true, true) => {
                    let to = &cards[m.to].copies;
                    if left_out != LeftOut::PackEvent {
                        to.wait(&packed[m.from]).map_err(err)?;
                    }
                    // and the receiver has finished with what its mail held before
                    if left_out != LeftOut::MailInUse {
                        to.wait(&packed[m.to]).map_err(err)?;
                    }
                    let mailbox = &mut self.rooms[room as usize];
                    let [from_mail, to_mail] = mailbox.buffers.two(m.from, m.to);
                    to.memcpy_dtod(&from_mail.slice(slots(m.from_slot)), &mut to_mail.slice_mut(slots(m.to_slot))).map_err(err)?;
                    let copied = Arc::new(to.record_event(None).map_err(err)?);
                    mailbox.collected[m.from].push(copied.clone());
                    mailbox.arriving[m.to].push((tag, copied));
                }
                (true, false) => {
                    let from = &cards[m.from].copies;
                    if left_out != LeftOut::PackEvent {
                        from.wait(&packed[m.from]).map_err(err)?;
                    }
                    let link = self.link.as_ref().expect("a link");
                    let mailbox = &mut self.rooms[room as usize];
                    let copied = link.send(tag, from, &mailbox.buffers[m.from].slice(slots(m.from_slot)))?;
                    mailbox.collected[m.from].push(Arc::new(copied));
                }
                (false, true) => self.due.push_back(Due { room, message: *m, tag, free: packed[m.to].clone() }),
                (false, false) => {}
            }
        }
        if let (Some(all), Some(start)) = (&mut self.copying, start) {
            cards.iter().try_for_each(Card::synchronize)?;
            let here: Vec<&Message> = messages.iter().filter(|m| cards.has(m.from) && cards.has(m.to)).collect();
            all.seconds += start.elapsed().as_secs_f64();
            all.bytes += here.iter().map(|m| (8 * self.nf * m.points) as u64).sum::<u64>();
            all.messages += here.len();
        }
        Ok(())
    }
}

/// A route on the cards of this computer, for buffers with `nf` fields (field-major unless [`Post::of_points`] says otherwise).
pub(super) struct Post {
    nf: usize,
    major: Major,
    /// For this computer's source blocks, in order: the card, and what is packed; for its target blocks: what is unpacked.
    pack: Vec<(usize, Option<List>)>,
    near: Vec<(usize, Option<List>)>,
    far: Vec<(usize, Option<List>)>,
    messages: Vec<Message>,
    /// Slots it needs in each card's mail.
    pub slots: Vec<usize>,
}

impl Post {
    /// `copies` between all blocks of the run, which live on these cards, `all` of them in the run. `what`: whose memory it is, for
    /// errors.
    #[allow(clippy::too_many_arguments)]
    pub fn new(cards: &Here<Card>, all: usize, copies: &[Copy], source_card: &[usize], target_card: &[usize], nf: usize, what: &str) -> Result<Self, String> {
        let r = Route::new(copies, source_card, target_card, all);
        let lists = |s: &[Slots], card: &[usize]| {
            let here = s.iter().zip(card).filter(|(_, c)| cards.has(**c));
            here.map(|(s, &c)| Ok((c, List::new(&cards[c], s, what)?))).collect::<Result<Vec<_>, String>>()
        };
        Ok(Self { nf, major: Major::Field, pack: lists(&r.pack, source_card)?, near: lists(&r.near, target_card)?, far: lists(&r.far, target_card)?, messages: r.messages, slots: r.slots })
    }

    /// The bytes of its lists on card c.
    pub fn held(&self, c: usize) -> u64 {
        [&self.pack, &self.near, &self.far].into_iter().flatten().filter(|(card, _)| *card == c).filter_map(|(_, l)| l.as_ref()).map(List::held).sum()
    }

    /// Whether anything goes to another card.
    pub fn crosses(&self) -> bool {
        !self.messages.is_empty()
    }

    /// The room it uses: `own` if anything goes to another card.
    pub fn room(&self, own: Room) -> Room {
        if self.crosses() { own } else { Room::Halos }
    }

    /// Pack the points of the buffer of every source block of this computer and send the messages. `room`: as [`Post::room`] says,
    /// also to deliver them.
    pub fn send<'a>(&self, cards: &Here<Card>, mail: &mut Mail, room: Room, sources: impl Iterator<Item = CudaView<'a, f64>>, tag: Tag, left_out: LeftOut) -> Result<(), String> {
        mail.open(cards, room, left_out)?;
        self.pack(cards, mail, room, &[], sources)?;
        mail.send(cards, room, &self.messages, tag, left_out)
    }

    /// The same for buffers that hold the fields of a point together.
    pub fn of_points(self) -> Self {
        Self { major: Major::Point, ..self }
    }

    /// Pack the points of the buffer of every source block of this computer into the mail's `room`, which is open. `first`: this route's
    /// first value in each card's mail (empty: 0).
    pub fn pack<'a>(&self, cards: &Here<Card>, mail: &mut Mail, room: Room, first: &[usize], sources: impl Iterator<Item = CudaView<'a, f64>>) -> Result<(), String> {
        for ((c, list), from) in self.pack.iter().zip(sources) {
            if let Some(list) = list {
                let to = &mut mail.buffers_mut(room)[*c].slice_mut(self.part(*c, first));
                list.launch(&cards[*c].gpu, &cards[*c].pack, to, &from, self.major.strides(from.len(), self.nf), self.nf)?;
            }
        }
        Ok(())
    }

    /// This route's values in card c's mail.
    fn part(&self, c: usize, first: &[usize]) -> Range<usize> {
        let first = first.get(c).copied().unwrap_or(0);
        first..first + self.slots[c] * self.nf
    }

    /// Unpack the points of block b (of this computer's target blocks) into its buffer (for a block that receives something).
    pub fn deliver(&self, cards: &Here<Card>, mail: &mut Mail, room: Room, b: usize, to: &mut CudaViewMut<f64>, left_out: LeftOut) -> Result<(), String> {
        self.deliver_near(cards, mail, room, b, to)?;
        self.deliver_far(cards, mail, room, b, to, left_out)
    }

    /// Those from its own card only.
    pub fn deliver_near(&self, cards: &Here<Card>, mail: &Mail, room: Room, b: usize, to: &mut CudaViewMut<f64>) -> Result<(), String> {
        self.unpack(&self.near[b], cards, mail, room, &[], to)
    }

    /// Those from other cards, once they are there.
    #[allow(clippy::too_many_arguments)]
    pub fn deliver_far(&self, cards: &Here<Card>, mail: &mut Mail, room: Room, b: usize, to: &mut CudaViewMut<f64>, left_out: LeftOut) -> Result<(), String> {
        if let (c, Some(_)) = &self.far[b] {
            mail.arrive(cards, room, *c, left_out)?;
        }
        self.unpack(&self.far[b], cards, mail, room, &[], to)
    }

    fn unpack(&self, (c, list): &(usize, Option<List>), cards: &Here<Card>, mail: &Mail, room: Room, first: &[usize], to: &mut CudaViewMut<f64>) -> Result<(), String> {
        let Some(list) = list else { return Ok(()) };
        let strides = self.major.strides(to.len(), self.nf);
        list.launch(&cards[*c].gpu, &cards[*c].unpack, to, &mail.buffers(room)[*c].slice(self.part(*c, first)), strides, self.nf)
    }
}

/// Several routes that share one opening of the first room ([`Room::Halos`]) of a mail whose points are single values: each has its own
/// range of every card's mail and its own messages.
pub(super) struct Parcel {
    routes: Vec<Post>,
    /// Per route, its first value in each card's mail, and its messages.
    first: Vec<Vec<usize>>,
    messages: Vec<Vec<Message>>,
    /// Values it needs in each card's mail.
    pub slots: Vec<usize>,
}

impl Parcel {
    pub fn new(routes: Vec<Post>) -> Self {
        let (mut slots, mut first, mut messages) = (vec![0; routes[0].slots.len()], Vec::new(), Vec::new());
        for r in &routes {
            let value = |c: usize, slot: usize| slots[c] + slot * r.nf;
            messages.push(r.messages.iter().map(|m| Message { from_slot: value(m.from, m.from_slot), to_slot: value(m.to, m.to_slot), points: m.points * r.nf, ..*m }).collect());
            first.push(slots.clone());
            slots.iter_mut().zip(&r.slots).for_each(|(s, n)| *s += n * r.nf);
        }
        Self { routes, first, messages, slots }
    }

    /// (A mistake of the tests.)
    pub fn without_a_message(mut self, route: usize) -> Self {
        self.messages[route].remove(0);
        self
    }

    /// Pack the points of these `routes` and send their messages; `sources(r)`: the buffers of route r's source blocks.
    pub fn send<'a, I: Iterator<Item = CudaView<'a, f64>>>(&self, cards: &Here<Card>, mail: &mut Mail, routes: Range<usize>, sources: impl Fn(usize) -> I, tag: Tag, left_out: LeftOut) -> Result<(), String> {
        mail.open(cards, Room::Halos, left_out)?;
        for r in routes.clone() {
            self.routes[r].pack(cards, mail, Room::Halos, &self.first[r], sources(r))?;
        }
        mail.send(cards, Room::Halos, &self.messages[routes].concat(), tag, left_out)
    }

    /// Unpack the points of route r for block b (of this computer's target blocks) into its buffer, once they are there.
    pub fn deliver(&self, cards: &Here<Card>, mail: &mut Mail, r: usize, b: usize, to: &mut CudaViewMut<f64>, left_out: LeftOut) -> Result<(), String> {
        let (route, first) = (&self.routes[r], &self.first[r]);
        route.unpack(&route.near[b], cards, mail, Room::Halos, first, to)?;
        if let (c, Some(_)) = &route.far[b] {
            mail.arrive(cards, Room::Halos, *c, left_out)?;
        }
        route.unpack(&route.far[b], cards, mail, Room::Halos, first, to)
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
