//! The cable between two computers of one run: numbered, checked messages over one TCP connection (`plan_multi_gpu.md`, 4k).
//!
//! A message is a header of 32 bytes and its values' bits, all little-endian whatever the cards. Both sides know which message must
//! come next; any other is an error. Values travel in slices of [`SLICE`] through page-locked memory: a thread
//! writes, another reads all the time, so the cards compute while slices are under way. A third thread sends a sign of life, and
//! silence for longer than [`Patience::silence`] ends the run on both sides. The link is neither encrypted nor signed.

use super::err;
use crate::device::{CudaContext, CudaEvent, CudaStream, CudaView, CudaViewMut, PinnedHostSlice};
use std::collections::VecDeque;
use std::fmt;
use std::io::{ErrorKind, Read, Write};
use std::net::{Shutdown, TcpStream};
use std::ops::Range;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::mpsc::{channel, Receiver, RecvTimeoutError, Sender};
use std::sync::{Arc, Mutex};
use std::thread::JoinHandle;
use std::time::{Duration, Instant};

/// The version of what the two computers say to each other: raise it with every change of the header below or of what is in a message
/// (`pair`: the greeting, the invitation, the orders; `measure`: the numbers). Every message begins with it and it is checked before
/// anything else, so that each side refuses another build by name. 2: the greeting's answer says what memory is free. 3: the invitation
/// says what the run evolves, and a periodic box has a step of its own. 4: stars, and in every invitation what the run's kernels are. 5: the
/// invitation says which matter the boxes hold.
pub(super) const WIRE: u16 = 5;
/// Values in one message at most: 4 MB.
pub(super) const SLICE: usize = 1 << 19;
/// Long transfers wait for the other side after this many slices, so that neither piles them up in memory.
const WINDOW: usize = 16;
/// Page-locked buffers made before one that a card still reads is waited for.
const BUFFERS: usize = 64;

/// Bytes of page-locked memory for slices that wait.
pub(super) fn most_buffered() -> u64 {
    (BUFFERS * SLICE * 8) as u64
}

const HEADER: usize = 32;
const MAGIC: [u8; 4] = *b"RMER";
/// Longest message without values.
const MOST_BYTES: usize = 1 << 28;

/// How long either side waits.
#[derive(Clone, Copy, Debug)]
pub struct Patience {
    /// Between signs of life.
    pub life: Duration,
    /// Nothing at all from the other side.
    pub silence: Duration,
    /// A message that is due.
    pub due: Duration,
}

impl Default for Patience {
    fn default() -> Self {
        Self { life: Duration::from_secs(1), silence: Duration::from_secs(10), due: Duration::from_secs(120) }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
pub(super) enum Kind {
    Life,
    /// What the second computer must do next, and its answers.
    Command,
    Answer,
    Values,
    /// The last slices of a long transfer have been taken.
    Taken,
    /// The other side cannot go on, and why.
    Failed,
}

const KINDS: [Kind; 6] = [Kind::Life, Kind::Command, Kind::Answer, Kind::Values, Kind::Taken, Kind::Failed];

/// What a message is for: both sides must mean the same.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Tag {
    pub what: What,
    pub level: u8,
    pub stage: u8,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
pub(super) enum What {
    Talk,
    Halos,
    Patches,
    Restriction,
    /// A box that moves: its kept points and its new layers.
    Kept,
    Layers,
    State,
    History,
    Weights,
    Shift,
    /// The timing of the cable.
    Timing,
    /// What the cards of a star report of a step.
    Report,
    /// The table of an equation of state.
    Table,
}

impl Tag {
    pub const TALK: Tag = Tag { what: What::Talk, level: 0, stage: 0 };

    pub fn new(what: What, level: usize, stage: usize) -> Self {
        Self { what, level: level as u8, stage: stage as u8 }
    }

    fn bits(self) -> u32 {
        self.what as u32 | (self.level as u32) << 8 | (self.stage as u32) << 16
    }
}

impl fmt::Display for Tag {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let level = self.level as usize + 1;
        match self.what {
            What::Talk => write!(f, "its answer"),
            What::Halos => write!(f, "the borders of level {level}, stage {}", self.stage + 1),
            What::Patches => write!(f, "the coarser level's values for level {level}"),
            What::Restriction => write!(f, "the restriction of level {level}"),
            What::Kept => write!(f, "the points kept by a moving box of level {level}"),
            What::Layers => write!(f, "the new layers of a moving box of level {level}"),
            What::State => write!(f, "the state of level {level}"),
            What::History => write!(f, "the time history of level {level}"),
            What::Weights => write!(f, "the outer boundary's weights"),
            What::Shift => write!(f, "the shift near the punctures"),
            What::Timing => write!(f, "the timing of the cable"),
            What::Report => write!(f, "what the cards report of level {level}"),
            What::Table => write!(f, "the table of the equation of state"),
        }
    }
}

/// CRC-32C (Castagnoli) of `bytes`, eight at a time, continued from `crc` (0 at the start).
fn crc32c(crc: u32, bytes: &[u8]) -> u32 {
    const T: [[u32; 256]; 8] = {
        let mut t = [[0u32; 256]; 8];
        let mut i = 0;
        while i < 256 {
            let (mut c, mut k) = (i as u32, 0);
            while k < 8 {
                c = if c & 1 == 1 { c >> 1 ^ 0x82F6_3B78 } else { c >> 1 };
                k += 1;
            }
            t[0][i] = c;
            i += 1;
        }
        let mut j = 1;
        while j < 8 {
            let mut i = 0;
            while i < 256 {
                t[j][i] = t[j - 1][i] >> 8 ^ t[0][(t[j - 1][i] & 255) as usize];
                i += 1;
            }
            j += 1;
        }
        t
    };
    let mut c = !crc;
    let mut words = bytes.chunks_exact(8);
    for w in &mut words {
        let x = u64::from_le_bytes(w.try_into().expect("8 bytes")) ^ c as u64;
        c = (0..8).fold(0, |c, k| c ^ T[7 - k][(x >> (8 * k) & 255) as usize]);
    }
    !words.remainder().iter().fold(c, |c, b| c >> 8 ^ T[0][((c ^ *b as u32) & 255) as usize])
}

struct Header {
    kind: Kind,
    number: u64,
    tag: u32,
    bytes: usize,
    crc: u32,
}

impl Header {
    fn encode(&self) -> [u8; HEADER] {
        let mut h = [0; HEADER];
        h[..4].copy_from_slice(&MAGIC);
        h[4..6].copy_from_slice(&WIRE.to_le_bytes());
        h[6] = self.kind as u8;
        h[8..16].copy_from_slice(&self.number.to_le_bytes());
        h[16..20].copy_from_slice(&self.tag.to_le_bytes());
        h[20..24].copy_from_slice(&(self.bytes as u32).to_le_bytes());
        h[24..28].copy_from_slice(&self.crc.to_le_bytes());
        let own = crc32c(0, &h[..28]);
        h[28..].copy_from_slice(&own.to_le_bytes());
        h
    }

    fn decode(h: &[u8; HEADER]) -> Result<Self, String> {
        let u32_at = |i: usize| u32::from_le_bytes(h[i..i + 4].try_into().expect("4 bytes"));
        if h[..4] != MAGIC {
            return Err("what arrived is not from Roemer".into());
        }
        let wire = u16::from_le_bytes([h[4], h[5]]);
        if wire != WIRE {
            return Err(format!("it speaks version {wire} of the wire format, this computer version {WIRE}: install the same Roemer on both"));
        }
        if u32_at(28) != crc32c(0, &h[..28]) {
            return Err("a message arrived damaged (its header's checksum)".into());
        }
        let bytes = u32_at(20) as usize;
        let kind = *KINDS.get(h[6] as usize).ok_or("a message of an unknown kind")?;
        if bytes > if kind == Kind::Values { 8 * SLICE } else { MOST_BYTES } || (kind == Kind::Values && !bytes.is_multiple_of(8)) {
            return Err(format!("a message of {bytes} bytes"));
        }
        Ok(Self { kind, number: u64::from_le_bytes(h[8..16].try_into().expect("8 bytes")), tag: u32_at(16), bytes, crc: u32_at(24) })
    }
}

/// The bytes of values as they travel (the program runs on little-endian processors only).
fn bytes_of(v: &[f64]) -> &[u8] {
    const { assert!(cfg!(target_endian = "little")) };
    unsafe { std::slice::from_raw_parts(v.as_ptr().cast(), 8 * v.len()) }
}

fn bytes_of_mut(v: &mut [f64]) -> &mut [u8] {
    unsafe { std::slice::from_raw_parts_mut(v.as_mut_ptr().cast(), 8 * v.len()) }
}

/// Page-locked room for one slice, and the card's copy to or from it that may still be under way.
pub(super) struct Buffer {
    host: PinnedHostSlice<f64>,
    busy: Option<CudaEvent>,
}

impl Buffer {
    /// Wait until no card uses it.
    fn settle(&mut self) -> Result<(), String> {
        self.busy.take().map_or(Ok(()), |e| e.synchronize().map_err(err))
    }

    fn values(&mut self) -> Result<&mut [f64], String> {
        self.settle()?;
        crate::device::settled(&mut self.host).map_err(err)
    }
}

impl Drop for Buffer {
    fn drop(&mut self) {
        let _ = self.settle();
    }
}

struct Pool {
    ctx: Arc<CudaContext>,
    free: Mutex<VecDeque<Buffer>>,
    made: AtomicUsize,
}

impl Pool {
    /// A buffer no card uses: a free one, else a new one. (Only once there are many is one waited for.)
    fn take(&self) -> Result<Buffer, String> {
        let enough = self.made.load(Ordering::Relaxed) >= BUFFERS;
        let found = {
            let mut free = self.free.lock().expect("the buffers");
            let ready = free.front().is_some_and(|b| enough || b.busy.as_ref().is_none_or(|e| e.is_complete()));
            if ready { free.pop_front() } else { None }
        };
        if let Some(mut b) = found {
            b.settle()?;
            return Ok(b);
        }
        self.made.fetch_add(1, Ordering::Relaxed);
        // (1: page-locked for every card, not only for this one)
        let host = unsafe { self.ctx.alloc_pinned_with_flags::<f64>(SLICE, 1) }.map_err(|e| format!("page-locked memory for the other computer: {e:?}"))?;
        Ok(Buffer { host, busy: None })
    }

    fn give_back(&self, b: Buffer) {
        self.free.lock().expect("the buffers").push_back(b);
    }
}

enum Load {
    Bytes(Vec<u8>),
    Values(Buffer, usize),
}

struct Out {
    kind: Kind,
    tag: Tag,
    load: Load,
}

struct In {
    kind: Kind,
    tag: u32,
    load: Load,
}

/// What the threads share.
struct Shared {
    socket: TcpStream,
    /// One message is written at a time.
    writing: Mutex<()>,
    pool: Pool,
    patience: Patience,
    closing: AtomicBool,
    /// Bytes written and read, headers included, signs of life not.
    sent: AtomicUsize,
    received: AtomicUsize,
}

impl Shared {
    fn write(&self, h: &Header, load: &[u8]) -> Result<(), String> {
        let _one = self.writing.lock().expect("the socket");
        let mut to = &self.socket;
        to.write_all(&h.encode()).and_then(|_| to.write_all(load)).map_err(|e| format!("the connection broke ({e})"))
    }

    /// Fill `to`, or say why not; None: the other side closed the connection between two messages.
    fn read(&self, to: &mut [u8], between: bool) -> Result<Option<()>, String> {
        let (mut done, mut last) = (0, Instant::now());
        while done < to.len() {
            match (&self.socket).read(&mut to[done..]) {
                Ok(0) if between && done == 0 => return Ok(None),
                Ok(0) => return Err("the connection was closed within a message".into()),
                Ok(n) => (done, last) = (done + n, Instant::now()),
                Err(e) if matches!(e.kind(), ErrorKind::WouldBlock | ErrorKind::TimedOut | ErrorKind::Interrupted) => {
                    let most = if self.closing.load(Ordering::Relaxed) { Duration::from_secs(2).min(self.patience.silence) } else { self.patience.silence };
                    if last.elapsed() > most {
                        return Err(format!("nothing came from it for {:.0} seconds", most.as_secs_f64()));
                    }
                }
                Err(e) => return Err(format!("the connection broke ({e})")),
            }
        }
        Ok(Some(()))
    }

    /// The next message that is not a sign of life.
    fn next(&self, number: u64) -> Result<In, String> {
        loop {
            let mut h = [0; HEADER];
            self.read(&mut h, true)?.ok_or("the connection was closed")?;
            let h = Header::decode(&h)?;
            if h.kind == Kind::Life {
                continue;
            }
            if h.number != number {
                return Err(format!("message {} came where message {number} was due", h.number));
            }
            let load = if h.kind == Kind::Values {
                let mut b = self.pool.take()?;
                let to = bytes_of_mut(&mut b.values()?[..h.bytes / 8]);
                self.read(to, false)?;
                if crc32c(0, to) != h.crc {
                    return Err(format!("message {number} arrived damaged (its checksum)"));
                }
                Load::Values(b, h.bytes / 8)
            } else {
                let mut v = vec![0; h.bytes];
                self.read(&mut v, false)?;
                if crc32c(0, &v) != h.crc {
                    return Err(format!("message {number} arrived damaged (its checksum)"));
                }
                Load::Bytes(v)
            };
            self.received.fetch_add(HEADER + h.bytes, Ordering::Relaxed);
            return Ok(In { kind: h.kind, tag: h.tag, load });
        }
    }

    /// Write what is given, in order, until no more can come.
    fn writer(&self, jobs: Receiver<Out>) -> Result<(), String> {
        for (number, mut job) in jobs.into_iter().enumerate() {
            let bytes = match &mut job.load {
                Load::Bytes(v) => &v[..],
                Load::Values(b, n) => bytes_of(&b.values()?[..*n]),
            };
            let h = Header { kind: job.kind, number: number as u64, tag: job.tag.bits(), bytes: bytes.len(), crc: crc32c(0, bytes) };
            self.write(&h, bytes)?;
            self.sent.fetch_add(HEADER + bytes.len(), Ordering::Relaxed);
            if let Load::Values(b, _) = job.load {
                self.pool.give_back(b);
            }
        }
        Ok(())
    }
}

/// One side of the connection.
pub(super) struct Link {
    /// The other computer, for errors.
    pub peer: String,
    shared: Arc<Shared>,
    out: Option<Sender<Out>>,
    in_: Receiver<Result<In, String>>,
    threads: Vec<JoinHandle<()>>,
    /// Why the link is of no use any more.
    fault: Mutex<Option<String>>,
}

/// Tell a caller why it is turned away, in the format its side reads, and close the connection.
pub(super) fn turn_away(socket: TcpStream, why: &str) {
    let h = Header { kind: Kind::Failed, number: 0, tag: Tag::TALK.bits(), bytes: why.len(), crc: crc32c(0, why.as_bytes()) };
    let brief = Some(Duration::from_millis(500));
    let _ = socket.set_write_timeout(brief).and_then(|_| socket.set_read_timeout(brief));
    let _ = (&socket).write_all(&[&h.encode()[..], why.as_bytes()].concat());
    let _ = socket.shutdown(Shutdown::Write);
    // (what it has said is read first: closed with unread bytes, the connection could take the message with it)
    let (start, mut bin) = (Instant::now(), [0; 4096]);
    while start.elapsed() < Duration::from_secs(1) && (&socket).read(&mut bin).is_ok_and(|n| n > 0) {}
}

/// The slices of `len` values.
fn slices(len: usize) -> impl Iterator<Item = Range<usize>> {
    (0..len).step_by(SLICE).map(move |i| i..(i + SLICE).min(len))
}

impl Link {
    /// Over `socket`; `ctx`: a card of this computer.
    pub fn new(socket: TcpStream, ctx: Arc<CudaContext>, patience: Patience) -> Result<Self, String> {
        let io = |e: std::io::Error| format!("the connection: {e}");
        let peer = socket.peer_addr().map_err(io)?.to_string();
        socket.set_nodelay(true).map_err(io)?;
        // (how often the reader looks at the clock)
        socket.set_read_timeout(Some(patience.life.min(Duration::from_millis(500)))).map_err(io)?;
        let pool = Pool { ctx, free: Mutex::default(), made: AtomicUsize::new(0) };
        let shared = Arc::new(Shared { socket, writing: Mutex::new(()), pool, patience, closing: AtomicBool::new(false), sent: AtomicUsize::new(0), received: AtomicUsize::new(0) });
        // (before anything is read: another build is told this one's version even if its own is refused at once; whether it could be sent
        // the reader finds out)
        let life = Header { kind: Kind::Life, number: 0, tag: 0, bytes: 0, crc: 0 };
        let _ = shared.write(&life, &[]);
        let ((out, jobs), (put, in_)) = (channel(), channel());
        let start = |name: &str, f: Box<dyn FnOnce() + Send>| std::thread::Builder::new().name(name.into()).spawn(f).map_err(io);
        let (w, r, l, put_w) = (shared.clone(), shared.clone(), shared.clone(), put.clone());
        let writer = move || {
            if let Err(e) = w.writer(jobs) {
                let _ = put_w.send(Err(e));
                let _ = w.socket.shutdown(Shutdown::Both);
            }
        };
        let reader = move || {
            for number in 0.. {
                let m = r.next(number);
                let last = m.is_err();
                if put.send(m).is_err() || last {
                    break;
                }
            }
            let _ = r.socket.shutdown(Shutdown::Both);
        };
        let life = move || {
            while !l.closing.load(Ordering::Relaxed) {
                std::thread::park_timeout(l.patience.life);
                if l.closing.load(Ordering::Relaxed) || l.write(&life, &[]).is_err() {
                    break;
                }
            }
        };
        let threads = vec![start("link writer", Box::new(writer))?, start("link life", Box::new(life))?, start("link reader", Box::new(reader))?];
        Ok(Self { peer, shared, out: Some(out), in_, threads, fault: Mutex::new(None) })
    }

    fn failed(&self, why: String) -> String {
        let mut fault = self.fault.lock().expect("the fault");
        fault.get_or_insert_with(|| format!("the other computer ({}): {why}", self.peer)).clone()
    }

    fn put(&self, kind: Kind, tag: Tag, load: Load) -> Result<(), String> {
        let sent = self.out.as_ref().expect("open until dropped").send(Out { kind, tag, load });
        // the writer has given up: it has said why
        sent.map_err(|_| self.failed(self.in_.try_iter().find_map(|m| m.err()).unwrap_or_else(|| "the connection broke".into())))
    }

    /// Bytes sent and received so far, headers included.
    #[cfg_attr(not(test), allow(dead_code))]
    pub fn traffic(&self) -> (usize, usize) {
        (self.shared.sent.load(Ordering::Relaxed), self.shared.received.load(Ordering::Relaxed))
    }

    /// The next message, which must be this one.
    fn expect(&self, kind: Kind, tag: Tag, patient: bool) -> Result<Load, String> {
        if let Some(f) = self.fault.lock().expect("the fault").clone() {
            return Err(f);
        }
        let due = self.shared.patience.due;
        let got = if patient { self.in_.recv().map_err(|_| RecvTimeoutError::Disconnected) } else { self.in_.recv_timeout(due) };
        let waiting = if patient { "for its next order".into() } else { format!("for {tag}") };
        match got {
            Ok(Ok(In { kind: Kind::Failed, load: Load::Bytes(b), .. })) => Err(self.failed(String::from_utf8_lossy(&b).into_owned())),
            Ok(Ok(m)) if m.kind == kind && m.tag == tag.bits() => Ok(m.load),
            Ok(Ok(m)) => Err(self.failed(format!("while waiting {waiting}, another message came ({:?}, {:#x})", m.kind, m.tag))),
            Ok(Err(e)) => Err(self.failed(format!("while waiting {waiting}: {e}"))),
            Err(RecvTimeoutError::Timeout) => Err(self.failed(format!("while waiting {waiting}: it is alive, but nothing came for {:.0} seconds", due.as_secs_f64()))),
            Err(RecvTimeoutError::Disconnected) => Err(self.failed("the connection is closed".into())),
        }
    }

    /// Tell the other side why this one stops.
    pub fn say_failed(&self, why: &str) {
        let _ = self.put(Kind::Failed, Tag::TALK, Load::Bytes(why.as_bytes().to_vec()));
    }

    pub fn say(&self, kind: Kind, bytes: Vec<u8>) -> Result<(), String> {
        self.put(kind, Tag::TALK, Load::Bytes(bytes))
    }

    /// The next order or answer; `patient`: wait as long as the other side lives.
    pub fn hear(&self, kind: Kind, patient: bool) -> Result<Vec<u8>, String> {
        match self.expect(kind, Tag::TALK, patient)? {
            Load::Bytes(b) => Ok(b),
            Load::Values(..) => Err(self.failed("values came where words were due".into())),
        }
    }

    /// Send `from`, a part of a card's memory, copied on `stream`. Returns at once; the event: the card has given all of it.
    pub fn send(&self, tag: Tag, stream: &Arc<CudaStream>, from: &CudaView<f64>) -> Result<CudaEvent, String> {
        for r in slices(from.len()) {
            self.send_slice(tag, stream, from, r)?;
        }
        stream.record_event(None).map_err(err)
    }

    fn send_slice(&self, tag: Tag, stream: &Arc<CudaStream>, from: &CudaView<f64>, r: Range<usize>) -> Result<(), String> {
        let mut b = self.shared.pool.take()?;
        let n = r.len();
        download(stream, &from.slice(r), &mut b.host, n)?;
        b.busy = Some(stream.record_event(None).map_err(err)?);
        self.put(Kind::Values, tag, Load::Values(b, n))
    }

    /// The next slice, `n` values.
    fn slice(&self, tag: Tag, n: usize) -> Result<Buffer, String> {
        match self.expect(Kind::Values, tag, false)? {
            Load::Values(b, m) if m == n => Ok(b),
            Load::Values(_, m) => Err(self.failed(format!("{m} values came for {tag}, not {n}"))),
            Load::Bytes(_) => Err(self.failed("words came where values were due".into())),
        }
    }

    /// Receive into `to`, a part of a card's memory: wait for each slice, then copy it on `stream`.
    pub fn receive(&self, tag: Tag, stream: &Arc<CudaStream>, to: &mut CudaViewMut<f64>) -> Result<(), String> {
        slices(to.len()).try_for_each(|r| self.receive_slice(tag, stream, to, r))
    }

    fn receive_slice(&self, tag: Tag, stream: &Arc<CudaStream>, to: &mut CudaViewMut<f64>, r: Range<usize>) -> Result<(), String> {
        let mut b = self.slice(tag, r.len())?;
        upload(stream, &mut b.host, r.len(), &mut to.slice_mut(r))?;
        b.busy = Some(stream.record_event(None).map_err(err)?);
        self.shared.pool.give_back(b);
        Ok(())
    }

    /// [`Link::send`] of something long: waits for the other side now and then.
    pub fn give(&self, tag: Tag, stream: &Arc<CudaStream>, from: &CudaView<f64>) -> Result<(), String> {
        self.in_windows(from.len(), |r| self.send_slice(tag, stream, from, r), || self.expect(Kind::Taken, tag, false).map(|_| ()))
    }

    fn send_part(&self, tag: Tag, from: &[f64]) -> Result<(), String> {
        let mut b = self.shared.pool.take()?;
        b.values()?[..from.len()].copy_from_slice(from);
        self.put(Kind::Values, tag, Load::Values(b, from.len()))
    }

    /// Send these values, few enough to wait in memory. Returns at once, so that both sides may do it at the same time.
    pub fn say_values(&self, tag: Tag, from: &[f64]) -> Result<(), String> {
        slices(from.len()).try_for_each(|r| self.send_part(tag, &from[r]))
    }

    /// The `len` values of the other side's [`Link::say_values`].
    pub fn hear_values(&self, tag: Tag, len: usize) -> Result<Vec<f64>, String> {
        let mut v = Vec::with_capacity(len);
        slices(len).try_for_each(|r| self.take_part(tag, r.len(), &mut v))?;
        Ok(v)
    }

    /// The next slice behind `v`.
    fn take_part(&self, tag: Tag, n: usize, v: &mut Vec<f64>) -> Result<(), String> {
        let mut b = self.slice(tag, n)?;
        v.extend_from_slice(&b.values()?[..n]);
        self.shared.pool.give_back(b);
        Ok(())
    }

    /// [`Link::give`] from ordinary memory.
    pub fn give_values(&self, tag: Tag, from: &[f64]) -> Result<(), String> {
        self.in_windows(from.len(), |r| self.send_part(tag, &from[r]), || self.expect(Kind::Taken, tag, false).map(|_| ()))
    }

    /// The receiving side of [`Link::give`], into a card's memory.
    pub fn take(&self, tag: Tag, stream: &Arc<CudaStream>, to: &mut CudaViewMut<f64>) -> Result<(), String> {
        self.in_windows(to.len(), |r| self.receive_slice(tag, stream, to, r), || self.put(Kind::Taken, tag, Load::Bytes(Vec::new())))
    }

    /// The same into ordinary memory.
    pub fn take_values(&self, tag: Tag, len: usize) -> Result<Vec<f64>, String> {
        let mut v = Vec::with_capacity(len);
        self.in_windows(len, |r| self.take_part(tag, r.len(), &mut v), || self.put(Kind::Taken, tag, Load::Bytes(Vec::new())))?;
        Ok(v)
    }

    fn in_windows(&self, len: usize, mut each: impl FnMut(Range<usize>) -> Result<(), String>, window: impl Fn() -> Result<(), String>) -> Result<(), String> {
        for (i, r) in slices(len).enumerate() {
            let last = r.end == len;
            each(r)?;
            if last || i % WINDOW == WINDOW - 1 {
                window()?;
            }
        }
        Ok(())
    }
}

/// `n` values of the card into the front of `to`, without waiting.
fn download(stream: &Arc<CudaStream>, from: &CudaView<f64>, to: &mut PinnedHostSlice<f64>, n: usize) -> Result<(), String> {
    crate::device::download_part(stream, from, to, n).map_err(err)
}

fn upload(stream: &Arc<CudaStream>, from: &mut PinnedHostSlice<f64>, n: usize, to: &mut CudaViewMut<f64>) -> Result<(), String> {
    crate::device::upload_part(stream, from, n, to).map_err(err)
}

impl Drop for Link {
    /// What was given is still written, unless the connection is broken.
    fn drop(&mut self) {
        drop(self.out.take());
        let mut threads = std::mem::take(&mut self.threads).into_iter();
        let _ = threads.next().map(|writer| writer.join());
        self.shared.closing.store(true, Ordering::Relaxed);
        let _ = self.shared.socket.shutdown(Shutdown::Write);
        for t in threads {
            t.thread().unpark();
            let _ = t.join();
        }
    }
}

#[cfg(test)]
mod tests;
