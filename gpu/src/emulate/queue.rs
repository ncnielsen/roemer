//! Streams of several emulated cards ([`super::open_card`]): each is a queue whose operations run as late as a card
//! could run them, only when something waits for them (a synchronize, a copy to ordinary host memory, another
//! stream's `wait` on a later event). A copy between cards without the event that orders it therefore sees the old values,
//! every time, where a real card would do so now and then. After [`run_ahead`] the streams run ahead at random instead, as
//! far as their events allow.

use std::cell::RefCell;
use std::collections::VecDeque;
use std::sync::{Arc, Condvar, Mutex, Weak};
use std::thread::{current, ThreadId};

/// A memory range an operation touches: address and bytes.
pub(super) type Range = (usize, usize);

enum Op {
    Run(Vec<Range>, Box<dyn FnOnce() + Send>),
    /// Wait for the first `.1` operations of another queue.
    After(Arc<Queue>, u64),
}

#[derive(Default)]
struct State {
    waiting: VecDeque<Op>,
    issued: u64,
    started: u64,
}

/// Which thread runs operations now, and how deeply nested: the queues made by one thread wait for each other, so one thread at
/// a time runs them (another may wait for an event: the writer of `multi::link`).
#[derive(Default)]
struct Turn(Mutex<(Option<ThreadId>, usize)>, Condvar);

struct Turned<'a>(&'a Turn);

impl Turn {
    fn enter(&self) -> Turned<'_> {
        let me = Some(current().id());
        let mut t = self.1.wait_while(self.0.lock().unwrap(), |t| t.0.is_some() && t.0 != me).unwrap();
        *t = (me, t.1 + 1);
        Turned(self)
    }
}

impl Drop for Turned<'_> {
    fn drop(&mut self) {
        let mut t = self.0.0.lock().unwrap();
        t.1 -= 1;
        if t.1 == 0 {
            t.0 = None;
            self.0.1.notify_one();
        }
    }
}

/// The operations of one stream that have not run yet.
pub(super) struct Queue(Mutex<State>, Arc<Turn>);

thread_local! {
    static TURN: Arc<Turn> = Arc::default();
    /// The queues made by this thread, and the state of the random sequence that lets them run ahead (none: as late as allowed).
    static MINE: RefCell<(Vec<Weak<Queue>>, Option<u64>)> = const { RefCell::new((Vec::new(), None)) };
}

/// From now on, whenever this thread issues an operation, some of its queues run some of their operations, at random but
/// the same for the same `seed`: one of the orders real cards could take. None: as late as allowed again.
pub fn run_ahead(seed: Option<u64>) {
    MINE.with_borrow_mut(|m| m.1 = seed.map(|s| s.wrapping_mul(2).wrapping_add(1)));
}

/// With [`run_ahead`]: which queue runs how many operations now.
fn ahead() -> Option<(Arc<Queue>, u64)> {
    MINE.with_borrow_mut(|(queues, state)| {
        let x = state.as_mut()?;
        // xorshift
        *x ^= *x << 13;
        *x ^= *x >> 7;
        *x ^= *x << 17;
        queues.retain(|q| q.strong_count() > 0);
        let q = queues.get((*x >> 20) as usize % queues.len().max(1))?.upgrade()?;
        Some((q, *x >> 40 & 7))
    })
}

/// Every queue of the process, to find operations in flight on memory about to be freed.
static ALL: Mutex<Vec<Weak<Queue>>> = Mutex::new(Vec::new());

impl Queue {
    pub fn new() -> Arc<Self> {
        let q = Arc::new(Self(Mutex::default(), TURN.with(Arc::clone)));
        let mut all = ALL.lock().unwrap();
        all.retain(|w| w.strong_count() > 0);
        all.push(Arc::downgrade(&q));
        MINE.with_borrow_mut(|m| m.0.push(Arc::downgrade(&q)));
        q
    }

    fn push(&self, op: Op) {
        {
            let mut s = self.0.lock().unwrap();
            s.issued += 1;
            s.waiting.push_back(op);
        }
        if let Some((q, n)) = ahead() {
            let done = q.0.lock().unwrap().started;
            q.finish((done + n).min(q.issued()));
        }
    }

    /// Issue an operation that touches `uses`.
    pub fn run(&self, uses: Vec<Range>, f: impl FnOnce() + Send + 'static) {
        self.push(Op::Run(uses, Box::new(f)));
    }

    /// The operations issued after this wait for the first `n` of `other`.
    pub fn after(&self, other: Arc<Queue>, n: u64) {
        self.push(Op::After(other, n));
    }

    /// The operations issued so far.
    pub fn issued(&self) -> u64 {
        self.0.lock().unwrap().issued
    }

    /// Whether the first `n` operations have run.
    pub fn finished(&self, n: u64) -> bool {
        let t = self.1.0.lock().unwrap();
        t.0.is_none() && self.0.lock().unwrap().started >= n
    }

    /// Run the first `n` operations (those that have not run yet), and what they wait for.
    pub fn finish(&self, n: u64) {
        let _turn = self.1.enter();
        loop {
            let op = {
                let mut s = self.0.lock().unwrap();
                if s.started >= n {
                    return;
                }
                s.started += 1;
                s.waiting.pop_front().expect("an issued operation")
            };
            match op {
                Op::Run(_, f) => f(),
                Op::After(q, m) => q.finish(m),
            }
        }
    }
}

/// Whether an operation that has not run yet touches the `bytes` at `ptr`.
pub(super) fn in_flight(ptr: usize, bytes: usize) -> bool {
    let all: Vec<_> = ALL.lock().unwrap().iter().filter_map(Weak::upgrade).collect();
    let touches = |op: &Op| matches!(op, Op::Run(uses, _) if uses.iter().any(|&(p, n)| p < ptr + bytes && ptr < p + n));
    all.iter().any(|q| q.0.lock().unwrap().waiting.iter().any(touches))
}
