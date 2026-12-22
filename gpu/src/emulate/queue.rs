//! Streams of several emulated cards ([`super::open_card`]): each is a queue whose operations run as late as a card
//! could run them, only when something waits for them (a synchronize, a copy to ordinary host memory, another
//! stream's `wait` on a later event). A copy between cards without the event that orders it therefore sees the old values,
//! every time, where a real card would do so now and then.

use std::collections::VecDeque;
use std::sync::{Arc, Mutex, Weak};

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

/// The operations of one stream that have not run yet.
#[derive(Default)]
pub(super) struct Queue(Mutex<State>);

/// Every queue of the process, to find operations in flight on memory about to be freed.
static ALL: Mutex<Vec<Weak<Queue>>> = Mutex::new(Vec::new());

impl Queue {
    pub fn new() -> Arc<Self> {
        let q = Arc::new(Self::default());
        let mut all = ALL.lock().unwrap();
        all.retain(|w| w.strong_count() > 0);
        all.push(Arc::downgrade(&q));
        q
    }

    fn push(&self, op: Op) {
        let mut s = self.0.lock().unwrap();
        s.issued += 1;
        s.waiting.push_back(op);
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

    /// Run the first `n` operations (those that have not run yet), and what they wait for.
    pub fn finish(&self, n: u64) {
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
