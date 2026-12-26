//! Switch for planted faults (test copy only). MUTANT=<id> switches one on; MUTANT=cover records which sites a run reaches.
use std::sync::atomic::{AtomicBool, AtomicU32, Ordering::Relaxed};

static ACTIVE: AtomicU32 = AtomicU32::new(0);
const N: usize = 8192;
static SEEN: [AtomicBool; N] = [const { AtomicBool::new(false) }; N];

extern "C" fn init() {
    if let Ok(v) = std::env::var("MUTANT") {
        ACTIVE.store(if v == "cover" { u32::MAX } else { v.parse().expect("MUTANT") }, Relaxed);
    }
}

#[used]
#[unsafe(link_section = ".init_array")]
static INIT: extern "C" fn() = init;

#[inline(always)]
pub fn on(id: u32) -> bool {
    let a = ACTIVE.load(Relaxed);
    if a == id {
        return true;
    }
    if a == u32::MAX {
        seen(id);
    }
    false
}

#[cold]
#[inline(never)]
fn seen(id: u32) {
    if !SEEN[id as usize].load(Relaxed) && !SEEN[id as usize].swap(true, Relaxed) {
        use std::io::Write;
        if let Ok(p) = std::env::var("MUTANT_COVER") {
            let mut f = std::fs::OpenOptions::new().append(true).create(true).open(p).expect("cover file");
            f.write_all(format!("{id}\n").as_bytes()).expect("cover write");
        }
    }
}

/// A coefficient wrong by 10 %.
#[inline(always)]
pub fn f(id: u32, x: f64) -> f64 {
    if on(id) { x * 1.1 } else { x }
}

/// A sign.
#[inline(always)]
pub fn s(id: u32) -> f64 {
    if on(id) { -1.0 } else { 1.0 }
}

/// A condition negated.
#[inline(always)]
pub fn b(id: u32, c: bool) -> bool {
    c ^ on(id)
}

/// An integer larger by one.
#[inline(always)]
pub fn i<T: From<bool> + std::ops::Add<Output = T>>(id: u32, x: T) -> T {
    x + T::from(on(id))
}
