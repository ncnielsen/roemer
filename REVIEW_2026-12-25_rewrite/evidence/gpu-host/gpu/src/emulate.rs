//! A stand-in for the GPU on the processor, for checking kernels on machines without a card (feature `emulate`,
//! development only): the part of the CUDA interface this crate uses, as [`crate::hip`] provides it for AMD, with
//! "device" memory in host memory and the kernels compiled as C++ by the system's `g++` with
//! `-ffp-contract=off` (no fused multiply-add, as NVRTC's `fmad = false`) and run block by block on the processor.
//!
//! The kernel source is the same text the GPU compiles: a short header maps the CUDA keywords (`__global__`,
//! `__device__`, `__constant__`, `blockIdx`, `atomicCAS`, `atomicAdd`, `atomicMax`, …) to C++, and for every kernel a launcher is generated
//! from its parameter list that runs all its threads (blocks in parallel with OpenMP, `NR_EMULATE_THREADS`
//! threads, default 4; the threads of a block in order). Everything else of the crate (host code, buffers, launch
//! order) is the code that runs on a card, so a GPU test passed with `--features emulate` checks the kernels'
//! arithmetic and the host code's sequence against the processor's Rust, requiring computationally equivalent results (identical to the last bit). What it cannot check: the
//! device compilers themselves (NVRTC, hipRTC), and races that only real parallel threads expose.
//!
//! **Several cards.** [`open_card`] opens one of `NR_EMULATE_DEVICES` emulated cards (default 4). Every buffer
//! knows its card: a kernel or a copy to or from the host given another card's buffer panics; only
//! `memcpy_dtod` crosses. The operations of such a card run as late as their stream allows (module `queue`), so a missing
//! event shows as old values. Contexts made with [`CudaContext::new`] run every operation at once.

use std::ffi::c_void;
use std::marker::PhantomData;
use std::ops::Range;
use std::sync::Arc;

/// (review copy) what the host asked of the card, by kind, and injected failures.
pub mod tally {
    use std::collections::BTreeMap;
    use std::sync::Mutex;
    use std::sync::atomic::{AtomicI64, AtomicU64, Ordering::Relaxed};
    pub static T: Mutex<BTreeMap<String, (u64, u64)>> = Mutex::new(BTreeMap::new());
    pub fn add(what: &str, bytes: usize) { let mut t = T.lock().unwrap(); let e = t.entry(what.to_string()).or_insert((0, 0)); e.0 += 1; e.1 += bytes as u64; }
    pub fn take() -> BTreeMap<String, (u64, u64)> { std::mem::take(&mut *T.lock().unwrap()) }
    /// The allocation that fails: 0 the next one; negative: none.
    pub static FAIL: AtomicI64 = AtomicI64::new(-1);
    /// Every operation that can fail on a card, numbered; the one that fails (negative: none); where each was asked for, if recorded.
    pub static OPS: AtomicU64 = AtomicU64::new(0);
    pub static FAIL_AT: AtomicI64 = AtomicI64::new(-1);
    pub static RECORD: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
    pub static SITES: Mutex<Vec<(&'static str, u32, &'static str)>> = Mutex::new(Vec::new());
    #[track_caller]
    pub fn op(kind: &'static str) -> Result<(), super::DriverError> {
        let k = OPS.fetch_add(1, Relaxed) as i64;
        if RECORD.load(Relaxed) {
            let at = std::panic::Location::caller();
            SITES.lock().unwrap().push((at.file(), at.line(), kind));
        }
        if k == FAIL_AT.load(Relaxed) { Err(super::DriverError("injected".into())) } else { Ok(()) }
    }
    /// Bytes on the card now, their peak, and its limit (0: none), over all threads.
    pub static NOW: AtomicU64 = AtomicU64::new(0);
    pub static PEAK: AtomicU64 = AtomicU64::new(0);
    pub static LIMIT: AtomicU64 = AtomicU64::new(0);
    pub fn alloc(bytes: u64) -> bool {
        let l = LIMIT.load(Relaxed);
        if l > 0 && NOW.load(Relaxed) + bytes > l { return false; }
        if FAIL.load(Relaxed) >= 0 && FAIL.fetch_sub(1, Relaxed) == 0 { return false; }
        let n = NOW.fetch_add(bytes, Relaxed) + bytes; PEAK.fetch_max(n, Relaxed); true
    }
    /// (trial of the fix) old boxes go before the new ones are made.
    pub static FREE_FIRST: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
    pub fn free_first() -> bool { FREE_FIRST.load(Relaxed) }
    pub fn free(bytes: u64) { NOW.fetch_sub(bytes, Relaxed); }
}
mod queue;
#[cfg(test)]
pub(crate) mod work;
use queue::Queue;
pub use queue::run_ahead;

/// The backend's name, for messages and the device table.
pub const BACKEND: &str = "emulation (kernels as C++ on the processor)";

/// An error of the emulation (the C++ compiler's message, or the library loader's).
#[derive(Clone)]
pub struct DriverError(pub String);

impl std::fmt::Debug for DriverError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "emulation: {}", self.0)
    }
}

/// Always true: the processor is there (compiling needs `g++` with OpenMP).
pub fn available() -> bool {
    true
}

/// The "device": nothing to open.
pub struct CudaContext {
    stream: Arc<CudaStream>,
}

/// How many cards the emulation has (`NR_EMULATE_DEVICES`, default 4).
pub fn card_count() -> usize {
    std::env::var("NR_EMULATE_DEVICES").ok().and_then(|v| v.parse().ok()).unwrap_or(4)
}

/// A card's number and name.
pub fn card_name(ctx: &CudaContext) -> (usize, String) {
    (ctx.stream.card, "emulated".into())
}

/// Card `ordinal` for a run on several cards, with a stream that runs its operations late (module `queue`).
pub fn open_card(ordinal: usize) -> Result<Arc<CudaContext>, DriverError> {
    let count = card_count();
    if ordinal >= count {
        return Err(DriverError(format!("no card {ordinal} ({count} emulated, NR_EMULATE_DEVICES)")));
    }
    Ok(Arc::new(CudaContext { stream: Arc::new(CudaStream { card: ordinal, queue: Some(Queue::new()) }) }))
}

/// A second stream of a card, for the copies to it.
pub fn copy_stream(ctx: &Arc<CudaContext>) -> Result<Arc<CudaStream>, DriverError> {
    let queue = ctx.stream.queue.as_ref().map(|_| Queue::new());
    Ok(Arc::new(CudaStream { card: ctx.stream.card, queue }))
}

impl CudaContext {
    pub fn new(ordinal: usize) -> Result<Arc<Self>, DriverError> {
        Ok(Arc::new(Self { stream: Arc::new(CudaStream { card: ordinal, queue: None }) }))
    }

    pub fn default_stream(&self) -> Arc<CudaStream> {
        self.stream.clone()
    }

    pub fn new_stream(&self) -> Result<Arc<CudaStream>, DriverError> {
        Ok(self.stream.clone())
    }

    /// The "card's" free and total memory: `NR_EMULATE_GPU_MEMORY_GB` (default 24, an RTX 4090's), all free.
    pub fn mem_get_info(&self) -> Result<(usize, usize), DriverError> {
        let gb = std::env::var("NR_EMULATE_GPU_MEMORY_GB").ok().and_then(|v| v.parse::<f64>().ok()).unwrap_or(24.0);
        let total = card_limit().unwrap_or((gb * 1e9) as u64);
        let free = if self.stream.queue.is_some() { total.saturating_sub(card_bytes(self.stream.card).0) } else { total };
        Ok((free as usize, total as usize))
    }

    /// Host memory (zeroed).
    ///
    /// # Safety
    /// As in CUDA (here the memory is zeroed).
    pub unsafe fn alloc_pinned_with_flags<T: Copy>(&self, len: usize, _flags: u32) -> Result<PinnedHostSlice<T>, DriverError> {
        let bytes = len * std::mem::size_of::<T>();
        let ptr = zeroed(bytes);
        PENDING.lock().unwrap().pinned.push((ptr as usize, bytes.max(1)));
        Ok(PinnedHostSlice { ptr: ptr as *mut T, len })
    }
}

/// Copies between the "device" and page-locked host memory run asynchronously on a card: the call returns before the
/// bytes have moved, the stream orders the copy against the work before and after it, and the host sees the bytes
/// only after it synchronizes. The emulation keeps that:
/// - an upload from page-locked memory waits until the next operation on the stream, so host writes to its source
///   after the call (a race on a card) change what arrives;
/// - a download into page-locked memory takes its bytes from the "device" at once (in stream order) but hands them
///   to the host memory only at `synchronize` (or before a later upload reads that memory, which the stream orders
///   after it), so host code that reads the memory before synchronizing sees what a card would show it, stale bytes.
///
/// Copies from or to ordinary host memory happen at once (a card stages them and returns when they are done).
struct Pending {
    /// Page-locked allocations (address, bytes).
    pinned: Vec<(usize, usize)>,
    /// Uploads not yet done: (device destination, page-locked source, bytes).
    uploads: Vec<(usize, usize, usize)>,
    /// Downloads not yet visible to the host: (page-locked destination, the bytes).
    downloads: Vec<(usize, Vec<u8>)>,
}

static PENDING: std::sync::Mutex<Pending> = std::sync::Mutex::new(Pending { pinned: Vec::new(), uploads: Vec::new(), downloads: Vec::new() });

/// Whether [a, a + bytes) lies in page-locked memory.
fn is_pinned(p: &Pending, a: usize, bytes: usize) -> bool {
    p.pinned.iter().any(|&(s, n)| a >= s && a + bytes <= s + n)
}

/// Hand the downloads that touch [a, a + n) to the host memory (all of them with `n` = usize::MAX).
fn deliver(p: &mut Pending, a: usize, n: usize) {
    let (now, keep): (Vec<_>, Vec<_>) = std::mem::take(&mut p.downloads).into_iter().partition(|(d, v)| n == usize::MAX || (*d < a.saturating_add(n) && a < d + v.len()));
    p.downloads = keep;
    for (d, v) in now {
        copy(d as *mut c_void, v.as_ptr() as *const c_void, v.len());
    }
}

/// The stream reaches its next operation: the uploads that wait are done first.
fn flush() {
    let mut p = PENDING.lock().unwrap();
    let ups = std::mem::take(&mut p.uploads);
    for (d, s, n) in ups {
        // a download into this source that the stream ordered before the upload lands first
        deliver(&mut p, s, n);
        copy(d as *mut c_void, s as *const c_void, n);
    }
}

/// `synchronize`: everything done, every download visible.
fn sync_all() {
    flush();
    deliver(&mut PENDING.lock().unwrap(), 0, usize::MAX);
}

/// An upload in stream order.
fn upload(dst: *mut c_void, src: *const c_void, bytes: usize) {
    flush();
    let mut p = PENDING.lock().unwrap();
    if is_pinned(&p, src as usize, bytes) {
        p.uploads.push((dst as usize, src as usize, bytes));
    } else {
        copy(dst, src, bytes);
    }
}

/// A download in stream order.
fn download(dst: *mut c_void, src: *const c_void, bytes: usize) {
    flush();
    let mut p = PENDING.lock().unwrap();
    if is_pinned(&p, dst as usize, bytes) {
        let v = unsafe { std::slice::from_raw_parts(src as *const u8, bytes) }.to_vec();
        p.downloads.push((dst as usize, v));
    } else {
        // ordinary memory: the card returns when the bytes are there (and earlier downloads have landed)
        drop(p);
        sync_all();
        copy(dst, src, bytes);
    }
}

thread_local! {
    /// The "device" memory this thread holds and its peak, in bytes (for the tests of the memory estimate): on all
    /// cards, and on each.
    static DEVICE_BYTES: std::cell::Cell<(u64, u64)> = const { std::cell::Cell::new((0, 0)) };
    static CARD_BYTES: std::cell::RefCell<Vec<(u64, u64)>> = const { std::cell::RefCell::new(Vec::new()) };
    /// The memory of each of several cards for this thread's tests, in bytes ([`set_card_limit`]).
    static CARD_LIMIT: std::cell::Cell<Option<u64>> = const { std::cell::Cell::new(None) };
}

fn count_device(card: usize, bytes: usize, alloc: bool) {
    let after = |(now, peak): (u64, u64)| {
        let now = if alloc { now + bytes as u64 } else { now.saturating_sub(bytes as u64) };
        (now, peak.max(now))
    };
    DEVICE_BYTES.with(|c| c.set(after(c.get())));
    CARD_BYTES.with_borrow_mut(|c| {
        c.resize(c.len().max(card + 1), (0, 0));
        c[card] = after(c[card]);
    });
}

/// The memory this thread holds on `card` now and its peak since the last [`reset_device_peak`], in bytes.
pub fn card_bytes(card: usize) -> (u64, u64) {
    CARD_BYTES.with_borrow(|c| c.get(card).copied().unwrap_or((0, 0)))
}

/// Give each of several cards ([`open_card`]) this many bytes for what this thread allocates (None: no limit).
pub fn set_card_limit(bytes: Option<u64>) {
    CARD_LIMIT.set(bytes);
}

fn card_limit() -> Option<u64> {
    CARD_LIMIT.get()
}

/// The "device" memory this thread holds now and its peak since the last [`reset_device_peak`], in bytes.
pub fn device_bytes() -> (u64, u64) {
    DEVICE_BYTES.with(|c| c.get())
}

/// Start a new peak of [`device_bytes`] at the memory held now.
pub fn reset_device_peak() {
    DEVICE_BYTES.with(|c| {
        let (now, _) = c.get();
        c.set((now, now));
    });
    CARD_BYTES.with_borrow_mut(|c| c.iter_mut().for_each(|c| c.1 = c.0));
}

/// For the pool of RAM expansion: fill a buffer handed out with NaN, as a card would hold whatever its last user left
/// (never zeros to rely on), so that a read of undefined values shows in the emulated tests.
pub fn poison(buf: &mut CudaSlice<f64>) {
    flush();
    unsafe { std::ptr::write_bytes(buf.ptr as *mut u8, 0xff, buf.len * 8) };
}

fn zeroed(bytes: usize) -> *mut c_void {
    let p = unsafe { libc_calloc(bytes.max(1), 1) };
    assert!(!p.is_null(), "emulation: out of memory ({bytes} bytes)");
    p
}

unsafe extern "C" {
    #[link_name = "calloc"]
    fn libc_calloc(n: usize, size: usize) -> *mut c_void;
    #[link_name = "free"]
    fn libc_free(p: *mut c_void);
}

/// The C++ header that maps the CUDA keywords the kernels use.
const PRELUDE: &str = r#"
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
using std::sqrt; using std::fabs; using std::fmin; using std::fmax; using std::exp; using std::log; using std::pow; using std::round;
struct nr_dim3 { unsigned x, y, z; };
static thread_local nr_dim3 blockIdx, threadIdx, blockDim, gridDim;
#define __global__
#define __device__
#define __host__
#define __constant__
#define __forceinline__ inline
static inline int atomicCAS(int* a, int compare, int val) { return __sync_val_compare_and_swap(a, compare, val); }
static inline int atomicAdd(int* a, int val) { return __sync_fetch_and_add(a, val); }
static inline int atomicMax(int* a, int val) { int old = *a; while (old < val) { int prev = __sync_val_compare_and_swap(a, old, val); if (prev == old) break; old = prev; } return old; }
static inline long long __double_as_longlong(double x) { long long i; std::memcpy(&i, &x, 8); return i; }
static inline double __longlong_as_double(long long i) { double x; std::memcpy(&x, &i, 8); return x; }
static int nr_threads() { const char* s = std::getenv("NR_EMULATE_THREADS"); int n = s ? std::atoi(s) : 4; return n > 0 ? n : 1; }
"#;

/// The kernels of `src`: name and parameter types (`__restrict__` dropped).
fn kernels(src: &str) -> Vec<(String, Vec<String>)> {
    let mut out = Vec::new();
    let key = "__global__ void";
    let mut rest = src;
    while let Some(i) = rest.find(key) {
        rest = &rest[i + key.len()..];
        let open = rest.find('(').unwrap();
        let name = rest[..open].trim().to_string();
        let mut depth = 0;
        let mut close = open;
        for (k, c) in rest[open..].char_indices() {
            match c {
                '(' => depth += 1,
                ')' => {
                    depth -= 1;
                    if depth == 0 {
                        close = open + k;
                        break;
                    }
                }
                _ => {}
            }
        }
        let params = rest[open + 1..close]
            .split(',')
            .map(|p| {
                let p = p.replace("__restrict__", " ");
                let p = p.trim();
                let cut = p.rfind(|c: char| !(c.is_alphanumeric() || c == '_')).map_or(0, |k| k + 1);
                p[..cut].trim().to_string()
            })
            .filter(|t| !t.is_empty())
            .collect();
        out.push((name, params));
        rest = &rest[close..];
    }
    out
}

/// The source with the prelude and a launcher `nr_launch_<kernel>(args, grid, block)` for each of the kernels
/// `names` (others may be compiled out by the source's own `#ifdef`s).
fn translate(src: &str, names: &[&str]) -> String {
    let mut s = format!("{PRELUDE}\n{src}\n");
    for (name, params) in kernels(src).into_iter().filter(|k| names.contains(&k.0.as_str())) {
        let args: Vec<String> = params.iter().enumerate().map(|(i, t)| format!("*({t}*)a[{i}]")).collect();
        s += &format!(
            r#"
extern "C" void nr_launch_{name}(void** a, unsigned gx, unsigned gy, unsigned gz, unsigned bx, unsigned by, unsigned bz) {{
    long blocks = (long)gx * gy * gz;
    #pragma omp parallel for schedule(dynamic, 16) num_threads(nr_threads())
    for (long b = 0; b < blocks; b++) {{
        gridDim = nr_dim3{{gx, gy, gz}};
        blockDim = nr_dim3{{bx, by, bz}};
        blockIdx = nr_dim3{{(unsigned)(b % gx), (unsigned)((b / gx) % gy), (unsigned)(b / ((long)gx * gy))}};
        for (unsigned t = 0; t < bx * by * bz; t++) {{
            threadIdx = nr_dim3{{t % bx, (t / bx) % by, t / (bx * by)}};
            {name}({});
        }}
    }}
}}
"#,
            args.join(", ")
        );
    }
    s
}

type Launcher = unsafe extern "C" fn(*mut *mut c_void, u32, u32, u32, u32, u32, u32);

/// Compile kernel source as C++ (`g++ -O2 -ffp-contract=off -fopenmp`, cached by the source's hash in the
/// temporary directory) and load the named kernels' launchers.
pub fn compile(_ctx: &Arc<CudaContext>, src: &str, names: &[&str]) -> Result<Vec<CudaFunction>, String> {
    use std::hash::{Hash, Hasher};
    #[cfg(test)]
    let code = if work::wanted() { work::translate(src, names) } else { translate(src, names) };
    #[cfg(not(test))]
    let code = translate(src, names);
    // extra compiler flags, for controls (e.g. `-march=native -ffp-contract=fast`, which fuses a·b + c and must
    // make the GPU tests fail)
    let extra: Vec<String> = std::env::var("NR_EMULATE_FLAGS").map(|v| v.split_whitespace().map(String::from).collect()).unwrap_or_default();
    let mut h = std::collections::hash_map::DefaultHasher::new();
    code.hash(&mut h);
    extra.hash(&mut h);
    let dir = std::env::temp_dir().join("nr_emulate");
    std::fs::create_dir_all(&dir).map_err(|e| e.to_string())?;
    let stem = dir.join(format!("k{:016x}", h.finish()));
    let lib = stem.with_extension("so");
    if !lib.exists() {
        // a name of this compilation's own: tests in one process may compile the same source at once
        static COUNT: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        let tag = format!("{}_{}", std::process::id(), COUNT.fetch_add(1, std::sync::atomic::Ordering::Relaxed));
        let cpp = stem.with_extension(format!("{tag}.cpp"));
        std::fs::write(&cpp, &code).map_err(|e| e.to_string())?;
        let tmp = stem.with_extension(format!("{tag}.so"));
        let out = std::process::Command::new("g++")
            .args(["-O2", "-ffp-contract=off", "-fopenmp", "-shared", "-fPIC", "-w"])
            .args(&extra)
            .arg("-o")
            .arg(&tmp)
            .arg(&cpp)
            .output()
            .map_err(|e| format!("g++: {e}"))?;
        if !out.status.success() {
            return Err(format!("g++ failed on {}:\n{}", cpp.display(), String::from_utf8_lossy(&out.stderr)));
        }
        // renaming is atomic: a concurrent compilation of the same source leaves the same library
        std::fs::rename(&tmp, &lib).map_err(|e| e.to_string())?;
        let _ = std::fs::remove_file(&cpp);
    }
    // every load is a module of its own, as on a GPU: its `__device__` variables (the equation of state's table,
    // eos.cu) are its own, so the library is loaded from a copy of its own (the loader would share one file's
    // globals between loads), the copy removed once loaded; it stays loaded for the life of the process, as a GPU
    // module does
    static LOADS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let copy = stem.with_extension(format!("{}_{}.load.so", std::process::id(), LOADS.fetch_add(1, std::sync::atomic::Ordering::Relaxed)));
    std::fs::copy(&lib, &copy).map_err(|e| format!("{}: {e}", copy.display()))?;
    let loaded = unsafe { libloading::Library::new(&copy) }.map_err(|e| format!("{}: {e}", copy.display()));
    let _ = std::fs::remove_file(&copy);
    let l: &'static libloading::Library = Box::leak(Box::new(loaded?));
    #[cfg(test)]
    work::connect(l);
    names
        .iter()
        .map(|n| {
            let f: libloading::Symbol<Launcher> = unsafe { l.get(format!("nr_launch_{n}").as_bytes()) }.map_err(|e| format!("{n}: {e}"))?;
            Ok(CudaFunction { launch: *f, name: Box::leak(n.to_string().into_boxed_str()) })
        })
        .collect()
}

/// A kernel's launcher.
#[derive(Clone)]
pub struct CudaFunction {
    launch: Launcher,
    name: &'static str,
}

/// The one "stream" of a card: every operation completes before it returns, or waits in the queue
/// ([`open_card`]).
pub struct CudaStream {
    card: usize,
    queue: Option<Arc<Queue>>,
}

/// A recorded point in a stream: its queue and the operations issued so far (none: nothing has to wait for it).
pub struct CudaEvent(Option<(Arc<Queue>, u64)>);

impl CudaEvent {
    /// Run what the event stands for (from any thread).
    pub fn synchronize(&self) -> Result<(), DriverError> {
        if let Some((q, n)) = &self.0 {
            q.finish(*n);
        }
        Ok(())
    }

    pub fn is_complete(&self) -> bool {
        self.0.as_ref().is_none_or(|(q, n)| q.finished(*n))
    }
}

/// `n` values of `from` to the front of page-locked memory, in the order of `stream`.
pub fn download_part(stream: &Arc<CudaStream>, from: &CudaView<f64>, to: &mut PinnedHostSlice<f64>, n: usize) -> Result<(), DriverError> {
    stream.memcpy_dtoh(from, &mut to.as_mut_slice()?[..n])
}

/// The reverse.
pub fn upload_part(stream: &Arc<CudaStream>, from: &mut PinnedHostSlice<f64>, n: usize, to: &mut CudaViewMut<f64>) -> Result<(), DriverError> {
    stream.memcpy_htod(&from.as_slice()?[..n], to)
}

/// Page-locked memory that no copy uses any more (the caller has waited for its event).
pub fn settled(p: &mut PinnedHostSlice<f64>) -> Result<&mut [f64], DriverError> {
    p.as_mut_slice()
}

/// "Device" memory of `len` values (host memory) on `card`, allocated on the stream of `queue`.
pub struct CudaSlice<T> {
    ptr: *mut c_void,
    len: usize,
    card: usize,
    queue: Option<Arc<Queue>>,
    _t: PhantomData<T>,
}
unsafe impl<T> Send for CudaSlice<T> {}
unsafe impl<T> Sync for CudaSlice<T> {}

impl<T> Drop for CudaSlice<T> {
    fn drop(&mut self) {
        // freed in stream order (after the copies that wait)
        flush();
        if let Some(q) = &self.queue {
            if std::thread::panicking() {
                return; // operations may be left that use the memory: leave it
            }
            q.finish(q.issued());
            assert!(!queue::in_flight(self.ptr as usize, self.len * std::mem::size_of::<T>()), "emulation: card {}'s memory freed while another card's operation on it is in flight (synchronize first)", self.card);
        }
        count_device(self.card, self.len * std::mem::size_of::<T>(), false);
        tally::free((self.len * std::mem::size_of::<T>()) as u64);
        unsafe { libc_free(self.ptr) };
    }
}

/// A read-only part of "device" memory.
pub struct CudaView<'a, T> {
    ptr: *mut c_void,
    len: usize,
    card: usize,
    _t: PhantomData<&'a T>,
}

/// A writable part of "device" memory.
pub struct CudaViewMut<'a, T> {
    ptr: *mut c_void,
    len: usize,
    card: usize,
    _t: PhantomData<&'a mut T>,
}

fn at<T>(ptr: *mut c_void, r: &Range<usize>, len: usize) -> *mut c_void {
    assert!(r.start <= r.end && r.end <= len, "device range {r:?} out of 0..{len}");
    unsafe { (ptr as *mut u8).add(r.start * std::mem::size_of::<T>()) as *mut c_void }
}

impl<T> CudaSlice<T> {
    pub fn len(&self) -> usize {
        self.len
    }
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }
    pub fn slice(&self, r: Range<usize>) -> CudaView<'_, T> {
        CudaView { ptr: at::<T>(self.ptr, &r, self.len), len: r.end - r.start, card: self.card, _t: PhantomData }
    }
    pub fn slice_mut(&mut self, r: Range<usize>) -> CudaViewMut<'_, T> {
        CudaViewMut { ptr: at::<T>(self.ptr, &r, self.len), len: r.end - r.start, card: self.card, _t: PhantomData }
    }
    pub fn as_view_mut(&mut self) -> CudaViewMut<'_, T> {
        CudaViewMut { ptr: self.ptr, len: self.len, card: self.card, _t: PhantomData }
    }
    pub fn as_view(&self) -> CudaView<'_, T> {
        self.slice(0..self.len)
    }
    pub fn split_at_mut(&mut self, mid: usize) -> (CudaViewMut<'_, T>, CudaViewMut<'_, T>) {
        let (p, n, card) = (self.ptr, self.len, self.card);
        (CudaViewMut { ptr: at::<T>(p, &(0..mid), n), len: mid, card, _t: PhantomData }, CudaViewMut { ptr: at::<T>(p, &(mid..n), n), len: n - mid, card, _t: PhantomData })
    }
}

impl<'a, T> CudaView<'a, T> {
    pub fn len(&self) -> usize {
        self.len
    }
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }
    pub fn slice(&self, r: Range<usize>) -> CudaView<'a, T> {
        CudaView { ptr: at::<T>(self.ptr, &r, self.len), len: r.end - r.start, card: self.card, _t: PhantomData }
    }
}

impl<'a, T> CudaViewMut<'a, T> {
    pub fn len(&self) -> usize {
        self.len
    }
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }
    pub fn slice_mut(&mut self, r: Range<usize>) -> CudaViewMut<'_, T> {
        CudaViewMut { ptr: at::<T>(self.ptr, &r, self.len), len: r.end - r.start, card: self.card, _t: PhantomData }
    }
    pub fn slice(&self, r: Range<usize>) -> CudaView<'_, T> {
        CudaView { ptr: at::<T>(self.ptr, &r, self.len), len: r.end - r.start, card: self.card, _t: PhantomData }
    }
    pub fn as_view(&self) -> CudaView<'_, T> {
        CudaView { ptr: self.ptr, len: self.len, card: self.card, _t: PhantomData }
    }
}

/// Anything that names "device" memory (pointer and length in values).
pub trait DeviceMem<T> {
    fn dptr(&self) -> *mut c_void;
    fn dlen(&self) -> usize;
    /// The card that holds it.
    fn card(&self) -> usize;
    /// Its address and bytes.
    fn range(&self) -> (usize, usize) {
        (self.dptr() as usize, self.dlen() * std::mem::size_of::<T>())
    }
}
impl<T> DeviceMem<T> for CudaSlice<T> {
    fn dptr(&self) -> *mut c_void {
        self.ptr
    }
    fn dlen(&self) -> usize {
        self.len
    }
    fn card(&self) -> usize {
        self.card
    }
}
impl<T> DeviceMem<T> for CudaView<'_, T> {
    fn dptr(&self) -> *mut c_void {
        self.ptr
    }
    fn dlen(&self) -> usize {
        self.len
    }
    fn card(&self) -> usize {
        self.card
    }
}
impl<T> DeviceMem<T> for CudaViewMut<'_, T> {
    fn dptr(&self) -> *mut c_void {
        self.ptr
    }
    fn dlen(&self) -> usize {
        self.len
    }
    fn card(&self) -> usize {
        self.card
    }
}

/// "Page-locked" host memory (ordinary host memory).
pub struct PinnedHostSlice<T> {
    ptr: *mut T,
    len: usize,
}
unsafe impl<T> Send for PinnedHostSlice<T> {}
unsafe impl<T> Sync for PinnedHostSlice<T> {}

impl<T> PinnedHostSlice<T> {
    pub fn len(&self) -> usize {
        self.len
    }
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }
    pub fn as_slice(&self) -> Result<&[T], DriverError> {
        Ok(unsafe { std::slice::from_raw_parts(self.ptr, self.len) })
    }
    pub fn as_mut_slice(&mut self) -> Result<&mut [T], DriverError> {
        Ok(unsafe { std::slice::from_raw_parts_mut(self.ptr, self.len) })
    }
}

impl<T> Drop for PinnedHostSlice<T> {
    fn drop(&mut self) {
        let mut p = PENDING.lock().unwrap();
        let (a, n) = (self.ptr as usize, (self.len * std::mem::size_of::<T>()).max(1));
        // on a card, freeing page-locked memory that a copy still uses is undefined: the emulation refuses it
        let meets = |x: usize, b: usize| x < a + n && a < x + b;
        assert!(!p.uploads.iter().any(|&(_, s, b)| meets(s, b)) && !p.downloads.iter().any(|(d, v)| meets(*d, v.len())), "emulation: page-locked memory freed while a copy to or from it is in flight (synchronize first)");
        assert!(std::thread::panicking() || !queue::in_flight(a, n), "emulation: page-locked memory freed while a card's copy to or from it is in flight (synchronize first)");
        p.pinned.retain(|&(s, _)| s != a);
        drop(p);
        unsafe { libc_free(self.ptr as *mut c_void) };
    }
}

fn copy(dst: *mut c_void, src: *const c_void, bytes: usize) {
    // the ranges may be the same buffer (a copy onto itself); never partly overlapping
    unsafe { std::ptr::copy(src as *const u8, dst as *mut u8, bytes) };
}

impl CudaStream {
    /// An operation in stream order on the memory `uses`: at once, or in the queue.
    fn order(&self, uses: Vec<(usize, usize)>, f: impl FnOnce() + Send + 'static) {
        match &self.queue {
            Some(q) => q.run(uses, f),
            None => {
                flush();
                f();
            }
        }
    }

    /// `what` may use only this stream's card.
    fn check_card(&self, card: usize, what: &str) {
        assert!(card == self.card, "emulation: {what} on card {} was given memory of card {card}", self.card);
    }

    #[track_caller]
    pub fn synchronize(&self) -> Result<(), DriverError> {
        tally::op("wait")?;
        tally::add("wait: synchronize", 0);
        match &self.queue {
            Some(q) => q.finish(q.issued()),
            None => sync_all(),
        }
        Ok(())
    }

    #[track_caller]
    pub fn alloc_zeros<T: Copy>(&self, len: usize) -> Result<CudaSlice<T>, DriverError> {
        tally::op("alloc")?;
        flush();
        let bytes = len * std::mem::size_of::<T>();
        if !tally::alloc(bytes as u64) {
            return Err(DriverError("out of memory".into()));
        }
        tally::add("alloc", bytes);
        if self.queue.is_some() && card_limit().is_some_and(|most| card_bytes(self.card).0 + bytes as u64 > most) {
            return Err(DriverError("out of memory".into()));
        }
        count_device(self.card, bytes, true);
        Ok(CudaSlice { ptr: zeroed(len * std::mem::size_of::<T>()), len, card: self.card, queue: self.queue.clone(), _t: PhantomData })
    }

    fn fill<T, D: DeviceMem<T> + ?Sized>(&self, dst: &mut D, byte: u8) {
        self.check_card(dst.card(), "a fill");
        let (d, n) = dst.range();
        self.order(vec![(d, n)], move || unsafe { std::ptr::write_bytes(d as *mut u8, byte, n) });
    }

    #[track_caller]
    pub fn memset_zeros<T, D: DeviceMem<T> + ?Sized>(&self, dst: &mut D) -> Result<(), DriverError> {
        tally::op("memset")?;
        self.fill(dst, 0);
        Ok(())
    }

    /// [`poison`] in stream order.
    pub fn poison<D: DeviceMem<f64> + ?Sized>(&self, dst: &mut D) {
        self.fill(dst, 0xff);
    }

    #[track_caller]
    pub fn clone_htod<T: Copy, S: AsRef<[T]> + ?Sized>(&self, src: &S) -> Result<CudaSlice<T>, DriverError> {
        let src = src.as_ref();
        let mut d = self.alloc_zeros::<T>(src.len())?;
        self.memcpy_htod(src, &mut d)?;
        Ok(d)
    }

    #[track_caller]
    pub fn memcpy_htod<T: Copy, S: AsRef<[T]> + ?Sized, D: DeviceMem<T> + ?Sized>(&self, src: &S, dst: &mut D) -> Result<(), DriverError> {
        tally::op("upload")?;
        let src = src.as_ref();
        assert!(src.len() <= dst.dlen(), "upload of {} values into {}", src.len(), dst.dlen());
        self.check_card(dst.card(), "an upload");
        let (from, to, n) = (src.as_ptr() as usize, dst.range().0, std::mem::size_of_val(src));
        tally::add("to the card", n);
        if self.queue.is_none() {
            upload(to as *mut c_void, from as *const c_void, n);
        } else if is_pinned(&PENDING.lock().unwrap(), from, n) {
            self.order(vec![(to, n), (from, n)], move || copy(to as *mut c_void, from as *const c_void, n));
        } else {
            // ordinary memory: the card returns when it has staged the bytes
            let bytes = unsafe { std::slice::from_raw_parts(from as *const u8, n) }.to_vec();
            self.order(vec![(to, n)], move || copy(to as *mut c_void, bytes.as_ptr() as *const c_void, n));
        }
        Ok(())
    }

    #[track_caller]
    pub fn memcpy_dtoh<T: Copy, S: DeviceMem<T> + ?Sized, D: AsMut<[T]> + ?Sized>(&self, src: &S, dst: &mut D) -> Result<(), DriverError> {
        tally::op("download")?;
        let dst = dst.as_mut();
        assert!(dst.len() <= src.dlen(), "download of {} values from {}", dst.len(), src.dlen());
        self.check_card(src.card(), "a download");
        let (from, to, n) = (src.range().0, dst.as_mut_ptr() as usize, std::mem::size_of_val(dst));
        tally::add(if is_pinned(&PENDING.lock().unwrap(), to, n) { "to the host, page-locked" } else { "wait: to the host" }, n);
        if self.queue.is_none() {
            download(to as *mut c_void, from as *const c_void, n);
            return Ok(());
        }
        let pinned = is_pinned(&PENDING.lock().unwrap(), to, n);
        self.order(vec![(from, n), (to, n)], move || copy(to as *mut c_void, from as *const c_void, n));
        // ordinary memory: the card returns when the bytes are there
        if pinned { Ok(()) } else { self.synchronize() }
    }

    #[track_caller]
    pub fn clone_dtoh<T: Copy + Default, S: DeviceMem<T> + ?Sized>(&self, src: &S) -> Result<Vec<T>, DriverError> {
        let mut v = vec![T::default(); src.dlen()];
        self.memcpy_dtoh(src, &mut v[..])?;
        Ok(v)
    }

    /// A copy to this stream's card, from it or from another one.
    #[track_caller]
    pub fn memcpy_dtod<T, S: DeviceMem<T> + ?Sized, D: DeviceMem<T> + ?Sized>(&self, src: &S, dst: &mut D) -> Result<(), DriverError> {
        tally::op("copy")?;
        assert!(src.dlen() <= dst.dlen(), "device copy of {} values into {}", src.dlen(), dst.dlen());
        self.check_card(dst.card(), "a copy's target");
        let ((from, n), to) = (src.range(), dst.range().0);
        tally::add("copy on the card", n);
        self.order(vec![(from, n), (to, n)], move || copy(to as *mut c_void, from as *const c_void, n));
        Ok(())
    }

    pub fn record_event(&self, _flags: Option<u32>) -> Result<CudaEvent, DriverError> {
        Ok(CudaEvent(self.queue.as_ref().map(|q| (q.clone(), q.issued()))))
    }

    pub fn wait(&self, event: &CudaEvent) -> Result<(), DriverError> {
        if let (Some(q), Some((other, n))) = (&self.queue, &event.0) {
            q.after(other.clone(), *n);
        }
        Ok(())
    }

    pub fn launch_builder<'a>(&'a self, f: &'a CudaFunction) -> LaunchArgs<'a> {
        LaunchArgs { stream: self, f, args: Vec::new(), uses: Vec::new() }
    }
}

/// Grid and block of a launch (as in CUDA).
#[derive(Clone, Copy, Debug)]
pub struct LaunchConfig {
    pub grid_dim: (u32, u32, u32),
    pub block_dim: (u32, u32, u32),
    pub shared_mem_bytes: u32,
}

/// The arguments of one kernel launch, each held as 8 bytes (scalars in the low bytes, little-endian, as the
/// launcher reads them; memory as its address).
pub struct LaunchArgs<'a> {
    stream: &'a CudaStream,
    f: &'a CudaFunction,
    args: Vec<u64>,
    /// The memory among the arguments.
    uses: Vec<(usize, usize)>,
}

/// A value that can be passed to a kernel.
pub trait KernelArg {
    fn bits(&self) -> u64;
    /// For "device" memory: its card, and its address and bytes.
    fn memory(&self) -> Option<(usize, (usize, usize))> {
        None
    }
}
macro_rules! scalar_arg {
    ($($t:ty),*) => {$(
        impl KernelArg for $t {
            fn bits(&self) -> u64 {
                let mut b = [0u8; 8];
                let v = self.to_le_bytes();
                b[..v.len()].copy_from_slice(&v);
                u64::from_le_bytes(b)
            }
        }
    )*};
}
scalar_arg!(i32, u32, i64, u64, usize, isize, f32, f64);
impl<T> KernelArg for CudaSlice<T> {
    fn bits(&self) -> u64 {
        self.ptr as u64
    }
    fn memory(&self) -> Option<(usize, (usize, usize))> {
        Some((self.card, self.range()))
    }
}
impl<T> KernelArg for CudaView<'_, T> {
    fn bits(&self) -> u64 {
        self.ptr as u64
    }
    fn memory(&self) -> Option<(usize, (usize, usize))> {
        Some((self.card, self.range()))
    }
}
impl<T> KernelArg for CudaViewMut<'_, T> {
    fn bits(&self) -> u64 {
        self.ptr as u64
    }
    fn memory(&self) -> Option<(usize, (usize, usize))> {
        Some((self.card, self.range()))
    }
}

/// `.arg(&x)` and `.arg(&mut x)`, as in CUDA's launch builder.
pub trait PushKernelArg<A> {
    fn arg(&mut self, a: A) -> &mut Self;
}
// (an argument stays borrowed until the launch, as with CUDA's builder)
impl<'a, T: KernelArg + ?Sized> PushKernelArg<&'a T> for LaunchArgs<'a> {
    fn arg(&mut self, a: &'a T) -> &mut Self {
        self.push(a);
        self
    }
}
impl<'a, T: KernelArg + ?Sized> PushKernelArg<&'a mut T> for LaunchArgs<'a> {
    fn arg(&mut self, a: &'a mut T) -> &mut Self {
        self.push(a);
        self
    }
}

impl LaunchArgs<'_> {
    fn push(&mut self, a: &(impl KernelArg + ?Sized)) {
        if let Some((card, range)) = a.memory() {
            self.stream.check_card(card, "a kernel");
            self.uses.push(range);
        }
        self.args.push(a.bits());
    }

    /// # Safety
    /// As in CUDA: the arguments must match the kernel's parameters.
    #[track_caller]
    pub unsafe fn launch(&mut self, cfg: LaunchConfig) -> Result<(), DriverError> {
        tally::op("launch")?;
        tally::add(&format!("launch {}", self.f.name), 0);
        let (launch, mut args, g, b) = (self.f.launch, std::mem::take(&mut self.args), cfg.grid_dim, cfg.block_dim);
        self.stream.order(std::mem::take(&mut self.uses), move || {
            let mut ptrs: Vec<*mut c_void> = args.iter_mut().map(|a| a as *mut u64 as *mut c_void).collect();
            unsafe { launch(ptrs.as_mut_ptr(), g.0, g.1, g.2, b.0, b.1, b.2) };
        });
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    /// The kernels' parameter lists are read as the launchers need them.
    #[test]
    fn kernel_signatures() {
        let k = super::kernels("extern \"C\" __global__ void f(const double* __restrict__ u, double* r, int n, long len) { if (n) {} }");
        assert_eq!(k, vec![("f".to_string(), vec!["const double*".to_string(), "double*".to_string(), "int".to_string(), "long".to_string()])]);
    }

    use super::*;

    const ADD: &str = "extern \"C\" __global__ void add(double* a, const double* b, int n) { long i = (long)blockIdx.x * blockDim.x + threadIdx.x; if (i < n) a[i] += b[i]; }";

    fn cards(k: usize) -> Vec<Arc<CudaContext>> {
        (0..k).map(|i| open_card(i).unwrap()).collect()
    }

    /// `a += b` on `c`'s stream.
    fn add(c: &Arc<CudaContext>, a: &mut CudaSlice<f64>, b: &CudaSlice<f64>) {
        let f = compile(c, ADD, &["add"]).unwrap();
        let (n, s) = (a.len() as i32, c.default_stream());
        let mut k = s.launch_builder(&f[0]);
        k.arg(a).arg(b).arg(&n);
        unsafe { k.launch(LaunchConfig { grid_dim: (1, 1, 1), block_dim: (n as u32, 1, 1), shared_mem_bytes: 0 }) }.unwrap();
    }

    #[test]
    #[should_panic(expected = "a kernel on card 0 was given memory of card 1")]
    fn a_kernel_cannot_read_another_card() {
        let c = cards(2);
        let mut a = c[0].default_stream().clone_htod(&[1.0]).unwrap();
        let b = c[1].default_stream().clone_htod(&[2.0]).unwrap();
        add(&c[0], &mut a, &b);
    }

    /// Card 1 copies what card 0's kernel writes: with the event it gets the new value, without it the old one.
    #[test]
    fn a_copy_without_its_event_gives_old_values() {
        for (ordered, expected) in [(true, 3.0), (false, 1.0)] {
            let c = cards(2);
            let (s0, s1) = (c[0].default_stream(), c[1].default_stream());
            let mut a = s0.clone_htod(&[1.0]).unwrap();
            let b = s0.clone_htod(&[2.0]).unwrap();
            let mut d = s1.alloc_zeros::<f64>(1).unwrap();
            s0.synchronize().unwrap();
            add(&c[0], &mut a, &b);
            if ordered {
                s1.wait(&s0.record_event(None).unwrap()).unwrap();
            }
            s1.memcpy_dtod(&a, &mut d).unwrap();
            assert_eq!(s1.clone_dtoh(&d).unwrap(), [expected], "with the event: {ordered}");
        }
    }

    #[test]
    #[should_panic(expected = "freed while another card's operation")]
    fn memory_a_copy_still_reads_cannot_be_freed() {
        let c = cards(2);
        let a = c[0].default_stream().clone_htod(&[1.0]).unwrap();
        let mut d = c[1].default_stream().alloc_zeros::<f64>(1).unwrap();
        c[1].default_stream().memcpy_dtod(&a, &mut d).unwrap();
        drop(a);
    }

    #[test]
    fn a_card_that_is_not_there_is_an_error() {
        assert!(open_card(card_count()).is_err());
    }
}
