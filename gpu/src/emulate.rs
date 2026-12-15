//! A stand-in for the GPU on the processor, for checking kernels on machines without a card (feature `emulate`,
//! development only): the part of the CUDA interface this crate uses, as [`crate::hip`] provides it for AMD, with
//! "device" memory in host memory and the kernels compiled as C++ by the system's `g++` with
//! `-ffp-contract=off` (no fused multiply-add, as NVRTC's `fmad = false`) and run block by block on the processor.
//!
//! The kernel source is the same text the GPU compiles: a short header maps the CUDA keywords (`__global__`,
//! `__device__`, `__constant__`, `blockIdx`, `atomicCAS`, …) to C++, and for every kernel a launcher is generated
//! from its parameter list that runs all its threads (blocks in parallel with OpenMP, `NR_EMULATE_THREADS`
//! threads, default 4; the threads of a block in order). Everything else of the crate (host code, buffers, launch
//! order) is the code that runs on a card, so a GPU test passed with `--features emulate` checks the kernels'
//! arithmetic and the host code's sequence against the processor's Rust, bit for bit. What it cannot check: the
//! device compilers themselves (NVRTC, hipRTC), and races that only real parallel threads expose.

use std::ffi::c_void;
use std::marker::PhantomData;
use std::ops::Range;
use std::sync::Arc;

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

impl CudaContext {
    pub fn new(_ordinal: usize) -> Result<Arc<Self>, DriverError> {
        Ok(Arc::new(Self { stream: Arc::new(CudaStream) }))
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
        let b = (gb * 1e9) as usize;
        Ok((b, b))
    }

    /// Host memory (zeroed).
    ///
    /// # Safety
    /// As in CUDA (here the memory is zeroed).
    pub unsafe fn alloc_pinned_with_flags<T: Copy>(&self, len: usize, _flags: u32) -> Result<PinnedHostSlice<T>, DriverError> {
        Ok(PinnedHostSlice { ptr: zeroed(len * std::mem::size_of::<T>()) as *mut T, len })
    }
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

/// The source with the prelude and a launcher `nr_launch_<kernel>(args, grid, block)` per kernel.
fn translate(src: &str) -> String {
    let mut s = format!("{PRELUDE}\n{src}\n");
    for (name, params) in kernels(src) {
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
    let code = translate(src);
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
    names
        .iter()
        .map(|n| {
            let f: libloading::Symbol<Launcher> = unsafe { l.get(format!("nr_launch_{n}").as_bytes()) }.map_err(|e| format!("{n}: {e}"))?;
            Ok(CudaFunction { launch: *f })
        })
        .collect()
}

/// A kernel's launcher.
#[derive(Clone)]
pub struct CudaFunction {
    launch: Launcher,
}

/// The one "stream": every operation completes before it returns.
pub struct CudaStream;

/// A recorded point in a stream; nothing has to wait for it.
pub struct CudaEvent;

/// "Device" memory of `len` values (host memory).
pub struct CudaSlice<T> {
    ptr: *mut c_void,
    len: usize,
    _t: PhantomData<T>,
}
unsafe impl<T> Send for CudaSlice<T> {}
unsafe impl<T> Sync for CudaSlice<T> {}

impl<T> Drop for CudaSlice<T> {
    fn drop(&mut self) {
        unsafe { libc_free(self.ptr) };
    }
}

/// A read-only part of "device" memory.
pub struct CudaView<'a, T> {
    ptr: *mut c_void,
    len: usize,
    _t: PhantomData<&'a T>,
}

/// A writable part of "device" memory.
pub struct CudaViewMut<'a, T> {
    ptr: *mut c_void,
    len: usize,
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
        CudaView { ptr: at::<T>(self.ptr, &r, self.len), len: r.end - r.start, _t: PhantomData }
    }
    pub fn slice_mut(&mut self, r: Range<usize>) -> CudaViewMut<'_, T> {
        CudaViewMut { ptr: at::<T>(self.ptr, &r, self.len), len: r.end - r.start, _t: PhantomData }
    }
    pub fn as_view(&self) -> CudaView<'_, T> {
        self.slice(0..self.len)
    }
    pub fn split_at_mut(&mut self, mid: usize) -> (CudaViewMut<'_, T>, CudaViewMut<'_, T>) {
        let (p, n) = (self.ptr, self.len);
        (CudaViewMut { ptr: at::<T>(p, &(0..mid), n), len: mid, _t: PhantomData }, CudaViewMut { ptr: at::<T>(p, &(mid..n), n), len: n - mid, _t: PhantomData })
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
        CudaView { ptr: at::<T>(self.ptr, &r, self.len), len: r.end - r.start, _t: PhantomData }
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
        CudaViewMut { ptr: at::<T>(self.ptr, &r, self.len), len: r.end - r.start, _t: PhantomData }
    }
    pub fn slice(&self, r: Range<usize>) -> CudaView<'_, T> {
        CudaView { ptr: at::<T>(self.ptr, &r, self.len), len: r.end - r.start, _t: PhantomData }
    }
    pub fn as_view(&self) -> CudaView<'_, T> {
        CudaView { ptr: self.ptr, len: self.len, _t: PhantomData }
    }
}

/// Anything that names "device" memory (pointer and length in values).
pub trait DeviceMem<T> {
    fn dptr(&self) -> *mut c_void;
    fn dlen(&self) -> usize;
}
impl<T> DeviceMem<T> for CudaSlice<T> {
    fn dptr(&self) -> *mut c_void {
        self.ptr
    }
    fn dlen(&self) -> usize {
        self.len
    }
}
impl<T> DeviceMem<T> for CudaView<'_, T> {
    fn dptr(&self) -> *mut c_void {
        self.ptr
    }
    fn dlen(&self) -> usize {
        self.len
    }
}
impl<T> DeviceMem<T> for CudaViewMut<'_, T> {
    fn dptr(&self) -> *mut c_void {
        self.ptr
    }
    fn dlen(&self) -> usize {
        self.len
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
        unsafe { libc_free(self.ptr as *mut c_void) };
    }
}

fn copy(dst: *mut c_void, src: *const c_void, bytes: usize) {
    // the ranges may be the same buffer (a copy onto itself); never partly overlapping
    unsafe { std::ptr::copy(src as *const u8, dst as *mut u8, bytes) };
}

impl CudaStream {
    pub fn synchronize(&self) -> Result<(), DriverError> {
        Ok(())
    }

    pub fn alloc_zeros<T: Copy>(&self, len: usize) -> Result<CudaSlice<T>, DriverError> {
        Ok(CudaSlice { ptr: zeroed(len * std::mem::size_of::<T>()), len, _t: PhantomData })
    }

    pub fn memset_zeros<T, D: DeviceMem<T> + ?Sized>(&self, dst: &mut D) -> Result<(), DriverError> {
        unsafe { std::ptr::write_bytes(dst.dptr() as *mut u8, 0, dst.dlen() * std::mem::size_of::<T>()) };
        Ok(())
    }

    pub fn clone_htod<T: Copy, S: AsRef<[T]> + ?Sized>(&self, src: &S) -> Result<CudaSlice<T>, DriverError> {
        let src = src.as_ref();
        let mut d = self.alloc_zeros::<T>(src.len())?;
        self.memcpy_htod(src, &mut d)?;
        Ok(d)
    }

    pub fn memcpy_htod<T: Copy, S: AsRef<[T]> + ?Sized, D: DeviceMem<T> + ?Sized>(&self, src: &S, dst: &mut D) -> Result<(), DriverError> {
        let src = src.as_ref();
        assert!(src.len() <= dst.dlen(), "upload of {} values into {}", src.len(), dst.dlen());
        copy(dst.dptr(), src.as_ptr() as *const c_void, std::mem::size_of_val(src));
        Ok(())
    }

    pub fn memcpy_dtoh<T: Copy, S: DeviceMem<T> + ?Sized, D: AsMut<[T]> + ?Sized>(&self, src: &S, dst: &mut D) -> Result<(), DriverError> {
        let dst = dst.as_mut();
        assert!(dst.len() <= src.dlen(), "download of {} values from {}", dst.len(), src.dlen());
        copy(dst.as_mut_ptr() as *mut c_void, src.dptr(), std::mem::size_of_val(dst));
        Ok(())
    }

    pub fn clone_dtoh<T: Copy + Default, S: DeviceMem<T> + ?Sized>(&self, src: &S) -> Result<Vec<T>, DriverError> {
        let mut v = vec![T::default(); src.dlen()];
        self.memcpy_dtoh(src, &mut v[..])?;
        Ok(v)
    }

    pub fn memcpy_dtod<T, S: DeviceMem<T> + ?Sized, D: DeviceMem<T> + ?Sized>(&self, src: &S, dst: &mut D) -> Result<(), DriverError> {
        assert!(src.dlen() <= dst.dlen(), "device copy of {} values into {}", src.dlen(), dst.dlen());
        copy(dst.dptr(), src.dptr(), src.dlen() * std::mem::size_of::<T>());
        Ok(())
    }

    pub fn record_event(&self, _flags: Option<u32>) -> Result<CudaEvent, DriverError> {
        Ok(CudaEvent)
    }

    pub fn wait(&self, _event: &CudaEvent) -> Result<(), DriverError> {
        Ok(())
    }

    pub fn launch_builder<'a>(&'a self, f: &'a CudaFunction) -> LaunchArgs<'a> {
        LaunchArgs { f, args: Vec::new() }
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
    f: &'a CudaFunction,
    args: Vec<u64>,
}

/// A value that can be passed to a kernel.
pub trait KernelArg {
    fn bits(&self) -> u64;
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
}
impl<T> KernelArg for CudaView<'_, T> {
    fn bits(&self) -> u64 {
        self.ptr as u64
    }
}
impl<T> KernelArg for CudaViewMut<'_, T> {
    fn bits(&self) -> u64 {
        self.ptr as u64
    }
}

/// `.arg(&x)` and `.arg(&mut x)`, as in CUDA's launch builder.
pub trait PushKernelArg<A> {
    fn arg(&mut self, a: A) -> &mut Self;
}
impl<T: KernelArg + ?Sized> PushKernelArg<&T> for LaunchArgs<'_> {
    fn arg(&mut self, a: &T) -> &mut Self {
        self.args.push(a.bits());
        self
    }
}
impl<T: KernelArg + ?Sized> PushKernelArg<&mut T> for LaunchArgs<'_> {
    fn arg(&mut self, a: &mut T) -> &mut Self {
        self.args.push(a.bits());
        self
    }
}

impl LaunchArgs<'_> {
    /// # Safety
    /// As in CUDA: the arguments must match the kernel's parameters.
    pub unsafe fn launch(&mut self, cfg: LaunchConfig) -> Result<(), DriverError> {
        let mut ptrs: Vec<*mut c_void> = self.args.iter_mut().map(|a| a as *mut u64 as *mut c_void).collect();
        let (g, b) = (cfg.grid_dim, cfg.block_dim);
        unsafe { (self.f.launch)(ptrs.as_mut_ptr(), g.0, g.1, g.2, b.0, b.1, b.2) };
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
}
