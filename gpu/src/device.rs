//! The GPU programming interface the crate uses, in one place, so that a second vendor can sit
//! behind it.
//!
//! The rest of the crate uses only the names exported here. With CUDA (the default) they are the
//! `cudarc` types themselves, so the CUDA path is the same code as before this module existed. A
//! HIP backend provides types with the same names and methods (HIP's API mirrors CUDA's one to one);
//! the kernels are shared: CUDA C without warp intrinsics, shared memory or atomics, which hipRTC
//! compiles as it is.
//!
//! Computational equivalence (identical to the last bit) with the CPU requires that the compiler does not fuse a·b + c into one
//! rounding: NVRTC `fmad = false` (and `-ffp-contract=off` for hipRTC).

#[cfg(not(any(feature = "hip", feature = "emulate")))]
pub use cuda::*;
#[cfg(feature = "hip")]
pub use hip::*;
// the processor standing in for the GPU, to check kernels without a card (development only)
#[cfg(all(feature = "emulate", not(feature = "hip")))]
pub use crate::emulate::*;

#[cfg(not(any(feature = "hip", feature = "emulate")))]
mod cuda {
    pub use cudarc::driver::{CudaContext, CudaEvent, CudaFunction, CudaSlice, CudaStream, CudaView, CudaViewMut, DevicePtr, DevicePtrMut, DriverError, LaunchConfig, PinnedHostSlice, PushKernelArg};
    use cudarc::nvrtc::{compile_ptx_with_opts, CompileOptions};
    use std::sync::Arc;

    /// The backend's name, for messages and the device table.
    pub const BACKEND: &str = "CUDA";

    /// True if a device can be opened (false without driver or device).
    pub fn available() -> bool {
        std::panic::catch_unwind(|| CudaContext::new(0).is_ok()).unwrap_or(false)
    }

    /// How many cards the machine has (0 without a driver).
    pub fn card_count() -> usize {
        // (without a driver the first use of the library panics, which here is only an answer)
        static COUNT: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
        *COUNT.get_or_init(|| {
            let hook = std::panic::take_hook();
            std::panic::set_hook(Box::new(|_| {}));
            let count = std::panic::catch_unwind(|| CudaContext::device_count().map_or(0, |n| n as usize)).unwrap_or(0);
            std::panic::set_hook(hook);
            count
        })
    }

    /// A card's number and name.
    pub fn card_name(ctx: &CudaContext) -> (usize, String) {
        (ctx.ordinal(), ctx.name().unwrap_or_else(|_| "unknown card".into()))
    }

    /// Card `ordinal` for a run on several cards ([`crate::multi`]). An error without a driver too, where `cudarc` would panic.
    pub fn open_card(ordinal: usize) -> Result<Arc<CudaContext>, DriverError> {
        // sound: it only tries to open the library
        if !unsafe { cudarc::driver::sys::is_culib_present() } {
            return Err(DriverError(cudarc::driver::sys::cudaError_enum::CUDA_ERROR_NO_DEVICE));
        }
        CudaContext::new(ordinal)
    }

    /// Lets card `a` read and write the memory of card `b` without the processor, if there is a way between them (NVLink, or a PCIe path the
    /// driver allows; no GeForce of the 40 series has one). Else why not: then the driver sends every copy through the processor's memory,
    /// the same values, slower. So a refusal is no error. `refuse`: the driver is asked for what it must refuse, to try that.
    pub fn reach(a: &CudaContext, b: &CudaContext, refuse: bool) -> Result<(), String> {
        use cudarc::driver::sys::{
            cuCtxEnablePeerAccess, cuDeviceCanAccessPeer, cuDeviceGetMemPool, cuMemPoolSetAccess, cudaError_enum::CUDA_ERROR_PEER_ACCESS_ALREADY_ENABLED,
            CUmemAccessDesc, CUmemAccess_flags, CUmemLocation, CUmemLocationType,
        };
        let refused = |e: DriverError| format!("the driver refused direct copies ({e:?})");
        let mut can = 0;
        a.bind_to_thread().map_err(refused)?;
        // sound: both contexts live; the first call only asks, the second changes what the bound context may reach
        unsafe { cuDeviceCanAccessPeer(&mut can, a.cu_device(), b.cu_device()) }.result().map_err(refused)?;
        if can == 0 {
            return Err("the driver knows no direct way between them".into());
        }
        // (no context can be made to reach itself)
        let other = if refuse { a } else { b };
        match unsafe { cuCtxEnablePeerAccess(other.cu_ctx(), 0) }.result() {
            Err(e) if e.0 != CUDA_ERROR_PEER_ACCESS_ALREADY_ENABLED => return Err(refused(e)),
            _ => {}
        }
        // `cudarc` takes its memory from the card's pool, which the call above does not cover: without this the driver sends copies between
        // two pools through the processor's memory and says nothing.
        let mut pool = std::ptr::null_mut();
        let to = CUmemAccessDesc {
            location: CUmemLocation { type_: CUmemLocationType::CU_MEM_LOCATION_TYPE_DEVICE, id: a.cu_device() },
            flags: CUmemAccess_flags::CU_MEM_ACCESS_FLAGS_PROT_READWRITE,
        };
        // sound: the pool belongs to `b`'s card and lives as long as the driver; the description is read during the call only
        unsafe {
            cuDeviceGetMemPool(&mut pool, b.cu_device()).result().map_err(refused)?;
            cuMemPoolSetAccess(pool, &to, 1).result().map_err(refused)
        }
    }

    /// A second stream for the copies to this card. With it `cudarc` would order every use of a buffer against every other,
    /// also of parts that have nothing to do with each other (the mail: a kernel would wait for copies into other slots), so its
    /// tracking is switched off, for buffers made from now on: the callers' events order the streams.
    pub fn copy_stream(ctx: &Arc<CudaContext>) -> Result<Arc<CudaStream>, DriverError> {
        // sound: `multi` waits for both streams before it frees or resizes what a copy uses, and `route::Mail` holds the events
        unsafe { ctx.disable_event_tracking() };
        ctx.new_stream()
    }

    /// `n` values of `from` to the front of page-locked memory, in the order of `stream`; an event recorded after it says when.
    pub fn download_part(stream: &Arc<CudaStream>, from: &CudaView<f64>, to: &mut PinnedHostSlice<f64>, n: usize) -> Result<(), DriverError> {
        assert!(n <= from.len());
        stream.context().bind_to_thread()?;
        let (from, _guard) = from.device_ptr(stream);
        // sound: `multi::link` neither touches nor frees the buffer before the event
        unsafe { cudarc::driver::result::memcpy_dtoh_async(&mut to.as_mut_slice()?[..n], from, stream.cu_stream()) }
    }

    /// The reverse.
    pub fn upload_part(stream: &Arc<CudaStream>, from: &mut PinnedHostSlice<f64>, n: usize, to: &mut CudaViewMut<f64>) -> Result<(), DriverError> {
        assert!(n <= to.len());
        stream.context().bind_to_thread()?;
        let (to, _guard) = to.device_ptr_mut(stream);
        unsafe { cudarc::driver::result::memcpy_htod_async(to, &from.as_mut_slice()?[..n], stream.cu_stream()) }
    }

    /// Page-locked memory that no copy uses any more (the caller has waited for its event).
    pub fn settled(p: &mut PinnedHostSlice<f64>) -> Result<&mut [f64], DriverError> {
        p.as_mut_slice()
    }

    /// Architectures NVRTC versions know, newest first (the fallback for a card newer than NVRTC).
    const KNOWN_ARCHS: [i32; 12] = [120, 100, 90, 89, 87, 86, 80, 75, 70, 61, 60, 52];

    /// The architectures to compile for, in the order in which they are tried. The driver translates a program made for
    /// an older architecture for the card when it loads it (PTX is forward compatible).
    ///
    /// The card's own comes first. An NVRTC older than the card refuses it, and then the newest older one that it accepts is used.
    ///
    /// Blackwell cards (100 and above) get the program of an RTX 40 card instead. For their own architecture NVRTC 12.8, 12.9 and
    /// 13.0 compile `mh_faces` (mhd.cu) wrongly: the fluxes of momentum and energy at the faces of a magnetised star had other
    /// values than on the processor and on every other card (RTX 5080, 30 December 2026).
    fn targets(own: i32) -> Vec<i32> {
        let mut archs = if own >= 100 { vec![89, own] } else { vec![own] };
        archs.extend(KNOWN_ARCHS.iter().copied().filter(|&a| a < own && !(own >= 100 && a == 89)));
        archs
    }

    /// What is said when the driver does not load a program; an NVRTC newer than the driver is the case that a user can put right.
    pub(super) fn refused(e: &str) -> String {
        if e.contains("UNSUPPORTED_PTX_VERSION") {
            return format!("load: the NVRTC library is newer than the NVIDIA driver, which refuses its programs: use an NVRTC no newer than the CUDA version that nvidia-smi shows, or update the driver ({e})");
        }
        format!("load: {e}")
    }

    /// Compile kernel source for the device of `ctx`, without fused multiply-add, and load the named
    /// functions.
    pub fn compile(ctx: &Arc<CudaContext>, src: &str, names: &[&str]) -> Result<Vec<CudaFunction>, String> {
        let (major, minor) = (
            ctx.attribute(cudarc::driver::sys::CUdevice_attribute::CU_DEVICE_ATTRIBUTE_COMPUTE_CAPABILITY_MAJOR).map_err(|e| format!("{e:?}"))?,
            ctx.attribute(cudarc::driver::sys::CUdevice_attribute::CU_DEVICE_ATTRIBUTE_COMPUTE_CAPABILITY_MINOR).map_err(|e| format!("{e:?}"))?,
        );
        let own = major * 10 + minor;
        let mut first_err = None;
        let mut ptx = None;
        for a in targets(own) {
            // (compute_: the text alone. For sm_ the compiler makes the same text and then machine code too, which takes as long and is not
            // used: the driver makes its own from the text)
            let arch: &'static str = Box::leak(format!("compute_{a}").into_boxed_str());
            let opts = CompileOptions { arch: Some(arch), fmad: Some(false), ..Default::default() };
            match compile_ptx_with_opts(src, opts) {
                Ok(p) => {
                    if a != targets(own)[0] {
                        eprintln!("NVRTC does not know sm_{own}; compiled for {arch}, translated by the driver");
                    }
                    ptx = Some(p);
                    break;
                }
                Err(e) => {
                    let msg = format!("{e:?}");
                    let arch_problem = msg.contains("architecture") || msg.contains("arch");
                    first_err.get_or_insert(msg);
                    if !arch_problem {
                        break;
                    }
                }
            }
        }
        let ptx = ptx.ok_or_else(|| format!("NVRTC: {}", first_err.unwrap_or_default()))?;
        let module = ctx.load_module(ptx).map_err(|e| refused(&format!("{e:?}")))?;
        names.iter().map(|n| module.load_function(n).map_err(|e| format!("{n}: {e:?}"))).collect()
    }

    #[test]
    fn a_blackwell_card_gets_the_program_of_an_rtx_40_card() {
        assert_eq!(targets(120)[..3], [89, 120, 100]);
        assert_eq!(targets(120).iter().filter(|&&a| a == 89).count(), 1);
        assert_eq!(targets(100)[..3], [89, 100, 90]);
        assert_eq!(targets(89)[..2], [89, 87]);
        assert_eq!(targets(80)[..2], [80, 75]);
    }

    #[test]
    fn a_library_newer_than_the_driver_is_named() {
        let said = refused("DriverError(CUDA_ERROR_UNSUPPORTED_PTX_VERSION, \"the provided PTX was compiled with an unsupported toolchain.\")");
        assert!(said.contains("newer than the NVIDIA driver") && said.contains("nvidia-smi") && said.contains("UNSUPPORTED_PTX_VERSION"), "{said}");
        assert_eq!(refused("DriverError(CUDA_ERROR_OUT_OF_MEMORY)"), "load: DriverError(CUDA_ERROR_OUT_OF_MEMORY)");
    }
}

#[cfg(feature = "hip")]
mod hip {
    pub use crate::hip::*;
    use std::sync::Arc;

    /// The cards a run can use: this backend opens the first only.
    pub fn card_count() -> usize {
        available() as usize
    }

    /// A card's number and name.
    pub fn card_name(_ctx: &CudaContext) -> (usize, String) {
        (0, "AMD card".into())
    }

    /// Card `ordinal` for a run on several cards ([`crate::multi`]): the first only, since this backend's copies and
    /// events know one card.
    pub fn open_card(ordinal: usize) -> Result<Arc<CudaContext>, DriverError> {
        if ordinal > 0 {
            return Err(DriverError(format!("card {ordinal}: runs on several cards are not available with HIP")));
        }
        CudaContext::new(ordinal)
    }

    /// Whether card `a` reaches the memory of card `b` by itself: a run with HIP has one card.
    pub fn reach(_a: &CudaContext, _b: &CudaContext, _refuse: bool) -> Result<(), String> {
        Err("not available with HIP".into())
    }

    /// The stream for copies from other cards: of one card there are none, so its only stream.
    pub fn copy_stream(ctx: &Arc<CudaContext>) -> Result<Arc<CudaStream>, DriverError> {
        ctx.new_stream()
    }

    /// `n` values of `from` to the front of page-locked memory; done on return.
    pub fn download_part(stream: &Arc<CudaStream>, from: &CudaView<f64>, to: &mut PinnedHostSlice<f64>, n: usize) -> Result<(), DriverError> {
        stream.memcpy_dtoh(from, &mut to.settled()[..n])
    }

    /// The reverse; done on return.
    pub fn upload_part(stream: &Arc<CudaStream>, from: &mut PinnedHostSlice<f64>, n: usize, to: &mut CudaViewMut<f64>) -> Result<(), DriverError> {
        stream.memcpy_htod(&from.settled()[..n], to)
    }

    /// Page-locked memory that no copy uses (every copy here is done on return).
    pub fn settled(p: &mut PinnedHostSlice<f64>) -> Result<&mut [f64], DriverError> {
        Ok(p.settled())
    }

    /// The options every kernel is compiled with: no fused multiply-add (`-ffp-contract=off`, as NVRTC's
    /// fmad = false), and every function inlined: a separate function with the arrays of a point on its stack gave wrong
    /// values without an error on an RX 9070 XT (12 December 2026), and the compiler decides anew with every change of
    /// a kernel which functions it leaves separate.
    pub fn options(arch: Option<&str>) -> Vec<String> {
        let mut opts: Vec<String> = ["-O3", "-ffp-contract=off", "-mllvm", "-amdgpu-function-calls=false"].map(String::from).to_vec();
        opts.extend(arch.map(|a| format!("--offload-arch={a}")));
        opts
    }

    /// Compile kernel source with hipRTC for the device of `ctx`, without fused multiply-add ([`options`]), and
    /// load the named functions. The target is the current device's; `ROEMER_HIP_ARCH` (e.g. gfx1201) sets it explicitly.
    pub fn compile(ctx: &Arc<CudaContext>, src: &str, names: &[&str]) -> Result<Vec<CudaFunction>, String> {
        let arch = std::env::var("ROEMER_HIP_ARCH").ok();
        ctx.compile(src, names, &options(arch.as_deref())).map_err(|e| format!("{e:?}"))
    }
}
