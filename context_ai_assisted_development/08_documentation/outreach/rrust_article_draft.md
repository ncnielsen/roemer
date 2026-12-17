# Draft for r/rust (route B, rule 7: a text post centred on a Rust problem, the project as context)

For the Author to rewrite in his own voice; every technical claim below is checked against the code (file paths in
brackets, not for the post). Post at the earliest a week after the last self-promotion submission.

**Title:** Making CUDA and HIP kernels give bit-for-bit the same results as my Rust code on the CPU: what it took

---

I've been writing numerical-relativity software in Rust (it evolves Einstein's equations: black holes, neutron stars,
gravitational waves). Early on I set myself one rule: a run on a graphics card must give exactly the same numbers as
the same run on the processor, every value, to the last bit. Not "agrees to 1e-12", identical. The reason is practical:
when a simulation goes wrong after three days, I want to know it's the physics or my code, not the hardware, and I want
to debug on the laptop what failed on the GPU. Here is what it took, in case it's useful to anyone mixing Rust with GPU
kernels.

**1. No fused multiply-add, anywhere.** A fused a·b + c rounds once; a separate multiply and add round twice. The
results differ in the last bit, and over millions of steps that grows. Rust helps here: rustc never contracts `a * b + c`
into an FMA on its own (you only get one if you call `mul_add`), so the CPU side is already "two roundings". The GPU
compilers do contract by default, so the kernels are compiled with that switched off: NVRTC's `fmad = false`, and
`-ffp-contract=off` for AMD's hipRTC. [gpu/src/device.rs]

**2. Only operations that are correctly rounded everywhere.** IEEE 754 guarantees +, −, ×, ÷ and √ to be correctly
rounded, so they agree on any hardware. Transcendental functions don't: CUDA's `exp` and glibc's `exp` can differ in
the last bit. The evolution equations are written so they don't need any (the slicing condition, for example, is the
form without a logarithm). Where a function is unavoidable, in the nuclear equation of state, I wrote `ln` and `exp`
myself, with the same operations in Rust and in the kernel (an fdlibm-style argument reduction with ln 2 split in two),
so both sides compute exactly the same thing. [solver/src/eos.rs, gpu/src/eos.cu]

**3. The same order of operations.** Floating-point addition isn't associative, so every kernel does the Rust code's
operations in the same order, term by term. That's mostly discipline: the kernels are written next to the Rust
functions they mirror, and every test compares every value.

**4. Reductions in a fixed order, on both sides.** This was the subtle one. A parallel sum (on the GPU, or with rayon on
the CPU) adds in an order that depends on scheduling, so it isn't reproducible even on the same machine. The fix:
a fixed decomposition that both sides follow. For the dot products of the elliptic solver, 65,536 partial sums, thread
k visiting the points k, k + K, k + 2K, … in order; the partials are copied back and added on the host by the same Rust
function the CPU path uses. With that, a solve gives the same bits on any number of threads and on the card.
[solver/src/poisson.rs, gpu/src/poisson.rs]

**5. Kernels compiled at run time.** The kernels are CUDA C source strings in the Rust crate, compiled at start-up for
whatever card is found (NVRTC through the `cudarc` crate; hipRTC for AMD, same source). So building the crate needs no
CUDA toolkit, and one binary runs on any NVIDIA or AMD card. The test suite has now run on 33 card models, from
consumer to data-centre, with identical results.

**6. Testing GPU code on a machine without a GPU.** Most of the development happens on a laptop without a suitable
card, and I didn't want GPU bugs to wait for the GPU machine. So there's a Cargo feature, `emulate`, that compiles the
very same kernel source as C++ with `g++ -ffp-contract=off` (a small header maps `__global__`, `blockIdx`, atomics and
so on), generates a launcher for each kernel from its parameter list, and runs the blocks on the CPU with OpenMP.
Everything else (the Rust host code, buffers, launch order) is the real code. A GPU test that passes under `emulate`
has checked the kernels' arithmetic and the host code's sequence against the CPU's Rust, bit for bit. [gpu/src/emulate.rs]

What it can't check: the device compilers themselves, and races that only real parallel threads expose. That bit me
once: two out-of-core tests passed under emulation and failed on the card, because a copy from pinned host memory
wasn't synchronised. So emulation is the first gate, and the real card is the second, before every release.

**What it costs.** Some performance (no FMA; fixed-order reductions are slower than atomics), and care. What it gives:
a GPU result is a CPU result, so "it fails on the GPU" becomes "it fails", debuggable with ordinary tools; a resumed
run equals an uninterrupted one; and a run on a rented data-centre card can be checked, value for value, on a home
graphics card.

**Limits, honestly:** across operating systems the results agree only to round-off, because the system's maths library
can round `sin` or `exp` differently in the initial data; and with several CPU threads a few CPU-side measurements
change in the last digits (the GPU path doesn't depend on the thread count).

The software is called Roemer (MIT OR Apache-2.0): https://github.com/ncnielsen/roemer — the GPU crate is
`numerical-relativity-gpu`. I'd be glad to hear how others handle reproducibility between Rust and GPU code, and whether
there are better ways than these.

---

## Notes for the Author
- Rule 7: this post is centred on a Rust/GPU problem and how it was solved, which the rules call "always welcome".
- Rule 6 (AI-looking content): rewrite in your own words and voice; shorten freely. The numbered list can become prose.
- Facts checked: FMA off (device.rs), own ln/exp (eos.rs/eos.cu), fixed-order dot products (poisson.rs), runtime
  compilation via cudarc/NVRTC and hipRTC, emulate feature (emulate.rs), 33 card models (website), the pinned-copy
  lesson (15–16 Dec, GR18/GR19), cross-OS and thread-count limits (Verification page).
- One caveat if asked: the linear (weak-field) code's map to Z4c variables uses `pow`, which agrees only to round-off;
  the evolution itself is bit for bit.
