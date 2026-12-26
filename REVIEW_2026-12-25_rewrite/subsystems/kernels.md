# Kernels (GPU kernels beside their Rust twins)

> **Nothing here is approved.** Ask the Author before you change anything because of this page (rule zero, `../00_START_HERE.md`).
> This is the full report of one review pass. Where it differs from `../02_findings.md`, that file is right: it holds the state after the second look.
> Paths: `<REPO>` = a checkout of 0.15.0 (tag `v0.15.0`; the review was made on the commit before it, with the same program code). "Main" in this report means 0.14.0.
> `evidence/` = the folder beside `subsystems/`. Severities here are the reviewer's own.

Prefix KRN. Paths are relative to `<REPO>` (commit 343083a0); probes lie in `evidence/kernels/` of the review folder. No graphics card here: "emulated kernel" means the project's own feature `emulate` (g++).

**In brief.** Six findings: one high (harmonic runs on a card under Windows), one medium (zero as an option), four low. The Z4c and harmonic point kernels were shown to be the same operations as the Rust text, for all numbers. A prototype writes that physics once: same bits, and 3 to 7 times faster on the processor for Z4c.

## Read

- **In full, beside the Rust twin:** `gpu/src/z4c.cu`, `algebraic.cu`, `band.cu`, `refine.cu`, `poisson.cu`, `superradiance.cu`, `linear.cu`, `fluid.cu`, `fluid_cells.cu`, `fluid_fallen.cu`, `multi/{block,star,star_fluid,periodic}.cu`; `gpu/src/{device,hip,emulate,algebraic}.rs`; `gpu/src/lib.rs` 1-2300; `gpu/src/fluid.rs` 1-330. Twins: `solver/src/spacetime/{z4c.rs 1-1200, z4c_grid.rs 560-1480, boundary.rs 1-330, damping.rs, dissipation_weight.rs, algebraic.rs}`, `solver/src/hydro/{fluid3d.rs 1-1000, fluid_scheme.rs}`.
- **In part (index types and library functions only):** `gh.cu`, `sgb.cu`, `cosmology.cu`, `m1.cu`, `leakage.cu`, `mhd.cu`, `eos.cu`.
- **Not read:** the Rust twins of those seven, `hydro/fluid_cells.rs`, and the launch sites in `fluid_tree.rs`, `refine_tree.rs`, `gh.rs`, `m1.rs`, `multi/*.rs`.

## Findings

### KRN-1. On Windows, generalized harmonic and sGB runs on a card with refinement or excision compute wrong numbers without a message: the kernels read the host's 64-bit index lists as 32-bit `long`

- **Severity:** high (two experimental systems, one operating system, but silent and wrong everywhere in the domain).
- **Evidence:** RUN in emulation (`evidence/kernels/long32`), no Windows machine here. NVIDIA's NVRTC User Guide 12.1.1, section "Integer Size": Windows has the LLP64 sizes, `long` = 32 bits, and NVRTC follows the operating system (https://docs.nvidia.com/cuda/archive/12.1.1/pdf/NVRTC_User_Guide.pdf, read in a search engine's extract; the site itself cannot be opened from here).
- **Where:** `gpu/src/gh.cu:366, 381, 396, 409, 410, 420` (`const long*` arguments: excision refill, band interpolation, restriction, copied right-hand sides); the host uploads `i64`: `gpu/src/gh.rs:82-108, 290-299, 323-358`. **Also on main:** yes, the same six places.
- **What happens:** input: a harmonic tree of three levels (17^3 points each, a smooth pulse, 2 steps), on the processor and on the emulated card. Expected: 0 values differ. Kernels as they are (`long` 64 bits): 0 of 117,912 values differ on each level. The same kernels with `long` replaced by a 32-bit integer in `gh.cu` (48 places), as NVRTC takes it on Windows: the steps return `Ok(())`, and 63,410 / 98,260 / 98,260 of 117,912 values differ on levels 0 / 1 / 2, by up to 0.27. The kernel takes the low and the high half of each index for two indices (the high half is 0, so nothing is read out of bounds and nothing stops). Excision lists and sGB use the same kernels and lists (READ).
- **Why it matters:** the repository offers a Windows test for CUDA cards (`gpu/test_on_windows.ps1`). The changelog says it was run at 0.2.0; the harmonic kernels came with 0.11. The project's own tests `gh2` and `gh3` would show it there. No other kernel takes a list of `long` and no structure passed to a kernel holds one, so Z4c, fluid and neutrino runs do not have this fault.
- **Second effect, READ:** every flat index in the kernels is computed in `long`. With 32 bits it overflows once an array has more than 2^31 numbers: 22 fields from n = 461 (34.5 GB for a low-storage run), 33 fields from n = 403. Only the largest cards reach this, and nothing refuses it.
- **Proposed change:** one type for the kernels, `typedef long long Index;`, in place of `long` in all `.cu` files, and a test that no kernel text contains a bare `long`. Code only: on Linux the width, the numbers and the speed stay. Until then refuse the two systems on a card on Windows. Effort S. New.

### KRN-2. `Some(0.0)` in the atmosphere's options means zero on the processor and "not given" on the card

- **Severity:** medium (library users only; silent).
- **Evidence:** RUN (`evidence/kernels/susp`, one step of `Fluid3d` beside the emulated `GpuFluid`, 13^3 points; one cell without a normal recovery: D = 5e-7, S_x = 10 (tau + D), tau = 0.02 D in the first two rows, D = 1e-3 and tau = 1e-17 or 1e-7 in the others).
- **Where:** `Atmosphere::gpu_params` writes -1 for "not given" (`solver/src/hydro/fluid3d.rs`, line 221), but the kernels test `> 0.0`: `gpu/src/fluid.cu:233, 240, 241, 267`, `gpu/src/mhd.cu:433-435`. **Also on main:** yes.
- **What happens** (expected: the same on both; without these options 0 of 2,197 cells differ):

| option | processor | card |
|---|---|---|
| `reset_below: Some(0.0)` | keeps the cell: rho = 4.99e-8, v_x = 0.995 | resets it to the atmosphere: rho = 1e-10, v = 0 |
| `reset_below` and `cold_below: Some(0.0)` | stops: "con2prim did not converge" | goes on, cell reset |
| `pressure_floor: Some(0.0)` | goes on, p = 1.00e-17 | stops: "con2prim failed inside the matter" |
| `profile: Some((0.0, 1.0))` | stops: "con2prim did not converge" | goes on with a uniform atmosphere |

- **Why it matters:** the fields are public, and 0 is the natural way to write "no floor". Nothing in the repository writes such a zero, and run files cannot reach it: they refuse values that are not positive (`solver/src/run/runfile.rs:1200-1246`).
- **Proposed change:** test `>= 0.0` in the kernels (only -1 means "not given") and give the profile its own flag; add the four rows to `gpu_atmosphere_options_match_cpu`. Code only, no digest changes. Effort S. New.

### KRN-3. The MC limiter hides a NaN of the left neighbour on the card and passes it on on the processor

- **Severity:** low (only after a NaN exists).
- **Evidence:** RUN (`evidence/kernels/susp`): `mc(NaN, 1, 2)`: expected NaN as on the processor; the kernel gives -2.0. `mc(1, 2, NaN)` is 2.0 on both, so both hide a NaN of the right neighbour. That the runs then end differently is only READ.
- **Where:** `gpu/src/fluid.cu:417` (`dl > 0.0 ? 1.0 : -1.0`), Rust `dl.signum()` in `solver/src/hydro/fluid_scheme.rs` (`mc`). **Also on main:** yes.
- **Proposed change:** `dl > 0.0 ? 1.0 : dl < 0.0 ? -1.0 : dl`. Better, on both sides: return NaN when `dl * dr` is NaN. No finite number changes. Effort S. New.

### KRN-4. A failed recovery at point 2^31 - 1 or beyond is not noticed, or named at a wrong point

- **Severity:** low (no card holds such a grid today).
- **Evidence:** RUN (`evidence/kernels/susp`, the kernel's own function called with chosen points). Input 2147483646: read back as that point. Input 2147483647 or 2147483648: expected that point, actual "no failure". Input 4294967296: expected that point, actual point 0.
- **Where:** `gpu/src/fluid.cu:769` (`(int)(0x7fffffffL - p)`), host `gpu/src/fluid.rs:24`. **Also on main:** yes. A uniform fluid grid reaches it at n = 1,291, which needs more than 1 TB.
- **Proposed change:** refuse more than 2^31 - 2 points in one launch where the grid is made. Effort S. Related: C-8 (the flag word).

### KRN-5. `pow` in the linear code's Z4c image is the one library function whose last bit card and processor need not share

- **Severity:** low.
- **Evidence:** READ, and one MEASURED fact: the C library's `pow(x, -1/3)` differs from the correctly rounded number for 22 of 20,000 random x in 0.9 to 1.1. Two libraries that are not correctly rounded cannot agree for every x. Not shown on a card; in emulation both sides use the same library, so no test here can see it.
- **Where:** `gpu/src/linear.cu:168`; Rust `powf` in `from_adm` (`solver/src/spacetime/z4c.rs`, about line 104). **Also on main:** yes. All other kernels use only operations with one right answer (`sqrt`, `floor`, `round`) or the project's own logarithm and exponential. It enters what a linear run writes out (Weyl scalars), not its evolution.
- **What would happen:** input: a linear run's metric on a card and on the processor; expected: the same bits; actual: unknown until a card has run it on many points.
- **Proposed change:** the project's own power function on both sides (`eos_pow`, `gpu/src/eos.cu:78`, and its Rust twin). That changes last bits of linear runs' output, so golden digests need the author's agreement; or say in the documentation that this output is equal to rounding only. Effort S. New.

### KRN-6. A deliberate mistake for a test stands in a production kernel

- **Severity:** low. **Evidence:** READ. **Where:** `gpu/src/multi/periodic.cu:38-49` (`LAPSE_FIRST`). **Also on main:** no.
- It is off unless a test defines the macro. The harness could make the mistake by replacing text, as this review does. Effort S.

## Checked and found right

- **The Z4c kernel is the Rust text, for all numbers (RUN, `probe-kernels-onesource tape`).** `z4c_rhs_point` of `gpu/src/z4c.cu` was compiled with a number type that remembers how each result was made. All 768 combinations of the options (4 formulations, 3 lapse and 4 shift conditions, kappa1/alpha, sqrt(chi) weight, shift-weighted dissipation, Ricci from the metric), each with all 27 patterns of the shift's signs and chi above or not above zero: **912,384 of 912,384 results come from the same operations in the same order as in the Rust text.** (a + b and b + a count as the same, and so do x and 1 x.) Vacuum, interior points. The Rust text is the prototype's: `z4c.rs` converted by script, and the loop body of `Z4cGrid::rhs_with_floor` written again by hand; that text gives the library's bits for the five parameter sets below, not tested bit by bit for all 768. Control: with two terms of the dissipation stencil exchanged, which changes last bits only, 1,188 of 1,188 results are reported.
- **The harmonic point kernel `gh_rhs_point` too:** 24 of 24 results, for the harmonic gauge and for the damped wave gauge.
- **Found equal by reading:** stencils, Sommerfeld and NewRad boundaries, RK4 and low-storage updates, algebraic constraints, Weyl scalars at a point; `fluid.cu` beside `fluid3d.rs` and `fluid_scheme.rs` except KRN-2 and KRN-3.
- **Suspicions refuted by reading:** a tabulated equation of state never reaches the uniform kernels (`gpu/src/fluid.rs:119-121` refuses it); the external source cannot differ by the sign of zero (`gpu/src/fluid.rs:55-61`); the sign of zero of `fmin`/`fmax` does not survive in the fluid flux.
- **Index width on Linux (READ):** all flat indices are 64-bit. The first limits are the 32-bit point notes: `fl_note_failure` n <= 1,290 (KRN-4), `fc_faces` and `star_face_sums` 894 cells a side. A card of 192 GB holds Z4c up to n = 817, so no run on one card reaches them.
- **Out of bounds (RUN, small sample):** the uniform fluid's kernels, compiled with the address and undefined-behaviour checkers, gave 0 reports on the runs of KRN-2, and so did the harmonic kernels in the project's test `gh2_excised_black_hole_bit_for_bit`; a control kernel that reads one number too far is reported.

## Tests: what they would not catch

- They compare numbers on chosen states. A difference that needs a zero option (KRN-2), a NaN (KRN-3) or a zero of the other sign stays unseen. The comparison of operations sees a last bit or a sign of zero without the state that shows it; a zero option or a NaN it sees only when an example takes that branch.
- Emulation uses the processor's mathematical library and 64-bit `long`, so it cannot show KRN-1 or KRN-5. Only a card, or Windows, can.
- Races and wrong `__restrict__` promises: the emulator runs the threads of a block one after the other, so a passing emulated test says nothing about them.

## The one-source prototype

Folder `evidence/kernels/onesource/`. The physics is written once in Rust over a scalar type `R: Real`; the same text runs as `f64`, as 4 or 8 lanes, and on a **recording** type whose operations are printed as C (or as Rust with intrinsics).

**What was converted (by script, `convert.py`).** 479 lines of the project's source as they stand: `full`, `det`, `inverse`, `advect_upwind4`, `ricci_conformal`, `z4c_rhs_with_floor`, `z4_sc_rhs_with` (`solver/src/spacetime/z4c.rs`), `Damping::split` (`damping.rs`) and the structs `Z4cMatter`, `Z4cDerivs`. That is the whole pointwise right-hand side of Z4c, CCZ4, Z4cc and BSSN with every gauge.

**The rules** (number of places): float literals become `R::c(..)` (184); `f64` becomes `R` (95); `PI` becomes `R::c(PI)` (8); functions get `<R: Real>` (8); struct types get `<R>` (8); `==` on an enum that holds numbers becomes `matches!` (6).

**By hand.** Seven one-line edits in the converted text: three for the one branch on a point's value (upwinding, `if beta >= 0.0` becomes `R::branch(beta.ge(0), || .., || ..)`), four because `z4_sc_rhs_with` takes its scheme constant `s` (0 or 1) as an `f64` and compares it. Written anew: the trait and its instances (`real.rs`), the point function around it (`point.rs`: stencils, upwinding, dissipation, the body of the loop of `Z4cGrid::rhs_with_floor`), and the printer (`emit.rs`, `lanes.rs`).

**How equality was tested.** The reference is the library's own `Z4cGrid::rhs`. State: 43^3 points, a puncture-like chi and lapse (chi below its floor near the centre), every field with random parts, a shift of both signs that is zero in part of the box. Compared bit by bit at the 50,653 interior points, 22 fields each (1,114,366 values), for five parameter sets: Z4c with 1+log and Gamma driver; BSSN; CCZ4 with kappa1/alpha; Z4cc with harmonic lapse and shift, sqrt(chi) weight and shift-weighted dissipation; Z4c with all options. **RUN: 0 values differ, for f64, 4 lanes, 8 lanes and the recorded C (g++ -O1, -ffp-contract=off), in all five sets.** In the timing runs (n = 43 and 67) all twelve builds of the first set, C and Rust, SSE2, AVX2 and AVX-512, also differ in 0 values.

**Operations per point** (Z4c, 1+log, Gamma driver; stencils, advection and dissipation included):

| | loads | add/sub | mul | div | other | sum |
|---|---|---|---|---|---|---|
| as written | 2,029 | 3,447 | 3,744 | 350 | 314 | 9,884 |
| recorded, the same operation on the same numbers done once | 946 | 3,164 | 2,350 | 335 | 218 | 7,013 |

Sharing is exact: the same operation on the same operands gives the same bits, so half of the loads and 37 % of the multiplications go without touching a result.

**Emitted code:** 7,045 statements, 257 kB of C, compiled by g++ -O2 in 2.4 to 6.6 s.

**A second system: the generalized harmonic right-hand side at a point** (`convert_gh.py`, `src/gh.rs`; run with the argument `gh`). 248 lines of `solver/src/spacetime/gh/equations.rs`, the same rules (44 literals, 28 types, 6 functions), one new function in the trait (the project's logarithm) and **2 edits by hand** (branches on a parameter). 520 random points with zeros of both signs, 12,480 values, both gauges: 0 values differ between the library, the generic text, the hand-written kernel's text and the recorded C with 1, 4 and 8 lanes. Operations, harmonic gauge: 7,171 as written, 5,270 shared.

**How to run it again** (about two minutes; writes only into `evidence/kernels/tmp`):

```
cd evidence/kernels/onesource
python3 convert.py <work>/solver/src/spacetime src/physics.rs
CARGO_TARGET_DIR=<TARGET> cargo build --release --offline
export TMPDIR=evidence/kernels/tmp
<target_probe>/release/probe-kernels-onesource            # bits, five parameter sets
<target_probe>/release/probe-kernels-onesource time 67    # and the timings (a last argument 4: four threads)
<target_probe>/release/probe-kernels-onesource gh         # the second system: bits, operations, timings
<target_probe>/release/probe-kernels-onesource tape       # the Z4c kernel's operations beside the Rust text's
```

## Rewrite notes

1. **First step, without touching a result:** make the point functions generic over `R: Real` (Z4c: 479 lines, 7 edits by hand; harmonic: 248 lines, 2 edits) and add the comparison of operations as a test for each kernel. It needs g++ and no card, takes about 40 s for all 768 Z4c combinations, and turns "equal on these states" into "equal for all numbers on this branch".
2. **Second step, the processor's speed:** lanes from the recorded text (see Performance). Plain generic lanes with intrinsics were 3 to 4 times slower than `f64`, because closures do not inherit the processor feature: print flat code instead.
3. **Third step, kernels printed by the recorder:** only where a card shows that they are not slower. 364 values are alive at once in the best order found for Z4c, a card's thread has room for about 127; the compiler must recompute or store the rest. Not measured.
- **Trait:** `c, sqrt, abs, max, ln`, comparisons that give a mask, and `branch(mask, || a, || b)`. `min` is still missing. Options and other switches stay ordinary Rust values, so each combination gives its own flat text.
- **Hard:** recovery of the primitives and the M1 closure (loops that end by the data) and table look-ups (an index made from data) cannot be recorded as flat text. Keep them written twice, and compare the operations along each path: the number type of `evidence/kernels/tape.h` follows loops as they run. Failure notes (atomics), reductions and shared memory stay in the hand-written driver.
- **Only a generic driver is needed** for the kernels without physics: linear combinations of fields (`axpy_to`, `axpy_inplace`, `gh_stage`, `gh_final`, the low-storage updates), copies by a list (ghosts, excision refill, copied right-hand sides) and weighted sums by a list (bands, restriction, sampling).

## Performance

MEASURED on the processor of this machine (4 cores, x86-64 with AVX-512), 25 December 12:12, load about 3 of 4. n = 67, 226,981 interior points, Z4c with 1+log and Gamma driver, one thread, processor time per interior point in ns, 9 interleaved rounds (log: `evidence/kernels/onesource/timing_quiet.log`):

| build (all give the library's bits) | smallest | median | largest |
|---|---|---|---|
| library `Z4cGrid::rhs`, with boundary (boundary and allocation alone: 116) | 2703 | 2757 | 3224 |
| the library's own text of the loop under the project's release profile (fat LTO) | 2532 | **2591** | 4000 |
| the same, compiled for AVX2 | 2495 | 2555 | 4645 |
| generic text with `f64` | 3265 | 3340 | 5183 |
| recorded C, scalar, same memory order | 947 | **959** | 1268 |
| recorded C, 4 lanes AVX2, same memory order | 573 | **579** | 701 |
| recorded C, 4 lanes AVX2, field after field | 546 | 628 | 674 |
| recorded Rust with intrinsics, 4 lanes, same memory order | 746 | 756 | 937 |
| recorded Rust with intrinsics, 4 lanes, field after field | 438 | **450** | 518 |
| recorded C, 8 lanes AVX-512, field after field | 365 | **379** | 430 |

So on one core the recorded text is 2.7 times as fast without lanes, 4.5 times with four lanes in today's memory order, 6.8 times with eight. With four threads (time on the clock, other jobs on the machine, load 9 to 14) the ratios were 2.7, 5.5 and 6.3. In Rust alone, without a C compiler, four lanes give 3.4 times in today's memory order and 5.8 times field after field. AVX2 alone, without the recorded text, gains nothing. These are times of the right-hand side, not of a whole step.

Harmonic right-hand side at a point, ns, median of 11 rounds, machine at load 18 (processor time): library 906, generic `f64` 868, recorded C scalar 1,116, 4 lanes **381**, 8 lanes **273**; damped wave gauge 997, 956, 1,510, 474, 347. **Without lanes the recorded text is slower here** (the library's short loops are already good for the compiler); with lanes it gains a factor 2.1 to 3.3. The gain of Z4c without lanes is therefore not a general rule.

**Beside published numbers (READ, not measured here):** the project states 13 ns per point and right-hand side for Z4c on an RTX 4090. AthenaK reports 1.07 to 1.36 x 10^7 zone-cycles per second for Z4c on one A100 with four right-hand sides per cycle (https://arxiv.org/abs/2409.10383), that is 18 to 23 ns; its stencils are of sixth order, Roemer's of fourth. By counting, 7,700 operations per point as written at 13 ns are 0.6 x 10^12 per second, about half of that card's double precision, so the kernel has little left to win. Of the 335 divisions about 180 are divisions of derivatives by a power of h; a stored reciprocal would change last bits (golden digests) and is not proposed. No statement about a card in this report was measured.

## Not checked, open questions

- No graphics card and no Windows machine here: KRN-1, KRN-5 and all card speeds need one.
- `gh.cu` apart from its point function, `sgb.cu`, `cosmology.cu`, `m1.cu`, `leakage.cu`, `mhd.cu` and `eos.cu` were read for index types and library functions only, not line by line beside their Rust twins. KRN-2 shows that such differences exist in `mhd.cu` too.
- A library user's matter model on a periodic grid gets coordinates counted from the middle on the card (`gpu/src/z4c.cu:737-739`) and from the corner on the processor (`Z4cGrid::coord`). No built-in matter reads them. `GpuZ4c::for_grid_with` refuses a periodic grid; whether another way in lets such a model through was not tested.
- Races between threads and the promises of `__restrict__` were looked at only while reading; nothing was found.
- A history of defects from the two writings drifting apart was not made in full. Three in the changelog of 0.14: periodic grids outside cosmology used the radiative boundary on the card without a message (line 406); a user's matter model with six fields was evolved as Maxwell's on the card (line 409); magnetised runs went on over a spacetime that is not finite inside an excised sphere (line 392).
- `evidence/kernels/check_all.sh` runs 31 of the project's emulated tests with the address and undefined-behaviour checkers and 10 under valgrind (numbers never set). It was stopped after the first test because the machine was busy (142 s for one test).
