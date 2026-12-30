# Plan: one run on several GPUs in one machine (D50, D55)

Written 22 December 2026, on `feat/multi-gpu` from `release/0.13` (6a0249d). The design was accepted by the Author the same day (D56). The first use is
the performance numbers at 0.004 M due in January 2027.

How numbers are marked: **[measured]** from the repository's records, **[published]** with a source, **[model]** from
`plan_multi_gpu_model.py` (next to this file), **[assumed]** to be measured in the step named.

## In short

- **Every level must be spread over all cards.** Levels run one after another (Berger–Oliger), so handing whole boxes to cards
  gains at most 1.56× on the R1 binary before the boxes merge and nothing (1.0×) afterwards, on any number of cards. Boxes are therefore cut into blocks.
- **Blocks as large as possible.** S0 showed that small blocks are slow (48 points: 32 % slower than one box at 97³); the first choice of 48 was wrong. The planner minimises the predicted time (section 4h).
- **0.004 M does not need several cards** if it means the finest spacing: three more levels on R1 run on one RTX 4090 in about
  6 h. If it means 0.004 M everywhere R1 has M/32 (R1 refined 8 times), it needs 1.6–3 TB of card memory and about $2,100–2,300: not reasonable.
- Several cards pay from M/64 upwards: about 3.6–3.7× on four RTX 4090s, 7.3× on eight [model]. Small runs (R1 at M/32) do not scale.

## 1. Facts found

### What is on the card
- A vacuum tree is `GpuRefinedTree` (`gpu/src/refine_tree.rs:50`), one `GBox` (`:35`) per box, all on one stream; each box is a cube in one `GpuZ4c` (`gpu/src/lib.rs:733`).
- Buffers per box, in fields of its own size: state `u`, stage buffer `r`, `y0`, `acc` (`lib.rs:745-751`), `old`, `new` (`refine_tree.rs:38-39`); `older`
  has the **parent's** size, once per child (`:41`); one more double per point for the NewRad weights `w`, allocated for every box though only level 0 uses it (`lib.rs:917`).
  With 22 fields and parents about as large as their children: 7 × 22 + 1 = 155 doubles, **1240 bytes per point** (counted from the code, not measured on a card).
- The guide's "about 1 kB per point" (`docs/guide/src/gpu.md`) is a uniform grid. `roemer check`'s figure for vacuum runs is the processor's memory (`runner.rs:615`), not the card's.
- The out-of-core tiers (`gpu/src/tiers.rs`, `solver/src/run/residency.rs`) already know that work arrays live for one step and windows for one parent step, and pool
  them. Only the fluid tree uses them; vacuum trees do not take the key (`gpu.md:118`).

### Which kernels need which neighbours

| Kernel | Reads | Reach |
|---|---|---|
| `z4c_rk4_interior` (`z4c.cu:1159`) | stage state; `y0`, `acc` at the point | 3: dissipation (`:733`), upwind advection (`:70`); mixed derivatives ±2, ±2 (`:53`), so edges of the halo are needed, corners are not |
| `z4c_rk4_band`, level 0 only (`:1188`) | one-sided stencils up to 4 inwards (`d1_axis`, `:775`); with NewRad the interior right-hand side at the clamped neighbour (`face`, `:1147`) | within 4 points of the face |
| `rf_fill_band` (`refine.cu:29`) | parent's `old`, `new`, `older`, 4³ points each | parent points round the child's 3-point band |
| `rf_restrict` (`refine.cu:55`) | child's points at even indices, 6 from its faces (`mesh/refinement.rs:21`) | plain copy, one source per parent point |
| `rf_shift` (`refine.cu:74`) | the box's old state shifted by 2·c points; new layers 4³ from the parent | whole box |

- `z4c_rhs_point` (`z4c.cu:643`) already takes an x-offset and global indices (written for the slabs of `OutOfCoreZ4c`, `lib.rs:1319`, halo 3, `:1215`). y and z extents are still the box's `n`.
- Coordinates come from the global index and `n` (matter and the outer boundary): they must stay global in a block.
- `d2` recognises "same axis" by equal strides (`z4c.cu:55`). A block with its halo is at least 7 wide, so strides never coincide; an assertion belongs there.
- The kernels of `z4c.cu` and `refine.cu` use only + − × ÷, square root and absolute value: the same bits on every card that passed the survey. (The table equation of state uses exp and log.)

### Structure of a step
- Recursive (`advance`, `refine_tree.rs:285`): copy `old`; four RK stages, the band filled from the parent after each (`:269-281`); copy `new`; each child takes two half steps, then is
  restricted into its parent (`:303-312`). A child reads the parent's `old/new/older`, never its live `u`. So **siblings are independent** (they are run in turn today), and
  **levels are strictly sequential**: a parent waits for its children, children for their parent's step.
- The time step is fixed, `courant × spacing` (`vacuum_tree.rs:661`). There is **no global reduction on the card** in a vacuum run.
- Boxes of a level never overlap; two that would become one cube (`refinement_tree.rs:561`): R1's pairs of 45³ become one 97³, 5 times the points [model of `merge`].
- Moving boxes: on the card (`follow`, `refine_tree.rs:181`), except when boxes merge. Merging and regridding go through the processor (`:183`, `runner.rs:1063`); the new boxes are made while the old ones still exist.

### On the processor
- Horizon finder, constraints, ADM, waves, 3D output, checkpoints: all from the processor's tree. Every output downloads **the whole tree and every `older`** (`download_into`, `refine_tree.rs:233`).
- After every coarse step the shift of every box is downloaded to move two punctures (`download_shift`, `:403`).
- Checkpoint sections: `run/systems/tree.rs:17`, whole boxes; `[device]` is outside the identity (`identity.rs:16`), so a run may resume on another device.

### Devices
- Only device 0 is ever opened (`Gpu::new`, `lib.rs:179`; 8 call sites outside the tests).
- CUDA: `cudarc` 0.19.10 copies between contexts with `cuMemcpyPeerAsync` and waits for the source stream (`driver/safe/core.rs:1750`). The driver goes through host memory when the cards have no direct path.
- HIP (`gpu/src/hip.rs`): one stream, `new_stream` returns the same one (`:171`), events do nothing (`:458`), host copies block (`:428-444`), and `hipSetDevice` is called only when a
  context is made (`:150`): with two contexts, allocations would land on the last one opened.
- Emulator (`gpu/src/emulate.rs`): the ordinal is ignored (`:43`), any kernel can read any buffer, one global list of pending copies (`:93`).

### Speeds
- GP4 (right-hand side, 149³): RTX 4090 13.3, H100 SXM 4.6, A100 8.8 ns per point [measured, `gpu/devices.json`, `benchmarks/results/gpu_devices/`]. A whole fused RK4 step on the 4090: 185 ms, 14.0 ns per point and stage [measured, roadmap 3v-d].
- **In a tree the 4090 needs 22.5 ns per point and stage**, 1.6 times GP4's figure. From R1 in the release test (`benchmarks/regression/logs/release_0.12.0.log`): 6.6, 8.6, 14.2, 21.2 s per M with 0, 1, 2, 3 merged levels; the model gives 6.2, 8.6, 13.0, 21.6, and 3021 s of evolution against
  3043 s measured. A second check, the M/48 BSSN run on the 4090 (13 718 s): 18.2 ns. Band filling should explain 15–35 %; the rest is not explained. It is worth a profile before anything is rented (S0).
- H100: 3149 s (M/48) and 1381 s (M/38) of evolution give about 4.4–5.5 ns per point and stage; 5.2 is used. (Those runs used an older, smaller merged box; the range covers it.)
- 45³ boxes cost no more per point than 97³ boxes on the 4090 (the first row of the calibration): small kernels are not visibly slower at that size.
- **Launch overhead has never been measured here.** What exists: R1's evolution keeps the card at a median of 100 % and a mean of 90 % busy (roadmap 3v-c, closed for that reason). Published for empty kernels: about 3–7 µs
  ([forum](https://forums.developer.nvidia.com/t/cost-of-launching-a-kernel-function/18347/17)). 5 µs is assumed (S0).
- Downloads for observers: 289 s for 250 outputs of R1, about 1.2 GB/s: ordinary memory and transposing on the processor, far below PCIe.

## 2. The design

### Blocks

| | Whole boxes to cards | Boxes cut into blocks |
|---|---|---|
| R1, best speed-up on any number of cards [model] | 1.56, 1.28, 1.10, **1.00** (0–3 merged levels) | limited by overheads only |
| Memory | the largest box must fit one card | spread |
| New code | little | halo exchange, kernels with offsets |

**Decision: boxes cut into blocks; a small box is one block.** Siblings run at the same time, which is the part of the first column worth keeping.

- A block is a brick of a box. Each axis is cut into `k = max(1, round(n / b))` nearly equal pieces, `b` = target size. Every block keeps 3 halo points on each side; no block is thinner than 8 points (this keeps the outer boundary's
  stencils and its clamped neighbour inside the block that owns the band point).
- Cuts are fixed in the **box**, not in space. When a box moves, its blocks move with it; when boxes merge or a regrid changes them, the level's list of blocks is made again (D56).
- **Block size** (the choice of 48 is replaced by section 4h: S0 measured other costs than this table assumes). Cost per block and stage [model: 22.5 and 5.2 ns per point; three launches of 5 µs, assumed]:

| b | RTX 4090: stage, launches | H100: stage, launches | halo copies on one card (4090, H100) | memory with halo |
|---|---|---|---|---|
| 16 | 92 µs, 16 % | 21 µs, **70 %** | 3 %, 4 % | 2.60× |
| 24 | 311 µs, 5 % | 72 µs, 21 % | 2 %, 3 % | 1.95× |
| 32 | 737 µs, 2 % | 170 µs, 9 % | 1 %, 2 % | 1.67× |
| **48** | 2.5 ms, 0.6 % | 575 µs, 2.6 % | 1 %, 1 % | 1.42× |
| 64 | 5.9 ms, 0.3 % | 1.4 ms, 1 % | 1 %, 1 % | 1.31× |
| 96 | 20 ms, 0.1 % | 4.6 ms, 0.3 % | < 1 % | 1.20× |

- So D50's "many blocks, a queue for each card" has a price, and it sets a limit. In R1 the levels are 81³ to 97³: at 48 points that is **8 blocks per level**, not hundreds. "Far more blocks than cards" holds for the run as a whole,
  and per level only on large grids (193³: 64 blocks). The default is `b` = 48, reduced to 32 only when a level would have fewer blocks than cards.
- 27 blocks (3 per axis) on 8 cards means 4 on the fullest against 3.4 on average: 19 % lost. The choice of `k` therefore looks at the number of cards: the planner takes the `k` with the smallest predicted time (the table's formula).
- If S0 shows launches cost more than 5 % at 48, equal blocks of a level go into **one launch** (the thread index gives block and point). The arithmetic does not change. It is not built in advance.

### Halo: per stage, not per step
A halo of 12 once per step saves messages but computes the halo again: 1.74× the work at b = 48, 1.52× at 64, 1.32× at 96. A halo of 3 before each stage costs no work, and the volume sent is the same. **Decision: 3 points, exchanged after each of the four stages.**
(D50 says "every step"; this is every stage of it.)

### Ownership, and why the bits are the same
1. Every point has exactly one owner. Halo points are copies and are never computed.
2. The owner runs the present arithmetic, statement for statement, with the global index and the box's `n`. Only the address of a value changes, so the inputs of every operation are the same bits.
3. No operation sums over blocks: the update is local, restriction and moves copy one source, interpolation reads 4³ parent points in the present order from a copied patch.
4. Order between launches is set by data only: stage → band filling → halo copies → next stage; events hold it across cards. Which card ran first cannot enter a value.

Consequently the result does not depend on the number of cards, the block size or the assignment. What could break it: a stale or missing halo, a missing event, a wrong global index. The tests aim at these (section 4).
Fluids will add one case: refluxing sums over faces, so its order must be fixed by index. That belongs to the later fluid step.

### Copies
- **One copy plan** per level: a list of (source block, box of points, target block, box), found by intersecting index boxes. Halos, parent patches, restriction and moving boxes are all such lists. Everything for one pair of cards goes in one message: pack kernel, copy, unpack kernel.
- **Parent patches.** Each block that touches its box's band holds the parent points its interpolation reads. They are sent once per parent step (`old`, `new`) instead of keeping whole copies; `older` is the previous `old`, kept whole by the parent, because a box that moves within its parent reads other points of it.
- **Between cards:** the interface is "copy from card a to card b"; the driver chooses the path. GeForce cards of the 40 series have no direct path ([published](https://www.tomshardware.com/uk/news/nvidia-confirms-geforce-cards-lack-p2p-support)): the driver stages through host memory. Measured on RTX 4090s, PCIe 4 x16:
  22 GB/s one way, 31 GB/s both ways together ([published](https://forums.developer.nvidia.com/t/low-p2p-gpu-bandwidth-performance-between-geforce-gpus/308334)), so **15 GB/s each way** in the model. H100 SXM: NVLink 900 GB/s in all directions together ([published](https://www.nvidia.com/en-us/data-center/h100/)); 200 GB/s is assumed as usable.
  Rented hosts may have x8 slots: the program measures the bandwidth at the start and logs it.

| Merged box | Halo per card and stage, one way: 2, 4, 8 cards | Time at 15 GB/s | Stage per card, 4090: 2, 4, 8 | H100 |
|---|---|---|---|---|
| 97³ (M/32) | 5.6, 5.9, 4.7 MB | 0.3–0.4 ms | 10.3, 5.1, 2.6 ms | 2.4, 1.2, 0.6 ms |
| 193³ (M/64) | 21, 22, 17 MB | 1.1–1.4 ms | 81, 40, 20 ms | 19, 9.4, 4.7 ms |
| 289³ (M/96) | 46, 47, 36 MB | 2.4–3.1 ms | 272, 136, 68 ms | 63, 31, 16 ms |

  Through host memory is good enough on 4090s. On H100s without NVLink at 97³ and 8 cards the copy takes over half the stage, so it must overlap.

### Queues and assignment
- **A card's queue is its CUDA stream:** one processor thread issues all launches in a fixed order, the streams run them. No scheduler, and the order can be read in one place. If issuing falls behind (possible with 8 H100s on small grids: about 80 launches per stage, 0.4 ms), one thread per card issues its own part.
- **Overlap:** in each queue, blocks that border another card come first; their halos travel on a second stream while the inner blocks run. This is where cutting into blocks pays.
- **Assignment, static first:** per level, blocks sorted along a space-filling curve and cut into one contiguous part per card, weighted by points (and by the card's measured speed if the cards differ). Balance is needed **per level**, since levels wait for each other; a balanced total is useless.
- **Rebalancing later:** each card's time per level is measured with events; if a level is more than 10 % out of balance over 10 coarse steps, it is cut again at the start of a coarse step. No stealing of blocks within a step: a 48³ block with its halo is 27 MB, 1.8 ms to move against 2.5 ms to compute.
- Vacuum blocks all cost the same per point, so static assignment should be enough for the numbers due in January. Rebalancing matters for unequal cards and for fluids.

### Moving, merging, regridding
Moves run on the cards from the copy plan (kept points from the old blocks, new layers from parent patches). Merges and regrids go through the processor as now, but the old blocks are freed first, since the processor holds the state: this removes today's memory peak.

### Observers and checkpoints
- `RefinedStepper` stays the interface: `download_*` gathers blocks into the processor's tree, `upload_from` scatters. Observers and the checkpoint format do not change; a checkpoint resumes on any number of cards or on the processor.
- Two present habits become the bottleneck once the evolution is fast, and are changed (S6): whole-tree downloads for every output (fetch only the levels an observer reads, `older` only for checkpoints, through pinned memory), and the shift of every box after every step (fetch the 4³ points round each puncture).

### Run file and command line
```toml
[device]
kind = "gpu"
gpus = "all"          # or a number, or a list [0, 1]; default 1
# block_points = 48   # for tests and tuning; default: chosen by the planner
```
`roemer run --gpus N` overrides it. Both are outside the checkpoint identity. `CUDA_VISIBLE_DEVICES` works as usual. `roemer check` prints blocks, cards and the memory per card. The default stays one card, so nobody's second card is taken without asking.

### Errors
- Fewer cards than asked for: an error naming what was found, never a quiet run on fewer. A run kind without support (fluids, generalized harmonic, sGB, cosmology) with `gpus` above 1: refused, with the reason.
- Out of memory: the message names card, level and bytes. A card that fails ends the run; the last checkpoint stays, and the run can resume on the others.
- Different card models: allowed for vacuum (exact arithmetic only), logged.

### HIP and the emulator
- **Emulator, the key to testing here:** `NR_EMULATE_DEVICES=k`; each buffer carries its card; **a kernel that gets another card's buffer panics**; copies between cards arrive late (only when an event or synchronisation orders them, as pinned copies do now); halos are filled with NaN before each exchange. A forgotten copy, event or index then fails in a test on the laptop.
  It cannot show races between real streams, driver errors, or speed.
- **HIP:** set the device before every call, real streams and events, `hipMemcpyPeerAsync`. Results first, overlap later. No machine with two AMD cards is at hand: it ships as untested, or waits.

## 3. Performance model

Script: `plan_multi_gpu_model.py`. For each phase of the merger it adds up points × steps × 4 stages × the measured tree speed, plus launches, copies on the card, halos (overlapped) and traffic between levels. **Assumed:** 5 µs per launch, 15 GB/s each way, perfect overlap, merges at R1's times (13, 138, 158 M; deeper levels at 162 M),
the per-point speed unchanged by blocks, community prices per card as recorded in December ($0.34/h RTX 4090, $2.69/h H100; a secure H100 is $4.39/h). Multi-card offers were not looked up.

### The R1 binary to t = 250 M
Hours (speed-up of the evolution; the total includes the leaner observers of S6).

| Finest spacing | Points, start → merged | Memory now → lean (merged) | Card | 1 | 2 | 4 | 8 |
|---|---|---|---|---|---|---|---|
| M/32 | 2.7 → 4.9 M | 6 → 3 GB | 4090 | 0.87 | 0.48 (1.9×) | 0.29 (3.2×) | 0.19 (5.1×) |
| | | | H100, PCIe | 0.22 | 0.14 (1.7×) | 0.10 (2.9×) | 0.07 (4.6×) |
| M/48 | 9.1 → 17.6 M | 22 → 12 GB | 4090 | 4.75 | 2.5 (1.9×) | 1.4 (3.6×) | 0.70 (7.1×) |
| | | | H100, PCIe | 1.1 | 0.64 (1.8×) | 0.39 (3.1×) | 0.22 (6.1×) |
| M/64 | 20.9 → 38.3 M | 47 → 26 GB | 4090 | 13.2* | 6.9 (1.9×) | 3.6 (3.7×) | 1.9 (7.3×) |
| | | | H100, PCIe | 3.1 | 1.7 (1.9×) | 0.96 (3.4×) | 0.52 (6.6×) |
| M/96 | 70 → 128 M | 159 → 87 GB | 4090 | 66* | 34* (2.0×) | 17.7 (3.8×) | 9.0 (7.5×) |
| | | | H100, PCIe | 15.5* | 8.3 (1.9×) | 4.5 (3.5×) | 2.4 (7.0×) |

\* does not fit that many cards, even lean (24 or 80 GB each). M/96 on four 4090s is about 22 GB per card lean: too tight to promise; use eight, or two or more H100s. It costs about $24 on 4090s and $45–51 on H100s. "Lean" is S6's layout.

- With today's observers R1 at M/32 would stop near 3× on eight 4090s: 0.10 h of processor work does not shrink.
- Without overlap: four 4090s at M/64 3.57× instead of 3.70×; eight H100s at M/32 3.3× instead of 4.6×.
- These are upper estimates. If the real run reaches 80 % of them, the design is sound.

### The 0.004 M target
"Finest spacing 0.004 M" can mean very different runs. R1's run file looks for the individual horizons on level 6 because they outgrow the finest box (half-width 0.69 M), so a finest box of 0.09–0.17 M
resolves the puncture, not the horizon.

| Run, finest spacing 0.0039 M | What has 0.0039 M | Points (merged) | Memory now → lean | One card | Several cards |
|---|---|---|---|---|---|
| **A. Deep R1:** R1 at M/32 with 3 more levels, 250 M | half-width 0.09 M round each puncture | 3.2 → 7.6 M | 9 → 5 GB | 4090: 5.8 h, $0 on our own; H100 1.4 h, $4 | 4 × 4090 1.9 h (3.0×) |
| **B. Balanced:** R1 at M/64 with 2 more levels, 250 M | half-width 0.17 M; M/64 at the horizons | 24 → 53 M | 65 → 35 GB | H100: 10.8 h, about $29 | 4 × 4090 12.6 h, $17; 4 × H100 3.2 h, $35; 8 × H100 1.7 h, $36 |
| **C. Isolated hole, horizon covered:** 6 × 225³ + 3 × 353³, 5 M only | half-width 0.69 M | 200 M | 248 → 138 GB | does not fit | 4 × H100: 470 s per M, 0.66 h, $7; 8: 237 s per M |
| **D. Binary, horizons covered**, needs a box size per level | half-width 0.69 M round each | 129 → 590 M | 732 → 536 GB | does not fit | to the merger (158 M) 8 × H100 13 h, $280; after it 38 h more, $820 |
| **E. R1 refined 8 times** | everything R1 has at M/32 | 1.3 → 2.4 G | 3.0 → 1.6 TB | does not fit | 8 × H100 109 h, $2,300, and does not fit 640 GB |

**Plainly:**
- E is not reachable for reasonable money or on eight cards. D to the end is about $1,100: not reasonable either; its cost is the merged **cube** of 769³.
- A and B are reachable **without** several cards. Four to eight cards make B 3.4 to 7 times quicker and give the scaling numbers.
- C is the honest use of several cards for the numbers due in January: a grid no single card holds, with the horizon at 0.004 M, measured over a few M.
- A performance measurement needs a few M per layout (before and after a merger), not a whole binary: B at two layouts over 5 M each takes about half an hour on one H100 or on four 4090s.

## 4. Steps

Agent time is the assistant's own (writing, builds and emulated tests at three threads on the laptop), an estimate dominated by builds and tests, not by writing. Pass marks are fixed here, before any run. "Identical" means 0 values differ in every bit, in every box and time history.

| Step | Work | Test and pass mark | Agent time |
|---|---|---|---|
| S0 | Measure on our 4090 (a Linux night): launch cost, Z4c speed at 24³–128³, one block per launch; profile R1's tree (22.5 against 14.0 ns) | numbers recorded. **Decision rule:** launches > 5 % at 48³ → batched launch in S3 | 0.5 h + 1 h card |
| S1 | Devices by number; emulator with several cards | two emulated cards: a kernel given the other card's buffer panics; a copy read without its event gives old values; every present emulated test unchanged | 0.5–1 h |
| **S2** | **Smallest slice:** Z4c kernels with block offsets; one uniform grid (level 0, both outer boundaries) in blocks on two emulated cards | n = 33, 20 RK4 steps, Sommerfeld and NewRad, vacuum and Maxwell; 1, 2, 3 cards; blocks 8, 11, 16, 33; assignment normal, reversed, random: **identical** to `GpuZ4c` and to the processor. Controls: one halo message left out → must fail; `NR_EMULATE_FLAGS` fused → must fail | 1–1.5 h |
| S3 | Tree with fixed boxes: patches, band filling, restriction, siblings at once | GR4's two chains, 16 steps, 1–4 cards, two block sizes: identical to `GpuRefinedTree` and the processor. Control: a patch from the wrong time → fails | 1.5–2 h |
| S4 | Moving, merging, regridding | GR5, GR6, GR7 on 2 and 3 emulated cards: identical; GR5 with no whole-state transfer | 1–1.5 h |
| S5 | Run file, `--gpus`, `check`, errors; stop and resume | the golden vacuum cases with 2 emulated cards give the recorded digests; stop on 2 cards, resume on 3, 1 and the processor: same output file; each error message tested | 1–1.5 h |
| S6 | Lean memory (work arrays once per card, patches instead of copies, `w` on level 0 only); leaner downloads | identical; bytes counted by the emulator within 2 % of `check`'s estimate; layout B at the merged stage ≤ 40 GB by that estimate | 1–1.5 h |
| S7 | Overlap: border blocks first, second stream; static weights | identical, with copies delivered as late as the events allow, 20 random delivery orders | 1–1.5 h |
| **S7b** | **Two computers over a cable** (D60), section 4k | N-a to N-i in emulation, then N-r1 to N-r4 on the real cards: identical; speed reported | 3–4 h + a night |
| S7b-M | The planner measures its numbers on every computer, section 4o | P-a to P-h | 1.5–2 h, after N-a |
| S7b-Z | Lossless compression of the borders, section 4p; only if N-r1 and N-r2 show that the link is the limit (D62) | Z-a to Z-d | 1–1.5 h |
| S7c | Aligned cuts, traffic between levels hidden, section 4l | C-a to C-d | 1.5–2 h |
| S8a | **Real CUDA on one card, free:** two or three contexts on our own 4090 (`gpus = [0, 0]`, tests only) | S2–S5's tests identical, five times each; R1 to 20 M identical to one context | 0.5 h + 2–3 h card |
| S8b | **Two real cards** (rented) | the same tests identical, five times; R1 at M/48, 5 M per layout: identical, and **≥ 1.6×** one card of the same machine after the merger (model 1.9×). Below 1.4×: stop, profile, no further rental | 1 h + 3–4 h rental |
| S9 | Performance at 0.004 M, extrapolated (section 4a) | **the extrapolation first:** R1 at M/32 predicted from short segments within **10 %** of its known 3043 s of evolution; then the segments on each set-up; identical where one card can run it; **≥ 2.8×** on four cards at M/64 (model 3.4–3.7×) | 1.5 h + 1–1.5 h rental |
| S10 | Guide, changelog, website draft, HIP calls | guide says what it does; HIP builds and its emulated logic passes; HIP on two cards marked untested | 1 h |

Sum: about 11–15 h of agent time, most of it waiting for builds and tests; S2 is the first point where the design can fail. S1–S7 need no card. Rebalancing (measured weights) and fluids come after S9.

**What needs rented cards.** S8b: two community RTX 4090s, 3–4 h × $0.68 = about $3, proposed limit $10; their part of S9 runs in the same rental. S9: one machine with four H100s, used as 1, 2 and 4 cards, 1–1.5 h × $10.76 = $11–16, proposed limit $20
(secure at $4.39 per card: $18–26). Together about $14–19. Prices are the repository's December records; the live price is read and the Author asked before each (D27, D55). Community 4090s failed to start CUDA before (14 December), so the first minutes are a check, and the machine is given back if it fails.

### 4a. S9: speed from short segments, not a run to the end

The Author's goal for the numbers due in January (decided 22 December) is **performance, not physics**: domain decomposition tested, reproducible and released, and enough simulation at 0.004 M to extrapolate the measured speed to a whole run on different set-ups.
Nothing runs to the end, so the initial-data, stability and horizon questions of run A fall away.

- **A segment** is three coarse steps of one layout, the first not counted. One coarse step contains every level at its full number of steps, so it is the whole cost of that phase. The time step is fixed and the work per point hardly depends on the data (only a shift of exactly zero skips the advection: the data must have a shift).
- **A phase** is a layout: 0, 1, 2 … merged levels. Merged layouts are built from the start, `RefinedTree::new` taking boxes of any size; the sizes are those `merge` gives. Puncture data without a solve (Brill–Lindquist) with a small shift are enough.
- **Measured per segment and card:** time per level, per point and stage; number and time of launches; bytes and time of copies; waiting; then downloads for observers separately.
- *The first part runs on our own two machines (section 4n); what is recorded: section 4m.*
- **Whole run** = sum over phases of (measured time per M) × (length of the phase). The lengths come from R1's log (13, 125, 20, 92 M). Levels finer than R1's have never been run: their merge times are an assumption, so the page gives the time per M of every phase, and the total for the stated schedule.
- **The extrapolation is tested before it is used.** R1 at M/32 on our 4090, four layouts, 2 M each at most: predicted evolution within 10 % of 3043 s (release test 0.12.0). Second check, same mark: the M/48 BSSN run, 13 718 s. The mark was fixed on 22 December, before any segment was run. The model's 3021 s in section 1 is not such a test: its speed was fitted to that run.
  If the mark is missed, the page says so and no whole-run time is published until the cause is known.

| Layout at 0.0039 M | Our 4090 | 2 × 4090 | 1 × H100 | 2 × H100 | 4 × H100 |
|---|---|---|---|---|---|
| A (M/32 + 3 levels), every phase | yes | yes | yes | yes | yes |
| B (M/64 + 2 levels), separate boxes; merged | lean, tight; no | yes; yes, lean | yes; yes | yes | yes |
| C (isolated hole, horizon covered) | no | no | no | yes, lean | yes |
| D (binary, horizons covered), separate boxes | no | no | no | lean, tight | yes |
| D, merged (536 GB lean) | no | no | no | no | **no** |

- D's merged phases fit none of these. Their time is scaled by points from D's separate boxes and marked as such: an estimate, not a measurement.
- At the model's speeds the H100 part is about 40 minutes of stepping (B's six layouts on 1, 2 and 4 cards about 20, D 7, C 6, A 5) and half an hour of setting up. The layouts are made and tried on our own machine beforehand.
- **Published with the release** (D56): the measurements page, a news item and a worked example in the guide; measured and extrapolated numbers kept apart and labelled.
- **Anyone can repeat it:** one program that times the segments and writes a table, one script that turns the table and a schedule into whole-run times, and a page with both, the raw tables and the commands.

### 4b. Done: S1 and S2 (22 December), and what they change

- **S1.** `gpu/src/emulate/queue.rs`: an emulated card's operations run only when something waits for them, so a missing event gives old values every time. A kernel given another card's buffer panics; so does freeing memory another card still copies from.
- **S2.** `gpu/src/multi/`: cuts, owners and halo lists (`cuts.rs`), `BlockedZ4c` (`mod.rs`), three kernels (`block.cu`). z4c.cu's arithmetic is shared, not copied: only the place of a value in memory is a macro.
- **Results.** GM1, the whole matrix of the pass mark (75 runs): 0 values differ from one card and from the processor. GM2: without one message, without the copies' event, or without the event that protects the mail from being overwritten, most values differ.
- **Checks (emulated, no card):** the crate's suite 120 passed, 4 ignored (before: 112 and 3), golden runs 22 of 22. With fused multiply-adds GM1 fails, as it must.
- **One card is untouched:** old and new z4c.cu compile to the same machine code (g++, as the emulator does) for every kernel and function but the two of the outer band, where an integer sum is written differently.

For S3 and later:
1. **A halo is a list of points, not one launch per neighbour.** 26 neighbours would mean 52 launches per block and stage. With index lists it is one pack and one unpack: three launches with the stage, as the model assumes. Parent patches, restriction and moves should use the same lists.
2. **Two events per message, not one:** the copy waits for the packing, and the next packing waits for the copy. `cudarc` orders only the first by itself. S7's overlap needs both.
3. **Halos between blocks of one card take three passes** (pack, copy, unpack) where the model has one: about 2 % instead of 1 % at 48 points. S3 lets a card pack straight into its own incoming mail.
4. **Refined boxes need a stage without the outer band** (their band is filled from the parent). The block kernel now does both; with NewRad it computes a band point's interior neighbour again, which costs under 1 % of a binary (level 0 steps least) but more on a single grid.
5. **Tests must be small.** The whole matrix takes 19 minutes of one processor thread, so it is an ignored test, run before a merge; the suite keeps nine short runs. S3's pass mark needs the same split.
6. **Not yet known:** anything about a real card: speed, `cudarc`'s copies between contexts, launch cost. S0 and S8a.

### 4c. S3 and S4: pass marks, fixed before the first run (22 December)

"Identical" = 0 values differ in any bit, over every box and every time history, from the processor's `RefinedTree` and from `GpuRefinedTree` on one card, after **every** coarse step. The four emulated cards run as late as their events allow.

**S3, fixed boxes.** Layout W: two chains as in GR4 but wider, so that the boxes are cut: 41 points, 2 × 25, 2 × 17, NewRad outside, the same asymmetric pulse.

| Mark | Test |
|---|---|
| S3-a, in the suite | W, 2 coarse steps, 2 and 3 cards, blocks of about 8 points, scattered and in order; the same with Maxwell fields, 1 step. Identical. All tests of `multi` together (S1–S3) **under 2 minutes** with 4 threads |
| S3-b, ignored test | W, 16 coarse steps, 1, 2, 3 and 4 cards, blocks of about 8 and 12, three assignments. Identical |
| S3-c, must fail | each alone, on 2 cards: the halo exchange of one level left out; the parent patch of the step's end left out; the parent patches of the step's start and end exchanged; the restriction after the first half step instead of the second. Each must change values |
| S2 again | GM1 and GM2 unchanged: a single grid is a tree of one level |

**S4, boxes that move, merge and are regridded.**

| Mark | Test |
|---|---|
| S4-a, in the suite | GR4's chains, the punctures of GR6 from just before the first merge, 6 steps with moves and one merge, 2 cards. Identical. `multi` together (S1–S4) **under 3 minutes** with 4 threads |
| S4-b, ignored tests | GR5 (40 steps, moves in all directions, at least 10, **no** whole-state transfer), GR6 (48 steps, two merges, one download and upload for each follow that merges), GR7 (32 steps, 16 regrids, at least 5 that change the boxes), each on 2 and 3 cards. Identical |
| S4-c, must fail | after a move: the new layer left out; the children's old time history kept. Each must change values |

If a mark is missed, the work stops there.

**Results (22 December), all marks met.** The four matrices were run when the code was written and again after merging release/0.13:

| Mark | Result |
|---|---|
| S3-a | identical; `multi` S1–S4 together takes 54 s with 4 threads (marks: 2 and 3 minutes) |
| S3-b | GM3: 20 runs, 0 of 98 239 328 values differ in each |
| S3-c | GM4: a halo exchange left out on level 0, 1 or 2, the later patch left out, the patches exchanged, the restriction too early: 1.9 to 6.1 of 6.1 million values differ; a missing halo gives NaN |
| S2 again | GM1: 84 runs, 0 differ; GM2 as before |
| S4-a | GM5: two moves and one merge, 0 differ |
| S4-b | GM6: GR5's chains 35 moves, no whole-state transfer; GR6's 10 moves and 2 merges, 2 transfers each way; GM7: 16 regrids, 13 changed the boxes; on 2 and 3 cards, 0 differ |
| S4-c | GM8: without the new layers 150 392, with the children's old history kept 1 188 of 2 074 094 values differ |
| Suite, golden runs | the whole emulated suite 125 passed, 0 failed, 7 ignored (47 min); the 22 golden runs pass (2.5 min); both on the merge 9eb7cc5 |

What S3 and S4 change for the later steps:
1. **`old` and `new` copies are gone already:** a parent keeps its state of one step ago (its children's time history); the rest are patches. Memory per point, without halos: 5 states for a box with children and 4 without, against 7. S6 has the work arrays (once per card) and the halos in `acc` and `old` left.
2. **Moving boxes costs too much processor time.** The kept points are a list of single points, so three merged boxes of 97³ take about 1.4 s more than on one card per move (laptop, one thread, emulated: an upper limit), against 9.9 s for a coarse step on the 4090, and a box moves in most steps. It also needs mail as large as the boxes. The kept points must
   be copied as bricks (a block's shifted brick meets at most 8 others). New item of S6, before S8b; mark: moving R1's merged boxes takes at most 2 % of a coarse step on the 4090.
3. **The lists between levels are made again after every move** (stencils, patches, restriction). Smaller, but it belongs to the same measurement.
4. **Observers still fetch every box one block after another** through ordinary memory; S6 as planned.
5. **S8a needs contexts of its own** (`CudaContext::new_non_primary`): two of `new(0)` are the same context and stream, so nothing would run at the same time.

### 4d. S0: what to measure on the RTX 4090

The paths are examples: use the clone on that machine. One night window (00:00 to 05:45) is more than enough: about 1 h 15 min with builds. Nothing else may run on the card.

```sh
cd ~/git/tensor && git fetch -q && git worktree add ../tensor-mg origin/feat/multi-gpu && git worktree add ../tensor-013 origin/release/0.13
mkdir -p ~/runs/s0
nvidia-smi --query-gpu=timestamp,clocks.sm,power.draw,temperature.gpu,clocks_throttle_reasons.active --format=csv -l 5 > ~/runs/s0/card.csv &
SMI=$!
# 1. launch cost, blocks, R1's boxes, warm card: about 20 minutes and the build
cd ~/git/tensor-mg && cargo run --release -p numerical-relativity-gpu --example block_speed > ~/runs/s0/block_speed.txt 2>&1
# 2. one card's speed before and after (GP4), twice each: 5 minutes and a build
for d in tensor-013 tensor-mg tensor-013 tensor-mg; do (cd ~/git/$d && cargo test --release -p numerical-relativity-gpu --lib gpu_z4c_rhs_throughput -- --nocapture); done > ~/runs/s0/gp4.txt 2>&1
# 3. blocks on the real card, one card's cases (those for more cards skip themselves): 10 minutes
cd ~/git/tensor-mg && NR_REQUIRE_GPU=1 cargo test --release -p numerical-relativity-gpu --lib -- --ignored --nocapture --test-threads=1 match_one_card_whole_matrix > ~/runs/s0/gm_one_card.txt 2>&1
# 4. the one-card kernels touched by this branch, on the card: 15 minutes
NR_REQUIRE_GPU=1 cargo test --release -p numerical-relativity-gpu --lib -- --test-threads=1 refine_tree:: refine:: z4c_tests > ~/runs/s0/one_card_tests.txt 2>&1
kill $SMI
```

| Number | Where | Decides |
|---|---|---|
| time to issue and to finish a launch | `launch, …` | more than 5 % of a 48³ stage: batched launches (rule of S0) |
| ns per point and stage for 24³ to 149³, one box | `uniform …, one box` | whether small kernels are slow on the card |
| the same grid in blocks of 24 to 97 | `uniform …, blocks of about` | the real price of blocks: default size 48 or not. Mark: at 48 at most 5 % slower than one box at 97³ |
| R1's boxes, apart and merged: one card's tree, and blocks of 32, 48, 64, 128 | `R1's boxes` | the 22.5 against 14.0 ns; whether a tree in blocks is as fast as now (at most 5 % slower) |
| time to move R1's boxes | `… ms to move the boxes` | item 2 above |
| ns per point over 3 minutes, with clock and power | `sustained`, `card.csv` | whether a warm card explains the tree's 1.6× |
| GP4 before and after | `gp4.txt` | one card unchanged within 2 % |
| values that differ | `gm_one_card.txt`, `one_card_tests.txt` | must be 0 |

The minutes are estimates (the 4090's speeds are known, the kernels' compile time per run is not).

### 4e. S5: pass marks, fixed before the first run (22 December)

"The golden digest" is the one recorded on the processor (`solver/tests/golden/digests`): every value of every series and every other file of the run.

| Mark | Test |
|---|---|
| S5-a, in the golden suite | the seven golden vacuum cases (`bl_single`, `chains_common`, `adaptive`, `bssn`, `spectral`, `xcts_bh`, `fx_vacuum`) from a run file with `gpus = 2` and `block_points = 8`, on 2 emulated cards: the recorded digests. The run's log must name 2 cards, and both must own blocks of every level that has two blocks |
| S5-b | `fx_vacuum` (4 steps): one step on the processor, then on 2 cards, on 3, on 1; and one step each on 3, on the processor, on 2 and on 1, stopped with a checkpoint between them: the recorded digest both times. The fixture written by the processor resumes on 2 cards to the same digest |
| S5-c | refused, with a message that names the kind of run, for `gpus = 2`, `"all"` and `[1]`: a star on one level, stars on refinement trees, cosmology, generalized harmonic, scalar–Gauss–Bonnet, a periodic grid, an extension's run file with `--gpus`. Each is one assertion on the text. The same files with `gpus = 1` are accepted |
| S5-d | errors, each asserted: `gpus` without `kind = "gpu"`; 0, a negative number, an empty list, a card named twice, another word; `block_points` below 8; more cards than the machine has (says how many it has, runs nothing); too little memory (names card, level and bytes) |
| S5-e | `gpus` and `block_points` are not in the checkpoint identity; `--gpus` overrides the file; a file without the key takes the one-card path as before (`GpuRefinedTree`, the present golden suite unchanged) |
| Time | the new golden runs under 5 minutes with 4 threads |

If a mark is missed, the work stops there.

**Results (22 December, in emulation; `gpu/tests/golden_cards.rs`, `run::cards`, `cli`).** All marks met.

- S5-a: the seven cases on 2 cards give the recorded digests. S5-b: both chains of devices, and the processor's fixture on 2 cards, too. The 12 tests take 30 s with 4 threads.
- S5-c, S5-d: each refusal and error is asserted. Too little memory reads: "card 0 (emulated): 0.4 MB for level 1 could not be allocated, 0.2 MB are free".
  *Found by the whole suite of 3c450bb on a machine whose card was hidden:* with one card asked for and none there, the run gave the driver's error instead of "this machine has 0 cards". Mended in the program (23 December); the test had also asked for card 0 twice there.
- S5-e: tests on both checkpoint identities and on `--gpus`. That one-card runs are unchanged is checked by the whole golden suite at the end of S6.
- `roemer check --gpus 4 FILE` prints the blocks per level and card, at the start and with every level merged, also on a machine without those cards.
- Seen there, for S0's numbers to decide: a separate chain box of 45 points stays one block, so on 4 cards two of them wait while the two boxes of a level step, and on 6 cards one waits at every level (8 blocks). `[device] block_points` changes it.

### 4f. S6: design and pass marks, fixed before the first run (22 December)

**Kept points as bricks.** A box that moves by whole parent cells shifts by an even number of points, so the part of a block that was in the box before is at most 8 bricks of old blocks. Each is one launch, straight from the old block to the new one on the same card;
between cards it is packed, sent and unpacked as a dense brick. No list of points, and no mail for what stays on its card.

**Lean memory.** What lives longer than a level's own step, per block: the state, and for a box with children the state one step ago (it is also the step's start state, so no copy is made). The other Runge–Kutta arrays exist once per card, as large as the largest level needs: one stage array and
the sum of the right-hand sides (own points only), and a second stage array for boxes without children. The mail exists once per card too, since every exchange empties it at once. The parent's three states stay as patches at the box's edge.

**Leaner downloads.** The time histories come to the processor only for a checkpoint, a merge or a regrid. Tracking fetches the shift round each puncture, not of every box. (Fetching only the levels an observer reads needs the finiteness check on the card; page-locked memory needs a card to show a gain. Neither is done here.)

| Mark | Test |
|---|---|
| S6-a, moves | GM5 to GM8 identical as before. R1's three merged boxes (97³) moved by one parent cell on 1, 2 and 4 cards: no kept point in a list; at most 8 bricks per block; bytes between cards exactly the points whose card changes. A brick left out must change values (GM8). **The processor's part of the move** (lists, uploads, launches issued; the emulated kernels not counted), on one laptop thread: at most 0.2 s, which is the 2 % of a coarse step on the 4090. The time on the card is left to S8a |
| S6-b, memory | the bytes the emulator counts on each card against the estimate `roemer check` prints: within **2 %**, for layout W, R1 at M/32 at the start and merged, on 1, 2 and 3 cards. The peak while boxes move: at most 5 % above the estimate |
| S6-c | layout B with every level merged: at most **40 GB** by that estimate, all cards together, on 1, 2 and 4 cards |
| S6-d, downloads | the golden digests as in S5; the time histories fetched only at checkpoints, merges and regrids; per step and puncture at most 1000 points of the shift. The shift of all other points set to NaN on the processor: the run must not notice |
| Everything again | GM1 to GM8 and their whole matrices identical; `multi`'s short tests under 3 minutes with 4 threads; at the end the whole emulated suite and all golden runs |

If a mark is missed, the work stops there.

**Results (22 December, in emulation; no real card).** All marks met; no block size or way of launching was fixed for S0's sake.

| Mark | Found |
|---|---|
| S6-a | R1's boxes moved by 0.25 along x (1, 2 and 4 parent cells on the three levels, more than the mark asks): the processor's part is 0.10 to 0.11 s with the boxes merged and 0.04 s apart, on 1 to 4 cards. This includes the new layers' stencils and the routes between levels. No list of kept points; at most 8 bricks per block; points between cards exactly those whose card changes (97³, one cell along x, 3 cards, blocks scattered: 14 114 of 893 855). A brick left out: 71 192 values differ |
| S6-b | the estimate is worked out from the same blocks as the run's arrays, and equals the emulator's count (0.000 %) on 1 to 4 cards for layout W and R1. R1 at M/32 on one card: 1.34 GB, merged 2.40 GB. Peak in a move: at most 0.3 % above |
| S6-c | layout B merged as planned (193 points): 24.8 GB on one card, 30.4 on 2, 30.5 on 4, all cards together. **The largest boxes two holes can merge into (217 points, meeting on a diagonal) take 32.4, 40.7 and 40.8 GB**, just over 40; `check` prints this worst case |
| S6-d | golden digests as recorded, with every other value of the shift NaN on the processor. 64 points of the shift per puncture and step. Time histories fetched once per checkpoint |
| Everything again | GM1 to GM8 and the four whole matrices: 0 values differ (19 min). Short `multi` tests 58 s. Whole emulated suite: 168 tests passed, 0 failed, 7 ignored (4 of them the matrices) |

The estimate counts the run's arrays only, not what the driver and the kernels themselves take on a card. The time of a move on the card is left to S8a.

### 4g. S0, first part: measured on the RTX 4090 (22 December)

`block_speed` on `2dd19ea`; ns per point and stage unless said otherwise. Parts 2 to 4 of section 4d are not in yet.

| Question | Found | Mark |
|---|---|---|
| A launch | 1.2 µs for one thread block, 1.6 µs for 48³ points (5 µs was assumed) | the launch itself is under 0.2 % of a 48³ stage: no batched launches on its account |
| Uniform 97³, one box against blocks of 24, 32, 48, 64, 97 | 12.28 against 19.06, 17.01, 16.25, 16.31, 13.17 | **missed:** at 48 blocks are 32 % slower (mark: 5 %). One whole block is 7 % slower |
| R1's boxes apart: one card's tree against blocks of 32, 48, 64, 128 | 24.71 against 18.15, 17.36, 16.26, 16.29 | met: blocks are take 27 to 34 % less time than the present tree |
| R1's boxes merged, the same | 19.65 against 17.89, 15.76, 15.47, 14.34 | met: 9 to 27 % less time |
| Moving R1's boxes | 16 ms apart, 44 to 50 ms merged (one card's tree: 0.6 and 1.3 ms) | met: 0.9 and 0.7 % of a coarse step (mark: 2 %) |
| Sustained, 149³, 3 minutes | 12.80 throughout | a warm card does not explain the tree's slowness |

So the default of 48 is wrong: it was chosen from the assumed launch cost, which is not what small blocks pay for. Section 4h has the new rule.

**Why small blocks lose: what S0 shows, and what it does not.**
- *Shown:* most of it is neither launch cost nor halo copies. A single 24³ block, which has no halo and one launch per stage, already needs 19.9, a 32³ block 16.3, a 48³ block 14.4, a 97³ block 13.2. Blocks of 24 in a 97³ grid (19.1) cost no more than one alone.
- *Shown:* it does not only depend on size. Blocks of 25 and 26 points (129³) need 23.3, blocks of 24 and 25 (149³) 17.7.
- *Not shown, a guess:* a stage of 24³ points is 108 thread blocks of 128 threads and the card has 128 processors, so a small launch leaves some idle, and one of 26³ (138 thread blocks) needs a second round. A constant of about 0.1 ms per block and stage fits S0 within 8 % (rms).
  If this is right, smaller thread blocks, or several blocks at once, would mend it without changing a value.

**Why one card's tree is slower than blocks: not shown.** The stages run the same arithmetic (a whole box: 12.3 in the one-card kernel, 13.2 in a block), so the difference of 5 to 8 ns lies in what the tree does besides them. Differences in the code:
1. *Band filling.* The one-card kernel is launched over every value of the box (22 n³ threads) and those outside the band return at once; the block kernel gets a list of the band's points. On the z faces only about 6 of each row's n threads work, so most of a group of 32 idles.
2. *Whole-state copies:* `u` to `old` for every box, `u` to `new` for every box with children, the parent's `old` to `older` for every child. Blocks swap buffers instead and copy a childless box once.
3. *Restriction,* the same points in both. The order of the boxes is the same.

What S0 says about them: the time the one-card tree loses to whole boxes in blocks, 0.957 s per coarse step apart and 2.340 s merged, grows as the number of *band* points filled (28 and 30 ns for each) and not as the number of points (8.4 and 5.3 ns). Split between the two, 24 ns per band point and 1.1 ns per point fit both, so item 1 would be 80 to 87 % of the loss.
That is two numbers fitted to two measurements: it points at the band kernel, it does not prove it.

**Measurement that would decide it:** the ignored test `parts_of_a_step` (`gpu/src/multi/parts.rs`), about 3 minutes and a build. It times every part of a step of R1's boxes in both trees, with the sum beside the time of the whole step, and one block of 20 to 40, 48, 49, 64 and 96 points in groups of 32, 64, 128 and 256 threads. Nothing else may run on the card.

```sh
cd ~/git/tensor-mg && git pull -q && NR_REQUIRE_GPU=1 cargo test --release -p numerical-relativity-gpu --lib -- --ignored --nocapture --test-threads=1 parts_of_a_step > ~/runs/s0/parts.txt 2>&1
```

- *Confirms the band kernel:* it takes at least 1.8 times as long in the one-card tree as in blocks, and that difference is over 70 % of the whole difference. Then the one-card kernel gets the list of band points too.
- *Confirms idle processors:* 25³ (123 groups of 128) is quicker per point than 26³ (138), and smaller groups lift the small blocks. Then the group size becomes a parameter of the stage kernel.

### 4h. Default cuts: a new rule, and its marks, fixed before its test (22 December)

**Rule.** For every level the planner takes the cuts with the smallest predicted time of a stage, `multi/model.rs`: the slowest card's sum over its blocks of (a constant per launch + a time per point), its halo points, its band points, and what it receives from other cards. The constants are the RTX 4090's from S0.
- **A box may be cut differently along each axis** (2 cards: two halves, not eight blocks), so blocks are as large as they can be. At most 8 blocks per card and level are considered.
- One card: boxes stay whole. `[device] block_points` still sets cuts of about that size on every axis.
- The bandwidth between cards (15 GB/s each way) and the time per message stay assumed until S8b. On other cards the constants are wrong in size, not in kind; `block_points` overrides them.

| Mark | Test |
|---|---|
| R-a | constants from the uniform grids and R1's boxes apart only: the four times of the merged boxes predicted within **10 %** |
| R-b | on one card, for every grid of S0, the choice is at most **3 %** slower than the best measured |
| R-c | R1 at M/32, M/48 and M/64, layouts A and B, apart and merged, 1 to 8 cards: on no level slower, by the model, than the old rule (48, or 32 when cards would idle), and no idle card where a finer cut is predicted to be quicker |
| R-d | the short tests of `multi` with the chosen cuts, 2 and 3 cards: identical |
| R-e | choosing for layout B, merged, 8 cards: under **50 ms** on one laptop thread. A test of its own, `cuts_are_chosen_in_50_ms`, marked ignored: run it alone |
| left to S8b | two real cards: the chosen cuts at most 5 % slower than the best of 32, 48, 64 and whole boxes |

**Results (22 December).** All marks of the rule that need no card are met.

| Mark | Found |
|---|---|
| R-a | constants: 83 µs per launch, 13.7 ns per point, 2.2 ns per halo point, 20.6 ns per band point. The merged boxes: predicted 3.0, 2.3, 3.4 and 4.7 % too slow for blocks of 32, 48, 64 and whole |
| R-b | whole boxes everywhere; apart 16.29 against the best 16.26 (0.2 %), merged and 97³ they are the best. For 149³ S0 has no whole box in the block kernel |
| R-c | on no level slower than equal cuts of any size. Predicted speed-up of a step on 2, 4 and 8 cards: R1 at M/32 apart 1.97, 3.37, 5.34, merged 1.93, 3.60, 6.36; M/64 merged 1.98, 3.89, 7.57 (copies hidden, 15 GB/s assumed) |
| R-d | identical |
| R-e | **first missed: 51 ms,** beside other tests. The search now skips sizes that cannot win and tests neighbours faster: 42 to 48 ms on the laptop with every processor thread busy |

### 4i. S7: design and marks, fixed before the first run (22 December)

**Inner points first, not border blocks first.** The plan had border blocks computed first, their halos sent for the *next* stage. With large blocks every block has a border, and the first stage of a step could not overlap, since the children's restriction comes in between. Instead, in each stage: pack and send; compute all points that need nothing from another card;
wait for the mail; compute the rest. The same time is hidden, in all four stages. A block that borders another card is computed in pieces: its inner brick, and slabs 3 points thick along those borders. The planner cuts blocks into pieces only on levels where the model says it pays.

**Second stream.** Copies between cards run on a stream of their own on the receiving card; the main stream waits for them just before it unpacks. **Static weights.** The share of each card follows its speed. If the machine's cards differ in name, each is timed once at the start (a few stages of one block); otherwise all count the same.

| Mark | Test |
|---|---|
| S7-a | layouts of GM1, GM3, GM5, GM6 and GM7 with blocks in pieces, whole, and as chosen, 2 to 4 cards: identical. The emulated cards run once as late as their events allow and in **20 random orders** (each stream may run ahead as far as its events allow) |
| S7-b, must fail | each alone: the main stream's wait for the mail left out; border pieces computed with the inner ones. Each must change values |
| S7-c | pieces cover a block's points once; no point of an inner piece reads a point of another card (stencils of 3 along the axes, 2 and 2 on the diagonals), checked point by point. Two cards, R1 merged: at least 90 % of the points of a cut level are inner |
| S7-d | unequal weights (1 : 2 : 1): identical; shares of a finely cut level within one block of the weights |
| S7-e | memory still within 2 % of the estimate; the short `multi` tests under 3 minutes with 4 threads; the four whole matrices, the whole emulated suite and the golden runs pass |

What it gains on real cards is S8b's question. If a mark is missed, the work stops there.

**Results (22 December, in emulation; no real card).**

| Mark | Found |
|---|---|
| S7-a | 0 values differ: GM1, GM3 and GM6 to GM8 as before; GM6 and GM7 also with pieces, without, and as chosen, on 2, 3 and 4 cards; GM9: the latest order and 20 random ones, each with three ways of cutting layout W and one grid, and GM5's moves and merge |
| S7-b | without the wait for the mail 717 076 and with the border computed early all of 790 614 values differ |
| S7-c | every inner point checked. Inner points: 93 % of 97³ on 2 cards, 87 % on 4; two boxes of 45³ on 4 cards 85 % |
| S7-d | speeds 0.5 : 1 : 0.5: identical, shares within one block |
| S7-e | memory equals the estimate (0.000 %). Moves 0.12 to 0.14 s for the merged boxes, as before S7 on the same day (0.13 to 0.19); beside another suite this timing passed 0.2 s and the test failed, so since 23 December the two wall-clock limits (this one and R-e's) have tests of their own, marked ignored, to run alone on an idle machine (`a_move_takes_the_processor_less_than_200_ms`, `cuts_are_chosen_in_50_ms`); the normal suite checks values and memory only. The short tests take about 1 minute alone (190 s beside another suite). The five whole matrices pass (52 min beside another suite). the whole suite and the golden runs: on the 32-thread machine, result to be entered here |

**A race found by the emulator and mended.** With copies on a stream of their own, a copy could overwrite slots of the receiver's mail that its last exchange was still unpacking: 577 226 of 6.1 million values differed in the second step. A copy now waits for the receiver's packing as well as the sender's; GM4 leaves this wait out and must fail.
On a card the streams' own tracking in `cudarc` is switched off for these cards: it would order the unpacking of near points after copies to other slots. The events in `route.rs` are all there is, which S8a has to confirm.

### 4j. Should an ordinary run on one card use the blocks? A proposal, nothing switched (22 December)

The results are the same bit for bit, and S0 finds whole boxes in the block kernels 27 to 34 % quicker than the present tree on R1.

| | |
|---|---|
| Gain | evolution of R1 at M/32: 2.81 to 1.85 s per coarse step apart, 8.66 to 6.32 s merged. Memory for the same grid merged: 2.4 GB against about 6 GB (counted from the code), so grids about 2.5 times as large fit a card. Time histories are downloaded only when needed, and the shift only near the punctures |
| Cost | a move takes 16 to 44 ms instead of about 1 ms (under 1 % of a step) |
| Missing | a run on an AMD card (compiles, never run); the rest of S0 (values on the real card, parts 3 and 4); the release tests' runs on the block path; the guide's memory figures. A periodic grid stays where it is |
| Not affected | uniform grids: there the one-card kernel is 7 % quicker, and they do not use the tree |
| Risk | every vacuum run would change path at once. The bits are checked in emulation on the golden vacuum cases, on the card so far not at all; checkpoints are the same either way |

**The cause, measured** (`parts_of_a_step`, RTX 4090, commit 3c450bb, R1 at M/32, ms per coarse step; full output: `benchmarks/results/multi_gpu/parts_of_a_step_rtx4090.txt`):

| | one card's tree | whole boxes, block kernels | 48-point blocks |
|---|---|---|---|
| apart | 2817 | **1842** | 1967 |
| merged | 8639 | **6307** | 6933 |

Merged, the bands filled from the parent take 3748 ms in the present tree and 1436 ms with whole boxes in the block kernels; the stages take the same (4827 and 4843). The bands take 2.6 times as long in the present tree, and that is 99 % of the whole difference: 4g's test (at least 1.8 times, over 70 %) is met. So the band kernel is the cause, and whole boxes stay the choice on one card.

**Recommendation:** switch in three steps. (1) If `parts_of_a_step` confirms the band kernel, give the present tree the list of band points: a small change that may win most of the time (not the memory). (2) Once parts 3 and 4 of S0 show 0 differing values on the card, allow blocks on one card by a key, and run the release tests both ways. (3) Make it the default in the
release after, and remove the old tree (blocks take users' own matter too, 4q).

### 4k. S7b: two computers over a network cable (D60). Design and marks, fixed before the code (22 December)

The first version of domain decomposition joins two computers with one card each: an RTX 4090 (24 GB, CUDA) and an RX 9070 XT (16 GB, HIP) beside 8 processor cores and only **16 GB of processor memory**; both have 2.5 Gb/s Ethernet. Cards in one computer stay supported by the same code. The network copy is built for correctness and for grids larger than one card, whatever its speed; the speed is measured and published as it is.

**What to expect** [model: 3 layers × n² × 22 fields each way and stage; 2.5 Gb/s = 312 MB/s; 13.7 ns per point on the RTX 4090; the RX 9070 XT 0.60 as fast, from 13.3 against 22.2 ns measured for the right-hand side]:

| Box, cut once | Each way | On the cable | One RTX 4090 | Both cards' computing |
|---|---|---|---|---|
| 97³ | 5.0 MB | 16 ms | 12.5 ms | 7.8 ms |
| 193³ | 20 MB | 63 ms | 98 ms | 62 ms |
| 289³ | 44 MB | 141 ms | 331 ms | 207 ms |

So the cable hides behind the computing from about 193³. Below that a cut box is slower than one card alone, and the planner should leave the level whole on one card. The traffic between levels comes on top.

**Who does what**
- **One process per computer.** The *first* has the run file, the disk, the observers, the checkpoints and the decision to stop. The *second* only computes: `roemer assist --listen ADDRESS:PORT --from ADDRESS`. The run names it: `[device] computers = ["ADDRESS:PORT"]` or `roemer run --computers`. Outside the checkpoint identity, like all of `[device]`.
- **The second listens, the first connects.** It binds to the address given and takes one connection, from the address given with `--from`; `0.0.0.0`, `::` and names that resolve to several addresses are refused. The link is neither encrypted nor signed: the guide says to use a direct cable or a trusted network. Nothing received is executed or used as a path.
- **The check at the start.** Both must have the same wire format, program version and kernel source (a hash; both builds compile the same text). The first sends the run file's text; the second reads it with its own code and both compare the hashes of the parsed file, of the numbers of the equations, and, whenever the boxes change, of the cuts. A difference is an error that names it.
- **The recursion.** The first sends one command per call of the stepper (state, step, follow, download, end). Both then walk through the same levels, stages and cuts, each issuing only its own cards' work. Every message carries its running number, route, level, stage and length; the receiver knows what must come next, and anything else is an error. Both work out the same cuts because the planner uses only + − × ÷ and comparisons.
- **Initial data** are solved once, on the first, and sent block by block, time histories too. So are the outer boundary's fall-off weights: they come from `powf`, which two mathematics libraries may round differently.
- **Observers, checkpoints, merging and regridding** work on the first computer's tree as now; the second sends its blocks when asked. Boxes that only move do so on the cards, with the bricks and new layers that cross sent as messages.

**What each keeps in processor memory.** Today every process would hold the whole tree (about 350 bytes per point with the time histories: 13 GB for 38 million points), which the second computer cannot.
- *The first* keeps the tree as now. It gathers for observers and checkpoints, solves the initial data, merges and regrids. Its memory therefore still limits the grid.
- *The second* keeps no fields at all: the boxes' sizes, places and parents, the lists of its own blocks, and page-locked buffers. States live on its card only. Whatever is sent to or from its blocks passes through buffers in slices of at most 64 MB, never a block or a level at once.
- `RefinedTree` allocates the fields of every box, also where only the layout is wanted, so moves on the second need a layout without fields: the first sends the shifts it has planned, and the second applies them to its list of boxes.
- With 64 MB slices, two each way, and the largest halo message (44 MB at 289³) twice each way, the buffers stay under 0.5 GB.

**The copy between cards.** `Mail` keeps its interface; a message has one of three ends: both cards here (as now), sent, or received.
- *Sending:* the packed slots go to page-locked memory on the copy stream; a writer thread waits for that and writes to the socket. *Receiving:* a reader thread fills page-locked memory all the time; the processor thread issues the inner pieces, then waits for the message, uploads it on the copy stream and issues the border. So S7's overlap hides the cable behind the inner pieces.
- *Wire format:* a header of 32 bytes (format, kind, running number, route, length, CRC-32C) and the values' bits, all little-endian, independent of CUDA and HIP. Plain TCP from the standard library, no delay; the checksum from a small crate or a few lines of our own.
- HIP has one stream here and its host copies block, so on the AMD card the upload waits for the inner pieces instead of running beside them. The values are the same; a second HIP stream is a later gain.

**When a side dies or the cable is pulled.** Each side sends a sign of life every second from a thread of its own. **10 seconds** of silence, a closed connection, or 120 seconds without the message due within a step end the run on both sides with an error naming the other computer, the level and what was awaited. While waiting for a command (the first may be searching for horizons) only the sign of life counts. The last checkpoint stays, and the
run resumes from it on one or on two computers. No reconnecting within a run.

**Speeds and memory.** Each process times its cards (S7) and reports free memory; the link is timed with 8 MB both ways at the start and logged. The planner gets the link's measured bandwidth for pairs of cards in different computers, may leave a level on one card, and counts the traffic between levels. If a card's share does not fit its memory, its weight is lowered until it does; if nothing fits, the error names card and bytes.
`roemer check --computers` prints the shares, the bytes per coarse step on the cable and the memory per card.

**As built, and where it differs from the design above (23 December).** All differences make the second computer simpler:
- *The first sends the plan* (boxes, cut planes, each block's card), not only a hash of it. Two processors can then not decide differently.
- *The second reads no run file.* Each step comes with the time step and the equations' numbers as the kernels take them. A different run file is therefore impossible instead of refused (N-e keeps version, kernel hash, addresses).
- *Slices of 4 MB*, not 64: the first can be on the cable while the last still leaves the card. Long transfers (blocks of the initial data, downloads) wait for the other side every 64 MB, so buffers cannot pile up.
- *Blocks travel with their halos* in downloads, since the card's memory is copied as it lies.
- *Matter:* vacuum and Maxwell fields. The other built-in fields carry parameters in their kernel source; a run with them on two computers is refused by name until their parameters travel too.

**Marks in emulation, two processes on 127.0.0.1** (the test program starts itself as the second):

| Mark | Test |
|---|---|
| N-a | the cases of GM1 to GM8 with 1 + 1, 2 + 1 and 1 + 2 cards, blocks in pieces and whole: 0 values differ from one card, over every box and time history |
| N-b, must fail | the wait for the upload left out: values change. A flipped bit, a message left out, one sent twice: an error on the receiving side |
| N-c | the seven golden vacuum cases on two processes: the recorded digests. One run stopped and resumed on 1, 2, 1 processes and on the processor: the recorded digest |
| N-d | the second killed, the first killed, and a relay that stops passing bytes, each at the start, during the initial data, within a stage, between levels, in a move, in a download and in a checkpoint: the survivor ends with the error within **15 s** (silence limit 10 s), leaves no process, and the last checkpoint resumes to the recorded digest |
| N-e | refused with a message: another version, kernel hash, run file or layout; a wildcard address; a connection from another address; a second connection; `--listen` without `--from` |
| N-f | halo bytes on the wire per stage equal the model's (3 × n² × 22 × 8 each way for a box cut once) plus headers, to the byte |
| N-g | memory on each card within 2 % of the estimate, cards limited to 24 and 16 GB (emulated): layout B merged gets shares that fit, or the error that names the card |
| N-i | the second process's processor memory (its peak resident size, without the emulated card's share, which is counted): under **1 GB** for layout B merged, and no more than 10 % higher when the first's tree doubles; without a card, in emulation, on R1 at M/32 if B does not fit the laptop |
| N-h | one process: values, golden runs and the short tests as before; the new short tests under 3 minutes with 4 threads |

**Results so far (23 December, the laptop, emulation).** *N-a, short:* a grid with Maxwell fields, a tree with fields and time histories, two chains that move and merge (1 + 1 cards); the tree also with 2 + 1 and 1 + 2: **0 values differ**. The whole matrices (`two_computers_match_one_card_grids_and_trees`, `_moves`, `_orders`) have not run yet. *N-b:* a flipped bit in values or header, a message left out and one sent twice are errors on the receiving side; without the wait for
the upload 63 954 of 790 614 values differ. *N-d, on bare messages only:* a relay that stops passing or closes ends both sides within the set silence.

*N-e:* met. Another version, other kernels, a caller from another address (told so; the waiting goes on), addresses that stand for every computer on either side, a second connection (refused by the system: nobody listens any more) and `--listen` without `--from`, each with its message on both sides. A different run file or layout cannot occur (see above).
The two computers now greet each other *before* the initial data are computed, so a refusal does not cost hours; the second then waits as long as the first shows signs of life. If it fails during the initial data, the first notices only when these are done.

*N-f:* met. A box cut once: 2 300 096 bytes each way in a step at 33³ and 19 872 064 at 97³, which is four stages of 3 × n² × 22 × 8 and the slices' headers to the byte, and 112 bytes for the order.

*N-g:* met, with shares that follow the memory: where a card would hold more than it has free (less 3 %), its share is lowered level by level, where that helps most; if nothing fits, the card that runs out says so with its number, the level and the bytes. R1 merged on cards in the ratio 24 : 16: equal shares would be 1.262 + 1.292 GB, too much for the second's 1.175 GB; planned and held 1.697 + 1.110 GB
(equal to the shown digits). Layout B on 24 + 16 GB, by the estimate: 5.9 + 5.9 GB apart; merged as in the plan (193³) 12.7 + 12.9 GB; the largest boxes the merger can give 18.9 + 15.3 GB after lowering, 16.6 + 16.7 before.

*N-c:* met. The seven golden vacuum cases on two processes give the recorded digests; so does `fx_vacuum` with one step each on one card, two computers, one card, two computers, and on two computers, the processor, two computers, the processor (`gpu/tests/golden_computers.rs`).

*N-d:* met. Nine moments × (second killed, first killed, cable stopped), 27 cases: the greeting, the initial data on their way, an order, within a stage, both directions between levels, the new layer of a moving box, a download and a checkpoint. After a kill the other ended within 0.4 s; after a stopped cable both ended after 10.2 to 10.3 s (mark 15), each error naming the other computer and what was awaited.
Every time the last checkpoint resumed on one card to the digest of the run that was not interrupted. Moves are not in the golden cases, so there the comparison is a run of its own on one card. The first version of the test took receipts for values, so its "download" and "checkpoint" fell into the initial data; corrected and run again. The 27 cases have a wall-clock limit and are marked ignored (5 minutes); one kill within a stage, without a limit, is in the normal suite.

*N-i:* met in emulation. Beside its emulated card's bytes the second process held at most 0.278 GB for R1 apart (2.67 million points) and 0.293 GB merged (4.86 million): 5 % more for a tree 1.8 times as large. Layout B does not fit the laptop.

*N-h:* open: the whole suite and the short tests' time on an idle machine. The two wall-clock tests run "alone" are open too: beside other helpers' work (load 15 on 8 threads) they fail, 81 ms against 50 for the cuts; the last undisturbed results are 0.12 to 0.14 s for a move (22 December) and 42 to 48 ms for the cuts.

If one of these is missed, the work stops there.

**Marks on the real cards** (scripts, started by hand; the AMD computer is at hand until about 5 January):

| Mark | Test |
|---|---|
| N-r1 | each card alone first: the block path against the one-card tree, 0 values differ (S0 part 3 on the RTX 4090; the same on the RX 9070 XT) |
| N-r2 | R1's boxes at M/32, 10 coarse steps with a move and a merge, NVIDIA + AMD in one run against the RTX 4090 alone: **0 values differ**, five times |
| N-r3 | the cable pulled by hand once: both end within 15 s; the run resumes from its checkpoint on the RTX 4090 alone and equals the run that was not interrupted |
| N-r4 | time per stage at 97³, 193³ and 289³ on one card and on both, the link's measured bandwidth and the time not hidden: reported, no mark. A grid that fits neither card alone (over 24 GB, under 40 GB) takes three coarse steps |

**N-r2: met (23 December, dd1484b5):** R1's boxes at M/32, holes at ±2.89, 10 coarse steps: five runs on both computers, each final checkpoint equal to the RTX 4090's alone but for the header's time and the checksum (0 differing bytes in 1.18 GB of values). Whole runs took 49 to 57 s, alone 56 s; the cable carried 0.244 GB/s.
- *The merge* came at t = 0.5, by the log. *Did a box also move?* Yes, at least one. Boxes that overlap at the start are merged when the tree is made, and a box's size changes only by a merge, so boxes can come to overlap later only if a centre has moved (`RefinedTree::follow_with`: move, then merge).
- *What this does not show:* a follow that ends in a merge goes over the first computer's processor (whole state down, moved and merged there, cut and sent anew). The cards' own way of moving boxes (`Order::Move`, new layers sent over the cable) is taken only by a follow without a merge. Whether one of the ten steps had such a follow the code does not decide, and the log does not say. In emulation it is tested (N-a).

**N-r3: met (24 December, dd1484b5; a checkpoint every 45 s instead of every 15 minutes, so that there was one).** The Author pulled the cable by hand at 00:06:27.25. The first computer ended at 00:06:37.24 and the second at 00:06:36.91, after 10.0 and 9.7 s (mark 15), each naming the other and what it was waiting for.
The run went on from its checkpoint on the RTX 4090 alone, from t = 17 to 100. Against the run that was not interrupted: all grid values and all 201 rows of the track equal; the files differ only in the record of the resumption, the times and the checksum.
- *Found on the way:* `roemer assist --again` ended, because its address went away with the cable. Since 1a6bed2e it waits for the address. That is tested with a stand-in, not yet with a cable.

**N-r4: reported (23 December, dd1484b5, so with the timed block of the second run in 4t).** 40 steps of one grid, seconds of evolution; "alone" is the one-card path of `roemer run` on the RTX 4090. The first computer's processor was fully loaded with other work, so the times are rough.

| Points | Alone | On both | A step on both, from the evolution time | Predicted | Off |
|---|---|---|---|---|---|
| 97³ | 2.8 s | 3.5 s | 0.088 s | 0.065 s | -26 % |
| 193³ | 27.1 s | 15.2 s | 0.380 s | 0.365 s | -4 % |
| 289³ | out of memory | 46.4 s | 1.16 s | 1.130 s | -3 % |

- The cable carried 0.28 to 0.33 GB/s. 97³ is slower on both than alone.
- *The gain at 193³ is about 1.5, not 1.8:* alone in blocks a step took 0.562 s in 4t (idle computer), here alone 0.68 s; 0.562 / 0.380 = 1.48.
- *Not done:* the time per stage and the time not hidden, and a grid that fits neither card alone (289³ does not fit the one-card path of the RTX 4090; in blocks it does, see 4u).
- Two gaps showed; see 4u. The grid that fits neither card alone ran there too.

**Order of work, about 3 to 4 hours of agent time, most of it builds and emulated tests:** wire format and link with their tests (N-b, N-d on bare messages); the three ends of a message and the second process (N-a); the run file, start and refusals (N-e); resume and failures in whole runs (N-c, N-d); planner and memory (N-f, N-g); scripts and the guide's page.

**Risks.** The two cards must round alike: each was compared with the processor before, but on the RX 9070 XT the block kernels have never run (N-r1 comes first for that reason). The first computer holds the whole tree in processor memory, so that, not the two cards together, may limit the grid; observers that read from the cards level by level would lift it later. A home network that is also used for other things makes times worthless, not values. 

**Where the code will depart from the public description** (levels cut one by one, blocks as large as possible, inner points while borders travel, static shares by speed): a level may stay whole on one card when the cable costs more than it saves, and a share may be smaller than the card's speed allows when its memory is too small. S7 itself agrees with the page. This section replaces the wish for 1.6 × in R3; S8b and S9 stay for performance only.

### 4l. S7c: aligned cuts, and the traffic between levels hidden. Marks fixed before the code (22 December)

After S7b's values are right, before its speed is published. Over a cable the traffic between levels matters: a merged box of n points sends, per step, (n−12)³/8 restricted points once in two steps and about 6 (n/2+2)² × 5 points of the parent three times in two steps. If parent and child were cut independently, half of it would cross.

- **Aligned cuts.** Parent and child get their cut planes at the same place in space, so a restricted point usually stays on its card. For equal cards and boxes round one centre the present cuts (halves along x) are aligned already. For unequal cards they are not: pieces are equal, so shares come from the number of blocks. New: planes at any grid point,
  placed by speed, one plane per level chosen with its parent's; the planner weighs balance against what crosses. A level may also stay whole on the faster card, together with the levels below it.
- **Hiding it.** The parent's states before its step are sent while the parent steps; the state after it while the child computes its first inner points; the restricted points while the parent computes the inner points that do not read them. This needs mail of its own for traffic that is still under way when the halos travel.
- **Less of it.** The parent's state before last is sent again every step though the child had it as "before" one step earlier: the two patches change places instead (not after a move). A third of the patch traffic goes.

| Mark | Test |
|---|---|
| C-a | all cases of N-a, latest and 20 random orders: identical. Each new wait left out: values change |
| C-b | of the points passed between levels, those that cross: two equal cards at most **2 %**; cards of speed 1 : 0.6 at most **15 %** (R1 at M/32, A and B, merged; counted by the code) |
| C-c | no wait for a parent's state before the child's first inner points have been issued, none for restricted points before the parent's (order of the calls, checked in emulation) |
| C-e | the case "B, holes apart, 1 : 0.6, 2.5 Gb/s" below: the planner compares all three ways with the link's measured bandwidth, takes the quickest, and never the first; after the merger it cuts |
| C-d | the model's speed for B merged at 2.5 Gb/s on 1 : 0.6: not worse than S7b's on any level, the choice "whole on the faster card" included |

**Added before the code (23 December): what is counted, and the design in detail.**

| Mark | Test |
|---|---|
| C-f | **points between levels, counted by the code before (6c2d818) and after:** R1, A and B, every phase of `domain_decomposition_model.py` (0 to all levels merged), two cards, equal and 1 : 0.6, 15 GB/s and 2.5 Gb/s; separate boxes also with the holes turned by 45° and 90°. Given: points passed, points that cross, share, MB per coarse step. The count is exactly what the messages of a run in emulation carry. After: in no case more bytes cross than before |
| C-g | choosing for all levels of B merged on 8 cards, and on 2 unequal ones: under **50 ms** on one laptop thread (R-e, now for all levels together) |
| C-h | memory still within 2 % of the estimate; one card's memory and calls unchanged |
| C-i | the model with the traffic between levels: a coarse step of no layout of C-f predicted slower than with the cuts of 6c2d818 |

C-b's 2 % and 15 % are for the bytes of a coarse step, all levels together, both directions, whatever the planner chose; the choice "a level whole on one card" is reported beside "always cut".

- *What crosses, three kinds.* The state **before** the parent's step is packed after its first exchange of halos: a parent block's halo then holds 3 points beyond the plane, so a patch at an aligned plane finds all its points on its own card. The state **after** the step has no filled halo yet: its patches cross in a layer of about 3 points. The state before last is not sent (the patches change places). **Restricted** points cross where the planes differ.
- *Restricted points under way while the parent starts its next step.* Its first halos are sent at once, with the restricted points of other cards still missing in them; the sender of such a point also sends it to the halos that hold a copy, which are mended after the halos have come. Points whose stencils read a missing point form a piece of their own, computed after the wait.
- *Where nothing can hide the restriction, said before the code:* after the parent's **second** half step its own restriction follows at once and reads these points, so the wait comes before that; the same at the end of a coarse step. C-c is meant for the other half. A state before last that the child does not have (first step, after a move) is waited for at once.
- *Mail.* Halos, the two states and the restriction get mail of their own, but only on levels where something crosses.
- *The planner* takes all levels together: from the finest to the coarsest it keeps the best chains of cuts, judged by stage times plus the traffic between neighbours in the chain. Candidates per level: the present ones; boxes strung along an axis and cut at the cards' shares, so at most one box per card boundary is cut; whole boxes on any cards; grids of unequal pieces; and all of these with their planes moved towards the finer level's.
- *Not part of this step:* cutting again while the holes go round each other. Cuts stay with their boxes, as decided in section 2; what crosses after a quarter and half a turn is counted and reported.

**Two boxes on two unequal cards.** The planner must also weigh whole boxes with unequal loads. B's levels with two boxes of 89³, RTX 4090 + RX 9070 XT at 2.5 Gb/s, per stage [model, block path]:

| | Computing | Borders | Stage |
|---|---|---|---|
| both boxes cut by speed | 13.3 ms | 8.4 MB, 26.8 ms | 26.8 ms |
| one whole box on each | 10.7 and 17.8 ms | none | 17.8 ms |
| one box cut: the faster card has a whole box and a quarter of the other | 13.3 ms | 4.2 MB, 13.4 ms | about 13.4 ms, and a little traffic between levels |
| merged, 193³, cut | 64.5 ms | 63 ms | 64.5 ms |

(With 22.5 ns per point, the present one-card tree's, the first two come out as 26.8 and 26.5 ms.) The present planner already tries whole boxes, and since it fills the cards along the curve it cuts at most one of two boxes for two cards. It knows neither the link's speed nor the traffic between levels: both are new.

**The whole-run calculation, checked** (`benchmarks/tools/domain_decomposition_model.py`, against section 3's model and the code). Its structure is right: shares, steps, borders hidden, phases. Seven points, the first two large:
1. *Time per point.* 22.5 ns is the present one-card tree. Several cards use the block path, for which S0 gives 83 µs per box and stage + 13.7 ns per interior point + 20.6 ns per band point. With these one RTX 4090 needs about 4.0 h for A instead of 5.8, and 30 h for B instead of 46 (B does not fit it when merged). Computing gets shorter, so the cable's share grows.
2. *Traffic between levels, twice too much:* the crossing half goes both ways at once, so each direction carries a quarter of all, not half (`/ (g / 2)` should be `/ g`). Section 3's model has the same error.
3. *Cuts taken as independent* (the factor 1 − 1/g). For equal cards and merged boxes the code's cuts are aligned; for 1 : 0.6 not.
4. *Parent patches, too little:* the code sends three states per parent step, so 1.5 per child step, not 1; a band's patch is about 5 parent points thick. Section 3 has this too.
5. *Memory* counts halos of 48³ blocks (1.42). Blocks are larger now; the figures should come from `roemer check --gpus`.
6. *Small levels are always cut.* With a slow cable the planner leaves them on one card, which changes A most.
7. *Delays* of messages between levels are left out (small).

With 1 to 4 changed [model, whole runs; "waiting" = share not hidden]:

| Run, cards | Cable | independent cuts | aligned cuts |
|---|---|---|---|
| A, 2 × RTX 4090 | 2.5 Gb/s | 6.2 h, 68 % | 4.5 h, 55 % (one card alone: 4.0 h) |
| | 10 Gb/s | 2.5 h, 20 % | 2.0 h, 2 % |
| B, 2 × RTX 4090 | 2.5 Gb/s | 28 h, 46 % | 19 h, 21 % |
| | 10 Gb/s | 17 h, 14 % | 15 h, 1 % |
| B, RTX 4090 + RX 9070 XT | 2.5 Gb/s | 29 h, 36 % | 22 h, 16 % |
| | 10 Gb/s | 21 h, 11 % | 19 h, 3 % |

(Aligned: 2 % crossing for equal cards, 12 % for 1 : 0.6, an estimate made before the count; the counted values are in the results below, and this table has not been calculated again with them. The RX 9070 XT's 0.6 comes from the plain right-hand side.) So on 2.5 Gb/s aligned cuts are worth more than any other step here for a grid like B, and A should stay on one card.

**Results of S7c (23 December, emulation only; nothing here was run on a real card).** `gpu/src/multi/align.rs` chooses the cuts, `between.rs` lists the points; tests in `gpu/src/multi/tests/between.rs`.

*Counted: points between levels that go to the other card, all levels, one coarse step, two cards.* "Before" is 6c2d818. The state before last is no longer sent, so fewer points are passed at all: compare the MB, not only the shares.

| All boxes merged | Cards | before | now, 15 GB/s | now, 2.5 Gb/s |
|---|---|---|---|---|
| R1, M/32 | 1 : 1 | 3.00 %, 92.0 MB | **1.32 %**, 30.7 MB | whole on one card, 0 |
| A | 1 : 1 | 2.95 %, 759.1 MB | **1.30 %**, 253.0 MB | whole on one card, 0 |
| B | 1 : 1 | 1.09 %, 763.9 MB | **0.44 %**, 254.6 MB | 0.44 %, 254.6 MB |
| R1, M/32 | 1 : 0.6 | 13.18 %, 416.4 MB | **11.98 %**, 278.1 MB | whole on the faster, 0 |
| A | 1 : 0.6 | 13.53 %, 3583.9 MB | **10.84 %**, 2116.4 MB | whole on the faster, 0 |
| B | 1 : 0.6 | 1.36 %, 981.1 MB | **11.12 %**, 6452.8 MB | **0.44 %**, 259.7 MB |

| No box merged, holes along x | Cards | before | now, 15 GB/s | now, 2.5 Gb/s |
|---|---|---|---|---|
| R1 | 1 : 1 | 1.02 %, 11.5 MB | 0.48 %, 3.8 MB | 5.65 %, 44.9 MB (coarse levels whole on one card) |
| A | 1 : 1 | 0.14 %, 11.5 MB | 0.07 %, 3.8 MB | 0.77 %, 44.9 MB (the same) |
| B | 1 : 1 | 0.08 %, 17.5 MB | 0.04 %, 5.8 MB | 0.04 %, 5.8 MB |
| R1 | 1 : 0.6 | 9.12 %, 119.5 MB | 10.44 %, 86.1 MB | 5.65 %, 44.9 MB |
| A | 1 : 0.6 | 7.48 %, 737.0 MB | 8.76 %, 529.9 MB | 0.77 %, 44.9 MB |
| B | 1 : 0.6 | 2.02 %, 451.9 MB | 11.62 %, 1874.5 MB | 0.99 %, 159.1 MB |

So the estimate of 2 % for equal cards was too high once merged (0.4 to 1.3 %), and 12 % for 1 : 0.6 is about right with a fast link (8.8 to 13.8 % over all phases), but far too high for B at 2.5 Gb/s (0.4 to 1.0 %), where the planner chooses other cuts. One number for all links does not describe it.

| Mark | Result |
|---|---|
| C-a | one computer, 1 to 4 emulated cards: **met**, 0 values differ in the whole matrices of trees, moves and mergers, regridding (2 to 4 cards), and in the latest and 20 random orders. Two computers: only the short cases, 0 differ; **the three whole matrices of N-a were not run with S7c.** Each new wait or repair left out changes values (between 1 461 704 and 2 016 954 of 6 139 958) |
| C-b | **met:** at most 1.32 % (mark 2 %) and 11.98 % (mark 15 %), merged. Before the merger, at 2.5 Gb/s with coarse levels whole on one card, up to 12.6 % cross for equal cards (R1, two levels merged); the mark did not cover that case |
| C-c | met in emulation: all 7 waits for parents' states come after inner points; of 3 waits for restricted points one is behind inner points, the 2 others are the case named above that nothing can hide |
| C-d | met: B merged, 1 : 0.6, 2.5 Gb/s: no level slower; the step 195.5 → 155.6 s [model] |
| C-e | met for a whole coarse step: both boxes cut on every level 72.7 s, one box on each card 39.2 s, one of them cut 44.3 s, **chosen 38.6 s** (a mixture; per level never both cut); after the merger every level is cut. Per stage of one level of 89³: both cut 32.0 ms, one on each card 17.8 ms, one of them cut 17.5 ms, chosen 17.5 to 18.0 ms: up to 3 % behind the quickest for that level alone, because the choice counts the traffic between levels. So the test compares whole steps; **read per level, "takes the quickest" is missed.** (The table above has 26.8, 17.8 and 13.4 ms: it leaves out packing and the outer bands, which cannot hide the borders.) |
| C-f | count = messages of an emulated run: met. **"In no case more bytes cross than before": missed in 19 of 92 cases**, and it stays missed. R1 and A, equal cards, 2.5 Gb/s, not all merged (11): coarse levels stay whole on one card, which saves far more border traffic than it adds between levels. B, 1 : 0.6, 15 GB/s (8): one plane by speed instead of eight equal pieces shared 5 : 3, which happened to be aligned; borders fall (merged 104.2 → 79.7 GB), so the sum falls and the step is predicted 3 % quicker |
| C-g | met: 47.3 ms for 8 cards and 8.7 ms for 2 unequal ones, the best of 20, on a laptop busy with other work. Missed at first (70.5 and 100.7 ms); then cuts that cannot win any more were skipped, which gives the same cuts and counts in all cases of C-f. **The margin for 8 cards is small.** With the cards' memory to look at, counting the bytes takes 2 to 4 s more for B at the start of a run, and **49 s where the shares by speed do not fit** (B merged at most, equal speeds, 24 and 16 GB; same busy laptop). That is outside the mark but worth shortening |
| C-h | met: 0.000 % off the estimate, W and R1 separate and merged, 1 to 4 cards |
| C-i | met in every case |

- *Predicted seconds of a coarse step* [model, before → now], merged, 1 : 0.6: 15 GB/s R1 4.52 → 4.32, A 38.0 → 36.3, B 135.5 → 131.6; 2.5 Gb/s R1 12.7 → 6.6, A 106.7 → 55.7, B 195.5 → 155.6. Equal cards: 15 GB/s unchanged; 2.5 Gb/s R1 9.0 → 6.6, A 74.5 → 55.7 (one card alone), B 145.4 unchanged.
- *Cuts are not renewed while the holes go round.* After half a turn, against cutting again: 2.5 Gb/s B 24.93 against 24.13 s (equal) and 39.39 against 38.62 s (1 : 0.6), 3 and 2 %; all else at most 0.3 % [model].
- *Two bugs on the way, both found by tests with moves or two computers:* after a move the full resend of the state before last wrote over mail not yet read; at the end of a coarse step restricted points meant only for halos stayed on the cable and were taken for the next order.
- *A wait whose absence is hard to see.* Without the wait before a card's mail is used again (`MailInUse`) values changed in one of the first 11 random orders of a uniform grid, but in none of 6 on a refined tree. That it is needed between levels is therefore not shown by a test.
- *The link's speed* comes from the planner's numbers (4o): each pair of cards has its own delay and speed, measured or given.
- *To change with these numbers:* `crossing = 0.02 if equal else 0.12` in `benchmarks/tools/domain_decomposition_model.py`, which also still counts three states per parent step; now it is two, and the older of them hardly crosses at aligned planes.

**Joined with the planner of 4o (23 December, emulation only).** `align.rs` now takes every number from the machine as it was measured or given: each card's time per launch, point, border and band point, and the delay and speed of each pair of cards; what goes between two computers shares one cable. The planner asks it for the plan of all cards and of each computer's cards, compares these with one card alone, and then looks at memory and idle cards as before.

- *Marks again with these numbers.* C-b, C-d, C-e: met (C-b at most 1.32 % and 11.41 %; R1's 11.98 % became 11.41 % because one plane moved). **C-i was missed first** in 2 of 92 cases, by 0.013 % of a step (R1) and 0.002 % (A), both with the boxes apart, turned by 90°, equal cards, 15 GB/s. The search leaves out copies between levels that stay on their card, the prediction counts them. The last comparison, all levels together against every level for itself, now counts them too; the mark is unchanged and then met. C-f: still more bytes than before in 19 of 92 cases. C-c: the same waits. C-g: 37 ms for 8 cards and 5.7 ms for 2 unequal ones, the best of 20 on the busy laptop.
- *Too little memory.* Bytes are counted from bricks, the same to the byte in the four plans compared, and the share of a card that is too full is cut in proportion instead of by 5 %. Layout B, merged at most, on 24 and 16 GB: 0.2 s instead of 49 s, 19.1 + 15.5 GB.
- *Values.* 0 differ in the short `multi::` tests (52), the golden runs on several cards (14) and on two computers (10). The whole matrices were not run.
- *A test changed:* `too_little_memory_is_an_error` looks for a limit at which level 2 no longer fits; half the peak is now enough for all levels, so it searches for that limit.
- *The 10 % rule for idle cards (P-k) comes after this choice.* With a slow cable and small boxes the planner may therefore use both cards where the tables above say "whole on one card". The marks C-b to C-i are judged on the choice before that rule.

### 4m. What the timing program records

`decomposition_speed`, an example of the GPU crate built with S7b from `block_speed` and `parts_of_a_step`; one JSON line per layout, level and card, so that the page can show measured beside calculated:
- *undisturbed:* seconds of each of three coarse steps, the first not counted;
- *per level, from one further step in which every part is waited for:* computing (inner, border), packing and unpacking, sending (bytes, messages, seconds on the link), band filling, traffic between levels; and in the undisturbed steps the seconds the processor waited for messages that had not arrived, which is the time not hidden;
- *memory:* bytes on each card, estimated and as the driver reports them; resident processor memory of each process, now and at its peak;
- *set-up:* cards, speeds, cuts, the link's measured bandwidth and delay, version.

The parts are measured in a step of their own because waiting for each part removes the overlap; their sum is never published as a run time.

**How to run** (the part for one process: one card, or several in one computer). Night 1 of section 4n, on the computer with the RTX 4090, nothing else on the card; it fetches nothing, and `END` is optional:

```sh
END="today 05:45" benchmarks/runs/multi_gpu/night1.sh ~/runs/multi_gpu_night1
```

One layout by hand, and the whole-run times from the lines (repeat `--out` with the same file to add to it):

```sh
cargo run --release -p numerical-relativity-gpu --example decomposition_speed -- --layout A --phases 0,6 --out times.jsonl
python3 benchmarks/tools/decomposition_time.py times.jsonl
```

- `--estimate` prints boxes, memory and calculated times without a card. A layout that does not fit is refused before anything is allocated, with its size and what is free.
- Both paths take the same steps from the same data, and the states are compared bit for bit by their digest (`"digest"`).
- By the estimate B in blocks needs 11.5 GB with separate boxes and 24.8 GB with all levels merged, less than section 3's 35 GB: the RTX 4090's 24 GiB (25.8 GB) may just hold all its phases. The program asks the driver.
- With several cards the seconds of a part are the slowest card's. *Not recorded yet:* seconds on the link, its bandwidth and delay, and the time the processor waits for messages; they belong to the part for two processes.
- R1's 3043 s include reading the whole shift from the card after every coarse step (release 0.12.0). The program times that by itself and the script shows it beside the comparison, not in it.

### 4n. S9, first part: our own two machines, before any rental

| Night | Runs | Decides |
|---|---|---|
| 1, RTX 4090 alone | R1 at M/32, its four phases, one-card tree and blocks; A, its layouts with 0 to 6 merged levels; B with 0 to 2 merged levels if `check` says they fit | **the extrapolation: within 10 % of 3043 s** with the one-card tree. Blocks: reported. Then A's whole time is extrapolated from measurements |
| 2, both machines over the cable | link speed; N-r1 to N-r4; R1 and A cut and as the planner chooses; B, all layouts, merged ones with both cards' memory | B's whole time on 4090 + 9070 XT, measured per phase, beside the calculation. How far the calculation is off per level goes on the page, whatever it is |

By the block constants a coarse step takes 13 to 56 s for A and 46 to 208 s for B on one RTX 4090 [model], so night 1 needs about 15 minutes of stepping for A and 10 for B's separate layouts, night 2 about 1 to 1½ hours. A night's window is 00:00 to 05:45. If the 10 % mark is missed, no whole-run time is published until the cause is known; rentals (S8b, the rest of S9) are asked for only after night 2, and only for what our two
cards cannot show: equal cards, faster links, H100s.

### 4o. S7b-M: the planner measures its numbers. Design and marks, fixed before the code (23 December)

The Author's requirement: every number the planner uses is detected or measured at the start, on every computer; nothing known about the RTX 4090 is taken for another card. The choice still never changes a result, only its speed. Built after N-a (values first), before the marks on the real cards.

**What is measured, where, and what it decides**

| Number | How, at the start of a run | Decides |
|---|---|---|
| per card: seconds per launch, per inner point, per halo point, per band point | the block kernels themselves on small blocks: the stage at 16³, 32³ and 64³ (launch and point from a straight line), packing and unpacking a 64² × 3 layer, band filling of a 64³ block; each several times, the smallest time counts. Also when all cards have the same name: one of them may be shared, slowed or hot | cuts, shares |
| per pair of cards: delay of a message and bytes per second each way | 8 bytes and 8 MB both ways at once, by the route a halo takes: card to card in one computer; card, page-locked memory, cable, card between two | cuts, pieces, a level whole on one card |
| free memory of each card | the driver | shares; an error if nothing fits |
| free processor memory of each computer | `MemAvailable`, against what that process will hold: the tree, histories and staging buffers (first), buffers (second) | an error before the run starts |
| processor cores and threads | as today | reported only |

- **One set of numbers.** The first computer asks the second for its measurements, plans, and sends the plan: the boxes, their cuts and each block's card. The second never plans, so two processors cannot decide differently. (This replaces "both work out the same cuts" in 4k; the second then needs no run file either, only the numbers of the equations with each step, so a different run file cannot happen.)
- **When.** Once at the start of a run and at a resume, not again when boxes change: a later measurement would find the cards busy.
- **Shown** by the log and by `roemer check`: each number, its source ("measured", "from the run file", "from FILE"), the cuts, and per level what limits it: computing, copies between cards, band filling; and for the run which memory is nearest its limit.
- **Overriding.** `[device.machine]` in the run file sets any of them; `roemer check --measure FILE` writes the measured set, `machine = "FILE"` uses one, also for cards and computers one does not have (then `check` plans; `run` refuses if the cards are fewer). Outside the checkpoint identity like all of `[device]`.
- **The constants in `model.rs`** remain only as a saved set, named after the RTX 4090, for the tests of the planner. A run never falls back to them: a measurement that fails is an error.

| Mark | Test |
|---|---|
| P-a | **predicted time of a coarse step within 15 % of the measured one, on each card alone:** RTX 4090 and RX 9070 XT, R1's boxes at M/32 separate and merged, and one 193³ box (the prediction is written down by the program before it steps) |
| P-b | the same for both computers together, within **25 %** (the cable is shared with nothing else) |
| P-c | measuring takes at most **5 s** per computer in all, compiling not counted, and at most 200 MB of a card's memory, freed again |
| P-d | repeated five times on an idle card: each constant within 10 % of its median, and the chosen cuts the same or predicted within 3 % of each other |
| P-e | two very different saved sets (a card ten times slower, a cable a hundred times slower): other cuts, 0 values differ |
| P-f | too little processor memory or card memory (limits set in emulation): the error names computer, what is needed and what is free, before the first step |
| P-g | search of the sources: no constant of a card is read outside the saved set |
| P-h | the chosen plan, on each card and on both, at most 5 % slower than the best of the plans tried by hand at 97³ and 193³ (whole, halves, quarters) |

If P-a is missed, the cause is looked for before the planner is trusted; until then the log says that its prediction is unreliable.

**Results (23 December, in emulation; no part of this has run on a real card)**

| Mark | Result |
|---|---|
| P-a | **not run** (needs the cards). A rehearsal with numbers recorded on the RTX 4090 on 22 December: launch and point from single blocks of 24³, 32³ and 97³ (S0) give 94.8 µs and 13.2 ns; R1's step is then predicted as 1.787 s apart (measured 1.842 s, −3.0 %) and 6.311 s merged (measured 6.307 s, +0.1 %). The time per band point (18.6 ns) was fitted to the merged step, so the second figure is no independent check, and the first only in part |
| P-b | **not run** (needs both cards and the cable) |
| P-c | **time not run**; memory by count, not observed on a card: the largest timed block takes 166 MB with 22 fields and at most 189 MB (30 fields), and the side is reduced so that it stays below 190 MB. It is freed before the copies are timed (16 MB) |
| P-d | **not run** (needs an idle card) |
| P-e | met: a card ten times slower gets no part, copies a hundred times slower leave everything on one card, the saved set shares every level; two steps of the small tree, **0 of 6 139 958 values differ** each time. The same with two processes over a socket, for measured numbers, a quick cable and a very slow one |
| P-f | met: too little memory of a card (given, and as the emulated driver reports it) or of the processor, on either computer, stops the run before its first step; the error names the computer, the need and what is free, with the source of that number |
| P-g | met: a test reads the sources that plan (`model.rs`, `planner.rs`, `layout.rs`, `cuts.rs`, `tree.rs`, `run.rs`, `pair.rs`, `stage.rs`). It finds no such constant, and the saved set only where `roemer check` plans without a card |
| P-h | **not run** (needs the cards) |

The log and `roemer check` say with every prediction that it has not yet been checked against measured steps. That sentence goes when P-a is met.
(It was met on the third run, 4t; the sentence now says what was checked.)

The marks that need a card are one ignored test, `multi::planner::tests::the_planners_marks_on_real_cards`. It prints the prediction before it steps, a verdict for every mark, and fails at the end if one is missed. Nothing else may run on the cards:

```sh
# P-a, P-c, P-d, P-h on each card of a computer (AMD: --features hip)
NR_REQUIRE_GPU=1 cargo test --release -p numerical-relativity-gpu --lib -- --ignored --nocapture --test-threads=1 the_planners_marks_on_real_cards
# also P-b, and P-h on both; the other computer waits at ADDRESS:PORT for runs (it must accept one after another)
NR_OTHER_COMPUTER=ADDRESS:PORT NR_REQUIRE_GPU=1 cargo test --release -p numerical-relativity-gpu --lib -- --ignored --nocapture --test-threads=1 the_planners_marks_on_real_cards
```

**Different from the design above**

- A run on one card (`gpus = 1`) does not measure: it does not use the blocks.
- The cable is timed with the first card of each computer only; with several cards in one of them the others are taken to be the same.
- "What limits the run" is decided by asking what copies at no cost would save, other cuts included: more than 10 % means the copies (or the network), less means the cards' speed. The 10 % is a choice of words, no part of the plan.
- Where a card's memory is too small for its share, its share and then the blocks are made smaller. The first plans that fit are compared and the quickest is taken; it is not a search of all plans.
- `roemer check` times the cards that are there. It takes a missing card to be like the first one, with the saved connections (assumed 40 µs and 15 GB/s, never measured), and uses the saved set for everything only with no card at all; each number is labelled with its source.
- The estimate of a card's memory while planning is counted from the bricks alone, not from the exact lists: the same to the byte in the four plans compared, and planning R1's merged boxes takes 0.0 to 6.6 ms on 1 to 4 cards.
- R-e (4h, choosing in under 50 ms) could not be judged on the busy laptop: 68 to 199 ms with this code and 70 to 175 ms with the code before it, taken in turn at a load of about 14 on 4 cores. It has to be repeated on an idle computer.
- Joined with S7b (`roemer assist`): shares that fit each card's memory (N-g, `memory::fitting`) are now one of the planner's choices where the quickest plan does not fit. N-g's error for memory that is too small comes before anything is allocated and names computer, card, need and what is free, no longer level and array. The golden runs on two computers give the numbers (two equal cards, a quick cable), so that what travels is always the same; the runs in legs measure theirs.
- The 0.2 s limit on a move (now `a_move_takes_the_processor_less_than_200_ms`) was missed too on the busy laptop (0.19 to 0.29 s merged). Planning is at most 6.6 ms of that. The code before this step was not timed beside it, so this also has to be repeated on an idle computer.

**Steadier measuring (S7b-M2). Design and marks, fixed before the code (23 December)**

Found with S7b-M: beside other programs a constant came out up to 25 times its median, and a card got no part of a small level.

- **Several short timings.** Everything timed on a card (the stage at three sizes, the layer, the band) is timed in three passes over all of it, at least nine timings of each in all, so that a disturbance of a moment does not hit all timings of one thing. The *smallest* counts: other work only adds time. How far they scatter is the *middle* timing over the smallest one; a card's scatter is its largest. If at least half of the timings are close to the smallest, the smallest is not a lucky one.
- **A factor of 1.25** is the most that is trusted. Above it the card is taken to be shared with other work: if the program has saved numbers for exactly this card model (name as the driver gives it) and number of fields, these are used for its four speeds, never for its free memory; else the smallest timings are used. Either way a warning in the log and in `roemer check` names the card, the factor and which numbers are used. This changes 4o's "a run never falls back to the saved set": now it does, for the same model only, and says so. Given numbers go before both.
- **What it cannot see:** a card that is slowed evenly for the whole time of the measurement. Then its numbers are what it can do at that time.
- **The cable and the copies** are timed as before, the smallest counts; the 8 MB copies' scatter above 1.25 gives the warning only.
- **No card without any part** of the run (at least one block on some level), unless the quickest plan found that gives every card a part takes more than **10 %** longer (by the model). The log says by how much. Unchanged: with too little memory what fits decides.
- **The real number of fields.** Boson stars have 32 fields per point, Proca stars 44, Maxwell fields 28. A run already counts its own fields for memory and borders and times its own kernel; 22 is still assumed by `roemer check` (it times the vacuum kernel), by `--measure`, and wherever a set measured with 22 fields is used for more. Now: `check` times the kernel of the run file's equations; a set says for how many fields it was measured (`fields`, 22 if absent); used for another number, its times per point, border point and band point are scaled by the ratio of the fields, and the source says so. That scaling is a guess for the stage: matter's own terms cost more than a field that is only carried.

| Mark | Test |
|---|---|
| P-i | timings of a known card with 3 % noise, each lengthened by a random factor of 1 to 30 with a chance of 0, 10, 30, 50, 70 or 90 %, 1000 fixed random sequences for each, with 33 timings of each thing (about what 3 s allow on a card like the RTX 4090) and with 9 (the least): **never** is a set trusted whose predicted stage time of a block of 24³, 48³ or 97³ is more than 10 % off; with 33 timings and a chance up to 30 % at most 5 % of the sets are distrusted |
| P-j | a distrusted card of a known model gets the saved speeds and its own free memory, one of an unknown model (or with other fields) its smallest timings; the source of each number and the warning say so; the same through the second computer |
| P-k | cards in the ratio 1 : 1 to 1 : 0.02 and links from 15 to 0.003 GB/s, R1 apart and merged and layout B: a card has no part only if the best plan found with all cards is predicted more than 10 % slower, and the chosen plan is never more than 10 % slower than the quickest. Two equal emulated cards measured 20 times on the busy laptop: both have a part every time, or the log says what it would cost |
| P-l | P-c still holds: at most 200 MB by count, and in emulation at most 2 s per card (the time on a real card is P-c's); 0 values differ with saved speeds after a distrusted measurement |
| P-m | trees with 22, 28, 32 (boson star) and 44 fields (Proca star) on two emulated cards: the bytes held on each card within 2 % of the plan's, border bytes in the plan 8 × fields per point, the kernel timed is the run's own; `check` on a run file with these fields plans the same bytes; a 22-field set used for 44 fields gives twice the times per point and says so; 0 values differ between two sets of cuts |

**Results (23 December, in emulation on the busy laptop; not on a real card)**

| Mark | Result |
|---|---|
| P-i | met: of 12 000 sets no trusted one was wrong (largest error 2.1 %). With 33 timings 0, 0 and 3.1 % of the sets are distrusted at a chance of 0, 10 and 30 %, 97 % at 50 %. With only 9 timings 39 % are distrusted at 30 % |
| P-j | met |
| P-k | met: in 90 cases the second card has no part in 23, each time because one would cost more than 10 %. 20 measurements of two equal cards on the busy laptop: both had a part every time (a warning in 4 to 16 of the 20). Layout B needs more than the 24 GB of one card, so the test gives both cards 48 GB; with less, what fits decides |
| P-l | met: at most 1.2 s for two emulated cards; memory by count as P-c (one block at a time, below 190 MB with 22 to 44 fields); **0 of 6 139 958 values differ** with saved speeds after a distrusted measurement |
| P-m | met: bytes held against planned at most 0.3 % off with 22, 28, 32 and 44 fields; **0 values differ** between two sets of cuts, and none from the processor. `check` on a run file is tested with 32 fields (boson stars) only |

- **An older assertion no longer holds, because of the 10 % rule.** The planner's test asserted that a plan is never slower, by the model, than the first card alone. R1's merged boxes with 0.3 GB/s between the cards now take 6.73 s on both against 6.65 s on one (1.2 % longer). The test now allows 10 % if every card has a part. P-h's 5 % is unchanged and could be missed for the same reason; the cards decide.
- `roemer check --measure` measures with vacuum's 22 fields. The file says so.

### 4p. Must every border be sent at every stage? Three ways to send less (23 December)

**Decided by the Author (D62, 23 December):** borders stay 3 layers per stage; the border of 12 points (way 2) is dropped for good; nothing inexact (way 3). Compression (way 1, S7b-Z) is approved, but built only if N-r1 and N-r2 show that the link limits real runs.

A border at 193³ is 20 MB each way and stage, 63 ms at 2.5 Gb/s. The first two ways keep every bit; the third does not.

**1. Lossless compression: worth building, but not in the plain form.** Measured on borders of two evolving black holes (Brill–Lindquist data, 0.5 each at x = ±1; three nested boxes of 97³, h = 1/4 to 1/16; three layers beside the cut x = 0, every stage of the last three of 8 coarse steps, 22 fields; one thread of an i7-1185G7 that was also busy with other work; pieces of 128 kB; every value came back identical):

| How | Smaller by, level 2 and 3 | One thread, packing and unpacking |
|---|---|---|
| values as they lie, bytes shuffled, zstd −3 (the quick test's way) | **1.07 and 1.09** | 0.3 to 0.6 and 1.1 to 2.1 GB/s |
| difference to the neighbours along a line or in the plane | 1.07 to 1.11 | 0.3 to 0.6 and 1.3 to 2.3 GB/s |
| difference to the value extrapolated from the last three steps (cubic), zstd −1 | 1.55 and 1.59 | 0.4 to 0.5 and 0.5 to 0.7 GB/s |
| difference to the value **predicted from the Runge–Kutta stages both sides already have**, zstd −1 | 1.79 and 1.86 | 0.3 to 0.4 and 0.4 to 0.5 GB/s |
| the same, corrected by the prediction's error one step earlier | **2.01 and 2.16** | 0.2 to 0.3 and 0.3 GB/s |
| the same without zstd: only the bits that differ, in groups of 64 values | 1.50 and 1.62 | 0.4 to 0.6 and 0.4 to 0.5 GB/s |

- The quick test's 1.56 to 1.65 on a stored checkpoint does not carry over to borders: evolved values fill their last bits with rounding noise, and neighbouring points do not predict it.
- The prediction works because the receiver holds the border's earlier stages: with y₁, y₂, y₃ received, the next state is u + ((y₁−u) + 2(y₂−u) + (y₃−u))/3 plus a small term that the same three give nearly. Only + − × ÷ in a fixed order, so both processors predict the same bits; what is sent is the difference of the two bit patterns.
- *Speed.* To halve the time on the cable, 312 MB/s of packed data, each side must pack and unpack 0.62 GB/s: two to four threads each on this laptop, the slices being independent. **Not measured on the two real processors**, which is the mark below.
- *Memory.* The correction needs the last nine borders, the prediction alone five: at 193³ 180 or 100 MB per direction and level. For B merged with several levels of 193³ this is more than N-i's 1 GB on the second computer if kept there with the correction; the cards hold it more easily (under 1 GB of 16) and can also subtract and shuffle, which leaves only zstd to the processors.
- *Gain* [model]: borders at 97³ 16 → 8 ms against 7.8 ms of computing, so a 97³ box becomes worth cutting (one RTX 4090 alone: 12.5 ms); at 193³ 63 → 31 ms, no gain where the computing (62 ms) hides it already. It mostly helps small and separate boxes.

- *With a hole on the cut* (one hole of mass 1 at x = 0, 5 coarse steps): the same factors within 0.03. Not measured: later times, a real orbit, M/64; Z-c does that.

**2. A border of 12 points once per step: not worth it.** The bytes are the same. It saves three messages' delays per step and costs 18 more layers per card and step: 247 ns × n² on an RTX 4090 [model, 13.7 ns per point], so 2.3 ms at 97³ and 9.2 ms at 193³, against 0.3 ms if a message's delay is 0.1 ms. It breaks even at n = 35 for 0.1 ms, 110 for 1 ms. It would also need outer bands and parent patches 12 points further out, so more traffic between levels. To be looked at again only if the measured delay (4o) is about 1 ms or more, as between two houses, not two desks.

**3. Borders once per step, the stages between them interpolated in time: not exact, not built.** A quarter of the data. It is not the same as the edge of a refined box: there the parent has already finished its step, so its values are interpolated between two known states; a neighbour on the same level steps at the same time, so its values must be *extrapolated* from earlier steps. What it would need before anyone could judge it:
- an order of extrapolation at least that of the scheme (four earlier borders for fourth order), and a proof or a test that it is stable at the Courant number used, with the dissipation used, over thousands of steps: extrapolation in time is where such schemes blow up;
- convergence at three resolutions of a known solution with and without cuts; the error at the cut below the grid's own error in the constraints, the waves' phase and the horizons' masses, at every resolution used;
- the result then depends on the number of cards and on the cuts, so the golden digests, resuming on another number of cards, and every "0 values differ" test in this plan would not apply; each needs a tolerance and a reason for it;
- the name of the option in every output file, and results made with it marked as such.
After S7c and compression little would be left to gain from it at 193³ and above.

**Proposed step S7b-Z, compression of the halos, after N-r1 and N-r2** (values first), before S7c if the cable proves the limit there:

| Mark | Test |
|---|---|
| Z-a | N-a's cases with compression: 0 values differ; a flipped bit in a compressed slice is an error |
| Z-b | on both real processors, with the threads the run leaves free: packing and unpacking each at least as fast as the cable delivers, so that a stage is never slower than without |
| Z-c | borders of R1 at M/32, separate and merged: at least **1.7** times smaller; if a border does not shrink by 1.2, it is sent as it is |
| Z-d | the planner (4o) measures the factor and the speed, and counts with them |

### 4q. V2: matter in blocks. Design and marks, fixed before the code (23 December)

**What is there already.** `BlockedTree` takes the number of fields from the grid and the kernels from `builtin_gpu_matter`, so the complex scalar field, the Proca field and Maxwell with cleaning should work in blocks as they are. Only plain Maxwell has been tested (GM1, GM3).
**What is missing.** Tests of the others; a user's own `GpuMatter`; refusals that name the model (from A4); a tree whose boxes have different models is not noticed.

**Design.** Matter needs nothing of its own: the field's first derivatives and the dissipation read the same 3 points, and halos, patches, restriction, new layers and bricks carry all fields of a point. New is only `BlockedTree::with_matter`, and the check of the model that one card uses. A run on two computers still refuses matter whose parameters or kernels the other computer does not have (4k).

"Identical" = 0 values differ in any bit from the processor and from one card, over every box and time history. Emulated cards, no real one.

| Mark | Test |
|---|---|
| V2-a, trees | layout W with a boosted boson star (solitonic potential), a boosted Proca star (κ = 1), Maxwell with cleaning, and a real scalar field given as a user's `GpuMatter`: 2 and 3 cards, blocks of about 8, about 12 and as chosen: identical after every step. An ignored matrix: also the mini and self-interacting potentials, 1 to 4 cards, every assignment, pieces and whole, random orders |
| V2-b, moves | small chains with the boson star's field and with the user's scalar field: moves on the cards and one merge, 2 and 3 cards: identical |
| V2-c, run files | the boson-star file of GR28 and the Proca-star file of GR31 on 2 cards, blocks of about 8, about 11 and as chosen: the digest of the output (every value of every series) equals the processor's and one card's |
| V2-d, resume | both files: stopped on 2 cards, resumed on 1, on 3 and on the processor; and stopped on the processor, resumed on 2: the same digest |
| V2-e, following | a boson star whose chain boxes follow it (`track`), on 2 cards: the processor's digest, with at least one move |
| V2-f, memory | the emulator's count on each card against `memory::bytes` within **2 %**, with 27, 30, 32 and 44 fields, 1 to 3 cards; peak in a move at most 5 % above; the estimate that `roemer check` prints for GR28's file equals `memory::bytes` of the tree the run builds |
| V2-g, must fail | the halos of the matter fields alone left out, on level 0, 1 and 2, for the boson star and the user's field: each must change values. The metric's halos still travel |
| V2-h, refused by name | a six-field model that is not known; a `GpuMatter` of another model or with other parameters; a tree with two models; on two computers any matter but plain Maxwell |
| V2-i, unchanged | the short tests of `multi` and the golden runs on several cards pass as before; the new short tests take under 3 minutes with 2 threads |

If a mark is missed, the work stops there.

**Results (23 December, in emulation; no real card).** Every mark on values is met; the time mark is missed.

| Mark | Found |
|---|---|
| V2-a | boson star, Proca star, Maxwell with cleaning, a user's scalar field: 0 values differ in every short run (15 to 25 million compared in each). After the first step the state also moves to another number of cards. Ignored matrix, 6 models × 10 ways, 3 steps each: 60 runs, 0 values differ (35 minutes) |
| V2-b | two moves and one merge, boson star on 2 cards, user's field on 3: 0 differ |
| V2-c, V2-d | both files, three ways of cutting, four pairs of stop and resume: the processor's digest every time. A star shifted by 10⁻¹⁶ gives another digest |
| V2-e | 24 steps, 2 moves, the processor's digest; so too when stopped on 2 cards and resumed on 3 |
| V2-f | trees: 0.000 % from the estimate, peak in a move at most 0.9 % above. GR28's file: the run holds 17 143 588 and 18 506 972 bytes, 8 more than estimated on each card |
| V2-g | boson star: 4 519 904, 1 214 336 and 556 192 of 8 930 848 values differ without the field's halo on level 0, 1, 2; the user's field: likewise on each |
| V2-h | each refused, with the model's name |
| V2-i | the 18 golden runs and tests on several cards pass. Of 41 short tests of `multi` and the refusals 39 pass; the two others time the processor (a move under 0.2 s, a search under 50 ms) and failed on the laptop at load 13 to 15; alone, at load 12, the first passed 3 of 3 times and the second 1 of 3 (48.5 ms). **Missed: the new short tests take 333 s with 2 threads, not 180 s**, at load 13 (712 s of processor time) |

**The short tests made shorter: marks, fixed before the change (23 December).** The miss above stays as it is.

| Mark | Test |
|---|---|
| V2-j, time | the 10 short tests of `multi::tests::matter` take under **180 s** together, 2 threads, on the same laptop, with the load written down |
| V2-k, nothing dropped | whatever leaves a short test is in the ignored matrix, which keeps its 60 runs; every short test keeps its models, and V2-g its three levels for both |
| V2-l, main merged | `golden_cards`, `golden_computers`, `run_files_on_both_devices`, the matter tests and the short tests of `multi` pass with `main` (4af3fca) merged in |

Results (23 December, in emulation; no real card):

| Mark | Found |
|---|---|
| V2-j | met: **136 s**, 2 threads, load 6 to 9 (398 s of processor time; 712 s before). The short tests use a tree of 33, 2 × 21 and 2 × 17 points a side instead of layout W, still cut on every level; one run takes two ways of cutting, one per step, and the chosen cuts one step |
| V2-k | the matrix stays on layout W, keeps its 60 runs and gains the three ways of cutting of the former short test: 78 runs of 3 steps. The 60 passed before the change; **the matrix with the 18 added has not been run** |
| V2-l | met: `multi` with the matter tests and the refusals 46 of 46 (515 s), `golden_cards` 18 of 18, `golden_computers` 10 of 10, `run_files_on_both_devices` 5 of 5; the ignored ones not run |

What to know:
1. The code needed was small: the blocks already carried every field. New are `BlockedTree::with_matter` and the shared check of the model.
2. **The planner still counts 22 fields** (`model.rs`: times and halo bytes). A boson star has 32 and a Proca star 44, so cuts may not be the quickest there. Values are not touched. It belongs to S7b-M.
   *Settled when joined with 4o: the planner counts and times the run's own number of fields.*
3. A user's own matter reaches several cards from a program, not from a run file, as on one card.
4. *Joined with 4o and 4l (23 December).* The cards are measured now, so in emulation beside other programs two equal cards may get unequal shares: the tests that compare bytes, or need a part on every card, are given equal numbers. Two failed first for that reason, `memory_with_matter_is_as_estimated` and `check_counts_the_stars_field`; no value differed.
### 4r. The public times come from the program's own planner. Mark fixed before the code (23 December)

`domain_decomposition_model.py` calculates whole runs by a rough copy of the planner. Instead, an example of the GPU crate, `planned_times`, asks the planner itself: no card needed, the cuts exactly those a run would get for these numbers. It writes `benchmarks/results/multi_gpu/planned_times.json`; the Python file then only reads it and adds up phases.

- *Runs:* layouts A, B and C of that file, every phase; the boxes made by the program's own merging, as in the timing program.
- *Cards:* speeds relative to the RTX 4090, whose fitted constants the planner has: RX 9070 XT 0.6, H100 22.5 / 5.2 (assumed); 24, 16 and 80 GB. Links as nominal, 0.1 ms per message on a network, 0.04 ms in one computer (assumed), the same between any two cards.
- *Per phase:* seconds per coarse step and per M; with the same cuts and a link that takes no time (computing alone), and the difference (waiting); the best plan for such a link; bytes sent by all cards together; memory per card and on each computer; whether it fits; how each level is shared.

| Mark | Test |
|---|---|
| T-a | the times for one RTX 4090 against those measured in the first night (A 25.31 to 105.92 s per M, B 175.29 to 476.73): **within 10 % in every one of the 12 measured phases**. The planner's constants are not changed for it |
| T-b | a faster link never makes a phase slower than 0.5 % more |
| T-c | bytes on the link: those of `Between` and the halo lists, which the tests hold against the messages of a run |

**Results (23 December, calculated; no card used).**

| Mark | Result |
|---|---|
| T-a | **met in all 12 phases:** A +2.7, +2.8, +3.1, +3.5, +4.1, +4.8, +5.1 %, B +4.8, +4.7, +4.6, +4.5, +4.4 %. Always too slow, never too quick |
| T-b | met: never slower at all with a faster link |
| T-c | met by construction: the same functions as in S7c's tests |

Whole runs of 250 M in hours, and what an infinitely fast link would save:

| Cards | Link | A | B |
|---|---|---|---|
| 1 × RTX 4090 | | 3.97 | does not fit |
| RTX 4090 + RX 9070 XT | 1 / 2.5 / 10 Gbit/s | 3.86 (33 %) / 3.80 (32 %) / 2.68 (4 %) | 42.8 (56 %) / 23.0 (18 %) / 19.1 (2 %) |
| 2 × RTX 4090 | 1 / 2.5 / 5 Gbit/s | 3.49 (42 %) / 3.44 (41 %) / 2.71 (25 %) | 39.3 (62 %) / 19.5 (23 %) / 15.1 (0 %) |
| | 10 / 25 Gbit/s, one computer | 2.04 (1 %) each | 15.1 (0 %) each |
| 4 × RTX 4090 | one computer | 1.12 (6 %) | 7.71 (1 %) |
| 1 × H100 | | 0.92 | 6.90 |
| 2 × H100 | 2.5 / 10 / 25 / 100 Gbit/s | 0.82 (43 %) / 0.80 (41 %) / 0.59 (21 %) / 0.47 (1 %) | 6.30 (45 %) / 4.79 (27 %) / 3.48 (0 %) / 3.48 (0 %) |
| 4 × H100 | 2.5 / 10 / 25 / 100 Gbit/s | 0.82 (70 %) / 0.80 (69 %) / 0.57 (57 %) / 0.29 (16 %) | 6.30 (72 %) / 4.73 (63 %) / 2.35 (25 %) / 1.78 (1 %) |
| 2 / 4 × H100 | NVLink | 0.47 (1 %) / 0.26 (6 %) | 3.48 (0 %) / 1.78 (1 %) |

- Against the rough planner of the Python file the differences above 10 % are A at 5 Gbit/s on two RTX 4090 (+19 %), A on four or eight cards and on two H100 at 25 Gbit/s (−13 to +37 %), and B on four H100 at 25 Gbit/s (+22 %). Slower, because only a block's inner points can hide the borders, not its band and border points, because small boxes cut in four or eight pieces lose time to launches and copies, and because a message's 0.1 ms is not hidden behind a small box; quicker where four cards leave two boxes whole on two of them, which the rough planner did not try.
- More than two computers are not built; the rows for four H100 on a network are only calculated.
- What cannot fit is refused at once now: if all boxes whole on one card need more than all cards have, no smaller shares are tried (before, such a case took minutes).

**Written again with the joined planner (23 December; 4l, 4o).** `planned_times` now takes the saved set of the RTX 4090 and divides its times by a card's speed; two computers share one cable; more than two, which are not built, are taken as cards with a network connection each. The boxes come from `gpu/examples/shared/layouts.rs`, which the timing program uses too. Bytes on the cards are counted from bricks (within 1 %).

- T-a: met, A +3.2 to +5.5 %, B +4.7 to +5.2 %. T-b and T-c: met. All times are 0.3 to 0.6 % longer, since copies that stay on a card are counted in full.
- Four of the 72 whole runs change by more than 5 %. The table above keeps the first numbers; the file has the new ones.

| Run | Before | Now |
|---|---|---|
| B, RTX 4090 + RX 9070 XT, 1 Gbit/s | 42.8 h | 29.3 h (-31 %) |
| B, 2 × RTX 4090, 1 Gbit/s | 39.3 h | 30.6 h (-22 %) |
| C, 2 × H100, 2.5 Gbit/s | 2.29 h | 2.57 h (+12 %) |
| C, 4 × H100, 2.5 Gbit/s | 2.29 h | 2.73 h (+19 %) |

- All four are phases in which the quickest plan does not fit a card, so that shares are cut down until one does. The search finds better ones for B and worse ones for C. **Known limit:** with too little memory and a slow cable the plan can be up to a fifth slower than one the earlier search found; it is not the quickest that fits. Trying every share both with levels on fewer cards and with every level on all cards changed none of the 902 plans, so that was left out.

**Written a third time, with the corrected planner of 4s (23 December).** T-a: met, A +3.4 to +5.6 %, B +4.8 to +5.5 %. T-b and T-c: met. The limit above is gone for the C runs: 2.29 h on two and on four H100 at 2.5 Gbit/s, as the earlier search found. The cause was not the shares: see 4s, results, (e). The B runs at 1 Gbit/s take 29.4 and 30.6 h.

- Of the 902 phases none is more than 1 % slower than in the second file, three are 5 to 16 % quicker.
- Against the first file 61 phases are 1 to 7 % slower, 66 more than 1 % quicker; of the whole runs one is more than 1 % slower (B on four H100 at 2.5 Gbit/s, +1.9 %). The phases looked at have two causes. The 10 % rule (P-k): a card keeps a part though the run would be up to 10 % quicker without it, as in layout B with two merged levels on two H100 at 1 Gbit/s, 15.23 s per step on both against 14.24 s on one. And the delay of each message, which now also counts on an infinitely fast link.


### 4s. The planner on a real card: what it missed, and why. Marks fixed before the code (23 December)

**Measured on the RTX 4090** (ea6cb144, 07:57 to 08:03, the processor busy with other work at a load of about 55, the card idle otherwise):

| Mark | Result |
|---|---|
| P-a | **missed for a single uniform box:** 97³ 0.0822 s against 0.0438 s predicted (-46.7 %), 193³ 0.5602 against 0.3394 (-39.4 %). Met for the binary: R1 apart -4.7 %, merged -7.5 % |
| P-c | **missed: 478.2 MB not freed.** The time is met: at most 2.95 s |
| P-d | met: every number within 0.2 % of its median, the plans within 0.0 % |
| P-h | met: at 97³ and 193³ one whole box is the quickest and is chosen |

**Why a uniform box takes longer than predicted.** Read from the code and the recorded times:

1. *The outer boundary is not counted.* A block at the outer boundary runs another kernel (`z4c_rk4_block`) than the one that is timed (`z4c_rk4_block_inner`). With fall-off weights (NewRad) it computes the right-hand side twice at each of the outer 3 layers: at the point and at its inner neighbour.
   Threads run in groups of 32 along z, and one outer point makes the whole group wait for both, so at 97³ 17 % of the points are outer ones, but half of the groups hold one. In a tree only the coarsest level has this, 1 of 127 stages.
2. *The straight line through the times of 16³, 32³ and 64³ is bent by the smallest.* 16³ points are 32 groups of 128 threads on a card with 128 processors: three quarters of it idle. If that stage takes 250 µs, the line through it and the recorded times of 32³ and 64³ (4g) gives 183 µs and 11.80 ns: both numbers the card gave.
   Large blocks really take 14.5 to 14.6 ns. In the binary the launches, counted too high, and the points, counted too low, partly cancelled.
3. *The timed block has a shift of zero,* and the kernel then skips the advection terms. No run does. What it costs is not known.

How sure: with (time per point) × (points in groups with an inner point) + (time) × (points in groups with an outer point) + (time per launch), the six times of whole boxes, halves and quarters at 97³ and 193³ are reproduced within 6 %; counting points instead of groups leaves up to 17 %. Three numbers fitted to six times: it shows the form, the numbers have to be measured.

**The 478.2 MB.** They are 228 pages of 2 MiB, exactly 2432 bytes for each of the 196 608 threads the card holds at once: most likely the stack of the block kernels, which the driver sets aside at the first launch of a kernel and keeps. Not proved: the driver's pool for freed arrays also gives memory back late. The planner read the free memory *before* that launch and so counted 0.48 GB too much.

**Changes.** (a) A number more for every card, `outer_point_ns`: the time per point of a group with outer points, from a whole box of 65³ timed with the run's own boundary. The model counts these groups at blocks that touch the outer boundary. (b) The time per point from the largest block alone, the time per launch as the mean excess over it of several small sizes. (c) The timed blocks have a shift. (d) Free memory is read after the kernels have run once.
(e) The plan with every level on all cards is always among the candidates (the two C runs of 4r).

| Mark | Test |
|---|---|
| O-a | P-a again, unchanged: within 15 % for R1 apart, R1 merged, 97³ and 193³, **on the card** |
| O-b | the count of groups by formula within 3 % of counting every thread, for whole boxes, halves, quarters and slabs of 24 to 193 points |
| O-c | without a card: with the time per point and per launch of 22 December (4g) and `outer_point_ns` from the 97³ box alone, the 193³ box within 15 %, and R1's steps too. The numbers were seen before this mark was written, so it guards against mistakes and proves nothing |
| O-d | P-c's time again: at most 5 s; 190 MB by count. Memory: after five measurements at most 20 MB less is free than after the first (**on the card**); in emulation every byte is given back |
| O-e | the plan never counts on memory that the driver keeps for the kernels: free memory is read after a launch of both |
| O-f | none of the 902 plans more than 1 % slower than without (e), C on two and four H100 at 2.5 Gbit/s as quick as with the earlier search (within 1 %), and choosing all levels stays below 50 ms (4l's test, best of three, before and after in turn) |
| O-g | 0 values differ: short `multi::` tests, golden runs |

P-a's and P-c's misses stay on record as they are.

**Results (23 December, in emulation; on the card: 4t)**

| Mark | Result |
|---|---|
| O-a, O-d's time and memory on the card, O-e on the card | O-a **missed**, O-d and O-e met: section 4t |
| O-b | **missed as worded:** within 2.5 % for blocks at least 16 points thick, but up to 7.6 % for blocks of 8 to 12 points (the first formula was 3.7 % off for a whole box of 24³ too) |
| O-c | met: 193³ -3.7 %, R1 apart +4.9 %, merged +8.6 %, with 117 µs per launch, 14.61 ns per point and 20.9 ns more at the outer boundary. The time per band point is fitted to the merged boxes, as before |
| O-f | met: C at 2.5 Gbit/s 2.294 h on two H100 and 2.291 h on four (earlier search 2.29 h both); none of the 902 phases more than 0.7 % slower than without the change |
| O-g | met in emulation, 0 values differ: `multi::`, `cosmology::` and refusal tests 80 passed, golden runs on several cards 21, on two computers 10 (17 and 4 tests ignored, for cards or a quiet machine, not run) |
| O-d in emulation | met: every byte is given back after each of two measurements |
| C-d (4l) | **no longer met on level 1** of B merged, 1 : 0.6, 2.5 Gbit/s: 0.283 s against 0.236 s for that level cut for itself, now that its boundary counts. The cuts are the same as before; with the other ones the whole step would take 156.25 s, not 156.17 s. The test now asks for that |

- (e) was not enough for the C runs. The search for a plan with every level on all cards also returned levels cut for themselves if these were quicker, even with a card left out: here everything on one card, which did not fit. It no longer does.
- The search for all levels (C-g's test) took 38 to 40 ms before and 42 to 48 ms after, 8 cards, in turn on the busy laptop: below 50 ms, by little. A run now always searches twice, so planning takes that much longer on 8 cards and about 7 ms on 2.
- Free memory: if a card has too little even for the first launches, the plan is refused with what it needs, as before.
- The outer boundary is always timed with NewRad, the run files' default; with plain Sommerfeld it costs less than counted. The kernels of a cosmological run have a stack of their own that is not set aside before free memory is read.

**Expected on the card, written down before the run (23 December).** From the times recorded so far; the card's own new timings will differ, and P-a's 15 % decides.

| Case | Expected, predicted against measured | What it is worth |
|---|---|---|
| R1 apart | +5 % | a real prediction |
| 193³ | -4 % | a real prediction |
| R1 merged | +9 % | fitted in part: the time per band point was taken from this case. On the card that number is measured by itself |
| 97³ | 0 % | fitted: `outer_point_ns` was taken from this case. On the card it comes from a box of 65³, so there this case is a prediction too |

The form of the model was chosen after seeing the times of both uniform boxes, so even the 193³ case tests its numbers more than its form.

**On the card again:** the same command as in 4o, about 7 minutes, nothing else on the card. It prints P-a, P-c (time), P-d, P-h, O-d and O-e, and the stack per thread that the driver reports for both kernels: if the 478 MB are the stack, the larger one is about 2432 bytes and the memory missing after one measurement stays the same after five.

### 4t. The planner's second run on the card: too slow now, and why. Marks fixed before the code (23 December)

**Measured on the RTX 4090** (cbdb4156, 20:40 to 20:46). O-a, which is P-a again, is **missed in three of four cases**, now because the prediction is too slow. The expectations written down in 4s (+5, +9, 0 and -4 %) were wrong.

| Case | Measured | Predicted | Off | The first run measured |
|---|---|---|---|---|
| R1 apart | 1.8499 s | 2.1966 s | **+18.7 %, missed** | 1.8467 s |
| R1 merged | 6.3168 s | 7.9570 s | **+26.0 %, missed** | 6.3068 s |
| 97³ | 0.0821 s | 0.0977 s | **+18.9 %, missed** | 0.0822 s |
| 193³ | 0.5604 s | 0.6441 s | +14.9 %, met by little | 0.5602 s |

Met: P-c's time (at most 2.99 s), P-d (every number within 0.5 %), P-h twice, O-d (0.0 MB less free after five measurements than after one) and O-e. The driver reports 3584 and 2928 bytes of stack per thread and 503.3 MB are gone after the first measurement. So nothing leaks, but the 2432 bytes per thread expected in 4s were wrong: the memory is not simply the reported stack times 196 608 threads.

**The common factor is the time per point:** 17.5 ns, where the first run's 64³ block took 14.6 and the binary's own stages take about 13.2 (`parts_of_a_step`, merged, 117 µs per launch taken off).
- *Not the shift by itself,* though that is what changed between the runs: the test's boxes have a shift at every point too.
- *It is the flat space of the timed block.* Read from the machine code (NVIDIA's run-time compiler for the card's architecture, no card needed): a division in double precision is done in line only if its numerator is larger than about 2e-292, else a separate routine is called, and the group of 32 threads waits for it. All 310 divisions of the block kernel have this test. In flat space nearly every derivative is exactly 0:
  114 divisions per point for derivatives, and 30 more (of 66) for the advection once there is a shift. The change of 4s, meant to make the block more like a run, made it less so. A run's fields are nowhere exactly constant.
- The kernels for borders and bands contain no division, and their numbers were the same in both runs.
- What is read is that the routine is called; that it costs the missing time is concluded, not measured. It needs the card.

**Other work on the computer cannot be the cause.** It began in the same minute, but the measured steps equal the first run's within 0.2 %, and each number repeats within 0.5 % over five measurements.

**Change.** The timed blocks hold a smooth wave in every field instead of constants. No factor is fitted to the four numbers.

| Mark | Test |
|---|---|
| Q-a | P-a a third time, unchanged: within 15 % in all four cases, **on the card** |
| Q-b | on the processor, over the 180 divisions per point of the derivatives and the advection: in the timed blocks a group of threads meets on average less than 1 with a numerator below the limit. The same count for the test's own boxes is written down beside it |
| Q-c | P-c's time (5 s) and P-d (10 %) again **on the card**; in emulation every byte is given back |
| Q-d | 0 values differ: short `multi::` tests, golden runs on several cards and two computers |

**Results without a card (23 December)**

| Mark | Result |
|---|---|
| Q-b | met: 0.0 of 180 in the timed blocks (30³, 45³, 65³ and 70³ points stored). Flat space gives 114 without a shift and 144 with this one |
| Q-d | `multi::`, `cosmology::` and refusal tests: 81 passed, 0 values differ. Golden runs on several cards 21, on two computers 10 passed. The same `multi::` tests with one emulated card: 67 passed, 3 failed for want of a second card; these three exist in the emulator's build only |
| | The uniform boxes of the test, inner points: 97³ 146.4 at the start, then 9.1, 8.2 and 7.9 after one, two and three steps; 193³ 139.7, then 10.1 after one. The test does not time the first step, so from then on they divide nearly as a run does |

**Expected of the third run, written down before it is made.** Two times of 22 December say what a point costs where no field is constant, neither of them one of the four numbers above: a uniform 97³ box at a spacing of 0.1, the pulse filling it, whole in the block kernel, 13.17 ns, its boundary included (4g), and the merged binary's stages, 13.2 ns (`parts_of_a_step`; of the same boxes as "R1 merged", so that case is no independent test of this number).

| Number | Second run | Expected | From |
|---|---|---|---|
| `point_ns` | 17.5 | **12.8 to 13.6** | the two times above |
| `launch_us` | 142 | 100 to 110 | 117 in flat space without a shift, less in proportion to the time per point |
| `outer_point_ns` | 24.6 | 18.5 to 24.5 | the least known: in proportion to the time per point, or unchanged |
| `halo_point_ns`, `band_point_ns` | 0.768, 18.7 | the same | no divisions in these kernels |

| Case | Expected, predicted against measured | Middle |
|---|---|---|
| R1 apart | -4 to 0 % | -2 % |
| R1 merged | -2 to +2 % | 0 % |
| 97³ | -12 to +4 % | -4 % |
| 193³ | **-15 to -4 %** | -10 % |

- With the second run's numbers the same count of launches and points gives that run's four predictions within 0.5 %.
- **193³ may miss the mark on the quick side.** Solved for a time per point and a time at the boundary, the two uniform boxes ask for 16.2 and 17.8 ns, not 13. The 9 or 10 slow divisions per point explain about 0.3 ns of that. Why a large uniform box should take longer per point is not known.
- If `point_ns` comes out above 15, the explanation by the zeros is wrong or not the whole of it.

**The same flat block on an AMD card did not mislead the planner.** Measured on an RX 9070 XT alone, idle computer, 23 December, dd1484b5 (it has the timed block of the second run: flat space with a shift). `decomposition_speed --layout R1 --phases all`, blocks on one card, seconds per coarse step; blocks and the one-card tree ended with equal digests in all four phases:

| Merged levels | Predicted | Measured | Off |
|---|---|---|---|
| 0 | 2.984 | 3.045 | -2.0 % |
| 1 | 4.056 | 4.087 | -0.8 % |
| 2 | 6.328 | 6.174 | +2.5 % |
| 3 | 10.657 | 10.422 | +2.3 % |

This agrees with the explanation. Read from the code that AMD's run-time compiler makes for this architecture (gfx1201, ROCm 10.2, no card needed): each of the 278 divisions of the block kernel is the same fixed sequence of instructions, with no comparison and no call of a routine, so a zero takes the path of any other number. The slow path is in NVIDIA's code only.
It also speaks against causes that would hold for any card, such as an error in the count of points. It does not prove that the slow path costs what is missing on the RTX 4090; the third run there has to show that.

**Expected on the AMD card with the new timed block, written down before anybody runs it.** The time per point, per launch and at the outer boundary each within 3 % of the flat block's on the same card, border and band as before, so the four predictions move by at most 3 % and stay within 6 % of the measured steps. If the time per point moves by more than 5 %, something else in the data matters too, and the explanation is not the whole of it.

**The third run on the RTX 4090** (e88c10a8, 23:18 to 23:26, 23 December): **every mark is met.**

| Case | Measured | Predicted | Off | Expected |
|---|---|---|---|---|
| R1 apart | 1.8408 s | 1.8173 s | -1.3 % | -4 to 0 % |
| R1 merged | 6.3046 s | 6.3644 s | +0.9 % | -2 to +2 % |
| 97³ | 0.0824 s | 0.0743 s | -9.8 % | -12 to +4 % |
| 193³ | 0.5618 s | 0.4897 s | -12.8 % | -15 to -4 % |

| Mark or number | Found | Expected |
|---|---|---|
| Q-a, P-a unchanged | **met in all four cases** | |
| Q-c: P-c | met: 3.02 to 3.09 s | at most 5 s |
| Q-c: P-d | met for every number and plan | |
| `point_ns` | 13.26 to 13.29 | 12.8 to 13.6 |
| `launch_us` | 109.1 to 109.8 | 100 to 110 |
| `outer_point_ns` | 18.58 to 18.77 | 18.5 to 24.5 |
| `band_point_ns` | 18.62 to 18.64 | 18.7, as before |
| P-h | met twice: 97³ chosen 0.0823 s, by hand whole 0.0824, halves 0.1132, quarters 0.1238; 193³ 0.5629 s, by hand 0.5630, 0.6460, 0.7278 | |
| O-d, O-e | met; 503.3 MB less free after one measurement | |

With nothing but the timed blocks' values changed, the time per point fell from 17.5 to 13.3 ns, while the steps took as long as before. So the values were the cause, as the explanation says.

**The new timed block on the RX 9070 XT** (408db4ac, R1, blocks on one card; digests as with the old block):

| Merged levels | Predicted | Measured | Off | Prediction moved by |
|---|---|---|---|---|
| 0 | 2.998 s | 3.032 s | -1.1 % | +0.5 % |
| 1 | 4.091 s | 4.083 s | +0.2 % | +0.9 % |
| 2 | 6.370 s | 6.184 s | +3.0 % | +0.7 % |
| 3 | 10.713 s | 10.424 s | +2.8 % | +0.5 % |

As expected: moved by less than 3 %, within 6 % of the measured steps. The single numbers were not compared.

**Open, not to be looked for now:** why large uniform boxes take 10 to 13 % longer than predicted on the RTX 4090. It does not change a choice there: P-h is met. **Not checked:** predictions for several cards together (P-b), and with matter.

### 4u. Too little memory must be said before the initial data. Causes and marks, fixed before the code (23 December)

**What happened.** A binary of 62.3 M points (7 levels, 233³, chains of 145³ from level 3) on both computers ended after 10 minutes of initial data: "not enough processor memory on the other computer: the run needs 15.01 GB more and 12.97 GB are free". On one card the same file and a grid of 289³ computed their initial data and then ran out of the card's memory. `roemer check` had said nothing of either.

**Causes, read from the code.**
1. `planner::processor_bytes` begins with the first computer's need *for every computer* and adds the cable's buffers. The 15.01 GB are the first one's: time histories that do not exist yet and a block on its way. The second keeps no fields; it needs the buffers only. The run was refused wrongly. (The small trees of the tests hide this: their first need is small beside the buffers.)
2. The plan, and with it every question of memory, comes after the initial data.
3. `roemer check` plans only for several cards, and of the second computer's processor it says nothing.
4. The one-card path estimates nothing, neither in `roemer check` nor in `roemer run`.
5. For the first computer `roemer check` names what a run *on the processor* needs, nine states per point (99.07 GB here). A run on cards holds the tree, the time histories and a block on its way there.

**Change.** Before the initial data `roemer run` works out what the run needs from the file's boxes and asks what is free, on the other computer too (its answer to the greeting now says it). The rule: **stop only if the run cannot fit; if it may not fit, warn and go on.** It cannot fit if the one-card path needs more than is free, if the boxes whole take more than all cards together have, or if a processor lacks room for what it must hold. It may not fit if no plan is found with the saved speeds, if the boxes no longer fit once they have merged, or if the boxes are adaptive. The plan with measured speeds is made after the initial data as before. `roemer check` says the same, for one card too.

| Mark | Test |
|---|---|
| V-a | the second computer's need for the 62.3 M file: the buffers alone, under 0.5 GB, whatever the first one needs; a run on two processes whose second has that much and less than the first's need is not refused |
| V-b | on two computers: too little on the other's cards or processor ends the run **before** the initial data, with the bytes needed and free; the other computer ends too, with the reason |
| V-c | the one-card estimate against the bytes the emulated card holds after two steps, **within 2 %**, for a tree (apart and merged), a periodic grid, a universe, and a star on one level (coupled and Cowling); refined stars use the estimate they have |
| V-d | one card: with less than the estimate free the run ends before the initial data, bytes needed and free in the error; with 2 % more than the estimate it runs to the recorded digest. No run that fitted before is refused |
| V-e | `roemer check` on the 62.3 M file and on 289³, for one card and for two computers: the bytes needed at the start and after merging, those free (or that they are not known), and a warning where they do not suffice; for two computers what each processor needs |
| V-f | 0 values differ: short `multi::` and refusal tests, golden runs on several cards and on two computers |

Not covered: runs of the generalized harmonic system and with scalar–Gauss–Bonnet gravity, which have run files and steppers of their own.

**Results, on the processor and emulated cards only (24 December).** The runs on real cards are below.

| Mark | Result |
|---|---|
| V-a | met: 325.8 MB for the second computer (every box cut in two halves, more borders than the plan has), the first 25.71 GB. On two processes a second with 0.4 GB takes part in a run whose first needs 1.29 GB more: it needs 0.28 |
| V-b | met: with 1 MB free on both cards, and with 0.1 GB for the second's processor; the output folder is not even made, and the second ends with the same reason |
| V-c | met: six kinds of run, 28.7 to 210.5 MB, all within 0.01 % |
| V-d | met: refused at 97 % of what the card holds, the recorded digest at 103 % |
| V-e | met, see below |
| V-f | met: `multi::`, `cosmology::` and refusal tests 85 passed; golden runs on several cards 22, on two computers 11: 0 values differ |

`roemer check` with 24 GB free on each card:

| Run | At the start | Once merged, at most |
|---|---|---|
| the 62.3 M file, one card, boxes whole | 78.51 GB | 250.47 GB |
| the same on two cards in blocks | 15.50 + 15.59 GB | 52.31 + 52.68 GB |
| 289³, one card, whole / in one block | 25.77 / 17.19 GB | |

- **The one-card path needs about 2.5 times what blocks need** for a deep binary, because each box has work arrays of its own there. So the error also says when the same boxes would fit one card in blocks, and with which `block_points`; the recommended run gives the recorded digest (V-d's test). This was not planned in the marks.
- **The 62.3 M file cannot stay on our two cards once its boxes merge as large as they can get** (105 GB). It is a file for the start of a run.
- A processor with too little memory for a run on one card is only warned of, since swap may help it; in blocks it is an error, as before.
- *A limit:* what is free is asked at the start. If another program takes memory during the initial data, the plan after them still fails late, or an allocation does.

**On the two real computers (24 December, a5cfd3e4).** The first computer's processor was busy with other work, so the times are rough.

| Run | Result |
|---|---|
| the 62.3 M file on both | starts and completes: three coarse steps (spacing 1, Courant factor 0.25, t = 0.75), 96.2 s of evolution, 32.1 s a step against 30.9 predicted (-4 %). Memory foreseen on the RTX 4090: 20.11 of 23.98 GB |
| the same on the RTX 4090 alone | refused within seconds: 78.51 GB needed, 24.48 free |
| 289³ on the RTX 4090 alone, box whole | refused: 25.77 GB needed; names `block_points = 289` and 17.19 GB |
| 289³ on the RTX 4090 alone, `block_points = 289` | runs: 62.7 s for 40 steps. On both 39.7 s, 0.99 s a step against 0.966 predicted (-3 %), so 1.6 times as fast. Every grid value equal (4.25 GB) |
| R1's boxes at M/32, holes from x = ±3.375 moving inwards, 10 coarse steps | on both against the RTX 4090 alone: every grid value (1.24 GB) and the track equal; 18.5 s against 29.1, 1.6 times as fast |

**Does the last run prove that boxes were moved by the cards themselves (`Order::Move`)? Yes**, from the code, the file and the track:
- By t = 4.0 the hole had gone from x = 3.375 to 2.92, by 0.455. The boxes of the three levels with one per hole sit on points of the level above, 0.25, 0.125 and 0.0625 apart. After every coarse step a box is moved to the point nearest its hole. A hole that goes farther than one such distance must move its box, so all six boxes moved at least once.
- The log has no merge before t = 4.5. A follow without a merge always goes by `Order::Move` (`BlockedTree::follow`), and the second computer then does its part of the move.
- *New layers of a moved box crossed the cable:* that needs a moved box and its parent to have blocks on different cards. The log says so: levels 1 to 4 lay on the RTX 4090 alone, and of the two boxes of each of the levels 5 to 7 one was on each card ("level 4 1 (1 + 0), level 5 2 (1 + 1), level 6 2 (1 + 1), level 7 2 (1 + 1)"). So the box of level 5 on the AMD card took its new layers from a parent on the other computer. No single box was cut over both cards here.

**Still open:** 289³ on the AMD card alone; the peak memory of 289³ in blocks (the sampling failed, so 17.19 GB is an estimate, not measured); times with the new timed block and both computers idle, P-b and P-h; one more pull of the cable for `--again`.

### 4v. Boson stars, Proca stars and a user's matter on two computers (N2 of `plan_after_0.18.md`, 30 December)

**Design.** A step of matter needs nothing new between the computers: halos, patches, restriction, new layers and the values of blocks already carry every field of a point. Missing was only that the second computer knows the model. It gets it with the invitation, after the equations: the model's name, and the line that names its operations (`Written::line`): for a built-in field its name and parameters as bits, for a user's `PointMatter` the whole list of operations with its constants.

- **How a model is recognised.** The second computer makes the kernels' text from that line alone (`written_source`), and compares a hash of the texts for both makers' cards, with the run's options, against the first one's. So it never holds a model of its own that could differ, and needs neither the run file nor the user's program.
- **Refused by name, before the first step, on both computers:** a line that the second cannot read; a model whose number of fields is not that of the boxes; texts that differ. A `Matter` with functions of its own is refused when the run file is read, or, through the library, when the tree is given.
- **Before the initial data** the greeting compares the kernels of every built-in field too, so that two different builds of one version do not find out after hours. A user's list is compared with the invitation, after the initial data; it can differ only if one of the two programs is damaged or changed.
- The names of the fields do not travel: the second computer never writes them, and they change no number.
- The version of the wire format is 5.

**Criteria, from the plan, fixed before the code.** The boson-star and the Proca-star run file give the bits of one card on two emulated computers, whole, resumed from a checkpoint in the middle, and where boxes move; a user's scalar field does so through the library; what cannot run is refused by name; every regression test keeps its stored value.

**Results, two emulated computers (two processes on one machine), 31 December.**

| Criterion | |
|---|---|
| the boson-star and the Proca-star run file, whole | met: 0 values differ between the processor, one card and two computers |
| resumed in the middle | met: stopped at step 3 of 6 on two computers or on one card, and gone on with on two or on one: 0 values differ |
| where boxes move | met: a boson star followed by its boxes (stopped at step 10 as well), and a Proca star whose boxes are laid anew by `[grid.adaptive]` (boxes do not follow a Proca star's centre): 0 values differ. Through the library the boxes of a boson star, a Proca star and a user's field move twice and merge once: 0 values differ over 6 steps |
| a user's scalar field | met through the library: 0 of 7 424 688 values differ over 2 steps, in other blocks after the first; and from the run file of the guide's extension, whole and resumed, with the ordinary `roemer assist` as the second computer |
| refused by name | met: different kernels, a wrong number of fields, an unknown model, and a `Matter` with functions of its own |

The first run file for a Proca star with adaptive boxes was no test: its boxes stayed as they were. The threshold was changed until the boxes changed, and the test now asks for it.

**Open:** two real computers. Emulation cannot show the cable's real timing, the time that each card's compiler takes for a field with many components, or an NVIDIA and an AMD card side by side.

## 5. Questions answered (D56, the Author, 22 December 2026)

All recommendations were accepted.

1. **Which runs are "0.004 M"?** A (complete binary, M/32 plus 3 levels, on our own 4090 over two or three nights), B (M/64 plus 2 levels, two layouts, on four cards, for the scaling) and C (isolated hole with the horizon covered, a few M, on four cards).
   *Changed the same day: the goal is performance, so all three are short segments, D as far as it fits, and the whole times are extrapolated (section 4a).*
   Not D or E. The published numbers say which part of the grid has that spacing.
2. **Blocks move with their box.** This refines D50's picture of blocks fixed in space, which would leave slivers at the box's edges: about 4 pieces per axis instead of 3 for 97 points at 32 (64 blocks instead of 27, 1.9× memory instead of 1.7×) in every stage, to save one copy of the box per move,
   against 256 stages of R1's finest box in the same coarse step. A merge or regrid makes the list again. The results are the same either way. Blocks have about 48 points per side.
3. **Lean memory (S6) in the same release.** It nearly halves the memory on one card too, and lets B fit a 48 GB card.
4. **Vacuum black holes (with the built-in fields) first; fluids on several cards are refused** with a clear message until they have their own plan (refluxing, neutrinos and magnetic fields to order).
5. **Rentals are asked for one by one**, each with the live price: two community RTX 4090s (limit $10) after S8a passes, then four H100s (limit $20, section 4a) after S8b passes.

## 6. Risks

- **The speed in a tree is not understood** (22.5 against 14.0 ns). If the difference is in band filling or in work per launch, blocks could make it worse. S0 comes first for this reason.
- **Small grids do not scale.** R1 at M/32 has 45³ boxes before the merger: at 48 points that is one block per hole, two cards busy at most. Quote scaling at M/64 and above, and say so.
- **The extrapolation's schedule.** Nobody has run ten levels here, so when the deeper levels merge is assumed; the total depends on it (deep merged levels dominate). The page states the schedule beside every total.
- **Overlap may fall short** where the driver stages through host memory: eight cards share the processor's memory bandwidth. Measured in S8b and S9; without it the loss is 2–9 % on 4090s and 8–27 % on H100s without NVLink (four and eight cards) [model].
- **Races the emulator cannot show.** S8a finds most for free; repeated runs in S8b. A single differing bit stops the work.
- **Changing the kernels' index arithmetic** touches every GPU run. The one-card path must stay identical and within 2 % of its speed (GP4 before and after, on the 4090).
- **Processor memory:** the tree is also held on the processor, today about 350 bytes per point with `older` (C: 70 GB, before copies). Rented machines need enough of it.
- **The card is on Linux only at night** (00:00–06:00): S0, S8a and S9's segments on it must fit those hours.
- **January:** S1–S8a depend on nobody's decision; S8b and S9 depend on rentals. If S2 or S3 fails its mark, S9 on one card still delivers performance numbers at 0.004 M on time, without scaling.
