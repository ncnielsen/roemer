# RAM expansion for every refined grid (N7 of `plan_after_0.18.md`, O1 of `plan_scaling_matrix.md`)

Written 31 December 2026, before any code of this step. Sections 1 to 6 are fixed by the commit that brings them; what was found afterwards stands in section 7.

**In one paragraph.** Today a run file can keep a part of its grid in main memory only for stars on refined grids, box by box. A box of a vacuum run, a boson or Proca star or a universe can go through the card in slabs, and each point needs to come
onto the card once and to leave it once per *step*, not per stage. By the estimate this takes 1.1 to 1.6 times as long as with everything on the card, on every card and bus considered, so these kinds are built. Stars of fluid keep what they have: whole boxes, copied several
times per step. By the estimate they stay below twice the time if at most the coarser levels wait in main memory, and miss it on a PCIe 3 bus if the finest ones do too. Only their count of bytes is repaired.

## 1. What exists

| Part | State |
|---|---|
| Stars on refined grids, `[device] ram_expansion = true` | whole boxes, `gpu/src/tiers.rs` and `gpu/src/fluid_tree/step.rs`; the plan is `solver/src/run/residency.rs`: the finest boxes stay on the card, the others wait in page-locked main memory and come for each use. Copies are not overlapped with computing |
| Its bytes in `roemer check` | `residency::streamed`, by its own words "an estimate on the high side"; no test compares it with what is copied |
| One uniform grid, library only | `RamExpansionZ4c`: slabs, low-storage Runge–Kutta, every slab in and out at each of the five stages. Measured: 2.7 times as long on an RTX 4090 on PCIe 3 (version 0.1), 1.6 to 1.7 times on an RX 9070 XT |
| Black holes, boson and Proca stars, light, periodic grids, universes in run files | refused by name (`runner.rs`, `validate_in`) |

**What O1 waited for.**

- **R1** is the question whether streaming blocks of one large box pays, to be decided by one measurement on the RTX 4090 with a limit of 2.0 times. It has not been measured. Its model compared two forms: exchange at every stage, or a halo of 12 points and a whole step per visit. Section 2 has a third form, which is better than both by the same model.
- **V1**, the boxes of a tree in blocks on several cards, has been there since 0.15; it ran on real cards too (`guide`, "Several cards"). Its kernels compute any brick of a box from any stored brick, which is all that slabs need.
- **F2**, stars on trees in blocks, has been there since 0.15.
- **GR34** is the test of stars with RAM expansion: a table, M1, a magnetic field and the coupled spacetime on three levels whose boxes merge, with three plans (all boxes on the card, some, none); every value equals the processor's.

So nothing that O1 waited for is missing except the measurement of R1, which needs the real card.

## 2. Design: a step in one sweep

The classical Runge–Kutta step has four stages, and a stencil reaches three points. A box goes through the card in slabs of s planes across x, from one side to the other. When planes up to b are on the card, stage 1 can be computed up to b − 3, stage 2 up to b − 6, stage 3 up to b − 9 and stage 4, the new state, up to b − 12.
So one pass does the whole step. **Every point is loaded once, saved once, and no stage is computed twice.** (R1's second form loads a halo and computes it again; exchanging at every stage moves 1760 bytes in and 1232 out per point.)

- **On the card**, shared by all boxes: the start state and two arrays for the stages on the planes in work (s + 15 or a few more), the sums of the rates twice, a buffer for the planes that go on to the next slab, and two buffers each for planes that arrive and that leave.
- **In main memory**, page-locked: the state of a box; for a box with children also the state before its step, which their time interpolation needs. The two change places at every step, which costs no copy.
- **Overlap:** the next slab arrives and the last one leaves while the card computes. On AMD cards the program has one queue, so copies and computing follow each other there.
- **In place:** a childless box is saved over the state it came from. The planes saved are always 12 behind those loaded.
- **Bands of refined boxes** are filled after every stage as now, from six small pieces of the parent's states (one per face), which stay on the card. They are cut out of the parent's planes while the parent goes through, so they cost no copy over the bus.
- **Restriction** (the child's values into the parent) is a copy without arithmetic. The processor does it in main memory. If the child is on the card and its parent is not, the card packs the points (an eighth of the child) and only these cross the bus.
- **Which boxes wait:** as for stars: the finest boxes stay on the card as long as they fit, the others wait in main memory. A box on the card takes the same sweep; only its home differs.
- **Moves, merges and regridding** go through main memory, where most of the state is. They are not steps, and their bytes are counted apart.
- **A periodic box** (a universe) goes on past its end: the sweep takes n + 24 planes, the first 24 a second time from a copy made before the step, and stages 1 to 3 compute 18, 12 and 6 planes more. The halos across y and z are filled on the card.
- **No kernel changes.** The kernels are those of blocks (`z4c_rk4_block`, `cosmo_block_stage`, `block_fill_band`, `block_brick`), launched on slabs.
- **`roemer check` and the run use one count.** The windows of a sweep are plain arithmetic; from them come the card's memory, the main memory, the bytes per coarse step and the estimated time. The run follows the same windows.

**Limits known beforehand.** One card. A slab is a whole y–z plane, so a box is limited by about 200 to 400 planes on the card: about 800 points per side for 24 GB, which is more than 128 GB of main memory hold. The generalized harmonic system and scalar–Gauss–Bonnet runs have grids of their own and stay refused.

## 3. Estimate of the time

**Numbers.** Time per point and stage: RTX 4090 9.58 ns, a band point 18.7 ns, 103 µs per launch (saved set, measured 28 December 2026); RX 9070 XT 22.2 ns; A100 7.48 ns; H100 5.3 ns (survey, 29 December). Bus, each way: 12 GB/s (PCIe 3), 25 (PCIe 4), 50 (PCIe 5).
The Author's RTX 4090 moved 18.5 GB/s in both directions together, which the guide calls PCIe 3; so 12 GB/s each way is the number to plan with. Copies on the card: 900 GB/s. A universe's stage takes twice vacuum's time.

**Model of a sweep.** The longest of computing (stages, bands, copies on the card, launches), loading and saving, plus one slab's loading and saving at the ends; on AMD the sum of the three. Time over that with everything on the card, for 22 fields (universe: 26):

| Card, bus | box 65³ | 97³ | 193³ | 385³ | 577³ | universe 256³ | 512³ |
|---|---|---|---|---|---|---|---|
| RTX 4090, 12 GB/s | 1.46 | 1.30 | 1.17 | 1.11 | 1.10 | 1.14 | 1.08 |
| RTX 4090, 25 GB/s | 1.41 | 1.26 | 1.12 | 1.08 | 1.08 | 1.11 | 1.07 |
| RX 9070 XT, 12 GB/s, no overlap | 1.46 | 1.40 | 1.34 | 1.34 | 1.36 | 1.27 | 1.24 |
| A100, 12 GB/s | 1.54 | 1.36 | 1.20 | 1.14 | 1.13 | 1.16 | 1.10 |
| H100, 25 GB/s | 1.58 | 1.38 | 1.19 | 1.14 | 1.14 | 1.17 | 1.11 |

Per point and step a vacuum box needs 38 ns of computing on the RTX 4090 and 15 ns each way on the slower bus, so the bus is hidden behind the computing. Small boxes lose more to launches and to the ends of the sweep; they are the last to leave the card. Boson stars (32 fields) and Proca stars (44) load
1.5 and 2 times as much and also compute more; even with vacuum's computing time the bus stays hidden (21 and 29 ns against 38).

**Stars of fluid, whole boxes as today.** Copies and computing one after the other, with the formula of `residency::streamed`, four levels of 129³. The computing is 100 to 140 ns per point and step on the RTX 4090 (recorded: 10.7 ms for 49³; 0.58 s for four levels of 65³):

| Levels in main memory (coarsest first) | 1 | 1–2 | 1–3 | all 4 |
|---|---|---|---|---|
| 12 GB/s | 1.1 | 1.3 to 1.4 | 1.8 to 2.1 | 2.2 to 2.7 |
| 25 GB/s | 1.1 | 1.2 | 1.4 to 1.5 | 1.6 to 1.8 |

## 4. Verdict by kind of run

| Kind | Factor of two | Decision |
|---|---|---|
| Black holes and other vacuum trees, one grid or refined | reached with a wide margin (1.1 to 1.6) | built |
| Boson stars, Proca stars, light, matter of an extension that the block kernels take | reached (the same sweep, more fields) | built |
| Universes and periodic grids | reached (1.1 to 1.3) | built |
| Stars of fluid, coarser levels in main memory | reached | stays as it is; its bytes are counted exactly |
| Stars of fluid, the finest levels in main memory too | **missed on PCIe 3** (2.2 to 2.7), near the limit on PCIe 4 | not extended to boxes larger than the card. `roemer check` says that such a plan may take more than twice as long |
| Generalized harmonic, scalar–Gauss–Bonnet | not estimated: they have no kernels for parts of a box | refused by name, as now |

A sweep for stars of fluid could reach the factor by the same model, since they compute more per point. It is left out for another reason: a star's step has three stages of cells beside points, sums of fluxes at the faces of boxes, a corrected fluid, sweeps of optical depths and the two substeps of the neutrinos, and each needs its own order in the sweep. That is a
project of its own and is not begun here.

## 5. Criteria, fixed before the code

The three given ones are not changed: bytes within 2 % of what `roemer check` tells; equal bits with and without; at most twice the time. In detail ("equal" means: 0 values differ in any bit from the processor or from the run without RAM expansion, which are equal to each other):

| | Criterion | How it is judged |
|---|---|---|
| **X1** | Equal: a tree with moving and merging boxes; all three plans (every box on the card, some, none); Z4c, BSSN and CCZ4; both kinds of outer edge; with and without the algebraic constraints imposed; joins of order 4 and 6; time histories included | emulated card, after every coarse step, slabs of several thicknesses down to the thinnest allowed |
| **X2** | Equal: a boson star, a Proca star, a Maxwell field | emulated, the same |
| **X3** | Equal: a universe (BSSN and Z4c) and a periodic vacuum grid | emulated, the same |
| **X4** | Equal from run files, stopped with and resumed without RAM expansion and the other way round | emulated |
| **X5** | Bytes to the card and back in a coarse step within 2 % of the numbers that `roemer check` uses, for trees, universes and stars of fluid, for every plan of X1 and of GR34 | the run's own count of its copies, emulated. The aim for the sweeps is equality to the byte |
| **X6** | The bytes that the card gives out stay within the plan's memory | the emulated card's own count |
| **X7** | Time at most twice that without RAM expansion, for each kind and plan that section 4 calls reached | **a real card only; met, 31 December 2026** |
| **X8** | The tests notice faults: a plane too few kept between slabs, a state saved before it has been read, the parent's states before and after its step taken for each other | each must change values or give an error |
| **X9** | Without the key nothing changes: the text of every kernel program and every stored regression value stay as they are | no stored file is touched; the tests that compare them |
| **X10** | What cannot use it is refused by name before the initial data | several cards or computers with the key; the generalized harmonic system; scalar–Gauss–Bonnet; stars on one level |

## 6. Steps

1. The windows of a sweep, the plan of a tree and of a periodic box, with their tests (no card).
2. The sweep of one box, then of a tree with moves; X1, X2, X6, X8.
3. The periodic box; X3.
4. Run files, `roemer check`, refusals, the guide; X4, X5, X10.
5. The exact count for stars; X5 for them.
6. A program that measures X7 on a real card.

## 7. Results

31 December 2026, on the emulated card (CUDA's kernels compiled for the processor). No real card was used.

| | Result |
|---|---|
| **X1** | Met: 0 values differ. Z4c over 14 steps with 9 moves, 2 merged boxes and 4 regrids, all three plans; BSSN with the constraints imposed, CCZ4, joins of order 6, 5 steps each with moves and a merger; both outer edges; windows of 1, 2, 3, 5, 8, 13, 28 and 29 planes; four other orders of the three streams |
| **X2** | Met: 0 values differ with light, a boson star's field and a Proca field, 5 steps with moves and a merger |
| **X3** | Met: 0 values differ in any bit from the run without RAM expansion, for five universes (BSSN, Z4c; 12³ to 28³) and two periodic grids. Against the processor every value is equal, but a zero may have the other sign, as on every card before this step |
| **X4** | Met: a hole on three levels whose box moves, two holes with chains of boxes (BSSN), an adaptive grid (CCZ4), a boson star and a universe of 40³, each with the least budget, with a larger one, stopped with the key and resumed without it on the card and on the processor, and the other way round: every row of the output and every value of the state equal the processor's |
| **X5** | Met, to the byte: every step of X1 to X3, and stars of fluid in every step of GR34 after the first (three layouts, all plans; 175.8 MB to the card and 158.1 MB back, for example). In the first step of a run stars move less than is told, since there is no earlier state of the parents yet. **Not met for adaptive grids**: `roemer check` cannot know the boxes that the run will lay out, and says so; the log of the run has the right numbers. The old estimate of stars was too high: 642 GB against 424 GB for the frontier run with every box in main memory |
| **X6** | Met: the arrays held are the planned ones to the byte, and the most that the card gave out stays within the plan for nine budgets |
| **X7** | **Met** on an RTX 4090: at most 1.62 times (below) |
| **X8** | Met: each of the three faults changes values, in a tree and in a universe (there, instead of the parent's states, the planes loaded twice). A state saved too early shows only when the emulated streams run ahead of each other at random; the test does that |
| **X9** | No kernel and no stored value was touched; the tests of blocks and periodic boxes that ran pass. The whole suite has not run |
| **X10** | Met: several cards or computers, stars on one level, a periodic grid with matter and a budget too small are refused with the reason, before the initial data. The generalized harmonic and scalar–Gauss–Bonnet run files refuse it as an unknown key of their `[device]`: the message names the key, not the reason. The refusal of a periodic grid with matter has no test |

**Found on the way.** The windows of a periodic box first kept too few planes at its beginning, where the first stage and not the last one is furthest behind. The test of the windows and the emulated card both showed it.

**Where RAM expansion does not help.** The windows need about 19 planes at least, so a small box takes less of the card whole: a universe of 16³ points needs 9.3 MB whole and 10.5 MB in windows. A budget too small for the windows is refused with the least that would do.
An adaptive grid can outgrow its budget during the run; the run then stops with that message.

**Left out.** A periodic grid with matter (refused by name). Sweeps for stars of fluid (section 4).

**Main memory.** A run holds its tree on the processor, as every run on a card does, and beside it the waiting boxes, which count twice if they have children. Moves and regrids go through the processor's tree; they are not in the bytes per step.

**X7 on a real card** with 24 GB, nothing else running on it:

```
cargo test --release -p roemer-gpu --lib ram_expansion_takes_at_most_twice_the_time -- --ignored --nocapture
```

On an AMD card with `--features hip`. It times a tree of five boxes of 161³ with 5, 2, 1 and 0 of them on the card, and a universe of 256³, against the runs without RAM expansion, and fails above twice the time. `NR_RAM_POINTS` and `NR_RAM_UNIVERSE` set other sizes, for a smaller card.
For stars of fluid with every box in main memory, which section 4 expects to miss the factor on PCIe 3, compare the seconds of

```
echo 5 | cargo run --release -p roemer-gpu --example star_memory -- time transport
echo 5 | cargo run --release -p roemer-gpu --example star_memory -- time streamed
```

**Result of X7, 31 December 2026, 17:36 to 17:48.** RTX 4090, code 34f8161e, one run each, with other work on the processor. All are below twice the time.

| What | Without, s | In main memory | Times as long |
|---|---|---|---|
| Five boxes of 161³ | 5.854 | none | 1.12 |
| | | levels 1 to 3 | 1.22 |
| | | levels 1 to 4 | 1.33 |
| | | all five | 1.37 |
| A universe of 256³ | 1.963 | the whole box, in 7 windows | 1.06 |
| Stars of fluid, seconds per step | 0.779 | every box | 1.62 |

With all five boxes in main memory the card holds 2.01 GB in place of 8.01 GB. The card is connected here by PCIe 3 with 16 lanes, the slower case that section 4 worried about.
