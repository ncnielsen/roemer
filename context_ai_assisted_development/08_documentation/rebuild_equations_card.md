# The equations written once: the same text on one card (RW-5b)

27 December 2026. Branch `rebuild/equations-card-0.17`. This is the deciding point of `plan_rebuild_0.17.md` (step 3). RW-5a wrote the vacuum equations once and records their operations for the processor (`rebuild_equations_once.md`); here the record is printed as the source of a kernel for CUDA, HIP and the emulated card. This page is committed before the program.

## What is built

1. **The printed function.** From the record of `z4c_rates::interior` for a set of options: a device function with the signature of `z4c_rhs_point`, vacuum only. The options that decide the operations (formulation, lapse, shift, damping divided by the lapse, form of the dissipation and its weight, Γ̃ in the Ricci tensor) are fixed in the text; the numbers (h, σ, κ₁, κ₂, η, floor of χ, shift weight) stay arguments. Every kernel around it (right-hand side, fused stages of the step, boundary) is today's text, so only this function differs between old and new.
2. **The switch.** A constructor hidden from the documentation, for the measurement and the tests. No run file, no option and no environment variable reaches it. Today's function stays what every run uses.
3. **The order of the text.** The operations, their operands and their order inside a sum are fixed by the bits. Free is when a value is computed or loaded, and whether it is computed or loaded again. The printer uses that to keep few values alive at a time, because a card has 255 registers of 32 bits for a thread (127 numbers) and what does not fit goes to memory. More than one order may be measured.
4. **The comparison on the emulated card**, over the options of RW-5a that apply to vacuum.
5. **The measuring program** `gpu/examples/equations_speed.rs`: old and new alternating on the card at 65³, 129³ and 193³, right-hand side and whole steps, a table, and the bits compared there.

## Criteria, set before the program

| | Criterion |
|---|---|
| B1 | Emulated card: for every set of options in the test, 0 values of the new right-hand side and of the state after whole steps differ from today's kernel. Two NaN count as the same, whatever their sign. |
| B2 | Each real card (RTX 4090, RX 9070 XT): the measuring program finds 0 differing values at each size. |
| B3 | Each real card: whole steps with the new kernel are at least as fast as with today's at 65³, 129³ and 193³: (median time old)/(median time new), rounded to two decimals, is at least 1.00 at each. The right-hand side alone is reported and does not decide. |
| B4 | One order of the text meets B3 on a card in the same run of the program at all three sizes. The two cards may use different orders of the same operations. |
| B5 | The program ends within two minutes on a card, compilation included. |

B1 to B3 together decide. If B3 fails on either card for every order, today's kernels stay, as rule 3 says.

Reported and not deciding: the time to compile, the registers and the memory for values that did not fit, where the compiler tells them.

## What was found while writing the program, before any measurement on a card

Both compilers run here without a card: NVIDIA's (NVRTC 12.4 for `sm_89`) gives the machine code of the RTX 4090, and clang 19 stands in for hipRTC (`gfx1201`). Today's kernel of a stage does 9,632 operations in double precision at a point on the RTX 4090. The card does about 0.65·10¹² of them in a second, which makes about 15 ns; measured are 13.7 ns per point and stage. So this number, and not memory or spilling, sets the speed there. The printer therefore also does the following, each with the same bits (`solver/src/spacetime/oplist/card_text.rs`):

- **Divisions by a divisor that several quotients share**: x/y as q = x·z, r = q·y − x, q − r·z, with z = 1/y, r and the last line in one rounding each (`fma`). The result is x/y correctly rounded (P. Markstein; Theorem 1 of N. Brisebarre, J.-M. Muller, S. K. Raina, IEEE Transactions on Computers 53, 1069 (2004)) as long as nothing on the way is too large or too small. The exponents of x and y are asked in whole numbers. At a point where one is outside, all is computed again by a second copy of the text with plain divisions. Three operations instead of about eight.
- **Products with ±2^k, k ≥ 0, inside sums** in one `fma`: the product is exact, so there is one rounding either way. The one exception is a field above about 10^306, where 2^k·x is no number any more.
- **The upwind side** is chosen among the fields, not between two computed differences.

| As compiled, for a point and stage (Z4c, 1+log, Gamma driver, dissipation) | By hand | Printed, by output | Printed, few alive |
|---|---|---|---|
| RTX 4090: operations in double precision | 9,632 | 5,851 | about 5,740 |
| RTX 4090: values to and from memory for lack of registers (loads + stores) | 1,119 + 462 | 1,372 + 972 | about 900 + 600 |
| RX 9070 XT: operations in double precision | 9,724 | 5,388 | 5,388 |

(The printed columns without the second copy. The values on their way through memory are counted as instructions.) These numbers let one expect a gain; they are no measurement of speed.

The two orders of the text that are measured: **by output**, each output with what it still needs; **few alive**, made from the last line to the first, always the line that adds the fewest numbers to those kept (at most 200 instead of 442 as written), where a field's value not used for a while is read again.

## Results on the emulated card

27 December 2026, laptop (`gpu/src/printed_equations_tests.rs`): the right-hand side with and without a floor of χ, and two whole steps with each outer boundary, on random fields; among them χ ≤ 0, no shift, zeros of both signs, and numbers of 10^−310 to 10^290 that need the second copy. Half of the sets of options were printed in one order, half in the other.

| Sets of options | Values compared | Differ |
|---|---|---|
| 23 sets in which every two options occur together | 5,387,888 | 0 |
| 84 of the 960 sets (every 23rd, from two starts) | 19,677,504 | 0 |

B1 is met for these sets. All 960 are a test of their own (`…_for_every_set_of_options`, ignored in the usual run, in parts with `NR_PART` and `NR_PARTS`), run in full on 27 December: section "R1, bits" below. Four sets are in the usual run.

The measuring program with `quick` (17³ and 25³) on the emulated card: 0 values differ. Its times there say nothing about a card.

## How to measure

`cargo run --release -p numerical-relativity-gpu --example equations_speed`, on the RX 9070 XT with `--features hip`. It ends with the verdict on B2 and B3 and the seconds it took. The compilation is the longer part: on the laptop, with other work running, 39 s for each printed kernel with NVIDIA's compiler, and with clang for AMD 31 s for today's program and 69 s for one of the printed ones. So B5 is in doubt on the RX 9070 XT.

## Results on the cards

**RX 9070 XT** (27 December, commit 525dcf00, 78 s, nothing else on the card): B2 and B3 met by both orders. `kernel_programs_compile_for_amd` passes with the printed source, so hipRTC takes it.

| grid | kernel | step, ns per point and stage (smallest–largest) | speed | right-hand side, ns per point | speed | values that differ |
|---|---|---|---|---|---|---|
| 65³ | by hand | 24.56 (24.34–24.57) | 1.00 | 22.57 | 1.00 | 0 |
| 65³ | printed, by output | 19.50 (19.22–20.37) | 1.26 | 16.21 | 1.39 | 0 |
| 65³ | printed, few alive | 18.73 (17.84–18.77) | 1.31 | 14.74 | 1.53 | 0 |
| 129³ | by hand | 22.67 (22.61–23.04) | 1.00 | 21.20 | 1.00 | 0 |
| 129³ | printed, by output | 18.30 (18.13–18.35) | 1.24 | 16.01 | 1.32 | 0 |
| 129³ | printed, few alive | 16.11 (16.06–16.17) | 1.41 | 13.55 | 1.56 | 0 |
| 193³ | by hand | 21.79 (21.78–21.80) | 1.00 | 21.12 | 1.00 | 0 |
| 193³ | printed, by output | 17.73 (17.71–17.78) | 1.23 | 16.58 | 1.27 | 0 |
| 193³ | printed, few alive | 15.02 (15.00–15.06) | 1.45 | 13.58 | 1.56 | 0 |

**RTX 4090** (27 December, commit 525dcf00, 139 s, nothing else on the card):

| grid | kernel | step, ns per point and stage (smallest–largest) | speed | right-hand side, ns per point | speed | values that differ |
|---|---|---|---|---|---|---|
| 65³ | by hand | 14.18 (14.17–14.61) | 1.00 | 13.48 | 1.00 | 0 |
| 65³ | printed, by output | 14.99 (14.97–14.99) | 0.95 | 14.37 | 0.94 | 0 |
| 65³ | printed, few alive | 12.23 (12.21–12.24) | 1.16 | 10.57 | 1.28 | 0 |
| 129³ | by hand | 14.03 | 1.00 | 12.95 | 1.00 | 0 |
| 129³ | printed, by output | 15.48 (15.42–15.50) | 0.91 | 14.34 | 0.90 | 0 |
| 129³ | printed, few alive | 10.96 (10.94–10.98) | 1.28 | 9.33 | 1.39 | 0 |
| 193³ | by hand | 13.43 (13.41–13.44) | 1.00 | 12.93 | 1.00 | 0 |
| 193³ | printed, by output | 15.66 (15.65–15.68) | 0.86 | 15.19 | 0.85 | 0 |
| 193³ | printed, few alive | 10.81 (10.79–10.82) | 1.24 | 9.29 | 1.39 | 0 |

To compile took 25.1 s by hand, 17.0 s by output and 28.9 s few alive.

**The verdict against the criteria:**

- B2 is met on both cards by both orders: no value differs.
- B3 is met on both cards by "few alive". "By output" misses it on the RTX 4090 at all three sizes (0.95, 0.91, 0.86), although it does 40 % fewer operations than the kernel by hand: it moves more numbers through memory.
- B4 is met by "few alive", the same order on both cards.
- B5 (two minutes) is met on the RX 9070 XT with 78 s and missed on the RTX 4090 with 139 s. It is about the measuring program, not about runs.

So rule 3 of `plan_rebuild_0.17.md` is met, and the printed kernels in the order "few alive" replace those by hand. "By output" goes. The measuring program had both kernels and goes with the one by hand; it is at 525dcf00.

## The replacement

**What it must keep and may cost**, set by the task before the work:

| | Criterion |
|---|---|
| R1 | No bit changes: 0 values differ between the kernel by hand and the printed one for all 960 sets of options, and no recorded digest changes. |
| R2 | What a user waits for the compiler at the start of a run is at most 1.25 times what it was, for every set of options tried. |
| R3 | No set of options is left on code written by hand without being named here. |

**How.** The options are fixed in the printed text, and a run knows them only when it steps. So the program of a grid or a card no longer holds the kernels that need the rates. Each of these is a program of its own, compiled when a run first asks for it with its options, and
kept with the grid, the other boxes on the card, or the card (`gpu/src/stages.rs`). There are seven: the right-hand side, the fused stage and the low-storage stage of one grid, the last one also in slabs (RAM expansion), the stage of a block, and those of a
universe's and a star's block. The kernels by hand were compiled for all options and for all these uses together. Cards that are timed at the start of a run are timed with its own equations, otherwise their stages would be compiled twice.

**Matter.** The spacetime's part takes the stress-energy and the rates of the matter's own fields as numbers. Those come, as before, from the matter model's functions, written by hand; so does the metric they are given (`matter_at_point` in `z4c.cu`).

**Still by hand**, for every set of options: the outer boundary, the Weyl scalars with the Ricci tensor they need, the matter models. None of them is part of the spacetime's rates inside the grid.

**R1, bits** (emulated card, 27 December). The kernel by hand is gone since c7f5b888, so it is compared at the commit before, abdb70f2; from c7f5b888 on, the test compares the card with the processor.

| Compared | Values | Differ |
|---|---|---|
| By hand and printed, 7 of the 960 sets (right-hand side, steps, Maxwell's field) | 2,683,296 | 0 |
| By hand and printed, six other matter models, one set | 1,022,208 | 0 |
| Processor and printed, 7 of the 960 sets | 994,896 | 0 |
| Processor and printed, four other matter models, one set | 66,500 | 0 |

**All 960 sets** at abdb70f2, on a larger computer in 32 parts of 30 sets (27 December, 20:27 to 21:00): 32 × 11,499,840 = **367,994,880 values compared between the kernel by hand and the printed one, 0 differ**. With the recorded digests unchanged, R1 is met.

**R2, compiling.** Processor seconds on the laptop, the smallest of one to four timings, without a card. Other work was running, so single numbers are uncertain by up to a factor of two, and the ratios are rough.

NVIDIA (NVRTC 12.4, RTX 4090). Until now the compiler was asked for machine code (`sm_89`), which the program threw away: it takes only the text, and the driver makes the machine code again. Asked for the text alone (`compute_89`) it gives the same text. "Before" is the former program with the thrown-away code, "now"
the text of the new programs, the kernels that every run needs and one stage kernel. The driver's own time comes on top of both and is not measured here.

| Run | Before | Now | Ratio |
|---|---|---|---|
| One card: Z4c, vacuum | 44.4 | 3.2 + 7.4 | 0.24 |
| One card: CCZ4, Z4cc, BSSN | 44.4 | 3.2 + 6.5, 8.7, 8.6 | 0.22–0.27 |
| One card: Z4c with Maxwell's field | 44.4 | 3.2 + 13.9 | 0.39 |
| One card: Z4c with a Proca field | 42.4 | 2.2 + 18.5 | 0.49 |
| Blocks on several cards: vacuum | 19.6 | 0.6 + 12.7 | 0.68 |
| Blocks: star | 37.9 | 0.5 + 13.8 | 0.38 |
| Blocks: universe | 26.3 | 0.7 + 17.0 | 0.67 |

AMD (hipRTC of ROCm 10.2 for `gfx1201`, which runs without a card; the smallest of two or more timings; there is no second compilation by the driver). "First" is the text as it was on the first try, with the second copy of the equations as one run of statements:

| Run | Before | First | Now | Ratio |
|---|---|---|---|---|
| One card: Z4c, vacuum | 17.8 | 3.4 + 22.5 | 3.4 + 11.5 | 0.84 |
| One card: CCZ4, Z4cc, BSSN | 17.8 | | 3.4 + 14.7, 13.2, 11.7 | 0.85–1.02 |
| One card: Z4c with Maxwell's field | 17.8 | | 3.4 + 16.0 | 1.09 |
| One card: Z4c with a Proca field | 17.4 | | 2.9 + 14.6 | 1.01 |
| Blocks: vacuum | 10.5 | 1.5 + 26.2 | 1.5 + 13.8 | **1.46** |
| Blocks: star | 15.9 | 1.6 + 23.3 | 1.6 + 16.0 | 1.11 |
| Blocks: universe | 22.7 | | 1.6 + 14.1 | 0.69 |

- NVIDIA: R2 is met for every set tried, as far as the compiler goes. A step that uses a second kernel of the seven waits for that one too.
- AMD: met for all but one. **Blocks in vacuum miss it**: 15.3 s instead of 10.5, a ratio of 1.46 where 1.25 was allowed. The Author has accepted this miss for 0.17 (decision D139, 27 December 2026).
- These numbers replace the first ratios for AMD (1.6, 1.7 and 1.3), which came from clang 19 in place of hipRTC and with other work on the computer.
- hipRTC keeps what it compiled on disk (`~/.cache/comgr`): with ROCm 10.2 the same kernel took 35.8 s the first time and 0.1 s the second. AMD's documentation says that this is on from ROCm 7.0 and off in 6.4.1. So with ROCm 7 or newer the wait comes once on each computer for each set of options: for blocks in vacuum 4.8 s more than before. NVIDIA's driver keeps its machine code, but the text is made anew at every start.

**The second copy on AMD.** It has to stand in the kernel, because AMD's compiler may leave no function separate, and it took two thirds of the time: the search for registers in one run of some thousand statements. It now stands in pieces of 200 statements, each behind a condition that is always true
but unknown to the compiler, so that each piece is handled alone. The stack of a block's kernel falls from 5,072 to 3,184 bytes and the values without a register from 3,340 to 1,786; without a second copy at all it would be 3,104 bytes and 1,143. So the usual path should lose nothing; its speed is
not measured on a card yet. NVIDIA's compiler takes six times as long with the pieces and keeps the text without them. The test compares both texts with the processor.

A block had two stage kernels, one for blocks without points of the outer boundary. That was worth it while the other one held the rates twice. Now both hold them once, and one kernel serves both (c7b980ef). Its speed on the RTX 4090, with the example `block_speed` at c9660012 and at 797f7800 (27 December, 21:30 to 22:35, one pass each, the processor busy with other runs; ns per point and stage, for a binary's boxes with all that a step needs):

| Work | c9660012 | 797f7800 | Faster by |
|---|---|---|---|
| One grid of 24³ to 149³, whole (7 sizes) | 9.59–19.39 | 9.60–19.48 | within 0.5 % |
| The same in blocks (25 cases) | 9.93–21.47 | 9.93–21.59 | within 1.1 % |
| Binary, boxes apart, one card's tree | 13.90 | 13.89 | 0.1 % |
| in blocks of about 32, 48, 64, 128 points | 14.86, 14.49, 13.67, 13.67 | 14.51, 14.06, 13.30, 13.30 | 2.3, 2.9, 2.8, 2.7 % |
| Binary, boxes merged, one card's tree | 11.59 | 11.59 | 0.0 % |
| in blocks of about 32, 48, 64, 128 points | 14.44, 13.17, 12.96, 11.32 | 13.97, 12.61, 12.41, 11.24 | 3.2, 4.2, 4.2, 0.7 % |

So on NVIDIA the one kernel, with the second copy of the equations as it now is, costs nothing. The same on an AMD card is not measured yet.

**R3.** No set of options is left on code by hand: `z4c_rhs`, `z4_sc_rhs` and their derivatives are deleted.

**Saved speeds.** The numbers of the RTX 4090 that the program holds for plans without a card, and for a card whose timing is disturbed, were measured with the kernel by hand. They are now too slow by about the factor above and have to be measured again. On the RTX 4090 with nothing else running: `cargo run --release -p roemer -- check --measure rtx4090.toml`, three times. The middle values of `launch_us`, `point_ns`, `halo_point_ns`, `band_point_ns` and `outer_point_ns` go into `gpu/src/multi/machine/rtx-4090.toml`;
its name, the nominal memory and the two links, which are assumed, stay. The tests of the planner in `gpu/src/multi/machine.rs` and `gpu/src/multi/planner/tests.rs` hold the old numbers as text (13.7 and those beside it), and some check which plan follows from them: they are to be looked at in the same commit.

**The timing of the cards was wrong with the printed kernel** (found and repaired on 28 December, 1cf1c0b0). Three measurements for the saved speeds of the RTX 4090 gave 22.4 ns a point and stage, where `block_speed` had given 11 to 14.5 on the same card. They were not saved, and 0.16.1 and this branch (34a7e936) were run in turns
on it, nothing else on the card:

| | 0.16.1 | 34a7e936 |
|---|---|---|
| time per launch, µs | 110 | 224 |
| time per point and stage, ns | 13.34 to 13.37 | 22.43 to 22.45 |
| more at the outer boundary, ns | 18.66 to 18.85 | 11.43 to 11.53 |
| a border's and a band's point, ns | 0.78, 18.7 | the same |

`the_planners_marks_on_real_cards` at 34a7e936 missed P-a in all four cases, always too slow:

| Case | Measured | Predicted | Off |
|---|---|---|---|
| R1 apart | 1.5102 s | 2.6413 s | +75 % |
| R1 merged | 4.9532 s | 9.7351 s | +97 % |
| 97³ | 0.0441 s | 0.0923 s | +109 % |
| 193³ | 0.3208 s | 0.6862 s | +114 % |

- *Cause.* Program, options, shape and groups of threads of the timed block are a step's. Its numbers were not: it was described as flat space with small waves, but `Z4cGrid::new` fills a grid with zeros, so χ, the lapse and det γ̃ were waves about 0, half of them negative. The kernel by hand had one path for all numbers. The printed one
  computes a point again, with every division as one, where a divisor is out of the usual range. In the block of 64³ points that were 131,107 of 262,144 points, and every group of 32 threads had one. No run was slower for it, only the prediction was wrong.
- *A mistake on the way.* A first count on the processor gave 0 such points and seemed to rule this out. It took the description for the state and used ones where the block had zeros. A second one used another floor of χ than the kernel and gave too many (184,783). The count above agrees with the emulated card's in the two sizes compared (846 of 1,728 and 9,850 of 19,683).
- *Repair.* The waves are about flat space. `the_timed_blocks_take_the_path_of_a_step` asks, on the emulated card, that a step takes the program that the timing compiled, and that no point of the timed blocks or of a run's boxes is computed again; the old numbers are noticed.
- *Not affected:* universes, whose timed block added the ones itself. Stars are planned with the same timing as boxes in vacuum.
- *P-c.* The first of five measurements took 9.08 s, the others at most 3.02 s. The first one compiles the kernel, which 0.16.1 did before the clock started. P-c's own words are "compiling not counted", but since 0.17 the test counted it.

**After the repair** (RTX 4090, 1cf1c0b0, 28 December, nothing else on the card): P-a is met in all four cases, and P-d, P-h, O-d and O-e are met. P-c is **missed** by the first measurement, which compiles the kernel (13.41 s); the other four took at most 3.04 s.

| Case | Measured | Predicted | Off |
|---|---|---|---|
| R1 apart | 1.5093 s | 1.4964 s | -0.9 % |
| R1 merged | 4.9499 s | 4.9967 s | +0.9 % |
| 97³ | 0.0441 s | 0.0445 s | +0.9 % |
| 193³ | 0.3207 s | 0.3144 s | -2.0 % |

The middle values of its five measurements: 103.5 µs per launch, 9.60 ns per point and stage, 0.785 ns per border point, 18.79 ns per band point, 7.98 ns more at the outer boundary. The saved speeds are below.

**P-c's test after that miss.** It is brought back to the criterion's words: the kernel of the timed blocks is compiled before the clock starts, as in 0.16.1, and the test checks that none is compiled while it runs. The 5 s stay. The miss of 1cf1c0b0 stays on record. **Met** on the RTX 4090 with the changed test (28 December, afternoon): 2.98 to 3.03 s in all five; P-a (+0.1, +1.1, +1.0, -1.9 %), P-d, P-h, O-d and O-e are met in the same run.

**On the RX 9070 XT** (d06e3426, which contains the repair and P-c's corrected test, 28 December): P-a is met in all four cases (-0.3, +4.2, +2.7 and +3.2 %), and P-c with 2.83 to 2.84 s; P-h, O-d and O-e are met.

P-d is **missed** by one number: the time of a band's point was 27.673, 27.749, 27.772, 30.613 and 30.668 ns, up to 10.4 % from the median where 10 % is allowed. The two groups are not new: d1cd073c, a version of 0.16, gave 27.791, 30.601, 30.631, 30.645 and 30.693 ns on this card on 26 December. There the median lay in the upper group, 9.3 % from the lowest number, so P-d was met. The
values are the same; how the five fall into the two groups decides. Why there are two is not known. For the four cases of the test it does not matter: the five plans are predicted within 0.0 % of each other.

**The saved speeds of the RTX 4090** (28 December, three runs of `roemer check --measure` at 8cb92dd4, nothing else on the card, the processor about half loaded). The middle value of each number is in `gpu/src/multi/machine/rtx-4090.toml`:

| | Before, kernel by hand | Three measurements | Saved | Furthest from it |
|---|---|---|---|---|
| µs per launch | 83.0 | 103.26, 103.07, 102.74 | 103.07 | 0.32 % |
| ns per point and stage | 13.7 | 9.581, 9.575, 9.588 | 9.581 | 0.08 % |
| ns per border point | 2.2 | 0.7805, 0.7809, 0.7808 | 0.7808 | 0.03 % |
| ns per band point | 20.6 | 18.705, 18.701, 18.706 | 18.705 | 0.02 % |
| ns more at the outer boundary | 25.8 | 7.959, 7.979, 7.937 | 7.959 | 0.27 % |

The numbers before came from a fit to the times of whole steps, not from the timing of a block, so the two columns do not differ by the kernel alone. What the planner's tests expect follows the file: the saved numbers in two tests, and the second card of `two_computers`, which is 0.6 times as fast. The step times of the kernel by hand (R-a in `model.rs`) are compared with the constants of that time as before; no stored time is changed. A border point now costs about a third, so the planner cuts a universe of 96³ on two cards into eight blocks instead of two halves; the test that works out two halves by hand sets the former cost of a border itself. In the guide, a universe of 512³ on six cards takes 21.2 GB on the fullest instead of 21.3.
`the_saved_set_predicts_a_real_cards_steps` is new: with the saved set the four steps of P-a above are predicted within +0.2, +1.0, +1.0 and -2.0 %; it allows the 15 % of P-a.

**The planner and the new speeds.** With them C-i of [plan_multi_gpu.md](plan_multi_gpu.md) (no coarse step is predicted slower than with every level cut for itself, as the first planner did it) was **missed** in one case, by 0.022 %: layout B with the boxes apart, two equal cards and 2.5 Gb/s between them, 18.990 s instead of 18.986. The first planner cut as if the cards were in one computer; the present one compared its choice only with cuts made for the real link.
It now tries those cuts too, made as if copies between cards took no time (`together` in `align.rs`), and takes them only where the whole step, with the real link, is quicker. After that C-i is **met** in all 92 cases, with the criterion unchanged. That one case is planned otherwise than before the repair, the other 91 are not, and none is slower. Choosing the cuts for 8 cards takes 27 ms instead of 22 (C-g allows 50). One card alone is planned as before.
