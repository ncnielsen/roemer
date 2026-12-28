# The equations written once: the other systems (RW-5c)

Part of step 5 of [`plan_rebuild_0.17.md`](plan_rebuild_0.17.md), branch `rebuild/equations-others-0.17`, planned on 27 December 2026. It goes on from [`rebuild_equations_once.md`](rebuild_equations_once.md) (processor) and [`rebuild_equations_card.md`](rebuild_equations_card.md) (card). Sections 1 to 4 were written before any program and any measurement of it.

## 1. What is there twice today

Operations: instructions in double precision at a point in the machine code for an RX 9070 XT (hipRTC of ROCm 10.2), from the kernels as they are. (An operation in a loop that the compiler keeps counts once there, though it is done several times. So the numbers say how long the code is, not how much a point costs; noted afterwards.)

| Part | Card, by hand | Operations | What stands in the way of one list |
|---|---|---|---|
| Weyl scalars with the Ricci tensor, physical K_ij (`z4c.cu`, `psi4.rs`) | about 230 lines | 2,042 | nothing. The Ricci tensor is already written once for the processor |
| What a matter model is given (`matter_at_point`), and the models Maxwell, Maxwell with cleaning, scalar, complex scalar, Proca | about 40 lines and the models | about 2,000 with Maxwell, beside some 5,300 of the spacetime | nothing in these models. A model of the user's own is a function we do not see |
| Generalized harmonic (`gh.cu`, `gh/equations.rs`) | 170 lines at a point | 3,245 | the stencils depend on the point (excision, edges); a logarithm made of bit operations |
| Scalar Gauss–Bonnet (`sgb.cu`, `sgb/equations.rs`) | 320 lines | 7,825, and 4,794 instructions that move numbers through memory | an 11 × 11 system solved with pivots, that is with branches on values |
| Radiation fluid of cosmology (`cosmology.cu`, `cosmology/fluid.rs`) | 200 lines | 4,642 | fallbacks on values at the faces; its files are close to those that the order of steps for matter changes |
| Outer boundary (`z4c.cu`, `boundary.rs`) | about 90 lines | about 530 | stencils that depend on the point; the same few operations for each field, so nothing occurs twice |

## 2. The order, by gain against risk

1. **Weyl scalars, the Ricci tensor, K_ij.** `weyl_eb` over the number type `Real`; one list from the fields to E_ij and B_ij, on the processor and printed for the card. *Gain:* `ricci_conformal`, `weyl_eb` and their differences go from `z4c.cu`; the program that every run compiles gets shorter. A step is not faster, since the scalars are computed only for waves and output. *Risk:* small. It is also the first list with outputs that are no rates.
2. **What matter is given, and the five field models.** The models over `Real`, recorded in the same list as the spacetime, so that both share the metric and its derivatives. *Gain:* the largest: on the processor matter is the one part still called point by point (3,876 ns with Maxwell against 2,577 without); on the card the part by hand is over a quarter of the operations. *Risk:* medium: `Matter` and `GpuMatter` are open to users. They stay as they are; a model may say in addition that it can be recorded, and one that does not is called as today.
3. **Generalized harmonic.** The list begins at the differences: ψ, Q, H and their 132 derivatives are its inputs, and the stencils stay where they are, on both devices. The logarithm becomes an operation of the list that calls today's function on each device. *Gain:* the processor, by hand and point by point today, should gain most; the card some, because the sums over symmetric pairs repeat. *Risk:* medium.
4. **Scalar Gauss–Bonnet up to its linear system.** The matrix and the source as one list; the solver with pivots stays by hand on both devices. *Risk:* large: sums over four indices make a long text, and the compilers' time grows faster than its length. So the list is recorded and counted **first**, on the processor only (rule S3).
5. **Radiation fluid.** Not before the order of steps for matter is merged. Nearly no operation occurs twice there, so no gain in speed is expected, only one text instead of two.
6. **The outer boundary stays by hand** (decided on 27 December). No operation occurs twice, its cost is small, and its stencils would need a list for every kind of point. Its two texts are compared bit for bit in the tests.

The linear code (`linear.cu`, about 150 lines at a point) is not in the task. It would be easy after 1, and few runs use it.

Each of 1 to 5 is a commit or more of its own that can be merged alone. The order of steps, the hosts' stepping and `fluid*.cu`, `mhd.cu`, `m1.cu`, `leakage.cu` are not touched.

## 3. Criteria

| | Question | Criterion |
|---|---|---|
| O1 | Same results on the processor? | 0 values differ in any bit between the function before (kept in the test until the comparison is done) and after, on random fields with χ ≤ 0, no shift and numbers of 10^−310 to 10^290, for every option of the system that changes its operations. Two NaN count as the same |
| O2 | Same results on the card? | 0 values differ between the emulated card and the processor for the same cases, with the text for NVIDIA and the one for AMD |
| O3 | The recorded results | no digest changes; nothing recorded anew |
| O4 | Processor's speed (one core, 65³, both versions in turns, medians) | part 2: Z4c with Maxwell at least 1.25 times faster; part 3: at least 1.5 times; parts 1, 4 and 5: not slower (ratio at least 0.95) |
| O5 | Speed on a real card (each of RTX 4090 and RX 9070 XT, 65³ and 129³, median of the times by hand over the median of the new) | parts 2 to 5, a whole step: at least 1.00 at each. Part 1: the Weyl scalars at least 0.90, as they are computed rarely |
| O6 | The wait for the compiler at the start of a run | at most 1.25 times what it is at the start of this branch, for each system, with NVRTC and with hipRTC |
| O7 | The build of the solver | at most 10 % longer |
| O8 | A model of the user's own | the tests with a model that is not recorded pass unchanged on both devices |

## 4. Rules, fixed beforehand

- **S1.** A part that misses O1, O2 or O3 is not merged.
- **S2.** A part that misses O5 or O6 on either kind of card keeps its kernel by hand on both, and the document says so. The processor's half may still be merged, if it meets O4. So the kernel by hand is deleted in a commit of its own, after the measurement.
- **S3.** Scalar Gauss–Bonnet goes to a card only if the counted list has at most as many operations as the kernel by hand and the first compilation meets O6. Otherwise it stops there.
- **S4.** An O4 between 1 and the number named is reported as missed and left to the Author.
- **S5.** Equations and options are not changed, also where a second look finds something: that is reported.
- No other code is read or copied; the sources are our own two texts, which agree bit for bit today.

## 5. Part 1: the Weyl scalars

**What is built.** `solver/src/spacetime/weyl.rs` holds E_ij and B_ij from the fields, and K_ij, over the number type; `psi4::weyl_eb` is the same function for both. The processor records it once and carries it out for up to 64 points along z at a time. For the card it is printed with every division as one, in the order of
the outputs: one text, without a second copy for far numbers.

**The Weyl kernels are a program of their own** (`gpu/src/weyl.cu`), compiled when a run first asks for waves. In the program that every run compiles, the printed text took AMD's compiler 7.5 s more: it is one long run of statements where the text by hand has loops, and the kernel of a whole grid and the one of slabs were both
there. On its own it needs nothing of matter or options, and only one of the two kernels is compiled. The linear code's program is divided in the same way into whole grid and slabs; two kernels in it that nothing called are gone.

| | Question | Result | |
|---|---|---|---|
| O1 | Same bits on the processor? | 9,440,112 values against the functions as they were, 4,292,114 of them finite and not zero: 0 differ. χ ≤ 0 and numbers of 10^−310 to 10^290 included | **met** |
| O2 | Same bits on the card? | emulated: 1,639,056 values, printed and by hand against the processor, whole grids and slabs, 289,340 of them not zero (the edge of a grid is): 0 differ | **met** |
| O3 | Recorded results | processor: `golden_runs` 18 of 18; card, emulated: `golden_gpu` 23 of 23, `golden_cards` 30 of 30; no digest changed | **met** |
| O4 | Processor, one core, 65³, in turns, median of 7: at least 0.95 | 13,845 → 1,284 ns a point: **10.8 times** as fast. "Before" is a copy of the functions in the test | **met** |
| O5 | Real cards: at least 0.90 | RX 9070 XT (28 December, commit 34a7e936): 65³ 10.665 ns a point by hand, 9.607 printed, **1.110**; 129³ 12.420 and 11.064 ns, **1.123**; 0 of 3,295,500 and 0 of 25,760,268 values differ. RTX 4090 (28 December, the same commit, processor busy): 65³ 7.698 and 7.161 ns, **1.075**; 129³ 9.080 and 7.811 ns, **1.162**; as many values, 0 differ | **met** on both |
| O6 | Compilation, at most 1.25 times, for each system | the table below: at most 1.15 | **met** |
| O7 | Build of the solver, at most 10 % longer | processor time 96.8 → 97.7 s, the smaller of two each: 1 % | **met** |

Seconds of the compiler for a run that extracts waves, the smallest of four or more. AMD: hipRTC of ROCm 10.2 for `gfx1201`. NVIDIA: NVRTC 12.4, the text (made at every start) and the machine code (kept by the driver), from one compiler. The first number of a sum is the program that every run needs, the last the Weyl program.
A run without waves does not compile that one.

| Run | AMD before | AMD now | Ratio | NVIDIA before | NVIDIA now | Ratio |
|---|---|---|---|---|---|---|
| One card, Z4c in vacuum | 2.6 + 11.5 | 1.5 + 11.5 + 3.0 | 1.13 | 2.5 + 7.4 | 0.8 + 7.4 + 2.2 | 1.05 |
| The same in slabs | 2.6 + 11.5 | 1.5 + 11.5 + 3.2 | 1.15 | 2.5 + 7.4 | 0.8 + 7.4 + 2.4 | 1.07 |
| Linear code | 2.6 + 7.0 | 1.5 + 3.7 + 3.0 | 0.85 | 2.5 + 10.3 | 0.8 + 3.8 + 2.2 | 0.53 |
| Linear code in slabs | 7.0 | 3.2 + 3.2 | 0.91 | 10.3 | 3.3 + 2.4 | 0.55 |

The stage (11.5 and 7.4 s) is from [`rebuild_equations_card.md`](rebuild_equations_card.md); that of slabs is taken to be the same. The shortest stage of another formulation (6.5 s, NVIDIA) gives 1.06; matter has longer ones, whose ratios are nearer to 1. Several cards: their programs never held these kernels.

**On the RX 9070 XT's own computer** (hipRTC, its store switched off, three times the same) the program that every run needs took 0.81 s before and takes 0.42 s now; the Weyl program takes 1.34 s more once waves are asked for. O6 asks about the whole start, that is with the stage of the step, which is the same
before and after: with S seconds for it the ratio is (0.42 + S + 1.34)/(0.81 + S), at most 1.25 if S is 3.0 or more. S = 10.8 s there, so the ratio is 1.08 and O6 is **met**. S is the time of `z4c_rk4_interior_vacuum` in the output of
`AMD_COMGR_CACHE=0 NR_REQUIRE_HIPRTC=1 cargo test --release -p roemer-gpu --features hip --lib kernel_programs_compile_for_amd -- --nocapture`.

**On the RTX 4090's own computer** (processor busy, three times) the program that every run needs took 4.82, 4.54 and 3.20 s before and takes 1.25, 0.94 and 0.97 s now; with the Weyl program 4.75, 3.99 and 3.61 s. With S seconds for the stage, the smallest times make the ratio of the whole start
(3.61 + S)/(3.20 + S), below 1.13 for any S: O6 is **met**.

O5 is measured by `cargo test --release -p roemer-gpu --lib --features internals weyl_speed -- --ignored --nocapture` (`--features hip,internals` on an AMD card), with nothing else on the card and the compilers' stores on disk switched off (`CUDA_CACHE_DISABLE=1`, `AMD_COMGR_CACHE=0`). By S2 the commit for the card is
merged after that, on both cards. The kernels by hand stand in the test until then and go in a commit of their own.

## 6. Part 2: what matter is given, and five field models

Branch `rebuild/equations-matter-0.17`, begun on 27 December 2026 from part 1.

**What is built.** `solver/src/spacetime/matter_rates.rs` and its folder hold, over the number type, what matter sees of the spacetime (γ_ij, α, β^i, K and their first derivatives), and Maxwell with and without cleaning, the scalar, the complex scalar and the Proca field. They are
functions of a point, in the layer `point`; `fields` and `spacetime::matter` keep every public name. The two scalar fields share the rates of a real wave, which stood there twice, and three of the models the derivatives of γ^ij and √γ, which stood there three times.

**A model says itself that it is written down** (`Matter::written`, hidden from the documentation, by default "no"). Then its equations are recorded in the list of the spacetime, with its parameters as constants. A model that does not say so is asked at each point as before. A user's type that calls
a built-in model and changes something does not say so, and so is asked. A stress-energy from outside (a fluid's) can stand beside a written model.

**On a card** the first line of the kernels' source names the model and its parameters as bit patterns; the program of a stage reads it and prints the model with the spacetime. So the name goes where the text goes: to every card and to the other computer. The functions by hand still stand in the source,
for the test field round a Kerr hole and for the models that `Written::printed_on_cards` leaves out.

**Results.**

| | | Result | |
|---|---|---|---|
| O1 | Same results on the processor | 0 of 7,959,380 values differ from the functions before (nine sets of a model and its parameters, five of the spacetime's options), 7,594,592 of them finite and not zero | **met** |
| O2 | Same results on the card | emulated card against the processor, with both texts: 0 of 538,000 differ; vacuum and Maxwell with four sets of options: 0 of 1,137,024 | **met** |
| O3 | The recorded results | `golden_runs` 18, `golden_gpu` 23, `golden_cards` 30 and `run_files_on_both_devices` 6 tests pass; nothing recorded anew | **met** |
| O4 | Processor: Z4c with Maxwell at least 1.25 times faster | two measurements beside other work: 1.49 and 1.29. With cleaning 1.2 to 1.7, scalar 1.9 to 2.4, complex scalar 1.8 to 2.6, Proca 1.9 to 2.2 | **met** |
| O5 | Real cards: at least 1.00 | RX 9070 XT below: 1.10 to 1.15; Proca's second text 0.88 and 0.85. RTX 4090 below: Maxwell 1.08 and 1.17, with cleaning 1.03 and **0.98**, complex scalar 1.05 and **0.94**, Proca's second text **0.92** and **0.88**. The scalar was not run | **met** by Maxwell; **missed** on the RTX 4090 by Maxwell with cleaning and the complex scalar, on both by Proca |
| O6 | Compilation, at most 1.25 times | RX 9070 XT below: Maxwell 1.08, with cleaning 1.20, complex scalar 1.25, **Proca 2.09** with its first text, 1.17 with its second. RTX 4090 below: at most 1.24. The scalar was not run | **met**, but for Proca's first text |
| O7 | The build of the solver, at most 10 % longer | compiler's processor seconds for `roemer-core`, in turns: 179.4, 185.7, 196.5 before and 187.8, 190.4, 192.3 after; the medians differ by 2.5 % | **met** |
| O8 | A model of the user's own | its tests pass unchanged on the processor and on the emulated card | **met** |

**RX 9070 XT** (28 December, commit 6ae07139, compiler's store off, `matter_speed`), ns a point and step, and the first step in seconds, which is nearly all compilation; 0 values differ in every row:

| Model | Points | Asked at each point | Printed | Ratio | First step: asked | printed | ratio |
|---|---|---|---|---|---|---|---|
| Maxwell | 65³ | 83.96 | 76.44 | 1.098 | 13.36 | 14.40 | 1.08 |
| | 129³ | 76.80 | 68.11 | 1.128 | 13.64 | 14.58 | 1.07 |
| Maxwell with cleaning | 65³ | 88.80 | 79.44 | 1.118 | 14.08 | 16.84 | 1.20 |
| | 129³ | 81.51 | 71.18 | 1.145 | 14.35 | 16.81 | 1.17 |
| Complex scalar | 65³ | 90.16 | 81.76 | 1.103 | 13.86 | 17.31 | 1.249 |
| | 129³ | 82.60 | 73.17 | 1.129 | 14.13 | 17.54 | 1.241 |
| Proca, first text | 65³ | 116.97 | 103.03 | 1.135 | 14.40 | 30.16 | 2.09 |
| | 129³ | 108.60 | 94.93 | 1.144 | 14.55 | 29.20 | 2.01 |

The complex scalar meets O6 barely.

**Rule for a second measurement of Proca** (written on 28 December at 00:50, after the first on the RX 9070 XT, where its first step took 30.2 s instead of 14.4, and before any other text was tried on a card). Only the printed text may change, not the equations; at most two hours of work. The new text counts if O1 and O2 still
give 0, and if on the RX 9070 XT, measured once, O6 (the whole start of a run against the start of this branch) is at most 1.25 and O5 at least 1.00 at 65³ and 129³, for every model whose text changed. Otherwise Proca keeps its functions by hand on both kinds of card. The NVIDIA card is then judged by the same O5 and O6.

**The cause and the second text.** AMD's compiler spends the time on the machine code: Proca's 22 fields beside the spacetime's 22 in one run of statements keep up to 279 numbers at a time, and most of the time went to the usual path, not to the second copy. Proca's stress-energy and rates then
stood in a text of their own before the spacetime's (commit 36742c5d), with every division one, so without a second copy; the spacetime's text took them as it takes a user's model. The operations and their order were the same. On the laptop, with the version of hipRTC that the card's computer has (7.1.52801), a stage of Proca takes, in processor seconds of two rounds beside other work:

| Compiler | Asked at each point | First text | Second text |
|---|---|---|---|
| hipRTC 7.1.52801 | 57.9, 71.2 | 113.1, 100.0 | 66.8, 80.6 |

So the second text takes 1.13 to 1.15 times as long as the functions by hand.

**The second reading on the RX 9070 XT** (28 December, commit 36742c5d, as before), ns a point and step and the first step in seconds; 0 values differ in every row:

| Model | Points | Asked at each point | Printed | Ratio | First step: asked | printed | ratio |
|---|---|---|---|---|---|---|---|
| Maxwell | 65³ | 84.15 | 76.33 | 1.102 | 13.35 | 14.25 | 1.07 |
| | 129³ | 76.84 | 68.11 | 1.128 | 13.58 | 14.52 | 1.07 |
| Maxwell with cleaning | 65³ | 89.00 | 79.75 | 1.116 | 14.20 | 16.54 | 1.16 |
| | 129³ | 81.49 | 71.10 | 1.146 | 14.23 | 16.99 | 1.19 |
| Complex scalar | 65³ | 90.24 | 81.97 | 1.101 | 13.80 | 17.01 | 1.23 |
| | 129³ | 82.44 | 73.10 | 1.128 | 14.04 | 17.33 | 1.23 |
| Proca, second text | 65³ | 116.81 | 132.31 | **0.883** | 14.36 | 16.85 | 1.17 |
| | 129³ | 108.77 | 128.70 | **0.845** | 14.53 | 17.10 | 1.18 |

**So Proca keeps its functions by hand on both kinds of card,** by the rule above: the first text meets O5 and misses O6, the second meets O6 and misses O5. No third text is tried. On the processor it is in the list with the others, where O1 and O4 are met.

**NVIDIA's compiler** (NVRTC for the RTX 4090, on the laptop beside other work, the text and the driver's machine code together, processor seconds, one round, Proca two): Maxwell 48.6 asked and 32.9 printed, with cleaning 62.4 and 43.3, scalar 40.4 and 32.7, complex scalar 49.3 and 53.1,
Proca's second text 91.4 and 64.3, then 57.7 and 47.8. So at most 1.08 times, as far as such timings go.

**RTX 4090** (28 December, commit e7c941f2, driver's store off, nothing else on the card, processor busy, `matter_speed`), ns a point and step and the first step in seconds; 0 values differ in every row. The first steps scatter by a factor of two, so their ratios say little:

| Model | Points | Asked at each point | Printed | Ratio | First step: asked | printed | ratio |
|---|---|---|---|---|---|---|---|
| Maxwell | 65³ | 55.31 | 51.10 | 1.082 | 56.41 | 53.48 | 0.95 |
| | 129³ | 56.58 | 48.41 | 1.169 | 55.20 | 50.24 | 0.91 |
| Maxwell with cleaning | 65³ | 56.52 | 55.13 | 1.025 | 52.94 | 53.05 | 1.00 |
| | 129³ | 55.06 | 56.13 | **0.981** | 49.36 | 32.69 | 0.66 |
| Complex scalar | 65³ | 57.68 | 55.21 | 1.045 | 35.95 | 30.17 | 0.84 |
| | 129³ | 56.82 | 60.24 | **0.943** | 26.71 | 33.24 | 1.24 |
| Proca, second text | 65³ | 75.18 | 81.51 | **0.922** | 49.84 | 50.37 | 1.01 |
| | 129³ | 78.61 | 89.49 | **0.878** | 58.77 | 38.90 | 0.66 |

**What follows by rule S2** ("A part that misses O5 or O6 on either kind of card keeps its kernel by hand on both, and the document says so"). Maxwell with cleaning and the complex scalar miss O5 on the RTX 4090, so they keep their functions by hand on both kinds of card. On the RX 9070 XT the printed kernels of these two
were faster, by 10 to 15 % (ratios 1.10 to 1.15): the rule gives that up. The rule speaks of a part, and part 2 is all the models together; it is applied here to each model by itself, as it was to Proca before the RTX 4090 was measured. The scalar was not timed on a card, so O5 is not shown for it and it stays by hand as
well. **On cards only Maxwell's field without cleaning is printed with the spacetime.** On the processor all models are. There is no second reading: the two ran in turns, no value differs, and nothing in the step times points to a disturbance.

## 7. Part 3: the generalized harmonic system

Branch `rebuild/equations-harmonic-0.17`, begun on 28 December 2026 from 8cb92dd4. The processor's half is a commit of its own (rule S2). Until O5 and O6 are measured on both real cards, a card keeps its kernel by hand.

**What is built.** `solver/src/spacetime/gh/equations.rs` holds the split of the metric, the Christoffel symbols, the gauge source and the rates over the number type. The list reads 156 numbers at a point: the 24 fields and their 132 derivatives. There are three lists: without the damped-wave gauge, with its shift part, with its logarithm. The logarithm is an operation of the list that calls
the function used until now. That function moved from `hydro::eos` to `spacetime::real`, because the list lies in the lowest layer; its old name stays.

**The differences took longer than the equations**, which section 2 did not foresee: about 9.5 of 13 to 15 µs a point. They stay by hand and outside the list. Where all stencils of a point are centred ones, the processor now takes the 24 fields together. Elsewhere, at an excised surface, it does as before. The dissipation and the shift term take all fields together too. Another system on these grids
(scalar Gauss–Bonnet, the Proca field round a hole) keeps its differences point by point and gains only that dissipation.

| | | Result of the processor's half | |
|---|---|---|---|
| O1 | Same results | against the functions and the sweep as they were (kept in `gh/rates_tests.rs`): whole grids 0 of 28,267,680 values differ, 10,448,033 of them finite and not zero; single points 0 of 473,480. Periodic, fixed and radiative grids; excision copied, one-sided and with the shift term; five sets of options; numbers of 10^−310 to 10^290, a lapse² below zero, no shift | **met** |
| O3 | The recorded results | `golden_runs` 18 of 18, nothing recorded anew. No recorded run is a harmonic one, so the list is also compared with the kernel by hand on the emulated card: `gh1` to `gh4` (grids and trees with steps, moved boxes, excision, all gauges at once) give the same bits, and one thread gives those of seven | **met** |
| O4 | At least 1.5 times faster (one core, 65³, in turns, medians of 7, load of the laptop 10 to 12) | 12,663 → 4,830 ns a point without the damped-wave gauge, **2.62**; 13,491 → 5,027 ns with it, **2.68**. "Before" has the new dissipation already and is a little too fast: the code as it was took 15,407 and 15,072 ns, in an earlier run | **met** |
| O7 | The build of the solver, at most 10 % longer | compiler's processor seconds for `roemer-core`, in turns: 231.6, 246.5, 229.7, 225.6 before and 236.9, 242.1, 230.1, 244.1 after; the medians differ by 3.8 % | **met** |
| O2, O5, O6 | The card | below | |

The run files of the harmonic system (excision from the horizon, and following boxes with one-sided differences) and of scalar Gauss–Bonnet give the same results on the processor and on the emulated card with its kernels by hand.

**The card's text.** `spacetime::card::harmonic_function` prints `gh_rhs_point` for the gauge of a run, from the same list. The stencils, the shift term and the dissipation stay by hand in `gh.cu`, so the text begins with all 156 numbers at hand; it has 5,088 to 5,597 operations in double precision at a point (a logarithm counted as 60), and keeps at most 381 to 401 numbers at a time.
There are two texts, as for the Z4 family:

- *NVIDIA:* repeated divisions by one number as multiplications, with a second copy for far numbers. Without the damped-wave gauge no number divides twice, and there is no second copy.
- *AMD:* every division one, in pieces of 200 lines. The first attempt gave AMD the text for NVIDIA as well. It took its compiler 6.1 to 7.7 s without the damped-wave gauge and 19.8 to 23.5 s with it, where the text by hand takes 4.1 to 4.5 s when little else runs. That was measured on the laptop, before any measurement on a card.

**No run takes the printed text yet.** Only tests do (`gh::printed_source`).

| | | Result of the card's half | |
|---|---|---|---|
| O2 | Same results on the card | emulated card against the processor, both texts, four sets of options, with and without excision and the shift term, numbers of 10^−310 to 10^290: 0 of 7,886,592 values differ, 7,663,540 of them finite and not zero | **met** |
| O5 | Real cards: at least 1.00 | not measured | open |
| O6 | Compilation, at most 1.25 times | on real cards not measured; the laptop's numbers are below | open |

Processor seconds of the compilers for the whole harmonic program, on the laptop beside other work (load 14 to 16), the smallest of three (NVIDIA: of two). They scatter by up to a factor of two:

| Compiler | By hand | Without the damped-wave gauge | Its shift part | With the logarithm |
|---|---|---|---|---|
| AMD, hipRTC of ROCm 10.2 | 4.5 | 4.6 (1.02) | 4.4 (0.98) | 4.9 (1.09) |
| AMD, hipRTC 7.1.52801, the version of the RX 9070 XT's computer | 6.0 | 6.7 (1.12) | 6.5 (1.08) | 6.8 (1.13) |
| NVIDIA, text and machine code | 14.9 | 8.9 (0.60) | not measured | 12.9 (0.87) |

O5 and O6 on a real card, with nothing else on it and the compilers' stores off (`CUDA_CACHE_DISABLE=1`, `AMD_COMGR_CACHE=0`): `cargo test --release -p roemer-gpu --lib --features internals harmonic_speed -- --ignored --nocapture` (`--features hip,internals` on an AMD card). It prints both gauges at 65³ and 129³.

**Two logarithms in the list.** The list has e^x and ln x for the models of extensions; its ln x is −∞ at 0 and not a number below 0. The harmonic system has its own operation beside it, `ln_of_positive`: the same function without that check, for a number that the caller guarantees to be positive and normal. For such numbers the two agree in every bit.
The texts for cards that were measured before both stood in the list are the same afterwards, character for character: vacuum and the other formulations, Maxwell, every built-in matter model and five models of extensions, 54 programs. Only the three that hold `gh.cu` differ, by the seven lines around the kernel by hand that leave room for the printed one.
One in place of the other would have changed the results of a system in this step, which rule S5 forbids. `ln_of_positive` is not offered to extensions: it is not in the documentation, and a model that takes it stops with a message when its operations are written down.

**A finding for 0.18.** In the damped-wave gauge with the logarithm, a determinant of the spatial metric that is not positive gives a plausible finite logarithm instead of not-a-number, on the processor and on cards: the function does not read the sign, so for a negative number it is ln |x|. What notices such a run today, read from the code and not tried:

- *A lapse² that is not positive:* the check for numbers that are not finite. The lapse is a square root, so it is not a number, or 1/lapse² is infinite; both reach the rates whatever the logarithm gives. The run then stops the next time the state is checked.
- *A determinant of 0:* the same check, through 1/det.
- *A negative determinant with a positive lapse²:* nothing for certain. All numbers stay finite. The constraint takes the same logarithm, and the derivatives used with it are those of ln |x|, so this term does not show there. On the way to a negative determinant the inverse metric grows without bound, which can end the run before, but need not.

Proposal: `gh_ln` and the list take the logarithm with the check, measured on both cards first, as it changes the kernel by hand. It covers this gauge only; in the others a negative determinant would still need a check of its own.
