# The equations written once: Z4c, CCZ4, BSSN on the processor (RW-5a)

First half of step 2 of [`plan_rebuild_0.17.md`](plan_rebuild_0.17.md), branch `rebuild/equations-once-0.17`, begun on 26 December 2026 at 18:20.
Sections 1 to 3 were written before any program and any measurement. Section 4 holds what came out.

## 1. What is built

1. **One text.** The right-hand sides of `solver/src/spacetime/z4c.rs`, the difference formulas and the dissipation are written over a number type `Real`. Nothing in them is an `f64` but by `Real::c`, and
   nothing is an `if` on a field's value, only `Real::choose`. Options that are the same for the whole run (formulation, lapse, shift) stay ordinary `if`.
2. **Two number types.** `f64` is the reference at one point: tests, examples and the background of a cosmological run use it. `Rec` writes the operations down. It does an equal operation on equal
   operands once, and computes what is constant at once, with the same rounding.
3. **One list, carried out for many points.** The list of a run's options is recorded once, when the right-hand side is first asked for (about a millisecond), and kept. It is then carried out operation by operation for a
   group of neighbouring points along z. Each operation is a short loop over the group, which the compiler turns into the processor's vector instructions.

**What differs from the review's proposal, and why.** The review printed the list as Rust or C text with vector instructions and compiled it. That needs one text of some 7,000 statements for every set of options, or a
compiler at run time, and long builds. A list that is carried out needs neither, serves every set of options, and is the same list from which the card's text will be printed (RW-5b). What it may
cost is speed: every intermediate number goes through memory. The measurement decides.

**The same bits on every processor.** The operations are +, −, ×, ÷, √, absolute value, maximum, comparison and choice, in the order of the present text. IEEE 754 fixes the result of each to the last bit, however many are done at once. The compiler
may not join a product and a sum into one rounding unless told to, and it is not told. At run time the program asks for AVX2 and takes the loops compiled for it; otherwise it takes the loops of the build's own target
(SSE2 on x86-64, NEON on ARM). Only the number of values per instruction differs. A test runs both ways and compares.

**Not touched:** the outer edge, the matter models (they are called at each point as today, and their eleven numbers go into the list), the constraints and measurements, the recursion over the levels, the kernels.

## 2. What goes

The hand-written loop at a point in `Z4cGrid::rhs_with_floor` and the `f64` text of the equations. No second version stays on the processor.

## 3. Criteria, fixed on 26 December before any program ran

| | Question | Criterion |
|---|---|---|
| E1 | Same results? | 0 values differ in any bit between the right-hand side before (commit e70aa632) and after, on random fields, for every combination of formulation, lapse, shift, damping, Ricci term, dissipation and its weights, open and periodic box, without matter, with Maxwell's field and with a source from outside; among the points some with χ ≤ 0 and some with no shift |
| E2 | The recorded results | golden runs, identities, reference points, vacuum trees and the emulated card pass, nothing recorded anew |
| E3 | Faster on one core? | Z4c, 1+log, Gamma driver, dissipation, box of 65³, processor time per point: at least 2.5 times faster. Between 1 and 2.5: reported as missed, the Author decides. Slower: not merged |
| E4 | With all threads? | time on the clock, box of 129³: at least 2 times faster; a box of 33³ not slower |
| E5 | The build | the solver's release build at most 20 % longer than before |
| E6 | Memory | what is added is bounded per thread and does not grow with the number of points along x |

Speeds are measured with both programs in one process, in turns, about a minute each, and given as medians with the smallest and the largest. The load of the laptop is written beside them.

## 4. What came out (26 December, evening)

**What was built.** `real.rs` (the number type), `z4c_rates.rs` (the equations, the differences and the dissipation as one text), `oplist.rs` (the list: written down by `Rec`, carried out by `Placed::run`) and the loop over tiles of columns in `z4c_grid.rs`.
Three things were not in the plan; the first version, one step per operation, was only 1.8 times faster:
- **A whole sum is one step** (c + a₁b₁ + a₂b₂ + … from the left, every product and every sum rounded). Some 6,000 operations per point become 1,745 steps, and the numbers in between stay in the registers.
- **Steps of one kind follow each other,** and a group has up to 64 points: finding out what a step does then costs little beside doing it.
- **The places a list reads and writes are checked once per group,** not at each of its some 9,000 places. This is the only `unsafe` code of the solver, in `oplist.rs`, behind an assertion on the whole reach of the list.

| | Criterion | Result | |
|---|---|---|---|
| E1 | 0 values differ | 34,560 combinations, 1,986,791,040 values: 0 differ. Six boxes that are not cubes, 1,175,680 values: 0 differ | **passed**, see below |
| E2 | recorded results | processor: 106 tests in 18 test programs (regression runs 22, identities, old checkpoints, options, stable interface) and 83 of the library, among them the reference points; emulated card: regression runs 23, options 32, 126 of the library with the vacuum trees and the reference points. 0 failed, nothing recorded anew. **The two whole suites have not run** on this commit | **passed**, as far as run |
| E3 | one core, 65³: 2.5 times | processor time per point 9,059 → 2,577 ns: **3.5 times** (3.6 in a first measurement) | **passed** |
| E4 | all threads, 129³: 2 times; 33³ not slower | on the clock 3,999 → 1,376 ns: **2.9 times**; 33³: 1.8 times | **passed** |
| E5 | build at most 20 % longer | processor time of the solver's release build, three each in turns: 258 (242 to 281) → 286 s (276 to 293): 11 % longer. The library is 5 % larger | **passed** |
| E6 | bounded per thread | (points along z + 22) × 22 × (planes + 6) rows of each field, planes = 2 to 8: 8 MB at 129³ with 22 fields, and 0.4 MB of working numbers | **passed** |

**E1, not a number on both sides.** At 2,448,288 of the values both versions give "not a number" (matter without a floor where χ < 0), and its sign bit differs. Neither IEEE 754 nor Rust fixes that sign, so it can change with any compiler. It is no
value of a run, and it is not counted above.

**Speeds.** Laptop i7-1185G7 (4 cores, 8 threads, AVX2), **not quiet**: load 13 to 38 from other work, clock held at about 1.3 GHz. Both versions in one process, in turns, 60 to 90 s each. Nanoseconds per interior point, median (smallest to largest):

| Right-hand side | Time | Before | After | Ratio |
|---|---|---|---|---|
| Z4c, 65³, one thread, 6 pairs | processor | 9,059 (8,805–17,954) | 2,577 (2,430–4,542) | 3.5 |
| Z4c, 129³, 8 threads, 6 pairs | clock | 3,999 (3,619–4,673) | 1,376 (1,339–1,703) | 2.9 |
| the same | processor | 8,748 (8,560–9,860) | 2,486 (2,443–2,626) | 3.5 |
| Z4c, 33³, 8 threads, 183 pairs | clock | 9,387 (5,455–26,818) | 5,149 (2,549–17,409) | 1.8 |
| the same | processor | 9,534 (8,677–20,757) | 4,010 (3,485–8,849) | 2.4 |
| CCZ4, 65³, one thread, 6 pairs | processor | 9,061 (8,518–16,793) | 2,830 (2,473–5,124) | 3.2 |
| Z4c with Maxwell, 65³, one thread, 5 pairs | processor | 9,977 (9,105–10,129) | 3,876 (3,472–3,956) | 2.6 |

**Against the review's promise (4.5 to 6.8 times): less.** The list alone takes about 1,750 ns, which is 5 times faster; copying the fields to rows and the rates back takes the rest. Matter is still called point by point.
Without AVX2 the list alone takes 1.8 times longer, so that a right-hand side should still be about twice as fast as before (estimated from the list, not measured as a whole). Not measured: a quiet computer, a processor with ARM instructions, a whole run.

**Size.** The solver has 1,240 lines more, 164 of them tests: `z4c.rs` −450, `z4c_grid.rs` −14, `damping.rs` and `dissipation_weight.rs` −11, `z4c_rates.rs` +781, `oplist.rs` +878, `real.rs` +69.

**Open.**
1. **The card's text** (RW-5b): `OpList::c_text` prints a record as C with exact constants. It is tested on the advection of one field and exists only in the tests.
2. **AVX-512** needs Rust 1.89 for its switch at run time; the project promises 1.88. In a trial of an early version, built for the laptop's own processor, the gain was about 5 %.
3. **CCZ4 and Z4cc are still a text of their own** beside Z4c. As Z4c with five terms more their last digits would change.
