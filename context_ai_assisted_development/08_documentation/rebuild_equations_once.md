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
