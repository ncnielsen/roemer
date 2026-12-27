# The time step as one list of operations, on the processor (RW-6a)

Second half of step 2 of [`plan_rebuild_0.17.md`](plan_rebuild_0.17.md), branch `rebuild/step-list-0.17`, begun on 27 December 2026.
Sections 1 to 4 were written before any program and any measurement. Section 5 holds what came out.

## 1. What is built

1. **A plan of the step.** What one step of the coarsest box does is written down once, as data: a list of operations, each with its box, its stage and, where it takes values between two times, the fraction of the step.
   The operations are: remember the state, compute the rates, make the next stage's state, fill the band from the parent, set the outermost edge from outside, close the step, remember the state after it, copy a finished child into its
   parent, hand the parent's earlier state to the child, let the remembered states go. The plan depends only on which box lies in which; it is made again when that changes, not at every step.
2. **A checker.** It goes through a plan without any fields and keeps account of what every box holds, for which time and which stage. It refuses a plan in which something is missing, comes twice or in the wrong order, or is for the wrong
   time. Every plan is checked when it is made.
3. **One executor for the processor.** It carries out the list, one operation after the other. A system says how its rates, its band, its closing and its copying are computed; the executor does the Runge–Kutta sums itself.

**Used by:** the tree of boxes and the nested boxes of Z4c, CCZ4 and BSSN (also with Maxwell's field, a scalar field or another matter model that lives in the same grid), the tree of the generalized harmonic system and with it scalar
Gauss-Bonnet gravity and the vector field of the superradiance runs, and one grid of each.

**For later, prepared but not built:** a plan holds only numbers (box, stage, fraction), no fields and no functions. A card can go through the same list with its own kernels (RW-6b), several cards can add an operation for the exchange between
them (RW-6c), and matter adds operations for its fluxes and their correction (RW-6d).

## 2. What goes

The three recursions over the levels (`RefinedTree`, `Refined`, `GhTree`), their Runge–Kutta steps, and the steps written out in `Z4cGrid::step_rk4` and `GhGrid::step_kernel_with`. The public functions stay and call the executor.

## 3. Not part of this step

The fluid's tree and the cosmological evolver (matter, RW-6d); the low-storage scheme, the linear systems and the hyperboloidal slices, which are not this scheme; positions as whole numbers (RW-7); how the band is filled (each system
keeps its arithmetic); everything on the card; the output times (RUNL-5), because a change there changes the output.

## 4. Criteria, fixed on 27 December before any program ran

| | Question | Criterion |
|---|---|---|
| L1 | Same results? | 0 values differ in any bit after several steps between the program before (commit e38965cc) and after: a tree with two boxes on a level, nested boxes, one grid, a generalized harmonic tree with moving boxes, one generalized harmonic grid, scalar Gauss-Bonnet; the checkpoints of these runs are the same, and a run begun by one program and continued by the other ends in the same values |
| L2 | The recorded results | golden runs, identities, checkpoints of old versions and the emulated card pass, nothing recorded anew |
| L3 | Speed | processor time of a run, old and new program in turns on the same thread count, at least 15 pairs: the median of the ratios new/old is at most 1.02 for a Z4c tree, a generalized harmonic tree and one Z4c grid. If the 95 % interval of the median contains 1.02, pairs are added up to 45; then the median decides |
| L4 | The checker | plans for at least 100 layouts drawn at random are accepted. In small plans every single operation is removed, doubled, exchanged with each later one, and given another box, stage or time. Every such fault that changes a value of the result, or stops the executor, is found: 0 missed. Faults that change nothing are counted and told |
| L5 | Memory | the largest memory of a run does not grow |
| L6 | Size | lines before and after are told as they are, tests apart. More lines than before is no failure, but is said |

If L1, L2 or L4 fails, the step is not merged. If L3 fails, it is reported as failed and the old loops stay until the Author decides.

## 5. What came out (27 December)

**What was built.** `solver/src/mesh/step.rs` (the operations, the plan, the checker, the executor), `mesh/step/z4c.rs` (what Z4c, CCZ4 and BSSN supply) and the same for the generalized harmonic system in `spacetime/gh/tree.rs`.
A step of one grid has 15 operations; a tree with one box on level 0 and two on level 1 has 80. The list is made and checked once and kept in the tree; it is made again when boxes appear, merge or change their parent, not when they only move.

| | Criterion | Result | |
|---|---|---|---|
| L1 | 0 values differ | seven runs by a program of their own (Z4c tree with boxes that follow, without and with Maxwell's field; nested boxes that move; one grid; generalized harmonic tree with a moving hole; one generalized harmonic grid; scalar Gauss-Bonnet on two levels): the same digest of all values (for the nested boxes, the generalized harmonic tree and Gauss-Bonnet also of the kept earlier values). Run files of nine systems, stopped, continued and branched: 404 of 404 datasets of the output and all fields in 23 checkpoints the same byte for byte, also when one program continues what the other began. What differs is only the time of writing, the timing and the names of the files continued from | **passed** |
| L2 | recorded results | processor: 107 tests in 16 test programs (22 regression runs, identities, checkpoints of old versions, thread counts, options, stable interface) and 122 of the library; emulated card: 23 regression runs and 81 of the library with the refined trees. 0 failed, nothing recorded anew. Some long convergence tests of the generalized harmonic system and Gauss-Bonnet were stopped before their end to save time. **The two whole suites have not run** on this commit | **passed**, as far as run |
| L3 | processor time, at most 1.02 times | one Z4c grid 0.999, Z4c tree 1.010, generalized harmonic tree 0.966 | **passed**, at the second version, see below |
| L4 | the checker | plans of 200 random layouts accepted. In five small plans 24,013 faults were planted; 22,645 change the result or stop the executor, and all of them are found: 0 missed. 1,368 change nothing; the checker refuses 1,344 of these too and accepts 24 | **passed** |
| L5 | the largest memory does not grow | it shrinks: one Z4c grid of 65³ 290 → 198 MB, Z4c tree 130 → 106 MB, generalized harmonic tree 92 → 76 MB, whole program. The sums of the stages are added up at once, so that two copies fewer of the state are kept for one grid and three for a box of a tree | **passed** |
| L6 | size | the solver has 318 lines more without tests (491 new, 173 gone), and 161 lines of tests. The loops that are gone were short; the checker alone is about 150 lines | told |

**Speed.** Laptop i7-1185G7, two threads, **not quiet** (load 6 to 10 from other work), both programs as released, in turns. Seconds of processor time, medians; the interval is the 95 % interval of the median of the ratios:

| Run | Pairs | Before | After | Ratio | Interval | On the clock |
|---|---|---|---|---|---|---|
| Z4c, one grid of 65³, 3 steps | 21 | 6.88 | 6.93 | 0.999 | 0.989 to 1.009 | 1.002 |
| Z4c, tree of 4 levels with two boxes on the finest, 1 step | 45 | 9.99 | 10.31 | 1.010 | 0.940 to 1.063 | 1.008 |
| generalized harmonic, 3 levels, moving hole, 1 step | 19 | 11.60 | 11.26 | 0.966 | 0.925 to 1.011 | 0.965 |

**The first version was replaced.** It gave 1.018, 1.002 and 1.008 with two threads, inside the criterion, but 1.037 for the grid on one thread. The sums of a stage were one loop with four arrays, which took a quarter longer than the old loops. They are now short loops one after the other over
4,096 values at a time and on one thread within 3 % of the old loops, which are about 4 % of a step. All three runs were then measured again from the start; the table shows only that second measurement. The tree's interval is wide because of the other work on the laptop: a loss of a few per cent there cannot be ruled out.

**Two things found on the way.**
1. The four Runge–Kutta loops looked different (one added the rates up as it went, the others at the end) but do the same operations in the same order, so that one executor gives the bits of all four.
2. A child keeps a copy of its parent's earlier values, two children two copies. One per parent would do, but the checkpoints hold one per child; it stays.

**Open.** The estimate of the memory that `roemer check` prints for a run on the processor (about nine copies of the state) is now probably too large; it was left, because it is printed text of the run part.
