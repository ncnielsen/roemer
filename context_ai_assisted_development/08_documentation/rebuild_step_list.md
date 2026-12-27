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
