# The step's list carried out on one card (RW-6b)

Second half of step 3 of [`plan_rebuild_0.17.md`](plan_rebuild_0.17.md), the plan's deciding point, branch `rebuild/step-list-card-0.17`, begun on 27 December 2026.
Sections 1 to 4 were written before any program and any measurement. Section 5 holds what came out. The list itself is described in [`rebuild_step_list.md`](rebuild_step_list.md).

## 1. What is built

1. **The same list.** The plan and its checker in `solver/src/mesh/step.rs` stay as they are; they only become readable for the card's crate.
2. **One executor for a card.** It goes through the list and starts today's kernels. The rates and the next stage's values are one kernel on the card, so the executor joins these two operations: the first is noted, the second starts the kernel.
   It refuses a list in which they do not follow each other.
3. **Used by** `GpuRefinedTree` and `GpuRefined` (Z4c, CCZ4, BSSN, also with matter that lives in the same grid), `GpuGhTree` and `GpuGhGrid` (generalized harmonic, scalar Gauss-Bonnet, the vector field of the superradiance runs),
   `GpuZ4c::step_rk4` (one grid) and `GpuPeriodic` (one periodic grid; its step also serves a universe with radiation). The step whose parts are timed (`one_card_step`) goes through the same list.

**One saving that comes with it.** The first stage already keeps the values before the step, by exchanging two buffers. Today's code copies them a second time for the children's bands. The executor uses the kept ones: one copy of the state less in memory and in time.
The values after the step are kept only for boxes with children.

## 2. What goes, and when

The four recursions and Runge–Kutta sequences written by hand for one card. They first stay beside the list, reachable only for the measurement. When both cards have met criterion C3 they are removed, in a commit of its own that is prepared with this piece.

## 3. Not part of this step

- **Several cards** (`multi/`): RW-6c. **Fluids** (`fluid_tree.rs`, `fluid.rs`): RW-6d.
- **The paths for little memory:** the low-storage scheme (`step_lsrk`) and RAM expansion (`RamExpansionZ4c`, `RamExpansionLinear`) are for one grid only and use another scheme with five stages. They keep their own loops until a later piece. Refined boxes in vacuum have no RAM expansion today.
- **The kernels:** not touched; their text and their arguments stay, so that the printed equations (RW-5b) join later without conflict.

## 4. Criteria, fixed on 27 December before any program ran

| | Question | Criterion |
|---|---|---|
| C1 | Same results? | 0 values differ in any bit between the order written by hand and the list, on the same card, for a tree with two chains of boxes that move, nested boxes, one grid, one periodic grid, a generalized harmonic tree and one generalized harmonic grid; also the parents' earlier values. The same between the card and the processor in the tests there are today |
| C2 | The recorded results | golden runs on the emulated card and the card's library tests pass, nothing recorded anew |
| C3 | Speed | on an RTX 4090 and on an RX 9070 XT, whole steps, both orders in turns: the median of the ratios list/by hand is at most 1.02 for each of the cases: Z4c tree, one Z4c grid, one periodic grid, generalized harmonic tree. A case whose 95 % interval contains 1.02 is measured longer once; then the median decides |
| C4 | Memory on the card | the bytes held after a step are not more than today, in every case |
| C5 | A wrong list is refused | the executor stops with an error, not with wrong numbers, when rates and next stage do not follow each other |
| C6 | Size | lines before and after are told as they are, tests and the measuring program apart |

If C1, C2 or C4 fails, the step is not merged. If C3 fails on either card, today's order stays there and the Author decides.

**How it is measured.** One program, `gpu/examples/step_list_speed.rs`, one to two minutes on a card. Both orders step the same boxes in the same memory in turns, so that the place of the buffers cannot decide. Before that it takes both from the same start in two sets of boxes and compares every value.
