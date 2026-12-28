# Stars through the same list: fluids, magnetic fields and neutrinos (RW-6d)

Part of step 5 of [`plan_rebuild_0.17.md`](plan_rebuild_0.17.md), branch `rebuild/step-list-matter-0.17`, begun on 27 December 2026. Written before any program of this step.
It builds on [`rebuild_step_list.md`](rebuild_step_list.md) (processor), [`rebuild_step_list_card.md`](rebuild_step_list_card.md) (one card) and [`rebuild_step_list_cards.md`](rebuild_step_list_cards.md) (several cards).
The equations of matter written once (RW-5c) and less memory on the card (RW-14) are other steps.

## 1. How it is today

The order of a star's step is written by hand in these places:

| Where | What |
|---|---|
| `hydro/fluid_tree.rs` (`advance`, `rk3_box`) | a star on a tree, processor |
| `hydro/fluid3d.rs` (`Fluid3d::step`, `FluidZ4c::step`) | a star on one grid, on a fixed or an evolving spacetime, processor |
| `spacetime/cosmology.rs` (`CosmoEvolver::step`) | a universe with radiation, processor (its card already uses the list) |
| `gpu/src/fluid_tree.rs` (`advance`, `rk3_box`) | a star on a tree, one card, with and without RAM expansion |
| `gpu/src/fluid.rs` (`GpuFluid::step`, `GpuFluidZ4c::step`) | a star on one grid, one card |
| `gpu/src/multi/star.rs` (`advance`) and its clock | a star in blocks, several cards and two computers |

The universe has the scheme of the vacuum systems and needs nothing new. A star has another one: the Runge–Kutta scheme of third order with three stages, each a mean of the values at the start, those of the stage and its rates.

## 2. What a step of a star does

One `Plan`, one kind of operation (`Op`), one recursion over the boxes. The operations that the vacuum has are used again; those marked *new* come with matter. Which of them a list contains depends on the physics: whether the spacetime evolves, leakage or transported neutrinos, whether fluxes are corrected.

| In a step of a box | Operation | What it needs |
|---|---|---|
| 1 | `Enter` *new*: the step begins; with RAM expansion its arrays come onto the card | its primitives belong to its values |
| 2 | `Sums` *new*: the sums of its own fluxes start at zero (a box with children) | |
| 3 | leakage: `Depths` *new* (optical depths in the ghost cells from the parent as it is now), `Leak` *new* (sweeps and sources) | the parent's depths after the child before it, before the one after it |
| 4 | transport: `HoldRadiation` *new* (values before, for the children), `RadiationGhosts` *new* at the fractions 0, ½ and 1 of the step, `Radiation` *new* for each of the two substeps, `RadiationDone` *new* (closure, fluxes into the sums, what left the grid) | the parent's radiation before and after its step |
| 5 | `Hold` *new*: the values before the step, for the children | after the neutrinos have given and taken |
| 6 | `Cells` *new*: the ghost cells from the parent at the start (the parent may have been corrected since) | the parent's values before and after its step |
| 7 | `Begin`: the values the stages start from | after 6 |
| 8 | three times: `Rates`; `Fluxes` *new* (into the sums; from the coarsest box also what flows out); `Combine`; `Band`; after the last stage `Finish` (spacetime); `Cells` or, for the coarsest box, `Edge` | |
| 9 | `Recover` *new*: primitives of the new values, with resets to the atmosphere, which change the values | |
| 10 | `Record` *new* (finest boxes): the copy for a failure's snapshot | after 9 |
| 11 | `Keep`: the values after the step, for the children | after 9 |
| 12 | `Leave` *new*: the box's own step ends; with RAM expansion its arrays go | |
| 13 | for each child in turn: `Open` *new* (its sums over the parent's step start at zero), its two steps, `Hand`, `Inject` (spacetime), `Average` *new* (cells, field, neutrinos), `Correct` *new* (the fluxes), `Close` *new* | both steps of the child |
| 14 | `Recover` once more, as the children have changed the values; `Release` | |

Tracers are not in the list. They are moved on the processor between whole steps and read primitives and metric, so what they need is that the list ends with these up to date; the checker demands it.

## 3. What the checker must know in addition

For each box, besides times and stages as before:

1. **Primitives:** whether they belong to the values the box holds. New values, a child's averages and corrections make them stale; `Recover` renews them. Needed by the neutrinos, by what is kept for the children, by the next step, by tracers and output.
2. **Atmosphere resets:** `Recover` changes values, so what is kept for the children after the step must be taken after it.
3. **Ghost cells:** for which time they are filled, apart from the spacetime's band.
4. **Sums of fluxes:** opened once, each stage added once with its own fluxes, the box's own sum complete after its three stages, a child's after six. On a card the fluxes and the fluid's rates lie in one room for all boxes: the checker knows whose they are, and refuses to use them after another box or the neutrinos have computed there.
5. **Flux correction:** after the averages of the same child; the children of a box in their order, since a corrected cell of one may be covered by the next.
6. **Neutrinos:** transport: the substep, for which time the ghost cells are filled, that the fluid's values and `Hold` come after the exchange, that its fluxes are added once; leakage: that a child's depths come from the parent in the right state.
7. **What the physics leaves out:** an operation that does not belong to the physics is refused, and one that is missing is found.

## 4. Pieces, and which come first

1. **Processor:** the list for matter, its checker, stars on a tree and on one grid, the universe. The old loops go in the same step.
2. **One card:** `GpuFluidTree` (with and without RAM expansion), `GpuFluid`, `GpuFluidZ4c`. The order by hand stays beside for the measurement only; its removal is prepared as a commit of its own. A program measures both, one run of a few minutes for each card.
3. **Stop and report.**
4. **Several cards and two computers** (`BlockedFluidTree`), later, with the copies put in as for the vacuum. The list is made for all boxes of a level at once there; one more part of the plan is written before it is begun.

**Not part of it:** the kernels and every formula of the fluid and the neutrinos (`hydro/neutrinos.rs` and its kernel are being worked on elsewhere); the reading of run files; the numbers of `roemer check`; RAM expansion's planning; the shock tube on a line (`Fluid1d`), a test tool.
**Seen on the way, left to RW-14:** the values at the start of a stage are held twice on a card, and those before a step are held once for the children and once for the stages, though they differ in the ghost cells only.

## 5. Criteria, fixed on 27 December before any program of this step

| | Question | Criterion |
|---|---|---|
| F1 | Same results on the processor? | 0 bits differ from the program before (`ab5e6bb2`) in every array the state holds (conserved and primitive values, spacetime and its earlier values, magnetic field, electron fraction, temperature, optical depths, radiation and its closure) and in every count and budget. Cases: trees with two boxes on a level and boxes that move, fixed and evolving spacetime, both prolongations, a table, a magnetic field, leakage, transport, field and transport together, without flux correction; one grid with fixed and evolving spacetime; a universe. Checkpoints the same byte for byte, and each program continues the other's |
| F2 | Same results on a card? | 0 bits differ between the order by hand and the list, on the emulated card and on both real cards, in the cases of F1 and with RAM expansion; the tests card against processor pass |
| F3 | The recorded results | golden runs, identities and old checkpoints pass on the processor and the emulated card, nothing recorded anew |
| F4 | The checker | lists for at least 200 layouts drawn at random, each with every combination of the physics, are accepted. In at least five small layouts and for every combination every operation is removed, doubled, exchanged with each later one, and given another box, stage, substep or time. Every such fault that changes a value of a small model in which every operation matters, or stops the executor, is found: 0 missed. Faults that change nothing are counted and told |
| F5 | A failure is told as today | the same text, the same box and the same snapshot when a recovery fails in a step, on both devices; a list that a card cannot carry out is refused |
| F6 | Speed on the processor | old and new program in turns, at least 15 pairs, processor time: the median of the ratios new/old at most 1.02 for a star on a tree, a magnetised star on a tree, a star with transported neutrinos, a star on one grid. If the 95 % interval contains 1.02, up to 45 pairs; then the median decides |
| F7 | Speed on a card | both orders in turns on the same boxes, RTX 4090 and RX 9070 XT, the same four cases: the median of the ratios list/by hand at most 1.02, and as before measured longer once if the interval contains it |
| F8 | Memory | processor: the largest memory of a run does not grow. Card: the bytes the card has given out are not more in any case, and with RAM expansion the traffic is the same to the byte. The driver's figure is told without a verdict |
| F9 | Size | lines before and after told as they are, tests and the measuring program apart |

If F1, F2, F3, F4 or F5 fails, the piece is not merged. If F6 fails, it is reported as failed and the Author decides. If F7 or the card's part of F8 fails on either card, today's order stays there and the Author decides.
