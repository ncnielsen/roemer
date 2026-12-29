# Less memory on the card for stars: which further steps for 0.18 (C3)

29 December 2026. A plan only: no program of it exists. It follows [`plan_card_memory_0.17.md`](plan_card_memory_0.17.md), section 5, and [`rebuild_card_memory.md`](rebuild_card_memory.md), "What the other four steps would bring".

## 1. In short

Worth doing in 0.18, in this order: **A**, the parent's states only under the child; **B**, the sums of the fluxes only at the interface; **C**, the Runge–Kutta sum in place. **D**, the cells' metric calculated again instead of kept, waits for the decision on B1 of [`plan_0.18.md`](plan_0.18.md), because B1 changes how this metric is made.

The aim is the merger `bns_g2_45km_n96s.toml` on one card of 24 GB, for which RAM expansion today plans with a budget of about 24.0 GB. A, B and D together reach it, with 22.8 GB after the merger. Without D it is not reached.

## 2. The calculated amounts

From the formula of `run/residency.rs`, written down a second time outside the program. Unchanged it gives the known figures: 24.79 and 38.82 GB for the merger, 12.16 and 18.68 GB for the frontier run, which the program's test has too.
GB of buffers, without RAM expansion, each row on top of those before it:

| | Merger, start | Merger, merged | Frontier run, start | Frontier run, merged |
|---|---|---|---|---|
| now | 24.79 | 38.82 | 12.16 | 18.68 |
| A, the parent's states only under the child, as a cube | 17.33 | 32.26 | 9.83 | 16.78 |
| B, the sums of the fluxes only at the interface | 14.33 | 28.41 | 7.01 | 13.03 |
| D, the cells' metric calculated again | 9.20 | 22.80 | 5.87 | 11.64 |
| C, the Runge–Kutta sum in place | 8.69 | 20.94 | 5.58 | 10.98 |

The frontier run has a magnetic field, a table and transported neutrinos. "Merged" is the largest box that the two boxes of the finest level can become (205³ and 137³ points).

Each step alone, GB less than now:

| | Merger, start | Merger, merged | Frontier run, start | Frontier run, merged |
|---|---|---|---|---|
| A | 7.46 | 6.56 | 2.33 | 1.90 |
| B | 2.99 | 3.85 | 2.82 | 3.75 |
| C | 0.51 | 1.85 | 0.29 | 0.66 |
| D | 5.14 | 5.61 | 1.13 | 1.39 |

**What was calculated.** $n$ points per side of the child, 8 bytes per number:

- *A:* the parent's three states of the spacetime (before its step, after it, and before the step before) and the two of its matter are kept for each child as a cube of $(n+1)/2 + 2$ points and $(n-1)/2 + 2$ cells per side, the child's place in its parent and one more on each side.
- *B:* for each refined box two sums over its six faces, $(n-1)^2$ values of each flux in all six, times two.
- *C:* one of the two Runge–Kutta states less in the arrays that are lent.
- *D:* the metric once, for the largest box.

**Compared with the figures of 28 December** (17.3, 14.3, 13.8, 8.7 at the start; 31.7, 27.8, 26.0, 20.4 merged): those took away the three states of the spacetime whole. They did not count what the child still reads, and did not count the matter's two states, which can go as well. At the start the two omissions cancel; after the merger they do not.

## 3. The steps, and what each risks

**A. The parent's states under the child.** A child's edge reads the parent in a layer near the child's faces only.

- *A cube, not the layer alone.* The layer would save 0.7 GB more at the start and 1.1 GB more after the merger. But the kernels that fill the edge could then no longer read their input as a box, and these kernels serve trees without a star too. With a cube they are the same text: only the size and the offsets that the processor hands over change. One small kernel is new, which copies a cube out of a state.
- *D needs the cube* (see there).
- *Risk: small.* An offset wrong by one gives other bits at once in the comparison with the processor. A box that moves needs its cubes made anew; checkpoints hold the whole earlier state of the parent today, and either keep it (then it must be on the processor) or their format changes. This has to be decided first.
- *Time:* less is copied per step. Not measured.

**B. The sums of the fluxes at the interface.** The sums are kept today for every face of every cell, and the correction reads only those on the child's surface.

- *Risk: medium.* The kernels that add to the sums and that correct get another text, for matter, Y_e and the neutrinos. The order of the additions must stay. A parent with two children needs its own sums once per child.
- *Time:* fewer additions per stage. Not measured.

**C. The Runge–Kutta sum in place.** The stage's values are copied before the rates are calculated, and the sum then reads the copy. The values themselves are unchanged until then, so the sum can read and write the same array.

- *Risk: small.* The kernel of the sum promises its compiler that its arrays do not overlap, so it needs a form of its own for this. To be shown: that nothing changes the values between the copy and the sum.
- *Time:* two copies per box step less. Not measured.

**D. The cells' metric calculated again.** Every parent keeps its metric while its children step, because its primitives are calculated once more after them.

- *Risk: high, of other results.* That last calculation takes the metric from *before* the children's values were put into the parent's spacetime (`Hand`, `Inject`, `Average`, `Correct`, then `Recover`, with no `Metric` between them, in `mesh/step/matter.rs`). A metric calculated afterwards from the spacetime as it then is has other bits under the child.
  To get the same bits, the values from before must be put back for the calculation. With A they are there, in the cube of the state after the step, but not if only the layer is kept.
- *It meets B1.* If the metric that the fluid feels comes from the grid points, its size, its cost and its kernels change. D designed now would be designed twice.
- *Time:* one more calculation of the metric per step of every box with children. To be measured; the finest boxes have none.

**Not proposed: the windows of two boxes of one level once.** It would bring about 0.3 GB at the start for this run, and nothing after the merger.

**Not covered here:** stars in blocks on several cards, where all blocks of a level step together, and trees without a star. The formula above does not describe them.

## 4. The order

1. A, with the question of the checkpoint first.
2. B.
3. C, small and independent; it can also fill a gap between others.
4. The decision on B1. Then D, before the merger runs of B3 if they are to run on the 24 GB card.

If B1 is not decided in time, B3 needs a larger card or RAM expansion for this resolution, as today.

## 5. Criteria for each step

Those of 0.17 again, to be written into each step's own design before its program: no bit differs (M1); the bytes fall by the calculated amount (M2); a step takes at most 1/0.98 of the time before, on both real cards (M3); `roemer check` tells the new need (M4); RAM expansion keeps its bits and its limit (M5); nothing is allocated during a step (M6); programs without a star keep their text (M7).
For D, M1 is the criterion that decides: if the same bits cannot be had, D is a change of results and needs the Author's word.
