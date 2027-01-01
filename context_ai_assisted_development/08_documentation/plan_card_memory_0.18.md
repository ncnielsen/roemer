# Less memory on the card for stars: which further steps for 0.18 (C3)

29 December 2026. Sections 1 to 5 are the plan; sections 6 and 7, written before the program, settle the checkpoints and give the criteria for A, B and C, which are to be written for 0.18. It follows [`plan_card_memory_0.17.md`](plan_card_memory_0.17.md), section 5, and [`rebuild_card_memory.md`](rebuild_card_memory.md), "What the other four steps would bring".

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

## 6. The checkpoints, settled before the program

**The question.** A child's edge is interpolated in time from three states of its parent: before the parent's step, after it, and before the step before ("the earlier state"). Is the earlier state needed only between substeps, so that a checkpoint can do without it?

**No.** Three facts from the code:

1. *Checkpoints are written only at the end of a coarse step.* The loop of `run/drive.rs` writes them at the start of step $s$, before anything of it is done. The snapshot of a failed run is written at another moment, but holds no earlier states and is never resumed.
2. *The earlier state is needed there.* `Hand`, the last thing but the restriction in a child's turn (`mesh/step/matter.rs`), gives the child the state before the parent's step that has just ended.
   It is read in the parent's next step, with the weight $s(s-1)/2$ at the fraction $s$ of that step, which is not zero at the stages between its ends. For every box that step can belong to the next coarse step.
3. *More of it is needed than the child's own cube.* A box that moves keeps its earlier state (`RefinedTree::move_box` resets only its children's), and reads it afterwards at its new place. A merged box keeps that of the first of the two, and reads it around both.
   Boxes move only between coarse steps, and only through the processor's tree.

So a cube in the checkpoint would give the same bits only to runs whose boxes stand still.

**The decision: the whole earlier state stays available at the end of a coarse step, but in the computer's main memory, not on the card.** In the last step that a box with children takes in a coarse step, its state before that step is copied whole into page-locked memory, once per parent. This is what `Hand` gives each of its children.
A download for a checkpoint, an observer or a move takes it from there; an upload puts it there and cuts the cubes out of it.

- *The checkpoint's format does not change*, and no file becomes unreadable. A checkpoint of the processor and one of the card stay the same, value for value, and a run can be stopped on one and resumed on the other.
- *Cost:* 2.4 GB of main memory for the merger run and 0.5 GB for the frontier run, and as much copied once per coarse step. At 25 GB/s that is 0.1 s and 0.02 s. It counts in the 3 % below.
- *After a step that failed* the card has no whole earlier state. The processor's tree is then told that there is none. Nothing reads it: the run has ended.

**Two corrections to section 2.** The cubic stencil at the child's last point reaches two points beyond it, and rounding may set a stencil one point lower. The cube of points therefore has $(n-1)/2 + 5$ points per side, not $(n+1)/2 + 2$. The cube of the magnetic potential has $(n-1)/2 + 3$, that of the cells $(n-1)/2 + 2$.
The two sums of the fluxes are $6 (n-1)^2$ values of the child's faces and $6 ((n-1)/2)^2$ of the parent's, less than was assumed. GB as in section 2, in the order of the program:

| | Merger, start | Merger, merged | Frontier run, start | Frontier run, merged |
|---|---|---|---|---|
| now | 24.79 | 38.82 | 12.16 | 18.68 |
| A | 17.42 | 32.38 | 9.87 | 16.83 |
| A and B | 14.41 | 28.50 | 7.02 | 13.04 |
| A, B and C | 13.90 | 26.64 | 6.72 | 12.38 |

## 7. Criteria for A, B and C, set before the program

Each step is committed alone and must meet all of these. A miss is reported and stays on record; the work stops there.

- **K1, the values.** No value differs, to the last bit, from the processor's and from those of the program before the step: on one card; with RAM expansion (every box on the card, some, none); with boxes that move and merge; with leakage, with transported neutrinos, with a magnetic field, and with all of table, transport and field.
  The time histories are compared whole.
- **K2, resuming.** A run stopped at a checkpoint and resumed has the same bits as the run that was not stopped, on the card and from one device to the other, also when boxes move after it was resumed.
- **K3, the memory.** Without RAM expansion, the bytes that the emulated card has given out, once every box has stepped, are those of the formula of `run/residency.rs`, to the byte, before and after a merger, with the equation of state's table and the small buffers that do not depend on the grid counted one by one.
  The formula gives the figures of the table above to 0.01 GB.
- **K4, RAM expansion.** The peak stays within the plan's figure, no buffer is taken beyond the limit, and the least budget does not grow.
- **K5, no allocation during a step** once every box has stepped; the same after a step that stopped halfway.
- **K6, other programs.** The kernels' text of every system but stars on refinement levels on one card is the same: black holes, the harmonic system, cosmology, one grid with a star, and stars in blocks. Stars on several cards and on two computers keep their bits, since nothing of theirs changes.
- **K7, the time per step** at most 3 % above that before the step, on both real cards, with `star_memory.py`. Measured by the lead on the real cards, not in emulation.
- **K8,** `roemer check` tells the new need.

For C there is one more thing to show, by reading: nothing changes the values between the copy at the start of a stage and the sum at its end.

## 8. Results

In emulation, on the processor, unless it says otherwise. "Before" is the program of commit acc67858.

### Step A, the part of the parent that is read

- **K1, met** in what was run: seven cases of `star_memory.py` (a star; with a field; leakage; transport; a fixed spacetime; one grid; every box in main memory), 0 values differ from the program before. The comparisons with the processor pass for refluxing with and without Y_e, leakage, transport, the field with a table, the schemes, excision, boxes that follow a star and merge, and all physics together with RAM expansion.
- **K2, met:** `a_star_goes_on_from_its_downloaded_state` (new; the boxes move after it goes on), a branch from a checkpoint, and the run file that is stopped and resumed with RAM expansion.
- **K3, met to the byte:** 210 242 776 bytes given out at the start and 227 821 652 after the merger, the formula's figure and 900 and 812 bytes of small buffers. The formula gives 9.87 and 16.83 GB, and 17.42 and 32.38 GB, as calculated.
- **K4, met at the second attempt.** The first formula for a plan with boxes in main memory took too much for the one box that is brought: a plan with every box there asked for more than one with every box on the card, and `fluid_memory_is_the_allocations` failed. The formula now takes the largest need of one operation, over all boxes.
  The least budget: 5.75 GB (before 7.32) and 11.78 GB (14.23) for the frontier run, 6.37 (10.47) and 19.91 (22.53) for the merger n96s. The peak is 194.0 MB, the plan with the table 194.2 MB; no buffer goes beyond the limit.
  The test had taken the budget as the largest with some boxes in main memory, and the pool may fill a budget with more than the plan needs; it now takes the plan's own figure.
- **K5, met:** `work_arrays_go_from_box_to_box`.
- **K6, met by reading:** no existing kernel text is changed; the new kernel is in a file of its own that only stars on refinement levels on one card include.
- **K7, open:** the real cards.
- **K8, met:** `roemer check` uses the same formula.

### Step B, the fluxes summed only at the faces

- **K1, met** in what was run: the same seven cases, 0 values differ from the program before step A; the same comparisons with the processor pass.
- **K2, met:** the same tests as in step A.
- **K3, met to the byte:** 170 156 632 bytes at the start and 182 872 916 after the merger, with the same 900 and 812 bytes of small buffers. The formula gives 7.02 and 13.04 GB, and 14.41 and 28.50 GB, as calculated.
- **K4, met:** the least budget is 4.63 and 10.53 GB for the frontier run, 5.82 and 18.90 GB for n96s; the peak is 161.81 MB, the plan with the table 161.85 MB.
- **K5, met. K6, met by reading:** `fc_reflux` in `fluid_cells.cu` is now used by no program. It stays, since that file is part of the text of other programs.
- **K7, open. K8, met.**

### Step C, a stage's sum in place

- **Shown by reading:** between the start of a stage and its sum only the rates, the fluxes and the flux sums are calculated. Their kernels take the spacetime, the fluid, the field and D Y_e as constants. The ghost cells, the recovery and the edge come after the sum.
- **K1, met** in what was run: the same seven cases, 0 values differ from the program before step A; the same comparisons with the processor pass.
- **K2, met:** the same tests as in step A.
- **K3, met to the byte:** 161 108 744 bytes at the start and 173 825 060 after the merger, the formula's figure and 772 and 716 bytes of small buffers. The formula gives 6.72 and 12.38 GB, and 13.90 and 26.64 GB, as calculated.
- **K4, met:** the least budget is 4.34 and 9.88 GB for the frontier run, 5.32 and 17.04 GB for n96s; the peak is 152.80 MB, the plan with the table 152.80 MB (6 kB below it).
- **K5, met. K6, met by reading. K7, open. K8, met.**

### The kernels' text after the three steps

`compare_card_programs.py` between acc67858 and the commit of step C: of 123 programs, for NVIDIA and for AMD, 121 are the same and two are changed: `fluid_tree` and `fluid_tree_mhd`, each by 60 new lines and none taken away. This confirms K6.
Stars on several cards and on two computers: no file of theirs is changed, and their programs are the same; their tests were not run again here.

## K7 on the RTX 4090, 30 December 2026, 00:04

Alone on the card, processor load 1.4 (`star_memory.py`, acc67858 against 5d34794d). No value differs in any case.

| Case | Time per step, new/old | 95 % interval | At most 1.03 |
|---|---|---|---|
| star | 1.0308 | 1.0305 to 1.0311 | **missed** |
| magnetic field | 1.0237 | 1.0227 to 1.0243 | met |
| leakage | 1.0150 | 1.0143 to 1.0152 | met |
| M1 | 1.0005 | 1.0002 to 1.0008 | met |
| fixed spacetime | 0.9222 | 0.9217 to 0.9225 | met |
| one grid | 0.9952 | 0.9946 to 0.9961 | met |
| RAM expansion | 0.6295 | 0.6292 to 0.6300 | met |

**K7 is missed in one of seven cases, by 0.08 of a per cent of the step.** The driver's figure of the memory falls by 28 to 29 % for the first three. The change stays in 0.18 with the miss on record, and the limit stays 3 % (decided under D157).

## K7 on the RX 9070 XT, 1 January 2027, 05:52

The same two commits and the same script, alone on the card. The computer's load over a minute was 1.7 at the start, just after the two builds. No value differs in any case.

| Case | Time per step, new/old | 95 % interval | At most 1.03 | Driver's figure of the memory, old and new, MB |
|---|---|---|---|---|
| star | 0.9780 | 0.9775 to 0.9802 | met | 2681, 1702 |
| magnetic field | 0.9724 | 0.9702 to 0.9730 | met | 3107, 2044 |
| leakage | 0.9801 | 0.9794 to 0.9816 | met | 2954, 1912 |
| M1 | 0.9843 | 0.9831 to 0.9852 | met | 4404, 2533 |
| fixed spacetime | 0.9618 | 0.9609 to 0.9620 | met | 1355, 1065 |
| one grid | 1.0007 | 1.0002 to 1.0010 | met | 3222, 3221 |
| RAM expansion | 0.8947 | 0.8249 to 0.8985 | met | 1153, 1153 |

**K7 is met in all seven cases on this card.** With the RTX 4090's results it is met in 13 of 14 cases; the one miss stays on record.
