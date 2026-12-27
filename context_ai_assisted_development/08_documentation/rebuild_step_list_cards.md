# Several cards and two computers carry out the same list; places of boxes in whole cells

Step 4 of [`plan_rebuild_0.17.md`](plan_rebuild_0.17.md), carried out on 27 December 2026 after [`plan_step_list_cards_0.17.md`](plan_step_list_cards_0.17.md), where the criteria M1 to M8 and P1 to P6 were fixed beforehand.
Everything here was run on the processor and on emulated cards. **Speed is not measured yet (M5, M6)**; until then the order written by hand stays in the program for the comparison, and its removal is a separate commit.

## 1. Several cards

`multi/step.rs` puts the copies into the scheme's list for a chain of levels and checks the result without a card. `BlockedTree` and `BlockedPeriodic` carry it out with the functions and kernels they had. The list is made again only when one of three facts changes for a level:
whether it restricts into blocks of another card, whether it has earlier values of its parents, and whether its patches still hold them (not after a move).

| | Criterion | Result |
|---|---|---|
| M1 | 0 values differ from the order by hand, 1, 2, 3, 4 and 8 cards | **met on emulated cards**: two chains that move and merge (17,851,834 values in six steps), three nested boxes that move (6.1 million), one grid (0.9 million), two chains with Maxwell's field (71.3 million), a universe with radiation, a periodic vacuum box: 0 differ, the earlier values and the positions included. Two programs joined by a socket: 1 + 1, 2 + 1 and 2 + 2 cards, 0 differ. Against one card and the processor: the tests of section 3 |
| M2 | without its copies, the list is the scheme's | **met**: the first thing the checker compares, operation by operation, in every list |
| M3 | the recorded results on several cards and on two computers; faults of the cable | **met on emulated cards**: 30 recorded runs on several cards, 18 on two computers, 23 on one card pass, nothing recorded anew. A partner that dies, a silent or strange partner, a bad connection and an upload not waited for are noticed. The test with a limit of 15 seconds on the clock needs an idle computer and was not run |
| M4 | 1000 random layouts accepted, no planted mistake missed | **met**: 1000 layouts of 1 to 5 levels on 1 to 8 cards, three lists each. In six small runs 47,059 mistakes were planted (an operation left out, doubled, exchanged with each later one, given another level, stage, state or time). The checker accepts 190 of them, and every one of these was carried out: none changes a value. In the smallest run the refused ones were carried out too: 287 of 350 change values or stop the run, 63 do no harm |
| M5 | at most 1.02 of the time by hand, on one card of each kind and over the cable | **not measured** (needs the cards) |
| M6 | the same on two cards in one computer | **not measured** (needs a rented computer) |
| M7 | not more bytes on any card | **met on emulated cards**: equal to the byte in every case of M1. The program's own sum of its arrays is what the emulated cards have given out |
| M8 | lines | the GPU crate without tests and measuring program, once the removal is merged: 461 lines more, of which the list with its checker are 441. Three hand-written orders and seven kinds of planted faults are gone from the program |

**What the checker knows.** For each level the time and stage of its values, whether their bands are filled and which part of a stage is computed; the time and stage of the halos from the same card and from others, and whether restricted points were in them; the times in the three patches; and what lies in each of the four rooms of the mail.
It is somewhat strict: it also refuses orders that would do no harm, such as a finished level kept twice.

**A thing to know:** an emulated patch is now NaN before it is filled, as halos already were. Without that, a patch that is never filled could have gone unnoticed.

## 2. Places in whole cells

`mesh/place.rs` holds every decision about boxes. A box's place is counted in cells of the level above from the coarsest box's centre; its position is computed as before, by adding, and stays beside it.
On cards and for the fluid's cells the whole number is not stored a second time: one function (`place::nearest`) reads it from the position. This keeps the data on the cable and in checkpoints as they are.

| | Criterion | Result |
|---|---|---|
| P1 | 0 values and positions differ from the program before | **met on the processor**: Z4c trees with and without Maxwell's field (32 moves, merging, regridding), nested boxes, the harmonic system, fluid trees with and without a magnetic field, each at the coarsest spacings 1, 0.8, 0.4, 4/3 and 0.1: the same digest of all values and positions. Checkpoints of nine systems: every section of the state the same byte for byte, also after each program has gone on from the other's; what differs in the files are times of day, durations and paths. On emulated cards: compared with the processor by the tests of section 3 |
| P2 | 0 decisions differ in 100,000 pairs | **met**: 150,000 pairs up to 10,000 from the centre, 0 differ |
| P3 | none refused at the margin, all refused one cell farther | **met** up to 1,000,000: 0 of 2000 and 2000 of 2000 in each case. With positions 326 to 338 of 2000 at the margin were refused from 30,000 on |
| P4 | planted faults noticed | **met** for Z4c trees and harmonic trees: a number changed by one, a position moved without its number |
| P5 | the recorded results | **met**: the recorded runs of M3, and on the processor 22 golden runs, the two identity files, 8 runs with other join orders, 4 old files, 4 runs with tracked stars, 1 with the fluid's options; nothing recorded anew |
| P6 | no comparison of box positions with a tolerance | **not met to the letter**; what is left is listed below |

What is left, and why:
- `Node::contains`, `GhNode::contains` (10⁻¹²): whether a *point*, such as a hole, lies in a box. A hole's position is no whole number.
- `Cube::overlaps` (10⁻¹²): cubes drawn up from a run file before any grid exists; they need not lie on one. `Cube::merged` and the planning of a layout round sizes with 10⁻⁹ of a cell; other rounding would change boxes and with them results.
- The tagger (10⁻⁹ of a cell): whether a cluster of tagged points fits a box.
- `place::read` (10⁻⁹ of a cell and the rounding of the numbers): it reads a saved position and refuses one that is not on a point.
- Spacings of neighbouring levels are compared within 10⁻¹² of themselves: no positions.

## 3. Tests run

On a busy laptop, the cards emulated, no test failed at the end.

**After `integration/0.17` was merged in** (the order by hand for one card is gone there):
- the recorded runs on one card (23), on several cards (30) and on two computers (18);
- library tests: the list on two computers, two computers and blocks against one card, the harmonic system, trees that move and merge on one card against the processor, trees with Maxwell's field, the mistakes in lists;
- nine tests of stars that use the shared copies and the places: refined stars and boxes that move and merge on several cards against one card, planted mistakes, memory, and two moving stars on one card.

**Before that merge**, on the same list and executors: M1, M2, M4 and M7; the tests of blocks, periodic boxes, the planner, the cable, the memory and all everyday tests of refined grids on a card.
On the processor, which the merge does not touch: 231 tests of the grids, trees, fluid trees, run files, checkpoints and the harmonic trees, and the recorded runs of P5.

**Not run:** the other tests of stars and neutrinos on several cards, the tests of single grids and equations on a card, the rest of the harmonic system's tests on single grids, and the long tests that are left out by default. No real card was used.

**The removal** (section 4): compiles for all targets; its tests of blocks, periodic boxes, two computers and planted mistakes in lists pass.

## 4. What is open

1. M5 on the two cards at hand and over the cable, M6 on a rented computer with two cards: `examples/step_list_cards.rs`; what it must show is in section 8a of the plan.
2. Then the removal, branch `rebuild/step-list-cards-remove-0.17`: the hand-written orders, the sign on the cable which way to step, the measuring program, and the faults `BorderEarly`, `RestrictedEarly`, `Mending`, `PatchesStay`, `Halos`, `PatchAfter`, `EarlyRestriction`.
   They are mistakes in lists there; all of them change values and are refused by the checker (`what_is_wrong_in_the_order_of_the_copies_is_noticed`).
3. Positions computed from the whole numbers (RW-7b) wait for a change that needs new references anyway.
