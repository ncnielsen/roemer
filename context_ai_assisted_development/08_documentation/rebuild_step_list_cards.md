# Several cards and two computers carry out the same list; places of boxes in whole cells

Step 4 of [`plan_rebuild_0.17.md`](plan_rebuild_0.17.md), carried out on 27 December 2026 after [`plan_step_list_cards_0.17.md`](plan_step_list_cards_0.17.md), where the criteria M1 to M8 and P1 to P6 were fixed beforehand.
The values were tested on the processor, on emulated cards and on a rented computer with four RTX 4090s. **The speed on two and four cards is met (M6, section 3a); on our own two cards and over the cable it is not measured yet (M5)**; until then the order written by hand stays in the program for the comparison, and its removal is a separate commit.

## 1. Several cards

`multi/step.rs` puts the copies into the scheme's list for a chain of levels and checks the result without a card. `BlockedTree` and `BlockedPeriodic` carry it out with the functions and kernels they had. The list is made again only when one of three facts changes for a level:
whether it restricts into blocks of another card, whether it has earlier values of its parents, and whether its patches still hold them (not after a move).

| | Criterion | Result |
|---|---|---|
| M1 | 0 values differ from the order by hand, 1, 2, 3, 4 and 8 cards | **met on emulated cards**: two chains that move and merge (17,851,834 values in six steps), three nested boxes that move (6.1 million), one grid (0.9 million), two chains with Maxwell's field (71.3 million), a universe with radiation, a periodic vacuum box: 0 differ, the earlier values and the positions included. Two programs joined by a socket: 1 + 1, 2 + 1 and 2 + 2 cards, 0 differ. Against one card and the processor: the tests of section 3 |
| M2 | without its copies, the list is the scheme's | **met**: the first thing the checker compares, operation by operation, in every list |
| M3 | the recorded results on several cards and on two computers; faults of the cable | **met on emulated cards**: 30 recorded runs on several cards, 18 on two computers, 23 on one card pass, nothing recorded anew. A partner that dies, a silent or strange partner, a bad connection and an upload not waited for are noticed. The test with a limit of 15 seconds on the clock needs an idle computer and was not run |
| M4 | 1000 random layouts accepted, no planted mistake missed | **met**: 1000 layouts of 1 to 5 levels on 1 to 8 cards, three lists each. In six small runs 47,059 mistakes were planted (an operation left out, doubled, exchanged with each later one, given another level, stage, state or time). The checker accepts 190 of them, and every one of these was carried out: none changes a value. In the smallest run the refused ones were carried out too: 287 of 350 change values or stop the run, 63 do no harm |
| M5 | at most 1.02 of the time by hand, on one card of each kind and over the cable | **not measured yet**: one card of each kind is queued behind the release tests; the cable after that |
| M6 | the same on two cards in one computer | **met** on 2 and on 4 cards: the median ratios lie between 0.9999 and 1.0002, no interval goes above 1.0006 (section 3a) |
| M7 | not more bytes on any card | **met on emulated cards and on 2 and 4 real ones** (section 3a): equal to the byte in every case of M1. The program's own sum of its arrays is what the emulated cards have given out |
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

**Not run:** the other tests of stars and neutrinos on several cards, the tests of single grids and equations on a card, the rest of the harmonic system's tests on single grids, and the long tests that are left out by default. None of the tests in this section used a real card.

**The removal** (section 4): compiles for all targets; its tests of blocks, periodic boxes, two computers and planted mistakes in lists pass.

## 3a. Measured on a rented computer with four cards

27 December 2026, 13:35 to 13:52, commit ab5e6bb2, `step_list_cards cards=2,4`: four RTX 4090s in one computer, driver 595.112.13. The driver knows no direct way between the cards, so all copies went through the processor's memory; direct copies are therefore not measured.
Both orders took whole steps in turns on the same blocks. The ratio is list/by hand, the median of the pairs with its 95 % interval.

| Case | Cards | A step by hand | Ratio | Pairs |
|---|---|---|---|---|
| A binary's boxes | 2 | 1025.92 ms | 0.9999 [0.9997 to 1.0001] | 16 |
| One grid | 2 | 299.42 ms | 0.9999 [0.9998 to 1.0002] | 34 |
| A universe with radiation | 2 | 258.90 ms | 1.0000 [0.9999 to 1.0000] | 40 |
| A binary's boxes | 4 | 601.72 ms | 1.0002 [0.9999 to 1.0006] | 18 |
| One grid | 4 | 154.92 ms | 0.9999 [0.9996 to 1.0003] | 66 |
| A universe with radiation | 4 | 137.65 ms | 1.0000 [0.9998 to 1.0001] | 74 |

In all six cases 0 values differ after four steps (106 to 158 million compared), the program's own arrays have the same bytes on every card, the driver's figure is the same too, and the same messages with the same bytes go between the cards.

The program took 1049 s (17 minutes), not the 2 to 8 minutes of the plan. That estimate counted only the 20 to 80 s of timing for each case and not the setting up of the blocks both ways, the comparison of the values, or the measurement of the cards.

## 4. What is open

1. M5 on the two cards at hand and over the cable: `examples/step_list_cards.rs`.
2. Then the removal, branch `rebuild/step-list-cards-remove-0.17`: the hand-written orders, the sign on the cable which way to step, the measuring program, and the faults `BorderEarly`, `RestrictedEarly`, `Mending`, `PatchesStay`, `Halos`, `PatchAfter`, `EarlyRestriction`.
   They are mistakes in lists there; all of them change values and are refused by the checker (`what_is_wrong_in_the_order_of_the_copies_is_noticed`).
3. Positions computed from the whole numbers (RW-7b) wait for a change that needs new references anyway.
