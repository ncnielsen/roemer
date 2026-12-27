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
(Found while writing the program: they need no memory of their own either. While the children step, nothing uses the parent's Runge–Kutta sum, or its first rates in the generalized harmonic code, so they lie there.)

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

## 5. Results on the emulated card, 27 December 2026

No real card was used for this section. C1 and C3 on real cards are open until the program has run on both.

| | Result |
|---|---|
| C1 | 0 of 9.8 million values differ between the two orders, in all six cases with small grids. (An earlier trial with larger boxes of a binary: 0 of 23.7 million.) The tests card against processor pass |
| C2 | 23 of 23 golden runs pass on the emulated card, nothing recorded anew. Library tests: see below |
| C3 | open. On the emulated card the median ratios were 1.016, 0.976, 0.986 and 0.977, but the laptop was busy and every interval contains 1.02 |
| C4 | not more in any case. Bytes held after two steps, by hand and from the list: tree 73 and 55 MB, nested boxes 53 and 39, one grid 26 and 26, periodic grid 19 and 19, harmonic tree 143 and 143, one harmonic grid 18 and 18 |
| C5 | five wrong orders are refused before a kernel starts (`step::tests::a_stage_is_one_kernel`) |
| C6 | with the order by hand removed: 390 lines of `gpu/src` new, 292 gone (of the new ones 37 are a test). For one card alone the list does not make the program shorter |

**What `roemer check` says.** Its count for one card follows: 4 copies of the state per box instead of 6. It agrees with what an emulated card holds in a run to 0.01 % (`one_card_holds_what_is_estimated`).
One grid of 289³ points: 17.3 GB, was 25.8. The binary with 62 million points: 56.6 GB, was 78.5.

**Two changes to tests.** `check_says_what_is_needed_and_free` expected the old numbers, and that 289³ does not fit on 24 GB; it now expects that it does, and takes a smaller binary for the case that fits only in blocks.
The measurement `band_speed_vacuum` starts the fills through the list's own function.

**Library tests on the emulated card.** Of 141 tests chosen (refined boxes, generalized harmonic, scalar Gauss-Bonnet, superradiance, several cards, universes, convergence, memory) 123 passed and 16 are long ones or measurements that are left out by default.
`check_says_what_is_needed_and_free` failed with its old numbers and passes with the new ones. `gpu_z4c_rhs_throughput`, a measurement of speed, was stopped unfinished after 50 minutes on the busy laptop.
The timed step (`parts_of_a_step`) and `band_speed_vacuum`, left out by default, were run and work.

## 6. The removal

Branch `rebuild/step-list-card-remove-0.17`, one commit on top of this one: the order written by hand and the measuring program go. It is to be merged only when C1, C3 and C4 are met on both cards.

## 7. The RX 9070 XT, 27 December 2026

Commit `39e1e236`, nothing else on the card, 243 s. **C1 met, C3 met, C4 not met in one case.**

| Case | Values compared | That differ | Held by hand, MB | From the list, MB | Step by hand, ms | Ratio list/by hand | 95 % interval | Pairs |
|---|---|---|---|---|---|---|---|---|
| Z4c tree, two chains of boxes | 125272848 | 0 | 3420 | 2496 | 3023.27 | 0.9950 | 0.9942–0.9963 | 6 |
| Z4c nested boxes | 18125250 | 0 | 979 | 949 | not timed | | | |
| Z4c, one grid | 91812182 | 0 | 3040 | 3041 | 369.29 | 1.0001 | 0.9997–1.0006 | 28 |
| Z4c, one periodic grid | 46137344 | 0 | 1722 | 1689 | 209.03 | 1.0000 | 1.0000–1.0002 | 48 |
| harmonic tree with a black hole | 63772920 | 0 | 2076 | **2108** | 627.83 | 0.9947 | 0.9941–0.9949 | 16 |
| harmonic, one grid | 6591000 | 0 | 331 | 331 | not timed | | | |

The miss: the harmonic tree holds 32 MB more from the list, by the driver's figure of the card's free memory. It stays on record as a miss of C4, whatever a later reading says.

## 8. A second reading of the memory: its rule, committed before the program and before any run

The driver's figure also counts what the driver sets aside for itself. The second reading counts what the program asks for.

- **What is counted:** the length of every array on the card that the boxes hold after the second step, times the size of a value. Each evolver adds up its own arrays by a pattern that names every field, so that a new array cannot be forgotten: the program does not compile until it is counted.
- **The count is itself tested:** on the emulated card it must equal, to the byte, what the emulated card has given out, in all six cases and in both ways.
- **C4b:** the bytes counted for the list are not more than those counted by hand, in every case, without any tolerance.
- **The driver's figure** is still printed, with C4 and its verdict as before. It is taken twice, in both orders (by hand first, then the list first), so that one sees how much it depends on what ran before.
- C4b does not replace C4 by itself. If C4 is missed again and C4b is met, both are reported and the Author, or whoever decides for the Author, judges.

## 9. Where the 32 MB come from

**Not from arrays of the list.** By reading: after a step both ways hold the same arrays for each box of the harmonic tree: the state, the start of the step, four rates, the parent's earlier values, and the lists of points. By hand, three more arrays per parent are made and given back within every step; the list makes none.
By counting, on the emulated card, after two steps (bytes; the sum of the arrays equals to the byte what the emulated card has given out, in every row and both ways):

| Case | Arrays by hand | Arrays from the list | Difference |
|---|---|---|---|
| Z4c tree (small) | 72,573,720 | 54,735,768 | −17,837,952 |
| Z4c nested boxes (small) | 53,011,632 | 39,261,632 | −13,750,000 |
| Z4c nested boxes (full size) | 928,626,992 | 686,956,992 | −241,670,000 |
| Z4c, one grid (small) | 26,356,968 | 26,356,968 | 0 |
| Z4c, one periodic grid (small) | 19,224,008 | 19,224,008 | 0 |
| harmonic tree (small) | 142,785,580 | 142,785,580 | 0 |
| harmonic tree (full size) | 2,077,421,444 | 2,077,421,444 | 0 |
| harmonic, one grid (small) | 18,098,284 | 18,098,284 | 0 |

**The driver's figure does not follow the arrays.** The nested boxes show it best: the full-size arrays are 929 and 687 MB, and the driver of the RX 9070 XT said 979 and 949. So 50 MB came on top one way and 262 MB the other, in a case where the list surely holds less.
The 32 MB of the harmonic tree and the 1 MB of the single grid are therefore the driver's, not the program's. Why the driver sets aside so different amounts is not known: it may be what earlier cases left, the order in which arrays are made and given back, or the size of its blocks. The second reading in the opposite order is there to show whether the order matters.

**Nothing in the list was changed.** `examples/step_list_speed.rs` now prints both figures (rule in section 8). C4b has been met on the emulated card; on real cards it has not run yet. The program took 243 s on the RX 9070 XT, not the one to two minutes intended, and is a little longer now.

## 10. The second reading on the RX 9070 XT, 27 December 2026

Commit `2f713c1a`, 11:23 to 11:28, nothing else on the card, 325 s. **C1, C3 and C4b met; C4 by the driver's figure missed again, this time for the periodic grid.**

| Case | Values compared | That differ | Arrays by hand, bytes | From the list, bytes | Step by hand, ms | Ratio list/by hand | 95 % interval | Pairs |
|---|---|---|---|---|---|---|---|---|
| Z4c tree, two chains of boxes | 125272848 | 0 | 3349294452 | 2440645524 | 3015.35 | 0.9957 | 0.9945–0.9972 | 6 |
| Z4c nested boxes | 18125250 | 0 | 928626992 | 686956992 | not timed | | | |
| Z4c, one grid | 91812182 | 0 | 2996746472 | 2996746472 | 368.91 | 1.0001 | 0.9993–1.0009 | 28 |
| Z4c, one periodic grid | 46137344 | 0 | 1713146056 | 1713146056 | 208.58 | 1.0000 | 0.9998–1.0003 | 48 |
| harmonic tree with a black hole | 63772920 | 0 | 2077421444 | 2077421444 | 625.69 | 0.9946 | 0.9941–0.9952 | 18 |
| harmonic, one grid | 6591000 | 0 | 317851772 | 317851772 | not timed | | | |

The driver's figure in MB, in both orders of running:

| Case | By hand first: by hand | From the list | List first: by hand | From the list |
|---|---|---|---|---|
| Z4c tree, two chains of boxes | 3420 | 2496 | 3416 | 2494 |
| Z4c nested boxes | 979 | 949 | 979 | 949 |
| Z4c, one grid | 3040 | 3041 | **36** | 3041 |
| Z4c, one periodic grid | **−1316** | 1689 | **−28** | 1689 |
| harmonic tree with a black hole | 2109 | 2108 | **2** | 2108 |
| harmonic, one grid | 331 | 331 | 331 | 331 |

The harmonic tree, which was the miss of the first reading, is not one now; the periodic grid, which was none, is. The figure went negative for boxes that hold 1.7 GB, and read 36 and 2 MB for boxes that hold 3 and 2 GB. It does not measure what the program holds.
Both misses of C4 stay on record. By the rule of section 8 C4b does not replace C4 by itself: that is for the Author, or whoever decides for the Author.

## 11. The RTX 4090, 27 December 2026

Commit `2f713c1a`, 12:03 to 12:18, nothing else on the card, 878 s. **C1, C3, C4 and C4b are all met.** The bytes of the arrays are those of section 10, in every case and both ways.

| Case | Values compared | That differ | Step by hand, ms | Ratio list/by hand | 95 % interval | Pairs |
|---|---|---|---|---|---|---|
| Z4c tree, two chains of boxes | 125272848 | 0 | 1898.41 | 0.9957 | 0.9956–0.9959 | 6 |
| Z4c nested boxes | 18125250 | 0 | not timed | | | |
| Z4c, one grid | 91812182 | 0 | 249.33 | 1.0000 | 1.0000–1.0001 | 42 |
| Z4c, one periodic grid | 46137344 | 0 | 138.46 | 1.0000 | 0.9996–1.0002 | 74 |
| harmonic tree with a black hole | 63772920 | 0 | 353.36 | 0.9708 | 0.9697–0.9716 | 30 |
| harmonic, one grid | 6591000 | 0 | not timed | | | |

The driver's figure in MB, in both orders of running:

| Case | By hand first: by hand | From the list | List first: by hand | From the list |
|---|---|---|---|---|
| Z4c tree, two chains of boxes | 3735 | 2452 | 3358 | 2452 |
| Z4c nested boxes | 942 | 707 | 942 | 707 |
| Z4c, one grid | 3022 | 3022 | 3022 | 3022 |
| Z4c, one periodic grid | 1749 | 1749 | 1749 | 1749 |
| harmonic tree with a black hole | 2535 | 2082 | 2082 | 2082 |
| harmonic, one grid | 338 | 338 | 338 | 338 |

On this card the driver's figure follows the arrays, a few per cent above them, except for two readings by hand (3735 and 2535 MB) that were higher when the order by hand ran first.

## 12. Both cards together

C1, C3 and C4b are met on both cards. C4 by the driver's figure is met on the RTX 4090 and missed in one case in each of the two readings on the RX 9070 XT, a different case each time. After these readings the coordinator decided to merge the removal of section 6 (`cfad5517`) into `integration/0.17`.
