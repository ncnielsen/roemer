# A star's step from the list, on the processor and on one card (RW-6d)

Results of the first two pieces of [`plan_step_list_matter_0.17.md`](plan_step_list_matter_0.17.md), 27 December 2026, branch `rebuild/step-list-matter-0.17`. The plan holds the criteria F1 to F9, written before the program.
The measurement on the RX 9070 XT is in section 4; the RTX 4090 is open. Several cards and two computers have not been begun: a star in blocks still uses its own order.

## 1. What is built

- **The list** for matter, `solver/src/mesh/step/matter.rs`: one function writes the step of a star down, for every combination of fluid on a fixed or evolving spacetime, magnetic field, flux correction, leakage and transported neutrinos.
- **Its checker**, in the same file: it follows the list as a set of books for each box (section 3 of the plan) and refuses a list with a fault.
- **The processor** carries the list out in `solver/src/hydro/fluid_tree/step.rs` (tree) and `fluid3d.rs` (one grid). The universe with radiation uses the vacuum's list. The loops written by hand there are gone.
- **One card** carries it out in `gpu/src/fluid_tree/step.rs`, with and without RAM expansion, and in `gpu/src/fluid.rs` for one grid. The order by hand stays beside it for the measurement only.
- The kernels, the formulas and the reading of run files were not changed.

**One operation more than in the plan's table:** `Metric`, the metric at the cells. On a card the boxes share the room for it, so the list has to say when it is taken; the checker refuses a use of another box's or an older metric.

## 2. Results

| | Result |
|---|---|
| F1 | met. No bit differs from the program before, in 70 cases, compared by digests over every array the state holds, the counts and the budgets (more than 128 million values): trees with two boxes on a level, a table's gas with all 48 combinations of neutrinos (none, leakage, transport), fixed or evolving spacetime, both prolongations, field and correction (48 cases), and an ideal gas (3 cases); boxes that move towards each other and merge (12 cases); one grid with its spacetime and then without (1); universes with and without the exact outside (2); failures (4). Five runs from run files (star, magnetised star, leakage, transport, universe): the state in the checkpoints is the same to the byte, and each program goes on from the other's checkpoint to the same end. Only times of day and durations differ, in the header and in the copy of the results file. The program before is `integration/0.17` at `9101cb8b` merged with `ab5e6bb2`, so that both read run files of format 4 |
| F2 | On the emulated card met: 0 of 135.1 million values differ between the order by hand and the list, in 40 comparisons on trees: gases with and without a field, both prolongations, fixed and evolving spacetime, corrected or not; leakage; transport; a table's gas; and all physics together with two boxes on a level. 24 of the 40 run with RAM expansion (no box, some boxes, or as few as possible on the card). One grid, on a fixed and an evolving spacetime: no bit differs. The tests card against processor pass: 51 passed, 3 long ones are left out by default. RX 9070 XT and RTX 4090: met, 0 of 322 million values differ on each |
| F3 | met, nothing recorded anew. Processor: all 32 tests of recorded runs, options, defaults and tracking pass. Emulated card: 23 of 23 golden runs |
| F4 | met. 200 random layouts, each with 24 combinations of the physics, are accepted. In 5 small layouts with all 24 combinations 1,543,996 faults were planted: 71,469 of these change nothing in the list, 1,542,792 faults were refused, 1,204 accepted, all of them harmless in the model, 0 missed |
| F5 | met. A lapse that is not a number in one of the finest boxes: the text, the box and the state left behind are the same in the program before and in the new one (4 cases), and on the emulated card by hand and from the list. A card refuses a star's list it cannot carry out before a kernel starts |
| F6 | Third reading, on a quiet computer by a rule written before it: **met in all four cases**, with every interval below 1.02. The first two readings, on a busy laptop, **missed** it: the first in two of four cases, the second for the star on a tree. All three are below. The Author decided on 28 December 2026, 08:13: F6 counts as met by the third reading, and both misses stay on record here |
| F7 | met in all four cases on the RX 9070 XT and on the RTX 4090, section 4 |
| F8 | Bytes given out on the emulated card, held after the steps and at most during them: the same by hand and from the list in all 40 comparisons, and with RAM expansion the traffic is equal to the byte. Processor: the largest memory is 7 to 25 % smaller in all four cases, table below. The driver's figures of both real cards are told in section 4, without a verdict |
| F9 | told, tests and measuring programs apart. Processor: 1,178 lines new, 578 gone; 614 of the new ones are the list, its checker and what they need (`mesh/step.rs`, `mesh/step/matter.rs`). Card, with the order by hand removed: 656 new, 476 gone. The program is not shorter; what is gained is one order instead of several and a check of it |

**Processor, old and new program in turns**, 2 threads, a busy laptop, processor time per step without the start; 45 pairs, or fewer where the interval had left 1.02:

| Case | Pairs | Old, s | New, s | Ratio new/old | 95 % interval | F6 | Largest memory old, MB | New, MB |
|---|---|---|---|---|---|---|---|---|
| star on a tree | 45 | 4.518 | 4.607 | 1.0223 | 0.915–1.146 | **missed** | 251 | 235 |
| magnetised star on a tree | 45 | 5.440 | 5.375 | 0.9917 | 0.949–1.148 | met | 280 | 261 |
| star with transported neutrinos | 45 | 8.040 | 8.955 | 1.0259 | 0.945–1.268 | **missed** | 180 | 162 |
| star on one grid | 39 | 1.081 | 1.016 | 0.9700 | 0.934–1.000 | met | 337 | 252 |

**Second reading** (rule below), 45 pairs: star on a tree 3.623 s old, 4.209 s new, ratio **1.0290** (0.968–1.131), also above 1.02. The star with transport 10.935 s old, 10.660 s new, ratio 1.0173 (0.791–1.124), below 1.02. Neither replaces the first reading, and all intervals are wide. For a few pairs of the star the measuring program of the card ran on the same two processors.

**Third reading** (rule below), 28 December 2026, Ryzen 7 9800X3D with nothing else running, 2 threads, `e7aa190a` against `562186cb`, 45 pairs each:

| Case | Old, s | New, s | Ratio new/old | 95 % interval | F6 | Largest memory old, MB | New, MB |
|---|---|---|---|---|---|---|---|
| star on a tree | 1.496 | 1.462 | 0.9774 | 0.9758–0.9783 | met | 254 | 229 |
| magnetised star on a tree | 2.101 | 2.060 | 0.9804 | 0.9792–0.9816 | met | 279 | 262 |
| star with transported neutrinos | 2.750 | 2.745 | 0.9982 | 0.9973–0.9991 | met | 174 | 157 |
| star on one grid | 0.411 | 0.407 | 0.9909 | 0.9893–0.9924 | met | 329 | 246 |

**To repeat F6 on a quieter computer.** Old side: branch `measure/before-step-list-matter-0.17`, commit `e7aa190a` (the program before, with only the comparison program added). New side: `562186cb`. In both: `cargo build --release -p numerical-relativity --example matter_steps`, then `RAYON_NUM_THREADS=2 python3 solver/examples/matter_steps_pairs.py OLD NEW 45` with the paths of the two built programs (the script is in the old side). It prints one line per case.

**The measuring program tried on the emulated card**, small grids, 784 s: 0 values differ in all four cases, equal bytes given out, ratios list/by hand 1.003, 0.951, 0.985 and 0.988.

**Library tests.** Processor: 295 passed, none failed, 26 long ones left out by default (hydro, spacetime and mesh, before run-file format 4 was merged in); after the merge the 88 that concern this step again, all passed. Stars in blocks on emulated cards, which still use their own order: 5 tests passed.

**A second reading of F6 for the star on a tree: its rule, written before it was run.** The first reading missed the criterion by 0.0023 with an interval of 0.92 to 1.15, on a laptop that others used too: it says little either way. The star is therefore measured once more with the same two programs and the same case.

- 45 pairs, however they come out; the median and its interval are told. Each program runs with 8 steps instead of 4, so that the start weighs less.
- It is not repeated again and does not replace the first reading: F6 stays missed for the star on a tree, and the Author decides with both.
- Added when the first reading of the star with transported neutrinos had also missed (1.026, interval 0.94 to 1.27), and before any second reading was run: the same for that case, with 4 steps instead of 2.

**A third reading of F6 on a quiet computer: its rule, written before it is run (28 december 2026, 00:43).** Both earlier readings come from a laptop in use, with intervals ten times wider than the limit's 0.02. The same two programs (`e7aa190a` and `562186cb`) are therefore run in turns on a computer with eight cores (Ryzen 7 9800X3D) that does nothing else, two threads, all four cases, 45 pairs each.
- The limit stays 1.02 for the median. A case whose interval contains 1.02 is told as *not decided*.
- The two misses stay on record beside it whatever it says. The Author decides with all three readings.

## 3. The removal

Branch `rebuild/step-list-matter-remove-0.17b`, one commit on top of `try/step12-0.17` (before: `rebuild/step-list-matter-remove-0.17`, on top of this branch): the star's order by hand on one card goes, with the tests that compare it and the measuring program. It was to be merged only when F2, F7 and F8 were met on both real cards; since 28 December 2026 F2 and F7 are, and the driver's figures tell nothing against F8. Tested on the emulated card: 37 tests card against processor and 7 of the list and of stars in blocks pass.

## 4. The real cards

`cargo run --release -p numerical-relativity-gpu --example step_list_matter -- 20` (AMD: with `--features hip`), nothing else on the card. It compares every value after four steps (F2), then times both orders in turns for the four cases (F7), measuring three times longer once if the interval contains 1.02. By its settings the timing takes at most 80 s for each case; on the RX 9070 XT the whole program took 331 s.
The driver's figure of the memory is printed without a verdict, as the plan says.

**RX 9070 XT, 28 December 2026, 00:34, commit `562186cb`, 331 s: F2 and F7 met.**

| Case | Values compared | That differ | Driver's figure by hand, MB | From the list, MB | Step by hand, ms | Ratio list/by hand | 95 % interval | Pairs |
|---|---|---|---|---|---|---|---|---|
| star on boxes | 74411696 | 0 | 3703 | 3699 | 392.96 | 1.0000 | 0.9982–1.0015 | 26 |
| star with a magnetic field on boxes | 79392224 | 0 | 4170 | 4178 | 481.31 | 0.9979 | 0.9967–1.0011 | 22 |
| star with a table and transport of neutrinos on boxes | 99493424 | 0 | 5422 | 5421 | 1364.55 | 0.9859 | 0.9852–0.9874 | 16 |
| star on one grid | 68694048 | 0 | 3634 | 3634 | 287.78 | 0.9996 | 0.9993–1.0004 | 36 |

**RTX 4090, 28 December 2026, 05:32, commit `a6d69ef7` (besides this document, two expressions are written differently from `562186cb`, as clippy asks), 4304 s in all: F2 and F7 met.**

| Case | Values compared | That differ | Driver's figure by hand, MB | From the list, MB | Step by hand, ms | Ratio list/by hand | 95 % interval | Pairs |
|---|---|---|---|---|---|---|---|---|
| star on boxes | 74411696 | 0 | 4041 | 3664 | 236.34 | 1.0003 | 0.9994–1.0024 | 44 |
| star with a magnetic field on boxes | 79392224 | 0 | 4104 | 4104 | 282.58 | 1.0001 | 0.9997–1.0005 | 36 |
| star with a table and transport of neutrinos on boxes | 99493424 | 0 | 5375 | 5375 | 840.06 | 0.9878 | 0.9873–0.9882 | 16 |
| star on one grid | 68694048 | 0 | 3628 | 3628 | 177.92 | 1.0002 | 0.9999–1.0006 | 58 |
