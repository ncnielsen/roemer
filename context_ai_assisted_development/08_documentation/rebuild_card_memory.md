# Less memory on the card for stars: what was measured (RW-14, steps 1 and 2)

Branch `rebuild/card-memory-0.17`, 28 December 2026. The plan with its criteria: [`plan_card_memory_0.17.md`](plan_card_memory_0.17.md).

## What changed

1. The stress-energy of a star is an array of its own, once per card. The kernels with the rates get it as an argument (`STRESS_GIVEN` in `gpu/src/z4c.cu`); the spacetime has 22 fields in every copy. This holds for a star on one grid, on a tree of boxes, with RAM expansion, and in blocks.
2. The boxes of a tree on one card share one set of Runge–Kutta arrays (`FBox::work`), which a box gets at the start of its step and gives back at its end.

The programs of other matter and of vacuum have the same text after the preprocessor. The copies of the failure ring have 22 fields as well.

## The emulated card

`gpu/examples/star_memory.py`, the program before this step against the one after it, small grids, four steps, every value that the next step depends on:

| Case | Values | That differ | Bytes given out, before | After | Fell by | Calculated |
|---|---|---|---|---|---|---|
| star on boxes | 3,656,496 | 0 | 175,584,688 | 130,323,568 | 45,261,120 | 45,261,312 |
| with a magnetic field | 3,880,320 | 0 | 198,558,440 | 152,016,152 | 46,542,288 | 46,542,528 |
| with a table and leakage | 4,106,928 | 0 | 201,034,216 | 155,496,664 | 45,537,552 | 45,537,792 |
| with a table and transported neutrinos | 4,707,504 | 0 | 277,461,024 | 231,923,472 | 45,537,552 | 45,537,792 |
| on a fixed spacetime | 1,731,518 | 0 | 65,716,660 | 64,334,388 | 1,382,272 | 1,382,400 |
| on one grid | 1,149,984 | 0 | 60,661,736 | 51,174,368 | 9,487,368 | 9,487,368 |
| transported neutrinos, every box in main memory, at most | 4,707,504 | 0 | 215,366,744 | 195,429,536 | 19,937,208 | – |

The differences of 128 to 240 bytes are the placeholders of one number (8 bytes) that stand where a box has no work array; the formula has never counted such placeholders.
With every box in main memory 2,216 MB instead of 2,702 are copied to the card and 1,220 instead of 1,430 back. At the end of a step the card then holds 3.2 MB more than before, the stress-energy; at most it holds less.

The table was measured on RW-14 alone (`95b15c71` against `8cb11842`). After the joins with the removal of the star's order by hand and with `9b7e081c` (`be13e32b`) every number in it is the same.

**Tests of the joined state `be13e32b`, 28 December 2026:** golden runs on the emulated card 30 and 23 passed; 37 tests of stars card against processor; the tests of stars in blocks, of the kernel programs, the printed equations and the reference points; the memory of a star in blocks with every cut. None failed. The run-file tests of stars were not run here: the first was stopped unfinished after about 40 minutes because it is too slow on this computer.

**After the join with `try/step20-0.17` (`000d86fe`):**

- The table above again, every value and every byte the same.
- The text of all programs without a star is that of `4fbb39c2` after the preprocessor, blanks apart: 43 of 43.
- The text of the programs with a star is that of `95b15c71` after the preprocessor, with and without the macro for AMD: what is measured on the real cards with that commit holds for the kernels of the joined state. Its order of operations is the list in both; the order by hand is gone.
- Tests on the emulated card, none failed: golden runs 23, the lower limit of χ 1, harmonic system, matter, point functions and printed equations 41, reference points and refusals 17, extensions in run files 6, memory 3. Not compiled with AMD's compiler, which this computer does not have.

## The criteria

| | State |
|---|---|
| M1, no bit differs | met on the emulated card for the cases above; its golden runs pass, nothing recorded anew. RX 9070 XT: met, 0 of 546 million values differ, seven cases. RTX 4090: met, 0 of 546 million, seven cases |
| M2, the bytes fall by the calculated amounts | met on the emulated card, but for the placeholders above |
| M3, a step takes at most 1/0.98 of the time | RX 9070 XT: met in all cases. RTX 4090: met in all cases, at most 1.0008 of the time |
| M4, `roemer check` tells the need | met on the emulated card. A star with a field, a table and transported neutrinos on three levels: 253,616,056 bytes held, 253,615,156 estimated; after a merger 262,980,884 and 262,980,072. The remainder is placeholders. The test for blocks on several cards passes |
| M5, RAM expansion | met for the case above: same bits, fewer bytes copied. At most 251.3 MB held where the plan with its table says 245.1 MB: one box is made on the card before it moves away, as before, and the test allows for one box's state |
| M6, nothing taken during a step | met: in a coarse step after every box has stepped once, no buffer is taken, and no box keeps work arrays (`work_arrays_go_from_box_to_box`). After a step that stopped at a lapse that is not finite, the run goes on from another state with the processor's bits |
| M7, other programs unchanged | met: the text of the changed kernel files `z4c.cu` and `block.cu` after the preprocessor is the same, blanks apart, in 80 combinations of kernel, blocks and number of the matter's fields; the function printed from the equations gets nothing new without a star |

The memory of `bns_g2_45km_n96s.toml` by `roemer check`: 24.79 GB of buffers at the start and 38.82 GB after the merger (before: 41.03 and 57.64), as calculated in the plan.

## The measurement on a real card

Two builds of one program take turns, both with their star on the card. OLD is `8cb11842` (branch `measure/before-card-memory-0.17`), NEW is `95b15c71` (branch `measure/card-memory-0.17`): RW-14 alone, so that nothing else is in the ratio. Each has a worktree and a target directory of its own. For AMD both builds get `--features hip`. Expected are 10 to 20 minutes after compiling, an estimate from the earlier comparison program.

```text
cargo build --release -p roemer-gpu --example star_memory        # in both worktrees
python3 gpu/examples/star_memory.py OLD_TARGET/release/examples/star_memory NEW_TARGET/release/examples/star_memory 20
```

**RTX 4090, 28 December 2026, 15:49, `8cb11842` against `95b15c71`: M1 and M3 met.** Memory is the driver's figure, in MB; the processor had other work, old and new steps in turn:

| Case | Memory, old and new | Step, new/old | 95 % interval | Pairs |
|---|---|---|---|---|
| star | 4490, 3362 | 0.8691 | 0.8685-0.8700 | 50 |
| magnetic field | 4928, 3733 | 0.8957 | 0.8941-0.8962 | 40 |
| leakage | 4758, 3597 | 0.9191 | 0.9180-0.9199 | 32 |
| transported neutrinos | 6201, 5039 | 0.9655 | 0.9648-0.9658 | 16 |
| fixed | 1382, 1348 | 1.0008 | 1.0003-1.0014 | 106 |
| one grid | 4454, 3930 | 0.8477 | 0.8467-0.8491 | 66 |
| RAM expansion | 1845, 1923 | 0.8839 | 0.8834-0.8840 | 16 |

**RX 9070 XT, 28 December 2026, 08:32, `8cb11842` against `95b15c71`: M1 and M3 met.** Memory is the driver's figure after four steps, in MB:

| Case | Values | That differ | Before | After | Fell by | Calculated | Step before, ms | Ratio new/old | 95 % interval | Pairs |
|---|---|---|---|---|---|---|---|---|---|---|
| star | 74,411,696 | 0 | 3,704 | 2,681 | 1,023 | 1,150 | 346.45 | 0.8491 | 0.8487–0.8499 | 32 |
| field | 79,392,224 | 0 | 4,184 | 3,107 | 1,077 | 1,196 | 434.85 | 0.8798 | 0.8790–0.8814 | 26 |
| leakage | 85,161,008 | 0 | 3,987 | 2,954 | 1,033 | 1,161 | 651.98 | 0.9201 | 0.9188–0.9205 | 18 |
| transport | 99,493,424 | 0 | 5,438 | 4,404 | 1,034 | 1,161 | 1297.14 | 0.9590 | 0.9580–0.9604 | 16 |
| fixed | 39,336,590 | 0 | 1,413 | 1,355 | 58 | 55 | 77.68 | 1.0007 | 1.0003–1.0013 | 130 |
| grid | 68,694,048 | 0 | 3,649 | 3,222 | 427 | 567 | 238.65 | 0.9294 | 0.9288–0.9299 | 44 |
| streamed | 99,493,424 | 0 | 975 | 1,153 | -178 | – | 1701.56 | 1.0170 | 1.0150–1.0176 | 16 |

With every box in main memory (`streamed`) 40,216 MB instead of 48,551 are copied to the card and 23,631 instead of 27,442 back, but after the steps the card holds 178 MB more:

- 47 MB of it are the stress-energy for the largest box, 81³ points of 11 numbers. It stays on the card between the steps. Before, it was part of the spacetime's arrays, which leave the card with their box.
- The other 131 MB are not in the arrays that the program asks for: on the emulated card the difference is the stress-energy and nothing else. The other cases show the same: where the spacetime evolves, the driver's figure fell by 119 to 140 MB less than calculated; on a fixed spacetime it did not. So the driver holds that much more for the new program, about the same in each case. Why is not known.

The numbers of RAM expansion in the guide still hold. They are the planner's, which counts the stress-energy as held on the card all the time, and the emulated card confirms its count (M4 and M5). The 131 MB are in none of them; they fit in the 1 GB that the planner leaves free.

## What the other four steps would bring

Calculated for the same run, each on top of those before it, GB of buffers:

| | At the start | After the merger |
|---|---|---|
| now | 24.8 | 38.8 |
| of the parent's states only what the child's edge reads | 17.3 | 31.7 |
| the sums of the fluxes only at the interface | 14.3 | 27.8 |
| the Runge–Kutta sum in place | 13.8 | 26.0 |
| the cells' metric calculated again instead of kept | 8.7 | 20.4 |

Only with all four would the run fit on a card of 24 GB after its merger. The last costs one more calculation of the cells' metric per box step; the others cost none.
