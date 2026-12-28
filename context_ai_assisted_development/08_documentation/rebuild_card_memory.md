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

## The criteria

| | State |
|---|---|
| M1, no bit differs | met on the emulated card for the cases above; its golden runs pass, nothing recorded anew. RTX 4090 and RX 9070 XT: open |
| M2, the bytes fall by the calculated amounts | met on the emulated card, but for the placeholders above |
| M3, a step takes at most 1/0.98 of the time | open: needs both real cards |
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
