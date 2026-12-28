# Several cards and two computers carry out the same list; positions as whole numbers (RW-6c, RW-7)

Step 4 of [`plan_rebuild_0.17.md`](plan_rebuild_0.17.md). Written on 27 December 2026 from reading the code; **no program yet**. The criteria in sections 4 and 7 are fixed with this text.
It builds on [`rebuild_step_list.md`](rebuild_step_list.md) (processor) and [`rebuild_step_list_card.md`](rebuild_step_list_card.md) (one card). Nothing of RW-6c is merged before one card has met its criteria on both real cards, or the Author has decided on what was missed there.

# Part A: several cards (RW-6c)

## 1. What is there today

- `BlockedTree` (`gpu/src/multi/tree.rs`) steps **all boxes of a level together**, cut into blocks. Its order is written by hand in `advance`, a second time with a clock in `multi/parts.rs`, and for the periodic box a third time in `BlockedPeriodic::step`. A star's order (`multi/star.rs`) is a fourth; it belongs to RW-6d.
- Around the scheme lies a second order, that of the copies: halos are sent, the inner points computed meanwhile, the halos received, the rest computed. The parents' states travel to the children's patches while the parents compute.
  What the children give back may still be on its way when the parents begin their next step; points that read it wait, and halos sent too early are mended.
- That this second order is right is shown by planted faults: `LeftOut` has 49 kinds, and the code that skips or misplaces a copy sits in the program that everybody runs.
- Two computers run the same step on the same whole plan, each its own blocks (`Order::Step`).

## 2. What is built

1. **The scheme's list, by level.** The plan of `solver/src/mesh/step.rs` for a chain, one "box" per level, is exactly the order of `BlockedTree`: `Plan::new` with one entry per level. Nothing is added to it.
2. **The copies' list, made from it.** A function without cards or fields turns that list into the list for blocks. It keeps every operation of the scheme in its order and puts the copies between them:

   | Operation | Today |
   |---|---|
   | `Send` halos of level l, stage k (and fill those from the same card) | `send_halos` |
   | `Stage` of the inner points, of those that wait for restricted points, of the border | `stage(.., border, missing, ..)` |
   | `Receive` halos | `receive_halos` |
   | `Patches` of the parents' state before last, before and after the step: sent, received, or two buffers exchanged | `gather`, `fetch_patches` |
   | `Restrict` sent, `Restricted` received | `restrict`, `fetch_restricted` |
   | `Mend` the halos sent too early | `mend_halos` |

   What it needs to know is given to it as plain facts: whether a level restricts across cards, whether the patches still hold the state before last (not after a move), whether the parents' halos serve as a source. The list is made again when a fact changes.
3. **A checker for it.** It goes through the list with books for every place a value can be: the own points, the halos from the same card and from others, the patches, the restricted points, and each room of the mail. For each it knows the time and stage. It refuses
   a stage that reads a halo or a restricted point that has not come, a band from a patch of the wrong time, mail overwritten before it is fetched, and a copy sent but never received.
4. **One executor** for `BlockedTree` and one for `BlockedPeriodic` (one level, its halos also across the faces): a `match` over the operations that calls today's functions with today's kernels. The clock of `multi/parts.rs` stands around the operations.
5. **Two computers** go through the same list, each its own blocks. `Order::Step` and the tags on the cable stay as they are.

**What goes, behind the measurement:** `BlockedTree::advance`, the recursion in `multi/parts.rs`, the loop in `BlockedPeriodic::step`, and from the program that everybody runs the faults that are only a missing or misplaced operation:
`BorderEarly`, `RestrictedEarly`, `Mending`, `PatchesStay`, `Halos`, `PatchAfter`, `EarlyRestriction`. They become changes of the list in the tests.

**What stays:** the faults below the list, which concern the waiting of one queue for another (`Message`, `PackEvent`, `CopyEvent`, `MailInUse`, `Arrival`, `ArrivalIn`), moving boxes (`Brick`, `NewLayer`, `KeptHistory`), what a copy or kernel takes (`MatterHalos`, `PatchesExchanged`, `Wrapped`, `LapseFirst`, `FarPrimitives`), and all those of stars.

## 3. Not part of it

Stars and their fluxes (RW-6d); new systems on several cards (the generalized harmonic system and scalar Gauss-Bonnet gravity have no blocks today: a new feature, though the list prepares it); the planner's model of the time; how boxes are cut; the kernels; the protocol on the cable; the low-storage scheme and RAM expansion.
The program will hardly become shorter: the loops that go are about 100 lines, and the checker is new. The gain is that the order of the copies is checked for any layout before a run, without a card.

## 4. Criteria for RW-6c

| | Question | Criterion |
|---|---|---|
| M1 | Same results? | 0 values differ in any bit between the order by hand and the list, on the emulated cards with 1, 2, 3, 4 and 8 cards: a tree with two chains that move and merge, nested boxes, one grid, matter in the grid, a periodic box, a universe with radiation; the earlier values too. The same against one card. Two computers (two programs on this one, joined by a socket) give the same bits |
| M2 | The scheme is the same list | with the copies taken out, the list for blocks equals the scheme's list, operation by operation, in every layout of M4 |
| M3 | The recorded results | golden runs on several emulated cards and on two computers pass, nothing recorded anew; a pulled cable, a stopped computer and a message with a wrong byte end the run as today |
| M4 | The checker | the lists of at least 1000 layouts drawn at random (levels, boxes, cuts, 1 to 8 cards) are accepted. In at least five small ones every operation is removed, doubled, exchanged with each later one, and given another level, stage or state. Every such fault that changes a value, or stops the executor, is found: 0 missed. Emulated halos and patches are NaN until they are filled, so that a value read too early shows |
| M5 | Speed | whole steps, both orders in turns on the same blocks, the median of at least 15 pairs of ratios list/by hand at most 1.02: a binary's tree and one large grid, in blocks on the RTX 4090 alone, in blocks on the RX 9070 XT alone, and on both computers together over the cable. If the 95 % interval contains 1.02 the case is measured longer once, then the median decides |
| M6 | Speed on two cards in one computer | the same criterion. It needs a rented computer (question 1 below). Without it the result is told as not measured |
| M7 | Memory | the bytes of the program's own arrays are not more, on any card, in any case of M1, counted by the emulated cards. On real cards the driver's figure is told beside it, without a verdict: it was seen to differ from the arrays by 50 to 262 MB |
| M8 | Size | lines before and after are told as they are, tests and the measuring program apart |

If M1, M2, M3, M4 or M7 fails, it is not merged. If M5 or M6 fails, today's order stays and the Author decides.

# Part B: positions as whole numbers (RW-7)

## 5. What was found: the review's promise does not hold as written

The review says that every result keeps its bits when a box's place is stored as a whole number and its position computed from it. That is so only for spacings with few binary digits.
Today a position is added up move by move. For 12,000 random moves per case the added-up position was compared with `centre + number · spacing`:

| Coarsest spacing | Positions that differ | At most |
|---|---|---|
| 1, 1.5, 2, 2.5 | 0 of 12,000 | 0 |
| 0.1, 0.4, 0.8, 4/3 | 82 to 85 % | 4·10⁻¹⁵ |
| 1, the centre at 0.3 | 82 % | 2·10⁻¹⁶ |

The last digits of a position enter the weights of the bands, new layers and spheres, so results would change by rounding. Of the 216 run files and other settings in the repository that name a spacing, 68 have one with many binary digits, such as 0.1, 0.8 or 3.2; those among them whose boxes move are affected. By rule 1 of the rebuild a step changes the structure or a result, never both. So there are two pieces:

## 6. The two pieces

**RW-7a, structure only (in this step).** Each box gets its place in whole cells of its parent's level, counted from the centre of the coarsest box. All **decisions** use it: whether a box fits its parent, whether two boxes overlap, which points coincide (restriction, merging, kept points), whether a box of a saved state is the same box.
The position as a number with digits stays beside it, computed exactly as today, and is used only where a length is needed. One function changes both, so that they cannot part; a test compares them after every move, merge and regrid.
- Covers `RefinedTree`, `Refined`, `GhTree`, the adaptive boxes, the fluid's cells, `BoxAt` on several cards, `restrict_offset` and `Cube::merged`.
- The format of checkpoints stays: the whole numbers are worked out when one is read, and a position that is not on the parent's points is refused with its value.
- What a box follows stays as it is: a hole's position is no whole number.
- **One change that is meant:** boxes that lie exactly at the smallest allowed margin are refused at random today when the coarsest box reaches 30,000 or farther (67 of 400), since the tolerance is a fixed 10⁻¹². They are accepted then. No run that starts today is affected.

**RW-7b, a result (not in this step).** The position is computed from the whole number, and the added-up one goes. It is the cleaner end, but changes results by rounding for spacings such as 0.8, needs new references for the regression runs, and thus the Author's decision (question 2).

## 7. Criteria for RW-7a

| | Question | Criterion |
|---|---|---|
| P1 | Same results? | 0 values and 0 bits of a position differ from the program before, in runs with moving, merging and regridded boxes at the coarsest spacings 1, 0.8, 0.4 and 4/3, for all systems with trees, on the processor and on emulated cards; checkpoints the same byte for byte, and each program continues the other's |
| P2 | Same decisions? | for at least 100,000 pairs of boxes drawn at random within a half-width of 10,000 (among them boxes exactly at the margin and exactly touching) the old and the new answers to "fits", "overlaps" and "coincides" are the same: 0 differ |
| P3 | Far out | boxes exactly at the margin with half-widths up to 1,000,000: 0 refused; one cell farther out: all refused |
| P4 | Planted faults | a whole number changed by one, or a position moved without its number, is noticed by the test that compares them |
| P5 | The recorded results | golden runs, identities, old checkpoints and the emulated cards pass, nothing recorded anew |
| P6 | Tolerances | no comparison of box positions with a tolerance or with `==` between numbers with digits is left in `mesh/`, `gh/tree.rs`, `hydro/fluid_tree.rs` and `gpu/src/multi/`; what is left is listed with its reason |

Speed is not measured: these decisions are made when boxes move, not in the kernels.

# Order of work, and what is open

## 8. Order

1. RW-7a first, in its own branch and commit series. It is independent of the measurement on real cards, and the list for blocks can then use whole numbers for what coincides.
2. The list for blocks, its checker and M2, M4: no card needed, not even an emulated one.
3. The executors beside the order by hand, M1, M3, M7 on emulated cards.
4. One measuring program for M5 and M6: both orders in turns, values, times, bytes. It also steps with a second computer. For that the order sent over the cable needs a sign which way to step, only until the old way goes.
5. The removal, prepared as a commit of its own, merged when M5 is met.

## 8a. What a rented computer with two cards must show (M6)

Written on 27 December 2026, before any such run. One command, on the commit to be merged and nothing else running:

```sh
cargo run --release -p numerical-relativity-gpu --example step_list_cards -- cards=2     # cards=2,4 where there are four
```

It measures the boxes of a binary, one grid of 193³ points and a universe with radiation of 160³ points, each with both orders in turns on the same blocks.

| | It answers | Criterion |
|---|---|---|
| Bits (M1) | after four steps, the boxes moved after the second, how many values differ between the two orders | 0 in every case |
| Speed (M6) | the median ratio list/by hand of whole steps from at least 16 pairs, its 95 % interval | at most 1.02 in every case. If the interval contains 1.02 the program itself goes on three times as long, once; then the median decides |
| Copies | the messages, bytes and seconds of a step's copies between the cards, both ways, each waited for; how the cards copy (directly or through the processor's memory) | the same messages and bytes both ways. The seconds are told, without a criterion |
| Bytes (M7) | the program's own arrays on each card, both ways | not more from the list |
| Driver's figure | the memory that the driver counts on each card, both ways | told, without a criterion |

- **How long:** 20 to 80 s of timing for each case and number of cards, so 1 to 4 minutes with two cards and 2 to 8 with two and four, besides building and setting up. The rental is ended when the program has ended.
  **As measured on 27 December:** 17 minutes with two and four cards. The estimate left out setting up, comparing the values and measuring the cards; plan 20 minutes.
- **Stop early:** if a value differs in the first case, nothing else on that computer matters; the output is kept and the rental ended.
- **If two cards of the kind wanted are not to be had:** any two equal cards will do, since the question is a ratio on the same cards.
- The same program answers M5: `cards=1` on each of our two cards, and `cards=1 computers=ADDRESS:PORT` with `roemer assist --again` of the same commit on the other computer.

## 9. Questions to the Author

1. **Two cards in one computer (M6):** may a computer with two cards be rented for this measurement? Without it the copies between two cards of one computer are tested for their bits (emulated) but not for their speed.
2. **RW-7b:** shall positions later be computed from the whole numbers, which changes results by rounding (positions by at most 4·10⁻¹⁵ in the trial above) and needs new references? Recommended: yes, together with another change that needs new references anyway, not alone.

Neither stops the work: RW-7a and the parts 2 and 3 above need no answer.
