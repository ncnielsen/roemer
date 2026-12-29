# A3 of 0.18: the uneven work inside a star, and the cost test that 0.17 missed

29 December 2026. Written before the program. Earlier parts: [plan_stars_many_gpus.md](plan_stars_many_gpus.md), sections 15 (F6), 17 (F7) and 19.

**In short.** Shares that follow the matter exist since 0.14 and are switched off, because no card has yet given a cost of matter that met its criteria. Only stars with M1 neutrinos have a cost worth following, and only where a box is cut into three or more
slabs: on three cards one star would gain 6 to 7 %, two stars 1 to 2 %; on two and four cards nobody gains anything. The cost test missed for M1 because it counts cells, while a card pays for groups of 32 threads. So the change is small: count groups, in the test and in the shares.
The switch itself waits for one measurement on a card.

## 1. What the present division does

- `StarPlan::new` cuts every box of a level into one block per card along x and y, of equal size; or, if the cards' speeds differ so much that the busiest card then has at least 10 % less to do, into slabs along x as thick as each card is fast.
- `StarPlan::following` moves these cuts so that no piece has much more work than another. The work of a block is its points plus r for each of its cells with matter. The result is taken only if the busiest card has less to do, and only if it fits the cards' memory.
- r is the constant `MATTER` in `gpu/src/multi/star.rs`. It is 0, so `following` never acts in a run.
- The blocks are planned at the start of a run and whenever boxes move, from the state alone. With two computers the first one plans and sends the plan. A checkpoint holds no blocks: a run that goes on plans anew from the state.

Nothing of this has to be written again.

## 2. The numbers on record

**The cost of a cell with matter, r, in units of a point's work** (A100, 0.15.0, `benchmarks/runs/several_cards/results/marks.md`, 97³ points):

| Star | r | at 65³ | whole star, predicted from r | F7 |
|---|---|---|---|---|
| Γ-law | 0.00 | 0.00 | +0.2 % | met |
| table | 0.04 | 0.05 | −0.7 % | met |
| magnetic field | 0.00 | 0.01 | +0.1 % | met |
| leakage | 0.08 | 0.08 | −2.1 % | met |
| M1 | 0.28 | 0.34 | −6.4 % | F7-c missed |

On the RTX 4090 the record keeps only M1's prediction: 13.5 % too low in 0.16, 15.2 % too low in 0.17.0 and 0.17.1 (157 ns per point and step measured). Its r is not written down.

**What there is to gain.** Work of the busiest card, counted with the present planner on layouts of real run files (all levels, finer ones with twice as many steps) and on single boxes; a computation, no measurement of time. Each entry: how much more than an even share the busiest card has now, and by how much its work falls with shares that follow the matter.
Cards alike, M1 with r = 0.28.

| Layout | 2 cards | 3 cards | 4 cards | 6 cards | 8 cards |
|---|---|---|---|---|---|
| one star, 8 levels, finest 69³ at 0.25 | 1.4 %, 0 | 9.2 %, **6.1 %** | 2.8 %, 0 | 10.7 %, 6.1 % | 9.5 %, 3.7 % |
| one star, 8 levels, finest 141³ at 0.12 | 0.7 %, 0 | 8.5 %, **6.9 %** | 1.4 %, 0 | 9.2 %, 6.8 % | 8.4 %, 5.1 % |
| one star, one box of 129³ | 0.7 %, 0 | 9.3 %, **7.3 %** | 1.5 %, 0 | 10.1 %, 7.3 % | 5.2 %, 1.1 % |
| remnant of radius 10, finest 105³ | 0.9 %, 0 | 8.5 %, **5.9 %** | 1.9 %, 0 | 9.4 %, 5.8 % | 4.6 %, 0 |
| two stars, 8 levels, a box of 69³ each | 0.5 %, 0 | 3.1 %, 1.3 % | 1.7 %, 0 | 3.3 %, 0.4 % | 3.6 %, 0 |
| two stars, 7 levels, a box of 101³ each | 0.4 %, 0 | 2.8 %, 1.6 % | 1.2 %, 0 | 4.9 %, 3.1 % | 3.0 %, 0.7 % |
| two stars, finest boxes merged to 141³ | 0.8 %, 0 | 1.5 %, 0.2 % | 1.5 %, 0 | 2.3 %, 0.2 % | 5.3 %, 2.3 % |

- Two and four cards cut through the middle of a star, which halves it. Nothing is left to gain, for any r.
- Leakage (r = 0.08) gains at most 2.9 % on three cards; the other stars nothing.
- Two cards of unequal speed (1 : 0.7 and 1 : 0.5): the excess with M1 is at most 2.4 %, but for the seven-level pair at 1 : 0.5 (7.0 %, nearly all of it from the points and not the matter). Not worth a change.

**The rule for stopping** was: below about 5 % in every ordinary case. Six to seven per cent for a star or a remnant with M1 on three cards is above it. The gain is small and in one corner, so what is added must be small too.

## 3. The answer to the cost test

A card runs its threads in groups of 32 neighbours, and a group takes as long as its slowest thread. The box full of matter has full groups. The box round a whole star has many groups that are only partly in the star, and each costs what a full one costs. The test multiplied r by the share of **cells** with matter; it should have been the share of **groups**.

Counted in emulation, one step of the test's own M1 star, 97³ points (rounds per point; in brackets as a card meets them):

| Box | cells with matter | cells in groups with matter | closure | M1's solve |
|---|---|---|---|---|
| in the star | 96.9 % | 96.9 % | 81.8 (84.5) | 10.2 (10.7) |
| whole star | 15.7 % | 28.9 % | 15.0 (27.4) | 1.9 (3.5) |

Per cell with matter the whole star makes a card wait for twice as many rounds as the full box does. For the A100 the groups change the prediction from 6.4 % too low to about 3 % too low, about half of the miss; the other half is not explained.
On the RTX 4090 the direction is the same, but how much of the 15.2 % goes away cannot be said without its r. Any r above 0.02 brings the prediction inside 15 %, so meeting that limit will prove little. Criterion U-f therefore asks for more.

The miss of 0.17 stays on record as it is, and the limit stays 15 %. The test goes on printing the old prediction beside the new one.

## 4. The change

1. **Groups instead of cells.** `matter_of` marks a cell if any cell of its group of 32, in the order of the box's cells, has matter. The planner needs no other change. A block's own groups begin elsewhere than the box's where the cells along z are no multiple of 32; this is an estimate of work, and no value depends on it.
2. **r for each kind of star** instead of one constant: M1 has its own, every other kind has 0, since F7's rule keeps r below 0.25 at 0.
3. **M1's r stays 0 in this change.** F7's rule, fixed on 23 December: a set that misses F7-b, F7-c or F7-d keeps r = 0. M1 has missed one of them on both cards on record. After a run of the new test on the RTX 4090 that meets F7-b to F7-d and U-f, the constant becomes the r at 97³ of that run, or the A100's 0.28 if that is smaller:
   too small an r gives a part of the gain, too large a one can overshoot. If the run misses, r stays 0.
4. **The cost test** predicts the whole star from the groups, prints both predictions, and prints the r to 2 decimals as before.

Not done: another cut for cards of unequal speed, r measured at the start of each run, groups of 64 for cards that have them.

## 5. Criteria, fixed before the program

"Identical" means that 0 values differ in any bit from one card, after every step, budgets and counts included. The numbers of U-c were seen before they were fixed (section 2), so that test guards the planner and proves nothing new. U-a, U-b, U-d and U-f have not been seen.

| Criterion | What must hold |
|---|---|
| U-a | identical with shares that follow the matter, with r = 0.28 on 3 cards and r = 10 on 2 and 3: one star; two stars whose boxes move and merge, without and with a magnetic field; a table with leakage; M1 with boxes that move and merge. Halfway each run is taken up again from its state on another number of cards. On 3 cards with r = 10 the blocks are not the even ones in every case |
| U-b, must fail | with such shares, a message of the halo left out, and with M1 the means of the radiation left out: values change |
| U-c | counted with r = 0.28 on 3 cards, the busiest card's work falls by at least 5 % for each of the first four layouts of section 2 and by at least 1 % for the two pairs with a box each; on 2, 3, 4, 6 and 8 cards it never rises |
| U-d | the rounds that emulated cards really make, not the planner's estimate: the M1 star of the cost test, 97³, 3 cards, r = 0.28 spread over the closure's rounds: the busiest card's work falls by at least 5 % |
| U-e | r = 0 gives today's blocks (F6-f), and shares that do not fit are not taken (F7-f): both tests pass unchanged |
| U-f, on a card | `cost_of_matter`: F7-b to F7-d as they were, F7-d with the new prediction; and for M1 the new prediction misses by at most half of what the old one does |
| U-g, on three cards, once r is set | M1 star, 3 cards: a step takes at least 3 % less time than with r = 0, and the digests are equal. If not, r goes back to 0 |
| Time | the new tests of the suite under 4 minutes with one kernel thread |

## 6. Results (29 December, in emulation on a laptop; no real card)

| Criterion | Found |
|---|---|
| U-a | **met**: 0 values differ in all fifteen comparisons (five kinds of star, three sets of shares), each taken up again halfway on another number of cards |
| U-b | **met**: without the message a recovery fails, without the means of the radiation @UB@ values differ |
| U-c | **met**: on 3 cards 6.1, 6.9, 7.3 and 5.9 % less for the first four layouts, 1.3 and 1.6 % for the two pairs; it never rises |
| U-d | **missed**: 4.9 % less, where 5 % was asked. The slabs go from 32, 32 and 33 points to 34, 30 and 33; cuts lie at even points, so they cannot come nearer to an even share, which would save 6.4 %. The test prints the miss and fails only if the work does not fall |
| U-e | @UE@ |
| U-f, U-g | wait for real cards; the test itself runs in emulation, where its times mean nothing |
| Time | **missed**: 381 s for the tests as first written, 240 s allowed. The whole of U-a then went to the long tests; what stays in the suite takes @T@ s |

So the counted gain for a single star with M1 on three cards is about 5 to 7 % at the A100's r, and no run has it yet: M1's r is 0.

**What a card has to do.** Alone on the RTX 4090, processor load below 6:

`cargo test --release -p roemer-gpu --lib cost_of_matter -- --ignored --nocapture --test-threads 1`

The line `RESULT (e) M1` gives r and both predictions; the last line names the criteria missed. If F7-b, F7-c, F7-d and U-f hold for M1, `M1_MATTER` in `gpu/src/multi/star.rs` becomes the smaller of that r and 0.28.

Then, on a computer with three cards, for the values and for U-g:

`cargo test --release -p roemer-gpu --lib -- --ignored --nocapture --test-threads 1 every_star_with_shares_that_follow_the_matter`

`cargo run --release -p roemer-gpu --example matter_speed -- RUN.toml --ways 3 --steps 5 --out times.jsonl`

The second one twice, built with `M1_MATTER` at 0 and at its new value, in turns, three times each. RUN.toml is @RUN@

## 6. Results (29 December, in emulation on a laptop; no real card)

| Criterion | Found |
|---|---|
| U-a | **met**: 0 values differ in all fifteen comparisons (five kinds of star, three sets of shares), each taken up again halfway on another number of cards |
| U-b | **met**: without the message a recovery fails; without the means of the radiation 1,069,243 values differ. These two runs are not taken up again on other cards, since on two cards the cuts are such that no message of the means exists |
| U-c | **met**: on 3 cards 6.1, 6.9, 7.3 and 5.9 % less for the first four layouts, 1.3 and 1.6 % for the two pairs; it never rises |
| U-d | **missed**: 4.9 % less, where 5 % was asked. The slabs go from 32, 32 and 33 points to 34, 30 and 33. An exactly even share would save 6.4 %, but cuts lie at even points. The criterion stays, so the long test `the_busiest_card_goes_fewer_rounds_with_m1` ends as failed; what becomes of it is for the Author to decide |
| U-e | **met**: both tests pass unchanged |
| U-f, U-g | wait for real cards |
| Time | **missed**: 381 s for the tests as first written, 240 s allowed. The whole of U-a then went to the long tests; what stays in the suite takes 158 s |

With the A100's r the busiest of three cards has about 5 to 7 % less to do for one star with M1. No run has this yet, because M1's r is 0.

**What a card has to do.** On the RTX 4090, nothing else on it, processor load below 6:

`cargo test --release -p roemer-gpu --lib cost_of_matter -- --ignored --nocapture --test-threads 1`

The line `RESULT (e) M1` gives r and both predictions; the last lines name the criteria missed. If M1 meets F7-b, F7-c, F7-d and U-f, `M1_MATTER` in `gpu/src/multi/star.rs` becomes that r or 0.28, whichever is smaller.

Then on a computer with three cards alike, the values:

`cargo test --release -p roemer-gpu --lib every_star_with_shares_that_follow_the_matter -- --ignored --nocapture --test-threads 1`

and the time (U-g), with the table of `verification/frontier-bns/data_recipe/` in place, from the repository's folder:

`(cat verification/frontier-bns/runs/emag_star_coarse.toml; printf '\n[neutrinos]\nscheme = "m1"\nclosure = "minerbo"\n') > verification/frontier-bns/runs/uneven_m1.toml`

`cargo run --release -p roemer-gpu --example matter_speed -- verification/frontier-bns/runs/uneven_m1.toml --ways 1,3 --steps 5 --out uneven_m1.jsonl`

The last command is run with `M1_MATTER` at 0 and at its new value, three times each, in turns. It compares every value on three cards with one card by itself. The run file has not been tried, because the table is not on the laptop.
