# Sixth order with an excised hole, on refined boxes and on graphics cards

1 January 2027, 08:50, before any code for it. It follows [the trial on one periodic grid](PLAN.md). The order of work is the order of the questions: does a black hole gain anything, do the joins between boxes keep the gain, and only then cards. Each answer can end the work.

## What limits the order today

| Where | Today | For a hole at rest | What sixth order needs |
|---|---|---|---|
| Inside the grid | differences of fourth order, 3 points of reach | limits | done: differences reach 3 points, dissipation 4 |
| Cut-out, `scheme = "copy"` (the default) | points without a full stencil take the time derivatives of a point farther out | does not limit: the exact derivatives are zero, so what is copied is only the error of the differences. For a moving hole it is wrong at first order in the spacing | nothing of higher order, but a thicker layer: a point is copied unless all points it reads are evolved, also the corners of the mixed differences |
| Cut-out, `scheme = "one_sided"` | one-sided differences of fourth order, which grow on these slices | would limit | refused by name; no new formulas |
| Refilled points inside the cut-out | cubic extrapolation | not read by any evolved point | nothing |
| Shift term, needed at 0.1M and finer | sixth difference, an error of fourth order | limits | a new term with the eighth difference (below), 4 points of reach |
| Joins, in space | 4 points per axis, fourth order | limits | 6 points per axis. The other formulations have them (`join_order = 6`); they are to be used for these boxes too |
| Joins, in time | quadratic, third order | does not limit: the values stand still | nothing for a hole at rest. For waves it stays, and is measured |
| Runge–Kutta steps | fourth order | does not limit | nothing |
| Outer edge | radiative, fourth-order one-sided, or values that stay fixed | no limit with fixed values, the default for a hole at rest | the radiative edge is refused by name |

**The shift term at sixth order.** With s = sin²(kh/2), the square of the first difference is 4s(1 − s)(1 + 2s/3 + 8s²/15)²/h² and the second difference 4s(1 + s/3 + 8s²/45)/h². Subtracting 17/720 (β^i)² times the eighth difference, over h², from ∂_t²u turns the second difference that multiplies β^iβ^i into 4s(1 + s/3 + 8s²/45 − 68s³/45)/h². The square of the first is then larger by 4s · (32/225) s³(1 − s)(5 + 2s)/h², which is never negative. So the frequencies stay real at every wavelength, as with the present term at fourth order. The added error is of sixth order. (Own derivation, checked with exact fractions.)

**Ghost points: four** on every face in place of three, for the dissipation and the shift term.
- *Memory:* for the same evolved region a box needs two points more per axis, in practice four, because its number must be 1 more than a multiple of 4. That is 20 % more for 65 points, 10 % for 129. With the same number of points the evolved region is 10 % smaller for 65 and 5 % for 129. The number of fields does not change.
- *Time:* 1.29 times per step on the same number of evolved points, measured without a cut-out.

**The copied layer gets thicker.** Around a sphere of 1.5M it reaches these radii (counted point by point, for one place of the hole between the points):

| Spacing | 0.2M | 0.1M | M/15 | 0.05M |
|---|---|---|---|---|
| fourth order | 2.09M | 1.79M | 1.70M | 1.65M |
| sixth order | **2.33M** | 1.91M | 1.78M | 1.71M |

The layer must end inside the horizon at 2M. So sixth order needs 0.1M or finer there, or a smaller sphere, and 0.2M is not judged below.

## Gate 0: the differences alone, no new library code

Exact data of a Schwarzschild hole in Kerr–Schild coordinates, its centre between the points, put on a grid of today's code with fourth and with sixth order. The right-hand side should be zero; what it gives is the error that feeds a run. Points whose stencil leaves the grid or meets the sphere of 1.5M do not count. Dissipation 0.5, no shift term in either. Spacings 0.1M, M/15 and 0.05M; root mean square over ∂_t of g_ab and Q_ab in the shells 2M–2.5M and 2.5M–3M.

## Gate A: one cube with a cut-out

The same hole at rest, on one cube of half-width 4M, the outer band exact, the sphere of 1.5M, copied time derivatives, the shift term of each order, dissipation 0.5, γ₀ = 1/M, time step a quarter of the spacing, to t = 10M. Spacings 0.1M and M/15, and 0.05M only after the gate is passed. Nothing else differs between the orders. The error is the root mean square of g_ab minus the exact metric over the ten components in each shell; what counts is its largest value from t = 5M on.

**Gain at equal computing time.** The work grows as h⁻⁴. If a step with the option takes c times as long, sixth order can afford a spacing c^(1/4) times as large, and

gain = E₄(h) / (E₆(h) · c^(p/4)),

with p the order of E₆ measured between the two spacings, and c the median of 12 pairs of steps on the cube of 0.1M. For gate 0, c = 1.29. With c = 1.29 and p = 6 the last factor is 1.47.

## Gate B: joined boxes

- **Hole:** three levels of 65 points, 0.1M at the hole, the coarsest band fixed, to t = 20M; differences of order 4 and 6 with joins of order 4 and 6, four runs. Then 4/4 and 6/6 again with 97 points and M/15. Shells 2M–2.5M and 2.5M–3M on the finest box, 3.5M–6M across the join, each point on the finest box that evolves it.
- **Wave:** the exact gauge wave, A = 0.1, through the same kind of boxes with the exact solution in the outermost band, 32 and 64 points a wavelength on the coarsest level, 10 crossings. This one moves, so the interpolation in time counts.

## Criteria

| | Criterion | Reason |
|---|---|---|
| G0 | gain from the right-hand sides at 0.1M at least **3** in both shells | a factor of 3 in error is what fourth order buys with 3 times the computing time (error h⁴, work h⁴). Less does not pay for a fourth ghost point and a second set of card programs |
| A1 | gain of the run at 0.1M at least **3** in both shells | the same, with the cut-out, the shift term and the errors that gather |
| A2 | order of E₆ from 0.1M to M/15 at least 5 in both shells | otherwise something of lower order is left, and the gain would shrink on finer grids |
| A3 | sixth order at 0.1M to t = 100M: finite, and \|C\| outside 2M from t = 10M on never more than 1.5 times its largest value before | the limit of the present long test; an unstable option is worth nothing |
| A4 | at 0.05M: gain at least 3 and order from M/15 at least 5 | confirms on the finest grid before boxes get work |
| B1 | hole, 6/6 against 4/4: gain at 0.1M at least 3 in all three shells | the joins must keep what the cut-out kept |
| B2 | hole, 6/6: order of the error from 0.1M to M/15 at least 5 in all three shells | joins of sixth order |
| B3 | wave: the error with 6/6 is at no output larger than with 4/4 | joins in time stay of third order; they must do no harm. The gain is reported, not asked for |
| C1 | option off: the same bits in every test of the suite, and in six run files with the program before and after | nobody's run may change |
| C2 | straight and resumed runs, and runs on 1 and 4 threads: same bits | as every option |
| C3 | processor and card: same bits, one NVIDIA and one AMD card | as every option |
| C4 | cost of a step on a real card, three levels of 129 points, at least 10 pairs: at most 2.0 | S7's limit. More goes to the Author with the numbers |

**Stopping rule.** G0, A1, A2, A3, A4, B1 and B2 are gates, in this order. The first one missed ends the work: the option stays for periodic boxes, the code for holes is not joined, and the result is written down with its numbers. No other radius, dissipation, shell, time or spacing is tried afterwards to save it. B3 missed: the option goes on for holes at rest only, and run files with waves refuse it.

## Steps of the code

| | Step | Its tests |
|---|---|---|
| 1 | Gate 0: an example program, nothing in the library | fourth and sixth order on a sine give the orders of S2 |
| 2 | One cube: a band of 4 and a mask of its own for the option (the present availability code counts to 3 and stays as it is), the copied layer, the shift term | the term's symbol at every wavelength on a sine; no point with its own time derivatives reads an excised one; `one_sided`, a radiative edge and a layer that leaves the horizon refused by name; C1 |
| 3 | **Gate A** | A1 to A4 |
| 4 | Boxes: joins with 6 points, a band of 4, moving boxes, room between a box and its parent | joins exact for polynomials of degree 5; a box without room refused; C1 |
| 5 | **Gate B** | B1 to B3 |
| 6 | Run-file key `[evolution] difference_order = 6` for `formulation = "gh"`, 4 by default, with `join_order` for these boxes. In the checkpoint's identity: a missing key means 4, a resume with another order is refused, a branch may change it. Refusals by name: other formulations, scalar–Gauss–Bonnet, fluids, spin and velocity of the hole, one-sided differences, a radiative edge, and the layer beyond the horizon | each refusal; C2; key list, guide and changelog |
| 7 | Cards, last: difference, shift, dissipation, band and join programs, emulated first | C3 on the emulated card, then on real ones; C4 |

A spinning hole stays refused until it has a run of its own against the exact solution. Moving holes stay refused: there the copied time derivatives are the error, and no order of the differences changes that.

## A second run in the Z4c formulation: not yet

It makes sense, but it is other work. Z4c has its own equations on the grid, one-sided differences along the shift, and punctures, where the fields are not smooth and the order falls. [Husa et al. 2008](https://arxiv.org/abs/0706.0740) put sixth-order differences into a moving-puncture code to lower the phase error of binaries, so a gain is likely (only the abstract was read). If A1 is met, the stationary trumpet of `verification/stationary-trumpet` is the first test for it: a hole at rest in Z4c with an exact solution. It gets its own plan. If A1 is missed, the smoothest case has gained nothing, and the question goes to the Author.

## Predictions

| | |
|---|---|
| G0 | met 85 %; gain between 4 and 20 |
| A1, A2 | met 70 %; c between 1.3 and 1.6 |
| A3 | met 75 %: the shift term is new |
| B1, B2 | met 65 % after A; 6/4 (sixth order inside, fourth at the joins) gains less than 3 across the join |
| B3 | met 85 %; gain of the wave below 3, because of the joins in time |
| C4 | 1.3 to 1.8 |

## Time

Computing, from 2 µs a point and stage on one core of the laptop (measured roughly; other processors differ), on six cores:

| | Core hours | Six cores |
|---|---|---|
| Gate 0 | under 0.1 | minutes |
| A1, A2 | 7 | about 1 h 10 min |
| A3 | 6 | 1 h |
| A4 | 17 | about 3 h |
| Gate B | 15 | about 2 h 30 min |
| Suites and comparisons for C1 and C2 | not estimated; the suite's own time, twice | |
| C3 and C4 on real cards | | under 1 h a card |

If gate 0 fails, all ends after minutes; if A1 or A2 fails, after little more than an hour of runs.

Working time of the helper, without the runs above: writing takes minutes in every step. Building and the short tests decide: about 20 minutes for step 1, an hour for step 2, an hour for step 4, an hour for step 6 and two hours for step 7, on a laptop that is not busy.

Clean room as in the trial: equations, papers and Roemer's own source only.

## Results

**Gate 0, 1 January 2027, 08:49: G0 met.** `cargo run --release -p roemer-core --example sixth_order_hole gate0`, program 6da25681, 5 seconds on four threads. The criteria above are unchanged.

| Shell | Spacing | fourth order | sixth order | gain at 0.1M at equal computing time (at least 3) |
|---|---|---|---|---|
| 2M to 2.5M | 0.1M | 5.00·10⁻⁶ | 1.49·10⁻⁷ | **22.8** |
| | M/15 | 9.92·10⁻⁷ | 1.31·10⁻⁸ | |
| | 0.05M | 3.14·10⁻⁷ | 2.33·10⁻⁹ | |
| 2.5M to 3M | 0.1M | 1.05·10⁻⁶ | 2.04·10⁻⁸ | **35.0** |
| | M/15 | 2.07·10⁻⁷ | 1.78·10⁻⁹ | |
| | 0.05M | 6.55·10⁻⁸ | 3.17·10⁻¹⁰ | |

Orders: 3.99 to 4.00 and 6.00 to 6.01. The gain is above the predicted 4 to 20. The check on a sine that the program prints first left out a division by the number of points in that version and showed orders one too low (2.995 and 4.992); with the division they are 3.995 and 5.992, as in S2. The numbers of the hole do not use it.

**Gate A, first part, 1 January 2027, 13:21: A1 and A2 met.** `gate_a.sh a1`, evolved to t = 10M with the cut-out, the shift term and everything that gathers; the criteria above are unchanged (`results/gate_a1_a2.txt`).

| Shell | Spacing | fourth order | sixth order | gain at 0.1M at equal computing time (at least 3) | order of sixth (at least 5) |
|---|---|---|---|---|---|
| 2M to 2.5M | 0.1M | 2.70·10⁻⁶ | 6.48·10⁻⁸ | **34.2** | **6.22** |
| | M/15 | 5.49·10⁻⁷ | 5.21·10⁻⁹ | | |
| 2.5M to 3M | 0.1M | 9.05·10⁻⁷ | 1.47·10⁻⁸ | **50.9** | **6.06** |
| | M/15 | 1.82·10⁻⁷ | 1.25·10⁻⁹ | | |

Fourth order shows 3.93 and 3.96. The long run of A3 began at 13:21, and A4 follows if it is met.

**A3 met, 1 January 2027, 16:33.** Sixth order at 0.1M ran to t = 100M and stayed finite. Outside 2M |C| was at most 1.77·10⁻⁷ before 10M and 1.73·10⁻⁷ from then on: 0.98 times, where 1.5 is allowed. A4, the finest grid, runs.

**Film (D40): none for the gates.** They measure errors and orders, which a graph shows and a film would not. The runs with nested boxes get one if they are made.

**A4 met, 2 January 2027, 04:38: gate A is passed.** At 0.05M and t = 10M, error against the exact hole:

| Shell | Fourth order | Sixth order | Gain (3 asked) | Order from M/15 (5 asked) |
|---|---|---|---|---|
| 2M to 2.5M | 1.73·10⁻⁷ | 9.2·10⁻¹⁰ | **155** | **6.02** |
| 2.5M to 3M | 5.81·10⁻⁸ | 2.2·10⁻¹⁰ | **218** | **6.05** |

The gain is at equal computing time, as in A1; on the same grid the errors are 188 and 264 times smaller. Step 4, the boxes, begins.

**Step 4, 2 January 2027: the boxes.** `GhTree::set_join_order` and `GhTree::set_sixth_order`, each on its own; the joins are those of `join_order` (`mesh::join::JoinOrder`). Run files do not have the option for this formulation yet (step 6).

- *Joins:* with 6 points exact for degree 5, in the band of 3 and of 4, within a step and where a box has moved to; degree 6 is missed. On a smooth function the orders are 4.4 and 4.2 with 4 points, 6.4 and 6.3 with 6.
- *Room:* a box must lie 4 cells inside its parent with 4 points and a band of 3, one more with 6 points and one more with the band of 4. Without that room the setting and the move are refused, and the tree keeps what it had.
- *C1, in part:* six run files with the program before (bf67b563) and after: the same bits in every output and every checkpoint. They are `gh_gauge_wave`, `gh_hole`, `gh_harmonic_hole` and `sgb_hole` of the run-file tests, a moving hole in harmonic coordinates, and a puncture with `join_order = 6`. The suite is still to be run.
- *Speed:* the first measurement gave a step with 6/6 about 5 times the time of one with 4/4, nearly all of it in the joins. Their sums now take all fields side by side, in the same order, so that no bit changes; 6/6 takes about 1.8 times the time of 4/4 on a busy laptop. This was done before any run of gate B.

**How gate B is run.** Written on 2 January 2027, 04:50, before any run of it. It fills in what the plan leaves open; no criterion is changed. Program `sixth_order_hole boxes` and `wave`, script `gate_b.sh`.

- *Hole:* the settings of gate A. The boxes reach to 12.8M, 6.4M and 3.2M, with 65 points at 0.1M and 97 at M/15. As in gate A, the largest error from t = 5M on counts, now to 20M. Each point counts once, on the finest box that evolves it.
- *Computing time:* c is measured again, on these boxes: a step with 6/6 over one with 4/4, the median of 12 pairs. The joins with 6 points cost more than the cube of gate A shows.
- *Coarser boxes:* there the copied layer reaches beyond 2M. These points take the values of the finer box after every step, and a run in which that is not so is refused.
- *Wave:* three boxes with widths of 1, 1/2 and 1/4 of the wave's length, 33 or 65 points each, γ₀ = 1, dissipation 0.1, time step a quarter of the spacing. The error is the root mean square of g_ab at each of the 10 crossings, over all points, each on the finest box that evolves it. B3 is judged at both resolutions.
- *Ended early:* a run that does not stay finite misses its criterion.

B3 is run only if B1 and B2 are met.

**Step 6, 2 January 2027: the run file, prepared before gate B is decided.** On a branch of its own, feat/sixth-order-runfile-0.20, which is joined only if gate B is met. `[evolution] difference_order` and `join_order`, both 4 by default, for `formulation = "gh"` on the processor.

- *C2 met:* a hole at rest on two boxes, the same with the joins alone, and a hole on one level. Each ends in the same bits straight, stopped and resumed, and on 1 and 4 threads (`solver/tests/difference_order_runs.rs`).
- *C1, in part:* the six run files of step 4 once more, with the same program before (bf67b563): the same bits in every output and every saved state. What differs is the list of settings, which names the new keys. The suite is still to be run.
- *Identity:* a checkpoint without a key counts as 4. A resume with another value is refused, a branch may change it, and a branch without the room is refused.
- *Refused by name:* all that step 6 lists. Also the edge `constraint_preserving`, which came after this plan: its own differences next to the edge are made for fourth order inside, and the two have not been worked out together. And a graphics card, until step 7.
- *Warned of, not refused:* `difference_order = 6` with `join_order = 4` on several levels, and a `[gauge]` that leaves the coordinates of the hole's data.
- *After B3 was missed:* both keys are refused for everything but a hole at rest without spin (below).
- *Before it is joined:* gate B's numbers go into the guide, which says that the gain on refined boxes is not measured yet.

**Gate B, the hole on boxes: B1 and B2 met. Judged 2 January 2027, 07:39.** Largest errors from t = 5M to 20M; program 176ddcf1; a step of 6/6 costs 1.51 times a step of 4/4 (1.45 to 1.57 in 12 pairs).

| Shell | 4/4 at 0.1M | 6/6 at 0.1M | 6/6 at M/15 | Order, 6/6 (at least 5) | Gain at equal computing time (at least 3) |
|---|---|---|---|---|---|
| 2 to 2.5M | 3.96e-5 | 1.97e-7 | 2.33e-8 | **5.27** | **116** |
| 2.5 to 3M | 2.77e-5 | 1.43e-7 | 1.65e-8 | **5.32** | **112** |
| 3.5 to 6M, across a join | 9.16e-6 | 1.12e-7 | 1.13e-8 | **5.66** | **46** |

- **Both parts are needed:** differences or joins of sixth order alone (6/4, 4/6) leave the error between 2.5e-5 and 2.8e-5 in the first shell, and 6/4 is even a little worse than 4/4 across the join (1.03e-5).
- The prediction was "met 65 %".
- **B3, the gauge wave through boxes,** runs after the full suite of 176ddcf1 on the same computer.


**Gate B, the wave through boxes: B3 missed. Judged 2 January 2027, 11:07.** With 64 points a wavelength the error with 6/6 is larger than with 4/4 at crossing 6:

| Crossing | 4/4 | 6/6 | 6/6 against 4/4 |
|---|---|---|---|
| 1 to 5 | | | 1.5 to 3.1 times smaller |
| 6 | 1.26076e-6 | 1.28670e-6 | **2 % larger** |

The criterion allows no output with a larger error, so this one decides. Nothing is tuned or tried to save it.

**The rest of the runs, for the record** (they ended on 2 January 2027, 12:21). The error with 4/4 over the error with 6/6; below 1 the sixth order is worse:

| Crossing | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| 32 points | 3.50 | 3.37 | 2.38 | 1.99 | 1.94 | 2.00 | 2.28 | 2.79 | 3.65 | 5.51 |
| 64 points | 2.13 | 2.86 | 3.14 | 2.23 | 1.52 | **0.98** | **0.76** | 1.13 | 2.29 | 4.42 |

So it is missed at two outputs of twenty, by 2 % and 32 %, both with 64 points.

**What follows: the stopping rule is followed as written.** The option goes on for holes at rest only, and run files with waves refuse it, on one level as on refined boxes. Run files take `difference_order = 6` and `join_order = 6`, each by itself too, for a hole at rest without spin and for nothing else. The library keeps the option for periodic boxes, where the trial tested it.

**Step 7, 2 January 2027: cards, emulated.** The kernels of sixth order are a file of their own, `gpu/src/gh_sixth.cu`, which a run gets only with one of the options: the differences, the shift term and the dissipation in `gh_rhs6`, the joins with 6 points in `gh_band6`. Run files take both keys with `[device] kind = "gpu"` for the same hole as on the processor.

- *C3 met on the emulated card:* the processor's bits in every value. On one grid: a gauge wave, waves in every direction on a periodic box, and a hole with and without the shift term and the dissipation (test GH5). On three boxes, one of which moves between the steps: differences, joins and both (GH6). From run files on one level and on two: straight, stopped on the processor and resumed on the card, and the other way round, with every row of the output (`gpu/tests/run_files_on_both_devices.rs`, `gh_run_file_of_sixth_order`).
- *For AMD cards* the program compiles (gfx1201), with every function inlined and a stack of known size.
- *C1, in part:* the tests GH1 to GH4, those of the other systems on these grids, and the run files without the keys give the processor's bits as before. The suite is still to be run.
- *C3 met on an NVIDIA card* (RTX 4090, 2 January 2027): every value of the saved state equal to the processor's, also when a run begins on one and goes on on the other. The half of C3 on an AMD card is still to be run.
- *C4 met:* a step with sixth order costs 1.123 times one with fourth order (1.121 to 1.124, 12 pairs, three levels of 129 points, RTX 4090; at most 2.0 allowed). `cards.sh` does both on the computer it is started on, C4 with `gpu/examples/gh_sixth_speed.rs`.
- *Refused by name, as before step 7:* several cards, blocks and two computers, which no generalized harmonic run has; and everything that the processor refuses. In the library, the other systems on these grids (scalar–Gauss–Bonnet and the vector field on a fixed hole) have no programs of sixth order and refuse such a grid on a card.
