# Buffer points around refined boxes: a plan

1 January 2027, before any code for it; the order of the steps, the saved states and part C were settled the same day, before any run. An option, off unless it is asked for; no run without it changes.

**1 January 2027, 14:25: `join_buffer` is dropped**, before any run of the experiment below. A measurement made elsewhere showed that buffer points at the joins would not explain the difference between two results for which they were wanted. `join_uncopied` and `join_refill` stay, with part A for these two. What follows about buffer points is the plan as it was; steps 2 to 7, parts B and C and the criteria C2 to C4 fall away with them.
A quick test of the unfinished code had by then run on the two waves of part A, each on its coarsest grid. The largest errors at the join with `join_buffer = 12` alone were 0.94 and 0.83 times today's for the scalar wave at t = 3 (`join_order` 4 and 6), and 0.94 and 0.98 times for the quadrupole wave at t = 1. That is no measurement by the criteria, which ask for the finest grid. The same test also ran the two other keys, on the same coarsest grids, before their measurement: `join_uncopied = 0` alone gave 1.64 and 1.60 times today's for the scalar wave at t = 3, and 0.76 and 0.98 times for the quadrupole wave at t = 1; `join_refill` alone (`join_order = 6`) changed neither in the first four digits.

**Part A for the two keys** (written before its runs on finer grids): today's join with `join_order` 4 and 6; `join_uncopied = 0` alone; `join_refill` alone with `join_order = 6`; both together. Both waves, their grids and times as in part A below, and criterion C1 for each key and for both, whose limit stays our own. No key becomes the default from part A alone.

**Why.** Roemer fills the edge of a refined box after every stage of a Runge–Kutta step, with the parent's values at that stage's time. The stages themselves would give slightly other values. With second derivatives in space this can cost an order ([Schnetter, Hawley and Hawke 2004](https://arxiv.org/abs/gr-qc/0310042), Sec. II C, App. A), and at fourth order it can leave growing modes ([Lehner, Liebling and Reula 2005](https://arxiv.org/abs/gr-qc/0510111)). Their cure: fill a wider edge once, and let the stages use it up.

**The rival.** The parent's four stages also give its solution between its steps, and from it stage values for the three edge points we have ([McCorquodale and Colella 2011](https://doi.org/10.2140/camcos.2011.6.1), Sec. 3.1; [Mongwane 2015](https://arxiv.org/abs/1504.07609)). The boxes need not grow. If buffer points help, this is tried before several cards get any work.

## What Roemer does now

Z4c, CCZ4 and BSSN differ only in the rates at a point (`solver/src/spacetime/z4c_rates.rs:284`). Points are counted from 0 at the face.

| | Processor (`solver/src`) | One card (`gpu/src`) |
|---|---|---|
| the edge is filled after each of four stages | `mesh/step.rs:171–176` | the same list, `step.rs:48` |
| edge: points 0 to 2; 4 or 6 parent points per axis, a parabola in time (a line after a start or a move) | `mesh/nested.rs:125` | `refine_tree.rs:351`, `refine.cu:65` |
| rates from point 3 inwards | `spacetime/z4c_grid.rs:837` | `lib.rs:1191`, `z4c.cu:523` |
| copied to the parent: every second point from 6 inwards; the edge is not filled again | `mesh/nested.rs:158` | `refine_tree.rs:366`, `refine.cu:82` |

Several cards: `multi/tree.rs:744` (edge) and `:762` (stage), `multi/between.rs:64` (copy).

## The option: three keys in `[evolution]`, each usable alone

| Key | Values | Meaning |
|---|---|---|
| `join_buffer` | **0**, 12 | points used up in a step: 4 stages × 3, the reach of the one-sided shift terms and of the dissipation by sixth differences |
| `join_refill` | **false**, true | fill the edge once more when the parent has taken the values of its boxes |
| `join_uncopied` | 0, **1**, … 8 | layers of the parent inside the box's own part that keep their own values |

- **Size.** `points` keeps its meaning. The program adds 10 points at every face of a refined box, so that 13 are filled: the 12, and one that keeps every second point on a parent's point.
- **Filled** at the end of each of the box's steps, where the next one starts: halfway through the parent's step by the parabola in time, at its end from the parent's new values. Never between stages.
- **Evolved** in the four stages: from points 4, 7, 10 and 13 inwards. The last is the box's own part, the same points as today.
- **Copied** from point 14 + 2 × `join_uncopied`; without buffer points from 4 + 2 × `join_uncopied`.
- **`join_refill` is not always felt.** With 4 points per axis the edge of a single box reads a copied point only if `join_uncopied = 0`, with `join_order = 6` also if it is 1. A setting without effect is refused; alone, the key is tested with `join_order = 6`.
- **Room.** A box needs 9 parent cells to its parent's faces (10 with `join_order = 6`), today 4 (5).
- **Refused** where `join_order = 6` is (one level, fluids, `"gh"`, `scalar_gauss_bonnet`); moving boxes until step 6, several cards until step 7.

## What it touches

| Box as written → stored | 65 → 85 | 97 → 117 | 129 → 149 |
|---|---|---|---|
| Points stored, memory | 2.24 × | 1.75 × | 1.54 × |
| On one card, five copies of 22 fields | 0.24 → 0.54 GB | 0.80 → 1.41 GB | 1.89 → 2.91 GB |
| Points computed in a step, shrinking | 1.58 × | 1.34 × | 1.25 × |
| The same, whole box at every stage | 2.40 × | 1.81 × | 1.57 × |
| Edge points filled in a step | 1.48 × | 1.33 × | 1.27 × |

These are counts, the same for processor and cards; times are to be measured.

- **Moving and merging** are decided with the boxes as written, so they happen when they do today; then all 13 points are filled from the parent.
- **Several cards:** the region computed depends on the stage, the parent's patches are thicker, and blocks at a face have little work in late stages. The planner must count this.
- **Saved states** hold the boxes as written, as today, and with `join_buffer` the values of the added points in a section of their own. A saved state without that section, such as an old one, still loads: the added points are then filled from the parent. A resumed run needs the same keys; a branch may change all three.
- **`roemer check`:** memory, room and refusals; no advice before something is measured. **Output** shows the box as written. **Guide:** the section on joins and the table of keys.

## Steps, smallest first

1. `join_uncopied` and `join_refill`, which need no larger boxes: processor, one card, keys, `roemer check`, saved states, guide. *Tests:* B1, refusals, a resumed run ends in the bits of the straight one, the card has the processor's bits.
2. `join_buffer = 12` for boxes at rest, one in another: processor and one card, whole box at every stage, with keys and saved states as in step 1. Moving, merging and adaptive boxes, several cards and generalized harmonic runs are refused. *Tests:* those of step 1, B3, and NaN in the used-up points never reaches the box's own part. Then **parts A, B and C**. Work goes on only if C1 to C3 are met.
3. Shrinking stages on both. *Tests:* B2, C4.
4. The rival on the processor, judged by part A.
5. The regular tests: order at the join for a wave, error of the stationary hole.
6. Moving, merging and adaptive boxes. *Test:* `scalar_wave_tree.rs`, moving.
7. Several cards. *Test:* the bits of one card.

## The first experiment

**A. Waves with known solutions, processor.** The scalar wave of `solver/tests/scalar_wave_tree.rs` at refinements 2, 4 and 6, and the quadrupole wave of `join_order_wave.rs` in Z4c at spacings 0.4, 0.2 and 0.133.
Both waves start with the parents' states one step before the start, so that no step has a straight line in time. The scalar wave is judged at t = 3, the quadrupole wave at t = 3 and 5, by the larger error; the scalar wave by u, the quadrupole wave by the metric, over the largest |h_ij| there. The code is `solver/tests/join_edges_waves.rs`.
**B. One hole at rest, one card.** Mass 1, 8 boxes, 65 and 97 points, to 50M, twice: a puncture with a collapsed lapse, whose gauge wave crosses the joins; and the slice of `verification/stationary-trumpet`. The slice hardly changes in time, so it can show harm but hardly a gain.
**C. Our long spinning-hole problem, one card**, after the two waves: today's join, each key alone, and all three together, with `join_order` 4 and 6, in BSSN, on nine nested boxes of 65 points, with saved states. It is judged by criteria that are kept in another file.
**Runs of A and B:** today's join with `join_order` 4 and 6; `join_buffer = 12` alone; `join_uncopied = 0` alone; `join_refill` alone (order 6); all three; and, except for the scalar wave, a **control**: today's join with boxes of 20 points more, the same memory spent on larger boxes.

## Criteria

"At the join": the outer six points that a box computes itself without buffer points (3 to 8 from the face of the box as written) and the parent's six outside it. Each run is compared with today's of the same `join_order`. Half of today's error, in C1 and C2, is our own limit: no paper gives one for these problems.

| | Criterion | If missed |
|---|---|---|
| B1 | keys off: the whole suite and the regression runs give the same bits | repair |
| B2 | shrinking stages and whole boxes give the same bits in the box's own part | repair |
| B3 | data of degree 3 (5 with `join_order = 6`) in space and 2 in time are filled to 10⁻¹² | repair |
| C1 | part A, both waves: the largest error at the join on the finest grid is at most **half** of today's, and its order between the two finest grids at least 3 | the work ends |
| C2 | part B, puncture, 97 points: the rms of the Hamiltonian constraint at the joins outside the horizon, mean over 10M to 50M, is at most **half** of today's and below the control's | to the Author; no work on moving boxes or several cards |
| C3 | part B, slice: the largest error of γ̃_xx from the horizon to 100M is at most 1.1 times today's at both sizes, its order at least 3 | the work ends |
| C4 | one card: a step takes at most 1.8, 1.5, 1.4 times as long for 65, 97, 129 points | to the Author |

If one key alone meets C1 to C3, only that key is built. If the rival's errors in part A are at most 1.2 times those of the buffer points, it goes on in their place. If the work ends, the result is written down, nothing is merged, and no wider buffers are tried.

Known beforehand: the slice's error today is 0.0024 % at 65 points, its order 4.1 (`stationary-trumpet/results/0.16.1`). Nothing with the option has been seen.

## Work and time (estimates)

- **The assistant:** steps 1 and 2 two hours, 3 to 5 one, 6 and 7 two and a half, mostly compiling and testing.
- **Computer:** part A about three hours on six cores. Part B about five hours on one card: the slice took 187 and 743 s before, whole boxes cost 2.4 and 1.8 times that.
- **A second run in the generalized harmonic formulation:** not yet. It has second derivatives too and could gain, but its joins are separate code (`spacetime/gh/tree.rs:370`); decide after C1 and C2.
