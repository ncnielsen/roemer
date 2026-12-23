# Stage S2: a comoving spherical shell overlapping the Cartesian grid

Plan, marks, stopping rules and predictions: `docs/plan_shells.md`, Section 6 (commit eddf45b, before the code). Code `src/shell.rs`,
runner `examples/shells.rs`, analysis `tools/shell_orders.py`, runs in `runs/`.

## Fixed after the plan, before the judged runs

- **The far error in tests without a Cartesian grid** (T1, T4) is the RMS error on the shell at or outside the radius that would be the cut
  (2.0M; 2.9M and 3.7M in the controls). The plan had not said what "outside 2.5M" means there.
- **Background derivatives** are analytic, and ∂_i(β^iP) is written as β^i∂_iP + (∂_iβ^i)P on both grids. Rounds 2a–2c differenced the product.
  So the Cartesian part differs in detail from theirs.
- **T0** uses radii above 1.8M on every grid. The first form (all but the first four layers) compared different regions on different grids, and
  gave order 2.9 for one quantity; corrected before any run was judged.
- **Trials seen before this was written:** V0 of T1, T2 and T3 on M/8, to 10M: finite, energy errors 2.3, 3.0 and 3.0 ×10⁻⁴.

## What a pass to 200M can hide, and V1's order: written before any V1 result on M/12

23 Dec 2026, 07:37. Known at this time: all V0 runs on M/8 except T4's other grids, T1 V0 on three grids, and of V1 only T3 on M/8 (stable to 200M).
The V1 runs on M/12 had been started on the 32-thread machine; none of their results had been seen.

Growth is measured as in `tools/shell_growth.py`: the RMS energy error over each swing (21M), and the growing part a, taken to add in
quadrature to the steady error E. One *crossing* is 10M, the light time across the box.

**V0, M/8.** T2 (at rest) grows at 0.046 per M, a factor 1.6 per crossing; T3 at about 0.041; T5a at 0.026 to 0.036, still rising. Traced back
to t = 0, T2's growing part starts at about 2.5×10⁻⁶.

**The shell alone grows too.** T1 V0 on M/8 passes its mark, but underneath it a part grows at about 0.015 per M (1.16 per crossing), to 8×10⁻⁶
at 200M against an error of 2.2×10⁻⁴. At that rate it would fail the mark by roughly 460M. On M/12 there is a smaller sign of the same (2×10⁻⁷
at 200M); on M/16 nothing above the noise. So the overlap makes the growth about three times faster, but it is not shown to be the only source.

**What V1 could still hide until 200M:**

| | growing part it could hide | rate, if it starts like V0's | per crossing |
|---|---|---|---|
| the mark alone (ratio ≤ 2), M/8 | 1.7 E = 4.3×10⁻⁴ | 0.026 per M | 1.29 |
| T3 V1 on M/8 as measured (the swings after 74M agree to 5×10⁻⁴, without a trend) | about 8×10⁻⁶ | 0.006 per M | 1.06 |
| M/12, the mark alone | 1.7 E | 0.026 per M | 1.29 |
| M/12, if the swings agree as well as on M/8 | about 0.03 E | 0.006 per M | 1.06 |

The M/12 rows assume that the growing part starts at the same fraction of E as on M/8 (0.01). That is a guess: a mode that starts smaller can
grow faster unseen. Starting from rounding (10⁻¹⁶), the mark alone would hide even 0.14 per M. Growth of 1.06 per crossing is still a factor
of about 300 in 1000M. So a pass to 200M does **not** show stability over a merger's length. Hence two diagnostic runs, outside the marks: T1 and T2 with V1 on M/8 to 1000M (and T1
with V0, which should fail there). T2 without growth to 1000M would lower the hidden rate to about 0.001 per M. If either V1 run grows, that is
reported beside the verdict, whatever the marks say.

**Can V1's order pass 3? Prediction: yes.** The dissipation is σh⁵/64 times a sixth derivative: an error of order 5 inside, and of order 4 next to the
inner edge, where it acts on ghosts extrapolated at order 5. With three times as much of it, T3's error on M/8 fell (energy error per swing 2.47×10⁻⁴ against V0's
lowest 2.97×10⁻⁴), so it is not the leading error there. Predicted for T3 V1, energy error: order 4.0–4.7 between M/8 and M/12 (error on M/12 (3.7–4.9)×10⁻⁵);
3.2–4.0 between M/12 and M/16; 3.0–3.8 between M/16 and M/24. Least squares and finest pair on M/12, 16, 24 both ≥ 3: 75 % [guess]; the risk is
the finest pair, since T1's fell from 4.6 to 3.5. T2, T3 and T5a stable to 200M on M/12 and finer: 85 % [guess]. No slow growth in the 1000M runs: 60 % [guess].

**T4.** The edge at 2.2M does not fail on M/8; the edge at 3.0M does. R4 asks for one failure, so it is met; both stay on record. The test is
therefore blind to an edge slightly too far out.

## Results so far (23 Dec 2026, 09:51): V1 passes everything run; the finest grids are still to come

**Not a pass yet.** Rule R5 needs M/12, M/16 and M/24 to 200M; M/16 and M/24 with V1 run on the 32-thread machine.
Judge them with `python3 tools/shell_orders.py 12,16,24` and `python3 tools/shell_growth.py results/shells/runs/t*_v1_n24.csv`.

Stable to 200M (ratio of the energy error's maxima, at most 2)? "–" means not run.

| Test | V0 M/8 | V0 M/12 | V0 M/16 | V1 M/8 | V1 M/12 | V2 M/8 |
|---|---|---|---|---|---|---|
| T1 shell alone, at rest | yes, 1.00 | yes, 1.00 | yes, 1.00 | yes, 1.00 | yes, 1.00 | – |
| T2 shell + Cartesian grid, at rest | **no, 65** | – | – | yes, 1.00 | yes, 0.99 | – |
| T3 the same, moving at up to 0.3 | **no, 25** | – | – | yes, 1.00 | yes, 1.00 | **no, 23** |
| T5 hole at rest, shell at 0.05 | **no, 6** | – | – | yes, 1.00 | yes, 1.00 | – |
| T4 control, edge at 2.2M | yes, 1.00 | yes, 1.00 | – | yes, 1.00 | yes, 1.00 | – |
| T4 control, edge at 3.0M | no, 107 | no, 43 | – | no, 50 | no, 38 | – |
| T5 control, shell at 0.3 past a hole at rest | no, blew up at 5M | – | – | no, at 5M | no, at 5M | – |

V1's errors (RMS over 100–200M) and its order between two grids only, which is not the mark:

| Test | energy error M/8, M/12 | order | far error M/8, M/12 | order |
|---|---|---|---|---|
| T1 | 1.71×10⁻⁴, 2.03×10⁻⁵ | 5.3 | 3.17×10⁻⁶, 5.65×10⁻⁷ | 4.3 |
| T2 | 2.35×10⁻⁴, 3.70×10⁻⁵ | 4.6 | 2.29×10⁻⁶, 3.24×10⁻⁷ | 4.8 |
| T3 | 2.47×10⁻⁴, 4.15×10⁻⁵ | 4.4 | 2.29×10⁻⁶, 3.24×10⁻⁷ | 4.8 |
| T5, 0.05 | 3.31×10⁻⁴, 6.05×10⁻⁵ | 4.2 | 2.89×10⁻⁶, 4.41×10⁻⁷ | 4.6 |
| T4 control, 2.2M | 5.44×10⁻⁴, 2.65×10⁻⁴ | 1.8 | 6.96×10⁻⁶, 2.35×10⁻⁶ | 2.7 |

T1 with V0, on three grids: energy order 3.5 (finest pair), 4.2 (least squares); far 6.5 and 5.1. T0 passed (order ≥ 3.5).

**Diagnostic runs to 1000M on M/8** (`long/`, outside the marks). T1 and T2 with V1: the energy error at the printed times agrees to six digits or better from
250M to 1000M; no growth is seen. T1 with V0 grows at 0.014 per M, passes twice its steady error at 461M and reaches 0.8 at 1000M. So the shell alone was
unstable with V0, and its pass at 200M hid that. A *moving* V1 run to 1000M has not been done.

**What cures it.** Three times the dissipation, and only that: V2's lower extrapolation order does not help. Why V0 grows was not analysed.

**The predictions.** T1 passes: right, but only by the length of the run. T2 and T3 stable: wrong for V0, right so far for V1. T3 V1 on M/12
(4.15×10⁻⁵ predicted (3.7–4.9)×10⁻⁵; order 4.4 predicted 4.0–4.7): right. T1 V0 failing near 460M: right. The control at 3.0M grows, the shell
at 0.3 blows up: right. The section above calls T4 blind to an edge slightly too far out. That was too hasty: at 2.2M the run is stable but its order is 1.8 from M/8 to
M/12, below the mark of 3, so the control does fail, by its order. The third grid decides.

**Not tested:** anything but a scalar field on a fixed, prescribed background; a hole whose shape or spin direction changes; a boosted (contracted) hole; speeds
above 0.3; two shells; a graphics card.

## Verdict on V1 (23 Dec 2026, 18:29): stable everywhere it must be, but one order mark missed; by the letter, S2 is not passed

All V1 runs are finished: M/8, 12, 16, 24. The plan names two sets of grids, M/8, 12, 16 and M/12, 16, 24. Each test is judged on both; no mark is moved. The mark:
stable (ratio ≤ 2), and order ≥ 3 for both errors, on the finest pair and by least squares. In the table: finest pair / least squares.

| Test | Role in the plan | Stable, four grids | Energy order, M/8–16 | Far order, M/8–16 | Energy order, M/12–24 | Far order, M/12–24 | Result |
|---|---|---|---|---|---|---|---|
| T1 shell alone, at rest | must pass | yes | **2.58** / 4.22 | 6.89 / 5.27 | 3.96 / 3.43 | 3.24 / 4.65 | **misses on M/8–16**, meets it on M/12–24 |
| T2 shell + grid, at rest | must pass | yes | 3.87 / 4.29 | 5.44 / 5.07 | 3.89 / 3.89 | 4.03 / 4.58 | passes |
| T3 moving at up to 0.3 | must pass | yes | 3.68 / 4.12 | 5.37 / 5.04 | 3.49 / 3.57 | 4.04 / 4.56 | passes, confirmed on the fine grids |
| T5 shell at 0.05 past a hole at rest | must pass | yes | 4.23 / 4.21 | 4.69 / 4.65 | 4.15 / 4.18 | 4.34 / 4.47 | passes |
| T4, edge at 2.2M | control; one of the two must fail | yes | 1.26 / 1.57 | 2.29 / 2.52 | 0.86 / 1.01 | 1.65 / 1.90 | fails by its order, as a control may |
| T4, edge at 3.0M | control; one of the two must fail | **no**: ratios 50, 38, 13, 4.2 | – | – | – | – | fails, as a control may |
| T5, shell at 0.3 past a hole at rest | control; must fail | **no**: blew up at 4–5M on all four | – | – | – | – | fails, as it must |

T0 passed; it is measured without dissipation, so it does not depend on the variant, and it does not test the dissipation term.

**What the controls mean.** In all three the inner edge lies where signals can enter the grid, and nothing prescribes them. They fail for that reason,
not because the method is poor. At 2.2M the entering signals are slow: the run stays steady but the error falls only at order 1. At 3.0M
a mode grows at 0.054 to 0.067 per M on every grid; finer grids only start it smaller, so refinement does not cure it. The shell swinging at 0.3 blows up no later on
finer grids. So the tests can tell good from bad (R4 is met).

**By the plan's rules.** R5 asks T1–T5 to meet their marks, and T3 to be confirmed on the fine grids. The second holds. The first does not, by one number: T1's
finest pair on M/8–16, 2.58. No stopping rule applies: R1 needs T1 to fail for V0 to V2, and V0 met T1's mark (on M/8–16, though it grew later); T2, T3 and R4 are met.
The plan does not say what follows then. **It is for the Author to decide.**

**About the miss.** T1's energy orders from pair to pair are 5.3, 2.6, 4.0, so the error does not fall evenly; M/16 looks too large beside its neighbours. From M/8 to M/16 the
order is 4.1, from M/12 to M/24 3.4. The cause is not known. A run on M/20 would show whether M/16 is the odd one.

**Growth.** T3 with V1, moving, to 1000M on M/8 (`long/`): the error per swing stays between 2.466 and 2.469×10⁻⁴, without a trend. A growing part that
started as V0's did could hide at most about 0.0014 per M. On M/16 and M/24 no growth is seen to 200M.

**Predictions.** Right: T3's order between M/12 and M/16 (3.68; predicted 3.2–4.0) and between M/16 and M/24 (3.49; 3.0–3.8); stability on the fine grids; no slow growth;
T3's error on M/16 (1.4×10⁻⁵) below the 1.0×10⁻⁴ of the best jagged cut. Not foreseen: T1's uneven order.

**What this does not show.** The equation is linear: a scalar field on a prescribed spacetime, not Einstein's equations. The hole is shifted to and fro, not
boosted (contracted), so in the shell's own frame the equation is the one at rest. One spin, 0.7. Speeds to 0.3. No wave zone: the box ends at 5M with a sponge, and no
waves were measured there. Not tested either: constraints, a hole that changes shape, two shells, a merger, a graphics card.

**Published methods at the point that missed.** T1 joins the six patches by interpolation and extrapolates at the inner edge; Thornburg does both in the same way, without
dissipation, and evolved a black hole for 900 to 1870 of its masses. Lehner et al., Diener et al. and Pazos et al. use penalty terms on touching blocks with one-sided
differences at the edges: neither interpolation nor extrapolation, with a proof of stability for linear first-order systems, but they need a first-order system.
As the cause of the uneven order is not known, it cannot be said that their way would cure it.

## T1 on M/20: what each outcome would mean, written before the run (23 Dec 2026, 18:31)

T1 with V1, one more grid, to 60M (the earlier ones were steady to four digits or better by then). The miss on M/8–16 stays a miss whatever this shows.

With the errors at hand, two grids could be the odd one. The energy errors on M/8, 16, 24 lie on a smooth line (orders 4.15 and 3.96), and then M/12 is *too small*
(2.0×10⁻⁵ against 3.2×10⁻⁵). Or M/12 and M/24 are taken as right (order 3.4), and then M/16 is *too large* (9.7×10⁻⁶ against 7.7×10⁻⁶).

| Energy error on M/20 | Meaning |
|---|---|
| 3.3 to 3.8×10⁻⁶ (the line M/12–24 gives 3.6) | M/16 is the odd grid |
| 3.8 to 4.3×10⁻⁶ (the line M/16–24 gives 4.0) | M/16 is not odd; M/12 is, by being too accurate. The 2.58 then comes from a lucky M/12 |
| above 4.3×10⁻⁶ or below 3.3×10⁻⁶ | the error scatters from grid to grid; no single odd grid, and an order from two neighbouring grids is not worth much |

The two lines differ by only 11 % at M/20, so a value near 3.8 would decide little. My guess: the middle row (50 %), the last (30 %), the first (20 %).

### Result (23 Dec 2026, 18:48): M/16 is the odd grid; the miss stands

M/20 gives an energy error of 3.54×10⁻⁶ (`extra/t1_v1_n20.csv`), in the first row of the table, which I had thought the least likely (20 %).

| T1, V1 | M/8 | M/12 | M/16 | M/20 | M/24 | the line M/12–24 at M/16, M/20 |
|---|---|---|---|---|---|---|
| energy error | 1.71×10⁻⁴ | 2.03×10⁻⁵ | **9.66×10⁻⁶** | 3.54×10⁻⁶ | 1.94×10⁻⁶ | 7.66×10⁻⁶, 3.59×10⁻⁶ |
| largest error on the shell | 4.15×10⁻⁵ | 7.90×10⁻⁶ | **5.15×10⁻⁶** | 1.47×10⁻⁶ | 8.26×10⁻⁷ | 3.09×10⁻⁶, 1.50×10⁻⁶ |
| far error | 3.17×10⁻⁶ | 5.65×10⁻⁷ | **7.80×10⁻⁸** | 4.48×10⁻⁸ | 2.10×10⁻⁸ | 1.44×10⁻⁷, 4.99×10⁻⁸ |

M/12, M/20 and M/24 lie on one line in all three measures, of order 3.3 to 3.4 for the first two and 4.8 for the far error. M/16 leaves it: 1.3 times too large in energy, 1.7 times
too large at its worst point, and 1.8 times too *small* far out. Orders from pair to pair, energy: 5.3, 2.6, 4.5, 3.3. V0 has the same bend in the largest error (order 1.3 from M/12 to M/16).

### Why M/16: on paper only, no cause proved

| Suspect | Finding | |
|---|---|---|
| Time step | T1 ends in a state that no longer changes. Runge–Kutta's resting state is where the right-hand side vanishes, whatever the step | ruled out |
| Points per patch edge | 16, 24, 32, 40, 48: all multiples of 8, the same symmetry; nothing sets 32 apart | no sign |
| Position of the interpolation points between patches | the error constant of the six-point rule follows h⁶ to 1 % on all grids, M/16 included (`tools/shell_oddgrid.py`) | ruled out as to size |
| Inner and outer edge | both lie exactly on a layer of points on every grid | ruled out |
| The way the energy is summed | whole points are counted at the horizon: factor 0.98, 0.99, 1.01, 1.00, 0.99 for a flat profile (`tools/shell_measure.py`); it moves the order 2.58 to at most 2.9. The largest error on the shell bends too, without any such sum | a small part |
| Dissipation | V0, with a third of it, bends at the same grid | not the main cause |
| **Where the horizon falls between the layers** | the horizon at the poles, 1.714M, lies 0.31, **0.97**, 0.63, 0.28, **0.94** of a spacing past a layer on M/8, 12, 16, 20, 24. The equation for the resting state changes its type at the horizon, so the error may depend on this. But M/20 differs from M/12 and M/24 here and still lies on their line | **open; speaks only weakly for itself** |

To test the last one: M/16 with the inner edge moved by a third of a spacing, about 10 minutes on the laptop. It was not run. For the marks of later stages it means: an order from two neighbouring grids can be off by one
although the method converges.

### T1 on M/16 with the shell moved by a third of a spacing: what each outcome means, written before the runs (23 Dec 2026, 18:49)

V1, to 60M. The whole shell moves, so that its thickness stays the same: *inwards* (inner edge 1.279M), which puts the horizon at the poles 0.96 of a spacing past a layer, as on M/12 and M/24; and *outwards* (1.321M; 0.29,
as on M/20). The second run is there because a moved edge is also a slightly different problem: if the errors change only because the edge lies deeper or less deep, the two runs should move them in opposite directions.

"On the line" means close to what M/12 and M/24 give for M/16; "as before" means close to M/16's own values.

| | On the line | As before |
|---|---|---|
| energy error | at most 8.4×10⁻⁶ (line 7.7) | at least 9.2×10⁻⁶ (was 9.7) |
| largest error on the shell | at most 3.7×10⁻⁶ (line 3.1) | at least 4.6×10⁻⁶ (was 5.1) |

| Outcome, both measures | Meaning |
|---|---|
| both runs on the line | the horizon's place between the layers makes M/16 odd: 0.63 is a bad place |
| inwards on the line, outwards not, or the reverse | the place of the layers or the depth of the edge matters; the two cannot be told apart |
| both as before | the horizon's place is ruled out; the oddness comes with 32 points per edge or something not thought of |
| anything else | undecided |

The way the energy is summed changes with the shift too, by about 2 % (factors 1.01, 0.99, 1.00): too little to matter here. My guess: both as before 45 %, undecided or one-sided 35 %, both on the line 20 %. The miss stays a miss in every case.

**Result (23 Dec 2026, 19:03): undecided by the table; the horizon's place is not supported as the cause.** Data in `extra/`.

| M/16 | horizon past a layer | energy error | largest error on the shell | far error |
|---|---|---|---|---|
| moved inwards | 0.96 | 8.55×10⁻⁶ (between the two limits) | 5.41×10⁻⁶ (as before) | 9.69×10⁻⁸ |
| not moved | 0.63 | 9.66×10⁻⁶ | 5.15×10⁻⁶ | 7.80×10⁻⁸ |
| moved outwards | 0.29 | 1.21×10⁻⁵ (as before or worse) | 4.64×10⁻⁶ (as before) | 1.17×10⁻⁷ |
| the line M/12–24 | | 7.66×10⁻⁶ | 3.09×10⁻⁶ | 1.44×10⁻⁷ |

- No run is on the line in both measures. Moved outwards the horizon lies as on M/20, which is on its line, yet the energy error moves *further* from the line.
- The two shifts move the energy error in opposite directions, and the largest error too. That fits an effect of how deep the edge lies better than one of the horizon's place.
- What is learnt: a shift of only 0.02M changes the energy error by −12 % and +26 %. So differences of this size between single grids say little about the method. M/16's largest error stays 1.5 to 1.75 times above the line in all three runs; that part
  remains unexplained.

I propose no more runs on this question. The miss stays a miss, its cause open.
