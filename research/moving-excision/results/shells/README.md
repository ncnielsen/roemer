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
