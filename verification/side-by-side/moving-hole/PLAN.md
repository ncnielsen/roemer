# A moving black hole, cut out of the grid, in SpECTRE and in Roemer: plan and criteria, before any run

30 December 2026, second version (decisions D109 and D121). Nothing has been run for this in either code. The first version ran SpECTRE alone, in two gauges. **The Author has decided: both codes run the hole in the harmonic gauge.** The set with the damped harmonic gauge is dropped for now.
Row "A moving black hole, cut out of the grid" of the generalized-harmonic area: in the gauge of the start data our run at a tenth of the speed of light stops at 39M on a spacing of 0.2M and at 15M on 0.1M.

**1. Question.** A hole is cut out of the grid and moves for 50M. In the *same* gauge, from the *same* start: does it stand in SpECTRE, and does it stand in Roemer? No cause is named here.
*Why another gauge than the row's:* SpECTRE's moving Kerr–Schild solution holds at t = 0 only, so it cannot carry the start's gauge source along with the hole, as ours does. The harmonic gauge (source zero) both can do.

**2. The codes.** SpECTRE v2026.11.17 (be70623a), MIT licence, `EvolveGhSingleBlackHole`, the program built for the [spinning hole](../spinning-hole/PLAN.md). Roemer with the key `[gauge] fit_start`, which another helper writes by [its own plan](https://github.com/ncnielsen/roemer/blob/next/harmonic-start-0.19/verification/harmonic-start-0.19/PLAN.md). The Roemer runs begin only when that plan's criteria are met; its commit is written down here.

**3. The common problem**

| | Both codes |
|---|---|
| start | Kerr–Schild hole, mass 1, no spin, at the origin; speed 0, 0.02, 0.05 or 0.1 along x |
| gauge | harmonic, H = 0; the time derivatives of lapse and shift are set at the start so that the gauge condition holds |
| equations | generalized harmonic, γ₀ = 1 everywhere |
| outer edge | 89.6M: nothing from there reaches the hole before the end |
| cut-out | a sphere that follows the horizon's centre and size |
| end | judged at 50M |

**4. What cannot be matched**

| | Roemer | SpECTRE | What it can do |
|---|---|---|---|
| method, grid | finite differences of order 4; six nested cubes of 85 or 113 points a side, spacing **1/15 or 1/20 M** at the hole (0.0667, 0.05) | 6 shells of 24 elements, the innermost cut in two, **7³ or 9³ points** an element | the main difference |
| cut-out | points appear and vanish; time derivatives copied outwards; radius 0.6 of the horizon's | the grid itself moves and shrinks; no condition imposed; starts at 0.75 of the horizon's radius | the second main difference |
| γ₁, γ₂ | do not exist: the equations are of second order in space | −1; 0.001 plus a Gaussian of height 1 and width 11.3M (its example's) | act on constraints that ours does not have |
| dissipation | 0.5, as in the row; with the shift term | none; a filter on the highest modes | not matched |
| outer condition | outgoing-wave rule | its constraint-preserving condition | cannot reach the hole in time |
| step | 0.27M and 0.2M on the coarsest cube, halved from cube to cube; Runge–Kutta 4 | adaptive, tolerance 10⁻⁸; Adams–Moulton 4 | small |
| constraint measured | the gauge constraint within the smallest cube, outside r = 2M | the same constraint, in the two innermost shells | only ratios in time are judged |

**5. What is known, and a warning.** Ours: the row's results, in the other gauge. Neither code has been seen in this one.
**In this gauge the horizon first shrinks to a fifth of its size.** The start is not at rest in harmonic coordinates. The coordinates obey the wave equation on the exact hole, so their course can be computed without any simulation (`tools/coordinates.py`, hole at rest; half the spacing changes the radius by less than 10⁻³):

| time | 0 | 4M | 8M | 11.5M | 15M | 20M | 25M | 30M | 40M | 50M |
|---|---|---|---|---|---|---|---|---|---|---|
| radius of the horizon | 2.00 | 1.29 | 0.60 | **0.41** | 0.55 | 0.98 | 1.22 | 1.11 | 0.94 | 1.02 |

The area stays the same; only the coordinates move. It ends near 1M, the horizon's radius in harmonic coordinates. What follows for the runs:
- The row's spacings (0.4, 0.2, 0.1M) would leave one to four points in the horizon's radius. So **the spacings are 1/15 and 1/20 M**: 6 and 8 points at the smallest, and 2.5 and 3.3 between the horizon and the cut-out. That is still few.
- The hole at rest is therefore a hard test itself, and **the gate may well fail in Roemer.** That would say nothing about motion.
- A better start exists: *the hole in harmonic coordinates from the beginning.* It is at rest there, and stays harmonic when it is given a speed, so nothing shrinks and the exact solution is known at all times. SpECTRE has this hole at rest (`HarmonicSchwarzschild`) but takes no speed for it; Roemer does not have it. It is not part of this plan. If the gate fails, it is what we propose to the Author next.

**6. The gate.** (a) All inputs are accepted: `run.sh check-spectre` and `run.sh check-roemer`. The SpECTRE inputs are put together from two of its shipped files and have not met the program yet; a correction of a setting is noted here and is not a result. (b) The hole **at rest** stands (section 8) on both grids, in each code. Otherwise there is **no answer**.

**7. The runs** (`tools/inputs.py` writes all 16 input files, `tools/run.sh` runs them): speeds 0, 0.1, 0.05, 0.02 on the coarse grid, then on the fine one, in each code. The two codes can run at the same time on different machines.

**8. Criteria, the same for both codes** (`tools/judge.py`, tested on made-up data in both formats by `test_judge.py`). A run **stands** if it meets all three:

| | Criterion | Reason |
|---|---|---|
| stable | finite values to 50M | the row's own criterion |
| quiet | gauge constraint near the hole: mean over 40M to 50M at most twice the mean over 25M to 35M | after 25M the size of the hole has nearly settled |
| still there | the horizon is found between 40M and 50M, its irreducible mass within 5 % of 1 | a hole that is lost, or fed by errors, does not count. 5 %: there are only 6 points in its radius at the smallest |

A code **stands** if all its runs stand, on both grids; it **fails** if the hole at rest stands and any moving one does not.

| SpECTRE | Roemer | It means |
|---|---|---|
| stands | fails | The miss is ours: the same start in the same gauge can be evolved. Next: where and when ours first goes wrong, in a plan of its own. |
| stands | stands | In this gauge both can do it. The row stays failed for the gauge of the start data. A new row may say "passed in the harmonic gauge", with the old failure told in it. |
| fails | fails | No evidence of a fault that only ours has. The row stays failed; the Author decides whether its criterion asks for more than codes of this kind give with this start. |
| fails | stands | Ours needs no repair in this gauge; the new row as above. It is no proof that SpECTRE is wrong: its settings here are ours to answer for. |
| the hole at rest does not stand in one of them | | **No answer.** See the last point of section 5. |

Reported, not judged: how much smaller the late constraint is on the finer grid; each speed by itself; whether a code fails on the coarse grid only (then a third grid would tell).
*Not concluded:* which of the differences in section 4 is responsible, or anything about the row's own gauge.

**9. Stopping rules, time, prediction.** If the hole at rest fails on the coarse grid in one code, that code still runs it on the fine grid, and nothing else until the Author has seen it. (`run.sh` does not know this rule: whoever runs it places the file STOP.) Six hours a run at most. No criterion moves after the first run.

| | Coarse run | Fine run | All eight | Memory |
|---|---|---|---|---|
| SpECTRE | 3 to 9 core-hours | 10 to 31 | **50 to 160 core-hours**: 4 to 13 hours on 12 cores | below 10 GB |
| Roemer | about 15 minutes of an RTX 4090 | about 45 | **4 to 8 card-hours** | about 5 and 12 GB on the card |

*What it rests on.* SpECTRE: 2.5 and 8.8 s per M were measured for five shells at rest on 12 threads. Here seven layers of elements give a factor 1.4; the moving grid, horizon searches, control and the shorter steps while the hole is small are a *guessed* factor 5 to 15. Roemer: 9.4 million point updates a second were measured in the long run of the spinning hole on the RTX 4090; the runs need 7.5 and 24 thousand million. The upper end is for the horizon search at every step, which is a guess. Memory: seven copies of 24 numbers a point. An RTX 5080 (16 GB) should hold the fine run.
*Prediction:* no answer, because the hole at rest fails in Roemer (45 %) or in SpECTRE too (15 %); SpECTRE stands and Roemer fails (30 %); both stand (7 %); the rest (3 %).
