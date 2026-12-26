# How the metric reaches the fluid: plan

Written 26 December 2026, before the option exists and before any run. It is a *candidate improvement*
(`context_ai_assisted_development/08_documentation/rule_choosing_methods.md`): the Author decides after seeing the numbers.

## Question
The spacetime is known on points, the fluid lives in the cells between them. Is a star better kept if the metric is carried to cells and faces to
fourth order instead of second, and the stress-energy back to the points likewise?

| Name | At a cell | At a face | Stress-energy at a point |
|---|---|---|---|
| **today** | mean of its 8 corners | mean of the 2 cells | mean of the 8 cells |
| **four cells** (D104's option) | as today | cubic through 4 cells | as today |
| **candidate** | cubic through 4 × 4 × 4 points, values and derivatives | cubic through the 4 × 4 points of the face's plane | cubic through 4 × 4 × 4 cells |

On the one-level point fluid (`Fluid3d`) the cells sit on the points: only the face is interpolated, so there the candidate **is** the four-cell
option. A tree with one box has cells between the points and all three differ; both kinds of one level are run.

**This is not blind.** The review that proposed it measured beforehand, with programs of its own: 11 times less force on a star at rest on boxes with
WENO-Z (four cells: 1.05 times more), nothing much with MC; rates of a moving star 5 to 6 times better; the drift of the central density
5 to 17 times smaller in a fixed spacetime, on one box. New here: the way is inside the code, boxes with a real refinement edge, the spacetime evolving, the
stress-energy sent back, the constraints, and the cost.

## Rules of the candidate, fixed now
- Weights (−1, 9, 9, −1)/16 for a value midway. Where that would leave the box, the nearest four points inside, (5, 15, −5, 1)/16. The derivatives at the
  points exist two points inside the edge; their stencil stays inside that range. The outermost two cells have no derivatives, as today (they take no force).
- If the result is no metric (lapse not positive, γ not positive definite, not finite), today's mean is taken there.
- Stress-energy: today's mean at points where one of the 64 cells is atmosphere, where the stencil leaves the box, or where the energy density would not
  be positive.

## Star
K = 100, Γ = 2, ρ_c = 1.28·10⁻³ (M = 1.40, isotropic radius about 8.1). Floor 10⁻¹⁰. Two schemes: MC with HLLE (the default) and WENO-Z with HLLC (the
mergers'). Everything is run for 3 ways × 2 schemes.

## Runs
| | What | Spacings | Length |
|---|---|---|---|
| S1 | force left on the exact star at rest, cells between points (a box) | 0.5, 0.25, 0.125 | one evaluation |
| S2 | the same, cells on points (one level) | 0.5, 0.25, 0.125 | one evaluation |
| S3 | rates of a star moving at 0.3 against the exact ones, −v ∂ₓu | 0.5, 0.25, 0.125 | one evaluation |
| S4 | stress-energy at the points against the exact one, 0.6 < r < 6.5, and in the shell of the surface | the same | one evaluation |
| S5 | the cell's metric near a hole without spin (isotropic, χ → 0 at the puncture) against the exact one, by distance | M/16, M/32 | one evaluation |
| A1 | star at rest, two levels, fixed spacetime; finest box holds the star | finest 0.75, 0.5 | t = 100 |
| A2 | the same, spacetime evolving | 0.75, 0.5 | t = 100, 50 |
| A3 | as A1, but the edge of the fine box lies inside the star; reported only | 0.5 | t = 50 |
| B | star moving at 0.3 along x through a fixed pair of boxes, spacetime evolving | 0.75, 0.5 | t = 15 |
| C1 | star at rest, point fluid, fixed | 0.75, 0.5 | t = 100 |
| C2 | star at rest, one box of cells, fixed | 0.75, 0.5 | t = 100 |
| C3 | star at rest, one box of cells, spacetime evolving | 0.75 | t = 50 |
| T | time per step on this laptop, the ways in turn, fluid alone and with the spacetime | 0.5 | a few steps |

Courant number 0.25; outer edge at about 21, twice the finest spacing outside. Lengths may be shortened for time, for all ways alike and before looking at a
difference between ways. Each run once; none is repeated with other settings.

## What is measured
- *Force left*: root mean square over the cells with 0.6 < r < 6.5 of |∂ₜS| / weight, weight = √γ (ρh) |∇α|. Its order. S3: the same ratio, and the
  error of ∂ₜD over the root mean square of the exact ∂ₜD.
- *Drift*: mean of ρ_c/ρ_c(0) − 1 over the second half of the run. *Oscillation*: its standard deviation there. Truth: 0.
- *Moving star*: the mean density ⟨ρ⟩ = ∫ρ D d³x / ∫D d³x, which does not depend on slicing or on where the centre lies in a cell; truth: constant. The
  largest |⟨ρ⟩/⟨ρ⟩(0) − 1|.
- *Rest mass*: relative change at the end. *Constraints*: root mean square of H and M_i inside r = 6.5 at the end, with the matter carried to the points by one and
  the same fourth-order rule for all ways (else the measure would favour one).
- Resets, zeroed fluxes, crashes.

## Criteria
Two numbers within 5 % are a tie (D103). Ratios are candidate / today.

| | Criterion | |
|---|---|---|
| 1 | S1 with WENO-Z: ratio at most **0.5** at every spacing, order at least 1.8; with MC at most 1.05 | the claim |
| 2 | S3 with WENO-Z: ratio at most **0.5** for S and D at every spacing; MC at most 1.05 | the claim |
| 3 | A1, drift: ratio at most **0.5** with WENO-Z at both spacings; no worse than 1.05 with MC | |
| 4 | A2, drift: no worse than 1.05 in all four, better than 0.95 in both of WENO-Z | |
| 5 | B: ⟨ρ⟩ no worse than 1.05 in all four, better than 0.95 in both of WENO-Z | |
| 6 | C1 and C2, drift: no worse than 1.05 | |
| 7 | rest mass: the change at most 1.1 times today's, or below 10⁻⁵, in every run | |
| 8 | oscillation and constraints at most 1.05 times today's in every run | |
| 9 | drift falls from 0.75 to 0.5 at least as steeply as today's, less 0.3 in the order | |
| 10 | no crash, no more resets than today | |
| 11 | cost: at most **1.25** times today's time per step with the spacetime evolving | |
| 12 | four cells against today, the same table | tells which is better on boxes |

**A pro** is each of 1 to 6 that is met with a ratio below 0.95. **A con** is each of 1 to 11 that is missed, and any place in S4 or S5 where the candidate is
worse than today by more than 5 %. The candidate is *recommended* if 1, 2, 3 and 10 are met and none of 4 to 7 is missed. Otherwise the result is mixed and both
lists are given to the Author. A miss is written down as a miss; no criterion is changed after the first run.

## Predictions
1 and 2 met. 3 met. 4: met, unsure: with the spacetime evolving the join of the boxes and the outer edge may hide it. 6: C1 a tie with MC. 7: unsure with WENO-Z, which loses
mass at the surface. 11: about 1.2, unsure. S5: close to the puncture the candidate may be worse, since γ grows without bound there.

## Change of 26 December 2026, 08:15, after the evaluations S1 to S5 and before any evolution was looked at
For time, on a shared laptop: A2 to t = 50 at both spacings (0.75 was 100); C1 and C2 to t = 50 (were 100); C3 to t = 25 (was 50). For all ways alike. Of C1 the
candidate is run at 0.75 only, since there it is the four-cell option; the two must agree to the last bit.

## Second change, 08:30, after A1 and C2 at 0.75 had been seen, before any evolving run of a star at rest
The evolving runs take ten times longer than thought here. A2 at 0.5 goes to t = 25 only, and drift and oscillation of A2 are taken from t = 12.5 to 25 at both
spacings, so that they compare; at 0.75 the numbers to t = 50 are given beside. The longer A2 is asked for on a larger computer.

## Third change, 08:43, after B at 0.75 with MC had been seen and one run of A2 (today, MC) had ended
B and A2 at 0.5, and C3, go to a larger computer (`sh run.sh PROGRAM THREADS runs_larger_computer.txt`), A2 then to t = 100. So that there are two spacings now, A2 and B are run
here at 0.75 and **1.0**, A2 to t = 50 at both. The second change (times 12.5 to 25) falls away: the windows are those of the first plan. The criteria are the same and are judged
at 0.75 and 1.0 until the finer runs are there.

## Fourth change, 08:58, for time only: the laptop is shared by many jobs and gives these runs less than one core
Everything at 0.5 with a time axis, A3 and C3 are in `runs_larger_computer.txt`; here all evolving and fixed runs are made at 1.0 and 0.75, and A1 at 0.5 as far as time allows.
No setting and no criterion changes.

## Fifth change, 11:00: the laptop is free again
The runs at 0.5 are made here after all: A3, C1, C2 with the lengths of the first change, B, and of A2 today and the candidate to t = 50 (four cells last, if time allows).
C3 and A2 at 0.5 to t = 100 stay in `runs_larger_computer.txt`.

## Sixth change, 12:22: the laptop is busy again
A2 with four cells at 0.5 and C3 except for WENO-Z today and candidate go to the larger computer. A2 there to t = 100 at 0.5 is replaced by A2 at 0.375 to t = 50, which was added
after the results at 0.5 had been seen: the candidate's drift did not fall from 0.75 to 0.5, and only a finer run can tell why. It is no criterion.

---

# The edge farther out: plan, written before its runs, 26 December 2026, 16:15

**Why.** Beside GR-Athena++ on the same two levels (`verification/side-by-side/star-two-levels`, sections 7 and 9, branch `verify/side-by-side-0.16`) the two codes agree until t = 14. The rise at t = 28, which does not get smaller with the spacing, is first seen at our outer edge at t = 0 and runs inwards at about the speed of light. Theirs has nothing of the kind.
**Question.** Does the rise come from the outer edge?
**Runs.** `star_metric run wide from_points wenoz H 70` with the axis written, H = 0.75 and 0.5: the star at rest as in `rest`, only the outer edge at 44 or just beyond instead of 21 or just beyond. Compared with `rest` at the same H and way.
**Rule.** From the edge at 21 a signal reaches the centre at 28; from 44 it needs 23 more, t = 50 to 60.
- *Yes, the edge:* at both spacings the density at the centre rises by less than a third of `rest`'s rise between t = 24 and 36, and a rise comes between t = 48 and 66.
- *No:* at both spacings at least two thirds of `rest`'s rise still come between t = 24 and 36.
- Anything else: nothing is concluded.
The *rise* is the largest value within the window minus the value at its start.
**If yes, also told, without a criterion:** the mean drift over t = 25 to 48 at both spacings, beside that of GR-Athena++ (-0.075 and -0.069 per cent), and how large the rise is with the edge at 44.
**Prediction:** yes; the drift falls below 0.3 per cent at 0.5.

## Result, 26 December 2026, 17:17: yes, the edge

| | Rise at the centre, t = 24 to 36, edge at 21 | edge at 44 | ratio (allowed: 1/3) | Rise with the edge at 44, t = 48 to 66 |
|---|---|---|---|---|
| 0.75 | 1.800 % | 0.022 % | 0.01 | 1.511 % |
| 0.5 | 1.404 % | 0.041 % | 0.03 | 1.327 % |

Both conditions are met at both spacings: with the edge farther out the rise is gone at t = 28 and comes when a signal from the new edge arrives. **The rise is made at the outer edge.**
**Told without a criterion.** Mean drift over t = 25 to 48: −0.90 % at 0.75 and −0.29 % at 0.5 (edge at 21: +0.45 and +0.65 %). So it falls with the spacing now, a factor 3.1 from 0.75 to 0.5 (order 2.8), but at 0.5 it is still 4 times that of GR-Athena++. In it is a fall from t = 35 to 45, to −1.49 and −0.69 %, before the rise.
The rise is hardly smaller with the edge at twice the distance (1.5 against 1.8 %, 1.33 against 1.40 %) and hardly smaller on the finer grid.
**Prediction:** right (below 0.3 % at 0.5, narrowly).
**Not known:** what at the edge makes it.

---

# The other condition at the edge: plan, written before its runs, 26 December 2026, 17:20

**Found in our own program.** Every run of this folder makes its boxes with `Z4cGrid::new`, whose edge has Sommerfeld's condition alone (`outer_edge = "sommerfeld"`). `roemer` uses `"interior-rate"` unless the run file says otherwise. So these runs did not have the edge that a user's star has. This was not known when the plan above was written.
**Question.** Does the rise come with the run files' own default too?
**Runs.** `star_metric run rate from_points wenoz H 50` with the axis, H = 0.75 and 0.5: `rest` with the edge at 21 and `"interior-rate"`, nothing else changed.
**Rule.** *Gone:* at both spacings the density at the centre rises between t = 24 and 36 by less than a third of `rest`'s rise (1.800 and 1.404 %). *Still there:* by two thirds or more at both. Else nothing is concluded.
**Also told, without a criterion:** the mean drift over t = 25 to 50 beside GR-Athena++'s (-0.075 and -0.069 %).
**Prediction:** gone; for a field at rest that falls off as 1/r and faster the condition with the interior's rate leaves a smaller error.
**What it does not decide:** which of the two conditions is the better one for black holes over long times. That is for the trumpet and the orbiting pair.

## Result, 26 December 2026, 17:41: the rise is gone, a fall takes its place

| | Rise at the centre, t = 24 to 36: `sommerfeld` | `interior-rate` | ratio (gone: below 1/3) |
|---|---|---|---|
| 0.75 | 1.800 % | 0.014 % | 0.01 |
| 0.5 | 1.404 % | 0.020 % | 0.01 |

**By the rule: gone.** But the rule asked only for a rise, and that was a gap in it. From t = 28, when a signal from the edge arrives, the density **falls** instead, and further than with the edge at 44:

| Mean drift, t = 25 to 50 | 0.75 | 0.5 |
|---|---|---|
| `sommerfeld`, edge at 21 | +0.41 % | +0.63 % |
| `interior-rate`, edge at 21 | −1.95 % | −0.85 % |
| `sommerfeld`, edge at 44 | −0.91 % | −0.30 % |
| GR-Athena++, edge at 24 (t = 25 to 50) | −0.075 % | −0.069 % |

Near the edge, at x = 18, χ moves away from its first value all the time and faster and faster: by −160·10⁻⁴ at 0.75 and −92·10⁻⁴ at 0.5 by t = 50 (`sommerfeld`: +75 and +57·10⁻⁴ by t = 40; edge at 44: below 7·10⁻⁴ to t = 45). In GR-Athena++ it changes by at most 0.3·10⁻⁴ at a distance of 20.
So **neither of our two conditions holds a star at rest at this distance**; they err in opposite directions. The error of `interior-rate` falls with the spacing (a factor 1.7 to 2.3 from 0.75 to 0.5), that of `sommerfeld` less (1.3).
**Prediction:** right by the letter, wrong in what it meant: the error is not smaller.
**What it does not say:** how much this matters in a real run, whose edge is much farther away than 2.6 radii of the star.
