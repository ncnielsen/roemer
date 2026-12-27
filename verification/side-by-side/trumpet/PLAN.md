# Side by side: the hole that starts as the stationary trumpet

26 December 2026, before any run. The form is that of [the folder](../README.md).

## 1. Question
Roemer's check (`../../stationary-trumpet`, on main) missed its criterion b: what is left at 50M is 1 to 3·10⁻⁵ of γ̃_xx, smooth, largest between the ends of two boxes, and it falls at order 1.2 where 3 was asked. The suspect is the join of the boxes in time.
**Does another code that also takes a time step for each level leave the same? And does it go away in that code when all levels take the same step?**

## 2. The code, and why this one
**Einstein Toolkit ET_2026_05**, built here: McLachlan's `ML_BSSN` on Carpet's boxes. Three reasons:
- **It starts from given data with settings alone:** it reads its start data from a file (`IO::filereader_ID_*`). `tools/fill.py` puts our exact slice into a file the Toolkit wrote itself.
- **It steps as we do:** each level its own time step, values between two coarse steps by interpolation in time.
- **The same step on all levels is a setting** (`Carpet::time_refinement_factors`), so the suspect is tested inside one code.

GR-Athena++ takes one step for all levels, which makes it a good second witness, but its program for one hole starts from the wormhole only. It would need its own restart file rewritten: about half a day, not begun. The way through a wormhole is not needed.

**Tried on 26 December, 01:35** (two boxes, spacing 0.5 and 0.25, two steps, far too coarse for a result): the file is read. With `betaDriver` = 1 the shift changes at a rate of 0.04; with 4/3 at 2·10⁻⁵ to 1·10⁻⁴, the lapse at 10⁻⁶. So its shift condition is ¾(Γ̃ − `betaDriver`·β), and **our η = 1 is its 4/3**.

## 3. The common problem
The slice and the coordinates of `../../stationary-trumpet/exact_slice.py`, hole half a finest cell off the points, boxes of half-width 192M/2ⁿ, step a quarter of the spacing on each level, 1+log and Gamma driver with advection, 4th order in space, Runge–Kutta 4. To t = 21M: Roemer's order is as low there (0.00365 %, 0.00200 %, 0.00135 %: 1.4) as at 50M.

| Differences that remain | Einstein Toolkit | Roemer |
|---|---|---|
| equations | BSSN | Z4c |
| conformal factor | W | χ |
| dissipation | of its evolution program, set to our strength where its form allows; written down before the runs | as in check 7 |
| outer edge | its own | default |
| overlap of the boxes, order of interpolation at their edges | 5th order in space, 2nd in time | ours |

| Run | Finest spacing | Steps | Time, estimated |
|---|---|---|---|
| T1 | M/10.7 (seven levels) | each level its own | about 1 h |
| T2 | M/21.3 (eight) | each level its own | about 4 h |
| T3 | M/10.7 | the same on all levels | about 4 h |
| T4 | M/21.3 | the same on all | only if T1 to T3 leave the question open; more than a day |

Measured beside a full processor: 5.5M an hour at M/21.3 with 16 threads. The coarse run first.

## 4. What is compared, and what decides
Largest |γ̃_xx − exact| on the x axis from the horizon (1.13M) to 100M, four points at each face left out, at t = 10.5M and 21M, for both codes with one reader; and its curve along the axis.
**The rules use the part from 4M to 20M:** at M/10.7 the largest error of Roemer sits at the horizon (0.0073 % at 1.17M, t = 21M), which is the hole's own resolution and not the question. The number from the horizon on is reported beside it.

| Outcome | Rule |
|---|---|
| **the method's**: shared with boxes that step apart | at 21M theirs is at least half of Roemer's at the same spacing, in T1 and T2, and is largest between the ends of two boxes |
| **ours** | theirs is at most a fifth of Roemer's in both |
| **the join in time is the cause, in their code** | T3 at most a third of T1 at 21M |

Otherwise: not decided. Roemer's own numbers at M/10.7 are reported ones, not judged ones.
**Prediction:** the method's; T3 less than a third.
**Not concluded:** that the same cause makes the short waves in Ψ₄ or the excess of the head-on collision.

## 5. Order
After the head-on pair no longer needs the processor. Each run once, watchdog of three times the estimate; a crash is reported. No setting is tuned after T1 has started.

## 6. Changes before any run, 26 December, 04:00
Roemer's own search (`../../stationary-trumpet/SEARCH.md`, on `verify/stationary-trumpet-0.16`) has shown meanwhile that half the time step leaves 0.75 of the slow error: **the join in time is not the main cause.** Wider boxes halve it, so what happens at the ends of the boxes in space matters. The suspect now is the cubic interpolation that fills the band round a box, of which the equations take second derivatives.

The Toolkit can test this by a setting too: `Carpet::prolongation_order_space` is 5 in the runs above, and 3 is the cubic of Roemer. The order is therefore:

| Run | Finest spacing | Interpolation in space at the joins | Steps | Time, estimated |
|---|---|---|---|---|
| T1 | M/10.7 | 5th order | each level its own | about 1 h |
| T1c | M/10.7 | **3rd order, as Roemer** | each level its own | about 1 h |
| T2 | M/21.3 | 5th | each level its own | about 4 h |
| T2c | M/21.3 | **3rd** | each level its own | about 4 h |
| T3 | M/10.7 | 5th | the same on all levels | about 4 h, last |

Added rule: **the interpolation in space is the cause, in their code,** if from 4M to 20M at t = 21M the error with 5th order is at most a third of that with 3rd order at M/21.3.
The rules of section 4 for *the method's* and *ours* are applied to T1c and T2c, which join their boxes as Roemer does; T1 and T2 are shown beside them.
**Predictions, new:** the interpolation is the cause; T2c leaves at least half of Roemer's error; T3 changes less than a third.

## 7. Changes before any run, 26 December, 07:00
Roemer with six points at the joins keeps 0.89 of the slow error on the coarse grid: **the cubic is not the main cause there** (its limit, set before that run, was 0.75). So the order changes again, the telling runs first:

1. **T1c** (M/10.7, 3rd order), the nearest to Roemer; 2. **T1** (M/10.7, 5th); 3. **T3** (M/10.7, 5th, equal steps on all levels); 4. **T2c** (M/21.3, 3rd), which the rules *the method's* and *ours* need. About 10 hours. **T2** only if T1 and T1c differ by more than a quarter.

The rule for the interpolation is read at M/10.7 instead: the cause if T1 has at most a third of the error of T1c.
**Prediction, corrected:** T1 keeps more than 0.75 of T1c.

## 8. Settings and the measure, before any run, 26 December, 09:40

**Settings of the Toolkit** (`tools/make_runs.py` writes the files):
- **Dissipation** `ML_BSSN::epsDiss` = 0.1. Its term is ε/(64 h) times the sixth difference, on every evolved variable, the form and strength of Roemer's default, which check 7 uses. (The trial had 0.02.)
- **Boxes:** half-width 29 points, rounded by the Toolkit to its coarser points, and 9 more outside filled from the coarser level. Roemer's box has 32, the last of them filled from outside. The sizes matter (half as wide again halves our error), so the region that is really evolved is made as alike as the two allow. The extents the Toolkit prints are recorded with the results.
- Hole at 0.046875M in x, y and z for M/10.7, 0.0234375M for M/21.3; seven and eight levels; edge at 192M; step a quarter of the spacing; T3 with the finest level's step on all.
- Output on the line y = z = 0 at every step of the coarsest level, 1.5M.

**The measure is changed.** Roemer's search has shown since section 7 that the error does not grow: it goes up and down, as waves that keep being made and pass by, so one moment says little. All rules (T1c against Roemer; T1 against T1c; T3 against T1) are therefore read from **the root mean square of the smooth part of γ̃_xx − exact from 4M to 20M, over the nine outputs from 9M to 21M**, both sides of the hole, each radius from the finest box, up to 26 points from its middle. The fractions stay: a half, a fifth, a third. The largest error at 10.5M and 21M, as section 4 had it, is printed beside it.
**Roemer's partner** has outputs only every 10M; `runs/roemer_coarse.toml` is the same run with outputs every 1.5M to 21M, on the processor, with the program of the check. It must agree with the check's run where the check's outputs are compared.
Known when this was written: Roemer's errors in SEARCH.md, for the grids M/21.3 and finer; nothing from the Toolkit beyond the two-step trial.
**Predictions, as in sections 6 and 7:** T1c at least half of Roemer's; T1 keeps more than 0.75 of T1c; T3 changes less than a third.

## 9. After T1c and T1, 26 December, 10:25 (T3, T2c, T2 not run yet)
Mean error of the smooth part, 4M to 20M, nine outputs from 9M to 21M, in 10⁻⁶, at M/10.7:

| Run | Mean | Largest at 10.5M | Largest at 21M | Mean over Roemer's |
|---|---|---|---|---|
| T1c (cubic at the joins, as Roemer) | 12.4 | 21.8 | 19.8 | 1.60 |
| T1 (5th order) | 6.3 | 11.7 | 14.4 | 0.81 |
| Roemer | 7.7 | 19.0 | 20.3 | 1 |

- **Roemer's partner is the check's own run:** at the three times both wrote (0, 10.5M, 21M) all 354 900 numbers are the same.
- T1c keeps more than half of Roemer's error: the first half of the rule for *the method's* is met, *ours* is excluded. T2c decides the second half.
- T1 has 0.51 of T1c, more than a third: by the rule the interpolation is **not** *the* cause in their code. But **the prediction (more than 0.75) is missed**, and it matters more there than in Roemer, where six points left 0.89. Why the two codes differ in this is not known.
- T1 and T1c differ by more than a quarter, so **T2 is run**, after T2c. Roemer's partner for M/21.3 is `runs/roemer_low.toml`: the check's run `low` with outputs every 1.5M to 21M.

## 10. After T3, 26 December, 11:20 (T2c, T2 not run yet)
T3, the same small step on all levels, 5th order at the joins: mean **6.24** against 6.29 of T1, a ratio of **0.99**. By the rule (at most a third) **the join in time is not the cause in their code**; it makes no difference there that counts. The prediction (changes less than a third) is met.
T3 takes on the outermost level a step 64 times smaller than T1; the finest level keeps its step. So the larger steps of the coarser levels add nothing that counts. (The log entry of 11:20 said that the whole error comes from space. That is too much: the finest level's own step was not varied.)

## 11. All runs, and the judgement, 26 December, 13:45
Mean error of the smooth part from 4M to 20M, in 10⁻⁶ (`results/M10.txt`, `results/M21.txt`):

| | Seven boxes, M/10.7 | Eight boxes, M/21.3 |
|---|---|---|
| Roemer | 7.73 | 7.54 |
| Toolkit, cubic at the joins (T1c, T2c) | 12.37 | 9.26 |
| Toolkit, 5th order at the joins (T1, T2) | 6.29 | 3.10 |
| Toolkit, 5th order, equal steps (T3) | 6.24 | – |

![The error by distance from the hole](results/trumpet.png)

(Read with a mistake in our start data; half of our error came from it, which this verdict did not show: section 12.)
**The slow error is the method's**, by the rule: with the joins made as in Roemer, theirs is 1.60 and 1.23 times ours (at least a half asked for). *Ours* is excluded.
**The join in time is not the cause in their code** (0.99). **The order at the joins is not *the* cause at M/10.7**, where the rule is read (0.51, a third asked for); at M/21.3 it leaves 0.34. It is the largest effect that any setting had in their code. In Roemer six points left 0.89 on the coarse grid.
Roemer's partner on the finer grid too is the check's own run: all 405 600 numbers at 21M are the same.
The eighth box refines only the hole: from 3M outwards both grids have the same spacing, so little change was to be expected there.

**Predictions:** T1c and T2c at least half of ours: right. T3 less than a third of change: right. T1 above 0.75 of T1c: wrong.

### Where and when the two part (D121; looked at after the judgement, no rule existed for it)
**In the first coarsest step, near the ends of the boxes.** At t = 1.5M (`results/first_step.txt`, `tools/first_step.py`), the largest error in 10⁻⁶ from the 20th point to the end; ours has 32 points to a side:

| Spacing of the box | Roemer | at point | Toolkit, cubic | Ratio | Toolkit, 5th order |
|---|---|---|---|---|---|
| 0.1875 | 19.9 | 24 | 3.0 | 7 | 1.5 |
| 0.375 | 13.0 | 26 | 1.7 | 7 | 0.9 |
| 0.75 | 8.9 | 28 | 1.1 | 8 | 0.2 |
| 1.5 | 4.85 | 29 | 0.21 | 23 | 0.04 |
| 3.0 | 1.83 | 29 | 0.13 | 14 | 0.01 |
| 6.0, the outer edge | 2.13 | 29 to 32 | 0.00 | – | 0.00 |

- The two start equal to 3·10⁻⁷. After one coarsest step ours has a spike near the end of each of these boxes, three points inside on the large ones, farther in on the small ones, which have taken more steps. Farther from the ends of the boxes of 0.375 and more the two agree to about 0.1.
- At the outer edge the last four points of ours are off by 2, theirs by nothing.
- Later both errors move and mix, and theirs with the cubic grows above ours from 2M to 12M. From 12M outwards ours stays larger: on the finer grid 1.7 times from 12M to 20M, 2.0 times from 20M to 48M.

**What this gives for a search** (D121, points 3 and 5): the place is the band at the end of a box and the time is the first coarsest step. What of ours is different there is not known. **Not shown:** that the spike at the start makes the slow error later; the Toolkit has the slow error with a much smaller spike.
**Not concluded either:** that 5th order would help Roemer as it helps the Toolkit.

### The spike is explained and repaired (added 27 December)
Found by the coordination session and its helper from this place and time, step by step, [FIRST_STEP.md](../../stationary-trumpet/FIRST_STEP.md) (on `main`, in 0.16.0; not in this branch until `main` is merged):
- **It was a mistake of ours, in the start data and not in the step:** Γ̃ⁱ was left at 0 on the outer two layers of points of every open box. The first stage of the first step read it there.
- **Repaired,** the ends of the boxes have the Toolkit's numbers with the same cubic: 2.1, 1.7, 1.1, 0.23 and 0.13 (spacing 0.1875 to 3) for its 3.0, 1.7, 1.1, 0.21 and 0.13. At the outer edge 0.15 is left, which comes from the condition there; theirs is 0.00.
- **The slow error is not explained by it:** at 9M a third to a half of it is left outside 6M, and nearly all inside. The verdict above stays as it is; ours was read with the mistake in it, and the check's runs at 51M have not been repeated.

## 12. Roemer again with 0.16.1, 27 December, 18:25
Asked for by the coordination session after the check itself passed (order 4.13 instead of 1.21, same criteria). The same two run files, program of 0.16.1, on the card; the Toolkit's runs are the old ones. The run at M/21.3 and the check's own run `low` agree in all 405 600 numbers at 0, 10.5M and 21M. The check's run `medium` has no partner here: the Toolkit was not run on that grid.
Mean error of the smooth part from 4M to 20M, in 10⁻⁶ (`results/M10_0161.txt`, `results/M21_0161.txt`; the figure above shows both):

| | M/10.7 | M/21.3 |
|---|---|---|
| Roemer before | 7.73 | 7.54 |
| **Roemer 0.16.1** | **4.20** | **3.10** |
| Toolkit, cubic at the joins, as Roemer | 12.37 | 9.26 |
| Toolkit, 5th order at the joins | 6.29 | 3.10 |

- **Roemer's error is now a third of the Toolkit's with the same cubic joins, and at M/21.3 the same as the Toolkit's with 5th order.** At 21M the largest error from 4M to 20M fell from 31 to 5.
- **By the rule the verdict stays *the method's*** (theirs is 2.95 and 2.99 times ours; at least a half asked for). But it said less than it seemed: **0.46 and 0.59 of our own error came from our mistake in the start data,** and the comparison of the two sums did not show it, because the Toolkit's error with cubic joins was larger still. What found it was looking at where and when the two codes part (section 11).
- After the first coarsest step the errors at the ends of the boxes are the Toolkit's (0.1875: 2.0 against 2.4; 0.375: 1.7 and 1.7; 0.75: 1.1 and 1.1). At the outer edge 0.15 is left, theirs 0.00.
- **Not known:** why the Toolkit's slow error with cubic joins is three times ours.
- Near the hole, from the horizon to 2M, at M/10.7 nothing changed (52 before, 49 now): that is the hole's own resolution.
