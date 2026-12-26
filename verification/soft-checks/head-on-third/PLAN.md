# The head-on collision, third judgement, and a blind one of unequal holes: plan and criteria

26 December 2026, before any of the runs. The first judgement failed, the second was not resolved ([../head-on-second/PLAN.md](../head-on-second/PLAN.md)); both stand.

## 1. What is new, and why a third judgement is allowed
The second plan asks for a new plan first, and for the same collision beside another code. That has been done on a coarse grid (`side-by-side/head-on/PLAN.md`, sections 10 to 12, on `verify/side-by-side-0.16`), and it found the cause of most of the excess:
**the spheres had too few points.** Short waves in the fields, of high angular order, were counted as l = 2 and 4. The same evolution read with 48 rings instead of 12 gives 1.012 of the published energy instead of 1.037; the other code gives 1.006.
The final mass was read on a level with 2.7 cells to the hole's radius; on a finer one it is steady.

**Known when this is written:** those numbers, at spacing 2.4 and spheres from 25 to 45, and that they hang on the way to infinity: with a parabola in 1/R instead of a line the same record gives 0.875. So the equal holes are **not blind**.

## 2. The runs
Sperhake et al. 2011, arXiv:1105.5391, Table I. The two grids of the second judgement (edge at 264, 1/32 at the holes, 1 at the spheres; every spacing 1.25 times wider in the coarse partner), η = 1.6, to t = 200.
Changed: spheres of 96 rings (and of 48, to see whether that is enough), the horizon on levels 6 and 7 (10 and 21 cells to its radius in the fine run), the record at r = 60 for the way to infinity by characteristics with l up to 32 instead of 16.

| Run | Collision | Published energy | Blind? |
|---|---|---|---|
| `equal_fine`, `equal_coarse` | equal holes, d = 12.74 M | 5.39·10⁻⁴ | no |
| `half_fine`, `half_coarse` | mass ratio 1/2, d = 12.74 M | 4.33·10⁻⁴ | **yes**: nobody here has run it |

**Why not another separation of equal holes:** the table gives 5.32, 5.39 and 5.56·10⁻⁴ for d = 10.24, 12.74 and 17.51. These lie within 3 % of each other, the size of the criterion, so a pass would say nothing new. The mass ratio moves the energy by 20 %, and l = 3, which vanishes for equal holes, holds 1.28 % of it.

## 3. Criteria, the same for both collisions
| | Criterion |
|---|---|
| a | energy at infinity in l = 2 to 4, the paper's way (a straight line in 1/R, here through r = 40 to 60; u from 20 to 50 after the peak), fine run, 96 rings: within **3 %** of the published value |
| b | irreducible mass of the final hole on level 7 at every output from t = 100 to 180: 1 minus the published energy, **± 0.003**; an output without a horizon is a miss |

**Resolved** only if a moves by at most 3 % when (1) the coarse run is taken, (2) a parabola through all eight spheres from 25 to 60 is taken instead of the line, (3) 48 rings are taken instead of 96. Otherwise the verdict is *not resolved*, which is not a pass.
**Passed:** resolved, a and b inside. **Failed:** resolved, and one of them outside.
The paper's own uncertainty is 1 to 4 %, so a pass cannot say more than that.
Reported, not judged: the shares of l = 3 and l = 4, the spheres 25 to 45, the energy by characteristics from r = 60 in l = 2.

`tools/judge.py` judges, once each; on a made-up wave it gives the energy to 1.5 % or better (`--test`; the time integration holds back the lowest frequencies).

**Predictions.** Equal holes: a 0.99 to 1.03; b inside; resolved: unsure, because of the parabola. Unequal holes: a within 3 %, less sure; l = 3 between 1.0 and 1.6 %.

## 4. Order, cost, stopping rules
- **No run before** the medium pair beside the other code confirms the cause, and the Author has decided on the default number of rings. `n_theta` is written out in the run files, so they do not depend on that default.
- `equal_coarse`, `equal_fine`, then `half_coarse`, `half_fine`. The second judgement took 39 and 70 minutes on the RTX 4090, 17.9 GB; so about four hours in all, estimated. The AMD card's 16 GB do not hold the fine runs.
- Before the first run: `n_theta` = 96 does not change the cost noticeably (measured on 10 steps).
- The program is the one of 0.16 with the repaired path of the holes, if it is on main by then, else 0.15; the same for all four. Written down before the start.
- Run files as committed. A run that blows up is a failure. Only a failure of the machine allows a resumption. No fourth judgement of the equal holes without a new cause found.
- D40: one figure with both collisions, wave and energy by sphere.

## 5. Which waves on record need a repeat
Measured on 26 December on the records themselves: the share of the main mode's energy at more than twice the frequency below which 90 % of it lies. Records whose judgement is blind and still open were not opened.

| Record | Share | Need |
|---|---|---|
| orbiting binary R1, six runs, r = 30 and 50, l = 2, m = 2 | 0.00 to 0.06 % | the main wave: none. Weaker modes (l = 3, 4) were not measured |
| neutron-star merger, two runs, r = 100 and 400 | 0.00 % | none for the frequencies of l = 2, m = 2 |
| head-on collision of `black_holes/`, r = 10 to 30 | 0.3 to 5.6 % | **yes, first:** short runs. It is in the regression set, so the Author has to accept new numbers |
| head-on collisions of boson stars | record too short for this measure | **yes, second**, if a statement hangs on their energy |
| waves at infinity by characteristics (R1 fine and medium, beside SpECTRE) | not measured: a sphere of l_max + 1 = 17 rings of its own | **look first:** one short run with l_max 16 and 32 side by side, compare l = 2 and l = 4 to 8. The high modes that were called noise may have this cause |
| ringing after a merger | not measured | same evolution as R1; follows from the row above |

This measure sees short waves in time only. A steady error would not show, so the first new R1 run should carry both 12 and 48 rings once.
Cheapest first: the row of the characteristics (minutes), the short head-on (minutes), then whatever they show.

## 6. Changes before any run, 26 December, 03:10
- **The Author has decided (02:59): 48 rings are the default from 0.16.** The run files name `n_theta`, so nothing changes in them.
- **The runs start when our own medium run, read with 12 and 48 rings, confirms the cause:** the energy above ω = 0.6 falls to less than a fifth, and the energy moves nearer to the published value. The other code's medium run ends in the morning and is not waited for. If ours does not confirm it, the queue is stopped before `equal_coarse`.
- **Program: 0.15** (71238d3d7af9) for all four; the repaired path of the holes is not on main. It places the boxes and the first guess of the horizon, nothing else.
- The trial of the cost of 96 rings is dropped: the cost does not touch the result.
- **First, one short run for the way by characteristics,** `worldtube_rings.toml`: the coarse grid of the comparison, the record at r = 40 taken with l_max = 16, 32 and 48, that is with 17, 33 and 49 rings.
  *Read:* the coefficients with l ≤ 16 of the three records against each other, then `roemer cce` on each; energy of the news in l = 2 and in each l up to 8.
  *Rule:* 17 rings are **too few** if between l_max = 16 and 48 the energy in l = 2 moves by more than 0.5 %, or that in l = 4 to 8 falls by more than half; 33 are enough if between 32 and 48 neither happens.
  *Prediction:* too few; 33 enough for l = 2.

## 7. The record for the way to infinity: 17 rings are too few, 33 are enough (26 December, 03:45)

One evolution on the coarse grid, the sphere at r = 40 read with 17, 33 and 49 rings; for `roemer cce` only the coefficients with l ≤ 16, which all three hold, so that the rings are the only difference. [results/worldtube_rings.txt](results/worldtube_rings.txt). Energy of the news, share of the published energy:

| l | 17 rings (l_max = 16, as in the second judgement) | 33 rings | 49 rings |
|---|---|---|---|
| 2 | 1.066 | 1.032 | 1.032 |
| 3 (nothing, by symmetry) | 0.073 | 0.001 | 0.0001 |
| 4 | 0.352 | 0.096 | 0.089 |
| 5 to 8 | 14.2 | 4.2 | 3.8 |

By the rule of section 6: **17 are too few** (l = 2 moves by 3.2 %, l = 4 to 8 fall to 0.26), **33 are enough** (0.03 %, 0.89). Both predictions were right.

- **What spoilt criterion b of the second judgement is partly this.** l = 3 there was the reading alone.
- **The rest of the noise is in the fields:** with 49 rings l = 4 still holds 0.09 where the paper has 0.0003, and l = 8 more than l = 2. More rings do not help there; the short waves have to go.
- **l = 2 at infinity is 1.032 already on this coarse grid,** where the line through the spheres 25 to 45 gives 1.012. A second way that does not hang on the line, and it says 3 % too much.
- The runs of the judgement hold the record at r = 60 with l_max = 32.
- The rule "l_max + 1 rings" belongs to the record of a run: it should take more rings than its l_max needs, at least twice as many.

## 8. Equal holes: PASSED (26 December, 05:45, judged once)

[results/equal.txt](results/equal.txt), by `tools/judge.py`. The equal holes were not blind.

| | Found | Criterion | |
|---|---|---|---|
| a energy, line through r = 40 to 60, over the published one | 1.009 | 0.97 to 1.03 | inside |
| b irreducible mass of the final hole, t = 100 to 180 | 0.99880 to 0.99888, no output without a horizon | 0.99946 ± 0.003 | inside |
| a with the coarse run | + 0.16 % | ≤ 3 % | resolved |
| a with a parabola through all eight spheres | − 2.57 % | ≤ 3 % | resolved, but only just |
| a with 48 rings instead of 96 | + 0.02 % | ≤ 3 % | resolved |

Reported: l = 3 holds 0.00 % (paper 0), l = 4 0.03 %.

**What the pass does not say.** The way to infinity is still the weakest part: a line through r = 25 to 45, as in the comparison with the other code, gives 1.044 on the same run, 3.5 % more than the line through 40 to 60. Both the choice of the outer spheres and the 3 % were fixed before the run. The two grids agree, so the 3 to 4 % too much seen on the near spheres is not shown to be an error of the evolution; the other code's medium run, read on the same near spheres, will tell. 48 rings are enough.

**The energy by characteristics from r = 60 (reported, 05:55):** l = 2 holds 1.016 of the published energy in the fine run and 1.010 in the coarse one, over the window of `tools/worldtube_rings.py` (57 before the peak to 50 after it), near the 1.009 of the line. With other windows it lies between 1.007 and 1.033 in the fine run; the wide one takes in the burst of the start data.
So section 7 is to be read with care: its 1.032 came from a sphere at r = 40, and the same way from r = 60 gives 1.010 on a coarse grid. **The excess belongs mostly to the near spheres, not to the evolution.** The two grids are not the same, so this is a strong hint and not a proof.
The higher modes stay noise: l = 4 holds 0.05, l = 8 0.31 (fine) and 1.27 (coarse); they fall with the grid.

## 9. Unequal holes, mass ratio 1/2, blind: PASSED (26 December, 07:12, judged once)

[results/half.txt](results/half.txt), by `tools/judge.py`. Nobody here had run this collision before; the criteria and the script were committed before the runs.

| | Found | Criterion | |
|---|---|---|---|
| a energy, line through r = 40 to 60, over the published 4.33·10⁻⁴ | 0.994 | 0.97 to 1.03 | inside |
| b irreducible mass of the final hole, t = 100 to 180 | 0.99783 to 0.99790, no output without a horizon | 0.99957 ± 0.003 | inside |
| a with the coarse run | − 1.70 % | ≤ 3 % | resolved |
| a with a parabola through all eight spheres | − 2.52 % | ≤ 3 % | resolved, but only just |
| a with 48 rings instead of 96 | + 0.08 % | ≤ 3 % | resolved |

Reported: **l = 3 holds 1.33 % of the energy, the paper 1.28 %** (predicted 1.0 to 1.6); l = 4 0.08 %. The line through r = 25 to 45 gives 1.028.

**What stays weak:** the final mass lies 0.0017 below the published one, more than half of what the criterion allows and four times the radiated energy; for the equal holes it was 0.0006. The two levels of the horizon agree (0.99786), so it is not the reading. Not explained.
Together with section 8: both collisions pass.

**The energy by characteristics from r = 60 (reported, 07:22):** l = 2 holds 0.982 of the whole published energy in the fine run and 0.981 in the coarse one (the paper: about 0.987 in l = 2), over the same window as for the equal holes; other windows give 0.972 to 0.998. l = 3 holds 0.035 at infinity where the paper has 0.013: noise of the grid.

## 10. The figure
![Both collisions: the wave on both grids, and the energy on every sphere with three ways to infinity](results/collisions.png)

Above: the two grids lie on each other. Below: the energy falls with the distance of the sphere, and what it is at infinity hangs on the way there. For the unequal holes the parabola ends at 0.969, just outside the 3 % round the published value; the plan asks that it lies within 3 % of the judged line, which it does.
