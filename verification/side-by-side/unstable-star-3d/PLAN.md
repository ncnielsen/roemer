# Side by side: the unstable star that swings back, in three dimensions

30 December 2026, before any run of this star in the other code. The form is that of [the folder](../README.md). Row 6 of the area of stars, "An unstable star": only the migration fails.

## 1. Question
Roemer's star comes back at the right times and not dense enough: four heights are missed. **Does GR-Athena++ reach them on the same nested grids and spacings?**

**What exists already:** [a plan for NRPy](../unstable-star/PLAN.md) with settings, criteria and judge, in spherical coordinates and far finer. **It has not been run**, and it stays as it is. It asks another question: *are the published numbers right?* This one asks *what does another code give on our grid?* The two are read together (section 8).

## 2. The other code
GR-Athena++ **f534ca0f**, its newest on 30 December; `build_cx` (four ghost layers) for all runs, since with three it does not run on levels (star-two-levels/PLAN.md, 5b). Nothing is built.

## 3. The common problem
K = 100, Γ = 2, ρ_c = 7.993·10⁻³, energy evolved, M = 1.4476. Nothing pushes the star but the error of the grid. Boxes of half-width 96, 48, 24 and 12, finest spacing **0.25** and **0.2**, to t = 900: Roemer's second judgement (`soft-checks/runs/migration_refined_h025.toml`, `_h020.toml`). Step a quarter of the finest spacing, RK3; Z4c with κ₁ = 0.02, η = 2.

## 4. Differences that remain
The table of [star-at-rest](../star-at-rest/PLAN.md), section 4, and:

| | GR-Athena++ | Roemer | Can change |
|---|---|---|---|
| derivatives of the spacetime | 6th order | 4th | the spacetime's error |
| step on the coarse levels | the smallest one everywhere | each level its own | the coarse levels' error |
| transfer between levels | its own | its own | matter that crosses the boxes at 12, 24 and 48 |
| the centre | between eight points | on a point | the reading, and the grid's push at the start |

**The start is a difference of its own:** the grid's error decides when the star leaves, and could decide which way. So only times *between* maxima are compared, as in the check.

## 5. Known when this is written
Of this star in the other code: nothing. Of Roemer: intervals 0.828, 0.746, 0.732 ms, heights 0.358, 0.232, 0.202, 0.184 at 0.2; heights 0.309, 0.189, 0.164, 0.153 at 0.25.

**A trial first, at most an hour, its numbers not used:** ten steps of `m025` show whether the grid is accepted (232 blocks), the speed and the memory. The same ten steps with `inputs.py --half` (z ≥ 0 only, mirrored). If the central density and lapse of both are equal to 10⁻¹² of their values, all runs use the half grid and cost half; else the whole grid.

## 6. The gate
At t = 0 the central density is within 1 % of 7.993·10⁻³ and the rest mass within 0.1 % of Roemer's. Not passed: nothing further runs until the reason is known.

## 7. The runs, in this order

| Run | Settings | Finest spacing | Cells | Cell updates | Core hours | On 16 threads | Memory, a guess |
|---|---|---|---|---|---|---|---|
| `m025` | Roemer's (MC, HLLE, floor 10⁻¹⁰, dissipation 0.1) | 0.25 | 3.2 M | 4.6·10¹⁰ | 247 to 281 | 15 to 18 h | 15 GB |
| `m020` | the same | 0.2 | 6.3 M | 1.1·10¹¹ | 602 to 687 | 38 to 43 h | 25 GB |
| `o025` | its own (WENO-Z, LLF, floor 10⁻¹³, dissipation 0.5) | 0.25 | 3.2 M | 4.6·10¹⁰ | 247 to 281 | 15 to 18 h | 15 GB |
| `o020` | the same | 0.2 | 6.3 M | 1.1·10¹¹ | 602 to 687 | 38 to 43 h | 25 GB |

*Speeds, measured:* the first number by 52 000 cells a second and core (star-at-rest/PLAN.md, section 7, this build on one level); the second by 45 600, from the known binary's coarse run, on levels but without matter: 2.6·10¹⁰ updates in 9.9 hours on 16 threads (orbiting-binary/PLAN.md, sections 8 and 9). A star on levels with blocks of this size has not been timed. Half of all this if the trial allows the half grid. Memory is not measured: 2 kB a point with ghost points.
**`o020` runs only if the heights of the pair `m` are *shared* or *in part*, or that pair is not resolved.** Without it: 1100 to 1250 core hours, about three days on 16 threads.

**NRPy beside it, by its own plan:** the trial there (100 points, t = 5, 5 s on four threads) gives 0.6, 2.2 and 9 h for 200, 400 and 800 points, about 47 core hours, a few GB at most (a guess). Four threads. It is the cheaper by far and can run first.

## 8. Criteria (`tools/judge.py`)
**The check's own, unchanged** (`soft-checks/plan_marks.md`, section 6): intervals 0.8395, 0.7610, 0.7480 ± 0.035 ms; heights 0.421, 0.3125, 0.256, 0.2325 ± 0.030 of the initial density. As in Roemer's second judgement the run at 0.2 is judged, and the check is *not resolved* if the two spacings differ by more than a tolerance.

**What counts as alike,** for the four heights at 0.2 with Roemer's settings. The words are read whether or not the pair is resolved, since Roemer's is not either:

| Word | If |
|---|---|
| **shared** | the other code misses all four, and each is within 0.030 of Roemer's |
| **ours** | it meets all four |
| **in part** | anything else |

| GR-Athena++ on our grid | NRPy, far finer | It means |
|---|---|---|
| ours | the papers' numbers hold | the miss is Roemer's; the place and time where the two part is looked for |
| shared | they hold | these settings are not enough at 0.2 in either code; its own settings then say whether others are |
| shared | they do not hold | the published numbers are in question; by D96 a second fine code is asked first |
| ours | they do not hold | no conclusion without a further run |

**Predictions:** *in part* (50 %), *shared* (35 %), *ours* (15 %). Its own settings come closer to the papers than Roemer's settings do (75 %).
**Not concluded:** any cause; the collapse, which passes and is not run.

## 9. Stopping rules
Each run once; restart and crash as in [star-at-rest-check](../star-at-rest-check/PLAN.md), section 9. A run that collapses, or has no four maxima by t = 900, is reported as *not decided*; no push is added, the Author is asked. No setting is tuned. Coarse first; `m025` is read before `m020` starts, only to see that it has four maxima.

## 11. The trial, and the start, 31 December 2026, 00:52
Ten steps of `m025` on 20 threads (EPYC 7663): 232 blocks were accepted. The whole grid took 16.9 GB and the half grid 8.5 GB, at 740 000 and 760 000 cells a second. The central density and lapse of both are the same to all printed digits, so by section 5 all runs use the half grid. `m025` has begun on it; at this speed it takes 8 to 9 hours.

## 12. `m025` read, and the gate, 31 December 2026, 10:05
`m025` ended at t = 900 and has its four maxima: intervals 0.868, 0.759, 0.743 ms, heights 0.361, 0.217, 0.184, 0.165. Nothing is judged before `m020`.

**The gate is not passed by its letter, and the reasons are known.** They were found by calculation from the star's equation (`tools/start.py`); no run was made for it.

| At t = 0 | Asked | Seen | Reason |
|---|---|---|---|
| central density | within 1 % of 7.993·10⁻³ | 3.1 % below | The four cells that are read lie 0.217M from the centre. The exact star has 0.96935 of the central density there, and so do both codes, to five digits. |
| rest mass, against Roemer's | within 0.1 % | 1.53617 against 1.52988, 0.41 % apart | The exact star has 1.53541, and the thin gas in the box adds 0.05 %. GR-Athena++ is 0.05 % above the exact star. Roemer is 0.36 % below: it takes the metric in a cell as the mean of its corners, which by calculation lowers the sum by 0.41 % at 0.25 and by 0.26 % at 0.2. With the thin gas that gives 0.37 and 0.22 %; seen are 0.36 and 0.21 %. |

So both codes start from the same star. Roemer's evolves with a rest mass 0.36 % (0.21 % at 0.2) smaller on the grid, an error that falls with the square of the spacing. The gate's two criteria were asked of the wrong quantities and are left as they stand; whether this difference matters for the heights is not concluded.
**Heights** are over each run's own first value, as section 8 says. That value is 3.1 % below the central density at 0.25 and 2.0 % at 0.2, in both codes.
By section 6 the next run may start: `m020`, on the half grid, about 21 hours.

**`m020` interrupted from outside, 31 December 2026.** The rented computer restarted at 16:53, at t = 393; the run itself had shown no error. By section 9 it went on at 17:46 from its last restart file, t = 350, with the same program, input and 20 threads. The history file and the log up to 393 are kept as `star.hst.to393` and `log.to393`.

## 13. The pair with Roemer's settings, judged 1 January 2027, 04:00: shared
`m020` ended at t = 900 (02:57 UTC). Output of `tools/judge.py`: `results/judged_m.txt`.

| | GR-Athena++ 0.25 | GR-Athena++ 0.2 | Asked | Roemer 0.2 | NRPy, finest | |
|---|---|---|---|---|---|---|
| interval 1, ms | 0.868 | 0.857 | 0.8395 ± 0.035 | 0.828 | 0.797 | met |
| interval 2, ms | 0.759 | 0.773 | 0.7610 ± 0.035 | 0.746 | 0.764 | met |
| interval 3, ms | 0.743 | 0.748 | 0.7480 ± 0.035 | 0.732 | 0.738 | met |
| height 1 | 0.361 | 0.388 | 0.421 ± 0.030 | 0.358 | 0.435 | **missed** |
| height 2 | 0.217 | 0.247 | 0.3125 ± 0.030 | 0.232 | 0.307 | **missed** |
| height 3 | 0.184 | 0.211 | 0.256 ± 0.030 | 0.202 | 0.256 | **missed** |
| height 4 | 0.165 | 0.187 | 0.2325 ± 0.030 | 0.184 | 0.230 | **missed** |

**The check in GR-Athena++ on our grid: failed. The heights: shared.** It misses all four, each within 0.030 of Roemer's. (Predicted: in part, 50 %; shared, 35 %.) Height 1 at 0.2 lies 0.0297 above ours, just inside that limit.
**Read with NRPy by section 8:** all four heights of the papers hold in a code far finer. So these settings are not enough at a spacing of 0.2, in either code. Nothing points to a fault of Roemer's alone. In both codes every height rises towards the papers from 0.25 to 0.2.
NRPy's own verdict is that the papers do not hold for interval 1 alone. Here both three-dimensional codes meet that interval, so nothing is concluded about it.
**Next, as section 7 says:** `o025` and `o020`, GR-Athena++'s own settings, because the heights are shared. Started at 04:02, at the same time and not one after the other: `o025` on 16 threads of a Ryzen 9 7950X3D (the same version of the code, built there), `o020` on the computer of `m020`, which would otherwise stand still. If `o025` has no four maxima, `o020` is stopped.

**`o020` stopped by a full disk, 1 January 2027, 09:50.** At t = 304 the rented computer had no space left for an output file; the run itself had shown no error. Two finished runs, already copied home, had filled the disk. They were removed, and by section 9 the run went on at 10:57 from its last whole restart file, t = 250, with the same program, input and 20 threads. The history file and the log up to 304 are kept as `star.hst.to304` and `log.to304`. It now ends at about 23:30.

## 14. `o025` read, and Roemer with the same settings: written 1 January 2027, before its runs
**`o025`** ended at t = 900 with its four maxima: intervals 0.845, 0.756, 0.739 ms, heights 0.439, 0.326, 0.269, 0.243. At this spacing all seven lie inside the check's tolerances. Nothing is judged before `o020`, which goes on.

**Question:** does Roemer reach the four heights with these settings, as far as it has them? `roemer/h025.toml`, `roemer/h020.toml`: the grids of the failed check, with WENO-Z, a floor of 10⁻¹³, dissipation 0.5, κ₁ = 0.02, η = 2 and a Sommerfeld edge. Two keys, `reset_below` and `cold_below`, are what the guide asks for with a floor below 10⁻¹⁰. The differences of section 4 remain.

**Criteria:** the check's own, unchanged (section 8), read by `soft-checks/tools/judge_second.py --migration`: the run at 0.2 is judged, and the check is *not resolved* if the two spacings differ by more than a tolerance. The papers' numbers were known, and `o025` too. The settings come from the other program and none is tuned, so the result counts. Met: "passed with these settings", with the earlier failure in the same row. Missed: it stays failed, and the list of section 4 is next.

**A second run in the generalized harmonic formulation (D166):** no. The fluid runs only with the Z4c family.

**Stopping rules:** each run once, both in any case. A run that stops or has no four maxima by t = 900 is *not decided*. Roemer 0.18.0, on the graphics card of a rented computer that stands idle while its processor works for another comparison.

**The start, 16:58 and 16:59.** On the first computer both runs ended at once with "no usable graphics card": its card could not be used by any program. No step was made. They were started again on another rented computer with an idle card (RTX 5080), with the same program version and the same files.

**Roemer's `h025` read, 1 January 2027, 18:27,** only to see that it has four maxima. It has: intervals 0.804, 0.738, 0.725 ms, heights 0.346, 0.229, 0.196, 0.180. With Roemer's usual settings the heights were 0.309, 0.189, 0.164, 0.153, and in `o025` 0.439, 0.326, 0.269, 0.243. So the settings close about a third of the gap to the other code at this spacing, and not all of it. Nothing is judged before `h020`.

**Judged, 1 January 2027, 21:05: not resolved, so not passed.** `h020`, by the check's criteria:

| | Roemer, 0.20 | Allowed | Roemer, 0.25 |
|---|---|---|---|
| intervals (ms) | 0.814, 0.744, 0.727 | all three inside | 0.804, 0.738, 0.725 |
| height 1 | 0.386 | 0.391–0.451 | 0.346 |
| height 2 | 0.260 | 0.282–0.342 | 0.229 |
| height 3 | 0.221 | 0.226–0.286 | 0.196 |
| height 4 | 0.201 | 0.203–0.263 | 0.180 |

The heights miss by 1, 8, 2 and 1 % of the lower limit, and from 0.25 to 0.20 two of them move by more than the tolerance of 0.030 (0.040 and 0.031). With Roemer's usual settings they missed by 15 to 26 % of the published value. So these settings bring Roemer close, and it needs a finer grid than GR-Athena++ to get there.

## 15. One finer grid: written 1 January 2027, 21:05, before the run
**Question:** the heights still rise. Are they inside at 0.16, and is the pair 0.20 and 0.16 resolved?
**Run:** `roemer/h016.toml`: `h020` with spacing 1.28 and 153 points. Refined levels need 4k + 1 points, so the boxes are 1.3 % wider than before. Nothing else differs but the output's times and a plane of the density for a film. Roemer 0.18.0, the same card, about 7 hours.
**Criteria:** unchanged, as in section 14: `judge_second.py --migration H016 H020`; `h016` is judged, and the two must differ by no more than the tolerances. **Known:** the two coarser runs. Extended in a straight line they give 0.418, 0.285, 0.240 and 0.218, which is inside, the second height only just. No setting is changed.
**Met:** passed with these settings at this spacing, and the row names the failures at the coarser ones. **Missed or not resolved:** it stays failed, and this is the last spacing; then the lists of D177 for the two programs.
**Prediction:** met 50 %.
**Meanwhile, in any case:** at equal spacing the two programs differ (first height 0.346 and 0.439 at 0.25). Why is a question of its own, for the same lists.

## 16. GR-Athena++ with its own settings passes, 1 January 2027, 23:40
`o020` ended at t = 900 at 23:35 and is judged with `o025` by section 8 (`tools/judge.py`, criteria of the failed check, unchanged):

| | 0.25 | 0.20 | Allowed | |
|---|---|---|---|---|
| intervals (ms) | 0.845, 0.756, 0.739 | 0.843, 0.758, 0.737 | 0.840, 0.761, 0.748 ± 0.035 | met |
| height 1 | 0.439 | 0.429 | 0.421 ± 0.030 | met |
| height 2 | 0.326 | 0.318 | 0.3125 ± 0.030 | met |
| height 3 | 0.269 | 0.264 | 0.256 ± 0.030 | met |
| height 4 | 0.243 | 0.238 | 0.2325 ± 0.030 | met |

**Passed, all seven, and the two spacings agree within the tolerances.** So the published heights can be reached at these spacings, and the fault is in Roemer. **With the same settings, as far as Roemer has them, the two programs approach from opposite sides:** the other one from above (0.439 to 0.429), Roemer from below (0.346 to 0.386). With Roemer's usual settings both were too low alike ("shared").
**What follows.** The lists and formulas of D177 begin now, and do not wait for `h016`: the settings that Roemer does not have (section 14) and everything else that acts on the gas and its gravity. `h016` still decides whether Roemer passes on a finer grid.

## 17. What the gas feels: the coupling carries it. Read 2 January 2027, 04:17
First short run of LISTS.md, section 6: `h025` once more with **one change, `[fluid] coupling = "fourth_order"`**. Roemer's gas lies between the points of the metric. By default each passes to the other the mean of its 8 neighbours; with this option values are carried over at fourth order.

| At 0.25 | First height |
|---|---|
| Roemer, as before | 0.346 |
| GR-Athena++ | 0.439 |
| **Roemer with the option** | **0.445** |
| published, allowed | 0.421 ± 0.030 |

**The gap is closed by 1.07; at least 0.8 was asked: this carries it.** The rest mass at t = 300 is unchanged to 0.001 %.
The second short run (a thinner lower limit of the pressure) is still made, as planned.

**Rules for the two long runs, written before they begin:** `h020_fourth` and `h025_fourth900` go to t = 900 and are judged by section 8, with the seven criteria of the failed check unchanged, as GR-Athena++ was.
- *Both meet all seven:* the check is **passed with this option** (D178): one row, which names the option and says what the default gives. The option was there before this comparison, it has no number to tune, and it came first on the list because it is the largest difference between the programs.
- *One misses one:* it stays failed, and the heights are told.
**Prediction:** both meet all seven: 70 %. The first height at 0.25, 0.445, is 0.006 below the upper limit, so 0.20 has to come down or stay.
**Whether the option becomes the default for stars** is a question of its own, with its own tests; it costs time and the Author decides.
**The second short run, 04:33:** `pressure_floor = 1e-24` closes nothing: 0.3460, the height without it, gap closed 0.00. It is off the list. `h020_fourth` began at 04:33.

## 18. `h016` judged, 2 January 2027: passed with these settings
The run ended at t = 900 at 04:47, after 7.7 hours. By section 15 and the check's own criteria, unchanged since 23 December:

| | Roemer, 0.16 | Allowed | Roemer, 0.20 | Differ by (tolerance) |
|---|---|---|---|---|
| interval 1 (ms) | **0.826** | 0.804–0.874 | 0.814 | 0.012 (0.035) |
| interval 2 | **0.752** | 0.726–0.796 | 0.744 | 0.008 |
| interval 3 | **0.732** | 0.713–0.783 | 0.727 | 0.005 |
| height 1 | **0.411** | 0.391–0.451 | 0.386 | 0.025 (0.030) |
| height 2 | **0.2831** | 0.2824–0.3424 | 0.260 | 0.023 |
| height 3 | **0.239** | 0.226–0.286 | 0.221 | 0.018 |
| height 4 | **0.216** | 0.203–0.263 | 0.201 | 0.015 |

**All seven are inside and the two spacings agree within the tolerances.** The two criteria of the collapse were met in the first judgement and are not repeated. So the check is passed with these settings at the spacing 0.16.
- **Narrow:** the second height lies 0.0007 above its lower limit. All heights still rise towards the papers' values as the grid is refined.
- **Why it counts:** the settings are those of the other program and none was tuned; the spacing, the criteria and "this is the last spacing" were written down before the run (D163, D178).
- **What the row must also say:** with Roemer's usual settings the heights miss by 15 to 26 % at 0.2, and with these settings by 1 to 8 % of the lower limit at 0.2.
- **Rest mass:** 3.0 % lost by t = 900 (7.7 % with the usual settings at 0.2), reported, not judged.
- *The prediction* was "met 50 %". Extended in a straight line, 0.418, 0.285, 0.240 and 0.218 were expected.
- **Film (D40):** `tools/render_bounce_film.py`, from the run's 141 planes.
- **The difference between the programs at equal spacing stays the question of section 17;** its two long runs go on. They now decide whether the coarser grids suffice with `coupling = "fourth_order"`, not whether the check passes.

**Two cards, 2 January 2027, 05:09.** `h025_fourth900` was started on the rented RTX 5080, whose card stood idle, with the same version (0.18.0, 299bf254) and the same file; `h020_fourth` goes on on the RTX 4090. The queue's own copy of `h025_fourth900` was taken out, so that it reports a missing file. Nothing else changes.

## 19. The two long runs: all seven met at 0.2 and at 0.25. Judged 2 January 2027, 07:43
`h020_fourth` and `h025_fourth900`: the settings of sections 15 and 16 and `[fluid] coupling = "fourth_order"`, judged by section 8 with `judge_second.py`.

| Number | Allowed | **0.2, judged** | 0.25 | Differ by |
|---|---|---|---|---|
| time 1, ms | 0.804–0.874 | **0.843** | 0.848 | 0.004 |
| time 2, ms | 0.726–0.796 | **0.758** | 0.754 | 0.004 |
| time 3, ms | 0.713–0.783 | **0.737** | 0.737 | 0.001 |
| height 1 | 0.391–0.451 | **0.437** | 0.445 | 0.009 |
| height 2 | 0.282–0.342 | **0.321** | 0.330 | 0.009 |
| height 3 | 0.226–0.286 | **0.267** | 0.273 | 0.007 |
| height 4 | 0.203–0.263 | **0.241** | 0.246 | 0.006 |

**With this option Roemer reaches the published numbers on the grids on which GR-Athena++ does,** and like GR-Athena++ it now comes from above. No number is close to its limit; without the option the second height passed at 0.16 by 0.0007. The prediction was "both meet all seven: 70 %".
- **The check was passed before and stays passed;** this is a cheaper way to it. The collapse was not repeated with the option.
- **Rest mass:** the run at 0.25 loses 2.3 % by t = 900; reported, not judged.
- **Film (D40): none of its own.** It would show the same bounce as `tools/render_bounce_film.py` already does.
- **Open:** whether the option becomes the default for stars. That needs tests of its own, and the Author decides.
