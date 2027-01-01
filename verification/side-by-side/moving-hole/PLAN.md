# A moving black hole, cut out of the grid, in SpECTRE and in Roemer: plan and criteria, before any run

31 December 2026, third version (decisions D109 and D121). **Nothing has been run for this in either code, in any version.**
Row "A moving black hole, cut out of the grid" of the generalized-harmonic area: in the gauge of the start data our run at a tenth of the speed of light stops at 39M on a spacing of 0.2M and at 15M on 0.1M.

*What changed, and why.* The second version (30 December, commit fa236562) began from a Kerr–Schild hole in the harmonic gauge. That hole is not at rest in harmonic coordinates: a calculation without either code (`tools/coordinates.py`) shows its horizon shrinking from 2M to 0.41M in the first 11.5M. The hole at rest would have been a hard test by itself, and only ratios in time could be judged.
**The Author has therefore approved a better start: the hole in harmonic coordinates from the beginning, in both codes.** Nothing shrinks, and the exact solution is known at all times. The old start, with its inputs and its judge, stays in that commit as a later option.

**1. Question.** A hole is cut out of the grid and moves for 50M at a tenth of the speed of light. From the *same* exact solution, in the *same* gauge: does SpECTRE follow it, and does Roemer? No cause is named here.

**2. The codes.**
- **SpECTRE** v2026.11.17 (be70623a, the newest release on 31 December), MIT licence, `EvolveGhSingleBlackHole`. It has the harmonic hole at rest, without a speed, and no wrapper that sets a solution in motion; its development version (c05896b7, still the newest on 31 December) changes nothing in its solutions. So **our own copy gets one more option, `Velocity`**, for this solution. The change takes the hole at rest and applies the Lorentz transformation of section 3 to the metric and its derivatives, at the time asked for. The metric, its time derivatives, the outer edge and the errors all come from that one place. The patch is kept outside this repository, because it derives from SpECTRE's code. Everything else is the release.
- **Roemer** with the harmonic start, written on `next/harmonic-start-0.19` by someone who has not seen SpECTRE's code or this change; its commit is written down here before its first run.

**3. The common problem.** A Schwarzschild hole of mass M = 1 in harmonic coordinates ([Cook & Scheel 1997](https://doi.org/10.1103/PhysRevD.56.4775)). With r the distance from its centre, n the direction from it and a = 2/(1 + r):

g_tt = −(1 − a),  g_ti = a² n_i,  g_ij = (1 + 1/r)² (δ_ij − n_i n_j) + (1 + a + a² + a³) n_i n_j.

For a speed v along x: x' = w (x − v t), y' = y, z' = z, t' = w (t − v x), w = 1/√(1 − v²), and the metric is transformed with it. The horizon is w² (x − v t)² + y² + z² = 1: radius 1M across the motion, 0.995M along it, with the area 16π.
*Checked independently* (`tools/exact.py`, from these formulas alone, half a minute), at 200 random events from 0.75M to 60M, for speeds 0 and 0.1: g^bc Γ^a_bc = 0 to 2·10⁻¹⁵; the Ricci tensor and the constraints vanish to 10⁻¹¹; ∂_t g = −v ∂_x g to 10⁻¹⁶; the outgoing light rays on the horizon above do not expand (to 2·10⁻¹³) at t = 0 and at 37M.

| | Both codes |
|---|---|
| start | this solution, metric and time derivatives, at the origin; speed 0 or 0.1 along x |
| gauge | harmonic, H = 0, which the solution satisfies at all times |
| equations | generalized harmonic, γ₀ = 1 everywhere |
| outer edge | 89.6M: nothing from there reaches the hole before the end |
| cut-out | a sphere that follows the horizon's centre and size |
| end | judged at 50M; the moving hole has then gone 5M |

**4. What cannot be matched**

| | Roemer | SpECTRE | What it can do |
|---|---|---|---|
| method, grid | finite differences of order 4; six nested cubes of 57 or 113 points a side, spacing **0.1 or 0.05M** at the hole | seven shells of 24 elements, **7³ or 9³ points** an element | the main difference |
| cut-out | points appear and vanish; time derivatives copied outwards; radius 0.6M | the grid itself moves; no condition imposed; radius 0.75M | the second main difference |
| γ₁, γ₂ | do not exist: the equations are of second order in space | −1; 0.001 plus a Gaussian of height 1 and width 11.3M (its example's) | act on constraints that ours does not have |
| dissipation | 0.5, as in the row; with the shift term | none; a filter on the highest modes | not matched |
| outer condition | outgoing-wave rule | the exact moving solution | cannot reach the hole in time |
| step | 0.4M and 0.2M on the coarsest cube, halved from cube to cube; Runge–Kutta 4 | adaptive, tolerance 10⁻⁸; Adams–Moulton 4 | small |
| constraint measured | within the smallest cube, from 2M to 2.4M or 2.6M | from 1.5M to 2.4M of the hole | so only ratios of it are judged |
| place of the hole | the horizon's centre | the centre of the cut-out, which its control keeps on the horizon's; the program does not write the horizon's own | small |

The spacings give 10 and 20 points in the horizon's radius. The row's 0.2M and 0.1M gave the same, as its horizon has the radius 2M.

**5. What has been seen.** Ours: the row's results, from the Kerr–Schild start in its own gauge. SpECTRE: a Kerr–Schild hole [at rest](../spinning-hole/PLAN.md). Neither code has been seen with this start.

**6. The gate.**
(a) The change to SpECTRE: its formulas agree with `tools/exact.py` to 6·10⁻¹⁵ at 60 random points, read line by line into another language (done); compiled, they must agree to 10⁻¹².
(b) All inputs are accepted (`run.sh check-spectre`, `check-roemer`). They have not met either program yet; a correction of a setting is noted here and is not a result.
(c) At t = 0 SpECTRE's error of the metric is at most 10⁻¹², and its gauge constraint falls at least fourfold from the coarse grid to the fine one, at rest and in motion (`judge.py` reads it from the runs).
(d) The hole **at rest** stands (section 8) in both codes. Otherwise there is **no answer**, and the moving hole is not run.

**7. The runs** (`tools/inputs.py` writes the eight input files, `tools/run.sh` runs them). In each code: at rest on the coarse grid, at rest on the fine one; `judge.py FOLDER gate`; then speed 0.1 on the coarse grid and on the fine one. The two codes can run at the same time.
In Roemer's files the name of the start is a marked blank, `<<NAME OF THE HARMONIC START …>>`, which `roemer check` refuses: `inputs.py` takes the name as its last argument.

**8. Criteria, the same for both codes** (`tools/judge.py`, tested on made-up data in both formats by `test_judge.py`). The limits are our own; they are set here, before any run. A speed **stands** if both of its runs meet the first four and the pair meets the fifth:

| | Criterion | Reason |
|---|---|---|
| finite | finite values to 50M | the row's own criterion |
| mass | the horizon is found to the end; from 40M to 50M its irreducible mass is within 1 % of 1 | exact: 1 |
| place | from 40M to 50M the hole is within 0.1M of x = v t | exact; 0.1M is our coarse spacing, and 2 % of the way |
| no growth | the errors' mean over 40M to 50M is at most 3 times the mean over 15M to 25M: gauge constraint, and error of the metric | an error of place that grows in proportion to time gives 2.25; a runaway gives more |
| it converges | from the coarse grid to the fine one the late error of the metric falls at least 4 times | half the spacing: 16 at order 4, 4 at order 2 |

An error below 10⁻⁶ counts as met in the last two rows: there SpECTRE's step control, not its grid, can set the error.
*Error of the metric:* the root of the volume mean of the sum, over the ten independent components g_ab, of (computed − exact)², from 1.5M to 2.4M from the hole's exact centre. SpECTRE writes it. **Roemer does not write it yet.** It is asked for; its name goes into `judge.py` before the first run of either code. If it is not there by then, the gauge constraint takes its place in both codes, in both rows, and that is written here.

A code **stands** if both speeds stand; it **fails** if the hole at rest stands and the moving one does not.

| SpECTRE | Roemer | It means |
|---|---|---|
| stands | fails | The miss is ours: this moving hole can be followed. Next: where and when ours first departs from the exact solution, in a plan of its own. |
| stands | stands | From this start both can do it. The row stays failed for its own start and gauge. A new row may say "passed for a hole in harmonic coordinates", with the old failure told in it. |
| fails | fails | No evidence of a fault that only ours has. The Author decides what the row should ask for. |
| fails | stands | Ours needs no repair for this start; the new row as above. It is no proof that SpECTRE is wrong: its settings and the added option are ours to answer for. |
| the gate is not passed in one of them | | **No answer.** That comes first. |

Reported, not judged: the fall of the constraint; whether only the coarse grid fails (then a third grid would tell).
*Not concluded:* which difference in section 4 is responsible; anything about other speeds, the row's own gauge, or two holes.

**9. Stopping rules, time, prediction.** If the hole at rest fails in one code, that code runs nothing more until the Author has seen it. Six hours a run at most. No criterion moves after the first run.

| | Coarse run | Fine run | All four | Memory |
|---|---|---|---|---|
| SpECTRE | 3 to 9 core-hours | 10 to 31 | **26 to 80 core-hours**: 2 to 7 hours on 12 cores | below 10 GB |
| Roemer | about 3 minutes of an RTX 4090 | about 45 | **1.5 to 3 card-hours** | about 2 and 12 GB on the card |

*What it rests on.* SpECTRE: 2.5 and 8.8 s per M were measured for five shells at rest on 12 threads. Seven shells give a factor 1.4; the moving grid, horizon searches, control and the shorter steps of a smaller inner shell are a *guessed* factor 5 to 15. Roemer: 9.4 million point updates a second were measured on the RTX 4090; the runs need 1.5 and 24 thousand million. The upper end is for the horizon search at every step, a guess. The first run of each code replaces these figures.
*Prediction:* SpECTRE stands and Roemer fails 40 %; both stand 30 %; no answer 25 % (the hole at rest in Roemer 15 %, a setting of SpECTRE's control 10 %); the rest 5 %.

## 1. The hole at rest in SpECTRE, 31 December 2026, and a check of ours that could not be passed
Both grids ran to 50M. The coarse one took 625 s and the fine one 1128 s, on 8 threads or fewer. The coarse one stopped with a memory error in its first second fourteen times before it started.

| Grid | Mass off by | Place off by | Gauge constraint, late | Metric off by, late |
|---|---|---|---|---|
| coarse | 1.3·10⁻⁶ | 2.2·10⁻⁶ M | 5.1·10⁻⁶ | 1.4·10⁻⁵ |
| fine | 6.0·10⁻⁸ | 1.3·10⁻⁷ M | 5.5·10⁻⁸ | 7.2·10⁻⁸ |

Every criterion for the runs is met at rest. **The check (c) of the start was missed as it is written.** It asks that the gauge constraint at t = 0 falls fourfold between the grids, but it is 1.1·10⁻¹⁶ on both: the start has it at rounding, where nothing can fall. The check guards against a wrong start, and this start is right.
**Changed after this was seen:** (c) also counts as met when both constraints are at most 10⁻¹², the limit it already sets for the metric. No criterion for the runs is changed. SpECTRE's moving hole does not begin before Roemer's hole at rest is judged.

## 2. Before Roemer's first run, 31 December 2026
- **The start** is `kind = "harmonic_schwarzschild"` of `next/harmonic-start-0.19` (bbf8086e). Its writer has seen neither SpECTRE's code, nor our change to it, nor this folder.
- **The error of the metric** is written by the observer `metric_error`, with the definition of section 8. It was not ready before SpECTRE's hole at rest ran. By section 8 the constraint alone would then judge.
  We take the stricter way: the error of the metric is judged in both codes. SpECTRE's hole at rest is known to meet it (1.4·10⁻⁵ on the coarse grid, 7.2·10⁻⁸ on the fine one); of Roemer nothing is known at these settings.
- **What the writer's own tests told:** at rest, with three levels and 0.1M at the hole, the horizon's radius stays within 0.04 % to t = 4M. In motion at that spacing the horizon was lost at 4M. The criteria and settings here are not changed for it.
- **The card** is a rented RTX 5080, with the repair of release 0.18.0 for these cards (branch `try/harmonic-start-card`).

**Coarse grid at rest, 31 December, 02:39:** it ran to the end in 316 s and meets every criterion (mass off by 3.8·10⁻⁵, place by 1.1·10⁻⁵ M, constraint 6.3·10⁻⁵ then 7.2·10⁻⁵, metric 6.3·10⁻⁵ then 1.5·10⁻⁴). **The fine grid did not start:** it needs about 22.9 GB of card memory (fitted from three smaller grids), not the 12 GB of section 9, and the RTX 5080 has 16. It runs on our RTX 4090 instead. This is no result.

## 3. The gate is passed by both codes, 31 December 2026, 05:23
Roemer's fine grid at rest ran to 50.4M in 6041 s on the RTX 4090, with other work on the processor.

| Roemer at rest | Mass off by | Place off by | Constraint, early then late | Metric off by, early then late |
|---|---|---|---|---|
| coarse | 3.8·10⁻⁵ | 1.1·10⁻⁵ M | 6.3·10⁻⁵, 7.2·10⁻⁵ | 6.3·10⁻⁵, 1.5·10⁻⁴ |
| fine | 1.2·10⁻⁶ | 5.9·10⁻⁹ M | 2.7·10⁻⁶, 2.8·10⁻⁶ | 3.4·10⁻⁶, 8.1·10⁻⁶ |

The late error of the metric falls 18 times between the grids and the constraint 25 times. Every criterion is met, so by section 9 the moving hole may run in both codes. SpECTRE's coarse run began at 05:26. Roemer's two runs wait for the tests of release 0.18.0 on the same card.

## 4. SpECTRE's moving hole, first try: both grids stopped at 10M, by a setting of ours. 31 December 2026, 05:51
**What was seen.** The two runs ended at 10.0M with "Horizon find failed … Negative radius". The solution itself was sound then: on the coarse grid the gauge constraint in the whole domain was 2.3·10⁻⁷ and had stayed so, the error of the metric was 1.1·10⁻⁵ and falling, and the two searches that steer the cut-out still found the horizon at 10.03M.
**What stopped them.** SpECTRE makes a separate search for the horizon's mass. We gave it the centre x = 0, and that centre stays fixed in space: the output has x = 0 at every time. A surface is described there by its distance from the centre in every direction. At speed 0.1 the hole has moved by 1M at 10M, which is the horizon's own radius, so the centre lies on the horizon and no such description exists. The mass had already come out worse as the centre neared the surface (1.0003 at 8.5M, 1.0006 at 9M).

**What is changed, in the input files only:**
- The search for the mass runs from 40M to 50M, where the criterion reads it, and its centre is x = 4.5M, the middle of the hole's way in that time. The hole is then never more than 0.5M away from it.
- The two searches that steer the cut-out keep their settings. They move with the hole and run from the start to the end; if one of them fails, the run stops. They show that "the horizon is found to the end".
- No criterion, grid, tolerance or gauge changes, and the hole at rest is untouched.

This was decided after the first try was seen, and before any moving hole ran in Roemer. By section 8 SpECTRE's settings are ours to answer for, so the first try does not count as "fails". It is kept in the folders `v1_coarse_first` and `v1_fine_first`. If SpECTRE stops again, that counts, and the Author sees it before anything else is changed.

## 5. SpECTRE's moving hole, second try: both grids ran to 50M, but the mass was not recorded. 31 December 2026, 07:20
**What was seen.** Both runs went to 50M and ended normally. The two searches that steer the cut-out found the horizon to the end. At 49.92M the hole is at x = 4.99197M on the coarse grid and 4.99196001M on the fine one; the exact place is 4.99196018M. The constraints stay level (the gauge constraint near the hole is 5.0·10⁻⁶ on the coarse grid and 5.5·10⁻⁸ on the fine one).
**What is missing.** The criterion on the mass cannot be read: the search for the mass wrote nothing. The log shows that it was called at time 0, where its centre x = 4.5M is far from the hole, and never came back from there; no later call was carried out. Our input asked for "every 5 steps, offset 400", and the call at time 0 shows that this does not mean "not before step 400".
**What follows.** No word yet. The runs did not stop, but the input would have to be changed a second time, so the Author decides first. Proposed: name the times of the search one by one (40M to 50M in steps of 0.5M), change nothing else, and run both grids again (about 45 minutes). The runs of this try are to be kept as `v1_coarse_second` and `v1_fine_second`.
**Decided by the Author, 31 December 2026:** yes. The third try began at 07:23 with the times named one by one; the change was tried on the input files first, and nothing else in them differs.

## 6. SpECTRE's moving hole, third try: the mass was not recorded again; why, from six short tests. 31 December 2026, 08:35
**What was seen.** The coarse run went to 50M. The search for the mass was called at 40M and never came back. The fine run had the same setting and was stopped at about 2M.
**Short tests,** the same input on the coarse grid to 2M, with the search at 1, 1.5 and 2M. The hole is at x = 0.1M at 1M.

| Centre of the search | From the hole at the first call | First call at | Result |
|---|---|---|---|
| 0.15M | 0.05M | 1M | mass within 6·10⁻⁶ of 1 |
| 0.4M | 0.3M | 1M | mass within 6·10⁻⁶ of 1 |
| 0.65M | 0.55M | 1M | nothing recorded |
| 0.65M, first sphere of radius 1.5M in place of 1.05M | 0.55M | 1M | nothing recorded |
| 0.65M, first sphere of radius 1.5M | 0.65M | 0 | nothing recorded |
| 0.3M | 0.2M | 1M | none: the program stopped at its start eight times, as it does now and then with any input |

So the late start does no harm. The first call must be near the hole; our centre x = 4.5M was 0.5M away from it at 40M. Later calls go on from the last surface: in the first try the mass was still right to 1.1·10⁻⁴ when the hole was 0.75M from the centre, at 7.5M.
**Proposed for a fourth try:** the centre at x = 4.25M and nothing else changed. The hole is then 0.25M from it at 40M and 0.75M at 50M. No criterion changes. Both grids run again, about 45 minutes; the runs of the third try are kept as `v1_coarse_third` and `v1_fine_third`. The Author decides first. Roemer's own runs do not depend on it.
**Agreed by the Author,** 31 December, 09:57. The fourth try starts with the centre at x = 4.25M.

## 7. SpECTRE's moving hole, fourth try: the mass is recorded. 31 December 2026, 10:37
Both runs went to 50M, the coarse one in 894 s and the fine one in 1397 s. The horizon's mass from 40M to 50M is within 1.01·10⁻⁴ of 1 on the coarse grid and within 1.03·10⁻⁴ on the fine one. Up to 48M both are within 1.0·10⁻⁵; then the distance grows on both grids alike, as the hole goes away from the fixed centre of the search. Nothing is judged before Roemer's two runs.

## 8. Roemer's moving hole, and the word. 31 December 2026, 17:45
Both runs were made on the RTX 4090 with the code of commit 5dc71d2ab1ac, once each, between 17:25 and 17:37. Both stopped with "the determinant of the spatial metric is negative", at points inside the horizon on the finest level.

| Roemer, moving | Ends at | Metric off by, at 1M (coarse: 1.2M), at 2M, last | Gauge constraint, first and last | Horizon |
|---|---|---|---|---|
| coarse, 0.1M | 4.8M of 50.4M | 2.8·10⁻⁵, 8.9·10⁻⁵, 6.4·10⁻⁴ | 4.4·10⁻⁵, 2.1·10⁻² | not found from 4.4M on; mass 0.26 % low at 4.0M |
| fine, 0.05M | 3.0M of 50.4M | 3.8·10⁻⁷, 1.9·10⁻⁶, 4.7·10⁻⁶ | 2.4·10⁻⁶, 2.3·10⁻³ | found to the end; mass 0.018 % low at 3.0M |

`tools/judge.py` says: **SpECTRE stands, Roemer does not: the miss is ours.** Roemer misses "runs to the end", "mass" and "place" on both grids. The hole at rest met every criterion on the same grids, so the difference comes with the motion.
What the numbers show and no more: the error of the metric at 2M is 47 times smaller on the fine grid, but the fine run ends earlier. The writer had said beforehand that this program does not yet support a cut-out that moves, and the guide says so too.
By the plan's table of answers the next step is a plan of its own: where and when ours first departs from the exact solution. No cause is named here.

## 9. Plan: where and when our moving hole first departs from the exact solution. 1 January 2027, before any run of it
**Question.** At what distance from the hole, and at what time, does the error of the metric first become clearly larger in motion than at rest? This is the step that section 8 names for "SpECTRE stands, Roemer fails". SpECTRE has run on both grids, so nothing is missing from another code.
**Runs.** The four of section 7 again (at rest and at speed 0.1, coarse and fine), with the same program (5dc71d2ab1ac) and the same files but for two things: they end early, at 4.0M on the coarse grid and 2.8M on the fine one, before the moving runs stopped; and `metric_error` is written for six shells about the exact centre, at every step of the coarsest cube.

| Shell | From, to | What lies there |
|---|---|---|
| a | 0.7M to 0.9M | the first points outside the cut-out (radius 0.6M) |
| b | 0.9M to 1.1M | the horizon |
| c | 1.1M to 1.5M | just outside it |
| d | 1.5M to 2.4M | the shell of sections 3 to 8 |
| e | 2.0M to 2.7M | next to the edge of the finest cube, 2.8M from its middle |
| f | 3.0M to 5.0M | the next coarser cube |

**Check first:** shell d must give the numbers of section 8 (moving) and section 3 (at rest), digit for digit. Otherwise there is no answer.
**Departure** of a shell: the first time at which the error in motion is at least 3 times the error at rest, on the same grid and at the same time, and stays so to the end of the run.
**The word** (`tools/where.py`), for the two grids together:
- **"from the cut-out"**: on both grids shell a departs, no shell departs before it, and at the time it departs the ratio is largest in a.
- **"from elsewhere"**: on both grids the same other shell departs before a, or has the largest ratio at that time.
- **"not decided"**: everything else.

**What follows.** "From the cut-out": the plain copying of time derivatives at a moving cut-out is not repaired. Our [research on moving cut-outs](../../../research/moving-excision/README.md) tried every such closure on a simpler field and none stood in motion; its route, shells that move with the hole, is then the repair, and this problem is its test. "From elsewhere": that place gets a plan of its own before any change. "Not decided": the numbers are written down, and the Author sees them before more is run.
**Not concluded:** which formula is at fault; anything about other speeds.
**A second run in another formulation (D166): no.** These runs are in the generalized harmonic formulation already, and a cut-out hole exists only there in Roemer.
**Time:** about 15 minutes of the RTX 4090, when it is free. No saved states are needed. **Prediction:** "from the cut-out" 75 %, "not decided" 20 %, "from elsewhere" 5 %.

## 10. Judged, 1 January 2027, 06:37: "from the cut-out"
All four runs reached their ends. Shell d repeats the earlier runs digit for digit, at rest and in motion, on both grids. `tools/where.py` says **from the cut-out**.

Error of the metric in motion over the error at rest, fine grid (0.05M):

| Shell | Departs at, coarse | Departs at, fine | Ratio at 0.2M | at 1M | at 2M | at 2.8M |
|---|---|---|---|---|---|---|
| a, 0.7M to 0.9M, next to the cut-out | 0.4M | 0.2M | 344 | 419 | 902 | 2040 |
| b, 0.9M to 1.1M, the horizon | 0.4M | 0.2M | 5.7 | 48 | 116 | 283 |
| c, 1.1M to 1.5M | 0.4M | 0.6M | 1.0 | 8.9 | 30 | 47 |
| d, 1.5M to 2.4M | 1.6M | 2.8M | 1.0 | 1.1 | 2.2 | 3.1 |
| e, 2.0M to 2.7M, edge of the finest cube | never | never | 1.0 | 1.0 | 1.0 | 1.0 |
| f, 3.0M to 5.0M, next cube | never | never | 1.0 | 1.0 | 1.0 | 1.0 |

- **It begins at the first output,** next to the cut-out, and moves outwards shell by shell. Near the edge of the finest cube and beyond, a moving hole is followed as well as one at rest.
- In shell a the error is large from the start, 0.0074 at 0.2M, and it is ten times larger on the coarse grid at 0.4M.
- From shell d outwards nothing is wrong with the equations, the gauge, the boxes or the outer edge in these runs.

**What follows** (section 9): copying time derivatives at a moving cut-out is not repaired. The repair is grid shells that move with the hole, the route of the [research on moving cut-outs](../../../research/moving-excision/README.md), and this problem is its test, with the criteria of section 8 unchanged.
