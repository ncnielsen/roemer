# The spinning hole of check 5 beside SpECTRE: plan and rules, before any run

26 December 2026 (decisions D109 and D121). Nothing of SpECTRE's has been built or run for this yet.

## In short
Check 5 failed: a hole of spin (0.1, 0.2, 0.3)M, cut out of the grid at 1.5M, in the generalized harmonic formulation, stands to 1000M, but its constraint error grows by 148, 361 and 256 % on the three grids. 1 % is allowed.
SpECTRE solves the same equations with a more accurate method. It runs the same hole, on two resolutions, **with our settings and with its own.** We compare where and when the two errors part. No cause is named here; that place names it.

**Answer, 28 December (section 15):** the hole grows in SpECTRE too, at the hole as well. That is no evidence of a fault of ours, and it does not clear our program: the two growths look different. The check stays failed.

## 1. What is known before
- Ours: `../../new-checks-0.16c/results`. The error of the metric grows too, on the coarsest grid from 6.3·10⁻³ to 2.4·10⁻².
- A published run of this hole by another spectral code of the same group holds to 0.7 % for 10 000M (check 5's source, arXiv:gr-qc/0512093), with an outer edge that preserves the constraints.
- From SpECTRE: only its example input and its documentation have been read. **None of its numbers for this problem is known to us.**

## 2. The runs
**Code:** SpECTRE v2026.11.17, `EvolveGhSingleBlackHole`, built in the project's own container image (`deploy`), on the processor. Example input: `tests/InputFiles/GeneralizedHarmonic/KerrSchild.yaml`.

| Run | Outer edge at 32M | Damping of the constraints |
|---|---|---|
| **A** | exact values, as ours (`DirichletAnalytic`) | γ₀ = 1/M everywhere, **as ours** |
| **B** | exact values | **its own**, from the example: γ₀ = 0.001 + 3 exp(−r²/(11.3M)²) |
| **C** | **preserves the constraints** (`ConstraintPreservingBjorhus`, with the physical part) | its own |

Each on two resolutions, the coarse one first: six runs. γ₁ and γ₂ exist only in its first-order form of the equations; they stay as in the example.
**Correction, 1 January 2027** (table above, run A): "as ours" holds for the exact values, not for how they are imposed. SpECTRE corrects only the incoming fields; Roemer holds all fields in the last three layers ([LISTS.md](LISTS.md), 3.5).

**The same in all:** start data (Kerr in Kerr–Schild coordinates, the same spin), gauge (the exact solution's source function, held fixed), cut at 1.5M with nothing imposed there (`DemandOutgoingCharSpeeds`), end at 1000M.
**Grid of SpECTRE:** a ball cut into five shells with faces at 1.5, 2.1, 4.2, 8.4, 16 and 32M, each of 6 × 4 elements. Coarse 7 points an element and direction, fine 9. The face at 2.1M is there because our measure begins at that radius.

**What stays different**

| | SpECTRE | Roemer |
|---|---|---|
| form of the equations | first order in space and time | second order in space |
| method | discontinuous Galerkin, error falls exponentially | finite differences, 4th order |
| outer edge | sphere of 32M | cube, 32M to each face |
| grid | shells that follow the sphere | four nested cubes |
| dissipation | its filter from the example | 0.1 |

**Correction, 1 January 2027** (table above): the filter does not act like our dissipation. It removes the highest coefficient of each element's polynomial, one in each direction, after every step. Missing from the table: our shift term, the copied rates at the cut and the joins of the boxes ([LISTS.md](LISTS.md), 2 and 3.7).

So the sizes of the errors are not compared, only their growth, and where it is.

## 3. What is recorded
**SpECTRE:** every 2M the norm of the gauge, three-index and four-index constraints and of the error of the metric, over all and for each shell alone; every 50M all fields.
**Ours,** a repeat of check 5's coarse and middle grid (0.2M and 0.133M) with the same program and settings, asked of the coordination session:
1. **Every 2M a table by shell**, faces at 1.5, 2.1, 4.2, 8.4, 16 and 32M and the corners outside 32M as a seventh row; points covered by a finer box left out, as in check 5. For each shell: number of points, ∫|C|², ∫|g − exact|², the largest of both and where (x, y, z).
2. **The same table by distance from a face of a box:** points within 4 cells of a face where two boxes meet, on either side; points within 4 cells of the cut; within 4 cells of the outer face; all others.
3. **The fields themselves** (the ten g_ab, the four C_a, the coordinates' origin and spacing, every level, double precision) at 0, 50, 100, … 1000M: about 0.7 GB for the coarse grid and 2.2 GB for the middle one.
4. The columns of check 5. **They must repeat its csv file;** if not, stop and tell.

**As written by the coordination session,** 26 December (branch `diag/spinning-hole-map-0.16`, `new_checks_spin`, mode `map`), before any run of either code. Two things differ from this list: *near a join* is counted round the place where the points of one level give way to the next, 4 cells inside the finer box's face; and the shells leave out the four points next to the outer face, which stand under *outer* in the table of places. On the middle grid the tables come every 5M, because 2M is not a whole number of its steps.

## 4. The rules
**Growth** of a run: its mean constraint error from 900M to 1000M over that from 100M to 200M, minus one, outside r = 2.1M, as criterion 5b. For SpECTRE the gauge constraint, which is the one ours has; the other two beside it.

| Word | Growth |
|---|---|
| **holds** | at most 1 %, the criterion of check 5 |
| **grows** | at least 50 %, a third of our least growth |
| **unclear** | between; the number is given and no conclusion is drawn |

A word counts only if both resolutions give it. If they differ, a third (11 points) decides. A run that ends early for a numerical reason *grows*. If time is short, a run may stop at 300M or later: then the two windows are the last 100M and 100M to 200M, ours are read at the same times, and *holds* is written with that time.

| A | B | C | It means |
|---|---|---|---|
| holds | holds | holds | the growth is something of ours. Where: section 5 |
| grows | grows | holds | exact values at the outer edge make the growth, in their code too |
| grows | holds | holds | our damping makes it, together with exact values at the edge |
| grows | grows | grows | these equations with these start data and this gauge grow in both codes |
| any other | | | no conclusion without a further run, planned first |

"In their code too" is not yet "for the same reason in ours": that needs section 5 to agree.

## 5. Where and when the two part
For both codes, by shell and time, the constraint error and the error of the metric. **The growth begins** in the shell, and in ours in the class of section 3.2, whose mean over 20M is the first to stay above 1.5 times its own mean from 100M to 200M until the end of the run. Named *begins there* only if it is first by at least 20M on both grids; otherwise the report says that no one place is first.
Also given: the shell with the largest share of the integral at 200, 500 and 1000M, and maps on the plane y = 0 at the same three times.
**After this,** and not before, the place gives a suspect, and only then a run that tests it is planned (D121).

## 6. Predictions
C holds, since the published run did. B holds. A: no prediction. In ours the growth begins in the outer shells on neither grid first by a clear margin. The last one is a guess.

## 7. Time, memory, order
**Estimates; nothing is measured yet.**

| Step | Time | Memory |
|---|---|---|
| the image, unpacked without administrator's rights | running | 6 GB to fetch, about 20 GB on the disk |
| building the one program, 8 jobs | 1 to 3 h | up to 30 GB |
| trial, 1M on each grid: speed, and that a tenth of the step gives the same | 10 min | |
| coarse, 41 000 points | 1 to 3 h a run on 16 threads | under 10 GB |
| fine, 87 000 points | 3 to 8 h a run | under 10 GB |

In all 12 to 36 h of the processor. If the trial says more than that, A and C come first at both resolutions, and the end moves to 300M before anything is left out.
Order: after the Toolkit runs and the suites, at low priority: coarse A, B, C, then fine A, B, C. Watchdog of three times the measured time. No setting is changed after the first full run; what the trial forces to change (names of options, shells, steps) is written here first.

## 8. Clean room
Read by this session: the example input, the documentation of the boundary conditions and of the damping functions. No source. If source is read later, the register gets it the same day.

## 9. The trial, 26 December, 13:47, before any full run
Built in its image in 7 minutes (with three processor features switched off that the image's own computer had not). Files: `tools/inputs.py` from the project's example, `tools/run.sh`.
- **Step:** the coarse grid A to 4M with a tenth of the largest allowed step gives the same constraints and errors to six digits. The example's step control is kept.
- **Time,** 12 threads beside other work: coarse 2.5 s, fine 8.8 s for 1M, so about 45 minutes and 2.5 hours a run, **10 hours for all six**, not 12 to 36. All go to 1000M.
- At 4M the errors of the metric outside 2.1M are 1.7·10⁻⁶ (coarse) and 2.0·10⁻⁸ (fine), so the method converges. Nothing about growth can be read from 4M.
- **Constraint and error** are its `L2IntegralNorm` (root of the integral over the volume), for the four outer shells together (r > 2.1M) and for each shell. The rules use only ratios in time, so its normalisation does not matter.
- The program stops now and then with a memory error in the first second, before anything is computed; it is then started again, at most five times, and that is recorded. Once it has begun to compute, no run is repeated.

## 10. Where and when ours begins to grow, 26 December, 14:30 (nothing of SpECTRE's has been read yet)
The repeat of check 5's coarse and middle grid gives its csv files byte by byte. By section 5 (`tools/begins.py`, `results/ours_begins.txt`), the time from which a shell stays above 1.5 times its own mean of 100M to 200M:

| Distance from the hole | Coarse: constraint | metric | Middle: constraint | metric |
|---|---|---|---|---|
| 1.5M to 2.1M (inside the horizon) | 860 | 680 | **240** | **220** |
| 2.1M to 4.2M | 880 | 680 | **460** | **200** |
| 4.2M to 8.4M | 980 | 680 | – | 500 |
| 8.4M to 16M | 960 | 800 | 980 | 680 |
| 16M to 32M | **780** | 740 | 780 | 760 |

- **By the rule no one place is first,** because the two grids do not say the same: on the coarse one the constraint rises first in the outermost shell.
- **On the middle grid the growth begins at the hole and arrives farther out later:** 200M to 240M up to 4.2M, 500M, 680M, 760M outwards. There the constraint inside the horizon grows by 985 % to the end, from 2.1M to 4.2M by 556 %, farther out by 41 to 169 %.
- **My prediction** (the outer shells, on neither grid by a clear margin) is wrong for the middle grid.

## 11. SpECTRE's three coarse runs, 26 December, 16:00 (half of the judgement; the fine ones run)
`results/spectre_coarse.txt`. Growth of the gauge constraint outside 2.1M, 100M–200M to 900M–1000M:

| Run | Growth | Word, on this grid alone | Level at 100M–200M |
|---|---|---|---|
| A, exact edge, our damping | **+57 %** | grows, just (from 50 %) | 1.4·10⁻⁶ |
| B, exact edge, its own damping | **+270 %** | grows | 1.0·10⁻⁶ |
| C, edge that preserves the constraints, its own damping | **stopped at 542M** with an invalid number, constraint up 750 times | grows (section 4: ended early for a numerical reason) | 6.6·10⁻⁶ |

- **No verdict:** a word counts only if the fine grid gives it too.
- **If it does, it is the fourth row of the table:** these equations with these start data and this gauge grow in both codes.
- **Where, on this grid:** in A and B the constraint grows in the outermost shell (from 640M and 740M on; +80 %, +490 %) and hardly at the hole (at most 3 %). The error of the metric begins to rise at 340M to 360M in the outer shells and only later at the hole (460M, 540M), by 45 to 50 times there. In ours on the middle grid it is the other way round: first at the hole.
- **C is not what I expected.** Its error grows from the start of the reading, by a factor e in some 30 to 50M. The settings of its edge were taken from the documentation; whether they are meant for exact Kerr–Schild data at 32M in this gauge is not known to me, so C says nothing yet about such edges in general.
- **Predictions so far:** B holds: wrong on this grid. C holds: wrong.

## 12. The three fine runs, 26 December, 22:20, and what follows by section 4
`results/spectre_A_fine.txt`, `spectre_B_fine.txt`, `spectre_C_fine.txt`. Growth of the gauge constraint outside 2.1M:

| Run | Coarse | Fine | Word |
|---|---|---|---|
| A, exact edge, our damping | +57 %, grows | +30 %, unclear | **they differ: a third run decides** |
| B, exact edge, its own damping | +270 %, grows | +13 %, unclear | **they differ: a third run decides** |
| C, edge that preserves the constraints, its own damping | stopped at 542M | **stopped at 384M,** step below its least, constraint up 1200 times | **grows** |

- **Third runs:** A and B with 11 points an element, all else unchanged (`tools/inputs.py`, folders `A_third`, `B_third`), about 6 hours each by the first two.
- **What they can still give:** C grows, so the table has only its fourth row left (all three grow), or *no conclusion*. That is known before they start; they run because section 4 asks for them.
- **What can be said already, outside the rules:** in A and B the finer grid makes both the constraint itself (75 and 78 times smaller at 100M to 200M) and its growth smaller. In C the finer grid stops earlier. The error of the metric grows in every run: A +839 % and +109 %, B +11 015 % and +366 %.
- **Where, on the fine grid:** in A and B the constraint grows only in the outermost shell (+42 %, +30 %) and the one inside it (+6 %, +2 %), and at the hole not at all (below 0.1 %).
- **C is not explained.** Its growth begins in the outermost shell and with the three-index and four-index constraints, at 180M. Whether its settings are meant for these data is still open.
- **Starts, 22:09:** A stopped six times with the known memory error in the first second, before it computed anything; B began at its sixth start. A is started again after B, with up to 40 starts (`tools/run_third_A.sh`).

## 13. The third run of B, and the answer: no conclusion, 27 December, 07:10
B with 11 points an element ran to 1000M in 8.9 hours (`results/spectre_B_third.txt`). Growth of the gauge constraint outside 2.1M: **+13.4 %, unclear.** The third run decides, so **B is *unclear*, and by section 4 there is no conclusion without a further run, planned first,** whatever A gives: the only row left asked for *grows* in all three.

![The constraint against time, both codes](results/growth.png)

**What the numbers show, outside the rules**
- **In SpECTRE the constraint grows only at the outer edge, on all grids** (outermost shell of B: +490 %, +30 %, +30 %), and at the hole not at all. In ours on the middle grid it begins at the hole.
- **The finest grid does not end the growth, it delays it.** The error of the metric in B rises like an exponential at the end on every grid, by a factor e in 109M (coarse), about 190M (fine) and 80M (finest, 800M to 980M); on the finest it starts from 7·10⁻¹⁰ and reaches 4·10⁻⁸. After 900M the constraint of the finest run turns upwards too. That the fine and the finest run both give 13.4 % is therefore a coincidence and no sign that they have converged.
- **So the window of 1000M is too short for the finest grid.** It looks as if the word would be *grows* some time later. That is a guess.
- The level is another matter: 2·10⁻¹⁰ there, 5·10⁻⁵ to 4·10⁻⁴ by shell in ours; the two codes weigh their integrals differently, so only the size of the gap means something.

![The constraint on the plane y = 0; the colours of the two rows are different](results/maps.png)

**A's third run is put behind the known binary.** It started at 07:01 (its ninth start) and I stopped it after 78 seconds, before anything but the first horizon was written: it can no longer change the answer, and the processor is wanted for black holes' accuracy first. It was to start again after GR-Athena++; section 14 drops it.
**What a further run could be** (not planned yet): B with 11 points, on to about 1500M. If it grows there, that would speak for a growth of the equations with these data and this edge, and not of our program alone.

## 14. B on to 1500M: plan and rules, 27 December, 07:41, before any run past 1000M
**Runs:** B exactly as before, from the start (no saved state was written), only the end at 1500M instead of 1000M. First with 11 points, `B_third_long`, after GR-Athena++'s coarse grid and before its finer one; 16 threads instead of 12, estimated 10 to 12 hours. Then, after GR-Athena++, with 9 points, `B_fine_long`, about 4 hours; it stands beside the answer and decides nothing. A's third run is dropped (agreed with the coordination).
**Control:** up to 1000M the run has to repeat `B_third`: growth and level of the constraint equal to 1 % of themselves. If not, nothing below is read.

**What is measured** (`tools/judge_long.py`, tried on `B_third`)

| | On the 11-point run | Words |
|---|---|---|
| g | growth of the gauge constraint outside 2.1M, mean of 1400M to 1500M over that of 100M to 200M | *grows* from 50 %, *holds* to 1 %, else *unclear*, as in section 4; a run that ends early for a numerical reason *grows*, read over its last 100M |
| r | the time in which the metric's error outside 2.1M rises by a factor e, by a straight line through its logarithm over the last 200M | *kept* if at most twice that of the coarse run (its own last 200M, about 110M); else *falls with the grid* |
| p | growth as in g, in the shell at the hole, 2.1M to 4.2M | *at the hole too* from 50 %, else *not at the hole* |

g together with the coarse run (+270 %) gives two grids with the same word, as section 4 asks.

**What follows for our program**

| Case | It means | What follows |
|---|---|---|
| 1. grows, kept, at the hole too | these data with an exact edge grow in both codes, and where ours does | the growth in check 5 is no evidence of a fault of ours. The check stays failed; the Author is asked, with options, whether it can ask for 1 % over 1000M with this edge at all |
| 2. grows, kept, not at the hole | their growth is one of the edge; ours at the hole has no partner in their code | what begins at the hole in ours stays ours to explain. Next: both codes at the hole, planned first |
| 3. grows, falls with the grid | their growth is one of their grid | it says nothing about ours; the growth stays ours to explain |
| 4. holds or unclear | no conclusion | no further run of this kind; the coordination is told that this way is used up |

In no case is a mark changed or a row removed.
**Known when this is written:** all of `B_third` to 1000M. From it: the error rises by e in about 80M over 800M to 980M; the constraint has just begun to turn up; at the hole it grows by 0.1 %. **Prediction: case 2** (75 %); case 1 (20 %).
**Not separated by this:** the exact edge, the gauge and the start data. Setup C, with another edge, grew faster still.

## 15. B at 1500M: case 1 by the rules, 28 December, 06:07
`results/spectre_B_third_long.txt`; 13.1 hours. **Control:** up to 1000M the same numbers as `B_third`, to every digit compared. The rules of section 14 were not touched.

| | Measured | Word |
|---|---|---|
| g | the constraint outside 2.1M, 1400M to 1500M over 100M to 200M: **201 times** (+19 987 %) | *grows*, as on the coarse grid |
| r | the metric's error rises by a factor e in **74M**; coarse grid 109M | *kept* |
| p | the constraint from 2.1M to 4.2M: **25 times** (+2404 %) | *at the hole too* |

**Case 1.** These data with an exact outer edge grow in SpECTRE too, and there also at the hole. By section 14 the growth in check 5 is no evidence of a fault of ours; **the check stays failed, no mark is changed,** and the Author is asked. My prediction was case 2 (75 %): wrong.

**Correction, 1 January 2027:** this was shown for run B only, with SpECTRE's own damping. Run A, with ours, was never followed past 1000M. And "an exact outer edge" is not the same edge in the two programs ([LISTS.md](LISTS.md), 3.5; what the edges do: [PEAKS.md](PEAKS.md)).

![Growth by shell in both codes](results/long.png)

**What it does not show (seen after the judgement, outside the rules)**
- **It does not clear our program either.** The two growths do not look alike. In SpECTRE one clean exponential fills the whole ball, with the same 74M to 75M in all four shells drawn. Ours rises more slowly and in waves: the metric's error by a factor e in 185M to 460M over its last 200M on the middle grid.
- **The order is not the same.** In SpECTRE the outermost shell is first, in the metric (500M) and in the constraint (1000M), and the hole last in the constraint (1220M). In ours on the middle grid the hole is first (200M and 460M).
- **Within check 5's own 1000M the finest SpECTRE run gained 13 %,** ours 148 to 361 %. SpECTRE starts from errors many orders smaller, so the same growth would show there later; that this explains the difference is not shown.
- **Not separated:** the exact edge, the gauge and the start data. That the outer edge drives it is not shown by these runs.

**Decision D150, 28 December:** the check stays failed and its page names this growth beside ours; the hole is run again when an outer edge that preserves the constraints is ready. No further run before that.

## The strength of the damping: rules written 1 January 2027, 14:18, before the runs
**Why.** Two calculations in the radius, by two people, the second from published papers alone (branch `verify/radial-model-0.20`), give a growing error for an outer edge that holds every field together with a constant γ₀ = 1 out to that edge. The second one also says how the growth should change with γ₀ at an edge of 32M: none at 0.5, and about three times faster at 2. Roemer can be asked that without new code. The Author allowed these two runs on 1 January 2027; decision D150 otherwise stands.

**Runs.** Check 5's coarse grid (0.2M, 1000M), program and settings as they are, only γ₀ = 0.5 and γ₀ = 2. Control first: γ₀ = 1 to 100M must repeat the stored table to 10⁻⁶ of each number.
**Read.** The growth rate of the metric's error: the logarithm of the ratio of its means over two neighbouring stretches, divided by the length of one. Today's peaks come about every 183M, so the late pair is 280 to 640M and 640 to 1000M, two peaks each. For γ₀ = 2 the early pair 100 to 280M and 280 to 460M is read, because the error could grow large later. Today's rate is +1.90·10⁻³ late and −0.80·10⁻³ early (the first peak lies at 250M): the larger one counts. `tools/damping.py`.

| Word | If |
|---|---|
| **the edge with the damping** | at 0.5 the late rate is at most a quarter of today's, and at 2 the early rate is at least twice today's |
| **not this cause** | neither holds |
| **not decided** | only one holds, or a run ends early |

**What follows.** The first word: the constraint-preserving edge for these equations is written and then judged by check 5's old criteria. The second: its writing stops until another cause is looked for. The third: back to the Author with the curves. Whatever comes out, check 5 stays failed, and γ₀ = 0.5 is not offered as a cure: by the calculation 0.3 grows again.
**Prediction:** the first word, 60 %. Only the growth is asked for; the sizes of the errors may differ.
**A second run in Z4c?** No: the question is about this edge and this damping.

### Judged 1 January 2027, 14:52: **the edge with the damping**
The control repeats the stored table in every digit. `results/damping_*.csv`.

| γ₀ | growth of the metric's error, 280–640–1000M | the same, 100–280–460M | error at 1000M |
|---|---|---|---|
| 0.5/M | +0.03·10⁻³ | | 0.015, steady since 480M |
| 1/M (today) | +1.90·10⁻³ | −0.80·10⁻³ | 0.019, swinging |
| 2/M | +6.0·10⁻³ | +5.3·10⁻³ | 1.25 |

Both parts of the rule are met: at 0.5 the rate is a sixtieth of today's (a quarter was allowed), at 2 it is 2.8 times today's (twice was asked for). The calculation in the radius had said "none" and "about three times faster" before the runs. The constraint error behaves alike: level at 0.5, a hundred times larger than at the start at 2.
**What this does not say:** 0.5 is not a cure. Its error is larger than today's until about 540M, and it stays at 0.015, where it does not fall. Only the coarse grid was run. Check 5 stays failed (D150); the constraint-preserving edge is written next, and check 5 is then run with it by its old criteria.
