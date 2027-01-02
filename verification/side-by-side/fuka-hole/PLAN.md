# Side by side: a fast-spinning hole from FUKA, to t = 400

27 December 2026, 18:27, before any run. The form is that of [the folder](../README.md).

## 1. Question
Roemer evolved FUKA's hole of spin 0.84 to t = 399 (`../../fuka-hole/runs-3`). In the shell 1.5 < r < 2.4 the Hamiltonian constraint rises on both grids after t = 250 to 300. Geometric means of H_rms over a stretch of time, 10⁻⁴:

| Finest spacing | 50 to 100 | 200 to 250 | 300 to 350 | 350 to 400 |
|---|---|---|---|---|
| 0.024 | 2.03 | 2.36 | 3.16 | 4.69 |
| 0.016 | 0.44 | 0.54 | 1.12 | 1.62 |

**Does the same hole do this in another code?** Nothing is suspected here and nothing of ours is ruled out by runs before that is known.

## 2. The code
**Einstein Toolkit ET_2026_05,** McLachlan on Carpet's boxes, as in [the trumpet](../trumpet/PLAN.md). There, with 5th order at the joins of the boxes, its error was 0.8 times that of Roemer before the repair of its start data and 1.5 times that of 0.16.1 at M/10.7; at M/21.3 the same as that of 0.16.1. So it is about as accurate, and more accurate from 12 to 48 M.
- Its own reader of FUKA's data is switched off in the official release list and not built here. It is not needed: the Toolkit starts from given fields, as it did for the trumpet.
- GR-Athena++ has no reader for one hole of FUKA in its public source; a start would have to be written into its own restart file.
- SpECTRE can read FUKA's hole but cuts out the inside and has other equations and coordinates: this shell would not be the same place.

## 3. The common problem
**Same data and same filling.** Roemer writes its own start fields on boxes with the same points but wider (97 points a side for 65; 145 for 97), from the same file of FUKA (17 points), exported at those points; metric, extrinsic curvature, lapse and shift go to the Toolkit as they are. So the inside is the same to rounding.
Boxes about the origin with the same spacings and edges: 6.144/2ⁿ and 4.096/2ⁿ, nine levels, outer edge 196.6; step a quarter of the spacing on each level; 1+log and Gamma driver with advection, η = 1 (its 4/3); fourth order in space, Runge–Kutta 4; dissipation as in the trumpet.

| Differences that remain | Toolkit | Roemer |
|---|---|---|
| equations | CCZ4, κ₁ = 0.02, κ₂ = 0 | Z4c, the same numbers; **and once CCZ4,** see section 4 |
| conformal factor | W | χ |
| joins of the boxes | 5th order in space, 2nd in time | ours |
| evolved part of a box | 29 points to a side (45), 9 more filled | 32 (48), the last filled |
| outer edge | radiative, each field | default |

## 4. Runs
| Run | Program | Finest spacing | Equations |
|---|---|---|---|
| E1 | Toolkit | 0.024 | CCZ4 |
| E2 | Toolkit | 0.016 | CCZ4 |
| R1, R2 | Roemer 0.16.1 | 0.024, 0.016 | Z4c: the old runs with today's program, with the lapse recorded |
| R3 | Roemer 0.16.1 | 0.024 | CCZ4 |

E1 first, then R1 and R3, then E2. All to t = 399.4, outputs every 3.072. E1 has no symmetry built in. **E2 may use the mirror symmetry about z = 0** (half the cost) only if E1's H at (x, y, z) and (x, y, −z) differ by less than 1 % of its size at the end; else it is run in full.
Its own usual settings (BSSN) are a further run, only if E1 and E2 leave the question open.

## 5. What is compared
At the same times: H_rms over the points of the level with spacing 0.192 (0.128) in 1.5 < r < 2.4, H = R + K² − KᵢⱼKⁱʲ, no other factor; M_irr and J of the horizon; the lapse at the horizon, on the average, and at r = 2. The Toolkit's H, M_irr and J come from its own programs (ML_ADMConstraints, AHFinderDirect, QuasiLocalMeasures).
**Check of the reading at t = 0:** H_rms the same within 5 % (Roemer 0.986 and 1.018·10⁻⁴), M_irr within 0.05 %, J within 0.1 %. Otherwise nothing is judged before the reason is found.

## 6. Rules
g = ln(H_rms, mean of 350 to 400 / mean of 200 to 250), geometric means. Roemer's old runs: 0.69 and 1.10.

| | Outcome | Rule |
|---|---|---|
| 1 | **shared** | the Toolkit's g is at least half of Roemer's (R1, R2) on both grids |
| 2 | **ours** | the Toolkit's g is below ln 1.25 = 0.22 on both grids while Roemer's is above 0.44 on both |
| 3 | **not decided** | everything else, also if R1 or R2 no longer rises (g < 0.22): then the first thing to report is what the newer program changed |

R3 against R1 is reported: whether our own rise hangs on the choice between Z4c and CCZ4. If *ours*, the place (radius, direction) and the time at which the two codes' H first differ by a factor 2 are reported; suspects come from there.
**Beside it:** the level of H in both codes, the fall of M_irr and J with time, all curves in one figure.
**Predictions:** none is offered for 1 to 3, since a guess would name a suspect. The reading at t = 0 agrees: 90 %.

## 7. Cost, estimated
From the trumpet's run of eight boxes on the free processor (33 M an hour at a finest step of 0.0117): E1 about 30 hours on 16 threads alone, up to 60 beside another large run; about 10 GB. E2 about 120 hours in full, 65 with the mirror symmetry; about 27 GB, 15 with it. Measured in the first ten minutes of E1 before it goes on. Watchdog three times the estimate; checkpoints every 6 hours. R1 about 1 hour, R3 1, R2 5, on the card.

## 8. Changes before any run, 27 December, 18:50
Found with the start fields alone and a trial of four of the finest steps (t = 0.024):
- **The start fields arrive:** the Toolkit's finder gives M_irr = 0.8782325 (0.878233 in the data), the integral over the horizon J = 0.8400004.
- **H is computed by one reader** (`tools/read.py`), from the metric and the curvature on the level of spacing 0.192, by fourth-order differences on that level's points. It gives 0.9861·10⁻⁴ at the start, Roemer's own number (0.986). The Toolkit's own H gives 1.046·10⁻⁴ there, 6 % more than the check of section 5 allows, and the reason is this: it is computed on the finer levels and brought down, and the start fields have 1.08·10⁻⁴ at the spacing 0.096. It is printed beside.
- **J** comes from the integral of K over the horizon with the rotation about z, which is exact for this hole, since the Toolkit's program for it (QuasiLocalMeasures) is not in this build. The finder's M_irr stays.
- CCZ4's third number, κ₃, is the Toolkit's default, 0.5; Roemer's CCZ4 is the covariant form (1). A further difference in R3.
- The order of the runs on the card is R1, R3, R2.

**Measured after the start, 27 December, 21:48:** E1 does 3.9 M an hour in its first 256 steps, beside another run of 16 threads, and takes 8.3 GB: about 100 hours to the end, not 30 to 60. Section 7's figures for E2 are too low by about the same factor. Nothing in the run was changed.

## 9. Our runs, as they end
**R1, 27 December, 23:37:** the old coarse run again: H_rms (10⁻⁴) 2.03, 2.36, 3.16, 4.69 over 50–100, 200–250, 300–350, 350–400, **g = 0.69, as before.** The horizon keeps its mass to 0.1 % and its J to 0.4 % between t = 200 and the end.

**R3, 28 December, 00:34: FAILED.** With CCZ4 and nothing else changed, Roemer loses this hole:

| t | M_irr, R1 (Z4c) | M_irr, R3 (CCZ4) | J, R3 | H_rms, R1, R3 (10⁻⁴) |
|---|---|---|---|---|
| 0 | 0.878 | 0.878 | 0.840 | 0.99, 0.99 |
| 74 | | 0.882 | 0.824 | 2.1, 2.7 |
| 98 | 0.887 | 0.862 | 0.778 | 1.9, 3.2 |
| 200 | 0.886 | 0.580 | 0.334 | 2.8, 3.4 |
| 258 | | 0.286 | 0.075 | |
| 270 | | no horizon | | 2.4, 112 |
| 366 | | values not finite, the run ends | | |

A horizon's area cannot shrink. It shrinks on two levels alike (0.096 and 0.048), with small residuals: the finder is not at fault. **The program gave no warning of it:** the first message about this horizon came at t = 172, and spoke of too few cells. H_rms alone shows it late.
**What R3 was for** (whether our late rise hangs on Z4c or CCZ4) it does not answer.
**No cause is named.** E1 runs CCZ4 in the Toolkit from the same start fields at the same spacing: whether its hole keeps its mass, and where and when the two part, comes first. Known difference between the two: κ₃ = 1 in ours, 0.5 in theirs (section 8). Up to t = 9.2 theirs has 0.8865.

**E1, 28 December, 03:33: STOPPED, its values are not finite.** The Toolkit's CCZ4 run, with this plan's settings, broke down between t = 9.2 and 12.3:

| t | Lapse at the centre | M_irr | |
|---|---|---|---|
| 0 | 0.506 | 0.87823 | |
| 3.1 | 0.0176 | 0.88201 | |
| 6.1 | 0.0011 | 0.88602 | R3 has 0.88601 |
| 9.2 | 0.000019 | 0.88645 | R3 has 0.88642 |
| 12.3 | – | – | nothing finite on any level |

The place of the first bad value is not known: the outputs are 3 apart. The last good one has its extremes at the centre, where the lapse still falls. The program did not stop by itself; its progress lines showed a smallest lapse of 0.0000000 and nothing else. The state saved at t = 12.5 is broken too and is not used.
**So E1 says nothing yet:** neither about the late rise of H nor about the shrinking hole of R3, which shows only at t = 60 to 74. That both programs have trouble with CCZ4 here does not show that it is the same trouble.
**The speeds** measured after t = 9.2 (101 minutes and 6.5 minutes for 256 steps) belong to a broken run and may not hold for a sound one. Withdrawn: "14 M an hour alone" and the end that follows from it.

## 10. Changed order, 28 December, 03:36, before these runs
| | Run | Why |
|---|---|---|
| **D1** | E1 again, only to t = 12.3, with outputs every 0.384; nothing else changed; at most 3 hours | when and where the first value stops being finite; also whether something in the common set-up is at fault, which would spoil B1 |
| **B1** | the Toolkit with its usual equations, BSSN (ML_BSSN), as in the comparison of the hole at rest; the same start fields, boxes, gauge and dissipation; to t = 399.4 | the question of section 1. It starts whatever D1 shows |
| later | CCZ4 in the Toolkit to t = 100 | only after D1; a setting that has to change is written here before the run |

B1 takes E1's place in section 6, with the same rules and the same g. BSSN does not damp the constraints as Z4c and CCZ4 do, so an outcome "ours" would leave open whether the equations or the program make the difference; that is then the next question, not an answer. A fine run (E2) is decided after B1.
Every run is stopped at the first metric that is not finite, and every saved state is read through (`tools/run_toolkit.sh`, `tools/saved.py`). E1's saved state fails this check: 1310 of 1544 fields.
The number of threads (12, 16 or 24) is chosen by timing 64 steps of B1 each; an end is given only from that.

**R2, 28 December, 04:17** (belongs to section 9): the old fine run again. H_rms (10⁻⁴) 0.44, 0.54, 1.12, 1.62, **g = 1.10, as before.** M_irr and J of the horizon keep to 0.02 % from t = 200 to the end. **0.16.1 changes nothing here:** H_rms of R1 and R2 differs from the older program's by less than 4·10⁻¹¹ of itself at every output. So the late rise stands on both grids with Z4c; the finer grid makes H smaller (4.6 times at t = 50–100, 2.9 times at 350–400) and its rise steeper. `results/R1.txt`, `R2.txt`, `R3.txt`.

**D1, 28 December, 06:55: the place and the time.** The Toolkit's CCZ4 run again, with outputs every 0.384 (`tools/centre.py`, `results/D1_centre.txt`). The metric, the curvature and the lapse are finite on the three finest levels at t = 9.216 and nowhere finite at t = 9.600. No single bad point is caught: the breakdown fills the grid within one output.

| t | Lapse at r = 0 | |
|---|---|---|
| 7.68 | 4.8·10⁻⁴ | |
| 8.06 | 3.6·10⁻⁴ | |
| 8.45 | 2.4·10⁻⁴ | |
| 8.83 | 1.3·10⁻⁴ | |
| 9.22 | 1.9·10⁻⁵ | falls in a straight line, about 1.1·10⁻⁴ per output |
| 9.28 | 0 | where that line meets zero (extended, not measured) |
| 9.60 | – | not finite |

- **The least lapse is at the centre of the hole, and the run breaks when it reaches zero.** Everything else is unremarkable at the last good output: H falls, the curvature falls, the horizon has 0.88645.
- **Inference, not tested:** the Toolkit holds the lapse at or above `minimumLapse`, by default 0; a term divided by a lapse of exactly 0 gives such values. That fits the time and the place; its source has not been read for it.
- **The common set-up is not shown to be at fault, nor cleared.** B1 starts from the same fields, so its lapse at the centre is watched in the same span.

**Ours at the same place: the lapse goes below zero, and no message says so.**

| Run | Least lapse at t = 3.1 | 6.1 | 9.2 | 12.3 | 15.4 |
|---|---|---|---|---|---|
| R1, Z4c, coarse | 8.8·10⁻³ | −0.8·10⁻⁴ | −3.7·10⁻⁴ | −1.3·10⁻³ | 2.8·10⁻³ |
| R2, Z4c, fine | 8.0·10⁻³ | −2.5·10⁻⁴ | −2.3·10⁻⁴ | −8.1·10⁻⁴ | 1.2·10⁻⁴ |
| R3, CCZ4, coarse | 1.9·10⁻² | 1.3·10⁻³ | 2.7·10⁻⁴ | −8.4·10⁻⁴ | 3.7·10⁻³ |

At one to five points of the plane y = 0 at the centre, deep inside the horizon; from t = 15.4 it is positive again. (R3 has values between 0 and −2·10⁻⁷ once more after t = 288, when its hole is gone.) R1 and R2 do the same and keep their hole, **so a negative lapse alone does not make R3's hole shrink.** Whether it matters for the rise of H is not known.
**E1 and D1 still say nothing about the shrinking hole of R3.** Until t = 9.2 the horizons agree to 4·10⁻⁵ of themselves; ours begins to shrink after t = 49.

**C1, planned now, before any such run: CCZ4 in the Toolkit to t = 100.** E1 with one setting changed: `minimumLapse = 1e-4` instead of 0. Reason: E1's own values were still finite at a lapse of 1.3·10⁻⁴ and below. It acts only at the centre, inside the horizon. κ₃ stays 0.5. Outputs every 3.072. If this breaks too, it is reported and no second value is tried without a new entry here.
**Rule for C1,** from M_irr at the end against its largest value before: *shrinks* from 1 %, *keeps* to 0.1 %, else *unclear*. R3 by the same measure at t = 98: 3.0 %, shrinks; R1: keeps.

| C1 | What follows |
|---|---|
| shrinks | both programs lose this hole with CCZ4: the equations with these settings come first, no fault of ours is shown |
| keeps | ours loses what theirs keeps: where and when the two part, on the horizon and inside, names the suspects; κ₃ is the first known difference, and a run of theirs with ours, or ours with theirs, is planned then |
| unclear, or breaks | no conclusion |

One spacing only; a word counts for a conclusion about our program only with the second spacing (D121).
**When:** after B1, unless the coordination wants it first.

**The limit of the lapse in B1, 28 December, 06:58, before B1 has passed t = 9** (asked by the coordination). `B1.par` does not set `minimumLapse`; ML_BSSN's default is 0, as in ML_CCZ4. So the Toolkit never lets the lapse go below zero, and Roemer has no such limit: **a further difference between B1 and R1.** B1's lapse at the centre and its values are looked at between t = 9 and 13. If values there are not finite, B1 begins again with `minimumLapse = 1e-4` as the only change; if they are finite, it goes on as it is.
**Open finding about ours:** the lapse below zero (table above; R1, R2, R3). Nothing is changed in Roemer for it before B1 and C1 have ended.

**B1, 28 December, 07:33: STOPPED, its values are not finite.** It met the same thing, with other equations and a little later:

| t | Lapse at r = 0, B1 (BSSN) | D1 (CCZ4) | M_irr, B1 | R1 |
|---|---|---|---|---|
| 3.07 | 6.3·10⁻² | 1.8·10⁻² | 0.88201 | 0.88200 |
| 6.14 | 7.8·10⁻³ | 1.1·10⁻³ | 0.88601 | 0.88601 |
| 9.22 | 9.1·10⁻⁴ | 1.9·10⁻⁵ | 0.88645 | 0.88643 |
| 12.29 | not finite | not finite | – | 0.88688 |

The break lies between t = 9.2 and 12.3; the progress line prints a least lapse of 0 from 10.75 on. **So the break belongs to neither CCZ4 nor its numbers:** both of the Toolkit's programs stop at the same place with this start and this gauge, when the lapse reaches 0. In Roemer the lapse goes through zero there and the run lives.
**By the rule above, B2:** B1 from the start with `minimumLapse = 1e-4` as the only change; it takes B1's place in section 6. Then C1, as planned. If B2 breaks too, no other value is tried before a new entry here; C1 runs all the same.
**What this costs the comparison:** B2 has a limit of the lapse at the centre, ours has none. If B2's outcome differs from R1's, this difference is on the list of suspects; the plan is then a run of ours with the same limit, which needs a change of the program and is the coordination's to decide.

**B2 passes the place,** 28 December: all values of the metric's line output are finite at t = 12.3 and 15.4, where B1 and D1 were not. The lapse at the centre lies on its limit, 10⁻⁴, at t = 12.3. That fits the inference that the break comes from a lapse of exactly 0; the term itself has not been looked for.

**B2's saved state is good, 28 December, 10:05.** Written at t = 38.6. All its physical fields are finite; 122 book-keeping entries that this run never uses are not (unused centres of the regridding, two estimates of the surfaces), and `tools/saved.py` now counts those apart. A second run started from it gives at t = 39.94 the same metric, lapse and shift on both axes as B2, to every printed digit, and the same horizon.

## 11. B2 has ended, 29 December, 11:13: judged by section 6
To t = 399.36, all outputs finite. The run was stopped once for a restart of the computer at t = 356 and went on from its saved state at t = 340.9; the six outputs computed twice are the same in every digit. Files: `results/B2.txt`, `results/place_B2.txt`; programs `tools/read.py`, `tools/place.py`, `tools/figure.py`.

![H, mass and spin of the hole in both programs](results/long.png)

H_rms in 1.5 < r < 2.4, geometric means, 10⁻⁴:

| t | 50–100 | 100–150 | 150–200 | 200–250 | 250–300 | 300–350 | 350–400 | g |
|---|---|---|---|---|---|---|---|---|
| Toolkit, 0.024 (B2) | 2.57 | 2.70 | 2.74 | 2.68 | 2.61 | 2.56 | 2.58 | **−0.04** |
| Roemer, 0.024 (R1) | 2.03 | 2.10 | 2.35 | 2.36 | 2.50 | 3.16 | 4.69 | **0.69** |
| Roemer, 0.016 (R2) | 0.44 | | | 0.54 | | 1.12 | 1.62 | **1.10** |

**On the coarse grid the numbers are those of *ours*:** the Toolkit's g is below 0.22, Roemer's above 0.44. **The rule asks for both grids, so its outcome is still *not decided*** until the Toolkit's fine run, E2, has been made. What can be said now: at this spacing the late rise does not belong to the problem or its start data alone, since another program evolves them without it.

**Beside it.** The level: until t = 300 the Toolkit's H is the larger one, 1.3 times at t = 50 to 100. M_irr at the end: Toolkit 0.88821, never more than 0.02 % below an earlier value; R1 0.88586, falls by 0.18 %. J at the end against 0.84: −0.34 % and −0.59 % (R2: +0.02 %). The part of H odd in z is 6·10⁻¹⁰ of it.

**Where and when they part** (coarse grid only; both programs' own H in the plane y = 0; ratio ours / Toolkit):

| t | r = 0.9–1.5 | 1.5–2.4 | 2.4–4 | 4–6 | 6–12 | 12–24 | 24–48 | 48–96 | 96–190 |
|---|---|---|---|---|---|---|---|---|---|
| 50–100 | 0.46 | 0.61 | 0.38 | 0.65 | 0.94 | 1.01 | 0.64 | 1.00 | 0.51 |
| 150–200 | 0.78 | 0.95 | 0.56 | 0.89 | 1.64 | 1.70 | 1.15 | 1.39 | 1.92 |
| 250–300 | 0.87 | 1.16 | 0.96 | 1.36 | 1.66 | 2.32 | 2.22 | 2.03 | 2.58 |
| 350–400 | 2.81 | 2.84 | 1.83 | 3.35 | 5.23 | 6.75 | 4.24 | 2.78 | 2.94 |

- **The two part first outside, not at the hole:** ours is more than twice the Toolkit's at three outputs running from t = 144 between r = 6 and 24 and from 181 beyond 96, in the shell 1.5–2.4 only from 359. From t = 200 on, between r = 6 and 48, the Toolkit's H falls to about half and ours rises, 1.7 to 2.4 times; beyond 96 ours stays about the same and the Toolkit's falls.
- **In the shell of the question it is strongest near the axis:** 4.5 within 30° of it, 1.8 within 30° of the equator (t = 350–400).
- The program's own H is not that of the first table (one reader for both); on the coarser levels it is the only one there is.

**Differences that stand** between B2 and R1, none ruled out and none named as the cause: BSSN has no damping of the constraints and Z4c has; the least lapse of 10⁻⁴; W and χ; the joins of the boxes; the evolved part of a box; the outer edge.

**What comes next, to be decided with the coordination:** (1) C1, already planned. (2) E2, the fine run, which the rule needs. B2 went at 14 to 18 units of t an hour on a free processor; at 0.016 that means about five to six days, and about three with the mirror symmetry about z = 0, which B2's odd part allows. No repair and no run of ours that tests a suspect before that (D121).

## 12. The Toolkit's fine run, E2: rules set on 29 December before any of its runs
Order agreed with the coordination: C1, then E2, then the known binary's medium grid.

**What E2 is.** B2 at the finest spacing 0.016 (the grid of R2): ML_BSSN, least lapse 10⁻⁴, the same gauge, dissipation, boxes and data of FUKA, filled as for R2. It takes the place of the CCZ4 run of that name in section 4. End 399.36, outputs every 3.072, a saved state every 2 hours, two kept; each is read through.

**The mirror symmetry about z = 0** halves its cost. Section 4 allows it (B2's part of H odd in z is 6·10⁻¹⁰). Our own runs that show the rise are symmetric too: the odd part of H is 1·10⁻¹⁰ in R1 and 2·10⁻¹⁰ in R2 at t = 399. So the symmetry hides nothing that ours has.
**S, the test of it:** B2 again from the start with the symmetry, to t = 21.504, eight outputs. Allowed differences from B2 at every output, relative: **H_rms 10⁻⁴, M_irr 10⁻⁵, J 10⁻⁵.** The first changes g by at most 2·10⁻⁴; the others are a hundredth or less of the differences between the programs at the end. One missed: E2 runs in full (`E2_full.par`).
The reader (`tools/read.py`) fills the lower half by reflection; on halves cut out of B1's outputs it gives B1's H_rms, M_irr and J to every printed digit.

**Before E2 is judged:** section 5's check at t = 0 against R2 (H_rms 5 %, M_irr 0.05 %, J 0.1 %). If it is missed, E2 stops until the reason is found.

**Early stop, once, at t = 350** (`tools/judge_fine.py early`). g₃₅₀ = ln(H_rms, mean of 300 to 350 / mean of 200 to 250). R2 has g₃₅₀ = 0.72 and there a largest output of 2.36 times its mean of 200 to 250.

| | Rule | What follows |
|---|---|---|
| no rise | g₃₅₀ < 0.11 **and** no output of 300 to 350 above 1.25 times the mean of 200 to 250 | E2 stops; counts as "g below 0.22" in section 6, with the words "to t = 350" |
| rise | g₃₅₀ ≥ 0.55, half of R2's g | E2 stops; counts as "at least half of ours" |
| else | | E2 goes on to 399.36 and is judged by g as in section 6 |

It also stops at the first value that is not finite; then nothing is judged and no setting is changed without a new entry here.

**The outcome over both grids,** with B2 (g = −0.04):

| E2 | Outcome of section 6 | Next |
|---|---|---|
| no rise | **ours** | the table of where and when is made for the fine grid too; only what stands out on both grids gives suspects |
| rise | not decided: the Toolkit has it on the fine grid only | the Toolkit's own rise is placed beside R2's in r and t, before anything is said of ours |
| between | not decided | reported so |

**Cost, estimated:** about three days with the symmetry on 16 threads, about 15 GB; measured in its first hours. If the time comes out above five days, the coordination is asked before it goes on.
The programs were tried on tables that exist: "early" gives *no rise* for B2, *rise* for R2, *go on* for R1; "end" gives *no rise* for B2, *rise* for R1 and R2.

## 13. C1 has ended, 29 December, 18:42: the Toolkit KEEPS the hole that ours loses with CCZ4
Run from 12:57 to 18:42 to t = 101.4, every output finite; the least lapse of 10⁻⁴ carried it past the place where E1 and D1 broke. Judged by section 10's rule (M_irr at the end against its largest earlier value):

| Run | Fall of M_irr | Word |
|---|---|---|
| **C1**, Toolkit, CCZ4 | **0.016 %** | **keeps** (0.1 % allowed) |
| R3, Roemer, CCZ4 | 3.4 % | shrinks |
| B2, Toolkit, BSSN | 0.015 % | |
| R1, Roemer, Z4c | 0.036 % | |

| t | M_irr C1 | R3 | J C1 | R3 | H_rms (10⁻⁴) C1 | R3 |
|---|---|---|---|---|---|---|
| 24.6 | 0.88733 | 0.88735 | 0.83946 | 0.83996 | 3.29 | 2.27 |
| 49.2 | 0.88724 | 0.88869 | 0.83940 | 0.84114 | 2.18 | 2.46 |
| 73.7 | 0.88730 | 0.88229 | 0.83936 | 0.82374 | 1.97 | 2.72 |
| 98.3 | 0.88720 | 0.86244 | 0.83919 | 0.77940 | 2.04 | 3.25 |

**Where and when the two part** (`tools/apart.py`, `results/apart_C1.txt`: rms of the difference of the lapse and of χ in shells of the plane y = 0; the control is the pair R1 and B2, which differ in program too, and keep their hole):
- Until t = 21.5 R3 and C1 are as near to each other as the control pair, or nearer.
- **They part from t = 24.6 to 27.7, outside the horizon and near it,** r = 0.55 to 2.4: more than twice the control's difference first in the lapse from 0.55 to 1.3 (t = 24.6), then in both fields out to r = 2.4 (t = 30.7 at the latest). M_irr shows it from t = 31.
- **Not at the centre:** within r = 0.15 the lapse stays as near as the control until t = 60 and χ until t = 77. So the lapse below zero at the centre is not where this begins.
- The difference changes sign near t = 49 to 58 and then grows by a factor of about 2 in 10.

One spacing. **What the rule says follows:** the known first difference is κ₃: 1 in Roemer's CCZ4, 0.5 in C1.

**What the papers say about that number** (read for this, their own text):
- Alic, Bona-Casas, Bona, Rezzolla, Palenzuela 2012 (arXiv:1106.2254), section III B: with damping, "we were not able to obtain stable evolutions of black-hole spacetimes with κ₃ = 1"; the growth depends on κ₁. With κ₃ = 1/2 they are stable.
- Alic, Kastaun, Rezzolla 2013 (arXiv:1307.7391), section II A: "a choice of κ₃ = 1 and κ₁ = const. leads to unstable behavior in the context of black hole spacetimes". Section III F: κ₁/α in the place of κ₁ removes it and also lessens the drift of the hole's mass.

**R3 is exactly the case they warn of:** κ₃ = 1, κ₁ = 0.02 constant. Roemer has the published cure (`divide_by_lapse = true`); R3 did not use it. This makes a known property of the equations likely; it is not shown yet that R3's loss is that.

## 14. Two runs to decide it, rules set before either
| | Run | Rule, by the measure of section 10 at t = 101.4 |
|---|---|---|
| **T3** | the Toolkit's C1 with κ₃ = 1 (`ML_CCZ4::GammaShift = 1`) as the only change; with the mirror symmetry if S has passed, else in full | shrinks from 1 %, keeps to 0.1 %, else unclear |
| **R3d** | our R3 with `divide_by_lapse = true` as the only change, to t = 101.4 | the same |

| T3 | R3d | What it says, at this spacing |
|---|---|---|
| shrinks | keeps | the loss belongs to the published equations with these settings, in both programs, and the published cure works in ours; no fault of our program shown |
| shrinks | does not keep | the loss belongs to the equations; that the cure fails here is a finding of its own |
| keeps | any | **not κ₃: R3's loss is ours** and is looked for at the place and time of section 13 |
| unclear, or breaks | any | no conclusion |

If T3 shrinks, its M_irr is placed beside R3's in time. Predictions: T3 shrinks 75 %, R3d keeps 70 %. A conclusion about our program needs the second spacing (D121); it is planned only after these two.
**Cost:** T3 about 3 to 6 hours of the processor; R3d about 20 minutes of the card, when the coordination gives it.

**R3d, 29 December, 19:18: UNCLEAR by the rule; the cure does not hold this hole.** M_irr at t = 101.4 is 0.95 % below its largest value (keeps: to 0.1 %; shrinks: from 1 %). R3 has lost 3.4 % by then. The same on the three levels where the horizon is read (0.95, 0.95 and 1.2 %).

| t | M_irr R3d | R3 | C1 | J R3d | R3 | C1 |
|---|---|---|---|---|---|---|
| 24.6 | 0.88736 | 0.88735 | 0.88733 | 0.83994 | 0.83996 | 0.83946 |
| 49.2 | 0.88836 | 0.88869 | 0.88724 | 0.84103 | 0.84114 | 0.83940 |
| 73.7 | 0.88519 | 0.88229 | 0.88730 | 0.83274 | 0.82374 | 0.83936 |
| 98.3 | 0.88044 | 0.86244 | 0.88720 | 0.82318 | 0.77940 | 0.83919 |

- **The prediction (keeps, 70 %) was wrong.** With κ₁/α the hole shrinks three to four times more slowly; it departs from C1 at the same time and in the same way, first upwards.
- κ₁ = 0.02 is kept here, as in R3. **R3d's settings are those of a row of the 2013 paper's Table II:** a hole at rest in vacuum with κ₃ = 1 and κ₁/α, κ₁ = 0.02, whose mass is off by up to 2.80 % within 800 M; with κ₁ = 0.1 it is 0.10 %, and with κ₃ = 0.5 and a constant κ₁ = 0.02 it is 0.16 %. So the authors' own program loses accuracy in the mass with these settings too. Their hole does not spin and the table gives no sign; the outcome here is therefore not shown to be the same thing.
- **Nothing follows before T3.** If T3 shrinks, the loss belongs to the equations with these settings; if it keeps, the loss is ours.

**S, 29 December, 19:21 (the test of section 12): PASSED.** H_rms, M_irr and J are B2's at all eight outputs, to every printed digit (nine). E2 and T3 run with the mirror symmetry. S did 33 units of t an hour, twice B2's speed; E2 should so take about 60 hours. It starts by itself after T3.

**T3, 29 December, 22:39: SHRINKS.** The Toolkit loses the hole too as soon as κ₃ is 1. M_irr at t = 101.4 is 1.07 % below its largest earlier value (shrinks: from 1 %); with κ₃ = 0.5 and nothing else different (C1) it was 0.016 %.

| Fall of M_irr by t = 101.4 | κ₃ = 0.5 | κ₃ = 1 | κ₃ = 1, κ₁/α |
|---|---|---|---|
| Toolkit | 0.016 % (C1) | **1.07 %** (T3) | |
| Roemer | not possible today | 3.4 % (R3) | 0.95 % (R3d) |

| t | M_irr T3 | R3 | R3d | C1 | J T3 | R3 |
|---|---|---|---|---|---|---|
| 30.7 | 0.88711 | 0.88748 | 0.88747 | 0.88726 | 0.83895 | 0.84049 |
| 49.2 | 0.88666 | 0.88869 | 0.88836 | 0.88724 | 0.83762 | 0.84114 |
| 73.7 | 0.88430 | 0.88229 | 0.88519 | 0.88730 | 0.83184 | 0.82374 |
| 98.3 | 0.87875 | 0.86244 | 0.88044 | 0.88720 | 0.81952 | 0.77940 |

**Outcome by the table, second row, at this spacing:** the loss belongs to the published equations with κ₃ = 1 and κ₁ = 0.02, in both programs, as their authors report for black holes. That κ₁/α does not hold the hole in ours is a finding of its own.

**What this does not show:**
- **The size and the path differ.** T3 passes the 1 % mark only just; ours loses three times as much by the same time. M_irr falls in T3 from t = 18 on; in R3 it first rises by 0.15 % until t = 49 and then falls. A growing error can differ by such a factor with its start, and the two programs have different errors; that is a possible reading, not a result.
- One spacing. A conclusion that nothing in our CCZ4 is at fault needs the second (D121), or a run of ours with κ₃ = 0.5, which should then keep the hole as C1 does.

**Next, by the coordination:** κ₃ as a setting of Roemer, written there from the papers with criteria first, tried on this hole with 0.5; C1 is its partner (fall 0.016 %; M_irr 0.88720, J 0.83919 at t = 98.3).

## 15. E2 has ended, 31 December, 23:36: judged by sections 6 and 12, 1 January 2027
To t = 399.36, all outputs finite. A power cut stopped it at t = 159.7; it went on from its saved state at t = 148, and the four outputs computed twice are the same in every digit. Files: `results/E2.txt`, `results/place_E2.txt`.

**Before judging, at t = 0 against R2:** H_rms 4·10⁻⁶ % (5 % allowed), M_irr 2·10⁻⁴ % (0.05 %), J 7·10⁻⁴ % (0.1 %). Met.

H_rms in 1.5 < r < 2.4, geometric means, 10⁻⁴:

| t | 50–100 | 100–150 | 150–200 | 200–250 | 250–300 | 300–350 | 350–400 | g |
|---|---|---|---|---|---|---|---|---|
| Toolkit, 0.016 (E2) | 0.88 | 0.84 | 1.01 | 0.86 | 0.74 | 0.64 | 0.59 | **−0.37** |
| Roemer, 0.016 (R2) | 0.44 | 0.48 | 0.54 | 0.54 | 0.78 | 1.12 | 1.62 | **1.10** |

**Outcome: *ours*.** The Toolkit's g is below 0.22 on both grids (−0.04 and −0.37), Roemer's above 0.44 on both (0.69 and 1.10). The late rise belongs to Roemer's side, not to the problem or its start data.
**Beside it.** Until t = 250 the Toolkit's H is the larger one, up to twice. Mass and spin at the end are alike: M_irr 0.88752 (Toolkit) and 0.88728 (Roemer), J 0.84008 and 0.84016 against 0.84.

**Where and when they part** (ratio ours / Toolkit, as in section 11, fine grid):

| t | r = 0.9–1.5 | 1.5–2.4 | 2.4–4 | 4–6 | 6–12 | 12–24 | 24–48 | 48–96 | 96–190 |
|---|---|---|---|---|---|---|---|---|---|
| 50–100 | 0.26 | 0.42 | 0.24 | 0.31 | 0.51 | 0.75 | 0.77 | 0.70 | 0.27 |
| 150–200 | 0.49 | 0.59 | 0.36 | 0.55 | 1.00 | 1.19 | 1.02 | 1.33 | 2.38 |
| 250–300 | 1.60 | 1.67 | 1.06 | 0.78 | 2.12 | 3.58 | 3.74 | 1.85 | 2.48 |
| 350–400 | 3.71 | 3.92 | 2.65 | 3.92 | 5.48 | 5.84 | 5.10 | 3.95 | 3.89 |

**What stands out on both grids:**
- They part first outside, not at the hole: more than twice from t = 138 (fine) and 144 (coarse) between r = 6 and 24, from 160 and 181 beyond 96, and in the shell of the question only from 276 and 359.
- In that shell it is strongest near the axis: 9.8 within 30° of it and 2.1 within 30° of the equator on the fine grid, 4.5 and 1.8 on the coarse one (t = 350–400).

**Next:** section 11's differences between the programs are weighed against these two facts, and a run that separates them gets criteria first. No cause is named here.

## 16. Does the growth come with our form of the equations? Rules written 1 January 2027, before these runs
Section 15 says that the growth is ours. It leaves the differences of section 11 open. The largest one can be taken away inside Roemer: it can evolve BSSN, the Toolkit's equations, on the same grid, from the same data, with the same boxes, edge and dissipation.

**The runs,** all on the coarse grid (0.024) to t = 399.36, program 0.18.0, one RTX 4090, about 55 minutes each, files in `runs/late/`:

| Run | Differs from R6 by |
|---|---|
| R4 | BSSN for Z4c (so also no damping of the constraints) |
| R6 | nothing: R1's settings with today's program |
| R5 | Z4c with κ₁ = 0; only if R4 shows no rise |

**Read** as in section 6: g = ln(mean of H_rms from 350 to 400 / mean from 200 to 250), 1.5 < r < 2.4.
**R6 must repeat R1:** g within 0.02 of 0.69. Otherwise nothing is judged, and the first question is what changed between 0.16.1 and 0.18.0.

| R4's g | Word | What follows |
|---|---|---|
| below 0.22 | **no rise** | the growth comes with Z4c in Roemer. R5 tells whether with its damping. Whether the equations or our program of them is at fault needs Z4c in another code, GR-Athena++, on both spacings (D121) |
| at least 0.35, half of R1's | **stays** | it does not come with the form of the equations. What is left is what both our runs share: boxes and their joins, edge, gauge, dissipation |
| else, or the run breaks | **not decided** | |

A word at one spacing is provisional. It is used only to choose the next run, and the fine grid (0.016, about 3.7 hours) has to repeat it before anything is told as a result.
**Reported beside it:** where and when H grows (`tools/place.py`), M_irr and J.
**A second run in the generalized harmonic formulation?** Not yet: that system does not read these data, and it needs the inside of the hole cut out.
**Prediction:** R4 shows no rise, 60 %; R6 repeats R1 to every digit, 90 %.

## 17. R4 judged, 1 January 2027, 02:06; and its fine grid, rules before that run
R4 (BSSN, 0.024) ran to its end in 44 minutes. **g = 0.06**, where R1 (Z4c) has 0.69: below 0.22, so the word of section 16 is **no rise**, provisional until the fine grid. The momentum constraint says the same, 0.09 against 0.46.
H_rms of BSSN is not small: 3.3·10⁻⁴ at t = 399, near which it stays from t = 79 on. Z4c begins lower, 2.1·10⁻⁴ at t = 79, and ends higher, 5.2·10⁻⁴.
R6 still has to repeat R1; if it does not, this word is void.

**R7:** R4 on the fine grid (0.016), otherwise as R2, whose g is 1.10; program 0.18.0, about three to four hours on the RTX 4090, after R6 and R5. Below 0.22: **no rise**, and the word holds. At least 0.55, half of R2's: **stays**. Else, or if the run breaks: **not decided**.
**R5** (Z4c, κ₁ = 0, 0.024) is run now, as section 16 says. Read by the same numbers as R4: below 0.22, the growth comes with the damping; at least 0.35, it does not need the damping; else not decided.
**Prediction:** R7 no rise, 85 %; R5 does not need the damping, 55 %.

## 18. R6 and R5 judged, 1 January 2027, 03:17
- **R6 repeats R1:** H_rms is the same to the last bit at all 131 outputs, 0.16.1 and 0.18.0. Section 17's word stands.
- **R5** (κ₁ = 0): **g = 1.69**, at least 0.35: the growth does **not need the damping**. Without it the error is larger from t = 79 on and ends at 6.3·10⁻³, twelve times that with κ₁ = 0.02. The damping holds the growth back.

| t | BSSN (R4) | Z4c, κ₁ = 0.02 (R6) | Z4c, κ₁ = 0 (R5) |
|---|---|---|---|
| 79 | 3.0·10⁻⁴ | 2.1·10⁻⁴ | 3.3·10⁻⁴ |
| 199 | 3.7·10⁻⁴ | 2.2·10⁻⁴ | 8.5·10⁻⁴ |
| 399 | 3.3·10⁻⁴ | 5.2·10⁻⁴ | 6.3·10⁻³ |

Still one spacing. If R7 holds the word, the next run is Z4c in GR-Athena++ on the same hole, on two spacings: it tells whether the growth belongs to the equations or to our program of them. Its plan comes first.

## 19. R7 judged, 1 January 2027, 06:27: not decided, and section 17's word falls
R7 (BSSN, 0.016) ran to its end. **g = 0.51**, between 0.22 and 0.55: by section 17 **not decided**. The provisional "no rise" of the coarse grid does not hold: BSSN in Roemer rises on the fine grid too, half as fast as Z4c (1.10), where the Toolkit's BSSN falls (−0.37).

H_rms in 1.5 < r < 2.4 on the fine grid, geometric means, 10⁻⁴ (R7's are its own output's; the others from section 15):

| t | 50–100 | 100–150 | 150–200 | 200–250 | 250–300 | 300–350 | 350–400 | g |
|---|---|---|---|---|---|---|---|---|
| Toolkit, BSSN (E2) | 0.88 | 0.84 | 1.01 | 0.86 | 0.74 | 0.64 | 0.59 | −0.37 |
| Roemer, BSSN (R7) | 0.61 | 0.72 | 0.73 | 0.74 | 0.77 | 0.87 | 1.22 | 0.51 |
| Roemer, Z4c (R2) | 0.44 | 0.48 | 0.54 | 0.54 | 0.78 | 1.12 | 1.62 | 1.10 |

Mass and spin stay right: M_irr 0.88741, J 0.84004 at the end.

**Read beside it, by section 15's own measure** (`results/place_R4.txt`, `place_R7.txt`; ratio ours / Toolkit, t = 350–400). Both programs solve the same equations here:

| Roemer's run | r = 1.5–2.4 | 4–6 | 6–12 | 12–24 | 24–48 | 48–96 |
|---|---|---|---|---|---|---|
| BSSN, 0.024 (R4) | 1.89 | 3.02 | 5.51 | 6.59 | 4.83 | 3.83 |
| Z4c, 0.024 (R1) | 2.84 | 3.35 | 5.23 | 6.75 | 4.24 | 2.78 |
| BSSN, 0.016 (R7) | 2.24 | 4.28 | 5.77 | 5.94 | 6.04 | 4.53 |
| Z4c, 0.016 (R2) | 3.92 | 3.92 | 5.48 | 5.84 | 5.10 | 3.95 |

**Outside the hole the excess is the same for both forms of the equations, on both grids:** 5 to 7 times between r = 6 and 24. So that part does not come with Z4c. It belongs to what both our runs share: the boxes and their joins, the edge, the gauge, the dissipation. Only near the hole does Z4c add to it.
GR-Athena++ with Z4c, the next step named in section 18, would not answer this and is put back. The Toolkit has run the same equations on the same hole on both grids, so D121 is met.

## 20. Two of the shared parts can be set as the Toolkit has them. Rules written 1 January 2027, before these runs
Section 11 lists what differs. Two of these differences are settings of Roemer:

| Part | Toolkit (E2, B2) | Roemer so far |
|---|---|---|
| outer edge, at 197 | outgoing-wave condition alone (`NewRad`) | that condition plus the interior's own rate |
| a finer box's edge, in space | 6 points an axis (order 5) | 4 points an axis |

**The runs:** R4 (BSSN, 0.024, 44 minutes) with one change each: **R8** `[boundary] kind = "sommerfeld"`; **R9** `[evolution] join_order = 6`; **R10** both, only if neither R8 nor R9 gets the word "carries it".
**The measure:** Q, the geometric mean of the ratios ours / Toolkit in r = 6–12 and 12–24 at t = 350–400 (`tools/place.py` against B2). R4 has Q = 6.0.

| Q | Word |
|---|---|
| at most 2 | this part **carries it** |
| at least 4.5 | this part **does not** |
| between | it **takes part** |

Q was known for R4, R7, R1 and R2 when this was written, and for nothing with the changed settings.
**What follows.** "Carries it" or "takes part": the same change on the fine grid, with BSSN and with Z4c. It counts as a repair of this hole's check only if Z4c's g is then below 0.22 on both grids, section 6's own limit. Neither: what is left is the gauge, the dissipation, the least lapse, χ for W, the time interpolation at the joins and the evolved part of a box. The gauge and the dissipation are equal by the settings, so their formulas are then set beside each other.
**Beside it:** g, M_irr, J, and the ratios of all shells.
**A second run in the generalized harmonic formulation (D166)?** Not yet, as in section 16.
**Prediction:** the edge carries it or takes part 50 %, the joins 30 %, neither 30 % (both may).

### Result of R8 and R9, 1 January 2027, 08:36: neither carries it

| Run | Changed | Q | Word | g in the shell 1.5–2.4 |
|---|---|---|---|---|
| R4 | nothing | 6.03 | | |
| R8 | outer edge as in the Toolkit | 6.03 | **does not** | 0.06 |
| R9 | finer boxes' edges with 6 points an axis | 5.25 | **does not** | 0.02 |

All shells at t = 350–400, ours over the Toolkit's:

| r | 0.9–1.5 | 1.5–2.4 | 2.4–4 | 4–6 | 6–12 | 12–24 | 24–48 | 48–96 | 96–190 |
|---|---|---|---|---|---|---|---|---|---|
| R4 | 1.82 | 1.89 | 1.75 | 3.02 | 5.51 | 6.59 | 4.83 | 3.83 | 3.45 |
| R8 | 1.82 | 1.89 | 1.75 | 3.02 | 5.51 | 6.59 | 4.83 | 3.85 | 3.46 |
| R9 | 1.48 | 1.85 | 1.95 | 2.77 | 4.82 | 5.71 | 4.46 | 3.66 | 3.37 |

- The outer edge plays no part, not even in the shell beside it. The joins' order takes 13 % off Q, far from the 2 that was asked.
- By the rule the run with both, **R10**, follows (started 08:34). Beside it the formulas of the gauge, the dissipation, the limits of lapse and W, the time interpolation at the joins and the evolved part of a box are set beside each other.
- The prediction gave "neither" 30 %.

## 21. The same points in both programs. Rules written 1 January 2027, before the files were read again
[`FORMULAS.md`](FORMULAS.md) sets the two programs side by side, part by part. One of its findings is about the reading and not about the programs: `tools/place.py` takes the width of a box from the size of its array. The Toolkit's arrays hold 12 more points on each side than ours, and there its H is interpolated from the coarser level. In the coarse runs 3312 of the 5208 points that count between r = 6 and 24 are such points. So the ratios of sections 11 to 20 compare H at different points, and part of them may come from that.

**The new reading:** `tools/place_same.py`, on each level from the edge of the next finer box to four points inside its own edge, the same points in both programs. No run is made.
**The measure:** Q as in section 20 (r = 6–12 and 12–24, t = 350–400), for R4 against B2. By the old reading it is 6.0.

| Q by the new reading | What follows |
|---|---|
| at most 2 | the excess outside came mostly from the reading. It is taken back, here and on the website, and nothing more is looked for in the outer shells |
| at least 4.5 | the reading does not matter; the search goes on with FORMULAS.md's tests by settings |
| between | part of it came from the reading; the search goes on, measured with the new reading |

R7 against E2, the fine pair, is read the same way, and R8 and R9 get their words of section 20 again with the new reading; the old numbers stay above. The question of sections 6 to 17, the rise in the shell 1.5–2.4 of each run by itself (g), was read by one reader at the same points and is not touched.
**Not corrected above but wrong there:** sections 3, 11 and 20 say that the Toolkit evolves W. In B2 and E2 it evolves φ, the logarithm.
**A second run in the generalized harmonic formulation (D166)?** Not yet, as in section 16.
**Prediction:** at most 2: 35 %; between: 40 %; at least 4.5: 25 %.

### Result, 1 January 2027, 08:44: the reading does not matter
Every level counts the same number of points in both programs on the coarse grid (2160; 3248 on the finest). On the fine grid only the half z ≥ 0 of the Toolkit's planes is stored, 2900 points for our 5520.

| Run | Q, old reading | Q, the same points | |
|---|---|---|---|
| R4 | 6.03 | **5.97** | at least 4.5: the reading does not matter |
| R7 (fine) against E2 | | 5.58 | the same on the fine grid |
| R8, outer edge | 6.03 | 5.97 | does not |
| R9, joins | 5.25 | 5.20 | does not |

Full tables: `results/same_*.txt`. The excess between r = 6 and 24 is 2 from t = 50 to 250 and grows to 6 by t = 400 on both grids: the Toolkit's H falls with time, ours does not.

**R10, both changes together, 1 January 2027, 09:49:** Q = 5.19 with the same points (5.24 by the old reading), the same as R9 alone: **does not**. Edge and joins' order are settled. (`results/same_R10.txt`)

## 22. Two more settings of Roemer, and one of the Toolkit. Rules written 1 January 2027, 08:46, before these runs
From FORMULAS.md's list, each with one change, read with `place_same.py`:

| Run | Change | Difference it tests | Cost |
|---|---|---|---|
| **R11** | R4 with `impose_algebraic_constraints = true` | the Toolkit removes the trace of Ã at every stage, we do not | 44 minutes |
| **R12** | R4 with `courant = 0.125` | all errors in time, those of filling the joins at each stage among them | about 90 minutes |
| **T4** | B2 with `Carpet::use_buffer_zones = no` and `MoL::disable_prolongation = no`, mirror symmetry about z = 0, to t = 150 | the Toolkit fills its joins as we do: three points, at every stage | about 5 hours on 16 threads |

**R11, R12:** Q at t = 350–400 with the words of section 20: at most 2 carries it, at least 4.5 does not, between takes part.
**T4:** the geometric mean over r = 6–12 and 12–24 of T4's H over B2's at t = 100–150, where ours over B2's is 1.92: at least 1.6, this way of filling the joins **carries it**; at most 1.2, it **does not**; between, it **takes part**. If T4 breaks off it says nothing.
**What follows:** R11 or R12 "carries it": the same change on the fine grid, with BSSN and with Z4c, as in section 20. T4 "carries it" or "takes part": buffer points for Roemer are planned, written by somebody who has read neither FORMULAS.md nor the Toolkit; they change no present run unless asked for. None of the three: χ against φ is left (the Toolkit with W, FORMULAS.md's test 5), and how the parent's points are overwritten.
**A second run in the generalized harmonic formulation (D166)?** Not yet, as in section 16.
**Prediction:** R11 carries or takes part 20 %; R12 25 %; T4 45 %.

**R11 judged, 1 January 2027, 10:40:** Q = 5.96 with the same points (R4: 5.97): **does not**. Removing the trace of Ã, and setting det γ̃ = 1, after every whole step changes nothing outside the hole. The Toolkit removes the trace at every stage and again on the copied points, and leaves det γ̃ alone, so this tests its way only in part. (`results/same_R11.txt`)

**R12 judged, 1 January 2027, 12:07:** Q = 7.54 with the same points (R4: 5.97): **does not**. Half the time step makes the excess larger, by 26 per cent, and not smaller. So it is no ordinary error in time, which would shrink 8 to 16 times. Seen after the judgement, and no more than a hint: something that acts once per step or per stage, and not once per unit of time, would act twice as often here. (`results/same_R12.txt`)

**T4 judged, 1 January 2027, 14:25:** the Toolkit with joins filled as ours are (three points, at every stage) has 1.07 times the constraint error of its own way, over r = 6 to 24 at t = 100 to 150; ours there is 1.92 times. The word is **does not**. Near t = 0 the difference is larger, 1.2 to 1.3, and it fades. (`tools/place_two.py`, `results/place_T4_B2.txt`: the same points in both runs, z ≥ 0 alone, because T4 has the mirror symmetry.) The prediction had been 45 % for "carries it".

None of R8 to R12 and T4 carries the difference. By section 22 two things are left of the known ones: χ against φ, and how the parent's points are overwritten. The comparison of one step from the same state (ONE_STEP.md) is running and looks at every term without a guess. The extra points for Roemer's joins (`join_buffer`) lose their reason and are not written.

## 23. The choices that are left, one at a time. Rules written 1 January 2027, 17:45, before these runs
ONE_STEP.md has shown that the two programs differ in nothing that is not on the list. Of the list, these have not been tried:

| Run | Change | Difference it tests | Cost |
|---|---|---|---|
| **T5** | B2 with `ML_BSSN::conformalMethod = 1`, mirror symmetry about z = 0, to t = 150 | the Toolkit evolves W = √χ and not φ. It shows whether the variable matters, not what χ itself does | 5 to 6 hours on 12 threads |
| **R13** | R4 with `join_uncopied = 0` | our parent takes every shared point, one layer more than before | 44 minutes |
| **R14** | R4 with `join_uncopied = 0`, `join_refill = true`, `join_order = 6` | the edges are filled again after the copying and from 6 points an axis, all three as in the Toolkit | 44 minutes |

**T5:** T4's rule. The geometric mean over r = 6–12 and 12–24 of T5's H over B2's at t = 100–150, at the same points with z ≥ 0 (`tools/place_two.py`): at least 1.6, the variable **carries it**; at most 1.2, it **does not**; between, it **takes part**. Below 1/1.2 W is better than φ, which would say that the variable matters too.
**R13, R14:** Q at t = 350–400 with the words of section 20: at most 2 carries it, at least 4.5 does not, between takes part. They need a program of the coming version 0.20, which has these keys. It first repeats R4 to t = 15.36; H has to be R4's in every digit written.
**What follows:** a run that carries it or takes part is repeated on the fine grid, as in section 20. If T5 does, a way to evolve φ in Roemer is planned, by a writer who has read neither these notes nor the Toolkit. If none of them does, two things are left: that the Toolkit removes the trace at every stage and leaves the determinant alone, and that several choices act together. Then Roemer's own recipe in the third calculation is changed step by step into the Toolkit's.
**A second run in the generalized harmonic formulation (D166)?** Not yet, as in section 16.
**Prediction:** T5 carries or takes part 50 %; R13 10 %; R14 15 %.

**T5 judged, 1 January 2027, 23:48:** the Toolkit with W = √χ as its variable has 1.00 times the constraint error that it has with φ, over r = 6 to 24 at t = 100 to 150 (1.00 in both shells). The word is **does not**. Near the centre, r < 1.5, W is 2 to 5 % lower. The prediction had been 50 % for "carries or takes part". So a way to evolve φ in Roemer is not planned. (`results/place_T5_B2.txt`)

**R13 read, 2 January 2027, 00:57:** Q = **1.05** (0.99 in r = 6–12 and 1.12 in 12–24), where R4 has 6.03. The word is **carries it**, by the rule of section 23. In all shells from r = 2.4 to 190 ours is now 0.99 to 1.30 times the Toolkit's constraint error, where it was 1.6 to 6.8 times. Nearer the hole nothing is better: 2.30 (was 2.06) in r = 0.9–1.5 and 1.76 (1.88) in 1.5–2.4. Its prediction was 10 %. g in the shell 1.5–2.4 is 0.05.
**The change:** at the edge of each finer box our coarser box kept one layer of its own points, and now it takes that layer from the finer box too.

## 24. Does it repair the check? Written 2 January 2027, 00:57, before these runs
By section 20 the same change is run on the fine grid, with BSSN and with Z4c.

| Run | What | Without the change |
|---|---|---|
| **R15** | Z4c, 0.024, `join_uncopied = 0` | R6, g = 0.69 |
| **R16** | Z4c, 0.016, the same | R2, g = 1.10 |
| **R17** | BSSN, 0.016, the same | R7 |

Program of 0.20 (79cc1710), the one that repeated R4 in every digit. 44 minutes, and about 3.2 hours each on the RTX 4090.
**Criterion, section 6's and 20's own:** it is a repair of this hole's check if Z4c's g is below 0.22 in **both** R15 and R16. One above: it is a part of the cause and not a repair. R17 is told beside it, with Q against the Toolkit's fine run E2 as far as that goes.
**Before it can be a default** it needs tests of its own: the convergence tests, a pair of holes, waves through the joins, and the fluid, for which the key is refused today. That is a change of results for everybody and is the Author's decision.
**A second run in the generalized harmonic formulation (D166)?** Not yet: the joins are shared by both, so it is the first thing to try there once this is a repair.
**Stopping:** each run once. If R15 misses, R16 is still run, since the check's own word needs both.
**Prediction:** R15 below 0.22: 55 %. Both: 45 %.

**R14 read, 2 January 2027, 01:58:** Q = **1.07**, also "carries it" by section 23. With all three choices of the Toolkit at the joins the constraint error at t = 350–400 is within a third of the Toolkit's **everywhere**, near the hole too:

| r | 0.9–1.5 | 1.5–2.4 | 2.4–4 | 4–6 | 6–12 | 12–24 | 24–48 | 48–96 | 96–190 |
|---|---|---|---|---|---|---|---|---|---|
| R4, as before | 2.06 | 1.88 | 1.60 | 2.81 | 5.22 | 6.82 | 5.11 | 3.39 | 2.40 |
| R13, the parent takes the last layer | 2.30 | 1.76 | 1.19 | 1.30 | 0.99 | 1.12 | 1.09 | 1.07 | 1.08 |
| R14, and the edge is filled again, from 6 points | 1.20 | 1.19 | 1.15 | 1.00 | 1.05 | 1.09 | 1.06 | 1.04 | 1.05 |

g in the shell 1.5–2.4 is 0.0002. The prediction was 15 %. So the joins are what the two programs differed in: the last layer far out, the second filling and its order near the hole.

## 25. All three choices, with the check's own equations. Written 2 January 2027, 01:59, before these runs
By section 23 a run that carries it is repeated on the fine grid. R15 and R16 of section 24 do so for R13's single change; these do it for R14's three.

| Run | What | Without the changes |
|---|---|---|
| **R18** | Z4c, 0.024, `join_uncopied = 0`, `join_refill = true`, `join_order = 6` | R6, g = 0.69 |
| **R19** | Z4c, 0.016, the same | R2, g = 1.10 |

**Criterion:** section 24's, g below 0.22 in both. **Two tries, told openly:** if both sets meet it, both are told and R13's, with one change, is the smaller repair. If only one meets it, the row says that two sets were tried. Neither was tuned: both were fixed on 1 January from what the Toolkit does.
**A second run in the generalized harmonic formulation (D166)?** Not yet, as in section 24.
**Where:** our own RTX 4090, 45 minutes and 3.5 hours. **Prediction:** both below 0.22: 60 %. At the time of writing nothing of R15 has been read but how far it has come.

## 26. R15 read, 2 January 2027, 02:42: met on the coarse grid
**g = 0.002** with Roemer's own Z4c equations and the one change `join_uncopied = 0`, where 0.69 was found without it and below 0.22 is asked.

| H_rms (10⁻⁴) | t = 50–100 | 200–250 | 300–350 | 350–400 |
|---|---|---|---|---|
| R6, as before | 2.03 | 2.37 | 3.22 | 4.72 |
| **R15** | 1.94 | 1.98 | 1.98 | **1.98** |

Level from t = 200 to the end. The horizon is as before: M_irr −0.097 % and J −0.37 % from t = 200 to the end, where R6 has −0.092 and −0.35 %; so the change acts on the constraint error and not on the slow loss of spin. Prediction 55 %. **The word "repair" waits for R16,** running since 02:39.

## 27. R18 read, 2 January 2027, 03:47: met on the coarse grid, and the hole keeps its spin
**g = 0.003** with Z4c and all three choices at the joins (below 0.22 asked). H_rms is 1.93, 1.97, 1.97, 1.97·10⁻⁴ over t = 50–100, 200–250, 300–350, 350–400.

| From t = 200 to 399, spacing 0.024 | M_irr | J |
|---|---|---|
| R6, as before | −0.092 % | −0.351 % |
| R15, the one change | −0.097 % | −0.366 % |
| **R18, all three** | −0.080 % | **−0.061 %** |

**Not expected and no criterion of this plan:** with the second filling and six points an axis the loss of J is six times smaller. So the two further changes do something that the first does not. Both sets meet the coarse half of their criterion; the fine runs R16 and R19 decide.

## 28. R16 read, 2 January 2027, 09:33: met on the fine grid too, so the one change is a repair
**g = −0.003** with Z4c, spacing 0.016 and `join_uncopied = 0`, where 1.10 was found without it and below 0.22 is asked. R15 had 0.002 on the coarse grid. Both halves of section 24's criterion are met: by its rule **it is a repair of this hole's check.** Prediction for both: 45 %.

| H_rms (10⁻⁵), 0.016 | t = 50–100 | 200–250 | 300–350 | 350–400 |
|---|---|---|---|---|
| **R16** | 3.92 | 4.05 | 4.03 | **4.04** |

From t = 200 to 399 M_irr changes by −0.024 % and J by +0.010 %; R2, without the change, has J +0.012 %.

- **What it does not mean yet.** The switch is in no release, and the check is judged on what Roemer does by default or with an option of a release, so the check stays failed until then. The change was not tuned, but it was found by trying the differences one at a time on this very hole. So the row will say so, and a different hole has to confirm it: one of the tests before a default.
- **R17** (BSSN, fine), told beside it and part of no criterion, is not run on the rented card: it would outlast the rental. It waits for the own card.
- **Film:** `tools/film_joins.py`: |H| in the plane that contains the spin, R2 beside R16, and their means near the hole.
- **Still to come:** R19, all three choices on the fine grid, about 13:00.

## 29. R19 read, 2 January 2027, 13:08: met, so the three changes are a repair too
**g = −0.004** with Z4c, spacing 0.016 and all three choices at the joins (`join_uncopied = 0`, `join_refill = true`, `join_order = 6`), where 1.10 was found without them and below 0.22 is asked. R18 had 0.003 on the coarse grid. Both halves of section 25's criterion are met. Prediction for both: 60 %.

| H_rms (10⁻⁵), 0.016 | t = 50–100 | 200–250 | 300–350 | 350–400 |
|---|---|---|---|---|
| R16, the one change | 3.92 | 4.05 | 4.03 | 4.04 |
| **R19**, all three | 3.95 | 4.07 | 4.04 | **4.05** |

The horizon on level 7:

| From t = 200 to 399 | M_irr, 0.024 | M_irr, 0.016 | J, 0.024 | J, 0.016 |
|---|---|---|---|---|
| One change (R15, R16) | −0.097 % | −0.024 % | −0.366 % | +0.010 % |
| All three (R18, R19) | −0.080 % | −0.009 % | −0.061 % | +0.013 % |

- **Two sets were tried and both meet the criterion,** as section 25 says they may. The one change is the smaller repair of the constraint error.
- **What the two further changes add** is told and not judged: on the coarse grid the spin is kept six times better; on the fine grid the area shrinks less (the largest fall over the whole run is 0.013 %, with the one change 0.038 %), and J is the same to 0.004 %.
- **For the hole at 0.006:** by section 11 of [its plan](../../fuka-hole/PLAN.md) it takes all three. That section is on the branch `verify/fuka-hole-0006` until the run is done.
- As with R16, the switches are in no release yet, and a different hole has to confirm them.
