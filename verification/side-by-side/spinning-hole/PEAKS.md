# Where the peaks of the error start, and a model in the radius alone

Written for [PLAN.md](PLAN.md) after [LISTS.md](LISTS.md), 1 January 2027. **Sections 1 and 2 were committed before any of the maps was opened and before the model existed.** Known by then: the three curves of check 5, with peaks of the metric's error near 240M, 430M, 600M, 780M and 960M, and the sections of PLAN.md.

## 1. Reading the maps: rules

**What is read.** Ours, coarse and middle grid: `shells.csv`, `places.csv`, and the fields every 50M. SpECTRE, every run of A, B and C that is there: the norms by shell in `Reductions.h5`; `Volume0.h5` only for pictures.

**Shells:** S0 1.5M to 2.1M, S1 to 4.2M, S2 to 8.4M, S3 to 16M, S4 to 32M. Middles for travel times: 1.8M, 3M, 6M, 12M, 24M.

**The curve of a shell.** y(t) = ln of the root of the integral of (g − g_exact)², from 100M on, less the parabola in t that fits it best. The constraint is treated in the same way and stands beside it; the metric's error decides.

**A peak** is a local maximum of y, smoothed over 10M, that stands at least 0.05 (5 %) above the higher of the two lowest points between it and its higher neighbours. **Its start** is the lowest point before it. Its *rise* is the time at which y passes half-way between start and top; the rise is used for travel, because it is sharper than either.

**Repeated peaks:** at least three, the distances between neighbours within 25 % of their mean.

**Travel.** Each rise in S4 is matched with the nearest rise in every other shell. The lag of a shell is the median of (its rise − the rise in S4), over at least three matched peaks.

**Speeds of the exact hole** (spin neglected). Inwards light has the coordinate speed 1, outwards (1 − 2/r)/(1 + 2/r): 0.20 at 3M, 0.71 at 12M, 0.88 at 32M. In this gauge disturbances of the coordinates travel with light; what is carried with the shift moves at 2/(r + 2), 0.06 at 32M. Expected lag of S1 behind S4: **+21M inwards, −33M outwards.** Echo from the edge to the hole and back: **72M to 83M**, for a turning point between 3M and 2.1M.

| Word | When |
|---|---|
| **travels inwards** | the lag of S1 is between +10M and +42M, and the lags of S3, S2, S1 do not fall by more than 4M from one to the next |
| **travels outwards** | the lag of S1 is between −17M and −67M, and the lags do not rise by more than 4M |
| **starts everywhere at once** | the lags of S1, S2, S3 are all within ±6M |
| **not decided** | anything else, or fewer than three matched peaks |

The two grids must give the same word, else the verdict is *not decided*.

**Growth without peaks** (expected for SpECTRE): the same words for the time at which the error of a shell last passes twice its mean of 100M to 200M. That is one event and not three, so it stands as an observation and not as a verdict.

**Fields every 50M, ours.** The mean of the signed error of g_tt over spheres, and its parts with l = 1 and 2, in S1 to S4. Question: does the signed error swing with the distance between the peaks, or with twice that? A norm turns a swing about zero into two peaks. Word *same* or *twice*, if one sinusoid beside a parabola explains at least half of what the parabola leaves; else *not decided*.

**Predictions.** Ours: starts everywhere at once 40 %, inwards 25 %, outwards 15 %, not decided 20 %. SpECTRE: no repeated peaks in any run 80 %.

## 2. A model in the radius alone: rules

**The model.** The full equations of check 5 with its gauge source and damping, linear about the hole **without spin**, for disturbances that are the same in all directions: four functions of r in the metric and their rates. Differences of 4th order, dissipation 0.1, shift term, cut at 1.5M, edge at 32M, one spacing h throughout, 0.2M; then 0.1M. Two things drive it, one at a time: the truncation error of the scheme, as in the run, and a smooth bump in the metric of size 10⁻³ and width 2M at r = 10M.

**Edges.** *Held:* ψ and Q fixed in the last three layers. *Incoming only:* in the last layer the incoming combination Π − n·Φ − γ₂ψ of the disturbance is kept at zero, with γ₂ = 0.0013; the outgoing one is free.
**Cut.** *Copied* rates as in the run, or *one-sided* differences.
**Damping.** γ₀ = 1, and beside it SpECTRE's profile.

**What is computed.** The rates are linear, so the modes are computed directly: growth and period of the slowest ones. Then the error by shell to 1000M, read with the rules of section 1.

**Controls.** The rates of the exact hole fall with order 4. A pulse sent outwards comes back from the held edge with at least 0.8 of its size and from the other with at most 0.3. If a control fails, nothing below is read.

| Answer | When (truncation error as the drive, both spacings) |
|---|---|
| **yes, the edge can make these peaks** | with the held edge repeated peaks at a mean distance of 133M to 221M (177M ± 25 %), with the other edge none |
| **peaks, but not these** | held edge: repeated peaks at another distance; other edge: none |
| **no** | no repeated peaks with the held edge, or repeated peaks with both |

*The copies matter* if the word changes with them, or if the growth rate of the slowest mode changes its sign.

**Limits, known beforehand.** The model has no spin, no joins, no cube, and only l = 0. A "no" does not clear the edge for other shapes of disturbance. The writer has read SpECTRE's source, so this is not D177's independent third calculation; it is no part of Roemer.

**Predictions.** Held edge: peaks at 65M to 90M, dying away, 55 %; peaks near 177M 25 %; growth at all 30 %. Incoming only: no repeated peaks 75 %. The copies change no word 70 %.

## 3. What the maps show, 1 January 2027, 12:30

`tools/lists/maps.py`, `tools/lists/signed.py`; results in `results/peaks_maps.txt`, `peaks_signed_low.txt`, `peaks_signed_medium.txt`. `B_fine_long` was never run, so it is not among the files. The first version of `maps.py` could look for the start of a peak before the previous peak; that was put right, and the words are the same with both.

**Verdict by the rules: not decided.** In both of our runs the peaks are repeated in S0 to S3, but not in S4, and S4 was the clock.

| Metric's error, tops (M) | S4 | S3 | S2 | S1 | S0 | Distance |
|---|---|---|---|---|---|---|
| coarse | 265, 493, 609, 810, 949 | 196, 371, 531, 701, 864 | 227, 400, 563, 734, 899 | 247, 417, 582, 752, 918 | 255, 423, 589, 757, 923 | 167M |
| middle | 277, 519, 649, 853 | 205, 387, 558, 735, 908 | 235, 417, 590, 768, 943 | 252, 431, 609, 786, 965 | 262, 439, 617, 793 | 177M |

**Outside the rules:** from S3 to S0 every peak runs inwards, on both grids, in 52M to 59M. Light needs 10M. So it is no light pulse that runs from the edge to the hole.

**SpECTRE:** no run has repeated peaks in the metric's error. Prediction right.

**The signed error: twice.** The swing has 330M on the coarse and 350M to 355M on the middle grid, in S1 to S4, and explains 79 to 83 % of what the parabola leaves. The norm shows each swing as two peaks.

**What the signed error is** (fitted after the rules). **The mean of the error of g_tt over each shell is one growing swing beside a constant:**

| | Period | Grows by a factor e in | Explains |
|---|---|---|---|
| coarse, S1 to S4 | 335M | 476M to 500M | 99.9 % or more |
| middle, S1 to S4 | 355M | 476M to 500M | 99.8 % or more |

- It is the same in every shell, and **the growth rate does not fall with the spacing**; only the size does, by about 5 from grid to grid. So it is one mode of the whole domain, the same in all directions, and not an error that is made anew at the hole.
- The mean over the sphere holds 78 to 89 % of the squared error of g_tt in S1, 64 to 66 % in S3, 42 to 43 % in S4. The rest is not explained here; l = 1 and 2 hold little of it.
- PLAN.md, section 10, says that the growth begins at the hole on the middle grid. The mode is largest there, so it shows there first.

## 4. What the model gives, 1 January 2027

`tools/lists/radial.py`, `results/peaks_model_02.txt` and `_01.txt`. **Known before the model was written:** section 3. The rules of section 2 were not changed.

**Controls: both hold.** The truncation error falls with order 3.7 and 4.0. A pulse comes back from the held edge with 0.91 of its size, from the other with 0.16.

**Answer by the rules: yes, the edge can make these peaks.** γ₀ = 1, driven by the truncation error:

| Edge | Cut | Slowest mode, h = 0.2M | h = 0.1M | Repeated peaks in S1 to S3 |
|---|---|---|---|---|
| **held, as ours** | copied | grows, e in 451M, period 312M | 443M, 318M | every 155M to 160M |
| **held** | one-sided | 453M, 313M | 445M, 317M | every 156M to 160M |
| **incoming only** | copied | grows, e in 105M, **no swing** | 105M, no swing | none |
| **incoming only** | one-sided | the same | the same | none |

- **The model is near the run:** period 318M against 335M and 355M, growth in 443M against about 480M. Tops in S3, S2, S1, S0: 390M, 415M, 433M, 441M; the middle grid has 387M, 417M, 431M, 439M. In S4 the peaks are irregular in both.
- **The copies do not matter:** the same words, the same growth.
- **Predictions:** the period near 177M had 25 %, growth 30 %, and I expected peaks at 65M to 90M: wrong. No peaks with the other edge, and no effect of the copies: right.

**Seen after the rules** (`tools/lists/radial_more.py`, `results/peaks_model_more.txt`, h = 0.25M)

| Held edge at | 24M | 30M | 32M | 37M | 48M |
|---|---|---|---|---|---|
| period | 205M | 285M | 314M | 391M | 586M |
| grows by e in | no growth | 516M | 442M | 374M | 366M |

- **The period follows the distance of the edge.** A cube with its held layers from 29.9M out to the corners should lie between a ball of 30M and one of 37M, and it does. Its held layers begin at 28.8M on the coarse grid, and there the period is shorter, as seen.
- **With SpECTRE's damping profile the held edge has no growing mode** in the model. With γ₀ = 1 farther out the edge feeds one.
- **The edge of incoming fields only grows too, without a swing:** e in 105M with γ₀ = 1, in 201M with SpECTRE's profile. SpECTRE's run B grows without a swing in 74M to 109M. The kind is the same, the rate is not.
- In the growing modes |C| is 5 to 10 % of |∂g|: they are mostly a change of the metric that obeys the constraints, not a constraint error.

## 5. What follows

- **Strongly supported, not proven:** the peaks and the growth of check 5 are a mode of its outer edge together with γ₀ = 1 out to that edge. The model has no hole that spins, no joins, no copies in one of its variants, and gives the same mode. Proof would be a run in which only the edge or only the damping is changed.
- **A warning for D150.** An edge that only lets waves out does not cure this: in the model it grows faster. Whether an edge that preserves the constraints does is open; the modes here hardly break them.
- **Next, cheapest:** the same model with the published constraint-preserving edge, and with damping that falls outwards, before either is written for Roemer. Minutes of one thread. Only what has no growing mode there deserves a run.
- **Not covered:** other shapes than l = 0, the spin, the joins. The model was written by a reader of SpECTRE, so an independent repetition is wanted before anything is built on it.
