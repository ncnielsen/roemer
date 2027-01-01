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
