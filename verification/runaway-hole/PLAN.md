# Why does a resting black hole run away with dissipation 0.5? Plan (23 December 2026)

Written and committed before any run of this study.

## The fault
One puncture without momentum (mass parameter 0.8, spin (0.25, 0, 0.25), at (0.03, 0.03, 0.03); 5 levels, h from 2 to 1/8; Z4c, 1+log and Gamma driver with η = 2,
pre-collapsed lapse, RK4, courant 0.25) moves 0.33 M by t = 20, 1.78 by 40, 3.75 by 60 and 14.15 by 150 with `dissipation = 0.5`, without a warning; 0.31 M in 150 with 0.1
(`verification/orbiting-binary/short_waves/PLAN.md` of the branch diag/short-waves-0.14, "Withdrawn, 11:30").

## Looked at before this plan (so not predictions)
- The tracks of pA, pB60, pB, pG, pGL. At 0.5 the hole first swings by ±0.02 (t < 8) as at 0.1, then leaves along −(1.47, 1.83, 2.93)/3.75: against the offset (−, −, −), and most along z. At 0.1 the same swing
  is damped by t = 10. **After t = 60 the runs with 0.5 and with 0.1 move alike** (5.90/5.89, 8.16/8.16, 10.51/10.51, 14.15/14.13), so in the later phase the dissipation neither pushes nor brakes: whatever
  drives the hole acts between t = 5 and 50, or has saturated.
- The source: ε/(64h) Σ_a (δ⁶ u)_a on all 22 fields at every substage; advection by the fourth-order upwind stencil, which has dissipation of its own; **det γ̃ = 1 and tr Ã = 0 are not imposed**
  (an option for that is on feat/algebraic-constraints-0.15, off by default); the track is dx/dt = −β, once per coarse step, so the reported place could differ from the hole's.
- Courant: every level steps with dt = 0.25 h. Checkerboard in three directions: rate 3ε/h, times dt: 0.75 ε = 0.375 at 0.5, RK4's limit is 2.785. So (d) is expected to be "inside".

## Hypotheses
- **M1, unresolved puncture.** The dissipation acts on the unresolved cusp of the fields at the puncture (h = 1/8 for M ≈ 0.9), so strongly that the resting trumpet is no longer a stable solution of the discrete
  equations: a displacement or a velocity grows exponentially. It must shrink with h at fixed ε.
- **M2, constraint violation.** The dissipation, acting on each field by itself, feeds the momentum constraint (or det γ̃, tr Ã) near the puncture; the hole gains real momentum.
- **M3, gauge.** Dissipation on Γ̃ and β changes the Gamma driver near the puncture; the hole moves in the coordinates only: no momentum at large radii.
- **M4, refinement edges.** The finest box (±2) feeds the motion.
- **M5, time step.** ε dt/h outside the stable range.

## Questions, predictions, rules
Speed is measured from the track and from the centroid of (0.3 − α)² on the finest level; they must agree within h, else the track is itself a fault. "Runs" = more than 1.0 M at t = 40; "rests" = less than 0.1 M; between = partial.
Growth rate: least squares of ln |velocity| where the distance is between 0.03 and 0.5 M.

- **Check.** pB60 must be reproduced: 0.33 at t = 20, 1.78 at 40 (within 0.01); otherwise stop and say so.
- **(a)** G: 0.5 on Γ̃, α, β and 0.1 on the rest; X: the reverse. M3 says G runs and X rests; M2 the reverse. If one runs, that group is halved until one kind of field is left. If both rest: the combination is needed.
- **(b)** S0: no spin, 10⁻⁶ from the grid point (0, 0, 0), ε = 0.5: everything else is symmetric. M1 says growth from 10⁻⁶ at a rate that is the same as with spin; a steady push says nothing grows (the distance stays below 10⁻⁴).
  S1: no spin, cell centre (1/16, 1/16, 1/16); S2: no spin, (0.03, 0.03, 0.03); P0 and P1: spin at grid point and cell centre. Exponential if ln v is straight over at least a factor 10; steady push if v grows linearly.
- **(c)** ε = 0.2, 0.3, 0.4 at 1/8. h = 1/8, 1/12, 1/16 at 0.5: M1 says the rate falls faster than 1/h grows, that is, the hole rests from some h on. The run pBf (h = 3/32) belongs to the short-wave study and is read.
- **(d)** Symbol of the dissipation alone and with the principal part (waves at √2 α√χ and the shift's speeds, advection), RK4, all levels. Q: courant 0.125 at 0.5. M5 is refuted if the largest amplification is ≤ 1 and Q runs as before (distance at t = 40 within 30 %).
- **(e)** P_i on spheres r = 1, 1.4, 2.8, 6, 12, 18 about the hole, irreducible mass and spin, rms H and M_i in shells, ∫M_i. **Real** if P at r = 6 to 18 reaches at least half of M v; **gauge** if below a tenth.
- **(f)** F: finest box with 65 instead of 33 points; L4: 0.5 on the finest level only; Lc: 0.5 on all others only. M4 is refuted if F's distance at t = 40 is within 30 % and L4 runs.
- **(g)** Added: A: det γ̃ = 1 and tr Ã = 0 imposed after every step, ε = 0.5. If A rests, the unconstrained algebraic violation is a necessary part. Late: ε = 0.1 to t = 30, then 0.5: whether the start (lapse, first waves) is needed.

## What counts as shown
The mechanism, once named, must predict in numbers a run not yet made (written here as an amendment and committed before it), and that run must agree. Otherwise the result is "likely" or "open".

## Stopping rules
Processor only, 2 threads a run, at most 6 runs at once, each to t = 40 unless stated and at most 3 h. Each run is judged once; no mark moves. No default, golden record or solver code changes; the switches are `tools/switches.patch`.

## Amendment 1 (13:01; after the first runs, before those it predicts)
**Seen so far** (all at h = 1/8). R0 repeats pB60 to the last bit. X (0.5 on the fields 0 to 14, metric and curvature) runs as R0; G (0.5 on Γ̃, α, β) rests, 0.004 M at t = 30; XM (0.5 on χ and γ̃ only) starts as X. A (det γ̃ = 1, tr Ã = 0 imposed) moves
0.285 against 0.300 at t = 19.5: it does not help; stopped there, as was R1 (its track is pA's). In R0 the momentum about the hole grows from t = 8 on at r = 1.4 and **arrives at r = 6, 12 and 18 one after another**, at about t = 18, 26 and 33: before that front there is none outside, so
the momentum constraint is violated in the front. S0 and S0b (10⁻⁵ from a grid point) stop at t = 5.5 and 6 with "the shift has blown up", at 0.5 and at 0.1 alike: a puncture on a grid point does not run in this scheme, so they say nothing about the dissipation. S1 (cell centre, no spin) stays within 10⁻⁴.
pBf (h = 3/32, the short-wave study's) is 0.05 M away at t = 19, the other way, against 0.29 for R0.

**Mechanism proposed (H).** The dissipation of the metric, −ε h⁵/64 Σ_a(−∂_a²)³ (χ, γ̃), acts at the hole not on grid noise but on the resolved field: M/h is only 7. It is a term that the Einstein equations do not have; for a hole that moves with v
it feeds the momentum constraint in proportion to v, so a velocity grows as v' = σ v until the hole is fast, and the violation leaves at the speed of light. So the strength is set by **ε (h/M)⁵**, not by ε.

**Predictions of H.**
1. S1 grows exponentially from its rounding-sized start, at a rate near R0's (0.07 to 0.15 per M). If it stays below 10⁻⁴ with no growing velocity to t = 40, H is refuted in this form.
2. **E: h = 3/32 with ε = 0.5 (4/3)⁵ = 2.1** (through the switch; the run-file reader stops at 1, the time step's limit is 3.7) runs away as R0 does although the finer grid with 0.5 rests: distance at t = 20 between 0.15 and 0.6 M, rate 0.07 to 0.14.
   A rate set by ε/h (damping of grid noise) would be 5.6 times R0's; no dependence on the dissipation's size as a resolved term would leave it like pBf.
3. ε = 0.2, 0.3, 0.4 at h = 1/8: the rate rises steadily with ε. The threshold is where the fitted rate is 0.
4. Inside or outside (Rin, Rout, divided at r = 0.5, the horizon being at 0.85): no prediction; it says where the term acts.

## Amendment 2 (13:03, before the runs D and D0)
H has a consequence for the default. ε (h/M)⁵ of R0 is reached with ε = 0.1 where M/h is (1/5)^(1/5) = 0.72 of R0's: a hole of mass parameter 0.5 at h = 1/8 (M/h = 4; the example of the guide's run-file chapter has these numbers) has 0.1 (0.8/0.5)⁵ = 1.05
in R0's units, twice R0's.
**D**: R0 with mass 0.5, spin scaled with M² (0.0977), ε = **0.1**, to t = 24. H predicts that it runs away: more than 0.5 (its own M) by t = 24, growing velocity. **D0**: the same with ε = 0.01 rests in comparison (less than a third of D's distance); if D0 runs as D does, the coarse grid itself is the
cause there, not the dissipation.

## Amendment 3 (13:33; the default comes first; before these runs passed t = 2)
D and D0 of amendment 2 ended at once: "Bowen–York solve: no convergence in 200 iterations" (finite differences); repeated with the spectral solver as **D40** and **D40e01**, now to t = 100. For the border in cells per mass at **ε = 0.1, h = 1/8**, the same hole scaled (spin with m²):
D45, D50, D57, D64 with m/h = 4.5, 5, 5.7, 6.4 to t = 100. In R0's units ε (h/m)⁵ is 2.1, 1.16, 0.69, 0.36, 0.20 (D40 to D64) and 0.21 for D40e01.
H predicts: distances ordered by that number at equal t/m, D40e01 like D64 although its grid is as coarse as D40's, and D40 and D45 running away at a rate of at least 0.1/M. **Runs away** here: more than 1 m from the start with a speed still growing over the last quarter before that. **Slow drift**: more than
0.1 m at t = 100 m. Refuted if D40e01 runs as D40 does, or if the order is not kept.
Judged before this amendment: Rin (0.5 only within r = 0.5) 0.33 M at t = 24, runs; Rout (0.5 only outside) 0.02 at t = 20.5, rests; XM (χ, γ̃) 0.77 at t = 30, runs; XA (K̂, Ã, Θ) 0.01 at t = 25.5, rests, stopped there; S1's velocity grows at 0.090 per M over t = 30 to 40, as H said; S2 (no spin) runs along the
diagonal; E is 0.29 M away at t = 20 (H said 0.15 to 0.6), but its rate by the rule written above is 0.019, outside 0.07 to 0.14, because the first swing of the gauge is already 0.1 M and falls into the rule's window; over t = 12 to 24 see the README.

## Amendment 4 (13:52; before D80 and D100)
D40 (4 cells per mass, ε = 0.1) runs away: 0.111 at t = 20, speed growing at 0.093 per M; D40e01 rests (0.005). H is right there; its order is not kept among D40, D45, D50 at t = 20 (0.11, 0.79, 0.21), where the first swing of the gauge differs. D45 is past the mark of "runs away" and is stopped; D57 is paused for:
**D80, D100**: the same hole with m/h = 8 and 10 (spin with m²), ε = 0.1, to t = 100. In R0's units 0.066 and 0.021. A value of cells per mass **rested** if the hole is within 0.1 m of its start at t = 100 and its speed (mean over t = 90 to 100) is below 10⁻³ and not larger than over t = 60 to 70; otherwise it is reported as a drift.
H predicts that both rest.

## Amendment 5 (14:31; before Z40, U40, C40, Z64, B0)
**What does not fit H.** D40e01 (4 cells, ε = 0.01) only starts later: 0.005 at t = 20, 0.15 at t = 50. D80 (8 cells) creeps, 0.031 at t = 40 and faster and faster, while D64 (6.4 cells) comes to rest at 0.03. So the explicit dissipation is not the root by itself, and ε (h/M)⁵ does not order the slow cases.
**H restated (H2).** The resting state of the discrete equations at an unresolved puncture has a growing mode, a velocity. *Any* numerical dissipation of χ and γ̃ inside the horizon feeds it: the Kreiss–Oliger term, and the part of the fourth-order lopsided advection that differs from the centred stencil,
which is h⁴|β|∂⁵/12 with a dissipation equal to ε = (8/3)|β| (about 0.5 where the shift is largest, more than the default). At ε = 0 the latter is left.
**Predictions**, all at 4 cells (as D40) with ε = 0: **Z40** starts by itself, more than 0.1 M away at t = 60. **U40**, the lopsided part of the advection of χ and γ̃ doubled: at least three times as far as Z40 at t = 40. **C40**, the advection of χ and γ̃ centred: less than a third of Z40 at t = 40 (if it does not
break up on grid noise, which would leave it open). If C40 runs as Z40 does, the lopsided part is not what drives the case without dissipation, and the centred differences across the puncture are left. **Z64** (6.4 cells, ε = 0): no prediction from H2 beyond "not faster than R0".
**B0**: R0 with a budget every 0.5: in shells to r = 1.4 the net force (1/8π)∫√γ ∂_t M_i of the dissipation, of the lopsided part and of the whole right-hand side. H2 says: between t = 10 and 24 the dissipation's net force within r = 0.5 points along the motion (angle below 45°) and is at
least a third of the growth of the momentum at r = 1.4 in size. Otherwise H2 is wrong about how the term acts.

## Amendment 6 (14:51; before H40)
C40 broke up at t = 6 (det γ̃ off by 0.7 at t = 5.5): open, as foreseen. In its place **H40**: the lopsided part of the advection of χ and γ̃ halved. H2 predicts less than half of Z40's distance at t = 40.

## Amendment 7 (15:21; before T10a, T10b, T12)
D100 (10 cells) rested by the mark of amendment 4 (0.009 at t = 100); D80 (8 cells) did not (0.182, a constant 0.0026). U40 went 0.061 at t = 40 against Z40's 0.111: **the second half of H2, that the lopsided part of the advection is the driver without dissipation, is refuted**; Z40 did start by itself. U40 is stopped there.
Does "10 cells" hold for more than one hole? Same mark (within 0.1 m at t = 100, speed over t = 90 to 100 below 10⁻³ and not larger than over 60 to 70): **T10a** at (0.05, 0.01, 0.09), **T10b** as D100 with the finite-difference initial data (pA's kind), **T12** with m = 1.5 (12 cells; finest boxes of 41 points,
since the horizon outgrows 33). If one of them drifts, the rule of 10 falls. At most 4 runs at once from here on.

## Amendment 8 (15:29; before K0, K1, KF)
**The budget (B0) fails its prediction**: the dissipation's net force within r = 0.5 changes sign from one half M to the next (cosine with the motion −0.8 to 0.9), in terms of size 0.02 to 0.3 that nearly cancel against others, while the momentum at r = 1.4 grows by 0.002 to 0.01 per M. The net force inside is no usable quantity
at an unresolved puncture.
**H3, a cause that covers both cases:** χ ~ r² has its zero at the puncture, one cell or less from grid points. A sixth difference across it pushes χ below zero there, and so does the unresolved interior alone at 4 cells. The right-hand side then divides by the floor, 10⁻⁶ (`CHI_FLOOR`): terms such as (∂χ)²/χ jump by
orders of magnitude from point to point, by the place of the puncture in its cell and by its motion. That makes the momentum.
Measured in **K0** (R0) and **K1** (ε = 0.1): the number of points with χ at or below 10⁻⁶, 10⁻⁴, 10⁻³, 10⁻². H3 says: K0 has points at the floor for most of t = 8 to 24, K1 has none or at most half as many. **KF**: R0 with the floor at 10⁻³: H3 says less than a third of R0's distance at t = 20 (0.328), that is, below 0.11.
If KF is above 0.22, H3 is refuted.

## Amendment 9 (17:11; before c2L, c15L)
c3 (0.3) 0.128 at t = 20, rate 0.147; c2 (0.2) 0.041, rate 0.23; both still faster at t = 24. **Prediction 3 of amendment 1, a rate that rises with ε, is wrong**: a smaller dissipation starts the hole later and lower, not with a smaller rate. Whether 0.2 ends as a runaway or stops like 0.1 (D64, 0.030) is not to be seen at t = 24:
**c2L** and **c15L** (0.15), 6.4 cells, to t = 60; no prediction. "Runs away" = more than 1 M at t = 60 or a speed above 0.02 there; "stops" = below 0.1 M with a falling speed.

## Amendment 10 (17:45, by the lead session): two runs that try to break the proposed warning
The README proposes to warn when m/h < 10 or ε (h/m)⁵ > 5·10⁻⁶; the second number was read off after the runs. Two runs, not made before, default program, to t = 100:
- **T10a05**: T10a (10 cells) with ε = 0.5: ε (h/m)⁵ = 5.0·10⁻⁶, at the border. The formula says it does not run away. *Prediction:* distance at t = 100 below 0.1.
- **D8003**: D80 (8 cells) with ε = 0.3: 9.2·10⁻⁶, among those that drifted but did not run away. *Prediction:* distance at t = 100 between 0.1 and 0.6, speed below 0.01. Above 1.0 or a speed that still grows at the end: the formula puts the border too high.
If T10a05 is above 0.1 the second condition is too loose and is not proposed. One run each; no mark is moved.

## Result of amendment 10 (18:25): both predictions failed, the second condition of the warning is not proposed
| run | t = 20 | 40 | 60 | 80 | 100 | speed over the last 10 |
|---|---|---|---|---|---|---|
| T10a05: 10 cells, ε = 0.5 | 0.007 | 0.028 | 0.078 | 0.148 | 0.225 (predicted below 0.1) | 0.0039, still rising slightly |
| T10a: the same with ε = 0.1 | 0.0005 | 0.0017 | 0.005 | 0.010 | 0.016 | 0.0003 |
| D8003: 8 cells, ε = 0.3 | 0.036 | 0.179 | 0.392 | 0.626 | 0.874 (predicted 0.1 to 0.6) | 0.0126 (predicted below 0.01), still rising slightly |
| D80: the same with ε = 0.1 | 0.005 | 0.031 | 0.077 | 0.129 | 0.182 | 0.0026 |

More dissipation makes the drift clearly larger at 10 and at 8 cells too, at values of ε (h/m)⁵ where the formula allows it. **So the number 5·10⁻⁶ is refuted as a safe border.** What the runs carry is simpler: fewer than 10 cells per mass is a reason to warn,
and any dissipation above 0.1 with a puncture is another, at 10 cells still. Where a higher dissipation becomes harmless (12 cells? 15?) has not been run.
