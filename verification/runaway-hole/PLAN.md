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
