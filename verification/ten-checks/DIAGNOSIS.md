# Why rows 3, 4, 6, 7 and 8 failed: a diagnosis

Started 23 December 2026. The verdicts and marks in `README.md` and `plan_marks.md` stay as they are; nothing here re-judges them.
Findings are put in three classes: **shown** (a run that changes only this moves the result, and the run that would have refuted it was made),
**likely** (fits everything seen, one alternative left), **open**.
Papers as in `plan_marks.md` (CH12, D18), read again from the arXiv sources.

## Plan, written before any run

### What reading the papers again gave

1. CH12, set-up: ρ = 1 in the figure of the wave (its curves have 51 points) and A = 0.1 (its curve at t = 0 is (1 − A sin 2πx)^(−1/3) − 1 with A = 0.1 to 2·10⁻⁵). The plotted "γ_yy − 1" is the *conformal* component:
   the physical γ_yy is 1 for all time in flat space with waves along x. γ̃_yy = γ_xx^(−1/3) knows the coordinates in the slice, **not the lapse**. Second-order stencils, second-order upwind advection, dissipation −σ dx³ (D₊D₋)² with σ = 0.02 and
   no factor 1/16, Courant factor 0.5 (0.25 shifted), det γ̃ = 1 and tr Ã = 0 set after every time step, κ = 0, η = 2; gauge ∂_tα = −2αK̂ + β∂α, ∂_tβ = Γ̃ − ηβ + β∂β. The gauge equations are those of our `puncture-ch`.
   The same figure shows 1+log slicing with *zero* shift to t = 1000: the wave stops moving and a standing profile stays, of about half the first amplitude. In that gauge ln γ_xx − α does not change with time, so a standing profile of half the
   amplitude means that the lapse has become uniform, near 1.
2. The slicing ∂_tα − β∂α = −2αK is geometrical: which slices are taken, and the lapse on them, does not depend on the shift, so neither η nor the driver can damp the lapse.
3. D18 does not evolve our Z4c. With s = 1, c = 0 its equations keep the term −αKΘ in ∂_tΘ and take K̂Ã_ij, not (K̂ + 2Θ)Ã_ij, in ∂_tÃ_ij; and the damping of Γ̂ is multiplied by c, so it is absent. Ours (as CH12) damps Γ̂ at 2κα. The solver's function
   `z4_sc_rhs` called with Z4c is D18's system, except for the damping of Θ (2κ, D18 prints κ).
4. D18's curves of the expanding Gowdy wave at ρ = 1 go to t = 20 (Z4c-d) and t = 40 (CCZ4-d). With a term −κα Θ, RK4 and Δt = 0.25 Δx this is impossible (κα Δt > 2.79 from α = 557, t ≈ 13 to 14, on).

### Hypotheses, runs and predictions

**P (puncture gauge, rows 3, 4, 6).**
- P1. η cannot damp the lapse (linear theory and 2. above). *Run:* η = 2, η = 0 and zero shift: the smallest and largest lapse on the slice must be the same to truncation error. *Refuted* if η changes them beyond that.
- P2. An independent program (flat space, zero shift, three variables α, γ, K, Fourier derivatives, no code of the solver) gives the true lapse at A = 0.1 and 0.01. *Prediction:* same lapse as the solver, collapse at T ≈ 140 included. *Refuted* if the independent
  lapse does not collapse: then the solver is at fault.
- P3. With CH12's settings copied (second order, their dissipation, projection, Courant factor, 51-point grid) our program gives their curves of γ̃_yy at the times of the figure. If so, what they plot dies while the lapse does not, or their coarse
  second-order scheme damps the lapse: the lapse of the same run decides, and the runs at ρ = 2, 4 tell whether that survives refinement. *Refuted* if the curves differ by more than the change from ρ = 1 to 2.
- P4. One change at a time from our settings to theirs, to name the one that matters.

**G (expanding Gowdy, row 7).**
- G1. The runs end because κα Δt passes the limit of RK4. *Predictions:* half the time step moves the end by 2 ln 2 ≈ 1.4 in t; a quarter by 2.8; κ → κ/α removes this end. *Refuted* if the end does not move so.
- G2. What ends the runs with κ = 0 is something else: the trace of Ã, never removed by us. *Prediction:* κ = 0 or κ/α together with D18's projection reaches 26 to 28. *Refuted* if it does not; then look at the violation that grows first.

**C (collapsing Gowdy, row 8), Z4c.** One change at a time: C1 D18's system (3. above); C2 damping of Θ at κ; C3 no damping of Γ̂; C4 tr Ã removed at each substep; C5 Γ̂ from the exact derivative; C6 κ = 0 against D18's undamped curves, which leaves out
every question about damping. *Prediction:* C1 with C2 (all of D18) brings Z4c to within 20 % of the paper; for CCZ4 C2, C4 and C5 are left. The cause is the change without which the factor returns.
*Refuted* if all of D18's settings together still leave a factor 2.

### Second plan, after the first group of runs (same day)

Seen so far: G1 holds and G2 is refuted; P2's prediction (the independent lapse collapses too) is **refuted**; C1 brings Z4c inside the factor 2.
- P5. In the independent solution at A = 0.1 the lapse wave stays but steepens; the solver's Θ and Z grow until the lapse collapses. *Runs:* A = 0.1, ρ = 2, 4, 8 against the independent lapse; the same with κ = 1, projection, CCZ4, more dissipation; A = 0.05.
  *Prediction:* agreement at fourth order while the wave is resolved; collapse only after that; A = 0.05 later than A = 0.1. *Refuted* if ρ = 4 and 8 leave the independent solution at the same time and by the same amount before the wave has steepened.
- P6. A = 0.01 to T = 1000, ρ = 1, 2, 4, against the independent solution. *Prediction:* order 4, the lapse wave stays. *Refuted* if the lapse decays with finer grids.
- P7. The metric (what CH12 plot): the driver is a damped oscillator pushed by the lapse wave, so γ̃_yy − 1 must stay of the order of the lapse wave too. *Prediction* (linear): a computed amplitude, met by the solver at A = 0.01. *Refuted* if the solver differs from it by more than its truncation error.
- C7. The factor of about 1.5 that is left in both Gowdy rows: dissipation (0, 0.5), time step (C = 0.05), κ/α in the collapsing run. *Decides* which of them carries it; if none, it stays open.
