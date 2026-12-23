# Why rows 3, 4, 6, 7 and 8 failed: a diagnosis

Started 23 December 2026. The verdicts and marks in `README.md` and `plan_marks.md` stay as they are; nothing here re-judges them.
Findings are put in three classes: **shown** (a run that changes only this moves the result, and the run that would have refuted it was made),
**likely** (fits everything seen, one alternative left), **open**.
Papers as in `plan_marks.md` (CH12, D18), read again from the arXiv sources.

**Corrected the same day, after a second reading by another session:** (1) the independent solution at A = 0.1 is a smooth wave only until about T = 95 and most likely becomes singular at T of about 105 to 110; an earlier version said that it
"stays up to T = 120". (2) A uniform lapse is now excluded by an exactly conserved integral, not by the argument from ∫K dl. (3) Row 8 was shown for ρ = 1 and 2 only. The new checks and their results are in `plan_repairs.md` and `README.md`.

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
4. D18's curves of the expanding Gowdy wave at ρ = 1 go to t = 20 (Z4c-d) and t = 40 (CCZ4-d). With a term −κα Θ, RK4 and Δt = 0.25 Δx our program would pass the limit of RK4 before that (κα Δt > 2.79 from α = 557, t ≈ 13 to 14, on).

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

## Results (23 December 2026, afternoon)

The judged program is unchanged. The runs are of `solver/examples/ten_checks_diagnosis.rs` (solver's own right-hand sides, one switch at a time); scripts and job lists in `scripts/diagnosis`, tables in `results/diagnosis`. Processor only.
The first two groups of runs followed the plans above; the last group (D18's system on the gauge wave, row 4) was added without a plan, after C1.

| row | cause | class | whose |
|---|---|---|---|
| 3 | the mark is wrong for these equations: the lapse wave does not die out, and our run is right | **shown** | our check |
| 4, 6 (puncture gauge) | the wave steepens and most likely becomes singular at a finite time (T of about 105 to 110 at A = 0.1); no grid can follow it beyond; after that the constraint violation grows and the lapse collapses | steepening, and agreement before it: **shown**; that the one causes the other: **likely** | our check |
| why CH12's wave dies out | not found; neither their settings nor η explain it | **open** | – |
| 7 | the damping term −2κα passes the stability limit of RK4 as the lapse grows | **shown** | the solver's form of the damping; with it our runs are shorter than D18's curves |
| 8, Z4c | D18's "Z4c" is another system than ours: no damping of Γ̂, and other terms with Θ | **shown** | our check |
| 7 and 8, a factor of 1.2 to 1.6 that remains | – | **open** (inside the factor 2) | – |

### Rows 3, 4, 6: the puncture gauge

**What theory says (P1, P7).** Linearised, ∂_tα = −2K̂ and ∂_tK̂ = −∂²α: a wave of speed √2 without damping. η enters only the shift; the driver is a damped oscillator pushed by the lapse wave. For our data (A, k = 2π) the free part of the shift dies as e^(−ηt/2),
and γ̃_yy − 1 stays at 0.0060 (A = 0.01) or 0.054 at t = 14 (A = 0.1). So in these equations **the metric cannot become flat while the lapse wave lives**; marks on the metric would have failed as well. Beyond linear order: the slicing is geometrical, so the shift cannot act on it,
and the exact solution cannot reach a uniform lapse. In flat space with zero shift √γ_xx e^(−α/2) does not change with time at any point, and ∫K dl over the circle is 0; from the two, **I = ∫√γ_xx(0) e^(−α(0)/2) Ei(α/2) dx is constant**
(checked: to 10⁻⁹ until T = 95, `singular.py`). At A = 0.1 a uniform lapse with this I would have to be 0.99969. A uniform lapse on a straight slice of the length 1 has to be 1.00157. The two do not agree, so neither a flat uniform state nor a lapse that collapses everywhere belongs to the exact solution.

**An independent program agrees with the solver** (`slicing.py`: flat space, α, γ_xx, K only, zero shift, Fourier derivatives). Largest difference of the smallest or largest lapse on the slice (extremes over the grid points, solver with the driver, η = 2):

| | ρ = 1 | ρ = 2 | ρ = 4 | ρ = 8 |
|---|---|---|---|---|
| A = 0.01, T = 1000 (wave: ±0.0070) | 5.8·10⁻³ | 1.5·10⁻³ | 1.3·10⁻⁴ | |
| A = 0.1, T = 40 (wave: ±0.055) | 5.5·10⁻³ | 4.7·10⁻⁴ | 3.4·10⁻⁵ | 2.4·10⁻⁶ |
| A = 0.1, T = 60 | 1.3·10⁻² | 3.8·10⁻³ | 2.5·10⁻⁴ | 1.5·10⁻⁵ |
| A = 0.1, T = 80 | 1.2·10⁻² | 1.4·10⁻² | 1.9·10⁻³ | 1.6·10⁻⁴ |
| A = 0.1, T = 100 | 5.2·10⁻² | 1.2·10⁻² | 1.6·10⁻² | 2.9·10⁻³ |

At A = 0.01 the lapse wave of the independent solution has 1.39 times its first range at T = 1000 (the solver: 1.37 at ρ = 4), and the solver's γ̃_yy − 1 is ±0.0059 against ±0.0060 in linear theory. The mark "at most a tenth" was wrong. P6 holds, and P1: zero shift, η = 2 and η = 8 give the same lapse up to truncation error.

**A = 0.1 (P2 refuted, P5 holds).** I had predicted that the independent lapse collapses as well. It does not: it stays between 0.929 and 1.070 for as long as the solution is smooth. But the wave steepens, and most likely it becomes singular at a finite time. Largest |∂_xK| with 512, 1024 and 2048 points:

| T | 0 | 60 | 80 | 90 | 95 | 100 | 105 |
|---|---|---|---|---|---|---|---|
| 512 | 2.3 | 10.1 | 33.8 | 85.7 | 153 | 289 | 631 |
| 1024 | 2.3 | 10.1 | 34.1 | 93.2 | 188 | 443 | 1373 |
| 2048 | 2.3 | 10.1 | 34.2 | 95.0 | 198 | 539 | 2339 |

Its inverse falls faster than an exponential and points to 0 at T of about 105 to 110 (0.0292, 0.0186, 0.0105, 0.0051, 0.0019 at T = 80, 85, 90, 95, 100 with 2048 points). So the independent solution is good until T of about 95; an earlier run to T = 120 was set by its own grid after that.
The smallest and largest lapse are far from the steep place and agree to 3·10⁻⁶ among the three until T = 105.
Each grid of the solver follows the independent solution at fourth order until about T = 60, 80, 100 (ρ = 2, 4, 8) and then leaves it; Θ grows by e every 17 crossing times at ρ = 2 and reaches about 10⁻² near T = 120 for ρ = 2, 4 and 8 alike; then the lapse collapses, at T between 130 and 140, also at ρ = 8. That is why finer grids do not move the collapse: none of them can hold the solution past the time of the singularity.
At A = 0.05 the steepening is about 4 to 5 times slower (|∂_xK| ×10 at T of about 350 instead of 72) and the collapse comes between T = 400 and 500 instead of near 130.
What helps, at ρ = 2: projection alone nothing (α at T = 140: 0.09 without, 0.09 with); κ = 1 delays (at T = 180 α = 0.30), CCZ4 with κ = 1 more (0.70), κ = 1 with σ = 1 and projection most (0.95 at T = 180, 0.82 at T = 200). None follows the exact solution any longer.
So **this test has no smooth solution to compare with at T = 1000**, on any grid. "Likely" and not "shown" for the last step (unresolved wave → growth of Θ → collapse): and no run can keep the wave resolved to T = 140 if it is singular before.

**CH12's settings, copied** (P3): second order, −σdx³(D₊D₋)² with σ = 0.02, projection after every step, Courant factor 0.5, ρ = 1, A = 0.1. Their Fig. 8 read from the file (51 points a curve):
- 1+log with zero shift: their curve for t = 2 agrees with our copy at t = 2.0 to 0.0022 rms (10 % of the wave) and is matched to 0.0005 at other phases of the same wave: the wave has its full amplitude. By their t = 14 the moving part has fallen to a third, by 60 to nothing. In our copy it does not fall. The standing part left over (half of the first amplitude) then
  decays by 0.79 between t = 60 and 1000, exactly what σ = 0.02 at ρ = 1 gives (e^(−σk⁴dx³·940) = 0.79). So their dissipation, grid and amplitude are as we read them. What removes the lapse wave in their runs we have not found.
- **It is not η.** ln γ_xx − α is constant in time for zero shift, so that panel shows the *lapse* wave dying with no shift at all. The statement in their conclusions, that the puncture gauge "rapidly pushes the lapse to a constant", describes their runs; in neither of our two programs do the printed equations do it. The results differ, and we do not know why.
- Their lower right panel (harmonic lapse and shift): the exact solution is an unchanged travelling wave; the mean of their curve is 0.18 at t = 14, that of our copy −0.08 at ρ = 1 and 0.003 at ρ = 2. So in our program the settings of this figure need more than ρ = 1 at A = 0.1.
- With η = 0 theirs crashes soon after 7.2, our copy between 14 and 16. Γ̃ = 0 at the start ("the remaining variables to zero", read literally) was tried and fits worse.
- P3 as predicted is therefore **refuted**: with everything the paper states we do not get its curves after t = 2. What damps the lapse in their program is open.

### Row 7: expanding Gowdy

**G1 shown.** Non-finite time against the time at which 2κα_max Δt = 2.785 (the limit of RK4 on the negative axis), output every 0.05:

| run (Z4c unless said) | limit passed at t | ends at t |
|---|---|---|
| ρ = 1, Courant factor 1/4, 1/8, 1/16 | 13.5, 14.9, 16.4 | 13.9, 15.2, 16.6 |
| ρ = 2, the same | 14.9, 16.4, 17.8 | 15.2, 16.6, 18.0 |
| ρ = 4, 1/4 and 1/8 | 16.4, 17.8 | 16.6, 18.0 |
| ρ = 2, κ = 2, 0.5, 0.1 | 13.5, 16.4, 19.7 | 13.8, 16.6, 20.0 |
| ρ = 1, 2, CCZ4 | 13.5, 14.9 | 13.8, 15.2 |
| κ → κ/α, ρ = 1, 2, 4 (what ends these runs: below) | never | 38, 38, 39 (Z4c); 34, 31, 36 (CCZ4) (output every 1) |

The end follows Δt, κ and the grid as predicted, 0.2 to 0.4 after the limit. With κ/α nothing else is changed. The trace of Ã plays no part (G2 **refuted**: same ends with projection). With κ = 0 the runs end at 15, 20, 23 (Z4c) and 11, 13, 16 (CCZ4), whatever the time step: there the constraint violation grows by itself, so some damping is needed.

**What ends the runs with κ/α** (`plan_repairs.md`, E1 and E2, both as predicted; `results/diagnosis/row7_chi_floor.txt`). For our Z4c it is a floor in the solver: the right-hand side takes χ no smaller than 10⁻⁶ (`CHI_FLOOR`, meant for punctures), and here det γ_ij passes 10¹⁸ at
t of about 37. The same program built with a floor of 10⁻¹² goes on to the end of the run, t = 46, at ρ = 1 and 2 with κ = 1 and 2; its relative error is then near 1, so nothing is gained for the test. CCZ4 and D18's system end earlier (t = 21 to 35) and **do not move with the floor**;
their relative error has passed 0.6 by then.

**What ends CCZ4 and D18's system earlier** (`plan_repairs.md`, F1 to F5; `results/diagnosis/row7_theta.txt`; κ/α with κ = 1, ρ = 1 and 2). It is what the equations of Θ and K do with the violation of the constraint. α|K| stays near 0.5 here, but Θ does not fall as K does: α|Θ| grows to 0.2 to 1.5 at the end. **Shown** by changing this alone:
with Θ set to 0 after every step and K kept, all four runs go on to the floor's time (38 to 39 in place of 33, 30, 21 and 25; that it is the floor which ends them there is read from the time, not tested). So they do with Θ damped ten times as fast, if K is kept. In CCZ4 it is, by the form of its equations. In D18's system the damping of Θ keeps K̂ = K − 2Θ instead, and so changes K by twice what it takes from Θ:
there ten times the damping gives 20 and 28, two hundred times gives 17 and 24, and the same dampings with K kept give 38 and 39. With Θ set to 0 and K̂ kept the ends are 17 and 23, so a large Θ is not needed: the violation may leave Θ, but it must not leave K. Two of the predictions on the way were wrong (F2 for D18's system at ρ = 1, and F4) and led to this.
The time step has no part at D18's ends and at CCZ4's for ρ = 2. For CCZ4 at ρ = 1 half the step moves the end from 33 to 39, with a relative error of 0.7 and more after 33: that run is lost as a solution at the same time and only avoids the blow-up. **Open:** why our Z4c, which also keeps K̂, is not hit, and where the violation comes from that Θ then carries.
Nothing in the solver is wrong here, and nothing is changed: these are properties of the two systems of equations with this gauge.

The floor acted without a word: nothing in the log or the output said it. It now does (attribute `chi_floor`). It is not a matter of this test alone: in a universe χ = 1/a², and from a = 1000 on every point is below the floor. A homogeneous radiation universe has the right scale factor to
3.5·10⁻⁴ until then, is off by 1 % at 1100 and by 68 % at 1500 (`results/diagnosis/chi_floor_universe.txt`). No run file of this repository goes that far. There is no other floor on α or χ in the solver or the kernels.

*Since then:* in a cosmological run the floor is 10⁻⁶/a_ref(τ)², at the same depth below the homogeneous universe at every time, and the cosmological fluid, which had none, takes the same one (`verification/cosmology-step/PLAN.md`). For the testbeds, which have no puncture, a floor that only keeps χ positive is enough.

**What the paper did.** Its Courant factor is 0.25 and κ = 1/L = 1, printed as −κα Θ. With these our program ends at t of about 14 at ρ = 1; the paper's curves run to 20 and 40. The numbers differ. And its "-u" and "-d" panels for the expanding wave are **the same curves**: CCZ4-u and CCZ4-d agree at every point of the vector figure, for the metric and for H; Z4c-u and Z4c-d to 4·10⁻⁴ of a decade (in the collapsing case they
differ clearly). Our marks for row 7 were set on the "-d" curves.
Of what we tried, a damping that is not multiplied by the lapse comes nearest to these curves; which damping the paper's runs had we do not know. D18's system with κ/α gives 1.53 times the paper's error at ρ = 2, the same factor from t = 2 to t = 22 (1.44 to 1.57) while the error grows by 12 decades, and its last finite output is at t = 21, 25, 30 (paper 20, 26, 27). For CCZ4 with κ/α the factor is 1.55 to 1.46 until t = 10; later ours is below. With κ = 0 the ratio is not constant (2 at t = 2, 120 at t = 10 for CCZ4).
GRChombo (arXiv:1503.03436) also reaches about t = 30 and does not print its damping for this test in the passage read.

### Row 8: collapsing Gowdy, Z4c

Ratio of our largest error to the paper's (whole run / after T = 900):

| one change | ρ = 1 | ρ = 2 |
|---|---|---|
| none (our Z4c, as CH12) | 1.98 / 2.21 | 2.36 / 2.41 |
| Γ̂ not damped | 1.23 / 1.34 | 1.18 / 1.25 |
| Γ̂ damped at κα instead of 2κα | 1.38 / 2.12 | |
| Θ damped at κα instead of 2κα | 1.03 / 2.23 | |
| tr Ã removed after every substep | 1.98 / 2.18 | |
| Γ̂ from the exact derivative | 1.98 / 2.21 | |
| κ/α instead of κ | 2.14 / 2.17 | |
| **D18's own system** (`z4_sc_rhs`, s = 1, c = 0) | 1.26 / 1.30 | 1.22 / 1.32 |
| the same with tr Ã, Γ̂ at the start, or κ/α changed too | 1.25–1.27 / 1.21–1.32 | |
| D18's system, Θ damped at κα as printed | 1.40 / 1.62 | |
| CCZ4 | 1.31 / 1.38 | 1.29 / 1.36 |

**C1 shown for ρ = 1 and 2** (ρ = 4: see the new rows in `README.md`). What brings the factor from 2.4 to 1.3 is the damping of Γ̂: in D18's equations it carries the factor c, which is 0 for "Z4c", so their Z4c-d damps Θ only. Ours is the Z4c of CH12, which damps Γ̂ at 2κα. In this test that damping makes the error larger (with κ = 0 both systems have errors nearer to each other).
**A second, independent proof that it is another system** (row 4, Z4c-d, A = 0.1, harmonic slicing), where our Z4c was "90 times better than the paper" and outlived it:

| L∞ error | ρ = 1, T = 50, 100, 150 | ρ = 2, T = 50, 100 | ends (error 1) |
|---|---|---|---|
| D18 (g_tt) | 0.241, 0.393, 1.10 | 0.0154, 0.142 | 161, 211 |
| D18's system in our program (g_xx) | 0.197, 0.345, 0.81 | 0.0126, 0.124 | passes 1 before 200, non-finite at 248; non-finite at 219 |
| our Z4c (4b, g_tt) | – | 1.8·10⁻⁴, – | none at ρ = 2 |

Taking only the damping of Γ̂ out of our Z4c makes it crash in that test at T = 43 and 54. So **D18's choice is not a repair for the solver**.

D18 prints −κΘ in the equation of Θ; our program has −2κΘ, as Alic et al. (with κ₂ = 0). Both are in the table. What we see: the printed equations of K for s = 1 (+κΘ) and for s = 0 (−3κΘ) go over into each other with 2κ, and with κ our CCZ4 crashes in the collapsing run, where the paper's CCZ4-d goes on. Which of the two its runs had we do not know.
The factor of 1.2 to 1.6 that is left (also between CCZ4 and CCZ4, also undamped, where it reaches 2.0 to 2.2 after T = 900) is **open**. It is not: the time step (Courant factor 0.05 gives the same error), the trace, Γ̂ at the start, the way Γ̃ is differenced (tried in D18's system). Dissipation matters at ρ = 1 only for the collapsing run (σ = 0: 0.89 / 1.46) and not at all for the expanding one.

## Proposals (nothing of this is built; for the Author to decide)

1. **Rows 3, 4, 6, puncture gauge: our check was wrong; an amended check.** Compare the lapse with the independent solution and the metric with it or with linear theory. Marks: order between 3.5 and 4.5 of the difference in the smallest and largest lapse from ρ = 2 to 4; (a) A = 0.01 to T = 1000, difference at ρ = 4 at most 5 % of the wave at any output; (b) A = 0.1 only to T = 60, at ρ = 4 at most 2 % of the wave;
   no mark after the wave steepens, and that said on the page. Because the numbers for these two amplitudes are now known, a blind check should use amplitudes not run here (0.02 and 0.07 for instance), with the end time of (b) scaled as 1/A².
   Text for the page: "The paper reports that the wave dies out. In our program, and in an independent one, it does not: the results differ, and we do not know why."
2. **Row 7: an option in the solver, κ₁ → κ₁/α** (Alic et al. 2013, arXiv:1307.7391, eq. for κ₁ → κ₁/α, introduced there for the interior of black holes). Places: `z4c_rhs` (`solver/src/spacetime/z4c.rs`, the terms with `kappa1` in K̂, Θ and Γ̂) and `z4_sc_rhs_with` (`damp_k`, Θ, Γ̂), the same in the kernels of the graphics cards, the run file, the check-point identity.
   Off by default: then no golden run changes. On by default would change every golden run with κ₁ > 0. Alternatively, or besides, a warning or a stop when 2κ₁α_max Δt passes 2.7: today such a run dies without a reason given. Black-hole runs do not meet the limit from this side (α ≤ 1).
   An amended row 7 would use the option and mark the ends (18, 23, 24 and 36, 23, 25): known already to be met, except CCZ4 at ρ = 1, whose last finite output is at 33. It would not be blind, and the text must say that the paper's u and d curves are the same.
3. **Row 8: our check was wrong for Z4c**, since it compares two different systems of the same name. Amended: run `z4_sc_rhs` with (1, 0) and damping 2κ against "Z4c-d", factor 2 as before (known: 1.2 to 1.3 at ρ = 1, 2; ρ = 4 not run), and for our own Z4c only the order. The same holds for rows 4b, 6b and 7 of Z4c. No change of the solver.
   Also useful: a line in the documentation that the solver's Z4c is that of Cao & Hilditch, which damps Γ̂ at 2κ₁α, twice the rate of the Z4 system (their equation for Z_i has κ₁α) and of CCZ4.
4. **Questions for authors, after a search for errata:** D18: which damping was in the code, and are the u and d panels of the expanding wave one set of runs? CH12: what damps the lapse wave with zero shift?

Not tested: graphics cards; more than one dimension; the shifted wave (row 6) with the independent program (it is the same slicing problem with other data).
