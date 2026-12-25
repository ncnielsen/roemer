# Ten checks: marks taken from the papers or from theory, fixed before the judgement

Written 23 December 2026. Committed and pushed before any result of this code was looked at by the writer of this file.

## What had been seen, and what "blind" means here

The numbers of this code for these ten rows **had been published before** (website, results files, tests). The marks are therefore blind
**on the part of the writer only**: the writer had not seen them. What was read: the papers; `benchmarks/runs/testbeds/*.sh` and the two film run
files (set-up); the *form* of `soft-checks/plan_marks.md` (its first check, on another subject); the source of `solver/src/spacetime/testbeds.rs` with
its comments removed, for the exact solutions, gauges and norms; names of files. Seen by accident, all from the unit tests at the end of `testbeds.rs` (no results, only asserted bounds
of runs over one crossing time): order > 3.5 for both gauge waves and Gowdy, order > 2.8 and error < 2·10⁻¹⁴ for the linear wave at ρ = 2, H < 10⁻¹² for
the initial data of collapsing Gowdy. The comments of `boson_star_solitonic.toml` and `proca_star_ps1.toml` quote M = 0.7134, ω = 0.4392, r₉₉ = 3.97 and
ω = 0.95, M = 0.849; these are the papers' numbers (checked in the papers below).
No mark uses any of this. Not opened: website, results, changelog, guide, plans, coordination file, runs of others.

## Papers and places

- **D18** Daverio, Dirian & Mitsou 2018, arXiv:1810.12346. Fourth-order five-point stencils, RK4, sixth-derivative dissipation σ/(64Δx), 50ρ points, schemes "-d" with κ = 1, "-u" with κ = 0.
  Curves are read from the vector figures of the arXiv source with `scripts/extract.py` (output `paper_curves.json`); reading error: 0.2 % of an
  axis, that is about 1 % of a value on the logarithmic axes and 0.01 rad in the phases.
- **CH12** Cao & Hilditch 2012, arXiv:1111.2177. Second-order stencils, σ = 0.02 (fourth-derivative), Z4c, puncture gauge (η = 2). Only statements in the text are used: other order of accuracy, so its errors cannot be a mark for ours.
- **A04** Alcubierre et al. 2004, gr-qc/0305023; **B08** Babiuc et al. 2008, arXiv:0709.3559: definitions. Neither gives a number that a fourth-order code must reach; B08 Sec. 3 gives the only pass/fail rule (robust stability).
- **G05** Gundlach et al. 2005, gr-qc/0504114. **H21** Helfer et al. 2021, arXiv:2108.11995 (not their 2018 paper on oscillatons, arXiv:1802.06733, which has no such stars).
  **E23** Evstafyeva et al., arXiv:2212.08023. **S17** Sanchis-Gual et al. 2017, arXiv:1702.04532.

## Rules

- **Factor 2.** D18 uses the same order of stencils, integrator and dissipation as ours, but other variables, damping terms and code. The leading error
  is then C·h⁴ with C of the same size but not the same number. An error passes if it is **at most twice the paper's** at the same ρ and time; for a fourth-order
  scheme that is the accuracy of the paper's grid coarsened by 19 % (2^¼). Below half of the paper's error: passes, and the text says "smaller than the paper's", not "agrees".
- **Order.** Leading order 4; dissipation is order 5; relative corrections O((kh)²) ≤ 2 % at ρ = 2. Band **3.5–4.5** between ρ = 2 and 4, demanded only
  where the paper's own error is perturbative (phase error below 1 rad, or L∞ below a tenth of the wave).
- **Two formulations.** Each row is judged for Z4c and CCZ4 separately; the row passes when all deciding marks of both pass.
- **Where the published scheme crashes.** A row is *not* called passed "to 1000 crossing times" for that scheme, whatever happens. The marks are then: we live at
  least as long (−10 %) and our error before the crash obeys the factor 2. If we crash later or live on: passes, called "better than the paper; nothing published to confirm it"; the accuracy after the paper's crash is reported with **no mark possible**.
  If we crash earlier: failed.
- *Crash*: a non-finite value, or L∞ of the error above 1 for the waves (the paper's curves end there).
- *Undecided / no mark possible*: the paper gives no number, or our run was not made with the paper's σ, κ, Courant factor and gauge.
- **How measured.** A new small program (an example, no change to the solver) that starts from `testbeds::initial_grid` and steps with the solver's own right-hand side with D18's C, σ and κ for each test,
  Z4c and CCZ4, ρ = 1, 2, 4, writing every crossing time: L∞ errors, and the Fourier coefficient F₁ and mean F₀ of the metric component as D18 eq. (5.8) defines them. Existing results files are reported beside it; where they were made with the paper's settings they must
  agree with the new runs.
- Known differences of set-up in all of rows 1–8: our grid is a line (n × 1 × 1), D18 runs a box, CH12 five points across. Our Θ damping rate is 2κ₁ (as G05 eq. 7 with ρ = 0), D18 prints κ; the factor-2 rule is applied all the same.

## 1. Robust stability

*Published.* B08 Sec. 3: passed if ‖v(t)‖ ≤ A e^{Kt}‖v(0)‖ with A, K independent of ρ. D18 Sec. 4 (T = 10, C = 0.1, σ = 0): "converges as ρ grows" for all schemes; undamped
Z4 schemes bounded in all gauges but geodesic slicing with zero shift. Fig. 1, 2, harmonic slicing, zero shift, L∞(g_ij − δ_ij), median over T = 9.5–10: CCZ4-u 9.88·10⁻¹⁰, 2.58·10⁻¹⁰, 6.64·10⁻¹¹; CCZ4-d
1.10·10⁻⁹, 2.89·10⁻¹⁰, 7.33·10⁻¹¹ (ρ = 1, 2, 4). CH12 Sec. IV B: Z4c with puncture gauge to T = 1000, constraint monitor decreasing.

*Marks* (harmonic slicing, zero shift, D18's settings unless said):
1a. L∞(g_xx − 1) at T = 9.5–10 ≤ 2 × the CCZ4 values above, for CCZ4-u and -d. For Z4c no number is printed: no mark on the size.
1b. E(ρ)/E(2ρ) at T = 10 between 2.5 and 7 (amplitude scales as 1/ρ² → 4; the random mean falls as √ρ more, the largest of more points rises a little), Z4c and CCZ4, κ = 0 and 1.
1c. κ = 0: E(T = 10)/E(T = 1) ≤ 1.5 (paper: 1.0). κ = 1: ≤ 2.6 (twice the paper's 1.28).
1d. A04/CH12 to T = 1000: puncture gauge, Z4c, σ = 0.02, κ = 0.02, dt = 0.5 h: no crash and H (L2) at T = 1000 ≤ H at T = 10, each ρ. With harmonic slicing and zero shift, κ = 0, σ = 0: no crash and E(1000)/E(500) ≤ 3: the
undamped constant modes grow linearly (ratio 2), an exponential mode that is visible exceeds 3. CCZ4 in the same run has no published counterpart; the linear-growth argument holds for it too.
*Failed:* any of these outside. *Not a mark:* long runs with κ = 1 (D18 shows slow growth; no number).

## 2. Linear wave, A = 10⁻⁸

*Theory.* Transverse-traceless modes decouple. Second derivative of order 4: ω_num = k(1 − (kh)⁴/180); RK4 with C = 0.25: a further −C⁴(kh)⁴/120; dissipation: amplitude decays at rate σ(2 sin(kh/2))⁶/(64h), RK4 at
C⁵k(kh)⁵/144. At T = 1000, σ = 0.8: phase lag **8.756·10⁻³, 5.472·10⁻⁴, 3.42·10⁻⁵ rad**, amplitude loss **2.450·10⁻³, 7.69·10⁻⁵, 2.4·10⁻⁶** (ρ = 1, 2, 4).
*Published.* D18 Fig. 7 and 9, zero shift: phase −8.74·10⁻³, −5.3·10⁻⁴, −3·10⁻⁵, amplitude 2.45·10⁻³, 1.1·10⁻⁴, about 5·10⁻⁶ — the theory. Offset |F₀|/A at T = 1000, frozen lapse and shift: up to 0.19 (CCZ4-d), 0.10 (Z4c-d), growing with ρ (rounding errors).

*Marks* (frozen gauge, C = 0.25, σ = 0.8, κ = 1, T = 1000, component g_yy, Z4c and CCZ4, all ρ):
2a. |phase − theory| ≤ 5 % of theory + 5·10⁻⁵ rad. 2b. |loss − theory| ≤ 5 % + 5·10⁻⁵. (5·10⁻⁵: rounding, 2·10⁻¹⁶·√(8·10⁵ steps)/10⁻⁸ ≈ 2·10⁻⁵, times 2.5.) At ρ = 4 the marks only bound the error.
2c. |F₀|/A ≤ 10 × the paper's largest over ρ for the scheme (1.9, 1.0): a random walk of rounding errors, so only the size can be compared. *Failed:* outside, or a crash.

## 3, 4. Gauge wave, A = 0.01 and A = 0.1 (harmonic slicing, zero shift, σ = 1, κ = 1, C = 0.25)

*Published, A = 0.1* (D18 Fig. 14, 16): CCZ4-d runs to 1000; the other schemes crash.

| | ρ = 1 | ρ = 2 | ρ = 4 |
|---|---|---|---|
| CCZ4-d phase of g_xx, T = 200 / 1000 (rad) | −9.2 / — | −0.580 / — | −0.037 / −4.54 |
| CCZ4-d δF₁ of g_xx, T = 300 | 0.107 | 6.69·10⁻³ | 4.33·10⁻⁴ |
| CCZ4-d L∞ Δg_tt, T = 100 | 0.111 | 7.33·10⁻³ | 4.60·10⁻⁴ |
| Z4c-d L∞ Δg_tt, T = 50 | 0.241 | 1.54·10⁻² | 1.02·10⁻³ |
| Z4c-d L∞ Δg_tt, T = 100 | 0.393 | 0.142 | 9.82·10⁻³ |
| Z4c-d curve ends at T | 161 | 211 | 333 |

CH12 Sec. IV D: Z4c, harmonic slicing, zero shift, κ₁ = 1: "the errors do not result in a code crash" (A = 0.01 and 0.1), which disagrees with D18 for A = 0.1; puncture gauge without damping: 1000 crossing times for both amplitudes, the wave is driven to flat space.

*Marks, A = 0.1.*
4a CCZ4: no crash to 1000 at every ρ; phase at T = 200 (ρ = 2, 4) and at T = 1000 (ρ = 4), δF₁ at T = 300 and L∞ Δg_tt at T = 100 (ρ = 2, 4) ≤ 2 × the table; order of the phase at T = 200 and of δF₁ at T = 300 in 3.5–4.5.
4b Z4c: lives to at least 145, 190, 300 (ρ = 1, 2, 4; 90 % of the paper's ends); L∞ Δg_tt at T = 50 (ρ = 2, 4) and 100 (ρ = 4) ≤ 2 × the table; order at T = 50 in 3.5–4.5.
4c Z4c, puncture gauge (CH12's coefficients), σ = 0.02, κ = 0: no crash to 1000, and max α − min α at T = 1000 at most a tenth of its value at T = 0.

*Marks, A = 0.01.* No curve is published; theory: for A → −A the solution is shifted by half a wave, so offset (absolute), phase error and δF₁ are even in A and the nonlinear part falls as A². Prediction: D18's A = 0.1 value / 100 + the linear value of row 2 (σ = 1).
3a CCZ4 and Z4c: no crash to 1000 at every ρ (CH12 for Z4c; the A = 0.1 result for CCZ4).
3b CCZ4: |phase| at T = 1000 ≤ 2 × prediction: ρ = 4: ≤ **0.091**; ρ = 2 (prediction 16 × that of ρ = 4): ≤ **1.46** rad. Order between them 3.5–4.5. ρ = 1 (prediction 12 rad, not perturbative): no mark possible.
3c Z4c: accuracy has no published number and the growth of its error at A = 0.1 is not perturbative: only the order of L∞ Δg_xx at T = 50, 3.5–4.5.
3d As 4c, for A = 0.01.

## 5, 6. Shifted gauge wave, A = 0.01 and 0.1 (harmonic slicing and shift, σ = 1, κ = 1, C = 0.25)

*Published, A = 0.1* (D18 Fig. 18): CCZ4-d runs to 1000: phase of g_xx: ρ = 2: −0.265 (T = 300), −6.18 (T = 900); ρ = 4: +0.134 (T = 900, two contributions of opposite sign); δF₁: 1.51·10⁻² (ρ = 2, T = 300), 8.91·10⁻⁴ (ρ = 4, T = 300), 8.1·10⁻³ (ρ = 4, T = 900). At ρ = 1 the amplitude
error is 7.6 at T = 900: that run lives but is wrong. All other schemes crash ("the same comments apply"); no time of a crash is printed. CH12: puncture gauge, both amplitudes "very similar to unshifted".

*Marks, A = 0.1.* 6a CCZ4: no crash to 1000 at every ρ; |phase| ≤ 0.53 (ρ = 2, T = 300) and, by h⁴ from ρ = 2 because of the cancellation, ≤ 2·6.18/16 = 0.77 (ρ = 4, T = 900); δF₁ ≤ 3.02·10⁻², 1.78·10⁻³, 1.62·10⁻² at the three places; order of δF₁ at T = 300 in 3.5–4.5.
6b Z4c: life time: **no mark possible** (paper: crashes, time not given). A crash agrees with the paper, survival is better than the paper; neither is "passed to 1000". Order of L∞ Δg_xx at T = 10 in 3.5–4.5. 6c Z4c, puncture gauge as 4c: no crash to 1000.
*Marks, A = 0.01.* 5a CCZ4: no crash; |phase| at T = 900 ≤ 2 × (A = 0.1 value/100 + linear): ρ = 2: ≤ **0.125**, ρ = 4: ≤ **0.0078** (from ρ = 2 by h⁴); δF₁ at T = 900, ρ = 4: ≤ 1.7·10⁻⁴.
5b Z4c: life time no mark possible (nothing published for this amplitude in this gauge); order at T = 10 in 3.5–4.5. 5c as 6c.

## 7. Gowdy, expanding (σ = 0.05, κ = 1, C = 0.25, start at t = 1)

*Published* (D18 Fig. 20, whose axis is the coordinate time t: the constraint curve starts at t = 1). L∞ Δg_xx (x along the wave; the component that grows like e^t), absolute:

| | t = 5, ρ = 2 | t = 5, ρ = 4 | t = 10, ρ = 2 | t = 10, ρ = 4 | ends at t (ρ = 1, 2, 4) |
|---|---|---|---|---|---|
| CCZ4-d | 6.32·10⁻³ | 3.88·10⁻⁴ | 2.96 | 0.231 | ≥ 40, 26, 28 |
| Z4c-d | 9.22·10⁻³ | 5.67·10⁻⁴ | 8.95 | 0.628 | 20, 26, 27 |

Text: "crashes at around T ≈ 30". So **no scheme passes this test to 1000 crossing times in this gauge**, and no mark of that kind is possible for ours.
*Marks.* 7a L∞ Δg_xx ≤ 2 × the table, both schemes. 7b Order at t = 5 in 3.5–4.5. 7c End (non-finite, or relative error of g_xx above 1) not before 90 % of the paper's t: 18, 23, 24 (Z4c), 36, 23, 25 (CCZ4).
*Difference of set-up:* D18 uses the algebraic slicing α = √g_xx, our specified gauge puts the exact α(t, x). The new program does both; **the algebraic one decides**, the other is reported.
CH12 run expanding Gowdy from t = 9.875 with puncture gauge and see no crash; our run starts at t = 1: no mark possible from it.

## 8. Gowdy, collapsing (harmonic slicing, zero shift, σ = 0.05, κ = 1, C = 0.25, start at t = 9.875)

*Published* (D18 Fig. 22): largest L∞ Δg_xx over the last 90 crossing times (t > 900): CCZ4-d 4.97·10⁻³, 3.40·10⁻⁴, 2.19·10⁻⁵; Z4c-d 3.15·10⁻³, 1.96·10⁻⁴, 1.25·10⁻⁵; over the whole run CCZ4-d 0.115, 7.66·10⁻³, 4.91·10⁻⁴; Z4c-d 0.111, 6.23·10⁻³, 3.64·10⁻⁴ (ρ = 1, 2, 4).
*Marks.* 8a all runs reach T = 1000. 8b both maxima ≤ 2 × these, all ρ. 8c order ρ = 2 → 4 of the late maximum 3.5–4.5 (paper: 3.96, 3.97). *Reported, no mark:* H (norm of ours may be defined otherwise). CH12 has the puncture gauge only ("does not crash"): reported.

## 9. Constraint damping in the generalised harmonic formulation

*Published.* G05 eq. (20), (21) (ρ = 0; Sec. IV: the same for harmonic gauge): perturbations of flat space e^{st+iωx}: components transverse to the wave **s = −κ/2 ± √(κ²/4 − ω²)**, time and longitudinal components
**s = −κ ± √(κ² − ω²)**; constant modes are not damped (eq. 23 with ω → 0: s = 0). Exact in the linear regime, so the tolerance is that of the measurement.
*Mark.* Re s and (where oscillating) |Im s| within **1 %** for: transverse and longitudinal modes, each in the oscillating (ω > κ) and in the overdamped case (ω < κ/2, the slower root). Tolerance: at ≥ 16 points a wave (kh ≤ 0.4) fourth-order differences change ω by (kh)⁴/30 ≤ 8·10⁻⁴;
near the overdamped limit Re s ∝ ω², twice that; the rest for the fit. Constant mode: |Re s| ≤ 0.01 κ. Artificial dissipation must be off or below 0.1 % of the rate.
*Measured* from the amplitude of the constraint of the solver's own right-hand side (an evolution, or the matrix of the linearised right-hand side on one Fourier mode). An existing test decides if it covers all four cases and prints the rates; missing cases are run on the processor.
*Failed:* a rate outside. *No mark possible:* a rate for κ₂ or gauge terms that G05 does not contain.

## 10. Boson and Proca stars in equilibrium

*Published.* H21 Table 1, E23 Table 1, S17 Table I:

| star | input | M | ω | other |
|---|---|---|---|---|
| mini (H21) | √G A = 0.0124 | 0.395 | 0.971 | max m/r 0.0249, r₉₉ 22.31 |
| solitonic S-170 (H21, E23), σ₀ = 0.2 | 0.17 | 0.7134 | 0.4392 | max m/r 0.222, r₉₉ 3.98 / 3.97 |
| PS1 / PS2 / PS3 (S17), on the first branch | ω = 0.95 / 0.90 / 0.85 | 0.849 / 1.036 / 1.039 | input | Q 0.864 / 1.063 / 1.065 |

*Marks.* Half a unit of the last printed digit: |ΔM| ≤ 0.0005 (mini), 0.00005 (S-170), 0.0005 (PS1–3); |Δω| ≤ 0.0005 (mini), 0.00005 (S-170); |ΔQ| ≤ 0.0005 (PS1–3). Beyond this and up to one and a half units (an error of one unit in the printed digit, which a truncated instead of
rounded table gives): **undecided**, not passed. Only for the mini star the printed input has three digits; if ours is outside but inside the range that A = 0.01235–0.01245 allows, also undecided. All five stars must pass for the row to pass.
Compactness and r₉₉ are reported, not judged: H21 and E23 themselves differ in r₉₉ for the same star. Extra, reported: E23's S-160 (0.5368, 0.5375), S-147 (0.3606, 0.6784), S-100 (0.2701, 0.8506), marks ±0.00005, not deciding because the row names one solitonic star.
*Measured* by the code's own star solvers at default resolution; doubling the resolution or the outer radius must change the number by less than a fifth of the tolerance, otherwise undecided. *Difference:* these are solutions of the
radial equations, not evolutions. "In equilibrium" under evolution has no published number for these stars that could be a mark (S17 shows curves of perturbed stars only): reported if tests exist.
