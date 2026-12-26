# Ten checks judged against marks fixed beforehand

Marks: [plan_marks.md](plan_marks.md), commit 7683d41a (23 December 2026), pushed before any result was opened. They are blind **on the judge's part only**: the
numbers of the code had been published before. Marks were not changed afterwards; what missed them is recorded as failed.

Why rows 3, 4, 6, 7 and 8 failed was studied afterwards: [DIAGNOSIS.md](DIAGNOSIS.md). The verdicts below are not changed by it.

## Verdicts

A row passes only if every deciding mark passes, for Z4c and CCZ4 (plan, "Rules").

| | row | verdict | in one line |
|---|---|---|---|
| 1 | robust stability | **failed** | stable for every ρ and as small as the paper's, but the noise grows faster than the marks allow (undamped, to 1000 crossing times: ×11 from 500 to 1000, mark ×3) |
| 2 | linear wave, 10⁻⁸ | **passed** | phase and amplitude as the theory of the scheme says; at ρ = 4 the marks only bound the rounding error |
| 3 | gauge wave 0.01 | **failed** (Z4c, puncture gauge); all marks in harmonic slicing passed | phase 0.0435 rad, predicted 0.0454; in the puncture gauge the lapse wave is not suppressed |
| 4 | gauge wave 0.1 | CCZ4 **passed at ρ = 2 and 4** (within 5 % of the paper); **at ρ = 1 it misses**: its error exceeds 1 at T = 677, which the plan calls a crash. Z4c: marks passed, better than the paper, not "to 1000" at ρ = 1. Puncture gauge: **failed in substance** | the lapse collapses to 0 at T ≈ 140; the plan's mark for it is met only by its letter |
| 5 | shifted gauge wave 0.01 | **passed** in harmonic slicing; in the puncture gauge as row 3: no crash, which is all the plan asks, but the lapse wave does not die out | Z4c's survival has no published counterpart: no mark possible |
| 6 | shifted gauge wave 0.1 | CCZ4 **passed at ρ = 2 and 4; at ρ = 1 it misses** (its error exceeds 1 at T = 463); Z4c order passed, life time no mark possible; puncture gauge **failed in substance** as in row 4 | |
| 7 | Gowdy, expanding | **failed** | errors 1.4 to 30 times smaller than the paper's until t = 10, but our runs end at t = 14, 16, 17, the paper's at 26 to 28 (ρ = 2, 4) |
| 8 | Gowdy, collapsing | **failed for Z4c** (errors 2.1 to 2.6 times the paper's, mark 2); CCZ4 **passed** | order 3.98 and 3.97 |
| 9 | damping rates | **passed**, constant mode no mark possible | largest relative error 1.3·10⁻⁴ |
| 10 | boson and Proca stars | **failed** | two of ten printed numbers missed by 3.4 and 1.75 units of the last digit; a second, independent solution agrees with ours |

Marks of rows 1 to 8 as `scripts/judge.py` counts them: 138 passed, 24 failed, none missing (1c: 2, 1d: 6, 3d: 3, 4a: 1, 6a: 1, 7c: 6, 8b: 5). The three passes of 4c are the ones overruled below.

**Judged again on 26 December 2026, on the same stored outputs.** A review found that the script passed runs that were missing, cut short or not finite, and that it did not apply the plan's own rule for a crash (an error above 1) to CCZ4. Now such runs count as missing and
the rule holds for every row; `scripts/test_judge.py` plants twelve faults and all are noticed. No stored output was missing or broken. Two marks changed from passed to failed, both CCZ4 at the coarsest grid (4a and 6a, ρ = 1); before, the count was 140 passed and 22 failed.

## New checks after the diagnosis

The verdicts above stay as they are: a row that failed stays failed. What was wrong with a check, or with the solver, is in [DIAGNOSIS.md](DIAGNOSIS.md). The new checks and their marks were committed before their runs, in [plan_repairs.md](plan_repairs.md) (06f04e21).
They are judged by `scripts/diagnosis/judge_part2.py`, `judge_part3.py`, `judge_rho8.py` and `judge_damping.py`; their whole output is in `results/diagnosis/new_checks.txt`.

| old row, verdict | cause | new check | verdict of the new check |
|---|---|---|---|
| 3 (puncture gauge), failed | our mark: the lapse wave does not die out in these equations, and an independent solution agrees with ours | 3′: gauge wave **0.02** to T = 1000 against the independent solution | **failed**: difference 33 % of the wave at ρ = 4 (mark 5 %), order 1.14 (mark 3.5 to 4.5). Until T = 400: 1.1 % and order about 4 |
| 4 (puncture gauge), failed | the wave most likely becomes singular at T of about 105 to 110; no mark for T = 1000 is possible | 4′: gauge wave **0.07** to T = 120 | **passed**: difference 1.62 % of the wave at ρ = 4 (mark 2 %), order 3.75 |
| 6 (puncture gauge), failed | the same | 6′: shifted wave **0.07** to T = 120 | **failed**: difference 2.40 % (mark 2 %); order 3.84 passed |
| – | – | 6″: shifted wave **0.02** to T = 1000 | **failed**: difference 33 % (mark 5 %), order 1.24 |
| – | the grid: at ρ = 4 the truncation error is too large by T = 1000 | 6‴: shifted wave **0.02** to T = 1000 at **ρ = 8** (marks 4a, 4b, committed before the run in a740552c; the plain wave at ρ = 8 was known) | **passed**: difference 2.22 % (mark 5 %), order 3.91 from ρ = 4 and 8 (mark 3.5 to 4.5) |
| 7, failed | the damping rate 2κα passes the stability limit of RK4 as the lapse grows | 7′: the same with the solver's κ₁/α (`divide_by_lapse`) | Z4c **passed**: ends at t = 37, 37, 38 (asked 18, 23, 24), order 3.97. CCZ4 **failed at ρ = 1**: ends at 33 (asked 36); ρ = 2, 4 passed: 30, 35 (asked 23, 25), order 3.96. Not blind |
| 8 (Z4c), failed | our check: D18's "Z4c" is another system | our Z4c: **not comparable with the paper's Z4c**. 8′: its own order | order **passed**: 3.98 and 3.98 (known before) |
| | | 8″: D18's system against D18, a test of the code and not of what a user gets | **passed**: 1.26 / 1.30, 1.22 / 1.31, 1.19 / 1.35 times the paper's error (ρ = 1, 2, 4; whole run / after T = 900; mark 2), order 4.13 and 3.93 |
| 4 (Z4c in harmonic gauge) | the same two systems | our Z4c: **not comparable with the paper's Z4c**; its order as judged in row 4 | order **passed**, 3.96 |
| | | D18's system against D18 | **passed**: 0.82 and 0.77 times the paper's error at T = 50 (ρ = 2, 4), 0.80 at T = 100 (ρ = 4); ends at T = 158, 215, 335 (asked 145, 190, 300; the paper 161, 211, 333) |
| 6 (Z4c in harmonic gauge) | the same | our Z4c: **not comparable**; its order as judged in row 6 (D18's system was not run for this wave) | order **passed**, 3.99 |

**D18's system with Θ damped at κα, as the paper prints it** (reported, no mark): 1.40 / 1.62, 1.36 / 1.66 and 1.34 / 1.65 times the paper's error in the collapsing run. It is farther from the paper than with 2κα; which of the two the paper's runs had we do not know.
**The expanding run with κ₁/α against D18's curves:** CCZ4 1.54 and 1.61 times their error at t = 5 (ρ = 2, 4), 1.46 and 1.28 at t = 10; D18's system 1.53 and 1.60, 1.56 and 1.55. All within the mark of 2, and mostly known before. The paper does not say that its runs divide by the lapse.

**The failures at A = 0.02 and at 0.07 (shifted) stand.** The plain wave of 0.02 was run at ρ = 8 as well, as a diagnosis with its prediction committed first (at most an eighth of the difference at ρ = 4 if it is truncation error): the difference to T = 1000 is **2.12 %**, 1/15.4 of that at ρ = 4, an order of 3.95.
So the solver goes to the independent solution at fourth order, with an error that grows with time, about as T³ after T = 400. For 5 % at T = 1000 it needs ρ of about 6.5 (interpolated between 4 and 8); ρ = 2 has lost the wave by then, which is why the order from ρ = 2 and 4 is only 1.1. This changes no verdict: the mark asked for 5 % at ρ = 4.
The shifted wave at ρ = 8 is such a new check, 6‴ in the table, and passes. 3′ and 6″ stay failed at ρ = 4.

### The option κ₁/α itself

One black hole (puncture, 8 cells per mass on the finest level, to t = 20) and one star (one level, spacing 0.8, to t = 200), with and without the option on the same grid:

| | κ₁ = 0.1 | κ₁ = 0.02 |
|---|---|---|
| hole: H_rms outside the horizon, ratio with / without at every output (mark ≤ 1.5) | 0.94 to 1.10, **passed** | 0.99 to 1.03, **passed** |
| star: largest change of the central density, ratio (mark ≤ 1.5) | 0.98, **passed** | 0.99, **passed** |

H_rms of the star has no mark: with the option it is 0.76 to 1.25 times the value without it at κ₁ = 0.1, and 0.99 to **2.12** times at κ₁ = 0.02 (the largest at t = 130; 1.08 at the end).
The grids are coarse: they show that the option is stable, not that it is better.

## Rows 1 to 8: how they were measured

`solver/examples/ten_checks_testbeds.rs` with the settings of D18 (σ, κ, Courant factor; list in `scripts/testbed_jobs.txt`), on the processor; `scripts/judge.py` applies the marks and
its whole output is `results/judge.txt`. The program calls the solver's own pointwise right-hand side and leaves out only the derivatives across the line, which vanish; at every output it compares with `Z4cGrid::rhs` (relative difference < 10⁻⁹ for rows 3 to 8).
Row 2 is judged on runs with `Z4cGrid::rhs` itself, because its errors are rounding errors. **Cross-check:** where the published results files have the same settings (`benchmarks/results/testbeds/paper_settings`, rows 3 to 8), H and the lapse at T = 100 and 1000 agree
in all 26 pairs to 5·10⁻⁵, except H of the A = 0.01 waves at ρ = 4 (≤ 0.2 %; H is near its rounding level there).

Differences of set-up from D18 (all rows): a line of points instead of a box; our shift starts without noise in row 1; Θ is damped at 2κ (D18 prints κ); D18 removes tr Ã after every Runge–Kutta substep, **our solver never imposes det γ̃ = 1 or tr Ã = 0**; D18 starts Γ̂ from the exact derivative.
From CH12: fourth-order instead of second-order stencils, sixth-derivative dissipation, Courant factor 0.25 instead of 0.5 (rows 3 to 6).

### Row 1

| mark | Z4c | CCZ4 | |
|---|---|---|---|
| 1a L∞(g_xx − 1), T = 9.5–10, κ = 0; limits 19.8, 5.16, 1.33 ·10⁻¹⁰ | 13.6, 3.68, 0.85 (no mark) | 13.6, 3.68, 0.85 | pass |
| 1a κ = 1; limits 22, 5.78, 1.47 ·10⁻¹⁰ | 14.5, 3.22, 0.67 (no mark) | 13.7, 3.04, 0.66 | pass |
| 1b E(ρ)/E(2ρ), 2.5–7 | 3.7, 4.3; 4.5, 4.8 | 3.7, 4.3; 4.5, 4.6 | pass |
| 1c E(10)/E(1), κ = 0, ≤ 1.5 | **1.63**, 1.33, 1.24 | **1.63**, 1.33, 1.25 | **FAIL at ρ = 1** |
| 1c κ = 1, ≤ 2.6 | 2.44, 1.72, 1.40 | 2.12, 1.41, 1.26 | pass |
| 1d puncture gauge to 1000, H(1000)/H(10) ≤ 1 | 0.0016, 0.0010, 0.0032 | – | pass |
| 1d harmonic slicing, κ = 0: E(1000)/E(500) ≤ 3 | **10.7, 11.5, 10.6** | **10.9, 11.9, 10.8** | **FAIL** |

The rule of B08 itself (a bound A e^{Kt} with K independent of ρ) is met: the growth is the same at every ρ. The error reaches 1.6·10⁻⁶ at ρ = 1 from noise of 10⁻¹⁰, about as T⁴ at the end.
*Cause found after the verdict* (`PROJECT=1`, ρ = 1): with det γ̃ = 1 and tr Ã = 0 imposed after every step the ratio is 1.99 (the linear growth of the theory), the error at 1000 is 2.7·10⁻⁸, and E(10)/E(1) is 1.29.
So the noise violates the algebraic constraints and nothing removes that violation (CH12 App. A: Z4c is then only weakly hyperbolic). The guide says this for BSSN only; it holds for Z4c and CCZ4 too.

### Row 2

| T = 1000, g_yy (ρ = 1, 2, 4) | theory | D18 | Z4c | CCZ4 | largest difference from theory (limit) |
|---|---|---|---|---|---|
| 2a phase, 10⁻⁴ rad | −87.56, −5.472, −0.342 | −87.4, −5.3, −0.3 | −87.42, −5.406, −0.577 | −87.42, −5.419, −0.618 | 0.135 (4.88), 0.067 (0.774), 0.276 (0.517) |
| 2b loss of amplitude, 10⁻⁵ | 245.0, 7.69, 0.24 | 245, 11, 0.5 | 244.9, 8.12, 2.90 | 245.0, 8.21, 2.76 | 0.04 (17.2), 0.52 (5.38), 2.66 (5.01) |
| 2c offset/A | – | ≤ 0.10 (Z4c), 0.19 (CCZ4) | 0.0030, 0.0029, 0.044 | 0.0045, 0.0012, 0.039 | (1.0 and 1.9) |

All 18 marks pass. At ρ = 4 the deviation is rounding error, about half the allowance; it is not a confirmation of the order there. Without the vanishing cross derivatives ("line rhs" in `results/judge.txt`) the rounding errors are smaller.

### Rows 3 to 6 (harmonic gauge, σ = 1, κ = 1)

| | D18 or prediction | ours | limit | |
|---|---|---|---|---|
| 3b CCZ4 phase at T = 1000, ρ = 2 / 4 | 0.727 / 0.0454 (scaled by A²) | 0.695 / 0.0435 | 1.46 / 0.091 | pass; order 4.00 |
| 3a survival, 3c order at T = 50 (Z4c) | – | all six runs to 1000; 4.00 | 3.5–4.5 | pass |
| 4a CCZ4 phase at T = 200, ρ = 2 / 4 | 0.580 / 0.037 | 0.581 / 0.0364 | 1.16 / 0.074 | pass; order 4.00 |
| 4a phase at T = 1000, ρ = 4 | 4.54 | 4.59 | 9.08 | pass |
| 4a δF₁ at T = 300, ρ = 2 / 4 | 6.69·10⁻³ / 4.33·10⁻⁴ | 6.62·10⁻³ / 4.14·10⁻⁴ | twice | pass; order 4.00 |
| 4a L∞ Δg_tt at T = 100, ρ = 2 / 4 | 7.33·10⁻³ / 4.60·10⁻⁴ | 7.37·10⁻³ / 4.61·10⁻⁴ | twice | pass |
| 4b Z4c L∞ Δg_tt at T = 50, ρ = 2 / 4 | 1.54·10⁻² / 1.02·10⁻³ | 1.77·10⁻⁴ / 1.14·10⁻⁵ | twice | pass, ~90 times smaller than the paper's; order 3.96 |
| 4b Z4c end, ρ = 1, 2, 4 | 161, 211, 333 | 947 (error above 1), none, none | ≥ 145, 190, 300 | pass, better than the paper |
| 5a CCZ4 phase at T = 900, ρ = 2 / 4 | 0.062 / 0.0039 (scaled) | 0.0784 / 0.0049 | 0.125 / 0.0078 | pass |
| 5a δF₁ at T = 900, ρ = 4 | 8.4·10⁻⁵ (scaled) | 7.74·10⁻⁵ | 1.7·10⁻⁴ | pass |
| 6a CCZ4 phase, ρ = 2 at T = 300 / ρ = 4 at T = 900 | 0.265 / 0.134 | 0.339 / 0.512 | 0.53 / 0.77 | pass; at ρ = 4 four times the paper's value (the limit came from ρ = 2) |
| 6a δF₁: ρ = 2, 4 at T = 300; ρ = 4 at T = 900 | 1.51·10⁻², 8.91·10⁻⁴, 8.1·10⁻³ | 1.54·10⁻², 9.57·10⁻⁴, 8.72·10⁻³ | twice | pass; order 4.01 |
| 5b, 6b Z4c order at T = 10 | – | 4.00, 3.99 | 3.5–4.5 | pass |

Survival is not accuracy: at ρ = 1, A = 0.1, L∞ of g_xx at T = 1000 is 2.2 (gauge wave) and 13 (shifted) for CCZ4, 1.6 and 25 for Z4c, against a wave of 0.1. Z4c in row 6 passes 1 at T = 439 for ρ = 1 and lives on at ρ = 2, 4 (error 0.39, 0.14), where the paper's Z4c crashes: nothing published confirms it.
Our Z4c is so much better than the paper's that the two are not the same scheme in this test; D18's text and CH12's ("does not result in a code crash") disagree as well.

*Puncture gauge, Z4c, σ = 0.02, κ = 0* (3d, 4c, 5c, 6c; CH12: runs to 1000, the wave is driven to flat space). No run ends early. A = 0.01: max α − min α at T = 1000 is 1.34, 1.17, 1.37 times its first value (mark ≤ 0.1): **FAIL**.
A = 0.1: the lapse falls to zero **everywhere** at T ≈ 157, 140, 138 (shifted: 126, 131, 135) and stays there, so the difference max α − min α is 0 and 4c is met by its letter; an empty flat space with α = 0 is not what CH12 describe, and the mark was badly written. It is counted as failed. The time of the collapse is the same at ρ = 2 and 4, so it is not a
truncation error; stronger dissipation, damping and projection (ρ = 1) delay it at most. *Not resolved:* in linear theory 1 + log slicing gives α and K̂ an undamped wave equation of speed √2, so a lapse wave cannot die out through η; our run at A = 0.01 does what the theory says and CH12's Fig. 8 (γ̃_yy flat at T = 14; ours is still 0.056 at A = 0.1) does not.
The published puncture results in this repository use the driver coefficient ¾ and show the same: their A = 0.1 errors at T = 1000 are 8.7 to 11.7 (`benchmarks/results/testbeds/summary.md`).

### Row 7

| D18, algebraic slicing | Z4c-d | ours | CCZ4-d | ours |
|---|---|---|---|---|
| L∞ Δg_xx at t = 5, ρ = 2 / 4 | 9.2·10⁻³ / 5.7·10⁻⁴ | 2.2·10⁻³ / 1.4·10⁻⁴ | 6.3·10⁻³ / 3.9·10⁻⁴ | 4.5·10⁻³ / 2.9·10⁻⁴ |
| at t = 10, ρ = 2 / 4 | 8.95 / 0.63 | 0.33 / 0.021 | 2.96 / 0.23 | 0.72 / 0.046 |
| order at t = 5 | 4.02 | 3.98 | 4.03 | 3.97 |
| end at t, ρ = 1, 2, 4 | 20, 26, 27 | **14, 16, 17** | ≥ 40, 26, 28 | **14, 16, 17** |

7a, 7b pass, **7c fails**. The specified gauge of the testbed command (exact lapse) ends earlier still: t = 13, 14, 14 (Z4c), 13, 14, 10 (CCZ4), with an error at t = 10 and ρ = 4 of 80 and 2800 (limits 1.3 and 0.46). The published results write every 10 crossing times and therefore say "t = 20".
*Cause, a hypothesis with a check:* the damping term −2κα Θ is stiff. RK4 needs 2κα Δt < 2.79, that is α < 279, 557, 1114, and α ≈ e^{t/2} reaches these at T ≈ 12.5, 13.9, 15.3; the runs end at T = 13, 15, 16. Without damping they end at other times (T = 14 and 19 for Z4c, 10 and 12 for CCZ4 at ρ = 1, 2), so a damping rate without the factor α (κ/α in the equations) is worth a try, but it is not the whole story.

### Row 8

| L∞ Δg_xx (ρ = 1, 2, 4) | D18 | ours | ratio (limit 2) | |
|---|---|---|---|---|
| Z4c, late maximum | 3.15·10⁻³, 1.96·10⁻⁴, 1.25·10⁻⁵ | 6.97·10⁻³, 4.72·10⁻⁴, 2.99·10⁻⁵ | **2.2, 2.4, 2.4** | **FAIL** |
| Z4c, whole run | 0.111, 6.23·10⁻³, 3.64·10⁻⁴ | 0.220, 1.47·10⁻², 9.36·10⁻⁴ | 1.98, **2.4, 2.6** | **FAIL** |
| CCZ4, late maximum | 4.97·10⁻³, 3.40·10⁻⁴, 2.19·10⁻⁵ | 6.85·10⁻³, 4.61·10⁻⁴, 2.93·10⁻⁵ | 1.4, 1.4, 1.3 | pass |
| CCZ4, whole run | 0.115, 7.66·10⁻³, 4.91·10⁻⁴ | 0.151, 9.90·10⁻³, 6.28·10⁻⁴ | 1.3, 1.3, 1.3 | pass |

All six runs reach 1000; order 3.98 and 3.97 (paper 3.97, 3.96). The convergence is right, the size of Z4c's error is larger than the mark allows. Neither projection of the algebraic constraints nor half the damping (D18's printed rate) brings the late maximum of Z4c inside at ρ = 1 (6.8·10⁻³ both). The cause is not known.

## Row 9: constraint damping, generalised harmonic formulation — passed, except one part that cannot be measured

| case (γ₀ = κ, box of length 1, 100 points, no dissipation) | G05 | ours | error |
|---|---|---|---|
| κ = 20, ω = 2π, transverse, both roots | −2.220438, −17.779562 | −2.220438, −17.779562 | < 10⁻⁶ |
| κ = 20, ω = 2π, longitudinal (x) | the same (ρ = 0) | −2.220437, −17.779562 | < 10⁻⁶ |
| κ = 20, ω = 2π, time component | −1.012594, −38.987406 | −1.012542, −38.987168 | 5·10⁻⁵, 6·10⁻⁶ (relative) |
| κ = 2, ω = 2π, transverse and longitudinal | −1 ± 6.203097 i | −1.000000 ± 6.203097 i | < 10⁻⁶ |
| κ = 2, ω = 2π, time component | −2 ± 5.956376 i | −2.000059 ± 5.956388 i | 3·10⁻⁵ |
| κ = 2, ω = 0 | 0 and −κ; 0 and −2κ (time) | −2.000000; −4.000026 | 7·10⁻⁶; **the root 0 was not seen** |

Mark 1 % on every rate: **passed** (largest relative error 1.3·10⁻⁴, the driven root of C_t). The mark on the constant mode ("|Re s| ≤ 0.01 κ") **could not be judged**: the undamped root belongs to a homogeneous violation of the
Einstein constraints, and these contain only spatial derivatives at linear order, so homogeneous data cannot have one; the constraint C_a = H_a that can be set decays with the other root. This part is "no mark possible", an oversight of the plan.
A naming slip of the plan: it calls "time and longitudinal" the pair −κ ± √(κ² − ω²); in G05 eq. (19) with ρ = 0 only the time component has it, the longitudinal one shares the transverse pair, as measured.
Command: `cargo run --release -p numerical-relativity --example ten_checks_gh_damping` (seconds; results/gh_damping.csv). The existing test
`constraint_damping_rates_of_gundlach_et_al` covers only the slow roots for κ = 20.

## Row 10: boson and Proca stars — failed (the printed digits are missed by two of five stars)

| star | quantity | paper | ours | difference in units of the last digit | mark ≤ 0.5 (≤ 1.5: undecided) |
|---|---|---|---|---|---|
| mini, A = 0.0124 | M | 0.395 | 0.395020 | 0.02 | pass |
| | ω | 0.971 | 0.970734 | 0.27 | pass |
| S-170 | M | 0.7134 (E23; H21: 0.713) | 0.713056 | **3.4** | **FAIL** |
| | ω | 0.4392 | 0.439161 | 0.39 | pass |
| PS1, ω = 0.95 | M | 0.849 | 0.849225 | 0.23 | pass |
| | Q | 0.864 | 0.862250 | **1.75** | **FAIL** |
| PS2, ω = 0.90 | M | 1.036 | 1.035375 | 0.63 | undecided |
| | Q | 1.063 | 1.062473 | 0.53 | undecided |
| PS3, ω = 0.85 | M | 1.039 | 1.038579 | 0.42 | pass |
| | Q | 1.065 | 1.065213 | 0.21 | pass |

Relative size of the two failures: 0.05 % and 0.20 %. Half the radial step and twice the outer radius change no printed digit of ours. Not deciding: E23's S-160 (0.5368, 0.5375; ours 0.536569, 0.537495), S-147 (0.3606, 0.6784; ours 0.360833, 0.678010), S-100
(0.2701, 0.8506; ours 0.269924, 0.850586): masses off by 2.3, 2.3 and 1.8 units, ω by 0.05, 3.9 and 0.1. r₉₉ and compactness agree with H21/E23 to the digit (3.972; 0.2217).

**After the verdict: which side is off?** `scripts/independent_stars.py` solves the papers' own equations a second time, without any code of the solver, the boson stars in areal and the Proca stars in
isotropic radius (S17 eqs. A1–A9). It agrees with our values to 1–2·10⁻⁶ for all eight stars, at two step sizes, and gives S17's central potentials √(4π)Φ_c = 0.0214, 0.0779, 0.2121 to every printed digit. So the
papers' masses and charges differ from the solutions of these independent programs by up to 0.2 %; ours agrees with those programs. The verdict stays "failed": the mark was half a printed digit. (H21 eq. 25 prints the pressure term without the factor 1/(1 − 2m/r); solved as printed it gives M = 1.052 for S-170, another number than the paper's table; we use the equation with the factor.)
A fair claim for the website: "agrees with the published values within 0.2 %, and with a second, independent solution to 2·10⁻⁶".
Command: `cargo run --release -p numerical-relativity --example ten_checks_stars` (3 minutes; results/stars.csv), `python3 scripts/independent_stars.py`.
