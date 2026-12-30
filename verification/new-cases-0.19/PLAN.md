# New cases for four checks whose limits were ours: plan and criteria

Written on 30 December 2026, before any of these cases was computed. By rule D163 a check whose limits we chose ourselves, with an earlier result known, needs a blind run or a new case. Four passed comparisons with papers are of this kind. The limits stay the old ones; the cases are new, and the expected values were computed first, from the papers' formulas. Processor only, one run each, judged once by `judge.py`.

| Check | Case so far | New case | Expected | Limit, unchanged |
|---|---|---|---|---|
| Linear wave, A = 10⁻⁸ | ρ = 1, 2, 4; σ = 0.8; Courant 0.25 | ρ = 1 and 3, dissipation σ = 0.4, Courant 0.2, Z4c and CCZ4 | phase lag at T = 1000 8.7255·10⁻³ and 1.077·10⁻⁴ rad, loss of amplitude 1.2254·10⁻³ and 5.1·10⁻⁶ (formulas of `../ten-checks/plan_marks.md`, section 2) | 5 % of the expected value plus 5·10⁻⁵ |
| Shifted gauge wave, A = 0.01 | ρ = 2, 4 | ρ = 3 and 5, CCZ4; Z4c to T = 10 | phase at T = 900 at most twice the paper's, scaled with h⁴ from its ρ = 2: 0.125 (2/ρ)⁴ | 0.0247 and 0.0032 rad; no crash to 1000; order 3.5 to 4.5 between the two, for CCZ4's phase and for Z4c's largest error of g_xx at T = 10 |
| Shock tube, 400 zones | ρ, p = 10, 13.33 against 1, 10⁻⁶ | 5, 10 against 1, 0.1; Γ = 5/3, t = 0.4 | exact: velocity 0.6594984, pressure 1.590929, density of the shell 3.750872 | velocity and pressure 0.1 %, density 5 %, contact 1 to 14 zones |
| Constraint damping | κ = 20 and 2 | κ = 10 and 40, first Fourier mode | s = −κ/2 ± √(κ²/4 − ω²) and −κ ± √(κ² − ω²), ω = 2π (Gundlach et al. 2005) | 1 % of the real part and of the frequency; of two real roots the slower one counts |

A miss makes the row fail, with the old result beside it. A pass is told as a pass of the new case.

**Predicted:** all four pass. Least sure is the density of the shell, 5 %, which a scheme of this order reaches more easily here than in the old tube, and the phase of the shifted wave at ρ = 5, where rounding errors may show.
