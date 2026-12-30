# New cases for four checks whose limits were ours: results of 30 December 2026

**All four passed**, every one of 24 criteria met. Plan and criteria: [PLAN.md](PLAN.md) (60223eb1, before the runs). Judged once by [judge.py](judge.py): [verdict.txt](verdict.txt).

| Check | New case | Result |
|---|---|---|
| Linear wave | ρ = 1 and 3, dissipation 0.4, Courant 0.2 | phase lag 8.714·10⁻³ and 1.01·10⁻⁴ rad (expected 8.726·10⁻³ and 1.08·10⁻⁴), both formulations; at ρ = 3 the lost amplitude is mostly rounding error |
| Shifted gauge wave, A = 0.01 | ρ = 3 and 5 | phase after 900 crossing times 0.0155 and 0.0020 rad (0.0247 and 0.0032 allowed), order 4.00 |
| Shock tube, 400 zones | 5, 10 against 1, 0.1 | velocity −0.001 %, pressure +0.011 %, density of the shell +0.41 %, contact 6 zones wide |
| Constraint damping | κ = 10 and 40 | largest relative error of a rate 2.5·10⁻⁵ |

The limits are those of the first cases, unchanged.
