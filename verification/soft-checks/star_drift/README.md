# Why the star in equilibrium drifts: interim report

**Interim, 23 December 2026, 09:45: runs of stage 2 are still going, and nothing has been run at spacing 0.375 yet.** Plan, predictions and rules: [PLAN.md](PLAN.md)
(committed before the runs; amendment 1 before stage 2). The verdict of check 5 stays *failed*; no mark moves.

## The state

The drift has **two causes, not one**, separated at spacing 0.5 in a box of half-width 24. By the plan's rules neither is "shown" yet: the rule asks for one change that removes 80 % of both drifts, and no
single change does; and the repeat at spacing 0.375 is missing.

| | State | |
|---|---|---|
| A. The lapse outside the star rises: the outer boundary's correction (power 1) leaves the value at infinity free | **likely** | with power 3, or the condition applied to the difference from the star, the lapse at the edge stays within 0.01 %; with the software's setting it has risen by 3.5 % at t = 480 |
| B. The star itself swells and ρ_c falls: entropy error of the default fluid scheme (MC, HLLE) | **likely** | with p = Kρ² restored after every step the star does not swell, with either boundary |
| Both removed together | | D_α = +0.1 %, D_ρ = −0.7 % at t = 380, not growing (−0.6 % at 150–300 already) |
| Gauge alone (1+log, Gamma driver) | **not the cause at 0.5** | A and B removed, the same gauge does not drift |
| Constraint damping, dissipation | **not the cause at 0.5** for the same reason; not varied by themselves | |
| Fluid alone, spacetime fixed | excluded as the whole cause | ρ_c drifts *upwards*, +3.8 % |
| Atmosphere; order with the spacing; the card's run at 0.375 | **open** | |

## Numbers (spacing 0.5, half-width 24; relative changes in %, means over t ± 75)

| Run | Change | t | D_α | D_ρ | lapse at the edge | areal radius where ρ = 0.1 ρ_c(0) | entropy, centre | entropy, mean |
|---|---|---|---|---|---|---|---|---|
| base | none | 380 | +3.67 | −2.18 | +2.43 | +2.81 | −7.8 | +9.9 |
| exact | boundary for the difference from the exact star | 380 | +1.41 | −1.69 | −0.007 | +2.79 | −7.6 | +9.0 |
| p3 | boundary, power 3 | 380 | +1.41 | −1.68 | −0.006 | +2.79 | −7.6 | +9.0 |
| plain | Sommerfeld without correction | 380 | +1.54 | −1.65 | +0.12 (constant from t = 75 on) | +2.58 | −7.6 | +9.0 |
| entropy | p = Kρ² restored | 380 | +2.22 | −0.78 | +2.45 | −0.30 | 0 | 0 |
| ee | exact and entropy | 380 | +0.11 | −0.67 | +0.001 | −0.13 | 0 | 0 |
| base | | 480 | +5.12 | −3.41 | +3.53 | +3.31 | −8.9 | +11.9 |
| exact | | 480 | +1.78 | −2.70 | −0.010 | +3.06 | −8.6 | +10.6 |
| entropy | | 480 | +3.13 | −0.70 | +3.48 | −0.24 | 0 | 0 |
| half16 | half-width 16 | 500 | +5.80 | −5.61 | +4.99 | +4.11 | −9.6 | +15.6 |
| half16 | | 900 | +14.1 | −15.6 | +11.6 | +7.45 | −9.4 | +28.1 |
| cowling | spacetime fixed | 900 | 0 | +3.77 | 0 | +2.24 | −9.9 | +17.4 |

Two runs too young for the windows above (t ± 40 about 220 and 180): `p2` (power 2) edge lapse −0.09 %, the baseline +0.83 % at the same time; `exact-wenoz` (WENO-Z, HLLC) the areal radius −0.04 % against +0.90 % with MC–HLLE,
but the rest mass −0.20 % against −0.02 %.

## What it means

**A.** At rest the condition with power p admits f = f₀ + a/r + b r^(1−p): for p = 1 a free constant b, which nothing holds. A constant factor in the lapse is a change of the unit of time, not of the star. The coordinates go
with it: χ at the centre falls by 12 % (t = 558), so the star covers fewer points as it goes. Amendment 1's refuting test (power 2, which has no free constant) has so far come out for A.

**B.** The star swells: its areal radius grows by 3 %, whichever boundary. Three quarters of the baseline's fall of ρ_c remain when only the boundary is repaired.

## Predictions that came out wrong

- `plain` was to drift faster than the baseline. Its lapse jumps by 0.1 % and then holds.
- `half16`: the first dip of the edge lapse is about 4–5 times the baseline's (3 predicted), but the lasting rise is only 1.4 times as fast. Moving the boundary out helps, then, about as 1/r, not as 1/r³.
- B was put down to entropy made at the *surface*, measured by the mean. With WENO-Z the mean grows as fast as with MC (+5.2 % at t = 180) while the entropy at the centre stays (+0.01 % against −4.5 %) and the star does not
  swell. So it is the error in the *interior* that counts, and the mean entropy is the wrong measure. This reading was made after seeing the data.
- `entropy` was to leave at most a fifth of D_ρ. It leaves 21 % at t = 480, but about 0.6 % of that is a constant offset from the first oscillations.

## The published star is not the same fluid

Font et al. 2002 (arXiv:gr-qc/0110047, Sec. V.A): with the ideal-fluid equation of state "the secular drift of the central rest-mass density is towards lower densities"; with the adiabatic condition enforced it "evolves towards larger values", and
"in all of the evolutions of stable configurations … the adiabatic EOS is preferred". Fig. 3's caption does not name the equation of state; by this sentence it is the adiabatic one, with a drift about half as large in their comparison (Fig. 1). Our run evolves the energy, so
marks 5b and 5c compare with a run that does not have cause B, and a drift downwards is what they, too, saw with our kind of fluid. The marks and the verdict stay.

## Runs dropped or held back

- `matter` (the fluid held, the spacetime evolved), stopped at t = 149: held stresses are no equilibrium problem (amendment 1).
- `plain`, stopped at t ≈ 580: its prediction is judged, and the processor is needed for the release's tests.
- `exact-atm` (atmosphere 10⁻⁸), not started, and all runs at spacing 0.375: held back until those tests are done.
