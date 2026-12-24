# Why the star in equilibrium drifts: results

24 December 2026. Plan, predictions, rules and four amendments: [PLAN.md](PLAN.md), each committed before the runs it judges. Numbers: `results/tables.txt` (made by `tools/drift.py`), series thinned in `results/*.txt`.
**The verdict of check 5 stays *failed*; no mark moves.**

## Answer

The drift has **two causes**; they add up.

| | Verdict | Evidence |
|---|---|---|
| **A. The outer boundary lets the lapse drift.** The radiative condition's correction with power 1 leaves the value at infinity free, and the static star pushes it | **shown** | spacing 0.375, t = 400: lapse at the grid's edge +2.37 % as the software is, −0.001 % with power 3. At 0.5, t = 900: +8.3 % and −0.02 % |
| **B. The default reconstruction (MC) makes an entropy error inside the star, which swells** | **shown**, for the swelling and for the fall of ρ_c, at both spacings (the latter at 0.375 since amendment 4) | with p = Kρ² restored after every step the areal radius changes by −0.12 % instead of +1.10 % (0.375, t = 400). ρ_c at 0.5, t = 900: −9.8 %, with A and B removed −0.9 % |
| Gauge, constraint damping, dissipation | not the cause | unchanged in the runs without A and B, which do not drift. Not varied one by one |

At t = 400 the rule was **not** met at 0.375: removing both causes took away 98 % of D_α but only 34 % of D_ρ, as the baseline's ρ_c had fallen by just 0.6 %. Amendment 4, written before the runs went on, judges at t = 900, as at spacing 0.5:

| Spacing 0.375, t = 900 ± 100 | D_α | D_ρ | edge lapse | R | Prediction of amendment 4 |
|---|---|---|---|---|---|
| `base375` | +9.238 | −3.276 | +7.89 | +2.78 | the card's +9.238 and −3.276 within a hundredth: met |
| `p3-375` | +1.537 | −2.531 | −0.003 | +2.40 | edge lapse within ± 0.05, D_ρ at least half of the baseline's (it is 77 %): met |
| `p3ent375` | +0.099 | −0.492 | +0.005 | −0.10 | D_α below 0.3, D_ρ between −0.3 and −0.65, R within ± 0.3: met |

With both causes removed 1.1 % of D_α and **15.0 % of D_ρ** are left, where at most 20 % is allowed: **shown**. Against `p3-375`, so for B alone, 19.4 % of D_ρ is left. The margin is not wide, and most of what is left (−0.41 % at t = 400) is there from the first oscillation on.
The later window was chosen after t = 400 had failed; that is why the rule and the predictions were committed before the runs went on, and why the failure at t = 400 stays written here. The runs went on from their checkpoints on another computer.

## The numbers

Relative changes in %, means over t ± 100. D_α, D_ρ: lapse and density at the centre; R: areal radius where ρ = 0.1 ρ_c(0).

| Spacing 0.375, t = 400 | D_α | D_ρ | edge lapse | R | entropy at the centre |
|---|---|---|---|---|---|
| `base375`, the software's setting | +3.04 | −0.62 | +2.37 | +1.21 | −4.8 |
| `p3-375`, boundary power 3 | +0.66 | −0.15 | −0.001 | +1.10 | −4.6 |
| `p3ent375`, and p = Kρ² restored | +0.07 | −0.41 | +0.002 | −0.12 | 0 |

| Spacing 0.5, t = 900 | D_α | D_ρ | edge lapse | R | rest mass |
|---|---|---|---|---|---|
| `base` | +11.5 | −9.8 | +8.3 | +5.9 | −0.06 |
| `exact`: boundary for the difference from the exact star | +3.1 | −7.5 | −0.02 | +5.3 | −0.11 |
| `p3`: power 3 | +3.1 | −7.5 | −0.02 | +5.3 | −0.11 |
| `p2`: power 2 | +3.0 | −7.5 | −0.12 | +5.4 | −0.10 |
| `entropy`: p = Kρ² restored | +7.2 | −0.7 | +7.8 | −0.4 | −0.03 |
| `ee`: `exact` and `entropy` | +0.17 | −0.9 | +0.006 | −0.15 | −0.13 |
| `exact-wenoz`: `exact`, WENO-Z, HLLC | +1.0 | −3.0 | +0.06 | −0.03 | **−1.05** |
| `half16`: half-width 16 | +14.1 | −15.5 | +11.6 | +7.5 | −0.03 |
| `cowling`: spacetime fixed | 0 | +3.8 | 0 | +2.2 | −0.08 |

The tool is the program: its baseline at 0.375 agrees with the card's run to 8·10⁻⁷ in ρ_c and 3·10⁻⁸ in the lapse up to t = 500.

## The two mechanisms

**A.** The software adds to the Sommerfeld condition the interior's own rate, scaled by (r_i/r)^p. At rest that admits f = f₀ + a/r + b r^(1−p): with p = 1 a free constant. The static star has a 1/r² part, for which the Sommerfeld condition is wrong by v c/r³; p = 1 leaves
1 − (r/r_i)² of it, which pushes the constant steadily, p = 3 leaves none. The refuting test, `p2` (no free constant), held: −0.12 % against +8.3 %. The lapse outside the star rises as a whole, which is mostly a change of the unit of time; but
the coordinates go with it (χ at the centre −21 % at t = 1000), and the star covers fewer points. At 0.5 the boundary has 23 % of the fall of ρ_c.

**B.** p/(Kρ²) falls at the centre (−9.9 % at 0.5, −4.8 % at 0.375 by t = 400) and rises in the mean, with the spacetime fixed as well. The swelling falls from 2.61 % to 1.10 % between the spacings, at a rate of order 3 (two spacings only). With WENO-Z the centre keeps its
entropy, with HLLC (−0.08 %) and with HLLE (−0.7 % at t = 400, MC–HLLE −7.8 %), and the star does not swell. So it goes with the reconstruction, not the Riemann solver. That reading was made after seeing the data.

## Predictions

Right: `base`, `cowling`; `exact`, `p3`, `p2`, `entropy` and `ee` of amendment 1; `exact-wenoz` at t = 900 (mean entropy 0.37, D_ρ 0.40 of `exact`'s); all three runs at 0.375 (the swelling's ratio 0.42 inside 0.4–0.8, narrowly). Wrong:

- `exact` in the first plan: the lapse's drift was to fall more than 5 times; it falls 3.7 times, because B carries the rest. The plan had one cause in mind.
- `entropy` in the first plan: the lapse's drift within 30 % of the baseline; it is 38 % less, for the same reason.
- `plain` (no correction) was to drift faster; its lapse jumps by 0.1 % and holds. `half16`: the drift of the edge lapse is 1.4 times the baseline's at t = 900, not 3 times.
- `exact-atm`, `wenoz-keep`, `atm-keep`: next section.

## A second fault seen on the way, cause not known: lost rest mass

- **WENO-Z**: the rest mass falls steadily, −1.05 % by t = 900 (MC: −0.11 %), with HLLC and HLLE alike.
- **Floor 10⁻⁸** (`exact-atm`, MC): the star loses half of its rest mass by t = 400, and ρ_c 66 %.

Both were suspected to be the tool's treatment of failed recoveries. Amendment 3's runs with the run files' `keep_density` refute that: with it the rest mass changes by −0.218 % and −15.7 % by t = 200, and every printed digit is that of the runs with the reset, so failed recoveries of this kind did not occur. Both predictions failed, so the loss belongs to the scheme or to the reset at
D ≤ 100 ρ_atm (at a floor of 10⁻⁸ that is 10⁻⁶, a thick layer of the star's surface); that is a hypothesis and has not been tested.

## The published star is not the same fluid

Font et al. 2002 (arXiv:gr-qc/0110047, Sec. V.A): with the ideal-fluid equation of state "the secular drift of the central rest-mass density is towards lower densities"; with the adiabatic condition enforced it "evolves towards larger
values", and "in all of the evolutions of stable configurations … the adiabatic EOS is preferred". The caption of Fig. 3 does not name the equation of state; by this sentence it is the adiabatic one. Our run evolves the energy, so marks 5b and 5c compare with a run without cause B. The marks and the verdict stay.

## For users

- One level, a box of a few stellar radii: do not read a slow rise of the lapse as physics. Compare the areal radius, or the lapse divided by the lapse outside the star. A larger box lowers the drift only slowly (half-width 16 to 24: 1.4 times).
- The default MC reconstruction swells the star by about 1 % (0.375) and 3 % (0.5) in 2 ms. Refine the star; the error falls fast.
- WENO-Z does not swell it but loses about 1 % of the rest mass in 4.4 ms at 0.5. Neither is clearly better.
- Keep the floor at 10⁻¹⁰ or below: 10⁻⁸ destroys this star.

## The repair of A: tested, not applied

`results/repair_power3.patch` sets power 3 for the star on one level. The test `outer_boundary_holds_a_star_at_rest` fails with power 1 (0.28 of the uncorrected rate, allowed 0.1) and passes with 3 (0.026). It is in the tree marked `#[ignore]`, with the reason, so the suite does not run it; the patch does not remove that mark.
With the patch 4 of the 21 golden tests fail: `tov_collapse` and `tov_tracers_fields` (new numbers, as they must be), `fixture_nrckfl01_star` and `fixtures_without_the_key_resume_as_started`: a run begun by 0.9 would go on with another boundary than it started with. So it needs
a run-file key that old checkpoints read as 1, and that is a decision for the lead. The refined runs and the black holes use power 1 too; what it does there has **not** been measured.

## Open

1. (done: amendment 4) 2. The lost rest mass. 3. Atmosphere as a cause of the entropy error (`exact-atm` was ruined by the loss). 4. κ₁, dissipation, η one by one. 5. The refined grids and vacuum runs. 6. Order with the spacing from three spacings.

## Runs dropped

`matter` (stopped at t = 151, no equilibrium problem: amendment 1), `plain` (stopped at 572, judged). `wenoz-keep` and `atm-keep` were started twice, as the machine was restarted. All others ran to their planned end.
