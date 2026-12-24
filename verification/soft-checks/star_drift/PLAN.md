# Why does the star in equilibrium drift? The plan

Written and committed 23 December 2026, before the runs. Check 5 of [the soft checks](../README.md) failed twice; its verdict and
its marks do not move whatever is found here. The aim is a known cause.

## What is known when this is written

- The card's run (spacing 0.375, half-width 24, coupled): the central lapse rises **steadily from the start**, about 1.0–1.1 % per 100 time units (means over
  ± 30: +0.35 % at t = 100, 1.8 % at 300, 4.4 % at 500, 6.6 % at 700, 9.4 % at 900), so it is neither exponential nor quadratic. ρ_c falls later: −0.7 % at 100, +0.2 % at 300, −1.4 % at 500, −1.6 % at 700, −4.1 % at 900.
- Older runs in the box of half-width 12 (`benchmarks/results/fluid/tov-osc-*.txt`): with the spacetime fixed ρ_c drifts **upwards**
  (spacing 0.5: +3.8 %, 0.375: +3.0 %, 0.25: +1.1 % after 700–900), coupled it drifts downwards. CCZ4 drifts as Z4c does. The lapse there rises by only 2–3.5 %.
- Font et al. 2002, Sec. V.A: *with the ideal-fluid equation of state "the secular drift of the central rest-mass density is towards lower
  densities"; if the adiabatic condition is enforced it "evolves towards larger values"*, and "in all of the evolutions of stable configurations
  … the adiabatic EOS is preferred". So their Fig. 3 (the source of marks 5a–5c) has p = Kρ^Γ enforced; ours evolves the energy.
- A star of the same rest mass whose ρ_c is 3.5 % lower has a central lapse higher by well under 1 %. A rise of 10 % is therefore **not** (only) the star.

## The tool

`solver/examples/star_drift.rs`: the same star, scheme and step as the run file, in **one octant with mirror planes** (six times cheaper),
with one thing changed at a time. Checked before this plan: octant and full grid agree in every printed digit (11) after 20 steps, for two
boundary conditions (half-width 12, spacing 0.5). Measured cost: 0.3 s per step at 27 000 points on one thread; at spacing 0.5, half-width 24 (157 000 points,
8000 steps to t = 1000) about 4 hours on one thread. Eight threads: eight runs at a time.
The boundary condition is that of the software ("NewRad", power p = 1): ∂_t f = Sommerfeld + k (r_i/r)^p, k the mismatch at the nearest interior point.

## Hypotheses

- **H1, the outer boundary.** Outside the star f = f₀ + M a/r + c/r² + …. The Sommerfeld condition is exact for 1/r only; its residual on the static star
  is v c/r³ (for the lapse c = M²/2 ≈ 1, for χ c = 5M²/2 ≈ 4.9). The correction with power p leaves v c/r³ [1 − (r/r_i)^(3−p)]: not zero for p = 1, zero at leading order for p = 3. Besides, as the condition
  adds the interior's own rate it has no fixed value to return to: a slow change of the 1/r part is not held.
- **H2, the gauge.** 1+log and Gamma driver let the coordinates drift while the star stays.
- **H3, the fluid.** Heating by the scheme (HLLE, MC, atmosphere): p/ρ^Γ rises, the star swells.
- **H4, constraint violation and its damping; dissipation.**
- **H5, truncation error of the coupled system** (nothing singled out; falls with the spacing).

## Runs, stage 1: spacing 0.5, half-width 24, t = 1000 unless said

| Run | Change | Separates | Prediction |
|---|---|---|---|
| base | none | does the drift exist at 0.5 | lapse +9 to +15 % at t = 900; ρ_c lower by 3–10 % |
| exact | the Sommerfeld condition for the *difference* from the exact star: absorbs as before, but the star is an exact solution of it | H1 | H1: the lapse's drift falls by more than 5 times |
| p3 | power 3 | H1, its mechanism | H1: as `exact`, within a factor of 2 in the remaining drift |
| plain | no correction (Sommerfeld only) | H1 | H1: another drift, the lapse's initial rate up and larger |
| cowling | spacetime fixed | fluid alone | ρ_c up by 2–4 % |
| matter | the fluid's primitives held, spacetime evolves | spacetime alone | H1, H2, H4: the lapse's drift stays within 30 % of base; H3: gone |
| entropy | p = Kρ^Γ restored after every step | H3 | H3: gone; H1: the lapse's drift stays within 30 % |
| half16 | half-width 16 | H1 | by r⁻³ the initial rate of the lapse is 3 times larger |

Stage 2, chosen by stage 1 and written as an amendment before it runs: the damping (κ₁), dissipation, η, frozen gauge, reconstruction, atmosphere; half-width 36; spacing 0.375 for order and
for the comparison with the card's run.

## What is measured

Means over a window of ± 100 (longer than the oscillation's period, about 140 in ρ_c): **D_α** and **D_ρ**, the relative changes of α_c and ρ_c at t = 900 (or at the last 200 of a shorter run, compared
with the baseline at the same time). To tell the star from its coordinates, from the profile along the axis: the areal radius √γ_yy x and the proper radius where ρ = 0.1 ρ_c(0);
the lapse at the outer edge, and α_c divided by the lapse at the surface; the Misner–Sharp mass at the surface; the entropy p/(Kρ²) at the centre and mean; the constraints.
The star "expands" if the areal radius of that density grows by more than 0.2 %.

## When the cause is "found"

- **Shown**: (a) one change alone removes at least 80 % of D_α *and* D_ρ of the baseline, at the same time and spacing; (b) the mechanism's other predictions (sign or size when the same thing is changed the
  other way or by another amount) come out within a factor of 2, written down before the run; (c) the change does the same at spacing 0.375, against a baseline that agrees with the card's run.
- **Likely**: (a) and one of the others. D_α and D_ρ may have different causes: each is then judged by itself.
- **Not found**: otherwise.
- *The refuting test* is written down once a cause is indicated: a run whose outcome must differ if the cause is another.

## Stopping rules

A run stops at t = 1000, on an error, or when |D_α| > 30 %. A change that leaves both drifts within 20 % of the baseline at t = 500 is ended there and counts as "not the cause". At most three stages; at most 8 threads; the card is
not used. A run that is dropped is listed with its reason.

## Amendment 1 (stage 2), 23 December 2026

*Seen when written:* the baseline to t = 113, `half16` and `cowling` to t = 384, the others to about 110. Two things move, not one:

- **The lapse at the edge of the grid.** It stays at the star's value to 0.003 % with `exact` and `p3`; with the software's boundary it dips and then rises (half-width 16: −0.4 % at t = 50, +2.8 % at 350, in step with the lapse outside the star, +3.1 %).
- **The fluid's entropy.** p/(Kρ²) falls at the centre and rises in the mean, by −3 % and +4 % at t = 110 in every run with a free fluid, Cowling and all boundaries alike. With `exact` ρ_c still falls (−0.8 % at 113, the
  baseline −0.7 %); with p = Kρ^Γ restored it does not (−0.06 % at 109).

**Hypotheses now.** *(A) The lapse: the boundary's correction with p = 1 leaves the value at infinity free.* A state at rest satisfies the band's condition if r^(p−1) ∂_r(r (f − f₀)) is the same at r and r_i, i.e. f = f₀ + a/r + b r^(1−p)
with a and b free: for p = 1 a **constant**; for p = 3 a term in 1/r², as the static star has. The static star itself does not satisfy the condition for p = 1, so the constant is pushed at a steady rate: a linear drift. A constant factor in the lapse is a change of
the unit of time, not of the star. *(B) ρ_c: entropy made by the fluid scheme at the surface* swells the star; the adiabatic star does not swell.

| Run (0.5, half-width 24, t = 1000) | Change | Prediction |
|---|---|---|
| exact, p3 (running) | boundary | edge lapse within ± 0.1 % at t = 900; ρ_c still falls, D_ρ at least half of base's |
| entropy (running) | adiabatic | the edge lapse drifts as in base (within 30 %); D_ρ at most a fifth of base's |
| exact-entropy | both | \|D_α\| < 1 %, \|D_ρ\| < 1 % |
| p2 | power 2: b/r, no free constant | edge-lapse drift at most a fifth of base's. *The refuting test of A:* if it drifts as base, the free constant is not the reason |
| exact-wenoz | boundary, and WENO-Z with HLLC | *the test of B:* the mean entropy grows more slowly and D_ρ shrinks with it, in proportion within a factor of 2 |
| exact-atm | boundary, and ρ_atm = 10⁻⁸ | tells whether the atmosphere makes the entropy: if so, it grows faster |

`matter` is ended here: a star whose stresses are held fixed cannot adjust its pressure to its metric and is no equilibrium problem; it moves by −2.4 % in the lapse by t = 149, away from the baseline, and says nothing about the drift.
Then at spacing 0.375: the software's setting (against the card), and the setting that stage 2 finds; only these carry condition (c).

## Amendment 2 (stage 3), 23 December 2026, 15:40

*Seen when written:* stage 1 to t = 1000; `ee` to 910, `p2` to 707, `exact-wenoz` to 600. At spacing 0.5, t = 900: edge lapse +8.3 % in the baseline, −0.02 % with `exact`; areal radius +5.9 % in the baseline, +5.3 % with `exact`, −0.5 % with `entropy`;
both removed (t = 700) D_α +0.15 %, D_ρ −0.8 %. As there are two causes, each is judged by what it does itself: **A by the lapse at the edge, B by the areal radius where ρ = 0.1 ρ_c(0)**; the 80 % of the rule applies to that quantity,
and D_α and D_ρ must both lose 80 % when the two are removed together (a constant offset in D_ρ from the first oscillation, present from t = 150 on, is reported and not subtracted). This changes the rule after data at 0.5 were seen; the runs at 0.375 are blind.

*A new observation:* `exact-wenoz` does not swell but loses rest mass steadily (−0.56 % at t = 500) and ρ_c falls by 1.7 %. **Hypothesis C:** the mass goes at the surface, where WENO-Z or HLLC meets the atmosphere.

| Run | Set-up | Prediction |
|---|---|---|
| base375 | spacing 0.375, the software's setting, to t = 500 | the card's ρ_c and α_c to 0.05 % of their value at every output up to t = 100, D_α and D_ρ within 15 % after that |
| p3-375 | power 3 | edge lapse within ± 0.05 %; the areal radius grows by 0.4–0.8 of the growth at 0.5 (error falling between first and third order) |
| p3ent375 | power 3 and p = Kρ² restored | \|D_α\| < 0.3 %, \|D_ρ\| < 1 %, areal radius within ± 0.3 % |
| exact-wenoz-hlle (0.5, t = 500) | WENO-Z with HLLE | tells which of the two loses the mass; no prediction |
| exact-atm (0.5, t = 500) | as amendment 1 | the entropy is an interior error, so nothing changes: areal radius within 20 % of `exact` |

All windows at 0.375: means over t = 400 ± 100. Verdict "shown" for A or B if its prediction in the row p3-375 or p3ent375 holds and base375 agrees with the card.

## Amendment 3, 24 December 2026, 06:20

*Seen when written:* everything of stages 1–3. `exact-wenoz-hlle` loses the rest mass as `exact-wenoz` does, so WENO-Z and not HLLC goes with the loss; `exact-atm` lost half of the star's rest mass by t = 400. **A fault of the diagnostic tool, not of the
program, found while asking why:** the tool resets a cell whose recovery fails to the atmosphere (`failed_recovery = "atmosphere"`, the library's default), a run file keeps its density (`"keep_density"`). With MC and the floor 10⁻¹⁰ it makes no difference to speak of (the tool's
baseline agrees with the card's run to 8·10⁻⁷ up to t = 500). Two short runs, to t = 200 at spacing 0.5, say whether the two losses are the tool's:

| Run | Set-up | Prediction |
|---|---|---|
| wenoz-keep | as exact-wenoz, `keep_density` | the rest mass changes by less than 0.05 % by t = 200 (−0.22 % with the reset) |
| atm-keep | as exact-atm, `keep_density` | less than 1 % by t = 200 (−16 % with the reset) |

If a prediction fails, the loss belongs to the scheme and stays open.

## Amendment 4, 24 December 2026, before the runs it judges: cause B for the central density at spacing 0.375

*Seen when written:* everything up to t = 500, and the card's run of the check (the baseline) to t = 1000, whose means over t = 900 ± 100 are D_α = +9.24 % and D_ρ = −3.28 %. **Not blind for the baseline; blind for the two others after t = 500.**

`base375`, `p3-375` and `p3ent375` go on from their checkpoints at t = 500 to t = 1000 with the same binary and settings, on another computer (x86-64, two threads each). Window: t = 900 ± 100. The rule is that of amendment 2, at the time at which spacing 0.5 was judged.

| Run | Prediction |
|---|---|
| base375 | D_α and D_ρ of the card's run within a hundredth of each. *If not, nothing is judged until the difference is explained* |
| p3-375 | edge lapse within ± 0.05 %; \|D_ρ\| at least half of base375's (at 0.5 the boundary had 23 % of the fall) |
| p3ent375 | \|D_α\| < 0.3 %; D_ρ between −0.3 and −0.65 % (−0.41 % at t = 400, mostly the offset of the first oscillation); areal radius within ± 0.3 % |

**Verdict for B and ρ_c at 0.375:** *shown* if p3ent375 has at most a fifth of base375's D_α **and** of its D_ρ (with the card's numbers: 1.85 % and 0.66 %), the offset not subtracted. *Not shown* otherwise; the share that is left is given, and also the share between p3-375 and p3ent375.
The prediction for D_ρ ends just below the mark, so this can fail narrowly; it then stays *not shown*. A run that stops before t = 1000 is not judged by a shorter window: it is finished from its checkpoint. The verdict of check 5 does not move with any outcome.
