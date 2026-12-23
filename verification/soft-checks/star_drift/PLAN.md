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
