# A blind run of the magnetised star at rest: another mass (D84)

24 December 2026. Written and committed before any run of this star beyond its first step. The check itself, its marks and its judge are those of `PLAN_new_check.md`, part 2, **unchanged**.

**Why.** The check of `PLAN_new_check.md` was made after the old one had failed, for one star, 1.35 M☉. Its repeat for 0.15 is a run whose numbers were predicted to a hundredth. Neither says what the software does with a star nobody has tried.

## The star

Central density **1.5·10⁻³** instead of 1.173917·10⁻³, the same table and cold slice: **1.755 M☉** (30 % more), areal radius 8.295, isotropic radius **6.419** (1.35 M☉: 7.047).
The field has the same shape and total energy (6.995·10⁻⁶; largest field 6.4·10⁻⁴ against 6.3·10⁻⁴). Everything else as in run A.

**Points across the radius**, looked at first: 25.7 at h = 0.25 and 32.1 at 0.20, where the 1.35 M☉ star has 28.2 and 35.2. In units of its radius this star is as well resolved as the other at h = 0.274 and 0.220. That star's losses fall at order 3 already from 0.35 on, so the spacings are kept,
and the errors are expected to be larger. A lighter star would be better resolved, but would come too close to the edge of the evolved region (7.6 at h = 0.20; 1.08 M☉ has the radius 7.38).

## Runs

`magnetised_star::experiment` of this branch (the release candidate of 0.15, 71238d3d, plus one setting of this ignored test, `EMS_RHOC`; with its default the first row is that of the old runs digit for digit):

| | settings | processor | memory | time |
|---|---|---|---|---|
| h = 0.25 | `EMS_RHOC=1.5e-3 EMS_T=560 EMS_H=0.25 EMS_HW=8.5` | 4 threads | 2.2 GB at the start, then 1 GB | about 11 h |
| h = 0.20 | `EMS_RHOC=1.5e-3 EMS_T=560 EMS_H=0.20 EMS_HW=8.4` | 8 threads | not above 4 GB | about 12 h |

They start after part 2 of 0.15's judgement and after the runs on the lost rest mass.

## Marks (unchanged)

Order of (loss of E_α − work) from h = 0.25 to 0.20 **≥ 1.5**, means over t = 507 ± 0.25 ms; energy outside the star < 10⁻⁴ of E_α; no intervention. `tools/judge_new_check.py budget`. "Outside the star" uses this star's own radius.

The time window is the old one although this star is faster (its free-fall time is shorter by a factor of 0.88, from √(ρ_c)); it covers more of its oscillations, so this is not the easier case.

## Predictions

| | prediction |
|---|---|
| loss − work at h = 0.25 | 0.16 (0.11 to 0.23) |
| loss − work at h = 0.20 | 0.08 (0.055 to 0.12) |
| order | 3.0 (2.2 to 3.8): a pass |
| outside the star | below 10⁻⁵ |

They come from the 1.35 M☉ star at the same number of points across the radius (0.1144 at 0.25, 0.0595 at 0.20, 0.373 at 0.35).

## Stopping rules, and what a result means

- Each run is made once; the stopping rules of `PLAN_new_check.md` hold.
- A pass: the check holds for a star nobody had tried, at 0.15's code. It says nothing about moving stars, mergers or a fluid on a live spacetime at 1 B.
- A failure: the check of the 1.35 M☉ star keeps its verdict, and the page says beside it that the second star fails. The term that does not converge is looked for before anything finer runs.
