# A blind run of the magnetised star at rest: another mass (D84)

24 December 2026. Written and committed before any run of this star beyond its first step. The check itself, its marks and its judge are those of `PLAN_new_check.md`, part 2, **unchanged**.

**Why.** The check of `PLAN_new_check.md` was made after the old one had failed, for one star, 1.35 M☉. Its repeat for 0.15 is a run whose numbers were predicted to a hundredth. Neither says what the software does with a star nobody has tried.

## The star

Central density **1.5·10⁻³** instead of 1.173917·10⁻³, the same table and cold slice: **1.755 M☉** (30 % more), areal radius 8.295, isotropic radius **6.419** (1.35 M☉: 7.047).
The field has the same shape and total energy (6.995·10⁻⁶; largest field 6.4·10⁻⁴ against 6.3·10⁻⁴). Everything else as in run A.

**Points across the radius**, looked at first: 25.7 at h = 0.25 and 32.1 at 0.20, where the 1.35 M☉ star has 28.2 and 35.2. In units of its radius this star is as well resolved as the other at h = 0.274 and 0.220. That star's losses fall at order 3 already from 0.35 on, so the spacings are kept,
and the errors are expected to be larger. A lighter star would be better resolved, but would come too close to the edge of the evolved region (7.6 at h = 0.20; 1.08 M☉ has the radius 7.38).

## Runs

`magnetised_star::experiment` of this branch (the release candidate of 0.15, a94cb007, plus one setting of this ignored test, `EMS_RHOC`; with its default the first row is that of the old runs digit for digit):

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

---

# Result, 25 December 2026: **failed**

Judged once, by the check's own judge ([`blind.txt`](blind.txt); series `series/blind_h0.25.csv`, `blind_h0.20.csv`). Both runs reached t = 560.

| | predicted | measured | mark | |
|---|---|---|---|---|
| loss − work, h = 0.25 | 0.16 (0.11 to 0.23) | 0.1713 | | as predicted |
| loss − work, h = 0.20 | 0.08 (0.055 to 0.12) | 0.0844 | | as predicted |
| order | 3.0 (2.2 to 3.8) | **3.17** | ≥ 1.5 | met |
| energy outside the star, h = 0.20 | below 10⁻⁵ | 5.6·10⁻⁵ of E_α | < 10⁻⁴ | met, prediction wrong |
| **energy outside the star, h = 0.25** | below 10⁻⁵ | **1.5·10⁻² of E_α** | < 10⁻⁴ | **not met** |
| interventions | none | none | none | met |

**The check fails for a star nobody had tried.** The scheme's own loss does what it should. But a magnetic field appears outside the star, where there should be none, and grows without any message: the runs ended as if all were well.

**When and where** (looked at after the judgement; [`blind_edge.txt`](blind_edge.txt))
- At h = 0.25 the energy outside passes 10⁻⁶ of E_α at t = 444, 10⁻⁴ at 528 and 10⁻³ at 540. At h = 0.20 it passes 10⁻⁶ at 462 and is at 5.6·10⁻⁵ at the end, still growing.
- At t = 560 it lies in the outermost cells of the evolved region: 96 % within three cells of the edge at h = 0.25, 98 % within two at 0.20. The edge is at 7.5 and 7.6, the star's radius is 6.42.
- **The 1.35 M☉ star, which passes, shows the same growth later:** 4·10⁻⁷ and 6·10⁻⁷ at t = 560, from below 10⁻⁸ at t = 510. It passes because the run ends there. Its verdict stays, with this said beside it.
- ~~In the window of the loss (t = 507) at most 2·10⁻⁵ is outside: the order is not touched by it.~~ **Corrected on 25 December:** that is the value at t = 507. The window is ± 0.25 ms and reaches from t = 458 to 556, where up to 1.0·10⁻² (h = 0.25) and 4.7·10⁻⁵ (0.20) is outside. It lowers the mean at h = 0.25 by 0.0016 and the order from 3.21 to 3.17: little, but not nothing.

**Most likely the known fault of the outer edge** (`PLAN.md`, amendment 4; the CHANGELOG of 0.14 and the guide name it): with `a_outer = "extrapolate"`, the default, waves of the gauge that reach the edge leave a field there. `"gradient"` does not. That was shown for a weak field at h = 0.5, not for this star.

## Amendment 1 (25 December, before the runs): is it that fault?

Both runs again with **`EMS_OUTER=gradient` and nothing else changed** (same program, same computer).
- **The fault is shown to be the cause** if at both spacings the energy outside stays below **10⁻⁶ of E_α to t = 560**, and loss − work in the window differs from the numbers above by less than 0.002.
- Not shown, if the energy outside passes 10⁻⁶ at either spacing: then something else makes or feeds it, and that is looked for.
- *Prediction:* outside below 10⁻⁷; loss − work the same to 0.0005.
- Each run once. **This repairs no verdict:** the blind check with the default setting stays failed. Whether `"gradient"` becomes the default is a question for the Author; it needs a run on a card and one of a binary first.

### Result (25 December 2026, 12:20): the fault of the outer edge is the cause

Judged once; output of the judge in [`blind_gradient.txt`](blind_gradient.txt), series in `series/blind_gradient_h*.csv`.

| with `"gradient"` | predicted | measured | condition | |
|---|---|---|---|---|
| energy outside, h = 0.25 | below 10⁻⁷ | **1.5·10⁻¹⁶ of E_α** (default: 1.5·10⁻²) | < 10⁻⁶ | met |
| energy outside, h = 0.20 | below 10⁻⁷ | **2.2·10⁻¹⁷** (default: 5.6·10⁻⁵) | < 10⁻⁶ | met |
| loss − work, h = 0.25 | the same to 0.0005 | 0.17292, differs by 0.0016 | < 0.002 | met, **prediction wrong** |
| loss − work, h = 0.20 | the same to 0.0005 | 0.08445, differs by 0.00001 | < 0.002 | met |

![energy outside the star with both edges](blind_edge.png)

- What is outside now is rounding.
- The prediction for h = 0.25 was wrong because the window of the mean reaches to t = 556, when the default edge had already put 1 % of the energy outside. Up to t = 520 the two runs differ by less than 6·10⁻⁵ in loss − work.
- With `"gradient"` every condition of the blind check would be met (order 3.21). **Its verdict stays failed:** it was asked of the default setting.
- Next: one run on a card and one of a binary with `"gradient"`, then the Author decides on the default.
