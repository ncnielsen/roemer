# Side by side: the two magnetised stars at rest

30 December 2026, before any run. The form is that of [the folder](../README.md). Rows 9 ("A single magnetised star at rest") and 26 ("A second magnetised star at rest, tried blind") of the area of stars.

**This plan cannot start yet.** The code that can run these problems is not built, and one tool can only be finished with its first file in hand (section 5).

## 1. Question
- *Row 9:* a star of 1.350 solar masses loses 24.2 % and 21.5 % of its magnetic energy by 2.5 ms at 0.25 and 0.15: order 0.22 where 1.5 was asked. **Does another code lose the same?**
- *Row 26:* a star of 1.755 on a fixed spacetime: loss less work falls at order 3.17, but outside the star there is up to 1.5 % of the magnetic energy, 0.01 % allowed. **Does a field appear outside in another code?** The page of this row says that Roemer's reason is already shown, by exchanging one setting. The run asks only what another code does.

## 2. The other code
### GR-Athena++ cannot run either problem as it is
Read in its settings and in the comment on its seed field (f534ca0f, [CLEAN_ROOM.md](../CLEAN_ROOM.md)):
1. **The field is another one.** Ours is A_φ ∝ ϖ² max(P − P_cut, 0)². Its star has A_φ ∝ ϖ² max(P − P_cut, 0) (1 − ρ/ρ_max)ⁿ, with n as a setting: the power of the pressure is fixed at 1. No setting gives ours.
2. **The table does not fit.** Our stars use the APR table in the form of the stellar-collapse tables. It reads another form (density by number, `Q1` to `Q7`, a group `cold_slice`). A converter would have to be written and tested.

A Γ-law gas, WENO-Z and PPM are no obstacle, and LORENE's data are not needed for a single star.

### AsterX can, by its settings
AsterX, github.com/EinsteinToolkit/AsterX, **7e70efa1** (3 October 2025, the version of [LIST.md](../LIST.md); to be looked up again on the day), LGPL 3, a part of the Einstein Toolkit on CarpetX. LIST.md names it for this area, on a card. Its settings hold what is needed: `internal dipole` with the power `Avec_kappa` = 2 and the cut `press_cut`, a table in three dimensions, PPM, HLLE, the generalized Lorenz gauge with damping, a fixed or an evolved spacetime (Z4c).
Its example `magTOV_APR4.par` is a star of 1.35 solar masses with an APR table of the same family and this field, from FUKA's data. So the problem is close to one that its authors run. **It has not been built or run by us.**

## 3. The common problem

| | Row 26, `fixed_*` | Row 9, `live_*` |
|---|---|---|
| star | ρ_c = 1.5·10⁻³, 1.755 M☉, isotropic radius 6.419 | ρ_c = 1.173917·10⁻³, 1.350 M☉, 7.047 |
| gas | the APR table, cold slice at 0.01 MeV | the same |
| field | as above, P_cut = 0.4 P_c, E_mag = 6.995·10⁻⁶ | the same |
| spacetime | fixed | evolved, Z4c, κ₁ = 0.02, η = 0.2, dissipation 0.5 |
| grid | one level, edge at 7.5 and 7.6, where Roemer's evolved region ends | 8 and 9 levels, the boxes of `emag_star_coarse.toml` and `_medium.toml` |
| spacings | **0.25, 0.20** | **0.25, 0.15** |
| to t | 562 | 562 |

PPM, HLLE, RK3, step a quarter of the spacing, thin gas 9.99·10⁻¹⁴, damping of the gauge ξ = 0.1875, and 0.15625 in `live_015`: Roemer's own values, 1.5 over the coarsest step.

## 4. Differences that remain

| | AsterX | Roemer | Can change |
|---|---|---|---|
| place of the fluid | cells | cells round the points of the spacetime | the first digits |
| where A lives | on the cells' edges | *to be compared in words by a reader* | the loss |
| edge of the domain | `neumann` for all | `extrapolate` for A | **the field outside, row 26** |
| start data | FUKA's star | our own solver, the same slice | the first digits; masses are compared at t = 0 |
| fixed spacetime | the metric of the start, never updated | the same | nothing |
| damping of the gauge | `lorenz_damp_fac` = ξ | ξ | that both numbers mean the same is **not checked** |
| temperature of thin gas | constant | falls with the density | the thin gas |
| recovery | Palenzuela, twice | our own | interventions |

## 5. What has to be built, and seen before
Nothing has been seen of these stars in this code.
1. **AsterX with CarpetX, SpacetimeX (Z4c) and KadathImporterX** (23e3a6e0, GPL: it is run, never copied). LIST.md says a day.
2. **FUKA's two stars** with our table's cold slice, 1.350 and 1.755 M☉, and the slice's electron fraction as text.
3. **The reader** that turns AsterX's files into the form that `tools/judge.py table` takes (described there). Its names and layout can only be fixed with a first file. It is written before the first long run and tested on the state at t = 0.
4. **A trial, its losses not looked at:** the state at t = 0 with `Ab` = 1. E_mag grows with the square of `Ab`, which gives the amplitude. Then ten steps, for speed and memory, on the processor and on the card.

`tools/inputs.py` writes the four files; in `runs/` unknown values stand as `@NAME@`. **No file has been read by AsterX yet:** a name that it refuses is corrected and said here, without touching a number.

## 6. The gate
At t = 0, both spacings: E_mag = 6.995·10⁻⁶ within 0.1 %; largest field (row 26) 6.332·10⁻⁴ at 0.25 and 6.385·10⁻⁴ at 0.20, within 2 %; central density within 0.5 % and rest mass within 0.5 % of Roemer's; no field outside the star. Not passed: nothing further runs.
The first two hold only if both codes mean the same unit of the field; the magnetic pressure at the point of the largest field, B²/2, is compared as well.

## 7. The runs, in this order

| Run | Row | Cells | Steps | Cell updates | Core hours, *a yardstick only* |
|---|---|---|---|---|---|
| `fixed_025` | 26 | 0.22 M | 8 992 | 1.9·10⁹ | 9 to 12 |
| `fixed_020` | 26 | 0.44 M | 11 240 | 4.9·10⁹ | 22 to 30 |
| `live_025` | 9 | 2.0 M | 8 992 | 1.8·10¹⁰ | 79 to 109 |
| `live_015` | 9 | 3.9 M | 14 987 | 5.9·10¹⁰ | 258 to 357 |

**There is no measured speed of AsterX.** The core hours are what GR-Athena++ would need for as many updates *without* a magnetic field and a table (63 000 and 45 600 cells a second and core, sections named in [unstable-star-3d](../unstable-star-3d/PLAN.md)). Field and table make it dearer, by how much is not known; twice to four times would not surprise. The trial gives the real number, and **if it says more than 1500 core hours or 24 hours of the card in all, nothing starts and the Author is asked.**
Memory is not known either; `fixed_*` are small, `live_015` should fit 24 GB (a guess).

## 8. Criteria (`tools/judge.py`)
**The rows' own, unchanged.** Each loss is the mean over t = 507 ± 0.25 ms, as a fraction of the start.

| Row | Criterion | Source |
|---|---|---|
| 9 | the loss of E_mag shrinks from 0.25 to 0.15 at an order of at least 1.5 | the old check; `magnetised_star/PLAN.md` |
| 26 | loss of E_α less the work shrinks from 0.25 to 0.20 at an order of at least 1.5 | `PLAN_blind.md`, `PLAN_new_check.md` |
| 26 | outside the star less than 10⁻⁴ of E_α, at both spacings, to the end | the same |
| 26 | no intervention: no cell inside the star in which the recovery failed | the same |

**What counts as alike**

| | Word | If |
|---|---|---|
| Row 9 | **shared** | its order is below 1.5, and both losses are 0.5 to 2 times Roemer's (0.242, 0.215) |
| | **ours** | its order is at least 1.5 |
| | **in part** | its order is below 1.5 and a loss is outside that range |
| Row 26, field outside and interventions | **shared** | one of the two criteria is missed |
| | **ours** | both are met at both spacings |

*Shared* in row 9 would say that the check's assumption, a loss that is all the scheme's, fails in another code too. *Ours* in row 9 would reopen it. Loss less work is reported beside Roemer's 0.1713 and 0.0844.

**Predictions:** row 9 *shared* (75 %). Row 26: order met (80 %); *ours* (65 %).
**Not concluded:** any cause; moving stars; mergers; the weak-field half of the newer check, which these runs do not contain.

`tools/test_judge.py` tests the energies and the work against an exact change of the field on a curved metric (they agree to 10⁻¹¹), and the judge on made-up series.

## 9. Stopping rules
Each run once; a crash is reported, and repeated only if it came from outside. A run that is ended goes on from its checkpoint. No setting is tuned after the gate. Coarse first, row 26 before row 9.

## For the Author
1. **Is AsterX to be built?** About a day of work and an unknown first running cost. It serves both rows.
2. **Or a neighbouring problem in GR-Athena++?** A Γ = 2 star with the field that both codes can make (power 1; Roemer has that as `n_s` = 1). It is quicker to start, but it is *not* the failed problem: Roemer would have to run it too, and neither row could be judged by it.
Recommended: the first.
