# The spinning hole with BSSN: the two programs' formulas side by side

Written 1 January 2027 for [PLAN.md](PLAN.md), section 20. Runs: B2 and E2 of the Einstein Toolkit, R4 and R7 of Roemer (finest spacing 0.024 and 0.016). This page says what differs and how each difference could be tested. It names no cause and ranks no suspect.

**What was read.**
- *Toolkit, ET_2026_05:* McLachlan, Carpet, MoL and CarpetIOHDF5. The input files of B2 and E2 are not in this repository, so they were made again with `tools/make_runs.py`. Whether the files used on the other computer are the same has not been checked.
- *Roemer 0.18.0,* the program that ran R4 and R7 (PLAN.md, section 16). **Roemer's line numbers are those of the tag `v0.18.0`, not of this branch,** whose solver is older. The card's equations are printed from the same text as the processor's (`spacetime/card.rs`, 1–2).

**Short names.** T: the Toolkit. R: Roemer.

| Name | File |
|---|---|
| `BSSN.m` | `mclachlan/m/McLachlan_BSSN.m`, the source of `ML_BSSN` |
| `rates` | `solver/src/spacetime/z4c_rates.rs` |
| `grid` | `solver/src/spacetime/z4c_grid.rs` |
| `boxes` | `solver/src/mesh/refinement.rs` |
| `step` | `solver/src/mesh/step.rs` |
| `table` | `solver/src/run/registry/table.rs` |

**Counting points.** i is a point's distance from the middle of a box in that box's own spacings, along the axis where it is largest. Numbers in brackets are those of the fine runs. *Evolved* points get their values from the equations, *filled* points from the coarser box.

**Where the joins lie.** Three joins concern r = 6 to 24: the boxes whose evolved part ends at 5.57, 11.1 and 22.3 (5.76, 11.5 and 23.0). The spacing outside them is 0.384, 0.768 and 1.536 (two thirds of that on the fine grid). "Acts at r = 6 to 24" below means that the formula is used there. It says nothing about how much it does.

## 1. Lapse and shift

| Part | Toolkit | Roemer | Same? | Setting that makes them equal | Acts at r = 6–24 |
|---|---|---|---|---|---|
| Lapse | ∂ₜα = −2αK + βⁱ∂ᵢα. `BSSN.m` 1085–1091; `harmonicN` 1, `harmonicF` 2 | the same. `rates` 255, 415 | same | | yes |
| Shift | ∂ₜβⁱ = ¾(Γ̃ⁱ − 1.3333 βⁱ) + βʲ∂ⱼβⁱ = ¾Γ̃ⁱ − βⁱ + βʲ∂ⱼβⁱ. `BSSN.m` 1113–1128; `shiftGammaCoeff` 0.75, `betaDriver` 1.33333333333333 | ¾Γ̃ⁱ − ηβⁱ + βʲ∂ⱼβⁱ, η = 1. `rates` 275, 415; `eta = 1.0` | same | | yes |
| Which Γ̃ⁱ drives the shift | the evolved one. `BSSN.m` 1116 | the evolved one. `rates` 307, 411 | same | | yes |
| η falling off with radius | there is one, off by default and not switched on. `BSSN.m` 740–743; `ML_BSSN/param.ccl` 196–200 | none | same in these runs | | no |
| Advection | of lapse and shift on by default. `param.ccl` 210–221. Stencils: part 7 | always on. `rates` 413–416 | same | | yes |
| **Least lapse** | 10⁻⁴, after every stage. `BSSN.m` 885 | none | **different** | T: `ML_BSSN::minimumLapse = 0`, with which B1 broke. R: needs code | no: the lapse is that small only at the centre |

## 2. Dissipation

| Part | Toolkit | Roemer | Same? | Setting | Acts at r = 6–24 |
|---|---|---|---|---|---|
| Formula | + ε/(64h) Σₐ δₐ⁶u, δ⁶ with 1, −6, 15, −20, 15, −6, 1. `BSSN.m` 784–786, 799; `ML_BSSN/src/Differencing.h` 1121 | the same, the same sign. `rates` 139–142, 761–767 | same | | yes |
| Strength | ε = 0.1 on every level. `epsDiss` | 0.1 on every level, the default. `table` 119 | same | | yes |
| Weight by place or shift | none | none: `dissipation_weight` "one", `dissipation_shift_weight` 0. `table` 120–121, 137 | same | | yes |
| Fields | all evolved ones. `BSSN.m` 993–1128 | all. `rates` 762 | same, but T's field is φ where R's is χ (part 3) | as part 3 | yes |
| Where in time | in the rates, at every stage, with the level's own step | the same. `rates` 754–767 | same | | yes |
| **Where in a box** | wherever rates are computed, so also in the 9 buffer points. `BSSN.m` 1341 | at the evolved points, i ≤ 29 (45); the 3 points outside have no rates. `gpu/src/z4c.cu` 231–238 | **different**, because R has no buffer points | as part 5 | yes, at the joins |

The Toolkit's separate module `Dissipation` is switched on in the input file, but its list of fields is empty, so it does nothing (`Dissipation/param.ccl` 24).

## 3. The conformal factor

| Part | Toolkit | Roemer | Same? | Setting | Acts at r = 6–24 |
|---|---|---|---|---|---|
| **Evolved field** | **φ = ln(det γ)/12**. `param.ccl` 162–166: the default is 0, "phi method"; the input files do not set `conformalMethod`. `BSSN.m` 835 | **χ = (det γ)^(−1/3)** = e^(−4φ). `rates` 159, 372 | **different** | T: `ML_BSSN::conformalMethod = 1` evolves W = √χ, not χ. R: needs code | yes |
| Its equation | ∂ₜφ = −(αK − ∂ᵢβⁱ)/6 + βⁱ∂ᵢφ. `BSSN.m` 991–993 | ∂ₜχ = ⅔χ(αK − ∂ᵢβⁱ) + βⁱ∂ᵢχ. `rates` 372, 415 | the same equation for another variable | | yes |
| Where it is differentiated | ∂φ and ∂∂φ, in the Ricci tensor, the second derivatives of the lapse and the equation of Γ̃ⁱ. `BSSN.m` 949–958, 1016, 1054, 1071 | ∂χ and ∂∂χ, divided by χ, in the same places. `rates` 211–219, 243–244, 340, 399 | **different** truncation error | as above | yes |
| Least value | none | χ ≥ 10⁻⁶ in the rates and in the output of H; the evolved χ is not changed. `z4c.rs` 176, 185; `rates` 298; `grid` 1181 | **different** | R: needs code | no: only beside the centre |

**This corrects PLAN.md.** Where its sections 3, 11 and 20 speak of W in the Toolkit, that holds for its CCZ4 runs. Its BSSN runs, B2 and E2, evolve φ.

## 4. The algebraic constraints and Γ̃ⁱ

| Part | Toolkit | Roemer | Same? | Setting | Acts at r = 6–24 |
|---|---|---|---|---|---|
| **tr Ã = 0** | imposed after **every stage**, at all points of the box, before the box is filled from its parent. `BSSN.m` 880–883, 1246; `MoL/schedule.ccl` 517 | **not imposed** in R4 and R7. `table` 131: off by default | **different** | R: `[evolution] impose_algebraic_constraints = true`, after every whole step, not every stage (`algebraic.rs` 17; `step` 178). T: needs code | yes |
| det γ̃ = 1 | **not imposed**: the line that divides by the determinant has 1 in its place. `BSSN.m` 876–879 | not imposed in R4 and R7 | same | the setting above also imposes this, which T does not do | yes |
| **Inverse of γ̃** | the cofactors, not divided by det γ̃. `BSSN.m` 879–880, and `ML_BSSN_EnforceEverywhere.cc` 296–314 | the cofactors divided by det γ̃. `z4c.rs` 78–89 | **different**, by as much as det γ̃ has left 1 | R: with det γ̃ = 1 imposed the two agree after each step | yes |
| Γ̃ⁱ | evolved, never reset | evolved, never reset | same | | yes |
| Where the evolved Γ̃ⁱ stands | in its derivatives in the Ricci tensor, in its own advection and in the shift's driver; elsewhere Γ̃ⁱ is computed from γ̃. `BSSN.m` 927, 940–944, 1019–1020, 1055 | the same. `rates` 367, 406–407; `z4c.rs` 504–505 | same | | yes |

## 5. The boxes in time

| Part | Toolkit | Roemer | Same? | Setting | Acts at r = 6–24 |
|---|---|---|---|---|---|
| Runge–Kutta | the classical one of order 4. `MoL/src/RK4.c` 104–187 | the same. `step` 22–24 | same | | yes |
| Time step | 0.25 h on every level, two steps for one of the parent, the coarser level first. `Time::dtfac`; `Carpet/src/Evolve.cc` 402–467 | the same. `table` 113; `step` 171–187 | same | | yes |
| Points whose values last | i ≤ 29 (45). `radius_1` in the input file | i ≤ 29 (45): 65 (97) points less 3 at each face. `grid` 27 | same | | yes |
| **Points outside them** | **12: 9 buffer points, which are evolved, and 3 ghost points.** `Carpet/src/SetupGH.cc` 753–781: 4 stages × 3 ghosts − 3; `CarpetRegrid2/src/property.cc` 116–122 | **3, never evolved.** `boxes` 137–147 | **different** | T: `Carpet::use_buffer_zones = no` with `MoL::disable_prolongation = no`. R: needs code | yes, at the joins |
| **The join at each stage** | **nothing is taken from the parent during the stages.** Filling is off from the first stage and on again before the last one's end. `MoL/src/Counter.c` 80–96, 189–205; `Carpet/src/Comm.cc` 136–147 | **the 3 points are filled after every stage**, with the parent's solution at that stage's time (½, ½, 1, 1 of the step). `step` 173–177; `boxes` 135–165 | **different** | as above | yes, at the joins |
| At the end of a step | all 12 points are filled. `CarpetLib/src/dh.cc` 911–925 | the 3 points are filled | **different** in number | as above | yes, at the joins |
| Interpolation in time | quadratic, through the parent's values at the end of its step, at its beginning and one step before. `interpolate_3d_3tl.cc` 113–123; `prolongation_order_time` 2 | quadratic, the same three times. `boxes` 139–142 | same | | yes, at the joins |
| In the very first step | the earlier values are copies of the start. `init_fill_timelevels` | linear, without earlier values. `boxes` 141 | **different** | neither has a setting for the other's way | only at the start |
| Interpolation in space | 6 points an axis. `prolongate_3d_rf2.cc` 102–104; `prolongation_order_space` 5 | 4 points. `table` 144–145 | **different** | R: `join_order = 6`, **done: R9**. T: `prolongation_order_space = 3` | yes, at the joins |
| Parent points under a box | copied from the box where the two coincide, after its two steps. `restrict_3d_rf2.cc` 100–107; `Evolve.cc` 488–500 | the same. `boxes` 168–184; `step` 186 | same operator | | yes, at the joins |
| **How far they are copied** | every evolved point that lasts: to i = 28 (44). `dh.cc` 992–999 | to i = 26 (42). `boxes` 25, 173 | **different**: one more layer of parent points in T | needs code in both | yes, at the joins |
| **After the copying** | the box's 12 points are filled once more, from the parent as it is now. `Evolve.cc` 545–580; `MoL/schedule.ccl` 493 | not filled again. `step` 183–188 | **different** | needs code in both | yes, at the joins |

The copied values can enter the filling in the Toolkit: its interpolation for the points next to the evolved ones reaches parent points that are copied. In Roemer with 4 points an axis it does not reach them; with 6 (R9) it reaches the outermost copied layer.

## 6. Terms added to the equations

| Part | Toolkit | Roemer | Same? | Acts at r = 6–24 |
|---|---|---|---|---|
| Momentum constraint in the equation of Γ̃ⁱ | the standard multiple, 2α: the terms 2α(Γ̃ⁱⱼₖÃʲᵏ − ⅔γ̃ⁱʲ∂ⱼK + 6Ãⁱʲ∂ⱼφ). `BSSN.m` 1013–1020 | the same, with −(3/2)Ãⁱʲ∂ⱼχ/χ for 6Ãⁱʲ∂ⱼφ. `rates` 397–407 | same | yes |
| Hamiltonian constraint in the equation of K | used to remove R: α(ÃᵢⱼÃⁱʲ + K²/3) − DⁱDᵢα. `BSSN.m` 1053–1056 | the same. `rates` 387 | same | yes |
| Equation of Ãᵢⱼ | the Ricci tensor without its trace, no constraint added. `BSSN.m` 1070–1081 | the same. `rates` 374–385 | same | yes |
| Anything else | nothing with BSSN: the further terms belong to CCZ4. `BSSN.m` 1021–1027, 1057–1059 | nothing: Θ = 0 and κ₁ = 0 with BSSN. `rates` 303–304, 408 | same | |

## 7. Derivatives

| Part | Toolkit | Roemer | Same? | Acts at r = 6–24 |
|---|---|---|---|---|
| First and second | order 4, centred, 5 points. `BSSN.m` 772–773; `Differencing.h` 41, 185 | the same. `rates` 112–122 | same | yes |
| Mixed second | the product of two first ones. `BSSN.m` 774 | the same. `rates` 126–135 | same | yes |
| Advection | order 4, leaning one point with the flow: −3, −10, 18, −6, 1 over 12h, by the sign of βⁱ along each axis, for every field. `BSSN.m` 776–778, 796; `Differencing.h` 608 | the same. `rates` 150–155, 738 | same | yes |

## 8. How H is computed and read

| Part | Toolkit | Roemer | Same? |
|---|---|---|---|
| Formula | H = R + K² − KᵢⱼKⁱʲ. `McLachlan_ADMConstraints.m` 137–160 | the same. `grid` 320–450 | same |
| From which fields | the physical metric and curvature, made from the evolved fields. `BSSN.m` 1149–1150 | the same. `grid` 1185–1192 | same |
| Derivatives | order 4, centred; second ones taken directly. `McLachlan_ADMConstraints.m` 141–143, 215 | the same. `grid` 344–376 | same |
| **Points with a value of their own** | all but the ghost points, buffer points included. `McLachlan_ADMConstraints.m` 130 | i ≤ 28 (44); further out "not a number". `grid` 291, 301 | **different** |
| **What replaces the rest** | H is then filled **like an evolved field**: from i = 30 to 41 (46 to 57) it is the coarser level's H, interpolated. `ML_ADMConstraints/schedule.ccl` 58–76; `dh.cc` 911–925 | nothing | **different** |
| **What is written** | the whole box with its buffer and ghost points, i ≤ 41 (57). `CarpetIOHDF5/src/Output.cc` 77–82 | the whole box, i ≤ 32 (48). `fields_output.rs` 200–243 | **different** |

`tools/place.py` takes each level "outside the next finer box" and takes the width of a box from the size of its array. The two arrays differ in size, so **the same shell holds other points in the two programs**:

| Shell, plane y = 0 | Roemer: points on the finer / coarser level | Toolkit: finer / coarser | of the Toolkit's finer ones, interpolated from the coarser level |
|---|---|---|---|
| 6–12 and 12–24, coarse runs | 368 / 1792 | 3820 / 1388 | 3312 |
| 6–12 and 12–24, fine runs | 1196 / 4324 | 6316 / 3660 | 4868 |

(Counted from the sizes above, not from the files. In E2 both halves are counted; only one is stored.)

So in the Toolkit's mean the strip just outside a join counts about four times as much as the same area further out. In Roemer's mean the last four points at each box's edge are missing, and no other level stands in for them.

**Could a part of the ratio come from this? Yes, and its size is not known.** H itself is the same quantity. But the two means weigh the neighbourhood of the joins differently, and that is where the programs differ. The reading has been the same at all times, and with it R4's ratio at r = 6–12 goes from 0.63 (t = 0–50) to 5.51 (t = 350–400). A fixed factor cannot make that change; a growing concentration of H near the joins could change the two means differently.

## 9. Tests by settings alone, cheapest first

A card run is R4 with one change, 44 minutes. For the Toolkit the times follow from measured speeds: B2 made 14 to 18 units of t an hour, with the mirror symmetry 33 (PLAN.md, sections 11 and 12). R4's excess at r = 6 to 24 passes twice from t = 55 to 68 on, so a Toolkit run to t = 150 can already show whether the change brings a like excess. **None of these settings has been tried by this reader.** Criteria have to be written before each.

| | Test | Which difference | Cost |
|---|---|---|---|
| 1 | **Read the files that exist again with the same points in both:** on each level from i = 32 (48) of the next finer box out to i = 28 (44) of its own | part 8 | minutes, no run; needs the files of B2, E2, R4, R7 and two changed limits in `place.py` |
| 2 | R: `impose_algebraic_constraints = true` | part 4: tr Ã and the inverse of γ̃. It also imposes det γ̃ = 1, and only after whole steps | 44 minutes |
| 3 | R: `courant = 0.125` | none alone: it makes all errors in time smaller, those of filling the joins at each stage among them | about 90 minutes |
| 4 | T, with the mirror symmetry: `Carpet::use_buffer_zones = no` **and** `MoL::disable_prolongation = no` | part 5: joins filled at every stage, 3 points and no buffer points, as in R. With `prolongation_order_space = 3` also R's interpolation | about 5 hours to t = 150, 12 to t = 400, on 16 threads (estimated from runs with buffer points) |
| 5 | T, with the mirror symmetry: `ML_BSSN::conformalMethod = 1` | part 3: W for φ. It shows whether the choice of variable matters, not what χ itself does | the same |

- Both settings of test 4 belong together. Without buffer points and with filling still off, the ghost points would keep old values during the stages.
- A changed `dissipation` in Roemer (44 minutes each) would measure how sensitive the excess is. It tests no difference, since the two programs' dissipation is equal.
- Settings already tried: the outer edge (R8) and 6 points an axis at the joins (R9).

**Needs code, in one program or both:** buffer points in Roemer, how far parent points are copied, filling again after the copying, χ against φ itself, tr Ã at every stage in Roemer or not at all in the Toolkit, the least lapse in Roemer.
