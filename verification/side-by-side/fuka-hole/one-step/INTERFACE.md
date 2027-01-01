# The files between the third calculation and the comparison

Written 1 January 2027, before either exists. The writer of the third calculation ("C") reads this page and no other in this folder. It says which files C reads and writes. It does not say how either of the two compared programs works. The equations, the difference formulas and the two ways of joining the boxes are given to that writer separately.

## 1. Form of every file
HDF5, double precision throughout.

| | |
|---|---|
| Groups | `box0` (coarsest) to `box8` (finest), one cubic box each, all about the origin. A file may hold fewer boxes |
| Fields | one array per field, `[x][y][z]`: the first index runs along x, the last along z |
| Coordinates | `x`, `y`, `z`: one-dimensional arrays in each box group |
| Attributes of a box | `h`, its spacing; `dt`, its own time step |
| Attributes of the file | `time` |

Box k has half the spacing and half the time step of box k − 1. The number of points a side is odd, the middle one is the origin, and every second point of a box lies on a point of the next coarser one. "i" below is a point's distance from the middle in spacings of its own box, along the axis where it is largest. Take the sizes from the arrays and never from this page.

## 2. Fields
| Name | Meaning |
|---|---|
| `phi` | φ = ln(det γ)/12 |
| `chi` | χ = e^(−4φ) |
| `gxx gxy gxz gyy gyz gzz` | the **conformal** metric γ̃ᵢⱼ = χγᵢⱼ |
| `Axx Axy Axz Ayy Ayz Azz` | Ãᵢⱼ, the conformal curvature without its trace, both indices down |
| `trK` | K |
| `Gx Gy Gz` | Γ̃ⁱ, as an evolved field |
| `alpha`, `bx by bz` | lapse α and shift βⁱ |

In a state both `phi` and `chi` are present and agree to rounding. The signs are those with ∂ₜγᵢⱼ = −2αKᵢⱼ + …, so that K is positive for collapse. Lapse and shift obey ∂ₜα = −2αK + βʲ∂ⱼα and ∂ₜβⁱ = ¾Γ̃ⁱ − βⁱ + βʲ∂ⱼβⁱ. Dissipation has the strength 0.1.

## 3. What C reads
`STATE/common.h5`, where STATE is a folder (`S0`, `S1`, or one of the control). Every box has, beside its fields, a group `earlier` with the same fields at the same points, one own time step of that box before. A box without `earlier` has no earlier values.

Values are present at all points of the arrays. The outermost ones of a finer box are filled values.

## 4. What C writes
All into the folder `STATE/c/`. Boxes and points are those of `common.h5`. Points at which C has no value hold "not a number"; the comparison leaves them out.

**Rates.** `rates_phi.h5`, calculated with φ as the variable, and `rates_chi.h5`, calculated with χ. The name of the term is the outermost group: `/TERM/box3/trK` is the part of ∂ₜK that TERM gives in box 3.

- The term `all` is required and is the sum of all others.
- The other names are free. Each term is a group of its own, and a field to which a term adds nothing may be left out of it. Useful are at least: `advection`, `dissipation`, `lapse_second_derivatives`, `ricci_conformal_metric`, `ricci_gamma`, `ricci_conformal_factor`, `curvature_squared`, `shift_stretching`, `shift_second_derivatives`, `gamma_momentum`, `gauge`.
- `rates_phi.h5` has the field `phi` and not `chi`, `rates_chi.h5` the other way round.

**Steps.** Files `WHAT_WAY.h5` in the form of a state, without `earlier`. Each has both `phi` and `chi`.

| WHAT | Each box k holds |
|---|---|
| `own1` | its state after **one** time step of its own |
| `own2` | its state after **two** of its own, that is after one step of box k − 1. The boxes inside it have reached the same time, and it has taken over their values. `box0` is left out |
| `coarse1` | its state after one step of `box0`, all boxes at the same time and copied |

| WAY | |
|---|---|
| `a` | variable χ, boxes joined in the first way |
| `b` | variable φ, boxes joined in the second way |

The comparison uses `a` minus `b`. Further ways, one change at a time, are `c`, `d` and so on, each with a text attribute `way` that says what it is. `a` and `b` have that attribute too.

Files may come one by one. The comparison judges what is there and names what is missing. A file is written under another name and then renamed, so that a half-written one is never read.

## 5. Where it is compared
At r > 1, and in a finer box at i ≤ 29 on the coarse grid and 45 on the fine one. The smallest differences that count are about 2·10⁻¹³/h² times the largest value of the field, so the sums have to be taken in double precision and no number may pass through single precision.
