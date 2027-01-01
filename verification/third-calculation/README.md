# A third calculation of the rates and of one step

This folder calculates the rates of the BSSN equations and one step of nested boxes, from published equations only. It is meant as a neutral third voice between two programs that disagree. Its writer did not open the source of either program, nor the notes in which they are compared. The only page of the comparison that was read is `verification/side-by-side/fuka-hole/one-step/INTERFACE.md`, which fixes the form of the files.

## Sources

| Short name | Source | Used for |
|---|---|---|
| BS | Baumgarte and Shapiro, *Numerical Relativity*, 2010, chapters 2 and 11.5 | the equations (11.40, 11.43, 11.50 to 11.54), the Kerr-Schild hole (2.151, 2.159 to 2.161) |
| B09 | Brown and others, arXiv:0809.3533 | the Ricci tensor (11, 12), the curvature (4, 9), the multiple of the momentum constraint (10), the constraints (13, 14), the kind of difference formulas (section IV) |
| C06 | Campanelli and others, gr-qc/0511048 | χ and its rate (2), the lapse (10) |
| M06 | van Meter and others, gr-qc/0605030 | the shift (26) |

The book of Alcubierre was not at hand, and nothing is cited from it. Baker and others, gr-qc/0511103, was opened and gave no formula that the others do not give. Each term in `equations.py` names its equation. The difference formulas and the weights of the interpolation follow from Taylor series and Lagrange polynomials, and the tests check them.

## Files

| File | What it holds |
|---|---|
| `equations.py` | every term of every rate and the Hamiltonian constraint, written once |
| `fast.py` | the difference formulas, and the translation of the equations into fast code |
| `boxes.py` | the Runge-Kutta step, the two ways at the edge of a box, and the nested boxes |
| `exact.py` | exact solutions with exact derivatives, for the tests |
| `tests.py` | the tests below |
| `run.py` | reads a state, writes rates, constraints and steps |

The work needs Python with numpy, and h5py for the files. With numba the loop runs about four times faster and gives the same numbers to rounding. Set `OMP_NUM_THREADS=1` to keep it on one thread. Translated code is kept in `~/scratch/thirdcalc/cache`, or where `THIRDCALC_CACHE` says.

## Choices the published equations leave open

- The conformal connection functions that are not differentiated are γ̃ʲᵏΓ̃ⁱⱼₖ, calculated from the metric at the point. The evolved ones are used in the Ricci tensor where they are differentiated, in their own advection and in the rate of the shift.
- With χ as the variable, the derivatives of φ are formed from the differences of χ at the point: ∂φ = −∂χ/(4χ).
- The trace-free part is taken of each part of the source of Ã by itself. The term αKÃ − 2αÃÃ is left as it stands.
- The determinant is set to 1 and the trace removed before the edges are filled. Filled points are left as the interpolation gives them, unless the option `--edges-too` is set.
- When the edges are filled after every stage, the parent is taken at the time of that stage: the middle, the middle, the end and the end of the step.
- No lower limit is set for χ or the lapse.

## Criteria

These were written on 1 January 2027 before the tests were run, with one exception. The comparison in test 1 was run once while `equations.py` was being written, and it agreed to 10⁻¹⁵ at the first attempt; its criterion was therefore written with the result known.

The exact solutions are a Kerr-Schild hole with spin 0.7 that moves at 0.3 of the speed of light, and flat space. Both are seen in coordinates that wave in time and in all directions, so that no field is at rest and no term vanishes. "Order" is the logarithm to base 2 of the ratio of errors when the spacing is halved, for the two finest spacings.

| Test | What it asks | Criterion |
|---|---|---|
| 1 | With exact derivatives, the sum of the terms is the exact time derivative of all 17 fields that the field equations govern, for both variables | largest difference ≤ 10⁻¹³ |
| 2 | On data that violate the momentum constraint, the source of Γ̃ⁱ differs from −∂ⱼ(2αÃⁱʲ) by exactly 2α times the constraint | ≤ 10⁻¹² |
| 3 | On a grid, every term of every field converges to its value with exact derivatives | order ≥ 3.7 for each entry, or an error ≤ 10⁻¹¹ at the finest spacing; the dissipation falls to zero with order 4.7 to 5.3 |
| 4 | The rates with φ and with χ converge to each other | order ≥ 3.7 or a difference ≤ 10⁻¹¹ for each field |
| 5 | The Hamiltonian constraint converges to zero, in both forms | order ≥ 3.7 |
| 6 | The loop over points and the numpy code agree, and the terms add up to the sum | ≤ 10⁻¹³ |
| 7 | Every option changes only what it should | as listed in `tests.py`; "unchanged" means equal in every bit |
| 8 | One box: the state after a fixed time converges when spacing and step are halved, and when the step alone is halved | order 3.7 to 4.5 over all fields together, and ≥ 3.5 for each field |
| 9 | Parent and child: the child converges to one large box with the child's spacing everywhere | largest difference over all fields: order ≥ 2.7 with twelve edge points, ≥ 1.5 with edges filled after every stage. **Not met, see below** |
| 10 | A state written to a file and read again gives the same numbers, and the files have the agreed form | equal in every bit |
| 11 | The filling of the edges by itself: polynomials of the highest exact degree in space and time, and the filled values against one large box | ≤ 10⁻¹²; order ≥ 2.7 between two steps of the parent, ≥ 3.7 at its end |
| 12 | Parent and child, with every filled value replaced by that of one large box at the same stage: the child equals the large box | ≤ 10⁻¹⁵ |
| 13 | The two forms of the second derivatives of the lapse differ only by what the determinant gives: with the undivided inverse, contracted minus reduced is −6χ(det γ̃ − 1)γ̃ᵏˡ∂ₖφ∂ₗα in K and +2χ(det γ̃ − 1)γ̃ᵢⱼγ̃ᵏˡ∂ₖφ∂ₗα in Ãᵢⱼ; the loop and the numpy code agree | ≤ 10⁻¹⁵; ≤ 10⁻¹³ |

### What was changed after the first run

**Test 9 did not meet its criterion, and tests 11 and 12 take its place.** The measured orders are 1.4 with twelve edge points, where 2.7 had been asked, and 1.0 with edges filled after every stage, where 1.5 had been asked. They are the same with 4 and 6 points of interpolation and with both variables. The criterion was a mistake in reasoning. Between two steps of the parent the filled values are wrong at third order, because the interpolation in time is quadratic, and the error jumps where the filled points begin. Second differences divide the jump by the square of the spacing. One step then leaves an error of second order in the last points of the child next to its edge, and the steps add up, so that an order between 1 and 2 is what the method gives there. Filling after every stage adds the second-order difference between a stage and the solution at its time. Well inside the child the difference is at the level of rounding, because the edge is not felt there in so few steps.

Two sharper tests show that the program does what it should. Test 11 asks whether the filled values have the order they should have. Test 12 asks whether the filled values are the only difference between nested boxes and one large box. Their criteria were written before they were run away from the hole, where they count. The first boxes of tests 9 and 11 lay about a point 2.8 from the middle of the hole, and the edge points of the coarse child reached to less than one mass from it, where nothing converges at this spacing. They now lie about a point 5.6 from the hole.

**Test 3 has two halvings more for the hole's advection and dissipation.** With the first three spacings three entries missed the criterion (order 3.14 for the advection of γ̃_yy, 3.62 for that of βʸ, 5.44 for the dissipation of Ã_xy), because the first two terms of the error nearly cancel there. At the two finest spacings the orders are 3.83 or better and 5.0. The other terms keep three spacings, since rounding in second differences hides their error on finer grids.

## How to use it

Every command takes a state in the form of `INTERFACE.md`. Results go to the folder `c` beside it, unless `--out` names another one.

```
python3 run.py rates STATE/common.h5 --variable phi
python3 run.py rates STATE/common.h5 --variable chi
python3 run.py hamiltonian STATE/common.h5
python3 run.py steps STATE/common.h5 --own 32 --way a --variable chi --edge stages
python3 run.py steps STATE/common.h5 --own 32 --way b --variable phi --edge shrink
```

`--own` is the number of a box's own points on each side of its middle, 32 for a box of 65 points. It must be given, because a file does not say where the own points end and the filled ones begin.

| Wish | Option |
|---|---|
| one own step of every box, nothing else | `--what own1` |
| one own step of box 6 alone | `--what own1 --boxes 6` |
| two own steps of box 7 with one of its parent, box 6 | `--what own2 coarse1 --boxes 6:7` |
| trace of Ã removed | `--trace never`, `stage` or `step` |
| determinant set to 1 after every whole step | `--unit-det` |
| both also at filled edge points | `--edges-too` |
| inverse metric not divided by the determinant | `--inverse undivided` |
| second derivatives of the lapse with γ̃ⁱʲγ̃ᵢⱼ = 3 put in by hand (`rates` and `steps`) | `--lapse-trace reduced` |
| interpolation with 6 points an axis | `--points 6` |
| parent layers at the edge of a child that are not copied | `--leave-out N` |
| edges filled again after the copying | `--fill-again` |
| edges at the start from the parent, not from the file | `--refill-start` |

If only some boxes are run, the coarsest of them is treated as the outer box, and the names of the files end in `_from_boxK`.

A long run saves its state every ten minutes in `~/scratch/thirdcalc` (`--work`, `--save-minutes`) and continues from there when the same command is given again.

### Points without a value

The coarsest box has no condition at its outer edge. Its right values shrink by twelve points on each side in its one step, and the lost points hold "not a number". The child needs its parent out to half its own width and a little more. With 32 own points a side, 4 points of interpolation and twelve edge points, the array of the coarsest box must reach at least 35 points from its middle, and 36 with 6 points of interpolation. If it is smaller, the outermost edge points of the next box have no value, and that box loses up to twelve points on each side in its second step. The program says how many points of each box have a value.

### First step without earlier values

The time interpolation is quadratic where the file has earlier values for the parent and linear in the first step where it has none. The text attribute `way` of the file says so.

## Results of 1 January 2027

| Test | Result |
|---|---|
| 1 | passed: 8·10⁻¹⁶ for the hole, 2·10⁻¹⁷ for flat space |
| 2 | passed: 1·10⁻¹⁶, where the added multiple itself is 0.5 |
| 3 | passed: orders 3.91 to 4.08 for the entries whose error is above rounding, and 5.0 for the dissipation |
| 4 | passed: orders 3.86 to 4.02 |
| 5 | passed: orders 3.99 to 4.05 |
| 6 | passed: the terms add up to the sum in every bit; the loop and the numpy code differ by 6·10⁻¹⁷ at most |
| 7 | passed, all sixteen checks |
| 8 | passed: order 3.97 with spacing and step halved, 4.06 with the step alone halved |
| 9 | **not passed**: orders 1.4 and 1.0 next to the edge of the child |
| 10 | passed |
| 11 | passed: orders 3.0 and 3.3 between two steps of the parent, 3.9 and 5.0 at its end |
| 12 | passed: equal in every bit, for both ways |
| 13 | passed: as derived to 1·10⁻¹⁷; the loop and the numpy code equal in every bit. With the default, the translated code is the same file as before the option was added |

One step of one box of 65 points a side took 4.1 seconds with edges filled after every stage and 5.7 seconds with twelve edge points, on one thread of a busy laptop with numba. Nine boxes make 511 steps in one step of the largest, which is 35 to 50 minutes. Without numba the time is about four times longer.

A run of nine small boxes of 41 points a side went through all its 511 steps, and every own point of boxes 1 to 8 had a value at the end.
