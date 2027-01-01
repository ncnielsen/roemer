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
| 9 | Parent and child: the child converges to one large box with the child's spacing everywhere | largest difference over all fields: order ≥ 2.7 with twelve edge points, ≥ 1.5 with edges filled after every stage |
| 10 | A state written to a file and read again gives the same numbers, and the files have the agreed form | equal in every bit |

The criterion of test 9 is lower for the second way because the stages of a Runge-Kutta step are not the solution at the time of the stage: they differ from it at second order in the step, so that filling them with interpolated values of the solution leaves an error of lower order next to the edge.
