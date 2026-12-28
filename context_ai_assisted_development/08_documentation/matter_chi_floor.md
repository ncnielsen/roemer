# The floor of χ for matter

*Plan and criteria, 28 December 2026, 11:35, written before the code.*

## What was found

Next to a puncture χ can fall to 0 or below between the points of the grid. The spacetime's equations then take 10⁻⁶ (`CHI_FLOOR`). A matter model was given χ as it is, so that γ_ij = γ̃_ij/χ had a negative determinant and √γ was not a number. From there
the whole box follows within some steps. Measured with `solver/tests/scalar_field_beside_a_puncture.rs`, the field being 0 (and 10⁻³ for the scalar and the complex scalar field and the example; for Maxwell's and Proca's field 10⁻³ is measured with the repair only):

- One box of 49³ points, spacing 1/3, a hole of mass 1 at (0.05, 0.03, 0.02), Δt = 1/12: in step 2, stage 2, χ = −1.491·10⁻⁵ at the origin, and there the first rates that are not numbers: for Maxwell's field E, B and Γ̃, for the scalar and the complex scalar
  field Π, for Proca's field Φ, E, Z and K̂, Ã, Θ. Vacuum and the guide's example of an extension stay finite. Version 0.16.1 does the same, with the same χ.
- Three nested boxes of 25³ points, to t = 4, with 10 cells per mass and the hole (0.15, 0.09, 0.06) or (0.3, 0.2, 0.4) cells off a point, and with 16 cells and the hole (0.5, 0.5, 0.5) or (0.15, 0.09, 0.06) cells off: not finite between t = 0.06 and 0.4, with Maxwell's and the complex
  scalar field. With 10 cells and the hole half a cell off along each axis: finite.

## What is to change

Matter is given the χ that the spacetime takes, max(χ, 10⁻⁶), in γ_ij and ∂_kγ_ij: every built-in field, the models of extensions, on the processor and in the kernels of cards, printed and written by hand. A cosmological run gives its own floor to both already.
A star's fluid has the same floor of its own (`z4c_grid::floored_chi`) and is left alone.

## Criteria

- **(a)** The small case and the five cases at 10 and 16 cells per mass stay finite to t = 4, for Maxwell's field with and without cleaning, the scalar, the complex scalar and the Proca field. With the field 0 the spacetime is the one of vacuum, bit for bit.
- **(b)** The emulated card gives the processor's values: 0 differ, printed and by hand, with χ below the floor among the data.
- **(c)** Every golden run and stored value is unchanged. If one changes, the work stops there and the size is reported.
- **(d)** Where 0 < χ < 10⁻⁶ the results of a run with a field change. It is said in which existing runs that happens.

## Results

*28 December 2026, on the laptop (processor and emulated card; no card was used).*

- **(a)** Passed. The small case (48 steps, amplitude 0 and 10⁻³) and the five cases at 10 and 16 cells per mass (amplitude 0) are finite to t = 4 for the five fields and the guide's example of an extension. In the five cases, amplitude 0, 0 values of the spacetime differ
  from vacuum's; the regression test shows the same for four steps on 25³ points. χ was as low as −1.08·10⁻³ after a step.
- **(b)** Passed: 0 values differ. Between processor and emulated card: every built-in model with its printed and its by-hand kernels, the models of extensions, one card, in pieces, in slabs, in blocks on 1, 2 and 4 cards, periodic boxes and the universe. In the data of
  `printed_equations_tests.rs` χ is negative, 0 or below 10⁻⁹ at about 3 of 20 points.
- **(c)** Passed: nothing changed. The golden runs on the processor and on one and several emulated cards, the interface as recorded, and the tests of the fields, the matter models and the stars. Nothing was recorded anew. The full suite is not part of this.
- **(d)** Three kept run logs report χ below 10⁻⁶: `binary_r1_cce_long`, `known_time_r1` and `c2_horizon`. All three are vacuum, so they do not change. No kept log of a run with one of these fields reports it. But the runs of boson stars kept here are
  of 0.14, which did not report it yet. One of them forms a black hole (`benchmarks/runs/boson_stars/results_m11_0.14`): it ran to t = 400, and whether χ was between 0 and 10⁻⁶ at some point there is not known.
  The collapse of an unstable boson star (`solver/tests/boson_star_collapse_chi.rs`, 4 and 8 cells per mass, to t = 60) does not come near: χ stays above 1.2·10⁻³ and 2.0·10⁻⁴.

The regression test `a_field_stays_finite_where_chi_falls_below_zero` takes 5 s. On the code before it fails at its first field (Maxwell's, amplitude 0).

## Left as it is

The numbers an observer writes, not the evolution, still use χ as it is, so for one output they can be not a number when χ is 0 or below at a point: the Noether charge of the complex scalar and of the Proca field, and the constraints when
the point lies in the region they are taken over. Seen in the small case at one step of six.
