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
