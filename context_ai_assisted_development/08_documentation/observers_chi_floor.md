# The floor of χ in what the observers write

*Plan and criteria, 28 December 2026, written before the code.* It goes on from [the floor of χ for matter](matter_chi_floor.md).

Where χ is 0 or below at a point next to a puncture, the evolution takes 10⁻⁶, but some of the numbers that are written were computed with χ as it is and could be not a number: the Noether charge of the complex scalar and the Proca field, the
divergence of E and B, the constraints, Proca's Gauss constraint, the Komar angular momentum, E_ij, B_ij and Ψ₄, and the metric of the fluid's tracers. They are to take the same floor, all through `z4c_grid::floored_chi`.

**The exception is a periodic box.** The constraints of a universe come from the same function, and there χ falls with the expansion below 10⁻⁶ without anything being wrong (its floor is 10⁻⁶/a²). A periodic box therefore keeps χ as it is.

Criteria:

- **(1)** In the small case of `solver/tests/scalar_field_beside_a_puncture.rs` every one of these numbers is finite at every output, also where χ < 0; before the change the test fails.
- **(2)** No bit changes where χ ≥ 10⁻⁶, and no stored value, golden run or recorded interface changes.
- **(3)** The emulated card gives the processor's E_ij and B_ij, 0 values differ, with χ below the floor among the data.
- **(4)** About 60 lines without tests. If it takes more, or a stored value moves, it is left for 0.18.
