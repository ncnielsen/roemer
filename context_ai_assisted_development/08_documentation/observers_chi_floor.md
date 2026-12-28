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

## Results

*28 December 2026, on the laptop (processor and emulated card; no card was used).*

- **(1)** Met: `what_the_observers_write_is_finite_where_chi_falls_below_zero` (about 5 s with the test beside it) passes. Before the change it fails at the output where χ < 0, for vacuum too: the constraints, E_ij and B_ij, the Killing vector's defect, the divergences, the Noether charges and
  Proca's Gauss constraint were not finite. H alone was not finite only for Proca's field; the Komar angular momentum was finite in this case before too. The tracers' metric has a small test of its own.
- **(2)** Met: the golden runs on the processor and on emulated cards, and the recorded interface, are unchanged. Of the runs with stored numbers, one is known to have χ below 10⁻⁶ (`binary_r1_cce_long`): its constraints are taken between r = 5 and 8 and its waves from r = 30 on, away from the
  punctures. It was not run again here.
- **(3)** Met: 0 values differ, the kernels being printed from the same text as the processor's list.
- **(4)** Met: 36 lines added and 26 taken away, without tests.

The surface integrals of the ADM mass and angular momentum (`adm_mass`, `adm_angular_momentum_z`) keep χ as it is: they are taken on spheres far out.

**AMD's compiler** (hipRTC of ROCm 10.2 for `gfx1201`, `kernel_programs_compile_for_amd`): all 56 programs compile, among them those of every built-in field, on one card and in blocks. That is all it shows; nothing was run on an AMD card.
