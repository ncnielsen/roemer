# Stage S2: a comoving spherical shell overlapping the Cartesian grid

Plan, marks, stopping rules and predictions: `docs/plan_shells.md`, Section 6 (commit eddf45b, before the code). Code `src/shell.rs`,
runner `examples/shells.rs`, analysis `tools/shell_orders.py`, runs in `runs/`.

## Fixed after the plan, before the judged runs

- **The far error in tests without a Cartesian grid** (T1, T4) is the RMS error on the shell at or outside the radius that would be the cut
  (2.0M; 2.9M and 3.7M in the controls). The plan had not said what "outside 2.5M" means there.
- **Background derivatives** are analytic, and ∂_i(β^iP) is written as β^i∂_iP + (∂_iβ^i)P on both grids. Rounds 2a–2c differenced the product.
  So the Cartesian part differs in detail from theirs.
- **T0** uses radii above 1.8M on every grid. The first form (all but the first four layers) compared different regions on different grids, and
  gave order 2.9 for one quantity; corrected before any run was judged.
- **Trials seen before this was written:** V0 of T1, T2 and T3 on M/8, to 10M: finite, energy errors 2.3, 3.0 and 3.0 ×10⁻⁴.
