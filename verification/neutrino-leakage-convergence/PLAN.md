# The hot star's leakage: does it converge, and to what? Plan and criteria (27 December 2026)

Written and committed before the program. The question comes from [`../neutrino-leakage-versions/`](../neutrino-leakage-versions/):
half the spacing doubled the star's luminosity.

**Known before this plan:** the luminosities of h = 0.6 alone and of h = 0.6 with a box of 0.3, by region; that most of the light
comes from r = 6.5 to 7; that the star's density falls there by a factor of about 3 every 0.053 (D at five radii). Not known:
any luminosity at a finer spacing or from an integration along a line.

## The star

The TOV star of LS220's cold slice (T = 0.01 MeV), central density 8 × 10¹⁴ g/cm³, Y_e of the cold slice, T = 10 MeV where
ρ > 10¹⁰ g/cm³. Metric, lapse and state as in the test `leakage_with_a_real_table`, default settings of the leakage. Units
G = c = M_sun = 1, r the isotropic radius.

## Three optical depths

1. **Along the radius:** τ(r) = ∫ κ_t ds (Ruffert, Janka & Schäfer 1996, A20) from r outwards, ds the proper length. The
   shortest way out of a sphere.
2. **Along the axes:** the paper takes, on a grid, the directions x, y, z and the smallest diffusion time (text after A21).
3. **City-block paths:** ours, the least Σ κ Δs over paths of steps between face neighbours. In a sphere whose κ falls outwards, the limit for
   zero spacing is number 2: among all paths of a given length in steps along the axes, the straight one along the axis of the largest
   |x_i| is at every length the farthest out, so κ is the least on it. For a thin layer at the surface this depth is that
   along the radius divided by max |x_i|/r: equal on the axes, √3 times it on the space diagonals, at every spacing.

So the program must not converge to number 1. The difference between 1 and 2 is a property of the method and is measured apart from the error of
the spacing.

## What is computed

- **Reference R (radius)** and **reference A (axes):** the equation dτ_j/ds = −κ_j(r, τ) integrated inwards on fine lines (κ depends on τ through the
  neutrinos' degeneracies), then L and N as integrals of α√γ Q_eff and α√γ R_eff; for A over the lines and all directions. The jump of T is a node.
  With the program's rates per state (`cell_rates`, checked before against the paper's formulas), so that only the geometry is
  compared. Error: half the steps.
- **A second program for R** in Python: its own star from the table's file, its own rates from the paper's formulas, exact Fermi integrals.
- **The program's grids:** one box around the whole star, h = 0.6, 0.3, 0.15; h = 0.075 on one octant with mirrored ghost cells (the program's
  `sweep`, `opacities` and `emission`).
- **Finer spacings,** 0.0375, 0.01875 and, if time allows, 0.0094: an own solver of the same discrete equations on the 48th part of the
  sphere that symmetry leaves.
- **Two spheres in flat space** with a given κ, by the program's `sweep`: uniform, and smooth κ = κ₀(1 − r²/R²)²; the limits 1 and 2 are closed
  formulas there.

## Criteria

1. References R and A: with half the steps every L and N changes by less than 10⁻³.
2. The second program agrees with R: L and mean energies to 2 %.
3. Smooth sphere: the largest error of τ against limit 2, over the depth at the centre, falls with an order of at least 1.8 between the two
   finest of three spacings and is below 1 % at the finest. Uniform sphere: error at most κh.
4. Both spheres: τ over the depth along the radius lies between 1 and √3 up to the error of 3, at the finest spacing.
5. Octant against full box at h = 0.15: L and N to 10⁻⁸.
6. Own solver against the program at h = 0.15 and 0.075: L and N to 1 % (it takes the metric at the cells' centres, the program the mean of the corners).
7. The star converges to A: at the finest spacing L of every species within 2 %, mean energies within 1 %; the error falls from
   each of the three finest spacings to the next.

**Reported without a criterion:** the error at every spacing against A and R, the order between neighbouring spacings, the share of L by
radius, L(A)/L(R), and the coarsest spacing within 25 %, 10 % and 5 % of A.

If 7 fails, that is reported, no repair is tried and no cause is named.

## Then the test

`leakage_with_a_real_table` gets a comment that says what it is; a new version compares the program on spacings that resolve the surface with
the axes' limit computed in the test. Its spacings and tolerance are taken from the results above, no value is stored.
