# 4. Numerical methods

**Nothing here is approved. Every change in this chapter changes results. Ask the Author for each one separately (rule
zero, `00_START_HERE.md`).**

The question of this chapter: which methods would I choose if I wrote the code again, and how much does each choice gain,
measured on this code's own equations?

## 4.1 Summary

| Subject | Today | From scratch | Measured gain | ID |
|---|---|---|---|---|
| Metric at cells and cell faces | mean of 8 corners, then mean of 2 cells: second order | fourth-order interpolation from the points | force imbalance of a star at rest 80 times smaller (WENO-Z, h = 0.5, r = 4); rates of a moving star 5 to 6 times more accurate | RW-20 |
| Outer band of a black hole in generalized harmonic form | outgoing-wave rule on every field, the stored gauge source included | the rule on the departure from the initial data | constraint 100 times smaller at t = 100 M (a = 0) | RW-21 |
| Refinement interface in time | parabola through three parent states, straight line after every box move | the Runge-Kutta scheme's own fourth-order dense output, 6 points in space | 1.2 times at the resolutions used today, 12 times at 8 times finer; first order becomes fourth where boxes move | RW-22 |
| Speed in the outgoing-wave rule of the lapse | √2 for every slicing | from the slicing | reflection of a lapse wave with harmonic slicing 17 % becomes 0.2 % | RW-23 |
| Guard for χ near a puncture with matter fields | none (raw χ) | the same floor as the geometry | NaN becomes a finite value | RW-24 |
| Outer edge of the magnetic field's potential | every component continued with a constant slope | the normal component constant: already there as `"gradient"` | the false field from gauge waves falls from a size that no finer grid reduces to rounding (MAG-1) | RW-27 |
| Lowest energy of a cell with a nuclear table | zero | minus the table's shift times the density | a star of cold matter loses 0 instead of 3.4 % of its mass in t = 5 (HYD-2) | finding |
| Initial data of moving or spinning holes | finite differences, box by box | the spectral solver that is already there | mass right to 1e-9 instead of 0.4 to 0.6 % off, at the same cost (IDA-1) | RW-27 |
| Division by the same number at every point | 220 of 269 divisions per point | multiplication by its reciprocal | up to 1.2 times faster on consumer cards (counted), 1.15 on the processor (measured) | RW-25 |
| `a*b + c` | two roundings | one, written in the source on both sides | up to 1.5 times faster again on consumer cards (counted); rounding error 9 % smaller | RW-26 |

## 4.2 The metric where the fluid needs it (RW-20)

The spacetime is known at points with fourth-order accuracy. The fluid needs it at cell centres and at cell faces.
Today the value at a centre is the mean of the 8 corners (`solver/src/hydro/fluid_cells.rs:541-598`, derivatives
too), and the value at a face is the mean of two such cells (`Valencia::mean`, `solver/src/hydro/fluid3d.rs:792-806`).
Both errors are of second order and always have the same sign for a potential well, so they act like a small systematic
force.

The hydro reviewer exchanged only this part and measured the force that is left over in a star at rest (Γ = 2, K = 100,
ρ_c = 1.28·10⁻³), relative to its weight:

| Force left over / weight, r = 4 | h = 1 | 0.5 | 0.25 | 0.125 |
|---|---|---|---|---|
| WENO-Z, as it is | 2.5e-2 | 6.3e-3 | 1.6e-3 | 3.9e-4 |
| WENO-Z, exact metric at cells and faces | 6.7e-4 | 1.9e-4 | 4.8e-5 | 1.2e-5 |
| WENO-Z, fourth-order interpolation to cells and faces | 1.1e-3 | **7.6e-5** | 4.1e-5 | 1.2e-5 |
| MC, as it is | 4.4e-2 | 1.07e-2 | 2.7e-3 | 6.7e-4 |
| MC, exact metric at cells and faces | 1.8e-2 | 4.2e-3 | 1.1e-3 | 2.7e-4 |

(Sizes; the sign of the second and third row is negative at some spacings. A star that moves with 0.3 of the speed of light, h = 0.5: the error of the rates falls from
7.9e-3 to 1.3e-3 for the density, from 5.4e-3 to 1.0e-3 for the momentum.)

What follows from it:

- With WENO-Z, nearly the whole error of the star at rest at these resolutions is this interpolation, not the
  reconstruction. The fifth-order scheme pays for accuracy that the metric throws away.
- Repair **both** places together. The two errors have opposite signs; correcting the faces alone makes the balance worse.
- **Refined boxes are the bad case, and one level is not.** On a single level the cells sit on the grid points, so only the second
  average exists. On refined boxes, which every merger uses, both exist. The lead measured both with a separate program that takes the
  force apart (its assembly gives the bits of `CellFluid::rhs`; `evidence/lead/star_faces/`), WENO-Z, root mean square of the force left
  over 400 points between r = 0.6 and 6.5, relative to the weight:

  | | h = 0.5 | 0.25 | 0.125 | against today |
  |---|---|---|---|---|
  | boxes, today | 5.7e-3 | 1.42e-3 | 3.5e-4 | 1 |
  | boxes, the project's option: four cells at the faces, taken from cells that are averages already | 6.0e-3 | 1.49e-3 | 3.7e-4 | **1.05, worse** |
  | boxes, fourth order from the points, faces only | 7.0e-3 | 1.74e-3 | 4.3e-4 | 1.23, worse |
  | boxes, fourth order from the points, cells only | 1.7e-3 | 4.3e-4 | 1.1e-4 | 0.30 |
  | **boxes, fourth order from the points at both (RW-20)** | **5.0e-4** | **1.3e-4** | **3.3e-5** | **0.09** |
  | one level, today | 9.2e-4 | 2.3e-4 | 5.7e-5 | 1 |
  | one level, the project's option | 5.4e-4 | 1.3e-4 | 3.3e-5 | 0.58 |
  | the exact metric | 5.4e-4 | 1.3e-4 | 3.3e-5 | |

  So a star on boxes starts with a force error that is 6 times that of the same star on one level. With MC every way lies within 0.89 to
  1.04 of today's: there the reconstruction is the error.
- **The long test that the project is running for its option (D104: WENO-Z with four cells, star at rest) uses the one-level fluid.** Its
  result, good or bad, says nothing about runs with boxes. The option itself (branch `feat/star-balance-0.16`, not on main) acts on
  boxes too, on the processor.
- It converges away at second order, so it is not wrong physics.
- Over a few periods the mean shift of the central density of a star at rest (fixed spacetime, two time windows) shrinks by 5 to 17 times:

  | | as it is | fourth-order metric at cells and faces |
  |---|---|---|
  | WENO-Z with HLLC, h = 0.5, t = 0 to 100 / 100 to 200 | -5.3e-3 / -7.4e-3 | -3e-4 / -1.6e-3 |
  | WENO-Z with HLLC, h = 1, t = 0 to 50 / 50 to 100 | -2.4e-2 / -1.8e-2 | -2.4e-3 / -2.2e-3 |
  | MC with HLLE, h = 1, the same times | -3.1e-2 / -3.7e-2 | -1.2e-2 / -2.3e-2 |
- The metric at the cell matters more than the one at the face, because it enters the forces.
- Cost on the processor: 0.81 microseconds per cell for the cells (now 0.44) and 0.94 for the faces (now nothing), beside 1.4 for WENO-Z with HLLC and 0.61 for MC with HLLE.
- It is not a drag on a moving star, so it does not explain the failed merger time by itself.

From scratch I would keep points for the spacetime and cells for the fluid. The other choice, everything at cell centres, makes the
join simpler, but restriction and prolongation of the spacetime become interpolations instead of copies, and every
vacuum result changes. With fourth-order interpolation between the two the measured gain of a common grid is
gone. The stress-energy on its way back to the points (mean of 8 cells) belongs to the same change.

## 4.3 The interface between levels (RW-22)

The mesh reviewer let a pulse leave a refined box and measured what stays behind (own driver with this code's stencils,
dissipation 0.1, Courant number 0.25; w is the pulse's width, H the parent's spacing):

| Band filled by | w/H = 4 | 8 | 16 | 32 | order at the end |
|---|---|---|---|---|---|
| parabola in time, 4 points (today) | 2.4e-4 | 1.5e-5 | 2.0e-6 | 3.7e-7 | 2.4 |
| the same, history lost every 16 parent steps (moving boxes) | 2.3e-4 | 2.3e-5 | 1.3e-5 | 6.0e-6 | 1.1 |
| dense output of the parent's step, 6 points | 2.0e-4 | 8.4e-6 | 4.9e-7 | 3.0e-8 | 4.0 |
| error of the coarse grid itself, for scale | 5.5e-3 | 3.7e-4 | 2.3e-5 | 1.5e-6 | 4.0 |

**This is also a negative result, and an important one.** The 24 December science review (cause (c), S-4) suspected the interface as a
main cause of failed checks. At the resolutions of today's runs (w/H of 1.5 to 4.5) the interface's error is 20 times below the
coarse grid's own error, and a better interface gains a factor of 1.2. It is worth changing for other reasons:

- moving boxes drop their history today, and the interface then converges at first order;
- the older parent state disappears: less memory, less to save in a checkpoint, no special case after a box move, a merge,
  a regrid or a branch;
- only the parent points that a band reads have to be kept, not whole boxes.

The scheme is published: McCorquodale and Colella 2011; [Mongwane 2015](https://arxiv.org/abs/1504.07609);
[the same with fewer ghost points, 2025](https://arxiv.org/abs/2503.09629). With k₁…k₄ the slopes of the parent's step and c the
fraction of it: u(c) = u₀ + Δt (b₁k₁ + b₂k₂ + b₃k₃ + b₄k₄), b₁ = c − 3c²/2 + 2c³/3, b₂ = b₃ = c² − 2c³/3, b₄ = −c²/2 + 2c³/3.
Do not take it from another code (D72, D101): the formulas above are enough.

## 4.4 The outer band of generalized harmonic runs (RW-21)

The outer band applies one rule to every field: an outgoing wave that falls like 1/r. The metric of a hole without spin in
Kerr-Schild coordinates happens to have that form, but its gauge source falls like 1/r², and with spin the metric has such parts too. The band
therefore moves fields that should rest, and the kink next to it is a permanent source of constraint violation.

I repeated it with the guide's own run file (one level, h = 0.4, faces at 6.4 M, hole of mass 1 at rest), changing one key:

| t | constraint, `radiative` (default) | constraint, `fixed` | horizon mass, `radiative` | horizon mass, `fixed` |
|---|---|---|---|---|
| 0 | 1.3e-4 | 1.3e-4 | 0.9994 | 0.9994 |
| 5 | 8.5e-4 | 1.3e-4 | 0.9984 | 0.9995 |
| 10 | 1.6e-3 | 1.2e-4 | 0.9906 | 0.9994 |
| 15 | 2.0e-3 | 1.2e-4 | 0.9775 | 0.9993 |

A reviewer's longer runs: at t = 100 M the constraint is 4.4e-2 against 3.6e-4 and the metric's error 0.70 against 4.9e-4; with spin 0.7 the same.
It converges at about first order, and constraint damping makes it worse.

Repair in two steps: `fixed` as the default for a hole at rest (exact, no kernel changes), then the rule applied to the difference from
the initial data, ∂ₜu = R(u) − R(u₀), with R(u₀) stored once for the points of the band. A trial of the second step keeps the constraint at 4.4e-4 at t = 100 M and
the mass at 0.9990 at t = 50 M, where today's rule leaves 0.896. Later, conditions that respect the constraints.

## 4.5 Small corrections with a clear cause

- **RW-23, speed of the lapse at the boundary.** `solver/src/spacetime/z4c_grid.rs:914` uses the square root of 2 for every slicing. With harmonic
  slicing the right speed is 1. Repeated: 17.0 % of an outgoing lapse wave comes back, with the right speed 0.17 %. On the code's own grid the echo at the
  centre is 0.036 of the first pulse against 0.004.
- **RW-23, frozen gauge.** Dissipation and the boundary act on a "frozen" lapse and shift; the rates should be zero after all terms.
- **RW-24, floor of the conformal factor.** One point with χ = 0 or below gives finite rates in vacuum and NaN with a Maxwell, scalar or Proca field (repeated).
- **SPT-6, for the guide only.** The conformal connection is zero on the two outer layers after `fill_from_adm`. Filling them was tried: with the outer condition that runs use, the filled run is mostly the worse one from 1.2 M on. Not worth new digests.
- **RW-27, defaults.** Three better ways are in the code and are not what a user gets without asking: `a_outer = "gradient"` (MAG-1), the spectral solver for moving or spinning holes (IDA-1), the formula in `roemer waves` (ANA-5). For the first the reason is algebra: with the normal
  component of the potential constant beyond the edge and the others linear, all components belong to one function, so a gauge wave carries no field across the edge, whatever its shape.

## 4.6 Choices I would keep

- Berger-Oliger substeps with factor 2, points for the spacetime, cells for the fluid, a staggered vector potential for the
  magnetic field.
- Fourth-order differences with Kreiss-Oliger dissipation. Sixth order is an option for later: with the generated
  kernels of 3.3 it is a change of one table.
- RK4 for the spacetime. The fluid's three-stage third-order scheme and the exchange between fluid and spacetime within each stage, in both directions. The ghost cells of the fluid at the edges
  of levels are linear in time, so second order; a cubic through both ends and their rates costs one more stored rate and can wait until something shows that it matters.
- Results that do not depend on threads, cards or a restart. This is the property that makes every other improvement
  testable, and few codes have it.
