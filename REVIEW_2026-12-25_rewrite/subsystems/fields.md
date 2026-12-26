# Matter fields (FLD): scalar, complex scalar, Maxwell, Proca, superradiance, boson and Proca stars

> **Nothing here is approved.** Ask the Author before you change anything because of this page (rule zero, `../00_START_HERE.md`).
> This is the full report of one review pass. Where it differs from `../02_findings.md`, that file is right: it holds the state after the second look.
> Paths: `<REPO>` = a checkout of 0.15.0 (tag `v0.15.0`; the review was made on the commit before it, with the same program code). "Main" in this report means 0.14.0.
> `evidence/` = the folder beside `subsystems/`. Severities here are the reviewer's own.
>
> **Later note of the lead reviewer:** FLD-3 is repaired on `main`. In FLD-7 the reflection at omega = 1.5 mu is 0.15, not 0.17. The part on tests was not finished.

Commit 343083a0. The IDs keep the numbers of the working version, so they are not in order; the findings are ordered by severity.
Probes: `evidence/fields/` in the reviewers' scratch folder. `ref.py` + `probe1` (arguments `ref.txt`, `b`, `x`, `m`, `long`, `s1`, `s2`, `p`, `k`, `u`,
`follow`, `cost`), `probe2` (kernels emulated on the processor), `mut` (a private copy of the solver with 35 switchable wrong terms).

**In short:** every equation is right; I found no wrong sign or factor in any field. What is wrong lies around the equations: the place a
user's model is given, stars that are accepted although they are none, boxes that do not follow Proca stars, and a time step that nobody
compares with the field's mass.

## Read

- **In full:** `solver/src/fields/{mod,complex_scalar,maxwell,proca,superradiance,superradiance_layout,superradiance_tests}.rs`,
  `solver/src/fields/proca/{star,tests}.rs`, `solver/src/spacetime/matter.rs`, `solver/src/initial_data/{boson_star,einstein_maxwell}.rs`,
  `solver/src/initial_data/boson_star/tests.rs`, `gpu/src/{proca,complex_scalar,superradiance}.rs`, `gpu/src/superradiance.cu`,
  `gpu/src/proca/tests.rs`, `gpu/src/complex_scalar/{tests,far_metric_tests}.rs`, `gpu/examples/superradiance.rs`;
  guide pages `boson-stars.md`, `proca-stars.md`, `matter.md`, `conventions.md`.
- **In part:** `gpu/src/z4c.cu` 556-845 (Maxwell, matter interface, boundary), `solver/src/spacetime/z4c_grid.rs` 805-930 (coupling),
  `solver/src/spacetime/boundary.rs` 99-205, `solver/src/spacetime/z4c.rs` (matter terms), `solver/src/run/runner.rs` 190-262,
  `solver/src/run/systems/vacuum_tree.rs` (tracking), `solver/src/run/registry/builtin.rs` 218-290, `solver/tests/maxwell_cleaning.rs`, `gpu/src/lib.rs` 738-811.
- **Not read:** the rest of `gpu/src/lib.rs`, the generalized harmonic grid under the superradiance field, `cosmology/` (so nothing here on
  scalar-induced waves), `solver/examples/proca_symbol.rs` and `superradiance_*.rs`.

## Findings

### FLD-1. `MatterPoint::x` is the box's own coordinate, not the place in space
- **Severity:** medium. **Evidence:** RUN (`probe1 x`).
- **Where:** `solver/src/spacetime/matter.rs:36-37` ("Coordinates of the point"), `solver/src/spacetime/z4c_grid.rs:448,853`,
  `gpu/src/z4c.cu:736-739`; offered to users without a warning in `docs/guide/src/matter.md:31,79`. On main too (z4c_grid.rs:784, z4c.cu:704).
- **What happens:** coarse box around the origin, fine box around (6, 0, 0); a model with a lamp exp(-|x - x0|^2) at x0 = (6, 0, 0).
  Expected in the fine box at x = 6.00 and 7.00: 1.0000 and 0.3679. Actual: 0.0000 and 0.0000, because the model is given x = 0.00 and 1.00.
  The coarse box is right, so the fine box overwrites a right value with a wrong one. On a periodic grid made by hand x counts from the
  corner, in a periodic tree from the middle.
- **Why it matters:** any model with a fixed source, an outer absorbing layer or a background is silently wrong in every box off the origin,
  thus in every run with chains. No built-in field reads x, so no published number is touched.
- **Proposed change:** give the grid the origin of its box and hand out origin + coordinate, on the card as three more kernel arguments.
  No built-in result and no digest changes; no cost. Effort M (every launch path, several cards included). Until then: say so in the guide (S).

### FLD-3. The star solvers return stars that are no solution, or not the star asked for, without an error; one integral would tell
- **Severity:** medium. **Evidence:** RUN (`probe1 s1`, `s2`, `k`, `u`). Measure: the Komar mass, the integral of alpha (rho + S), equals the ADM
  mass M for a static solution and for nothing else.
- **Where:** `solver/src/fields/proca/star.rs:185-219` (search by central potential), `:381-418` (by frequency, returns the best star without looking at
  its omega), `:791` (accepts 0.8 to 1); `solver/src/initial_data/boson_star.rs:167-203` (attaches the decaying tail wherever double precision ends). Same on main (star.rs:781).
- **What happens:**

  | Input | Expected | Returned |
  |---|---|---|
  | Proca `frequency` = 0.801 or 0.81 | an error, or that omega | omega = 0.90123, a star of another mass, accepted |
  | Proca `central_potential` = 7.4834 | omega 0.89158 (from half the step `dr`) | omega 0.06312, Komar/ADM - 1 = -0.53 |
  | solitonic sigma0 = 0.1, A = 0.08, 0.1, 0.12 | Komar/ADM - 1 = 0 | -8e-2, -3e-2, -3e-2 |
  | solitonic sigma0 = 0.08, A = 0.07, 0.09 | 0 | +0.34, +0.22 |
  | self-interacting lambda = 2500, A = 0.03 | 0 | -1.7e-4 |

  The Proca search depends on the last digits: 7.48337 with the same `dr` gives the true star. In the wrong solitonic stars the field is still 62 to 89 %
  of its central value where the tail is attached.
- **Inside the documented right range:** 40 boson stars drawn at random (three potentials) and 4 Proca stars below 0.2: none refused, none wrong. With the
  integral taken on the solver's own profile true stars give 1e-11 to 2e-9; the edge of the range, sigma0 = 0.12 with A = 1.2 sigma0, gives -4e-5.
- **Why it matters:** the guide names these stars (`boson-stars.md:59-75`, `proca-stars.md:61-65`) and asks the user to compare two values of `dr`. A user who
  does not read that page evolves initial data that violate the constraints, and gets a result.
- **Proposed change:** compute the integral after every solve (0.3 to 2.4 % of the solver's time); refuse above 1e-3, say the number above 1e-6;
  in the search by frequency refuse if omega differs from the one asked by more than 1e-6. Right stars keep their bits; no digest changes. Effort S.

### FLD-5. Boxes in chains do not follow Proca stars, and nothing says so
- **Severity:** medium. **Evidence:** RUN (`probe1 follow`).
- **Where:** `solver/src/run/systems/vacuum_tree.rs:693-698,704-707`: the stars are tracked only if the initial data have a `tracking_density`; boson stars have
  one (`solver/src/initial_data/boson_star.rs:742`), Proca stars take the default `None` (`solver/src/run/registry/mod.rs:183`). The layout builds the chains
  for them all the same (`solver/src/run/runner.rs:194-201,232-238`). Same on main (vacuum_tree.rs:656).
- **What happens:** a run file with `[grid.chains]`, one Proca star (Phi_c = 0.12, speed 0.5, from x = -2) and the observer `track`. Expected: the finest
  box follows, or an error. Actual: accepted, `warnings()` empty, no line in the log; the finest box stands at x = -2.00 at t = 0, 6 and 12; the series
  `track` holds the column t and nothing else. (not finished)
- **Why it matters:** the head-on run of boson stars of 21 December lost its fine boxes in this way; the mending covered boson stars only. The guide lists it as an
  open item for Proca stars, the program does not say it. An initial-data kind of an extension without a density falls into the same hole.
- **Proposed change:** a density for Proca stars (|Phi|^2, three lines) with a test like the boson star's; and an error when chains or `track` are asked for and there
  is nothing to track. Changes only runs with chains of Proca stars. Effort S.

### FLD-2. Nothing compares the field's mass, or the damping of the Proca field's Gauss law, with the coarse time step
- **Severity:** medium. **Evidence:** RUN (`probe1 m`, `long`, `k`).
- **Where:** `solver/src/run/runfile.rs:2008-2016` refuses eta dt > 2 for the gauge; `:800-815` warns for kappa1 of the spacetime. Neither knows the matter. Same on
  main (runfile.rs:1862).
- **What happens:** the field oscillates with at least mu = 1, and RK4 is stable up to mu dt = 2.83. Flat space, frozen metric, factor per step of the largest value:
  0.971 at mu dt = 1.4 (the coarsest step of the committed head-on file: the field loses 3 % per step there), 1.13 at 2.88, 1.53 at 3.0, not finite at 3.5.
  A boson-star file with spacing 12 (dt = 3) is refused with "keep eta dt <= 2 (eta <= 0.667 here)". With eta = 0.6, as the message asks, it is accepted without a
  warning; |phi| outside the second level then climbs to 5.4e-3, a tenth of the star's central amplitude, against 1e-5 with spacing 8. The run does not fail.
  Proca `kappa = 50` at spacing 1.2 (kappa dt = 15) is accepted without a warning and is infinite after 8 steps on flat space.
- **Why it matters:** no file in the repository is beyond the limit (largest spacing 5.6). The program's own hint leads there, and so does moving the boundary out by
  adding coarse levels.
- **Proposed change:** let each matter model state its fastest rates (mu, kappa) and hold them against the coarsest step where eta is checked, with the same limit 2. No
  result changes; some files are refused that were accepted. Effort S.

### FLD-8. (not finished)

### FLD-6. `verify_matter` compares a periodic grid with radiative kernels and calls right kernels wrong
- **Severity:** low. **Evidence:** RUN (`probe2`): the built-in scalar field, 16 points per side, difference 0.0 on a radiative grid, 1.0e-2 on a periodic one where the
  largest value itself is 1.4e-3.
- **Where:** `gpu/src/lib.rs:749-762`; the sister entry `for_grid_with` refuses periodic grids (`:800-806,1011`). Same on main (lib.rs:672).
- **What happens / why it matters:** the guide tells users to test their own kernels with this function; with a periodic test state it blames their kernels.
- **Proposed change:** the same refusal, one line. No result changes. Effort S.

### FLD-4. The constraints of the first-order forms (Psi = grad phi, b = curl a, plain Maxwell's div E and div B) are neither damped nor measured
- **Severity:** low. **Evidence:** RUN (`probe1 b`, `k`). Flat space: a violating wave keeps its amplitude to all printed digits over t = 10.
  Star runs, t = 0 to 12, finest level: boson star rms(Psi - grad phi)/rms(Psi) 2.9e-3 at the start, 2.8e-3 to 4.7e-3 later; Proca star rms(b - curl a)/rms(E)
  8.5e-4, then 1.0e-3 to 1.2e-3; Gauss's law 2.3e-5, then 3e-6 to 1.2e-5. These are truncation errors and they do not grow.
- **Where:** `solver/src/spacetime/matter.rs:75-90` (the interface knows no constraints), `solver/src/run/registry/builtin.rs:268-290` (`noether` writes t, charge, amplitude). Same on main.
- **Why it matters:** in a collision nobody would see it if they did grow. Not tested here.
- **Proposed change:** one method "constraints of the field" in the interface and one column per constraint in the series of the constraints. Adds columns, changes no
  number. Effort M. In a rewrite: no auxiliary fields at all (see the rewrite notes).

### FLD-7. Massive waves are reflected at the outer boundary
- **Severity:** low. **Evidence:** READ, with a derivation: every field uses the default far condition, value 0 and speed 1 (`matter.rs:78-83`). A wave with frequency omega and
  wave number k = sqrt(omega^2 - mu^2) comes back with amplitude (omega - k)/(omega + k): 0.53 at omega = 1.05 mu, 0.17 at omega = 1.5 mu.
- **Why it matters:** only for scalar or vector radiation that has time to return; such waves are slow, and the committed runs end before that. Same on main.
- **Proposed change:** state it in the guide (S). In a rewrite let the model give its own right-hand side at the boundary.

### FLD-9. Small things
- `velocity`, `phase` or `position` = `nan` or `inf`: accepted by the parser; the run stops with "non-finite state at t = 0", which names neither the star nor the key (RUN,
  `probe1 p`, `u`). `kappa = nan` is refused properly: the same form of comparison would do for the others. Effort S.
- `EmConstraints::relative_to` (`maxwell.rs:179-182`) divides by the largest E only: infinite for a purely magnetic field without any divergence (RUN). Used by one test only. Effort S.
- The guide's table (`boson-stars.md:72`) says lambda = 2500, A = 0.07 gives a star with a mass wrong by 2 %; the solver now refuses it ("no bound state") (RUN).

## Checked and found right

- **RUN, independent derivation:** every right-hand side and every stress-energy (rho, S_i, S_ij, S) of the real scalar, the complex scalar with its three potentials, Maxwell,
  Maxwell with cleaning and Proca. Reference: six random spacetimes (random lapse, shift and metric, all depending on time) with random fields; the normal vector, K = -div n,
  F = dA, T_ab, the wave operator and div F from their four-dimensional definitions with 50 digits. Largest difference 4e-16 with values of order 1. Control: 27 versions with one
  wrong term each are all seen.
- **RUN, against the exact solution:** the sign and rate of the damping. A violation of Gauss's law follows the telegraph equation to all five printed digits for Proca
  (mu = 0.8, kappa = 1) and for Maxwell with cleaning (div E and div B, kappa = 1).
- **RUN:** very large amplitudes (boson 3 to 3000, Proca 1000 and 10000) end in an error, not in a panic.
- **READ, derived by hand:** the coupling of the stress-energy to the Z4c and CCZ4 equations; the star equations; the Einstein-Maxwell initial data; energy and angular momentum of the
  superradiance runs; the weights of the charge integral over nested boxes.
- **READ, line by line:** the kernels of the complex scalar, Proca, Maxwell and the superradiance background repeat the Rust in the same order of operations.

## Tests: what they would not catch

(not finished)

## Rewrite notes

- **A field should be one file.** Today a field consists of its equations in Rust, the same equations again as kernel text, its initial data, and entries in other files.
  The complex scalar is named, outside its own files, tests and comments, in `solver/src/fields/mod.rs:5`, `solver/src/initial_data/mod.rs:9`, `solver/src/lib.rs:120`,
  `solver/src/run/registry/builtin.rs:222-229,243-248,259-262,280`, `solver/src/run/runfile/checks.rs:85,88`, `solver/src/run/runfile/no_effect.rs:44`, `gpu/src/lib.rs:66,773`,
  `python/src/lib.rs:477`, `python/python/numerical_relativity/__init__.py:215`: nine files.
- **What the one file must state:** names of the fields; right-hand side; stress-energy; constraints (FLD-4); value and right-hand side far away (FLD-7); fastest rates (FLD-2); density for
  tracking (FLD-5) and for the charge; keys of the run file. Everything else (registry, observer `noether` with its `proca: bool`, the card's table of models found by type, the checks) follows from it.
- **Lines:** (not finished)
- **Hand the model a finished geometry:** inverse metric, sqrt(gamma), its gradient, the Christoffel symbols and the true place x. Each model now computes them for itself: `sf_inverse`, `cs_inverse`,
  `inv3`, `det6` in Rust and `sinv`, `cinv`, `pinv` in kernels. With them in hand the equations of a scalar are about fifteen lines (my estimate).
- **One text for both devices.** The kernels already compile for the processor in the tests that emulate the card. One text of the equations, compiled for both without fused multiply-add, would make "equal to the
  last bit" a property of the build instead of a thing to test for each field. `ref.py` can then test that one text.
- **No auxiliary fields.** Psi and b exist only because the interface passes first derivatives. The core already takes second derivatives of the metric. With second derivatives of the fields the complex scalar needs 4 fields
  for 10 and Proca 16 for 22: 26 values per point for 32, 38 for 44, and FLD-4 disappears. This changes results and digests.
- **Keep:** the damped Gauss law, the potentials as an enum with value and derivative in one call, the bounded search with a refusal, and a stress-energy that is a pure function of a point.

## Performance

Ratios within one process, one thread, right-hand side of a 24^3 grid per point (RUN, `probe1 cost`):

| Matter | Fields | Cost against vacuum | of which the model's own two calls |
|---|---|---|---|
| real scalar | 5 | 1.11 | 0.009 |
| Maxwell | 6 | 1.09 | 0.010 |
| Maxwell with cleaning | 8 | 1.16 | 0.013 |
| complex scalar | 10 | 1.16 | 0.013 |
| Proca | 22 | 1.36 | 0.034 |

- The call through the interface and the metric inverted twice cost nothing that matters; the cost of a field is the derivatives and the dissipation of its components, thus their number.
- A Proca star by `frequency` costs 61 times one by `central_potential`: a scan and a bisection over whole solves. A secant search would need a few. Effort S; changes the last bits of the star.

## Not checked, open questions

- Collisions, collapse with a field, and the constraints there. Fields on real cards (only the emulated kernels were run). Rotating or charged holes with fields: the code has no such data.
- The published growth rate of the superradiant mode was not run again. The Komar test was not compared with the relaxation solver mentioned in the guide.
