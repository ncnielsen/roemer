# Analysis

> **Nothing here is approved.** Ask the Author before you change anything because of this page (rule zero, `../00_START_HERE.md`).
> This is the full report of one review pass. Where it differs from `../02_findings.md`, that file is right: it holds the state after the second look.
> Paths: `<REPO>` = a checkout of 0.15.0 (tag `v0.15.0`; the review was made on the commit before it, with the same program code). "Main" in this report means 0.14.0.
> `evidence/` = the folder beside `subsystems/`. Severities here are the reviewer's own.

Area: horizons, wave extraction, charges, constraint norms, fields for ParaView, and the observers that call them. Commit `343083a0`. Finding prefix ANA.
Evidence words: RUN (a program was run), MEASURED (a time or a size), READ (code read only). My programs are in `evidence/analysis/`: `probe2/src/main.rs` (one word on its command line chooses the check;
output in `<word>.txt`, second runs in `<word>_2.txt`), `probe1/src/main.rs` (strong field, two close holes), `ylm.py`, `py_check.py`, `mass_scan.py`, `vtk_check.py` (needs the Python package `vtk`), and `mutate.py` with `mut_run2.sh` (wrong versions of the code against the project's own tests).
"Main" means `origin/main`. Of the open branches only `fix/waves-hypot-0.16` touches this area (how the size of a mode is computed); it treats none of the findings.

## Read

In full: `solver/src/analysis/` (`mod.rs`, `psi4.rs`, `sphere.rs`, `waveforms.rs`, `horizon.rs`, `fields_output.rs`, `radiation.rs`, `flux.rs`, `fields_output_matter_tests.rs`),
`solver/src/run/observer.rs`, `solver/src/run/registry/builtin.rs`, `solver/src/run/systems/vacuum_tree.rs`, `solver/src/spacetime/adm_far.rs`,
`python/python/numerical_relativity/__init__.py`.
In part: `solver/src/spacetime/z4c_grid.rs` (1-770 and 925-1412), `solver/src/run/runner.rs` (the `waves` observer), `solver/src/run/runner/reach.rs` (1-130), `solver/src/run/drive.rs` (where the output is written),
the horizon arms of `fluid_tree.rs`, `point_star.rs` and `spacetime/gh/run.rs`, `roemer/src/cli.rs` (`waves`), `python/src/lib.rs` (`waves`), the guide where it speaks of this area, the three earlier reviews.
Not read: the other observers of the fluid systems, `solver/src/cce/`.

## Findings

ANA-1 to ANA-4 were entered by the lead; what my runs add to them:
- **ANA-1** (sign of the strain): RUN. For an exact outgoing wave `strain()` equals -(h+ - i hx) to 6.7e-3, the finite-radius error at r = 400, and differs from +(h+ - i hx) by twice the wave (`wave.txt`). Size and phase are right, only the sign is not as
  `waveforms.rs:21`, `:175-178` and `docs/guide/src/python.md:111-112` say; `docs/guide/src/null-infinity.md:75-77` has it right. Main: yes. A user who joins the strain of `roemer waves` to that of `roemer cce` gets two waves of opposite sign.
- **ANA-2** (inner common surface): RUN (`probe1`, `bl_find.txt`; 65 points a side, spacing 0.05, l_max 6). Two holes 0.70 M apart: `find_common_horizon` gives the inner surface (M_irr 1.0022), while the flow of `find_horizon` from a sphere of radius 0.7 or 1.0 gives the outer one (0.99265; the lead's
  independent value is 0.99272), in the same time (2.6 s and 2.8 s against 2.6 s). The comment at `horizon.rs:1229-1230` gives the cost of failed searches as the reason against the flow; without a common horizon (0.80, 0.90 and 1.10 M apart) `find_common_horizon` took 19, 25 and 17 s,
  `find_horizon` from radius 1.0 took 28, 10 and 1 s and from 0.7 10, 8 and 2 s (loaded machine, single runs). The code's own `max_expansion` is 0.69 on the inner surface and 0.035 on the outer one, so the limit of 1.0 lets both pass. So the cure is at hand: search with the flow from outside, or confirm a new common surface that way. Main: yes (`horizon.rs:1247`).
- **ANA-3** (no test of the expansion in `find_horizon`): RUN, not reproduced as a wrong number. With the holes 0.80, 0.90 and 1.10 M apart there is no common horizon, and `find_horizon` returned none from both starting spheres (six searches). Severity low. Main: yes.
- **ANA-4** (`resample_even`): nothing to add. Main: yes (`waveforms.rs:83`).

### ANA-5. The extrapolation to infinity can be wrong by a quarter, or tenfold, and no note says so
- Severity: medium. Evidence: RUN (`mass_scan.py`). Where: `solver/src/analysis/waveforms.rs:441-500` (`analyse_s`), `:121` (`extrapolate`). Main: yes (there are no notes at all there).
- What happens: the polynomial in 1/R joins the spheres at equal retarded time, which is computed from the mass the user gives. If the wave fronts do not line up, the errors are multiplied by the polynomial's weights
  (2, -9 and 8 for radii 50, 75 and 100). Input: an exact wave of frequency 1 in flat space, spheres at 15, 30 and 60, order 2. Expected energy 1:

  | mass given (right: 0) | extrapolated | recorded on the spheres | by the formula from each sphere | notes |
  |---|---|---|---|---|
  | 0 | 1.000 | 0.989, 0.997, 0.999 | 1.000, 1.000, 1.000 | none |
  | 0.1 | 1.072 | 1.002, 1.004, 1.003 | 0.987, 0.993, 0.997 | none |
  | 0.2 | 1.259 | 1.015, 1.011, 1.006 | 0.974, 0.987, 0.993 | none |
  | 0.5 | 2.749 | 1.056, 1.031, 1.016 | 0.935, 0.967, 0.983 | the spheres differ by 5.0 % |
  | 1.0 | 10.245 | 1.127, 1.065, 1.033 | 0.872, 0.935, 0.967 | the spheres differ by 9.8 % |

  What counts, for such radii, is frequency times the error of the mass: at the merger of a binary (frequency 0.5 / M) a mass wrong by 20 % is the second row, by 40 % the third. The same must happen, without a user's mistake, where the
  grid's time does not run like the far observer's (not run).
- Why it matters: `extrapolated` is what `roemer waves` writes by default and the only strain the Python module gives; the notes are there "for the reader of the result" and are silent.
- Proposed change: compare the extrapolated energy with the formula's from the outermost sphere and add a note when they differ by more than a few per cent ("the wave fronts do not line up: check --mass"). Moves no number. Effort S.
  Then make the formula the default: in this test it is better by a factor of 70 (1.1e-6 against 7.9e-5 in the energy), it uses one sphere, and the guide already says that it does better on the project's own binary (`run-files.md:508`).
  That changes the default output of `roemer waves`, not the evolved state. Effort S.

### ANA-6. The cut-off frequency has a fixed floor of 0.01 in code units: a slower wave loses its energy without a note
- Severity: medium. Evidence: RUN (`kick_2.txt`, "units times"). Where: `solver/src/analysis/waveforms.rs:404` and `:414` (`.max(0.01)`), `:417` (the note is suppressed by the same floor). Main: yes (`:278`).
- What happens: the same exact wave, written in units 1 to 200 times larger (times and radii multiplied, Psi4 divided by the square). Expected: energy / unit and J_z / unit^2 unchanged. Actual, against the exact values:

  | unit | frequency in code units | energy | J_z | notes |
  |---|---|---|---|---|
  | 1, 10 | 1, 0.1 | +0.008 % | +0.015 % | none |
  | 50 | 0.02 | +0.008 % | +0.015 % | none |
  | 100 | 0.01 | -2.9 % | -4.5 % | none |
  | 200 | 0.005 | -72 % | -85 % | none |

- Why it matters: with one solar mass as the unit, 0.01 is a wave of 323 Hz, so a neutron-star binary that starts farther apart than about 70 km (total mass 2.7) loses the beginning of its strain; so does any run whose total mass is ten or more in its own units.
- Proposed change: the floor as 0.01 / M with the total mass M that the call has anyway (none for M = 0), and the note's condition without the floor. Numbers change only where the floor acts and M is not 1. Effort S.

### ANA-7. No unit test sees a factor 2 in the radiated energy, or a wrong sign of J_z, that `roemer waves` prints
- Severity: medium. Evidence: RUN (`mut_results.txt`: a copy of the crate with one wrong line at a time, chosen by an environment variable, against the project's own tests). Where: `solver/src/analysis/waveforms.rs:200-214` (`radiated`), `:185-193` (`at_infinity`),
  tests from `:512`. Main: the same tests or fewer.
- What happens: see "Tests" below. `radiated` with twice the energy: 12 of 12 tests pass. With the sign of J_z turned: 12 of 12. `at_infinity` with the factors of l = 2 for every l: 12 of 12. Harmonics with the wrong sign for odd l: all tests of `psi4.rs` and `waveforms.rs` pass.
  The reason: the known answer of `formula_against_a_known_answer` is itself computed with `radiated` (`:826`), so a factor or a sign drops out of every ratio. The release regression does hold recorded values of energy and J_z (`benchmarks/regression/reference.toml:129-149`):
  it sees a later change, on the release machine, but not an error that was there when the values were recorded. Nothing else calls `analyse` but the command line and the Python module, whose tests compare the two with each other.
- Why it matters: these are the numbers a user publishes, and an earlier version did carry a wrong factor in Psi4 that the recorded reference did not show (VER-3). The functions are right today (see "Checked and found right"); nothing keeps them so.
- The same holds for the column M_H of the horizon observer: with the spin term doubled all 8 tests of `horizon.rs` pass. (The value is right today: 1.000001 for a hole of mass 1 with a = 0.6.)
- Proposed change: one line for M_H in the test of the Kerr hole; and take the exact wave of `probe2` (about 120 lines, a mass quadrupole, a mass octupole and a current quadrupole with all m) into the tests of `waveforms.rs`: energy, all of J, momentum and strain against the multipole formulae. It runs in seconds. Moves no number. Effort S to M.

### ANA-8. The index file for ParaView is written anew at every output: 9 GB for 1,000 outputs
- Severity: low (medium for runs that write planes often). Evidence: RUN and MEASURED (`xdmf.txt`). Where: `solver/src/analysis/fields_output.rs:293` and `:412-447`. Main: yes.
- What happens: 14 boxes (seven levels of two), the four default fields. Each output adds 17.9 kB to the index and writes the whole of it:

  | outputs | index file | written in all |
  |---|---|---|
  | 60 | 1.09 MB | 33 MB |
  | 1,000 | 17.9 MB | 8.94 GB |

  The total grows with the square of the number of outputs. The data of 1,000 planes (14 boxes of 129 x 129 points, four fields in single precision) are 3.7 GB, so there the index costs more than twice the data. Building the text also searches all block rows once per output
  (0.21 s at 1,000 outputs).
- What a crash leaves: a valid file. Both the data and the index go to a second name and are renamed, so the index always describes complete files. The run's main output (`drive.rs:222`, `:301`) is written whole too, but only with each checkpoint and otherwise once 300 s have passed since the last time (READ),
  so its cost does not depend on the number of outputs; a killed run loses the rows since then, and a resumed one goes on from its checkpoint.
- Proposed change: one small index per output and a top file that lists them, or append in place by writing over the closing lines. No number changes; a test compares the text of the file and would need the new form. Effort S.

### ANA-9. Spin, mass and spin parameter are taken about the puncture, not about the horizon's centre
- Severity: low. Evidence: RUN (`moving_2.txt`); the size of the effect in a long run is not measured. Where: `solver/src/run/systems/vacuum_tree.rs:313` and `:370`, `solver/src/analysis/horizon.rs:463-520` (`horizon_spin` turns about `h.centre`, the point the search began from). Main: yes.
- What happens: the angular momentum of a moving hole depends on the point it is taken about, by offset x momentum. Input: a hole without spin, momentum 0.3, searched from a point 0.05 and 0.1 beside its centre. Expected J = 0, spin parameter 0. Actual J_z = 0.0150 and 0.0300, chi = 0.0148 and 0.0296.
  The value from the approximate symmetry stays at 1e-7. In initial data the puncture is displaced along the momentum only, so nothing shows; in an orbit it can lie to the side as well.
- Proposed change: turn about `Horizon::centroid()`, which exists (two other systems follow it with their search). Changes digits of J_x, J_y, J_z, M_H and chi in vacuum runs, not the evolved state. Effort S.

### ANA-10. In star runs the horizon's default l_max is 4; the guide says 6
- Severity: low. Evidence: READ. Where: `solver/src/run/systems/fluid_tree.rs:512` and `point_star.rs:196` (`key_usize(o, "l_max", 4)`), `docs/guide/src/run-files.md:112` ("`l_max` (6)"). Main: yes.
- Four systems hold four versions of this observer (see the rewrite notes); this is one of several differences between them. Proposed change: say 4 in the guide now, one observer with one default later. Effort S.

### ANA-11. With the default observer the Python module gives no strain and does not say why
- Severity: low. Evidence: RUN (`py_check.py`, `pipe.txt`). Where: `solver/src/analysis/waveforms.rs:268-269` (the comment: "`notes` say so"), `:441`; `python/src/lib.rs` (`waves`). Main: yes.
- What happens: the default `waves` observer has one sphere and the default order is 2, which needs three. `nr.waves(path, mass = 1)` then returns `strain = None`, `psi4 = None`, and the notes do not give the reason (run with three spheres at order 3 and with two at order 2). The command line prints the reason itself
  and has `--method formula`, which gives the strain from one sphere; the module has no such choice.
- Proposed change: the note in `analyse_s`, and `method=` in the Python function (the values are computed already: `one_sphere`). Effort S.

### ANA-12. The energy of the `psi4` observer is second order in the coarse time step
- Severity: low. Evidence: RUN (`wave.txt`). Where: `solver/src/analysis/psi4.rs:336-356` (trapezoid rule), `solver/src/run/systems/vacuum_tree.rs:402-403` (a second sum by the rectangle rule beside the accumulator's own). Main: yes (`:371-373`).
- What happens: at frequency x step = 0.25 the energy is 1.2 % and J_z 1.7 % too small, where `radiated` on the same samples is right to 1.6e-5 and 2.0e-5. The relative error of the energy is (frequency x step)^2 / 6.
- Proposed change: drop this observer in the rewrite: `waves` with `roemer waves` gives the same three columns, better, and the whole-box Weyl field at every step (C-37) goes with it. Effort S.

### ANA-13. Linear momentum is missing; when it is added, it must be taken from the modes at infinity
- Severity: low (a missing quantity; `waveforms.rs:2` speaks of "the radiated energy and momentum"). Evidence: RUN (`kick_2.txt`). Main: yes.
- What happens: the momentum of the exact wave, computed from the code's modes, against the multipole formula. Largest error of a component at r = 15, 30, 60: from the modes as recorded 31 %, 16 %, 8 % (it falls only as 1/r, because neighbouring l have different phases near the source, while
  energy and J_z err as 1/r^2); from the formula at order 1: 3.3 %, 0.6 %, 0.12 %; at order 2: 0.24 %, 0.033 %, 0.004 %. So the signs and phases of neighbouring modes are right.
- Proposed change: energy, J (all three components) and momentum as one function of the modes at infinity. New columns only. Effort S.

### ANA-14. A comment promises the wrong multipoles for a Kerr hole
- Severity: low. Evidence: RUN (`hole.txt`, `hole_2.txt`, `py_check.py`). Where: `solver/src/analysis/horizon.rs:910` ("for Kerr M_n + i J_n = M (ia)^n"). Main: yes (`:908`).
- What happens: for a = 0.6 the code gives M_2 = -0.3151, M_4 = 0.0575, J_3 = -0.1323, and the exact horizon has -0.31510, 0.05748, -0.13231; the comment's formula would give -0.36, 0.1296, -0.216. For a = 0.9: -0.8576, 0.4006, -0.5153 against -0.85757, 0.39997, -0.51548.
  The code and the guide are right, the comment is not. Effort S.

## Checked and found right

All RUN, with one thread, against answers that do not use the code:
- **From Psi4 to the published numbers** (`wave.txt`, `ylm.txt`). An exact outgoing wave with random phases in every m of l = 2 and 3 (its gauge condition holds to 1.8e-13): modes at r = 400 with the right sign, size and m, energy to 1.6e-5, J_z to 2.0e-5 and with the right sign,
  linear momentum to 4e-5 (ANA-13), nothing in l = 4 (1.9e-11: the default number of points integrates exactly). The 231 harmonics with l = 2 to 8 and all m agree with their definition by differentiation to 2.6e-15.
- **The formula that carries a mode to infinity**: the error falls as 1/r^2 at order 1 and as 1/r^3 at order 2, for l = 2 and for l = 3. At r = 60 the energy is right to 1.1e-6.
- **From the metric on a grid to Psi4** (`grid.txt`): the same wave put on a grid in a gauge with shift, modes at r = 7.5 right to 2.1e-4 (spacing 0.3) and 4.0e-5 (0.2): order 4.05 to 4.30. This covers the electric and magnetic parts, the vectors and the interpolation for weak fields.
- **Psi4 in a strong field** (`probe1`, `kerr.txt`): a hole of mass 1 with a = 0.8 along (1,2,2), moving with 0.4 along (2,-1,3), at two points 3.7 and 4.7 from it, against the Riemann tensor of the four-dimensional metric, computed by my own code, as are the three vectors from their documented definition.
  Electric part, magnetic part and Psi4 agree with order 4.00; at spacing 0.025 Psi4 is right to 1.4e-6 and 1.4e-7, sign included. This covers the terms quadratic in the extrinsic curvature, which a weak wave does not. The part of Psi4 that is no radiation falls as 1/r^5 for a hole
  with a = 0.8 at rest and as 1/r^3 for a hole without spin moving with 0.2 (r = 10 to 80, `falloff.txt`); the code agrees with the exact value in all four digits printed. For a hole at rest without spin it is zero, up to the error of the differences (2.9e-11 at r = 10).
- **Mass and spin of a tilted hole** (`hole.txt`, `hole_2.txt`): Kerr in Kerr-Schild form, spacing 0.06. For a = 0.6 along z, x, (1,2,2) and (-1,1,-1): irreducible mass to 9.2e-7, size of J to 9.4e-7, its direction to 0.0001 degrees, mass 1.000001, spin parameter 0.600000. For a = 0.9 along (1,2,2): 3.6e-6,
  2.8e-6, spin parameter 0.899998. The axis of the approximate symmetry is off by at most 0.0013 degrees. So nothing depends on the axes of the grid.
- **Multipoles of the horizon**: ANA-14. **Python and command line** (`py_check.py`): for two settings every energy, J_z and all 19,446 samples of Psi4 and strain are the same to the last bit as from the library, and the command line's file holds the same numbers.
- **Output on disk**: ANA-8, "What a crash leaves". **3D output** (`vtk_check.py`): a small run with a hole at (1.1, 0.35, -1.85), read with a real XDMF reader: smallest chi at the grid point (1.0, 0.25, -1.75) beside it, both times listed, all fields there, three components of the shift. The axes are not exchanged. (One level only; a run with two levels was not read this way.)

By READING: the expansion with the code's sign of K; the checks of a sphere's distance from the box's face (`reach.rs`), which refuse a run file whose sphere would take the zeros near the face; a failed horizon search gives a row of NaN, and in vacuum runs nothing is steered by it
(`Shared::horizon_r` keeps the last value found). The finite-radius errors of the `adm` observer are documented.

## Tests: what they would not catch

RUN (`mutate.py`, `mut_run2.sh`, `mut22.sh`, `mut_results.txt`): one wrong version at a time, against the unit tests that use the changed function. Without a wrong version the area's 53 tests give 49 passed and 4 ignored (`base_tests.txt`).

| wrong version | seen by |
|---|---|
| `radiated`: energy doubled | none of 12 in `waveforms.rs` |
| `radiated`: J_z with the other sign | none of 12 |
| `at_infinity`: the factors of l = 2 for every l | none of 12 |
| harmonics with the other sign for odd l (turns the kick and the sky pattern) | none of 4 in `psi4.rs`, none of 12 in `waveforms.rs`, none of 3 in `z4c_grid.rs` |
| magnetic part with the other sign (outgoing and ingoing waves exchanged) | none of 4 in `psi4.rs`, 2 of 3 in `z4c_grid.rs` |
| electric part: the terms quadratic in the extrinsic curvature with the other sign | none of 4 in `psi4.rs`, none of 3 in `z4c_grid.rs`, none of 6 in `fields_output.rs` |
| `strain` with the other sign | 1 in `waveforms.rs`: `strain_of_a_sinusoid`, which asks for the double integral and so holds the sign that contradicts the comment above it (ANA-1) |
| harmonics with m and -m exchanged; with the other sign for odd m | 3; 1 in `psi4.rs` |
| `Psi4Flux`: energy doubled | 2 in `psi4.rs` |
| half the weight on the two outermost rings of a sphere | 3 in `sphere.rs`, 3 in `psi4.rs` |
| areal radius taken as the coordinate radius; retarded time without the logarithm | 1; 2 in `waveforms.rs` |
| J_z of the `adm` observer with the other sign | 1 in `z4c_grid.rs` |
| origin of a box in the wrong order in the XDMF file | 2 in `fields_output.rs` |
| extrinsic curvature with the other sign in the horizon's sampler | 3 in `horizon.rs` |
| `horizon_spin`: J with the other sign; J_x and J_y exchanged | 2; 1 in `horizon.rs` |
| `horizon_spin`: spin term of the hole's mass M_H doubled | none of 8 in `horizon.rs` |
| `horizon_akv`: J with the other sign; M_2 with the other sign | 3; 2 in `horizon.rs` |
| `horizon_akv`: x and y of the symmetry's axis exchanged | none of 8 (the axis is not written out by any observer) |

What the gaps have in common: the expected value goes through the function under test, only sizes and ratios are compared, or the field is too weak (the waves in the tests of Psi4 have amplitudes of 1e-8 and 1e-6). A moving Kerr hole as in `probe1` (about 100 lines, seconds) would close the last one. By READING, further gaps: the test of the common horizon does not run by default and holds the inner surface (ANA-2); no test analyses a wave in other units (ANA-6)
or with a wrong mass (ANA-5); no test measures the spin of a hole from a point beside its centre (ANA-9).

## Rewrite notes

**What is there now.** 5,904 lines in `solver/src/analysis/`, about 2,300 of them tests. The physics in them is right and well commented. What grew is the way to it: one observer kind is one arm of a `match` in each system, its columns are an arm of a second `match`, and its reach a third (`runner/reach.rs`).
The horizon shows what comes of it (all READ):

| | vacuum tree | refined star | star on one grid | generalized harmonic |
|---|---|---|---|---|
| place | `vacuum_tree.rs:308-388` | `fluid_tree.rs:500-526` | `point_star.rs:192-206` | `gh/run.rs:254-280` |
| default l_max | 6 | 4 | 4 | 6, fixed |
| tolerance | 1e-7 | 1e-7 | 1e-7 | 1e-6 |
| start | 1.3 x last | last | last | 1.2 x last, first 3 M |
| centre of the search | the puncture | the last surface's | the grid's | the excision's |
| not found | NaN | NaN | NaN | zeros and a flag |
| columns | 17 | 5 | 5 | 8 |

A star that collapses therefore gets no spin and no mass of its hole, although `horizon_spin` and `horizon_akv` need nothing but the grid.

**What each observer needs from a system.** Written down for all kinds it is five things, and no `match` per system is left:

| from the system | used by |
|---|---|
| its boxes: level, place, spacing, which points a finer box covers | all |
| named functions of a point (metric, K, first derivatives, Ricci, Weyl, lapse, shift, constraints, density, fields of a star ...), each with the margin it needs | horizon, waves, adm, constraints, fields, tracers, worldtube for the characteristic code |
| named densities to be summed over uncovered points (rest mass, charge, magnetic energy) | fluid, magnetic, noether, the rest mass outside a horizon |
| its objects: position, mass, size, kind | track, horizon, tracers |
| a few facts: total mass, centre, periodic or not | all |

```rust
trait View { fn boxes(&self) -> &[BoxInfo]; fn at(&self, what: Quantity, b: BoxId, points: &[u32], out: &mut [f64]); fn sum(&self, d: Density) -> f64; fn objects(&self) -> &[Object]; fn facts(&self) -> Facts; }
struct Kind { name: &'static str, keys: &'static [Key], columns: fn(&Spec, &Facts) -> Vec<Column>, needs: fn(&Spec) -> Vec<Need>, new: fn(&Spec, &Facts) -> Box<dyn Observer> }
```

`Kind` is data: the run-file check, the guide's table, `roemer check` and the list of columns come from it, so the guide cannot say 6 where the code has 4 (ANA-10). `Need` is "this quantity on this surface, box or whole level"; the system answers with the few points asked for,
on the card where the box lives. Today `Need::Level(0)` brings a whole level to the host for 288 points.

**One sampler for everything on a surface.** Interpolation at a point exists in the core as `sphere::interpolate`, `GridSampler` in `horizon.rs:184-300`, `refinement_tree.rs:406`, `adaptive.rs:574` and `cce/observer.rs:111`, and four times more in the GPU crate, all on `axis_stencil`. One type can serve the horizon, the waves, the charges and the worldtube:

1. `Surface`: points, weights, harmonics of a given spin weight at the points (a sphere, or r(angle) about a centre).
2. `Plan`: for each point the box and the 4 x 4 x 4 stencil, and the sorted list of grid points without repeats. Built once per surface; refuses a point without margin, with its reason. For the default sphere on a box of 129 points a side it is 17,024 of 2.1 million points.
3. `gather(quantity)` at those points, then the weighted sums in the order used today. RUN: Psi4 from such a list has the same bits as from the whole box (`t37.txt`), so this step moves no number.
4. `project(l, m)`.

Order of work: the plan first under `waves` (same bits, shown) and `adm`, then the horizon (the order of the sums can stay, so the bits should), then the arms of the systems, one kind at a time, with the old and the new row compared bit for bit in one run.

**Keep**: `weyl_eb`, `psi4_from_eb`, the harmonics, Gauss-Legendre points, `at_infinity`, fixed-frequency integration, the horizon's flow and Newton steps, the approximate symmetry and the multipoles, the notes to the reader, the checks of `reach.rs`, one HDF5 file per 3D output with rename.
**Drop**: the `psi4` observer (ANA-12) with `Psi4Flux`; `radiation.rs` and `flux.rs` (792 lines) from the library, since only `ring_derivative` has a caller outside tests (C-43, confirmed); the command line inside `cce/` (C-41).
**Change results once, together, with the Author's agreement**: sign of the strain (ANA-1), outermost surface (ANA-2), spin about the surface's centre (ANA-9), derivatives of the surface from the harmonics instead of differences (C-40), centred stencil (ANA-4). None touches the evolved state.

Invariants and how to hold them:
- a row has the length of its columns: both come from one function;
- a value that was not found is NaN and has its reason in a column or a note, never zero;
- a sphere or surface without margin is an error when the run file is read;
- signs and factors are held by exact answers (the wave of ANA-7, a tilted Kerr hole), not by recorded values;
- the observer reads the state and never writes it (a shared borrow does that now; keep it).

Expected size: surface and plan 350 lines, horizon 750, waves 400, charges and constraint norms 200, 3D output 350, kinds and columns 250; about 2,300 against 3,600 today without tests, and the observer arms of the four systems go.

## Performance

MEASURED with one thread on a machine that others were using; each ratio comes from one process. Repeated runs differ by up to a factor of two, in processor time too, so read the numbers as sizes; the counts of steps are exact.

**C-37**, the Weyl tensor of the whole coarsest box at every step for one sphere: confirmed (`t37.txt`, `t37_2.txt`; three runs each).

| points a side | whole box | only the points needed | ratio | same bits |
|---|---|---|---|---|
| 65 | 1.2 to 1.6 s | 0.11 to 0.20 s (14,520 points) | 6 to 13 | yes |
| 129 | 4.9 to 7.1 s | 0.04 to 0.13 s (17,024 points) | 56 to 138 | yes |

It matters less than that sounds. In processor time the whole box costs 0.12 to 0.15 of one step of the same box (four runs at 65 points a side, 280 against 2,230 ms in the fastest; `cpu.txt`, `cpu_r1.txt` to `cpu_r3.txt`): 12 to 15 % for a run with one level, but about 0.1 % with seven levels that halve the step, where a coarse step is at least 127 box steps.
On a card the level is also copied to the host at every step (not measured). `waves` computes whole boxes too, but only when it writes.

**C-40**, the horizon's sampler: the hash map is not the cost (processor time, four runs, same files; a hole of mass 1, spacing 1/32).

| | l_max 6 | l_max 8 |
|---|---|---|
| search from 1.3 times the radius, as the vacuum observer starts | 310 to 715 ms, 105 steps | 640 to 1,350 ms, 106 steps |
| search from 1.01 times the radius | 225 to 445 ms, 83 steps | 490 to 940 ms, 84 steps |
| spin; approximate symmetry | 5 to 10 ms; 29 to 53 ms | 8 to 16 ms; 47 to 85 ms |
| share of the 19 evaluations of the surface's radius per point | 26 to 51 % | 39 to 59 % |
| share of the 64 look-ups in the hash map per point | 4 to 9 % | 5 to 7 % |

One measurement costs 0.1 to 0.3 (l_max 6) or 0.3 to 0.45 (l_max 8) of one step of a box with 65 points a side. At one measurement per M and a finest step of M/128 that is below half a per cent of the finest level's time on the processor. So C-40 is a matter of design, not of speed. If speed is wanted:
start near the last surface (a fifth fewer steps), then take the derivatives of the surface from tables (changes digits). One sampler for search, spin and symmetry saves at most a tenth.

**ANA-8** is the only output whose cost grows with the square of the number of outputs.

## Not checked, open questions

- The observers' route on a graphics card; the characteristic extraction (`solver/src/cce/`); the star runs' other observers.
- How far the puncture lies from the horizon's centre during an orbit (ANA-9), and how well the retarded times of real runs line up (ANA-5): both need a run of a binary.
- Which horizon is reported between the formation of a common horizon and the loss of the single ones when `puncture = k` is given.
- What a lost horizon does to the excision in star runs (`fluid_tree.rs`), beyond the row of NaN.
