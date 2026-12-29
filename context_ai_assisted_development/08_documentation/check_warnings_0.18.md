# Which known failures can `roemer check` see coming?

*29 December 2026, item B6 of the plan for 0.18. The list was written before any code.*

`roemer check` tests the keys of a run file systematically, from one table. Its warnings about physics were added one by one, each after a run had gone wrong.
This list goes the other way: it takes the failures and limits that are written down and asks of each whether the run file shows it.

**Sources:** `verification/*/README.md`, `PLAN.md` and `results/README.md`, the guide (above all "Known limitations" in `docs/guide/src/validation.md`), `CHANGELOG.md` and the plans in this folder.
Not opened, by the clean-room rule: `verification/side-by-side/`. Limits of speed and memory are left out, and so are faults that have been repaired.

**The four answers**

- **Warns already** or **refuses already**: nothing to do.
- **Could warn**: the keys of the file show it, and a run gives a number. The last column says whether the warning is added now, and if not, why.
- **Cannot know**: the file does not show it, or it holds for every run of its kind, so that a warning would say nothing about this file.

"Guide" is `docs/guide/src/`, "limits" the known limitations in its `validation.md`.

## Black holes

| | Failure or limit | Recorded in, with the number | Keys that show it | Answer |
|---|---|---|---|---|
| 1 | A hole with too few cells starts to move | limits, "cells per mass": 0.18 in t = 100 with 8 cells per mass | `[grid]`, `bare_mass` | **Warns already** below 10 cells (`coarse_holes.rs`) |
| 2 | Too much dissipation moves a hole | the same: 0.22 in t = 100 with 0.5 and 10 cells | `dissipation` | **Warns already** above 0.1 (`coarse_holes.rs`) |
| 3 | A hole off the grid's middle moves towards it | limits, "off-centre hole": 0.019 at t = 30 and 0.064 at t = 40 for a hole at 1.0 with the edge at 12; 0.0005 at t = 30 with the edge at 24 | `position`, `[grid]`, `t_end` | **Could warn**: added |
| 4 | A spinning hole shrinks with CCZ4 | limits, "CCZ4": irreducible mass 0.58 at t = 200 where 0.88 is right | `formulation`, `kappa1` | **Could warn**: added, with `kappa3` = 1 (`known_limits.rs`). A run warns while the horizon shrinks (`horizon_marks.rs`) |
| 5 | A horizon read on too few cells | guide, `black-holes.md`: 4 to 9 % off with 2.7 cells and a spin | `level` of `horizon` | **Warns already** below 5 cells (`horizon_marks.rs`) |
| 6 | A horizon that outgrows its box is not found | `verification/fuka-hole/results/README.md`, first reading | `level`, `points` | **Warns already** below twice the radius (`horizon_marks.rs`) |
| 7 | A puncture close to a grid point with the initial lapse 1 | guide, `run-files.md`: crashed by t = 0.375 at 0.30 and 0.45 cells | `[gauge] initial`, `position` | **Refuses already** |
| 8 | The shift's damping is unstable on a coarse level | `verification/neutron-star-merger/README.md`: η Δt = 12 and 16 stopped in the second step | `eta`, `courant`, `spacing` | **Refuses already** above 2 |
| 9 | Constraint damping too strong for the time step | `verification/ten-checks/README.md`, row 7: ends at t = 14 to 17 | `kappa1`, `courant` | **Warns already** above 0.8 of the limit (`damping.rs`) |
| 10 | BSSN has ten times Z4c's constraint error | guide, `black-holes.md`: 7.6·10⁻³ against 7.7·10⁻⁴ | `formulation` | **Cannot know**: holds for every BSSN run, and is what a user of BSSN chooses |
| 11 | Constraint error of a spinning hole from FUKA rises after t = 250 to 300 | `verification/fuka-hole/results/README.md` | `kind`, `t_end` | **Cannot know**: seen on one hole, cause and threshold not known |
| 12 | J from the approximate Killing vector dips by 0.033 % with `l_max` = 6 | the same, section on 0.006 | `l_max` of `horizon` | **Cannot know**: the shape of the horizon decides, and it is not in the file |

## Waves

| | Failure or limit | Recorded in, with the number | Keys that show it | Answer |
|---|---|---|---|---|
| 13 | Too few rings on a sphere | guide, `outputs.md`: up to 14 % of the short waves with 12 rings | `n_theta` | **Warns already** below 48 (`wave_marks.rs`); **refuses** below `l_max` + 1 |
| 14 | A sphere too near the coarsest level's face | `CHANGELOG.md`, 0.15.0: 3 to 9 % too small at 4 cells | `radii`, `radius` | **Refuses already** (`reach.rs`) |
| 15 | Energy and angular momentum extrapolated from spheres at r ≤ 50M | limits: about 5 % and 10 % | `radii`, `bare_mass` | **Could warn**: left out. Every run of the R1 binary has these spheres and is a good run, and `roemer waves` says it where the extrapolation is made |
| 16 | Head-on collision with spheres from 25 to 45M | limits: 1.044 of the published energy, 1.009 from 40 to 60M | the same | **Could warn**: left out, as 15 |
| 17 | Too few samples per period for order 2 | limits: mismatch 9.5·10⁻³ instead of 8.5·10⁻⁴ with 13 samples | `every` of `waves` | **Cannot know**: the period is not in the file. `roemer waves` notes it |
| 18 | A worldtube at r = 30 is too near for a strain good to 10⁻³ | guide, `null-infinity.md`: 2 % at r = 30, 0.14 % at r = 50 | `radius` of `cce_worldtube` | **Could warn**: left out. The memory passes at r = 30 only, so the same radius is right for one purpose and wrong for another |
| 19 | Short waves are trapped in refined boxes | limits | none | **Cannot know**: holds for every refined run; a run warns when it sees them (`wave_marks.rs`) |

## Stars

| | Failure or limit | Recorded in, with the number | Keys that show it | Answer |
|---|---|---|---|---|
| 20 | A star near the outer edge is disturbed | `verification/soft-checks/README.md`, check 5: central density off by 3.2 % at t = 20 with the edge at 1.48 radii, 0.28 % in a box twice as large; limits: 1.95 % at 2.6 radii | `points`, `spacing`, `rho_c` | **Could warn**: left out. See "Left out" below |
| 21 | A star loses rest mass where thin matter is reset | guide, `fluids.md`: 1.5 to 6.4 % by t = 100 with `threshold` × `rho_atm` = 10⁻⁶, 0.01 % with 10⁻⁸ | `rho_atm`, `threshold`, `rho_c` | **Could warn**: added |
| 22 | The same with WENO-Z and the default atmosphere | the same: 0.1 % | `reconstruction` | **Could warn**: left out, 0.1 % is less than the 1 % at which a star's mass is warned of elsewhere (`masses.rs`) |
| 23 | A star in equilibrium drifts, by the lapse at the edge and the MC reconstruction | limits: up to 4.3 % in 4.9 ms at 0.375 | none | **Cannot know**: holds for every coupled star with the defaults |
| 24 | WENO-Z loses 1 % of the rest mass in 4.4 ms at spacing 0.5 | limits | `reconstruction`, `spacing`, `t_end` | **Could warn**: left out, one spacing only, so the number has no threshold |
| 25 | A migrating star bounces too weakly | `verification/soft-checks/README.md`, check 6: maxima 15 to 26 % low at 0.2 | `rho_c`, `spacing` | **Cannot know**: whether the star migrates or collapses depends on the disturbance; no spacing is known that is good enough |
| 26 | Merger time and frequency of two neutron stars | `verification/neutron-star-merger/README.md`: 7.92 ms, 7.80 published | none | **Cannot know**: the cause is not known |
| 27 | The fluid in a young black hole stops the run without a `horizon` observer | guide, `run-files.md`: a few M after the horizon forms | no `horizon` observer | **Cannot know**: the file does not say that the star will collapse |
| 28 | Stars added together are heavier than asked for | `solver/src/run/masses.rs`: above 1 % | `kind = "stars"` | **Warns already**, when the data are made (`--data`, and the log) |
| 29 | A fast, compact star at a box's edge can stop the run | limits | `prolongation` | **Cannot know**: where the star will be is not in the file; the log counts such cells |
| 30 | A table without β-equilibrium at some densities, an atmosphere below the table | guide, `fluids.md` | `[fluid.eos]`, `rho_atm` | **Warns already** and **refuses already** |

## Magnetic fields and neutrinos

| | Failure or limit | Recorded in, with the number | Keys that show it | Answer |
|---|---|---|---|---|
| 31 | A spurious magnetic field at the outer edge | guide, `magnetic-fields.md`: 1.5 % of the energy at t = 560 with the edge at 1.17 stellar radii; the run stopped at t = 306 with 1.06 to 1.09 | `outer_boundary`, `points`, `spacing` | **Could warn**: left out. A run file must leave more room than that around a star, and for a farther edge there is no threshold |
| 32 | A magnetised star at rest loses magnetic energy | limits: 24.2 and 21.5 % in 2.5 ms | none | **Cannot know**: holds for every such star; part of it is likely work of the field |
| 33 | Magnetised merger: time and magnetic energy | `verification/frontier-bns/README.md`: ×2.8 where ×4 is asked | none | **Cannot know**: the cause of the energy is open |
| 34 | The leakage's luminosities need small cells | `verification/neutrino-leakage-convergence/RESULTS.md`: 13 to 20 % of the limit at 0.6, 59 to 64 % at 0.15, 79 to 87 % at 0.075 | `scheme = "leakage"`, `[grid]` | **Could warn**: added |
| 35 | Neutrino rates count one nucleon's degeneracy | limits: up to 28 % in the net lepton number | `nucleon_blocking` | **Could warn**: left out. It is the default, so every run with neutrinos would get it; the numbers are estimates, no run has been compared |

## Universes

| | Failure or limit | Recorded in, with the number | Keys that show it | Answer |
|---|---|---|---|---|
| 36 | The time step does not follow the expansion | guide, `cosmology.md`: 10⁻³ passed at a_ref of about 1700 with 0.01 | `hubble_courant`, `t_end` | **Warns already** (`cosmology/run.rs`) |
| 37 | Strong density waves on a coarse grid | `verification/cosmology-fine-grid/results/README.md`: at A_ζ = 0.01 the peak is 0.411 with 12.8 cells per wave, 0.542 with 19.2, 0.563 with 25.6, 0.54 published | `a_zeta`, `k_star`, `points` | **Could warn**: added |
| 38 | A kept checkpoint of a universe cannot be continued | `CHANGELOG.md`, 0.17.1 | `keep_last` | **Warns already** (`runner.rs`) |

## Boson and Proca stars

| | Failure or limit | Recorded in, with the number | Keys that show it | Answer |
|---|---|---|---|---|
| 39 | A merger of boson stars stops inside the hole with dissipation 0.1 | `benchmarks/runs/boson_stars/results_m11_0.14/README.md`: stopped at t = 194, ran to 400 with 0.5 | `dissipation`, two stars | **Cannot know**: whether the stars form a hole is not in the file, and for a hole 0.5 is itself warned of (2) |
| 40 | A moving boson star is 6.1 % too slow | `verification/new-checks-0.16c/results/README.md` | `velocity` | **Could warn**: left out. One star and one speed; it may be the coordinates, and nothing the user could change is known |
| 41 | Boxes that cannot follow Proca stars | `CHANGELOG.md`, 0.17.1 | `[grid.chains]`, `track` | **Warns already** (`runner.rs`) |
| 42 | Proca stars of a frequency outside the tested branch | guide, `proca-stars.md`: 0.814 to 0.983 | `frequency` | **Refuses already** |
| 43 | Published numbers of boson and Proca stars missed | `verification/blind-stars-0.16/PLAN.md` | none | **Cannot know**: differences in the last printed digits |

## Generalized harmonic formulation and scalar–Gauss–Bonnet gravity

| | Failure or limit | Recorded in, with the number | Keys that show it | Answer |
|---|---|---|---|---|
| 44 | Excision of a moving hole | guide, `generalized-harmonic.md`: not finite at t = 15M | `velocity`, `[[excision]]` | **Warns already** (`gh/runfile.rs`) |
| 45 | `kind = "sommerfeld"` for a hole at rest | `CHANGELOG.md`, 0.16.0: irreducible mass from 0.9994 to 0.9775 by t = 15 with the edge at 6.4M; 0.9993 with `"fixed"` | `[boundary] kind`, `velocity` | **Could warn**: added |
| 46 | No shift term on a fine grid | guide, `generalized-harmonic.md`: not finite within 15M at 0.1M | `shift_term`, `spacing` | **Could warn**: left out, it is on by default and must be switched off by hand |
| 47 | One-sided differences at the excision | the same: grows after about 10M | `scheme` | **Could warn**: left out, as 46 |
| 48 | The constraint error of a spinning hole grows | `verification/new-checks-0.16c/results/README.md`, check 5: +148 to +361 % to 1000M | `kerr_a`, `t_end` | **Cannot know**: on every grid; it shrinks with the spacing and no threshold is known |
| 49 | Spins above 0.7M are untested | limits | `kerr_a` | **Cannot know**: untested is no failure, and there is no number |
| 50 | Dissipation 0.1 around a hole in scalar–Gauss–Bonnet gravity | `plan_5k_sgb.md`: fails at 5.6M at 0.1M, also with the shift term | `dissipation`, `spacing` | **Could warn**: left out. The default is 0.5, and `roemer check` has no warnings for these files yet |
| 51 | The scalar field at weak coupling | `verification/new-checks-0.16/results/README.md`, check 9: 1.58 % low at spin 0.5 | `kerr_a`, `spacing` | **Cannot know**: the sign changes with the spacing, no threshold |

## Test spacetimes

| | Failure or limit | Recorded in, with the number | Keys that show it | Answer |
|---|---|---|---|---|
| 52 | Noise on flat space grows without the algebraic constraints imposed | `verification/new-checks-0.15/README.md`: 10.6 to 11.9 times from 500 to 1000 crossings, 3 allowed | `impose_algebraic_constraints`, `t_end` | **Could warn**: left out. Measured on a periodic line of noise only, not for a run that users make |
| 53 | Gauge waves in the puncture gauge | the same: 3.2 % at amplitude 0.06, 2 % allowed | none | **Cannot know**: these are runs of `roemer testbed`, which has no run file |
| 54 | A harmonic gauge wave on a coarse grid for 1000 crossings | `verification/new-checks-0.16/results/README.md`, check 8: error 3.25 at amplitude 0.1 on the coarsest grid | `amplitude`, `points`, `t_end` | **Could warn**: left out, a test problem whose exact solution shows the error by itself |

## Counts

| Warns already | Refuses already | Could warn, added | Could warn, left out | Cannot know | Together |
|---|---|---|---|---|---|
| 12 | 4 | 5 | 15 | 18 | 54 |

## Left out, and why it is close

**A star near the outer edge (20)** is the limit that users of stars are likeliest to meet, and it has numbers: at 1.48 isotropic radii the central density is off by 3.2 % at t = 20, in a box twice as large by 0.28 %.
The first run file in the guide's chapter on fluids has exactly this box (half-width 12). A test asks that no complete example of the guide draws a warning, and the rule of this work is that a warning which a usual run file gets is left out. Two ways are open, for the Author:
make that example's box larger (97 points instead of 49, eight times the points) and add the warning, or leave it to the guide's text, which says it beside the example.

**The ones added** are 3, 21, 34, 37 and 45. Each has its number from a run of ours, and none is given for a value between the last one that failed and the first one that was good.
The run files of `verification/`, `benchmarks/` and `research/` were read with them: 212 files, 2 warned of, `sigw_n192_a1e-2.toml` and `sigw_n256_a1e-2.toml` of `verification/blind-cosmology/runs`, whose waves did come out too weak. No complete example of the guide is warned of.
Of the 28 small files that spell every key, and are read but not run, `star_leakage.toml` is (finest spacing 0.5).
Another 21 files (`stationary_trumpet`) are read by their own program only; none of the five is about that kind of data. A test holds this.
