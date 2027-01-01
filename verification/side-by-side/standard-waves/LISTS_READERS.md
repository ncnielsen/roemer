# Who has read what, for LISTS.md

The register `verification/side-by-side/CLEAN_ROOM.md` is not on this branch. This entry belongs into it when the branches meet.

## Reader: the helper who wrote the lists for the test waves, 1 January 2027

For [LISTS.md](LISTS.md) (D177, steps 1 and 2). **This helper writes none of Roemer's BSSN, Z4c, CCZ4, gauge or dissipation code,** nor its algebraic constraints or its Runge–Kutta step. Entered the same day from the session's record of its commands.

### Einstein Toolkit ET_2026_05

| Part | How much |
|---|---|
| input files and logs of the noise and diagonal runs, with the printed schedule | settings, output |
| `McLachlan/m/McLachlan_BSSN.m`: choices, derivatives, start, algebraic constraints, all equations of BSSN and CCZ4, the list of calculations (lines 145–170, 765–1493) | **read** |
| `McLachlan/ML_CCZ4`: `param.ccl` in parts; search lines of `ML_CCZ4_EnforceEverywhere.cc` and `Differencing.h` | **read** in part |
| `McLachlan/ML_CCZ4_Helper`: first 80 lines of `schedule.ccl`; `src/ExtrapolateGammas.c` | **read** |
| `MoL/src/RK4.c`, lines 60–200 | **read** |
| `Exact` (a copy of unknown version): `Minkowski_gauge_wave.F` and `initialize.F`; search lines of `Bona_Masso_data.F` and `param.ccl` | **read** in part |

| For the second round (PLAN.md, section 14), the same day: `ML_CCZ4/schedule.ccl` (start and constraints) and search lines of `interface.ccl`; `CarpetIOHDF5`: `schedule.ccl`, `param.ccl` and parts of `Input.cc` and `CarpetIOHDF5.cc` (reading a start from files); `CarpetLib`: `th.hh`, `th.cc` and parts of `ggf.cc` (time levels); parts of Carpet's `SetupGH.cc`, `Storage.cc`, `Initialise.cc` and `CallFunction.cc`; `ML_CCZ4_Helper/src/SetGroupTags.c`; search lines of `CarpetIOScalar` and of Carpet's filling of edges | **read** in part: input and output, no equations |

Also read: the input files and tools of `trumpet`, `moving-boson-star` and `fuka-hole` on the branch `verify/fields-other-code-0.19` (how a start is read from files); `fuka-hole/FORMULAS.md` and `CLEAN_ROOM.md` of the branch of the spinning hole.
Not read: `Noise` (not on this computer), `PeriodicCarpet`, the rest of Carpet.

**Written in Roemer:** lines of the example programs `ten_checks_testbeds.rs` (`ACROSS`) and `new_checks_b.rs` (`diagonal-xz`), which choose start data and print errors. Nothing in the solver.

**Roemer,** the same parts: `z4c_rates.rs`, `z4c_grid.rs`, `z4c.rs`, `algebraic.rs`, `testbeds.rs`, `mesh/step.rs` in parts, and the two example programs.

The scripts for section 4 of LISTS.md (first-order equations around flat space) were written by this reader. They are tools of the comparison and must not enter Roemer. No line was copied. LISTS.md describes the other program in words and formulas; a writer may read it only after a third party has checked it.
