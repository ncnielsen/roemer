# Clean room: who has read what of other codes

Begun 24 December 2026, by section 6 of [the plan of tracing](https://github.com/ncnielsen/roemer/blob/plan/trace-other-codes-0.16/context_ai_assisted_development/08_documentation/plan_trace_other_codes.md).

**The rule.** Whoever has read a part of another code (the *reader*) does not write that part of Roemer. Only a note in words, equations and papers passes to the *writer*. The note is committed before the writing begins, and a third party checks it. Every new reading is entered here on the same day, *before* anything is written from it.

*Read* means: lines of the program were on the screen. *Names* means: only file names, option names or defaults were listed. Settings and guides are open to all and are listed for completeness.

## Reader: the iconia session

Taken from the session's own record of its commands on 24 December (local time), not from memory. The record shows what was asked for; where output was cut, less was seen than is listed.

### GR-Athena++ f534ca0f

| Time | Part | How much |
|---|---|---|
| 13:20 | README, `configure.py` options, names and defaults of the run-file parameters in all of `src`, names of the reconstructions and Riemann solvers | names |
| 13:22 | names of integrators, boundaries, output variables; an example input for one puncture | names |
| 13:23 | `src/pgen/gr_tov.cpp`: the star's initial data, end of the radial table, interpolation (about lines 815–905, 964–1030, and up to 90 lines before the messages "not finite") | **read** |
| 13:38 | **`src/z4c/boundary_conditions.cpp`, lines 66–175: the outer boundary.** A search showed up to 30 lines, those with speeds, lapse and rates | **read in part** |
| 13:38–13:43 | `src/z4c/z4c.cpp`, `calculate_z4c_rhs.cpp`, `src/utils/finite_differencing.*`: lines on dissipation, its factor and sign, and the damping κ₁; stencil widths | **read in part** (some 40 lines) |
| 13:42 | task list and `z4c.hpp`: where the algebraic conditions are imposed | a few lines of search results |
| 14:04 | `configure.py` lines 868–892; lines of `gr_tov.cpp` that name vertices or ghost cells | read in part |
| 14:07 | list of `src/eos` | names |
| 25 Dec, 03:37 | `src/z4c/primitive/idealgas.hpp`, lines 147–155, `cold_idealgas.hpp`, 68–76, and lines of search results that name `SetGamma` or read `gamma`, `tfloor`, `bmass`: how Γ is set | read, some 40 lines |
| 25 Dec, 21:50–22:20 | for the head-on collision: `src/z4c/z4c_amr.cpp` in part (where the refined boxes go); the end of `src/pgen/z4c_two_punctures.cpp` and part of `src/z4c/two_punctures_z4c.cpp` (start data of two holes); `puncture_tracker.cpp`, lines 25–110 (its set-up and the beginning of the reading of the shift) | **read in part** |
| 25 Dec, 22:15 | `src/z4c/calculate_weyl_scalars.cpp`: some ten single lines of a search (a constant, the norms of the tetrad, two sums); `wave_extract.cpp`: single lines and lines 20–40 | **a few lines of search results** |
| 26 Dec, 17:40 | **`src/z4c/boundary_conditions.cpp`, the whole file; `src/comm/physical_bcs.cpp`: the extrapolation into the ghost cells and which kind of edge uses which; the call in the task list**, for [notes/outer-edge.md](notes/outer-edge.md) | **read** |
| 27 Dec, 01:07 | for [the orbiting binary](orbiting-binary/PLAN.md): `src/z4c/z4c_amr.cpp`, lines 1–330 and 440–747 (which blocks are refined, by distance from a hole or by an estimate of the error); a few lines of `z4c_two_punctures.cpp` and `mesh_standard_refinement.cpp` that call it; settings of its two-hole examples | **read** |
| 28 Dec, 23:29 | `src/pgen/gr_Lorene_bns.cpp`, for the draft plan of the neutron-star merger: names of its settings and build switches, lines 125–150 (units of the start data, a comment on the seed field); options of `configure.py` | names, and some 25 lines **read** |
| 25 Dec, 22:15 | names of the settings of `ahf.cpp`, the triggers and the kinds of edge | names |

TwoPuncturesC ec563ae (25 Dec, 22:00): README and Makefile.

**Not opened:** the reconstruction (`src/reconstruct`; only lines with option names), Riemann solvers, recovery of the primitives, floors, the matter equations, the rest of the Z4c equations, the exchange between levels, the search for horizons, the wave extraction apart from the lines above.

### Einstein Toolkit ET_2026_05

| Time | Part | How much |
|---|---|---|
| 14:20–14:58 | component list, build options, its example of a static star (settings) | names, settings |
| 15:01 | `Exact`: the start data of the gauge wave and of the Gowdy universe | **read** |
| 15:01, 22:25 | `McLachlan/ML_BSSN` and `ML_ADMConstraints`: `param.ccl`, `interface.ccl` (settings, names of fields); settings of the dissipation module | names |
| 26 Dec, 09:10 | `McLachlan/ML_BSSN`: the three lines of the sixth difference used by its dissipation, at 4th order (normalisation, to set the same strength) | the dissipation (already on the list below) |
| 27 Dec, evening; 28 Dec, about 04:00 | `McLachlan/ML_CCZ4`: `param.ccl` (settings; on 28 Dec again, names and defaults only), and one line of its gauge equations | names; the one line read |
| 29 Dec, 11:25 and 18:50 | `ReflectionSymmetry`, `SphericalSurface`, `McLachlan/ML_CCZ4`: `param.ccl` of each (names and defaults of settings only) | names |
| 25 Dec, 02:25 | `MoL`, the time integration: names of its methods and settings in `param.ccl` | names |
| 26 Dec, 01:22 | `IOUtil`: its guide to start data from files, the names of its settings and one entry of its schedule; settings of `Carpet` (steps of the levels) and `ML_BSSN` (gauge) | names |

**Not opened:** the generated equations of McLachlan (but for the lines named above), GRHydro, Carpet, AsterX.

### NRPy d7cc9441, with its library GRHayL

| Time | Part | How much |
|---|---|---|
| 14:20 | `nrpy/examples/groovy_TOV_BSSN.py`, lines 35–560: how the star's program is put together | **read** |
| 14:25 | generated `initial_data.c` and star files: lines on pressure, velocity and the least density | read in part |
| 14:25 | GRHayL `Con2Prim/enforce_primitive_limits_and_compute_u0.c`, lines 15–60: **limits on density and pressure, the treatment of thin matter** | **read** |
| 14:25 | reconstruction: 5 lines of the loop, and which of WENO-Z and PPM is named | names |

**Not opened:** the recovery of the primitives itself, the fluxes, the reconstruction formulas, the generated BSSN equations.

### SpECTRE v2026.11.17 (programs as released) and its repository c05896b7

| Time | Part | How much |
|---|---|---|
| 14:36 | input files of the wave extraction; guide `docs/Tutorials/CCE.md` from line 420 on (conventions, formats) | guide, settings |
| 14:37 | `CheckCceOutput.py`, first 60 lines | read |
| 14:03 | lines of two example inputs (a hole, a gauge wave) | settings |
| 26 Dec, 11:15 | the whole example input of a hole (`KerrSchild.yaml`); how the project's container image is put together | settings |
| 26 Dec, 11:15 | published documentation of the outer boundary conditions and damping functions of its generalized harmonic system, read by a helper who reported in words; documentation only | guide |

**Not opened:** any C++ source.

### Others, 13:44–14:07

GRChombo, GRTeclyn, ExoZvezda, GRDzhadzha, GRFolres, AthenaK, AsterX, engrenage, GR1D, SIGWAY, superrad, sxs: README files and lists of file names. kuibit: up to 8 lines found by the word "extrapolate". `grathena-simulations`: file names and settings.

### What this session therefore does not write for Roemer

1. **The outer boundary of the spacetime.** One thing is older: the test with power 3 in place of 1 and its patch (branch `diag/star-drift-0.14`, commit 3d4bc345, 24 December 08:09) came from our own analysis, about five hours before the other code was fetched. It may be used as it stands; anything further is for another writer.
2. **Dissipation, damping and the imposing of the algebraic conditions** in the Z4c step.
3. **Floors and the treatment of thin matter at a star's surface**, and limits on the recovered variables.
4. **Initial data of a star** and its interpolation to the grid.

**The reconstruction** has not been read in any of the codes. This session will be its reader if the trace leads there, so it does not write that either.

**Since 25 December also:** Ψ₄ and its tetrad, and the start data of two holes. The small program that reads Ψ₄ from both codes' fields (head-on/PLAN.md, section 4) is written by a helper who has opened no other code.

### FUKA 3, entered 25 December, 20:10 and 22:15

Read: the guide to its program for one black hole, its build files, its reader program, and **both of its export routines for one hole in full, with the calls that fill the inside of the horizon** (not the text of the filling functions they call). Not read: the solver.
It is a tool that makes our initial data, as it does for neutron stars, not a code we compare with. The export on our side (`tools/fuka-export/single_hole.cpp`, branch feat/fuka-single-hole-0.16) calls FUKA's library and copies none of its text.
**This session therefore does not write our filling of the inside of a hole, nor the reader of that file.**

### What cannot be said

- Which lines of a long, cut-off output were taken in. All that was asked for counts as read.
- What an AI assistant met of public codes in its training. The comparison of the two texts before a merge is there for that.
- Two helpers of this session read the method papers of GR-Athena++ on 24 December, not the code, as far as their orders say.

### GR1D 20837489

| Time | Part | How much |
|---|---|---|
| 27 December, 16:55 | **`src/leakage_rosswog/leak_rosswog.F90`: the leakage, whole** | **read** |
| 27 December, 16:55 | `src/map_profile.F90`, the first 520 lines of it with `grid.F90`; `problem.F90`; the first 80 lines of `Step.F90`; the first lines of its table reader | read |
| 27 December, evening (entered 21:26) | the two-moment transport, `src/M1`: its closure, control, start, update of the matter and the implicit step, **in parts**; more of `Step.F90`, the driver, the output and `map_profile.F90` (to set up and read its runs) | read in parts |

So this session does not write Roemer's neutrino leakage, nor its opacities and rates, nor a neutrino transport for it.

## Reader: others

Entered at the laptop session's word, 24 December, 22:45.

| Who | Read | Does not write |
|---|---|---|
| The laptop session | GR-Athena++: took part on 23 December in comparing one term of its Ricci tensor with ours (commit 66f54820); planned with the notes of the iconia session | that term, the outer boundary, the reconstruction |
| The helper who wrote the tracing tools (d18d3d43) | no other code's source | – |
| The third reader of [notes/outer-edge.md](notes/outer-edge.md) (helper, 29 December) | the note, this register and [star-two-levels/PLAN.md](star-two-levels/PLAN.md), whole; the papers named in `spec_outer_edge_0.18.md`; no source of any other code | the outer boundary of the spacetime, on processor or card |

The third party who checks the table of differences will be a new helper who has read no other code; named when a writer is needed.

## Reader: the helper who prepared the wave and generalized-harmonic comparisons, 30 December, evening

For [robinson-trautman](robinson-trautman/PLAN.md), [waves at r = 30](waves-at-infinity/PLAN_r30.md), [waves-extrapolated](waves-extrapolated/PLAN.md), [harmonic-gauge-wave](harmonic-gauge-wave/PLAN.md) and [moving-hole](moving-hole/PLAN.md). Entered the same evening from the session's record of its commands. Input files and guides are not listed.

### SpECTRE v2026.11.17 (be70623a)

| Part | How much |
|---|---|
| `Cce/AnalyticSolutions/RobinsonTrautman.cpp`: the function for the time derivative of the scalar, about lines 191–222, and search lines from 41 to 450; `RobinsonTrautman.hpp`, to line 200 | **read** |
| `Cce/Events/ObserveFields.hpp`: documentation, options, and search lines of the writing part (to 480); names in `Cce/Tags.hpp`; limits in `Cce/OptionTags.hpp` | documentation; some 60 lines read |
| `Domain/Creators/TimeDependentOptions/Sphere.hpp`, lines 30–330; help texts of `ShapeMap.hpp`, `TranslationMap.hpp`, `RotationMap.hpp`; help texts of `Domain/Creators/Sphere.hpp` | **read**, mostly options |
| `KerrSchild.hpp` (lines 186–240) and `GaugeWave.hpp` (25–75): documentation of the two solutions | documentation |
| `ControlSystem/ControlErrors/Translation.hpp`, lines 25–130; search lines of `Measurements/SingleHorizon.hpp`, `Systems/Translation.hpp`, `Systems/Shape.hpp` | **read** |
| `ControlErrors/Size.hpp`: documentation and option names; `GeneralRelativity/Factory.hpp` | documentation, names |
| 31 December: `HarmonicSchwarzschild.hpp`, lines 1–240 and 395–415 and 560–957; `HarmonicSchwarzschild.cpp`, 1–90 and 470–614; `WrappedGr.hpp`, 30–214; `WrappedGr.tpp`, all | **read** |
| 31 December: `ContainerHelpers.hpp`, 1–125; `ControlSystem/WriteData.hpp`, 25–130; `Solutions.hpp`, the list of quantities; `EvolveGhSingleBlackHole.hpp`, 95–130; `Systems/Translation.hpp`, 69–81; search lines of `KerrSchild.hpp`, `DirichletAnalytic.cpp`, `Xcts/WrappedGr.cpp`, `ObserveNorms.hpp` and `Test_HarmonicSchwarzschild.cpp` | read |
| `EvolveGhNoBlackHole.hpp`, lines 40–120; search lines of `EvolveGhSingleBlackHole.hpp`, `GeneralizedHarmonicBase.hpp`; `HorizonAliases.hpp`, 30–60 | read |
| `GaugeSourceFunctions/Factory.hpp`, `Harmonic.hpp` (declarations), documentation of `SetPiAndPhiFromConstraints.hpp` | declarations, documentation |
| documentation and option names of `ObserveNorms.hpp`, `VariableOrderAlgorithm.hpp`, `AdamsBashforth.hpp`, `ClassicalRungeKutta4.hpp` | names |
| `tests/InputFiles/Cce/CheckCceOutput.py`; `AnalyticTestVolumeUtils.py`, lines 60–150 | read |

### kuibit f755bcc0 (GPL-3.0-or-later)

| Part | How much |
|---|---|
| `kuibit/cactus_waves.py`: lines 50–76, 183–232, parts of 1395–1660, 1673–1790, **1851–1940: the extrapolation to infinity** | **read** |
| `gw_utils.py`, 415–510 (retarded times); `cactus_multipoles.py`: the readers of its input files; names of its tests | **read** |

**A change to SpECTRE written by this helper,** 31 December: a velocity for its harmonic hole, for [moving-hole/PLAN.md](moving-hole/PLAN.md). The patch lies outside this repository and is not given to anyone who writes for Roemer; so are the notes on it. Roemer's harmonic start is written by someone else, from the paper. `moving-hole/tools/exact.py` was written from the paper's formulas by this helper, who had read SpECTRE's solution: it is a tool of the comparison and must not enter Roemer.

**This helper therefore does not write for Roemer:** the extraction and extrapolation of waves, the characteristic extraction, the generalized-harmonic equations and gauges, excision and the following of a hole. The output `--stages` that [PLAN_r30.md](waves-at-infinity/PLAN_r30.md) asks for is for another writer. The small program `robinson-trautman/tools/rt.py` was written from the paper's equations by this helper, who had read SpECTRE's function for the scalar; it is a tool of the comparison and must not enter Roemer.

**The laptop session, 31 December 2026,** read of other codes: names, settings and documentation of the Einstein Toolkit; a few lines of kuibit on reading waves; the first part of our own patch that adds a moving start to SpECTRE, SpECTRE's input files and its run logs; input files, logs and output of GR-Athena++. No equation or method of theirs was read there.

## Reader: the helper who compared the formulas for the spinning hole, 1 January 2027

For [fuka-hole/FORMULAS.md](fuka-hole/FORMULAS.md): gauge, dissipation, conformal factor, algebraic constraints, boxes in time and the output of H, in the Toolkit and in Roemer. Entered the same day from the session's record of its commands.

### Einstein Toolkit ET_2026_05

| Part | How much |
|---|---|
| `McLachlan/m/McLachlan_BSSN.m`: the source of the BSSN equations, with gauge, dissipation, upwinding, the algebraic constraints and the schedule | **read**, most of it |
| `McLachlan/ML_BSSN`: `param.ccl`, `schedule.ccl`; `src/Differencing.h` (the stencils of order 4), `ML_BSSN_EnforceEverywhere.cc`, search lines of `ML_BSSN_EvolutionInterior.cc` | **read** in parts |
| `McLachlan/m/McLachlan_ADMConstraints.m`; `ML_ADMConstraints`: schedule, settings, search lines of the evaluation | **read** |
| `MoL`: `RK4.c`, `Counter.c`, `SetTime.c`, `schedule.ccl`, `param.ccl` | **read** in parts |
| `Carpet`: `Evolve.cc`, `Comm.cc`, `SetupGH.cc`, `Restrict.cc`, `param.ccl`; `CarpetLib`: `dh.cc`, `ggf.cc`, the interpolation in space and time and the restriction; `CarpetRegrid2`: `regrid.cc`, `property.cc`, `param.ccl` | **read** in parts |
| `CarpetIOHDF5`: `param.ccl`, `src/Output.cc`, about lines 60–440 | **read** in part |
| `Dissipation`: `param.ccl`; `NewRad`: names | settings, names |

**Roemer 0.18.0,** the same parts: the equations, the step, the joins, the algebraic constraints, the output of H and their kernels.

**This helper therefore does not write for Roemer:** the gauge, the dissipation, the mesh (boxes, joins, steps in time, copying to the parent), the BSSN and Z4c equations, the algebraic constraints. No line was copied. FORMULAS.md describes the other program in words and formulas; a writer may read it only after a third party has checked it.

## Reader: the helper who planned the one-step comparison, 1 January 2027

Reader for the one-step comparison; writes none of Roemer's BSSN, Z4c, gauge, dissipation, join or mesh code, nor its outer boundary. For [fuka-hole/ONE_STEP.md](fuka-hole/ONE_STEP.md). Entered the same day from the session's record of its commands.

### Einstein Toolkit ET_2026_05

| Part | How much |
|---|---|
| `McLachlan/ML_BSSN`: `schedule.ccl`, `param.ccl`, `interface.ccl`; search lines of `src/Boundaries.cc` | **read** in parts |
| `McLachlan/m/McLachlan_BSSN.m`: lines 860–885, 1137–1150, 1236–1256, 1397–1435 and search lines | **read** in parts |
| `McLachlan/ML_BSSN_Helper`: `schedule.ccl` and `param.ccl` whole; `src/NewRad.c` (the outer condition's fields, values and speeds), `src/ExtrapolateGammas.c`, search lines of `src/SetGroupTags.c` | **read** |
| `McLachlan/ML_ADMConstraints`: `schedule.ccl`, search lines of `interface.ccl` | **read** in part |
| `Carpet`: `Evolve.cc`, lines 390–730; `Initialise.cc`, lines 194–345 and search lines; `SetupGH.cc`, 1713–1760; beginning of `Cycle.cc`; search lines of `Poison.cc`, `Recompose.cc`, `CarpetRegrid2/src` | **read** in parts |
| `CarpetIOHDF5`: `param.ccl`, `schedule.ccl`; search lines and some 60 lines of `Input.cc`, `Output.cc`, `CarpetIOHDF5.cc` | **read** in parts |

**Roemer 0.18.0:** the step, the joins, the copying, the BSSN equations, the outer condition, the saved states, the output of fields, the run loop.

No line was copied.

## Reader: the helper who wrote the lists for the spinning hole beside SpECTRE, 1 January 2027

For [spinning-hole/LISTS.md](spinning-hole/LISTS.md), steps 1 and 2 of D177. **Writes none of Roemer's generalized harmonic, gauge, excision or outer-boundary code.** Entered the same day from the session's record of its commands.

### SpECTRE v2026.11.17, commit be70623, folder `src/`

| Part | How much |
|---|---|
| `Evolution/Executables/GeneralizedHarmonic`: `EvolveGhSingleBlackHole.hpp`, `GeneralizedHarmonicBase.hpp` (the lists of actions) | **read** in parts |
| `Evolution/Systems/GeneralizedHarmonic`: `TimeDerivative.tpp` (the equations), `Characteristics`, `Constraints.cpp` (the gauge constraint), `Equations.cpp`, `Initialize.hpp`, `System.hpp`, `Tags.hpp`, `Instantiations/VolumeTerms.cpp` | **read** in parts |
| the same, `GaugeSourceFunctions`: `AnalyticChristoffel`, `SetPiAndPhiFromConstraints`, `Dispatch.tpp` | **read** |
| the same, `BoundaryConditions`: `DirichletAnalytic.cpp`, `DemandOutgoingCharSpeeds.cpp` | **read** |
| the same, `Bjorhus.hpp`: the description in its header; `Bjorhus.cpp`: search lines only, no formula | read in part |
| the same, `BoundaryCorrections/AveragedUpwindPenalty` | **read** |
| `Evolution/DiscontinuousGalerkin/Actions`: `ComputeTimeDerivative.hpp`, `BoundaryConditionsImpl.hpp`, `VolumeTermsImpl.tpp`, search lines of `ApplyBoundaryCorrections.hpp`; `NumericalAlgorithms/DiscontinuousGalerkin/LiftFlux.hpp` | **read** in parts |
| `ParallelAlgorithms/Actions/SpectralFilter.hpp`, `NumericalAlgorithms/LinearOperators/Filters/Hypercube`, `NumericalAlgorithms/Spectral/Filtering.cpp` | **read** in parts |
| `Time`: `AdamsBashforth`, `ErrorControl`, `ElementSizeCfl`, `LimitIncrease`, `UpdateU.tpp`, `SelfStartActions.hpp`, `ChangeTimeStepperOrder.tpp`, `VariableOrderAlgorithm.cpp`, `CleanHistory.hpp` | **read** in parts |
| `PointwiseFunctions`: `ConstraintDamping/GaussianPlusConstant.cpp`, `GeneralRelativity/GeneralizedHarmonic/Christoffel.cpp`, `AnalyticSolutions/GeneralRelativity/WrappedGr.tpp` | **read** in parts |
| `ParallelAlgorithms/Events/ObserveNorms`; search lines of `Domain/Creators/Sphere.cpp` | **read** in parts |
| the example `KerrSchild.yaml` | **read** |

**Roemer:** the generalized harmonic equations, grid, boxes, stencils, excision and start data, their tests, and the program of check 5.

No line was copied. LISTS.md describes SpECTRE in words and formulas; no writer of these parts gets it before a third party has checked it.

The same helper then wrote the model in the radius of [spinning-hole/PEAKS.md](spinning-hole/PEAKS.md), from the equations of check 5. It is a test outside Roemer and no independent third calculation. Its damping profile for comparison is SpECTRE's: a brief to a writer must not name its numbers.

## Reader: the helper who made the lists for waves at infinity, 1 January 2027

Reader for steps 1 and 2 of D177 on the extraction of waves to infinity; **writes none of Roemer's extraction, harmonics, gauge or excision code.** For [waves-at-infinity/LISTS.md](waves-at-infinity/LISTS.md). Entered the same day from the session's record of its commands.

### SpECTRE v2026.11.17

| Part, under `src/Evolution/Systems/Cce/` unless another folder is named | How much |
|---|---|
| `Components/CharacteristicEvolution.hpp`, `System.hpp`; `Executables/Cce/CharacteristicExtract.hpp`, `CharacteristicExtractBase.hpp`: the order of the actions | **read** |
| `Actions/`: the evolution of the Bondi fields, the filter of H, the gauge update, the values at infinity, their interpolation and output, the first hypersurface, the start of the containers at infinity | **read** |
| `Equations.cpp`, `LinearSolve.cpp`, `LinearOperators.cpp`, `PrecomputeCceDependencies.cpp`, `IntegrandInputSteps.hpp`, `SwshDerivatives.hpp` (the change to constant Bondi radius) | **read**, most of them |
| `GaugeTransformBoundaryData.cpp`, `BoundaryData.cpp`, `ScriPlusValues.cpp`, `ScriPlusInterpolationManager.hpp`, `Initialize/InverseCubic.cpp` | **read** |
| `WorldtubeDataManager.cpp`, `WorldtubeBufferUpdater.cpp` | **read** in parts |
| `NumericalAlgorithms/SpinWeightedSphericalHarmonics`: `SwshFiltering.cpp`, `SwshInterpolation.cpp`; search lines of `SwshCollocation.hpp` | **read** in parts |
| `NumericalAlgorithms/Interpolation/BarycentricRationalSpanInterpolator.cpp`, `LinearOperators/IndefiniteIntegral.cpp`; `Executables/PreprocessCceWorldtube/PreprocessCceWorldtube.cpp`, lines 60–420 | **read** |
| `Time/`: `TimeSteppers/AdamsBashforth.cpp`, lines 30–260; `Actions/SelfStartActions.hpp`, 30–160; `RecordTimeStepperData.hpp`, `UpdateU.hpp` | **read** in parts |

**Roemer 0.18.0:** `solver/src/cce/` (evolution, equations, radial integration, boundary, record, harmonics, command) and the exact wave in `solver/examples/new_checks_b.rs`.

**Added the same evening, for section 10 of LISTS.md:** `WorldtubeModeRecorder.cpp`, lines 30–200; more of `WorldtubeDataManager.cpp` (60–330) and `WorldtubeBufferUpdater.cpp` (the reading of the modes, 836–870); `SwshFiltering.cpp` 76–110 and `SwshInterpolation.cpp` 325–520; `ScriPlusValues.hpp` 450–475; `OptionTags.hpp` and the options' help texts in `Initialize/`: **read**. A second, faster numpy model was written for it, with Roemer's formulas and the other program's way of reading the boundary as a switch. It is a measuring tool, stays outside the repository and must not enter Roemer.

No line was copied. The numpy model of section 4 of LISTS.md follows Roemer's formulas; it was written by this reader, stays outside the repository and must not enter Roemer. LISTS.md describes the other program in words and formulas; a writer may read it only after a third party has checked it.

## Notes passed to writers

[notes/outer-edge.md](notes/outer-edge.md), 26 December: the outer edge of GR-Athena++. Read by a third reader on 29 December; the note itself is not given to any writer. The writer gets only `spec_outer_edge_0.18.md`, which that reader wrote from the equations, papers and Roemer's own model, leaving out what was peculiar to another program. (Entered at the laptop session's word.)

Two texts written before this register describe other codes in words: the table of differences in [star-at-rest/PLAN.md](star-at-rest/PLAN.md), section 4, and [gauge-wave/PLAN.md](gauge-wave/PLAN.md). A writer may read them after a third party has checked them.

## Briefs to writers, kept from 1 January 2027 on (D177)

**Extra points at the joins, `feat/buffer-points-0.20`.** Writer: a helper who has read neither the Toolkit, nor FORMULAS.md, nor anything in this folder. The brief was written by the coordinating session, which has read FORMULAS.md and the Toolkit's printed list of routines. What it passed on, in full:
- the published method: Schnetter, Hawley and Hawke 2004 (gr-qc/0310042), with McCorquodale and Colella 2011 and Mongwane 2015 as alternatives;
- what Roemer does today: three points, filled after every stage by interpolation in time;
- three things that should each have a switch: the extra points, filling the edge again after the copying, and how many layers of the parent are copied over. The first is the published method. That the other two are worth a switch comes from the comparison; no number, formula or order of operations of the other program was given with them. The writer chose the values and the design.

**Third calculation, `verify/third-calculation-0.20`.** Writer: a helper who has read neither program. The brief lists the equations and orders both programs have in common and the two ways of treating a join, with the numbers of points from FORMULAS.md, since it has to imitate both. This calculation is a measuring tool and never enters Roemer, and its writer does not write Roemer's joins or equations afterwards.

**Brief to the writer, 1 January 2027, 12:14 (rounding in the extraction):** the writer was told Roemer's own measured errors at three steps, that operations which Roemer repeats on J and the angular coordinates at every step are to be tried one at a time, that the filters on the state came in on 21 December and why, and the published papers of the method. Nothing known only from SpECTRE's source is named.
