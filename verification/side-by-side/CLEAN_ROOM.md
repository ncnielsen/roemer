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

## Reader: the helper who prepared the boson star, the scalar field and S-170

Entered 30 December 2026, 22:55, from its own record. It read to find out whether these codes can start our problems, and ran none of them. The plans are [moving-boson-star](moving-boson-star/PLAN.md), [scalar-around-hole](scalar-around-hole/PLAN.md) and [star-s170](star-s170/PLAN.md).

| Code | Part | How much |
|---|---|---|
| ExoZvezda 6ef344c | `SingleBosonStarLevel.cpp`; `SimulationParameters.hpp` of the single star and of the plain superposition; `ComplexPotential.hpp`, `BosonStarParams.hpp`, `SingleBosonStar.hpp` and `.impl.hpp`, `BosonStarHelperFunction.hpp`, `BinaryPlainSuperposition.impl.hpp`, `NoetherCharge.hpp`, `ComplexPhiAndChiExtractionTaggingCriterion.hpp`, `BosonStarSolver.hpp` | **read**, whole |
| the same | `BosonStarSolver.impl.hpp`, all but part of the Runge–Kutta routines; in the other start-data files the lines that name `vars.K` | **read** |
| GRFolres 5700231 | `KerrBH4dST` and `BinaryBH4dST`: `CouplingAndPotential.hpp`, `InitialScalarData.hpp`, `SimulationParameters.hpp`, the level's `.cpp`; `Main_KerrBH4dST.cpp`, lines 20–120; the coupling headers of the tests and the default one; `paper.md` | **read** |
| the same | `ModifiedGravitySimulationParametersBase.hpp`, lines 20–140; `FourDerivScalarTensor.impl.hpp`, lines 545–570 and 655–690, and about 120 single lines of a search (the coupling, the momentum, the Gauss–Bonnet terms) | **read in part** |
| GRChombo 37e6595 | `FixedGridsTaggingCriterion.hpp`, `KerrBH.impl.hpp` | **read**, whole |
| the same | `ApparentHorizon.impl.hpp`, lines 430–560 and 1015–1260; `AHSphericalGeometry.hpp`, 20–140; `SphericalGeometry.hpp`, some 20 single lines; `AHParams.hpp`, 195–260; `PETScAHSolver.impl.hpp`, 150–200; `AHInterpolation.impl.hpp`, 93–99; `SmallDataIO.cpp`, 1–140 and 313–335; `BoundaryConditions.cpp`, lines of a search within 35–47 and 163–294; names of settings in `ChomboParameters.hpp` | **read in part** |
| A public Python star solver by an author of arXiv:2108.11995 (repository `BosonStar`, 4386182) | the solver, its example and its test | **read**, whole |
| Canuda `Scalar` b20c267 | settings, interface, schedule, documentation, README; no program source | settings, guide |
| Canuda `canuda_edgb_dec` ea69a58 | README and file names | names |
| Einstein Toolkit ET_2026_05 | `param.ccl` of `ML_CCZ4`, `CarpetRegrid2`, `CarpetIOScalar`, `TmunuBase`, in part; the component list; a build option file | settings |

**This helper therefore does not write** Roemer's boson stars (start data, boost, evolution), its scalar field with Gauss–Bonnet coupling, or its horizon finder. `moving-boson-star/tools/star.py` is a tool of the comparison, written from the published equations after this reading; it is not to be taken over into Roemer.

## Reader: the helper who prepared the scalar field at spin 0.6

Entered 1 January 2027, from its own record. It wrote [PLAN_SPIN06.md](scalar-around-hole/PLAN_SPIN06.md) with its settings, judge and start script, and ran neither code.

| Code | Part | How much |
|---|---|---|
| GRFolres 5700231 | `KerrBH4dST/params.txt` | **read**, whole |
| the same | `KerrBH4dST`: single lines of a search in `CouplingAndPotential.hpp` (within 16–57: the switch-off and the coupling), `Main_KerrBH4dST.cpp` (within 20–67) and `SimulationParameters.hpp` (63, 93) | **read in part** |
| GRChombo 37e6595 | `FixedGridsTaggingCriterion.hpp`, from line 15 to the end | **read** |
| the same | single lines of a search in `ChomboParameters.hpp` (the size of boxes, within 115–415), `ApparentHorizon.hpp` (32) and `PETScAHSolver.hpp` (within 32–110) | names |
| GRChombo's paper, arXiv:2112.10567 | appendix C and its figure (χ on the horizon against spin) | **read** |
| Our own notes | this register, [PLAN.md](scalar-around-hole/PLAN.md) with its tools, inputs and results, check 9, the guide's chapter on this theory, `plan_5k_sgb.md` | **read** |

Of Roemer's source it had until then opened parts of `solver/examples/new_checks.rs`, which only prints tables, and no equation of the scalar field.

**Later the same day, after the result, for [SCALAR_LISTS.md](scalar-around-hole/SCALAR_LISTS.md), it read both programs:**

| Code | Part | How much |
|---|---|---|
| GRFolres 5700231 | `KerrBH4dST`: `KerrBH4dSTLevel.cpp`, `CouplingAndPotential.hpp`, `SimulationParameters.hpp`, `InitialScalarData.hpp` | **read**, whole |
| the same | `FourDerivScalarTensor.impl.hpp` to line 800 (the scalar's equation, the Gauss–Bonnet term, the start of the linear system), `ModifiedCCZ4RHS.impl.hpp`, `ModifiedPunctureGauge.hpp`, `ModifiedGravitySimulationParametersBase.hpp` | **read** |
| the same | `Tests/FourDerivScalarTensorTest`: single lines of a search | names |
| GRChombo 37e6595 | `FourthOrderDerivatives.hpp`, `GRAMRLevel.cpp` to line 560, `CCZ4RHS.impl.hpp`, `KerrBH.impl.hpp`, `PositiveChiAndAlpha.hpp`, `Lagrange.impl.hpp`, `ApparentHorizon.impl.hpp` to line 420; the outgoing-wave part of `BoundaryConditions.cpp` | **read** |
| the same | `AHInterpolation.impl.hpp` (1–60); searches in `AMRInterpolator.impl.hpp`, `AHParams.hpp`, `ChomboParameters.hpp`, `SimulationParametersBase.hpp` | **read in part** |
| Roemer, as of 299bf2545e5a | `spacetime/sgb`: `equations.rs`, `grid.rs`, `horizon.rs`, `run.rs`, `runfile.rs`; `spacetime/gh`: `grid.rs`, `excision.rs`, `tree.rs`, `stencils.rs`, `data.rs`; parts of `analysis/horizon.rs` and `analysis/sphere.rs` | **read** |

It wrote `tools/sizes.py`, `sizes_small.py` and `sizes_radial.py` after this reading. They give sizes. **They are not the third calculation,** which someone who has read neither program must write, without opening these files.
**This helper therefore does not write** Roemer's scalar field, its Gauss–Bonnet coupling, its excision or its horizon finder.

## Notes passed to writers

[notes/outer-edge.md](notes/outer-edge.md), 26 December: the outer edge of GR-Athena++. Read by a third reader on 29 December; the note itself is not given to any writer. The writer gets only `spec_outer_edge_0.18.md`, which that reader wrote from the equations, papers and Roemer's own model, leaving out what was peculiar to another program. (Entered at the laptop session's word.)

Two texts written before this register describe other codes in words: the table of differences in [star-at-rest/PLAN.md](star-at-rest/PLAN.md), section 4, and [gauge-wave/PLAN.md](gauge-wave/PLAN.md). A writer may read them after a third party has checked them.

## Briefs to writers
**2 January 2027, the scalar field of a hole:** [briefs/scalar-third-2027-01-02.md](briefs/scalar-third-2027-01-02.md), to the writer of a third calculation (branch `verify/scalar-third-0.19`), who has read neither program. Written by the judge, who read for it Roemer's rates, cut-out and boxes in 0.18.0 (`gh/grid.rs`, `gh/excision.rs`, `gh/tree.rs`, `sgb/run.rs`) and the lists in scalar-around-hole/, but no line of GRFolres. It describes Roemer's own method and published equations. Roemer's values are withheld from the writer.

**2 January 2027, the scalar field, Roemer's side:** [briefs/scalar-quiet-inside-2027-01-02.md](briefs/scalar-quiet-inside-2027-01-02.md), to a new writer who has read no other code (branch `feat/scalar-quiet-inside-0.20`). Beside Roemer's source the writer gets one note, `FORM_Q.md` (branch `verify/scalar-third-0.19`, ae7ea91e), by the writer of the third calculation, who has read neither program and does not write Roemer's side.
