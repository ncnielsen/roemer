# 2. Findings

**Nothing here is approved. Ask the Author before you repair anything (rule zero, `00_START_HERE.md`); `01_questions.md` ends with a
form of the question.**

Severity: **high** = wrong results or a wrong published statement with ordinary settings; **medium** = wrong or missing behaviour under conditions that
occur, a gap in the tests of something important, or a large loss of speed or accuracy; **low** = rare, small, or text only.

Evidence: RUN = reproduced by running; MEASURED = a number was measured; READ = from reading only. "Second look" says what a second reviewer did:
ran it again, read the code, or nothing. "In 0.14.0" says whether the finding was already in the release before.

Paths are relative to the root of the repository, lines are those of **0.15.0** (tag `v0.15.0`). `main` was compared by a program at `fff906fa` (25 December 2026, 23:39, local time):
unless an entry says something else, its lines are still there, and where they have moved the entry gives the new numbers. The full reports with method, inputs and
logs are in `subsystems/`.

## Overview

| ID | Severity | Finding | Evidence | Second look | In 0.14.0 | Results change? | Effort |
|---|---|---|---|---|---|---|---|
| GSC-1 | high | The default outer boundary spoils a black hole at rest in the generalized harmonic system | RUN | ran it again | yes | **yes** | S, then S to M |
| VRF-A | high | The judge of the ten checks does not count missing runs | RUN | ran it again | no: came with 0.15 | texts or judges | S |
| VRF-B | high | The same judge passes cut runs, NaN and errors of a million | RUN | ran it again | no: came with 0.15 | texts or judges | S |
| VRF-C | high | By the plan's own definition of a crash, CCZ4 misses rows 4 and 6 at the coarsest grid, and the page says "passed" | READ | read the code | no: came with 0.15 | texts or judges | S |
| KRN-1 | high | On Windows the generalized harmonic and scalar Gauss-Bonnet runs on an NVIDIA card compute wrong numbers without a message | RUN | read the code | yes | no | S |
| HYD-2 | high | With a nuclear table cold matter is deleted at any density: a negative energy is taken for "no matter" | RUN | ran it again | yes | **yes** | S |
| IDA-1 | high | The default solver for moving or spinning punctures leaves data whose mass is wrong by up to 0.6 % and does not converge with the grid | MEASURED | ran it again | yes | **yes** | S for the default, M for three holes |
| IDA-2 | high | `kind = "xcts"` with a compact star returns a different, lighter star and calls it solved | RUN | ran it again | yes | **yes** | S |
| MAG-1 | high | With the default outer edge a magnetised run makes a magnetic field out of nothing, at a rate that no finer grid reduces | RUN | ran it again | yes, and there the repair "gradient" does not exist | **yes** | S |
| GSC-2 | medium | A generalized harmonic run file may put the excised sphere outside the horizon | RUN | ran it again | yes | no | S |
| GSC-3 | medium | No test uses the run file's default settings for a black hole | READ | read the code | yes | no | S |
| GSC-4 | medium | The two tests of the damped-wave gauge pass with its sign reversed | RUN | read the code | yes | no | S |
| GSC-5 | medium | The published "22 % above second order" of the scalar-induced waves is older than a later repair; its test fails now | RUN | read the code | yes | texts or judges | S |
| GSC-6 | medium | A generalized harmonic step takes 5.6 times as long as the same operations need | MEASURED | read the code | yes | no | M |
| VRF-D | medium | Of all judges only one says by its exit code whether the checks passed | RUN | ran it again | partly | texts or judges | S |
| SPT-3 | medium | One grid point with a conformal factor of zero or below turns the rates of a matter field into NaN | RUN | ran it again | yes (no floor there at all) | **yes** | S |
| SPT-4 | medium | With harmonic slicing the outer boundary sends back 17 % of a lapse wave | RUN | ran it again | yes | **yes** | S |
| SPT-5 | medium | No unit test checks the constraint terms of the four right-hand sides | RUN | read the code | yes | no | S |
| HYD-1 | medium | The fluid sees the metric through two second-order averages; with WENO-Z on refined boxes this is nearly the whole error of a star's balance | MEASURED | ran it again | yes | **yes** | M |
| MSH-4 | medium | Every box move drops the time history of the boxes inside it, and the interface then converges at first order | MEASURED | read the code | yes | **yes** | M |
| MSH-3 | medium | The refinement interface is not fourth order, and it is not the likely cause of the failed checks | MEASURED | read the code | yes | **yes** | M |
| RUNL-1 | medium | The results are not forced to the disk before the checkpoints are deleted | RUN | ran it again | yes | no | S |
| RUNL-3 | medium | Finished generalized harmonic and scalar Gauss-Bonnet runs are computed again at every start | RUN | ran it again | yes | no | S |
| ANA-1 | medium | The program gives the strain of the same run with two opposite signs | READ | read the code | yes | **yes** | S |
| MSH-1 | medium | Boxes that merged never part again: two holes that move apart after a close passage lose their fine levels without a message | RUN | read the code | yes | no | S |
| MSH-2 | medium | An adaptive run with many levels can start without its finest level at the holes, and nothing says so | RUN | read the code | yes | **yes** | S |
| MSH-5 | medium | On the processor the filling of the bands is serial and takes a third to a half of a refined step | MEASURED | read the code | yes | no | S |
| MSH-6 | medium | With the default settings an adaptive run lets a moving object out of its fine levels between two regrids | RUN | read the code | yes | no | S |
| HYD-3 | medium | The recovery refuses valid states of a gas with Gamma = 2 that are cold and fast | MEASURED | read the code | yes | no | S |
| MSH-10 | medium | The interpolation of RW-22 would also pay the price for which the cure of the trapped short waves was dropped | MEASURED | read the code | yes | **yes** | S after RW-22 |
| RUNL-14 | medium | `Simulation::run_until`, called again on the same object, starts the clock at zero with the evolved state | RUN | read the code | yes | no | S |
| RUNL-4 | medium | Two processes with one run name in one folder: both report "completed" and one result is lost | RUN | ran it again | yes | no | S |
| RUNL-12 | medium | "Already completed" does not look at the input files: the old result is kept after a star or a table was made again | RUN | read the code | yes | no | S |
| RUNL-6 | medium | A panic in one run ends the whole queue | RUN | ran it again | yes | no | S |
| RUNL-17 | medium | Every key, observer and system is listed by hand in many places, and the second table of keys is partly wrong | READ | read the code | yes | no | L |
| ANA-2 | medium | The finder of a common horizon can return the inner of two surfaces, and the project's reference values are those of the inner one | RUN | ran it again | yes | **yes** | S |
| GPH-1 | medium | On a card a star run hands an extension's per-step observer old data, and one setting also spoils the checkpoint | RUN | read the code | yes | no | S |
| GPH-2 | medium | `verify_matter` says that a device function agrees when it returns NaN | RUN | read the code | yes | no | S |
| IDA-3 | medium | Imported LORENE and FUKA data are refused for valid grids, because the key of a point rounds exact ties | RUN | ran it again | yes | no | S |
| IDA-4 | medium | `kind = "xcts"` with a star and a piecewise polytrope always fails | RUN | ran it again | yes | no | S |
| IDA-5 | medium | Two superposed stars are each about 9 % heavier than asked for at 45 km, and nothing says so | MEASURED | ran it again | yes | **yes** | S to M |
| MEM-1 | medium | On the card every copy of a star's spacetime carries the 11 stress-energy fields: a fifth of the card's memory | RUN | read the code | yes | no | M |
| SPT-7 | medium | Nine tenths of the processor's time per point is differencing; the same bits are possible in less than half the time | MEASURED | read the code | yes | no | M |
| VRF-G | medium | The memory of gravitational waves is called "passed" at one sphere, though the plan asked for both, and three pages do not say that its marks were chosen after a look at the outputs | READ | read the code | yes | texts or judges | S |
| VRF-H | medium | Row 5 of the ten checks is called "passed", although its run in the puncture gauge does what failed row 3 | READ | read the code | no: came with 0.15 | texts or judges | S |
| VRF-I | medium | Most verdicts "passed" cannot be computed again from the repository: only the text of the judge is stored | MEASURED | read the code | partly | no | M |
| MAG-2 | medium | A table of the equation of state is accepted whatever it holds, if the number of values and the axes are right | RUN | read the code | yes | no | S |
| MAG-4 | medium | In a magnetised run the cap on the Lorentz factor and the resets remove rest mass, and the budget shows zero | RUN | read the code | yes | **yes** | S to M |
| MAG-6 | medium | With a table every cell face evaluates the equation of state 6 times where 2 are needed | MEASURED | read the code | yes | no | S |
| MAG-7 | medium | Seven of nine wrong versions of the magnetised fluid pass every test of it that they were run against | RUN | read the code | yes | no | S |
| ANA-5 | medium | The extrapolation of the waves multiplies the error when the wave fronts do not line up, and no note says so | RUN | read the code | yes | **yes** | S |
| ANA-6 | medium | The cut-off frequency of the waves has a fixed floor of 0.01 in code units: slower waves lose their energy without a note | RUN | read the code | yes | **yes** | S |
| ANA-7 | medium | No test sees a factor of 2 in the radiated energy or a wrong sign of the angular momentum that `roemer waves` prints | RUN | read the code | yes | no | S to M |
| GSC-14 | medium | The zone where the scalar Gauss-Bonnet coupling is switched off ends one grid cell inside the horizon and lowers the field outside: the cause of the failed check without spin | RUN | ran it again | yes | texts or judges | S |
| TLS-1 | medium | Cluster: no output names its commit, and two jobs on one worker can run each other's program | RUN | read the code | yes | no | S |
| TLS-2 | medium | Cluster: "check again" computes nothing | RUN | read the code | yes | no | S |
| TLS-3 | medium | Python: `run(text=...)` in a loop keeps only the last result, without a word | RUN | read the code | yes | no | S |
| TLS-4 | medium | The commit in the outputs is wrong after an edit, and in a folder below another repository | RUN | read the code | yes | no | S |
| TLS-5 | medium | The release record says "complete and every suite passed" for a part of the tests | RUN | read the code | yes | no | S |
| TLS-6 | medium | Cluster: one lost connection ends the queue, and a killed job counts as running for ever | RUN | no | yes | no | M |
| TLS-7 | medium | Cluster: without a lock a job can be started twice, and a cancelled one starts all the same | RUN | no | yes | no | M |
| TLS-8 | medium | Cluster: the example job of the guide cannot run | RUN | read the code | yes | texts or judges | S |
| TLS-9 | medium | Cluster: `compare` ends with status 0 when the results differ, and when there is nothing to compare | RUN | read the code | yes | no | S |
| TLS-10 | medium | Cluster: `$` in `build` and `env` is replaced while the script is written | RUN | read the code | yes | no | S |
| TLS-11 | medium | Commands that write over files, among them their own input | RUN | read the code | yes | no | S |
| TLS-12 | medium | No output says on which device it was computed, and the Python module changes the device quietly | RUN | read the code | yes | no | S |
| TLS-14 | medium | The automatic checks run neither the emulated card nor the Python tests, and versions of actions can move | READ | read the code | yes | no | M |
| FLD-1 | medium | A user's matter model gets the box's own coordinates, not the place in space | RUN | read the code | yes | no | M |
| FLD-2 | medium | Nothing compares the mass of a field, or the damping of the Proca constraint, with the coarsest time step | RUN | read the code | yes | no | S |
| FLD-3 | medium | The star solvers return stars that are no solution, or not the one asked for; one integral would tell | RUN | ran it again | yes | no | S |
| FLD-5 | medium | Refined boxes do not follow Proca stars, and nothing says so | RUN | read the code | yes | **yes** | S |
| CCE-1 | medium | `roemer cce --radius` silently replaces the radius recorded in the file | READ | read the code | yes | no | S |
| CCE-2 | medium | A failure late in the characteristic evolution throws away everything computed before it | READ | read the code | yes | no | S |
| GSC-7 | low | In a small box the random initial field has not the amplitude asked for, and nothing says so | RUN | no | yes | no | S |
| GSC-8 | low | A scalar Gauss-Bonnet run file may switch the coupling off entirely inside the excised sphere | RUN | read the code | yes | no | S |
| GSC-9 | low | Three cosmology tests cannot see a wrong normalisation | READ | read the code | yes | no | S |
| GSC-10 | low | The last bin of the gravitational-wave spectrum holds modes whose lattice momentum is rounding error | RUN | read the code | yes | **yes** | S |
| GSC-11 | low | The excised sphere of a moving hole runs ahead of the hole, and the run goes on | RUN | read the code | yes | no | S |
| GSC-12 | low | Periodic test waves are accepted with non-periodic boundaries | RUN | read the code | yes | **yes** | S |
| GSC-13 | low | Two sentences of the guide on these systems are out of date | READ | read the code | yes | texts or judges | S |
| VRF-E | low | `new-checks-0.15/judge.py` still has the NaN fault that was repaired in its copy | RUN | ran it again | no: came with 0.15 | texts or judges | S |
| VRF-F | low | The merger-time mark 7a depends on an assumed order of convergence | RUN | no | yes | texts or judges | S |
| SPT-1 | low | CCZ4 and Z4cc are one and the same system in this code | RUN | ran it again | yes | texts or judges | S |
| SPT-2 | low | A "frozen" lapse or shift is changed by the dissipation and by the outer boundary | RUN | read the code | yes | **yes** | S |
| SPT-6 | low | The conformal connection is zero on the two outer layers after the initial data are filled in | RUN | read the code | yes | texts or judges | S |
| MUL-1 | low | A connection that breaks while the cable is being timed frees card memory under a running copy | RUN | read the code | no: came with 0.15 | no | S |
| MUL-2 | low | When the first computer's run fails, the second reports success | RUN | read the code | no: came with 0.15 | no | S |
| MUL-3 | low | Any connection from the right address uses up the waiting helper | RUN | read the code | no: came with 0.15 | no | S |
| MUL-4 | low | Silent strangers are turned away one after another; 40 of them keep the right computer out | RUN | read the code | no: came with 0.15 | no | S |
| MUL-5 | low | Orders that do not fit the plan end the helper with a panic, not with its error | RUN | read the code | no: came with 0.15 | no | S |
| KRN-2 | low | A zero in the options of the atmosphere means zero on the processor and "not given" on the card | RUN | read the code | yes | no | S |
| KRN-3 | low | The MC limiter hides a NaN of the left neighbour on the card and passes it on on the processor | RUN | read the code | yes | no | S |
| KRN-4 | low | A failed recovery at point 2^31 - 1 or beyond is not noticed, or named at a wrong point | RUN | read the code | yes | no | S |
| KRN-5 | low | One library function in one kernel need not give the processor's last bit | READ | read the code | yes | **yes** | S |
| KRN-6 | low | A deliberate mistake for a test stands in a production kernel | READ | read the code | no: came with 0.15 | no | S |
| MSH-7 | low | A refined box of 9 points, the default smallest size, has no effect on its parent | RUN | read the code | yes | **yes** | S |
| MSH-8 | low | Correct layouts are refused at random once coordinates exceed about 10,000 | RUN | read the code | yes | no | S |
| MSH-9 | low | When boxes merge, a point in the interpolated edge of one box and inside the other takes the edge's value | READ | read the code | yes | **yes** | S |
| HYD-4 | low | A pressure below the floor is reported as a failed recovery | RUN | read the code | yes | **yes** | S |
| HYD-5 | low | A hybrid gas close to the causal limit: a second solution, or none, is returned without an error | MEASURED | no | yes | no | S |
| HYD-6 | low | The positivity limiter guarantees a positive density in one dimension only | READ | read the code | yes | texts or judges | S |
| HYD-7 | low | A star on one level and a star on a tree use two different fluid codes | READ | read the code | yes | **yes** | M |
| HYD-8 | low | tau is formed by a subtraction and loses digits in cold gas | MEASURED | read the code | yes | **yes** | S |
| RUNL-5 | low | Output times are added up: after some thousand outputs rows come one step late or are missing | RUN | read the code | yes | no | S |
| RUNL-7 | low | Values outside every sensible range are accepted | RUN | read the code | yes | no | S |
| RUNL-8 | low | Keys that are accepted and do nothing, not on the list of such keys | RUN | read the code | yes | no | S |
| RUNL-9 | low | An error while writing a checkpoint ends a run that could go on | RUN | read the code | yes | no | S |
| RUNL-10 | low | The checksum, not the disk, sets the speed of checkpoints | MEASURED | read the code | yes | no | S |
| RUNL-2 | low | After a fall-back the damaged checkpoint is moved over the good older one | RUN | read the code | yes | no | S |
| RUNL-15 | low | `Simulation::checkpoint` resumes with another time step or spacing when the text given by the caller is the same | RUN | read the code | yes | no | S |
| RUNL-13 | low | Refusals to resume give the wrong advice | RUN | read the code | yes | no | S |
| RUNL-11 | low | Some errors in the current checkpoint do not fall back to the older one | RUN | read the code | yes | no | S |
| RUNL-16 | low | Two things that only an extension's observer can meet | READ | read the code | yes | no | S |
| GPH-3 | low | An error of the card is rarely reported as one, on star runs never, and one call panics | RUN | read the code | partly: the panic, not the kinds | no | S to M |
| GPH-4 | low | When boxes merge, old and new boxes are on the card together; a card that is full at that moment ends a run that would fit | MEASURED | read the code | yes | no | S |
| GPH-5 | low | For stars the memory foretold for the merger is an upper bound but is printed as the need | MEASURED | read the code | yes | no | S |
| GPH-6 | low | Small points in the card's host code | READ | read the code | yes | no | S |
| IDA-6 | low | The spectral solver does not say how accurate it is, nor what the masses of the holes are | MEASURED | read the code | yes | no | S |
| IDA-7 | low | The importers refuse a speed above that of light also where there is no matter | RUN | read the code | no: came with 0.15 | no | S |
| IDA-8 | low | A star with Gamma close to 1 uses up all memory | RUN | read the code | yes | no | S |
| IDA-9 | low | Small gaps in the readers of LORENE and FUKA files, and one stale line | RUN | read the code | not compared | no | S |
| SPT-8 | low | A Runge-Kutta step makes five copies of the state and updates them on one thread | MEASURED | read the code | yes | no | S |
| SPT-9 | low | The same `kappa1` damps twice as fast in Z4c as in CCZ4, and the guide gives one rate for both | RUN | read the code | yes | texts or judges | S |
| SPT-10 | low | Small errors in texts about the grid and the floor | READ | read the code | yes | texts or judges | S |
| MUL-6 | low | Two builds with the same version and kernels but different code may work together on one run | READ | read the code | no: came with 0.15 | no | S |
| MUL-7 | low | The memory estimate leaves out what a move of boxes needs; the planner's margin just covers it | MEASURED | read the code | no: came with 0.15 | no | S |
| VRF-J | low | The release test skips values that are not finite, so a value "at 100 M" can be one of another time | READ | read the code | yes | no | S |
| ANA-3 | low | One of the two ways to a horizon lacks the last test of the other | READ | read the code | yes | no | S |
| ANA-4 | low | Uneven times are interpolated from four samples that end at the interval instead of lying about it | READ | read the code | yes | **yes** | S |
| MAG-3 | low | NaN passes the project's logarithm, power and table look-up as an ordinary number, and a NaN of the electron fraction is never noticed | RUN | read the code | yes | no | S |
| ANA-8 | low | The index file for ParaView is written anew at every output: 9 GB for 1,000 outputs | MEASURED | read the code | yes | no | S |
| ANA-9 | low | Spin and mass of a hole are taken about the puncture, not about the centre of the horizon | RUN | read the code | yes | **yes** | S |
| ANA-10 | low | In star runs the horizon's `l_max` is 4 unless given; the guide says 6 | READ | read the code | yes | texts or judges | S |
| ANA-11 | low | With the default observer the Python module gives no strain and does not say why | RUN | read the code | yes | no | S |
| ANA-12 | low | The energy of the `psi4` observer is of second order in the coarse time step | RUN | read the code | yes | **yes** | S |
| ANA-13 | low | The linear momentum of the waves is missing; when it is added, it must come from the modes at infinity | RUN | read the code | yes | no | S |
| ANA-14 | low | A comment promises the wrong multipoles for a Kerr hole | RUN | read the code | yes | texts or judges | S |
| MUL-8 | low | Two small points in the code for several cards | READ | read the code | no: came with 0.15 | no | S |
| GSC-15 | low | The failed gauge-wave check has one cause, and its stored numbers show it: a common factor whose logarithm grows as A^2 h^4 t^2 | RUN | ran it again | yes | texts or judges | S |
| VRF-K | low | The failed check of the moving boson star asks for a speed that the standard gauge cannot give | RUN | ran it again | no: a check of 24 December | texts or judges | S |
| TLS-13 | low | Scripts for cards that end well without a test | RUN | no | yes | no | S |
| TLS-15 | low | `cluster add` accepts what cannot work | RUN | read the code | yes | no | S |
| TLS-17 | low | Small things in the tools | READ | no | yes | no | S |
| FLD-4 | low | The constraints of the first-order forms of the fields are neither damped nor measured | RUN | no | yes | no | M |
| FLD-6 | low | `verify_matter` blames right kernels on a periodic grid | RUN | read the code | yes | no | S |
| FLD-7 | low | Massive waves are reflected at the outer edge | READ | ran it again | yes | texts or judges | S |
| FLD-9 | low | Small things in the fields | RUN | no | yes | no | S |
| CCE-3 | low | `--l-max 1`, `--radial 1`, `--l-out 0` and `--l-out 1` end in a panic, the last two after the whole evolution | READ | read the code | not compared | no | S |
| CCE-4 | low | The head of `equations.rs` says that angular derivatives are taken at fixed y; the caller converts them to fixed Bondi radius | READ | no | not compared | texts or judges | S |

## Severity high

### GSC-1. The default outer boundary spoils a black hole at rest in the generalized harmonic system

- **Where:** `solver/src/spacetime/gh/grid.rs:531-557`, `gpu/src/gh.cu:326-348`, `solver/src/spacetime/gh/runfile.rs:238`
- **What happens:** The outgoing-wave rule is applied to all fields, also to the stored gauge source and to the static part of the metric. Repeated with the guide's own run file on one level (h = 0.4, faces at 6.4 M): with the default `radiative` the constraint grows to 2.0e-3 at t = 15 M without a sign of stopping and the horizon's irreducible mass falls from 0.9994 to 0.9775; with `boundary = "fixed"` it stays at 1.2e-4 and 0.9993. In a longer run on the guide's grid of 41 points the mass falls to 0.896 at t = 50 M; at t = 100 M the error of the metric is 0.70. It converges at about first order only.
- **Proposed change:** At once: `fixed` as the default for a hole at rest, and in the guide's example. Then: apply the rule to the departure from the initial data (RW-21); tried: the mass stays at 0.9990 at t = 50 M. (results change; effort S, then S to M)
- **Related:** candidate for the open question in docs/guide/src/generalized-harmonic.md:146-147

### VRF-A. The judge of the ten checks does not count missing runs

- **Where:** `verification/ten-checks/scripts/judge.py:36-39`
- **What happens:** With an empty folder it prints "marks: 0 pass, 0 fail" and ends with code 0; with all 36 CCZ4 files removed "80 pass, 0 fail". The stored judgement of 23 December has all 162 marks, so the published verdicts are not touched.
- **Proposed change:** Every mark of a missing run is a miss; the total is always 162; exit code 1 unless all pass. (no solver result changes; texts, judges or published statements do; effort S)

### VRF-B. The same judge passes cut runs, NaN and errors of a million

- **Where:** `verification/ten-checks/scripts/judge.py:29-36`, `verification/ten-checks/scripts/judge.py:65`
- **What happens:** None of 13 further planted faults in invented data is caught, for example: runs that stop at T = 101 where 145 to 300 were asked, NaN in late rows, an error of 10^6 in rows 4a, 5a, 6a, a wave that runs ahead instead of behind.
- **Proposed change:** As VRF-A; the plan's own definition of a crash applied to every row. (no solver result changes; texts, judges or published statements do; effort S)

### VRF-C. By the plan's own definition of a crash, CCZ4 misses rows 4 and 6 at the coarsest grid, and the page says "passed"

- **Where:** `verification/ten-checks/plan_marks.md:37`, `verification/ten-checks/results/judge.txt:105`, `verification/ten-checks/README.md:17-19`
- **What happens:** The plan calls an error above 1 a crash and asks for no crash to T = 1000 at every grid. The stored error of g_xx at the coarsest grid is 2.19 (row 4) and 13.4 (row 6). The judge applies the limit to Z4c and not to CCZ4. For fairness: the same plan says of the published run "that run lives but is wrong", so its author may have meant "finite".
- **Proposed change:** One sentence on the page: passed at the two finer grids; at the coarsest the error exceeds 1. (no solver result changes; texts, judges or published statements do; effort S)

### KRN-1. On Windows the generalized harmonic and scalar Gauss-Bonnet runs on an NVIDIA card compute wrong numbers without a message

- **Where:** `gpu/src/gh.cu:366`, `gpu/src/gh.cu:381`, `gpu/src/gh.cu:396`, `gpu/src/gh.cu:409-410`, `gpu/src/gh.cu:420`, `gpu/src/gh.rs:82-108`
- **What happens:** These kernels read lists of point numbers as `const long*`; the host uploads 64-bit numbers. NVIDIA's compiler for kernels gives `long` 32 bits on Windows (NVRTC User Guide, "Integer Size"), so the kernel takes the two halves of a number for two numbers. Shown on Linux by compiling the same kernels with a 32-bit type: the steps report success and 63,410 to 98,260 of 117,912 values differ after two steps, by up to 0.27; with 64 bits none differs. No Windows machine was available. Other kernels take no such lists. The project tests on Windows (`gpu/test_on_windows.ps1`) and the cluster has Windows workers.
- **Proposed change:** One 64-bit type for all kernel indices (`long long`) and a test that no kernel text contains a bare `long`. Until then refuse these two systems on a card on Windows. (every result keeps its bits; effort S)

### HYD-2. With a nuclear table cold matter is deleted at any density: a negative energy is taken for "no matter"

- **Where:** `solver/src/hydro/fluid3d.rs:678-681`, `solver/src/hydro/fluid3d.rs:784`, `solver/src/hydro/mhd.rs:625`, `solver/src/hydro/prolong_fallback.rs:41`, `gpu/src/fluid.cu:173`, `gpu/src/fluid.cu:217`, `gpu/src/fluid.cu:247`, `gpu/src/mhd.cu:439`
- **What happens:** A cell with `tau <= 0` becomes atmosphere, whatever its density. In a table the specific energy of bound matter is negative (that is why the tables store ln(eps + shift)), so cold matter at rest has tau = rho eps < 0. Gamma-law and hybrid gases have eps >= 0 and are not touched.
 Repeated by the lead with the program and a table made independently (cold polytrope K = 100, Gamma = 2, a thermal part, and a constant taken off eps, which changes neither the pressure nor the first law). Star at rest, rho_c = 1.28e-3, finest spacing 0.5, `failed_recovery = "keep_density"`; rest mass deleted through this path:

 | taken off eps | in the first step | by t = 5 | cells reset by t = 5 |
 |---|---|---|---|
 | 0 | 0 | 0 | 0 |
 | 0.0012 (1.1 MeV per baryon) | 5.6e-4 of the mass | 6.0e-4 | 11,064 |
 | 0.009 (8.4 MeV, as for iron) | **2.7 %** | **3.4 %** | 68,400 |

 The recovery for tables itself, called with the same numbers, returns the right state. With the check changed to `tau <= -s D` (s: the table's energy shift) nothing is lost (0 cells, by the reviewer).
 The project's own runs show it with the real table: 9,082 and 17,643 cells at the import of the frontier merger, and to t = 2400 a loss of 9.0e-3 on the coarse and 3.2e-2 on the finer grid (`verification/frontier-bns/results/g2_stageA/README.md:17`), 1.1 % of the stars. The coordination notes asked for the cause and explained it as "the import's surface cells". The two grids whose separations are compared have lost different amounts of matter.
- **Proposed change:** Compare with the lowest energy a state can have: `tau <= -s D`, with s = 0 for every other equation of state (from eps >= -s no physical state is refused). Or change the unit when the table is read (rho' = rho (1 + eps_min)), so that eps >= 0; then the fluid needs no change, but every rest mass changes by that factor. Add the round trip of a table with negative eps as a test: every table in the tests has shift 0. (results change; effort S)
- **Related:** new; explains the open question in `coordination.md` of 20 and 21 December

### IDA-1. The default solver for moving or spinning punctures leaves data whose mass is wrong by up to 0.6 % and does not converge with the grid

- **Where:** `solver/src/run/runner.rs:284-317`, `solver/src/initial_data/punctures.rs:140-181`, `solver/src/run/runfile.rs:1697`. On `main`: `solver/src/run/runfile.rs:1704`.
- **What happens:** The source of the puncture equation sits within about one bare mass of each hole. The coarsest box has a spacing of several masses, cannot see it, and still gives the boundary values to the next box, and so on inwards; nothing goes back. For the reference binary R1 the exact mass is 0.99570 (spectral solver, which was checked against independent programs to ten digits):

 | spacing of the coarsest level | run file | mass of the data far out | error of the correction u |
 |---|---|---|---|
 | 2 | `binary_r1.toml` | 0.99132 | -14.8 % |
 | 5/3 | `binary_r1m.toml` | 1.00144 | +19.3 % |
 | 4/3 | `binary_r1f.toml` | 0.99188 | -12.9 % |
 | 1 | | 0.99518 | -1.8 % |

 The sign depends on where the holes fall between the points, so the three runs of the resolution series start from data that differ by 1 % and do not converge. The missing mass sits as a violation of the constraints at the edges of the boxes (for R1 -4.2e-3 in three edges, against -4.4e-3 missing).
 Repeated by the lead with the program: ADM observer at r = 60, one step: 1.01609 with the default, 1.02069 with `solver = "spectral"`, difference -4.6e-3.
 **How much it matters:** little for the holes (u is off by 8e-5 there; the project found the same merger time with spectral data). It does for energy balances and for convergence tests. The balance "0.997 against 0.996 (0.1 %)" of the R1 page uses the paper's mass. The data of its three runs have 0.9913, 1.0014 and 0.9919 far out, so with them it cannot be checked to better than about 0.5 %. 18 of the 22 run files with momenta or spins use the default; `roemer check` says nothing.
- **Proposed change:** `solver = "spectral"` as the default for one or two holes, and drop the other for them in format 4. It costs the same (24 s against 23 s of processor time for R1), and with fewer modes, chosen by its own error estimate, a third of that. For three or more holes take the source of a coarse box from the finest box that covers the cell. (results change; effort S for the default, M for three holes)

### IDA-2. `kind = "xcts"` with a compact star returns a different, lighter star and calls it solved

- **Where:** `solver/src/run/runner.rs:448-452`, `solver/src/initial_data/xcts.rs:1041-1066`
- **What happens:** For a given density the equation has two solutions. Newton starts from flat space and finds the weaker one as soon as the star is compact enough. Repeated by the lead with the program (K = 100, Gamma = 2, 41 points, spacing 0.5), rest mass on the grid at the start:

 | central density | `kind = "tov"` | `kind = "xcts"`, the same star |
 |---|---|---|
 | 3.4e-3 | 1.797 | 1.518 |
 | 7.993e-3 (the unstable star of the collapse tests) | 1.535 | **0.597** |

 Both runs end with "completed". The residual is 1e-13, a finer grid gives the same wrong star, and the constraints hold, because both solutions satisfy them; the star is not in equilibrium. A star that is still stable (3.0e-3) is already 2 % too light.
- **Proposed change:** Hand over the rescaled sources psi^8 rho and psi^8 S with the star's own psi, and `psi_power() = 8`: the solver supports it, its documentation names the reason (`xcts.rs:166-170`), and nothing uses it. Tried: the right star in all 13 cases up to M/R = 0.32, in fewer steps. (The star's own fields as first guess are not enough: near the density where the two solutions meet it can still fail.) Also stop when the mass of the result differs from the star's by more than a few per cent; the log prints the mass of the star that was asked for, not of the one on the grid. Together with IDA-4. (results change; effort S)

### MAG-1. With the default outer edge a magnetised run makes a magnetic field out of nothing, at a rate that no finer grid reduces

- **Where:** `solver/src/hydro/mhd.rs:139`, `solver/src/hydro/fluid_tree.rs:254`, `solver/src/hydro/fluid_tree.rs:694-697`
- **What happens:** A vector potential that is the gradient of a function has no magnetic field, and a passing gauge wave is exactly that. The default rule (`a_outer = "extrapolate"`) continues every component beyond the edge with a constant slope. The component along the normal and those along the edge then belong to two different functions, and the ghost layers hold a field of the size spacing times a third derivative. The upwind term of the edge field divides by the spacing again, so the false field grows inside at a rate that does not depend on the spacing.

 | gauge wave of amplitude 1, no field at the start | 17 points | 25 | 33 | 65 |
 |---|---|---|---|---|
 | rate of the field in the outer active layers, `extrapolate` | 1.67 | | 1.74 | 1.74 |
 | the same, `gradient` | 5e-14 | | 2e-13 | 6e-13 |
 | largest field at t = 3 after a pulse, `extrapolate` | 0.28 | 0.29 | 0.25 | |
 | the same, `fixed` | 1.0 | 1.6 | | |
 | the same, `gradient` | 3e-15 | | 9e-15 | |

 Repeated by the lead with a separate program in two dimensions (`evidence/lead/gauge_edge.py`): rate 3.4, 3.1, 3.0, 2.9 at 17, 33, 65, 129 points with `extrapolate`, growing with the square of the resolution with `fixed`, exactly 0 with `gradient`. The reason is algebra: with the normal component constant and the others linear, all of them belong to one function, whatever the gauge wave.
 A field that really leaves the box (a magnetised blob, against a box twice as large, t = 2): error 10 % with `extrapolate`, 5.9 % with `gradient`, 17 % with `fixed`. So `gradient` is not worse for real waves either.
 The fault itself is known. The CHANGELOG, the guide and `plan_options.md` name it, the guide advises `"gradient"`, and a comment in the test of the outer edge already says, from 17 and 25 points, that the field does not vanish with the spacing. On 25 December the project showed that it is the cause of the failed blind check of the magnetised star (magnetic energy outside the star 1.5e-2 by default, 1.5e-16 with `"gradient"`), and six runs on a card are queued for the Author's decision. New here: the rate up to 129 points, so no resolution study can bound it; that `"fixed"` is worse the finer the grid; the comparison for a real field; and the reason why `"gradient"` is right for every gauge wave.
- **Proposed change:** `"gradient"` as the default, and no `"fixed"` for runs (RW-27). (results change; effort S)
- **Since 0.15.0:** the project has shown the cause of the failed blind star (above); the default is unchanged, the Author decides after six runs on a card.
- **Related:** CHANGELOG of 0.14 and 0.15; option 5 of `plan_options.md` (branch `plan/options-0.16`), whose runs with a binary and a refined star are still to come

## Severity medium

### GSC-2. A generalized harmonic run file may put the excised sphere outside the horizon

- **Where:** `solver/src/spacetime/gh/runfile.rs:311`, `solver/src/spacetime/sgb/runfile.rs:120-129`
- **What happens:** `radius = 3.0` for a hole of mass 1 (horizon at 2): `roemer check` accepts it, the run completes without a warning, and the horizon observer reports a hole of mass 0.962. In another set-up the constraint columns are NaN. For spin 0.9 a radius of 0.5 leaves the ring singularity on the grid. The reader of scalar Gauss-Bonnet files refuses both.
- **Proposed change:** One shared function for the `[excision]` table: |spin| < radius < horizon radius for a sphere. (every result keeps its bits; effort S)
- **Related:** C-9

### GSC-3. No test uses the run file's default settings for a black hole

- **Where:** `solver/src/spacetime/gh/tests.rs:284`, `solver/src/spacetime/gh/tests.rs:457`
- **What happens:** Every test of a hole sets the exact solution at the edge, no shift term and copy reach 2; a run file sets the radiative rule, the shift term and reach 3. This is why GSC-1 stayed unseen.
- **Proposed change:** Build the long-time test from a run file's text with every key at its default. (every result keeps its bits; effort S)

### GSC-4. The two tests of the damped-wave gauge pass with its sign reversed

- **Where:** `solver/src/spacetime/gh/tests.rs:67-120`
- **What happens:** The tests compute their reference with the code's own gauge function and subtract it. With the sign reversed a homogeneous slice runs away at t = 2.8 and both tests still pass. The gauge itself is right today (2.2e-12 against its own ordinary equations).
- **Proposed change:** Add the homogeneous slice as a test (30 lines, milliseconds). (every result keeps its bits; effort S)

### GSC-5. The published "22 % above second order" of the scalar-induced waves is older than a later repair; its test fails now

- **Where:** `docs/guide/src/cosmology.md:166-169`, `solver/src/spacetime/cosmology/tests.rs:433-445`
- **What happens:** At 16 points per side the excess is now -0.044 instead of +0.10 to +0.35. The fluid's face values were corrected afterwards (commit 7a261c0b, 20 December). The ignored test `sigw_excess_is_truncation` fails.
- **Proposed change:** Repeat 16, 32 and 64 points, correct guide and comments, fix new marks before the run. (no solver result changes; texts, judges or published statements do; effort S)
- **Related:** VER-4; the note in release_gate_0.11.md

### GSC-6. A generalized harmonic step takes 5.6 times as long as the same operations need

- **Where:** `solver/src/spacetime/gh/grid.rs:387-462`, `solver/src/spacetime/gh/tree.rs:181-210`
- **What happens:** 38.5 against 6.9 microseconds per point and step (one thread, median of 9), same bits in 862,488 values. The cost is the general index function in every stencil, not the dynamic call (0.8 of 9.2 microseconds).
- **Proposed change:** Use the rearranged loops of `evidence/gh-sgb-cosmo/fast.rs`; scalar Gauss-Bonnet gains 1.8 times. (every result keeps its bits; effort M)
- **Related:** C-4, C-23, C-25

### VRF-D. Of all judges only one says by its exit code whether the checks passed

- **Where:** `verification/ten-checks/scripts/judge.py`, `verification/soft-checks/tools/judge.py`, `verification/soft-checks/tools/judge_second.py`, `verification/published-ricci/judge.py`, `verification/frontier-bns/tools/gate_check.py`, `verification/new-checks-0.15/judge.py:219`, `verification/blind-checks-0.15/judge.py:205`
- **What happens:** The judge of the soft checks prints 12 marks as "OUTSIDE" on the repository's own files and ends with code 0; those of the ten checks, the published comparison and the neutron-star gate end with 0 too. `new-checks-0.15` and `blind-checks-0.15` return 1 when a run is missing, but not when a mark is missed. Two judges leave out marks without a line "not judged" when an argument is missing. Only `judge_new_check.py` (magnetised star) returns its verdict.
- **Proposed change:** RW-4: code 0 only when every mark is met; different codes for missed and not judged. (no solver result changes; texts, judges or published statements do; effort S)

### SPT-3. One grid point with a conformal factor of zero or below turns the rates of a matter field into NaN

- **Where:** `solver/src/spacetime/z4c_grid.rs:834`, `gpu/src/z4c.cu:728`. On `main`: `solver/src/spacetime/z4c_grid.rs:835`.
- **What happens:** In vacuum such a point is replaced by a floor and the run goes on. With a Maxwell, scalar or Proca field the raw value is used, and all rates of the point are NaN. `chi_floor.rs:3-4` says that the Maxwell field has the floor.
- **Proposed change:** Use the same floor (RW-24). (results change; effort S)

### SPT-4. With harmonic slicing the outer boundary sends back 17 % of a lapse wave

- **Where:** `solver/src/spacetime/z4c_grid.rs:914`. On `main`: `solver/src/spacetime/z4c_grid.rs:915`.
- **What happens:** The boundary assumes the speed of 1+log slicing for every slicing. In a one-dimensional model 17.0 % is reflected, with the right speed 0.17 %; on the code's own grid the echo at the centre is 5 to 10 times larger.
- **Proposed change:** Speed from the slicing (RW-23). (results change; effort S)
- **Related:** `plan_outer_boundaries.md` point 3

### SPT-5. No unit test checks the constraint terms of the four right-hand sides

- **Where:** `solver/src/spacetime/z4c.rs:1045-1860`
- **What happens:** 15 of 15 wrong versions (a sign, a factor or a missing constraint term) pass all 11 unit tests; two controls (a halved damping, a sign in a term that vanishes nowhere) are caught. The golden runs would notice a changed bit for Z4c and BSSN, not for CCZ4, and never say whether the old bit was right. The terms are right today.
- **Proposed change:** Reference points (RW-1). (every result keeps its bits; effort S)
- **Related:** PLAN-9

### HYD-1. The fluid sees the metric through two second-order averages; with WENO-Z on refined boxes this is nearly the whole error of a star's balance

- **Where:** `solver/src/hydro/fluid_cells.rs:541-598`, `solver/src/hydro/fluid3d.rs:792-806`
- **What happens:** Force imbalance of a star at rest at r = 4, h = 0.5: 6.3e-3 today, 7.6e-5 with fourth-order interpolation at cells and faces (WENO-Z); 1.07e-2 and 4.2e-3 with MC. The rates of a moving star become 5 to 6 times more accurate, and the shift of the central density of a star at rest 5 to 17 times smaller (table in 04_numerics.md, 4.2). On one level the cells sit on the points and only the second average exists: the force left is 6 times smaller there. The project's option with four cells at the faces therefore helps on one level (0.58 of today's error) and does harm on boxes (1.05), while fourth order from the points at both places leaves 0.09 on boxes. The error converges away at second order and is no numerical drag, so it does not explain the merger time by itself.
- **Proposed change:** RW-20. Repair both places together: correcting the faces alone makes the balance worse. An independent program of the lead reviewer (own star, exact pressure) gives the same numbers: 6.6e-3 with the averages, 1.9e-4 without. (results change; effort M)
- **Related:** the trace of the star at rest (branch verify/trace-tools-0.16)

### MSH-4. Every box move drops the time history of the boxes inside it, and the interface then converges at first order

- **Where:** `solver/src/mesh/refinement_tree.rs:594-661`, `solver/src/mesh/refinement.rs:108-111`
- **What happens:** The band of a child needs three parent states; after a move the oldest is gone and the next parent step uses a straight line. With a move every 16 parent steps the order falls from 2.4 to 1.1. At the resolutions of today's runs nothing changes.
- **Proposed change:** RW-22 (needs no history). Stopgap: keep the overlap of the old state. (results change; effort M)
- **Related:** S-4

### MSH-3. The refinement interface is not fourth order, and it is not the likely cause of the failed checks

- **Where:** `solver/src/mesh/refinement.rs:104-134`
- **What happens:** The reflected signal falls at order 2 to 3. The better scheme gains 1.2 times at 18 points per wavelength and 12 times at 142. At the resolutions of today's runs the interface's error is 20 times below the coarse grid's own.
- **Proposed change:** RW-22. (results change; effort M)
- **Related:** cause (c) and S-4 of the science review of 24 December: weakened by this

### RUNL-1. The results are not forced to the disk before the checkpoints are deleted

- **Where:** `solver/src/run/output.rs:135-140`, `solver/src/run/drive.rs:326-347`
- **What happens:** A trace of a finishing run shows: write the temporary file, rename it, delete the checkpoints, with no `fsync` between. After a power cut the run can have lost both. The checkpoints themselves are written with care.
- **Proposed change:** `sync_all` on the file and its folder before the checkpoints go, as `checkpoint::save` does. (every result keeps its bits; effort S)

### RUNL-3. Finished generalized harmonic and scalar Gauss-Bonnet runs are computed again at every start

- **Where:** `roemer/src/cli.rs:772-780`, `roemer/src/cli.rs:332-360`
- **What happens:** `roemer run` skips a completed run of every other kind and says so in its help. These two kinds start again and replace the output.
- **Proposed change:** Use `skip_reason` for them too; or one reader for every run (D86). (every result keeps its bits; effort S)
- **Related:** C-16, D86

### ANA-1. The program gives the strain of the same run with two opposite signs

- **Where:** `solver/src/analysis/waveforms.rs:21`, `solver/src/cce/cli.rs:99`, `docs/guide/src/null-infinity.md:75-77`, `docs/guide/src/python.md:112-113`
- **What happens:** `roemer cce` writes h with Psi4 = -d2h/dt2. `roemer waves` and the Python function `waves` write the double integral of the same Psi4, which is -h, and call it "h = h+ - i hx" too. One page of the guide says so; the page of the Python package and the code do not.
- **Proposed change:** One sign for both in 0.16 (the last breaking changes), or the note at every place that names the strain. (results change; effort S)

### MSH-1. Boxes that merged never part again: two holes that move apart after a close passage lose their fine levels without a message

- **Where:** `solver/src/mesh/refinement_tree.rs:92-95`, `solver/src/mesh/refinement_tree.rs:640-712`
- **What happens:** A merged box follows the mean of the objects inside it and no function splits a box. Two holes that approach to half a separation of 0.4 and part again fall from level 4 to level 2, a spacing four times too coarse, and every update reports success. It concerns chains of boxes (`[grid.chains]`) in eccentric orbits, fly-bys and grazing collisions. Adaptive grids with `puncture_points` build their boxes anew and do part.
- **Proposed change:** Now: an error or a note and an output column when a followed object is no longer on the finest level it started on. In a rewrite: derive the boxes from the objects at every update; overlapping cubes are joined for that update only. (every result keeps its bits; effort S)

### MSH-2. An adaptive run with many levels can start without its finest level at the holes, and nothing says so

- **Where:** `solver/src/run/runner.rs:160-193`
- **What happens:** The first layout is made by at most four passes, and a pass adds at most one level where there was no box. With 8 levels of 41 points and holes at +-10.03 the run starts with level 6 of 7 at both holes; with 7 levels and a hole at 45 % of the half-width the same happens. `roemer check` accepts the file. The first regrid of the run then makes the finest box by interpolation across a puncture, where the exact initial data could have been used.
- **Proposed change:** Repeat until nothing changes (at most as often as there are levels), and stop with an error if a tagged object is not covered on the finest level. (results change; effort S)

### MSH-5. On the processor the filling of the bands is serial and takes a third to a half of a refined step

- **Where:** `solver/src/mesh/refinement.rs:104-134`
- **What happens:** The interpolation weights are computed again for every point, field and time. 48 ms against 53 ms for the right-hand side at 33 points per side, 444 against 1,190 ms at 81. With the weights made once per axis the same bits take a twelfth of the time. A whole coarse step of three levels of 33 points: 5.07 s becomes 2.99 s of processor time on one thread, same bits after seven steps. By calculation a step on 4 threads becomes 2.2 to 4.3 times faster.
- **Proposed change:** (1) Weights once per axis, all fields together, parallel over the band (about 40 lines). (2) Interpolate once per step of the parent and keep the values; every stage only combines them (RW-15, tried on the emulated card with equal bits). (every result keeps its bits; effort S)
- **Related:** C-23, now with numbers

### MSH-6. With the default settings an adaptive run lets a moving object out of its fine levels between two regrids

- **Where:** `solver/src/mesh/refinement_tree/adaptive.rs:146`, `solver/src/run/runfile.rs:1619`. On `main`: `solver/src/run/runfile.rs:1626`.
- **What happens:** Every level is regridded every 4 coarse steps, but the buffer is two parent cells of each level, so it shrinks with the level. A region of 3 cells around an object at half the speed of light sticks out of level 4 in 50 % of the coarse steps, at the speed of light in 98 %. In 720 random regrids 39 tagged centres had no finest box and the regrid's report did not count them.
- **Proposed change:** `roemer check` compares speed times regrid interval with the buffer of the finest level and says what to raise; later regrid each level at its own steps. (every result keeps its bits; effort S)

### HYD-3. The recovery refuses valid states of a gas with Gamma = 2 that are cold and fast

- **Where:** `solver/src/hydro/eos.rs:820-846`
- **What happens:** States with a pressure of 1e-5 of the density: none refused up to a Lorentz factor of 5, 61 % at 8 to 12, 99 % at 30 to 50. At 1e-7 the refusals start at a Lorentz factor of 3 (16 %). With Gamma = 5/3 almost none. The answer exists: a bisection finds it to 7e-16 of the energy. Once the pressure is below the last digit of the energy, a Newton step for Gamma = 2 swings to the other side of the answer and never settles. The run ends with "con2prim did not converge" or replaces the state.
- **Proposed change:** Accept a step of a few last digits of the energy, or use one bracketed solver for all equations of state (the tables have one). Recoveries that converge today keep their bits. (every result keeps its bits; effort S)

### MSH-10. The interpolation of RW-22 would also pay the price for which the cure of the trapped short waves was dropped

- **Where:** `solver/src/mesh/refinement.rs:22`
- **What happens:** The project found that copying the fine solution back closer to the edge (margin 4 instead of 6) stops the growth of short waves trapped in a flat box, and dropped it because two of eight errors rose by 15 and 16 %. On the scalar wave equation the signal reflected with margin 4 is up to twice as large as with margin 6 with today's interpolation in time (-16 % to +100 %, by wavelength), and never larger with the Runge-Kutta scheme's own slopes (-34 % to 0 %). In a long three-dimensional run the short waves die at the same rates with either: -0.012 per unit of time with margin 4, -0.003 with 6, and they grow with 10 (+0.001), the order the project found with all 22 fields. Not shown on the full equations.
- **Proposed change:** Judge the two together, with the project's own flat-box test and its eight errors. (results change; effort S after RW-22)
- **Related:** branch `diag/short-waves-0.14`

### RUNL-14. `Simulation::run_until`, called again on the same object, starts the clock at zero with the evolved state

- **Where:** `solver/src/run/simulation.rs:441-492`
- **What happens:** Library only; runs from run files are not concerned. A box with 8 steps to t = 1: `sim.run_until(log, Some(3))` returns `false` for "halted", then `sim.run(log)`. The result is, bit for bit, the state after 11 steps, reported as t = 1, and the observers see t = 0 a second time. Resuming in a new object from the checkpoint is right. The guide shows no example of the call, but calling again is the natural next line.
- **Proposed change:** Set `first_step` to the step at which it halted, and refuse a call after the end. (every result keeps its bits; effort S)

### RUNL-4. Two processes with one run name in one folder: both report "completed" and one result is lost

- **Where:** `solver/src/run/output.rs:135-140`, `solver/src/run/checkpoint/mod.rs:439-464`, `roemer/src/cli.rs:363`
- **What happens:** There is no lock. A run was started, its file corrected and the same command given again: both processes ended with "completed" and exit code 0, no warning in either log, and the folder holds the results of the one that ended last. The same file twice at once with frequent checkpoints: one process ends with "No such file or directory", without a file name; the other is right.
- **Proposed change:** A lock file in the checkpoint folder (advisory lock of the operating system, which also goes after `kill -9`), taken before the initial data. (every result keeps its bits; effort S)

### RUNL-12. "Already completed" does not look at the input files: the old result is kept after a star or a table was made again

- **Where:** `roemer/src/cli.rs:339-359`
- **What happens:** A star from a values file with central density 1.28e-3 was run to its end, the file made again under the same name with 1.0e-3, and `roemer run` said "completed to t = 0.5 with this run file: skipped". With `--rerun` the rest mass is 1.367 instead of 1.522. The checkpoint holds checksums of the input files and refuses a changed one; the finished output does not have them.
- **Proposed change:** Write the checksums into the output's attributes and compare them. (every result keeps its bits; effort S)

### RUNL-6. A panic in one run ends the whole queue

- **Where:** `roemer/src/cli.rs:781-802`
- **What happens:** `roemer run bad.toml b.toml` with `k = inf` in the first file: panic, exit code 101, the second file is never started. A second way in, with sensible values: a star from a values file on 17 points of spacing 2 passes `roemer check` and panics (`solver/src/initial_data/lorene.rs:796`). Runs of extensions are guarded (`cli.rs:824-839`), the built-in ones are not.
- **Proposed change:** Guard every run in one place, report it as the failure of that file and go on; exit code not 0 at the end. (every result keeps its bits; effort S)
- **Related:** BUG-8 lists panics a user can reach

### RUNL-17. Every key, observer and system is listed by hand in many places, and the second table of keys is partly wrong

- **Where:** `solver/src/run/runfile.rs:1111`, `solver/src/run/runfile/no_effect.rs:40`, `solver/src/run/registry/builtin.rs:33-67`, `solver/src/run/registry/mod.rs:770`. On `main`: `solver/src/run/runfile.rs:1118`, `solver/src/run/runfile/no_effect.rs:43`, `solver/src/run/registry/builtin.rs`: other text than at 33-67, `solver/src/run/registry/mod.rs:776`.
- **What happens:** One key (`dissipation_shift_weight`) stands in eight places of the program and five of the guide; one observer without keys of its own (`magnetic`) in nine places, among them three lists of names that must agree; one system (cosmology) in 28 places of 14 files outside its folder. The registry skips the built-in observers, so its list of their systems is never used, and nothing notices that four of its types are wrong (`follow`, `dissipation_shift_weight`, `ram_expansion`, `eos`). RUNL-7 and RUNL-8 come from this.
- **Proposed change:** One table of keys as data. A working prototype is in `evidence/run/keytable/` (3.8). (every result keeps its bits; effort L)
- **Since 0.15.0:** the project added one key (`outer_edge`) on 25 December, for a choice that the library already had. It took 28 files and 541 new lines; the name of the key or of its type stands in 11 program files, among them three lists of keys and both identities of the checkpoints.
- **Related:** adds the exact places to C-6, C-8, C-9

### ANA-2. The finder of a common horizon can return the inner of two surfaces, and the project's reference values are those of the inner one

- **Where:** `solver/src/analysis/horizon.rs:1234-1265`, `solver/src/analysis/horizon.rs:1376-1395`, `benchmarks/tools/bl_common_horizon.py`
- **What happens:** When two holes are close enough, two closed surfaces around both have zero expansion. The apparent horizon is the outer one. `find_common_horizon` tries five starting ellipsoids and takes the first that converges; the first is the narrowest. Two holes at rest (masses 1/2, spacing 0.03), against an independent calculation without a grid:

 | distance / M | independent: outer surface, pole and equator, mass | the library's finder | with any of the other starts |
 |---|---|---|---|
 | 0.50 | 0.576, 0.445, 0.9982 | 0.576, 0.445, 0.9982 | the same |
 | 0.60 | 0.603, 0.412, 0.9963 | **0.493, 0.093, 1.0339** | 0.603, 0.412, 0.9963 |
 | 0.70 | 0.629, 0.358, 0.9927 | **0.566, 0.149, 1.0010** | 0.629, 0.358, 0.9927 |
 | 0.76 | 0.638, 0.286, 0.9889 | **0.619, 0.222, 0.9892** | 0.636, 0.285, 0.9889 |

 The ignored test `brill_lindquist_common_horizon` compares with values of the inner surface at two of its three distances, and passes. In a run the last surface is the start of the next search, so a run that begins with the inner one follows it. The stored runs of the reference binary grow steadily after the merger, as the outer surface does; no published number is known to be wrong.
- **Proposed change:** Begin with the widest ellipsoid (0.35, 0.4 or larger found the outer surface in every case, in fewer steps), and replace the two reference values by those of the outer surface. Changes results only where the inner surface was found. (results change; effort S)

### GPH-1. On a card a star run hands an extension's per-step observer old data, and one setting also spoils the checkpoint

- **Where:** `solver/src/run/systems/fluid_tree.rs:197-206`, `solver/src/run/systems/point_star.rs:78`
- **What happens:** An extension's observer that works at every step and asks for the whole state (`Need::All`) gets, between two observations, the state of the last observation: the wish is ignored, although the guide promises it (`docs/guide/src/extensions.md:268`). With `Need::Density` the density is right, but at observations every other value that any observer sees is that of the start, and a checkpoint written then mixes new density with old momenta: on the card the resumed run ended with "con2prim failed", on the processor it did not. Shown with the emulated card. No built-in observer is concerned.
- **Proposed change:** Serve the larger of the two wishes: the full copy at observations and for `All` or `Level`, the density alone only between them. Add the comparison as a test. (every result keeps its bits; effort S)

### GPH-2. `verify_matter` says that a device function agrees when it returns NaN

- **Where:** `gpu/src/lib.rs:755-756`. On `main`: `gpu/src/lib.rs:759-760`.
- **What happens:** The largest difference is folded from 0 with `f64::max`, which drops NaN. A device function changed to give NaN at every point gets the same answer as the right one: largest difference 0. This is the one check that the library offers to users who write a matter model for the card, and NaN is the most likely mistake.
- **Proposed change:** A helper that returns infinity when one side is not finite; use it in the tests of the crate as well. (every result keeps its bits; effort S)
- **Related:** C-42

### IDA-3. Imported LORENE and FUKA data are refused for valid grids, because the key of a point rounds exact ties

- **Where:** `solver/src/initial_data/lorene.rs:136-138`
- **What happens:** The key of a point is its coordinate times 10^6, rounded. On the way to kilometres and back the last bit can change, and a coordinate whose product ends in exactly .5 (odd multiples of 1/128) then gets another key: "the imported values do not cover this grid (1016 points missing ...); run roemer lorene-points again", which cannot help. 29 of 162 usual combinations of spacing and levels fail, among them spacing 6 with 8 levels and 1.5 with 6. The first merger with a fine grid will meet it. (12 of 130 such coordinates change their key in a repetition of the arithmetic alone.)
- **Proposed change:** Multiply by a power of two: `(c * 1048576.0).round()`. One line, no result changes: of 11,304 layouts 5,839 have a coordinate exactly on a tie today and none with this factor. Better: compare the points in their order, without a map. (every result keeps its bits; effort S)

### IDA-4. `kind = "xcts"` with a star and a piecewise polytrope always fails

- **Where:** `solver/src/hydro/eos.rs:298-302`
- **What happens:** Outside the star the density is 0 and `cold(0.0)` divides 0 by 0. A documented combination: `roemer check` describes it, the run stops with "XCTS: the residual is not finite (Newton iteration 1)".
- **Proposed change:** Return the energy of the lowest piece at density 0. One line. Only together with IDA-2: alone it would let compact SLy and APR4 stars into the wrong solution. (every result keeps its bits; effort S)

### IDA-5. Two superposed stars are each about 9 % heavier than asked for at 45 km, and nothing says so

- **Where:** `solver/src/hydro/fluid_tree/stars.rs`
- **What happens:** The companion's field is added to the volume while the density stays that of the star alone. Two stars of 1.400 (rest mass 1.506): each 13.5 % too heavy at a separation of 20, 8.6 % at 30.5 (45 km), 4.3 % at 60; the Hamiltonian constraint at the centre is off by the same share. Rest mass is conserved, so the star stays too heavy. Repeated by the lead with the program: 3.268 on the grid for the two at 45 km, 3.012 asked for (+8.5 %). By the same arithmetic a star above 1.66 would start above the maximum mass.
- **Proposed change:** The project already has the remedy for two boson stars, `superposition = "adjusted"`: subtract the companion's metric at the star's centre. For two equal stars it removes the error (0.02 % or less). Offer it for `kind = "stars"`, and print each star's rest mass on the grid beside the one asked for. (results change; effort S to M)

### MEM-1. On the card every copy of a star's spacetime carries the 11 stress-energy fields: a fifth of the card's memory

- **Where:** `gpu/src/fluid_tree.rs:1005-1020`, `gpu/src/fluid_tree.rs:1820-1924`, `gpu/src/fluid_cells.cu:478-496`, `solver/src/run/residency.rs:49-104`, `gpu/src/fluid.rs:36-69`
- **What happens:** The fluid's stress-energy rides behind the 22 evolved fields as "matter fields" with zero rates. `fc_stress_points` writes it anew at every point before every stage, so no copy of it is ever read. But the parent's older state, the states before and after
 the step, the rates and the two Runge-Kutta arrays all hold 33 fields, and filling the bands, restriction, sums, copies and dissipation work on 33. By the project's own formula (which this repeats to the last digit) `bns_g2_45km_n96s.toml` needs 41.0 GB of buffers at the start and 57.6 GB after the
 merger; with the stress-energy stored once per card 32.3 and 47.0 GB (-21 % and -18 %). The stage kernel executes 8,270 double-precision instructions per point with 33 fields and 7,830 without the needless work, with the same values in all 22 evolved fields (compiled for the RTX 4090 and counted), and one and a half times as many numbers are written.
- **Proposed change:** Pass the stress-energy to the kernels as an array of its own, one per card, sized for the largest box. No result changes. The first step of RW-14, useful alone. (every result keeps its bits; effort M)
- **Related:** C-31 names other buffers that nobody reads, not this one

### SPT-7. Nine tenths of the processor's time per point is differencing; the same bits are possible in less than half the time

- **Where:** `solver/src/spacetime/z4c_grid.rs:787-902`. On `main`: `solver/src/spacetime/z4c_grid.rs:788-903`.
- **What happens:** A point costs 5.2 µs in `Z4cGrid::rhs` and 0.53 µs in the function of the equations alone (one thread, loaded machine: only the ratios mean something). The same operations on 4 neighbouring points at a time, one array per field, are 2.3 to 3 times faster, and 0 of 150,898 values differ in any bit. Reading less memory does not pay by itself; another order of the mixed derivatives would change bits for almost no gain. The kernel pass found the same with another program (6.1), and more by doing repeated operations once.
- **Proposed change:** RW-5a. (every result keeps its bits; effort M)

### VRF-G. The memory of gravitational waves is called "passed" at one sphere, though the plan asked for both, and three pages do not say that its marks were chosen after a look at the outputs

- **Where:** `context_ai_assisted_development/08_documentation/plan_memory.md:16-28`, `verification/orbiting-binary/results/memory/README.md:41`, `docs/guide/src/null-infinity.md:110`, `CHANGELOG.md:640`. On `main`: `CHANGELOG.md:660`.
- **What happens:** The plan of 21 December, 05:40, has the title "Pass marks (both worldtubes, r = 30 and 50 ...)" and one exception: if r = 30 still fails, the claim is made from r = 50 only. In the second judgement r = 30 meets every mark and r = 50 misses one by 0.0003. The results page says "By the plan (one worldtube passing every mark carries the claim; fixed before the first judgement)"; that rule was written at 14:09, after the first judgement (08:05) and before the second (15:26), with the words "Whether that reading stands is the Author's call". The plan also says openly that the marks were chosen after a look at the first outputs; the guide, the changelog and the results page do not. On 24 December three other comparisons were moved from "passed" to "in progress" for less or the same (D89, D90, D98). For fairness: the look favoured r = 50, which is the one that misses, and both outcomes were predicted in writing.
- **Proposed change:** The Author decides whether one sphere is enough. Until then "in progress", or both facts beside the verdict. (no solver result changes; texts, judges or published statements do; effort S)

### VRF-H. Row 5 of the ten checks is called "passed", although its run in the puncture gauge does what failed row 3

- **Where:** `verification/ten-checks/results/judge.txt:149-157`, `verification/ten-checks/README.md:18`
- **What happens:** In row 3 the lapse wave does not die out in the puncture gauge (variation at the end over that at the start 1.34, 1.17, 1.37; mark 0.1) and the row is "failed". Row 5 has 1.3, 1.2, 1.4, printed by the judge without a mark, and the page does not mention it. The plan ("5c as 6c", "6c as 4c: no crash to 1000") can be read either way.
- **Proposed change:** "Passed in harmonic slicing; in the puncture gauge as row 3." (no solver result changes; texts, judges or published statements do; effort S)

### VRF-I. Most verdicts "passed" cannot be computed again from the repository: only the text of the judge is stored

- **Where:** `verification/ten-checks/results`, `verification/new-checks-0.15/results`, `verification/blind-checks-0.15/results`
- **What happens:** The wave files of the ten checks, all files of the new checks, the merger with neutrinos, both runs of the scalar-induced waves and the record for the waves at infinity are not in the repository. So a fault of a judge that is found later (VRF-A, VRF-B) cannot be tested on the data that were judged. Every verdict whose data are stored was computed again and holds.
- **Proposed change:** Store the judged columns as small compressed files, or as files of the release with their checksums in the repository. (every result keeps its bits; effort M)

### MAG-2. A table of the equation of state is accepted whatever it holds, if the number of values and the axes are right

- **Where:** `solver/src/hydro/eos/tabulated.rs:234-248`
- **What happens:** Tables written with the project's own writer (a cold polytrope with a thermal part, 61 x 41 x 13 nodes) and then damaged:

 | damage | `roemer check` | `roemer run` |
 |---|---|---|
 | NaN in one node of the pressure | accepted | a panic "min > max" in another file; the table is not named |
 | NaN in `dpderho` at every node | accepted | completes, code 0. The speed of sound is NaN and becomes 1, because the smaller of NaN and 1 is taken |
 | `dpdrhoe` negative at every node | accepted | completes, code 0; no upwinding in the fluxes |
 | `dpdrhoe` 100 times too large (speed of sound squared 13) | accepted | no message |
 | the axes in the other order in the file's shape | accepted | pressure 1.1e-16 where 1.44e-4 is right |

 The central density of the same star at t = 10 is 1.211e-3 with the undamaged table, 1.284e-3 with the third and 1.174e-3 with the second. Tables are converted between programs, and the guide itself counts 1,063 nodes of a published table where the energy falls with the temperature. A piecewise polytrope with a first exponent of 1 or below is accepted too and gives nonsense (`eos.rs:206`).
- **Proposed change:** When a table is read: every value finite, every data set of the right shape, the speed of sound squared between 0 and 1; name and count the nodes that are not, refuse above a small part. (every result keeps its bits; effort S)

### MAG-4. In a magnetised run the cap on the Lorentz factor and the resets remove rest mass, and the budget shows zero

- **Where:** `solver/src/hydro/mhd.rs:695-712`, `solver/src/hydro/mhd.rs:658-660`, `solver/src/hydro/fluid_cells.rs:883-889`, `solver/src/hydro/fluid_cells.rs:912-915`
- **What happens:** At the default `w_max = 10` a cell with a Lorentz factor of 20 keeps its density while its speed is cut, and the conserved variables are written anew from that: half of the cell's rest mass is gone (2.0e-2 becomes 1.0e-2), and three quarters of its energy. A cell whose energy lies below that of its field is reset, from 5e-7 to 1e-10, whatever `failed_recovery` says. The budget of interventions shows 0 cells and 0 mass for both. The code and the guide (`fluids.md`) say that magnetised recoveries are not counted; that the cap takes rest mass is said nowhere. The thin, fast outflow of a magnetised merger is where the cap is likely to act (not measured), and the mass of the outflow is a number that gets quoted.
- **Proposed change:** Cut the speed at constant conserved density (the density becomes D / (sqrt(det) W_max)). Give the magnetised recovery the paths, the count and `keep_density` of the other one. (results change; effort S to M)

### MAG-6. With a table every cell face evaluates the equation of state 6 times where 2 are needed

- **Where:** `solver/src/hydro/mhd.rs:432-470`, `solver/src/hydro/mhd.rs:475-485`
- **What happens:** The flux of one side forms the conserved variables (one evaluation) and then the enthalpy and the speed of sound (a second); the solver of the face forms the conserved variables once more. With one state per side, passed on: 131,424 instead of 366,624 evaluations per call, every rate the same in every bit, 84 instead of 152 ms (median of 7, both in one process). With WENO-Z and the positivity limiter 10 evaluations per face become about 6, and the time falls to 0.66. The rates and the recovery together take about 0.7 of today's time (the other parts of a stage were not timed).
- **Proposed change:** One function that returns conserved variables, flux and speeds of one side together, on the processor and in the kernel. (every result keeps its bits; effort S)
- **Related:** C-35, now with numbers

### MAG-7. Seven of nine wrong versions of the magnetised fluid pass every test of it that they were run against

- **Where:** `solver/src/hydro/mhd/tests.rs`, `solver/src/hydro/mhd/tests/oblique.rs`, `solver/src/hydro/fluid_tree/mhd_tests.rs`
- **What happens:** One line was made wrong at a time and the project's tests of the magnetised fluid were run.

 | wrong version | the project's tests | two checks of this review |
 |---|---|---|
 | sign of one upwind term of the edge field | seen by five | not run |
 | edge speeds from the wrong neighbour | **not seen** | not seen |
 | shift left out of the edge field's velocities | **not seen** | seen (error 0.2 to 1.2, order 0) |
 | weights of two of the four states exchanged | **not seen** | not seen |
 | lapse left out of the edge field's velocities | **not seen** | seen |
 | volume element left out of the gauge's flux | **not seen** | seen |
 | the field's tension left out of the sources | **not seen** | seen by both |
 | magnetic pressure left out of what the spacetime receives | **not seen** | seen |
 | one term left out of the energy flux | seen by the shock tube alone | seen by both |

 The waves and the shock tube live in flat space without shift, so they cannot see five of these by construction. Two nets are not in the table: the golden digests of two magnetised trees and the comparison of card and processor bit by bit; they show a later slip in one place, not a formula that was wrong when the digest was made, nor one that is wrong in both texts. Three long star tests were not run against the wrong versions. **The code has none of these faults today.** The gap matters when the fluid is written again.
- **Proposed change:** Take the two checks of this review as tests, about 150 lines each: every point function against the four-dimensional metric, and the rates of a magnetised gas in a curved metric with shift against an exact solution. For the two that nobody sees, a shock in two dimensions with a field (a rotor or a blast wave) and a fixed reference value. (every result keeps its bits; effort S)
- **Related:** RW-1; evidence/eos-mhd/

### ANA-5. The extrapolation of the waves multiplies the error when the wave fronts do not line up, and no note says so

- **Where:** `solver/src/analysis/waveforms.rs:441-456`
- **What happens:** The spheres are joined at equal retarded time, which depends on the mass that the user gives. The polynomial adds them with weights such as 2, -9 and 8 (radii 50, 75, 100). An exact wave of frequency 1 in flat space, spheres at 15, 30, 60, order 2 (the default), right answer 1:

 | mass given (right: 0) | energy, extrapolated | energy by the formula, one sphere | notes |
 |---|---|---|---|
 | 0 | 1.000 | 1.000 | none |
 | 0.1 | 1.072 | 0.997 | none |
 | 0.2 | 1.259 | 0.993 | none |
 | 1.0 | 10.2 | 0.967 | "the spheres differ by 9.8 %" |

 What counts is the frequency times the error of the mass: at the merger of a binary a mass that is wrong by 20 % gives the second row. The lead checked the size by hand from the weights and the shifts. `extrapolated` is what `roemer waves` writes without options and the only strain that the Python module gives.
- **Proposed change:** Now: a note when the extrapolated energy and the formula's differ by more than a few per cent ("the wave fronts do not line up: check --mass"). Then the formula as the default (RW-27). (results change; effort S)
- **Related:** the project's own test of 24 December comes to the same default from another side: the formula is nowhere worse and in 99 of 324 comparisons better by 1.5 (branch `plan/waves-default-0.16`)

### ANA-6. The cut-off frequency of the waves has a fixed floor of 0.01 in code units: slower waves lose their energy without a note

- **Where:** `solver/src/analysis/waveforms.rs:404`, `solver/src/analysis/waveforms.rs:414`, `solver/src/analysis/waveforms.rs:417`
- **What happens:** The same exact wave, written in units that are larger and larger:

 | frequency in code units | error of the energy | error of the angular momentum | notes |
 |---|---|---|---|
 | 1, 0.1, 0.02 | +0.008 % | +0.015 % | none |
 | 0.01 | -2.9 % | -4.5 % | none |
 | 0.005 | -72 % | -85 % | none |

 With one solar mass as the unit, 0.01 is a wave of 323 Hz. A neutron-star binary of 2.7 solar masses that starts farther apart than about 70 km loses the beginning of its strain, and so does every run whose total mass is ten or more in its own units. The note about a cut-off that is too high has the same floor in its condition, so it stays silent. The project's published runs (45 km, black holes of total mass 1) are not touched.
- **Proposed change:** The floor as 0.01 divided by the total mass, which the call has anyway; no floor in the note's condition. (results change; effort S)

### ANA-7. No test sees a factor of 2 in the radiated energy or a wrong sign of the angular momentum that `roemer waves` prints

- **Where:** `solver/src/analysis/waveforms.rs:200-214`, `solver/src/analysis/waveforms.rs:826`. On `main`: `solver/src/analysis/waveforms.rs:845`.
- **What happens:** Wrong versions of the code against its own tests: twice the energy, 12 of 12 tests of `waveforms.rs` pass; the sign of J_z turned, 12 of 12; the formula with the factors of l = 2 for every l, 12 of 12; harmonics with the wrong sign for odd l, all tests of `psi4.rs` and `waveforms.rs`. The reason: the "known answer" of `formula_against_a_known_answer` is itself computed with the function under test, so a factor drops out. The release regression holds recorded values and sees a later change, not an error that was there when they were recorded. The functions are right today: an exact outgoing wave with all m of l = 2 and 3 gives the energy to 1.6e-5, J_z to 2.0e-5 and the momentum to 4e-5. But an earlier version did carry a wrong factor for months (VER-3).
- **Proposed change:** The exact wave of `evidence/analysis/probe2` as a test: energy, angular momentum, momentum and strain against the multipole formulae (about 120 lines, seconds). (every result keeps its bits; effort S to M)
- **Related:** VER-3

### GSC-14. The zone where the scalar Gauss-Bonnet coupling is switched off ends one grid cell inside the horizon and lowers the field outside: the cause of the failed check without spin

- **Where:** `solver/src/spacetime/sgb/grid.rs:126-134`, `solver/src/spacetime/sgb/runfile.rs:118-130`, `benchmarks/runs/sgb/er2021_fig2_a0_h010.toml:28`
- **What happens:** Inside the horizon the coupling falls to zero between two radii, and the comment says "nothing outside the horizon sees the change". That holds for the equations. On a grid the differences reach 2 points and the dissipation 3, and check 9 (scalar field of a hole at weak coupling, failed on 25 December) uses the zone 1.5 to 1.9 M with a spacing of 0.1 M: the horizon at 2 M is one point away. A separate program in one dimension (own equations, `evidence/lead/sgb_zone/`) with and without the zone, against the curve that the project stored:

 | field on the horizon, per cent of the settled value | t = 35 M | 48 M | 61 M | 80 M | 99 M |
 |---|---|---|---|---|---|
 | the project's run without spin, minus the model without the zone | -0.48 | -0.48 | -0.48 | -0.48 | -0.48 |
 | the same run, minus the model **with** the zone | -0.02 | -0.03 | -0.04 | -0.04 | -0.04 |

 (The small loss of the hole's mass, 0.04 %, is taken out.) The check allows 0.3 %. With the zone at 1.2 to 1.6 M the model's error at the same spacing is 0.02 %; with today's zone it is 0.14 % at 0.067 M. **With spin 0.5 the zone explains only a part:** 0.4 of the 1.7 % at 0.1 M; 1.3 % at 0.1 M and 0.18 % at 0.067 M stay unexplained.
- **Proposed change:** Run the check without spin again with `switch_off = [1.2, 1.6]` (13 minutes on a card by the plan's own figure), with the expectation written down first: within 0.1 % of the curve at 40, 60 and 80 M. If it holds: `roemer check` warns when the zone ends less than four cells inside the horizon, and the guide says so. The old verdict stands as it was judged. Not run here on a three-dimensional grid. (no solver result changes; texts, judges or published statements do; effort S)
- **Related:** check 9 of `verification/new-checks-0.16/`; the same zone stands in the run file for Fig. 2 of East and Ripley

### TLS-1. Cluster: no output names its commit, and two jobs on one worker can run each other's program

- **Where:** `cluster/src/lib.rs:416`, `cluster/src/lib.rs:480`, `roemer/build.rs:6`, `docs/guide/src/cluster.md:42`
- **What happens:** The guide promises "every result belongs to known code". The code arrives by `git archive`, which has no `.git`, and the job's script does not set `ROEMER_GIT_COMMIT`, for which `build.rs` waits. So every output made through the cluster says `git_commit = "unknown"`.
 All commits share one build folder per worker. With two jobs at a time (`slots = 2` is the guide's own example), a job that starts its program a second time, for example a run and then `cce`, starts whatever was built last. Shown with two commits: both logs say "program two".
- **Proposed change:** Export the commit in the job's script (one line). Hold a lock during the build and copy the built programs into the job's own folder, first in the PATH. (every result keeps its bits; effort S)

### TLS-2. Cluster: "check again" computes nothing

- **Where:** `cluster/src/lib.rs:776-791`, `roemer/src/cli.rs:339-359`
- **What happens:** A job can be computed a second time on another computer, to find a faulty one. `roemer cluster retry NAME.verify` "checks again". It clears the coordinator's copy but not the folder on the worker, and the program there finds a completed output and skips the run. So the old file is judged a second time: one changed number in it gives "differs" for ever, and after a repair there is no second calculation. For the same reason a job that is added again under its old name, with a repaired program, comes back as "done" with the old program's numbers (its folder on the coordinator has to be removed by hand first).
- **Proposed change:** A start that does not continue a run gets a new folder on the worker. `migrate`, and `retry` after a failure, keep theirs. (every result keeps its bits; effort S)

### TLS-3. Python: `run(text=...)` in a loop keeps only the last result, without a word

- **Where:** `python/python/numerical_relativity/__init__.py:168`, `python/src/lib.rs:341`
- **What happens:** Without `name=` every run from a text is called "run" and writes `results/run.h5`. A scan over a parameter returns the same path n times, and every `load` gives the last run. The program `roemer` says when it replaces the result of another run file; the module does not ask. It also computes a completed run again, where the program skips it, although the guide says "as `roemer run` does".
- **Proposed change:** Move the program's two questions (is it completed? does it replace another run?) into the library and ask them in the module too. With `text=`, refuse to replace the output of another run file and name `name=` in the message. (every result keeps its bits; effort S)

### TLS-4. The commit in the outputs is wrong after an edit, and in a folder below another repository

- **Where:** `roemer/build.rs:5-7`
- **What happens:** The label is made again only when `.git/HEAD` or `.git/index` changes. Edit a source file and build: the new program carries the old commit **without** "-modified". That is the usual way of working. Second case: if the folder lies inside another repository (a home folder under git), the label is that repository's commit. The project's checks rely on this label to say which code produced a number.
- **Proposed change:** Ask git at every build; accept its answer only if `git rev-parse --show-toplevel` is this workspace; in a published crate read `.cargo_vcs_info.json`. (every result keeps its bits; effort S)
- **Related:** BUG-5 (23 December) names the first case; this is its reproduction

### TLS-5. The release record says "complete and every suite passed" for a part of the tests

- **Where:** `benchmarks/tools/release_record.py:45`, `benchmarks/tools/release_record.py:326-337`
- **What happens:** The tool reads "passed" and "failed" but neither "filtered out" nor the line `# cases:`. With the log of one of the five cases of the integration test, and with a processor log of one test and 809 left out, it still prints "the record is complete and every suite passed". It also does not say that the suites of one record were run at different commits: four different ones in 0.15.0, in the runs on processor and cards. (For 0.15.0 this did no harm: between the cards' commit and the release only comments, messages and version numbers changed; checked.)
- **Proposed change:** Ask for "# cases: all", record the tests left out, want a reason when there are fewer tests than in the last release, and name the commits that differ. (every result keeps its bits; effort S)

### TLS-6. Cluster: one lost connection ends the queue, and a killed job counts as running for ever

- **Where:** `cluster/src/lib.rs:621-624`, `cluster/src/lib.rs:891`
- **What happens:** If the connection breaks while a result is copied, `cluster run` ends; the jobs that wait are never started. If a job is killed or its computer restarts, its state stays "running" and `cluster run` waits without end. State files are written in place: one that is cut short makes its job invisible. A night is lost, no result is wrong.
- **Proposed change:** After a failed copy go on and try again in the next round; ask the worker whether the job's process lives; write state files under a temporary name and rename them. (every result keeps its bits; effort M)
- **Related:** BUG-9

### TLS-7. Cluster: without a lock a job can be started twice, and a cancelled one starts all the same

- **Where:** `cluster/src/lib.rs:562`, `cluster/src/lib.rs:586`, `cluster/src/lib.rs:735`
- **What happens:** If the connection is lost after the start script has run, the job is "not started" and is started again in the next round: two processes in one folder. `cancel` while another job is being started is overwritten. `cancel` and `migrate` send one signal, wait a second and do not look whether the program has ended, so a moved job may run on two computers.
- **Proposed change:** One lock for all commands that write; a state "starting" before the start; the start script takes a lock in the job's folder and refuses when it is held. (every result keeps its bits; effort M)
- **Related:** BUG-9 (two loops); RUNL-4 (two runs with one checkpoint)

### TLS-8. Cluster: the example job of the guide cannot run

- **Where:** `docs/guide/src/cluster.md:70`, `cluster/src/lib.rs:32`
- **What happens:** The job's script puts the build outside the source folder, and the example starts `./target/release/roemer`: "No such file or directory", status 127, after a full build.
- **Proposed change:** With TLS-1 the command is `roemer run ...`. One test takes the job from the guide's text and runs it. (no solver result changes; texts, judges or published statements do; effort S)

### TLS-9. Cluster: `compare` ends with status 0 when the results differ, and when there is nothing to compare

- **Where:** `cluster/src/lib.rs:880-887`, `cluster/src/verify.rs:62-63`
- **What happens:** "verdict: differs" and "inconclusive" for two folders that do not exist both end with 0, and so does `cluster run` after a job that failed. A script that uses them as a check always goes on. The judges of the checks have the same trap (VRF-C).
- **Proposed change:** 0 for identical or round-off, 1 for differs, 2 for nothing compared; `cluster run`: 1 if a job failed. (every result keeps its bits; effort S)

### TLS-10. Cluster: `$` in `build` and `env` is replaced while the script is written

- **Where:** `cluster/src/lib.rs:466`, `cluster/src/lib.rs:480`
- **What happens:** `n=5; echo n is $n` prints "n is"; `$JOB/x` in a build line means `/x`. No message.
- **Proposed change:** A fixed script in a quoted here-document; the values in a second file, quoted by one function. (every result keeps its bits; effort S)
- **Related:** BUG-4, now reproduced

### TLS-11. Commands that write over files, among them their own input

- **Where:** `roemer/src/cli.rs:1092`, `roemer/src/cli.rs:404`, `roemer/src/cli.rs:428`, `roemer/src/cli.rs:258`, `solver/src/cce/cli.rs:385`
- **What happens:** `roemer waves in.h5 --mass 1 --out in.h5` replaces the output of a run by a table of text, status 0. `roemer testbed linear-wave --out tb` with two values of `--ko` writes both to one file. `roemer upgrade` on a full disk leaves a run file that is cut short. `roemer check --measure star.toml` takes the run file as the file to write.
- **Proposed change:** One function for every file that a command writes: refuse an input of the same command, say what is replaced, write under a temporary name and rename. (every result keeps its bits; effort S)

### TLS-12. No output says on which device it was computed, and the Python module changes the device quietly

- **Where:** `python/src/lib.rs:208-217`, `roemer/src/cli.rs:176`
- **What happens:** A run file with `kind = "gpu"` on a computer without a card: the program refuses. The module computes on the processor, says so only to a logger that Python hides, and the run file in the output still says "gpu". The numbers are the same by the project's rule. Lost is the list of runs to look at when a fault of one device is found, as happened with the compiler for AMD cards.
- **Proposed change:** An attribute `device` (name, cards, threads, options of the command line) in every output; `warnings.warn` in the module. (every result keeps its bits; effort S)
- **Related:** BUG-6

### TLS-14. The automatic checks run neither the emulated card nor the Python tests, and versions of actions can move

- **Where:** `.github/workflows/ci.yml:75-86`
- **What happens:** Not run: the emulated card, the Python module (20 tests, 7 seconds), the tests of the release record, the oldest Rust version promised (1.88). GPU tests without a card return at once and count as passed. There is no `--locked`; actions are named by tags that can move; crates and wheels are made by hand, and nothing ties a published file to a tag.
 The reviewer sorted the 45 entries "Fixed" of the changelog by the kind of test that would have found them: **12 of the last 16 need no card**, 7 of them "one result everywhere" (processor equals card, resumed equals straight) and 5 "the contract of the program" (injected faults, messages, reading back).
- **Proposed change:** RW-2 for the card. A job of minutes with `--locked`, Rust 1.88, the Python and script tests, actions fixed by checksum and `permissions: contents: read`. Two small layers with the names above, before more long runs. (every result keeps its bits; effort M)
- **Related:** VER-10

### FLD-1. A user's matter model gets the box's own coordinates, not the place in space

- **Where:** `solver/src/spacetime/matter.rs:36-37`, `solver/src/spacetime/z4c_grid.rs:448`, `gpu/src/z4c.cu:736-739`, `docs/guide/src/matter.md:31`. On `main`: `solver/src/spacetime/z4c_grid.rs:449`.
- **What happens:** `MatterPoint::x` is documented as "Coordinates of the point". In a refined box away from the origin it counts from the middle of that box. A model with a source around (6, 0, 0): the fine box there should see 1.0000 and 0.3679 at x = 6 and 7 and sees 0.0000 at both, and overwrites the coarse box's right value. Every run with chains is concerned, on the processor and on the card. No built-in field reads x, so no published number is touched.
- **Proposed change:** Give the grid the origin of its box and hand out origin plus coordinate (three more arguments of the kernels). Until then a sentence in the guide. (every result keeps its bits; effort M)

### FLD-2. Nothing compares the mass of a field, or the damping of the Proca constraint, with the coarsest time step

- **Where:** `solver/src/run/runfile.rs:2008-2016`. On `main`: `solver/src/run/runfile.rs:2018-2026`.
- **What happens:** A field of mass mu oscillates at least that fast, and the Runge-Kutta scheme is stable up to mu dt = 2.83. The program refuses a damping of the shift that is too large for the coarsest step and says "keep eta dt <= 2"; whoever follows that hint keeps the step and gets a field that grows outside: |phi| 5.4e-3 beyond the second level, a tenth of the star's centre, against 1e-5 with a smaller step. The run does not fail. A Proca `kappa = 50` with dt = 0.3 is accepted without a warning and infinite after 8 steps. No committed run file is beyond the limit; the head-on file has mu dt = 1.4 and loses 3 % of the field per coarse step there.
- **Proposed change:** Each matter model states its fastest rates; they are held against the coarsest step where eta is checked, with the same limit. (every result keeps its bits; effort S)

### FLD-3. The star solvers return stars that are no solution, or not the one asked for; one integral would tell

- **Where:** `solver/src/fields/proca/star.rs:185-219`, `solver/src/fields/proca/star.rs:381-418`, `solver/src/initial_data/boson_star.rs:167-203`. On `main`: `solver/src/fields/proca/star.rs`: other text than at 185-219, `solver/src/fields/proca/star.rs`: other text than at 381-418, `solver/src/initial_data/boson_star.rs`: other text than at 167-203.
- **What happens:** For a static star the Komar mass, the integral of lapse times (rho + S), equals the ADM mass, and for nothing else. Outside the range that the guide calls right:

 | asked for | should be | returned |
 |---|---|---|
 | Proca, `frequency` = 0.801 or 0.81 | that frequency, or an error | 0.90123, a star of another mass |
 | Proca, `central_potential` = 7.4834 | frequency 0.8916 | 0.0631; the two masses differ by 53 % |
 | solitonic, sigma0 = 0.1, A = 0.08 to 0.12 | equal masses | 3 to 8 % apart |
 | solitonic, sigma0 = 0.08, A = 0.07 and 0.09 | equal masses | 34 and 22 % apart |

 40 boson stars and 4 Proca stars drawn at random inside the documented range were all right (1e-11 to 2e-9). The guide names the bad ones and asks the user to compare two step sizes.
- **Proposed change:** Compute the integral after every solve (0.3 to 2.4 % of the solver's time); refuse above 1e-3, say it above 1e-6; refuse a frequency that is not the one asked for. Right stars keep every bit. (every result keeps its bits; effort S)
- **Since 0.15.0:** repaired (28e8939f): every star is solved a second time and a frequency without a star is refused. This review ran its bad cases again on `main` at fff906fa: all solitonic and self-interacting ones are right now (masses equal to 1e-13), Proca 7.4834 gives 0.8916, and 0.801 and 0.81 are refused. **Nothing is left to do.**

### FLD-5. Refined boxes do not follow Proca stars, and nothing says so

- **Where:** `solver/src/run/systems/vacuum_tree.rs:693-698`, `solver/src/run/registry/mod.rs:183`
- **What happens:** Stars are followed only if their initial data give a density for it; boson stars do, Proca stars do not. A Proca star with speed 0.5 from x = -2: the finest box stands at x = -2 at t = 0, 6 and 12, there is no warning, and the series `track` holds nothing but the time. The head-on run of boson stars of 21 December lost its fine boxes in this way; the repair covered boson stars only. The guide lists it as open, the program does not say it.
- **Proposed change:** A density for Proca stars (three lines) with the boson star's test, and an error when chains or `track` are asked for and there is nothing to follow. (results change; effort S)

### CCE-1. `roemer cce --radius` silently replaces the radius recorded in the file

- **Where:** `solver/src/cce/cli.rs:327-330`
- **What happens:** With one worldtube series, or with `--series`, `--radius 50` is taken although the file says 30. The waveform is then wrong and nothing says so.
- **Proposed change:** Refuse a radius that differs from the recorded one; keep the option for files without it. (every result keeps its bits; effort S)

### CCE-2. A failure late in the characteristic evolution throws away everything computed before it

- **Where:** `solver/src/cce/evolve.rs:616-623`, `solver/src/cce/cli.rs:370`
- **What happens:** `run` returns the error and not the samples. The project met it: "not finite at u = 243.2" after 1,200 good hypersurfaces, nothing written.
- **Proposed change:** Return the samples with the error, write them with an attribute that says where it ended, and end with status 1. (every result keeps its bits; effort S)

## Severity low

### GSC-7. In a small box the random initial field has not the amplitude asked for, and nothing says so

- **Where:** `solver/src/spacetime/cosmology/random_field.rs`
- **What happens:** The spectrum is sampled on the few modes of the box: the variance is 0.6 to 3.8 times the value asked for when 1 to 4 waves fit in.
- **Proposed change:** Print and store the sum over the lattice. (every result keeps its bits; effort S)

### GSC-8. A scalar Gauss-Bonnet run file may switch the coupling off entirely inside the excised sphere

- **Where:** `solver/src/spacetime/sgb/runfile.rs:124-129`
- **What happens:** Each radius is checked against the horizon, not against the other one.
- **Proposed change:** Require excision radius <= inner radius of the switch, or warn. (every result keeps its bits; effort S)

### GSC-9. Three cosmology tests cannot see a wrong normalisation

- **Where:** `solver/src/spacetime/cosmology/tests.rs:191-238`
- **What happens:** One computes the expected value with the code's own prefactor, one accepts 0.3 to 3 times the variance, one holds by construction. The code is right (checked independently).
- **Proposed change:** Use the independent values of this review as tests. (every result keeps its bits; effort S)

### GSC-10. The last bin of the gravitational-wave spectrum holds modes whose lattice momentum is rounding error

- **Where:** `solver/src/spacetime/cosmology/gw.rs:102`
- **What happens:** The bin at the Nyquist number differs by 6.6e-3 from an independent sum, all others agree to 9e-16.
- **Proposed change:** Leave the Nyquist planes out. (results change; effort S)

### GSC-11. The excised sphere of a moving hole runs ahead of the hole, and the run goes on

- **Where:** `solver/src/spacetime/gh/run.rs:292-342`, `solver/src/spacetime/gh/runfile.rs:125-135`
- **What happens:** The sphere follows the straight line of the initial data, not the hole. With velocity 0.3 and h = 0.4 M the horizon's centre has moved from 0.80 to 1.24 after 3 M where 1.70 was meant, and the sphere touches the horizon's front. The guide and a warning at the start say that moving holes are not supported; the run still goes on until it stops with a message about grid points.
- **Proposed change:** Refuse a velocity together with an excision until there is a treatment, or stop as soon as the sphere is not inside the horizon found last. (every result keeps its bits; effort S)
- **Related:** BUG-3

### GSC-12. Periodic test waves are accepted with non-periodic boundaries

- **Where:** `solver/src/spacetime/gh/runfile.rs:238-265`
- **What happens:** A run file cannot ask for a periodic box in the generalized harmonic system, so every such run measures the boundary.
- **Proposed change:** Offer `periodic` and make it the default for these two. (results change; effort S)

### GSC-13. Two sentences of the guide on these systems are out of date

- **Where:** `docs/guide/src/generalized-harmonic.md:153-155`
- **What happens:** Order of the fields and origin of the kernels of scalar Gauss-Bonnet; `constraint_field` on such a grid reads the wrong fields without an error.
- **Proposed change:** Correct the text; give the constraint function to the system. (no solver result changes; texts, judges or published statements do; effort S)

### VRF-E. `new-checks-0.15/judge.py` still has the NaN fault that was repaired in its copy

- **Where:** `verification/new-checks-0.15/judge.py`
- **What happens:** It says PASSED with NaN in the error of g_xx for T = 950 to 999. Hard to reach: the program stops at the first non-finite state. About 130 lines are the same in both files.
- **Proposed change:** RW-4. (no solver result changes; texts, judges or published statements do; effort S)

### VRF-F. The merger-time mark 7a depends on an assumed order of convergence

- **Where:** `verification/neutron-star-merger/README.md`
- **What happens:** At the order that the three published numbers give, the limit is 7.80 ms; at order 2, which the paper finds for the phase, 7.85 ms with a wider bound, and 7.92 ms would be inside. Two other marks fail independently, so the check is failed either way.
- **Proposed change:** Say it beside the mark. (no solver result changes; texts, judges or published statements do; effort S)

### SPT-1. CCZ4 and Z4cc are one and the same system in this code

- **Where:** `solver/src/spacetime/z4c.rs:848-1043`
- **What happens:** At 4,000 random points the two options differ by rounding only (largest 8.7e-15; the same measure gives 1.6 to 5.5 between CCZ4 and Z4c). No physics is wrong, but the guide says that they differ in the constraint terms they keep, and a result obtained with both is one result, not two.
- **Proposed change:** Say it in the guide; keep one of the names as an alias in format 4. (no solver result changes; texts, judges or published statements do; effort S)

### SPT-2. A "frozen" lapse or shift is changed by the dissipation and by the outer boundary

- **Where:** `solver/src/spacetime/z4c_grid.rs:876-923`. On `main`: `solver/src/spacetime/z4c_grid.rs:877-924`.
- **What happens:** The code's own text says that a frozen lapse is not evolved. In flat space with a smooth dip in lapse and shift (33 points a side, spacing 0.5) the lapse changes by 4.4e-5 within 8 steps through the dissipation, and by 1.9e-5 through the outer boundary without dissipation. Next to a hole in Kerr-Schild coordinates the dissipation changes the lapse at a rate of 1.7e-4 per M outside the horizon. Small for resolved fields; a shift that is zero stays zero, so the test problems do not show it.
- **Proposed change:** The rates of frozen fields are zero after all terms, on processor and card. (results change; effort S)

### SPT-6. The conformal connection is zero on the two outer layers after the initial data are filled in

- **Where:** `solver/src/spacetime/z4c_grid.rs:614-656`. On `main`: `solver/src/spacetime/z4c_grid.rs:615-657`.
- **What happens:** Harmless for the built-in data (conformally flat or nearly so); for data that are not, the first interior point has wrong rates at t = 0, but from t = 0.6 M on the boundary itself makes as much violation. Filling the layers was tried and is mostly worse from t = 1.2 M on.
- **Proposed change:** Say it in the guide, for users of the library who fill in a metric of their own. Leave the code. (no solver result changes; texts, judges or published statements do; effort S)

### MUL-1. A connection that breaks while the cable is being timed frees card memory under a running copy

- **Where:** `gpu/src/multi/measure.rs:222-240`, `gpu/src/multi/measure.rs:196-213`, `gpu/src/multi/moves.rs:72-152`
- **What happens:** 24 of 55 connections cut during the timing of the cable ended in a panic of the emulator: "card 0's memory freed while another card's operation on it is in flight". The early return on an error drops the buffers before the wait. On a real card nothing waits for the copy, because the library's tracking is switched off there. The run ends anyway, so no result is touched.
- **Proposed change:** A guard made before the first copy, whose `Drop` waits for the stream, in all three places. (every result keeps its bits; effort S)

### MUL-2. When the first computer's run fails, the second reports success

- **Where:** `gpu/src/multi/tree.rs:1003-1011`, `gpu/src/multi/pair.rs:432`
- **What happens:** The order to end is sent whatever the reason; the helper prints "the run is over" and ends with code 0. A script that waits for the helper takes a failed run for a finished one.
- **Proposed change:** The order says whether the run finished or was given up. (every result keeps its bits; effort S)

### MUL-3. Any connection from the right address uses up the waiting helper

- **Where:** `gpu/src/multi/pair.rs:353-366`
- **What happens:** A port check, or a first try that the user breaks off, ends the helper after 1.9 s; the real run then finds nobody there. With `--again` it listens again.
- **Proposed change:** Stop listening only after a right greeting. (every result keeps its bits; effort S)

### MUL-4. Silent strangers are turned away one after another; 40 of them keep the right computer out

- **Where:** `gpu/src/multi/link.rs:395-404`
- **What happens:** With 5 strangers the run works; with 40 the call ends after 10 s with "nothing came from it". Only somebody in the local network who wants to disturb does this.
- **Proposed change:** Turn strangers away in a thread of their own. (every result keeps its bits; effort S)

### MUL-5. Orders that do not fit the plan end the helper with a panic, not with its error

- **Where:** `gpu/src/multi/tree.rs:887-893`, `gpu/src/multi/tree.rs:976-983`
- **What happens:** 3 of 10 wrong orders end in "index out of bounds", the others are refused in words. Only the trusted computer can send an order, so only a fault in its program gets here.
- **Proposed change:** One check of level, box and fields against the plan. (every result keeps its bits; effort S)

### KRN-2. A zero in the options of the atmosphere means zero on the processor and "not given" on the card

- **Where:** `solver/src/hydro/fluid3d.rs:221-225`, `gpu/src/fluid.cu:233`, `gpu/src/fluid.cu:240-241`, `gpu/src/mhd.cu:433-435`
- **What happens:** The host writes -1 for "not given", the kernels test `> 0.0`. With `reset_below: Some(0.0)` the processor keeps a cell that the card resets; with `pressure_floor: Some(0.0)` the processor goes on and the card stops. Run files cannot reach it, because they refuse values that are not positive; users of the library can.
- **Proposed change:** Test `>= 0.0` in the kernels and add the cases to the comparison test. (every result keeps its bits; effort S)

### KRN-3. The MC limiter hides a NaN of the left neighbour on the card and passes it on on the processor

- **Where:** `gpu/src/fluid.cu:417`
- **What happens:** `mc(NaN, 1, 2)` is NaN in Rust and -2.0 in the kernel. A NaN of the right neighbour is hidden on both sides.
- **Proposed change:** Return NaN when the product of the two slopes is NaN, on both sides. No finite number changes. (every result keeps its bits; effort S)

### KRN-4. A failed recovery at point 2^31 - 1 or beyond is not noticed, or named at a wrong point

- **Where:** `gpu/src/fluid.cu:769`, `gpu/src/fluid.rs:24`
- **What happens:** The point number is packed into 32 bits. A uniform fluid grid reaches it at 1,291 points per side, which no card holds today.
- **Proposed change:** Refuse more points than that where the grid is made. (every result keeps its bits; effort S)

### KRN-5. One library function in one kernel need not give the processor's last bit

- **Where:** `gpu/src/linear.cu:168`
- **What happens:** `pow(x, -1/3)` in the linear code's picture of the Z4c fields. All other kernels use operations with one right answer or the project's own logarithm and exponential. It touches what a linear run writes, not its evolution. The emulator cannot show it, because both sides then use the same library.
- **Proposed change:** The project's own function on both sides (last bits of that output change), or say so in the documentation. (results change; effort S)

### KRN-6. A deliberate mistake for a test stands in a production kernel

- **Where:** `gpu/src/multi/periodic.cu:38-49`
- **What happens:** It is off unless a test defines a macro. The Rust side has 21 more of them (`LeftOut`).
- **Proposed change:** Let the test change the text of the kernel instead. (every result keeps its bits; effort S)

### MSH-7. A refined box of 9 points, the default smallest size, has no effect on its parent

- **Where:** `solver/src/mesh/refinement.rs:22`, `solver/src/mesh/refinement.rs:142`, `solver/src/mesh/refinement_tree/adaptive.rs:146`
- **What happens:** Only the points 6 to n - 7 are copied back: none for 9 points. 0 of 343,750 coarse values change; with 13 points 278,233 do.
- **Proposed change:** Smallest size 17, or a warning. (results change; effort S)

### MSH-8. Correct layouts are refused at random once coordinates exceed about 10,000

- **Where:** `solver/src/mesh/refinement.rs:99`, `solver/src/mesh/refinement_tree.rs:54`, `solver/src/mesh/refinement_tree.rs:112`
- **What happens:** The tests of fit use an absolute tolerance of 1e-12. Boxes at exactly the allowed margin: 0 of 400 refused up to a half-width of 10,000, 67 of 400 at 30,000.
- **Proposed change:** Positions as whole numbers (RW-7); as a stopgap a tolerance of 1e-6 cells. (every result keeps its bits; effort S)
- **Related:** C-30

### MSH-9. When boxes merge, a point in the interpolated edge of one box and inside the other takes the edge's value

- **Where:** `solver/src/mesh/refinement_tree.rs:697-700`
- **What happens:** Possible only when the boxes overlap by more than 3 fine cells at the first check. The value is then the parent's interpolation instead of the evolved one, once, on a few planes.
- **Proposed change:** Take the box in which the point lies deeper. (results change; effort S)

### HYD-4. A pressure below the floor is reported as a failed recovery

- **Where:** `solver/src/hydro/eos.rs:833-834`
- **What happens:** The step is cut at the pressure floor (1e-16 by default), so it never gets small when the answer lies below. With `failed_recovery = "atmosphere"` matter of 500 times the floor density is deleted; with `"keep_density"` its pressure becomes 20 times too high and the cell counts as repaired. This concerns all cold matter of a Gamma = 2 gas below a density of 1e-9.
- **Proposed change:** When the step is cut at the floor and still points down, return the state with the floor pressure as a success. (results change; effort S)

### HYD-5. A hybrid gas close to the causal limit: a second solution, or none, is returned without an error

- **Where:** `solver/src/hydro/eos.rs:820-846`
- **What happens:** APR4 with a sound speed squared above 0.86, density above 2.1e-3 and a Lorentz factor above 2.6: about 350 of 500,000 states come back as another state, for example with a pressure 9 times too high. SLy: none. Only a collapsing core gets there.
- **Proposed change:** Bracket the solution and check the residual once before returning. (every result keeps its bits; effort S)

### HYD-6. The positivity limiter guarantees a positive density in one dimension only

- **Where:** `solver/src/hydro/fluid_scheme.rs:391-421`
- **What happens:** Each face is limited as if a cell had two faces. In three dimensions six faces can drain a cell together, up to three times its content. The recovery then catches the cell and the budget counts it.
- **Proposed change:** Say so in the guide; later one factor per cell for all outgoing corrections. (no solver result changes; texts, judges or published statements do; effort S)

### HYD-7. A star on one level and a star on a tree use two different fluid codes

- **Where:** `solver/src/hydro/fluid3d.rs:336-515`, `solver/src/hydro/fluid_cells.rs:541-1035`
- **What happens:** On one level the fluid sits on the grid points and has the exact metric there; on a tree it sits between them (HYD-1). The one-level code runs on one core, computes every face twice, drops the flag of a flux that was set to zero, counts no resets and ignores `temperature_power`. A finding made on one level does not carry over.
- **Proposed change:** A one-level run is a tree with one box; delete `Fluid3d`. (results change; effort M)

### HYD-8. tau is formed by a subtraction and loses digits in cold gas

- **Where:** `solver/src/hydro/fluid3d.rs:645-654`
- **What happens:** Relative error of tau up to 4e-9 at p/rho = 1e-8 (2e-13 of the energy density), against 80 digits.
- **Proposed change:** rho W^3 v^2/(W+1) + (rho eps + p v^2) W^2, which has no cancellation. Changes the last digits of every fluid run, so only together with another change. (results change; effort S)

### RUNL-5. Output times are added up: after some thousand outputs rows come one step late or are missing

- **Where:** `solver/src/run/observer.rs:59-69`, `solver/src/spacetime/cosmology/run.rs:537-549`
- **What happens:** `next += every` collects rounding errors, compared with a tolerance of 1e-9. With the real loop: `every = 0.05` at a step of 0.05 loses its row at t = 2684.45; `every = 0.3` at a step of 0.1 writes every row one step late from t = 4058.7 to 9224; `every = 0.1` from t = 5094.2 to 19206. Values that are exact in binary (0.125, 0.25, 1) never. The time column is right and `roemer waves` resamples uneven times; a reader's own Fourier transform that takes one spacing is wrong.
- **Proposed change:** The k-th output is due at t0 + k times every; save k. In a rewrite the schedule is in whole steps, fixed when the file is read. (every result keeps its bits; effort S)
- **Related:** BUG-7 names the accumulation; new: when it starts and that rows are lost

### RUNL-7. Values outside every sensible range are accepted

- **Where:** `solver/src/run/runfile.rs:1100`, `solver/src/run/runfile.rs:1139`, `solver/src/run/runfile.rs:1880-1888`, `solver/src/run/runner.rs:609`. On `main`: `solver/src/run/runfile.rs:1107`, `solver/src/run/runfile.rs:1146`, `solver/src/run/runfile.rs:1887-1895`.
- **What happens:** `kappa1 = -1` and `eta = -2` turn damping into growth and the run "completes". `spacing = nan` passes `roemer check` ("dt NaN") with exit code 0. `r_out = nan` gives a completed run whose constraint norms are all NaN. `points = 3000001` panics or is stopped by the system. Of 130 changed files most are refused with a good message.
- **Proposed change:** Numbers must be finite, for every key at once; a range per key in the table of keys; the memory checked before the initial data. (every result keeps its bits; effort S)

### RUNL-8. Keys that are accepted and do nothing, not on the list of such keys

- **Where:** `solver/src/run/runfile/no_effect.rs`
- **What happens:** `kappa2` with `kappa1 = 0`; `dissipation_shift_weight` with a frozen shift; `initial` with flat space; `min_box`, `max_boxes` and `efficiency` with `criterion = "none"` and one hole. The output is equal in every bit with and without the key.
- **Proposed change:** The first three entries now; in a rewrite the condition belongs to the key. (every result keeps its bits; effort S)
- **Related:** C-9, BUG-10

### RUNL-9. An error while writing a checkpoint ends a run that could go on

- **Where:** `solver/src/run/drive.rs:218-225`
- **What happens:** On a full disk the run ends with "No space left on device", without a path. The older checkpoints stay whole, and after making room the run resumes to the same bits. But a shared disk that is full for some minutes ends a run of days.
- **Proposed change:** Say which file, go on, try again soon; end only when the last good checkpoint is older than a limit. (every result keeps its bits; effort S)

### RUNL-10. The checksum, not the disk, sets the speed of checkpoints

- **Where:** `solver/src/run/checkpoint/mod.rs:218-256`, `solver/src/run/checkpoint/crc32.rs:41-47`
- **What happens:** 454 MB/s, and every byte goes through it twice, so a checkpoint into a writer that costs nothing runs at 215 MB/s, with a file at about 155 MB/s. `crc32fast`, already among the dependencies, reaches 11.6 GB/s with the same value. Ten GB of state stop a run for about a minute every 15 minutes.
- **Proposed change:** `crc32fast` for both; the bytes of the file stay the same. (every result keeps its bits; effort S)

### RUNL-2. After a fall-back the damaged checkpoint is moved over the good older one

- **Where:** `solver/src/run/checkpoint/mod.rs:455-457`
- **What happens:** One bit of the current file flipped, `.prev` good: the program falls back and goes on, and at the next save the damaged file becomes `.prev`, byte for byte. A second fault before the save after that leaves nothing.
- **Proposed change:** Rename a file known to be damaged to `<name>.ckpt.damaged`. (every result keeps its bits; effort S)

### RUNL-15. `Simulation::checkpoint` resumes with another time step or spacing when the text given by the caller is the same

- **Where:** `solver/src/run/simulation.rs:387-416`
- **What happens:** Library only. Stopped at step 3 of 8 with a step of 0.125; a new object with 0.0625 and also 8 steps resumes and ends "at t = 0.5" in a state 1.7e-3 away from the right one. The documentation asks the caller to put the whole configuration into the text; the saved clock has the step, and nobody compares it.
- **Proposed change:** Compare step, start time and spacing bit for bit. (every result keeps its bits; effort S)

### RUNL-13. Refusals to resume give the wrong advice

- **Where:** `solver/src/run/resume.rs:238`, `solver/src/spacetime/gh/run.rs:352-367`
- **What happens:** With a larger `t_end` after a stop the message says to remove the checkpoint and start again; `--from` does what the user wants. When an observer changed, the key is not named; for generalized harmonic and scalar Gauss-Bonnet runs no key is named at all.
- **Proposed change:** Name the key and the command that works. (every result keeps its bits; effort S)

### RUNL-11. Some errors in the current checkpoint do not fall back to the older one

- **Where:** `solver/src/run/checkpoint/mod.rs:489-505`
- **What happens:** Damage in the four bytes of the version number ends in "container version 0; this program reads version 1" although `.prev` is good; so does (by reading) a read error of the disk. Every other of 1,400 flipped bits and all 1,400 cut files fall back.
- **Proposed change:** Fall back on any error of the current file, and say which file was not used and why. (every result keeps its bits; effort S)

### RUNL-16. Two things that only an extension's observer can meet

- **Where:** `solver/src/run/systems/vacuum_tree.rs:717-719`, `solver/src/run/drive.rs:262-267`
- **What happens:** The last horizon that a tree of black holes hands to other observers is not in its checkpoint: after a resume it is 0 until the next search. `[checkpoint] keep_last` has no effect when an observer ends the run, which no built-in observer does.
- **Proposed change:** Save it with the observer; keep the checkpoint in that case too. (every result keeps its bits; effort S)

### GPH-3. An error of the card is rarely reported as one, on star runs never, and one call panics

- **Where:** `gpu/src/fluid.rs:263-265`, `gpu/src/fluid.rs:336-338`, `gpu/src/fluid_tree.rs:1449`, `gpu/src/fluid_tree.rs:2231`
- **What happens:** Every place that asks something of the card was made to fail once, in whole runs on the emulated card. A star on one level: 40 places, none reported as `Error::Device`, 15 as `Error::Numerics`; two levels: 89 places, 42 as `Numerics`, one panic (`set_excision`, at the start of every star run on a tree); a tree of black holes: 10 of 25 as `Device`. A star run that runs out of memory looks like a failed recovery, with a box and a point. The run always ends and names the driver's text.
- **Proposed change:** One small error type of the device layer that becomes `Error::Device` in one place; `Numerics` only where the flag of the recovery is read; `set_excision` returns a `Result`. (every result keeps its bits; effort S to M)
- **Since 0.15.0:** a program without a driver now gets an error from `Gpu::open` instead of a crash (8ccf4d05). The kinds of errors and the panic named here are unchanged.

### GPH-4. When boxes merge, old and new boxes are on the card together; a card that is full at that moment ends a run that would fit

- **Where:** `gpu/src/refine_tree.rs:142-165`, `gpu/src/fluid_tree.rs:1133-1156`
- **What happens:** Two holes in a small tree: 265 MB during the merger, 246 MB after it; two stars: 276 and 255 MB. With a limit between the two the run ends with "out of memory", although the merged state fits and lies complete on the processor at that moment (uploaded into the same card it goes on). In the examples of the guide the window is 24.2 against 23.7 GB.
- **Proposed change:** Free the old boxes of a changed level before the new ones are made. No result changes, no cost. (every result keeps its bits; effort S)

### GPH-5. For stars the memory foretold for the merger is an upper bound but is printed as the need

- **Where:** `solver/src/run/runner.rs:711-723`
- **What happens:** Two small stars: 458 MB foretold, at most 276 MB held. The forecast takes the largest box that two boxes can become; boxes that meet along an axis of the grid become a smaller one. For black holes the text says "at most".
- **Proposed change:** The words "at most". (every result keeps its bits; effort S)

### GPH-6. Small points in the card's host code

- **Where:** `gpu/src/fluid_tree.rs:1303`, `gpu/src/lib.rs:2157`, `gpu/src/lib.rs:1678-1728`, `solver/src/run/drive.rs:290`. On `main`: `gpu/src/lib.rs:2161`, `gpu/src/lib.rs:1682-1732`.
- **What happens:** The counts of radiation fall-backs are 32-bit numbers over a whole run and read as huge numbers after 2^31. The slabs of a grid larger than the card are sized for 18 GB whatever the card has. After an error in the middle of the slab stepper, page-locked memory can be freed while a copy runs (CUDA only). A state that is no longer finite ends a processor run at that step and a card run at the next observation, so the time in the result differs.
- **Proposed change:** 64-bit counts set to zero every step, as the neighbouring count does; slabs from the free memory; a `Drop` that waits; a sentence in the guide. (every result keeps its bits; effort S)
- **Related:** C-21, C-38

### IDA-6. The spectral solver does not say how accurate it is, nor what the masses of the holes are

- **Where:** `solver/src/run/runner.rs:278-282`, `docs/guide/src/run-files.md:52`
- **What happens:** The spread of the mass over directions, zero for the exact solution, is 6e-12 for R1, 2.5e-6 at mass ratio 100, 1.4e-5 for two spins of 0.9 and 9e-5 for a momentum of five masses. The guide says "solved to round-off". All are good enough, but the user is not told; the program has the numbers and prints none.
- **Proposed change:** Print the mass with its spread and the masses of the holes; warn above 1e-6. (every result keeps its bits; effort S)

### IDA-7. The importers refuse a speed above that of light also where there is no matter

- **Where:** `solver/src/initial_data/lorene.rs:436-463`
- **What happens:** One point of vacuum with a velocity of 1.5 refuses the whole file. The velocity of nothing has no meaning, and the exporter passes on what LORENE gives. Whether real files contain such values is not known.
- **Proposed change:** Test the speed only where there is density, store 0 elsewhere. (every result keeps its bits; effort S)

### IDA-8. A star with Gamma close to 1 uses up all memory

- **Where:** `solver/src/hydro/fluid3d.rs`
- **What happens:** K = 10, Gamma = 1.1, central density 1e-3 is accepted; the integration takes steps of 1e-4 until the pressure has fallen by 10^14 and stores every step. Aborted after 13 s with 4 GB.
- **Proposed change:** A largest radius, and an error in place of a panic. (every result keeps its bits; effort S)

### IDA-9. Small gaps in the readers of LORENE and FUKA files, and one stale line

- **Where:** `solver/src/initial_data/lorene.rs:436-463`, `tools/lorene-export/lorene_export.C:165`, `solver/src/initial_data/punctures.rs:15`
- **What happens:** A NaN in the numbers of the header (frequency, separation, masses) is accepted and printed. An extrinsic curvature in a wrong unit and a shift of the wrong sign are accepted; the constraint at the start would show the first. The exporter does not test `fclose`, so a full disk leaves a short file (which the reader refuses). A comment says that punctures with momentum and spin "follow later".
- **Proposed change:** Check the header like the values; print the constraints of imported data after one restriction (3.8). (every result keeps its bits; effort S)

### SPT-8. A Runge-Kutta step makes five copies of the state and updates them on one thread

- **Where:** `solver/src/spacetime/z4c_grid.rs:1375-1390`. On `main`: `solver/src/spacetime/z4c_grid.rs:1376-1391`.
- **What happens:** Four new arrays for the rates and one copy of the state per step; all seven update loops are serial. 0.6 % of the step on one thread for a box of 129 points a side; calculated from that, 9 % on 16 threads and a quarter on 64.
- **Proposed change:** Two buffers kept by the stepper; the update in the same parallel loop as the rates. (every result keeps its bits; effort S)
- **Related:** adds numbers to C-23 and C-25

### SPT-9. The same `kappa1` damps twice as fast in Z4c as in CCZ4, and the guide gives one rate for both

- **Where:** `docs/guide/src/run-files.md:554`, `solver/src/spacetime/z4c.rs:789`, `solver/src/spacetime/z4c.rs:1005`. On `main`: `docs/guide/src/run-files.md:556`.
- **What happens:** The constraint vector Z decays at 2ακ₁ in Z4c and at ακ₁ in CCZ4. Both are the published forms. CCZ4 here is the fully covariant system (κ₃ = 1); no text says so.
- **Proposed change:** Two sentences in the guide. (no solver result changes; texts, judges or published statements do; effort S)

### SPT-10. Small errors in texts about the grid and the floor

- **Where:** `docs/guide/src/conventions.md:53`, `solver/src/spacetime/z4c.rs:272`, `solver/src/spacetime/chi_floor.rs:3-4`
- **What happens:** The guide calls the grid cell-centred with an odd number of points; the points are vertices and any number is allowed. The comment of `CHI_FLOOR` begins with the line that belongs to `Z4C_FIELDS`. `chi_floor.rs` says that the Maxwell field has the floor (SPT-3).
- **Proposed change:** Correct them. (no solver result changes; texts, judges or published statements do; effort S)

### MUL-6. Two builds with the same version and kernels but different code may work together on one run

- **Where:** `gpu/src/multi/pair.rs:201`, `gpu/src/multi/pair.rs:214-220`
- **What happens:** The greeting compares the version number and the kernels' texts, not the commit, which the program knows and writes into every output. Each side works out by itself which values a message holds; if that code differs, values land in wrong places without a word. Two installed releases cannot get here; a developer who rebuilt one computer only can. This is the only finding about several cards that could touch a result.
- **Proposed change:** The commit in the greeting, a difference refused; the second computer's commit and cards in the output. (every result keeps its bits; effort S)

### MUL-7. The memory estimate leaves out what a move of boxes needs; the planner's margin just covers it

- **Where:** `gpu/src/multi/memory.rs:89`, `gpu/src/multi/moves.rs:99`, `gpu/src/multi/planner.rs:14`
- **What happens:** At the start the estimate equals the bytes held. A move needs 2 to 7 % more on small trees. With cards just large enough by the plan, the fullest was 98.3 to 100.0 % full at the peak; nothing failed. The margin of 3 % is meant for the driver.
- **Proposed change:** The parents' values of a move and its messages belong in the estimate. (every result keeps its bits; effort S)
- **Related:** C-21

### VRF-J. The release test skips values that are not finite, so a value "at 100 M" can be one of another time

- **Where:** `roemer/tests/release_regression.rs:342-355`, `benchmarks/regression/reference.toml:401-408`
- **What happens:** If the horizon finder lost the hole at 60 M, `last_finite` would compare the value at 60 M with the published one at 100 M (within 2 %) without a word. The pinned neighbour would fail, so a change is seen; a new reference recorded from such a run would not be.
- **Proposed change:** `value_at` with the time, and a count of the values left out. (every result keeps its bits; effort S)

### ANA-3. One of the two ways to a horizon lacks the last test of the other

- **Where:** `solver/src/analysis/horizon.rs:1160-1172`, `solver/src/analysis/horizon.rs:1212-1218`
- **What happens:** `find_horizon_from` refuses a surface on which the expansion does not vanish (`MAX_EXPANSION`), with a comment that says why: Newton's method can converge on such a surface when it is badly resolved. `find_horizon` uses the same Newton's method when its flow does not converge, and returns the result without the test. No case was found in which it matters.
- **Proposed change:** The test into the function that both use. (every result keeps its bits; effort S)

### ANA-4. Uneven times are interpolated from four samples that end at the interval instead of lying about it

- **Where:** `solver/src/analysis/waveforms.rs:93-102`
- **What happens:** The comment says "the four samples j-1..j+2 around tk"; the loop stops one sample too late, so the time lies between the last two. The error of the cubic is up to 1.8 times larger. It touches the strain, energy and momentum of runs whose output times are uneven.
- **Proposed change:** `t[j + 1] <= tk` in place of `t[j + 2] <= tk`, with a test on a cubic with one uneven step. (results change; effort S)

### MAG-3. NaN passes the project's logarithm, power and table look-up as an ordinary number, and a NaN of the electron fraction is never noticed

- **Where:** `solver/src/hydro/eos.rs:83`, `solver/src/hydro/eos.rs:127`, `solver/src/hydro/eos/tabulated.rs:408-412`, `solver/src/run/runner/refined_fluid.rs:357-378`
- **What happens:** ln(NaN) = 710.2, ln(-1) = 0, NaN to the power 0.62 = 1.7e191, because they work on the bits; a table takes its lowest density for NaN. In the evolution a NaN of the density, the momentum or the energy stops the run at once and names the cell. A NaN of the conserved electron fraction in one cell gives no message in 40 steps: the cell takes the table's lowest value. The check of the whole state does not look at the electron fraction, the temperature, the vector potential or the radiation. No path that makes such a NaN is known.
- **Proposed change:** Add these arrays to `non_finite_anywhere` and the conserved electron fraction to the check at the head of the recovery. (every result keeps its bits; effort S)

### ANA-8. The index file for ParaView is written anew at every output: 9 GB for 1,000 outputs

- **Where:** `solver/src/analysis/fields_output.rs:293`, `solver/src/analysis/fields_output.rs:412-447`
- **What happens:** With 14 boxes and four fields each output adds 17.9 kB to the index and writes all of it: 33 MB in all for 60 outputs, 8.94 GB for 1,000, where the data of the planes themselves are 3.7 GB. After a crash the files are valid, because both are written under a second name first.
- **Proposed change:** One small index per output and a top file that lists them. (every result keeps its bits; effort S)

### ANA-9. Spin and mass of a hole are taken about the puncture, not about the centre of the horizon

- **Where:** `solver/src/analysis/horizon.rs:463`, `solver/src/run/systems/vacuum_tree.rs:313`
- **What happens:** The angular momentum of a moving hole depends on the point it is taken about, by the offset times the momentum. A hole without spin and with momentum 0.3, searched from a point 0.05 and 0.1 beside its centre, gets a spin parameter of 0.0148 and 0.0296 instead of 0. The value from the approximate symmetry stays at 1e-7. How far a puncture lies from the centre of its horizon during an orbit was not measured.
- **Proposed change:** Take it about `Horizon::centroid()`, which exists. (results change; effort S)

### ANA-10. In star runs the horizon's `l_max` is 4 unless given; the guide says 6

- **Where:** `solver/src/run/systems/fluid_tree.rs:512`, `solver/src/run/systems/point_star.rs:196`, `docs/guide/src/run-files.md:112`. On `main`: `docs/guide/src/run-files.md:113`.
- **What happens:** The horizon observer exists in four versions (vacuum tree, refined star, star on one grid, generalized harmonic). They differ in this default, in the tolerance, in the start of the search, in what is written when nothing is found (NaN in three, zeros and a flag in one) and in the columns: a star that collapses gets no spin and no mass of its hole, although the functions need nothing but the grid.
- **Proposed change:** Say 4 in the guide now. One observer with one table of keys later. (no solver result changes; texts, judges or published statements do; effort S)
- **Related:** C-6

### ANA-11. With the default observer the Python module gives no strain and does not say why

- **Where:** `solver/src/analysis/waveforms.rs:441`
- **What happens:** The default `waves` observer has one sphere, the default order needs three. `nr.waves(path, mass = 1)` returns `strain = None` and the notes do not give the reason, although the comment of the field says so. The command line prints the reason itself and has `--method formula`; the module has no such choice.
- **Proposed change:** The missing note, and `method=` in the Python function (the values are computed already). (every result keeps its bits; effort S)

### ANA-12. The energy of the `psi4` observer is of second order in the coarse time step

- **Where:** `solver/src/analysis/psi4.rs:336-356`, `solver/src/run/systems/vacuum_tree.rs:402-403`
- **What happens:** With frequency times step = 0.25 the energy is 1.2 % and J_z 1.7 % too small, where `roemer waves` on the same samples is right to 2e-5. A second sum beside it uses the rectangle rule.
- **Proposed change:** Drop this observer in format 4: `waves` gives the same three columns, better, and the Weyl scalar of the whole box at every step goes with it (C-37). (results change; effort S)
- **Related:** C-37

### ANA-13. The linear momentum of the waves is missing; when it is added, it must come from the modes at infinity

- **Where:** `solver/src/analysis/waveforms.rs:200-214`
- **What happens:** The file's first lines speak of energy and momentum, but only energy and J_z are formed. From the modes as recorded the momentum would be wrong by 31, 16 and 8 % at r = 15, 30, 60, because neighbouring l have different phases near the source; from the formula of first order 3.3, 0.6, 0.12 %; of second order 0.24, 0.033, 0.004 %.
- **Proposed change:** Energy, all three components of the angular momentum, and momentum as one function of the modes at infinity. (every result keeps its bits; effort S)

### ANA-14. A comment promises the wrong multipoles for a Kerr hole

- **Where:** `solver/src/analysis/horizon.rs:910`
- **What happens:** For a = 0.6 the code gives M2 = -0.3151, M4 = 0.0575, J3 = -0.1323, as the exact horizon does. The comment's formula M (ia)^n is that of the field far away and would give -0.36, 0.13, -0.216.
- **Proposed change:** Correct the comment. (no solver result changes; texts, judges or published statements do; effort S)

### MUL-8. Two small points in the code for several cards

- **Where:** `gpu/src/multi/star.rs:443`, `gpu/src/multi/tree.rs:321-324`
- **What happens:** The shares of the cards could follow a star's matter, but `MATTER = 0.0` switches that off in every run, because it was never measured on a card; about 700 lines wait for it, tests included. On two computers the first one compiles its kernels and only then invites the second, which compiles the same ones.
- **Proposed change:** Measure the first on a card and switch it on, or take it out. Invite before compiling: one compilation less per start. (every result keeps its bits; effort S)

### GSC-15. The failed gauge-wave check has one cause, and its stored numbers show it: a common factor whose logarithm grows as A^2 h^4 t^2

- **Where:** `solver/src/spacetime/gh/equations.rs`, `solver/src/spacetime/gh/testbeds.rs`
- **What happens:** Check 8 (a gauge wave for 1,000 crossings in the generalized harmonic system) failed at A = 0.1; the project suspects the growing mode of Babiuc et al. 2008 and says that this is not shown, and that no order can be read. Both can be read from the two norms it stored (`evidence/lead/gauge_wave/mode.py`). If the error is one factor common to the whole wave, the largest error divided by the root mean square is (1 + A) / sqrt(1 + A^2/2) = 1.0973; a wave out of step gives 1.4142. Stored: **1.0971 to 1.0973 in all three runs at every time from 100 to 1,000**. The logarithm of the factor:

 | A = 0.1 | t = 100 | 500 | 1000 |
 |---|---|---|---|
 | spacing 1/50 | 1.375e-2 | 3.437e-1 | 1.375 |
 | 1/100 | 8.61e-4 | 2.152e-2 | 8.61e-2 |
 | 1/200 | 5.38e-5 | 1.345e-3 | 5.38e-3 |

 So it grows as t^2.00, falls at order 4.00 between every pair of spacings, and is 101 times smaller at A = 0.01: log(factor) = 859 A^2 h^4 t^2. It is not an instability of its own but the steady answer of the mode to the scheme's truncation error, which has a mean in this form of the equations and has none in a conservative form. The mode solves the equations and the constraints, so no damping of constraints removes it.
- **Proposed change:** Write the cause into the results and the guide, beside the verdict, which stands. It matters only where the box is periodic; a boundary that holds the metric at 1 ties the factor down. If long periodic runs with this system are ever wanted: the principal part in conservative form, which changes every digest of the system. (no solver result changes; texts, judges or published statements do; effort S)
- **Related:** check 8 of `verification/new-checks-0.16/`; Babiuc et al. 2008, arXiv:0709.3559

### VRF-K. The failed check of the moving boson star asks for a speed that the standard gauge cannot give

- **Where:** `verification/new-checks-0.16c/PLAN.md`, `solver/src/spacetime/z4c.rs:808-814`
- **What happens:** Check 6 (not in 0.15.0, on `main` since 24 December) asks that a boson star which moves with 0.1 does so within 1 % in the grid's coordinates; it is 6.1 % too slow on all three grids. The shift condition of the code acts like a diffusion equation for slow changes, and the shift that a moving star needs is long-range: what is missing at the star falls only as 1 over the square root of the time. A calculation without a free parameter (linear equations, the star's own mass distribution, the run's eta; `evidence/lead/moving_star/theory.py`) gives 6.10 % over the same window; the runs measured 6.18, 6.13 and 6.11 %. So no error in the shift terms of the field is needed to explain the miss (chapter 9.3).
- **Proposed change:** Write the cause beside the verdict, which stands. For a repeat: compare the path with the calculated one, fixed before the run, or measure the speed from the star's momentum and energy, or use the harmonic gauge. (no solver result changes; texts, judges or published statements do; effort S)
- **Related:** check 6 of `verification/new-checks-0.16c/` (on `main`)

### TLS-13. Scripts for cards that end well without a test

- **Where:** `gpu/amd/test_day.sh:73`, `gpu/test_on_amd.sh:52`, `gpu/test_on_windows.ps1:68`, `benchmarks/runs/testbeds/run_all.sh:29`
- **What happens:** With uncommitted changes `test_day.sh` keeps its results under `<commit>-changed`, whatever the changes are: a kernel broken afterwards was not tested again, "1 passed, 0 failed". `test_on_amd.sh` ends with 0 after it has only changed the user's groups. The Windows script expects the old name of the repository and cannot have been used since. `run_all.sh` prints "all testbeds finished" in every case.
- **Proposed change:** A checksum of `git diff HEAD` in the name of the folder; status 3 for "nothing was tested"; repair or delete the Windows script. (every result keeps its bits; effort S)

### TLS-15. `cluster add` accepts what cannot work

- **Where:** `cluster/src/lib.rs:350-363`
- **What happens:** If an input is missing, the folder is left behind and the job "exists" ever after. Two inputs with one file name: the second replaces the first. A name with a blank never starts, one with a slash is never seen again.
- **Proposed change:** Look at everything before the folder is made; letters, digits, `.`, `_` and `-` in names; a command `remove`. (every result keeps its bits; effort S)
- **Related:** BUG-9

### TLS-17. Small things in the tools

- **Where:** `roemer/src/main.rs:3`, `tools/stable-interface/inventory.py:136`, `cluster/vpn/join.sh:56`
- **What happens:** A file name that is not UTF-8 ends in a panic. The recorded list of environment variables misses `NR_EMULATE_THREADS`, which is read by the C++ text. `join.sh` turns passwords off even if no key was given. Five tests marked "ignored" return and count as passed when they are asked for without their table.
- **Proposed change:** Each by itself. (every result keeps its bits; effort S)

### FLD-4. The constraints of the first-order forms of the fields are neither damped nor measured

- **Where:** `solver/src/spacetime/matter.rs:75-90`, `solver/src/run/registry/builtin.rs:268-290`. On `main`: `solver/src/run/registry/builtin.rs:269-291`.
- **What happens:** Psi = grad phi, b = curl a, and div E and div B of plain Maxwell. In star runs to t = 12 the violations are truncation errors and do not grow (0.1 to 0.5 % of the field). In a collision nobody would see it if they did.
- **Proposed change:** One method "constraints of the field" in the interface and a column for each. In a rewrite no auxiliary fields at all: with second derivatives the complex scalar needs 4 fields for 10, Proca 16 for 22. (every result keeps its bits; effort M)

### FLD-6. `verify_matter` blames right kernels on a periodic grid

- **Where:** `gpu/src/lib.rs:749-762`. On `main`: `gpu/src/lib.rs:753-766`.
- **What happens:** The guide tells users to test their own kernels with it. On a periodic grid it compares with kernels that treat the faces as radiative: 1.0e-2 for the built-in scalar field, where the largest value is 1.4e-3. Its sister function refuses such a grid.
- **Proposed change:** The same refusal. (every result keeps its bits; effort S)

### FLD-7. Massive waves are reflected at the outer edge

- **Where:** `solver/src/spacetime/matter.rs:78-83`
- **What happens:** Every field uses speed 1 there. A wave of frequency omega and wave number k returns with (omega - k)/(omega + k): 0.53 at omega = 1.05 mu, 0.15 at 1.5 mu. The committed runs end before such slow waves come back.
- **Proposed change:** Say it in the guide; in a rewrite the model gives its own condition. (no solver result changes; texts, judges or published statements do; effort S)

### FLD-9. Small things in the fields

- **Where:** `solver/src/fields/maxwell.rs:179-182`, `docs/guide/src/boson-stars.md:72`. On `main`: `docs/guide/src/boson-stars.md`: other text than at 72.
- **What happens:** `velocity`, `phase` or `position` = `nan`: accepted, and the run stops with "non-finite state at t = 0", which names neither star nor key. The guide says that lambda = 2500, A = 0.07 gives a star with a mass wrong by 2 %; the solver refuses it now.
- **Proposed change:** Each by itself. (every result keeps its bits; effort S)
- **Since 0.15.0:** the line on lambda = 2500 is gone from the guide; the other point stands.

### CCE-3. `--l-max 1`, `--radial 1`, `--l-out 0` and `--l-out 1` end in a panic, the last two after the whole evolution

- **Where:** `solver/src/cce/cli.rs:386`
- **What happens:** The options are not checked at the start; the (2,2) mode is looked up at the end without asking whether it exists.
- **Proposed change:** Check the options before the evolution. (every result keeps its bits; effort S)

### CCE-4. The head of `equations.rs` says that angular derivatives are taken at fixed y; the caller converts them to fixed Bondi radius

- **Where:** `solver/src/cce/equations.rs:3-4`
- **What happens:** The code does what it must; whoever rewrites from the comment gets it wrong.
- **Proposed change:** Correct the comment. (no solver result changes; texts, judges or published statements do; effort S)
