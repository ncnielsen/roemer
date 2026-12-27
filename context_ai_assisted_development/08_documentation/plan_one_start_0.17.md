# Plan: one way to start, to continue and to branch a run (RW-10, second half)

Written before the program. Base: 009a7851 (`try/step1-0.17`). Design: `design_run_file_format_4.md`, section 7, step 3. Still format 3.

## Today

The sequence "make the folders, look for a checkpoint, check it, take it over, set the clock, write the lineage, run the loop" is written seven times:
`run/systems/vacuum_tree.rs`, `point_star.rs`, `fluid_tree.rs`, `spacetime/cosmology/run.rs`, `spacetime/gh/run.rs`, `spacetime/sgb/run.rs` and the library's
`run/simulation.rs`. They differ in:

| | vacuum, one-level star, stars on boxes | cosmology | gh | sgb | `Simulation` |
|---|---|---|---|---|---|
| Whose run | identity version 2 (or 1) of the run file | the same, no version 1 | the file's text without `[device]` | the same | the caller's text, steps, number of observers |
| Header also holds | version-1 text | | the outer edge begun with | | |
| Begun under an earlier default | `resume::as_started`, before the build | | the outer edge, after the build | | |
| Copy of a 0.9 checkpoint | yes | no | no | no | yes |
| Time of a step | t0 + s dt | its own list | t0 + s dt | t0 + s dt | t0 + s dt |
| Told the time after a restore | no | the step | the time | the time | no |
| Branch | yes | refused | refused (`roemer`) | refused (`roemer`) | no |
| Masses in the log at a start | yes | no | yes | yes | no |

## What is made

One module `run/begin.rs`. A system builds itself, its observers and its controllers and says whose run it is; `begin` does the rest for all seven: folders and
paths, decision (own checkpoint, `--from`, start), check, restore on top of `run/state.rs`, clock, output, notes, lineage, header, and hands over to `drive::launch`.
The seven copies go in the same step. What differs is data (the table above), not code.

## What stays

1. The run's own checkpoint wins over `--from`.
2. The time is t0 + s dt from the number of the step. A branch with the same time step keeps t0 and the number.
3. The rows are those in the checkpoint, not those of the output on disk.
4. The order: system, observers, controllers.
5. A kept last checkpoint resumes to "nothing left to do" with an equal output.

## What does not belong to this step

- Branches of cosmological, gh and sgb runs: gh and sgb files have no split into state and numerics before format 4. They stay refused, in one place.
- Everything that changes behaviour: RUNL-3 (completed gh and sgb runs computed again), RUNL-4 (a lock), RUNL-12 (checksums in the output), RUNL-13 (advice in refusals),
  RUNL-14 and RUNL-15 (`Simulation`). Each gets one place to be made in.
- No stored value, identity or digest is recorded again. If one would have to change, the work stops.

## Criteria

The old program is 009a7851, the new one this branch, both release builds, on the processor. Runs: a hole with a moving box, two holes with chains (BSSN), an adaptive grid, a boson
star, a star on one level, stars on boxes with `mc`, with `minmod` and with a magnetic field, a cosmological run, gh with one-sided differences and with the copied sphere from the
horizon, sgb, and a `Simulation` with an observer that has a state.

1. **Start**: straight run, both programs: every row of every series, every section of the checkpoint of the last step, every attribute of the output, the checkpoint's header and the log equal.
   Left out: the times on the clock (`time_utc`, `resumed_by`, `timing`, seconds in the log) and the folder's name.
2. **Resume**: stopped in the middle and continued, both programs: the same, and rows and state equal the straight run's.
3. **Crossed**: a checkpoint written by the old program and continued by the new one, and the other way round: rows and state equal the straight run's.
4. **Branch** (vacuum, stars; same time step, another time step, a changed observer): both programs from a checkpoint of the old one: as 1. Cosmology: the same refusal.
5. **Refusals**: a checkpoint of another run file, of another system, damaged with a good `.prev`, damaged without, and `--from` a file that is not there: the same message. A message may only
   become better, and each that changes is listed.
6. **Older checkpoints**: the tests of `legacy_fixtures`, `golden_runs`, `run_loop`, `puncture_solver`, identity v1 and v2 pass with no recorded file changed (`git diff` of `solver/tests` recorded files empty).
7. Outside `run/begin.rs` and `run/resume.rs` no code of the solver opens a checkpoint to go on from it (search).
8. The program is shorter: fewer lines in `solver/src` than before, tests aside.
