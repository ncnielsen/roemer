# The run layer (run files, the run loop, checkpoints, resume, branch, output)

> **Nothing here is approved.** Ask the Author before you change anything because of this page (rule zero, `../00_START_HERE.md`).
> This is the full report of one review pass. Where it differs from `../02_findings.md`, that file is right: it holds the state after the second look.
> Paths: `<REPO>` = a checkout of 0.15.0 (tag `v0.15.0`; the review was made on the commit before it, with the same program code). "Main" in this report means 0.14.0.
> `evidence/` = the folder beside `subsystems/`. Severities here are the reviewer's own.

Paths are relative to the review target (343083a0). "Straight" means a run that was never stopped. Probes, run files, lists of changed keys and logs:
`evidence/run/` (`probe1/`: the probe program; `keytable/`: the prototype of a key table; `files/`, `lists/`, `batch1.sh` to `batch5.sh`, `cli.sh`, `*.log`).
"main: yes" means that `origin/main` (517c66a6) has the same lines. No open branch treats any of the findings (every branch that is not merged was compared under solver/src/run, roemer/src and error.rs:
only warn/one-level-rest-mass, diag/star-drift-0.14 and verify/blind-magnetised-star-0.15 touch the layer, in other places). The numbers of the findings are those of earlier versions of this report; the order is by severity.

## Read
In full (solver/src/run/): mod.rs, drive.rs, resume.rs, clock.rs, controller.rs, observer.rs, output.rs, system.rs, simulation.rs, extension.rs, coarse_holes.rs, machine.rs, cards.rs, runner.rs, runner/reach.rs,
runner/refined_fluid.rs, runfile.rs, runfile/{checks,no_effect,upgrade,every_key}.rs, registry/{mod,builtin}.rs, checkpoint/{mod,crc32,sha256,tests,identity,identity_v1,legacy}.rs,
systems/{mod,single_grid,tree,vacuum_tree,point_star,fluid_tree,star_tracking}.rs; solver/src/{error,lib,prelude}.rs; roemer/src/{cli,lib,main}.rs, roemer/src/cli/outputs.rs; solver/src/spacetime/gh/run.rs,
solver/src/spacetime/cosmology/run.rs. In part: residency.rs (planner), sgb/run.rs, the tests of identity and legacy, solver/tests/run_loop.rs, docs/guide/src/run-files.md.
Not read: runner/refined_fluid/{tests,emag_diagnosis,magnetised_star}.rs, runfile/upgrade/tests.rs, registry/tests.rs, docs/guide/src/{outputs,extensions}.md.

## Findings

### RUNL-14. `Simulation::run_until` called again on the same object starts the clock at step 0 with the evolved state
- Severity: high by the briefing's scale (silently wrong; library only, runs from run files are not affected)
- Evidence: RUN (`probe1 sim`, `batch5.log`): box of 13 points, 8 steps of 0.125 to t_end = 1. `sim.run_until(log, Some(3))`, then `sim.run(log)`: expected the state of 8 steps; actual: the state differs from the straight run by up to 3.4e-3 and is, bit for bit, the
  state of 11 steps, reported as t = 1. The observers see t = 0 a second time. Resuming in a new object from the checkpoint is right (difference 0).
- Where: solver/src/run/simulation.rs:441 and on (`Clock { first: self.first_step, .. }`; `first_step` is set only in `checkpoint()`, :387-416). main: yes (:427, :367).
- Why it matters: `run_until` is public and returns `false` for "halted"; calling it again is the natural next line.
- Proposed change: `self.first_step = s` when halted (the loop knows the step), and refuse a call after the end. Changes the result only of the faulty use; no golden digest; effort S. In the rewrite this method goes (see "Rewrite notes").

### RUNL-4. Two processes with one run name in one folder: no lock; with two versions of the file both report "completed" and one result is lost without a word
- Severity: medium (a lost result that nobody notices; it happens when a file is corrected and started again while the first run still runs)
- Evidence: RUN, real program (`batch4.sh`): `roemer run --out q e.toml` (flat box, t_end 40), after 1.5 s the file changed (dissipation 0.1, observer every 0.5) and the same command given again. Expected: the second is refused, or says that a run is in progress. Actual:
  both end with "completed", neither log has a warning, the folder holds the results of the one that ended last. With the same file twice and a checkpoint at every step (`batch1.sh`), in 3 of 3 trials one process ends with `checkpoint: No such file or directory (os error 2)`
  (no file and no cause named); the other's results are right.
- Where: solver/src/run/output.rs:135-140, solver/src/run/checkpoint/mod.rs:439-464 (fixed names `.h5.tmp`, `.ckpt.tmp`, no lock); roemer/src/cli/outputs.rs compares the files of one command only; roemer/src/cli.rs:363 (`replaces`) sees an output that exists at the start, but the
  first output is written after 300 s. main: yes.
- Proposed change: a lock file `<out>/checkpoints/<name>.lock`, held with the operating system's advisory lock (released by the kernel also after kill -9) from before the initial data to the end; the refusal names the process and the computer. Results unchanged, no cost, effort S.

### RUNL-12. "Already completed" does not look at the input files: after a star's file or a table was made again, `roemer run` keeps the old result
- Severity: medium (an old result taken for the new one)
- Evidence: RUN, real program (`out/wt`): LORENE star of central density 1.28e-3 run to its end; the values file made again under the same name with 1.0e-3; `roemer run` says "completed to t = 0.5 with this run file: skipped". With `--rerun`: rho_c 0.001 and rest mass 1.367 in place of 1.522.
- Where: roemer/src/cli.rs:339-359 (compares the run file's text or its parsed form). The checkpoint does hash the input files (solver/src/run/checkpoint/identity.rs:230-255) and refuses a changed one; the finished output does not have the hashes. main: yes (:201).
- Proposed change: write the hashes into the output's attributes and compare them (another version of the program is already said in the message). An output without them: skip as today, with a note. Results unchanged, effort S.

### RUNL-1. The results are written without fsync and the checkpoints are deleted right after, so a power cut at the end of a run can leave neither
- Severity: medium (only when the computer loses power or its system crashes within some seconds of the end; then the whole run is lost)
- Evidence: RUN (by the lead, real program under strace: temporary file, rename, unlink of the checkpoints, no fsync); READ
- Where: solver/src/run/output.rs:135-140 (`fs::write`, rename); solver/src/run/drive.rs:338-347 (`finish` deletes `.ckpt` and `.prev`, comment "the results are on disk"); the same way of writing in solver/src/analysis/fields_output.rs:466. The checkpoint itself is written
  properly (file synced, renamed, folder synced, checkpoint/mod.rs:439-464). main: yes (output.rs:94-100, drive.rs:282-290).
- Proposed change: one function `write_durably(path, bytes)` (temporary file, sync, rename, sync of the folder) for output, 3D fields and checkpoint. Results unchanged; one fsync per 300 s; effort S.

### RUNL-3. A completed generalized harmonic or scalar-Gauss-Bonnet run is computed again and its output replaced, against the program's own help
- Severity: medium (hours repeated; the numbers come out the same)
- Evidence: RUN (by the lead, and here in `cli.sh`: `roemer run --out o g.toml` twice computes twice; a Z4c file says "skipped (roemer run --rerun computes it again)")
- Where: roemer/src/cli.rs:772-780: these files are run before `skip_reason` (:783) is asked; the head comment :3-11 promises the skip for every file. `--rerun` is accepted for them without effect. main: yes (:573 before :581).
- Proposed change: ask `skip_reason` for every file before the kind of run is decided. Results unchanged, effort S. Gone when both systems use the one reader (C-2, C-16).

### RUNL-6. A panic in a run of the built-in systems ends the whole queue; the files that follow are not run
- Severity: medium
- Evidence: RUN (`cli.sh`): `roemer run --out p bad.toml b.toml` with `k = inf` in bad.toml: panic (solver/src/hydro/fluid3d.rs:957), exit status 101, b.toml never started. `roemer check bad.toml` had found nothing (status 0). A second way in, with sensible values:
  a LORENE star on 17 points of spacing 2 passes `roemer check` and panics in solver/src/initial_data/lorene.rs:796 ("sphere outside the grid").
- Where: roemer/src/cli.rs:781-802 has no `catch_unwind`; runs of extensions have it (:824-839). main: yes (:620 only for extensions). Relates to BUG-8, which lists reachable panics; new is what each costs: the night's queue.
- Proposed change: one function runs any file (built-in, GH, sGB, extension) under `catch_unwind`, reports the failure and goes on; exit status not 0 at the end. Results unchanged, effort S.

### RUNL-17. Every key, observer and system is listed by hand in many places; the registry's second key table is unused for the built-in pieces and wrong
- Severity: medium (cost of every change; the source of RUNL-7 and RUNL-8)
- Evidence: READ (counts by search, tests and comments left out). Adds the exact places to C-6, C-8, C-9.
  - One key (`[evolution] dissipation_shift_weight`): runfile.rs:1111-1118 (value), :1855 (list of names), :1901 (read), :788; no_effect.rs:40, :49; checkpoint/identity.rs:524-525; registry/builtin.rs:48; spacetime/cosmology/run.rs:236-237; the field in spacetime/z4c.rs; then the kernels, five places in
    the guide, `every_key/holes_spectral.toml`, three tests.
  - One observer (`magnetic`, no keys of its own): systems/fluid_tree.rs:529 (made), :595 (columns), :948 (names allowed), :951 (condition); registry/builtin.rs:151, :157, :204; runfile.rs:1027, :1060; solver/examples/h5dump.rs:9; two guide pages. Three lists of names must agree by hand.
  - One system (cosmology): 28 places in 14 files outside its own folder: gpu/src/{cosmology.rs:202, lib.rs:126, multi/periodic.rs:222, multi/room.rs:18,64,82,171, multi/run.rs:19,257}; solver/src/run/{cards.rs:167, system.rs:32,155, runfile.rs:808, runfile/no_effect.rs:30, runner.rs:547,810,1077,1239,1252,1295,
    runner/reach.rs:43,83,113, registry/mod.rs:707,708,743, checkpoint/identity.rs:310, checkpoint/identity_v1.rs:457}.
  - registry/mod.rs:770 skips built-in observers, so their `systems` (builtin.rs:154-160) are never used, and nothing notices that four types are wrong: `follow` is Text (:33, a number is allowed too), `dissipation_shift_weight` Number (:48, "8/3" too), `ram_expansion` Text (:58, false too), `eos` Text (:67, a table too). main: yes.
- Proposed change: one table of keys as data ("Rewrite notes", with a prototype that runs). Effort L; results unchanged if the canonical text keeps its rules.

### RUNL-5. Observer times are added up (`next += every`): after some thousand outputs rows come one step late or are missing
- Severity: low (the time column is right; `roemer waves` notices uneven times and resamples (READ, solver/src/analysis/waveforms.rs:89-100); a reader's own Fourier transform may not)
- Evidence: RUN with the real loop `run::drive` on a system that does nothing (`probe1 sched EVERY DT STEPS`, `sched.log`):

  | every | step | last row on time | then |
  |---|---|---|---|
  | 0.05 | 0.05 | t = 2684.45 | the next row (2684.50) is missing |
  | 0.3 | 0.1 | t = 4058.7 | every row one step late until t = 9224 |
  | 0.1 | 0.05, 0.025 | t = 5094.2 | every row one step late until t = 19206 |
  | 0.1 | 0.1 | t = 5094.2 | the next row (5094.3) is missing |
  | 0.6 | 0.2 | t = 6469.2 | one step late |
  | 0.2 | 0.1 | t = 9913.4 | one step late |
  | 0.2 | 0.2 | t = 9913.4 | the next row (9913.6) is missing |
  | 0.4 | 0.2 | t = 19551.6 | one step late |
  | 0.125, 0.25, 1.0 | any | never (exact in binary) | |

- Where: solver/src/run/observer.rs:59-69 (`*next += every` against `t + 1e-9`); the same in spacetime/cosmology/run.rs:537-549. main: yes (:61, :469). BUG-7 names the accumulation; new are the times at which it starts, and that rows are lost when `every` is one step.
- Proposed change: count outputs, the k-th is due at `t0 + k * every`; save k in place of `next` (new version of the observer's section, the old one read as `round(next / every)`). Rows before the first late one stay as they are; whether a golden run is long enough to change must be run. Effort S.

### RUNL-7. Values outside every sensible range are accepted; what happens then depends on the key
- Severity: low (needs a wrong file, but `roemer check` exists to find it and does not)
- Evidence: RUN (`batch2.log` to `batch4.log`, 130 changed files in `lists/all.txt`). Most are refused with a good message; not refused before the run:

  | input | what happens |
  |---|---|
  | `kappa1 = -1`, `eta = -2` (black hole) | "completed", no warning; each turns a damping term into growth |
  | `spacing = nan` | `roemer check`: "spacing NaN ... dt NaN; the run ends at t = NaN", status 0; the run stops with "non-finite state at t = NaN" |
  | `kappa1`, `kappa2`, `eta`, puncture `position`, `radial_velocity` = nan | the initial data are computed, then "non-finite state at t = ..." or "the shift has blown up"; the key is not named |
  | `[[observe]] r_out = nan` | "completed", every norm is NaN |
  | `k = inf`, `rho_c = inf` | panic (RUNL-6) |
  | `points = 3000001`; 2642247 | panic "capacity overflow"; process aborted by the allocator |
- Where: solver/src/run/runfile.rs: `num` :1100 and `vec3` :1139 take nan and inf; comparisons that nan passes :1158, :1627, :1643, :1739, :1776, :2008; no range for `kappa1`, `kappa2` :1880 and `eta` :1888; runner.rs:609 multiplies `points` unchecked. main: yes (kappa and eta :1748, :1756; the others not compared line by line).
- Proposed change: `num` and `vec3` refuse non-finite numbers once for all; ranges per key; the memory a processor run needs compared with what there is before the initial data, as the GPU path does (`room_for`). Valid files unchanged. Effort S (memory: M).

### RUNL-8. Keys that are accepted and do nothing, not on the list in `no_effect.rs`
- Severity: low
- Evidence: RUN, output bit for bit equal with and without the key (`batch5.log`, `batch3.log`): `kappa2` beside `kappa1 = 0` (`divide_by_lapse` is on the list); `dissipation_shift_weight` beside `[gauge] shift = "frozen"` (cosmology refuses the key for this reason);
  `[gauge] initial` with `kind = "flat"`; in `[grid.adaptive]` with `criterion = "none"` and one puncture `min_box`, `max_boxes`, `efficiency` (with several holes they may count; not run).
- Where: solver/src/run/runfile/no_effect.rs. Relates to BUG-10, C-9. main: yes.
- Proposed change: the first three entries now (S); in the rewrite the condition stands in the key's own row, so no key can be without one.

### RUNL-9. An error while writing a checkpoint ends the run, though it could go on and the earlier checkpoint is good
- Severity: low
- Evidence: RUN (`batch2.sh`, file system of 1 MB): `checkpoint: No space left on device (os error 28)`, without the path; run ended; `.ckpt` and `.prev` whole. After making room the run resumes and equals the straight run bit for bit.
- Where: solver/src/run/drive.rs:218-225. main: yes (:162).
- Why it matters: a shared disk that is full for some minutes ends a run of days, which waits until somebody looks.
- Proposed change: log it with the path, go on, try again at a shorter interval; end when the last good checkpoint is older than a limit (say 2 h). The last write of the results must stay an error, as today. Effort S.

### RUNL-10. The checksum, not the disk, sets the speed of checkpoints
- Severity: low (speed)
- Evidence: MEASURED (three repeats, one thread, 128 MB, `batch5.log`): crc32 of the program 453, 454, 454 MB/s; the crate `crc32fast` (already in the dependency tree) 11.6, 11.7, 11.0 GB/s with the same value. Each byte goes through it twice, so writing into a writer that costs
  nothing runs at 218, 217, 210 MB/s: the checksum is all of it. With file and fsync 154, 175, 145 MB/s, reading 205, 173, 180 MB/s. (On the computer under load: 110 and 125 MB/s.)
- Where: solver/src/run/checkpoint/mod.rs:218-256, checkpoint/crc32.rs:41-47 (a table step per byte, for each section and again for the file). main: yes (the file is the same).
- Why it matters: 10 GB of state stops the run for about a minute at each checkpoint, 6 to 8 % of the time at the default of 15 minutes. By the numbers above about a third of that would remain here.
- Proposed change: `crc32fast` for both. The file's bytes stay the same. Effort S.

### RUNL-2. After falling back to `.prev`, the next checkpoint renames the damaged file over the good `.prev`
- Severity: low (needs a second fault within one checkpoint interval)
- Evidence: RUN (`batch2.sh`): one bit of the current file flipped, `.prev` good; the program falls back and goes on; after the next checkpoint `.prev` is the damaged file, byte for byte. A second fault then leaves nothing ("falling back to ... .prev", "checkpoint refused: ... not a Roemer checkpoint").
- Where: solver/src/run/checkpoint/mod.rs:455-457. main: yes.
- Proposed change: when `load` falls back, rename the damaged file to `<name>.ckpt.damaged`. Effort S.

### RUNL-15. `Simulation::checkpoint` resumes with another time step or spacing if the caller's text is the same
- Severity: low (the documentation asks for the full configuration in that text; library only)
- Evidence: RUN (`batch5.log`): stopped at step 3 of 8 with step 0.125; a new object with step 0.0625 and also 8 steps resumes and ends "at t = 0.5" with a state 1.7e-3 away from the straight run's. A grid of half the spacing and as many points is accepted too.
- Where: solver/src/run/simulation.rs:387-416 compares the text, the number of steps, the size and the number of observers; the saved clock has dt (clock.rs, `header`), nobody compares it. main: yes (:356).
- Proposed change: compare dt, t0 and the grid's spacing bit for bit. Effort S.

### RUNL-13. Refusals to resume: what to do is missing or wrong
- Severity: low
- Evidence: RUN (`mutate_flat.log`, `batch1.log`): a larger `t_end` after a stop: "... the numerics differ ([evolution] t_end); remove it to start again", where `roemer run --from CHECKPOINT FILE` does what the user wants (accepted in the same probe). Changed observers: "the observers differ", no key.
  GH: "a checkpoint of another run file (remove it to start again)", no key.
- Where: solver/src/run/resume.rs:238 and on; solver/src/spacetime/gh/run.rs:352-367. main: yes (:248; gh/run.rs:420).
- Proposed change: name the key, and `--from` when only numerics or observers differ. Effort S.

### RUNL-11. The fall-back to `.prev` does not cover the version number and read errors
- Severity: low
- Evidence: RUN: in the program, damage in the four bytes of the container's version number ends in "container version 0; this program reads version 1" although `.prev` is good (`batch2.log`); every other one of 1400 flipped bits and all 1400 truncations of a 391 kB file fall back. READ: an I/O error on the
  current file (bad sector) does not fall back (checkpoint/mod.rs:495). main: yes.
- Proposed change: fall back on any error of the current file and say which file was not used and why. Effort S.

### RUNL-16. Two things that only an extension's observer can meet
- Severity: low; Evidence: READ
- `Shared::horizon_r` and `horizon_centre` of a vacuum tree are not in its checkpoint (systems/vacuum_tree.rs:717-719), though :363 fills them for other observers: after a resume they are 0 until the next search. `[checkpoint] keep_last` has no effect when an observer ends the run (drive.rs:262-267); no built-in observer does. main: yes.

## Checked and found right (RUN unless said otherwise; "equal" is bit for bit: output series, attributes except those of the wall clock, and the state in the checkpoint kept at the end)
- **Stop and resume equals the straight run**: flat box, observer interval not a multiple of the step (7 stops); a black hole with constraints, track, psi4, waves, horizon, adm (3); a followed hole; two holes whose boxes merge, stopped two steps before the merge to two after (5);
  adaptive boxes, stopped before, at and after a regrid (3); a star on one level (3); two moving stars, each with its box (2); a magnetised star on two levels with tracers of three kinds and horizon searches at two rates (3); a boson star (2); a cosmological perturbation (3); GH linear wave, gauge
  wave and a time-dependent fixed boundary (9 stops each). The suspicion from reading that GH's `tree.t` differs in the last bit after a resume is refuted.
- Resumed with another number of threads (1 to 4 and 1 to 3): equal. Stopped several times in one run: equal.
- `kill -9` at random moments with a checkpoint at every step: 15 kills in 6 runs, three of them during a write: each run ends equal; no temporary file stays.
- **A run file changed between stop and resume is always refused**: `keytable identity` changed every key in effect in six files (243 changes, one at a time): the identity sees each one. Defaults written out, comments, `1.0` for `1` are rightly no change. Nothing is accepted silently.
- `--from`: the same file gives the straight run's rows bit for bit; changed `riemann`, `threshold`, `kappa1`, `eta`, `lapse`, `courant`, `t_end`, `every`, `dissipation` accepted; changed grid, masses, densities, scheme refused with the key named.
- Full disk at the final write: the checkpoints stay, the error names the file, the run resumes after making room, equal. Read-only folder: refused in 5 ms, before any computing.
- Wrong files: zero and negative steps and times, misspelled keys (with a suggestion) and tables, double keys, wrong types, missing or unknown `format`, spheres outside the grid, holes on grid points: refused with a message that names the key and the remedy.
- Output: 1e6 rows of 30 columns (240 MB) are written in 1.2 s, 0.4 % of the time at one write per 300 s; 272 MB of memory, 625 MB while writing. No duplicates or gaps after a resume, because the rows come from the checkpoint and not from the file on disk.
- READ: a state that is not finite is never written; the record of the chi floor is a maximum, a minimum and a first time, so a step seen twice does not count twice.

### What a checkpoint holds (RUN: `probe1 ckinfo`; for the rewrite's list of parts)
| kind of run | sections |
|---|---|
| all | header: clock (step, steps, t0, dt, t as bits), identity in parts, inputs, lineage, writer; `observer/i/<kind>` (next time and its own state); `output` (the whole HDF5 file so far) |
| vacuum tree, boson star | `tree.layout`, `tree.fields`, `tree.older` and `tree.older.present` (the time levels that refinement interpolates between), `tree.time`, `controller/tracking` |
| stars on levels | the same and `fluid.u`, `fluid.q`, `fluid.budget`, `mhd.mag`, `controller/excision`, `/horizon_centres`, `/tracking`, `/budget`; tracers in their observer's section |
| star on one level | `grid.fields`, `fluid.u`, `fluid.q` |
| cosmology; GH | `cosmology.state`; `gh.box/level/box`, `gh.layout`, `gh.excision` |

Not saved: phase times (the attribute `timing` covers the last part of a resumed run only), counters of atmosphere resets and the ring of recovery failures (their text says so, READ), the last horizon of a vacuum tree (RUNL-16). There are no random numbers and no adaptive time steps in this layer.
Steps that end by the clock on the wall (checkpoints, output every 300 s) change no result: shown by the kills above.

## Tests: what they would not catch
The tests pass, so each of RUNL-1 to RUNL-15 is a gap. What would close them:
1. State missing from a checkpoint: the resume tests compare rows, not states. `[checkpoint] keep_last` allows more: compare every section of the kept checkpoint. The probe's `resume` command is this test in 100 lines; run over the files in `runfile/every_key/` that need no data file and no card, stopped at two steps each.
2. A key missing from the identity: each key needs its own line in a test today. With a key table the test writes itself (`keytable identity`, one function, 243 cases in seconds).
3. Long schedules: a system that does nothing runs 1e6 steps through `drive` in 0.3 s; assert equal spacing.
4. The queue: that every kind of run is skipped, guarded and reported alike (`skip_reason` is tested as a function, not that each path asks it).
5. Failing and concurrent writers: `checkpoint::save` and `RunOutput::write` call the file system directly; a folder on a file system of 1 MB, or a writer that fails at byte n, tests both.

## Rewrite notes
**What carries its weight.** `System` (seven systems, one loop; a new one needs 12 lines to run in it, the probe's `Dummy`), `Controller` (12), the checkpoint container with named sections, the split of the identity into state, numerics, observers and inputs. **What does not**: `Simulation` (a second front door with its own observer trait,
identity and both faults above), `Policy` (six switches so that logs differ between systems), the registry as a second description of the built-in pieces, seven copies of the start (vacuum_tree.rs:664-756, point_star.rs:457-521, fluid_tree.rs:940-1083, cosmology/run.rs:640-714, gh/run.rs:372-439, sgb/run.rs:214-278, simulation.rs:387-490; C-2 counts six).

**1. One table of keys as data.** Prototype: `evidence/run/keytable/` (compiled; 285 lines in two files). A row: table, name, type with range, default, unit, part of the identity, "applies when", text for the guide. No function names a key. From the table come the reader (all errors at once, suggestions), ranges, "has no effect" refusals,
the identity and the reason why a resume is refused, `roemer check`, the guide's tables, a JSON schema. Measured against today's reader:
- on the 88 run files of the repository for flat space, black holes and TOV stars both give the same verdict on 87; the last has a `[device.machine]` table whose rows were left out;
- of 130 changed files today's reader refuses 59 before the run, the table 94. It refuses every case of RUNL-7 and the first three of RUNL-8. One goes the other way: `rho_c` below the atmosphere is a relation between two keys.
It would replace: the hand-written key lists and reads of runfile.rs, no_effect.rs, both tables of registry/builtin.rs, the text builders of identity.rs, the readers of GH and sGB (gh/runfile.rs, sgb/runfile.rs), the tables in docs/guide/src/run-files.md. What stays code: about 15 relations between keys (points = 1 mod 4 with levels; holes against grid points;
spheres inside the grid; atmosphere below the star), as a list of functions beside the table.
*What breaks if this is done carelessly:*
- A new key with a default must not change the identity of a run that does not give it, or every running checkpoint is refused after an update (today the "printed only when given" rules, identity.rs:523-588). Rule: compare key by key; a key that is absent has the default of the version that wrote the file. So a changed default needs a version in the row.
- Computed defaults (`failed_recovery` with a field, `common_points`, `r_out`, `xi`, `[grid.adaptive] from`) must be computed by the same expressions, or results change in the last bit. "8/3" must give the same number.
- A default written out, `1` for `1.0`, comments and the order of keys are no change; `[device]` and `[checkpoint]` are never part of the identity (a run goes from processor to GPU and back).
- Format 4 files get a new identity text; checkpoints of format 3 runs cannot be compared with it. Say so (D65 allows it), instead of a silent refusal.

**2. One state machine for start, resume and branch.**
```
Session::begin(run, folder, from) -> Fresh | Resume(checkpoint) | Branch(checkpoint) | Done | Refused(why)
```
The lock first; then the decision, from the headers alone and before any initial data; then room, data (only for Fresh, or what a system says it needs), restore, loop, close. *Behaviour of today that must survive:*
1. The run's own checkpoint wins over `--from`: a queue starts the same command again after a kill, and it must go on, not branch again. (READ: point_star.rs:486-495; the log does not say it today and should.)
2. A checkpoint is taken at the start of a step, before its observations; the rows are those inside the checkpoint, never those of the `.h5` on disk, which may be newer.
3. t = t0 + s * dt from the step number, never added up. A branch with the same dt keeps t0 and the step number (its rows equal the straight run's bit for bit); with another dt it counts from the checkpoint's time.
4. Observers' next times, tracked places, step counts of controllers, failure counters, `keep_density` of old files: every part saves and restores itself, in a fixed order; on a branch, observers that are the same carry their state over (`carry_key`), others start at their next multiple.
5. The refusals come in this order: identity, room on the cards, cards of other computers (they must answer before hours are spent), then the data. Today the identity comes last: a resume, and even a refusal, first computes the initial data again (MEASURED once, spectral data of two holes, 25 points: 5.6 s for data and one step, 4.4 s to resume with nothing
   left to do, 5.1 s until the refusal of a changed `t_end`).
6. A state that is not finite is never saved; two generations; a failed run leaves its output with `result = "failed at ..."` and its checkpoint. `stop_after` counts from the start of the run. A kept last checkpoint resumes to "nothing left to do" with an equal output.
7. The device, the number of cards and threads may change at every resume.

**3. Types.** `Run` (the checked file; cannot be made otherwise) - `Plan` (steps, times of each observer in whole steps, boxes, memory) - `Session` (one of the states above, owns the lock) - `Part { name, version, save, restore }`, implemented by the system, each controller and each observer. The checkpoint is the list of all parts, and `begin` refuses a file with a part
missing or left over; so nothing can be forgotten silently. `Simulation` becomes `Session` built from Rust values in place of a file.

**4. Files.** Keep the container (named sections, checksum per section, two generations), with `crc32fast`; add dt and spacing to what is compared; put the input files' hashes into the output too. Keep one HDF5 file, rewritten whole and with fsync: by the measurement above a journal is not needed up to about 1e6 rows of 30 columns (ten times that, extrapolated: 12 s and 6 GB of memory per write). Add a `unit` attribute per column (READ: today there is none).

**5. What the core must not know**: TOML, the names of files and folders, HDF5, words of the command line ("remove it to start again", "--rerun"), wall-clock minutes. It needs: `Plan`, `Part`, a sink for rows, a sink for events.

**6. Errors and messages.** One enum with kind, key or path, and source; today `From<checkpoint::Error>` loses the I/O kind (solver/src/error.rs:227-231) and 104 signatures under run/ return `Result<_, String>` (CODE-14), which is why RUNL-4 and RUNL-9 show the system's message without the file. Log lines become events (step, warning, checkpoint written, resumed, ended)
that the program words.

**Order of work** (each step ships alone, golden digests unchanged): the small fixes RUNL-1, 3, 4, 6, 12, 14; the resume test over all parts (Tests, 1); `begin` for the four systems of run files, then GH and sGB; the key table for format 4, first beside today's reader with both verdicts compared, as the prototype does; `Simulation` last.

## Performance
- Checkpoints: RUNL-10. Output: no problem up to 1e6 rows. The loop itself costs 0.3 microseconds per step.
- A resume computes the initial data again (numbers in the notes above); for data solved in minutes to hours this is what a resume costs.
- `roemer waves` is quadratic in the number of rows (documented at analysis/psi4.rs:418; MEASURED, five modes, one radius: 1000, 2000, 4000, 8000 rows take 0.4, 1.0, 3.6, 14.3 s; 80,000 rows did not end in 10 minutes).

## Not checked, open questions
- GPU runs, several cards, cards of another computer lost in the middle of a run; GH and sGB black holes (their files need a GPU).
- Runs with neutrinos, a tabulated equation of state or FUKA data (no table or data set here): whether their state is complete in a checkpoint was not run.
- Real power cuts, network file systems (rename and locks there), other operating systems. Checkpoints of 0.9 beyond the existing tests. Extensions' own observers over a resume.
- Whether RUNL-5's change touches a golden digest.
