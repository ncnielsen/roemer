# One way to start, to continue and to branch: the old program against the new

Step 3 of `design_run_file_format_4.md` (section 7), for format 3. Plan and criteria: `plan_one_start_0.17.md`. Old: commit 009a7851. New: `run/begin.rs` on
`rebuild/one-start-0.17`. Both release builds, on the processor, 27 December 2026.

    begin_runs make O          (old)        begin_runs make NO O       (new, from the old one's checkpoints)
    begin_runs make N          (new)        begin_runs make ON N       (old, from the new one's checkpoints)
    begin_runs compare O N;  SAME_CHECKPOINTS=1 begin_runs compare O NO;  SAME_CHECKPOINTS=1 begin_runs compare N ON

The program is `solver/examples/begin_runs.rs`. It compares every row, every attribute of the output, the header and every section of the last checkpoint, and the log, bit for bit. Left out:
times on the clock and the folders' names.

| Compared | Runs | Of them refused | Compared with the straight run | Numbers | Differences |
|---|---|---|---|---|---|
| O with N | 227 | 81 | 96 | 423,206,814 | 0 |
| O with NO: the new program from the old one's checkpoints | 201 | 81 | 96 | 381,925,400 | 0 |
| N with ON: the old program from the new one's checkpoints | 201 | 81 | 96 | 381,925,400 | 0 |

No row of the output, attribute, header, section of a checkpoint, log line or refusal differs, and a continued run is the straight run. Changed on purpose, a copy is reported: a line of a log,
the output of a stopped run in place of a finished one, a checkpoint of a run with the other outer edge (rows, attributes, header, sections, log).

**Cases:** a hole with a moving box and a horizon, two holes with chains (BSSN), an adaptive grid, a boson star, a star on one level, stars on boxes with `mc`, with `minmod` and with a magnetic
field, a cosmological run, gh with one-sided differences and with the sphere from the horizon, sgb, the library's `Simulation`.

**Each case:** straight; stopped and continued once and twice; continued when there is nothing left to do; with the current checkpoint damaged, cut at its start or missing and the older one good; both damaged;
another run file; the checkpoint of five other systems. Vacuum and stars also: branched with the same numerics, another time step, another interval of an observer, a later and a too early end and another grid; branched,
stopped and given the same command again (it goes on from its own checkpoint); from a file that is not there. gh also: the checkpoint of a run begun with the other outer edge. `Simulation`
also: another number of steps and of observers.

A branch counts its rest-mass budget and its observers' rows from its own start, in both programs; these are not compared with the straight run.

## What differs all the same, found by reading

- A refusal names the older checkpoint (`.prev`) when that is the one that was read (gh, sgb, `Simulation`); it named the current one.
- gh with a damaged current checkpoint: the line about the outer edge stands before the line about the damage.
- `[device] kind = "gpu"` in a program without a card's backend is refused before the checkpoint is read, not after.
- A folder that cannot be made is an error of kind `Io` or `Checkpoint` for cosmological runs too; it was `Other`. The text is the same.

## Left as they are

Branches of cosmological, gh and sgb runs, and RUNL-3, -4, -12, -13, -14, -15: each would change behaviour. Their places now: RUNL-4 `begin::Files`, RUNL-13 `begin::Whose::check`,
RUNL-14 `Simulation::run_until`, RUNL-15 `begin::Whose::check` (`Library`), RUNL-3 and RUNL-12 `roemer/src/cli.rs`.

## The criteria of the plan

1 to 5: met, the table above. 6: met; no recorded file changed. 7: met. 8: met for the code (70,258 to 70,251 lines without comments and blank ones), not with the comments (55 lines more).

Tests passed: `run_loop`, `golden_runs`, identity v1 and v2, `legacy_fixtures`, `psi4_vectors_resumed`, `puncture_solver`, `thread_counts`, `stable_interface`, `default_run_files`, `join_order_runs`,
`outer_edge_runs`, `dissipation_weight_runs`, 59 library tests (all that stop, resume, branch or read a checkpoint), all of `roemer`; `cargo check` of the workspace with every target without a warning.
