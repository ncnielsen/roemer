# Checkpoints: stopping, resuming, branching

A run can be stopped at any time and goes on where it was. This chapter says how that works, what may change in between, how to continue a
completed run, and how to start a new run from the middle of an old one.

## Stopping and resuming

A checkpoint is written every 15 minutes (`[checkpoint] minutes`) to `checkpoints/<name>.ckpt` in the output
folder, with the previous one kept as `<name>.ckpt.prev`; a state that is not finite is never written. Running the
same command again resumes from it, and the result is computationally equivalent to an uninterrupted run.

```sh
roemer run --out results bns.toml     # interrupted; the same command goes on from the last checkpoint
```

One process at a time computes a run: if you start it a second time in the same output folder while it is running, the second process stops and says so. The lock is on
`checkpoints/<name>.lock`. It ends with the process, also when that is killed or the computer goes down, so there is nothing to remove before you start the run again. On a file system without locks
the run goes on and the log warns.

What counts is
the values, not the text: comments, the order of the keys, a default written out, `[device]`, `[checkpoint]` and the place of an input file may differ.
With another value the checkpoint is refused: the message names the key, both values and the command that goes on as a branch where that is possible. So is one whose
input files changed (a LORENE or FUKA data set of other contents, say): the checkpoint records each file's size and SHA-256.

A run goes on only from a checkpoint of 0.17 or later.

The output keeps the program that
started the run in `version` and `git_commit`; each program that resumed it adds its version, commit, the time and
the run's time to `resumed_by`.

## Completed runs

Once a run has completed, running the same command again skips it (its output says
`completed`, with the same values and input files); `roemer run --rerun` computes it again. The line names the version that computed it, if that is another one. A completed output with
other values or input files, or one that cannot be read, is replaced, and `roemer run` says so. A completed output that does not say its values is not replaced without `--rerun`.

## Continuing a completed run

A completed run removes its checkpoints once its results are written to the disk, unless the run file says `[checkpoint] keep_last = true`: then it keeps one
checkpoint, of its last step (at `t_end`), as `checkpoints/<name>.ckpt`, and removes the earlier ones. Continue it to a
later time with a run file whose `t_end` is later, as a [branch](#branching-from-a-checkpoint). This does not work for a universe (`system = "cosmology"`): the checkpoint
is kept, but such a run cannot be branched, and `roemer check` and the log say so. For every other run:

```sh
roemer run --out results bns.toml                          # t_end = 1000, [checkpoint] keep_last = true
roemer run --out results_2000 --from results/checkpoints/bns.ckpt bns.toml   # the same file with t_end = 2000
```

The continued run is computationally equivalent to a run straight to the later `t_end` (its state, and its rows from the first
run's `t_end` on), on the processor and the GPU. Its output starts at the first run's `t_end`; the first output keeps
the part before. Two things count from the continued run's own start, as in any branch: the rest-mass budget of
fluids (`fluid_interventions`) and the numbering of a `fields` observer's files. Give it another `--out` folder or another file name: where the first run's output and kept checkpoint
are, `roemer run --from` refuses, as it would resume that checkpoint instead. `roemer run --rerun` of a run that kept
its checkpoint removes the checkpoint first, so the run is computed again from the start. The key is not part of the
run's identity: a checkpoint resumes and branches with or without it.

## Branching from a checkpoint

To try other numerics on a run that has already got somewhere (say, a smaller `courant` from just before the merger),
you don't have to start again from t = 0. Start a new run file from the old run's checkpoint:

```sh
cp results/checkpoints/bns.ckpt bns_t1650.ckpt        # keep a copy: the run overwrites its checkpoint
roemer run --out branches --from bns_t1650.ckpt bns_ko02.toml
```

The branch starts from the checkpoint's state at its time and evolves with the numerics of its own run file. It is
available for every kind of run but universes: black holes, boson and Proca stars, stars of fluid on one level and on refined levels, the generalized harmonic
formulation and scalar–Gauss–Bonnet gravity (these two with an unchanged time step), on the
processor and the GPU alike.

- **What may differ:** the numerics. That covers `[evolution]` `dissipation`, `dissipation_shift_weight`, `dissipation_weight`, `impose_algebraic_constraints`, `ricci_gamma`, `difference_order`, `join_order`, `join_uncopied`, `join_refill`, `courant` and `t_end`, `[boundary]` and `[device]`; the
  `[fluid]` table's `reconstruction` (see below), `riemann`, `positivity`, `prolongation`, `coupling` and `excision_lapse`, and the whole
  `[fluid.atmosphere]` table (except `rho_atm`, part of the initial data); and the gauge's parameters (`[gauge]` `lapse`, `shift`, `eta`; `[evolution.damping]` `kappa1`, `kappa2`, `kappa3`, `divide_by_lapse`). Observers
  may differ too (their keys are checked as in any run file). A checkpoint written on the GPU can be branched on
  the processor and the other way round.
- **What must be the same:** everything that defines the state and its layout. That is `[grid]`, `[initial_data]`
  (with `[fluid.eos]`, `[fluid.atmosphere] rho_atm` and `[gauge] initial`), the formulation (`[evolution] formulation`) and `cowling`. The reconstruction may change between `wenoz`, `ppm` and
  `mp5`, but not to or from `mc`, because that changes the fluid's ghost cells. A branch that breaks one of these
  rules is refused, and the message names what differs.
- **Output:** a fresh `<name>.h5` that starts at the checkpoint's time. Its root attributes record where it came
  from: `branch_from` (the checkpoint), `branch_time`, `branch_step`, `branch_original_run_file` (the original's
  run file, or its identity if it was not run by `roemer`), `branch_original_version` and `branch_original_git_commit`,
  and `branch_observers_continued`.
- **Observers:** an observer that is unchanged and at the same position in the list continues where it was. It keeps
  its next output time, its horizon radius and, if the time step is also unchanged, its tracers. Any other observer
  starts fresh at the checkpoint's time: its outputs fall on the multiples of its `every`, and new tracers are
  placed at the branch's first tracer step. A `horizon` observer that changed (another `every`, say) still starts
  from the original horizon's radius and centre at its place, and the excised region always carries over, so a
  branch taken next to a black hole is excised from its first step.
- **Input files:** a branch needs the same input files (a LORENE or FUKA data set) as the original: the checkpoint records
  their sizes and SHA-256, and a file that changed is refused by name.
- **With an unchanged time step,** steps are counted as in the original run. A branch with an identical run file
  writes rows computationally equivalent to the original's from the checkpoint's time on.
- **With another Courant factor,** steps are counted from the checkpoint's time (kept in the checkpoint's clock, and
  shown in the output as `branch_t0`). The first
  step interpolates the refinement boundaries linearly in time, as after a regrid, because the parents' earlier
  states lie one old step back.

- **Output directory:** give the branch a fresh `--out` directory (or at least one without
  `checkpoints/<name>.ckpt` for the branch's file name). If that directory already holds a checkpoint of that
  name, it is resumed and `--from` is ignored; a checkpoint of another run file there is refused. A branch with a
  different file name may share the original's directory (its outputs are `<name>.h5` and
  `checkpoints/<name>.ckpt` of its own name), but a separate directory keeps things clear.

A branch is checkpointed like any run: run the same command again and it resumes from its own checkpoint, ignoring
`--from`. A run keeps only its latest checkpoint and the one before it (`.prev`). To branch from several times, copy
the checkpoint while the original runs.

## The checkpoint file

Every system writes the same checkpoint format: a binary container with a short text header (which
system, the run file's identity, the time step and the step reached, the input files, and the run's lineage: which
program started it, which resumed it, what it was branched from) and named sections for the state, each observer and
each controller, each with its own checksum. A checkpoint is written to `<name>.ckpt.tmp`, synced, and then renamed
into place; if the current file is damaged (a checksum or length is wrong), the run resumes from `.ckpt.prev` and says
so in the log.
