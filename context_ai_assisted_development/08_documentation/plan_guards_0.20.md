# Three guards for 0.20: old checkpoints, an extension outside, the oldest Rust

Step N5 of [plan_after_0.18.md](plan_after_0.18.md). The guards are G4, G5 and G6 of [plan_stable_interface.md](plan_stable_interface.md), section 5.
The step's criterion was fixed there: **each guard fails when the thing it guards is broken on purpose, once for each.** The finer criteria below were
written on 31 December 2026, before the code. A missed one stays here.

## G4: checkpoints that later versions must continue

Small checkpoints, written once and never again, stand in `solver/tests/fixtures/checkpoints/` with their run files. A test continues each of them to its end.
The first set is written by the code of this branch, whose crates say 0.18.0 and whose checkpoint format is that of 0.18. Versions before 0.18 are not supported and get none.

What can be compared depends on the run. The step of most systems uses only operations that every processor rounds alike (+, −, ×, ÷, √). There the state at the
end must have the recorded bits. A step that calls a function of the system's mathematics library (exp, log, pow and so on) may differ in the last bit on another computer.
There the numbers of the last rows are compared within a limit. Which run is of which sort is measured and not guessed: the test program runs once with a mathematics library
whose functions give a neighbouring number, and only a run whose state keeps every bit is compared by its bits.

| Criterion | What must hold |
|---|---|
| C1 | Every checkpoint section named in `tools/stable-interface/recorded/formats.txt` is in at least one of the checkpoints, and every system that the program writes into a header has one. The test itself checks this, so a new section or system fails until it has a checkpoint |
| C2 | Every checkpoint is continued, not begun again, and its run completes. The rows from before the stop are the ones in the checkpoint |
| C3 | A run whose steps need no mathematics library ends with the recorded bits of the whole state; with the altered library too. Every other run gives its last rows within 1e-9 of the recorded ones, relative to the largest number of the column, and the reason is written beside it |
| C4 | All files together are below 2 MB, and the test takes less than a minute on four cores |
| C5 | Recording again never changes a checkpoint that exists. Only the expected results can be recorded anew, when a release changes numbers on purpose |
| C6 | Broken on purpose, the test fails: (a) the version or name of a section changes; (b) a setting's default changes, or a new setting is not known to be missing in older checkpoints; (c) two fields of a state change places when it is read |

## G5: an extension outside the workspace

A crate of its own in `tools/guards/extension/`, with its own `[workspace]`, which depends on `roemer` by path as a user's crate depends on it by version. It is
not edited to make it compile: up to 1.0 a planned break may edit it, together with its line under "Breaking" in the changelog; from 1.0 on nothing may.

| Criterion | What must hold |
|---|---|
| E1 | It uses every name that `roemer::extension` exports and implements every function of the traits `Extension`, `InitialData`, `Observer`, `PointMatter`, `Matter` and `Physics` that carries a promise. That every exported name is used is checked by the guard |
| E2 | It compiles as a library without the feature `internals`, so that it can use only what is promised, and as a program with the default features |
| E3 | The program checks and runs its run files: vacuum with its matter, and a star. Its observer compares what it sees with what the initial data set, and a difference ends the run with an error |
| E4 | Broken on purpose, the guard fails: (a) a function of a trait gets another argument; (b) something promised needs `internals`; (c) it compiles, but the values that an observer sees are wrong |

## G6: the oldest Rust

| Criterion | What must hold |
|---|---|
| O1 | The version is read from `rust-version` in `Cargo.toml` and written nowhere else |
| O2 | With it `cargo check` passes for the core and the program without and with `internals`, with the default features, with `hip` and with `emulate`, with the versions of `Cargo.lock`; the Python crate too, if it can be checked without more than a Python interpreter |
| O3 | Broken on purpose, the guard fails: a function of the standard library that is newer than the version is used, which the present compiler accepts |

## Where they run

G4 is an ordinary test of the core crate, so it runs with the suite. G5 and G6 are scripts in `tools/guards/`, each with a job in `.github/workflows/ci.yml`. That file starts as before:
for version tags, pull requests, once a week and by hand.
