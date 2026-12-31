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

## Results, 31 December 2026

Everything ran on one laptop with four cores that was busy with other work. The three jobs have not run on GitHub yet, and no real card was used.

### What was added or changed after the criteria

- **The checkpoints are made smaller.** After writing one, the test rounds the long arrays of numbers to 8 bits after the leading one, writes the checkpoint again with the version's own code and compresses
  the file. Without it the set would not fit in 2 MB. Framing, header and sections are untouched, and the run goes on from the rounded state.
- **A limit for round-off.** Differences below 1e-14 are allowed whatever the size of the column. The first trial with the altered library failed without it: a column of `psi4` is zero but for round-off (4.6e-18 beside 4.3e-18).
- **One checkpoint is written by a run on two cards** in emulation (`hot_magnetised_star`), because one section is written only there. It is continued on the processor and on a card.
- **The run files are nine, and two checkpoints come from programs** around one grid, which have no run file. The largest is the generalized harmonic one, with 502,398 bytes.

### G4

| Criterion | Result |
|---|---|
| C1 | Met: 43 sections and 7 systems, checked by the test |
| C2 | Met for all 11 checkpoints |
| C3 | Met. With the altered library the state keeps every bit for five: the generalized harmonic run, scalar-Gauss-Bonnet gravity, the universe and the two programs. The other six (black hole, boson star, Proca star and the three neutron stars) lose bits in the state and are compared by their last rows, which stay within the limits with the altered library too. The reason is written in each `.expected` |
| C4 | The size is met: 1,744,162 bytes. **The time is missed as measured:** 109 to 119 seconds in four runs on the four busy cores (184 seconds of processor time). Nearly all of it is one part: the two stars with a tabulated equation of state solve for the star several times when a run is set up. It was not measured on an idle computer |
| C5 | Met. The test ran with each of the three ways of recording; the checksums of the eleven checkpoints and the table did not change |
| C6 | Met, see below |

| Broken on purpose | What the test said |
|---|---|
| (a) The section `tree.fields` gets another name | "checkpoint: no section tree.values"; the three vacuum runs fail |
| (b) The default of `[evolution] courant` becomes 0.2 | "a checkpoint of another run: [evolution] courant was 0.25 and is 0.2"; six of seven fail |
| (b) A new setting `newer` that older checkpoints do not have | "[evolution] newer was not there and is 1.0"; five of seven fail |
| (c) Two fields of the metric change places when the state is read | The black hole's constraints differ by 4.8e-6, the Proca star's charge by 0.25, and the boson star's run stops at a state that is not finite |

These ran without the two slow stars. Unbroken, the same seven passed.

### G5

| Criterion | Result |
|---|---|
| E1 | Met; the guard compares with `tools/stable-interface/recorded/rust.txt` |
| E2 | Met |
| E3 | Met: two vacuum runs with matter, one star, and a run file of the extension's own |
| E4 | Met. (a) An argument more for `InitialData::tracking_density`: "method `tracking_density` has 2 parameters but the declaration in trait `tracking_density` has 3". (b) The matter traits only with `internals`: "cannot find trait `PointMatter` in this scope". (c) The observer gets χ in place of the lapse: it compiles, and the run ends with "guard: the lapse is 8e-1 and should be 5e-1" |

Found on the way: an extension called `guard` that registers both a table `guard` and a matter `wave` cannot use the matter alone. `[extension.guard.wave]` lies inside `[extension.guard]`, so the software
counts both as given and refuses the file. The guard's table has another name; the software was not changed.

### G6

| Criterion | Result |
|---|---|
| O1 | Met with an addition: two pages for users name the version too, and the guard checks that they agree with `Cargo.toml` |
| O2 | **Missed with 1.88, the version that was promised:** `hdf5-pure` 0.48 and its parts need 1.89, so nobody could build with 1.88. With 1.89 all seven checks pass, the Python crate among them. The promise was raised to 1.89, in a commit of its own. The other way would be an older `hdf5-pure` |
| O3 | Met. `Duration::from_mins` compiles with 1.92 and stops the guard: "use of unstable library feature `duration_constructors_lite`" |
