# `roemer check` suggests values (0.20, D174): plan, before any code

1 January 2027. The command says today what is wrong or risky. It will also say what could be better, where we have measured it.

**What the user sees.** After the description and the warnings, a part "Suggestions", one for each option: the key and the value as they would stand in the run file, what it improved and by how much in which problem, what it costs, and a link to the measurement. A last line names the numerical options that this run could use but for which nothing was measured in a problem like it. No suggestion: one line that says so. `roemer run` prints none of it. Nothing in the run file or in the run changes.

**When a value is suggested.** Only if all four hold:
1. A measurement in this repository compares the value with the default, and the better result is a number that we can name.
2. The user's run is of the kind that was measured: same system, same kind of object, and a spacing, distance and time within the measured range or at most twice beyond it. Outside of that the option goes to the last line.
3. No test on record got worse with the value beyond its criteria for this kind of run. If one did, the suggestion says it in the same sentence, or is not made.
4. The run file does not set the key already. A value that the user chose is never argued with here; the warnings do that.

What a warning already says is not repeated as a suggestion.

**Where the code goes.** `solver/src/run/advice.rs`, beside `known_limits.rs`, in the layer "run"; one table of rules, each a function from the read run file to at most one suggestion, so that 0.21's trial runs (`roemer advise`) can use the same table as their list of what to try. Library: `RunFile::suggestions()`. Python and the Rust library get it where they have `warnings()`.

**Candidates, each to be checked against its source first:** `[boundary] fall_off = 3.0` (holes at rest with a near edge; missed a criterion for a star at rest), `[evolution.damping]` κ₁ against the time step, κ₃ with CCZ4 and spin, the algebraic constraints, `ricci_gamma`, less dissipation inside a hole, the shift-weighted dissipation, `join_order` (not measured to help: last line only), `[fluid] coupling = "fourth_order"`, the star's outer edge, `[device] ram_expansion` when the card is too small, `fit_start` in harmonic runs, `radii` of waves. The guide's chapter Numerical options names the sources.

## Criteria
| | |
|---|---|
| A1 | every rule names its source file, and a test holds the number that the text says against the number in that file |
| A2 | a run file with the suggested line put in is read without an error, and the suggestion is gone |
| A3 | every run file in the repository gives the same warnings as before, and the list of its suggestions is a stored text that a reviewer reads once |
| A4 | no value of any run changes; no run file reads differently |
| A5 | a fresh reader, who gets only the output for five run files and the sources, finds no suggestion that its source does not support |

The guide: one section in "Numerical options", and the page of `roemer check`. Changelog: one entry under 0.20.
