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

## What became of the candidates
Written 1 January 2027 with the code, after reading the tables of the sources themselves. Code: `solver/src/run/advice.rs`; what is said of each run file of the repository: `solver/src/run/advice/repository.txt`.

**In**

| Option | For | Range | Source |
|---|---|---|---|
| `[boundary] fall_off = 3.0` | one hole without spin, at rest at the middle | edge 40 to 60 M, finest spacing 0.023 to 0.094 M, t_end 300 to 800 M (measured: 48 M, 0.047 M, 300 to 400 M) | `verification/outer-edge` |
| the same | the same | edge 3 to 12 M, spacing 0.0625 to 0.25 M, t_end up to 4.4 times the edge (measured: 6 and 12 M, 0.125 M, 2.2 times) | `verification/outer-distance` |
| `[fluid] coupling = "fourth_order"` | one star at rest, Γ = 2, refined boxes, `wenoz`, also with a magnetic field; `mc` only with the edge `"sommerfeld"`, the only one it was run with | finest spacing 0.375 to 1 (0.5 to 1 with a field) for a mass of 1.4, as measured, because the gain shrinks on finer grids; the edge at 21 or farther (24 with a field, which is at most 3e-5); t_end from 25, where the averages begin, to twice the measured 50 and 100 | `verification/outer-edge` (`wenoz`, default edge), `verification/star-balance/fourth-order-metric` |
| `[evolution] dissipation_weight = "sqrt_chi"` | one spinning hole at rest | 6.4 to 10 cells per mass; t_end 20 to 200 M | `verification/dissipation-weight` |
| `[fluid] reconstruction = "wenoz"` with `[fluid.atmosphere] rho_atm = 1e-13` and `threshold = 1.0`, as one | one star at rest, Γ = 2, refined boxes, no field, the default coupling, Riemann solver and prolongation | finest spacing 0.19 to 0.75 for a mass of 1.4 (measured: 0.375), the edge at 24 or farther, t_end 3.5 to 9.8 ms (measured: averages from 3.5 to 4.9 ms); `rho_atm` from the suggested one to twice 1e-10, scaled with ρ_c. `rho_atm` must be given by every file, so a given one does not count as chosen | `verification/side-by-side/star-at-rest-check`, section 13 |
| `[evolution] impose_algebraic_constraints = true` | vacuum without holes on a periodic grid, harmonic slicing, frozen shift, Z4c or CCZ4, neither damping nor dissipation | 500 to 2000 crossings (measured: 500 to 1000) | `verification/new-checks-0.15` |

Except the last, every measured run had Z4c, 1+log slicing and the Gamma driver, and no other option of these. So has every run for which something is suggested.

**Out**

| Candidate | Why |
|---|---|
| κ₁ against the time step | `kappa1` is always given by the file, and the warning about the limit says the rest |
| κ₃ = 0.5 with CCZ4 and a hole | the warning says it already, with the value |
| the algebraic constraints for other runs | measured to help with random noise on flat space only, in `roemer testbed`. A run file starts with noise only through an extension's data |
| `ricci_gamma` | the other value was worse for the gauge wave and made no difference for a pair, a star and noise; the tests (a) and (b) have not run. |
| the shift-weighted dissipation | the constraints near the horizon were 2 to 18 % higher with it. |
| `join_order` | measured once, for a hole at rest: 0.89 and 0.95 of the error, and ruled out there as the main cause; too little to suggest |
| `divide_by_lapse` (not in the list) | tested for a hole and a star to do no harm, not to be better; the Gowdy test, where it helps, is no run file |
| `fall_off` for a star at rest | with the edge at 24 it changed the central density by 0.071 % in place of 1.19 %, but it missed criterion S4, and `verification/outer-edge` calls it "not shown to be an improvement for stars". It was in the first version of the code and was taken out. |
| `fall_off` with a spin or for a pair | a pair's waves and energy were the same with it, and for a spinning hole no rule came out |
| `fall_off` for a hole with its edge at 26 to 205 M and a run of at most 4.4 times that | with the edge at 26 to 103 M and t up to 224 the horizon's mass changed by a few 10⁻⁴ with every condition: no gain to name. Between 12 and 26 M nothing was measured |
| how far away a star's edge should be | `spacing`, `points` and `levels` are the user's own choice, and the command tells already how much the edge changes the star |
| `[device] ram_expansion` | its time has not been measured on a card for runs without a fluid, and whether a run fits depends on the card and not on the run file; the lines about the card's memory are the place for it |
| `fit_start` in harmonic runs | the gauge constraint begins 1200 times smaller, but after 4 M it is no better (1.1·10⁻² against 1.4·10⁻²) and the irreducible mass is worse (1.22 against 1.08, where 1 is right). Generalized harmonic and scalar–Gauss–Bonnet files have no rule at all yet |
| `radii` of waves | the comparison on record, head-on collisions with spheres from 40 to 60 M (1.009 of the published energy) and from 25 to 45 M (1.044), is between two choices of the user and not with the default, one sphere; nearly every file gives the key |

**Seen on the way:** the lapse errors of `verification/outer-edge` are differences and not fractions (`changes` in `verification/stationary-trumpet/judge.py`). The guide had called 1.15·10⁻², 3.84·10⁻⁴ and 5.4·10⁻⁵ "1.2 %", "0.04 %" and "0.005 %"; of the lapse there, 0.376, they are 3.1, 0.10 and 0.014 %, and the guide says so now.

**A5, first reading, 1 January 2027: not met.** Every number stood in its record, but the star's numbers belonged to the edge `"sommerfeld"` and not to the default one, which the text did not say;
and the rule for a hole reached edges of 26 M and more, where the horizon's mass gained almost nothing, while `fall_off` was called not measured there. Both are changed.

**A5, second reading, 1 January 2027: not met.** Every number was right, but the last line, "not measured for a run like this one", claimed that no measurement exists and was false for several runs; it now says only that `roemer check` has no advice on the options it names.

**A5, third reading, 1 January 2027: met.** No false or misleading text. After a remark of that reader the rule for a spinning hole also asks for a spin between 0.3 and 0.8 of the bare mass squared; the measured one was 0.55.
Some rules also reached beyond their runs, in the strength of the field, the distance of a star's edge and the cells of a hole, and some links did not lead to the numbers. All are changed; a third reading has not been made.
