# Amendment to the marks of the ten checks: a second judgement of rows 1, 3, 4, 6, 7, 8 with the algebraic constraints imposed

Written 23 December 2026, committed and pushed before any run named here was started. It amends `verification/ten-checks/plan_marks.md` (commit c13613f1) in the set-up only:

- **The marks are those of plan_marks.md, unchanged**, applied by the same program, `verification/ten-checks/scripts/judge.py`, unchanged. The first verdicts
  (`verification/ten-checks/README.md`) stay on record; the second stand beside them, as "with the option".
- **What differs:** every run has `Z4cParams::impose_algebraic_constraints` on (det γ̃ = 1 and tr Ã = 0 after every step, `PLAN.md`), through the solver's own `Z4cGrid::end_step`. Everything else (test, ρ, σ, κ, Courant factor,
  gauge, output) is that of the first runs: the lines of `scripts/testbed_jobs.txt` for these rows, 1 thread each.
- **Program:** `solver/examples/ten_checks_testbeds.rs` with `IMPOSE=1`. Without it the program gives the numbers of the first judgement to the last digit (checked on the lines `robust-stability 1 z4c 0 1 0.1 10` and `gowdy-expanding 1 z4c ... 45 algebraic`).
- **Rows and grids:** all six rows at ρ = 1, 2, 4, both formulations and the puncture gauge where the marks ask for it: the 66 lines of `jobs_second.txt`, which are `testbed_jobs.txt` without the linear wave and the shifted wave of 0.01. Rows 2, 5, 9, 10 passed or do not depend on the option: not run.
- The deciding Gowdy runs are those with the algebraic slicing, as before; the exact-lapse runs are reported.

**Not blind.** Known beforehand: all results of the first judgement; the trials with `PROJECT=1` at ρ = 1 (row 1: ratio 1.99, E(10)/E(1) = 1.29; row 4, puncture gauge: the collapse only delayed; row 8: late maximum 6.8·10⁻³). The trial imposed the constraints before each step, so its
output was the state after a plain step; now they are imposed after it. Also seen, from this branch's tests: convergence to T = 1 at ρ = 1, 2 (errors equal to those without the option to 2 % or better), and noise to T = 100 at ρ = 1 (Z4c, CCZ4: 3.0·10⁻⁹ instead of 1.2·10⁻⁸).

**Predictions**: section 6 of `PLAN.md` (commit 74f115f4), unchanged: row 1 passes; rows 3, 4, 6, 7 fail as before, each through a cause that is not these constraints; row 8 passes for CCZ4 and fails for Z4c.

**Stopping rules.** Each run once. A run that stops being finite ends there and is judged so. A run killed from outside is repeated unchanged, and that is said. No setting is tried to make a mark pass; no mark moves. The judge is run once, when every run has ended.
A lapse that has fallen to zero everywhere counts as failed in 4c and 6c although the letter of the mark is met, as in the first judgement. Diagnosis afterwards is allowed and is called that.
