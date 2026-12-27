# Results: all three checks failed

Plan, program and judge: commit 2230f303 (26 December 2026, 17:02), before any run on a star of these tables. First run on one of them: 17:11. Script that runs them: 13294d5f. Judged on 27 December 2026 by `judge.py`: `judge.txt`, every miss listed.
Solver: main at 27187097, unchanged. No criterion was moved.

| Check | Table | Stars that pass | Largest difference | Verdict |
|---|---|---|---|---|
| Very thin wall | A1, arXiv:2602.16916 | 0 of 16 | 2.5 % (ω, σ = 0.02) | failed |
| | A2, arXiv:2201.06113 | 2 of 5 | two stars not returned by the solver at their amplitude | failed |
| | A3, arXiv:2303.17296 | 0 of 3 | error in the plan, see below | failed |
| Mini and massive | B1, arXiv:2303.17296 | 0 of 3 | error in the plan, see below | failed |
| | B2, arXiv:2506.06442 | 0 of 3 | 20 % (M of star II) | failed |
| Ultra-compact Proca | C1, arXiv:2006.11083 | 25 of 28 | stars 1 and 2: outside the planned range; star 18: 4.6 units | failed |
| | C2, arXiv:2109.12345 | 0 of 1 | ω and light ring | failed |

**What held everywhere:** none of the 17,272 stars returned was false (criterion 3), and half the radial step moved no number of a planned star by more than 0.09 units (criterion 2, allowed 0.25).

## Where the numbers differ

- **C1.** Stars 3 to 17 and 19 to 28 agree in every number within 0.9 units of the fifth decimal, R too. Star 18 (ω = 0.83613): M by 4.6 and R by −4.6 units, ω by −1.1.
- **A1.** All 16 stars miss. At the star that fits best, ω is lower than printed by 0.4 to 2.5 %, M by up to 1.4 %, Q by up to 2.2 %, R₉₉ differs by up to 1.5 %. ω is off by more the smaller σ is. φ₀ is off by 0.9 to 5 units.
- **A2.** 0.06 and 0.12 agree within 0.41 units. At 0.03 the radius R_N differs by 1.8 % (1.380 printed, 1.355 ours) and, because the fit shares the difference out, ω by 25 units of 10⁻⁶; the other four numbers agree. 0.18 and 0.22: next section.
- **B2.** The isotropic radius differs by 2.1 % (I), 0.6 % (II) and 0.3 % (VII). M of II is 1.659 printed and 1.989 ours. The printed row of II contradicts itself: C₉₉ = 0.084 with M = 1.659 gives an areal radius of 19.6, smaller than
  the isotropic one of 21.658, which cannot be. That was not noticed before the run; only star I had been checked.
- **C2.** With the planned conversion the star with a₀(0) = 5 has ω = 0.900 and no light ring. In our family ω = 0.8900 and a light ring at 0.017 do occur together, at a₀(0) ≈ 7.07 = 5√2. Nothing found in the paper's text gives that factor, so the
  star stays a miss.

## A fault of the solver, found by A2

Near a smallest or largest central amplitude of the family, `BosonStar::solve_all` can leave out stars without an error. Measured with σ₀ = 0.0707 and a step of 10⁻³:

- φ/σ = 1.0248 to 1.0266 (central amplitude 0.05124 to 0.05133): one or both of the compact stars missing at every amplitude tried. Confirmed by printing the skipped places at 1.0250 and 1.0256 in a copy.
- 1.0702 and 1.0703: one star returned twice in place of the lightest; `solve`, and so a run file, returns it too.

A2's stars 0.18 and 0.22 (1.025) lie there. `family_A2.csv` shows the family around them: at 1.02525 the solver returns a star with ω = 0.816 and M = 0.727, near the printed 0.790 and 0.7835. Whether the printed stars themselves would agree is open.

## Errors of the plan, and what was run again

The plan tells them (last sections). The stars run again are **not blind** and count for nothing; none of the three groups passes:

- **A3c, B1c.** arXiv:2303.17296 prints an action and component equations that differ by a factor 2 in the source. The plan followed the action. With the component equations SBS3 misses by 1.7 units, SBS2 by 16 and SBS1 by 1335; the massive stars still miss
  by up to 54 % in M. No reading that gives this table was found, so it says nothing about the solver.
- **C1c.** Stars 1 and 2 lay outside the planned range of central potentials. With a wider one star 2 agrees within 0.48 units and star 1 within 1.85, but half the step moves R by 1.0 and 9.4 units, more than allowed.

`run.sh` had left C2 out; it was started by hand with the same program.

## What a reader could doubt

- Of five of the seven tables not one star agrees. For A3 and B1 the paper contradicts itself, for B2 in one row. Whether A1, B2 and C2 fail through the solver, the conversion or the paper is open.
- The best fit spreads one wrong number over the others: a miss in ω does not mean that ω is the number at fault.
- C1 has no star with a light ring. The agreement there says nothing about the stars missed in 0.15.
- The program was tried before on two known boson stars; the trial on a known Proca star was stopped before its end, with 0.34 units reached.
