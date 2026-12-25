# Blind runs for 0.15: results

**Three of nine checks passed, six failed.** The criteria were set before any case was computed ([PLAN.md](../PLAN.md), 3f7f70e6). All cases were run once and judged once, on 24 December 2026.

| Check | Verdict | Deciding number | Criterion | Answers |
|---|---|---|---|---|
| A Gowdy, collapsing, **Z4c**, ρ = 3, 6, 8 | **passed** | order 3.99 in all four cases; errors 0.71 to 0.83 of their limits | order 3.5 to 4.5; error at most that of order 3.5 | row 8 of the ten checks, failed against the paper |
| A the same, **CCZ4** | **passed** | order 3.98 to 3.99; at ρ = 3 1.28 and 1.35 times the paper's error | the same, and at most twice the paper's | the same row, passed there |
| B gauge wave, puncture gauge, **plain**, ρ = 8 | **failed** | A = 0.03: **3.4 %** of the wave; A = 0.04: 1.1 %. Orders 3.64 and 3.96 | 2 %; order 3.5 to 4.5 | rows 3 and 4: stay failed |
| B the same, **shifted** | **failed** | A = 0.03: **3.7 %**; A = 0.04: 1.2 %. Orders 3.60 and 3.98 | the same | row 6: stays failed |
| C1 mini and massive boson stars (1307.4812) | **failed** | all 11 printed numbers within 0.39 units; but half the radial step moves two radii by **0.40 and 0.63** units | 0.5 units; half the step at most 0.25 | row 10: stays failed |
| C2 solitonic boson stars, σ₀ = 0.05 (1307.4812) | **failed** | the solver does not find these stars: 7 of 8 numbers off by 3 units to 10⁶ | the same | the same |
| C3 ultra-compact **boson** stars (1709.06118) | **passed** | all 9 numbers within 0.34 units | the same | a new comparison beside row 10 |
| C4 ultra-compact Proca stars (1709.06118) | **failed** | PS1 within 0.34 units; PS2 and PS3 10 to 28 units off | the same | row 10 |
| C5 Proca stars PS00, PS0 (1806.07779) | **failed** | central potential 2.0 and 4.6 units, PS0's charge 2.6 units off | the same | row 10 |

A unit is one step of the last printed digit. Full output of the judge: [judge.txt](judge.txt); times, computer and checksums: [run.txt](run.txt); the stars: `stars/`.

## What each miss means

- **B, A = 0.03.** The solver converges to the independent solution (order 3.6), but at ρ = 8 and T = 666 it is not there yet. The passes at A = 0.04 do not count alone: the plan asks for both. "From ρ = 8 on" is therefore **not** shown.
  The limit was 2 %; with the 5 % once used for A = 0.02 both waves would have been inside. That is said for completeness and changes nothing. *Not tested:* ρ = 16.
- **C1.** The printed numbers are met. Missed is our own demand on the solver's step: the radius that holds 99 % of the mass moves by 4 and 6·10⁻⁵ when the default step is halved, about as much as the paper's last digit. *Not tested:* where in the solver that comes from.
- **C2, a fault of the solver.** It returns a star for every central amplitude asked for, without an error, but halving the step changes that star's frequency by 0.15 to 0.26. Those are not solutions. The plan expected trouble (the paper needs 28 digits for the frequency, the solver has 16); that the solver **does not say so** was not foreseen.
- **C4, PS2 and PS3: most likely our search, not the physics.** The best star found lies at the upper end of the range that the plan allowed for the central amplitude. The printed stars probably lie beyond it. *Not tested*; a wider search is a new run with these numbers known, and must say so.
- **C5.** Masses agree, and PS00's charge. PS0's charge is 0.6994 against the printed 0.702, and the central potentials are 0.00480 and 0.00916 against 0.0046 and 0.0087. The same table repeats PS1, whose charge row 10 already found 1.75 units off. Whether the paper or the solver is off is **not decided** here; that needs the authors' method or another code.

## Prediction beside result

| | Predicted | Result | |
|---|---|---|---|
| A Z4c, late: ρ = 3, 6, 8 | 9.4·10⁻⁵, 5.97·10⁻⁶, 1.90·10⁻⁶ | 9.42·10⁻⁵, 5.94·10⁻⁶, 1.88·10⁻⁶ | right |
| A Z4c, whole run | 2.94·10⁻³, 1.87·10⁻⁴, 5.94·10⁻⁵ | 2.94·10⁻³, 1.86·10⁻⁴, 5.89·10⁻⁵ | right |
| A CCZ4, late | 9.2·10⁻⁵, 5.84·10⁻⁶, 1.86·10⁻⁶ | 9.21·10⁻⁵, 5.82·10⁻⁶, 1.85·10⁻⁶ | right |
| A CCZ4, whole run | 1.97·10⁻³, 1.25·10⁻⁴, 3.98·10⁻⁵ | 1.97·10⁻³, 1.25·10⁻⁴, 3.96·10⁻⁵ | right |
| B plain, ρ = 8: A = 0.03, 0.04 | 1.1 %, 0.55 %, pass | 3.4 %, 1.1 % | **wrong**, 2 to 3 times too small |
| B shifted, ρ = 8 | 1.3 %, 0.7 %, pass | 3.7 %, 1.2 % | **wrong**, the same |
| B, ρ = 4 (reported) | plain 17 %, 8.5 %; shifted 20 %, 10.5 % | plain 42 %, 17 %; shifted 45 %, 19 % | **wrong**, the same |
| C1 | pass | failed, by the step alone | **wrong** |
| C2 | more likely missed | missed | right |
| C3 | pass more likely than not | passed | right |
| C4 | open | failed | – |
| C5 | undecided or missed | missed | right, but by more than expected |

B was estimated from amplitudes 0.02 to 0.08 with a power law; the error grows faster with time than that.

## The judge was repaired between the runs and the judgement

The runs ended at 14:25:26. The committed judge had three faults. They were repaired before any result was read, no criterion changed, and the repair was public before the judgement: commit fb425725 at 14:29:21, pushed 14:29:38, judged 14:29:45.

1. It asked for the end time T = 1000 exactly; the files at ρ = 3 and 6 end at 1000.0000000000001. Check A would have failed whatever its errors.
2. A value that is no number was passed over when the largest was taken.
3. A star file with lines missing counted as passed.

The first was seen in the end times, the other two by tests with invented data (`../test_judge.py`). The last two would not have changed a verdict here: no run has such a value or such a file.

## What stays failed

Of the page's rows: gauge waves in the puncture gauge (three rows), boson and Proca stars, Gowdy expanding, noise on flat space without its option, the star in equilibrium, the unstable star's migration, the neutron-star merger. Gowdy collapsing is now passed; its old failure is told in the same row.
Not tested by any of this: a graphics card, more than one dimension for A and B.
