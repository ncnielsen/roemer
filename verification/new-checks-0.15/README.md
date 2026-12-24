# New checks with 0.15's code: results

**Three of the four checks fail.** Missed, by marks committed before the runs ([PLAN.md](PLAN.md), 40c33a5c):

- **Gowdy, collapsing: failed for the solver's Z4c.** Its error of g_xx is 2.2, 2.4, 2.4 times the paper's late in the run and 2.4, 2.6 times over the whole run (ρ = 2, 4), mark 2.
- **Gowdy, expanding: failed, also with the option `divide_by_lapse`.** CCZ4 at ρ = 1 ends at t = 33, mark 36. The paper's own Z4c with its damping of Θ as printed ends at 16 at ρ = 1, mark 18.
- **Gauge waves in the puncture gauge: failed, plain and shifted.** Plain, A = 0.06: 3.2 % of the wave, mark 2 %, and order 3.47, mark 3.5. Shifted: 4.3 % at A = 0.06 and 2.4 % at 0.07, mark 2 %. The 2 % is a tolerance of ours.

Noise on flat space **passes with the option `impose_algebraic_constraints`**, which is off by default; without it the check fails as before.

Run and judged once on 24 December 2026, on the processor of a laptop. The whole output of the judge: [results/judge.txt](results/judge.txt); commit, computer, times and sums of the files: [results/run.txt](results/run.txt). Nothing was repaired, and nothing was judged a second time. The old rows of `../ten-checks/README.md` stay failed.

**The verdicts hold for the code of 0.15.** On the same day and laptop all 138 runs were made again with the release candidate 71238d3d, because the solver had changed since 40c33a5c: every output file is the same, byte for byte.

## Verdicts, prediction beside result

| check | verdict | predicted | prediction met? |
|---|---|---|---|
| 1 noise, constraints imposed, three samples | **passed with this option**, all marks. E(1000)/E(500) from 0.77 to 2.39 (mark 3); E(10)/E(1), κ = 0, ρ = 1: 1.33, 1.20, 1.41 (mark 1.5) | passes; the second number the least safe | yes |
| 1′ the same without the option (reported) | misses the same eight marks as on 23 December: 10.6 to 11.9 (mark 3), and 1.63 (mark 1.5) | the same | yes |
| 2 Gowdy, collapsing | **failed**, 5 of 19 marks, all of the solver's Z4c; CCZ4 meets its marks, 1.28 to 1.38 (mark 2), order 3.97 | fails in five of six numbers | yes |
| 3 Gowdy, expanding, κ₁/α | **failed**, 2 of 32 marks; the solver's Z4c meets all of its own: ratios 0.11 to 0.46 (mark 2), ends at 37, 37, 38 (asked 18, 23, 24) | fails | the verdict yes, **one of the two causes no** |
| 4 gauge wave, plain | **failed**, 2 of 12 marks: A = 0.06; 0.07 and 0.08 meet theirs | fails through 0.06 alone | the verdict yes, **the order at 0.06 no** |
| 4 gauge wave, shifted | **failed**, 2 of 12 marks: A = 0.06 and 0.07; 0.08 meets its marks | the same | yes |

### Gauge waves, difference from the independent solution at ρ = 4 in per cent of the wave (mark 2), and order (mark 3.5 to 4.5)

| | A = 0.06, T = 166 | A = 0.07, T = 120 | A = 0.08, T = 92 |
|---|---|---|---|
| plain: predicted | 2.7 | 1.62 | 1.0 |
| plain: result | **3.23**, order **3.47** | 1.62, order 3.75 | 1.15, order 3.71 |
| shifted: predicted | 4.0 | 2.40 | 1.5 |
| shifted: result | **4.35**, order 3.57 | **2.40**, order 3.84 | 1.84, order 3.83 |

## Where a prediction was wrong

- **Check 3, the paper's Z4c at ρ = 1.** With 2κ it was expected to miss (17, mark 18, known without the paper's set-up). With the set-up it ends at 20 and passes, as the paper's own curve does (20). With κ as printed it ends at 16 and misses, which was not foreseen; there ρ = 4 was thought to be at risk, and it passes narrowly (1.97, mark 2).
- **Check 4, order at A = 0.06, plain wave:** 3.47 instead of a pass. *Not tested:* a likely reason is that ρ = 2 is no longer in the range where the error falls as h⁴ at that time, as was seen at A = 0.02.
- **Check 4, sizes at 0.06 and 0.08:** all four larger than estimated, by 9 to 23 %.

## Explanation of check 2, not counted

The paper's "Z4c" is another system of equations than the solver's: it does not damp Γ̂. No run file can choose it, so it carries no verdict. Put into our program with the paper's set-up it is 1.20 to 1.35 times the paper's error (Θ damped at 2κα) and 1.34 to 1.67 times (κα, as printed), with orders of 3.91 and 3.98.
The solver's own Z4c converges to the exact solution at an order of 3.98.

## How much of this is new

42 of the 126 runs of the solver repeat a run of 23 December, and their files are the same in every byte (check 1 for Z4c with sample 0, with and without the option; the solver's Z4c and CCZ4 in both Gowdy tests, where the old file was at hand; the waves at A = 0.07; one run of the paper's system). So 0.15's joined code has not changed these numbers.
New are samples 1 and 2 of the noise, the amplitudes 0.06 and 0.08, and all but two of the runs with the paper's set-up.

The runs took 86 minutes with 5 processes. Not tested: a graphics card, more than one dimension.
