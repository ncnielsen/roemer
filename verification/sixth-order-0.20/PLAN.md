# Differences of sixth order for the generalized harmonic equations: a trial on one periodic grid

1 January 2027, before any code for it. An option, off unless it is asked for; no run without it changes.

**Why.** Our strong gauge wave over 1000 crossings grows more than a published one on the coarsest grid. The differences in space feed the growth, at fourth order ([the finding](https://github.com/ncnielsen/roemer/blob/f9fd111c/verification/side-by-side/harmonic-gauge-wave/PLAN.md)). The trial tells what sixth order gains and what it costs, before refined boxes, outer edges, excision and graphics cards get any work.

**What is built.** In `GhGrid`, for a periodic box without excision and without the shift term: first, second and mixed derivatives by central differences of sixth order (7 points along an axis, 36 for a mixed one), and with them Kreiss–Oliger dissipation by eighth differences, which does not lower the order. Everything else refuses the option by name. No key in run files yet.

## Criteria

| | Criterion | Reason |
|---|---|---|
| S1 | with the option off, every value of every test is the same to the last bit | nobody's run may change |
| S2 | each derivative alone, on a smooth periodic function: order 5.8 to 6.2 between 32 and 64 points a wavelength | the formulas are right |
| S3 | gauge wave, A = 0.1, to t = 10 with the time step 1/16 of the spacing, ρ = 1 to 2: the error's order is at least 5.5 | the whole right-hand side is of sixth order |
| S4 | check 8 with the option, its settings unchanged (A = 0.01 and 0.1; ρ = 1, 2, 4; time step a quarter of the spacing; dissipation 0.1; γ₀ = 1): all six runs reach 1000 crossings, and the error is at most the published one at every output from 100 on | check 8's 8a and 8b |
| S5 | the order of the error at the end, ρ = 2 to 4, is at least 3.5 | check 8's lower limit. Its upper limit, 4.5, belongs to a scheme of fourth order and is not asked for |
| S6 | random noise of 10⁻¹⁰ on flat space, 50 × 4 × 4 points, 100 crossings: at no time more than 10 times the largest value within the first crossing | the wider differences are stable |
| S7 | cost: one step on a periodic box of 64³ points, with the option over without it, one after the other in at least 10 pairs, on the processor | at most **2.0**: worth going on. More: it goes to the Author with the numbers |

S4 was missed without the option (22.7 times the published error). Nothing with the option has been seen. If S4 and S5 are met, check 8's row becomes "passed with this option", and the old failure stays in the row.

**Next step, only if S1 to S7 are met:** a plan for refined boxes and cards, with a test that tells whether a black hole gains anything: the cut-out and the joins between boxes are of fourth order or lower.
**Prediction:** S2, S3, S5 and S6 met 90 %; S4 met 85 %; S7 between 1.3 and 2.0.
**Time:** S4 takes about as long as check 8 did, somewhat over two hours on six cores.

## Results, 1 January 2027, 08:42

Program: 5894594e. The criteria above are unchanged.

| | Result | |
|---|---|---|
| S1 | the tests that touch this code give the same bits as before, and three gauge waves the same output; the whole suite: see below | met |
| S2 | first derivatives 5.992, second 5.994, mixed 5.992, on every axis | met |
| S3 | order 5.996 (root mean square) and 5.995 (largest error) | met |
| S6 | the largest value of noise in the whole run is 1.13 times that of the first crossing | met |
| S7 | 64³ points, 12 pairs, four threads of a laptop that did nothing else: **1.29 times** as long, from 1.14 to 1.36 | met |
| S4 | all six runs reach 1000 crossings; the largest error over the published one, from 100 crossings on, is **0.038** in the worst case (strong wave, coarse grid; 22.7 without the option) and 4·10⁻⁶ to 0.0034 in the others | met |
| S5 | order at the end between ρ = 2 and 4: 5.84 (A = 0.01) and 6.00 (A = 0.1) | met |

S3 and S6 leave some settings open; check 8's were taken before they ran (dissipation 0.1, γ₀ = 1, for S6 a time step of a quarter of the spacing). The prediction for S7 was 1.3 to 2.0.

**S4 in full** (judge: `new-checks-0.16/judge.py 8 results`, output in `results/verdict.txt`, runs in `results/check8`). The judge prints "missed" for 8c, because check 8 also asks for an order of at most 4.5; S5 drops that upper limit, as written above before the runs.

| A | ρ | Largest error after 1000 crossings | without the option | over the published error |
|---|---|---|---|---|
| 0.01 | 1 | 4.93·10⁻⁵ | 1.39·10⁻² | 0.0034 |
| 0.01 | 2 | 7.95·10⁻⁷ | 8.65·10⁻⁴ | 7.2·10⁻⁵ |
| 0.01 | 4 | 1.39·10⁻⁸ | 5.40·10⁻⁵ | 4.8·10⁻⁶ |
| 0.1 | 1 | 5.38·10⁻³ | 3.25 | 0.038 |
| 0.1 | 2 | 8.41·10⁻⁵ | 9.89·10⁻² | 7.5·10⁻⁴ |
| 0.1 | 4 | 1.32·10⁻⁶ | 5.93·10⁻³ | 4.1·10⁻⁵ |

The six runs took 64 minutes beside other work. What remains of S1 is the whole suite; it runs on the branch that joins this option to the next version.

**S1, the whole suite, 1 January 2027, 10:04: met.** On the joined branch (program 75bbc316) 1504 tests passed on the processor and 520 on the card. One failed, the test that compares the recorded interface: two new fields of `nr.check` in Python, which belong to the suggestions of `roemer check` and not to this option, had not been recorded. They are recorded in 91443e7d, and that test passes there. No stored value changed.
