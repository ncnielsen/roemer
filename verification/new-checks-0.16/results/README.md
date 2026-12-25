# Results of checks 1, 2, 8 and 9

Each made and judged once, checks 1, 2 and 8 on 24 and check 9 on 25 December 2026, by the criteria of ac928132. The judge's words are in `check*/verdict.txt`. Check 9 ran on the RTX 4090 with the program of a94cb007 (0.14.0, on the way to 0.15).

| Check | Verdict | In short |
|---|---|---|
| 1 Ringing after a head-on collision | **passed** | frequency within 0.42 % (2 % allowed), damping within 5.4 % (7 %) at r = 20, 25 and 30M; record and wave extraction of 13 December 2026 |
| 2 MPA1, H4, ENG, MS1 | **passed** | all eight numbers within 0.06 % (0.2 % allowed) |
| 8 Gauge wave, 1000 crossings, harmonic system | **failed** | all six runs reach the end. At A = 0.01 every criterion is met (order 4.00; error 0.96, 0.079 and 0.018 of the paper's). At A = 0.1 the error is below the paper's at ρ = 2 and 4 (0.88, 0.18), but 23 times larger at ρ = 1 (3.25), and at ρ = 2 the wave is out of step (0.099), so no order can be read |
| 9 Scalar field at weak coupling | **failed** | at 100M the average over the horizon is 1.58 % low (spin 0.5, h = 0.1M), 0.21 % high (spin 0.5, 0.067M) and 0.35 % low (no spin, 0.1M); 0.3 % allowed. Without spin the curve lies 0.42 to 0.44 % low at 40, 60 and 80M |

Check 8 was given slightly better odds than even, with this case named as the first to fail. An error of 3.25 is far more than a wave out of step can make (0.2), so something grows at ρ = 1. That fits the growing mode that Babiuc et al. describe for harmonic codes not written in conservative form; that it is this mode has not been shown.

**Check 9.** The plan expected a miss of 0.5 to 1 % in all three runs. That is not what came out.

- *Without spin* the deficit is there from 40M on and hardly changes. By the plan, that points to a factor in the source or in the average over the horizon, not to an error that grows.
- *At spin 0.5* the finer grid meets the criterion, and the error changes from −1.58 to +0.21 %. So most of it depends on the spacing. The sign changes, so no order can be read from two spacings, and the finer value may be inside by chance.
- The two spacings at spin 0.7 seen before (−0.9 and −0.8 %) hardly differed. Why spin 0.5 behaves otherwise is not known.

Next: a third spacing at spin 0.5 and a second one without spin, before any cause is named.
