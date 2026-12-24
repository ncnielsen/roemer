# Results of checks 3 and 10

Each made and judged once on 24 December 2026, by the criteria of 7f71fdf4 (a development build of 0.15). The judge's words are in `check*/verdict.txt`. Checks 4 and 7 wait for the graphics card.

| Check | Verdict | In short |
|---|---|---|
| 3 Gauge wave along the diagonal | **failed** | all six runs reach T = 100, and the order is 4.01 (A = 0.01) and 3.97 (A = 0.1) in g_xx, g_xy and g_yy. At A = 0.01 the error is 0.010 to 0.019 % of the wave (1 % allowed). At A = 0.1 it is 2.81 % |
| 10 Robinson–Trautman waves at infinity | **failed** | the errors of news and strain are inside at both sizes (10a, 10b). At A = 0.1 the error falls 26 and 88 times, as asked. At A = 0.01 it does not fall: it lies at 1 to 6·10⁻⁹ for every l_max, above the 10⁻⁹ below which no fall was asked |

**Check 3.** The plan said that 3c could be missed at A = 0.1. The question was whether the mixed derivatives are right. By the plan, a mistake there would show at both amplitudes; the small wave passes everything, and the order is 4 at both. So nothing points to such a mistake.
The 1 % was our own tolerance, without a source; the verdict stands by it. By the measured order, about 195 points per period instead of the 150 used would meet it; that has not been run.
The same wave along x, reported only, has an error of 0.126 % at ρ = 3: 22 times smaller than on the diagonal.
The cause is not shown. The plan named a mode that grows exponentially by itself. The series do not look like one alone: from t = 50 to 100 the error on the diagonal grows about as t³.

**Check 10.** What sets the floor of a few 10⁻⁹ at A = 0.01 is not known.
