# Results of checks 3, 4, 7 and 10

Each made and judged once, checks 3 and 10 on 24, checks 4 and 7 on 25 December 2026, by the criteria of f0196c9c (a development build of 0.15). The judge's words are in `check*/verdict.txt`. Checks 4 and 7 ran on the RTX 4090.

| Check | Verdict | In short |
|---|---|---|
| 3 Gauge wave along the diagonal | **failed** | all six runs reach T = 100, and the order is 4.01 (A = 0.01) and 3.97 (A = 0.1) in g_xx, g_xy and g_yy. At A = 0.01 the error is 0.010 to 0.019 % of the wave (1 % allowed). At A = 0.1 it is 2.81 % |
| 4 Magnetised gas falling into a black hole | **passed** | the largest error of the density is 0.037, 0.017 and 0.013, where Mösta et al. have 0.074, 0.039 and 0.022; order 2.00 between the two spacings (at least 1.5 asked) |
| 7 The final shape of a single hole | **passed** | on the finest grid at t = 100.5M: lapse on the horizon 0.376179 (paper 0.376179, 0.2 % allowed), K 0.066805 (0.066811, 1 % allowed), throat 1.31068M (1.31241M: 0.13 % low, 1 % allowed) |
| 10 Robinson–Trautman waves at infinity | **failed** | the errors of news and strain are inside at both sizes (10a, 10b). At A = 0.1 the error falls 26 and 88 times, as asked. At A = 0.01 it does not fall: it lies at 1 to 6·10⁻⁹ for every l_max, above the 10⁻⁹ below which no fall was asked |

**Check 3.** The plan said that 3c could be missed at A = 0.1. The question was whether the mixed derivatives are right. By the plan, a mistake there would show at both amplitudes; the small wave passes everything, and the order is 4 at both. So nothing points to such a mistake.
The 1 % was our own tolerance, without a source; the verdict stands by it. By the measured order, about 195 points per period instead of the 150 used would meet it; that has not been run.
The same wave along x, reported only, has an error of 0.126 % at ρ = 3: 22 times smaller than on the diagonal.
The cause is not shown. The plan named a mode that grows exponentially by itself. The series do not look like one alone: from t = 50 to 100 the error on the diagonal grows about as t³.

**Check 4.** This had never been run with a field, so it was a blind check. The run without a field was only reported: its error is 0.0029, 30 times that of the paper (0.000097). Its size hardly changes from 90 to 100M; the cause is not known. The two set-ups differ in the box and in
the inner edge (`../PLAN.md`), so the comparison is not of the schemes alone.
In run C the gas variables could not be recovered in 67 cells inside the horizon, which were reset to the atmosphere; in D and F in none.

**Check 7.** The finest run was made twice: the first ended just before its last output, by a mistake in the run file, and gave no verdict; no value of it was looked at (`../PLAN.md`). The judge read the second.
On the two finer grids the error of the lapse is below 0.01 % from t = 60M on. The orders from the coarsest to the finest grid, 6.6 for the lapse and 1.1 for K, mean little: on all three grids the errors are far below a tenth of the tolerance, where the plan asks for no order.
The throat stays 0.13 % low and hardly moves from the medium to the finest grid. On the exact slice the way of reading it is itself good to about 0.1 %, so this check cannot tell a smaller error there.

**Check 10.** What sets the floor of a few 10⁻⁹ at A = 0.01 is not known.
