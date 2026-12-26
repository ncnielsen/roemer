# Gravitational waves from strong density waves, on the paper's own grid

Written 25 December 2026, before either run. Paper: Ning, Zeng, Cai & Wang 2026, arXiv:2612.13329.

## In short

**Question.** At amplitude 0.01 the blind check (`../blind-cosmology`) **failed**: with 256 points a side the waves came out at 0.41 (peak) and 0.67 (total strength) of the simple
theory; the paper has 0.54 and 0.84. With 192 points they were lower still, so the grid can explain the gap. The paper used 512 points. What do we get with 512?

| Run | Must hold |
|---|---|
| `sigw_n512_a1e-2`, judged | R_p = 0.54 within 7.5 % (0.4995 to 0.5805) |
| | R_E = 0.84 within 7 % (0.7812 to 0.8988) |
| | reaches k⋆τ = 40π, every shell up to 3 k⋆ finite |
| `sigw_n384_a1e-2`, reported only | |

The criteria are those of the blind check, unchanged. All must hold. Each run is made once and judged once.

**What the result is called**

- **All met: passed**, "with 512 points a side, the paper's grid". The failure with 256 points is told in the same place.
- **Anything missed: failed.** Then the grid is not the whole reason, and we look for a fault or a difference in our method.

The criterion for amplitude 0.004 in the blind check was met with 256 points and is not repeated.

## Settings

As `../blind-cosmology/runs/sigw_n256_a1e-2.toml` (seed 1, so the same waves on every grid), with two differences: the number of points, and how often the observers look (the
spectrum 5 times, the expansion 11, the constraints 2). The observers do not act on the run. The judged spectrum is the last one.

**Second-order theory:** `../scalar-induced-gw/reference/second_order_n256.csv`, at 256³. Between 192³ and 256³ it changed by 0.3 % at k⋆ and 1.0 % at its peak, so for finer runs it serves to
about 1 %. That is small beside 7 %, and is not corrected for.

## Known and not known

Known: the paper's values, and ours at 192 and 256 points (R_p 0.262, 0.411; R_E 0.415, 0.669). Not known: anything at this amplitude on a finer grid.

**Predictions.** From 192 and 256 points, an error falling as the 2nd or the 4th power of the spacing gives at 512 points: R_p 0.56 or 0.48; R_E 0.91 or 0.78. So R_p is probably met; R_E is
open on both sides. Both together: about an even chance.

## What the 384 run adds (reported, never judged)

`judge.py FOLDER --report`, after the verdict:

- **settled:** from 384 to 512 points R_p changes by less than 7.5 % of 0.54 and R_E by less than 7 % of 0.84. Otherwise **not settled**: the values still move with the grid by more than the
  allowed difference, and this is said beside the verdict, whatever it is.
- the order of convergence from 256, 384 and 512 points, if the changes have the same sign.

## How it is run

On a rented computer with four A100 cards, by `../../benchmarks/runs/covered_pair/run.sh`; 512 points first, since it alone is judged. If the money does not reach for 384, that run is left out and
said to be missing. A run ended from outside has no verdict.

**Time:** 2293 steps of 2.13 s and 1809 of 0.95 s (measured on such cards), with the initial data and observers about 100 and 40 minutes. If after ten minutes of evolution the pace says that the 512
run would pass the limit of 45 dollars in all, it is stopped and 384 is run alone; then there is no verdict.
