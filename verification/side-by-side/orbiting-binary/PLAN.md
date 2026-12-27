# Side by side: the known orbiting binary

27 December 2026, before any judged run. The form is that of [the folder](../README.md).

## 1. Question
The equal-mass binary R1 (Brügmann et al. 2008, arXiv:gr-qc/0610128, Sec. VI.A) starts two orbits before the merger. Its Ψ₄ meets the catalogue's long binary SXS:BBH:1132 within our limit, its news and strain do not: mismatch 2.8·10⁻³ and 1.2·10⁻² where 10⁻³ was allowed, on every grid. It is not our way to infinity: another code's gives the same (`orbiting-binary/far-spheres/PLAN.md`, section 12, branch `verify/blind-binary-q2-0.15`). The phase differs by some 0.5 rad between 140 and 60 M before the peak and hardly after.
**Does another code's evolution of the same start data differ from the catalogue in the same way?** If so, the miss belongs to this binary. If not, it is our evolution.

## 2. The other code
GR-Athena++ f534ca0f and TwoPuncturesC ec563ae, the build of [the head-on collision](../head-on/PLAN.md), unchanged.

## 3. The runs
Bare masses 0.483 at x = ±3.257, momenta ±0.133 along y, no spin; lapse ψ⁻², no shift; gauge, damping, dissipation and floor of χ as in the head-on comparison. To t = 275: the wave's peak reaches r = 70 near 240.

| | coarse | medium | Roemer, `fine` (exists) |
|---|---|---|---|
| spacing at the spheres r = 50 to 70 | 2.5 | 1.67 | 1.25 |
| at the holes | 1/26 | 1/38 | 1/51 |
| outer edge | 160 | 160 | 165 |

- Boxes follow each hole (its own cubes, `Linf_box_in_box`), 8 levels; half of space (mirror); one step for all levels, half of the smallest cell (its own two-hole example has 0.5).
- What else differs is the table of the head-on plan: condition at the edge, algebraic conditions, transfer between levels, points.
- `tools/inputs.py` writes the files. A trial of one step showed that the grid is made as meant (coarse: 452 blocks of 16³). No wave was looked at.

## 4. One reading for all
Ψ₄ (2,2) on the sphere, r = 70 (r = 50 beside it), **integrated once in time** in frequency, lowest frequency 0.05, the first and last 30 M faded; then the blind binary's comparison of the news: window from −150 M to +30 M about the peak, best shift within 5 M and best phase, M = 1.01. `tools/judge.py`. Read this way `fine` has 2.24·10⁻³ at r = 70 and 2.20·10⁻³ at 50: known.
*Not read:* the way to infinity from the other code's fields. That needs a record of its metric on a sphere in our form, which it does not write; section 1 says why it is not needed for the question.

## 5. Rules
a = mismatch of the other code's medium run with the catalogue; o = ours, 2.24·10⁻³; x = the two codes' mismatch with each other, same window; s = the other code's coarse run against its medium one. All at r = 70.

| Word | If |
|---|---|
| **the binary's** | a ≥ 10⁻³ and within a factor 1.25 of o, and x ≤ o/4 |
| **ours** | a ≤ 10⁻³ |
| **not decided** | anything else, or s > o/4 (its own grid error is then too large to say), or r = 50 gives another word |

If s is too large, a third grid is planned first, not added on the spot.
Beside it: the phase against the catalogue over time for both (figure), the holes' paths, the time of the peak, the final hole's mass and spin.

## 6. What follows
- **The binary's:** the limits d and f of the blind binary cannot tell right from wrong for a start two orbits before the merger. The Author is asked, before that run, what is to be done with them. Nothing is changed here.
- **Ours:** the place and time where the two evolutions part is looked for first (D121). The blind run waits.

## 7. Prediction
*The binary's* (60 %), *not decided* by s (35 %), *ours* (5 %).
*Known when this is written,* from the judge tried on our own runs: our coarse grid (1.875 and 1/34, program 0.15) has 4.1·10⁻³ against the catalogue at r = 70, and 4.9·10⁻⁴ against `fine`. So in this reading the miss is smaller on the finer grid, and the other code's coarse grid, wider still, may well miss the limit on s.

## 8. Cost and order
Estimated: coarse 2.6·10¹⁰ point updates, medium some 10¹¹, at 0.7 to 1·10⁶ a second on the quiet processor: **7 to 10 and 28 to 40 hours**. Coarse first and read at once. After the third spinning-hole runs and behind the suites, 16 threads, nice 19; checkpoints every 40 M. Watchdog of 60 hours a run. Each run once; no setting is tuned.

## 9. A mistake of the plan, found with the coarse run, 27 December, 17:00, before the medium run
The coarse run ended by itself at t = 275 after 9.9 hours. Read at r = 70 it seemed to miss the catalogue by 1.2·10⁻², at r = 50 by 2.7·10⁻³. **The record is too short for the reading at r = 70:** the judge fades the last 30 M of a record, here from 242 M on, and the window reaches to 269 M. Our own `fine`, cut at 275 and read in the same way, gives 1.24·10⁻² too, instead of 2.24·10⁻³. The end was my choice and I did not check it against the fading.
**Repaired by longer records, not by another reading:** the coarse run goes on from its last state to t = 300, where ours ends, and the medium run (not started) goes to 300 from the outset. The judge and the rules are unchanged. The medium run gets about 9 % longer.
**What r = 50 says already,** where the fading does not reach the peak (coarse grid alone, so no verdict): theirs misses the catalogue by 2.66·10⁻³, ours by 2.20·10⁻³, and the two codes differ from each other by 2.0·10⁻⁴.
**The coarse run at t = 300** (27 December, 18:14): r = 70: theirs misses the catalogue by 3.73·10⁻³, ours by 2.24·10⁻³, the two codes differ by 9.6·10⁻⁴; r = 50 as above. No verdict before the medium run: the judge asks for two grids and for both spheres.
