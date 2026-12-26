# The head-on collision, second judgement: plan and marks

Written 24 December 2026, before any of the runs below. The first judgement stands: **failed**, 8 % too much energy (`../results/head_on/README.md`).
This plan (D70, D81) looks for the cause and then judges once more with new runs. The mark is the first one, unchanged: the radiated energy within
**3 %** of 5.39·10⁻⁴ M (Sperhake et al. 2011, arXiv:1105.5391, Table I, q = 1, d = 12.74 M). The answer 1.08 of the old set-up is known, so this is **not blind**.

## 1. What differs from the paper

| | Paper (Tables I, II, Sec. II, III) | Our first judgement |
|---|---|---|
| Outer boundary | 512 M | 96 M: at t = 51 a signal from it can reach r = 45; the waves' peak passes there at t = 128 |
| Finest spacing at each hole | 1/21 of its mass | 1/8 of its mass (0.0625); `roemer check` itself warns and asks for at least 1/10 |
| Spacing at the spheres | 0.76 M | 1 M |
| Spheres | 40 to 90 M | 25 to 45 M |
| Equations | BSSN | Z4c |

The first run file was therefore too coarse and its box too small by our own rules: a fault of the set-up, which I made. Whether it explains the 8 % is what section 2 asks.
The second judgement comes closer to the paper in the first four lines; it does not reach its boundary or its largest sphere, because of the card's memory.

One more finding, on the old data: the judging tool interpolates in time by straight lines. With splines the first judgement's number is 1.091, not 1.082. The verdict is the same.

## 2. The cause: one change at a time (code: the released 0.15)

| Run | Change | Memory of the card |
|---|---|---|
| A `a_repeat.toml` | none: the first judgement's fine run, on the card | 5.9 GB |
| B `b_boundary.toml` | outer boundary at 256 M (one more coarse level; 129 points a side) | 13.2 GB |
| C `c_holes.toml` | one more box round each hole, spacing 1/16 of its mass | 6.8 GB |

Measured: the energy as in the first judgement (r = 25 to 45), with splines. A change **counts as a cause** if it moves the energy by at least 0.02 of the published value.
A must repeat 1.082 within 0.005 with the old tool; if not, the code's changes since 0.13 matter and are looked into first. B also has other box sizes on the inner levels and records
the waves every 1 M instead of 0.5 (tried on the old record: changes the energy by less than 0.001).
The spheres are the third suspect: the fine run of section 3 gives the energy from r = 25–45, from 40–60 and at null infinity, all from one evolution.

*Predictions:* B moves the energy by 0.01 to 0.05, C by less than 0.02 but repairs the hole's mass; the spheres matter most.

## 3. The judged runs

`judged_fine.toml`: boundary 264 M (a signal at the speed of light reaches r = 60 at t = 204, after the end at 195), finest spacing 1/32 M (1/16 of each hole's mass), 1 M at the spheres,
17.9 GB. `judged_coarse.toml`: every spacing 1.25 times larger, 12.6 GB. Both with η = 1.6, because the coarse partner does not allow the default 2. Characteristic extraction from worldtubes at r = 40 and 60.

| | Mark |
|---|---|
| a energy the paper's way: straight line in 1/R through r = 40 to 60, u = 20 to 127 | within 3 %; judged only if its own error (first against second order as the paper estimates it, or fine against coarse) is at most 3 % |
| b energy from the news at null infinity, worldtube r = 60, l = 2 to 4, from 57 M before the peak of the news to 50 M after | within 3 % |
| c irreducible mass of the final hole at every output from t = 100 to 180 | 0.99946 ± 0.003 (the mass left when 5.4·10⁻⁴ is radiated); a missing horizon is a miss |

**Passed:** b and c inside, and a inside where it is judged. **Failed:** any of them outside. **Not resolved**, which is not a pass: the news' energy differs by more than 3 % between the two spacings or between the two worldtubes.
b decides because it needs no extrapolation in radius; a is the paper's own method, and with spheres this close it may again be uncertain by more than the mark.
The start of the record is cut as in the first judgement; what is left of the initial burst is part of the error.

*Predictions:* b within 3 % (unsure), c inside in the fine run (fairly sure), a not judged.

## 4. Order and stopping rules

- After 0.15 is released, on the card, one after the other, in the place the card's queue gives them: A, C, B, then the coarse and the fine judged run. The hours are not known; A is measured first and the others are estimated from it.
- `tools/judge.py` judges, once. The run files are used as committed. A run that blows up is a failure and is not repeated with other settings; only a failure of the machine allows a resumption.
- If the check fails again, no third judgement follows without a new plan. Everything is reported.

The judge was tried on a made-up wave with exactly the published energy (`tools/test_judge.py`): b gives it to 0.01 %; a gives 1.3 % too little, because the
time integration holds back the lowest frequencies. The size of this for the real wave is not known; it is not corrected for.

## 5. Run A, 25 December 2026, 20:20: not repeated, looked into, and the other runs go on

With the old tool A gives **1.0519**, not 1.0821 ± 0.005, so the queue stopped as section 2 says. The changes since 0.13 were looked into before any other run was started:

- **The evolution is the same.** The paths of both holes and every number of the final horizon agree with the first judgement's file to rounding, processor with 0.13.0 against card with 0.15.
- **Only Ψ₄ differs, by one factor per sphere:** 0.942, 0.948, 0.953, 0.958 and 0.961 at r = 25, 30, 35, 40 and 45; what is left after the factor is 0.4 to 0.05 % of the wave. This is the repair of 0.15 (angular vectors
  of unit length in the grid's metric), and the factors at r = 30 and 45 fit those the CHANGELOG gives for an evolved binary at 30 and 50 M. The condition of section 2 was written without thinking of this repair: my mistake.
- **A correction to the first judgement's report.** It says that the repair of Ψ₄ does not explain anything of the 8 %, because the formula (1 + M/2r)⁴ gives 1.082 again. With the repair itself the number is 1.052: the formula, which holds
  in other coordinates, over-corrects most at the smallest sphere, and the straight line to infinity turns that into a larger value. About 3 of the 8 points came from Ψ₄. **The check stays failed:** 1.052 is still outside 3 %.

Nothing is changed in the criteria of sections 2 and 3, the run files or the judge. B and C are compared with this A, which was made by the same program, so the causes can still be told apart; `judge.py --causes` will print that A does
not repeat 1.082, which is the statement above. What B and C are now asked to explain is 5 %, not 8.

## 6. The cause, 25 December 2026, 21:25: neither the boundary nor the spacing at the holes

[results/causes.txt](results/causes.txt); energy over the published one, r = 25 to 45, splines. A change counts from 0.02 on.

| Run | Energy | Against A | Irreducible mass of the final hole, t = 100 to 180 (0.99946 expected) |
|---|---|---|---|
| A, as before | 1.0607 | | 0.9807 to 0.9859 |
| B, boundary at 256 M instead of 96 | 1.0551 | −0.006: **does not count** | 0.9807 to 0.9857 |
| C, spacing at the holes halved | 1.0681 | +0.007: **does not count** | 0.9848 to 0.9937 |

- **Predictions:** B was expected to move the energy by 0.01 to 0.05: wrong. C by less than 0.02: right. C was expected to repair the mass of the hole: only in part, it still falls and rises by 0.9 %.
- **What is left is the third suspect, the spheres.** Not judged, reported: the same record of A gives 1.061 with all five spheres, 1.123 with the inner three and 1.147 with the outer three; B gives 1.055, 1.084 and 1.079. So where the spheres
  lie and how the line is drawn moves the result by several times the 0.02, and the far boundary makes this scatter smaller. The runs of section 3 have farther spheres and the extraction at infinity.

## 7. The verdict, 25 December, 23:24: not resolved, which is not a pass

[results/verdict.txt](results/verdict.txt), judged once by `tools/judge.py` as committed; figure [results/verdict.png](results/verdict.png).

| | Result | |
|---|---|---|
| a | 1.0502 of the published energy; its own error by the paper's estimate is 169 % | not judged, as predicted |
| b | 1.3564 from the worldtube at r = 60 (fine); 1.8700 in the coarse run, 1.4961 from r = 40 | **outside, and not resolved** |
| c | no horizon found at any of the 21 outputs from t = 100 to 180 | **missed** |

**Why, looked at after the verdict; it changes nothing in it** ([results/after_the_verdict.txt](results/after_the_verdict.txt)):

- **b is spoilt by noise.** Of the 1.3564 the wave itself (l = 2) is 1.043; l = 3, which vanishes by symmetry, gives 0.056 and l = 4 0.258, and they change wildly with the spacing and the sphere. `roemer cce` said so: the modes above l = 4 hold up to 12 times the energy of the rest. The spacing at the spheres is 1 M (fine), which is too wide for the small high modes, and the criterion summed l = 2 to 4.
- **The wave itself carries too much in every reading:** l = 2 alone gives 1.043 (r = 60) and 1.072 (r = 40) in the fine run, 1.049 and 1.052 in the coarse one; the line through the spheres 1.050. So the excess of about 5 % is neither the edge, nor the spacing at the holes, nor the way to infinity. Its cause is not known.
- **c is a mistake in my run files.** The horizon was read on level 4 with a spacing of 0.5, 2.7 cells to its radius of 1.3. A hole at rest of known mass (`results/one_hole.toml`), read in the same way: at 2.7 cells to the radius no horizon is found; at 5.3 the mass is right to 3·10⁻⁴, at 10.7 to 2·10⁻⁵. **The final masses of the first judgement and of A, B and C (0.6 to 2 % too light) were read at the same 2.7 cells and say nothing about the evolution** until read again on a finer level. The program reported these masses without a word, with an expansion of 0.6 left on a surface where it should vanish.
- *Predictions:* b within 3 %: wrong. c inside in the fine run: wrong. a not judged: right.

**No third judgement without a new plan** (section 4). What comes first is the same collision beside another code (`side-by-side/head-on`, D109); its runs of ours read the horizon on the levels that resolve it.
