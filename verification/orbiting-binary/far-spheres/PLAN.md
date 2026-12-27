# The equal binary R1 on two coarse grids, read farther out: plan and rules

26 December 2026, before any run. The answer of this binary is known (check 2, SXS:BBH:1132), so **nothing here is a check that can pass**. It decides how the blind binary (`../blind-q2/NEXT_RUN.md`) is read and on what grid.

## 1. Runs
R1's data, 0.15 (71238d3d7af9), `runs/*.toml` written by `tools/make_runs.py`, to t = 300, on the RTX 4090, one after the other.

| | Spacing at the spheres | Finest | Outer edge | Memory at the start | Hours, estimated |
|---|---|---|---|---|---|
| `coarse_near_edge` | 1.875 | 1/34 | 82.5 | 3.5 GB | 0.3 to 0.7 |
| `coarse`: the same with one level more outside | 1.875 | 1/34 | 165 | 4.4 GB | 0.3 to 0.7 |
| `fine` | 1.25 | 1/51 | 165 | 14.6 GB | 1.7 to 3.4 |

Ψ₄ on spheres from r = 40 to 70, every 5, each with 48 and with 12 rings; the record for infinity at r = 50 and 70 with l to 32, and at r = 50 with l to 16, as before. Everything at every coarse step.
A sphere has to lie six cells inside its level, so 70 is the farthest that the level of spacing 1.875 holds.
The bound of the memory once the boxes merge is 42 GB for `fine`; it assumes the largest merged box on every level at once, which does not happen: R1 at M/48 has a bound of 26 GB and ran on this card. If the card is full, `fine` goes on with `ram_expansion = "auto"` from its checkpoint, and that is said.

## 2. Questions and rules
Read by `tools/read_far.py`. `roemer cce` with everything at its default.

| | Measured | Rule |
|---|---|---|
| 1. Do far spheres cost accuracy? | mismatch of Ψ₄ (2,2) with the catalogue, published formula from one sphere, 48 rings, r = 70 against r = 50 | **no** at a spacing if r = 70 has at most 1.25 times the mismatch of r = 50 there |
| 2. Does the outer edge touch the waves? | `coarse_near_edge` against `coarse`: the (2,2) wave at r = 50 and 60, no shift allowed; energy at infinity from r = 50 | **yes** if the mismatch is above 10⁻⁴ or the energy in l = 2 to 4 moves by more than 1 % |
| 3. Is the noise in l = 5 to 8 at infinity the reading? | `coarse`, r = 50: l to 16 (17 rings) against l to 32 (33 rings) | **mostly the reading** if it falls by more than half; otherwise it is in the fields |
| 4. Does the energy at infinity hang on the sphere? | l = 2 to 4, from r = 50 and from 70, `fine` | **no** if they agree within 1 % |

Reported beside it: mismatch with 12 rings; the energy against the published 0.03506 (Brügmann et al. 2008), known and missed before with 0.0342 and 0.0349 on the coarse grid of the time; the mass and spin of the final hole.

## 3. What follows for the blind binary
- 1 is *no* at 1.875: grid A (4/3 at the spheres) is enough, judged sphere r = 70. *No* only at 1.25: grid B. *Yes* at both: the judged sphere stays at 50.
- 2 is *yes*: the edge goes to 160 at least, and a run with the plain Sommerfeld edge is planned before the blind one.
- 4 is *yes*: the energy is not used in any criterion of the blind run.

## 4. Predictions
1: no at both spacings (see section 5). 2: the mismatch below 10⁻⁴; the energy within 1 %. 3: mostly the reading, less clearly than for the head-on collisions. 4: within 1 %.

## 5. Known when this is written
The reading script was tried on R1's old runs (spheres 30, 40, 50, edge 80), mismatch by the formula:

| | r = 30 | 40 | 50 |
|---|---|---|---|
| M/32, spacing 2 at the spheres | 5.4·10⁻⁴ | 7.4·10⁻⁴ | 7.2·10⁻⁴ |
| M/38, 5/3 | 4.7 | 5.5 | 5.5 |
| M/48, 4/3 | 4.3 | 4.7 | 4.7 |

**So the mismatch grows only a little with the way, even at spacing 2.**

## 6. Order and stopping
After the runs of the gradient edge and the laptop's check 5. `coarse`, `coarse_near_edge`, `fine`. A run that stops with an error is reported and not changed. No other sphere or window is tried for the rules. One figure: mismatch by sphere, and the energy by l at infinity.

## 7. Change before any run, 26 December, 07:50
**The start data come from the spectral solver** (`solver = "spectral"`), as in the blind binary's files. The default solver leaves data whose mass far out hangs on the spacing of the coarsest level (review of 25 December, IDA-1: 0.991 to 1.001 for R1, 0.9957 exact). `coarse` and `coarse_near_edge` differ in just that level, so question 2 would have compared two different binaries, and question 4 leans on the energy.
The old runs in section 5 have the default data, so they are not compared with the new ones to better than that.

## 8. The two coarse runs, 26 December, 13:10 (the fine run is not there yet; questions 1, 2 and 3 for them)
Mismatch of Ψ₄ (2,2) with the catalogue, 48 rings, in 10⁻⁴:

| | r = 40 | 45 | 50 | 55 | 60 | 65 | 70 | 70 over 50 |
|---|---|---|---|---|---|---|---|---|
| `coarse` (edge 165) | 7.2 | 7.3 | 7.4 | 7.9 | 7.7 | 8.1 | 8.4 | **1.14** |
| `coarse_near_edge` (82.5) | 4.4 | 4.5 | 4.8 | 5.1 | 5.3 | 5.7 | 6.2 | **1.29** |

With 12 rings, r = 50: 12.4 and 6.0; r = 70: 10.1 and 6.6.

**1. Far spheres cost** *no* accuracy by the rule (1.25) in `coarse`, *some* in `coarse_near_edge`, just above the limit. The answer for this spacing is not one word: it is near the limit.
**2. The edge touches the waves: yes, by the rule.** Without a shift the (2,2) waves of the two runs have a mismatch of 8·10⁻² at every sphere (10⁻⁴ allowed): they merge 3.4 to 3.6M apart. The energy in l = 2 to 4 at infinity moves by 0.7 % (1 % allowed). The prediction is missed.
**But the rule does not isolate the edge, which is a fault of this plan:** a level more outside also doubles the coarsest time step, and with it the interval at which the holes are followed and the records are written. The *tracked paths* differ by 0.06 to 0.1 from t = 1 to 9 on, long before anything can come from an edge at 82.5. That fits a known fault of 0.15, repaired since on main: the path runs ahead by one coarsest step, here 0.94 against 0.47. How much of the later merger comes from this, and how much from the edge, these runs cannot say.
*Added after seeing this, not part of the rule:* with a shift in time allowed (3.9 to 3.95M) the two waves agree to 1.0·10⁻⁴ at r = 40 and 70.
**3. The noise at infinity is mostly the reading: yes.** r = 50, energy in l = 5 to 8 over the whole record: with l to 16 2.8·10⁻², with l to 32 6.4·10⁻³ (a fall by 78 %; `coarse_near_edge`: 4.2 to 1.8·10⁻³, by 57 %). What remains in `coarse` is still a fifth of the radiated energy, nearly all of it in l = 8, and it is real neither in size nor in kind; it is 3.5 times smaller in the run that writes twice as often.
Energy, l = 2 to 4, whole record, from r = 50 and 70: 0.0340, 0.0339; near edge 0.0343, 0.0340. Published: 0.0351.

## 9. The fine run and the verdict, 26 December, 19:00
**The run is sound.** It ran out of the card's memory at t = 157.5, went on from its checkpoint at t = 145 in smaller blocks (`block_points = 177`), and is one record to t = 300. The stretch from 145 to 156.9 that both parts hold is the same to the last bit in the paths, the waves and the spheres for infinity.

![Mismatch by sphere, energy by mode](results/far_spheres.png)

Mismatch, `fine`, 48 rings, r = 40 to 70, in 10⁻⁴: 4.5, 4.6, 4.6, 4.6, 4.8, 4.6, 4.7 (`results/waves.txt`; energies in `results/infinity.txt`).

| Question | Verdict | Numbers |
|---|---|---|
| 1. Do far spheres cost accuracy? | **no** at spacing 1.25; at 1.875 *no* with the far edge, *yes* with the near one | r = 70 over 50: **1.03**; 1.14; 1.29 (limit 1.25) |
| 2. Does the outer edge touch the waves? | **yes** by the rule, but not isolated (section 8) | mismatch without a shift 8·10⁻² (10⁻⁴); energy 0.7 % (1 %) |
| 3. Is the noise in l = 5 to 8 the reading? | **mostly the reading** | falls by 78 % (`coarse`), and in `fine` by 86 %, from 5.7·10⁻³ to 7.8·10⁻⁴ |
| 4. Does the energy hang on the sphere? | **no** | l = 2 to 4, `fine`: 0.03453 from r = 50, 0.03455 from 70: 0.06 % (1 %) |

**Beside it.** Energy against the published 0.03506: −1.5 % (`coarse` −3.0 %). Final hole of `fine`: mass 0.9511 to 0.9514 of M, spin 0.6875 to 0.6880. With 12 rings the mismatch is 6 to 14 % larger.
**Predictions:** 1, 3 and 4 right, but for `coarse_near_edge` in 1; 2 wrong.
**Seen, not asked:** `coarse_near_edge`, with half the coarsest time step of `coarse`, is as near to the catalogue at r = 40 to 50 as `fine`. So on the coarse grid a good part of the error seems to come from that step and not from the spacing. One pair does not show it.

**What follows for the blind binary by section 3**
- Question 1 is *no* at 1.875 with the far edge: **grid A (4/3 at the spheres), judged sphere r = 70.**
- Question 2 is *yes*: **the edge at 160 at least, and a run with the plain Sommerfeld edge planned before the blind one.**
- Question 4 is *no*: **the energy may be used.**

## 10. The two conditions at the outer edge, planned 26 December, 19:30, before any run (asked for by section 3)
**Runs:** `coarse.toml` twice with one and the same build of `main` (the commit stands beside the result), once as it is, `coarse_rate`, and once with `[evolution] outer_edge = "sommerfeld"`, `coarse_sommerfeld`; nothing else differs. About half an hour to an hour each on the RTX 4090, after the release tests of 0.16.
The old `coarse` is not used: 0.15 followed the holes one step ahead.
**Rules** (`tools/read_far.py`; `apart` without a shift; `roemer cce` as in section 2)

| | Measured | Rule |
|---|---|---|
| 5. Does the condition matter with the edge at 165? | the (2,2) wave at r = 50, 60, 70, one run against the other; energy at infinity, l = 2 to 4, from r = 70 | **no** if the mismatch without a shift is at most 10⁻⁴ at all three and the energy moves by at most 1 %; otherwise **yes** |
| 6. If yes: which is nearer to the catalogue? | mismatch of Ψ₄ (2,2) at r = 70, 48 rings | the one with the smaller mismatch, if the other has more than 1.25 times as much; otherwise **not decided** |

Beside it: the time of the merger, mass and spin of the final hole, the constraints, d and f of the blind binary's judge.
**What follows:** 5 *no*: for the blind binary either condition will do with an edge at 160. 5 *yes*: it waits for the edge of 0.17, and that edge runs here first, as a third row.
**Prediction:** 5 yes, by the shift of the merger; 6 not decided.

## 11. Is the miss at infinity ours? Planned 26 December, 22:25, before any run
**Known:** on `fine` the blind binary's judge gives d (news, mismatch) 2.8·10⁻³ and f (strain) 1.2·10⁻², limits 10⁻³ each, from both spheres, and a finer grid does not help (`../blind-q2/PLAN.md`, fourth amendment). No cause is named before another code has done the same (D121).
**The other code:** SpECTRE, release v2026.11.17, unchanged, on **the same recorded spheres** of `fine`, r = 70 and r = 50. Tools of `side-by-side/waves-at-infinity` (branch `verify/side-by-side-0.16`): the record is only rewritten in its form, with time derivatives of eighth order. One core a run, about 2.5 hours each, on the processor.

| Run | First hypersurface | Everything else |
|---|---|---|
| T1 | the same as ours | as shipped (l to 20, 15 radial points) |
| T3 | its own newest | as shipped, two tolerances of the start wider, as on 24 December |

**Read by** `judge_q2_cce.py` against the same (2,2) mode of the catalogue, with `--mass 1.01`, through `tools/as_ours.py`; r = 70 counts, r = 50 stands beside it.

| | Rule, for d and for f separately |
|---|---|
| 7. Is it our program? | **no** if T1 is outside the limit too and the two values are within a factor 1.25; **yes** if T1 is inside the limit; otherwise **in part**, with the numbers |
| 8. Is it the first hypersurface? | **yes** if T3 is inside the limit; **in part** if it is smaller than T1 by more than 1.25; **no** otherwise |

If r = 50 gives another word than r = 70, the word is *not decided*. If T3 does not start, 8 is not answered; its tolerances are not widened further.
Beside it: the largest difference of the two codes' news and strain (`compare.py`, limits 10⁻³).
**What it cannot say:** 7 *no* clears our way to infinity, not our record on the sphere, and not the binary itself, which starts two orbits before the merger. Those come after, each with its own plan.
**Predictions:** 7 no for both (90 %; from r = 50 of the older run the two codes agreed to 1.3·10⁻⁴ and 5.4·10⁻⁴). 8: no for d (70 %); f no prediction.
**An early look, after this is committed:** the older runs of both codes on R1 at M/32, r = 50 (`side-by-side/waves-at-infinity`), are there already and are read with the same judge first. They have the old start data and an edge at 80, so they decide nothing here.

## 12. The miss at infinity is not our program's, 27 December, 00:36 (section 11 judged)
All four runs of the other code ended by themselves. `results/other_way.txt`; limit 10⁻³ each:

| | Roemer | SpECTRE, same first hypersurface (T1) | SpECTRE, its own (T3) |
|---|---|---|---|
| d, news (2,2), r = 70 | 2.83·10⁻³ | 2.84·10⁻³ | 2.85·10⁻³ |
| r = 50 | 2.84·10⁻³ | 2.83·10⁻³ | 2.86·10⁻³ |
| f, strain (2,2), r = 70 | 1.17·10⁻² | 1.18·10⁻² | 1.05·10⁻² |
| r = 50 | 1.25·10⁻² | 1.25·10⁻² | 1.06·10⁻² |

- **7. Is it our program? No,** for d and f, from both spheres.
- **8. Is it the first hypersurface? No,** for both (T3 smaller by 1.12 and 1.18 for f, 1.25 asked for). Both predictions made were right; f had none.

**Where it is** (looked at afterwards, no rule; `tools/where_infinity.py`, figure `results/infinity_other_code.png`)
- **The phase of the news drifts against the catalogue by about 0.5 rad from −140 M to −60 M and stays within 0.05 rad after that.** Both codes give the same curve.
- **Ψ₄ taken straight from the sphere r = 70 and integrated once, with no way to infinity at all, misses d by 2.2·10⁻³ too.** So most of it is in the wave that the run makes, not in how it is read.
- That c is met (4.7·10⁻⁴) and d is not is no contradiction: Ψ₄ weighs the early, slow part less than the news does, and the news less than the strain. The limits of d and f were set like that of c, without allowing for it. That was a gap of the plan.

**What is left:** our binary, which starts two orbits before the merger from data of its own, moves differently from the catalogue's long one in its first orbit; or our evolution is wrong there. A finer grid does not change d (2.7·10⁻³ at M/32), which speaks for the first. **It is not shown.**
**What would show it (D121):** another code's evolution of the same start data, read in the same way. GR-Athena++ is built here for holes. A guess from the head-on runs, not a measurement: one to three days of this processor for one grid. It gets a plan of its own first.
**For the blind binary:** it starts two orbits before the merger as well. So d and f will probably miss their limits whether Roemer is right or not, and then they say nothing about Roemer. The limits stay as they are until the other code has run.

**A second finding, not about d and f: in the modes (4,0), (3,3), (4,3) and (2,0) the two codes do not agree.** Largest difference of the strain, l = 2 to 4, over the largest (2,2): 0.34 from r = 70 and 0.16 from r = 50, both in (4,0); the news 3·10⁻² and 1.2·10⁻² (limit 10⁻³). In (2,2) itself: 1.4·10⁻² and 0.7·10⁻². In (4,0) theirs drifts to 0.20 from r = 70, ours to 0.05. Growth of h₂₀ from r = 70: ours +0.049, theirs −0.008.
- Theirs ran with l to 20 on a record to l = 32, ours with l to 24; earlier such drifts came with too small an l. Neither code's own error is known here. The finer pair of both (T2, ours-fine: l to 24 and 28) runs now, **for information only**.
- **Until then the memory and the m = 0 modes from this record should not be used.** The energy in l = 2 to 4 (section 9) is made of the news and is touched far less.

## 13. The finer pair, 27 December, 02:49 (information only, no rule was set)
Both codes once more on the same records: ours with l to 28 (24 before), theirs with l to 24 (20 before), both with smaller steps and more points along the rays. `results/finer_pair.txt`, `tools/finer_pair.py`.

**Section 12 stands.** Finer, r = 70: d 2.83·10⁻³ ours, 2.86·10⁻³ theirs; f 1.17·10⁻² and 1.16·10⁻².

**In the other modes ours hardly moves and theirs moves more than the two codes were apart.** Largest change of the strain from the coarser to the finer run, over the largest (2,2):

| mode | r = 70: ours | theirs | the two finer runs apart | r = 50: ours | theirs | apart |
|---|---|---|---|---|---|---|
| (2,2) | 0.003 | 0.019 | 0.030 | 0.001 | 0.021 | 0.027 |
| (2,0) | 0.013 | 0.26 | 0.39 | 0.005 | 0.18 | 0.23 |
| (4,0) | 0.029 | 1.0 | 1.4 | 0.014 | 0.47 | 0.65 |
| (3,3) | 0.007 | 0.90 | 1.1 | 0.006 | 0.048 | 0.060 |
| (4,3) | 0.011 | 0.89 | 1.1 | 0.002 | 0.035 | 0.043 |
| (4,4) | 0.10 | 0.19 | 0.06 | 0.008 | 0.034 | 0.047 |

- **The finer runs lie farther apart than the coarser ones, because theirs moves away.** On these records it does not converge between these two settings.
- **One test needs no code to be right:** two equal holes have no modes with odd m. The strain (3,3) from r = 70 reaches 0.007 in ours and 1.14 in theirs, (4,3) 0.011 and 1.08. There the error is theirs.
- **Why is not known.** It may be their settings, our record or its conversion; the record holds l to 32. Two settings of one code on one record do not tell these apart.
- **Growth of h₂₀** up to 58 M (r = 70) and 79 M (r = 50) after the peak: ours 0.058 and 0.058, theirs 0.014 and 0.010. Ours agrees with itself between spheres and settings. That is no confirmation: an error in the equations would do the same.

**What may be used from these records:** the (2,2) mode. **The memory, the other m = 0 modes and (4,4) from r = 70 stay out** (ours moves by 0.10 in the last). No other code confirms them.

## 14. The two conditions at the outer edge, 27 December, 03:45 (section 10 judged)
Two runs of `coarse.toml` with 0.16.0 (commit bcd4dea2); only `outer_edge` differs. Both ended at t = 300 without a stop. `results/outer_edge.txt`, `tools/figure_edge.py`.

![The wave and the path of one hole, one run against the other](results/outer_edge.png)

| Question | Verdict | Numbers |
|---|---|---|
| 5. Does the condition matter with the edge at 165? | **no** | mismatch without a shift 7.8·10⁻⁹, 9.3·10⁻⁹, 1.2·10⁻⁸ at r = 50, 60, 70 (limit 10⁻⁴); energy 0.03425 and 0.03424 (0.03 %, limit 1 %) |
| 6. Which is nearer to the catalogue? | not asked, since 5 is *no* | 6.82·10⁻⁴ and 6.84·10⁻⁴ at r = 70 |

**Beside it** (the default `interior-rate`, then `sommerfeld`): the holes are 0.5 apart at t = 165.72 in both; final hole 0.9602 and spin 0.688 in both; constraints equal to 6·10⁻⁴ of themselves; d 2.47·10⁻³ in both, f 1.03 and 1.05·10⁻². The largest difference of the wave is 4·10⁻⁴ of its peak, at the peak.
**The prediction for 5 was wrong:** the merger does not shift. That for 6 (not decided) was not tested.

**What this does not show**
- **That an edge at 165 does no harm.** Both conditions could do the same harm; the star at rest was moved by either. Question 2 (section 9) compared edges at two distances, but the time step differed as well.
- **The blind binary runs longer:** to t = 370, with its merger expected near 215 and not 166, and an edge at 160. There the edge acts on the holes for about 50 M more. In these runs the paths come 2·10⁻⁵ apart at most, so there is much room; it is an estimate, not a measurement.

**What follows by section 10:** for the blind binary either condition will do.
