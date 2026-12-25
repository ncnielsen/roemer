# The algebraic constraints imposed after every step: second judgement of the ten checks

The option `[evolution] impose_algebraic_constraints` (det γ̃ = 1 and tr Ã = 0 after every step, off by default): design and predictions in [PLAN.md](PLAN.md) (a18ac699), the set-up of this judgement in
[SECOND_JUDGEMENT.md](SECOND_JUDGEMENT.md) (1eca3d47), both pushed before any run. The marks are the **old** ones of `../ten-checks/plan_marks.md` (7683d41a), applied once by the unchanged `judge.py`; 66 runs, each once, all ended
by themselves; whole output: [judge_second.txt](judge_second.txt). The first verdicts stay on record in [../ten-checks/README.md](../ten-checks/README.md). The amended checks for rows 3, 4, 6, 7, 8 (D73) are another matter: nothing here was judged by them.

**The option changes one verdict: row 1 passes.** 14 marks fail instead of 22; the eight repaired ones are all in row 1.

| row | first verdict | with the option | predicted | prediction met? |
|---|---|---|---|---|
| 1 robust stability | failed (8 marks) | **passed**, all marks, ρ = 1, 2, 4 | passes | yes; at ρ = 4 the growth is below the band I gave |
| 3 gauge wave 0.01 | failed (3d) | **failed** (3d, puncture gauge); the rest passes | fails in 3d only | yes |
| 4 gauge wave 0.1 | puncture gauge failed in substance | **the same**; CCZ4 and Z4c in harmonic slicing pass | fails in 4c | yes; my guess that Z4c would come nearer to the paper's early end was wrong |
| 6 shifted wave 0.1 | puncture gauge failed in substance | **the same**; CCZ4 passes, Z4c's order passes | fails in 6c | yes |
| 7 Gowdy, expanding | failed (7c) | **failed** (7c), ends at the same t | fails in 7c only | yes |
| 8 Gowdy, collapsing | failed for Z4c | **failed for Z4c**, CCZ4 passes | the same | yes; one ratio lies above the band I gave |

For rows 1, 4 and 8 the prediction was not blind at ρ = 1 (trials of the first judgement).

## Row 1, without / with the option

| | ρ = 1 | ρ = 2 | ρ = 4 |
|---|---|---|---|
| Z4c E(1000)/E(500), mark ≤ 3 | 10.7 / **1.99** | 11.5 / **1.95** | 10.6 / **0.78** |
| CCZ4 | 10.9 / **1.98** | 11.9 / **1.99** | 10.8 / **1.40** |
| E(10)/E(1), κ = 0, mark ≤ 1.5 (both) | 1.63 / **1.33** | 1.33 / 1.16 | 1.24 / 1.05 |
| Z4c, largest error of g_xx at T = 1000 | 1.6·10⁻⁶ / 2.7·10⁻⁸ | 2.4·10⁻⁷ / 4.3·10⁻⁹ | 4.6·10⁻⁸ / 6.1·10⁻¹¹ |

Predicted was a ratio between 1.8 and 2.2 at every ρ (the linear growth of the theory). At ρ = 4 the error hardly grows at all. Why is not known; a possible reason, not tested, is that the slope of the linear growth is one random number of the noise, which
happens to be small in that sample.

## The other rows

| | without | with |
|---|---|---|
| 3d lapse variation left at T = 1000 (mark ≤ 0.1), ρ = 1, 2, 4 | 1.34, 1.17, 1.37 | 1.32, 1.17, 1.37 |
| 4b Z4c, error of g_tt passes 1 at T, ρ = 1 | 947 | 981 |
| 4c, 6c largest lapse below 10⁻³ from T, ρ = 1, 2, 4 | 261, 163, 146; 187, 151, 144 | 258, 163, 146; 185, 151, 144 |
| 7c ends at t (both formulations) | 14, 16, 17 | 14, 16, 17 |
| 8b Z4c late maximum / the paper's (mark 2) | 2.2, 2.4, 2.4 | 2.2, 2.4, 2.4 |
| 8b Z4c whole run / the paper's | 1.98, 2.4, 2.6 | 1.99, 2.4, 2.6 |

4c is met by its letter again, because the lapse is zero everywhere; it counts as failed, as SECOND_JUDGEMENT.md says.

What follows: the failures of rows 3, 4, 6, 7 and 8 are not caused by the algebraic constraints. That our Z4c differs so much from the paper's in row 4 is not explained by the trace that Daverio et al. remove.

Run with `run_second.sh` (program `solver/examples/ten_checks_testbeds.rs`, `IMPOSE=1`, built from 1eca3d47, before the merge of the base of 0.15).
