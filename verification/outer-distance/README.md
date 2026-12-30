# How far away does the outer edge have to be?

The outer edge of a run is not perfect: it changes the numbers inside a little. The same problem was run with the edge at several distances, moved outwards by coarser levels only, and compared with an edge
so far away that nothing of it arrives. The criteria were set before any run, in [the plan](PLAN.md). Cheap runs on a laptop's processor, 30 December 2026; the longer ones are prepared and have not been run.

**In short:** for a star at rest there is a rule for the central density, and it passed its blind test on another star. For the star's rest mass there is no rule. A hole at rest has two distances so far, too few for a rule, and one of its quantities missed a criterion.
Waves have no result yet. Nothing of the edge was seen before the time that `roemer check` prints.

## When the edge is first felt (D1): met in all 24 runs and quantities that were tested

Before the time (L − 2h − r)/√2 the difference from the far run was at most 7·10⁻⁴ of its later largest value; 1 % was allowed. L is half the width of the coarsest box and h its spacing. A hundredth of the largest difference was passed between 0.83 and 1.33 L, read at the times of the output.

## A star at rest, the central density: D2 to D5 met

The largest change up to the time 2.2 L, for a polytrope of mass m = 1.400 with 8 cells to its radius:

| Edge at | the default | `"sommerfeld"` | `fall_off = 3.0` |
|---|---|---|---|
| 12 = 8.6 m | 3.68 % | 7.81 % | 1.09 % |
| 24 = 17.1 m | 1.19 % | 1.27 % | 0.071 % |
| 48 = 34.3 m | 0.165 % | 0.171 % | 0.0069 % |
| **The rule**, at most | 6.93 (m/L)^2.24 | 32.0 (m/L)^2.76 | 28.2 (m/L)^3.66 |
| farthest point from a power (D3, a factor 2 allowed) | 1.33 | 1.07 | 1.14 |
| **Blind:** a denser star, m = 1.574, edge at 21.6 = 13.7 m | 1.56 % | 2.06 % | 0.106 % |
| over what the rule says (D4: at most 2; D5: at least 0.1) | 0.80 | 0.88 | 0.54 |

The blind star ran after the rule had been committed (7ce42576). With this, `roemer check` tells the change to expect for one star at rest at the middle of the grid, between 8.6 and 34.3 m and with these three edges.

## The star's rest mass: no rule

Its change since the start, over the mass. D3 is missed with all three edges, D2 with `"sommerfeld"`, where it grows from 24 to 48:

| Edge at | the default | `"sommerfeld"` | `fall_off = 3.0` |
|---|---|---|---|
| 12 | 2.0·10⁻³ | 2.1·10⁻³ | 2.0·10⁻³ |
| 24 | 1.4·10⁻⁶ | 7.0·10⁻⁷ | 2.1·10⁻⁷ |
| 48 | 4.3·10⁻⁷ | 1.3·10⁻⁵ | 1.0·10⁻⁸ |
| farthest point from a power (a factor 2 allowed) | 7.6 | 38 | 7.8 |

With the edge at 24 or farther it was never above 1.4·10⁻⁵.

## A hole at rest: two edges, D2 met for five of six

Mass 1 and 8 cells per mass, fewer than the guide asks for. The constraint is H in the shell from 1.25 to 2; its number is the largest change over the value with the far edge.

| Edge at | | the default | `"sommerfeld"` | `fall_off = 3.0` |
|---|---|---|---|---|
| 6 | irreducible mass | 2.23 % | 0.0126 % | 0.254 % |
| 12 | irreducible mass | 0.551 % | 0.655 % | 0.0433 % |
| | smaller by (D2: at least 2) | 4.0 | **0.02: missed** | 5.9 |
| 6 | constraint, times | 5.9 | 25 | 1.0 |
| 12 | constraint, times | 0.79 | 3.5 | 0.12 |
| | smaller by (D2: at least 2) | 7.5 | 7.0 | 8.5 |

With `"sommerfeld"` the mass changes 52 times **more** with the edge at 12 than at 6. This is reported and not explained. D3 needs three distances, which the longer runs have.

## Waves: not measured

The first ten runs do not count. The program for the wave had set the damping of the shift too strong for the coarsest time step, a combination that run files refuse, and its far run gave no numbers from t = 32 on ([the correction in the plan](PLAN.md)). They had used 27 minutes.
The program is repaired, but the 3 hours fixed for the cheap part were used up before the runs could be made again, so `wave` and `blind-wave` are open. The blind star's last run began within the 3 hours and ended 3 minutes after them.

## What is open

One command each, from the top of the repository after the two builds in [the plan](PLAN.md); then `judge.py fit FOLDER PROBLEM --write`, commit, the blind case, `judge.py blind FOLDER BLIND PROBLEM`.

| Command | Then its blind case | Time |
|---|---|---|
| `run.sh FOLDER wave` | `run.sh FOLDER blind-wave` | 20 and 6 min on 2 free threads of a laptop, 27 and 9 under load |
| `run.sh FOLDER long-star` | `run.sh FOLDER long-blind-star` | about 5 min each on an RTX 4090 |
| `run.sh FOLDER long-hole` | `run.sh FOLDER long-spin` (it gives the rule for waves too) | about 1.2 h each |
| | `run.sh FOLDER long-pair` (blind for the waves of `long-spin`) | about 0.8 h |

The times on the card are estimates from recorded steps. The state is saved every 10 minutes, and the same command goes on from it.

## Files

| File | What it is |
|---|---|
| `PLAN.md` | the question, the criteria D1 to D5, every run with its cost, the correction |
| `make_runs.py`, `runs/` | the run files; within a problem only the number of coarser levels and the table `[boundary]` differ |
| `run.sh` | the runs, one after another; it can be stopped and started again |
| `judge.py`, `test_judge.py`, `tov.py` | the criteria applied; tests on made-up data; the mass of a star |
| `results/` | what `judge.py` printed, and the kept rule `rule_star.json`; `wave_first_runs.txt` belongs to the runs that do not count |

The wave is computed by `solver/examples/outer_distance_wave.rs`. The outputs themselves are not in the repository.
