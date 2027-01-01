# A radial model of a cut-out hole at rest: results, 1 January 2027

By the criteria of [PLAN.md](PLAN.md). Linearised equations, hole without spin, spherical symmetry only. Times in M.

**In short.** With Roemer's outer edge and damping, the published equations themselves have a growing error: growth time 440, period 320, about the rate that Roemer's check 5 shows. The edge condition of the 2006 paper, which keeps the constraints, removes it. Holding only the incoming fields does not.

## The cases

R: outer distance. κ: how strongly the mode breaks the constraints (below 0.01 not, 0.01 to 0.1 weakly, above strongly). "Half inside": the radius that holds half of the mode. In every growing mode but one (marked ¹) the error is largest at the inner edge, 1.5M, and has no peak at the outer one.

| Edge | Damping | R = 32M | half inside, κ | R = 48M | half inside, κ |
|---|---|---|---|---|---|
| **E1** as Roemer | **D1** 1/M | **grows, 440; period 320** | 6.4M, 0.029 | grows, 369; period 596 | 9.3M, 0.018 |
| E1 | D2 falling outwards | undecided; every mode decays² | 28.6M, 0.89 | undecided; every mode decays² | 42.8M, 0.92 |
| E1 | D2ρ | grows, 70; period 40 | 4.7M, 0.16 | grows, 92; period 38 | 4.9M, 0.16 |
| E1 | D3 0.1/M | undecided (grows, 72; no period)³ | 5.0M, 0.062 | undecided (grows, 75)³ | 5.5M, 0.057 |
| **E2** incoming fields held | D1 | grows, 434; period 335 | 6.5M, 0.027 | grows, 374; period 614 | 9.5M, 0.017 |
| E2 | D2 | grows, 126; no period | 22.2M, 0.062 | grows, 270; no period | 34.8M, 0.042 |
| E2 | D2ρ | grows, 128; no period | 22.1M, 0.058 | grows, 275; no period | 34.8M, 0.040 |
| E2 | D3 | undecided (grows, 73)³ | 5.0M, 0.061 | undecided (grows, 75)³ | 5.5M, 0.057 |
| **E3** constraint-preserving | **D1** | **stable, keeps an offset**; slowest mode fades in 142, period 38 | 19.9M, 0 | stable, keeps an offset; 277, period 54 | 30.0M, 0 |
| E3 | D2 | grows, 1152; no period¹ | 25.4M, 0.005 | undecided (drifts) | 38.2M, 0 |
| E3 | D2ρ | grows, 1152; no period¹ | 25.4M, 0.005 | drifts | 38.2M, 0 |
| E3 | D3 | undecided (grows, 77)³ | 5.3M, 0.052 | undecided (grows, 75)³ | 5.7M, 0.055 |

**E1f**, all fields of the first-order system held in three layers of points, grows with every damping: with D1 as E1 does (growth time 430 to 473 at 32M), with D2 in about 120, unlike E1. So what D2 does for E1 holds for the second-order system that Roemer evolves, not for the first-order one.

¹ Largest at the outer edge; it does not break the constraints. ² See "Misses". ³ See "Misses": the rate agrees between the two spectral grids, not with the coarse points.

## Controls

| | Result |
|---|---|
| K1 exact hole stays | met: 2·10⁻¹⁵ |
| K2 constraints as printed against the evolution | met: 5·10⁻¹², once the curl C_ijab is allowed in C_ia. The plan named only C_a and C_iab; with these alone C_ia misses |
| K3 two spectral grids | met in 22 of 24 cases, mostly to 0.1 %; missed by E1 with D2 at both distances |
| K4 finite differences | met in 15 of 24; missed by all six with D3, E1 with D2 (both distances), E3 with D2 at 48M |
| K5 waves in flat space | met: 8·10⁻¹⁴ |
| K6 inner edge at 1.8M | met in 22 of 24; missed by E1 with D2 |

**Misses.**
- *E1 with D2:* the slowest mode is a wave of the grid's own scale near the outer edge, different on every grid. All modes decay on every grid; among the slow ones the slowest fades in 411 (R = 32M) and 1467 (48M), equal on both spectral grids (`results/e1_d2_slow_modes.txt`).
- *D3:* it grows on every grid, but the rate is very sensitive: an error of the differences is magnified about 10⁴ times, against 240 for D1 (`results/sensitivity.txt`). On finer points (`results/d3_finer.txt`) E1 gives rates of 0.4 to 2.8·10⁻²/M from 200 points up, spectral 1.3 to 1.4; E2 and E3 at sixth order meet unstable waves of the grid's own scale there and decide nothing. "Grows, in some 35 to 250" is the safe reading for E1.
- *Dissipation:* with the planned 0.1 the first-order system on points has unstable waves of the grid's own scale (rate 0.15), largest inside the hole. It was 0.5 in the runs judged; the slow modes are the same. Changed after the first trial, before the controls were run.

## Like Roemer's error? Yes, by the plan's measure

- **Rate:** 2.28·10⁻³/M; asked 0.6 to 4.5, seen in Roemer 1.1 to 2.2·10⁻³/M.
- **Constraints:** broken, but weakly (κ = 0.029). The plan did not say how strongly was needed.
- **Period** (not judged): the size of the error should rise and fall every 160M; Roemer's finest run has its high points about 183M apart. A cube's edge lies on average farther out than its face, and the period grows with the distance.

## Beyond the plan: distance and strength, with constant damping

Made after the cases above; numbers in `results/tables.txt`.
- **Distance, 1/M:** with E1 and E2 the error *decays* for an edge at 11.8, 16 and 21.8M and grows from 28.8M on. L06 report stable runs with E2 and an edge at 11.8M, and with E3 at 21.8M: the model agrees with the first and is in line with the second.
- **Strength, R = 32M, E1:** γ₀ = 0.3 grows (171), **0.5 decays**, 1 grows (440), 2 grows (143), 4 grows (97). With E3: 0.3 grows (165), 0.5 to 4 all stable.

## What it means for Roemer

1. An error can grow as in check 5 without spin, joins between grids or the cut: the outer edge with constant damping is enough. By the plan's rule, the edge to try is E3; damping near the hole must stay strong.
2. A finer grid makes the error smaller but not its rate. This fits the check, where the error falls with the spacing and still grows.
3. A test that can refute this, on the coarsest grid with no new code: at 32M, γ₀ = 0.5/M should not grow and 2/M should grow about three times as fast as 1/M; an edge at 16M should not grow.
4. D2 with the present edge looks good here, but is undecided by the criteria. γ₀ = 0.5/M lies in a narrow window between two kinds of growth: a test, not a cure.
5. E3 keeps an offset: three modes neither grow nor fade, because it fixes rates of change and not values. A small lasting error of the metric is to be expected.

**A second run in Z4c: no,** by the rule in the plan. The growing mode is removed by the edge within the harmonic form, so a Z4c run would not be needed to find the remedy, and its edge, gauge and damping differ, so its outcome would not tell which part matters.

## Not shown

- That this *is* Roemer's error: only its rate, and roughly its period, agree.
- Spin; joins between grids; the cubic edge; Roemer's copied points at the cut; anything with l > 0, so also the physical part of the edge condition, which is zero here.
- That E3 is stable in Roemer's second-order form: it was computed for the first-order system.
- Growth that appears only beyond the linear equations.

**Files:** `equations.py`, `model.py`, `run.py`, `finer.py`, `sensitivity.py`, `tables.py` (its output: `results/tables.txt`), `test_equations.py`. One line of the plan was corrected after its commit: the hour it was written.
