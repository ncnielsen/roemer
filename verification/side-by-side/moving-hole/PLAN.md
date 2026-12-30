# A moving black hole, cut out of the grid, beside SpECTRE: plan and criteria, before any run

30 December 2026 (decisions D109 and D121). Nothing has been run for this yet. Row "A moving black hole, cut out of the grid" of the generalized-harmonic area: our run at a tenth of the speed of light stops at 39M on a spacing of 0.2M and at 15M on 0.1M; on 0.4M it completes 50M.

**1. Question.** Does a hole that is cut out of the grid and moves stay stable for 50M in another code with the same equations, on two grids?
- *It does:* a stable run is possible with these equations and these start data; the miss is ours.
- *It does not:* both codes miss, and the Author decides what the row should ask.

**It cannot be the same run in full.** Our run keeps the gauge source of the start data and carries it along with the hole. SpECTRE cannot: its documentation says that its moving Kerr–Schild solution holds *at t = 0 only*, so it can give start data but neither that gauge source nor exact values at a later time. The start data are the same; the gauge afterwards is not. So a hole that stands there shows what is possible, not where ours goes wrong. No other public code with an excised moving hole in these variables was found in the [list of codes](../LIST.md). *The Author should know this before the runs are paid for.*

**2. The other code.** SpECTRE, release v2026.11.17 (commit be70623a), MIT licence, `EvolveGhSingleBlackHole`: the program already built for the [spinning hole](../spinning-hole/PLAN.md). If that image is gone: 7 minutes on 12 threads.

**3. The common problem.** Kerr–Schild hole, mass 1, no spin, at the origin, speed 0.1, 0.05 or 0.02 along x (and 0, for the gate), excised inside r = 1.5M, to 50M. First-order generalized-harmonic equations, γ₀ = 1.

**4. Every difference that remains**

| | Ours | Theirs | What it can do |
|---|---|---|---|
| gauge | the start's gauge source, moving with the hole | *its own:* damped harmonic; *second set:* harmonic (source zero) | **not matched**, see section 1 |
| start | exact fields | the same metric; time derivatives changed so that the new gauge holds at the start | a change of slices travels outwards from the hole |
| cut-out | sphere on a Cartesian grid, points appear and vanish; copied time derivatives | a sphere-shaped grid that moves smoothly, so no point appears or vanishes; no condition imposed | the main difference in method |
| what it follows | the horizon, 0.75M inside | place, shape and size held by its control system, settings of its ringdown file | |
| resolution | spacing 0.4, 0.2, 0.1M near the hole | 6 shells of 24 elements, 7³ or 9³ points: near the hole about 0.17M or 0.13M along r | theirs converges faster with points |
| outer edge | outgoing-wave rule | 60M, its constraint-preserving condition | what starts there cannot reach the hole before about 55M |
| dissipation, γ₁, γ₂ | 0.5; ours | a filter; its example's | not matched |

**5. What has been seen.** Ours: the times above; also 33M (speed 0.05, 0.1M) and 49M (0.02, 0.1M); at rest it completes. Theirs: only the hole at rest *with spin*, in another gauge, which stood for hundreds of M. For the moving hole nothing, and no input file of this kind is shipped: these are put together from its Kerr–Schild and ringdown files and are not yet tried.

**6. The gate.** (a) The program accepts every input (`--check-options`). (b) The hole at rest completes 50M on both grids in that gauge, with the horizon's mass within 1 % of 1. If (b) fails in one gauge, that gauge gives no answer.

**7. The runs** (`tools/inputs.py`, `tools/run.sh`): coarse first; two gauges × speeds 0, 0.1, 0.05, 0.02 × two grids, 16 runs.
*Its own recommended settings* are the damped harmonic gauge, its control system, its stepper. There is no fully *matched* pair. Ours cannot give the harmonic one today: with `source = "harmonic"` it sets the source to zero but does not change the time derivatives at the start, so the start breaks the gauge condition. That would have to be built first; it is a proposal, not part of this plan.

**8. Criteria** (`tools/judge.py`, tested on made-up data by `test_judge.py`).

| | Criterion |
|---|---|
| the row's own, unchanged | a stable run on every grid: finite values to 50M |
| quiet | the gauge constraint within 5M of the hole, mean over 40M to 50M, at most twice the mean over 10M to 20M |
| better on the finer grid | its late mean is smaller on the fine grid |
| still the same hole | the horizon's mass within 1 % of 1 from 10M on |

For each gauge:
- **Ours alone:** all six moving runs meet all four.
- **Alike:** a moving hole stops on the *finer* grid while the hole at rest does not. That is our pattern.
- **Not resolved:** one stops on the coarse grid only.
- **Unclear:** all reach 50M, but one of the other three is missed.

*Not concluded:* that the moving grid, the gauge or the method is what makes the difference. Three things differ at once.

**9. Stopping rules, time, prediction.** The gate. After the coarse runs: if both moving holes of speed 0.1 stop, the fine runs at 0.1 and at rest are made and the others dropped. A run stops itself if the metric exceeds 1000, and after six hours. No criterion moves after the first run. If an input is refused, the input is corrected and the correction noted here; that is not a result.
*Time and memory:* measured for the hole at rest with spin on 12 threads: 2.5 s per M (7³ points, five shells) and 8.8 s (9³). Here there are six shells, and a moving grid, horizon searches and the control come on top; for those a factor 5 to 10 is a *guess*. That gives **2.5 to 5 core-hours a coarse run and 9 to 18 a fine one, about 90 to 180 for all 16**, below 10 GB. The first coarse run measures it; above 200 core-hours in all, the list is cut to the damped gauge. Machine: the one with the image, 12 threads or more, no graphics card.
*Prediction:* ours alone in the damped gauge (70 %), in the harmonic gauge (45 %).
