# Stage S3, first part: one black hole at rest with Einstein's equations on the shell

Plan, written 23 Dec 2026, 18:42 by an AI assistant for the Author, before any code. Decision D75 accepts S2 with its missed mark and orders this part, to start after
release 0.14. Research crate only; the solver is read, not changed. The Author's stop rule is binding: **unstable within 100M on two grids after the two cures below → stop.**
**[guess]** marks an expectation.

## The question

S2 showed that the shell carries a simple wave around a prescribed hole. Does it also carry the hole itself, when the spacetime is evolved? Only at rest. Nothing moves in this part.

## The equations and the gauge

- **Equations:** the solver's own second-order generalized harmonic system with constraint damping (Lindblom et al. 2006, Eq. 18), 20 evolved fields: the metric g_ab and its rate
  Q_ab = ∂_t g_ab. The point-wise function `gh::equations::rhs_point` is called unchanged. γ₀ = 1/M, as in the solver's run files.
- **Gauge:** the stored source H_a = −Γ_a of the exact data, frozen; no damped-wave term. The exact solution then stays as it is, so every change is an error.
- **Data and reference:** Kerr–Schild, mass 1, spin 0 and 0.7 (`gh::data`).
- **Components** stay inertial Cartesian. On the shell, derivatives are taken along the shell's own directions q^a = (R, ξ, η) and turned into Cartesian ones:
  ∂_i u = (∂_i q^a) D_a u and ∂_i∂_j u = (∂_i q^a)(∂_j q^b) D_ab u + (∂_i∂_j q^a) D_a u.
- **Numerics from S2, variant V1, unchanged:** six patches, inner edge 1.3M, cut 2.0M, outer edge 2.55M, ΔR = h, 2M/h cells per 90°, fourth-order centred differences, dissipation 0.3 (on g and Q) on both grids,
  RK4 with 0.25h, 6-point interpolation. Box half-width 5M, exact values at its edge, and S2's sponge towards the exact solution over the outer 1.5M.

## The inner edge

Three ghost layers by five-point extrapolation, for all fields, as in S2. No condition is set. That is right only while every signal leaves the grid there: at 1.3M the slowest crosses inwards at 0.09 of the speed
of light for spin 0.7 (`results/shells/design_numbers.md`) and faster without spin. As the metric is now evolved, this speed is **recomputed from the evolved metric every 1M** and written out. If it changes sign, the run stops and
counts as unstable.

**What is new and dangerous.** In S2 the evolved rate contained the shift, and the equation was safe where the shift exceeds the speed of light. The solver's Q does not contain it. Between the inner edge and the horizon the shift is up to 1.5 times
the radial light speed (spin 0), and the usual differences are then unstable for any time integrator (Calabrese 2004). Hence the two cures, in this order; no others:

| Variant | What |
|---|---|
| W1, the starting design | **the solver's shift term**, along the shell's directions: (β^a)² δ⁶_a g/(12 Δ_a²) added to ∂_t Q |
| W2, only if W1 fails | **one change of variable**: evolve P = Q − β^i ∂_i g, the kind of variable S2 used. Q and ∂_iQ are rebuilt at each point so that the terms ββ∂∂g cancel exactly; no shift term |

W0, neither cure, is run once as an illustration. It decides nothing.

## Tests and marks

Grids M/12, M/16, M/20, and M/24 for the shell alone: all have at least 12 cells per mass. M/8 is not used. **Cheapest first; a test starts only when the one before has passed.**

| | Test | Mark |
|---|---|---|
| E0 | One dimension: the shifted wave equation (shift 1.05 to 2, light speed 1), shift term, extrapolated ghosts at an outflow edge, dissipation 0.3; growth per step from the scheme's matrix, 64 to 256 points | growth ≤ 1.0001 per step |
| E1 | right-hand side of the exact data on the shell and on the box, spin 0 and 0.7, away from the inner edge | falls at order ≥ 3.5 |
| E2 | shell alone, exact values at its outer ghosts, spin 0, 100M | stable; order ≥ 3 |
| E3 | the same, spin 0.7 | stable; order ≥ 3 |
| E4 | E3 with a kick: random noise of size 10⁻⁶ on g and Q at the start, M/12 and M/16 | the difference from the run without a kick is no larger in 80–100M than in 30–50M |
| E5 | control: E3 with the inner edge at 3.0M, where signals enter, M/12 and M/16 | must fail "stable" or E4's mark |
| E6 | shell and box, spin 0.7, 100M; at M/12 also spin 0 and the kick | stable; order ≥ 3 |
| E7 | only if E6 passes: E6 on M/12 to 500M | reported, no mark: growth rate, drift of the constraint |

**Measures.** *Metric error*: root mean square of the error of all g_ab over the volume from the horizon region outwards, sponge left out. *Constraint*: the same of C_a = H_a + Γ_a. The volume has a
smooth weight, from 0 at radius 1.7M to 1 at 2.1M: S2 counted whole points at the horizon, which changes the measure by up to a few per cent from grid to grid (`tools/shell_measure.py`).
*Stable*: finite to 100M, and for both measures the maximum over 80–100M at most twice the one over 30–50M. *Order*: from the root mean square over 50–100M, both measures, by least squares over all grids run
**and** between the coarsest and the finest, each ≥ 3.

*Odd grids are named* (added before any code, at the coordinator's request). For every test and both measures the report gives, beside the order, how far each grid lies from the fitted line, as a factor (measured error over the
line's value), and names the grid with the largest departure. If that factor is above 1.25 or below 0.8, the verdict says so in its first lines and gives the order without that grid too. This is reported and moves no mark:
the mark is judged with all grids.

**What is different from S2's marks, and why.** (1) The kick, because in S2 a steady error hid a growing one for 400M. (2) Orders between neighbouring grids are reported, not marked: M/16 and M/20 are so close that an uneven 20 %
in one error changes such an order by 0.8. This was decided after S2's miss at just such a pair, and S2's miss is not touched by it.

## Stopping rules

- **H1.** E0 or E1 fails after errors in the code are excluded: stop and report; no long runs.
- **H2.** W1 unstable within 100M on two grids in E2 or E3 (or fails E4): W2 takes its place from E0. W2 unstable the same way: **stop. S3 ends.** No third cure, no other dissipation, γ₀ or edge radius.
- **H3.** The same for E6, if W2 has not been used yet; if both have failed: stop.
- **H4.** Stable but an order between 2.5 and 3: no further rounds, the Author decides. Below 2.5: failed.
- **H5.** E5 does not fail: the tests cannot tell good from bad; no verdict until that is understood.
- **H6.** A run is ended early when an error exceeds 1, or a value is not finite, or signals enter at the inner edge.
- If all marks are met: report, and wait. The moving hole (0.1, 0.3, 0.5) gets its own plan.

## Runs and cost

**Measured:** the solver's point-wise equations take about 2 µs per point on one thread of the loaded laptop. **[guess]** With derivatives and the change of directions: 5 µs. Four evaluations per step, 400 M/h steps to 100M.

| Runs | Points, M/12, 16, 20, 24 | Thread-hours per run | Where |
|---|---|---|---|
| E0, E1 | – | minutes | laptop |
| E2, E3 (shell alone) | 55 000, 129 000, 250 000, 429 000 | 1.5, 5, 11, 23 | M/12 on the laptop (about 45 min on 2 threads); the rest on the 32-thread machine |
| E4, E5 | as above, M/12 and M/16 | 13 in all | the 32-thread machine |
| E6 | 0.9, 2.1, 4.1 million (half the box, by mirror symmetry) | 25, 79, 192 | the 32-thread machine |
| E7 | M/12 | 125 | the 32-thread machine |

Shell alone, E2 to E5: about 95 thread-hours, some 3 h of the whole 32-thread machine. E6 with its two extra M/12 runs: about 350, some 11 h: one night. E7: 4 h. If W2 is needed, what it repeats is added. All assume perfect use of the threads, so more is likely.
No graphics card, no rental. The code (one new module in this crate, a runner, tests): about 1 to 2 hours of the assistant's own time with its builds **[guess]**.

## Predictions, before any code [guess]

| | Prediction |
|---|---|
| E0 | W1 passes: 80 % |
| E1 | passes: 95 %; order near 4 |
| E2 | W1 stable: 50 %. If it fails, it blows up within 30M, sooner on finer grids, starting between the inner edge and the horizon |
| E3 | as E2 with the same variant: 85 % |
| W2, if W1 fails | stable in E2 and E3: 70 %, because its leading part is then S2's equation |
| E4 | passes, given E3: 80 % |
| E5 | fails, as it should: 95 % |
| E6 | stable, given E3 and E4: 80 %; order 3.3 to 4 |
| E7 | the constraint drifts slowly upwards, as in the solver's own runs with spin 0.7 |
| All marks met, with W1 or W2 | 55 % |

## What a pass would not show

A moving hole; contraction by motion; whether the edge still lets every signal out when the hole is disturbed; other gauges; waves leaving the grid; two holes; a graphics card. The sponge and the exact values at the box's edge help the run, and a
real problem has neither.

## Added 24 Dec 2026, before E5 and E6: where the plan stands, how it is read, and M/24 added to E6

**E3: missed on four grids, met on six.** Order 2.67 from the coarsest to the finest of the plan's four grids; 3.32 with M/28 and M/32 added by the Author's decision ([`decision_s3_e3.md`](decision_s3_e3.md)). The same decision starts E5 and then E6, although E3 has not passed by the letter of this plan.

`results/shells_s3/run_C.sh` runs them with the code that ran E3 (commit d6fbf85e; M/28 and M/32 ran from 833c461d, which differs from it only in result files, the judge and a start script, not in the solver or the program). Where the plan can be read in two ways, the script takes the stricter:

| The plan says | Read as |
|---|---|
| E5 "must fail", on M/12 and M/16 | it must fail on **both** grids; if one of them holds, rule H5 applies and E6 does not start |
| E6 "at M/12 also spin 0 and the kick" | the kick with spin 0.7 (its unkicked half is E6 on M/12) under E4's mark; spin 0 without a kick, on M/12 only, so it can be judged for stability but not for order |
| E6 unstable | the script stops at the first grid that is not stable: E6 is then missed. Rule H3 (on to W2) asks for two such grids, so running a second one is a decision of its own |

**A weakness of E6's order mark, seen only now.** Its grids are M/12, 16 and 20. On just these three, E3's metric error gives 4.31 by least squares and 4.51 from end to end: it would have met the mark that it missed on four. M/12 and M/20 are both of the low kind.
So a pass of E6 on these grids says little about an unevenness like E3's. A run on M/24 removes the weakness.

**Decision of the Author, 24 December 2026, 10:00, before any result of E5 or E6: E6 also runs on M/24, and the longer time is accepted.** E6's mark is now: stable on M/12, 16, 20 and 24; both measures of order at least 3 by least squares over the four grids **and** between M/12 and M/24. Nothing else changes. This makes the mark harder: these are the four grids on which E3 missed.

**Predictions, before the runs [guess].** E5 fails on both grids: 80 %; on at least one: 90 %. E6 with spin 0.7 stable on all four grids: 75 %; with spin 0 on M/12: 90 %; the kick fades, given a stable run: 85 %. Metric error on M/12 between 0.7 and 3×10⁻⁵ (E3's, thinned by the larger volume). If the odd/even pattern lives on, the order from M/16 to M/20 is far above 4 and from M/12 to M/16 far below 3. On M/24 the metric error is 0.1 to 0.2 times that on M/12 (E3: 0.16), so between 0.7 and 6×10⁻⁶, and larger than on M/20 if the pattern lives on. With E3's pattern unchanged the order from end to end would be 2.7 again, a miss; E6 passes only if the distant boundary weakens the pattern. All marks of E6 met on four grids: 40 % (50 % was the guess for three).

**Cost, scaled** from E3's times on the 32-thread machine and from 1M of E3 and E6 on M/12 on the laptop, where E6 takes 19 times E3's processor time:

| Run | Hours on 16 threads | Memory |
|---|---|---|
| E5, M/12 and M/16, side by side | 0.7 to 1 | under 1 GB together |
| E6 on M/12 with its kicked twin, beside E6 with spin 0 | 2.3 to 3.5 | 2.2 GB and 1.1 GB |
| E6, M/16 | 3.6 to 5.5 | 2.4 GB |
| E6, M/20 | 9 to 13 | 4.6 GB |
| E6, M/24 | 18 to 27 | 8 GB |

About 34 to 50 hours in all; fewer if the last three, which run alone, get all 32 threads. That is more than the 10 to 13 hours written in the decision paper.
