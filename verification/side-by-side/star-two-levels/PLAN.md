# The star at rest on two levels beside GR-Athena++: plan and rules, before any run

26 December 2026 (decisions D121, D125). The question comes from `verification/star-balance/fourth-order-metric` on branch `plan/metric-fourth-order-0.16`, case `rest`.

## 1. Question
With the metric carried to the fluid from the grid points (the way that 0.17 gets), Roemer's star at rest keeps its central density much better, but what is left **does not fall between the two finest grids**: with WENO-Z −0.9 %, +0.4 %, +0.6 % at spacings 1.0, 0.75, 0.5. With today's way it falls: −15 %, −8.9 %, −3.9 %.
**Does the drift of another code fall there?**

## 2. Runs
GR-Athena++ f534ca0f, on the processor, one star (Γ = 2, K = 100, ρ_c = 1.28·10⁻³), spacetime evolving, to t = 50. Coarse first. Two levels, the fine one holds the star.

| | Its set-up **ours** (`build_match`) | Its **own** (`build_cx`) |
|---|---|---|
| reconstruction | MC, and WENO-Z | WENO-Z |
| fluxes | HLLE | LLF |
| dissipation | 0.1 | 0.5 |
| floor | 10⁻¹⁰, with ours' treatment of thin gas as near as its settings allow | 10⁻¹³ |

as in `../star-at-rest` (rows matched and own). Each at 1.0, 0.75, 0.5, and **0.375**, which Roemer is running now for information. Twelve runs.

| Finest spacing | Outer edge, theirs | Fine box, theirs | Outer edge, ours | Fine box, ours |
|---|---|---|---|---|
| 1.0 | 24 | 12 | 24 | 14 |
| 0.75 | 24 | 12 | 21 | 12 |
| 0.5 | 24 | 12 | 22 | 11 |
| 0.375 | 24 | 12 | as its run | as its run |

Its grid is made of blocks, so its fine box ends where a block ends. If it refuses the small blocks that 1.0 needs, that spacing gets an edge at 32 and a fine box to 16, and that is said.
**What stays different:** the edges above; ours has WENO-Z with HLLC and a limiter for positive density, theirs with HLLE; ours takes on the coarse level a step twice as long, theirs the small one everywhere; its own way of carrying the metric to the cells, and its own start data from the same equations.

## 3. What is measured
As in the test it repeats: ρ at the centre, the mean of the cells round it, over its first value, minus one. **Drift** = its mean from t = 25 to 50; oscillation = the standard deviation there. Read every 0.75. The rest mass beside it, from the code's own record.

## 4. Rules
**The drift falls** if at 0.5 it is at most two thirds of that at 0.75 in size (first order; the fluid is of second order, for which it would be 0.44). If it has changed its sign between them or is below 10⁻³ at both, the pair 0.5 and 0.375 is read instead.
It is read for each of the three set-ups; the row *WENO-Z, ours* answers the question, the others stand beside it.

| Theirs (WENO-Z, our settings) | Its own settings | It means |
|---|---|---|
| falls | falls | what is left in ours is ours. The two are then compared by place and time: the star's profile at t = 0 to 50 |
| does not fall | does not fall | both codes keep a rest on these grids; it does not count against the new way |
| does not fall | falls | a setting makes it, one that ours shares; which one needs a plan of its own |
| falls | does not fall | no conclusion without a further run |

Also said: whose drift is smaller at the same spacing.

## 5. Predictions
Theirs falls in all three set-ups, at about second order, and at 0.5 lies between ours today and ours with the new way. Known before: on one level of 0.5 with an edge at 24 its central density falls by 12 % to t = 1000 (C1); its value up to t = 50 there was recorded but not looked at for this.

## 5b. Changes after the trial of a few steps, before any run (26 December, 12:40)
- **On two levels the code does not work with 3 ghost layers:** the matched build stops at the start or ends with a memory error (tried with 3 and with 4 coarse ghost layers). One level, as in `../star-at-rest`, is not touched by this. **So all twelve runs use its own build with 4 layers** (`build_cx`): its derivatives are of 6th order and its dissipation of 8th difference in the rows *ours* too. All other settings of those rows stay as in the table. The gravity of *theirs, our settings* is thus more accurate than ours.
- **Spacing 1.0** gets the edge at 32 and the fine box to 16: with blocks of 6 cells the code found no valid state at the start.

## 6. Order and stopping
After the Toolkit runs, beside the building of SpECTRE; 8 threads, lowest priority; an hour or two in all, an estimate. A trial of a few steps shows whether each grid is accepted; its numbers are not used. Each run once. A run that stops with an error is reported.
