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

---

## 7. Results, 26 December 2026
Twelve runs, each once, each to t = 50 without an error. `tools/judge.py`, its words in `results/judge.txt`.

**Drift of the central density in per cent, mean over t = 25 to 50** (ours: `verification/star-balance/fourth-order-metric`, branch `plan/metric-fourth-order-0.16`)

| Spacing | Theirs, WENO-Z, our settings | Theirs, own settings | Ours, WENO-Z, new way | today | Theirs, MC | Ours, MC, new way | today |
|---|---|---|---|---|---|---|---|
| 1.0 | +0.36 | +0.41 | −0.92 | −15 | −3.98 | −4.0 | −16 |
| 0.75 | −0.075 | −0.069 | +0.40 | −8.9 | −1.86 | −0.99 | −9.4 |
| 0.5 | −0.069 | −0.081 | +0.63 | −3.9 | −0.72 | +0.08 | −4.2 |
| 0.375 | −0.055 | −0.069 | +0.83 | −1.8 | −0.44 | +0.50 | −2.0 |

**Verdict by section 4.** WENO-Z with our settings: *does not fall* (0.5 to 0.375, as both are below 10⁻³: 0.79, and two thirds were needed). Its own settings: *does not fall* (0.85). MC: *falls* (0.39, order 2.3).
By the table: **both codes keep a rest on these grids; it does not count against the new way.**

**What the verdict does not say.** The rule asks only whether a drift falls, not how large it is, and that was a gap in it. Theirs stops falling at 0.06 %, below its own oscillation of 0.13 to 0.3 %; ours **grows** to 0.83 %, 9 times theirs at 0.5 and 15 times at 0.375. Whose is smaller at the same spacing: with WENO-Z theirs at all four; with MC about the same at 1.0, ours at 0.75 and 0.5, theirs at 0.375, where ours has passed through zero and grows. **The rest that ours keeps is not the rest that theirs keeps,** and the verdict must not be used to close the question.

**When the two part** (looked at after the verdict; `tools/figure.py`, `results/part.txt`)

![Density at the centre](results/star_two_levels.png)

- **Until t = 14 they agree:** at 0.375 to 0.015 % (WENO-Z) and 0.011 % (MC), at 0.5 to 0.06 %, and closer the finer the grid.
- **At about t = 14 ours steps down** by 0.1 to 0.6 %, the less the finer the grid. Theirs does nothing there.
- **At about t = 28 ours rises** by 1.4 to 1.6 % within ten units of time. Theirs does nothing there. This rise does **not** get smaller with the spacing: the largest difference is 1.3 to 1.5 % on every grid.
- Both come at the same times with both schemes and at all three spacings. So the rest of ours is no slow drift: it is **two events that reach the centre at fixed times**, and the second does not converge.

**What is known of the place: nothing yet.** Only the centre was recorded on our side. No suspect is named (D121).
Differences between the runs that remain: the outer edge (24 against 21 to 22), the box's edge, 6th against 4th order in the spacetime, the coarse level's longer step, HLLC with a limiter against HLLE, the start data.

**Predictions.** Wrong: that theirs falls in all three set-ups. Wrong too: that at 0.5 theirs lies between ours today and ours new; with WENO-Z it is smaller than both.

**Next, a proposal:** both codes once more at 0.75 and 0.5 with the density, lapse and metric along an axis every 0.75 from t = 0 to 40. The place where the two part before t = 14 and before t = 28, followed back in time, gives where each event starts.

## 8. The map, written before its runs, 26 December, 15:30
**Theirs:** `wenoz` at 0.75 and 0.5 once more to t = 40, the files of section 2 with one change: the slice of the spacetime's variables (`geom.z4c`, lapse among them) is written every 0.75 like that of the fluid (`tools/run_map.sh`). The central density has to be that of section 7 to the last digit; else the runs do not count.
**Ours:** the same output on the x axis from the program of `verification/star-balance/fourth-order-metric`, asked of the other session.
**How it is read:** at each output and each x the difference ours minus theirs of (value minus its first value), for ρ, the lapse and χ. An event's *front* at x is the first time at which this exceeds a tenth of its largest size at the centre within the window (first event t = 10 to 20, second 24 to 36). If the fronts on both grids run inwards from one place, within two spacings of the coarse level, **that place is where it starts**; if they are at the centre first, it starts there; if the grids disagree, nothing is said.

## 9. The map read, 26 December, 16:10
Both sides count: theirs repeats its 55 slices to the last bit, ours its central density at all common times. Ours from `verification/star-balance/fourth-order-metric/results/axis` (1e684e44), WENO-Z. `tools/fronts.py`, `results/map/fronts.txt`.

![Where and when the two part](results/map/star_map.png)

**By the letter of section 8: not one place.** On both grids the two codes part at **two** places almost at once: at the outer edge (t = 0.75 to 1.5) and at a distance of about 8, where the star ends (t = 0.75 to 2.25). The two events have opposite signs and run through each other, so the time of the first crossing of a limit cannot tell them apart. Section 8 did not foresee this.

**Read with the sign, added afterwards** (`tools/own.py`, `results/map/own.txt`; on the figure by eye), each has one place, the same on both grids:

1. **The second event, the rise that does not converge, starts at Roemer's outer edge at t = 0.** The time from which χ stays above theirs, 0.5: 1.5 at the edge, 3.75 at 18, 8.25 at 14, 16.5 at 10, 24 at 8, 28.5 at 2, 29.25 at the centre; 0.75 likewise, 27 at the centre. Light from the edge needs 31.4 and 30.3 by the start data. **At a distance of 20 ours changes χ at once, by 60 to 77·10⁻⁴ until t = 40; theirs by at most 0.3·10⁻⁴,** two hundred times less.
2. **The first event, the small step down, starts at the star's surface** and reaches the centre at t = 13 to 14. It gets smaller with the spacing.

- **It has nothing to do with the way the metric reaches the fluid:** at the edge ours with today's way gives the same numbers (16.4 and 8.7·10⁻⁴ at t = 3, both ways). In today's runs it is hidden under the larger drift.
- **So the +0.4, +0.6, +0.8 % that did not fall are, for the most part, the outer edge** at 21 to 22, 2.6 star radii away. How large it is with the edge where real runs have it is not known from this.

**A suspect, now that place and time are known** (D121): what Roemer does at its outer edge with a field that is not flat there. **The test that could prove it wrong,** to be planned by the other session: the same star with the edge at 44 and nothing else changed. If the edge is it, the rise reaches the centre later, at about t = 55 instead of 28, and the drift to t = 50 falls with the spacing. If the rise stays at 28, the suspect is wrong.
This session has read other codes' outer edges and writes nothing of ours there.

## 10. The test of the suspect, 26 December (run and judged by the other session; its rule was committed before)
`plan/metric-fourth-order-0.16`, 65c97949, end of `verification/star-balance/fourth-order-metric/PLAN.md`. The same star with the outer edge at 44:

| | Edge at 21 to 22 | Edge at 44 |
|---|---|---|
| Rise at the centre between t = 24 and 36, spacing 0.75 and 0.5 | 1.800 %, 1.404 % | 0.022 %, 0.041 % |
| When the rise comes | t = 28 | t = 48 to 66, by 1.51 % and 1.33 % |
| Mean drift | +0.40 %, +0.63 % (t = 25 to 50) | −0.90 %, −0.29 % (t = 25 to 48): it falls, order 2.8 |

**The rise is made at the outer edge.** Without it the drift falls with the spacing and is still 4 times GR-Athena++'s at 0.5.

**What this comparison did not show: the edge that a user's star has.** Our side came from an example program (`star_metric`) whose boxes have the plain outgoing-wave condition (Sommerfeld's) alone. A run file has `outer_edge = "interior-rate"` by default. So sections 7 and 9 speak of that example's edge, **not of Roemer's default**. The same star with the default edge runs now; until it is read, nothing here says how the default behaves.

**The default edge, read since** (same file, by the other session): with `"interior-rate"` the rise is gone, but from t = 28 the density falls instead; mean drift over t = 25 to 50 −1.95 % and −0.85 % at 0.75 and 0.5, against −0.91 % and −0.30 % with the edge at 44. **So neither of Roemer's two conditions holds a star at rest with the edge this near.** What GR-Athena++ does there, in words and with the papers: [`../notes/outer-edge.md`](../notes/outer-edge.md).
