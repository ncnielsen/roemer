# For the Author's decision: the shell with Einstein's equations, spin 0.7, misses its order mark (24 Dec 2026)

**E3 missed: order 2.67 between the coarsest and the finest grid, asked 3.** It is stable on all four grids for 100M, and the kick dies away. The metric error falls unevenly: 1.00×10⁻⁴, 9.25×10⁻⁵, 9.98×10⁻⁶, 1.58×10⁻⁵ on M/12, 16, 20, 24. The miss stands whatever is chosen below.

**Shown, from the runs and 21 minutes on the laptop**

1. *The Cartesian grid and the cut play no part.* E3 is the shell alone; its outer ghosts hold exact values.
2. *The joins between the six patches are probably not the cause.* More than 99 % of the squared error is the same all the way round the axis; joins would mainly leave a four-fold pattern (looked at on M/12 and M/16).
3. *The scheme starts out right.* In the first 3M the error falls evenly, at order 4.3. The unevenness grows in between about 5M and 20M; the error then approaches its final value with the same decay time, about 8M, on every grid.
4. *The largest error sits at one kind of place:* exactly two layers from the inner edge on all four grids (at the equator on M/12 and M/16), inside the horizon. It falls evenly, at order 3.7.
5. *A fixed set of points does not cure it.* Outside 1.9M, on the same points, the late error falls at order 1.4 from M/12 to M/16 (RMS: 0.6). So the measure is not to blame.
6. *What is added after 5M differs in shape between M/12 and M/16* and has partly the opposite sign (likeness −0.45, where 1 is the same shape).

**A guess:** small errors made near the inner edge feed slowly fading disturbances of the hole, held in by the exact values at 2.55M. Their parts add on some grids and cancel on others, so M/20 may be good by luck. Point 6 fits this but does not prove it; one single slow disturbance would have had the same shape on both grids.

**A pattern, unexplained:** M/12 and M/20 (an odd number of steps across the shell) are both low, M/16 and M/24 (even) both high. Within each pair the order is 4.5 and 4.4. Two grids a pair prove nothing.

## Options

Costs are for the whole of the 32-thread computer, scaled from E3's measured times. Chances are my estimates.

| | Cost | What it can show | Mark, fixed now | Chance |
|---|---|---|---|---|
| **A. Stop** | 0 h | Nothing more. The page says: stable for a hole at rest with spin 0.7, accuracy not shown to the standard asked. | none | – |
| **B. E3 on two finer grids, M/28 and M/32**, nothing else changed | 3 to 4 h | Whether the error keeps falling at the right order once the unevenness is seen over six grids | Stable on both; both measures of order at least 3 by least squares over all six grids **and** from M/12 to M/32. M/32 then needs a metric error of at most 5.3×10⁻⁶. Fails: stop, as A. | 50 % |
| **C. Go on to shell and box (E6)**, after the control E5 | 10 to 13 h | Whether the design works as it would be used. The exact values are then far away, which may remove the unevenness or not | The plan's own: E5 must fail; E6 stable, both orders at least 3. Fails: stop. | stable 75 %, all marks 40 % |

Prediction for B, before any run: if the odd/even pattern is real, M/28 comes out near 2×10⁻⁶ and M/32 near 4.5×10⁻⁶, so again larger on the finer grid.

**My recommendation: B, and C only if B passes.** B is cheap and answers the question that E3 left open; C on top of an unexplained error could miss in the same way at three times the cost. B is a further round, which rule H4 leaves to the Author. A pass in B would be reported as "missed on four grids, met on six", never as E3 passed.

## Decision

The Author, 24 December 2026: "Yes start B and then C if B favors it". B (M/28 and M/32) runs on iconia after the full tests of 0.15; C (the control E5, then E6) only if B meets both of its marks above. If B misses either: stop, as A.

## Result of B (24 December 2026): E3 missed on four grids, met on six

This is never to be read as "E3 passed". M/28 and M/32 are stable to 100M, and both marks of B are met:

| | mark | metric error | constraint |
|---|---|---|---|
| order, least squares, six grids | at least 3 | 3.97 | 4.31 |
| order, M/12 to M/32 | at least 3 | 3.32 | 4.11 |
| error on M/32 | metric at most 5.3×10⁻⁶ | 3.88×10⁻⁶ | 4.48×10⁻⁶ |

| Metric error | predicted before the run | found |
|---|---|---|
| M/28 | near 2×10⁻⁶ | 2.22×10⁻⁶ |
| M/32 | near 4.5×10⁻⁶ | 3.88×10⁻⁶ |

**The unevenness is confirmed over three pairs of grids and still unexplained.** The error is again larger on the finer grid of the new pair. With an odd number of steps across the shell (M/12, 20, 28) it falls at orders 4.5 and 4.5, with an even number (M/16, 24, 32) at 4.4 and 4.9; the even grids lie about three to four times higher.

**So C starts, by the Author's decision above**, with the plan's own marks: [`run_C.sh`](../results/shells_s3/run_C.sh); points settled and open before the runs in [the plan](plan_shells_s3_rest.md), last section.

**Added by the Author, 24 December 2026, 10:00, before any result of C: E6 also runs on M/24.** Mark: stable on M/12, 16, 20 and 24; both measures of order at least 3 by least squares over the four grids and between M/12 and M/24. Nothing else changes. The reason: on M/12, 16 and 20 alone E3 would have met its mark, so a pass there would have said little.
The longer time, about 34 to 50 hours instead of 10 to 13, is accepted. My guess for all marks of E6: 40 %.
