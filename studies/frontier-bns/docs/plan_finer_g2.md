# Plan: is the late merger (G2) the coarse grid? (by decision D42)

Draft, 20 December 2026, for the Author's decision. Nothing is run or rented until he says so.

## The question and what decides it
G2 failed twice on the coarse grid (369 m): the merger at 18.85 and 18.89 ms against the paper's 17.6 ± 0.5 ms, after
6.8 orbits against 5-6. The magnetic field and the prolongation don't move it (the two runs agree to 0.04 ms). Open:
the grid's spacing, or the initial orbit. The question here is only the first: **does a finer grid move the merger
towards 17.6 ms?**

The merger time is set during the inspiral: a run that merges earlier has its stars closer together long before the
merger. So the stars' separation at a fixed time already answers the question, long before the merger itself.

## The cheapest run that answers it
- Grid: finest spacing 0.2 (295 m), the same layout scaled (about 1.95 times the points, 1.25 times the steps).
- **Without the magnetic field and without M1 neutrinos.** Neither moves the merger: the field's energy is 10⁻⁴ of the
  orbit's binding energy, the rerun showed the field changes nothing, and before the merger the stars are cold.
  Without them the run costs about 40 % less and needs less memory.
- The same FUKA solution, exported again at the new grid's points (on iconia, free).

## Stages and stopping rules (fixed now, before any run)
| Stage | Simulated time | What is read | Rule |
|---|---|---|---|
| A | to t = 2400 (11.8 ms) | the separation of the stars' centres, against the coarse run's 25.42 at the same time | **difference below 0.15: stop.** The grid doesn't move the merger enough to matter (the two coarse runs differ by 0.10, and the paper's 1.25 ms needs much more); the cause is the initial orbit. **Difference above 0.15, smaller separation:** go on to B. |
| B | to the merger + 0.5 ms (about t = 3800) | the merger time from h22 | the two spacings give an estimate of the merger time at the paper's resolution (by the order measured from the two); judged against 17.6 ± 0.5 ms; then stop. |

## Where and what it costs (estimates scaled from the coarse runs, not measured)
- **Stage A on our own RTX 4090: free.** At the start the run needs roughly 22 GB without M1 and the field (the coarse
  file's 11.5 GB × 1.95), so it should fit in 24 GB; `roemer check` confirms before the run. About 8-12 h of card time
  (coarse: 8 s per unit before the merger on the 4090; × 2.44 for the grid, × 0.6 without M1 and the field), so it
  occupies the card for a night.
- **Stage B, only if A says so:** on a rented H100 (the merged boxes don't fit in 24 GB), about 1400 units of time at
  about 12 s each: about 5 h, **about $20-25**, limit $35.
- If the card is needed for other work, stage A can be rented instead: about 3-4 h on an H100, about $15.

Compared with the earlier estimate for the same question (about 16 h, about $70), this is $0 if the answer comes in
stage A, and about $25 if it doesn't.

## Change of reference (2026-12-21 00:27, before stage A ran)
The coarse run's 25.42 came from a different build with the field and M1. Stage A is compared instead with a coarse run of
the same build (19573f8) and the same physics (field and M1 off), run first on our own card. Threshold unchanged (0.15).
The import resets surface cells with tau <= 0 on both grids alike (9 082 and 17 643 cells, in proportion to the points).
