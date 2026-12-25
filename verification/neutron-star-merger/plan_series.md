# Plan: the neutron-star merger at three spacings that differ in nothing else (soft check 7)

Written 23 December 2026, before any of these runs. Nothing is run or rented by this plan; the third run needs the Author's word.

## Why
Check 7 failed: merger time 7.92 ms at N = 128 (mark 7.80 ± 0.09), frequency 1309 Hz at N = 64 (mark 1340 ± 20), and the times 8.01, 8.08, 7.92 ms do
not converge. The three runs differed in more than the spacing (7, 8 and 8 levels; coarsest spacing 24, 32, 24; outer boundary 1056, 1024, 1056; the stars'
boxes merged at t = 96, 432 and 426) and came from three builds. **Question: is that the cause, or is it the solver?**

## The series
`runs/series_014_n64.toml`, `_n96.toml`, `_n128.toml`: the clean files of 0.9.1 with t_end = 2808. Finest spacing 0.375, 0.25, 0.1875 (554, 369, 277 m); 7 levels,
outer boundary 1056, common region of half-width 30, star boxes of half-width 10.5; same scheme (WENO-Z, HLLC, limiter), dissipation, gauge (η = 0.25), damping, atmosphere with `keep_density`.
**One build** for all three (a tagged release, noted with its commit in the results), whatever the card.

## Marks (unchanged from `verification/soft-checks/plan_marks.md`, section 7)
| | Mark | Run it needs |
|---|---|---|
| 7a merger time at N = 128 | 7.80 ± 0.09 ms | N = 128 |
| 7b frequency at the merger at N = 64 | 1340 ± 20 Hz | N = 64 |
| 7c peak amplitude | 0.221–0.236, all runs | each |
| 7d the merger time converges | monotonic, and a smaller change from N = 96 to 128 than from 64 to 96 | all three |

The check passes only with all four. The first judgement (failed) stays on record beside this one.

## The measurement, fixed now
`tools/merger_marks.py`: as before (r = 400, fixed-frequency integration, cut-off 0.75 of the initial frequency), except that the record ends at t = 2800 and its last 150 are ramped
to zero. The reason was found on the old runs, **with their answers known**: an abrupt end rings through the whole record, and moving it between t = 2400 and 3500 moved the frequency by
40 to 75 Hz and the time by up to 0.10 ms, as much as the marks allow. With the ramp the old runs' ranges over ends from 2600 to 3500 are at most 0.02 ms and 19 Hz. The ramp was chosen for that range; it moves no
old verdict:

| Old run | time, ms | frequency, Hz | amplitude |
|---|---|---|---|
| N = 64 (0.9) | 8.008 (8.008–8.024) | 1302 (1302–1319) | 0.2307 |
| N = 64, `keep_density` (0.9.3) | 7.984 (7.984–8.002) | 1297 (1297–1314) | 0.2312 |
| N = 96 | 8.065 (8.065–8.085) | 1301 (1301–1320) | 0.2307 |
| N = 128 | 7.918 (7.918–7.924) | 1336 (1336–1341) | 0.2331 |

The judged value is the one at t = 2800; the range is printed beside it. If the range crosses a mark's edge the result is given as "at the mark, not decided by this measurement", which does not pass.

## Cost
Points times steps to t = 2800, with the speeds of the old runs (238 ns per point and step for N = 64 on the RTX 4090, 73 ns for N = 128 on an H100); estimates, except the first time, which is measured. Memory: `roemer check`, after the stars' boxes merge.

| Run | Points at the start | Memory (work arrays pooled) | RTX 4090 | Rented |
|---|---|---|---|---|
| N = 64 | 4.4 M | 11 GB | **4.0 h**: one night | – |
| N = 96 | 14.8 M | 37 GB; on 24 GB levels 1–6 go to the host, about 1000 GB copied per coarse step | about 20 h computing and 8 h copying: 6 nights, or 1.2 days in one go | 48 GB card or larger, about 6 h on an H100 |
| N = 128 | 34.8 M | 87 GB; does not fit 24 GB even with every box on the host | not possible | about 19 h on a card with more than 90 GB; on an 80 GB card levels 1–4 go to the host, about 7 h more |

On the 4090 a night's piece runs from 00:00 to 05:30 at the latest, checkpoint every 15 min, resumed the next night with the same file and program.

## Order, what each run shows, and when to stop
1. **N = 64, own card, one night.** Decides 7b by itself and 7c in part, and shows how far today's program moves the time from 0.9.3's 7.98 ms (same grid). It says nothing about convergence.
   *Prediction:* 7.98 ± 0.03 ms, 1297 ± 15 Hz: **7b fails again**, for the grid is the old one. So the check as a whole will most likely stay failed; the two other runs are for the cause (7a, 7d), not for a pass.
2. **N = 96.** *Prediction, if the set-up was the cause:* earlier than N = 64, about 7.88 ms (third order towards 7.80 with N = 64 at 7.98 gives 7.85, second order 7.88).
   **Stop** if t₉₆ ≥ (t₆₄ + 7.89)/2 (7.94 ms for t₆₄ = 7.98): then no t₁₂₈ can meet 7a and 7d together, since 7d allows a change of at most t₆₄ − t₉₆. If t₉₆ ≥ t₆₄, the set-up was not the cause and the solver or the gauge is suspect: diagnose, do not run N = 128.
3. **N = 128, rented, only if 2 does not stop** and the Author agrees to the cost. *Prediction:* 7.83 ± 0.04 ms; order of the three times 2 to 3.

No run is repeated with other settings. A run that stops with an error is a failure of the check; only a failure of the machine allows a resumption.

## Before the first run
The initial data: `lorene-export` needs the LORENE file `resu.d` of G2_I14vs14_D4R33_45km, which is **not on this machine** (the values for N = 64 are; those for N = 96 and 128 are not).
Each file: `roemer check`, then two coarse steps on the card, against the memory in the table.

## Amendment 1 (23 December 2026, before the first run)
- **The build:** not a tagged release, as 0.14 is not out and 0.13 lacks `ram_expansion`: main at **0f807131** for all three runs. If the later runs need another build, N = 64 is run again with it.
- The machine is free day and night, so N = 64 runs in one go. The two trial steps on the card are left out for N = 64, whose memory and time are known from three earlier runs of the same grid.
- `resu.d` has been fetched again (checksums in the README). N = 64 uses the exported values of 15 December, which the earlier runs used. For N = 96 LORENE has to be built on this machine first.

## Amendment 2 (23 December 2026, before the first run)
- **Memory:** the table above is too small, as `roemer check` undercounted the box the stars' boxes merge into (repaired). Pooled, after the merging at t ≈ 96: N = 64 13.7 GB, N = 96 45.9 GB (**not on the RTX 4090 at all**; a 48 GB card just holds it), N = 128 108.4 GB (a 141 GB card). The times stand, as they scale from runs counted the same way.
- The initial data for N = 96 and 128 are made (`miss/README.md`). Before N = 96 is paid for, the test of the outer levels' spacing (`miss/PLAN.md`, amendment 4) is awaited.
