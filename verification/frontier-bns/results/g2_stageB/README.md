# Frontier merger, G2 stage B: the coarse grid explains most of the late merger; G2 still fails, narrowly

Run: `runs/bns_apr_0000_g2_b1.toml` to t = 2585.6 on our RTX 4090, continued as B2 to t = 3900 on a rented H100 (branch
`frontier/g2-stage-b`), finest spacing 0.2 (295 m), no magnetic field, no M1, build 19573f8. At t = 2400 B1 gives stage A's
separation to the last digit. Read and judged by the rule of `docs/plan_finer_g2.md` ("How B2 is read"), committed before the
merger; tool `tools/merger_time_short.py`.

| | coarse, 369 m (first run / rerun) | finer, 295 m | mark |
|---|---|---|---|
| merger time, the rule's measure (sphere r = 100) | 18.95 / 19.02 ms | **18.03 ± 0.05 ms** | 17.6 ± 0.5 ms: inside |
| orbits before it (tracks, the gate's G2b) | 6.87 / 6.86 | **6.65** | below 6.5: missed |
| estimate at the paper's 177 m, assumed order 2 to 3 | | 16.9 to 17.3 ms | 17.6 ± 0.5 ms: straddles the lower edge (17.1) |

**Verdict: G2 stays failed.** The merger time alone would pass; the number of orbits misses its mark by 0.15, and the
estimate at the paper's grid is not clearly inside.

**What is learned.** Refining from 369 m to 295 m moves the merger about 1 ms earlier. The stars' tracks say the same without
any wave: a separation of 15 is reached 208 and 234 M (1.0 and 1.2 ms) earlier, one of 10 206 and 233 M earlier. The late
merger of the coarse runs is mostly the coarse grid.

**How sure is the time.** The calibration's ± 0.05 ms is too small: the same measure on the sphere r = 150 gives 17.77 ms (and
6.44 orbits, which would pass). On the first coarse run the two spheres differ by 0.15 ms, on the rerun by 0.01 ms. A fair
range is 17.8 to 18.05 ms; the rule named r = 100, so that one counts.

**The prediction** (17.7 ± 0.1 ms) was wrong on the rule's measure: it took the coarse runs' time from separation 18.4 to the
gate tool's merger (148 and 164 M); the finer run took 217 M by the rule's measure. Part of that is the measure, which lies
19 and 25 M later than the gate tool's on the coarse runs.

Not settled by this: the grid's order (two grids cannot give it), and whether 223 m or 177 m would pass. The finer run had
neither the magnetic field nor M1, the coarse ones had both; at t = 2400 that moved the separation by 0.09.

Cost: B2 15 769 s (4 h 23 min) for 1314 M, 12.0 s per M; the rental 5 h 12 min, $22.74 (limit $25, raised from $20 by the Author),
about 45 min of it spent on uploads that failed or were slow. Data: `~/fr_xfer/b2out/` and `~/fr_xfer/g2A/` on the laptop.
