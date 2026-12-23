# Plan: dissipation times √χ, a candidate repair for the hole that runs away

Written 23 December 2026, 18:40, before any run. Why: `README.md` (0.5 only inside r = 0.5 runs away, only outside rests) and `LITERATURE.md`.

**The change.** ε is replaced by ε √χ at each point, for all 22 fields (χ = W², so √χ = W; arXiv:2404.01137, Eq. 20; there with other strengths and a ninth-order operator). √χ goes to 0 at the puncture and to 1 far away.
A switch of the diagnostic program (`ROEMER_KO_W=1`, `tools/switch_w.patch` on top of `tools/switches.patch`), no option of the solver yet.

**Runs** (h = 1/8 on the finest level, set-ups as the named runs, processor, 2 threads each):

| run | as | cells per mass | ε | to t | without the change | mark (distance from the start) |
|---|---|---|---|---|---|---|
| W64 | R0 | 6.4 | 0.5 | 40 | 1.775 | **≤ 0.05 at t = 40** |
| W100 | T10a05 | 10 | 0.5 | 100 | 0.225 | **≤ 0.05 at t = 100** |
| W80 | D80 | 8 | 0.1 | 100 | 0.182 | **≤ 0.05 at t = 100** |
| W57 | D57 | 5.7 | 0.1 | 60 | 0.462 | ≤ half of it at t = 60; compared with Z57 |
| Z57 | D57 with ε = 0 | 5.7 | 0 | 60 | – | control: what the coarse grid does by itself |
| W40 | D40 | 4 | 0.1 | 40 | 0.393 | none: predicted **not** to help (more than 0.1 at t = 40; with ε = 0 it is 0.111) |

**The repair passes if W64, W100 and W80 all meet their marks** and none of them stops, and the irreducible mass of the horizon is no further from that of the run without the change than 2 % at the last time both have one. Then an option is built, off by default, with a convergence test.
If one misses: it is not the repair as it stands, and that is reported; no other power of χ is tried without a new plan.

**Known when written:** Rin, Rout, Z64 (ε = 0 at 6.4 cells rests: 0.002), so W64 is not a surprise if it passes; W100 and W80 are the hard ones: with ε = 0.1 the hole at 10 cells still creeps by 0.009 to 0.016.
**What a pass would not show:** that the noise at the edges of the refinement boxes and the gauge wave stay as well damped (√χ is 0.7 at r of about 2 M), or anything about a binary.

**Stopping rule.** One run each; no mark is moved.

(The time in the first line is wrong: the plan was committed at 18:30, before the start at 18:31.)

# Result (23 December 2026, 18:50): PASSED, all three marks

| run | cells, ε | t = 20 | 40 | 60 | 100 | mark | without the change |
|---|---|---|---|---|---|---|---|
| W64 | 6.4, 0.5 | 0.0017 | **0.0064** | | | ≤ 0.05 at 40: met | 1.775 |
| W100 | 10, 0.5 | 0.0002 | 0.0005 | 0.0030 | **0.0142** | ≤ 0.05 at 100: met | 0.225 |
| W80 | 8, 0.1 | 0.0009 | 0.0010 | 0.0007 | **0.0041** | ≤ 0.05 at 100: met | 0.182 |
| W57 | 5.7, 0.1 | 0.0016 | 0.0023 | **0.0067** | | ≤ half of 0.462 at 60: met | 0.462; ε = 0 (Z57): 0.0147 |
| W40 | 4, 0.1 | 0.0040 | **0.071** | | | none; predicted above 0.1: **prediction missed** | 0.393; ε = 0 (Z40): 0.111 |

- No run stopped. Irreducible mass: W64 0.8636 against 0.8699 at t = 40 (0.7 % apart, limit 2 %); W80 1.0679 and 1.0681 at t = 32, W100 1.3366 and 1.3368 at t = 12, the last times with a horizon (it outgrows the small finest box after that).
- With the switch off the program gives the track of R0 to the last bit (to t = 2).
- At 8 cells the hole is now quieter (0.004) than at 10 cells with the plain dissipation of 0.1 (0.009 to 0.016). At 5.7 and 4 cells it moves less than with no dissipation at all.
- **Still moving:** W100's speed at the end is 0.0003 and rising slowly; at 4 cells the hole still starts (0.071 at 40, speed 0.005). The change lowers the drive; it does not remove the instability of a hole that is resolved too coarsely.
  "At least 10 cells per mass" stays.
- Not shown: what it does to the short waves at the boxes' edges, to the gauge wave, to a binary, or to the waves. One place, one grid spacing, one spin direction for three of the runs.
