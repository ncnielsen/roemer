# The judged runs of Roemer's quiet scheme (SCALAR_LISTS.md, 10.4)
Written 2 January 2027, before the first of them.
- **Runs:** `judged_a0A_hH.toml`, spins 0, 0.5, 0.6 and 0.7 at 0.1 and 1/15. The settings are those of the earlier runs of this check (`a_tilde`, `a_hat` and `shift_term` are the defaults now); `scalar_scheme = "upwind"` takes the place of `switch_off`. They end at 102.4, so that t = 100 lies between two outputs, and the value there is read between them in a straight line.
- **Criteria:** those of 10.4, unchanged: within 0.3 % at t = 100 in all eight.
- **Where:** an AMD RX 9070 XT, program cfccdabe of feat/scalar-quiet-inside-0.20, before the full tests of that branch. If those tests find a fault that touches these runs, the runs do not count.
- **First** a short run without spin to 8M on the same card beside the processor's numbers (φ/λ 0.589 at 4M, 1.149 at 8M): it is the first time a real card runs this scheme, and it is not judged.

## Results so far (2 January 2027, 21:00): all eight are read
φ/λ on the horizon at t = 100M beside the exact value; 0.3 % is allowed.

| Spin | Spacing | Error | | Card |
|---|---|---|---|---|
| 0 | 0.1 | +0.13 % | met | RX 9070 XT |
| 0.5 | 0.1 | +0.13 % | met | RX 9070 XT |
| 0.7 | 0.1 | −0.47 % | **missed** | RX 9070 XT |
| 0.6 | 0.1 | −0.084 % | met | rented RTX 5080 |
| 0 | 1/15 | +0.069 % | met | rented RTX 5080 |
| 0.5 | 1/15 | +0.060 % | met | rented RTX 5080 |
| 0.6 | 1/15 | +0.051 % | met | rented RTX 4090 |
| 0.7 | 1/15 | +0.068 % | met | rented RTX 4090 to t = 80, from its saved state on the RTX 4090 computer |

One run has missed, so the eight together have missed: the check stays failed. The full tests of the branch passed. At 0.7 the error falls from 0.47 to 0.068 % between the two grids. **Seven of the eight met the criterion and one missed it: 0.7 on the coarse grid.**
