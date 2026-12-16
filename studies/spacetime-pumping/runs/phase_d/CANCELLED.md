# Phase D's remaining runs: cancelled (16 Dec 2026)

The owner cancelled the pump study's remaining simulations on 16 December 2026, following the independent review of
that day (`context_ai_assisted_development/08_documentation/reviews/fable_review_2026-12-16.md`, "Cancelled: the pump
study's remaining simulations"). Nothing in them can change the verdict: for weak pumps the answer follows from a
theorem (the review's item 2, "The physics"), and the growth at the faster rate is settled as numerical (2.3).

Not to be resumed (both queues paused since 14 Dec):
- GPU queue (`queue_cycles.sh`): `f75_eps1e-2`, `f75_eps3e-2`, `r05x_eps1e-6`, `r05x_eps1e-3`, `k6r05_eps5e-2`,
  `r2g_eps1e-2`, `r05f_eps1e-2` (stopped at a checkpoint), `r05f_eps1e-1`, and their linear partners where missing.
- CPU queue (`queue_rate2_cpu.sh`): `r2c_eps2e-3` (stopped at step 978 of 1309) and `r2c_eps1e-1`.
- Also dropped: rate 2 on finer grids, the larger box for the rate-1.5 runs, more turns.

The results, run files and checkpoints are kept as they are. Both queue scripts now refuse to start.

## 0.10: the run files converted to format 1

In release 0.10 the 124 run files here were converted from format 0 (`key = value`, `<name>.run`) to format 1
(TOML, `<name>.toml`) with roemer 0.9.1's `roemer convert`; every file's configuration was checked identical
before and after (`to_text()` equal), and the `.run` inputs were removed, since 0.10 no longer reads format 0. The
queue scripts name the `.toml` files (they still refuse to start). The copies of the run files inside the result
folders (`results/phase_d/<name>.run`) are kept as they were written; runs from 0.10 on write `<name>.toml` there.
