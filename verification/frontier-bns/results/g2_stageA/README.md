# Frontier merger, G2 stage A: the grid DOES matter (2026-12-21 13:07)

Rule (verification/frontier-bns/docs/plan_finer_g2.md, fixed before the runs; reference changed to a same-build run before stage A):
separation of the stars' tracked centres at t = 2400 (11.8 ms), the finer grid (295 m, `bns_apr_0000_g2_0p20.toml`) against
the coarse grid (`bns_apr_0000_coarse_nofield.toml`), same build 19573f8, same physics (field and M1 off).

| t | 0 | 800 | 1600 | 2000 | 2400 |
|---|---|---|---|---|---|
| coarse | 30.475 | 28.882 | 27.450 | 26.466 | 25.513 |
| finer (295 m) | 30.475 | 28.679 | 26.990 | 25.841 | 24.656 |

Difference at t = 2400: **0.857, the finer grid's stars closer**, far above the 0.15 threshold: by the rule, go on to
stage B. The finer grid's inspiral is faster, in the direction of the paper's earlier merger: the late merger of the
coarse runs (G2 FAILED, 18.89 ms against 17.6 ± 0.5) is at least partly a resolution effect.

Times on the RTX 4090: coarse 11 706 s, finer 28 334 s (11.8 s per unit). Rest-mass budget of the finer run to t = 2400:
tau <= 0 → atmosphere -3.20e-2 (the coarse run: -8.97e-3).

Not planned well (named): the finer run wrote no checkpoint to keep at t = 2400, so stage B can't continue from it and
must start again from t = 0. A stage that may be continued keeps its last checkpoint.

Stage B goes to the Author (paid).
