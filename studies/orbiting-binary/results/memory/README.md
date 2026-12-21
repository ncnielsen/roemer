# Memory validation (0.12): FAILED; the memory output ships as experimental

Judged 2026-12-21 08:05 CET by the marks of `context_ai_assisted_development/08_documentation/plan_memory.md` (committed 568abf3, before
the code), on a new extraction of the stage A record (`binary_r1_cce_long.h5`) with feat/memory bddae49, both worldtubes,
window [-50, +80] M about the (2,2) news peak, modes l <= 8, reference SXS:BBH_ExtCCE:0001 Lev5 R0292
(`benchmarks/tools/memory_gate.py`).

| Mark | r = 30 | r = 50 | Mark |
|---|---|---|---|
| M0 own strain against own news | 7.9e-6 pass | 1.8e-6 pass | <= 1 % |
| M1 energy-flux balance law | 17.3 % FAIL | 4.1 % pass | <= 5 % |
| M2 energy-flux memory against SXS | 0.994 pass | 0.9498 FAIL | [0.95, 1.05] |
| G4 memory growth against SXS | 0.89 pass | 0.98 pass | [0.8, 1.2] |

Neither worldtube passes all marks, so 0.12 makes no validated memory claim. Reported (not judged): with l <= 4,
M1 18.6 % / 8.3 % and M2 1.012 / 0.995; at r = 50 the l = 7, 8 news is noisy and lowers J_E (0.0615 at l <= 6,
0.0589 at l <= 8). Known, unexplained: a slow drift of the even-l, m = 0 modes, ten times larger at r = 30 than at r = 50,
which no known-answer test shows; it points at the Cauchy data on the r = 30 sphere (not shown).

What was fixed on the way (each with a test that fails before): h and the news at scri now agree to 1e-8 (M0 went from
10 % to 8e-6); a sign error in the second angular derivatives at constant Bondi radius; the last step's rounding sliver.
The CCE gate, re-judged on these new outputs, still passes (G1-G4, `cce_gate_recheck.json`).

Decision (main session, under the Author's pre-acceptance for 0.12, the same handling as superradiance): the memory output
(`roemer cce` series `memory`, `roemer cce memory`) ships as EXPERIMENTAL, not validated, with this result linked.
Next steps, not in 0.12: find the m = 0 drift (Cauchy data on the r = 30 sphere), and damp the noisy high-l news.
