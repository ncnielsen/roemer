# Memory validation (0.12): FAILED; the memory output ships as experimental

Judged 2026-12-21 08:05 CET by the marks of `context_ai_assisted_development/08_documentation/plan_memory.md` (committed 827f291, before
the code), on a new extraction of the stage A record (`binary_r1_cce_long.h5`) with feat/memory 41529e5, both worldtubes,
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

## Second judgement (2026-12-21 15:26 CET): PASSED at r = 30; r = 50 misses M2 narrowly

Stated in plan_memory.md before it was run: the second judgement; the only change since the first is the default l_max 24
(the characteristic grid now resolves the whole l <= 16 record; test `deformed_worldtube_radiates_no_news`). Same record
(stage A), same marks, same reference, feat/memory-0.13 cc899c7.

| Mark | r = 30 | r = 50 | Mark |
|---|---|---|---|
| M0 own strain against own news | 0.0000 pass | 0.0000 pass | <= 1 % |
| M1 energy-flux balance law | 4.7 % pass | 3.1 % pass | <= 5 % |
| M2 energy-flux memory against SXS | 0.994 pass | 0.9497 FAIL | [0.95, 1.05] |
| G4 memory growth against SXS | 0.988 pass | 0.983 pass | [0.8, 1.2] |

By the plan (one worldtube passing every mark carries the claim; fixed before the first judgement): memory is VALIDATED
at r = 30 on this grid, with the reduced claim of plan_memory.md (growth of h20 across merger and ringdown; the energy-flux
balance law; the energy-flux memory of SXS:BBH_ExtCCE:0001; BMS frame not fixed; absolute, ordinary and spin memory not
claimed). r = 50 misses M2 by 0.0003: its record carries Cauchy noise at omega ~ 1.1 in every l >= 6 mode (the l <= 8
sum of J_E), and its sphere crosses the level-1 box; a cleaner Cauchy run would be needed there.
The CCE gate re-judged on these outputs still passes (G1-G4; cce_gate_recheck2.json).
Predictions (plan, before the run): r = 30 passes every mark, r = 50 misses M2 (0.94-0.955): both held.
