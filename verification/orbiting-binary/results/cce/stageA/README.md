# CCE gate, stage A: PASSED (21 December 2026)

Run `verification/orbiting-binary/runs/binary_r1_cce_long.toml` (R1 binary at M/32, to t = 320, worldtubes r = 30 and 50) on the
RTX 4090 (5278 s, program of feat/cce-gate 9df6c09), then `roemer cce` from t = 0 with the defaults of 33814b5 at both
worldtubes. Judged with `benchmarks/tools/cce_gate_b.py` against SXS:BBH_ExtCCE:0001 (Lev5, R = 292) by the criterion of
`context_ai_assisted_development/08_documentation/plan_cce_gate.md` section 14, committed (9df6c09) before this run.
Full window [-50, +80] M about the |h22| peak: not provisional.

| Test | r = 30 | r = 50 | Mark | Result |
|---|---|---|---|---|
| G1 (2,2) strain rebuilt from the news, mismatch | 6.5e-4 | 2.0e-4 | ≤ 1.0e-2 | pass |
| G1 (2,2) news, mismatch | 8.9e-5 | 1.4e-4 | ≤ 1.0e-2 | pass |
| G2 r = 30 against r = 50 | strain 2.1e-4, news 1.1e-4 | | below the smaller mismatch or ≤ 1.8e-3 | pass |
| G3 ringdown over [+10, +40] M: ω | +0.01 % | −0.22 % | within 2 % | pass |
| G3 ringdown: γ | −4.8 % | −3.8 % | within 10 % | pass |
| G4 memory growth across the window, ours ÷ reference | 0.93 | 0.97 | in [0.8, 1.2] | pass |

Reported, not judged (section 14): the late constant level of the raw strain, set by the BMS frame, which this CCE does not fix.
Caveat (section 7): option (B), comparing strains rebuilt from the news, was chosen after the first, provisional
comparison had been seen; this run's full window and the memory test were blind.
