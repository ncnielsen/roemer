# The whole coarse run: 29.4 ms after the merger (t = 9800)

Run ended by itself on 20 December 2026 (program 12d0e6d, p_cut = 0.4), judged with `tools/gate_check.py --t-end 9800`.
Table in `gate.md`, plots `g1` to `g5`. The marks are those fixed before the run.

| Criterion | Found | Required | Result |
|---|---|---|---|
| G1 stable | to 29.4 ms after the merger, no horizon in 103 searches, constraint error falling by 2 % over the last half | no failure, no horizon, bounded | pass |
| G2 merger | 18.85 ms after 6.8 orbits | 17.6 ± 0.5 ms, 5-6 orbits | **FAILED** |
| G3 f2 | 2.828 kHz over 28.3 ms | 2.84 ± 0.10 kHz | pass |
| G4 magnetic energy | ×2.8 within 3 ms; 1.2 × 10⁴⁹ erg at 4 ms; still growing to 15 ms (3.9 × 10⁴⁹ erg, the paper about 10⁵¹) | at least ×4; 0.7-6 × 10⁵⁰ erg; growing | **FAILED** |
| G5 neutrinos | 3.5 × 10⁵³ erg/s at 10 ms, 2.25 × 10⁵³ at 25 ms, the species in the paper's order | 3-4 and 2.5 × 10⁵³, ×/÷ 2; that order | pass |

So three of five pass on the whole run, as on the 15 ms window; G5 is now complete. The rerun with p_cut = 0.04
(`runs/bns_apr_0000_coarse_pcut004.toml`) started on 20 December and tests G2 and G4 again.
