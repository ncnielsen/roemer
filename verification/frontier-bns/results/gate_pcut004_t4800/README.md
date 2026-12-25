# The rerun with p_cut = 0.04, to 4.75 ms after the merger

`runs/bns_apr_0000_coarse_pcut004.toml`: the coarse binary again, with the initial field's cut-off at 0.04 of the
largest pressure instead of 0.4 (so that the peak field is the paper's stated 3.6 × 10¹⁶ G), and release 0.10.0's code
(git 3acd32a: the mc prolongation where the first run had minmod). Everything else unchanged. Run on 20 December 2026,
judged with `tools/gate_check.py --t-end 4800` against the marks fixed before the first run. Table: `gate.md`.

| | First run (p_cut 0.4), same window | Rerun (p_cut 0.04) | Required | Rerun |
|---|---|---|---|---|
| G1 stable, no horizon | pass | pass | | pass |
| G2 merger | 18.85 ms, 6.8 orbits | 18.89 ms, 6.76 orbits | 17.6 ± 0.5 ms, 5-6 orbits | **FAILED** |
| E_mag at the merger | 3.8 × 10⁴⁸ erg | 1.45 × 10⁴⁹ erg | (paper: about 2.3 × 10⁴⁹ just before) | |
| G4a growth within 3 ms | ×2.8 | ×3.3 | at least ×4 | **FAILED** |
| G4b E_mag at 4 ms | 1.2 × 10⁴⁹ erg | 5.6 × 10⁴⁹ erg | 0.7-6 × 10⁵⁰ erg | **FAILED**, 20 % below the lower end |
| G3 f2, 3.7 ms of data | 2.91 kHz | 2.95 kHz | 2.84 ± 0.10 kHz | not judged: 3.7 ms resolves only 0.27 kHz |
| G5 neutrinos | | peak so far 2.1 × 10⁵³ erg/s | | not in the window |

What it shows:
- **G2 does not depend on the field or the prolongation.** The merger time is the same to 0.04 ms. What remains as causes:
  the coarse grid (369 m) and the initial orbit (6.8 orbits against the paper's 5-6). Not tested.
- **G4 is much closer.** With the paper's peak field the star keeps 4 times as much magnetic energy to the merger and
  reaches 5.6 × 10⁴⁹ erg at 4 ms, 4.7 times the first run's, but still 20 % below the lower end of the accepted range,
  and the growth (×3.3) is below ×4. The paper's own low resolution (223 m) is 1.7 times finer than ours.
- G3 and G5 need the long run; the first run, to 29.4 ms, passed both.
