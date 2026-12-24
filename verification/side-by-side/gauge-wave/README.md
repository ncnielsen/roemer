# Gauge waves in the puncture gauge: the result

24 December 2026. Judged once with `tools/compare.py` by [PLAN.md](PLAN.md) (committed before the runs). Tables: `results/tables.txt`; both codes' series: `results/lapse_range_A*.csv`.

**Passed: all six numbers are inside, and a third code keeps the wave.** Ours: a development build of 0.15, 71238d3d, Z4c (320 commits after the published 0.14.0; the program still reports itself as "0.14.0"). The other: Einstein Toolkit ET_2026_05, `ML_BSSN` (McLachlan 5750c75c), used as released.

Range of the lapse in units of its range at the start, at 200 points; allowed difference 0.01:

| A | t | ours | theirs | difference | at 50 / 100 points | order |
|---|---|---|---|---|---|---|
| 0.01 | 14 | 1.38136 | 1.38136 | 8.5·10⁻⁹ | 1.6·10⁻⁶ / 9.9·10⁻⁸ | 4.0, 3.5 |
| 0.01 | 50 | 1.39289 | 1.39289 | 1.1·10⁻⁶ | 3.5·10⁻⁴ / 1.6·10⁻⁵ | 4.5, 3.9 |
| 0.01 | 100 | 1.10638 | 1.10640 | 2.1·10⁻⁵ | 6.1·10⁻³ / 3.4·10⁻⁴ | 4.2, 4.0 |
| 0.1 | 14 | 1.38002 | 1.38002 | 2.0·10⁻⁶ | 4.1·10⁻⁴ / 3.3·10⁻⁵ | 3.7, 4.1 |
| 0.1 | 30 | 1.08711 | 1.08716 | 5.3·10⁻⁵ | 1.5·10⁻² / 8.4·10⁻⁴ | 4.2, 4.0 |
| 0.1 | 60 | 1.26280 | 1.26424 | 1.4·10⁻³ | 1.5·10⁻¹ / 1.9·10⁻² | 2.9, 3.7 |

The difference between the codes falls at about the fourth order, as it must if both solve the same equations. (The order was not a mark.)

**What it means.** The lapse of the gauge wave does not fade by t = 14 in this gauge: two codes and our independent solution of the slicing say so. The figure of the paper shows it gone. Row 3 of the ten checks stays *failed* by its mark as fixed; this supports that the mark asked for the wrong thing.

**What it does not show.**
- Why the paper's figure looks as it does.
- Blindness: that our wave is kept was known, and a trial to t = 2 had been seen (part 8 of the plan).
- That the codes' errors are independent. Both use centred differences of fourth order and the same dissipation, so part of the error is common, and the agreement at small amplitude is closer than either code is to the exact answer.
- The collapse of the larger wave at T ≈ 126 to 135 (rows 4 and 6): these runs end at t = 60.
- Anything on the metric, the shift or the constraints: only the lapse was compared.

**Prediction** (all six inside, wave kept): right.
