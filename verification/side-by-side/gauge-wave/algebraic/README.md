# Imposing the algebraic constraints on the gauge wave: the result

25 December 2026. Question, runs and what counts as an effect: [PLAN.md](PLAN.md), committed before the runs. The table: [results/table.txt](results/table.txt).

**In short, for the Author. No: the wave collapses at the same time.** Setting det γ̃ = 1 and tr Ã = 0 after every step moves the collapse by 0.3 to 1.8 crossings, always earlier; another grid moves it by up to 14. It changes the size of the constraint error, but not how it grows by the measure fixed beforehand. The rows that failed in the ten checks stay failed.

A = 0.1. Collapse: the largest lapse falls below 0.5. H: root mean square of the Hamiltonian constraint, mean over t = 20 to 60.

| | Points | Collapse off / on | H off / on | on/off | Growth rate of H, 60 to 100, off / on |
|---|---|---|---|---|---|
| Z4c | 100 | 160.00 / 158.75 | 3.1 / 5.6 × 10⁻⁵ | 1.79 | 0.046 / 0.043 |
| Z4c | 200 | 146.25 / 146.00 | 2.5 / 4.5 × 10⁻⁶ | 1.78 | 0.082 / 0.085 |
| BSSN | 100 | 144.25 / 142.50 | 4.1 / 1.5 × 10⁻³ | 0.36 | 0.062 / 0.036 |
| BSSN | 200 | 142.50 / 142.00 | 3.5 / 1.8 × 10⁻⁴ | 0.51 | 0.085 / 0.073 |

| Effect, by the plan | Z4c | BSSN |
|---|---|---|
| Collapse | none | none |
| Size of the error | small: 1.8 times **larger** | small: 2 to 2.7 times smaller |
| Growth of the error | none | none: slower at both, but at 200 points by less than the grids differ |
| Lapse to t = 60 | none (9 × 10⁻⁶ against 5 × 10⁻³ between the grids) | none (3 × 10⁻⁵ against 6 × 10⁻³) |

**What it means.** The trace that the other code removes and ours keeps is not why Roemer's wave collapses. The two formulations also agree on the time, 142 to 146 at 200 points. That fits the explanation already given, not proven here: the wave becomes singular near t = 105 to 110 and no grid follows it.

**Seen on the way.** Z4c has about a hundred times less constraint error than BSSN at the same number of points. "Off" repeats the stored runs to t = 60 in all printed digits.

**Not told by this.** Projection after every substep; other amplitudes; φ in place of χ; whether the other code's wave collapses at the same time (its runs end at t = 60).

**After the runs** one line of `judge.py` was mended: it compared runs of different length and stopped. No measure and no limit was changed.
