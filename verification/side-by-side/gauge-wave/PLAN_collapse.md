# Does the other code's gauge wave collapse too?

25 December 2026, committed before the runs. An investigation: no check's verdict moves with it.

**Question.** In the puncture gauge our wave of A = 0.1 loses its lapse everywhere at t ≈ 142 to 160. Neither the algebraic constraints nor φ in place of χ change that (`algebraic/`, `phi/` on `verify/trace-tools-0.16`). Is it our code, or this gauge?

**Runs.** The Einstein Toolkit as in [PLAN.md](PLAN.md) (ET_2026_05, `ML_BSSN`, fourth order, dissipation 0.02), A = 0.1, **100 and 200 points, to t = 200**; only the output differs. Input and judge: `tools/collapse.py`. One thread each.

**The event.** The first output, every 0.25, at which the largest lapse is below 0.5: as for our runs. Ours in BSSN with χ: 144.25 (100 points), **142.50** (200). With φ and the trace taken out, nearest to what the other code does: 141.75 and 141.25.

| Answer | If at 200 points |
|---|---|
| **alike** | the event is within **1.75** of 142.50 (our own change between the two grids) |
| collapses too, not resolved | outside, but by less than the other code's own change from 100 to 200 points |
| collapses too, at another time | outside otherwise |
| **does not collapse** | no event by t = 200. Then our collapse is looked at as a fault of ours |
| not comparable | a value that is not finite comes before the event |

**Seen before:** both codes' lapse to t = 60 (they agree to 0.14 % of the start). Nothing of the other code beyond that.

**Prediction.** Alike (85 %), at 141.25 ± 0.75.

**What "alike" would not show.** Whether the exact solution collapses: both use differences of fourth order on one grid, and both could share the fault. `ten-checks/DIAGNOSIS.md` holds that the exact wave most likely becomes singular near t = 105; then neither code can be right after that.

**Also written, not judged:** γ_xx, γ_yy, the lapse along x every 2, and their ranges. They are for the comparison with Fig. 8 of Cao & Hilditch, which shows γ_yy − 1 at t = 0, 2, 6 and 14 and gets a plan of its own **before anybody looks at γ_yy**.
