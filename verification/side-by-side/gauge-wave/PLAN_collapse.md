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

---

# Result, 25 December 2026: **alike**

Judged once ([results/collapse.txt](results/collapse.txt); lapse every 0.25 in `results/collapse_et_100.csv`, `collapse_et_200.csv`). Both runs reached t = 200.

| Largest lapse below 0.5 first at t = | 100 points | 200 points |
|---|---|---|
| **the Einstein Toolkit** | 141.25 | **141.00** |
| ours, BSSN with χ, as the solver has it | 144.25 | **142.50** |
| ours, BSSN with φ and the trace taken out: nearest to what the toolkit does | 141.75 | 141.25 |

**The other code's wave collapses too, 1.5 before ours (1.75 allowed).** With the toolkit's choice of variables in our code, 0.25 remains, one interval of the output. Prediction (alike, 141.25 ± 0.75): held.

**So the collapse is not a fault of our program alone:** two codes written apart do the same with this wave, these equations and this gauge.

**What it does not show**
- That the exact wave collapses, or that either code is right there. Both use differences of fourth order on one grid.
- *Seen, not judged:* in the toolkit the largest violation of the Hamiltonian constraint is **larger on the finer grid**: 0.11 and 0.18 at t = 100, 0.8 and 1.8 at t = 130 (100 and 200 points). A good solution would show the opposite. So before the collapse neither grid follows the exact solution any more.
- Checks 3, 4 and 6 of the ten **stay failed**: they ask whether the wave is right, and it is not.
