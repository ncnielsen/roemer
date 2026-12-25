# Gauge waves in the puncture gauge: ours beside the Einstein Toolkit

Written and committed on 24 December 2026, before the runs it judges. Rows 8 and 9 of `plan_papers_own_codes.md`, by D93 and D96.

**1. Question.** Cao & Hilditch 2012 (Fig. 8) show the gauge wave gone by t = 14 in the puncture gauge. Ours keeps it, so did an independent solution of the slicing and one other code. Does a third code keep it too? And does it give our numbers?

**2. The other code.** Einstein Toolkit, release ET_2026_05, thorns `McLachlan/ML_BSSN` (GPL 2) and `Exact`, on one level of Carpet. Changed: settings only. Another group's equations (BSSN), start data and driver; nothing in common with ours but the method of finite differences of fourth order.

**3. The problem.** The gauge wave of amplitude A = 0.01 and 0.1, one wavelength, x from −0.5 to 0.5, periodic. Gauge: ∂ₜα = −2αK and ∂ₜβⁱ = Γ̃ⁱ − 2βⁱ, both with advection.

**4. Runs.** 50, 100 and 200 points; Courant factor 0.25; dissipation 0.02 with the sixth derivative in both; to t = 100 (A = 0.01) and t = 60 (A = 0.1). The larger wave most likely becomes singular near t = 105, so its run ends well before.

**5. Differences in set-up.** Ours: Z4c with κ₁ = 0.02, points across: ours one row, theirs five periodic ones. Theirs: BSSN, no damping. In the exact solution these make no difference; at finite spacing they do.

**6. What is compared.** The range of the lapse, largest less smallest value over the grid, at whole crossing times. The slicing does not depend on the shift, so this number is free of the coordinates in x.

**7. Marks**, at 200 points and t = 14, 50, 100 (A = 0.01) and t = 14, 30, 60 (A = 0.1):
- **the same numbers**: difference at most 1 % of the range at the start. Our own check against the independent solution allows 2 %; two codes against each other get half. A difference beyond it but below the two codes' own errors (from 100 and 200 points, order four) is "not resolved".
- **the wave is kept**: at t = 14 both ranges are at least half of the one at the start. *Then a third code disagrees with the figure.* This says nothing on why the paper's run lost it.

**8. What was seen before.** A trial with 50 points and A = 0.1 to t = 2: the range 0.13345 in both, five digits equal. That our wave is still there at t = 14 is known. So this is a comparison, **not a blind test**.

**9. Prediction.** All six numbers inside, the wave kept (95 %).
