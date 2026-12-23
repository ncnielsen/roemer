# Boson-star head-on, the M/11.5 step again with dissipation 0.5: plan fixed before the run

Written 22 December 2026, before the run and before the single-star check below had given a number. Run file
`head_on_soli_adjusted_m11.toml`; configuration and source as there (Helfer et al., arXiv:2108.11995, "+soli",
d = 22.3 M). It is a step, not the paper's test, whose coarsest resolution is M/22.9.

**A setting is changed after a failure.** The run of 22 December (dissipation not given, so the default 0.1; 65 chain
points) stopped at t = 194, not finite, beginning at the centre of the black hole the stars had formed. Diagnosis:
from t = 120 on, Re φ changed sign from one grid point to the next near the centre, and this grid-scale mode grew
(largest |φ| 0.07 at t = 136, 0.28 at 192), while outside r = 2 the field stayed below 0.0021. The checkpoint of
t = 136 continued with dissipation 0.5 and nothing else changed: the largest |φ| fell to 0.0099 at t = 156 (0.1409 with
0.1), the irreducible mass stayed at 1.4155, H_rms fell from 0.70 to 0.13 (0.1: 0.80). That test covered 20 units and began from the
state of the 0.1 run; it does not show that a run passes t = 194. The new value is therefore **0.5, from t = 0**, and
nothing else differs from the failed run, except that the `horizon` observer now searches (it did not, a fault of the
star tracking, fixed in 0.13).

**Known weakness** (as before): the finest boxes' half-width is 4.0, the star's r₉₉ 3.97.

**Check before the run.** The same star alone and at rest on the same levels (finest 0.125, half-width 4.0) to
t = 120, about the time the stars take to meet, with dissipation 0.5 and, for comparison, 0.1. The boson number must
stay within 1 % of its start with 0.5. If it does not, the head-on does not run with 0.5. A star at rest does not show
what dissipation costs a moving one; mark 2 below is the check of that.

**Marks and reports.**
1. Horizon: found at the merger. Reported: the time it is first found, and m_irr against the ADM mass at t = 0 and
   against 2γM_BS = 1.434 (the paper: 0.99 M).
2. Boson number: within 1 % of its start until t = 110, just before the stars collapse (in the 0.1 run the sum was
   0.01 % below its start then, and meaningless from t = 116, when it included the collapsed centre).
3. E_rad: from the radii 60, 90 and 120, f0 + f1/r, integrated from t = R_ex + 40 M as in the paper. **Reported beside
   the paper's 6.280·10⁻⁴ M (Fig. 6), not judged against it.** If the radii do not give a clean fit, their three
   values are reported instead.
4. The film: Re φ, |φ|, lapse and χ in the orbital plane, every 1.0.

**Stop rules.** S1: a value that is not finite. S2: after t = 130, the largest |φ| in the finest box above 0.07 (its value
when the 0.1 run's growth began) at ten outputs in a row: the mode is back, and 0.5 is not the cure. S3: the boson
number off by more than 1 % before t = 110. S4: a watchdog of 6 h. A stopped run is reported as a failure of this set-up; no further
value of the dissipation is tried without a new plan.

**Where.** The RTX 4090, after 0.13's card tests; about 1.7 h (15.3 s per unit in the 0.1 run), about 22 GB at most.

## Result of the check (22 December, 15:43): passed

Boson number of the star at rest at t = 120: 1.04698 to 1.04647 with dissipation 0.5, −0.049 % (mark 1 %), steady at about
0.0004 % per unit. With 0.1: −0.011 % at t = 100 (0.5: −0.041 % then). The central |φ| stays within 0.06 % of 0.17 in both. The head-on runs with 0.5.
