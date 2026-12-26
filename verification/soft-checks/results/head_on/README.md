# Check 1, the head-on collision from 12.74 M: judged 24 December 2026, failed

The mark (`../../plan_marks.md`, check 1, committed 23 December 2026 before anyone had computed the value; blind): the radiated energy
within 3 % of the published 5.39·10⁻⁴ M (Sperhake et al. 2011, arXiv:1105.5391, Table I). Run files as committed, code 0.13.0, processor; both
runs were resumed from checkpoints. Measured once with `tools/headon_energy.py`; numbers in `judgement_headon.json`.

| | Fine (M/16) | Coarse (every spacing 1.25 times larger) |
|---|---|---|
| Energy over the published one | **1.082, outside 0.97–1.03** | 1.078 |
| Common horizon found | from t = 80 to the end | at t = 70 only |
| Holes closer than 1 M | t = 68.0 | t = 67.5 |

The two runs differ by 0.3 %, less than the 3 % that would have left the check undecided. **Verdict: failed.**

## Looked into after the verdict (not a second judgement; the cause is not shown)

- **The extrapolation in radius is not stable.** All five spheres (r = 25 to 45) give 1.082 (fine). The outer three alone give 1.160, the inner three 1.150; a
  second-order fit gives 1.83. The coarse run behaves the same (1.158, 1.203, 1.79). The agreement of the two spacings therefore says nothing about this error.
- Before extrapolation the energy falls with the radius, from 1.246 of the published value at r = 25 to 1.131 at r = 45.
- The fault of Ψ₄'s size on a sphere (repaired in 0.15) explains about 3 of the 8 points. [Corrected on 25 December 2026. This line said that it does not explain it, because dividing by the isotropic (1 + M/2r)⁴ gives 1.082 again after extrapolation. The fine run repeated with 0.15 has the same evolution to rounding and gives **1.052**, still outside 0.97–1.03; the formula over-corrects most at the smallest sphere.]
- The start of the record matters by 1 to 3 %: integrating from u = 30 or 40 M gives 1.069 or 1.057.
- **The final hole is not accurate at this spacing.** The fine run's horizon mass falls from 0.992 (t = 80) to 0.981 (t = 144) and rises to 0.986 (t = 180), where an energy loss
  of 0.0005 leaves 0.999, and a horizon may not shrink. The coarse run loses the horizon after one output. So the evolution is not cleared either. [Corrected on 25 December 2026: the mass was read from a horizon with only 2.7 grid cells to its radius, where a hole of known mass is found wrongly or not at all; it says nothing about the evolution]

Next, with marks and settings fixed first: spheres farther out, or the characteristic extraction, and a finer spacing at the holes.
