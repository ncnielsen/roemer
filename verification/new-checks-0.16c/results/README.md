# Results of checks 5 and 6

By the criteria of 9930d534. The judge's words are in `check*/verdict.txt`. Check 5 (a spinning hole for a long time) is in progress.

| Check | Verdict | In short |
|---|---|---|
| 6 A moving boson star | **failed** | made and judged once, 25 December 2026, on the RTX 4090. The star reaches t = 384 on all three grids. The boson number stays within 0.0030 % (0.1 % allowed) and its error falls at order 4.21; the largest field stays within 0.17 % (1 % allowed). **The velocity is 6.1 % too small (1 % allowed)** |

**Check 6, the velocity.** What the records show, read after the judgement:

- The three grids agree: 6.18, 6.13 and 6.11 % too small. So it is not an error that a finer grid removes.
- The direction is right: the ratio of the two parts is 0.750, as asked, in every stretch of time.
- The star starts slow and speeds up during the whole run: 0.0754 over the first 24, 0.0874 from 48 to 96, 0.0918 from 144 to 192, 0.0947 over the last 48 (finest grid; asked: 0.1). It had not settled when the run ended.

The plan expected that the coordinates adjust during the first half and are quiet in the second. They were not. The place of the star is read in the grid's own coordinates, and the solver's gauge moves these. A speed that creeps towards
0.1, with the size and the number of the star undisturbed, would fit coordinates that still move. **That is not shown.** The other cause named in the plan, a mistake in the shift terms of the field, is not excluded. What could tell them apart: the same star with a gauge that starts from the exact lapse and
shift of the moving star, or the speed measured without coordinates. The criterion stands as it was, and the check stays failed.

**Also seen, not judged:** the Hamiltonian constraint grows in the second half: on the finest grid from 2.5·10⁻⁶ at t = 192 to 2.3·10⁻⁴ at the end, on the middle one to 3.4·10⁻³, on the coarsest to 2.6·10⁻⁵. It does not shrink in order with the spacing. The cause is not known.
