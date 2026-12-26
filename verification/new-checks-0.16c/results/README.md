# Results of checks 5 and 6

By the criteria of 9930d534. The judge's words are in `check*/verdict.txt`.

| Check | Verdict | In short |
|---|---|---|
| 5 A spinning hole for a long time | **failed** | made and judged once, 26 December 2026, on a rented RTX 4090 with the program built from e82f79fc. All three runs reach 1000M and the constraint error falls at order 4.81 (3.5 asked). **But it grows in every run, by 148, 361 and 256 % from 100–200M to 900–1000M (1 % allowed)** |
| 6 A moving boson star | **failed** | made and judged once, 25 December 2026, on the RTX 4090. The star reaches t = 384 on all three grids. The boson number stays within 0.0030 % (0.1 % allowed) and its error falls at order 4.21; the largest field stays within 0.17 % (1 % allowed). **The velocity is 6.1 % too small (1 % allowed)** |

**Check 6, the velocity.** What the records show, read after the judgement:

- The three grids agree: 6.18, 6.13 and 6.11 % too small. So it is not an error that a finer grid removes.
- The direction is right: the ratio of the two parts is 0.750, as asked, in every stretch of time.
- The star starts slow and speeds up during the whole run: 0.0754 over the first 24, 0.0874 from 48 to 96, 0.0918 from 144 to 192, 0.0947 over the last 48 (finest grid; asked: 0.1). It had not settled when the run ended.

The plan expected that the coordinates adjust during the first half and are quiet in the second. They were not. The place of the star is read in the grid's own coordinates, and the solver's gauge moves these. A speed that creeps towards
0.1, with the size and the number of the star undisturbed, would fit coordinates that still move. **That is not shown.** The other cause named in the plan, a mistake in the shift terms of the field, is not excluded. What could tell them apart: the same star with a gauge that starts from the exact lapse and
shift of the moving star, or the speed measured without coordinates. The criterion stands as it was, and the check stays failed.

**Also seen, not judged:** the Hamiltonian constraint grows in the second half: on the finest grid from 2.5·10⁻⁶ at t = 192 to 2.3·10⁻⁴ at the end, on the middle one to 3.4·10⁻³, on the coarsest to 2.6·10⁻⁵. It does not shrink in order with the spacing. The cause is not known.

**Check 5.** The plan's prediction was right: 5b missed, 5a met, and 5c met although the growth is large.

| Points a side, finest spacing | Constraint error at 100M to 200M | at 900M to 1000M | Change | Error of the metric, same times | Irreducible mass at 1000M (exact 0.98167M) |
|---|---|---|---|---|---|
| 41, 0.2M | 2.31·10⁻⁴ | 5.74·10⁻⁴ | +148 % | 6.3·10⁻³, 2.4·10⁻² | 0.98569 |
| 61, 0.133M | 3.55·10⁻⁵ | 1.64·10⁻⁴ | +361 % | 1.2·10⁻³, 7.5·10⁻³ | 0.98609 |
| 81, 0.1M | 1.15·10⁻⁵ | 4.10·10⁻⁵ | +256 % | 4.3·10⁻⁴, 2.5·10⁻³ | 0.98322 |

- **The growth is ours and not a matter of high spin.** The plan says so for a miss of 5b alone: it was first seen at spin 0.7M, and here the spin is 0.374M. The candidates named there are the outer boundary and the copied points at the cut. Which of them it is, is not known.
- **What grows shrinks with the spacing** (5c), so a finer grid puts it off; it does not remove it.
- The published runs hold their constraint error to 0.7 % or better for ten times as long, with another method and another outer boundary.
- On the finest grid the hole's irreducible mass is 0.16 % too large at the end.

The first start, on 25 December, was stopped after two minutes to free the card and wrote no result; these runs began anew. The judge first stopped because Python lacked a library and gave its verdict on the second call; nothing was changed in between.
