# The dissipation times √χ as an option: results

`[evolution] dissipation_weight = "sqrt-chi"`, off by default. Plan, choices, marks and predictions, committed before the code: [PLAN.md](PLAN.md). Why it exists: `verification/runaway-hole/` on branch `diag/runaway-hole-0.15`.

## Shown
**1. It does what it says.** On the processor the dissipation's part of the right-hand side is √χ times the plain one to 3·10⁻¹⁶, in the 22 fields of the spacetime and the 6 of an electromagnetic field, with and without the shift weight. The outer band
is unchanged. χ ≤ 0 and NaN bring no new value that is not finite.

**2. Order of convergence** with dissipation 0.1 and 0.5 (gauge waves, both Gowdy, four formulations): 3.86 to 4.79, mark 3.5; Teukolsky wave 3.99 and 4.22, mark 3.5; feature through a refined box 3.68, 2.83, 3.19, 2.60, mark 2.5.
**A prediction missed:** the orders were expected within 0.3 of those of the plain dissipation; in the collapsing Gowdy universe they are up to 0.46 lower (4.33 against 4.79). There χ is small, and the plain dissipation's own fifth-order error
is most of the error at these spacings; with the weight the error is 3 to 7 times smaller, and its order nearer to the scheme's 4.

**3. The option is the experiment.** W64 and W80 with the key equal the experiment's runs in every bit of the track and the horizon (41 and 101 times, 21 and 26 horizon searches), although the base differs: 0.006 at t = 40 and 0.004 at t = 100, marks 0.05 met.

**4. The check that could speak against it does not.** 16 cells per mass, dissipation 0.1, t = 20 to 40 (`judge_c16.py`, output in `judge_c16.txt`):

| | without | with | ratio | speaks against above |
|---|---|---|---|---|
| H_rms, 1.3 ≤ r ≤ 1.9 | 3.209·10⁻⁵ | 3.326·10⁻⁵ | 1.036 | 1.5 |
| M_rms, same shell | 1.466·10⁻⁵ | 1.497·10⁻⁵ | 1.021 | 1.5 |
| H_rms, 1.3 ≤ r ≤ 3.5 | 3.661·10⁻⁵ | 3.670·10⁻⁵ | 1.002 | 1.5 |
| M_rms, same shell | 3.737·10⁻⁵ | 3.743·10⁻⁵ | 1.002 | 1.5 |
| drift of M_irr, t = 20 to 40 | −4.4·10⁻⁵ | −4.6·10⁻⁵ | 1.04 | 1.5 and 10⁻³ |
| distance from the start at t = 40 | 0.9·10⁻⁵ | 2.3·10⁻⁵ | | no mark |

M_irr differs by 3·10⁻⁶ at most (predicted: below 2·10⁻³). So a well resolved hole is neither better nor worse for it: the constraints are 0 to 4 % larger, less than the 5 to 15 % guessed.

**5. Cards, in emulation only:** no value differs from the processor on any path of PLAN.md, section 3, with one card, two and three cards, RAM expansion, two processes as two computers, and after a resume on the other device.

## Not shown
- Its effect on gravitational waves, on the short waves at the edges of refinement boxes, and on a binary. Nor on matter: stars, boson and Proca stars were run for a few steps only, for equality.
- That it cures a coarse hole: at 4 cells per mass the hole still starts (the study's W40). At least 10 cells per mass stays the advice.
- One spin, one position, one gauge. No real card; not compiled for AMD.

## Holes with few cells, without and with the key

Spinning holes at rest with the default dissipation and 8 cells of the finest spacing per mass drifted by 0.18 in t = 100, and with 5.7 or fewer they ran away. With dissipation 0.5 a hole with 10 cells drifted by 0.22.
With the key the hole with 8 cells moved by 0.004 in t = 100, the one with 10 cells and dissipation 0.5 by 0.014, and one with 6.4 cells and 0.5, which had moved by 1.8 at t = 40, by 0.006.
With 4 cells the hole still starts (0.07 at t = 40).
