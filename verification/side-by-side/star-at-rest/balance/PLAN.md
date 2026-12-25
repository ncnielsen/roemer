# The balance of the star at rest: two options, and what they are worth

25 December 2026. Written and committed before the code. What led here: [../trace/RESULTS.md](../trace/RESULTS.md).

**In short, for the Author.** Tracing gave two leads: the other code seems to average gravity between two cells more finely, and its thin gas has a lower pressure. Both become options in Roemer, off unless asked for. We then ask two questions, apart: *do they explain the difference between the codes?* And *are they better?* The second does not follow from the first.

## The options
| Key | Off (the default) | On |
|---|---|---|
| `[fluid] face_metric` | `"mean"`: the mean of γ_ij, α, β^i of the two cells | `"four_point"`: from four cells |
| `[fluid.atmosphere] cold_k` | the thin gas has p = (Γ − 1) 10⁻⁶ ρ_atm | p = K ρ_atm^Γ with this K (Γ-law gas only; the other gases already have their cold pressure) |

**Four points, derived.** A face lies half-way between cells 0 and 1. The cubic through the values at −3/2, −1/2, 1/2, 3/2 spacings has at 0 the value

f(0) ≈ [ −f₋₁ + 9 f₀ + 9 f₁ − f₂ ] / 16.

Taylor's series gives its error: −(3/128) h⁴ f⁗. The mean of two has (1/8) h² f″. It is taken of α, β^i, χ = (det γ)^(−1/3) and γ̃_ij = χ γ_ij, the quantities that Z4c evolves; then γ_ij = γ̃_ij / χ, and its determinant and inverse are made from that. Four points can overshoot where two cannot. So where the result is no metric (α ≤ 0, χ ≤ 0, or γ̃ not positive definite), and where the four cells are not all there, the mean of two is taken.

It uses the cells that the default reconstruction uses, so no box needs more ghost cells.
**Only on the processor.** Cards, several cards, and a magnetic field refuse it by name.

**What theory says beforehand.** The force in a cell is a difference of fluxes over h, minus gravity's pull at the cell's middle. That difference has an error of second order by itself, (h²/24) F‴, even with perfect values at the faces, and the pressure at the faces is of second order too. **Prediction: both choices are of order 2. Four points change the size of the error, up or down, not its order.**

## The checks, with their criteria

1. **Off means off.** Every stored regression record that contains a fluid stays equal to the last bit.
2. **Refusals.** A card, several cards, or a magnetic field with an option they cannot do: an error that names the option and says what to do.
3. **The other code's step.** From its four states, Γ = 2.00001 in both, one step of Roemer. With both options at most **10 %** of the difference in D, S and τ is left, inside (r < 7.125) and at the surface (7.125 to 9.125), in the box free of the edge, in **each of the four steps** (root mean square, points of thin gas left out, as before). Each option alone is reported.
4. **Order of the balance.** The exact star at rest on its exact metric: the force that is left, dS_i/dt, root mean square over r < 6.5, at h = 0.5, 0.25, 0.125, with each reconstruction. The order is that between the last two. Met if the numbers settle it: each order is within 0.3 of a whole number or is said to be unsettled.
5. **A shock in a curved metric.** On flat space the option changes nothing. So Martí and Müller's first tube is run in stretched coordinates X(x), where the metric varies and the exact solution is known. Met if with four points the error of ρ, v and p (mean of the absolute error) at 200, 400 and 800 cells is at most **1.1 times** that of the mean of two, for each reconstruction and both solvers.
6. **The fluid's own tests with the options on:** all tests of the fluid on the processor, run once with each option made the default in a copy that is not committed. Every test that fails is listed with its number. Records of exact bits must differ and do not count.
7. **The star itself, briefly:** spacing 0.5 and 0.25, to t = 50, in a fixed and in an evolving spacetime, one octant, half-width 12. Reported: the change of the central density and the largest speed inside. No criterion.

**When to call an option simply better.** Only if all of this holds: it leaves a smaller force in check 4 at every spacing and with every reconstruction; it is not worse in check 5; nothing new fails in check 6; and in check 7 neither number is worse at either spacing. Otherwise it is *different*, or *better in some cases*, and stays an option.

## Before the default changes
A long run, which is not started here. What it needs is part of the results.

---

## Note, 25 December 2026, 03:58: the data of check 3 changed
The other code turns every Γ of 2 or more into 2.00001 without a message ([../PLAN.md](../PLAN.md), section 5). Its run was made again with a Γ just below 2, which it keeps. So both codes now have the same Γ, and the stars at the start agree better (lapse and χ within 10⁻⁹). **Check 3 is judged on this new pair, with Γ = 2 in Roemer.** That is the only change: the criterion, the zones, the points and the four steps stay.

*Said openly:* the first pair had been computed before this note, and the criterion was met there ([one_step_first_pair.txt](one_step_first_pair.txt); at most 7.0 % left). Nothing of the new pair has been compared by this tool when this is written. If the two pairs disagree, the new one counts, and both are shown.
