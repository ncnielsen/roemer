# Brief to the writer of the third calculation: a scalar field on a fixed spinning hole
2 January 2027. Written by the judge, who had read only Roemer's side and the lists. The expected answers are withheld on purpose.

## What to write
One program of its own, from this brief and published equations: a real scalar field on the **fixed** metric of a spinning black hole, on a grid of cubes in three dimensions.

- **Equation:** □φ + λ W(r) 𝒢 = 0, □φ = g^{ab}∂_a∂_bφ − Γ^a∂_aφ, Γ^a = g^{bc}Γ^a_bc. Kerr in Kerr–Schild coordinates, M = 1, spin a along z, exact metric and derivatives (analytic). λ = 0.001; the equation is linear, so λ only scales.
- 𝒢 = 48 M² (r² − a²c²)[(r² + a²c²)² − 16 r²a²c²] / (r² + a²c²)⁶, r Kerr's radial coordinate, c = z/r. Check it against the literature yourself.
- **Switch-off:** W = s³(10 − 15s + 6s²), s = (r − r₁)/(r₂ − r₁) held to 0…1, so W = 0 inside r₁ and 1 outside r₂.
- **Variables:** φ and p = ∂ₜφ. ∂ₜφ = p; ∂ₜp from the equation, divided by g^{tt}. Start: both zero.
- **Differences:** fourth-order centred, first and second; mixed derivatives as the product of two first ones.
- **Dissipation (switch):** + σ/(64h) δ⁶u summed over the axes, for φ and p, σ = 0.5; δ⁶ = 1, −6, 15, −20, 15, −6, 1. Only along axes with three evolved points on both sides.
- **Shift term (switch):** + Σᵢ(βⁱ)² δᵢ⁶φ/(12h²) in ∂ₜp, βⁱ = −g^{ti}/g^{tt}.
- **Cut-out (switch):** points inside the sphere x² + y² + z² < r_c² are not evolved; this r_c is the plain coordinate distance, while the zone's r is Kerr's. An evolved point that lacks three evolved points on some side along some axis takes its rates (of φ and p) from the first point that has all of them, going from it in steps of a grid direction s, at most 4 steps. **Direction A (the case to calculate):** s is outwards along every axis that lacks points, 0 along the others. **Direction B (a second switch):** s is the one of the 26 grid directions nearest to where Kerr's ingoing null ray comes from, outwards along ((rx + ay)/(r² + a²), (ry − ax)/(r² + a²), z/r), at most 12 steps.
- **Γ^a (switch):** exact, or from fourth-order centred differences of the exact g_ab (the case to calculate).
- **Without a cut-out (the comparison inside):** instead of copying, let the equation act to r = r_c with exact stencils that never see the staircase, by any means you can defend, or say that there is none.
- **Boxes:** six cubic boxes about the hole, each of N points an axis with half the spacing of the next larger; the finest has spacing h. N = 65 at h = 0.1; N = 97 at h = 1/15. A point lies on the centre. RK4, time step a quarter of each box's spacing, smaller boxes taking two steps for one. Three outermost points of a box are filled from the next larger: cubic interpolation in space (Lagrange, 4 points an axis), quadratic in time. After two small steps the larger box takes the values of the smaller where points coincide, except within a few points of its edge.
- **Outer edge:** ∂ₜu = −(xⁱ/r)∂ᵢu − u/r in the three outermost points.
- **Measurement:** the average of φ over the horizon, r₊ = 1 + √(1 − a²), weighted with the area of the horizon; table of time and average/λ every 1.6M to 100M. No point of the cut-out may enter the interpolation at the horizon.

## Cases, by command line: a, r_c, r₁, r₂, N, h, each switch
| Name | a | r_c | zone | N, h |
|---|---|---|---|---|
| A | 0.6 | 1.05 | 1.3–1.7 | 65, 0.1 |
| B | 0.6 | 1.05 | 1.3–1.7 | 97, 1/15 |
| C | 0.5 | as A | as A | 65, 0.1 |
| D | 0.5 | as A | as A | 97, 1/15 |
| E | 0.6 | 0.95 | 1.3–1.7 | 65, 0.1 |
| F | 0.6 | 1.05 | 1.0–1.4 | 65, 0.1 |
Then A and F with each switch off, W = 1 throughout, and points half a spacing aside.

## Its own tests, criteria before they are run
1. The remainder of a smooth function of your own in □φ falls at order 4. 2. A wave packet crosses the boxes' edges with an error that falls at order 3 or better. 3. Without spin and with W = 1 outside the horizon the settled field has a known closed form (find it in the literature or derive it, and give the source): the average comes out within 0.3 % with everything smooth. 4. The exact average with spin, from the static equation solved with modes, independent of the grid: say how exact.

## Rules
Read no file under `verification/side-by-side/`, no source of Roemer under `solver/` or `gpu/`, no other program's source, no notes on them and no git history of theirs. Papers and textbooks are free. Put nothing into Roemer. Ask the judge where the brief is unclear; do not guess silently: list every choice the brief leaves open, with what you chose.
