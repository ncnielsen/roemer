# The outer edge in GR-Athena++: a note for the writer

26 December 2026, by the reader (the iconia session). Words and equations; no text of the program. It becomes valid when a third party has checked it (`../CLEAN_ROOM.md`).
**The writer works from the paper,** Hilditch et al., Phys. Rev. D 88, 084057 (arXiv:1212.2901), section II, eqs. (17)–(30), and section III; not from section 2 below, which only says what was switched on in our runs.

## 1. The point
**Only four of the variables get a condition: K̂, Θ, Γ̃ⁱ and Ãᵢⱼ.** The others, α, βⁱ, χ and γ̃ᵢⱼ, obey their ordinary evolution equations up to the last point. Paper, section III; so also Daszuta et al., arXiv:2101.08289, sections 3.2 and 3.4.
Roemer (guide, *The outer edge of an open box*) puts every variable of the spacetime under a condition of the form ∂ₜu = −v (∂ᵣu + (u − u₀)/r), on three layers of points.

**What that means for a star at rest** (follows from the equations, not from a run). In its exact solution K̂ = Θ = Ãᵢⱼ = βⁱ = 0, and Γ̃ⁱ = 0 in coordinates in which the space is conformally flat. A wave condition on these four gives a rate of exactly zero. The other four get their rate from equations whose right side is zero for the exact star. **So the exact star satisfies this edge at any distance.**
A wave condition on χ or α gives zero only if u − u₀ falls off exactly as 1/r. Around a star χ and α also have parts in 1/r² and beyond, so such an edge moves the exact star from the first step, the more the nearer it is, and a finer grid does not help.
This fits what was measured (`../star-two-levels/PLAN.md`, sections 9 and 10) for the plain condition. For our default, `"interior-rate"`, no such simple statement is made here.

## 2. What was on in our runs (settings and program, f534ca0f)
All six faces `gr_sommerfeld`.
- **Where:** one layer of points, the last of the grid, on the faces of the cube.
- **Condition:** ∂ₜu = −v (sⁱ∂ᵢu + u/r), with sⁱ = xⁱ/r and r the coordinate distance; the value far away is 0 for all four variables. v = √2 for K̂ and 1 for Θ, Γ̃ⁱ and Ãᵢⱼ. It is applied to each Cartesian component.
- **Simpler than the paper's (26)–(30):** no factor α, the lapse's speed at its value for α = 1, no term with the shift, one speed for all of Γ̃ⁱ where the paper gives its radial part (2/√3) of the other.
- **Derivatives in the condition:** centred, of second order, whatever the order inside. The GR-Athena++ paper calls this "crucial for numerical stability" (section 3.4).
- **Points beyond the edge** are filled at every substep, for all variables, with a polynomial through the nearest five points (degree 4), so that the ordinary equations and the dissipation can be used up to the last point. Its paper: ghost layers + 1 points, and the results hardly depend on that number. Hilditch et al. use sixth order.
- **Not looked at:** whether the dissipation acts on the last layer.

## 3. What the papers say against it
- **It does not preserve the constraints.** Daszuta et al.: "not optimal, as it is not constraint-preserving", though they saw no trouble from it.
- **It still disturbs a star, later and less.** Hilditch et al., section IV B: with (26)–(30) a stable star is slightly perturbed at about 60M, when the edge comes into causal contact, and the size of that "is not converging away with resolution". So this condition is no full cure either; in our runs to t = 50 its disturbance stayed far below ours.
- **The better one is (17)–(25),** which preserves the constraints and keeps Ψ₀ = 0 at the edge. In that paper it needed a **spherical** edge: with a cube it failed (appendix A). Our edge is a cube.
- **No proof of stability** is given for either.

## 4. What a writer should know before choosing
1. The least step is: (26)–(30) for the four variables, α, βⁱ, χ and γ̃ᵢⱼ by their own equations, points beyond the edge extrapolated.
2. A good first test costs little: the exact star with matter and metric at rest, one evaluation, edge at 21. The rate of χ and α at the edge must fall with the spacing at the order of the scheme. With today's plain condition it should not.
3. It has to be tested for black holes too: with a hole's gauge none of the four variables is zero at the edge. Nothing here says it is better there.
4. Beside GR-Athena++ the runs of `../star-two-levels` at 0.75 and 0.5 are there to compare with; at a distance of 20 its χ changes by at most 0.3·10⁻⁴ to t = 40.
