# A radial model of a cut-out hole at rest: plan, written before any result

Written 1 January 2027, 13:00, before any program of this folder existed. Criteria are not changed afterwards; misses stay on record.

## Questions

1. From the published equations alone: does a small error of a cut-out black hole at rest grow, stay or decay, for three treatments of the outer edge, three of the constraint damping and two distances of the edge?
2. Does a growing mode, if there is one, look like the error of Roemer's check 5 of `../new-checks-0.16c`?
3. Would a second run in Z4c make sense?

**Independence.** Another calculation of this exists; its answer is not known to the writer. No other numerical-relativity program was read, nor any file of `side-by-side`, `CLEAN_ROOM.md`, `LISTS.md` or `PEAKS.md`.
**Seen before:** the results of check 5, with the whole series of its finest run. The constraint error grows by 148, 361 and 256 % and the error of the metric by 282, 504 and 488 % from 100–200M to 900–1000M; the error of the metric also goes up and down, with its highest points near 245, 440, 610, 800 and 975M.

## Sources

- **L06**: Lindblom et al. 2006, [gr-qc/0512093](https://arxiv.org/abs/gr-qc/0512093), read in its TeX source. Evolution: the three equations with labels `e:psiEvol`, `e:PiEvol`, `e:PhiEvol`; second-order form `e:PretoriusSystem`; constraints `eq:OneIndexConstraint`, `eq:TimeDerivOfOneIndexConstraint`, `eq:TwoIndexConstraint`, `e:C3def`, `eq:FourIndexConstraint`; edge `e:V1BC`, `e:U1mBC`, `e:Z1BC`, `e:PhysicalBC`.
- **G05**: Gundlach et al. 2005, [gr-qc/0504114](https://arxiv.org/abs/gr-qc/0504114): the damping terms and their second number ρ.
- **C21**: "Efficient simulations of high-spin black holes with a new gauge", 2021, [arXiv:2108.02331](https://arxiv.org/abs/2108.02331), appendix: damping for a single hole.
- Roemer's own code, read only: `solver/src/spacetime/gh/grid.rs`, `gpu/examples/new_checks_spin.rs`.

## Equations

Spherical symmetry (l = 0) about the hole without spin in Kerr–Schild coordinates, g = η + (2M/r) l l, M = 1. A symmetric tensor has four radial functions (tt, tr, rr and the part along the sphere).
- **First order:** 14 functions: 4 of ψ, 4 of Π, 4 of Φ along r and 2 of Φ along the sphere, which the system evolves as fields of their own. γ₁ = −1 as in L06.
- **Second order**, which is what Roemer evolves: 8 functions, ψ and Q = ∂_t ψ.

The Cartesian equations are written out as printed and evaluated on the x axis; derivatives along the sphere follow from the symmetry. The gauge source H_a (lower index) is a fixed function of r, minus Γ_a of the exact hole.

**Linear, not full.** The linearised equations are used, with coefficients from complex-step differentiation of the full ones (exact to rounding). Reasons: Roemer's error is 10⁻³ or less, so products of errors are negligible; eigenvalues give growth over any time at little cost; and a slow growth is told from a slow transient. What this leaves out: growth that is only second order in the error.

## Cases

**Outer edge**
- **E1, as Roemer.** In Roemer's `Fixed` edge the outermost three layers of points (`BAND = 3`) are never evolved, so all 24 fields there (ψ, Q, stored H) keep the exact values. In the run: points of the coarsest cube at 32M, and one and two spacings inside (1.6, 1.07, 0.8M). Two forms:
  - **E1**: the second-order system with ψ and Q held. In the continuum this is one condition per field, ψ = exact. This is Roemer's case.
  - **E1f**: the first-order system with all 14 fields held in three layers of points: more than the equations allow, so it exists only on a grid of points (finite differences).
- **E2**: first order; incoming characteristic fields (u¹⁻ and, as the shift points outwards, u²) held at the exact value, the others left alone. ψ has speed zero with γ₁ = −1 and needs nothing.
- **E3**: first order; L06's conditions for u¹⁻ and u², by their Eq. `e:BCMethod`. For l = 0 the physical part is zero identically; the pure gauge part of u¹⁻ is held constant in time, as they do.

**Damping** (chosen now)
- **D1**: γ₀ = 1/M everywhere. **D3**: γ₀ = 0.1/M everywhere. γ₂ = 1/M in both (L06 uses 1/M).
- **D2**: γ₀ = γ₂ = [2 exp(−(r/7M)²) + 0.001]/M, the values of C21 for one hole. C21 also takes ρ = 2 in the damping term, which L06 does not have. D2 is run with ρ = 0; **D2ρ** with ρ = 2 is an additional case.

**Outer distance** R = 32M and 48M. Inner edge at 1.5M, Roemer's cut; no condition there.

## Method

- **Main:** Chebyshev collocation in r, N = 64 and 96 intervals (E1, E2, E3). Eigenvalues of the matrix by numpy.
- **Second method:** centred finite differences of fourth order with one-sided ones at the ends and dissipation as in Roemer (σ = 0.1, sixth difference), on a grid stretched smoothly so that points are dense near the hole.
- **E1f** only by finite differences, of fourth and of sixth order.
- **Growth in time:** a Gaussian of width 2M at r = 10M, 10⁻³ in all four parts of ψ with Q = 0 (constraints broken), evolved to 1000M and 10 000M with the matrix exponential. It shows what eigenvalues do not: transients, and linear growth.

## Measures

- λ = growth rate + i·frequency, in 1/M. Growth time 1/Re λ, period 2π/|Im λ|.
- **Where:** the radius where √Σ|δψ_ab|² of the mode is largest, and the radius that halves ∫Σ|δψ_ab|² r² dr.
- **Constraints:** κ = √∫|δC_a|²r²dr / √∫|∂_r δψ_ab|²r²dr for r > 2.1M (sums over Cartesian components). κ below 0.01: the mode keeps the constraints (gauge or mass); above 0.1: it breaks them strongly; between: weakly.

## Controls

- **K1** The exact solution is stationary: right-hand sides, C_a and the edge conditions below 10⁻¹¹ at every point, in both forms.
- **K2** C_ia and F_a as printed equal ∂_i C_a and t^c∂_c C_a up to combinations of C_a and C_iab (stated in L06): remainder below 10⁻⁹ for random perturbations. This tests evolution, constraints and edge terms against one another.
- **K3** The leading modes agree to within 5 % between N = 64 and 96 in growth rate and frequency. Rates below 2·10⁻⁵/M are compared absolutely, to 10⁻⁵.
- **K4** The same between the spectral result and finite differences, for the leading mode of every case.
- **K5** Flat space, second-order wave equation in a shell with the same program parts: known eigenvalues to 10⁻⁶.
- **K6** The inner edge at 1.8M in place of 1.5M changes the leading mode by less than 5 %.

A case whose leading mode misses K3 or K4 is called **undecided**.

## Which word follows

Leading mode = the eigenvalue with the largest real part, after those with |λ| < 10⁻⁵ have been listed apart as **neutral**.

| Result | Word |
|---|---|
| Re λ > 10⁻⁴ | **grows**: more than 10 % in 1000M |
| 10⁻⁵ < Re λ ≤ 10⁻⁴ | grows too slowly for Roemer's run to show |
| otherwise, no neutral mode | **stable** |
| otherwise, neutral modes, perturbation bounded to 10 000M | **stable but keeps an offset** |
| otherwise, perturbation growing linearly to 10 000M | **drifts** |

**Like Roemer's error?** Roemer's error grew by factors of 2.5 to 6.0 over 800M, rates 1.1 to 2.2·10⁻³/M. "Like it" needs, for E1 with D1 at 32M: rate between 0.6 and 4.5·10⁻³/M (a factor of two either way), and the constraints broken. A period is reported beside the spacing of Roemer's high points, not judged.
- E1+D1 like it, and another edge with D1 stable: the outer edge is enough to explain the growth; try that edge.
- E1+D1 like it, all edges with D1 growing, other damping stable: the damping.
- E1+D1 grows at another rate: the edge or damping can make errors grow, but this model does not explain the run.
- E1+D1 stable: the cause lies in what the model leaves out (spin, joins between grids, the cut, l > 0, spacing).

**Z4c run:** *yes* if E1+D1 grows by a mode that breaks the constraints with every edge and damping of this plan; *no* if a mode that grows is removed by edge or damping within the harmonic form, as the remedy is then known without it; *not yet* otherwise.

**Guess, before any result:** E1 reflects every wave at the edge, E2 and E3 let most of them out. So E1 is the worst; E3 keeps an offset, as it fixes rates of change and not values. Whether E1 grows or only decays slowly is open.
