# Stage 2a: deciding the route by test (gate 2a)

19 Dec 2026. The Author's gate-1 decision (option A, README): before a route is chosen, test the Cartesian alternatives on a
spinning hole. Marks as in the plan: **[checked]** computed or run here, **[read]** from a paper's text (arXiv TeX source),
**[guess]** an expectation. The predictions below were written and committed before any of the runs they judge.

## The decision rule (fixed by the Author; not changed here)

A closure that is stable on all three grids with convergence order ≥ 3 → the Cartesian route goes on (stage 2 continues
with that closure: P1–P4 of the plan, with spin added). None → the fallback (comoving shells).

## The model problem

Code: the study's crate `studies/moving-excision/` (`src/kerr.rs`, `src/sim.rs`, `src/stencils.rs`, runner
`examples/stage2a.rs`; tests `cargo test -p moving-excision`). Own code of the study, not part of the solver.

- **Equation.** The massless scalar field □ψ = 0 on a fixed Kerr–Schild background, M = 1, a = 0.7 (spin along z),
  first order in time with P = √γ(∂_tψ − β^i∂_iψ)/α. Because α√γ = 1 on Kerr–Schild slices:
  ∂_tψ = P/(1 + 2H) + β^i∂_iψ, ∂_tP = ∂_i(β^iP + γ^ij∂_jψ).
- **Discretisation.** The GH branch's fourth-order stencils (`feat/gh-excision`, `spacetime/gh/stencils.rs`, copied):
  centred D1 and narrow D2 inside, the biased and one-sided fourth-order stencils where a side lacks points; mixed
  derivatives as D1·D1; ∂_i(β^iP) as the difference of the product; ∂_iγ^ij from the analytic γ^ij by the same
  differences. RK4 at Courant 0.25. Kreiss–Oliger σh⁵(D₊D₋)³/64 on ψ and P, σ = 0.1 (the GH branch's default), only
  along axes with three usable points on both sides (as the GH branch).
- **Motion.** "At rest" (v = 0) and "moving" (v = 0.3). A constant boost for 200M needs a box of 60M, so the moving hole
  oscillates along x: centre x_c(t) = A sin(ωt), A = 1M, ω = 0.3/M, peak speed 0.3, period 20.9M, about 9.5 periods to
  200M; the excision moves by 6 to 12 grid points each way, so points are uncovered and covered on both sides all
  the time. The motion is a time-dependent translation x = ξ + x_c(t) of Kerr–Schild coordinates, which is an exact
  coordinate change of Kerr (same slices; shift β(ξ) − ẋ_c). It is not a Lorentz boost: the slices are not boosted and
  there is no contraction, but the characteristic speeds relative to the grid shift by ẋ_c exactly as for a boost at
  first order, and relative to the moving sphere they are those of the hole at rest. In exchange every stationary
  field stays an exact solution, so the moving case has an exact reference too.
- **Exact stationary field.** For ω = 0, m = 0 the radial equation is (ΔR′)′ = l(l + 1)R, Legendre's equation in
  X = (r − M)/κ, κ² = M² − a², so P_l(X)P_l(cos θ) is regular on the horizon. Used: ψ_s = 1 + 0.3 κ²P₂(X)P₂(cos θ), with
  P_s = −2H l^i∂_iψ_s. The test `residual_of_the_exact_field` shows the discrete right-hand side of ψ_s converging to
  zero at order 3.98 away from the excision **[checked]**.
- **Initial data.** ψ = ψ_s + a Gaussian shell 0.5 exp(−(R − 2.8)²/0.7²)(1 + 0.3(x + y)/R), P = P_s. The shell falls in
  and leaves through the sponge; at late times the solution returns to ψ_s.
- **Domain.** |x|, |y| ≤ 5M, 0 ≤ z ≤ 5M with the mirror plane z = 0 (Kerr is symmetric under z → −z and the data are
  even in z; three mirror layers). Outer boundary: three layers held at the exact field, and a sponge relaxing to the
  exact field in the outer 1.5M (rate 2 Σ_a s_a⁶, s_a the depth into the layer over its width).
- **Excision.** A sphere of radius R_ex = 1.3M about the hole's centre (the horizon is at coordinate radius 1.71M on the
  axis and 1.85M on the equator, so the buffer is 0.4–0.55M; a sphere of this radius is spacelike on Kerr–Schild
  slices for a = 0.7, which holds for R ∈ 0.8–1.7M by the gate-1 review). The mask is frozen during a step and updated
  at full steps.
- **Grids.** h = M/6, M/9, M/12 (box 61² × 31, 91² × 46, 121² × 61 points plus layers), sharing the points at multiples of
  M/3. To 200M on three threads the finest moving run takes about 20 minutes **[checked]** (a trial of 4M).

## The closures

- **E1 — ghost fill along the normal.** Ghost points inside the sphere (to a depth of 3.5h) are filled, from the outermost
  inwards, by the condition of Szilágyi, Pollney, Rezzolla, Thornburg & Winicour (gr-qc/0612150, Sec. "Moving excision"):
  "we construct a vector v^i by taking the flat-space displacement from the centroid of the excised region to the current
  position, and require that Σ_i(v^iD_{±i})³ g̃ = 0 … where the one-sided differences D_{±i} correspond to the sign of
  v^i … applied iteratively at the points near the boundary until the full stencil of ghost points is updated" **[read]**.
  Solved for the ghost value this is an average over the axes of the extrapolations along each axis, weighted by
  |v^i|³, i.e. extrapolation along the normal approximated on the grid. **E1q** is theirs (third differences, quadratic);
  **E1c** uses fourth differences (cubic). Points uncovered by the moving sphere were ghosts in the step before and keep
  their extrapolated values (their rule: "grid-points that become interior points at t^N but were ghost points at t^{N−1}
  need to be treated as ghost points" during that step **[read]**). Centred stencils and dissipation everywhere outside.
  (East & Ripley 2021, Sec. III C, is cited for the same idea in the gate-1 review; its TeX source was not at hand, so no
  detail of theirs is used here.)
- **E2 — embedded boundary + comoving band (Dailey, Zenginoğlu & Bernuzzi, arXiv:2612.12985).** Not implemented in stage
  2a; reasons below.
- **E3 — buffered staircase judged by convergence** (Pretorius gr-qc/0407110; East). The points inside the sphere are not
  used; next to them the GH branch's one-sided and biased fourth-order stencils; dissipation only where three evolved
  points lie on both sides; points the sphere uncovers are filled by cubic extrapolation along the grid line most nearly
  normal (Pretorius: "fourth order extrapolation from adjacent exterior points" **[read]**, direction not given); no
  outflow check (Pretorius: "we assume that this is true, though we do not explicitly compute any of the
  characteristics" **[read]**).

### Why E2 is out of reach in stage 2a

What the paper does, from its text **[read]**:

1. The Cartesian block uses embedded-boundary upwind SBP operators D^±_{p−b} (Dailey 2026): along each grid line cut by the
   surface, the closure is built for the offset α of the true boundary from the last active point, with a norm H_α and
   matrices Q^±_α fixed by the accuracy conditions "(Q_α^± + ½B_α)X_q − H_αX_{q−1} = 0, q ∈ [0, b]" and, where these do
   not determine the operator, by minimising the residual over b < q ≤ 2b − 1; three operators (D^±_{5−2}, D^±_{7−3},
   D^±_{9−4}) with design offset windows [−1/2, 1/2), [−3/5, 2/5), [−2/3, 1/3).
2. The scalar system is the first-order reduction with ψ_i = ∂_iψ as evolved variables and derivative constraint damping
   γ₂: "for several of the operators used here some of them have positive real parts, resulting in an unstable scheme
   without constraint damping".
3. Each excised region carries "its own small multipatch shell that rigidly translates with its body's center",
   evolved with upwind SBP operators, coupled by three degree-b interpolation transfers (cut-surface data, the shell's
   outer-surface data, and the state and rate of the inactive Cartesian band, the rate frame-transformed by Eq.
   (rate-frame-transform)); time stepping in the modified Shu–Osher form with a band of w cells satisfying
   |v_b|ΔT ≤ (w − |α_min|)h; the optimised RK(5,3), RK(18,4), RK(20,5) methods.
4. Their bodies are absorbers in flat space with timelike boundaries (exact or absorbing data imposed by SATs on the
   incoming characteristic); no black hole and no curved interior appear in the paper.

What a faithful version needs: (a) the EB-SBP operator construction for arbitrary offsets, an optimisation problem per
offset and order, from Dailey 2026 (arXiv:2607.14403), which is a research code of its own; (b) the first-order reduction
with constraint damping, which differs from the second-order-in-space form the GH branch and this test use; (c) a
cubed-sphere comoving shell with SBP operators, SAT interfaces and interpolation both ways — which is the plan's fallback
(comoving spherical shells) itself. For a black hole the cut surface inside the horizon is spacelike: there is no incoming
characteristic, the SAT at the cut surface vanishes, and the shell's only remaining role is to supply the band of
freshly cleared points, i.e. E2 for black holes is the fallback's overset shell plus an embedded-boundary closure on the
Cartesian side. A simplest version without (a) and (c) would keep neither of the two ideas that define it, so it would
not be faithful. E2 therefore belongs with the fallback: if gate 2a sends the study there, the fallback can borrow E2's
moving-band rule (consistent stage histories in the band) and its boundary CFL condition.

## Measures

- **Stability:** to t = 200M; the energy-like norm of the error, h³Σ(e_P² + |Dψ − ∇ψ_s|²) over evolved points outside the
  horizon (r > r₊), and max |e_ψ| and max |ψ| outside the horizon, every 1M. Stable means finite to 200M with no growth:
  the energy-like norm and max |e_ψ| at 200M no larger than twice their values at 100M (after the shell has gone).
- **Convergence** (outside a radius of 2.5M from the hole's centre, outside the sponge): the L2 error against the exact
  stationary field at t = 100 and 200M, its order from the three grids (least-squares slope and per pair); and the
  three-grid self-convergence order on the shared points at t = 50, 100, 200M (reference = the finest grid,
  Richardson), which also covers t = 50M, when the shell is still present.
- **Order ≥ 3** in the rule is read as: both orders ≥ 3 at t = 100 and 200M (where the exact error still carries a remnant
  of the shell common to all grids, a floor, the self-convergence order decides) and the self-convergence order ≥ 3 at
  t = 50M.

## Predictions [guess], written before the runs

1. **E1q** (Szilágyi's quadratic normal fill) is stable at v = 0 and v = 0.3 on all three grids: the sphere is spacelike,
   so every characteristic leaves through it along the normal, and the ghost fill does not need the per-axis condition
   that stage 1 found empty for a = 0.7. Order: about 3 (quadratic extrapolation, local error O(h³) in the ghosts), so
   it may sit just at or below 3.
2. **E1c** (cubic): stable at v = 0; at v = 0.3 less certain (stage 1: higher fill orders were less safe in 1D). Order
   3–4 where stable.
3. **E3** (staircase, one-sided stencils, no outflow check): unstable (growth within 200M) on at least the finest grid at
   v = 0 already, because one-sided stencils along axes draw on directions in which characteristics enter the evolved
   region (the empty per-axis outflow set of stage 1), and the error grows like 1/h; if it is stable, its order is
   below 3 (copying Pretorius' and East's practice works with dissipation but is not known to converge at high order).
4. **Gate 2a outcome:** the Cartesian route goes on with E1 (E1q or E1c), with v = 0.3 the harder case.
5. The moving runs have errors 2–5 times larger than the runs at rest on the same grid, dominated by the uncovered
   points.
