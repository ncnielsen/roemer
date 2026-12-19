# Moving excision through a binary's merger: research plan

Draft 1, 19 Dec 2026, written by an AI assistant at the Author's request after a discussion with him. Roadmap item **2n-b**
(a numerical-methods study, not a coding task). The Author's decisions of 19 Dec 2026, 15:18: (1) plain general relativity
first, scalar–Gauss–Bonnet only once the GR merger works; (2) the Cartesian route, with comoving spherical shells as the
fallback; (3) start now (stages 0–2 need only a processor and don't touch the release work).

Marks: **[checked]** computed or run, **[read]** taken from a paper's text or the software, **[guess]** an expectation to
be tested. Predictions and decision rules are written down before the tests they judge (as in the studies).

## 1. The problem

0.11 ships generalized harmonic (GH) in second-order form with excision of a sphere for holes at rest and slowly moving
ones (`feat/gh-excision`, `iconia/gh-shift-term` at ceaa523) **[read]**:

- simple excision (Alcubierre & Brügmann 2001: time derivatives copied along the outward diagonal), the excised shell
  refilled after every step by cubic extrapolation along the grid line most nearly away from the centre;
- with `[evolution.gh] shift_term = true` (Calabrese 2004, gr-qc/0410062, Method 3: the second-order form's instability
  where the shift exceeds light speed) excised Schwarzschild is stable to 100M at h = 0.1M and 0.05M, order 3.8 (error)
  and 4.1 (constraints) (coordination, 19 Dec 14:26);
- one-sided stencils along a grid axis need **both** characteristic speeds along that axis, −β^a ± α√γ^aa, to point into
  the excised region; on Kerr–Schild slices this fails at the corners of the jagged surface unless r < 2M/3 (module
  docs of `spacetime::gh::excision`) **[read]**.

A binary adds three problems the at-rest scheme never meets:

1. **Outflow on a moving, jagged surface.** The excision condition is that every characteristic leaves the evolved region
   through the excision surface. For a moving surface the speeds are taken relative to the surface; SpEC enforces this with
   a control system because staying inside the apparent horizon is not enough (Hemberger et al. 2013, arXiv:1211.6079,
   Sec. 5.1) **[read]**.
2. **Uncovered points.** Points the trailing edge leaves behind need values. Pretorius fills them by fourth-order
   extrapolation from neighbouring exterior points (gr-qc/0407110) **[read]**; East & Ripley extrapolate along the
   surface normal (arXiv:2011.03547, Sec. III C) **[read]**; others extrapolate onto the trailing edge (Calabrese &
   Neilsen, gr-qc/0308008) **[read]**.
3. **Topology change at merger.** Two excised regions become one inside the common horizon.

## 2. What "cracked" means (fixed now, before any test)

| | Test | Criterion |
|---|---|---|
| C1 | One boosted Kerr–Schild hole (an exact solution) crossing the grid at v = 0.5 for 100M | error against the exact solution converges at order ≥ 3 on three grids; constraints bounded (no growth over the last 50M beyond 2× their value at 50M) |
| C2 | Head-on collision from rest | E_rad/M and the remnant's M_irr equal roemer's puncture result for the same physical set-up within the larger of the two runs' resolution errors |
| C3 | Equal-mass, non-spinning quasi-circular binary through merger and ringdown | remnant M_f/M and χ_f and the (2,2) waveform's phase over the last 2 orbits agree with SXS within the errors Study 3 obtained with punctures (M_H/M 0.9515 vs 0.9516, χ 0.6875 vs 0.6864) |

C1 can be failed for reasons unrelated to merger, C2 adds the topology change without orbital motion, C3 is the full case.
Plain GR throughout; sGB starts only after C3 (decision 1).

## 3. The approach (Cartesian; decision 2)

Each of the three problems gets its own mechanism and its own test, so a failure points at its cause.

**M1 — the outflow mask.** Instead of a sphere at a fixed fraction of the horizon, the excised set E is recomputed every step
from local speeds: an evolved point p may lack neighbours in direction s ∈ {+1, −1} along axis a only if

  s · (λ_± − ẋ_b^a) ≥ μ · α√γ^aa  for both λ_± = −β^a ± α√γ^aa,

where ẋ_b is the local velocity of the surface (from the tracked horizon centre) and μ ≥ 0 a margin; and E lies inside the
apparent horizon by at least δ. E is the largest set with those properties, grown by morphological steps from the
horizon's interior. This is SpEC's characteristic-speed control done point by point on a Cartesian grid. It adapts to motion
(the boost adds outflow on the leading side and removes it on the trailing side) and joins the two regions at merger without
special geometry.

**M2 — filling uncovered points.** Three candidates, compared on the same tests:

- F1 fourth-order extrapolation along the grid line (Pretorius);
- F2 extrapolation along the surface normal, interpolated (East & Ripley);
- F3 characteristic fill: the uncovered point is inside the horizon, where all characteristics move inward, so its past
  domain of dependence lies at larger r. Its value is advanced one step from there (a semi-Lagrangian/Lax–Wendroff step
  from the refilled shell and the nearest evolved points) instead of extrapolated in space. **[guess]** Whether the past
  domain of dependence really lies in evolved points (and not in the refilled shell) depends on how far the surface moves
  per step; stage 1 decides whether F3 is distinct from F1/F2 at all.

The surface moves by v·Δt/h = v·C cells per step (C the Courant factor, 0.25): about 0.1 cell for v = 0.5, so a point is
uncovered at most once and only at full steps (never inside a Runge–Kutta step). The mask is frozen during a step.

**M3 — grow-only merger.** Removing points is safe; uncovering is the hard part. When the common apparent horizon is found,
E becomes E₁ ∪ E₂ ∪ (the outflow set inside the common horizon), recomputed by M1; during the merger no point is uncovered.
Afterwards E relaxes to one region as the remnant settles, and the boxes recentre.

**Refinement.** Excision only on the finest levels covering a hole; coarser levels mark the points a finer level excises;
prolongation and restriction never read excised or refilled points (one-sided operators next to E); the mask is updated only
at the times the levels are synchronised (Berger–Oliger).

**Fallback (decision 2): comoving spherical shells.** If stage 2 shows the jagged surface cannot be kept outflow at
affordable resolution: a cubed-sphere shell per hole, overlapping the Cartesian levels as moving overset grids, with an
r = const inner boundary (only the radial speeds matter: r < 2M on Kerr–Schild instead of 2M/3) and penalty interfaces
(Thornburg, gr-qc/0404059; Schnetter, Diener, Dorband & Tiglio, gr-qc/0602104; Calabrese & Neilsen) **[read]**; at merger two
shells replaced by one, as SpEC's ringdown transition. Not started unless gate 2 says so.

**Not taken.** A comoving gauge (Brügmann, Tichy & Jansen 2004, PRL 92, 211101) **[read]** is kept in reserve: in GH a single
rotating frame was found generically unstable (Scheel et al. 2006, gr-qc/0607056) **[read]**, and a local version (shift
control only within a bubble around each hole) is untested; revisit if M1–M3 fail on C3 only. Turducken (Brown et al. 2007,
arXiv:0707.3101) **[read]** needs a singularity-avoiding gauge, not harmonic slicing.

## 4. Stages and gates

| Stage | What | Where | Gate |
|---|---|---|---|
| 0 | Literature check | — | Gate 0: summary in `docs/literature_check_<date>.md` |
| 1 | Analysis: speeds and mask sizes; the energy estimate of the closure in 1D/2D | `tools/`, paper | Gate 1: predicted mask sizes and the resolution they require, before stage 2 |
| 2 | Model problems (own code in the study's crate) | processor | **Gate 2: Cartesian route or fallback** |
| 3 | Full GH: boosted Kerr–Schild (C1), then head-on (C2) | solver (software changes through its tests) | Gate 3 |
| 4 | Orbit through merger (C3) | solver, GPU | Gate 4: the study's result |

Gates go to an independent review (a fresh session that has not seen the work), numbers first, readings last.

### Stage 0: literature

Read and summarise, for each: what moves, how outflow is ensured, how uncovered points are filled, what happens at merger,
what is proved and what is observed.

- Pretorius 2005 (gr-qc/0507014), 2006 (gr-qc/0602115) and gr-qc/0407110 (the excision algorithm, the extrapolation order).
- Szilágyi, Pollney, Rezzolla, Thornburg & Winicour 2007 (gr-qc/0612150): explicit FD harmonic code with excision, theory
  of the boundary.
- East and collaborators' code papers (moving excision through merger in GH with refinement), and East & Ripley 2021 Sec. III C.
- Calabrese, Lehner, Reula, Sarbach & Tiglio 2004 (gr-qc/0308007, CQG 21, 5735): SBP and dissipation for domains with
  excised cubic regions; Calabrese et al. gr-qc/0302072.
- Calabrese & Neilsen 2004 (gr-qc/0308008); Thornburg 2004 (gr-qc/0404059).
- Hemberger et al. 2013 (arXiv:1211.6079): the control systems, esp. characteristic-speed control and the transition at merger.
- Shoemaker et al. 2003 (moving black holes via singularity excision, gr-qc/0301111); Sperhake et al. (excised head-on).
- Calabrese 2004 (gr-qc/0410062): the second-order instability and its cures (the shift term in use).
- Search: has anyone proved stability of a *moving* jagged excision boundary, or compared fill methods?

### Stage 1: analysis

1. For boosted Kerr–Schild (Schwarzschild, then a = 0.7), as a function of v ∈ {0, 0.1, 0.3, 0.5} and the margin μ: the
   outflow set of M1 on grids h = M/10, M/20, M/40; its smallest extent on the trailing side; whether it is empty anywhere.
   **Prediction [guess]:** at v = 0 the set is the r < 2M/3 diamond the 0.11 work found; it shrinks on the trailing side
   roughly in proportion to v and vanishes there for v ≳ 0.5 at μ = 0. If it vanishes, plain M1 cannot work for orbital speeds
   and the remedy is either a wider stencil choice (biased rather than fully one-sided where only one speed is outgoing) or
   the fallback.
2. The same along a superposed boosted Kerr–Schild binary on a prescribed quasi-circular orbit (separation 10M, v ≈ 0.2), at
   the closest approach of a "kinematic merger".
3. The semi-discrete energy estimate for the 1D wave equation in second-order form with a moving excision point and each
   fill F1–F3 (SBP operators of Mattsson & Nordström for second derivatives; Calabrese et al. 2004 for the excised domain):
   which closures are provably stable for which surface speeds.
4. The required resolution: points across the smallest excised extent ≥ 4 (so that one-sided stencils fit); the spacing that
   follows, and its cost on the RTX 4090 (from the GH GPU kernel's measured speed).

Gate 1 records the numbers. If item 1 shows the Cartesian set vanishing for v ≤ 0.3 at every μ, gate 1 already recommends
the fallback.

### Stage 2: model problems

Own code in `studies/moving-excision/` (crate `moving-excision`, CPU, fourth-order FD with the same stencils and
dissipation as the GH branch, RK4 at C = 0.25). Each problem: three resolutions, F1–F3, with and without M1's mask.

| | Problem | Exact or reference | Measures |
|---|---|---|---|
| P1 | 1D: (∂_t + v(x − Vt)∂_x)²ψ = c²∂_x²ψ with a supersonic sink (|v| > c inside), moving at V = 0.1…0.5 | travelling-wave solutions; long-time energy | stability to t = 1000 crossing times; order |
| P2 | 2D scalar waves on the acoustic metric of a draining vortex (Unruh: v_r = −A/r, v_θ = B/r; horizon r = A/c), the flow translated at velocity V | the stationary-vortex solution in the moving frame; quasi-normal ringing frequencies of the vortex (literature) | stability; order; QNM frequency to 1 % |
| P3 | 3D massless scalar on a boosted Kerr–Schild hole, v = 0.1…0.5 | the same field in the hole's rest frame (a stationary solution, transformed) | stability to 200M; order; mask size against stage 1 |
| P4 | 3D massless scalar on two superposed boosted Kerr–Schild holes on prescribed orbits that bring the horizons together ("kinematic merger"; the metric is not a solution of Einstein's equations, but the scalar equation is well posed on it) | convergence in resolution | M3's joining of the masks; no uncovered point during the joining; stability through and 100M after |

**Predictions [guess], before the runs:** F1 and F2 stable for V ≤ 0.3 in P1–P3, unstable or less accurate at 0.5 on the
trailing edge; F3 equal to or better than F2 where stage 1 shows it is distinct; M1 necessary in P3 for v ≥ 0.3 (without it the
fixed sphere loses outflow on the trailing corners); P4 passes if P3 passes (the joining only removes points).

**Gate 2 (decision rule):** the Cartesian route goes to stage 3 if P3 at v = 0.5 and P4 are stable to their end times on all
three grids with order ≥ 3 for at least one fill method at a resolution stage 1 shows affordable for a binary on the RTX 4090.
Otherwise the fallback (comoving shells) is planned as draft 2 of this file.

### Stage 3: full GH (C1, C2)

Software (through the solver's tests; CPU = GPU bit for bit; the golden set unchanged):

| | Piece | Accepted when |
|---|---|---|
| R1 | Boosted Kerr–Schild data for GH (Schwarzschild and Kerr, any velocity) and the exact solution at later times for comparison | the data satisfy the constraints to round-off; v = 0 equals the existing Kerr–Schild data bit for bit |
| R2 | M1's mask recomputed at synchronised steps, with the surface velocity from the horizon tracker; the copy/one-sided treatment per point by the mask | the at-rest results (ceaa523's tests) unchanged bit for bit when the mask equals the sphere |
| R3 | The chosen fill (from gate 2) for uncovered points | P1–P3's convergence reproduced inside the solver on its scalar testbed |
| R4 | Mask-aware prolongation and restriction; mask updates at synchronisation | a moving hole crossing a refinement boundary: constraints no larger than without the crossing |
| R5 | M3's grow-only merger with the common-horizon finder | a head-on: no uncovered point between the common horizon's first detection and the end |
| R6 | Binary data: superposed boosted Kerr–Schild with constraint damping first; an excision-based XCTS solve (7d's solver) only if C2/C3 need cleaner data | constraint violation decays to the level of the single-hole runs within 50M |

Runs: C1 at v = 0.1, 0.3, 0.5 (three grids each, 100M); C2 head-on from rest at separation d = 10M (and the same set-up with
punctures for the comparison), three grids.

### Stage 4: orbit through merger (C3)

Equal-mass non-spinning, separation ~10M, superposed boosted Kerr–Schild data (R6), through merger and 100M of ringdown, three
grids on the RTX 4090 (cost estimated in stage 1). Comparison against SXS as Study 3 did.

## 5. Risks

- **The mask may be too small.** If outflow on the jagged surface only holds deep inside (r ≲ 2M/3 or less on the trailing
  side), the resolution near each hole may be unaffordable. Stage 1 answers this on paper before code.
- **sGB pulls the other way** (for later): the theory can turn elliptic just inside the horizon, so East & Ripley shrink their
  excision ellipsoid by 15–25 % and need smaller buffers as the coupling grows (plan_5k_sgb.md, Risks) **[read]**. A deep
  mask (M1) and sGB's need to stay near the horizon may not both fit; that is why GR comes first.
- **The shift-term cure must survive moving masks.** The term acts where the shift exceeds light speed; a moving mask changes
  where one-sided stencils sit relative to that region.
- **Superposed data** carry junk and constraint violation; constraint damping must remove it before the excision is judged.

- **The fallback's own costs** (an experienced NR researcher, private correspondence, 19 Dec 2026): spherical shells
  restrict the time step (the angular spacing r·Δθ at small r is far below the Cartesian h), and curvilinear block
  elements bring problems that box-in-box Cartesian refinement does not have (interfaces, refinement, load balance).
  Stage 2a's Cartesian alternatives are therefore worth exhausting first; if the fallback is chosen, gate 2's cost
  estimate must include the shells' time step (or local time stepping).

## 6. Coordination

The iconia session owns the at-rest excision stability (coordination, 19 Dec 12:55). This study starts with stages 0–2 on a
processor and changes no solver code until stage 3; stage 3's pieces build on whatever the at-rest scheme is when 0.11 is
merged. Who runs it is for the coordinator (coordination.md) and the Author.

## 7. Layout

```
studies/moving-excision/
  README.md
  docs/plan.md                 this file
  docs/literature_check_<date>.md   stage 0
  tools/                       stage 1 (speed and mask analysis)
  Cargo.toml src/ examples/    stage 2's model problems (added when stage 2 starts)
  results/                     per stage, README.md each
```
