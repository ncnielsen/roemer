# Comoving spherical shells: the plan (draft 2 of the project's plan, stage S1)

23 Dec 2026, written by an AI assistant for the Author. It replaces Sections 3–4 of `plan.md` for the route; the problem, the
criteria C1–C3 and decisions of `plan.md` stand unchanged. Marks: **[checked]** computed here, **[read]** from a paper
(`literature_shells_2026-12-23.md`), **[guess]** an expectation. Everything in Section 6 was committed before any code.

## 1. The idea in five lines

Each hole gets a spherical grid: a shell from inside the horizon to a little outside it. The shell moves with the hole.
Its inner edge is a smooth sphere where every signal leaves the grid, so nothing has to be prescribed there. The Cartesian
grid has a hole cut out under the shell. The two grids overlap and give each other their missing edge points by
interpolation. A Cartesian point that the moving hole uncovers already has a value from the shell: nothing is extrapolated.

## 2. The design to be tested

| Piece | Choice | Why |
|---|---|---|
| Angular grid | six inflated-cube patches with equal angles, points at cell centres | no poles; one-dimensional interpolation between patches **[read]** |
| Fields | inertial Cartesian components, on the shell as on the grid | no transformation between grids; the solver's point-wise equations can be reused |
| Radial extent (hole of mass m, spin 0.7) | inner edge 1.3m, Cartesian cut 2.0m, outer edge 2.55m | see below; the same physical size on every grid |
| Spacing | radial = h; angular π/(4n) at h = m/n, i.e. 1.02h at the inner edge and 2.0h at the outer | equal to the Cartesian step, see Section 3 |
| Differences | centred, fourth order, as the solver; first order in time with Calabrese's variable (as rounds 2a–2c) | comparable with the earlier rounds |
| Inner edge | three radial ghost points by extrapolation (five points, degree 4), centred differences up to the edge | Thornburg's treatment **[read]** |
| Joining | degree-5 (six points per direction) interpolation into three layers of ghost points, both ways, at every Runge–Kutta stage at the current positions | Thornburg, Pollney et al., Dailey et al. **[read]** |
| Which points are read | Cartesian ghosts read shell points; shell ghosts read only evolved Cartesian points | no system of equations to solve; no point waits for itself |
| Dissipation | Kreiss–Oliger, σ = 0.1 on both grids | overlapping grids need some **[read]** |
| Time step | one step for both, 0.25h, RK4 | no interpolation in time |

**Motion.** x = c(t) + ξ. On the shell ∂_t|_ξ u = ∂_t|_x u + ċ·∇u: one extra advection term, nothing else. No rotation.

**Where the inner edge may lie** (`tools/shell_design.py`, `results/shells/design_numbers.md`) **[checked]**. The margin is the
speed with which the slowest signal crosses the sphere inwards, in units of the speed of light:

| Sphere radius / m | 0.8 | 1.0 | 1.1 | 1.3 | 1.5 | 1.7 | 1.8 |
|---|---|---|---|---|---|---|---|
| at rest, spin 0.7 | 0.030 | 0.111 | 0.113 | 0.087 | 0.045 | 0.003 | −0.018 |
| at rest, spin 0.9 | −0.717 | −0.063 | −0.014 | 0.009 | −0.010 | −0.042 | −0.059 |
| boosted to 0.5, spin 0.7, round | −0.058 | 0.012 | 0.015 | 0.004 | −0.025 | −0.058 | −0.074 |
| boosted to 0.5, spin 0.7, contracted along the motion | 0.019 | 0.072 | 0.076 | 0.064 | 0.037 | 0.003 | −0.016 |

Three consequences:
- If the shell follows the hole, motion alone does not spoil the edge. For a truly boosted hole the sphere must be contracted
  along the motion like the hole itself; a round one has almost no margin at half the speed of light. Speeds before merger are
  lower, but C1 asks for 0.5.
- The margin at 1.3m is 0.087. The shell may lag behind the hole's speed by at most that much. It must be steered (SpEC's
  lesson **[read]**).
- For spin 0.9 a round sphere barely works; the shell should then follow Kerr–Schild's oblate surfaces.

**What the model problem does not show.** (a) The model hole is shifted, not Lorentz-boosted; in the shell's own frame
the model equation is then exactly the one at rest, and motion enters only through the joining. So the extra advection term
needs its own test (T5). (b) The solver evolves g and ∂_t g, not Calabrese's variable, and needs its shift-term cure where the
shift exceeds light speed; whether that cure works in shell coordinates is a stage-S3 question.

## 3. Time step and cost

- **The feared small time step does not occur** for this shell **[checked]**. The sum of speed over spacing, times h, is 2.96 on the shell
  (32 cells per 90°, h = m/16) and 3.10 on the Cartesian grid at 2m. The warning recorded in `plan.md`, Section 5, holds for shells
  that reach deep inside or have finer angles than needed: with 1.1m and 40 cells the sum is 3.95.
- **Points [checked]:** 135 000 evolved shell points per hole at h = m/16 for the 1.3m-thick shell, against 913 000 in a box of 97³:
  15 %, plus about as many ghost points.
- **Work [guess]:** a curvilinear point costs 1.5–2 times a Cartesian one, so 25–30 % more for the finest level, plus interpolation
  (216 numbers per ghost point; about 40 000 ghost points). In all perhaps 1.4–1.7 times the finest level's cost.
- **On the RTX 4090:** stage 1's estimate for a binary at h = m/16 on Kerr–Schild slices was 0.3 to 1.9 h per 100M without
  shells; with them about 0.5 to 3 h **[guess]**. A run of C3 (some hundreds of M) stays within a day.

## 4. Same results on processor and graphics card; the refinement tree

- **Identical results.** Interpolation is a weighted sum in a fixed order: identical if the weights are. The weights need
  arctan, which differs between processor and card. So the processor computes positions and weights once per stage and sends them,
  or arctan is written in basic operations, as the solver already does for the logarithm. Each ghost point is written once and reads evolved points
  only, so order and division among cards do not matter.
- **Refinement tree.** The shell belongs to the finest level that covers the hole and takes that level's step. That level's Cartesian
  points under the shell are ghosts or unused; coarser levels treat the region as the solver's excised region today
  (never read by prolongation). The box must follow the hole so that shell and overlap stay inside the finest level.
- **Several cards.** A shell is about 15 % of a box: keep each whole on the card that holds the hole. The overlap is the only traffic.

## 5. The merger, and the main risks

1. **Geometry at merger: the largest risk.** For equal masses (m = M/2) the Cartesian cuts touch at a separation of 2.0M and the excised spheres at 1.3M.
   The new single sphere must contain both old ones (radius d/2 + 0.65M) and still lie in the remnant's outflow window
   (0.8–1.7 of its mass at spin 0.7). At d = 2.0M that means 1.65M: at the limit. At d = 1.4M it is 1.35M: comfortable. So the two shells
   must probably **overlap each other** for a while, and exchange data directly. Finer grids allow thinner shells
   (at least 6h between edge and cut, 4h between cut and outer edge), but thin shells are where overlapping grids become unstable **[read]**.
   Where the common horizon first forms in roemer's coordinates is not known.
2. **Outflow through the merger.** Horizons distort; SpEC needed control of shape and size, and a suitable gauge **[read]**. We have none of that yet.
3. **No proof** covers overlap in three dimensions with centred differences; long-time instability from the joining is the likeliest failure of S2.
4. **The second-order system** (Section 2, (b)).
5. **Constraints** are not exactly preserved by interpolation; C1 measures it.

### Alternatives

| Alternative | For | Against |
|---|---|---|
| Penalty terms on touching blocks, everything comoving (Pazos et al.) | proved for linear systems; six orbits done | first-order system (50 fields or more), and gives up the refinement tree |
| Penalty terms with an embedded cut and a moving shell (Dailey et al.) | orders 3–5 at half light speed | first-order system, upwind operators; not done for Einstein's equations. **The first fallback if joining by interpolation is unstable** |
| Polar grid with filter | one patch | filter over whole circles; poor fit for cards |
| **A Cartesian box that moves with the hole**, cut at rest in the box, joined to the coarser grid by interpolation | no spherical patches; no uncovered points; at rest the normal fill was stable at order 3.3–3.4 (round 2b); reuses today's excision | **still a jagged cut**, which the binding rule closes. Not pursued here. Named because it removes exactly what failed (uncovering), and the Author may want to know |
| Punctures (moving-puncture gauge), as roemer's Z4c does today | works through merger | not generalized harmonic; does not serve scalar–Gauss–Bonnet in the solver's form |

## 6. Stage S2: tests, marks, predictions, stopping rules

Model problem as rounds 2a–2c: massless scalar field on Kerr–Schild, spin 0.7, exact stationary field, box half-width 5M, sponge
1.5M. Motion c = sin(0.3t), peak speed 0.3. Grids h = M/8, M/12, M/16 on the laptop; M/12, M/16, M/24 on the large machine.

**Cheapest first:**

| | Test | Mark |
|---|---|---|
| T0 | right-hand side and interpolation on the exact field | converge at order ≥ 3.5 away from the inner edge |
| T1 | shell alone at rest, exact values at its outer ghosts, 200M | stable; order ≥ 3 |
| T2 | shell + Cartesian grid at rest, 200M | stable; order ≥ 3 |
| T3 | the same, moving at up to 0.3, 200M | stable; order ≥ 3 |
| T4 | controls: T1 with the inner edge at 2.2M and at 3.0M, where signals enter | at least one must fail "stable" or "order ≥ 3" |
| T5 | hole at rest, shell swinging: at peak speed 0.05 (inside the margin 0.087) and 0.3 (outside) | 0.05 stable, order ≥ 3; 0.3 must fail |

**Measures**, fixed here. *Energy error*: the square root of ∫(e_P² + |∇e_ψ|²) outside the horizon, counted once (shell inside radius 2.0M, Cartesian
outside). *Far error*: RMS of e_ψ outside 2.5M and outside the sponge, as before. *Stable*: finite, and the largest energy error during the last 21M
(one swing) at most twice the largest during the 21M that end at half time (the earlier rounds bounded the energy at twice, so an error at 1.41; both are reported). *Order*: from the root mean square in time over the second half
of the run; **both** measures, finest pair and least squares over three grids, ≥ 3. Instantaneous orders are shown too.

**Variants allowed, no others:** V0 as designed; V1 dissipation 0.3; V2 four-point (cubic) extrapolation at the inner edge. V1 and V2
are tried only if V0 fails, on M/8 and M/12 first.

**Stopping rules.**
- R1. T1 fails for V0–V2 → the shell itself is unsound; stop the route.
- R2. T2 fails for V0–V2 → joining by interpolation is unsound with these differences; stop. Report the penalty-term alternative with its cost.
- R3. T3 fails in stability for V0–V2 → stop, as R2. T3 stable but order between 2.5 and 3 → no further rounds; the Author decides.
- R4. Neither control in T4 fails, or T5 at 0.3 passes → the tests cannot tell good from bad; no conclusion until that is understood.
- R5. S2 passes only if T1–T5 meet their marks **and** T3 is confirmed on M/12, M/16, M/24 to 200M on the large machine.

**Predictions [guess].** T1 passes, order about 4 (90 %). T2 passes, order 3.5–4 (80 %). T3 stable (75 %), order 3–4 (65 %); the energy error at M/16 below
E1c's 1.0×10⁻⁴ (55 %), since the near-hole error is no longer made at a jagged edge. The control at 3.0M grows steadily; the one at 2.2M may only drift, because
the entering signals are slow. T5 at 0.3 blows up or loses convergence. All of S2 with V0: 55 %; with a variant: 65 %.

## 7. Later stages

Time is the assistant's own working time including the runs named. Rounds 2a–2c took 1.5 to 7 hours each by the log, mostly runs.

| Stage | What | Stops if | Success, given the one before [guess] | Time [guess] |
|---|---|---|---|---|
| S2 | this section 6 | R1–R4 | 65 % | 2–4 h here, plus one night on the large machine |
| S3 | full equations in this crate (one shell, one box; the solver's point-wise right-hand side): a hole at rest, then boosted to 0.1, 0.3, 0.5: **C1** | at rest unstable within 100M on two grids after the solver's shift-term cure and one change of variable | 55 % | 1–2 days |
| S4 | two shells, shells overlapping each other, one new shell: first the scalar field on two prescribed holes, then head-on **C2** | no sphere fits (Section 5, risk 1) at any affordable spacing: found first, on paper, with the horizon finder | 45 % | 3–5 days |
| S5 | in the solver: tree, cards, orbit **C3** | gate C2 | 50 % | 1–2 weeks |

**Honest summary.** S2 is likely to work. Reaching C1 has perhaps a 35 % chance, and C3 about 8–10 %, multiplying the column. The route is worth S2 and S3
because they are cheap and C1 alone is useful (one moving hole, e.g. with matter or a light one). It is not yet worth work in the solver. If S2
fails by R2 or R3, I would not try more joinings; I would put to the Author the comoving Cartesian box, or a
first-order system with penalty terms.
