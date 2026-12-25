# Stage 1: analysis (gate 1)

19 Dec 2026. Items 1–4 of the plan's stage 1 (`docs/plan.md`, Sec. 4), done on the laptop's processor with the Python tools
in `tools/` (numpy only, at most three processes). Marks as in the plan: **[checked]** computed here, **[read]** from a paper
or the software, **[guess]** an expectation. The predictions are the plan's, written before these computations. They are
quoted here unchanged.

| Tool | What it computes | Output |
|---|---|---|
| `tools/ks.py` | boosted Kerr–Schild metrics (one hole exactly, superposed holes by numerical inversion), lapse, shift, γ^ij | — |
| `tools/mask.py single` | item 1: M1's outflow set, Schwarzschild and a = 0.7, v ∈ {0, 0.1, 0.3, 0.5}, μ ∈ {0, 0.1, 0.25, 0.5}, h = M/10, M/20, M/40 | `mask_single.csv` |
| `tools/mask.py kerr` | item 1: the outflow set against the spin at rest | `kerr_threshold.txt` |
| `tools/mask.py binary` | item 2: superposed boosted Schwarzschild binary, d = 10M (v = 0.2 and 0.224) and a kinematic merger to d = 6M and 4M | `mask_binary.csv` |
| `tools/energy.py`, `tools/scan_1d.py` | item 3: the 1D model with a moving excision point, period maps and their spectral radii | `energy_1d.csv`, `scan_1d.csv`, `periodic_1d.csv` |
| `tools/cost.py` | item 4: the spacing required and its cost on the RTX 4090 | `cost.txt` |

**The outflow set** is computed as follows. An evolved point p may have an excised neighbour p + k s e_a, for k = 1..K and
s = ±1 along axis a, only if s(λ_± − ẋ_b^a) ≥ μ α√γ^aa for both λ_± = −β^a ± α√γ^aa. This is the plan's rule, called
"surface" below. K = 2 is the reach of the fourth-order stencils, and K = 3 was also run (with the shift term the stencils
reach three points). The variant "both" also requires s λ_± ≥ μ α√γ^aa in the grid frame. E is the largest set inside the
event horizon r_rest < r_+ with this property. The tools find it by removing offending excised points until nothing
changes. The property is closed under unions, so this procedure gives the largest set. Every configuration was computed for
27 sub-cell positions of the hole's centre relative to the grid (2 at h = M/40), and the smallest result over the positions
is reported. Extents are distances from the centre to the farthest excised point along the motion: "trailing" behind the
hole, "leading" ahead of it. "Chord" is the longest run of excised points along an axis, minimised over the three axes.

## Item 1: one boosted hole

### Schwarzschild **[checked]**

Smallest values over grid positions, K = 2. Columns are trailing extent / perpendicular extent / chord in points.

| h | v | surface, μ = 0 | surface, μ = 0.25 | both, μ = 0 | both, μ = 0.25 |
|---|---|---|---|---|---|
| M/10 | 0 | 0.35M / 0.50M / 8 | 0.25M / 0.35M / 6 | (= surface) | (= surface) |
| M/10 | 0.5 | 0.28M / 0.50M / 7 | 0.18M / 0.28M / 5 | 0.15M / 0.14M / 3 | 0.10M / 0.07M / 2 |
| M/20 | 0 | 0.38M / 0.53M / 16 | 0.25M / 0.35M / 11 | (= surface) | (= surface) |
| M/20 | 0.3 | 0.35M / 0.53M / 15 | 0.24M / 0.35M / 11 | 0.30M / 0.28M / 9 | 0.20M / 0.20M / 6 |
| M/20 | 0.5 | 0.33M / 0.53M / 14 | 0.20M / 0.35M / 10 | 0.20M / 0.16M / 5 | 0.14M / 0.11M / 4 |
| M/40 | 0 | 0.39M / 0.55M / 32 | 0.28M / 0.39M / 23 | (= surface) | (= surface) |
| M/40 | 0.1 | 0.39M / 0.55M / 32 | 0.28M / 0.39M / 23 | 0.39M / 0.44M / 27 | 0.28M / 0.32M / 19 |
| M/40 | 0.3 | 0.38M / 0.55M / 31 | 0.26M / 0.37M / 22 | 0.33M / 0.29M / 18 | 0.23M / 0.21M / 13 |
| M/40 | 0.5 | 0.34M / 0.55M / 28 | 0.23M / 0.35M / 20 | 0.24M / 0.16M / 11 | 0.15M / 0.11M / 8 |

At μ = 0.5 (surface) the values at M/40 are 0.16M / 0.25M / 15 for v = 0.5. The set is never empty for Schwarzschild, for any
v, μ, h or grid position.

- **At rest the set is a cube, not a diamond.** Its half-side converges to 0.39M (0.35, 0.375, 0.388 at M/10, M/20, M/40),
  so its corners lie at r ≈ 0.67M = 2M/3. This is the cube of Calabrese et al. 2003 (gr-qc/0302072): "side length smaller
  than 4√3M/9" (half-side 0.385M) **[read]**.
- **With the plan's rule the set hardly changes with v.** It stays symmetric between trailing and leading: at M/40 the extent
  along the motion goes 0.39 → 0.38 → 0.34M for v = 0 → 0.3 → 0.5, which is about the Lorentz contraction (√(1 − v²) =
  0.95, 0.87). The reason is that λ − ẋ_b is close to the rest-frame speed: the boost adds about v to both coordinate speeds,
  and the rule subtracts v again. The set does not vanish.
- **The grid-frame variant ("both") shrinks with v,** mostly in the directions perpendicular to the motion (0.55 → 0.16M at
  v = 0.5). It never vanishes either.
- K = 3 gives the same chords as K = 2 within one point (`mask_single.csv`). The one exception is the grid-frame variant at
  M/10, v = 0.5, μ = 0.5, where K = 3 empties the set; that variant is not recommended (item 3).

### Kerr, a = 0.7 **[checked]**

**The set is empty** for every v ∈ {0, 0.1, 0.3, 0.5}, every μ, both frames, K = 2 and 3, and every grid position at h =
M/10, M/20 and M/40, **already at rest**.

Scanning the spin at rest (`kerr_threshold.txt`, smallest over three grid positions):

| h | a = 0.1 | 0.125 | 0.15 | 0.175 | 0.2 | 0.7 |
|---|---|---|---|---|---|---|
| M/10 | 336 points | 168 | 168 | 0 | 0 | 0 |
| M/20 | 1820 | 1152 | 0 | 0 | 0 | 0 |

K = 1 gives the same numbers, so biased stencils on the second ring of points do not help. Finer grids make it worse: the
threshold falls from between 0.15 and 0.175 at M/10 to between 0.125 and 0.15 at M/20.

**Mechanism [guess]:** the ring singularity (radius a in the equatorial plane) must be excised. Close to it the frame
dragging makes both coordinate speeds along the tangential axis point the same way. At (x, y, z) = (0.76, 0, 0)M for a =
0.7, the speeds along y are +0.47 and +1.14 while along x both are inward, as wanted **[checked]**. So the faces and edges
of any staircase around the ring that face against the rotation have no outflow. Further out, the corner condition that
limits Schwarzschild to 2M/3 takes over. For a ≳ 0.15M the two regions no longer overlap.

The plan's fallback uses an r = const surface, which needs only the radial speeds. Those are inward between r_− and r_+
on Kerr–Schild slices **[read]** (plan, Sec. 3).

**Prediction (plan) [guess]:** "at v = 0 the set is the r < 2M/3 diamond the 0.11 work found; it shrinks on the trailing side
roughly in proportion to v and vanishes there for v ≳ 0.5 at μ = 0."

**Outcome:**
- Schwarzschild: a cube with corners at 2M/3, so right in size and wrong in shape. It does not shrink in proportion to v and
  does not vanish (refuted for the plan's rule). Only the grid-frame variant shrinks, and it does not vanish either.
- Kerr a = 0.7: the prediction did not consider spin. The set is empty at every speed.

## Item 2: superposed boosted binary **[checked]**

Two Schwarzschild holes (M each) at x = ±d/2, moving at ±v along y; extents are for the hole at +x, along the grid lines
through its centre. "Invalid" marks points where the superposed metric g = η + 2H₁l₁l₁ + 2H₂l₂l₂ is not Lorentzian with
a spacelike slice.

| d | v | h | surface, μ = 0: trailing / leading / outward | invalid region on the inner axis reaches r₁ = | invalid points left outside E |
|---|---|---|---|---|---|
| 10M | 0.2 | M/40 | 0.88M / 0.50M / 0.45M | 2.23M | 35 766 |
| 10M | 0.224 | M/40 | 0.93M / 0.50M / 0.45M | 2.30M | 53 438 |
| 6M | 0.289 | M/40 | 1.38M / 0.55M / 0.50M | 2.98M (the whole half-segment) | 1 377 715 |
| 4M | 0.354 | M/40 | 1.58M / 0.63M / 0.65M | 1.98M (the whole half-segment) | 551 137 |

- **The superposed data are not a spacetime metric between the holes.** On the axis of two holes at rest, the (t, x) block of
  g has determinant −1 + 16H₁H₂ with H_i = M/r_i. This follows from l₁ = (1, −1, 0, 0) and l₂ = (1, +1, 0, 0) there, and was
  checked numerically. So the metric is Riemannian wherever r₁r₂ < 16M². That condition holds for r₁ < 0.83M at d = 20M,
  r₁ < 1.16M at d = 15M, r₁ < 2.0M at d = 10M (exactly the horizon), and along the whole segment between the holes for
  d ≤ 8M. The boosts at d = 10M push it to 2.2–2.3M, outside the horizon.
- Such points cannot be evolved, so they must be excised. The outflow condition keeps E far inside them, which leaves
  thousands of invalid points to be evolved. **For superposed boosted Kerr–Schild data, no admissible M1 mask exists at d
  ≤ 10M, at any μ, in either frame.** The trailing and leading extents above include the excised invalid points, so they are
  not a clean measure of M1. Only the outward extent (0.45M at d = 10M) is free of them. It is slightly larger than the
  single hole's 0.39M.
- **Consequences for the plan (not changed here):**
  - P4 (the scalar on a kinematic merger) and R6 (superposed data) need a background that stays Lorentzian, for example a
    superposition attenuated near each hole, or a constraint-solved background.
  - The plan's assumption that "the scalar equation is well posed on it" does not hold for plain superposition at d ≤ 10M.
- **Prediction:** none was written for item 2.

## Item 3: the 1D model with a moving excision point

The model is ψ_tt + 2wψ_xt + w²ψ_xx = c²ψ_xx, with c = 1 and constant w < 0. The characteristic speeds are w ± c. The
evolved region is x ≥ x_b(t) = x_b0 + Vt, so the excised region lies to the left; this is the plan's P1 with constant flow.
Settings: RK4 at C = 0.25, h = 1, and the mask frozen during a step. When the surface has moved one cell (every 1/(|V|C)
steps), the first point is removed if V > 0 (leading edge), or a new point is uncovered and filled if V < 0 (trailing edge).
Kreiss–Oliger dissipation σδ⁶/64 is applied only where three points lie on both sides, as in `spacetime::gh`.

Three schemes, all fourth order inside:
- **sbp_wide:** the reduction Π = ψ_t + wD₁ψ with D₁ the diagonal-norm SBP (2,4) operator (checked in the tool: the
  summation-by-parts identity and the boundary order 2) and D₂ = D₁D₁. This is Calabrese's Method 3 with the wide second
  derivative.
- **pi_narrow:** the same reduction with the GH code's stencils (D1_F/D1_B/D1_C and the narrow D2_F/D2_B/D2_C of
  `spacetime::gh::stencils`).
- **gh:** the GH code's second-order form with its shift term, ψ_tt = −2wD₁ψ_t + (c² − w²)D₂ψ + w²δ⁶ψ/12.

### What is proved **[checked]**

For sbp_wide, take E = ½‖Π‖²_H + ½c²‖D₁ψ‖²_H. With M = D₁ᵀHD₁ (so D₁D₁ = H⁻¹(−M + BD₁)) and the SBP property HD₁ +
(HD₁)ᵀ = B, the semi-discrete scheme obeys the exact identity

  dE/dt = ½wΠ₀² − c²Π₀u₀ + ½c²w u₀² + (far-end terms),   u = D₁ψ,

on a fixed domain. The left boundary term is negative semi-definite if and only if w + c ≤ 0, which is the same as the
continuous problem's condition. This means outflow **in the grid frame**, not relative to the moving surface, because the
discrete domain does not move between events. With the narrow D₂ the identity picks up the extra term −c²w(D₁ψ)ᵀRψ, with
R = M_narrow − D₁ᵀHD₁, which has no sign. No estimate is available then.

The events break the estimate:
- Removing the first point changes the norm by (h/48)(−17e₀ − 42e₁ + 16e₂ − 6e₃ + e₄), where e_j is the energy density.
  The boundary stencils of D₁ψ also shift. Neither change has a sign.
- Uncovering a point adds its energy, from whatever the fill puts there.
- So **no fill is provably stable for a moving surface, at any speed**, which agrees with the literature (no proof exists,
  `docs/literature_check_2026-12-19.md`). The dissipation, restricted to points with three neighbours, is not proved
  dissipative in the H-norm either. Calabrese et al. 2004 give a boundary-adapted form that is **[read]**.

### What is computed **[checked]**

The coefficients are constant and dt/h is fixed. So the map over one period (the steps until the surface has moved one
cell, the event, then re-indexing) is a fixed matrix T that does not depend on h. Its spectral radius ρ decides stability:
- ρ > 1 means growth by ρ every 1/(|V|C) steps, a rate proportional to 1/h. It is unstable in the
  Gustafsson–Kreiss–Oliger sense.
- ρ ≤ 1 means stable. ρ = 1.0000 occurs where ψ = const, which is an exact solution, survives the fill.

Window of 64 points, with the far end a supersonic inflow carrying zero data. Full tables: `energy_1d.csv` and `scan_1d.csv`.

| Case (σ = 0.1 unless noted) | sbp_wide | pi_narrow | gh |
|---|---|---|---|
| fixed surface, w = −1.5 (speeds −2.5, −0.5) | 0.955 | 0.989 | **3.72** |
| fixed surface, w = −1.05 (speeds −2.05, −0.05) | 0.993 | **1.39** | **1.18** |
| leading edge, w = −0.8 (grid inflow +0.2), V = 0.1 (surface inflow) | **1.049** | **4.21** | **1.12** |
| leading edge, w = −0.8, V = 0.25 (surface outflow, margin 0.05) | 0.977 | **1.48** | 0.998 |
| leading edge, w = −0.8, V = 0.5 | 0.953 | 0.984 | 0.987 |
| leading edge, w = −1.5, V = 0.5, σ = 0 | **1.018** | 1.000 | **13.6** |

Interior check (periodic, von Neumann, `periodic_1d.csv`): the GH form without the shift term amplifies by 1.91 per step at
w = −1.5. This is Calabrese's instability, reproduced. With the term the amplification is 1.0000. The instability of "gh"
at a fixed surface therefore comes from its boundary rows. If the w² term is taken as D₁D₁ instead of D₂ + shift term, the
scheme is algebraically pi_narrow (ρ = 0.9998 at w = −1.5, σ = 0). That is, the GH form becomes stable at an outflow
surface once the ββ second derivative is the product of first derivatives near it.

**Trailing edge** (sbp_wide and pi_narrow, w = −1.5, σ = 0.1). The surface-frame margin is |V| = 0.5 − μ, so μ = 0.25,
0.17, 0.10, 0.06 and 0 for |V| = 0.25, 0.33, 0.40, 0.44 and 0.5, and μ < 0 beyond 0.5:

| fill | sbp_wide, ρ for \|V\| = 0.25 / 0.33 / 0.4 / 0.5 / 0.8 | pi_narrow, same |
|---|---|---|
| F1-1 (copy, East's neighbour average in 1D) | 0.968 / 0.987 / 0.995 / 1.000 / 0.991 | 0.992 / 0.997 / 0.999 / **1.004** / 0.991 |
| F1-2 (linear) | 0.968 / 0.987 / 0.995 / 1.000 / 1.000 | 0.992 / 0.997 / 0.999 / 1.000 / 1.000 |
| F1-3 (quadratic, Szilágyi's order) | 0.968 / 0.987 / 0.995 / 1.000 / 1.000 | 0.992 / 0.997 / 0.999 / 1.000 / 1.000 |
| F1-4 (cubic: Sperhake; "fourth order", Pretorius) | 0.969 / **1.37** / **1.51** / **1.24** / **1.33** | 0.992 / 0.997 / 0.999 / 1.000 / 1.000 |
| F1-5 (quartic) | **2.25** / **2.55** / **2.37** / **2.10** / **3.09** | 0.992 / **1.06** / **1.16** / **1.15** / 1.000 |
| F3 (one semi-Lagrangian step) | 0.968 / **1.12** / **1.12** / **1.06** / **1.07** | 0.992 / 0.997 / 0.999 / 1.000 / 1.001 |

With surface-frame inflow at every trailing speed (w = −1.05), sbp_wide stays stable only with F1-1. F1-2 grows slowly
(ρ up to 1.013), and F1-3 to F1-5 and F3 grow faster (1.02–2.6).

**Findings:**
1. **The GH code's second-order closure is unstable at a perfectly outflow surface when the shift exceeds light speed,** even
   at rest and in 1D (ρ = 3.7 at w = −1.5). No fill or dissipation changes this. The 0.11 work blamed the jagged corners
   for the growth of its one-sided scheme. This 1D result shows a second cause that has nothing to do with corners. The
   cure is to take the ββ term as D₁D₁ (Calabrese's Method 3) at the rows next to the mask. **Stage 2 must use the
   reduction there.**
2. **Leading edge (points removed):** the plan's surface-frame rule is enough with the SBP reduction (w = −0.8: grid-frame
   inflow, stable for V = 0.25 and 0.5, unstable for V = 0.1). The grid-frame variant is not needed.
3. **Trailing edge (points uncovered):** low-order fills (copy, linear, quadratic) are stable at every surface speed
   tested, with either reduction. Cubic and quartic extrapolation and F3 need a margin with the SBP operators (stable at μ =
   0.25, unstable at μ ≤ 0.17), while the GH stencils tolerate cubic and F3. High order is less safe, not more, as East &
   Ripley's remark and Goldberg & Tadmor's caveat for multi-stage schemes suggest **[read]**.
4. **F3 is not distinct from F1.** One step back, the foot of the fastest characteristic lies |λ|Δt ≤ Ch = 0.25h from the
   uncovered point, between it and the first evolved point. So the interpolation puts weight ≥ 0.75 on the refilled
   (extrapolated) value. In the period maps F3 behaves like F1-4. This answers the plan's open question in Sec. 3 (M2):
   F3 is distinct only if the past is traced back ≥ 1/C = 4 steps with stored history. In 1D, F2 (along the normal) is F1.

## Item 4: resolution and cost

**Required spacing [checked].** The rule is at least 4 points across the smallest excised extent.
- Schwarzschild, plan's rule: the smallest chord at v = 0.5 is about 0.68M at μ = 0 (28 points at M/40) and about 0.48M at
  μ = 0.25 (20 points), so h ≤ 0.16M (μ = 0.25). M/10 already gives 5–7 points. The mask is not what limits resolution;
  accuracy is (the 0.11 GH runs use 0.1M and 0.05M).
- Grid-frame variant at v = 0.5, μ = 0.25: chord 8 points at M/40 (0.18M), so h ≤ 0.06M.
- Kerr a ≥ 0.15M: no spacing works. The set is empty and gets emptier with resolution.

**Cost on the RTX 4090.** The GH guide on `feat/gh-excision` records no measured speed of the GH kernels: it has the tests,
the long-run results and the GPU's computational equivalence (identical to the last bit), but no timing **[read]**. Two recorded figures bracket the speed:
- **Upper:** the sGB guide on `feat/sgb` says its example run "takes about 12 minutes on an RTX 4090" **[read]**: 6 levels
  of 65³ points, finest 0.1M, t = 100M, Courant 0.25, two steps per parent step. That is 83 ns per point and right-hand side,
  including observers, refinement and the 11 × 11 solve that GH does not need **[checked]**.
- **Lower:** Z4c, 13.3 ns per point (commit d2ed3cd) **[read]**.

Binary on the GH tree (`cost.txt`): 8 levels of n³ points, finest boxes of half-width 3M around each hole, outer boundary
≥ 200M. The memory per point (1.15 kB, 24 fields × 8 B × 6 copies) is a **[guess]**:

| finest h | points | memory | hours per 100M (13.3 / 83 ns) |
|---|---|---|---|
| 0.1M | 2.3 M | 3 GB | 0.05 / 0.29 |
| M/16 | 9.1 M | 11 GB | 0.30 / 1.9 |
| 0.05M | 17.7 M | 20 GB | 0.73 / 4.6 |
| M/32 | 72 M | 83 GB | 4.8 / 30 |

A Schwarzschild-type mask at 0.1M–0.05M would be affordable on one card: under 5 hours per 100M even at the upper speed,
and within its 24 GB up to about 0.05M. The binary's remnant (χ ≈ 0.69, the orbiting-binary reproduction) has no Cartesian outflow set at any
spacing.

## Gate 1

**The plan's rule:** "If item 1 shows the Cartesian set vanishing for v ≤ 0.3 at every μ, gate 1 already recommends the
fallback."

**Recommendation: the fallback (comoving spherical shells).** Item 1's a = 0.7 hole, which the plan lists, has an empty
outflow set at every v (0 to 0.5), every μ, in both frames, on all three grids. In fact the set is empty for every spin
above about 0.15M at rest. The C3 remnant (χ ≈ 0.69) is such a hole. For Schwarzschild the Cartesian set survives at every
speed, so the rule is triggered by the spin, not by the motion.

For the Author and the independent review, three things the rule does not weigh:
- **The analysis is on Kerr–Schild slices,** as the plan specifies. In a dynamical (damped harmonic) gauge the interior shift
  is different, and so is the outflow set. Whether a gauge makes the Cartesian set non-empty around a spinning hole is
  untested. It would be the comoving-gauge item the plan keeps in reserve.
- **Simple excision (copying time derivatives, 0.11) does not use the outflow condition,** and is observed to hold Kerr a =
  0.7 at rest to 300M **[read]**. It is first or second order for moving holes **[read]**. It is a possible
  accuracy-for-stability trade, not a cure.
- **A hybrid in print:** Dailey, Zenginoğlu & Bernuzzi 2026 (arXiv:2612.12985) keep Cartesian grids and fill freshly
  uncovered points from a small comoving boundary-fitted shell, with scalar fields at v = 1/2 **[read]**. It sits between
  the plan's route and its fallback.

Independent of the route, stage 2 needs two changes:
- The reduction (ββ term as D₁D₁) next to any excision boundary in the second-order GH form (item 3, finding 1).
- A Lorentzian binary background for P4/R6 instead of plain superposition (item 2).
