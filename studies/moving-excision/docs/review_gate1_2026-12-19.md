# Independent review of gate 1 (moving-excision study), 19 Dec 2026

Reviewer: a fresh session that had not seen the study before, working for the Author. Read-only apart from this file.
Inputs: `docs/plan.md`, `docs/literature_check_2026-12-19.md`, `results/stage1/README.md` and its CSVs, `tools/*.py`.
Independent scripts (own Kerr–Schild implementation and own outflow-set code; the study's tools only where stated) are in
the reviewer's scratch directory (`me_review/kerr.py`, `kerr2.py`, `sphere.py`, `binary.py`, `binary2.py`, `loc1d.py`,
`far1d.py`); they are not part of the repository. Numbers first, readings last, as the plan asks.

## Verdict

**Supported with conditions.** The number that triggers the plan's rule is correct: on Kerr–Schild slices the per-axis
outflow set (M1) is empty for a = 0.7 at rest, and it first empties at a ≈ 0.14–0.16M at h = M/20. By the plan's
literal rule, gate 1 recommends the fallback. Two other headline findings of stage 1 do not survive checking, though, and
the evidence rules out **M1 as specified** (one-sided stencils along each grid axis). It does not rule out Cartesian
excision of spinning holes in general. Conditions:

1. Withdraw item 3, finding 1 ("the GH second-order closure is unstable at a perfectly outflow surface, ρ = 3.7"). It
   comes from the far end of the test window, not from the excision surface (check 3).
2. Reword item 2. Superposed boosted Kerr–Schild data fail to be Lorentzian only because the lapse is taken from the
   superposed 4-metric. Choose the lapse separately and the metric is Lorentzian, and an M1 mask exists at d = 10M
   (check 2).
3. Record the gate as "M1 fails for spin ≳ 0.15M; fallback recommended by the rule". Before the shells are designed,
   weigh the Cartesian closures that rely on the surface normal instead of the grid axes (readings, below). The
   literature the study itself collected shows such codes taking a χ ≈ 0.7 remnant through merger.

## 1. Kerr–Schild speeds and the outflow set

**Metric, re-derived.** g_ab = η_ab + 2H l_a l_b with H = M r³/(r⁴ + a²z²) and
l_a = (1, (rx + ay)/(r² + a²), (ry − ax)/(r² + a²), z/r). Because l is null, g^ab = η^ab − 2H l^a l^b, which gives

- α² = 1/(1 + 2H),
- β^i = 2H l_i/(1 + 2H),
- γ^ij = δ^ij − 2H l_i l_j/(1 + 2H).

The speeds along axis a are −β^a ± α√γ^aa. `ks.py` agrees: it builds the same inverse and reads α, β and γ^ij off it.
At (0.76, 0, 0)M with a = 0.7, my code and `ks.py` agree to every digit:

| axis | speeds |
|---|---|
| x | (−0.674, −0.005) |
| y | (+0.619, +0.986) |
| z | (−0.359, +0.359) |

The README quotes +0.47 and +1.14 along y for this point. These do not match its own tool, a minor error in the text.
The qualitative statement (both speeds point the same way along the tangential axis) stands.

**Schwarzschild cube.** Analytically, an evolved point next to a face perpendicular to x needs β^x ≥ α√γ^xx. With
f = 2M/r this is n_x² f ≥ 1, where n_x is the x-component of the unit radial vector x^i/r. At a corner of a cube with
half-side s, n_x² = 1/3, so s ≤ 2M/(3√3) = 0.385M. This is Calabrese et al.'s side 4√3M/9, with corners at 2M/3.
Confirmed. My code at grid offset 0 gives:

- half-side 0.40M at h = M/10, M/20 and M/40;
- farthest excised corner at r = 0.693M (the condition is tested at the evolved neighbours, one cell out).

The study's 0.35/0.375/0.388M (smallest over offsets) is consistent with this.

**Criterion in `mask.py`.** It is exactly the plan's M1 rule:

- s(λ_± − ẋ_b^a) ≥ μα√γ^aa for both speeds, imposed on every evolved point within K points of an excised point
  along the axis;
- E is restricted to r < r_+, with the plan's margin δ = 0. This is slightly looser than the plan;
- for a hole at rest, ẋ_b = 0, so the surface-frame and grid-frame rules coincide.

The removal procedure does return the largest admissible set. The property is closed under unions, and no point of an
admissible subset is ever removed. "Empty" therefore means that no non-empty admissible set exists inside the horizon.
It is not an artefact of starting from the full interior.

**Kerr, independent scan** (h = M/20, K = 2, μ = 0, v = 0; points in the set at three grid offsets):

| a | 0.10 | 0.12 | 0.13 | 0.14 | 0.15 | 0.16 | 0.2 | 0.3 | 0.5 | 0.7 |
|---|---|---|---|---|---|---|---|---|---|---|
| offsets (0, ½, ¼) | 2197/2352/1820 | 1859/1960/1152 | 1521/1960/660 | 1521/1152/0 | 847/600/0 | 0/0/0 | 0 | 0 | 0 | 0 |

At h = M/10 the set first empties at a = 0.175 for one offset, and at a = 0.3 for all offsets. The study's thresholds
reproduce: between 0.125 and 0.15 at M/20, and between 0.15 and 0.175 at M/10, both as the smallest over offsets.
**a = 0.7 is empty at every offset and resolution. Confirmed.**

**Is "empty" robust to the choice of interior? Yes.** Even a single isolated excised point is infeasible for a = 0.7:
no interior point has all six axis neighbours (K = 1) pointing their speed pairs towards it (0 of the interior points at
M/20). The mechanism is broader than the study's guess (the ring and frame dragging):

- **Off the ring, H stays small.** On the axis H = Mr/(r² + a²) ≤ M/(2a) = 0.71. At (0.5, 0, 0.5)M, H = 0.85,
  against M/r = 1.41 for Schwarzschild at the same coordinate radius. The x-speeds there are (−0.81, +0.36), so there is
  no outflow along x. The oblate inside of a Kerr–Schild hole near the disc r_KS → 0 is nearly flat, and nothing
  "falls in fast" there.
- **Near the ring, where H is large, frame dragging aligns both tangential speeds.** At (0.76, 0, 0) the y-speeds are
  +0.62 and +0.99.

So no region qualifies: not one that hugs the ring, not one that avoids it, and not one deep inside. A mask containing
the ring but "not requiring outflow far from the surface" changes nothing, because M1 already tests only the evolved
points next to E.

**A rigidly corotating shift does not help.** Adding Ω ẑ × x to β (a stationary coordinate change for Kerr) left the
set empty for every Ω ∈ {±0.1, ±0.2, ±0.3, ±0.4, 0.6}, which brackets Ω_H = 0.204. The x-speeds near the disc limit the
set, and rotation does not touch them.

**What does hold: smooth spheres.** A coordinate sphere R = const has both normal speeds inward exactly when it is
spacelike, that is when 1 − 2H(l·n)² < 0 everywhere on it. Spheres of this kind exist for:

| a | spacelike spheres, R in |
|---|---|
| 0 | 0–1.95M |
| 0.3 | 0.35–1.95M |
| 0.5 | 0.55–1.85M |
| 0.7 | 0.8–1.7M |
| 0.9 | 1.2–1.4M |

This confirms the premise of the plan's fallback for spin, which the README only marks **[read]**. It also shows that
the failure belongs to the per-axis condition on a staircase, not to the geometry. The normal condition is satisfiable.

## 2. Superposed binary

- **Formula.** On the axis between two holes at rest, l₁ = (1, −1, 0, 0) and l₂ = (1, 1, 0, 0). The (t, x) block is
  [[−1 + 2S, 2(H₂ − H₁)], [2(H₂ − H₁), 1 + 2S]] with S = H₁ + H₂. Its determinant is −1 + 4S² − 4(H₂ − H₁)² =
  **−1 + 16H₁H₂**, and the y and z block is the identity. Confirmed analytically and numerically (largest difference on
  the axis 7×10⁻¹⁰).
- **Region, d = 10M.** At rest the region is non-Lorentzian for r₁ ≤ 2.000M, exactly to the horizon (r₁(10 − r₁) = 16).
  At v = 0.2 it reaches r₁ = 2.236M, against the study's 2.23M. On a 3D grid, 630 points outside both r = 2M spheres
  are non-Lorentzian. Confirmed.
- **But the spatial metric is positive definite everywhere** (smallest eigenvalue 1.0 on the axis). The failure lies
  only in α² = β_iβ^i − g_tt, that is in the lapse obtained by superposing g_tt.
  - **Test.** Keep the superposed γ_ij and β_i, but set α² = 1/(1 + Σ 2H_k l_k0²). This is exact for each hole alone.
    The metric is then Lorentzian everywhere, and M1's set for hole 1 (Schwarzschild, h = M/20, μ = 0) is non-empty:
    - d = 10M, v = 0.2: 3263 points, extents 0.30 (trailing) / 0.35 (leading) / 0.35 (outward) / 0.50M (inward);
    - d = 10M at rest: 0.35 / 0.35 / 0.40 / 0.55M;
    - d = 6M, v = 0.289: 0.25 / 0.35 / 0.35 / 0.55M.
  - **Consequence.** "No admissible M1 mask exists for superposed boosted Kerr–Schild data at d ≤ 10M" is a statement
    about one choice of gauge, not about superposed data. The practical advice (P4 and R6 need a Lorentzian background)
    stands, and the remedy is cheap: superpose γ_ij and K_ij and choose α and β separately, as superposed-data codes
    commonly do.

## 3. The 1D model

- **The energy identity is correct.** I re-derived dE/dt = ½wΠ₀² − c²Π₀u₀ + ½c²wu₀². The quadratic form is negative
  semi-definite exactly when w ≤ −c. The checks of the SBP (2,4) operator in `energy.py` pass.
- **The headline instability is a test artefact.** I located the dominant eigenvector of each period map and repeated
  the calculation at N = 128:

| case | ρ (N = 64 / 128) | weight in the first 8 / last 8 points |
|---|---|---|
| gh, fixed surface, w = −1.5, σ = 0.1 | 3.716 / 3.716 | 0.00 / **0.86** |
| gh, w = −1.5, V = 0.5, σ = 0 | 13.6 / 13.6 | 0.00 / **0.97** |
| pi_narrow, fixed, w = −1.05 | 1.392 / 1.392 | **0.98** / 0.00 |
| pi_narrow, leading edge, w = −0.8, V = 0.1 | 4.21 / 4.21 | **1.00** / 0.00 |
| sbp_wide, w = −0.8, V = 0.1 | 1.049 / 1.024 | 0.36 / 0.01 (falls with N) |

  - **Where the gh modes live.** They sit at the *far* end. There the shift term (and the Kreiss–Oliger term) is
    switched off in the last three points by `interior_mask`, next to an inflow boundary with supersonic shift. That
    is Calabrese's interior instability in a three-point strip, not a property of the excision closure.
  - **With the far end fixed.** I kept the shift term and Kreiss–Oliger on up to the last point, with zero ghosts
    beyond (the exact data for a supersonic inflow end). The excision end is unchanged.
    - **gh**, fixed surface, w = −1.5: ρ = 0.992 (σ = 0.1) and 1.000 (σ = 0), at N = 64 and 128.
    - **gh**, w = −1.05: ρ = 0.9995.
    - **gh**, w = −1.5, V = 0.5: ρ = 1.000.
  - **So the GH second-order form with its shift term is stable at a fixed outflow surface in this model.** This agrees
    with the 0.11 observation that excised Schwarzschild is stable to 100M at order 3.8 (plan, Sec. 1).
  - **What has to change.** Finding 1 and the requirement that "stage 2 must use the reduction there" are not supported
    and should be withdrawn. The w² → D₁D₁ variant (ρ = 0.9998) is fine, but it is not needed for the reason given.
- **Findings that stand** (left-localised and independent of N with the corrected far end):
  - pi_narrow is unstable at a fixed surface for w = −1.05 (ρ = 1.392).
  - Trailing-edge fills with sbp_wide: F1-4 at |V| = 0.33 (1.373), F1-5 at |V| = 0.25 (2.251).
  - pi_narrow with F1-1 at margin zero is marginal (1.0036).
  - gh with F1-2 at |V| = 0.25 is stable (0.995).
  - Finding 3 (low-order fills are safer than high-order ones with SBP) and finding 4 (F3 ≈ F1 when traced back one
    step) are sound in this model.
- **Caveat on the w = −0.8 cases.** At w = −0.8 the far end has an outgoing characteristic (+0.2), so zero ghosts there
  over-specify the boundary. The study's statement that the far end is "a supersonic inflow" holds only for |w| > 1.
  The leading-edge conclusions at w = −0.8 should be re-run with a far end that is not reflecting (or a wider window
  with a sponge). The sbp_wide ρ falling with N (1.049 → 1.024) is a sign of contamination.

## 4. Literature spot-checks (against the papers' text)

- **Pretorius, gr-qc/0407110.** Confirmed verbatim from the PDF:
  - "we assume that this is true, though we do not explicitly compute any of the characteristics";
  - "fourth order extrapolation from adjacent exterior points at all time levels" (no direction given; the study's
    correction to the plan is right);
  - "We cannot a-priori prove that this excision method is stable".
- **Calabrese & Neilsen, gr-qc/0308008.** The abstract reads "This multiple coordinate structure eliminates all need for
  extrapolation", with a comoving spherical patch. The correction to the plan's Sec. 1 is right.
- **Dailey, Zenginoğlu & Bernuzzi, arXiv:2612.12985** (8 Dec 2026). Confirmed:
  - dynamic excision on a Cartesian grid, orbital speed v = 1/2, scalar and electromagnetic waves only;
  - "a band of inactive points within the excision surface is maintained", filled by degree-b interpolation from a
    "small boundary-fitted shell" that "rigidly translates";
  - a boundary CFL condition;
  - "up to about fifth order convergence";
  - "no such estimate is available in two or three dimensions in the presence of embedded boundaries".

  One nuance the summary omits: the Cartesian part uses *embedded-boundary* SBP operators (cut grid lines with the true
  boundary offset), not jagged one-sided stencils. Some of the multi-dimensional operators are unstable without
  constraint damping.
- **"No proof for moving jagged boundaries."** Consistent with every source checked, including DZB's own statement
  above. The study's "none found, not none exists" is the right framing.
- **Pretorius, gr-qc/0507014.** The abstract gives the remnant as "a Kerr black hole with angular momentum parameter
  a~0.70". It was obtained with Cartesian (lego) excision in generalized harmonic form, with characteristics assumed and
  not checked. The literature check lists the method but does not draw this consequence (see readings).

## 5. Readings

**Solid**

- The M1 set (per-axis outflow, one-sided stencils along grid lines) is empty on Kerr–Schild slices for a ≳ 0.15M at
  every speed and resolution.
- The emptiness is robust to the choice of interior and to a rigidly corotating shift.
- The plan's rule, read literally, is triggered.
- For Schwarzschild the set survives up to v = 0.5, a cube with corners at 2M/3.
- Smooth spheres (R ≈ 0.8–1.7M for a = 0.7) satisfy the normal outflow condition, so the fallback's inner boundary is
  sound.

**Weak or wrong**

- Item 3, finding 1: an artefact; withdraw it.
- Item 2: no mask exists → no mask exists *with the superposed lapse*.
- The README's speeds at (0.76, 0, 0).
- The w = −0.8 leading-edge cases (non-inflow far end).
- The mechanism paragraph: the weak-H interior near the disc matters as much as frame dragging at the ring.

**Is the gate's conclusion supported?** As a reading of the rule, yes. As a conclusion that the Cartesian route cannot
handle spinning holes, no.

- **What stage 1 shows.** The per-axis condition is *sufficient* for one-sided stencils to need no boundary data. Stage
  1 shows it can never hold for spinning Kerr–Schild holes.
- **What working codes do.** Pretorius 2005 (remnant a ≈ 0.70), the East lineage (spin up to 0.99 in East & Ripley) and
  Szilágyi et al. all run Cartesian excision in generalized harmonic form without checking characteristics. By this
  analysis, they cannot satisfy the per-axis condition near spinning holes on Kerr–Schild-like slices. Their stability
  is observed only. Still, it is evidence that the condition is not necessary in practice, given dissipation and a
  buffer inside the horizon.
- **Fair summary.** M1 as written cannot be the mechanism, and the per-axis criterion is the wrong yardstick for any
  closure that does not use one-sided axis stencils.

**Alternatives that keep Cartesian grids, worth the Author's attention** (most promising first):

1. **Normal-direction ghost points.** Fill ghost points inside a smooth surface by extrapolation along the surface
   normal (Szilágyi et al.: third differences along the radial vector; East & Ripley's normal extrapolation), with centred
   stencils outside. The relevant condition is then the normal one, which holds for a = 0.7 (R ≈ 0.8–1.7M). It is proved
   for grid-aligned boundaries only (Motamed et al. 2006). A cheap stage-2 test: P3 with a = 0.7 at rest, then boosted.
2. **Embedded-boundary SBP with a comoving shell band (DZB 2026).** This is the hybrid already identified. It uses the
   true boundary position and normal, and it is demonstrated at v = 1/2 for scalar and electromagnetic fields. It is
   closer to the Cartesian route than full overset shells, since the shell only fills the band.
3. **Plain buffered lego excision without a speed test** (Pretorius and East practice), judged only by convergence. This
   is the empirical baseline that the gate should be compared against. Combined with 0.11's simple excision (holding
   Kerr a = 0.7 at rest to 300M), it is a known working point.
4. **A different slicing near the hole.** The emptiness is a property of the Kerr–Schild slice, whose interior is nearly
   flat near the disc. Untested candidates: harmonic Kerr (Cook–Scheel), or the damped-harmonic gauge's late-time
   interior. Rigid corotation alone does not help (checked).
5. **A non-axis-aligned stencil.** Diagonal one-sided stencils would test speeds along the diagonals. The obstacle near
   the disc (weak H) is isotropic, so I expect no gain. Low priority.

**What would change the conclusion.**

- A stage-2 run showing that alternative 1 or 2 is stable and of third order or better on Kerr a = 0.7 (P3 extended
  with spin) would reopen a Cartesian route, with M1 replaced by a normal-direction closure.
- Conversely, if those closures fail on spinning P3 as well, the fallback is well founded.
- The plan's gate 2 currently tests only Schwarzschild-type P3 at v = 0.5. It should add a spinning case whichever route
  is chosen, because the C3 remnant has χ ≈ 0.69.
