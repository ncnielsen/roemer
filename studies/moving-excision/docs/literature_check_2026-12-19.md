# Literature check, 19 Dec 2026: moving excision on Cartesian grids (stage 0, gate 0)

Stage 0 of the plan (`plan.md`, Sec. 4). For each source: what moves, how outflow is ensured, how uncovered points are
filled, what happens at merger, and what is proved and what is only observed. Every statement was read from the paper's
arXiv TeX source (downloaded from arxiv.org/e-print and searched), apart from Mattsson & Nordström 2004, which is not on
arXiv and was read only through secondary sources (marked). Marks as in the plan: **[read]** from the text.

## Summary

1. **Nobody has proved stability of a moving excision boundary on a fixed grid in two or three dimensions.** The proofs that
   exist cover fixed boundaries: Calabrese et al. 2003/2004 (second-order SBP operators around excised *cubes*, fixed),
   Szilágyi, Kreiss & Winicour 2005 (1D), Motamed et al. 2006 (2D shifted wave equation, outflow boundary aligned with the
   grid, third-order extrapolation stable), Calabrese & Gundlach 2006 (quarter space), Dailey 2026 (1D embedded-boundary
   SBP; "no such estimate is available in two or three dimensions"). Every moving-excision code in the list (Pretorius;
   Szilágyi et al.; East et al.; Shoemaker et al.; Sperhake et al.; Calabrese & Neilsen; Dailey, Zenginoğlu & Bernuzzi)
   reports stability as observed only. Pretorius says so outright: "We cannot a-priori prove that this excision method
   is stable" (gr-qc/0407110) **[read]**.
2. **No paper compares fill methods with theory behind it.** The comparisons are experiments: Yo, Baumgarte & Shapiro 2001
   (copying the time derivative "fails in the boosted case"; "stability requires a higher-order extrapolation condition
   … when the BH moves"; the direction hierarchy for new points "fairly insensitive"), Shoemaker et al. 2003 (extrapolating
   the solution "performs a little better" than extrapolating the right-hand side; zeroth order "quickly became unstable").
   Calabrese & Neilsen: "the stability of the method is very sensitive to the details of the extrapolation" **[read]**.
3. **The fill orders in use disagree.** Fourth order (Pretorius 2005, Shoemaker et al. for repopulating), cubic (Sperhake
   et al. 2005), third differences along the radial direction, i.e. quadratic (Szilágyi et al. 2007), second order
   (Yo et al. 2001), and first order, "taking the average value of the neighboring unexcised points, to avoid high frequency
   noise", in the GR runs of the East lineage (East & Ripley 2021, Sec. III C, who need second order or higher for sGB) **[read]**.
4. **Speed limit per update.** Pretorius 2006: the excision surface "never moves by more than a single grid point between
   searches … extrapolation tends to be unstable if more than a single point inward from the excision surface is
   repopulated at any one time"; Shoemaker et al.: "does not move by more than a grid-point" **[read]**. Szilágyi et al. treat
   a newly uncovered point as a ghost point for one more step **[read]**. Dailey, Zenginoğlu & Bernuzzi (2026) state a
   boundary CFL condition (band width > |v_b| × the stage time span) **[read]**. Roemer's plan (M2: ~0.1 cell per step at
   v = 0.5) is far inside all of these.
5. **Outflow is assumed, not checked, in every finite-difference code; only SpEC controls it.** Pretorius: "we assume that
   this is true, though we do not explicitly compute any of the characteristics" **[read]**. SpEC (Hemberger et al. 2013,
   Sec. 5.1): "Controlling the size of the excision boundary is more complicated than simply keeping the excision boundary
   inside the apparent horizon"; the controlled speed includes the boundary's motion, v = −α − β^i n_i − n_i ∂x^i/∂t
   **[read]**. The buffers used: excision at 50–90 % of the AH (Pretorius 2006), 0.7 of the MOTS (Szilágyi et al., binaries),
   shrunk by 15–25 % (East & Ripley), 1.5M of 2M (Shoemaker), 0.405M masks (Sperhake). Calabrese et al. 2003 give the
   condition for a cube on Kerr–Schild Schwarzschild: side smaller than 4√3M/9 (half-side 0.385M, corners at 2M/3) **[read]**,
   the same r < 2M/3 the 0.11 work found.
6. **Merger: two masks are replaced by one that contains both.** Sperhake et al. 2005 replace the masks by "the minimum sphere
   containing the original excision masks" once a common AH exists (merging only removes points, as M3); Pretorius 2006
   switches to the "encompassing AH" and extrapolates the AH motion for at most ≈5M₀ when the finder fails; SpEC builds a
   new grid with one excision boundary "just inside the common horizon" and interpolates. No paper treats the topology
   change in more detail **[read]**.
7. **The second-order form needs a reduction where the shift exceeds light speed.** Calabrese 2004 (gr-qc/0410062) proves
   centred second-order discretisations unstable for |β| > 1 for any time integrator; his Method 3 (Π = ∂_tφ − βφ_x,
   first order in time) conserves (Π,Π)_h + (D₊φ, D₊φ)_h "for any β" **[read]**. His analysis is periodic: no boundary.
8. **New, close to this study:** Dailey, Zenginoğlu & Bernuzzi, arXiv:2612.12985 (8 Dec 2026): moving excision spheres on
   a static Cartesian grid at orbital speed v = 1/2, freshly cleared points filled from a band inside the excision surface
   that is interpolated (degree b) from a small comoving boundary-fitted shell, "up to about fifth order convergence", no
   multi-dimensional proof **[read]**. It is a hybrid of the plan's Cartesian route and its fallback (a comoving shell used
   only to fill the band). Scalar and electromagnetic waves on prescribed binaries, not Einstein's equations.

Two corrections to the plan's Sec. 1 readings: Calabrese & Neilsen (gr-qc/0308008) do **not** extrapolate onto the trailing
edge; they avoid extrapolation altogether with a comoving spherical patch and interpolation ("This multiple coordinate
structure eliminates all need for extrapolation", abstract). And Pretorius (gr-qc/0407110) does not say along which
direction the fourth-order extrapolation runs ("from adjacent exterior points").

## Per source

### Pretorius, CQG 22, 425 (2005), gr-qc/0407110 — "Numerical relativity using a generalized harmonic decomposition"
- **Moves:** an ellipsoid per hole fitted to the AH along its principal axes (coordinate-aligned), every point inside
  excised ("lego"); AH found by a flow method "every tens to hundreds of time steps".
- **Outflow:** ellipsoid "a bit smaller than that of the AH"; characteristics not computed (quoted above). Tests: excision at
  60 % of the horizon (axisymmetric collapse), radius 1.2M (Schwarzschild).
- **Fill:** "fourth order extrapolation from adjacent exterior points at all time levels"; direction not given.
- **Merger:** not treated (single holes).
- **Proved/observed:** observed; "proof-by-example" through convergence.
- **Stencils:** second-order one-sided stencils at the surface (e.g. f_x = (−3f_i + 4f_{i+1} − f_{i+2})/2Δx); the surface is
  constant during a step. Kreiss–Oliger filter ε = 0.2–0.5; boundary-modified dissipation (Calabrese et al.) "seemed to
  produce more error … without offering improved stability". Courant factor 0.25 (3D) and 0.125.

### Pretorius, PRL 95, 121101 (2005), gr-qc/0507014 — "Evolution of binary black-hole spacetimes"
- Lists "dynamical excision that tracks the motion of the black holes" and dissipation; defers all details to the papers
  above and below. Notes AH-finder "robustness problems" near merger.

### Pretorius, CQG 23, S529 (2006), gr-qc/0602115 — "Simulation of binary black hole spacetimes with a harmonic evolution scheme"
- **Moves:** "a shrunken version of a best-fit match to the shape of the apparent horizon", redefined at every AH search; the
  AH is searched often enough "that the black hole does not move by more than a single grid point in any direction between
  AH searches".
- **Outflow:** shrunk "by typically 0.5 to 0.9"; characteristics "assumed to be directed into the boundary".
- **Fill:** extrapolation (order as in the 2005 paper); at most one point repopulated per update (quoted in the summary).
- **Merger:** when the AH is lost "the simulation crashes shortly afterwards … soon a domain exterior to the black hole is
  excised"; remedies: accept a degraded AH, or extrapolate the AH motion "until an encompassing AH is found" (rarely more
  than ≈5M₀); a degraded AH "only guides the position and orientation of the excision surface, not its size. This is
  important for stability".
- **Proved/observed:** observed. Dissipation ε = 0.5 on the excision surface falling to 0.35 at the AH; CFL factor 0.15.

### Szilágyi, Pollney, Rezzolla, Thornburg & Winicour, CQG 24, S275 (2007), gr-qc/0612150 — "An explicit harmonic code for black-hole evolution using excision"
- **Moves:** a smooth (jagged on the grid) surface centred in each MOTS, scaled to 0.7 of it (binaries), 0.8 (Schwarzschild).
- **Outflow:** theory: the characteristics are the null directions, so on a spacelike excision boundary "no boundary
  conditions are necessary (or allowed)".
- **Fill:** ghost points by Σ_i (v^i D_{±i})³ g = 0 along the radial vector v from the centroid (third differences),
  iterated; a point uncovered at t^N is treated as a ghost point during the step from t^{N−1}.
- **Merger:** individual MOTS lost when the finder hits the other excision (touching at ≈10.73M; approach speed ≈0.16);
  joining of the excised regions not described.
- **Proved/observed:** the extrapolation is "proved to be stable for the case of a boundary aligned with the grid" (Motamed
  et al. 2006); the jagged case is observed (Schwarzschild "for 1000M"). Conclusions: "a large amount of error is being
  generated at the jagged excision boundary … an equilibrium between noise generation and its flux out of the grid".
- **Stencils:** fourth order inside, RK4; dissipation (1/64)h⁵(D₊D₋)³, of third order near the excision, ε = 1 outside and 2
  inside the AH, "essential in keeping the algorithm stable in the neighborhood of the excision domain"; second-order
  constraint convergence near the boundary (exponent 2.25).

### East and collaborators
- **East, Pretorius & Stephens, PRD 85, 124010 (2012), arXiv:1112.3094:** one sentence, excision "As described in" Pretorius
  2005; a boosted hole at v = 0.25 with fourth-order constraint convergence. Otherwise silent.
- **East, Ramazanoğlu & Pretorius, PRD 86, 104053 (2012), arXiv:1208.3473:** excision surface "a best-fit ellipsoid";
  otherwise silent. (arXiv:1201.2132, sometimes cited here, is Bantilan & Pretorius on AdS₅: excision 1 − δ_ex smaller than
  the AH, δ_ex ∈ [0.05, 0.2]; sideways second-order stencils; boundary-modified Kreiss–Oliger, ε = 0.35.)
- **East & Ripley, PRD 103, 044040 (2021), arXiv:2011.03547, Sec. III C:** an ellipsoid that "just fits inside the apparent
  horizon", axes shrunk "typically by 15 to 25%"; smaller buffers needed as the sGB coupling grows ("which requires higher
  resolution"); about 90 % of the radius for spin 0.99. Repopulation: first order (neighbour average) in GR, second order
  or higher with sGB. Merger: silent on the excision. Observed only. Fourth-order differences, RK4, Berger–Oliger with
  third-order time interpolation.

### Calabrese, Lehner, Reula, Sarbach & Tiglio, CQG 21, 5735 (2004), gr-qc/0308007 — "Summation by parts and dissipation for domains with excised regions"
- **Moves:** nothing; fixed grid-aligned cubes.
- **Proved:** SBP for second-order D₀ modified at faces, edges and vertices of excised cubes (weights 1, 1/2, 1/4, 1/8, 3/4
  at concave edges, 7/8 at concave vertices; first order at concave points), with Olsson's projection and RK3/RK4:
  semi-discrete and fully discrete stability for linear symmetric hyperbolic systems with maximally dissipative boundary
  conditions; boundary-adapted Kreiss–Oliger dissipation. **Negative result:** a diagonal-norm fourth-order operator built
  from Strand's (weights 17/48, 59/48, 43/48, 49/48) "cannot be constructed" at a concave corner.

### Calabrese, Lehner, Neilsen, Pullin, Reula, Sarbach & Tiglio, CQG 20, L245 (2003), gr-qc/0302072 — "Novel finite-differencing techniques for numerical relativity: application to black hole excision"
- Fixed cube; the energy estimate needs the cube "sufficiently small (side length smaller than 4√3M/9) so that the inner
  boundary is purely outflow" on Kerr–Schild Schwarzschild. Second-order SBP; boundary conditions along effective normals at
  edges and vertices. Observed: scalar field with the cube [−0.375M, 0.375M] excised.

### Calabrese & Neilsen, PRD 69, 044020 (2004), gr-qc/0308008 — "Spherical excision for moving black holes and summation by parts for axisymmetric systems"
- **Moves:** the hole moves through a cylindrical base grid (axisymmetric scalar on boosted Kerr–Schild); a comoving
  spherical patch carries an excision boundary fixed at r′ = 2M.
- **Outflow:** r′ = 2M "is a simple outflow boundary"; "By monitoring the characteristic speeds on the excision boundary
  (with respect to the coordinate system adapted to that boundary), one can guarantee its purely outflow properties."
- **Fill:** none: patches exchange data by second-order (bilinear) interpolation; base-grid points that lack a neighbour are
  interpolated from the patch.
- **Proved/observed:** single-grid SBP energy estimates (second order) proved; "The stability proofs … cannot be
  immediately extended to the overlapping grid scheme". Observed: second-order convergence for boosts β = −0.5, −0.75,
  −0.95; dissipation required on overlapping grids.

### Thornburg, CQG 21, 3665 (2004), gr-qc/0404059 — "Black hole excision with multiple grid patches"
- Static Kerr (J/m² = 0.6), smooth excision sphere r = 1.5m on six inflated-cube patches; spacelike inner boundary, no
  conditions; radial ghost zones by fourth-order Lagrange extrapolation (justified by Gustafsson for outflow boundaries);
  interpatch interpolation of fifth order; no dissipation. Nothing moves, nothing proved; runs to t ≈ 1300–1750m, failures
  attributed to the outer boundary.

### Calabrese, PRD 71, 027501 (2005), gr-qc/0410062 — "Finite differencing second order systems describing black hole spacetimes"
- Model φ_tt = 2βφ_tx + (1 − β²)φ_xx. **Proved:** the standard centred scheme has the solution e^{2√(β²−1)t/h}(−1)^j for
  |β| > 1: unstable for any time integrator; the condition g^{ii} < 0 that causes it "is a requirement for excision". Cures:
  Method 1 dissipation (von Neumann only; σ ≳ 0.081 at fourth order with sixth-order dissipation for |β| = 2); Method 2
  D₀² (energy conserving, "not robust"); **Method 3** (reduction Π = ∂_tφ − βφ_x, energy conserved "for any value of β",
  recommended). Periodic only: silent on boundaries.

### Hemberger et al., CQG 30, 115001 (2013), arXiv:1211.6079 — "Dynamical excision boundaries in spectral evolutions of binary black hole spacetimes"
- **Moves:** nothing on the grid: fixed spheres in grid coordinates, mapped onto the holes by controlled time-dependent maps.
- **Outflow (Sec. 5.1):** the minimum characteristic speed, including the boundary's motion, must stay non-negative; "This
  can occur even when the excision boundary is inside the horizon." Controlled to a target (v_target = 0.08, Δr_target =
  0.08, ṙ_corr = 0.005); an aligned-spin χ = 0.97 binary stops "shortly after t=6290M" without it and completes with it.
- **Merger (Sec. 6):** "shortly after a common horizon forms" a new grid with one excision boundary "just inside the common
  horizon", all variables interpolated; automatic.
- **Proved/observed:** observed.

### Shoemaker, Smith, Sperhake, Laguna, Schnetter & Fiske, CQG 20, 3729 (2003), gr-qc/0301111 — "Moving black holes via singularity excision"
- Lego sphere/cube/cuboctahedron re-centred on a grid point, moving at most one point at a time; outflow assumed (radius
  1.5M of 2M); boundary by third-order solution extrapolation along the nearest grid normal, **fourth order for
  repopulating**; zeroth order unstable. Tests at V = 0.5 (bouncing and circling hole, h = 0.2M); runs limited to ~90–130M
  by the gauge, not by the excision. Observed only.

### Sperhake, Kelly, Laguna, Smith & Schnetter, PRD 71, 124009 (2005), gr-qc/0503071 — "Black hole head-on collisions and gravitational waves with fixed mesh-refinement and dynamic singularity excision"
- Spherical masks (radius 0.405M at h = 0.135M) on the finest of four levels, tracked by a fit to tr K; AH checked every step
  ("no causal violation"); quadratic extrapolation at the boundary, **cubic for repopulating**, along coordinate normals.
- **Merger:** after the common AH, "the minimum sphere containing the original excision masks" (radius 1.1475M, ≈57 % of
  the common horizon); merged earlier if there are not enough points between the masks. Head-ons from D = 6M (v₀ = 0.289)
  and 10M (0.270). Observed only.

### Others met on the way
- **Alcubierre & Brügmann, PRD 63, 104006 (2001), gr-qc/0008067:** static cube; "copies the time derivative … from its value
  one grid-point out along the normal" — roemer's simple excision.
- **Yo, Baumgarte & Shapiro, PRD 64, 124011 (2001), gr-qc/0109032:** scalar field on boosted Kerr–Schild, v = 0, 0.2, 0.5;
  new points by second-order extrapolation (preferably perpendicular to the motion); copying time derivatives fails when the
  hole moves.
- **Motamed, Babiuc, Szilágyi, Kreiss & Winicour, PRD 73, 124008 (2006), gr-qc/0604010:** Theorem 6: 2D shifted wave
  equation, outflow boundary at x = 0, third-order extrapolation h³D₊³u₀ = 0 stable (normal modes); fixed, aligned.
- **Szilágyi, Kreiss & Winicour, PRD 71, 104035 (2005), gr-qc/0412101** (1D proofs) and **Calabrese & Gundlach, CQG 23,
  S343 (2006), gr-qc/0509119** (quarter space with a spacelike outflow boundary): fixed boundaries.
- **Dailey, arXiv:2607.14403 (2026):** upwind embedded-boundary SBP operators for excision on Cartesian grids; energy
  estimate in 1D only; some multi-dimensional operators have eigenvalues with positive real part.
- **Goldberg & Tadmor (1989):** extrapolation of any order at a fixed outflow boundary is stable for two-level dissipative
  schemes; "this result may fail … if the basic scheme consists of more than two time levels".
- **Kreiss, Petersson & Yström (SIAM J. Numer. Anal. 2002, 2004):** embedded boundaries for the second-order wave
  equation, fixed geometry, stabilised by small boundary-modified dissipation. **Nikkar & Nordström (2014); Lundquist,
  Malan & Nordström (arXiv:2302.06385):** energy stability on deforming domains through boundary-conforming maps (no points
  enter or leave). **Gabbard & van Rees (JCP 507, 2024):** moving immersed boundaries for advection–diffusion with a
  boundary CFL condition (abstract only).
- **Mattsson & Nordström, J. Comput. Phys. 199, 503 (2004)** (secondary sources only: Svärd & Nordström, arXiv:1311.4984;
  Eriksson & Wang, arXiv:2011.03776): D₂ = H⁻¹(−M + BS) with M symmetric positive semi-definite; narrow operators of order
  2p inside and at most p near the boundary (4 and 2 for the (2,4) case); boundary conditions by SAT. To be checked against
  the paper itself before it is cited for a number.

## The search question

Queries (arXiv API and INSPIRE, 19 Dec): "moving excision" (0 hits on arXiv), excision + "summation by parts" (3),
excision + stability + boundary + "finite difference" (2), repopulation + excision (0), excision + extrapolation + "black
hole" (4); INSPIRE titles "moving" + excision (4), "embedded boundary" + excision (1); the 23 papers citing Calabrese &
Neilsen and the 45 citing Shoemaker et al. were screened; two applied-mathematics web searches. Answer: **no proof of
stability for a moving jagged excision boundary was found, and no comparison of fill methods beyond experiments.** Treat
this as "none found", not "none exists". The 1D analysis of stage 1 (results/stage1) is therefore new work, not a
reproduction.

## What this changes for the plan

- M1's rule is SpEC's (speed relative to the moving boundary) and Calabrese & Neilsen's ("with respect to the coordinate
  system adapted to that boundary"); the Cartesian codes never check it. Keep it.
- F1 order: the codes span first to fourth order; stage 2 should include the low orders (East's neighbour average, Sperhake's
  cubic, Pretorius's fourth order), since high order is not obviously safer (Goldberg & Tadmor's caveat for multi-level
  schemes; East's "to avoid high frequency noise").
- A fourth candidate fill exists in print and is worth adding to stage 2's comparison: **F4**, a comoving boundary-fitted
  shell that only fills a band inside the surface by interpolation (Dailey, Zenginoğlu & Bernuzzi 2026). Recorded here; the
  plan is not changed without the Author.
- The merger rule M3 (grow-only, the union of the masks and more) is what Sperhake et al. did and reported stable.
