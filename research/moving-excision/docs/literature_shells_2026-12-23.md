# Literature for the comoving spherical shells, 23 Dec 2026 (stage S0)

Every statement marked **[read]** was read in the paper's own text (arXiv TeX source; Angel et al. from the accepted
manuscript at osti.gov). Section titles are given where the source has no fixed numbers. **[via]** marks what is known
only through another paper. Earlier readings are in `literature_check_2026-12-19.md`.

## In short

1. **A spherical patch that moves with the hole and overlaps a fixed grid has worked for scalar and electromagnetic waves**
   (Calabrese & Neilsen 2004, second order, axisymmetric, up to 0.95 of the speed of light; Dailey, Zenginoğlu & Bernuzzi
   2026, 3D, orders 3 to 5, speed 1/2). **No paper read here does it for Einstein's equations with finite differences.**
2. **Finite differences on spherical patches around two orbiting holes, with Einstein's equations in generalized harmonic
   form, have worked for six orbits** (Pazos et al. 2009): the whole grid was comoving and there was no overlap. They
   stopped before merger, because signals began to enter through the excision edge.
3. **Merger with excised spheres has been solved only by the spectral code SpEC**: a new grid with one sphere inside the
   common horizon, and all fields interpolated.
4. **What is proved:** stability of touching blocks joined by penalty terms, for linear symmetric hyperbolic first-order
   systems; stability of overlapping grids for model problems in one dimension only. For two or three dimensions with
   overlap nothing is proved. Centred differences on overlapping grids are known to be unstable without dissipation.

## Per question

### Which angular grid avoids the poles
- **Six "inflated-cube" patches** (Thornburg, gr-qc/0404059, Sec. "Choice of Angular Patches and Coordinates"; used
  unchanged by Pollney et al., arXiv:0910.3803, Sec. "Coordinate systems"): angles arctan(y/z), arctan(x/z) and so on.
  Neighbouring patches share the angle across their common edge, so the interpolation between them is one-dimensional
  **[read]**. Six patches distort less than two stereographic ones **[read, Thornburg]**.
- Lehner, Reula & Tiglio (gr-qc/0507004) and Schnetter et al. (gr-qc/0602104) use cubed spheres whose blocks touch **[read]**.
- Polar coordinates with Fourier filtering near the axis (Ji et al., arXiv:2305.01537) also cure the time step, but the
  filter needs data around whole circles **[read]**.

### How patches are joined
- **Interpolation into ghost points.** Thornburg: polynomials of degree 5 (6 points), fourth-order differences, no added
  dissipation; runs of 900–1870m that ended through the outer boundary, by his reading; patches that just touch were "less
  unstable" than patches overlapping by a few points, which he could not explain by the converged limit (Sec. "Overlapping
  versus Just-Touching Patches") **[read]**. Pollney et al.: degree 5, eighth-order differences; degree 4 and 5 gave similar
  accuracy; tensors are kept in one global Cartesian basis, so nothing is transformed between patches **[read]**; extra
  overlap points make every interpolation read evolved points only, never other ghosts (Sec. "Inter-patch
  interpolation") **[read]**. In that code the holes sit on the Cartesian part and the shells are far out: it is no precedent
  for shells around holes.
- **Penalty terms.** Lehner et al. and Diener et al. (gr-qc/0512001): differences with summation by parts, eighth order inside
  and fourth at block edges, proved stable for linear symmetric hyperbolic systems **[read]**. Pazos et al.
  (arXiv:0904.0493, Sec. "Numerical techniques") used them for the binary and measured order 4 **[read]**. They need a
  first-order system, whose characteristic fields can be separated; roemer's generalized harmonic code is second order in
  space.
- Schnetter et al.: "we have not performed a systematic study of the relative advantages of e.g. penalty terms vs.
  interpolation" **[read]**.

### Stability of overlapping grids
- Angel, Banks & Henshaw 2018 (J. Comput. Phys., osti.gov 1393833, Sec. 5): centred schemes for the wave equation on overlapping grids can be
  unstable. Dissipation cures it. If the boundary grid keeps a **fixed number of points** as the mesh is refined, the
  dissipation must grow like 1/Δt, which costs one order (4 → 3), or an upwind scheme is needed; for weak instabilities a
  fixed coefficient is enough. "At present a purely analytic proof of stability is beyond our reach" **[read]**.
  *Consequence for us: keep the shell and the overlap of fixed physical width while testing the order.*
- Calabrese & Neilsen (gr-qc/0308008): "it is known that overlapping grids require explicit dissipation for stability";
  "there are no stability proofs for two dimensional hyperbolic problems with overlapping grids" (Sec. "Artificial
  dissipation", "Numerical Experiments") **[read]**. One-dimensional proof by Starius 1980 and results by Olsson &
  Petersson 1996 **[via Thornburg and Calabrese & Neilsen]**.

### Motion
- **Dual frames** (Scheel et al., gr-qc/0607056, Sec. "Dual Coordinate Frames"): components in the inertial frame, grid points
  in the moving frame; the only change to the equations is the added advection term ∂x^i/∂t̄ ∂_i u; characteristic fields are
  unchanged and every speed shifts by n_i ∂x^i/∂t̄ **[read]**. A single rotating frame was unstable; two frames cured it
  **[read]**.
- Dailey et al. 2026 (arXiv:2612.12985, Sec. "Moving boundary method", mode 2): the shell "rigidly translates", without
  rotating; components stay inertial Cartesian, so interpolation needs no rotation or boost; interpolation "at every RK
  stage at the current positions"; the Cartesian cut lies strictly inside the shell; points about to be uncovered are kept
  filled from the shell **[read]**. This is the closest precedent. Differences from our design: first-order equations, upwind
  operators with penalty terms, an embedded cut on the Cartesian side, flat spacetime. The authors name Einstein's
  equations as future work **[read]**.
- Calabrese & Neilsen: the same idea with bilinear interpolation, order 2, at −0.5, −0.75, −0.95 of the speed of light **[read]**.

### Order, dissipation, time step
- Orders used: 2 (Calabrese & Neilsen), 4 (Thornburg), 8 inside and 4 at edges (Pazos et al.), 8 with interpolation of
  order 5 (Pollney et al.), 3 / 4 / 5 (Dailey et al., measured 3.34 / 3.90 / 5.19) **[read]**.
- Time step: Δt ≤ CFL · h / max Σ_a λ^(a), with λ^(a) in units of the local spacing; in Dailey et al. the moving shells set it
  (their sum is about 6.9, because the shell's spacing is about half the Cartesian one) **[read]**. Thornburg's limit was set
  by the radial spacing (0.63) **[read]**. Reisswig et al. (arXiv:1212.1191) take the shells' step from the coarsest Cartesian
  grid, with CFL 0.4 **[read]**.

### The excision edge
- A smooth sphere that is spacelike needs no boundary condition: Thornburg uses the interior equations with radial ghost
  points extrapolated at fourth order **[read]**; Schnetter et al. impose nothing at r = 1.4M for spin 0.9 **[read]**.
- Being inside the horizon is not enough: the edge's own motion counts (Hemberger et al., arXiv:1211.6079, Sec. "Characteristic
  speed control") **[read]**. Pazos et al. had to stop when the speeds changed sign **[read]**.

### The common horizon
- Scheel et al. 2009 (arXiv:0810.1767, Sec. "Evolution from merger through ringdown"), Szilágyi et al. 2009 (arXiv:0909.3557,
  Sec. "Ringdown") and Hemberger et al. (Sec. "Merger and ringdown"): shortly after a common horizon forms, a new grid with one
  sphere just inside it; fields interpolated once; the new map's first derivatives in time must be right, or the edge
  crosses the horizon **[read]**.
- Before that, control of the excision spheres' shape and size kept the speeds outflowing: without shape control a run
  stopped at proper separation 5.2M, without size control at 1.67M, while the common horizon formed at 1.4M (Szilágyi et al.,
  Sec. "Shape control", "Size control") **[read]**. A gauge that lets the horizons expand smoothly was needed too **[read]**.

## Proved or only tested

| Idea | Status |
|---|---|
| Smooth spacelike inner edge needs no condition | proved (continuum); extrapolated ghost points proved for aligned edges in model problems |
| Touching blocks with penalty terms | proved, linear first-order systems |
| Overlapping grids with interpolation | proved in 1D model problems; tested in 2D and 3D |
| Overlap **moving** through a fixed grid | tested only (second order, axisymmetric; order 3–5 in 3D, flat spacetime) |
| Dual frames | the equations are exact; stability tested |
| One new sphere at merger | tested (spectral code), many runs |
| All of it with second-order generalized harmonic equations | not found |
