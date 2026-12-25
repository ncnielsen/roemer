# Results

## Migration, spacing 0.25, box half-width 12 (`runs/migration_h025.toml`, RTX 4090, 3177 s)

Output: `migration_h025.h5` (series `fluid` every 1, `constraints` every 10), the fluid series also as
`migration_h025_fluid.csv` (t, ρ_c, ρ_max, rest mass, central lapse).

| t | ρ_c | rest mass on the grid | central lapse |
|---|---|---|---|
| 0 | 7.993·10⁻³ | 1.5354 | 0.273 |
| 50 | 4.256·10⁻³ | 1.5346 | 0.417 |
| 100 | 3.99·10⁻⁴ | 1.5013 | 0.757 |
| 500 | 9.92·10⁻⁴ | 1.1641 | 0.677 |
| 1000 | 7.66·10⁻⁴ | 1.1162 | 0.756 |

- **The star migrates.** Disturbed only by truncation error, it leaves the unstable branch at t ≈ 30, expands
  far beyond the stable radius (ρ_c falls to 2.3·10⁻⁴ at t = 166), then oscillates with a period of about
  180–200 and decreasing amplitude: maxima 1.85·10⁻³ (t = 285), 1.04·10⁻³ (488), 8.5·10⁻⁴ (664), 8.0·10⁻⁴ (837).
  It does not collapse. This is the behaviour reported for this test in the literature.
- **But the box is too small.** 27% of the rest mass was lost (box half-width 12) while
  the star overshot; where it went was not recorded (a run on one level writes no rest-mass budget). The star settles about the stable star of the rest mass that stayed: 1.116 corresponds to
  ρ_c ≈ 7.0·10⁻⁴ on the sequence, and the mean of ρ_c after t = 800 is 6.86·10⁻⁴. The oscillation about the
  stable partner of the *full* mass (1.347·10⁻³) is therefore not tested by this run.
- **Next:** the same run in a box of half-width 24 (`runs/migration_h025_box24.toml`, 193³ points, started
  12 Dec 22:59), then the resolution study.

## Collapse tests, half-width 6, to t = 80 (`runs/collapse_*.toml`, 13 Dec; outputs in `collapse_tests/`)

How to push the unstable star into collapse instead of migration:

| run | perturbation | spacing | outcome |
|---|---|---|---|
| pf099_h025_cpu | pressure × 0.99 | 0.25 | migrates (ρ_c 1.11·10⁻³ at t = 60) |
| pf098_h025 | pressure × 0.98 | 0.25 | migrates |
| pf095_h025 | pressure × 0.95 | 0.25 | migrates |
| pf099_h0125 | pressure × 0.99 | 0.125 | migrates |
| vp001_h025 | velocity +0.01·r/R (outward) | 0.25 | migrates |
| vm001_h025 | velocity −0.01·r/R (inward) | 0.25 | compressed to ρ_c 8.50·10⁻³ at t = 20, then migrates |
| vm005_h025 | velocity −0.05·r/R (inward) | 0.25 | **collapses** |

**The collapse (vm005).** The central lapse falls from 0.27 to 0.04 by t = 45; an apparent horizon appears at
t = 41 (M_irr 1.262, mean coordinate radius 0.66) and grows to M_irr 1.4735 by t = 53, 1.8% above the star's
gravitational mass 1.4476 on this coarse grid; the rest mass outside the horizon falls from 0.36 (t = 41) to
1.0·10⁻⁴ (t = 53), so practically the whole star falls in. The run stops at t = 54.3, when the state inside the
black hole (lapse 0.21, r = 0.75, inside the horizon at 1.10) becomes NaN: evolving long after the collapse
needs a treatment of the interior (roadmap 2n, excision) or a finer grid.

Two fixes came out of this: in a region where the lapse is below 0.2 (`fluid3d::COLLAPSED_LAPSE`, only inside a
collapse) a failed primitive recovery takes the cold recovery instead of stopping the run, on the processor and
the GPU alike; and the GPU's error message gives the lapse at the failing point.

**Open question.** The star leaves its equilibrium outward at t ≈ 20–25 in every run except the strongest inward
kick, almost independent of the perturbation (pressure lowered by up to 5%) and of the resolution (0.25 and
0.125). In the literature a pressure perturbation of about 10⁻⁶ decides between migration and collapse, so
some systematic outward push in our setup is much larger than truncation error. Candidates: the initial data's
constraint violation at the star's surface (H_rms 0.025 at t = 0), the gauge's initial adjustment (1+log and the
Gamma-driver starting from the TOV lapse and zero shift), the atmosphere. To be investigated before the
comparison with published collapse times.

### Diagnostics of the outward push (13 Dec; `runs/diag_*.toml`, outputs on the GPU machine)

The unperturbed star (diag_ref) with one ingredient changed at a time: the shift frozen, no constraint damping
(κ₁ = 0), no Kreiss–Oliger dissipation. All four leave the equilibrium outward at the same time (ρ_c 7.64·10⁻³ at
t = 20, about 4.2·10⁻³ at t = 30): the gauge's shift, the damping and the dissipation are not the cause.

The constraint observer of star runs reported the *vacuum* constraints, i.e. the matter itself inside the star
(H_rms 0.47 in the core at every resolution). It now takes the fluid as the source (E = (τ + D)/√γ, S_i/√γ). The
initial data then satisfy the Hamiltonian constraint to

| shell | h = 0.25 | 0.125 | 0.0625 |
|---|---|---|---|
| r < 1 | 7.9·10⁻⁴ | 3.7·10⁻⁴ | 5.0·10⁻⁴ |
| 1–3 | 7.2·10⁻⁵ | 4.8·10⁻⁶ | 3.1·10⁻⁷ |
| 3–4 | 6.1·10⁻⁶ | 2.8·10⁻⁷ | 2.1·10⁻⁸ |
| 4–4.6 (surface 4.27) | 1.2·10⁻⁴ | 4.2·10⁻⁵ | 1.5·10⁻⁵ |

4th-order convergence between the core and the surface, lower order at the surface (a kink in the density), and
a core mismatch of about 5·10⁻⁴ that does not converge (0.07% of 16πE there): a small error in the initial data
near the centre, to be found, but far smaller than the 5% pressure cuts that made no difference. Still open.

### Resolved: the outer boundary, and what a pressure cut does (13 Dec)

- **The small box pushed the star outward.** The constraint violation first appears next to the outer
  boundary (r = 4.6–5.5 at t = 1, H_rms 2.5·10⁻³), then reaches the surface and the core. In a box of
  half-width 12 the same inward kick of 0.01·r/R that reversed in the half-width-6 box **collapses**:
  ρ_c rises steadily (8.64·10⁻³ at t = 20, 1.39·10⁻² at t = 50), the central lapse falls to 0.04, and an
  apparent horizon appears at t = 55 (M_irr 1.26, then 1.36 at t = 56); the run ends at t = 62 inside the black
  hole (`collapse_vm001_h025_box12`). The half-width-6 runs above are therefore dominated by their boundary.
- **A pressure cut at fixed metric is not a collapse trigger for this star.** Pressure × 0.999 and × 0.99 in
  the half-width-12 box still migrate, only later (ρ_c below 7·10⁻³ at t ≈ 40). The star is so compact that its
  internal energy is about 80% of the rest mass at the centre (ε = Kρ/(Γ − 1) = 0.8): lowering p at fixed
  metric also removes gravitating energy (and violates the Hamiltonian constraint by 16π δE), which here
  outweighs the lost pressure support. A clean pressure perturbation would need the constraints re-solved; the
  radial velocity is the clean trigger, as in the literature.
- **Initial data fixed on the way:** the TOV isotropic radius is now integrated as ln(r̄/r), removing a kink of
  0.3% in ψ⁴ at the central point; the core constraint now converges at 4th order (2.1·10⁻⁴ → 1.4·10⁻⁵).

**Next for the collapse:** velocity kicks of 10⁻³ to 10⁻² in the half-width-12 box (the threshold between
collapse and migration), then spacing 0.125 (193³) for convergence, and the comparison with published
collapse times and horizon masses.

### Collapse threshold, half-width 12, spacing 0.25 (13 Dec; `collapse_tests/collapse_*_box12.h5`)

| inward velocity a (v = a·r/R) | outcome | horizon appears | M_irr at the end | rest mass outside |
|---|---|---|---|---|
| 0.001 | migrates | — | — | — |
| 0.003 | migrates (ρ_c up to 8.06·10⁻³ at t = 20, then down) | — | — | — |
| 0.006 | collapses | t = 70 | 1.4557 (t = 76) | 1.8·10⁻³ |
| 0.010 | collapses | t = 55 | 1.4565 (t = 62) | 4.1·10⁻⁴ |

The threshold lies between 0.003 and 0.006 at this resolution; below it the truncation error's outward push
wins and the star migrates. The final horizon mass is 0.6% above the star's gravitational mass 1.4476 (1.8% in
the half-width-6 box), consistent with nearly the whole star falling in. Each run ends a few units after the
horizon forms, when the state inside the black hole becomes NaN (lapse ≈ 0.23 there, inside the horizon).

### Why the runs stopped inside the black hole, and the fix (14 Dec)

The h = 0.125 run (`collapse_vm001_h0125_box12`, 193³) stopped the same way at t = 58.5 ("con2prim failed … D =
NaN … lapse NaN"). Reproduced on the processor with `collapse_vm005_h025` (49³, computationally equivalent to the GPU's numbers, identical to the last bit),
which stops at t = 54.3125. Diagnosis, step by step from t = 54: the **fluid** goes bad first, not the spacetime.
No field is large (lapse 0.040 at the centre, χ 8·10⁻⁴, K 0.10); then, within one step, the face fluxes next to
the centre become NaN. Next to the puncture the metric changes steeply from point to point (√γ 17 300 at the
centre against 450 at the neighbour), and a low-density state (ρ 4·10⁻⁸) that is slower than light at its own
point has v² = 9.1 in the metric averaged to the face, so W² < 0 there. The NaN fluxes then reach the conserved
variables and, through the source, the spacetime.

Fix (the standard hydro-excision; `[evolution] fluid_excision_lapse`, default 0.2): once the horizon observer
has found an apparent horizon, the fluid inside it is held at the atmosphere where the lapse is below 0.2
(AthenaK, Fields et al. 2025; Thierfelder, Bernuzzi, Hilditch, Brügmann & Rezzolla 2011, Phys. Rev. D 83, 064022, arXiv:1012.3703, for this same star: "a small region well inside the apparent
horizon") and where its recovery fails (GR-Athena++). A lapse criterion alone would act far too early: the
central lapse of `collapse_vm001_h025_box12` falls below 0.2 at t ≈ 37, the horizon appears at t = 55.

`collapse_vm005_h025` on the processor (half-width 6, h = 0.25, before → after):

| | before | after |
|---|---|---|
| horizon first found | t = 41, M_irr 1.262019 | computationally equivalent |
| every series up to t = 41 | | computationally equivalent (the excision acts from t = 41) |
| M_irr at t = 52 | 1.473579 | 1.473663 |
| rest mass outside the horizon, t = 52 | 1.9405·10⁻⁴ | 1.9436·10⁻⁴ |
| end | NaN at t = 54.3125 | completed to t = 80 |
| M_irr at t = 60 / 80 | — | 1.473295 / 1.491185 |

After the collapse the whole star is inside (rest mass outside 7·10⁻⁷ from t = 60, the atmosphere); the central
lapse stays near 0.03–0.04. The horizon's M_irr is flat to 10⁻⁴ until t ≈ 64 and then drifts up by 1.2% by t = 80
while its coordinate radius shrinks to 0.96 (four grid points) and the finder's residual grows from 0.0035 to
0.0096: an under-resolved horizon at h = 0.25, to be checked at h = 0.125 on the GPU.

## Migration, spacing 0.25, box half-width 24 (`runs/migration_h025_box24.toml`, 193³, RTX 4090, 23432 s)

Output: `migration_h025_box24.h5`, the fluid series also as `migration_h025_box24_fluid.csv`.

| t | ρ_c | rest mass on the grid | central lapse |
|---|---|---|---|
| 0 | 7.993·10⁻³ | 1.5354 | 0.273 |
| 50 | 5.093·10⁻³ | 1.5349 | 0.383 |
| 100 | 4.25·10⁻⁴ | 1.5046 | 0.791 |
| 500 | 8.59·10⁻⁴ | 1.4245 | 0.811 |
| 1000 | 7.64·10⁻⁴ | 1.3681 | 0.907 |

- The star migrates as in the smaller box: ρ_c falls to 3.1·10⁻⁴ at t = 127, then oscillates; maxima at
  t = 233, 400, 534, 668, 797, 926 (2.60, 1.57, 1.35, 1.25, 1.18, 1.15 ·10⁻³), so the period settles at about
  130 and the amplitude decays slowly (shock heating at the surface).
- 11% of the rest mass is lost in the box of half-width 24 (27% in that of 12), mostly in bursts after the
  maxima (5% between t = 300 and 400). Whether it crossed the boundary or was removed at the floor of the density was
  not recorded; on refined grids with the boundary at 96 it was the floor (`../../soft-checks/README.md`, check 6).
- The remaining rest mass 1.368 belongs on the stable branch to ρ_c ≈ 1.02·10⁻³; the mean of ρ_c after t = 800
  is 0.89·10⁻³, still below it while the oscillation is large and asymmetric.
- A resolution study in a box this large needs fluids with mesh refinement (roadmap 5f): spacing 0.125 would
  need 385³ points, beyond one GPU.
