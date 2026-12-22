# Reproduction: collapse and migration of an unstable neutron star

**Question.** A neutron star beyond the maximum mass of its equilibrium sequence is unstable. Disturbed,
it either *migrates* to the stable star with the same rest mass, expanding and oscillating violently, or
*collapses* to a black hole. How does each happen, how fast, and what black hole forms? Both are standard
tests of general-relativistic hydrodynamics (Font et al. 2002, Phys. Rev. D 65, 084024; Baiotti et al. 2005,
Phys. Rev. D 71, 024035), here run with the package's fluid coupled to Z4c on the GPU, every result
reproducible: computationally equivalent (identical to the last bit).

**The stars** (polytrope K = 100, Γ = 2, units G = c = M☉ = 1; `cargo run --release -p numerical-relativity
--example tov_sequence`):

| | central density | M | rest mass | areal radius |
|---|---|---|---|---|
| maximum mass | 3.182·10⁻³ | 1.6373 | 1.7986 | |
| unstable star (the test's) | 7.993·10⁻³ | 1.4476 | 1.5354 | 5.838 |
| stable star, same rest mass | 1.347·10⁻³ | 1.4247 | 1.5354 | 9.485 |

The migration releases at most M_unstable − M_stable = 0.023 as kinetic and thermal energy and radiation.

**Plan**

1. *Equilibrium sequence* — done (above), agreeing with the literature (maximum mass 1.637).
2. *Migration:* the unstable star, disturbed only by truncation error, on a box large enough for the expanded
   star; the central density against time, its oscillation about the stable star's 1.347·10⁻³ and the
   damping by shock heating at the surface; three resolutions. *First run done 12 Dec: the star migrates and
   oscillates (period ≈ 190), but the box of half-width 12 lost 27% of the rest mass; rerun at half-width 24
   done 13 Dec: 11% lost, oscillation period ≈ 130 ([results](results/README.md)). The resolution study needs
   fluids with mesh refinement (5f).*
3. *Collapse:* the same star given a small inward radial velocity (a kick `velocity` = a·r/R, a < 0; the
   threshold lies between 0.003 and 0.006 at the resolution used so far; a pressure cut instead makes this star migrate, see below): lapse
   collapse, the apparent horizon's appearance and mass, the fraction of the rest mass outside it; needs a
   horizon observer for star runs and a perturbation in run files.
   *Run-file keys and the observer done 13 Dec (`pressure_factor`, `velocity`, horizon observer with the rest mass
   outside). A pressure cut of up to 5% still migrates; an inward velocity of 0.05·r/R collapses: horizon at
   t = 41, M_irr 1.4735 (star 1.4476), rest mass outside 10⁻⁴ by t = 53 ([results](results/README.md)). Open:
   why the star leaves outward at t ≈ 20–25 almost regardless of the perturbation.* *Resolved 13 Dec: the outer
   boundary of the half-width-6 box; in a half-width-12 box an inward kick of 0.01 collapses (horizon t = 55).
   A pressure cut at fixed metric migrates for this compact star (it also removes gravitating energy).*
4. *Comparison and convergence* with the published results; guide section and website page.

**Runs** in `runs/`, results in `results/`, figures from `tools/figures.py`. Published on the website:
https://numericalsolution.com/verification/unstable-star-collapse/ (overview, results, progress).
