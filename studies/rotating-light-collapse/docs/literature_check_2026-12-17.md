# Literature check, 17 Dec 2026: has anyone simulated rotating light collapsing?

The plan (`plan.md`, section 1, "Why this is open") asks for a fresh check before the study starts. This file records it.

## Method

1. **Citing papers.** INSPIRE, `refersto:recid:<id>` for the four works in the plan's table. The form `refersto:arxiv:<id>` given in the brief
   does not work on INSPIRE (it returns the whole database, 25 450 hits), so the record ids were looked up first:

   | Work | arXiv | INSPIRE record | Citing papers on 17 Dec |
   |---|---|---|---|
   | Baumgarte, Gundlach & Hilditch 2019 | 1909.00850 | 1752351 | 29 (unchanged since 16 Dec) |
   | Perez Mendoza & Baumgarte 2021 | 2104.03980 | 1857624 | 17 (unchanged since 16 Dec) |
   | Reid & Choptuik 2023 | 2308.03943 | 2686354 | 14 |
   | Expósito Patiño, Cardoso & Rüter 2026 | 2607.15761 | 3181520 | 2 |

   Together: 36 distinct papers. Every title and abstract was read; abstracts were also scanned automatically for rotation, angular momentum, spin, twist, 3D, non-axisymmetric,
   electromagnetic, Maxwell and Kerr. Full texts were read (searched) where the abstract hinted at rotation: 2607.15761, 2611.13266, 2612.21206.
2. **Second ring.** Papers citing the closest rotation works: Marouda et al. 2025 (2511.04649): 2 citing; Dias, Gundlach & Santos 2026 (2610.22475): 0;
   the Einstein–Maxwell code paper Expósito Patiño, Rüter & Hilditch 2025 (2504.11069): 2.
3. **Keyword searches.** INSPIRE (abstract field) and the arXiv API: electromagnetic + angular momentum + collapse; Einstein–Maxwell + critical/collapse + rotating or
   angular momentum; electromagnetic waves + collapse / black hole formation; electromagnetic radiation + gravitational collapse; light + spinning black hole; geon (+ rotating,
   + electromagnetic); kugelblitz; electrovacuum + collapse; twisted light + black hole; electromagnetic + hoop conjecture; orbital angular momentum + gravitational collapse.
   All returned papers were screened by title, and by abstract where the title was relevant. The searches turned up nothing that the citation lists had missed, apart from the entries
   marked "search" below.

## Table

"Rotating EM in 3D?": does the paper simulate electromagnetic radiation with net angular momentum in three dimensions without symmetry?

### Papers citing the four works (36)

| Paper | arXiv | Rotating EM in 3D? | Note |
|---|---|---|---|
| Suárez Fernández et al., Semilinear wave model for critical collapse | 2007.13764 | no | Model wave equation, no Maxwell field |
| Baumgarte & Shapiro, Relativistic radiation hydrodynamics in a reference-metric formulation | 2009.08990 | no | Radiation hydrodynamics method paper, not free EM fields |
| Ames et al., Axisymmetric Einstein–Vlasov collapse | 2010.15771 | no | Matter, axisymmetric |
| Ledvinka & Khirnov, Curvature invariants in vacuum critical collapse | 2102.09579 | no | Vacuum, axisymmetric |
| Perez Mendoza & Baumgarte, EM dipole and quadrupole waves | 2104.03980 | no | In the plan's table; axisymmetric, no rotation |
| Suárez Fernández et al., Linear Brill and Teukolsky waves | 2111.04752 | no | Vacuum, linear |
| Suárez Fernández et al., Brill waves with adaptive pseudospectral method | 2205.04379 | no | Vacuum, axisymmetric, twist-free |
| Veronese & Gundlach, Scalar field competing with gravitational waves | 2209.08404 | no | Scalar + GW |
| Baumgarte, Brügmann et al., Quadrupolar and hexadecapolar gravitational waves | 2303.05530 | no | Vacuum, axisymmetric |
| Baumgarte et al. (9 authors), Critical phenomena in the collapse of gravitational waves | 2305.17171 | no | Vacuum code comparison |
| Guo et al., New results on the dynamics of critical collapse | 2307.04372 | no | Spherical scalar |
| Cors et al., Formulation improvements for critical collapse | 2308.01812 | no | Methods, vacuum/scalar |
| Reid & Choptuik, Universality in critical collapse of Einstein–Maxwell | 2308.03943 | no | In the plan's table; zero angular momentum by choice |
| Marouda et al., Twist-free axisymmetric complex scalar collapse | 2402.06724 | no | Scalar, no rotation |
| Gundlach et al., Null-coordinate simulations II, axisymmetric scalar | 2404.15839 | no | Scalar, axisymmetric |
| Hu et al., Energy in critical collapse | 2405.06351 | no | Spherical scalar |
| Ecker et al., Null energy condition lines in critical spacetimes | 2411.09233 | no | Analysis of critical spacetimes |
| Expósito Patiño, Rüter & Hilditch, Pseudospectral Einstein–Maxwell | 2504.11069 | no | The code behind 2607.15761; tests on Kerr backgrounds and strong data, no rotating light |
| Gundlach, Baumgarte & Hilditch, Critical phenomena in gravitational collapse (review) | 2507.07636 | no | Review; lists EM collapse as axisymmetric only |
| Marouda et al., Twist and higher modes of a complex scalar field | 2511.04649 | no | Already in the plan; scalar with angular momentum, χ → 0 at threshold |
| East, Collapse near the extremal black hole critical point | 2511.20567 | no | Spherical charged Vlasov; threshold can be an *extremal* hole; suggests rotating matter as a route to extremal Kerr. **Relevant, see below** |
| Xin & Zhang, Self-interacting scalar in AdS | 2606.03751 | no | Scalar, AdS |
| Baumgarte, Gundlach & Hilditch, Nakamura wave initial data | 2606.27431 | no | Vacuum, axisymmetric |
| Adhikari et al., Twist-free axisymmetric gravitational waves | 2607.10843 | no | Vacuum, three-code comparison |
| Expósito Patiño, Cardoso & Rüter, The weight of light | 2607.15761 | no | In the plan's table; pulses symmetric about the z-axis. Full text: no mention of rotation or plans for it; future work named is the Schwinger effect |
| Redondo-Yuste & Aurrekoetxea, Nonlinear dynamics near the threshold | 2607.27343 | no | Scalar collapse vs perturbation theory |
| Bambague et al., Locating critical solutions with automatic differentiation | 2610.01964 | no | Scalar; method for finding thresholds in a 2D parameter space. **Possibly useful, see below** |
| Xin & Zhang, Dimensional dependence of critical phenomena in black hole interiors | 2611.00829 | no | Scalar |
| Croft, García-Moreno & Pani, Spinning pancakes and baguettes | 2611.13266 | partly (rotation, not EM) | Initial data only, rotating dust, axisymmetric; hoop conjecture with spin. Says dust cannot reach high spin and calls "matter models that allow faster rotation" a natural extension. **Relevant, see below** |
| Pretorius, Notes on vacuum critical collapse | 2612.21206 | no | Vacuum, axisymmetric with twist; bifurcation at threshold. Speculates that without symmetry, modes carrying angular momentum decay toward the axisymmetric critical solution. **Relevant, see below** |
| Hod, A conjectured upper bound on the Choptuik critical exponents | – | no | Analytic |
| Hod, Upper bound on the black-hole critical exponents | – | no | Analytic |
| Reid, Topics in numerical relativity (thesis) | – | no | Einstein–Maxwell collapse in axisymmetry (the material of 2308.03943) |
| Xin & Shao, Massless scalars in AdS | – | no | Scalar, AdS |
| Xin & Shao, Critical collapse in AdS | – | no | Scalar, AdS |
| Xin & Shao, Dynamical scalarization with a massive scalar | – | no | Scalar |


### Second ring and keyword searches

| Paper | arXiv | Rotating EM in 3D? | Note |
|---|---|---|---|
| Álvares & Vaño-Viñuales, Hyperboloidal Einstein–Maxwell–Klein–Gordon | 2505.17176 | no | Cites 2504.11069; spherical charged scalar |
| Kehle & Unger, Extremal black hole formation as a critical phenomenon (search) | 2402.10190 | no | Proof, spherical charged Vlasov: extremal hole at threshold. With East 2511.20567 the known result on extremal thresholds |
| Jaramillo et al., 3D charged and magnetized boson stars (search) | 2411.07284 | no | 3D Einstein–Maxwell–Klein–Gordon, but stationary stars, not radiation |
| Ishii & Murata, Photonic black resonators and photon stars in AdS5 (search) | 1910.03234 | partly | Rotating electromagnetic geons ("photon stars"), stationary, in AdS5, no collapse |
| Andréasson, Fajman & Thaller, Self-gravitating photon shells and geons (search) | 1511.01290 | no | Massless Vlasov shells, static |
| Croft et al. 2611.13266, Pretorius 2612.21206 (also found by search) | | | see above |

Everything else the keyword searches returned was astrophysical (magnetized neutron-star mergers, collapsars, accretion), unrelated (plasma, optics), or already listed.

## Verdict

**The study is still open.** No paper, preprint or thesis found simulates electromagnetic radiation carrying net angular momentum, in three dimensions or otherwise
(and by the plan's argument it cannot be done in axisymmetry). The citation counts for the first two works are the same as on 16 Dec (29 and 17); the July 2026 group's
paper has two citing papers, neither by them and neither about rotating light, and its full text announces no rotation follow-up. Caveat: INSPIRE and arXiv lag by days,
and conference talks or unannounced work cannot be seen; repeat the check at Gate 1, as the plan says.

## What this changes in the plan (suggestions for the Author)

No competing preprint. Four things worth adding:

1. **Extremal holes at threshold are a known result to compare with.** Kehle & Unger (2402.10190) proved, and East (2511.20567) simulated, that in charged collapse the threshold
   can be an *extremal* black hole rather than a self-similar solution, with charge standing in for spin. East's abstract names rotating matter approaching extremal Kerr as the open
   analogue. This is exactly the plan's question "what happens to light that brings J ≥ M²?". The plan should cite both and frame Q1 to Q4 against two possible outcomes:
   χ → 0 at threshold (as for the complex scalar, 2511.04649, and radiation fluid) or χ → 1 at an extremal threshold (as for charge).
2. **Pretorius 2612.21206 makes a prediction to test.** He speculates that in the absence of symmetry, modes carrying angular momentum decay and the solution approaches the
   axisymmetric critical one, and that the axisymmetric vacuum threshold *bifurcates* into two centres. Worth citing; the analysis stage should look for an off-centre split of the
   energy near threshold, not assume a single centre.
3. **Hoop conjecture with spin.** Croft, García-Moreno & Pani (2611.13266) test the hoop conjecture for rotating dust and find that the mass must include rotational energy; they could not
   reach high spin with dust and call for faster-rotating matter. Light is such matter. The July 2026 paper measures compactness above the hoop bound for non-rotating light. Measuring
   the compactness of rotating near-threshold states would connect both and costs little extra (one more diagnostic on data the study produces anyway).
4. **Threshold search.** Bambague et al. (2610.01964) locate a line of thresholds in a two-parameter space with automatic differentiation in 35 runs instead of 270. The plan's
   threshold-against-κ curve (figure 2) is such a line; the solver is differentiable, so this is an option for stage 3 if bisection in two parameters is too expensive. Optional.

The likeliest competitors remain the group behind 2504.11069 and 2607.15761 (pseudospectral Einstein–Maxwell code, already 3D-capable) and the Marouda et al. group (rotation
in collapse, same code family).
