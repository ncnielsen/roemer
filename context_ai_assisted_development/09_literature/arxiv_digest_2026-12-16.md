# Literature digest 2026-12-16 (since the 2026-12-12 digest; 40 papers listed)

Triage each: **adopt** (propose a roadmap item), **watch**, or **skip**; see README.md. Nothing goes on the roadmap
without the maintainer's decision.

How this digest was made: the Monday run on 14 Dec failed (watch.log: arXiv answered HTTP 429), so the digest was
written by hand on 16 Dec. It draws on the arXiv API: gr-qc and astro-ph.HE in full, keyword searches across all
categories (including astro-ph.CO, physics.comp-ph, nucl-th), and only papers not in seen.txt. It covers papers
submitted 10–15 Dec 2026; papers submitted on 16 Dec were not yet announced. Abstracts were read for every entry
below, and the full text for the adopt candidates (numbers below are from the papers). It also lists nine papers
from 3–9 Dec that the 12 Dec run missed: its keyword filter dropped them. They are marked *(missed 12 Dec)*.

It was a quiet week for numerical-relativity methods. There were no new BBH/BNS catalogues with public data, no
new GPU NR code papers and no community benchmarks.

## Triage

**Adopt** (proposals; maintainer decides):

1. **2612.25040, compact finite differences + shift-weighted Kreiss–Oliger dissipation**: two separate items.
   (a) *Small, any release:* dissipation coefficient σ = σ₀ + c_p |β^r| at each point and RK stage (paper: σ₀ = 0.1,
   c_p = 8/3 at 4th order, 32/15 at 6th). It suppresses noise near the horizon. It is relevant to the open
   post-merger lapse jitter, where dissipation 0.5 against 0.1 already helped (roadmap 15 Dec, experiment A). It would
   be a run-file option, off by default so that results stay bit for bit; about a day with the GPU kernel and a test.
   Before using it in 3D, check how |β^r| generalises: the paper works in spherical symmetry, and |β| is the obvious
   3D choice. (b) *Large, 1.0 or later:* spectrally optimised 4th/6th-order compact operators (banded solve per grid
   line, or a precomputed dense inverse per block), with an explicit "core" near the puncture (r_c = Δ = 0.5M,
   tanh blend). In the paper the 4th-order hybrid lowers the constraint violation outside the horizon about 50× compared
   with explicit operators. It is a waveform-accuracy item next to DG (7a); coefficients are in their appendices
   A/B. It fits our block layout, but a line solve is a new kernel pattern on the GPU.
2. **2612.22738, tidal g-mode resonance in BNS inspiral (Most)**: *frontier-study candidate after 0.10 (large).*
   It uses the same stack as 0.10: Z4c, tabulated EOS (corrected chiral mean-field table, β-equilibrated cold track),
   FUKA eccentricity-reduced data, 1.95 + 1.95 M☉ at 89 km, finest Δx 0.338/0.257/0.211 km, about 100 ms. Result: a
   resolved core g₁ resonance (262.07 Hz, redshifted to 251–253 Hz) with measured convergence p = 6.02, and
   amplitude c∞ = 0.0188 against the linear-theory range 0.0174–0.0191. What Roemer lacks is the
   *well-balanced canonical hydrodynamics*: evolving S_i = D h u_i and an advected entropy D s, a link density with
   Δp = ρ_LR Δh so that pressure and gravity cancel discretely, a Carter flux in the smooth interior and HLL near
   shocks, TENO5. A well-balanced scheme would also help our star surfaces and long TOV runs. Cost: fine Δx
   ≈ 211 m is close to the Wen et al. study's 223 m, so it is feasible on the 4090 with out-of-core trees; time
   to be measured. The data are not stated as public, so the comparison would be against the paper's figures. Offer
   the result to the author (D16).
3. **2612.07422, finite-temperature TOV equilibria (Cheong & Rosswog)**: *small test for 0.10's tabulated EOS.*
   Isentropic TOV with uniform Y_e (0.05, 0.10), SFHo table, ρ_c = 1e11 g/cm³, T_c 1–5 MeV. Checkable numbers: the
   minimum bound rest mass ≈ 0.254 M☉; sub-solar equilibria only for T_c ≲ 2 MeV; at T_c ≳ 2.6 MeV,
   M_rest = 1.3244 M☉, R ≈ 387 km. It needs an isentropic, fixed-Y_e TOV path through the table (the SFHo table is
   public), about 1–2 days, and adds a hot, low-density test to the cold β-equilibrium ones. Their dynamical part
   (1D, conformally flat, multigroup M1, seconds) is out of scope.
4. **2612.18638, bosonic cores forming in TOV stars (Candanosa, Alcubierre & Smith)**: *0.11 benchmark candidate
   (medium).* A Γ = 2, K = 100 star (ρ_c = 1.28e-3, M ≈ 1.4) accretes a Gaussian shell of a massive complex scalar
   (A = 5e-4, r₀ = 15, s₀ = 1, m = 0.5–1.5). It tests fluid and complex scalar together, using 0.9's fluid and
   0.11's boson-star field (5i, done). Checkable: the early-time amplitude ∝ A·s₀·r₀, the core frequency
   f = 28.8 kHz·m (full GR), peak position ∝ 1/m, amplitude ∝ m^{3/2}, and the boson-number loss equal to the flux at
   r = 50. Caveat: the paper is 1D (Δr = 0.02, T = 1e5). In 3D only a reduced version is affordable: early times
   (t ≲ 2000) on nested boxes at m ≈ 0.5–1. Its own convergence is only first order at late times. Also note the
   source's internal inconsistencies (its eq. 48 constant, R = 9.58 vs 9.6) before reproducing it.

**Watch:**
- 2612.24812 Characteristic–characteristic evolution, nonlinear memory at horizons and scri: for 0.12 (CCE, memory).
- 2612.21898 Superconvergent DG Teukolsky solver with point-particle sources: for 1.0 (DG) and 0.12 (asymptotic
  waveform evaluation).
- 2612.22601 Hyperboloidal scri-fixing for kink collisions in 2D dilaton gravity: background for 7j.
- 2612.22816 Time-dilation scale bridging for GR radiation MHD (Cho & Most): long accretion runs after 0.10; the
  curl projection of the induction rate is relevant to constrained transport.
- 2612.08365 Fast flavor conversion in a BH–torus system (BGK model in MC transport) *(missed 12 Dec)*: a possible
  BGK term for the M1 scheme after 0.10.
- 2612.22528 Moment-only bounds on fast-flavor growth (data on Zenodo): a cheap observer on our M1 moments.
- 2612.11898 / 2612.11914 Perfect-fluid critical collapse (p = wρ) *(missed 12 Dec)*: with 0.11's radiation fluid, a
  w = 1/3 critical-collapse study is possible in principle, but it needs much deeper refinement than our nested boxes.
- 2612.11693 Nonlinear tails of Minkowski, second-order BH tails as curvature effects *(missed 12 Dec)*: for 0.12.
- 2612.20975 Online load balancing from MPI wait times on mixed CPU/GPU: for 1.0 multi-GPU.
- 2612.08722 Hadron–quark crossover and f₂ (review with BNS NR) *(missed 12 Dec)*: possible EOS cases after 0.10.

**Skip** (data analysis, surrogates, PN, populations, astrophysics without NR methods, other physics):
2612.18088 (eccentric NR surrogate, catalogue not new), .17539, .24350, .05446, .15685, .22570, .16293, .23674,
.18145, .18223, .14179, .24814, .17525, .23430, .20096, .11886, .17558, .17550, .23191, .24273, .15674, .20101,
.20102, .19540, .12158.

## [Towards Higher Accuracy Gravitational Waveforms with Compact Finite Differences](https://arxiv.org/abs/2612.25040)
Andrew Carroll, Nathanael Garey, Eric W. Hirschmann, David Neilsen et al. — 2026-12-15 — topics: numerics, black holes, waveforms

Next generation gravitational wave detectors will require numerical relativity waveforms much more accurate than those computed today. To address this challenge, we develop compact finite difference (CFD) operators for numerical relativity and implement them in the Dendro-GR code. ... We improve the Kreiss-Oliger dissipation by weighting it by the shift to suppress noise near the black hole horizon.

## [Tidal Excitation of Gravity Modes in Binary Neutron Star Inspirals with High-Accuracy Numerical Relativity](https://arxiv.org/abs/2612.22738)
Elias R. Most — 2026-12-14 — topics: neutron stars, numerics

We present the first simulations in full numerical relativity to resolve a tidal resonance of a core buoyancy ($g$) mode during binary neutron star inspiral. This is enabled by well-balanced canonical hydrodynamics based on the Carter--Lichnerowicz equation leading to thermodynamically consistent inspirals.

## [Microphysical Constraints on Sub-solar Mass Neutron Star Formation in Collapsar Disks](https://arxiv.org/abs/2612.07422) *(missed 12 Dec)*
Patrick Chi-Kit Cheong, Stephan Rosswog — 2026-12-04 — topics: neutron stars, initial data

Recent analytic estimates and shearing box simulations suggest that collapsar disks can fragment into clumps that subsequently collapse into sub-solar mass neutron stars. We test the microphysical viability of this hypothesis using exact finite-temperature Tolman-Oppenheimer-Volkoff solutions and general-relativistic hydrodynamics simulations with sophisticated neutrino transport.

## [Dynamical formation of bosonic cores in TOV Stars coupled to a massive complex scalar field](https://arxiv.org/abs/2612.18638)
Elishah Candanosa, Miguel Alcubierre, Matthew P. Smith — 2026-12-11 — topics: fields and cosmology, neutron stars

We present $3+1$ numerical relativity simulations in spherical symmetry of a TOV star accreting a gaussian shell of massive complex scalar field, modeling a bosonic dark matter environment. Under our fully non-linear evolutions, we prove that the scalar field invariably falls into the gravitational potential well of the star, forming a bosonic core, and that gravitational cooling plays a crucial role in the dynamics of the system.

## [Characteristic-characteristic evolution and nonlinear memory at black hole horizons and null infinity](https://arxiv.org/abs/2612.24812)
Jia Du, Delong Kong, Pujian Mao, Yu Tian et al. — 2026-12-15 — topics: waveforms, black holes

In this paper, we develop a characteristic-characteristic evolution scheme by matching two characteristic evolutions formulated in ingoing and outgoing Bondi-Sachs coordinates. Using this scheme, we numerically investigate the fully nonlinear scattering of quadrupolar wave packets by a Schwarzschild black hole and the resulting gravitational memory at the dynamical apparent horizon, the event horizon, and null infinity.

## [Superconvergent discontinuous Galerkin solver for the s=+/-2 Bardeen-Press equation with eccentric point-particle sources](https://arxiv.org/abs/2612.21898)
Som Dev Bishoyi, Scott E. Field, Gaurav Khanna, Sigal Gottlieb et al. — 2026-12-14 — topics: numerics, waveforms

Accurate gravitational waveforms from extreme-mass-ratio inspirals are needed to interpret signals from future space-based gravitational wave detectors. We develop a time-domain discontinuous Galerkin (DG) solver for the Bardeen-Press equation (the $a=0$ Teukolsky equation) to model gravitational waves from a small black hole on an eccentric orbit around a much more massive Schwarzschild black hole.

## [Hyperboloidal method for kink collisions in two-dimensional dilaton gravity](https://arxiv.org/abs/2612.22601)
Zhen-Tao He, Yuan Zhong, Anıl Zenginoğlu — 2026-12-14 — topics: formulations, waveforms

Studying radiative degrees of freedom in kink collisions is essential for understanding kink interactions, especially when internal modes can radiate, yet a fully developed framework has been lacking. We present a scri-fixing hyperboloidal approach for nonlinear kink collisions in two-dimensional dilaton gravity, using hyperboloidal slices that extend to the asymptotic anti-de Sitter Poincaré horizons to extract outgoing radiation and quantify the radiated energy.

## [Consistent Covariant Scale-Bridging for Relativistic Astrophysics: From Kinetic Theory to Radiation Magnetohydrodynamics](https://arxiv.org/abs/2612.22816)
Hyerin Cho, Elias R. Most — 2026-12-14 — topics: neutron stars, numerics

Simulations of compact object feeding and feedback must resolve the inner accretion flow and evolve long enough for the outer gas to respond. ... Here we extend the time dilation method, which avoids these discontinuities but was only formulated for Newtonian dynamics, to general relativity with radiation.

## [Long-term Effects of Fast Flavor Conversion in a Black Hole-Torus System](https://arxiv.org/abs/2612.08365) *(missed 12 Dec)*
Kyohei Kawaguchi, Hiroki Nagakura, Sho Fujibayashi, Masaru Shibata — 2026-12-04 — topics: neutron stars

We investigate the long-term effects of fast flavor conversion (FFC) in a black hole--torus system using axisymmetric general-relativistic neutrino-radiation viscous-hydrodynamics simulations. We employ four-species Monte Carlo (MC) neutrino transport and incorporate FFC using a Bhatnagar--Gross--Krook model.

## [Closure-Free Bounds on Fast Neutrino Flavor Growth over Three-Dimensional Wavevectors: Applications to Neutron-Star Mergers](https://arxiv.org/abs/2612.22528)
M. Sujan Islam, M. Morsalin Hasan, Sabbir Ahamed, T. Islam Rupom et al. — 2026-12-14 — topics: neutron stars

Neutron-star merger transport simulations commonly provide neutrino number densities and fluxes, but fast flavor growth depends on unresolved angular distributions. We derive sharp closure-free growth bounds from these moments and quantify the effects of species-specific constraints.

## [A Guide to the Critical Collapse of a Perfect Fluid](https://arxiv.org/abs/2612.11898) *(missed 12 Dec)*
Craig R. Clark, Guilherme L. Pimentel — 2026-12-07 — topics: fields and cosmology

A spherically symmetric cloud of a perfect fluid provides a very simple, tractable example of the "critical collapse" phenomenon: the appearance of universal scaling laws at the threshold between dispersion and black hole formation.

## [To Infinity and Beyond: The Perfect Fluid Critical Spacetime](https://arxiv.org/abs/2612.11914) *(missed 12 Dec)*
Craig R. Clark, Guilherme L. Pimentel — 2026-12-07 — topics: fields and cosmology

At the threshold between dispersion and black hole formation, the collapse of a perfect fluid is governed by a continuously self-similar spacetime containing a naked singularity.

## [Nonlinear gravitational tails of Minkowski spacetime: mimickers, spacetime formulae, and the curvature origin of second-order black hole tails](https://arxiv.org/abs/2612.11693) *(missed 12 Dec)*
Andrzej Rostworowski — 2026-12-07 — topics: waveforms

Minkowski spacetime, the simplest solution of Einstein's equations, is the end state of gravitational dynamics without collapse and the far zone of any asymptotically flat black hole.

## [Online Load Balancing of High-Order Mixed-element Simulations on Heterogeneous Architectures](https://arxiv.org/abs/2612.20975)
Sambit Mishra, Semih Akkurt, Freddie Witherden — 2026-12-13 — topics: computing

We present an online load balancing method for heterogeneous high-order flux reconstruction simulations on mixed unstructured meshes. The method infers cost imbalance from MPI wait-time statistics to derive a target load distribution.

## [Hadron-Quark Transition from Neutron-Star Observations and Prospects for Kilohertz Gravitational Waves](https://arxiv.org/abs/2612.08722) *(missed 12 Dec)*
Yong-Jia Huang — 2026-12-05 — topics: neutron stars

Understanding the QCD phase structure at low temperature and high baryon density is an open problem in modern physics. In this paper, we synthesize recent progress on this problem through data-driven equation-of-state inference and numerical-relativity simulations of binary neutron star mergers.

## Skipped (one line each)

- [2612.18088](https://arxiv.org/abs/2612.18088) NR surrogate for eccentric nonspinning BBH (NRSurE_q4NoSpin), waveform modelling.
- [2612.17539](https://arxiv.org/abs/2612.17539) 2PN radiation-reaction torque for eccentric precessing binaries, PN.
- [2612.24350](https://arxiv.org/abs/2612.24350) Eccentricity in GW200129, data analysis.
- [2612.05446](https://arxiv.org/abs/2612.05446) *(missed 12 Dec)* SVD structure of post-peak BBH waveforms, waveform modelling.
- [2612.15685](https://arxiv.org/abs/2612.15685) *(missed 12 Dec)* Prompt response in Schwarzschild II, perturbation theory.
- [2612.22570](https://arxiv.org/abs/2612.22570) Boson stars in nonminimal vector–tensor gravity, static solutions only.
- [2612.16293](https://arxiv.org/abs/2612.16293) Boson stars in a vector–Kalb–Ramond model, EMRI templates.
- [2612.23674](https://arxiv.org/abs/2612.23674) Instability of EsGB wormholes, linear analysis.
- [2612.18145](https://arxiv.org/abs/2612.18145) Growing-mode rigidity, Kerr–Newman, mathematical GR.
- [2612.12158](https://arxiv.org/abs/2612.12158) *(missed 12 Dec)* Synchronized scalar clouds on Kerr, linear test field.
- [2612.18223](https://arxiv.org/abs/2612.18223) Universal relations of multipoles and tidal deformabilities.
- [2612.14179](https://arxiv.org/abs/2612.14179) *(missed 12 Dec)* Fractional power law for BNS tides, EOS theory.
- [2612.24814](https://arxiv.org/abs/2612.24814) Fermi-liquid EOS uncertainties, nuclear theory.
- [2612.17525](https://arxiv.org/abs/2612.17525) SIGWs across a kination–radiation transition, perturbative (Boltzmann).
- [2612.23430](https://arxiv.org/abs/2612.23430) SIGW LISA forecast, data analysis.
- [2612.20096](https://arxiv.org/abs/2612.20096) GWs from DBI inflaton oscillons, lattice (not NR).
- [2612.11886](https://arxiv.org/abs/2612.11886) *(missed 12 Dec)* Two-temperature GRRMHD thin disk, accretion astrophysics.
- [2612.17558](https://arxiv.org/abs/2612.17558) GPU release of a multiphysics particle code, not NR.
- [2612.17550](https://arxiv.org/abs/2612.17550) GR particle-in-cell code, plasma.
- [2612.23191](https://arxiv.org/abs/2612.23191) 2D MRI parasitic modes, shearing box.
- [2612.24273](https://arxiv.org/abs/2612.24273) MHD accretion onto isolated BHs in the Galactic Centre.
- [2612.15674](https://arxiv.org/abs/2612.15674) *(missed 12 Dec)* Emulator for BH–NS disk ejecta, machine learning.
- [2612.20101](https://arxiv.org/abs/2612.20101) / [2612.20102](https://arxiv.org/abs/2612.20102) Fast-flavor depolarisation theory.
- [2612.19540](https://arxiv.org/abs/2612.19540) Benchmark solutions for second-order dissipative hydro (Bjorken/Gubser), heavy-ion.
