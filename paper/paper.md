---
title: 'Roemer: numerical relativity in Rust, verified bit for bit on consumer and data-centre GPUs'
tags:
  - Rust
  - numerical relativity
  - general relativity
  - gravitational waves
  - black holes
  - neutron stars
  - GPU
authors:
  - name: Niels Christian Nielsen
    affiliation: 1
    # orcid: 0000-0000-0000-0000   # TODO(Author): add ORCID
affiliations:
  - name: Numerical Solution ApS, Copenhagen, Denmark
    index: 1
date: 17 December 2026
bibliography: paper.bib
---

<!--
Draft of 17 December 2026 for the Author's review; not submitted. Every number is taken from the repository or the
website (sources in paper/code_paper/main.tex). Open items for the Author are marked TODO(Author).
-->

# Summary

Roemer solves Einstein's equations of general relativity numerically. It evolves the geometry of spacetime itself,
together with the matter in it, and so simulates black holes, neutron stars and the gravitational waves they emit:
orbiting black-hole binaries through merger and ringdown, neutron stars that oscillate, migrate or collapse to black
holes, and binary neutron-star mergers. It is written in Rust and runs on the processor or on a single NVIDIA (CUDA)
or AMD (HIP) graphics card, and every GPU result equals the processor's bit for bit. A simulation is described by a
short TOML run file and started with one command (`roemer run`); it checkpoints itself, and a resumed run equals an
uninterrupted one bit for bit. Every output file carries the run file, the code version and its commit. The software
is distributed as Rust crates (`roemer`, and the library crates named `numerical-relativity…`) and as a Python
package, under the MIT or Apache-2.0 licence.

# Statement of need

Numerical relativity is the tool for computing gravitational waveforms and the outcomes of compact-object mergers
where approximations fail. Running it usually requires a compute cluster, a large framework and a considerable time
to learn. Roemer is aimed at researchers and students who want to run, check and extend such simulations on hardware
they can buy or rent by the hour: one consumer GPU, or one data-centre card. A standard equal-mass black-hole binary
(the R1 configuration of @Bruegmann2008), for example, runs through merger in under two hours on an RTX 4090, and its
final black hole agrees with the SXS catalogue [@Scheel2025] to 0.01 % in mass.

Two properties are central. First, reproducibility: the GPU kernels perform the same floating-point operations in
the same order as the Rust code, so the processor serves as the oracle for every GPU path, and the comparison has
been run on 33 graphics-card models, from consumer to data-centre cards. Second, extensibility in one language:
matter plugs in through a `Matter` trait that works on the processor and the GPU, and a study can add its own run
files and measurements as an extension of the `roemer` program without changing the core.

# State of the field

Established, community-developed codes include the Einstein Toolkit [@Loeffler2012], with BSSN and Z4c finite-difference
evolution and many physics modules; SpECTRE [@Kidder2017], a discontinuous-Galerkin code in the generalized harmonic
formulation; GRChombo [@Clough2015; @Andrade2021], a CCZ4 code with adaptive mesh refinement; and GR-Athena++
[@Daszuta2021] and its GPU successor AthenaK [@Fields2024], built on the Athena++ and Kokkos frameworks. Several of
these are being ported to GPUs; GRaM-X [@Shankar2023] is a GPU-based code in the Einstein Toolkit. Roemer does not
replace any of them, and it implements less physics than the frameworks (no magnetic fields or neutrinos in the
released version, one GPU per run). It was built rather than contributed to an existing framework because its design
goals touch every layer: a single language from the run file to the GPU kernel, bit-for-bit equality between the
processor and every GPU path as a tested invariant, and packaging with the standard Rust and Python tools. The
comparisons it relies on use the published results of these codes as references (for example GR-Athena++ and BAM
for the neutron-star binary, @Cook2023).

# Software design

The evolution solves the 3+1 equations in the Z4c formulation [@Bernuzzi2010; @Hilditch2013], with CCZ4
[@Alic2012], Z4cc and BSSN [@Shibata1995; @Baumgarte1998] as options on the same variables, 1+log or harmonic
slicing and the Gamma-driver shift of the moving-puncture method [@Campanelli2006; @Baker2006]. Space is discretised
with fourth-order finite differences, Kreiss–Oliger dissipation and Berger–Oliger mesh refinement [@Berger1984]:
nested boxes, boxes that follow each black hole and merge with it, or adaptive regridding. Time integration is RK4 or
a low-storage fourth-order scheme. Matter is coupled through its stress-energy; built in are Maxwell's equations, a
scalar field and a relativistic perfect fluid in the Valencia formulation [@Banyuls1997] with WENO-Z reconstruction
[@Borges2008] and HLLC fluxes [@Mignone2005]. Initial data include Bowen–York punctures (also to spectral accuracy),
TOV stars, an XCTS elliptic solver, and imported LORENE binary neutron stars [@Gourgoulhon2001]. Measurements include
apparent and common horizons with mass, spin and multipoles, $\Psi_4$ modes extrapolated to infinity, the strain,
ADM and Komar integrals, the constraints and a closed rest-mass budget for fluids.

A simulation is an *Evolver* (a system on a backend: processor or GPU, in-core or out-of-core) advanced in time,
with *Observers* that measure it and checkpoints that make it resumable. The GPU kernels are generated as CUDA or HIP
source, compiled at start-up (NVRTC, hipRTC) with fused multiply–add disabled, and reductions are summed in a fixed
order on both sides. When the grid exceeds the card's memory, the state stays in pinned host memory and is streamed
through the card in slabs (out-of-core), with results equal to the in-core run. Each fast path keeps a slow twin as a
test oracle, and an `emulate` feature compiles the kernels as C++ on the processor so that the GPU tests also run on
machines without a card. Independent runs can be distributed across machines with `roemer cluster`.

# Quality control

The test suite (307 tests at release 0.9.2) checks exact solutions at the scheme's convergence order, bit-for-bit
identities (resume against straight run, GPU against processor, counting differing values), and robustness (damaged
or mismatched checkpoints are refused). Continuous integration runs the CPU suite, clippy and the user guide build.
The community "Apples with Apples" testbeds [@Alcubierre2004] are run with Z4c and CCZ4 under the settings of
@Daverio2018; results, including the expanding Gowdy test that fails as for every published scheme, are on the
Verification page. Before each release an integration test on an RTX 4090 runs three complete simulations (the R1
binary, an unstable star's collapse, a head-on collision) and compares 17 quantities with recorded references; its
log is kept in the repository. Published comparisons include the R1 binary [@Bruegmann2008] (final mass 0.9515
against 0.9516 in SXS:BBH:1132, $\Psi_4$ (2,2) mismatch $8.5\times10^{-4}$, merger time within 0.4 M of the paper
measured at the same radius), the collapse and migration of an unstable neutron star [@Font2002; @Baiotti2005], and a
binary neutron-star merger in which the merger time and frequency agree with published runs [@Cook2023] to a few per
cent, while the three resolutions do not yet converge. Known failures and limits are listed with the results.

# Research impact statement

The software was built for, and has been used in, a research study by its author on whether a rotating ring of light
pulses can store rotation in spacetime; the study has been concluded (the answer is no: empty spacetime stores no
rotation, while a gyroscope's angle at the centre accumulates). Three further studies, published with their run
files and analysis on the project website, validate it against the literature (Studies 2–4 above), and a study of the
collapse of rotating light to a black hole has been started. TODO(Author): add any external users, citations or
downloads that can be documented at submission time; JOSS asks for evidence rather than intentions.

# AI usage disclosure

The software, its documentation and this paper were developed with an AI assistant, under the direction of the
author. The author conceived the project and its questions, set the direction and priorities, made the scientific and
design decisions, provided and ran the compute machines, and is responsible for the content. The AI assistant did a
large share of the intellectual and practical work under that direction: it designed numerical methods, tests and
acceptance gates; wrote most of the code (791 of 849 commits at release 0.9.2), including the solver, mesh refinement,
the fluid, initial data, diagnostics and the GPU backends; planned, ran and analysed simulations, including the
negative results; and drafted most of the documentation, the website and the text of this paper. Reviews of the
analysis and of the project were carried out by the author with the assistance of an AI, separately from the work
under review; their findings and the responses are in the repository. The author reviewed, edited and validated the
AI-assisted outputs, and every result is checked by tests or against published work.
<!-- TODO(Author): JOSS's AI Usage Policy asks for "the tools/models used (and versions)". Your rule is not to name
companies or models in public text. Decide whether to name them here for JOSS, or to ask the editors whether
"an AI assistant" suffices. -->

# Acknowledgements

The comparison of the black-hole binary uses the SXS catalogue (SXS:BBH:1132, CC BY 4.0) [@Scheel2025]; the
neutron-star binary uses initial data from LORENE. TODO(Author): funding statement (JOSS requires it, including
whether any sponsor was involved); conflict of interest: the software is published, and its copyright held, by
Numerical Solution ApS, of which the author is managing director.

# References
