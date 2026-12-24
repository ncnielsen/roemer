# Which problems side by side? A short list for the Author's decision (D94)

24 December 2026. Nine problems, each different from the others in physics, method or hardware. "Can do it" was read in each code's own files or documentation on this day (the file is named); none but the first has been built. **The hours are guesses except row 1**; "card" is the RTX 4090.
Every row gets a plan in [the form](README.md) before it runs. Order: by use for the failed comparisons, then by cost.

| | Problem | Code, version seen, licence | On a card? | What it shows that the others cannot | Hours |
|---|---|---|---|---|---|
| 1 | **Star at rest** ([planned](star-at-rest/PLAN.md)) | GR-Athena++ f534ca0f, BSD 3 | no | whether our outer boundary and the reconstruction cause the drift, on the very same points | 21 on 16 threads, measured |
| 2 | **Unstable star that expands and swings back** | NRPy d7cc9441 with its fluid part GRoovy, `nrpy/examples/groovy_TOV_BSSN.py` (spherical coordinates, evolved spacetime, the same kind of gauge as ours); second choice SpECTRE, `GhMhdTovCartoon.yaml` | no (this example) | the *right* bounce heights: in spherical coordinates the star can be computed far finer than in 3D, so it is a reference, where the papers' own curves differ | 4 processor |
| 3 | **Binary black hole from identical data (R1)** | AthenaK d59a54ba, BSD 3, `inputs/z4c/twopuncture` | **yes** | moving refinement and the waves of two codes with no fluid in the way; also the speed of both on the same card | 6 card, after a trial for its memory |
| 4 | **Waves at infinity from one recorded sphere** | SpECTRE c05896b7, MIT, `CharacteristicExtract` (reads other codes' spheres) | no | our wave extraction *alone*: both read the same record of our own run, so the simulation drops out | 3 processor, and 3 to build |
| 5 | **Magnetised star** | AsterX 7e70efa1, LGPL 3, in the Einstein Toolkit (release ET_2026_05), `magTOV_Z4c_AMR.par`: our star, K = 100, ρ_c = 1.28·10⁻³ | **yes** | the magnetic field's decay and the atmosphere's part in it; it evolves the vector potential, as we do | 6 card, and a day to build |
| 6 | **Spinning black hole alone** | NRPy, `spinning_blackhole.py` (spin 0.8, cylindrical coordinates) | **yes** (`--cuda`) | spin, horizon finder and the settling of the gauge, against coordinates that fit the hole | 2 card |
| 7 | **Neutrinos: beam past a hole, shadow, diffusion, glowing sphere** | GR-Athena++, `m1_tests` (its own problem set) | no | transport of neutrinos, which no other row touches, partly with exact answers | 3 processor |
| 8 | **Gravitational waves from early density waves** | SIGWAY b4ff9cb0 (second-order theory, no simulation) | not needed | cosmology: at small amplitude our full simulation must meet perturbation theory; at large amplitude it must leave it | 1 processor, and 4 card for ours |
| 9 | **Two neutron stars that merge** | AthenaK, `src/pgen/dyn_grmhd/lorene`: can read the same star data as we do | **yes** | whether another code's merger time settles as the grid gets finer, at our coarse spacings, where ours does not | not known: a 1 h trial first; likely 10 to 40, perhaps a rented card |

**Together about 80 h**, without row 9: some 50 of the processor and 20 of the card, and 2 to 3 days of building and planning.

**I would begin with 1, 2 and 4**: two failed groups and the waves, no card, cheap. Then 3 and 9 with one build. 5, 6, 7 and 8 widen the picture but serve no failed comparison directly (5 the magnetised ones, later).

**Left out, and why.** *Noise test, gauge wave, expanding universe:* done in GR-Athena++ already; again in another code would be nearly the same. *Boson and Proca stars:* no public evolution code with such an example was found, only published waveforms. *Black holes with a scalar field (Gauss–Bonnet):* not looked for.
*GRTeclyn and GRChombo:* examples for a binary and a scalar field exist, but the binary would repeat row 3. *GR1D:* its slicing cannot be matched to ours, NRPy's can.

**Caution.** SpECTRE's method for row 4 is the one ours was written from, by its paper: agreement shows that we wrote it correctly, not that the method is right. Row 9 needs a library for the star data that may have to be built.
