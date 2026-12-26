The text below the line is that of the release page of 27 December 2026 and, shortened, of the website's news.

---

**Roemer 0.16.0: repairs of silent faults, waves read on enough points**

This version repairs faults that gave wrong numbers without a message. Please read the first list if you have results from an older version.

**What was wrong and is mended**
- Gravitational waves were read on too few points (12 rings on a sphere), so that short waves in the fields counted as part of the signal. The default is 48 now, for `waves`, `psi4` and the record for waves at infinity; the mass and angular momentum of `adm` are read on 48 as well.
- The tracked path of a black hole ran ahead of the hole by about one coarse step.
- A horizon read on too coarse a grid gives a warning, and one that nearly fills its box is found at every output.
- Boson and Proca stars that were wrong without an error are right, or refused.
- A compact star from `kind = "xcts"` could be the wrong star. It is the star asked for now, or an error.
- With a nuclear table, cold matter could be deleted.
- A universe on several cards was planned with too short a time.

**New**
- NVIDIA cards joined by NVLink copy directly to each other: 261 to 267 GB/s instead of 9 to 14. Two neutron stars run 5.4 % faster; the other runs hardly change, because copies are a small part of them.
- A run can start from a single spinning black hole of FUKA 3.0.
- Two options for experiments: the condition at the outer edge (`outer_edge`) and the order at the joins of refinement boxes (`join_order`).

**What you may have to change**
- One or two punctures with a momentum or a spin are solved spectrally by default. The old way: `solver = "finite-difference"`.
- With `formulation = "gh"` a black hole at rest keeps its outer edge fixed by default. The old way: `boundary = "radiative"`.
- Values of `waves`, `psi4`, `cce_worldtube` and `adm` change where the run file gives no `n_theta`. A run that is resumed keeps the number it began with.

**Known limitations**
- A star at rest drifts when the outer edge of the grid is close to it, by 0.9 to 2 % of its central density at 2.6 star radii (measured with a development version). Keep the edge well away.
- Boson stars with a thin wall: two solitonic stars that lie close together can be left out without an error (measured for `sigma0` = 0.0707). A repair is planned for 0.17.
- Neutrino rates in very dense matter are partly too large. A repair is planned for 0.17.
- **An AMD card has run a part of the tests.** 174 of the 410 GPU tests have run with 0.16.0 on a Radeon RX 9070 XT, and all 174 passed. The other 236 follow; the last complete run is that of version 0.15.0 (377 tests, all passed). If a fault is found, it is told and repaired in 0.16.1.

**Tested on NVIDIA RTX 4090 cards, all passed:** 283 GPU tests, 23 regression tests, 6 whole run files on both devices, 48 tests of options and new parts, and the release integration test with 37 quantities within tolerance. One GPU test found a fault in the linear system's output for observers; it is repaired and the test passes.

Everything in detail: [changelog](https://github.com/ncnielsen/roemer/blob/main/CHANGELOG.md).
