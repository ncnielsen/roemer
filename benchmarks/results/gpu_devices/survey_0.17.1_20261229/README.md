# Survey of rented graphics cards with Roemer 0.17.1, 29 December 2026

21 card models, each in a rented computer of RunPod, and the speed of the Author's RTX 4090 for comparison. The NVIDIA cards all ran the same programs: tag v0.17.1 (5f164bdf), built once in the image
`runpod/pytorch:2.4.0-py3.11-cuda12.4.1-devel-ubuntu22.04` with `gpu/survey_card.sh build` and copied to every computer. `gpu/survey_card.sh run` then measured the
speeds, with nothing else running, and ran the tests. The AMD card's programs were built from the same tag with
`gpu/survey_card.sh build hip` in the image `rocm/dev-ubuntu-24.04`. Each card's folder has its own output. The rental of the finished cards cost about $20.

## Speeds

| Card | Wave equation, ns | Z4c right-hand side, ns | the same, 11 to 13 December | Z4c time step, ns | A whole step, s | Start-up, s | $ per hour |
|---|---|---|---|---|---|---|---|
| B200 | 0.05 | 3.2 | 3.4 | 16.3 | 0.053 | 4.2 / 0.5 | 8.99 |
| Instinct MI350X | 0.06 | 3.9 | 5.0 | 18.1 | 0.065 | 0.1 | 5.49 |
| H200 | 0.06 | 4.4 | 4.2 | 20.8 | 0.079 | 4.9 / 0.4 | 5.29 |
| H100 NVL | 0.08 | 5.0 | 4.8 | 23.3 | 0.084 | 4.6 / 0.5 | 3.19 |
| H100 SXM | 0.07 | 5.3 | 4.6 | 24.4 | 0.083 | 4.7 / 0.4 | 4.39 |
| GeForce RTX 5090 | 0.21 | 6.5 | 9.4 | 31.9 | 0.146 | 4.8 / 0.5 | 1.39 |
| RTX PRO 6000 Blackwell | 0.23 | 7.3 | 10.9 | 35.7 | 0.167 | 3.0 / 0.2 | 2.69 |
| A100 80 GB PCIe | 0.15 | 8.2 | 8.2 | 38.7 | 0.128 | 7.0 / 0.7 | 2.09 |
| A100 80 GB SXM | 0.16 | 8.4 | 8.8 | 38.1 | 0.124 | 6.9 / 0.5 | 2.19 |
| RTX 6000 Ada | 0.30 | 9.1 | 12.5 | 43.0 | 0.208 | 5.2 / 0.5 | 1.09 |
| GeForce RTX 4090 | 0.31 | 9.6 | 13.3 | 44.9 | 0.219 | 3.0 | own |
| B300 | 0.27 | 10.8 | 16.0 | 49.4 | 0.250 | 4.9 / 0.4 | 9.29 |
| L40S | 0.35 | 11.0 | 13.4 | 52.5 | 0.248 | 4.5 / 0.5 | 1.09 |
| GeForce RTX 5080 | 0.42 | 13.5 | 19.3 | 66.1 | 0.294 | 5.8 / 0.5 | 0.39 |
| RTX PRO 4500 Blackwell | 0.45 | 14.0 | 20.7 | 68.6 | 0.304 | 6.5 / 0.7 | 0.72 |
| RTX PRO 4000 Blackwell | 0.60 | 18.9 | 27.7 | 91.0 | 0.408 | 5.0 / 0.5 | 0.57 |
| GeForce RTX 3090 | 0.59 | 21.0 | 30.8 | 93.4 | 0.436 | 7.2 / does not run | 0.22 |
| RTX A6000 | 0.61 | 22.4 | 30.3 | 101.3 | 0.466 | 5.5 / 0.5 | 0.69 |
| A40 | 0.68 | 28.1 | 32.9 | 124.4 | 0.540 | 5.8 / 0.5 | 0.59 |
| L4 | 1.03 | 33.9 | 43.0 | 156.4 | 0.651 | 7.1 / 0.6 | 0.69 |
| RTX A4000 | 1.15 | 44.1 | 56.4 | 198.1 | 0.899 | 8.5 / 0.8 | 0.25 |
| RTX 2000 Ada | 1.81 | 58.5 | not measured | 274.0 | 1.240 | 4.7 / 0.5 | 0.24 |

- **Wave equation** (test GP2, 256³ points), **Z4c right-hand side** (GP4, 149³ points) and **Z4c time step** (the same grid, one step of four stages): nanoseconds per
  grid point, the median of three measurements. Lower is faster.
- **11 to 13 December:** the same measurement earlier in the month, with versions 0.2 to 0.6 ([the survey of that time](../runpod_survey_20261212.md)). Those runs were on
  other rented computers and partly with other drivers.
- **A whole step:** two black holes on four levels of 65³ points (`gpu/examples/refined_speed.rs`), one step of the coarsest level with the eight steps of the finest. Runs
  of 5 and of 20 steps were each made twice; the step is the difference divided by 15, so it is free of the start-up.
- **Start-up:** the rest of the same measurement, first with version 12.4 and then with version 12.9 of NVRTC, NVIDIA's compiler library, which translates the kernels when a run starts. The whole step in
  the table is with 12.9. The step itself takes nearly as long with either library; the start is several seconds shorter with the newer one.
  "Does not run": the driver of the computer with the RTX 3090 (565.57, CUDA 12.7) refuses what NVRTC 12.9 makes, as that version is newer than the driver; its step is from 12.4.
  One number: the AMD card uses AMD's own compiler, the RTX 4090 the NVRTC of its system.

The cards that compute slowly in double precision (consumer and workstation cards, A40, L4, L40S, B300) need 15 to 33 % less time per right-hand side than two weeks before, the MI350X 22 % less. The A100 cards and the B200 are within 6 %
of their earlier speed. The three Hopper cards (H100 SXM, H100 NVL, H200) are 4 to 15 % slower; on the H100 SXM the release is the cause (next section), on the other two it has not been examined.

## Three versions on one H100

One rented H100 SXM ran the same test of the right-hand side with three versions in turn, three times (29 December 2026, NVRTC 12.4, `versions_h100.log`). The three rounds agree within 1 %:

| Version | Right-hand side, ns per point | Whole RK4 step, ns per point |
|---|---|---|
| 0.4.0 | 4.6 | not in that version's test |
| 0.16.1 | 4.8 | 22.4 |
| 0.17.1 | 5.3 | 24.3 |

0.17.1 takes 11 % longer than 0.16.1 for a right-hand side and 9 % longer for a step on this card. Release 0.17 replaced the
kernel written by hand by one printed from the equations. On the RTX 4090 the release is faster than the earlier ones, on the H100 slower. Which part of the
change costs the time on the H100 has not been examined.

## Tests

**Thirty basic tests** compare the card with the processor in the same computer: grids and refined boxes, black holes, stars with magnetic fields, tabulated matter and
neutrinos, cosmology, initial data, and the other theories of gravity. All 30 passed on every rented card (`basic.results`).

**The 23 regression tests** compare whole short runs with values that were stored on the Author's computer. On the AMD Instinct MI350X all 23 were
identical; its computer had version 2.39 of the system's library glibc. On every NVIDIA card 18 were identical and five were not:
`chains_common`, `cosmology`, `tov_collapse`, `refined_collapse`, and `a_collapse_from_the_processor`, which continues `refined_collapse` from the processor. Every card gave
the same five results, and they are the results of the processor too:

- The processor of the computer with the RTX PRO 4000 gave, for the same runs, exactly the cards' values (`processor_golden.log`).
- The cause is the system's mathematics library, glibc's `libm`, which was version 2.35 on the rented computers and is 2.43 on the Author's. The Author's processor gives the stored values with its own library.
  With only that library exchanged for version 2.35, the same program on the same processor gives exactly the cards' values.

So the cards and the processors agree to the last bit wherever they use the same library, and functions such as the logarithm may differ in the last digit between versions of it.
The script counts these five as failed, and the files here say so.
