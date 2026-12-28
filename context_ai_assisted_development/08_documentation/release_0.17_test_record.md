# Release 0.17.0: the test record

Drafted on 28 December 2026, filled on 28 December 2026. The record itself is `benchmarks/release_records/0.17.0.json`, made by `benchmarks/tools/release_record.py` from the suites' logs; the commands are in [`release_0.17_checklist.md`](release_0.17_checklist.md), step 4.
The final code is 10b0a1e7; after it only texts changed, one test (a668dd24, below) and the record itself. On it ran: both processor suites, the address checker, the release integration test, the tests that measure a time, every test of a universe in blocks and the printed harmonic equations on the card.
The other tests on the card and the long tests of the processor ran on 3f30d1d4. Between the two only the kernels of a universe in blocks changed (`gpu/src/multi/periodic.cu`), and two tests.

**Four tests failed on the RTX 4090 on 3f30d1d4 and pass on 10b0a1e7.** Three are of a universe in blocks: NVIDIA's compiler gave two arrays of one kernel the same place, and the rates of the conformal factor and of three components of the metric were lost. The fault came with the printed equations of 0.17 and was in no release.
The fourth, the printed harmonic equations, was a mistake of the test: it gave the text for AMD's compiler to NVIDIA's.
One test of the processor suite, of two stars with chains, failed on 3f30d1d4 because it expected the card memory from before the saving of 0.17; its text is corrected.

**The address checker found one mistake, in a test.** `a_box_too_small_for_its_stencils_is_refused_by_name` gave 24 fields to kernels made for a Maxwell field of six, and these wrote four rates past the end of an array.
A run takes the number of fields and the kernels from the same model, so no run does this. The test now gives 28; with the checker it passes on a668dd24 with 0 reports.

## 1. The suites

| Suite (its name in the record) | Where | 0.16.0: passed / failed / ignored, time | 0.17.0 |
|---|---|---|---|
| Processor suite | Ryzen 9 7950X3D | 1247 / 0 / 110, 4470 s | 1313 / 0 / 129, 3002 s |
| GPU suite, emulated | the same | 407 / 0 / 44, 2063 s | 423 / 0 / 51, 2370 s |
| GPU suite, emulated, with the address checker | the same | 402 / 0, 0 reports, 3218 s | 419 / 0 / 51, 5265 s, 1 of them in a repeat, 0 reports |
| GPU suite on the card | RTX 4090 | 283 of 283 | 303 / 0 / 0, 22702 s, 4 of them in a repeat |
| Golden runs on the card (public name: regression tests) | RTX 4090 | 23 / 0, 1840 s | 23 / 0 / 0, 528 s |
| Run files on both devices | RTX 4090 | 6 / 0, 277 s | 6 / 0 / 0, 198 s |
| Options on the card | RTX 4090 | 48 of 48 | 51 / 0 / 0, 1829 s |
| Release integration test | RTX 4090 | 37 of 37 quantities, 15504 s | 37 of 37 quantities, 11125 s |
| Long tests of the processor | Ryzen 9 7950X3D | 27 of 27 | 28 of 28 |
| Python packages (one since 0.17) | laptop | 20 / 0 / 0 | 21 / 0 / 0, 2 s |

**One test failed twice and is released as failed (D153).** `cost_of_matter` predicts the time of a step for a whole star from a box without matter and a box full of it. The criterion F7-d allows 15 %; for M1 the prediction is 15.2 % too low, in the repeat too. In 0.16 it was 13.5 %.
The step of the whole star is 9 % faster than in 0.16 (157 against 172 ns per point); the box without matter gained more than the box full of it. The limit is not changed. A miss leaves r at 0, as it is for every kind of star, so nothing that a run does depends on it.

## 2. What is not in it

- The whole GPU suite has not run on the RX 9070 XT, and no run on two computers has been made.
- `printed_equations_give_the_same_bits_for_every_set_of_options` with all 960 sets of options (part `sets`) runs after the release if it has not run before.
- 305 tests of the GPU suite are listed on a card with `sets` among them. 304 are asked for: the 303 of the table and `cost_of_matter`.
