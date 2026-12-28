# Release 0.17.0: the test record

Drafted on 28 December 2026 before the suites had ended. The record itself is `benchmarks/release_records/0.17.0.json`, made by `benchmarks/tools/release_record.py` from the suites' logs; the commands are in [`release_0.17_checklist.md`](release_0.17_checklist.md), step 4.
All suites ran on d716b43e; after it only texts changed, but for the record itself.

## 1. The suites

| Suite (its name in the record) | Where | 0.16.0: passed / failed / ignored, time | 0.17.0 |
|---|---|---|---|
| Processor suite | Ryzen 9 7950X3D | 1247 / 0 / 110, 4470 s | TO FILL |
| GPU suite, emulated | the same | 407 / 0 / 44, 2063 s | TO FILL |
| GPU suite, emulated, with the address checker | the same | 402 / 0, 0 reports, 3218 s | TO FILL |
| GPU suite on the card | RTX 4090 | 283 of 283 | TO FILL |
| Golden runs on the card (public name: regression tests) | RTX 4090 | 23 / 0, 1840 s | TO FILL |
| Run files on both devices | RTX 4090 | 6 / 0, 277 s | TO FILL |
| Options on the card | RTX 4090 | 48 of 48 | TO FILL |
| Release integration test | RTX 4090 | 37 of 37 quantities, 15504 s | TO FILL |
| Long tests of the processor | Ryzen 9 7950X3D | 27 of 27 | TO FILL |
| Python packages (one since 0.17) | laptop | 20 / 0 / 0 | TO FILL |

## 2. What is not in it

- The whole GPU suite has not run on the RX 9070 XT, and no run on two computers has been made.
- `printed_equations_give_the_same_bits_for_every_set_of_options` with all 960 sets of options (part `sets`) runs after the release if it has not run before.
- 304 tests of the GPU suite are listed on a card with `sets` among them; 303 are asked for.
