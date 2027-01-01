# Release 0.18.0: the test record

Drafted on 31 December 2026, filled on 1 January 2027. The record itself is `benchmarks/release_records/0.18.0.json`, made by `benchmarks/tools/release_record.py` from the suites' logs; the commands are in [`release_0.18_checklist.md`](release_0.18_checklist.md), step 4.
Both processor suites ran on 03d0b162. The tests on the RTX 4090 ran on 15706b12; between the two only texts changed, the comment of one example, and the oldest Rust the package names (1.89).
Everything had passed once before on 281681df. After that commit RTX 50 cards got another way of compiling their programs (15706b12, one file), and the processor suites and the tests on the RTX 4090 ran again. The comparisons with papers, the address checker and the long tests of the processor were not repeated: a card before the RTX 50 gets the program it had.

## 1. The suites

| Suite (its name in the record) | Where | 0.17.1: passed / failed / ignored, time | 0.18.0 |
|---|---|---|---|
| Processor suite | Ryzen 9 7950X3D | 1318 / 0 / 127, 2889 s | 1414 / 0 / 138, 9972 s |
| GPU suite, emulated | the same | 423 / 0 / 51, 2261 s | 487 / 0 / 62, 6472 s |
| GPU suite on the card | RTX 4090 | 303 / 0 / 0, 23261 s | 337 / 0 / 0, 78745 s |
| Golden runs on the card (public name: regression tests) | RTX 4090 | 23 / 0 / 0, 442 s | 23 / 0 / 0, 1826 s |
| Run files on both devices | RTX 4090 | 6 / 0 / 0, 182 s | 7 / 0 / 0, 361 s |
| Options on the card | RTX 4090 | 51 / 0 / 0, 2133 s | 56 / 0 / 0, 3763 s |
| Release integration test | RTX 4090 | the short one, 1132 s | 48 of 48 quantities, 17677 s |
| Python packages | laptop | 21 / 0 / 0, 2 s | 21 / 0 / 0, 2 s |

**The comparisons with papers that need a card** passed on 281681df on the RTX 4090: 12 of 12.

## 2. Long tests of the processor

They ran on 797d55ef on two laptops, each test by itself. After it only three tests, messages, texts and the version changed.

- **One misses its criterion and is released so.** `the_second_computer_keeps_no_universe`: the second computer's main memory grows by 18 % during a universe on two computers, where 10 % is allowed. It needs 0.300 GB, below the 0.5 GB of the other criterion. It has missed since it was written, and the limit is not changed.
- Two tests of a universe no longer fitted the program and are corrected (8b654b1c, 08827da3); both pass.
- The last one, `tov_fmode_coupled_converges`, ran for 28 hours and passed: the star's frequency is 1.2316, 1.4186 and 1.4318 kHz at spacings 1, 0.5 and 0.25 against 1.442 kHz.

## 3. Other cards

| Card | Version | Result |
|---|---|---|
| Tesla V100, rented | 281681df | 286 of 286 GPU tests |
| A100, rented | 281681df | 286 of 286 GPU tests |
| GeForce RTX 5080, rented | 15706b12 | 368 of 373. The other five are regression tests; they differ because the system's mathematics library on that computer is older than the one with which their values were stored |
| Radeon RX 9070 XT | e7c50726 | 476 passed. One was stopped by its limit of 90 minutes, one needed more memory than was free, and 20 did not run, because the computer was needed elsewhere |

## 4. What misses a criterion and is in it

- **Cost of matter:** the time that the program predicts for a step of a star with M1 neutrinos is 15.2 % too low, and 15.3 % in the repeat, where 15 % is allowed. The same test missed by as much in 0.17.0 and 0.17.1. No run uses this number, and the limit is not changed.
- **Less memory for stars (K7):** in one of seven cases a step takes 3.08 % longer than before, where 3 % is allowed.
- **The gravity option (P3):** gas around a puncture misses its criterion at both spacings tried. The option is off unless a run file asks for it.
- **The option at the outer edge:** a star's density rises by 0.7 %, where 0.26 % is allowed. It too is off unless asked for.
