# Release 0.16.0: the test record

Drafted on 26 December 2026 before any suite had run, and filled in the same day.
**Two commits.** The suites ran on bcd4dea2, whose code is the release's. 239 GPU tests on the card, 13 of the 27 long tests and the integration test had run on 9118ed33 before it. Between the two lie the image of the linear system on the card (`gpu/src/linear.cu`, `gpu/src/lib.rs`), four stored digests (D134) and texts; every test of the linear system has run again on a card.
The record itself is `benchmarks/release_records/0.16.0.json`, made by `benchmarks/tools/release_record.py` from the suites' logs. The commands are in [`release_0.16_checklist.md`](release_0.16_checklist.md), step 4.

## 1. The suites

| Suite (its name in the record) | Command, or the part of [`card016.sh`](card016.sh) | Where | 0.15.0: passed / failed / ignored, time | 0.16.0 |
|---|---|---|---|---|
| Processor suite | `cargo test --release --workspace --exclude numerical-relativity-python` | Ryzen 9 7950X3D | 1101 / 0 / 96, 3511 s | 1247 / 0 / 110, 4470 s |
| GPU suite, emulated | `cargo test --release -p numerical-relativity-gpu --features emulate` | the same | 372 / 0 / 39, 1616 s | 407 / 0 / 44, 2063 s |
| GPU suite, emulated, with the address checker | `tools/memory-check.sh FOLDER COMMIT` | the same | 367 / 0, 0 reports, 7066 s (after the release) | 402 / 0, 0 reports, 3218 s (before the release) |
| GPU suite on the card | parts `gpu`, `timed` and `cost` | RTX 4090 | 265 of 265, one in its repeat | 283 of 283, one after a repair of the software |
| Golden runs on the card (public name: regression tests) | part `golden` | RTX 4090 | 23 / 0, 1178 s | 23 / 0, 1840 s |
| Run files on both devices | part `runfiles` | RTX 4090 | 6 / 0, 344 s | 6 / 0, 277 s |
| Options on the card | parts `new` and `options` | RTX 4090 | 32 of 32, ten in their repeat | 48 of 48 (16 new, 32 older) |
| Release integration test | part `integration` | RTX 4090 | 37 of 37 quantities, 14654 s | 37 of 37 quantities, 15504 s |
| Long tests of the processor | part `long` | Ryzen 9 7950X3D | 22 of 22 | 27 of 27 |
| Python packages | `python -m pytest python/tests` | laptop | 20 / 0 / 0 | 20 / 0 / 0 |
| GPU suite on an AMD card | – | RX 9070 XT | 377 / 0 / 0 | **410 / 0 / 0, finished on 27 December (D124); one test corrected and repeated** |

For orientation only, not of the release commit: main before the merge ffcb6435 (00b6802d, 26 December) passed 1246 tests of the processor and 407 in emulation, 0 failed.

## 2. What the script for the card runs

**New test programs since 0.15,** none of which has run on a real card as part of a release: `outer_edge_on_the_card` (9 tests), `join_order_on_the_card` (4), `fuka_hole_on_the_card`, `horizon_search_start_on_the_card` and `worldtube_on_the_card` (1 each). They come first.
`golden_cards` (30) and `golden_computers` (18, and 4 that are not tests by themselves) belong to the emulated suite, as in 0.15: on a computer with one card they skip the parts that need two.

**The GPU suite with its ignored tests:** 317 tests in emulation on 00b6802d (277 and 40 ignored), 265 in 0.15. On the card the number can differ a little; `card016.sh COMMIT list` prints it.
**Ignored tests that are new:** `stars_on_a_tree_on_one_to_four_cards`, `magnetised_stars_on_one_to_four_cards`, `stars_with_neutrinos_on_one_to_four_cards`, `boxes_of_black_holes_on_one_to_four_cards`, `a_boson_star_on_one_to_four_cards`. They are tests, not measurements. On one card they make the part for one card and skip the rest; in the part `long` they run in emulation with up to four.

**Measuring programs among the ignored tests, decided as in 0.15: none is left out.**

| Test | How it runs |
|---|---|
| `cost_of_matter` | last, alone, load below 6; one repeat if it fails, which decides |
| `parts_of_a_step`, `the_planners_marks_on_real_cards`, `cuts_are_chosen_in_50_ms`, `all_levels_are_chosen_in_50_ms`, `band_speed_vacuum`, `gpu_ram_expansion_throughput` and the other tests of speed and of the planner | one after another, after everything that loads the processor |
| `a_move_takes_the_processor_less_than_200_ms`, `band_speed_stars` | the same. The first is not in the list of 0.15's run on the card, so it is new there |
| `how_the_boxes_of_the_card_test_divide` | the same; a count on the processor, 22 minutes in 0.15 |
| `the_second_process` | a helper of other tests, passes at once by itself |
| `what_travels`, `whoever_is_left_ends_within_15_seconds`, `the_first_process` of `golden_computers` | not on the card, as in 0.15; the second is worth a run by hand if the connection between two computers has changed |

**The planner beside the card for a universe** (`benchmarks/runs/planner_universe`, criteria D1 and D2; RTX 4090, 26 December): all four met. The time of a step was foretold 5 % too long at 192³ (0.869 against 0.831 s) and at 256³ (2.059 against 1.957 s), where 15 % is allowed; the memory held was within 0.03 GB of what was foretold (6.75 and 15.57 GB).

## 3. Time

From the logs of 0.15 (RTX 4090, 24 and 25 December), and estimates where there is no such log:

| Part | 0.15 | Expected |
|---|---|---|
| building | 7 min, beside other work | 10 to 20 min, with the emulated tests |
| `new` | – | 0.5 to 1.5 h. Estimate: 221 s in emulation; the older option tests took 13 to 18 times as long on the card as in emulation |
| `golden` | 1178 s | 20 min |
| `options` | 1588 + 19 + 829 s | 40 min |
| `runfiles` | 344 s | 6 min |
| `gpu` | 146 tests, four at a time: 3.2 h; the 76 before them, one at a time: 5.3 h | 4.5 to 6.5 h, all four at a time |
| `integration` | 14654 s | 4.1 h |
| `long`, beside the others | 11 h, on an overloaded computer | 3 to 8 h, unsure |
| `timed` | 2749 s without `cost_of_matter` | 0.8 h |
| `cost` | 564 s on a quiet computer, 2049 s on a busy one | 10 min |
| **All** | | **12 to 15 h**, if `long` ends before `integration` does |

## 4. The release integration test

The references are those of D128: twelve new values, from the run of 2b363c1f on 26 December (`benchmarks/regression/logs/20261226_142444_2b363c1f.log`; its exit status is 101, because it compared with the old ones). They changed on purpose: the repaired path of the holes (D110), and waves and worldtubes read on 48 rings (D111, D113).
The start data were repaired after that run (D129), and by rounding only. All 37 quantities meet their references on 9118ed33 (`benchmarks/regression/logs/release_0.16.0.log`).

## 5. The lists of the interface

| Check | Command | Result |
|---|---|---|
| Lists of run files, program, formats, Python, Rust items | `python3 tools/stable-interface/inventory.py --check --rust` | as recorded (26 December, 23:33) |
| The core and the facade without `internals` | the automatic checks | run on the tag |

## 6. What has not run with 0.16

- **No run on two computers.** (The GPU tests on an AMD card, open at the release, finished on 27 December: D124.)
- **Several real cards in one computer with the release commit.** The runs on up to four A100 cards (25 and 26 December: `benchmarks/runs/several_cards`, `covered_pair`, `direct_copies`) were made on commits before it.
- `outer_edge` and `join_order` on several real cards: in emulation only.

## 7. Version numbers and open places in the texts

**Raised on the release branch (79c05b71):** `Cargo.toml` (workspace), `Cargo.lock` (six crates, `moving-excision` among them, which is not published); the dependencies in `gpu/`, `roemer/` and `python/` `Cargo.toml`, and `python/`'s own version; `packaging/pypi-roemer/pyproject.toml` (twice); `CITATION.cff`;
the example in `python/python/numerical_relativity/__init__.py`; the install lines in `roemer/src/lib.rs`, `roemer/README.md` and the guide (`installation.md`, `library.md`). The interface's lists have no version in them.

| Place | Open |
|---|---|
| `CHANGELOG.md` | the heading with the date, below `## [Unreleased]`; what ran on a real card (the last known limitation) |
| `CITATION.cff` | `date-released` |
| `release_0.16_notes.md` | the numbers of tests |
| `scaling_matrix.json` | `code`, `as_of`; what ran on several real cards |
| the website | checklist, step 8 |
