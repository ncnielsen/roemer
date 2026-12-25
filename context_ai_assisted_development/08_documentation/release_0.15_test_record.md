# Release 0.15.0: draft of the test record

Drafted on 24 December 2026, before any full suite of 0.15 had been recorded; brought up to date on 25 December at 03:30. Completed on 25 December at 08:30. Nothing here is a result unless it says where it is recorded.
The record itself is `benchmarks/release_records/0.15.0.json`. `benchmarks/tools/release_record.py` makes it from the suites' logs; it is not written by hand, and there is no file with empty numbers, because the check and the website would read it as a record.

The release comes from `release/0.15.0-core`. The two processor suites ran on def868be, on 25 December from 01:00:14 to 02:37:09: 1101 and 372 tests passed, 0 failed. The suites on the cards ran on earlier commits: on the RTX 4090 the candidate a94cb007, on the RX 9070 XT fadc0a1d.
Compared on 25 December without comments (`.rs` and `.cu` of `solver/`, `gpu/`, `roemer/` and `python/`): **no line that computes a result differs between either of them and def868be.** What differs: version numbers, two repaired tests, a new example, the extensions that a program is built with, the message for old run files, and names in tests.
**The first processor suite of the final files was not green:** it found that two records of one run file, added on 24 December, were missing (`migration_refined_h015.toml` in `solver/tests/golden/identity_v1.txt` and `identity_v2.txt`). They have been recorded since (fc9e7e04), and the suite of def868be is green.
The candidate's own processor suite had one failure,
a test that did not skip itself on a computer without a card (repaired in a90ad0d0); its numbers do not go into the record. If a fault is mended after a suite, that suite and every later one run again.

## 1. The suites

| Suite (its name in the record) | Command | Where | 0.14.0 | 0.15.0: passed / failed / ignored, time |
|---|---|---|---|---|
| Processor suite | `cargo test --release --workspace --exclude numerical-relativity-python` | Ryzen 9 7950X3D, 12 threads for each test program (`cargo test -j 24`, nice 19) | 810 / 0 / 68 | 1101 / 0 / 96, 3511 s of tests (25 December, def868be); both suites with compiling 01:00:14 to 02:37:09 |
| GPU suite, emulated | `cargo test --release -p numerical-relativity-gpu --features emulate` | the same | 157 / 0 / 5 | 372 / 0 / 39, 1616 s (25 December, def868be) |
| **New:** GPU suite, emulated, with the address checker | `tools/memory-check.sh FOLDER COMMIT`; this run with the script it was made from | Ryzen 9 7950X3D, 5 tests at once | – | 363 / 0 / not counted; 24 December, on ece707ef with the repair of d1d166bd. **Again after the release, on 90c5218a: 367 passed, 0 failed, 0 reports, 50 kernel libraries checked (25 December, 7066 s, 4 at once)** |
| GPU suite on the card | `cargo test --release -p numerical-relativity-gpu --lib -- --include-ignored --test-threads 1` | RTX 4090 | 127 / 0 / 0 | **265 of 265, one of them in its repeat** (a94cb007): 264 passed and 1 failed in three parts; the failed one, `cost_of_matter`, passed when repeated once by itself. See below |
| Golden runs on the card (public name: regression tests) | `cargo test --release -p numerical-relativity-gpu --test golden_gpu -- --test-threads 1` | RTX 4090 | 22 / 0 / 0 | 23 passed, 0 failed (24 December, a94cb007); 1178 s |
| Run files on both devices | `cargo test --release -p numerical-relativity-gpu --test run_files_on_both_devices -- --test-threads 1` | RTX 4090 | 6 / 0 / 0 | 6 passed, 0 failed (24 December, a94cb007); 344 s |
| **New:** Options on the card | `cargo test --release -p numerical-relativity-gpu --test algebraic_on_the_card --test chi_floor_on_the_card --test dissipation_weight_on_the_card -- --test-threads 1` | RTX 4090 | – | 24 December, a94cb007: constraints and Ricci term 19 passed (1588 s); χ floor 1 passed (19 s); dissipation's weight 2 passed, **10 failed**, see below. That file again with the repaired test, 61e61923, done on 25 December at 02:47:23: 12 of 12 passed (829 s) |
| Release integration test | `benchmarks/regression/run.sh` | RTX 4090 | 37 of 37 quantities | 24 December: 34 of 37, the three of section 2 outside their predictions, nothing recorded. Since 25 December, 03:18, again with the three new references (90c5218a): **37 of 37**, exit status 0 at 07:25, 14654 s; log `benchmarks/regression/logs/release_0.15.0.log` |
| Python packages | `python -m pytest python/tests` | laptop | 20 / 0 / 0 | On the release branch at 510a46fc, 25 December, 08:29: the packages that are uploaded, 20 passed. Earlier that night, built from this branch (the code of def868be): both packages built (the wheel for `manylinux_2_28`, see below), `twine check` passed, both installed in a new environment and imported, both say 0.15.0; 20 / 0 / 0 |
| GPU suite on an AMD card | all test programs of the GPU crate; then each left-out test by itself | RX 9070 XT | 156 / 0 / 0 | **377 / 0 / 0** on fadc0a1d: 343 in the suite (24 December, 16:19 to 18:38), and the 34 it leaves out, one after another (22:23 to 00:17) |
| **New:** long tests of the processor | those that the processor suite leaves out and that a merge needs | Ryzen 9 7950X3D | – | 22 of 22 passed (a94cb007, done on 24 December at 21:03) |

- **The GPU suite on the RTX 4090 ran in three parts,** because its first run was stopped on 24 December at 21:15 after 74 passed tests. The second part ran the tests one after another. In the third, from 21:51 on, 146 tests ran four at a time and then 43, which measure a time or need the card to themselves, one after another.
  A test that failed in company is repeated by itself, and both results are noted.
- **One test failed at first: `cost_of_matter`, a measurement of speed.** It missed one criterion, F7-c for the magnetic field: 0.06 against 0.00 in two sizes, where 0.05 is allowed. It also took 34 minutes, where 15 are allowed.
  The processor was overloaded at the time by our own processor suite (load 57 to 75 on 32 threads). The rule for a repeat was written down before it (`coordination.md`, 25 December, 02:28): once, alone on the card, with a processor load below 6; that repeat decides, and if it misses, the release waits.
  **The repeat met all criteria, in 9.4 minutes.** The first result stays in this record.
- **For five minutes the card was not free:** from 21:20:16 to 21:25:42 on 24 December the run of a neutron-star merger stood beside one test, `gpu_ram_expansion_run_file_matches_cpu`. It compares values with the processor's and measures no time. It passed and was not repeated.
- **What the 377 on the RX 9070 XT do not show:** one run on several AMD cards. The program does not offer it with HIP, so the parts of the tests that need a second card skip themselves there, and the tests count as passed.
- **The Python wheel is linked against an older C library:** `manylinux_2_28` in place of 0.14.0's `manylinux_2_34`. Built as before it would need 2.35, because of the one symbol `hypot`: three new calls in `solver/src/analysis/waveforms.rs`, in the analysis of `roemer waves`. No source file changes after the tests, so the same source is linked with `zig` (checklist, step 6).
  Compared on the laptop on 25 December with the wheel that needs 2.35: a star at rest, a small head-on collision of two holes with its waves, and the waves of the binary R1 at orders 1 and 2. **Every number is equal, to the last bit**; only the commit and the times in the files differ. Both look for the cards' libraries under the same names, and with the cards hidden both say that no device can be opened.
  *For 0.16:* the three calls are replaced on the branch `fix/waves-hypot-0.16`, with a test.
- Set `NR_REQUIRE_GPU=1` for every suite on a card: without it a test that finds no card passes.
- **Before the "GPU suite on the card":** `--include-ignored` also takes the ignored tests that are new in 0.15. Read their list first (`-- --list --ignored`); some are measuring programs, not tests, and `star::tests::cost::cost_of_matter` ends as failed when a
  mark of `plan_stars_many_gpus.md`, section 17, is missed. Decide beforehand which are left out, and write that into the command.
- `golden_cards` and `golden_computers` are part of the emulated suite. On a computer with one card the parts that need two cards skip themselves and count as passed: on the RTX 4090 they show nothing about several cards.
- The ten failures of the dissipation's weight: each test's one-card part had given the processor's values exactly; all ten ended at `gpus = 2`: "this machine has 1 card". The test did not skip its two-card part on a computer with one card. It does since 61e61923
  (a change of the test file only), so on the RTX 4090 the option is still not shown on two real cards.
- The three tests of "Options on the card" are not in `--lib`. Without them the options of 0.15 have run on cards in emulation only.
- **The outer boundary of the vector potential, `a_outer = "gradient"` (D68, off by default)** is run on the card by `gpu_magnetised_tov_matches_cpu` (one card) in "GPU suite on the card". In blocks it is tested in the emulated suite only. The Author decides about the default after a run of a star on the card, which has not been made.
- The kernels changed since 0.14.0 (`git diff --stat v0.14.0 -- 'gpu/src/*.cu'`): `cosmology.cu`, `fluid_cells.cu`, `leakage.cu`, `m1.cu`, `mhd.cu`, `refine.cu`, `z4c.cu`; new: `algebraic.cu`, `multi/block.cu`, `multi/periodic.cu`, `multi/star.cu`, `multi/star_fluid.cu`.

## 2. The release integration test: three quantities change on purpose

Ψ₄ now has angular vectors of unit length in the grid's metric. The new values were predicted before any run (keys `expected_0_15` in `benchmarks/regression/reference.toml`, with the reasons at the top of that file):

| Quantity | Reference of 0.14 | Predicted for 0.15 | Allowed | Measured |
|---|---|---|---|---|
| `r1` E_rad | 0.034142 | 0.034341 | 0.2 % | 0.033572 (−2.2 %): outside the prediction |
| `r1` J_z_rad | 0.24593 | 0.24590 | 0.2 % | 0.24139 (−1.8 %): outside the prediction |
| `headon` E_rad_r10 | 1.5941e-4 | 1.0790e-4 | 3 % | 1.1330e-4 (+5.0 %): outside the prediction |

- The first run on the RTX 4090 therefore reports failures for the quantities whose old reference it no longer meets. That run decides: inside the prediction, record the new value and take the two keys out; outside, record nothing and ask the Author.
- **24 December 2026, the first run: the other 34 quantities meet their references; these three lie outside their predictions. Nothing is recorded.**
  - *`r1`: explained, but not blind* (`benchmarks/regression/r1_energy/README.md`, branch `diag/head-on-energy-0.15`, 86027a36). The prediction took the metric on the spheres from the formula for one hole at rest in isotropic coordinates, (1 + M/2r)⁴. In the run the angular metric is smaller: at r = 30 it falls from 1.068 to 1.054, where the formula says 1.069.
    The record of 0.14 with the measured metric in place of the formula gives E_rad 0.033535 and J_z_rad 0.241012, 0.11 and 0.16 % below the values of 0.15. The new values were known; the method and the criterion (within 1 %, and nearer than half of the change) were committed before the calculation (784ac91c). The metric at r = 40 was not in the file and is interpolated.
  - *`headon`, the check fixed beforehand: missed* (`benchmarks/regression/headon_energy/README.md`, the same branch). The rule of 24 December: the record of 0.14, divided by the measured angular metric on r = 10, within 1 % of 1.13296e-4, and an unchanged spacetime. It gave 1.16072e-4, **2.45 % away**. The spacetime is unchanged: tracks and horizon are equal to the last bit. The old value is 41 % larger than the new.
    Seen afterwards: the rule put the weight outside the inner integral in time, which is right only if the metric on the sphere stands still; it goes from 1.216 to 1.156. With the weight inside, 0.8 %; this was found with the answer known and does not count.
  - *`headon`, a blind check with another collision: confirmed.* Separation 3 in place of 2, sphere at r = 12 in place of 10. From the run of 0.14.0 alone the energy that 0.15 must find was predicted and committed (2.9616e-4, e21dd9f5); 0.15 (a94cb007) then gave 2.9373e-4, **0.83 % away, 1 % allowed**; tracks and horizon equal to the last bit. The old value was 3.9026e-4. The first check stays missed.
  - *What this shows:* the three values changed because of the new angular vectors, and the spacetime did not change. It does not show that the values themselves are right. `roemer waves` still takes the areal radius of the spheres from the formula for one hole at rest; with the measured radius `r1` has 1.2 % more energy and 1.0 % more angular momentum. The new references carry that error.
  - **The Author's decision (D102, 25 December, 04:44): yes,** the three references are recorded for 0.15 if the integration test passes with them. Before it, D100 (24 December, 18:26) was: if the run with the metric on r = 10 explains the third number, all three are recorded; if not, the release waits. That check missed, so D100 does not allow the recording, and the blind check does not replace the Author's answer.
    Until the test has passed, the three new references stand only on `propose/references-0.15` (90c5218a). The integration test runs there meanwhile, so that no time is lost.
- **If the test passes,** the log of the run on `propose/references-0.15` goes into the record. The other 34 quantities must meet their references in both runs.
- Quantities within tolerance in that run: **37 of 37** (07:25). The three new references came out again to the last bit; of our own stored numbers only four of `r1` differ at all, by at most 2e-6 of their value.

## 3. The lists of the interface

| Check | Command | Result |
|---|---|---|
| Lists of run files, program, formats, Python, Rust items | `python3 tools/stable-interface/inventory.py --check --rust` (the compiler of `tools/stable-interface/recorded/compiler.txt`) | 25 December, on the release branch: all five lists as recorded, exit status 0 |
| The core and the facade without `internals` | the job "Without the feature internals" of the automatic checks | runs on the tag |

They are not in the record: its tool reads logs of `cargo test`, of pytest and of the integration test. Their result goes into the release gate.

## 4. Two computers: what is measured

RTX 4090 in the first computer, RX 9070 XT in the second, a network cable between them. The source is `plan_multi_gpu.md`, sections 4k and 4u. These runs were made on the commits named, **not on the release commit**.

| Mark | Commit | Result |
|---|---|---|
| N-r1, each card alone, blocks against the one-card tree | see 4g, 4t | RX 9070 XT: equal digests for the binary's boxes in all four phases. RTX 4090: 4g holds the speeds, and the plan nowhere says in words that no value differs |
| N-r2, both in one run against the RTX 4090 alone | dd1484b5 | met: five runs, 0 differing bytes in 1.18 GB of values; a merge, and at least one moved box |
| N-r3, the cable pulled by hand | dd1484b5 | met: ended after 10.0 and 9.7 s (mark 15); resumed on the RTX 4090 alone, equal |
| N-r4, times (no mark) | dd1484b5 | 40 steps, alone and on both: 97³ 2.8 and 3.5 s; 193³ 27.1 and 15.2 s; 289³ out of memory and 46.4 s |
| 4u, 289³ in blocks | a5cfd3e4 | alone 62.7 s, on both 39.7 s; every grid value equal |
| 4u, the binary's boxes, moved by the cards themselves | a5cfd3e4 | alone 29.1 s, on both 18.5 s; every grid value and the track equal |
| 4u, 62.3 million points | a5cfd3e4 | on both: three coarse steps, 32.1 s a step; refused on the RTX 4090 alone (78.51 GB needed, 24.48 free) |

All times are rough: the first computer's processor was busy with other work.
**Open:** 289³ on the RX 9070 XT alone; the peak memory of 289³ in blocks (17.19 GB is calculated); times with both computers idle; `roemer assist --again` after a pulled cable (tested with a stand-in).
**On the release commit:** one run on both computers against the RTX 4090 alone (N-r2's file), 25 December 07:25 to 07:29, both programs built from def868be: **0 values differ.** The final checkpoints (1.18 GB) differ in 8 bytes, the time in the header and the checksum; the 7 data sets of the output are equal. The boxes merged at t = 0.5. Whole runs: 57 s alone, 52 s on both, both computers busy with other work.
**Not run on real cards at all:** several cards in one computer, and stars, boson and Proca stars, light and cosmology on several cards.

## 5. Checks against papers

The website counts 24 comparisons with papers: 7 passed, 13 failed, 4 in progress; with 0.15 29: 9, 16 and 4. On 24 December the head-on collision (Sperhake et al. 2011) went from in progress to failed (2d7150d4; run with 0.13.0). On 24 December the orbiting binary (D89), the cosmology comparison with Ning et al. 2026 (D90) and the waveform at null infinity (D98) went from passed to in progress, and the three runs of the magnetised merger became one check (D99). The release integration test keeps its quantities of cosmology and null infinity; they only show that the numbers have not moved. A replacement check counts only after a new run with 0.15's code that is judged by a mark committed before it (D81). Runs made and judged (`verification/new-checks-0.15`, 24 December 2026, on a laptop's processor):

- Noise on flat space: passed with `impose_algebraic_constraints`, off by default; without it still failed.
- Both Gowdy checks and the gauge waves in the puncture gauge: failed.
- Nine blind checks (`verification/blind-checks-0.15`, 24 December 2026): three passed (collapsing Gowdy against the exact solution with Z4c and with CCZ4; ultra-compact boson stars), six failed (gauge waves in the puncture gauge, plain and shifted; mini and massive boson stars; solitonic boson stars with a very thin wall; ultra-compact Proca stars; two light Proca stars). The judging program was repaired before any result was read. The collapsing Gowdy test now counts among the exact solutions.

The judged runs were made with 39f63076. All 138 were made again with the candidate a94cb007 on the same laptop (24 December, 10:18 to 11:39): every output file is the same, byte for byte, so the verdicts are those of 0.15's code.

**The migrating star (soft check 6), second judgement** (24 December, on refined grids, spacing 0.2; not with 0.15's code): not resolved, stays failed. The three times agree, the four heights are too low and still change with the grid (`verification/soft-checks/README.md`).

**The magnetised star at rest, 1.35 solar masses (D68):** the new check is half met with 0.15's code. Full field: loss less work at order 2.93, 0.11443 and 0.05954, the numbers of the development version to every digit; at most 6·10⁻⁷ of the energy outside the star (`new_check_015.txt`, a94cb007). The half with the weak field waits for the graphics card. **Until then the check counts as failed for 0.15.**

**A second magnetised star, blind (D84): failed** (25 December, judged once at 04:55; 1.755 solar masses; a94cb007 and one setting of an ignored test; `verification/frontier-bns/results/magnetised_star/PLAN_blind.md`, commit 23037a3c). The criteria are those of the star above, set before the runs.

| | Measured | Criterion | |
|---|---|---|---|
| order of loss less work, spacing 0.25 to 0.20 | 3.17 (0.1713, 0.0844) | at least 1.5 | met |
| energy outside the star, 0.25 | 1.5·10⁻² of the magnetic energy | below 10⁻⁴ | **not met** |
| energy outside the star, 0.20 | 5.6·10⁻⁵, still growing at the end | below 10⁻⁴ | met |
| interventions | none | none | met |

- The field lies in the outermost cells of the grid (96 % within three cells at 0.25), and the run gives no message. The first star shows the same growth later, 6·10⁻⁷ at t = 560; its verdict stays.
- Most likely the known fault of the default `a_outer = "extrapolate"`; not shown for this star. Two runs with `"gradient"` go on. They change no verdict. No code of 0.15 is changed for it.
- On the website: exact solutions 50 (47 passed, 3 failed) in place of 49 (47, 2), all checks 110 in place of 109; the comparisons with papers stay at 29.

**The waveform at infinity beside SpECTRE's (D98): failed** (25 December, judged once; plan 6b53dc59, result 1ab53372, a94cb007 beside SpECTRE v2026.11.17). News, strain and growth of h₂₀ against 10⁻³, 10⁻³ and 1 %, asked at both spheres:

| | r = 50 | r = 30 |
|---|---|---|
| default settings | 1.3·10⁻⁴, 5.4·10⁻⁴, 0.15 %: met | 3.8·10⁻², 0.35, 0.011 against −0.053: not resolved |
| both finer | 1.2·10⁻⁴, 1.9·10⁻³, 0.59 %: not resolved | 8.5·10⁻², 1.15, 0.006 against −0.337: **not met** |

**The gauge wave of A = 0.1 in the puncture gauge collapses in the Einstein Toolkit too** (plan ced926c2, result 73b3ee9b): t = 141.00 there, 142.50 in ours with BSSN, 1.75 allowed. No verdict changes and no check is added: the problem is that of the first comparison beside the toolkit. Not shown: that the exact wave collapses, or that either code is right there.

On the website: other codes 2 (1 passed, 1 failed), all checks 111 in place of 110.

No others by the day of the release.

## 6. Commands for the record

```sh
R="python3 benchmarks/tools/release_record.py"; CPU="AMD Ryzen 9 7950X3D"; CARD="NVIDIA GeForce RTX 4090"; G="cargo test --release -p numerical-relativity-gpu"
$R add 0.15.0 --name "Processor suite" --command "cargo test --release --workspace --exclude numerical-relativity-python" --processor "$CPU" --threads N --commit C --log cpu.log
$R add 0.15.0 --name "GPU suite, emulated" --command "$G --features emulate" --processor "$CPU" --threads N --commit C --log emulated.log
$R add 0.15.0 --name "GPU suite on the card" --command "$G --lib -- --include-ignored --test-threads 1" --card "$CARD" --commit C --log gpu.log
$R add 0.15.0 --name "Golden runs on the card" --command "$G --test golden_gpu -- --test-threads 1" --card "$CARD" --commit C --log golden.log
$R add 0.15.0 --name "Run files on both devices" --command "$G --test run_files_on_both_devices -- --test-threads 1" --card "$CARD" --commit C --log both.log
$R add 0.15.0 --name "Options on the card" --command "$G --test algebraic_on_the_card --test chi_floor_on_the_card --test dissipation_weight_on_the_card -- --test-threads 1" --card "$CARD" --commit C --log options.log
$R add 0.15.0 --name "Release integration test" --command "benchmarks/regression/run.sh" --log benchmarks/regression/logs/release_0.15.0.log
$R add 0.15.0 --name "Python packages" --command "python -m pytest python/tests" --processor "Intel Core i7-1185G7" --threads 4 --commit C --log python.log
$R add 0.15.0 --name "GPU suite on an AMD card" --command "gpu/amd/test_day.sh" --card "AMD Radeon RX 9070 XT" --commit C --log LOGS...
$R released 0.15.0 YYYY-MM-DD
$R check 0.15.0
```

`check` asks for six suites (processor, emulated, on the card, golden runs, integration test, Python packages). The other three it does not miss, but if they are in the record they must have passed. These commands have not been run for 0.15.

## 7. Version numbers and open places in the texts

**Raised on the release branch:** `Cargo.toml` (workspace), `Cargo.lock` (our four crates); the dependencies in `gpu/`, `roemer/` and `python/` `Cargo.toml`, and `python/`'s own version;
`packaging/pypi-roemer/pyproject.toml` (twice); `CITATION.cff`; the example in `python/python/numerical_relativity/__init__.py`; `roemer/src/lib.rs` (a documentation line). The install lines of the guide and of `roemer/README.md` said 0.15 already.
The suites run on the candidate a94cb007, which still calls itself 0.14.0: [`release_0.15_checklist.md`](release_0.15_checklist.md), "Before the start".

| Place | Open |
|---|---|
| `CHANGELOG.md` | the date in the heading; the new references of the integration test (allowed by D102 if the integration test passes); what ran on a real card |
| `CITATION.cff` | `date-released` |
| `docs/guide/src/validation.md`, AMD cards | HIP's version (7.1.52801-9999), the number of tests (377), the number of differing values (0): the fill script |
| `site_015.md` (private) | TO FILL-1 to 7: the fill script. By hand: TO FILL-8 (Edit 114, moving excision), CHECK (Edits 28 and 30), the magnetised star (Edits 82, 108, 109) |
| `scaling_matrix.json` | `code`; the AMD column's date, if the suite runs again; the versions of V2 and V3 (the Author) |

`git grep -nE "TO FILL|20[0-9]{2}-[0-9]{2}-XX" -- . ':!context_ai_assisted_development'` finds the open places in the published texts. `release_0.15_fill.py` fills them from the record.
