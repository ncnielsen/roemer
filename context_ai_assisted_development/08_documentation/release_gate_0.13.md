# Release gate 0.13: audit, 22 Dec 2026

Audit of what the 0.13 release gate asks for and what exists, on branch `release/0.13` (from `origin/main` bd2c334). Read-only for the
physics: no number below was measured for this audit unless marked **(laptop)**; every other number is cited from the file, commit or
coordination line it comes from. Nothing is open.

## The gate, from the decisions (distribution plan, decision log)

- **D44**: 0.13 is small: D43 (the GPU crate's root), memory (judged again by plan_memory.md's marks), superradiance.
- **D26/D30**: convergence or known-answer tests for the version's new modules.
- **D33/D42**: comparisons by marks fixed beforehand; stopping rules fixed beforehand.
- **D45**: every passed comparison leaves an automated test. **D53**: verification to 100 % (plan_verification_100.md).
- **D54**: from 0.13 on every release has a test record (`benchmarks/release_records/`).
- An element that fails its marks ships as experimental with its result stated (0.12's rule).

## Summary table

| Element | Known-answer test | D33 result | CPU = GPU | Status |
|---|---|---|---|---|
| Memory (`cce::memory`, `roemer cce` at l_max 24) | `deformed_worldtube_radiates_no_news` (fails at l_max 16); the CCE and memory tests of 0.12 | second judgement, marks of 568abf3 unchanged: **r = 30 passes every mark**; r = 50 misses M2 (0.9497, mark 0.95) | processor only | **validated at r = 30 only** |
| CCE | unchanged | G1–G4 judged again on the same outputs: pass (`cce_gate_recheck2.json`) | processor only | met |
| Superradiance | `the_finest_box_must_hold_the_ergoregion` | run 1 (101 points): Mω_I −4.73 % (mark 5 %), Mω_R +0.0016 % (0.5 %): pass; run 2 (121 points): Mω_I −4.65 %, Mω_R +0.0010 %: pass | SR1 (emulated and on the card) | VALIDATED at this configuration (both runs within 5 %; narrow, one spacing) |
| Boson-star tracking | `the_finest_box_follows_a_moving_boson_star`; `a_horizon_is_searched_for_when_the_tracked_stars_are_no_punctures` | the M/11.5 step: not compared (below) | the step ran on the card | tracking met; the collision is a known limitation |
| `[checkpoint] keep_last` | `keep_last_continues` on black holes, a star on one level, a star on refined levels: bit for bit | — | emulated GPU too | met |
| Matter and sGB `fields` | `the_planes_hold_the_matter_field` (with stop and resume); sGB's own | output only | three visualisations ran on the card | met |
| GPU crate's root (D43) | the whole suite | no change of results | — | met; the old → new list checked against the code |
| D45: sGB, cosmology, CCE | in the release integration test | the papers' numbers and marks | on the card: passed, 37 of 37 (22 Dec) | 13 new references recorded on 22 Dec from the first run (1079123); all quantities with a reference and the 7 papers' comparisons were ok in it |
| Magnetised merger, G2 on a finer grid (B2, 295 m) | — | **G2 still fails, narrowly**: 18.03 ms, a fair range 17.8 to 18.05 ms (17.6 ± 0.5: inside), 6.65 orbits (below 6.5: missed); estimate at 177 m 16.9 to 17.3 ms (straddles the lower edge) | — | a known limitation; the late merger is mostly the coarse grid (`verification/frontier-bns/results/g2_stageB/README.md`) |
| Test record (D54) | `benchmarks/tools/test_release_record.py` (5 tests, on 0.12.0's integration log) | — | — | tool ready; the record is complete when every suite has run |

## Memory: the second judgement

`verification/orbiting-binary/results/memory/README.md`, `memory_gate2.json`; stated in `plan_memory.md` before it was run; the only change since
the first judgement is the default l_max 24.

| Mark | r = 30 | r = 50 | Mark |
|---|---|---|---|
| M0 own strain against own news | pass | pass | ≤ 1 % |
| M1 energy-flux balance law | 4.7 % pass | 3.1 % pass | ≤ 5 % |
| M2 energy-flux memory against SXS | 0.994 pass | **0.9497 FAIL** | [0.95, 1.05] |
| G4 memory growth against SXS | 0.988 pass | 0.983 pass | [0.8, 1.2] |

One worldtube that passes every mark carries the claim (fixed before the first judgement), with the plan's reduced claim. The changelog and the
guide say "at r = 30 only". M1 and M2 themselves are not in the release integration test (G1's news and G4 are).

## Boson-star head-on at M/11.5 (half the published resolution)

Coordination, 22 Dec 08:21–08:28 (iconia). The boxes followed the stars through both merges (t = 75 and 96). The stars collapsed; a horizon was found
from the kept checkpoint at t = 136 (m_irr/M = 0.982). The run stopped with non-finite values at t = 194, growing from inside the horizon. E_rad was
not measured, and nothing was compared with Helfer et al. 2021. The published resolution needs about 150 GB (merged boxes are cubes), not 64 GB.
The cause is known in part (coordination, 22 Dec 11:23): a grid-scale mode of the scalar field, which dissipation 0.1 does not hold; with 0.5 from
t = 136 it decays (largest |φ| 0.0725 to 0.0099 by t = 156, against 0.1409). Not shown: that a run gets past t = 194.

The horizon search that was skipped for tracked boson stars existed on main only, between releases: it is not in the changelog.

## Release tests

| # | What | Command | Machine | Result |
|---|---|---|---|---|
| 1 | CPU suite and emulated GPU suite on the release commit | `~/runs/suite.sh release/0.13` | iconia (12 threads, GPU hidden) | passed at 1f36868 (22 Dec, 13:39): 758 and 139, 0 failed; later commits change text, comments and the test references only |
| 2 | Workspace build without warnings; `cargo test --workspace --release`; doc tests | checklist, section 2 | laptop, 4 threads | **(laptop)** passed: no warnings; 762 passed, 0 failed, 63 ignored |
| 3 | GPU suite on the card with the ignored tests | checklist, section 2 | RTX 4090 | passed at 1f36868 (22 Dec, 18:42): 113, 0 failed, 0 ignored, 2 h 11 min |
| 4 | Golden runs on the card | checklist, section 2 | RTX 4090 | passed at 1f36868 (22 Dec, 13:27): 22, 0 failed |
| 5 | Release integration test (37 quantities), first run, then recorded, then once more | `benchmarks/regression/run.sh` | RTX 4090 | passed (22 Dec, 21:42) at 1079123: 37 of 37 within tolerance, 2 h 58 min; log release_0.13.0.log |
| 6 | `cargo publish --dry-run` for all six crates | checklist, section 4 | laptop | **(laptop)** passed |
| 7 | Python wheels and sdists, `twine check`, install and `pytest` | checklist, section 3 | laptop | **(laptop)** passed, 17 tests, again after the `hypot` change; build again on the final commit |
| 8 | The test record complete | `release_record.py check 0.13.0` | — | passed: all six suites |

The kernels: no `gpu/src/*.cu` file has changed since v0.12.0.


**(laptop), commit 5adb8ff (4 threads, GPU hidden, cargo 1.92):**
- `cargo build --release --workspace --all-targets -j4`: no errors, no warnings (11 min).
- `cargo test --workspace --release`: 762 passed, 0 failed, 63 ignored, 44 test programs, doc tests included (the GPU tests skip without a device);
  4883 s of tests.
- `cargo publish --dry-run` of the six crates together: all six packaged and verified, uploads aborted by the dry run (the only other warnings: golden
  and identity test files not in the packages, as intended).
- Python: two wheels and two sdists, `twine check` passed, installed in a new environment, 17 tests passed, `version()` 0.13.0. The wheel asked
  for glibc 2.35 through the one symbol `hypot` (`abs_phi` in the `fields` observer); without it the tag is `manylinux_2_34` again, as 0.12.0's, and no
  symbol asks for more (`objdump -T`).

## Decisions

CITATION.cff's `date-released`, the changelog's date and the record's `released`: the release date.
