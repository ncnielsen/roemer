# Release 0.14.0: checklist and exact commands

**What is executed on the day, line by line, is [`release_0.14_run_list.md`](release_0.14_run_list.md).** This file holds the reasons and what has been ticked off; where the two differ, the run list holds.

Prepared 23 December 2026 on branch `release/0.14` (from `integration/0.14-b`, dd2d1cb). Nothing here has been published, tagged, uploaded or
pushed. Tokens are never written down here: `cargo` and `twine` read their own stored credentials.

**Do not start section 4 before all four hold:**

1. every `TO FILL` is filled in (section 1);
2. every release test of section 2 has passed on the release commit;
3. the gate's other items are met (`release_gate_0.14.md`);
4. the test record is complete: `python3 benchmarks/tools/release_record.py check 0.14.0` (rule D54).

Several GPUs in one run (domain decomposition) are 0.15 (D60) and not in this release: no `feat/multi-gpu*` branch is merged here.

## 1. Finish

### 1a. Merge (the laptop session; conflicts as tried on 23 December with `git merge-tree`)

`release/0.14` carries `## [0.14.0]` where the other branches have `## [Unreleased]`; their entries go under 0.14.0's headings.

- [x] `integration/0.14-b`: 791 processor and 154 emulated GPU tests passed, 0 failed (23 December, 05:10); it is in `main`.
- [x] `integration/0.14-c` (8371c149): `fix/cce-high-modes-0.14`, `verify/soft-checks-0.14`, `plan/merger-build-0.14`, the diagnosis of the merger's missed mark, `verify/amd-ready-0.14` up to 2c8ee73b and
      `fix/run-file-refusals-0.14`. Conflicts in `INDEX.md`, `validation.md`, `fluid_tree.rs`, `cli.rs`, resolved. Its suite: 807 processor and 155 emulated GPU tests passed, 0 failed.
- [x] `verify/amd-ready-0.14` (finished, 2d11e3bd) and `main` at 32e10b9f. Again before the release, if they moved.
- [x] After the refusals: `roemer check` on every run file and every complete block of the guide again: see the gate.
- [x] The band kernel (`perf/band-kernel`, 2246c26d): its marks B6 to B9 are met on the RTX 4090 (`plan_band_kernel.md`), so it is in the release.
- [x] `fix/ten-checks-texts-0.14` (0831a82f): what the ten checks found, in the guide, the changelog and three test comments.
- [x] Identity lists (`solver/tests/golden/identity_v1.txt`, `identity_v2.txt`): the four run files of `research/outer-boundaries` added; no recorded string changed; both tests pass.
- [x] **The code is frozen at 882b7e78** (23 December, 09:29). After it only texts, or the mending of a fault a test finds. `a_outer = "gradient"` (`origin/diag/magnetised-star-0.14`) goes to 0.15; its finding comes into 0.14 as text.

### 1b. The open results

The head-on collision and the migration's second judgement are named as open; the findings on the star's drift, the short waves and the magnetised star are in (23 December). Nothing waits for them.

| Where | What | Who fills it |
|---|---|---|
| changelog; guide (`validation.md#amd-cards`); gate; `scaling_matrix.json` (column `gpu_amd`, item A1) | the AMD suite on the RX 9070 XT, `gpu/amd/test_day.sh`; the two wordings: below; every part that fails is named as not working on AMD | laptop, with the Author (the card is there to about 5 January) |
| changelog, "What ran on a real card"; gate; record | the RTX 4090 tests of section 2 | iconia |

- [ ] The release date: `CHANGELOG.md` (`## [0.14.0] — 2026-12-XX`), `date-released` in `CITATION.cff`, and
      `python3 benchmarks/tools/release_record.py released 0.14.0 YYYY-MM-DD`.
- [x] `scaling_matrix.json`: brought up to 0.14 (your own matter on refined grids works today; A2, A3 and A4 off the roadmap; `as_of`, `code`).
- [ ] This prints nothing: `git grep -nE "TO FILL|20[0-9]{2}-[0-9]{2}-XX" -- . ':!context_ai_assisted_development'`

**If a result is late:** 0.14 does not wait for it (coordination, 23 December 03:26). Any late result is published as open or failed with what is planned.

**The AMD suite: 0.14 waits until Thursday 24 December, afternoon, and no longer.** The tests are packed from the frozen commit (`gpu/amd/pack_tests.sh`).

| By then | What to do |
|---|---|
| all tests have passed | `git apply context_ai_assisted_development/08_documentation/release_0.14_amd_passed.patch`, then fill in its `TO FILL` (ROCm's version, the number of tests, the date in `scaling_matrix.json`); add the run to the test record |
| a small fault has shown | mend it; the code then has changed, so the full suites run again on the new commit; then as above |
| anything else (not run, not finished, a fault that takes longer) | nothing in the repository: **the texts as they stand say that the code compiles and has not run on an AMD card.** If part of the tests ran, say which passed and which failed instead. 0.14.1 follows |

The patch changes `README.md`, `roemer/README.md`, `paper/paper.md`, `CHANGELOG.md`, `docs/guide/src/` (`validation.md`, `cosmology.md`, `fluids.md`) and `scaling_matrix.json`. The website's two wordings are in section 5, under Scalability.

### 1c. Version numbers (done on this branch)

`Cargo.toml` (workspace), `Cargo.lock`, the inter-crate dependencies in `gpu/`, `roemer/`, `python/` `Cargo.toml`; `python/Cargo.toml` (own version);
`packaging/pypi-roemer/pyproject.toml` (twice); `python/python/numerical_relativity/__init__.py` (the example); `CITATION.cff`; `docs/guide/src/installation.md` (four places); `roemer/README.md`; `roemer/src/lib.rs`.
The Python package takes its version from `python/Cargo.toml`. `cluster/` and `research/moving-excision/` follow the workspace. Check: `git grep -nF '"0.13' -- '*.toml' '*.md' '*.rs' '*.cff'` finds history only.

## 2. Release tests

Keep every suite's output in a log file: the test record is made from them.

On the 32-thread machine (the GPU hidden):

| What | Command | Time |
|---|---|---|
| CPU suite and emulated GPU suite | `~/runs/suite.sh release/0.14` | about 45 min (0.13) |

On the RTX 4090, with nothing else on the card (no run beside a production run):

| What | Command | Time |
|---|---|---|
| Golden runs on the card | `NR_REQUIRE_GPU=1 cargo test --release -p numerical-relativity-gpu --test golden_gpu -- --test-threads 1` | 0.13: 19 min |
| **Run files on both devices (new in 0.14; `--lib` does not include them)** | `NR_REQUIRE_GPU=1 cargo test --release -p numerical-relativity-gpu --test run_files_on_both_devices -- --test-threads 1` | 320 s on 23 December |
| GPU suite on the card, with the ignored tests | `NR_REQUIRE_GPU=1 cargo test --release -p numerical-relativity-gpu --lib -- --include-ignored --test-threads 1` | 0.13: 2 h 11 min |
| Release integration test | `benchmarks/regression/run.sh` | 0.13: 2 h 58 min |

- The kernels changed since v0.13.0: `gpu/src/mhd.cu` (a check for a spacetime that is not finite) and `gpu/src/z4c.cu` (comments only); the band kernel: `band.cu` (new), `fluid_cells.cu`, `m1.cu`, `mhd.cu`, `refine.cu`; new: `gpu/src/fluid_fallen.cu` (it counts the fall-back and changes nothing of the state; its cost on the card: the step time of a star run with `prolongation = "mc"` against 0.13); `git diff --stat v0.13.0 -- 'gpu/src/*.cu'` after the last merge.
- **The integration test has a reference for all 37 quantities and nothing here is meant to change them** (none of its five cases uses XCTS data), so its first run is the one that counts: all 37 `ok`. A deviation goes to
  the Author; nothing is recorded anew without a decision.
- [ ] Copy that log to `benchmarks/regression/logs/release_0.14.0.log` and commit it.

On the RX 9070 XT (until Thursday 24 December, afternoon): unpack the package in `/var/tmp`, then `gpu/amd/test_day.sh check`, `short` and without an argument (`gpu/amd/README.md`); send back the folder `~/roemer-amd/<commit>_<card>_<rocm>/`.

On the laptop (GPU hidden; results in `release_gate_0.14.md`):

```sh
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= TMPDIR=$PWD/target/tmp; mkdir -p $TMPDIR
cargo build --release --workspace --all-targets -j4           # no warnings from our crates
cargo test --workspace --release -j4 -- --test-threads 4      # the GPU tests skip without a device
cargo test --workspace --release --doc -j4
mdbook build -d "$PWD/target/guide" docs/guide                # no warnings
```

### The test record (D54)

```sh
R="python3 benchmarks/tools/release_record.py"
$R add 0.14.0 --name "Processor suite" --command "cargo test --release --workspace --exclude numerical-relativity-python" --processor "AMD Ryzen 9 7950X3D" --threads … --commit … --log …
$R add 0.14.0 --name "GPU suite, emulated" --command "cargo test --release -p numerical-relativity-gpu --features emulate" --processor "AMD Ryzen 9 7950X3D" --threads … --commit … --log …
$R add 0.14.0 --name "GPU suite on the card" --command "cargo test --release -p numerical-relativity-gpu --lib -- --include-ignored --test-threads 1" --card "NVIDIA GeForce RTX 4090" --commit … --log …
$R add 0.14.0 --name "Golden runs on the card" --command "cargo test --release -p numerical-relativity-gpu --test golden_gpu -- --test-threads 1" --card "NVIDIA GeForce RTX 4090" --commit … --log …
$R add 0.14.0 --name "Run files on both devices" --command "cargo test --release -p numerical-relativity-gpu --test run_files_on_both_devices -- --test-threads 1" --card "NVIDIA GeForce RTX 4090" --commit … --log …
$R add 0.14.0 --name "Release integration test" --command "benchmarks/regression/run.sh" --log benchmarks/regression/logs/release_0.14.0.log
$R add 0.14.0 --name "Python packages" --command "python -m pytest python/tests" --processor "Intel Core i7-1185G7" --threads 4 --commit … --log …
$R released 0.14.0 YYYY-MM-DD
$R check 0.14.0
```

- [ ] The six required suites and "Run files on both devices" are in the record, `check` passes, and the record is committed. If the AMD suite ran: `add` it too ("GPU suite on an AMD card", `--card "AMD Radeon RX 9070 XT"`). A failed suite there makes
      `check` fail: ask the Author before publishing, do not leave it out silently.

## 3. Python packages (build and test, no upload)

On the laptop the environment `/home/ncn/rel010venv` has maturin, build, twine, numpy and pytest, but no pip of its own. `/tmp` is small: everything stays under `target/`.

```sh
cd REPO                                                     # the release commit, clean
V=/home/ncn/rel010venv; export PATH=$V/bin:$PATH TMPDIR=$PWD/target/tmp; mkdir -p $TMPDIR
rm -rf target/wheels014 target/rel014
(cd python && maturin sdist --out ../target/wheels014 && maturin build --release --out ../target/wheels014)
python -m build --no-isolation --outdir target/wheels014 packaging/pypi-roemer
ls target/wheels014      # 2 wheels, 2 sdists: numerical_relativity-0.14.0…, roemer-0.14.0…
twine check target/wheels014/*
python3 -m venv --without-pip target/rel014
/usr/bin/python3 -m pip --python target/rel014/bin/python install numpy pytest
/usr/bin/python3 -m pip --python target/rel014/bin/python install target/wheels014/numerical_relativity-0.14.0-*.whl
/usr/bin/python3 -m pip --python target/rel014/bin/python install --no-index --no-deps target/wheels014/roemer-0.14.0-py3-none-any.whl
target/rel014/bin/python -m pytest python/tests
```

Not `maturin build --sdist` (it leaves the two optional extension crates out of the source distribution). Check the wheel's glibc tag (0.13.0: `manylinux_2_34`). `python -m build` leaves `*.egg-info` in
`packaging/pypi-roemer`: remove it.

## 4. Publish (the main session, after sections 1–3)

Steps 7 and 9 to 11 of the run list. The commands run in the worktree that has `release/0.14` checked out, not in the main folder, where `git checkout release/0.14` is refused. The crates go in the order in which they need each other;
on PyPI the core first (`roemer` 0.14.0 requires `numerical-relativity==0.14.0`).

A published version cannot be replaced, only yanked: a mistake after this point means 0.14.1.

Then main, the guide and the site, in this order (step 12): the site reads the changelog, the record and the scaling matrix from main, and refuses a guide older than main's latest tag.

## 5. Guide and website

Steps 8 and 12 of the run list. The guide's branch moves forward to the tag (`merge --ff-only`): all its fixes are in the release, checked on 23 December.

In `/home/ncn/git/NumericalSolutionWWW` (never edit inside `<!-- gen:… -->`; the pages below that are generated change through their source):

- [ ] **Releases** (`releases.html`) and the roadmap's versions: `data/versions.json`, 0.14 "Released …" with its real content. The text now says "Domain decomposition … is started in parallel": it moves to 0.15; 0.15 "In progress". The
      release's changelog entry comes from `CHANGELOG.md`.
- [ ] **Home and history**: `data/news.json`, the release: **four comparisons that the site did not call failed now fail**, said first, not last; RAM expansion; refused keys; the two silent GPU errors repaired.
- [ ] **Verification overview, area pages and Open problems** (`data/verification.json`: `areas` and `physics`; `verification/open-problems.html`), the eight soft checks, each with its mark, value and verdict from
      `verification/soft-checks/README.md`:
  - *Black holes*: "An orbiting binary" (tested) → passed, against SXS and Brügmann et al.; "Head-on collision" (plausibility) → replaced by the start from 12.74M against Sperhake et al. 2011, "still running, open". The value 5.56 × 10⁻⁴ M is
    Sperhake et al., Table I, not Anninos et al. 1995.
  - *Neutron stars*: "Shock tube" → passed (quote the shell's velocity 0.71394, not the peak); "A star in equilibrium", "An unstable star", "A binary neutron-star merger" → failed, with second judgements beside the first. "its drift falls as the grid is refined"
    goes; the unstable star is compared with Font et al. 2002 and Thierfelder et al. 2011, not Baiotti et al. 2005. "A single magnetised star at rest" → stays failed, with the diagnosis.
    **`verification/neutron-stars.html` must carry the same findings as the changelog**, split into shown, likely and open. It now blames the star's surface for the drift of the star in equilibrium and says that no mark was fixed. It must say instead: marks fixed before
    the judgement, both judgements failed; two likely causes (the boundary leaves the lapse at infinity free; the entropy error of MC with HLLE inside the star), from runs at spacing 0.5. The migration: failed, its second judgement open. The
    magnetised star: the scheme's own loss converges at order 3.7, the rest is likely work. New: the spurious magnetic field at the outer boundary, a fault, who is affected and what to do. Also there and on *Waves*: short waves trapped in refined boxes.
  - *Waves*: "Waveforms at infinity" (plausibility) → failed, the analysis and not the evolution; the memory: do not lean on the agreement of the balance law, which noise in l > 4 flattered (−6.2 % and −7.3 % over l ≤ 4, instead of
    −4.7 % and −3.1 %); no verdict changes. A line on which modes to trust.
  - *Fundamental fields*: "Two boson stars head-on" → the step at M/11.5 with dissipation 0.5: horizon at t = 112, E_rad 5 to 10 % below the published value, one coarse run, still not the published test. Film if there is one (D40).
  - The counts and "every check passed" on every area page and on the overview; the reproductions' own pages (`verification/unstable-star-collapse`, `neutron-star-merger`, `orbiting-binary`).
  - The ten further rows (D64) are judged: three pass, seven fail. On the site since `fix/ten-checks` (merged into its `main` and `site/release-0.14`).
- [ ] **Computational equivalence** (`verification/computational-equivalence.html`): the new equality tests (GH, sGB, XCTS star, leakage with RAM expansion; thread counts), and the two silent errors that they and the refusals removed.
- [ ] **Test record** (`verification/releases/0.14.0.html`, `release-test.html`): made by the build from `benchmarks/release_records/0.14.0.json`; check that the extra suite shows.
- [ ] **Scalability** (`scalability.html`, `scalability/gpus.html`, `data/scaling_levels.json`, `data/measurements.json`): the AMD cells and "new test in 0.14" in one of two wordings. **Passed:** "Tested on a Radeon RX 9070 XT with Roemer 0.14: all TO FILL GPU tests passed, 0 values differ from the processor's." **Not run:** "The code compiles for AMD cards, but Roemer 0.14 has not run on one. Planned: 0.14.1."
      The same choice wherever the site names AMD (Features, Comparison, Get started, the roadmap's A1: done, or 0.14.1);
      "works today" for what A2 and A3 now show (from `scaling_matrix.json`, on main after the merge); the band kernel's new step time (`plan_band_kernel.md`).
- [ ] **Features and Comparison** (`data/capabilities.json`; `features.html` quotes "0.14" for the magnetised star and the boson stars): RAM expansion by name, periodic grids for one grid of vacuum or boson and Proca stars, user matter on refined
      grids on the GPU, the boson-star step, failures named.
- [ ] **Roadmap** (`data/roadmap.json`): "Verification to 100 %" (0.14's part done, what failed goes on: the merger series, M/48 extraction, the drift), A1 to A4, 0.15.
- [ ] **Docs** (`docs/`): rebuilt from `guide-release`. The menu's "GPU and out-of-core" becomes "GPU and RAM expansion", and the anchors `gpu.html#in-core` and `#out-of-core` are gone (no page outside `docs/` links to them, 23 December).
- [ ] **Get started, Software, Licence, facts**: version 0.14 and the test counts (`build/facts.py`).
- [ ] `./deploy.sh --dry-run`, then `./deploy.sh`.

## 6. After publishing

- [ ] `cargo search numerical-relativity` and each crate's page show 0.14.0; docs.rs has built all six.
- [ ] In an empty folder: `cargo install roemer --root target/r014`, then `roemer extensions`, `roemer check` and `roemer run` of the README's `first.toml`; a copy with `[device] out_of_core = false` is refused with the new
      name, and `roemer upgrade` repairs it.
- [ ] In a fresh virtual environment: `pip install roemer==0.14.0`, then `python -c "import roemer; print(roemer.version())"`.
- [ ] The CI run of the tag is green, Clippy too (its first run in nine jobs).
- [ ] The live Verification pages checked (D51): version, no "in 0.14" markers left, 0.14's results and limitations present, counts adding up, statuses right, links working (the test record's page too).
- [ ] `HANDOVER.md`: 0.14.0 published. The log in `roadmap_progress.md`. `plan_verification_100.md`: the soft checks' section.
