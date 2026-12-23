# Release 0.14.0: checklist and exact commands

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
- [x] `main` at e40b1497 (coordination, D63 to D65, plans and run files of the merger series, the domain-decomposition model): merged, no conflict. Again before the release.
- [ ] `fix/run-file-refusals-0.14`, being written on 23 December: refusals of impossible numbers in the generalized harmonic and scalar-Gauss-Bonnet readers, of the same output path twice and of bodies without a position, the end time
      really reached, `--help` and `--version`. **One conflict so far, `roemer/src/cli.rs`** (the usage text). Merge it **before the final suites**, after the branches above and below that only add. Its own changelog entry comes with it: under Breaking what is refused now and was read before, under
      Fixed the rest. After it: `roemer check` on every run file and every complete block of the guide again, and the identity tests. **TO FILL: laptop.**
- [ ] `origin/fix/cce-high-modes-0.14` (after its suite): no conflict. Brings its own changelog entry under Added and the guide's section "Which modes to trust"; then link to that section from the
      guide's known limitation on the memory (`null-infinity.md#which-modes-to-trust`), and take out what the changelog's known limitation on CCE says twice.
- [ ] `origin/verify/soft-checks-0.14` (after its suite): no conflict. **Required**: the changelog and the guide here quote its results, and the changelog links to `verification/soft-checks/`.
      It holds a test (`solver/tests/shock_tube_marks.rs`) and an example, no change of the software.
- [ ] `origin/perf/band-kernel`, only if its marks B6 to B9 are met on the RTX 4090 (`plan_band_kernel.md` there): **two conflicts: `gpu/src/fluid_tree/tests.rs`, and `gpu/src/fluid_tree.rs`** (keep both: `FLUID_CELLS_SRC` with `band.cu`, and `FALLEN_SRC`); its changelog section "Changed" goes between Added and
      Fixed (merges by itself). Then the kernel list below grows by `band.cu`, `fluid_cells.cu`, `m1.cu`, `mhd.cu`, `refine.cu`. **TO FILL: laptop, in or not.**
- [ ] `origin/diag/magnetised-star-0.14`, when the iconia session posts READY: no conflict. It adds `a_outer = "gradient"` for the vector potential's outer boundary (code, a kernel, guide) but
      **no changelog entry: write one** under Added for `a_outer = "gradient"` when it is merged. **TO FILL: iconia, in or not.**
- [ ] `origin/plan/merger-build-0.14` (plans only): when READY.
- [ ] `verify/amd-ready-0.14` (kernels compiled for AMD without a card, the test day's script): when READY; under way on 23 December. **Two conflicts:** `gpu/src/fluid_tree.rs` (take `tree_source`, and put `FALLEN_SRC` after `FLUID_CELLS_SRC` in it, or the program
      lacks `fc_count_fallen`) and `docs/guide/src/validation.md` (keep both sentences). If it changes kernels, the card tests of section 2 come after it, and `gpu/test_on_amd.sh` line 6 should say
      `cd roemer`. **TO FILL: laptop.**
- [ ] Identity lists (`solver/tests/golden/identity_v1.txt`, `identity_v2.txt`): `main`, the cce branch and the soft checks each add lines for new run files. No conflict one by one; after all merges run
      `cargo test --release -p numerical-relativity --test identity_v1_golden --test identity_v2_golden`.

### 1b. The open results

| Where | What | Who fills it |
|---|---|---|
| changelog: intro and Known limitations; gate | the head-on collision against Sperhake et al. 2011 (soft check 1), or "still running" | iconia |
| changelog; guide (`validation.md`, "A star in equilibrium drifts") | the cause of the drift, if found | iconia |
| changelog; guide | the migration's second judgement (h = 0.20, about 4 h of card; may come after the release) | iconia |
| changelog; gate; guide if the cause is known | the magnetised star's diagnosis: the two weak-field runs and the rule of amendment 3 | iconia |
| changelog; guide (`validation.md#amd-cards`); gate; `scaling_matrix.json` (column `gpu_amd`, item A1) | the AMD suite on the RX 9070 XT, `gpu/test_on_amd.sh`; every part that fails is named as not working on AMD | laptop, with the Author (the card is there to about 5 January) |
| changelog, "What ran on a real card"; gate; record | the RTX 4090 tests of section 2 | iconia |
| changelog; gate | the band kernel's speed, if merged | laptop |

- [ ] The release date: `CHANGELOG.md` (`## [0.14.0] — 2026-12-XX`), `date-released` in `CITATION.cff`, and
      `python3 benchmarks/tools/release_record.py released 0.14.0 YYYY-MM-DD`.
- [ ] `scaling_matrix.json`: `as_of` and `code` (now "release/0.13").
- [ ] This prints nothing: `git grep -nE "TO FILL|20[0-9]{2}-[0-9]{2}-XX" -- . ':!context_ai_assisted_development'`

**If a result is late:** 0.14 does not wait for it (coordination, 23 December 03:26), with one exception: the AMD suite. The computer is expected on 23 December, so 0.14 waits for that suite for now. Any other late result is published
as open or failed with what is planned.

### 1c. Version numbers (done on this branch)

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

- The kernels changed since v0.13.0: `gpu/src/mhd.cu` (a check for a spacetime that is not finite) and `gpu/src/z4c.cu` (comments only); new: `gpu/src/fluid_fallen.cu` (it counts the fall-back and changes nothing of the state; its cost on the card: the step time of a star run with `prolongation = "mc"` against 0.13); `git diff --stat v0.13.0 -- 'gpu/src/*.cu'` after the last merge.
- **The integration test has a reference for all 37 quantities and nothing here is meant to change them** (none of its five cases uses XCTS data), so its first run is the one that counts: all 37 `ok`. A deviation goes to
  the Author; nothing is recorded anew without a decision.
- [ ] Copy that log to `benchmarks/regression/logs/release_0.14.0.log` and commit it.

On the RX 9070 XT (the computer is expected on 23 December; 0.14 waits for it for now): `gpu/test_on_amd.sh`; send back `gpu/amd_test_<time>.log`.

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
$R add 0.14.0 --name "Processor suite" --command "cargo test --release --workspace --exclude numerical-relativity-python" --processor "AMD Ryzen 9 7950X3D" --threads 12 --commit … --log …
$R add 0.14.0 --name "GPU suite, emulated" --command "cargo test --release -p numerical-relativity-gpu --features emulate" --processor "AMD Ryzen 9 7950X3D" --threads 12 --commit … --log …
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

```sh
git checkout release/0.14 && git status --short              # the tested commit (plus text, the test's log and the record), clean
git push origin release/0.14
git tag -a v0.14.0 -m "Roemer 0.14.0: eight comparisons judged again, silent keys refused, RAM expansion" && git push origin v0.14.0   # starts the CI run
```

Once more before the first real one, all six verified against each other without uploading:

Crates, **in this order** (each needs the ones before it on the index):

```sh
cargo publish -p numerical-relativity
cargo publish -p numerical-relativity-gpu
cargo publish -p numerical-relativity-light
cargo publish -p numerical-relativity-cluster
cargo publish -p roemer
```

PyPI, the core first (`roemer` 0.14.0 requires `numerical-relativity==0.14.0`):

```sh
twine upload target/wheels014/numerical_relativity-0.14.0*
twine upload target/wheels014/roemer-0.14.0*
```

A published version cannot be replaced, only yanked: a mistake after this point means 0.14.1.

Then merge into main: `git checkout main && git merge --no-ff release/0.14 && git push origin main`.

## 5. Guide and website

```sh
git -C ../tensor-guide status --short                      # must be clean
git -C ../tensor-guide reset --hard v0.14.0                # the worktree that has guide-release checked out
git push origin guide-release
```

In `/home/ncn/git/NumericalSolutionWWW` (never edit inside `<!-- gen:… -->`; the pages below that are generated change through their source):

- [ ] **Releases** (`releases.html`) and the roadmap's versions: `data/versions.json`, 0.14 "Released …" with its real content. The text now says "Domain decomposition … is started in parallel": it moves to 0.15; 0.15 "In progress". The
      release's changelog entry comes from `CHANGELOG.md`.
- [ ] **Home and history**: `data/news.json`, the release: **four comparisons that the site did not call failed now fail**, said first, not last; RAM expansion; refused keys; the two silent GPU errors repaired.
- [ ] **Verification overview, area pages and Open problems** (`data/verification.json`: `areas` and `physics`; `verification/open-problems.html`), the eight soft checks, each with its mark, value and verdict from
      `verification/soft-checks/README.md`:
  - *Black holes*: "An orbiting binary" (tested) → passed, against SXS and Brügmann et al.; "Head-on collision" (plausibility) → replaced by the start from 12.74M against Sperhake et al. 2011 (**TO FILL: iconia**). The value 5.56 × 10⁻⁴ M is
    Sperhake et al., Table I, not Anninos et al. 1995.
  - *Neutron stars*: "Shock tube" → passed (quote the shell's velocity 0.71394, not the peak); "A star in equilibrium", "An unstable star", "A binary neutron-star merger" → failed, with second judgements beside the first. "its drift falls as the grid is refined"
    goes; the unstable star is compared with Font et al. 2002 and Thierfelder et al. 2011, not Baiotti et al. 2005. "A single magnetised star at rest" → the diagnosis (**TO FILL: iconia**).
  - *Waves*: "Waveforms at infinity" (plausibility) → failed, the analysis and not the evolution; the memory: do not lean on the agreement of the balance law, which noise in l > 4 flattered (−6.2 % and −7.3 % over l ≤ 4, instead of
    −4.7 % and −3.1 %); no verdict changes. A line on which modes to trust.
  - *Fundamental fields*: "Two boson stars head-on" → the step at M/11.5 with dissipation 0.5: horizon at t = 112, E_rad 5 to 10 % below the published value, one coarse run, still not the published test. Film if there is one (D40).
  - The counts and "every check passed" on every area page and on the overview; the reproductions' own pages (`verification/unstable-star-collapse`, `neutron-star-merger`, `orbiting-binary`).
  - The ten rows without a mark committed beforehand (D64): each gets a mark and a new judgement in 0.15. Until then their rows say that the mark was not committed before the result.
- [ ] **Computational equivalence** (`verification/computational-equivalence.html`): the new equality tests (GH, sGB, XCTS star, leakage with RAM expansion; thread counts), and the two silent errors that they and the refusals removed.
- [ ] **Test record** (`verification/releases/0.14.0.html`, `release-test.html`): made by the build from `benchmarks/release_records/0.14.0.json`; check that the extra suite shows.
- [ ] **Scalability** (`scalability.html`, `scalability/gpus.html`, `data/scaling_levels.json`, `data/measurements.json`): the AMD cells and "new test in 0.14" (**TO FILL: the AMD suite's result; if it has not run, "0.14" becomes the version where it will**);
      "works today" for what A2 and A3 now show (from `scaling_matrix.json`, on main after the merge); the band kernel's new step time if merged.
- [ ] **Features and Comparison** (`data/capabilities.json`; `features.html` quotes "0.14" for the magnetised star and the boson stars): RAM expansion by name, periodic grids for one grid of vacuum or boson and Proca stars, user matter on refined
      grids on the GPU, the boson-star step, failures named.
- [ ] **Roadmap** (`data/roadmap.json`): "Verification to 100 %" (0.14's part done, what failed goes on: the merger series, M/48 extraction, the drift), A1 to A4, 0.15.
- [ ] **Docs** (`docs/`): rebuilt from `guide-release`. The menu's "GPU and out-of-core" becomes "GPU and RAM expansion", and the anchors `gpu.html#in-core` and `#out-of-core` are gone (no page outside `docs/` links to them, 23 December).
- [ ] **Get started, Software, Licence, facts**: version 0.14 and the test counts (`build/facts.py`).
- [ ] `./deploy.sh --dry-run`, then `./deploy.sh`.

## 6. After publishing

- [ ] `cargo search numerical-relativity` and each crate's page show 0.14.0; docs.rs has built all six.
- [ ] In a fresh virtual environment: `pip install roemer==0.14.0`, then `python -c "import roemer; print(roemer.version())"`.
- [ ] The CI run of the tag is green, Clippy too (its first run in nine jobs).
- [ ] The live Verification pages checked (D51): version, no "in 0.14" markers left, 0.14's results and limitations present, counts adding up, statuses right, links working (the test record's page too).
- [ ] `HANDOVER.md`: 0.14.0 published. The log in `roadmap_progress.md`. `plan_verification_100.md`: the soft checks' section.
