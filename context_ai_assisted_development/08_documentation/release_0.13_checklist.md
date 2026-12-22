# Release 0.13.0: checklist and exact commands

Prepared 22 December 2026 on branch `release/0.13` (from `origin/main` bd2c334). Nothing here has been published, tagged, uploaded or
pushed. Tokens are never written down here: `cargo` and `twine` read their own stored credentials.

**Do not start section 4 before all four hold:**

1. every `TO FILL` is filled in (section 1);
2. every release test of section 2 has passed on the release commit;
3. the gate's other items are met (`release_gate_0.13.md`);
4. the test record is complete: `python3 benchmarks/tools/release_record.py check 0.13.0` (rule D54).

## 1. Finish the text

- [ ] **Superradiance**, from its second validation run (121 points; `benchmarks/superradiance/plan_validation_0.13.md` on
      `feat/superradiance-0.13`: validated only if Mω_I is within 5 % by the energy fit, else experimental with both numbers).
      `CHANGELOG.md`: three places (intro, Changed, Known limitations); `docs/guide/src/validation.md` and `docs/guide/src/proca-stars.md`
      (heading and text). **If validated**, the word "experimental" also goes from: `docs/guide/src/library.md`, `solver/src/lib.rs`,
      `solver/src/fields/superradiance.rs`, `gpu/src/lib.rs`, `gpu/src/superradiance.rs`, `gpu/examples/superradiance.rs`,
      `benchmarks/superradiance/README.md`. Merge `feat/superradiance-0.13` (plan, data, fit script). In
      `benchmarks/superradiance/README.md` the last paragraph still blames the excision's closure for the growth; the cause was the small
      finest box.
- [ ] **The magnetised merger's B2** (`verification/frontier-bns/docs/plan_finer_g2.md`, "How B2 is read"): the finer grid's merger time, the
      estimate at 177 m for an assumed order 2 to 3, whether G2 holds (only if both are within 17.6 ± 0.5 ms). `CHANGELOG.md` (Known
      limitations), `docs/guide/src/validation.md`, `verification/frontier-bns/README.md`.
- [ ] **The card results** (section 2): `CHANGELOG.md` (Known limitations, "What ran on a real card") and `release_gate_0.13.md`.
- [ ] `release_gate_0.13.md`: every `TO FILL`.
- [ ] The release date: `CHANGELOG.md` (`## [0.13.0] — 2026-12-XX`), `date-released` in `CITATION.cff` (`2026-12-XX`), and
      `python3 benchmarks/tools/release_record.py released 0.13.0 YYYY-MM-DD`.
- [ ] Decide on the wheel's glibc 2.35 and on the panic of 0.12's boson-star checkpoints (`release_gate_0.13.md`, "Decisions").
- [ ] Merge what has come to `origin/main` since bd2c334, if it belongs in 0.13. Conflicts in `coordination.md`: keep both.
- [ ] This prints nothing: `git grep -nE "TO FILL|2026-12-XX" -- . ':!context_ai_assisted_development'`

## 2. Release tests

Keep every suite's output in a log file: the test record is made from them.

On the 32-thread machine (no card needed; the GPU hidden):

| What | Command | Time |
|---|---|---|
| CPU suite and emulated GPU suite | `~/runs/suite.sh release/0.13` | about 45 min |

On the RTX 4090, with nothing else on the card (no run beside a production run):

| What | Command | Time |
|---|---|---|
| Golden runs on the card | `NR_REQUIRE_GPU=1 cargo test --release -p numerical-relativity-gpu --test golden_gpu -- --test-threads 1` | allow 15 min |
| GPU suite on the card, with the ignored tests | `NR_REQUIRE_GPU=1 cargo test --release -p numerical-relativity-gpu --lib -- --include-ignored --test-threads 1` | about 4.5 h (0.12: 13:56–18:20 with the golden runs) |
| Release integration test, first run | `benchmarks/regression/run.sh` | about 4 h |
| Release integration test, the run that counts | `benchmarks/regression/run.sh` after recording | about 4 h |

- The kernels: no `gpu/src/*.cu` file has changed since v0.12.0 (`git diff --stat v0.12.0 release/0.13 -- 'gpu/src/*.cu'` is empty).
- **The integration test has 37 quantities, 16 of them without a reference** ("to be recorded"). The first run therefore ends with "no
  reference yet" and fails. In it, the 17 quantities of 0.12 and the comparisons with papers must be `ok`; a deviation goes to the Author. Then:
  1. compare the `NEW` values with the values proposed in the table (marked `~`) and with the judged runs in `reference.toml`'s comments;
  2. record them from the same outputs, without running again (seconds, plus `roemer cce`):
     `NR_REGRESSION_OUTPUTS=<the case folders of the first run, separated by :> NR_REGRESSION_RECORD=1 benchmarks/regression/run.sh`
     (the output folders are named in the first run's log);
  3. recording rewrites every reference except the papers' numbers: keep only the 16 new ones in the commit (`git diff
     benchmarks/regression/reference.toml`; the 17 older references stay as they are);
  4. run everything once more without recording: **all 37 must pass**. This log is the release's.
- [ ] Copy that log to `benchmarks/regression/logs/release_0.13.0.log`, commit it, and put its result into the changelog.

On the laptop (4 threads, GPU hidden; results in `release_gate_0.13.md`):

```sh
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= TMPDIR=$PWD/target/tmp; mkdir -p $TMPDIR
cargo build --release --workspace --all-targets -j4         # no warnings from our crates
cargo test --workspace --release -j4 -- --test-threads 4      # the GPU tests skip without a device
cargo test --workspace --release --doc -j4
```

### The test record (D54)

After each suite, `add` puts its log into `benchmarks/release_records/0.13.0.json` (a suite of the same name is replaced; format in
`benchmarks/release_records/README.md`):

```sh
R="python3 benchmarks/tools/release_record.py"
$R add 0.13.0 --name "Processor suite" --command "cargo test --workspace --release" --processor "…" --threads 32 --commit … --log …
$R add 0.13.0 --name "GPU suite, emulated" --command "cargo test --release -p numerical-relativity-gpu --features emulate" --processor "…" --threads 32 --commit … --log …
$R add 0.13.0 --name "GPU suite on the card" --command "…" --card "NVIDIA GeForce RTX 4090" --commit … --log …
$R add 0.13.0 --name "Golden runs on the card" --command "…" --card "NVIDIA GeForce RTX 4090" --commit … --log …
$R add 0.13.0 --name "Release integration test" --command "benchmarks/regression/run.sh" --log benchmarks/regression/logs/release_0.13.0.log
$R add 0.13.0 --name "Python packages" --command "python -m pytest python/tests" --processor "…" --threads … --commit … --log …
$R released 0.13.0 YYYY-MM-DD
$R check 0.13.0
```

The record holds the laptop's processor suite and Python packages (commit 5adb8ff); the runs on the release commit replace them.

- [ ] The six suites are in the record, `check` passes, and the record is committed.

## 3. Python packages (build and test, no upload)

On the laptop the environment `/home/ncn/rel010venv` has maturin, build, twine, numpy and pytest, but no pip of its own. `/tmp` is small:
everything stays under `target/`.

```sh
cd REPO                                                     # the release commit, clean
V=/home/ncn/rel010venv; export PATH=$V/bin:$PATH TMPDIR=$PWD/target/tmp; mkdir -p $TMPDIR
rm -rf target/wheels013 target/rel013
(cd python && maturin sdist --out ../target/wheels013 && maturin build --release --out ../target/wheels013)
python -m build --no-isolation --outdir target/wheels013 packaging/pypi-roemer
ls target/wheels013      # 2 wheels, 2 sdists: numerical_relativity-0.13.0…, roemer-0.13.0…
twine check target/wheels013/*
python3 -m venv --without-pip target/rel013
/usr/bin/python3 -m pip --python target/rel013/bin/python install numpy pytest
/usr/bin/python3 -m pip --python target/rel013/bin/python install target/wheels013/numerical_relativity-0.13.0-*.whl
/usr/bin/python3 -m pip --python target/rel013/bin/python install --no-index --no-deps target/wheels013/roemer-0.13.0-py3-none-any.whl
target/rel013/bin/python -m pytest python/tests
```

Not `maturin build --sdist` (it leaves the two optional extension crates out of the source distribution). Check the wheel's glibc tag
before uploading (0.12.0: `manylinux_2_34`; built on the laptop now: `manylinux_2_35`, see `release_gate_0.13.md`, "Decisions"). `--no-isolation`: `build` cannot make its own environment there (no ensurepip). It leaves
`*.egg-info` in `packaging/pypi-roemer`: remove it.

## 4. Publish (the main session, after sections 1–3)

```sh
git checkout release/0.13 && git status --short              # the tested commit (plus text, the test's log and the record), clean
git push origin release/0.13
git tag -a v0.13.0 -m "Roemer 0.13.0: memory at null infinity, boson-star tracking, continued runs" && git push origin v0.13.0   # starts the CI run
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

PyPI, the core first (`roemer` 0.13.0 requires `numerical-relativity==0.13.0`):

```sh
twine upload target/wheels013/numerical_relativity-0.13.0*
twine upload target/wheels013/roemer-0.13.0*
```

A published version cannot be replaced, only yanked: a mistake after this point means 0.13.1.

Then merge into main: `git checkout main && git merge --no-ff release/0.13 && git push origin main`.

## 5. Guide and website

```sh
git -C ../tensor-guide status --short                      # must be clean
git -C ../tensor-guide reset --hard v0.13.0                # the worktree that has guide-release checked out
git push origin guide-release
```

In `/home/ncn/git/NumericalSolutionWWW` (never edit inside `<!-- gen:… -->`):

- [ ] `data/versions.json`: 0.13 "Released …", the next version "In progress"; experimental parts named as such.
- [ ] `data/news.json`: the release, with what failed and what is still open (r = 50 memory, the boson-star step, G2 and G4, superradiance if it
      misses), linking the guide's known limitations (`docs/validation.html#known-limitations-of-release-011`, the anchor the guide keeps).
- [ ] `data/capabilities.json`: memory (validated at r = 30 only), boson-star tracking, continued runs, superradiance's status.
- [ ] `data/roadmap.json` and `data/verification.json`: the memory's second judgement, superradiance, G2, the boson-star step (about 150 GB for
      the published resolution).
- [ ] The release's test record: a page made from `benchmarks/release_records/0.13.0.json`, and the overview of the releases with their
      dates linking to it (D54).
- [ ] `./deploy.sh --dry-run`, then `./deploy.sh`.

## 6. After publishing

- [ ] `cargo search numerical-relativity` and each crate's page show 0.13.0; docs.rs has built all six.
- [ ] In a fresh virtual environment: `pip install roemer==0.13.0`, then `python -c "import roemer; print(roemer.version())"`.
- [ ] The CI run of the tag is green, Clippy too.
- [ ] The live Verification pages checked (D51): version, no 'on the main branch, for 0.13' markers, 0.13's results and limitations present,
      counts adding up, statuses right, links working (the test record's page too).
- [ ] `HANDOVER.md`: 0.13.0 published. The log in `roadmap_progress.md`.
