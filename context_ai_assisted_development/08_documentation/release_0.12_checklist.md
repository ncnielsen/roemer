# Release 0.12.0: checklist and exact commands

Prepared 21 December 2026 on branch `release/0.12` (from `origin/main` 8c2157d). Nothing here has been published, tagged,
uploaded or pushed. Tokens are never written down here: `cargo` and `twine` read their own stored credentials.

**Do not start section 4 before all three hold:**

1. the card tests of section 2 (run on main 14c5c29) have passed and their numbers are filled in;
2. every release test of section 2 has passed;
3. the gate's other items are met (`release_gate_0.12.md`, "Release tests").

## 1. Finish the text

- [ ] The boson-star head-on is not in 0.12 (boxes do not follow boson stars; the M/11.5 step stopped at t = 158). Check that
      `docs/guide/src/boson-stars.md`'s "Known limitation" box says so (it described 0.11's coarse run) once main's text is merged.
- [ ] Replace `RESULT: TO FILL` (the card) in **two** files (`CHANGELOG.md`, `docs/guide/src/validation.md`): what the card queue of
      section 2 gave, with the number of tests, the commit and the date; the integration test's log.
- [ ] `release_gate_0.12.md`: every `TO FILL`.
- [ ] The release date: `CHANGELOG.md` (`## [0.12.0] — 2026-12-XX`) and `date-released` in `CITATION.cff` (`2026-12-XX`).
- [ ] Merge what has come to `origin/main` since 8c2157d, if it belongs in 0.12 (in particular `feat/boson-head-on`'s run file, plan
      and text). Conflicts in `coordination.md`: keep both.
- [ ] This prints nothing: `git grep -nE "TO FILL|2026-12-XX" -- . ':!context_ai_assisted_development'`

## 2. Release tests

On the 32-thread machine (no card needed; the GPU hidden):

| What | Command | Time |
|---|---|---|
| CPU suite and emulated GPU suite | `~/runs/suite.sh release/0.12` | about 45 min |

On the RTX 4090, with nothing else on the card (no run beside a production run):

| What | Command | Time |
|---|---|---|
| Golden runs on the card | `NR_REQUIRE_GPU=1 cargo test --release -p numerical-relativity-gpu --test golden_gpu -- --test-threads 1` | allow 15 min |
| GPU suite on the card, with the ignored tests (SR1, GF36, GF31–GF34, GH1–GH4, SG1, SG2 among them) | `NR_REQUIRE_GPU=1 cargo test --release -p numerical-relativity-gpu --lib -- --include-ignored --test-threads 1` | allow 1.5 h |
| Release integration test (17 quantities: binary R1, star collapse, head-on) | `benchmarks/regression/run.sh` | about 70 min plus the build |

- The kernels: only `gpu/src/superradiance.cu` is new since v0.11.0; the others are byte for byte 0.11.0's
  (`git diff --stat v0.11.0 release/0.12 -- 'gpu/src/*.cu'`).
- No changed default touches the integration test's references: **all 17 must pass without recording**. A deviation goes to the Author.
- [ ] Copy the log to `benchmarks/regression/logs/release_0.12.0.log`, commit it, and put its result into the changelog.

On the laptop (4 threads, GPU hidden), done when this branch was prepared (results in `release_gate_0.12.md` and the commit message):

```sh
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES=
cargo build --release --workspace --all-targets -j4         # no warnings from our crates
cargo test --workspace --release -j4 -- --test-threads 4      # the GPU tests skip without a device
cargo test --workspace --release --doc -j4
```

## 3. Python packages (build and test, no upload)

On the laptop the environment `/home/ncn/rel010venv` has maturin, build, twine, numpy and pytest, but no pip of its own.

```sh
cd REPO                                                     # the release commit, clean
V=/home/ncn/rel010venv; export PATH=$V/bin:$PATH
rm -rf target/wheels012
(cd python && maturin sdist --out ../target/wheels012 && maturin build --release --out ../target/wheels012)
python -m build --no-isolation --outdir target/wheels012 packaging/pypi-roemer
ls target/wheels012      # 2 wheels, 2 sdists: numerical_relativity-0.12.0…, roemer-0.12.0…
twine check target/wheels012/*
python3 -m venv --without-pip /tmp/rel012
/usr/bin/python3 -m pip --python /tmp/rel012/bin/python install numpy pytest
/usr/bin/python3 -m pip --python /tmp/rel012/bin/python install target/wheels012/numerical_relativity-0.12.0-*.whl
/usr/bin/python3 -m pip --python /tmp/rel012/bin/python install --no-index --no-deps target/wheels012/roemer-0.12.0-py3-none-any.whl
/tmp/rel012/bin/python -m pytest python/tests
```

Not `maturin build --sdist` (it leaves the two optional extension crates out of the source distribution). Check the wheel's glibc tag
before uploading (0.11.0: `manylinux_2_34`). `--no-isolation`: `build` cannot make its own environment there (no ensurepip). It leaves
`*.egg-info` in `packaging/pypi-roemer`: remove it.

## 4. Publish (the main session, after sections 1–3)

```sh
git checkout release/0.12 && git status --short              # the tested commit (plus text and the test's log), clean
git push origin release/0.12
git tag -a v0.12.0 -m "Roemer 0.12.0: Cauchy-characteristic extraction" && git push origin v0.12.0   # starts the CI run
```

Once more before the first real one, all six verified against each other without uploading:

```sh
cargo publish --dry-run -p numerical-relativity -p numerical-relativity-gpu \
    -p numerical-relativity-cluster -p roemer
```

Crates, **in this order** (each needs the ones before it on the index):

```sh
cargo publish -p numerical-relativity
cargo publish -p numerical-relativity-gpu
cargo publish -p numerical-relativity-cluster
cargo publish -p roemer
```

PyPI, the core first (`roemer` 0.12.0 requires `numerical-relativity==0.12.0`):

```sh
twine upload target/wheels012/numerical_relativity-0.12.0*
twine upload target/wheels012/roemer-0.12.0*
```

A published version cannot be replaced, only yanked: a mistake after this point means 0.12.1.

Then merge into main: `git checkout main && git merge --no-ff release/0.12 && git push origin main`.

## 5. Guide and website

```sh
git -C ../tensor-guide status --short                      # must be clean
git -C ../tensor-guide reset --hard v0.12.0                # the worktree that has guide-release checked out
git push origin guide-release
```

In `/home/ncn/git/NumericalSolutionWWW` (never edit inside `<!-- gen:… -->`):

- [ ] `data/versions.json`: 0.12 "Released …", 0.13 "In progress"; experimental parts named as such.
- [ ] `data/news.json`: the release, **with the failed memory validation and superradiance's miss**, linking the guide's known
      limitations (`docs/validation.html#known-limitations-of-release-011`, the anchor the guide keeps).
- [ ] `data/capabilities.json`: CCE (validated against SXS:BBH_ExtCCE:0001); memory, superradiance, hyperboloidal (experimental); cosmology films.
- [ ] `data/roadmap.json` and `data/verification.json`: the CCE comparison, the memory failure, Dolan 2018, the boson-star step.
      `data/studies.json`: Study 6's film; the boson-star head-on page (D39), as not run, with the cause.
- [ ] `./deploy.sh --dry-run`, then `./deploy.sh`.

## 6. After publishing

- [ ] `cargo search numerical-relativity` and each crate's page show 0.12.0; docs.rs has built all six.
- [ ] In an empty folder: `cargo install roemer --root /tmp/r012`, then `roemer extensions`, `roemer check` and
      `roemer run` of the README's `first.toml`; `roemer` alone lists `cce`.
- [ ] In a fresh virtual environment: `pip install roemer==0.12.0`, then `python -c "import roemer; print(roemer.version())"`.
- [ ] The CI run of the tag is green, Clippy too.
- [ ] The live Independent Verification pages checked (D51): version, no 'on the main branch, for 0.12' markers, 0.12's results and limitations present, counts adding up, statuses right, links working.
- [ ] `HANDOVER.md`: 0.12.0 published. The log in `roadmap_progress.md`.
