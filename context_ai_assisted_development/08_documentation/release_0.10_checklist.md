# Release 0.10.0: checklist and exact commands

Prepared 20 December 2026 on branch `release-0.10`. Nothing here has been published, tagged or pushed. Tokens are never
written down here: `cargo` and `twine` read their own stored credentials.

**Do not start section 4 before both hold:**

1. the Author's condition (top of the log in `roadmap_progress.md`, 20 Dec 2026, 09:55): with `p_cut = 0.04` the single
   star's magnetic energy at t = 507 has fallen by at most 0.12 (coarse) and 0.11 (medium), and its peak field at
   t = 0 is 3.6 × 10¹⁶ G within 5 % on both grids (3.42–3.78 × 10¹⁶ G). Otherwise 0.10 stays held and the Author decides;
2. every release test of section 2 has passed.

## 1. Finish the text

- [ ] Replace `TODO-PCUT004` in **three** files, with the same numbers: `CHANGELOG.md`, `docs/guide/src/validation.md`,
      `studies/frontier-bns/README.md`. Say what was measured, and that it does not show that G4 passes.
- [ ] If the release goes out on another day: the date in `CHANGELOG.md` (`## [0.10.0] — …`) and `date-released` in
      `CITATION.cff`.
- [ ] Merge what has come to `main` since 94da086, if it belongs in 0.10 (0.11's code stays out, D29).
- [ ] `git grep -n TODO-PCUT004 -- . ':!context_ai_assisted_development'` prints nothing.

## 2. Release tests

On the 32-thread machine (no card needed; the GPU hidden):

| What | Command | Time |
|---|---|---|
| CPU suite and emulated GPU suite | `~/runs/suite.sh release-0.10` | about 45 min (43 min on 19 Dec) |
| Python tests on the built wheel | section 3 | minutes |

On the RTX 4090, with nothing else on the card, in a checkout of the release commit:

| What | Command | Time |
|---|---|---|
| GPU suite on the card (87 tests on 18 Dec; since then also GR34–GR36 out-of-core, the MC prolongation, the convergence tests) | `NR_REQUIRE_GPU=1 cargo test --release -p numerical-relativity-gpu --lib -- --include-ignored --test-threads 1` | not measured for this set: allow 1 h |
| Golden runs on the card (19 of 19 on 18 Dec) | `NR_REQUIRE_GPU=1 cargo test --release -p numerical-relativity-gpu --test golden_gpu -- --test-threads 1` | not measured: allow 15 min |
| Release integration test (17 quantities: binary R1, star collapse, head-on) | `benchmarks/regression/run.sh` | 69 min at 0.9.3, plus the build |

- `--include-ignored` adds the TOV star's F-mode on the card (3 min) and the several-minute refined run.
- The integration test's star case names `failed_recovery = "atmosphere"`, and no case is a refined fluid, so neither
  changed default touches its references: **all 17 must pass without recording**. A deviation goes to the Author.
- [ ] Copy the log to `benchmarks/regression/logs/release_0.10.0.log`, commit it, and put its table into the release
      notes (checklist 6r).

## 3. Python packages (build and test, no upload)

```sh
cd REPO                                                     # the release commit, clean
python3 -m venv /tmp/rel010 && . /tmp/rel010/bin/activate    # without python3-venv: see the note below
pip install 'maturin>=1.9,<2' build twine numpy pytest
rm -rf target/wheels010
(cd python && maturin sdist --out ../target/wheels010 && maturin build --release --out ../target/wheels010)
python -m build --outdir target/wheels010 packaging/pypi-roemer    # leaves build/ and *.egg-info there: remove them
ls target/wheels010      # 2 wheels, 2 sdists: numerical_relativity-0.10.0…, roemer-0.10.0…
twine check target/wheels010/*
pip install target/wheels010/numerical_relativity-0.10.0-*.whl
pip install --no-index --no-deps target/wheels010/roemer-0.10.0-py3-none-any.whl
python -m pytest python/tests
```

**Not `maturin build --sdist`:** with maturin 1.16.0 that leaves optional path crates out of
the source distribution, which then does not build. `maturin sdist` includes them (checked 20 Dec: the source unpacked
on its own passes `cargo check --locked`).

Done on 20 Dec on the laptop with the text as prepared (no upload): two wheels and two sdists built, `twine check` passed,
both installed in a virtual environment, the README's first run (shortened) ran, 17 Python tests passed. **Build them
again from the release commit**; the files in the worktree hold the placeholder's version of the tree.

The wheel of 0.9.3 was `cp39-abi3-manylinux_2_34_x86_64`. A wheel built on another machine may carry a higher glibc
tag: check it before uploading. Where `python3 -m venv` fails for want of `ensurepip`: `python3 -m venv --without-pip DIR`
and `python3 -m pip --python DIR/bin/python install …`.

## 4. Publish (the main session, after sections 1–3)

```sh
git checkout release-0.10 && git status --short              # the tested commit (plus text and the test's log), clean
git push origin release-0.10
git tag -a v0.10.0 -m "Roemer 0.10.0: magnetic fields and neutrinos" && git push origin v0.10.0   # starts the CI run
```

Once more before the first real one, all six verified against each other without uploading (passed 20 Dec, cargo 1.92):

```sh
cargo publish --dry-run -p numerical-relativity -p numerical-relativity-gpu \
    -p numerical-relativity-cluster -p roemer
```

Crates, **in this order** (each needs the ones before it on the index; `cargo publish` waits until a crate is there):

```sh
cargo publish -p numerical-relativity
cargo publish -p numerical-relativity-gpu
cargo publish -p numerical-relativity-cluster
cargo publish -p roemer
```

PyPI, the core first:

```sh
twine upload target/wheels010/numerical_relativity-0.10.0*
twine upload target/wheels010/roemer-0.10.0*
```

Python 0.10.0 of `roemer` requires `numerical-relativity==0.10.0`, so the order matters here too. A published version
cannot be replaced, only yanked: a mistake after this point means 0.10.1.

Then merge into main, as for 0.9.3: `git checkout main && git merge --no-ff release-0.10 && git push origin main`.

## 5. Guide and website

```sh
git branch -f guide-release v0.10.0                        # fails while ../tensor-guide has it checked out; then:
git -C ../tensor-guide reset --hard v0.10.0                # after checking that the worktree is clean
git push origin guide-release
```

In `/home/ncn/git/NumericalSolutionWWW` (never edit inside `<!-- gen:… -->`):

- [ ] `data/versions.json`: 0.10 "Released …", 0.11 "In progress"; its `adds` must say that the reproduction test failed
      on two of five criteria.
- [ ] `data/news.json`: the release, **with the failures** (G2, G4, the single star's rule) and a link to the guide's
      "Known limitations of release 0.10" (`docs/validation.html#known-limitations-of-release-010`).
- [ ] `data/capabilities.json` ("since" and "now"): magnetic fields, tables, leakage and M1, FUKA, boson and Proca stars,
      out-of-core trees, run-file format 3; magnetic fields marked as not validated against a published merger.
- [ ] `data/roadmap.json`: the milestones' statuses ("merged for 0.10" → done) and `versions` lists.
- [ ] `data/verification.json`: the two failed criteria among the known failures. `data/studies.json`: the frontier study.
- [ ] `get-started.html`: the GPU key is `[device] kind = "gpu"`.
- [ ] `./deploy.sh --dry-run` (facts, build, guide, link check), then `./deploy.sh`.

## 6. After publishing

- [ ] `cargo search numerical-relativity` and each crate's page show 0.10.0; docs.rs has built all six.
- [ ] In an empty folder: `cargo install roemer --root /tmp/r010`, then `cargo install --list --root /tmp/r010` (0.10.0),
      `roemer extensions`, `roemer check` and `roemer run` of the README's `first.toml`.
- [ ] In a fresh virtual environment: `pip install roemer==0.10.0`, then `python -c "import roemer; print(roemer.version())"`.
- [ ] releases.html, roadmap.html, software.html and docs/validation.html look right; the CI run of the tag is green.
- [ ] `HANDOVER.md`: 0.10.0 published. The log in `roadmap_progress.md`. `[Unreleased]` stays empty for 0.11.
- [ ] GitHub release for the tag only if the Author asks for one (none was part of 0.9.3).
- [ ] Rerun the binary with the corrected initial field (the Author, 20 Dec 2026), and report G2 and G4 again.
