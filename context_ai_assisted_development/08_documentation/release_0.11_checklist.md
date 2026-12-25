# Release 0.11.0: checklist and exact commands

Prepared 20 December 2026 on branch `release-0.11` (from `release-0.11-rc`, e832a93), for publication probably on Monday 21
December 2026. Nothing here has been published, tagged, uploaded or pushed. Tokens are never written down here:
`cargo` and `twine` read their own stored credentials.

**Do not start section 4 before all three hold:**

1. the two cosmology runs with seed 2 have been judged by the criterion in `release_gate_0.11.md` (Decisions, point 5), and the gate
   passes. If one misses, the Author decides: the changelog may not call the gate passed;
2. every release test of section 2 has passed;
3. the gate's other items are met (`release_gate_0.11.md`, "What remains to run for the gate"). The boson-star head-on moved to 0.12
   (the Author, 20 Dec, 13:32).

## 1. Finish the text

- [ ] Replace `TODO-COSMO11` in **three** files, with the same numbers: `CHANGELOG.md`, `docs/guide/src/validation.md`,
      `studies/scalar-induced-gw/README.md`. For each amplitude: the peak, its shell, the difference from the paper's N = 1024 peak
      (2.591 at 10⁻⁶, 2.316 at 10⁻³), the tolerance (10.1 %, 7.5 %), passed or missed. The old miss stays.
- [ ] Replace `TODO-CARD11` in **two** files (`CHANGELOG.md`, `docs/guide/src/validation.md`): what the card queue of section 2 gave, with the
      number of tests, the commit and the date.
- [ ] If the magnetised merger's rerun (p_cut = 0.04, rented H100, started 20 Dec) has been judged by then: its G2 and G4 in the same two files, in
      the point on 0.10's merger. Otherwise the text "has no result yet" stays.
- [ ] `studies/README.md`, Study 6: the result. `release_gate_0.11.md`: the result and the gate's status.
- [ ] If the release goes out on another day: the date in `CHANGELOG.md` (`## [0.11.0] — …`) and `date-released` in `CITATION.cff`.
- [ ] Merge what has come to `origin/main` and `origin/release-0.11-rc` since e832a93, if it belongs in 0.11 (0.12's code stays out, D29).
      `main` had two more commits on 20 Dec, 16:06 (7aedefe, 169a7e3: coordination lines only). Conflicts in
      `coordination.md`: keep both.
- [ ] This prints nothing: `git grep -nE "TODO-(COSMO|CARD)11" -- . ':!context_ai_assisted_development'`

## 2. Release tests

On the 32-thread machine (no card needed; the GPU hidden):

| What | Command | Time |
|---|---|---|
| CPU suite and emulated GPU suite | `~/runs/suite.sh release-0.11` | about 45 min |

They passed on e832a93 (702 and 134, 20 Dec, 16:05). **Run them again on the release commit**: it removes the module aliases of 0.9 and so
touches the sources (no numerics).

On the RTX 4090, with nothing else on the card. In its queue for the night of 20 December, on e832a93, after the cosmology runs and GF34
(`~/runs/rc011/status`):

| What | Command | Time |
|---|---|---|
| Golden runs on the card | `NR_REQUIRE_GPU=1 cargo test --release -p numerical-relativity-gpu --test golden_gpu -- --test-threads 1` | not measured: allow 15 min |
| GPU suite on the card, with the ignored tests (GF34, GH1–GH4, SG1, SG2, GF31–GF33 among them) | `NR_REQUIRE_GPU=1 cargo test --release -p numerical-relativity-gpu --lib -- --include-ignored --test-threads 1` | not measured for this set: allow 1.5 h |
| Release integration test (17 quantities: binary R1, star collapse, head-on) | `benchmarks/regression/run.sh` | 69 min at 0.9.3, plus the build |

- The kernels (`gpu/src/*.cu`) of `release-0.11` are byte for byte those of e832a93:
  `git diff --stat e832a93 release-0.11 -- 'gpu/src/*.cu'` prints nothing. The Rust code differs in paths, aliases and
  versions only (`git diff e832a93 release-0.11 -- '*.rs'`). Whether the card's results on e832a93 stand for the release commit is the
  main session's decision; at 0.10 the fix's card tests were not repeated after a merge of texts.
- No changed default touches the integration test's references: **all 17 must pass without recording**. A deviation goes to
  the Author.
- [ ] Copy the log to `benchmarks/regression/logs/release_0.11.0.log`, commit it, and put its result into the changelog (as in 0.10.0).

## 3. Python packages (build and test, no upload)

On the laptop the environment `/home/ncn/rel010venv` has maturin, build, twine, numpy and pytest, but no pip of its own.

```sh
cd REPO                                                     # the release commit, clean
V=/home/ncn/rel010venv; export PATH=$V/bin:$PATH
rm -rf target/wheels011
(cd python && maturin sdist --out ../target/wheels011 && maturin build --release --out ../target/wheels011)
python -m build --no-isolation --outdir target/wheels011 packaging/pypi-roemer
ls target/wheels011      # 2 wheels, 2 sdists: numerical_relativity-0.11.0…, roemer-0.11.0…
twine check target/wheels011/*
python3 -m venv --without-pip /tmp/rel011
/usr/bin/python3 -m pip --python /tmp/rel011/bin/python install numpy pytest
/usr/bin/python3 -m pip --python /tmp/rel011/bin/python install target/wheels011/numerical_relativity-0.11.0-*.whl
/usr/bin/python3 -m pip --python /tmp/rel011/bin/python install --no-index --no-deps target/wheels011/roemer-0.11.0-py3-none-any.whl
/tmp/rel011/bin/python -m pytest python/tests
```

Not `maturin build --sdist` (it leaves the two optional extension crates out of the source distribution; see 0.10's checklist). Check the
wheel's glibc tag before uploading (0.9.3: `manylinux_2_34`). `--no-isolation`: the environment has
setuptools, and `build` cannot make its own there (no ensurepip). It leaves `*.egg-info` in `packaging/pypi-roemer`: remove it.

Done on 20 Dec on the laptop with the text as prepared (no upload): two wheels and two sdists built (`cp39-abi3-manylinux_2_34_x86_64`), `twine
check` passed, both installed in a new environment, 17 Python tests passed. **Build them again from the release commit**: these
files hold the text with the placeholders.

## 4. Publish (the main session, after sections 1–3)

```sh
git checkout release-0.11 && git status --short              # the tested commit (plus text and the test's log), clean
git push origin release-0.11
git tag -a v0.11.0 -m "Roemer 0.11.0: excision, scalar-Gauss-Bonnet gravity and cosmology" && git push origin v0.11.0   # starts the CI run
```

Once more before the first real one, all six verified against each other without uploading:

```sh
cargo publish --dry-run -p numerical-relativity -p numerical-relativity-gpu \
    -p numerical-relativity-cluster -p roemer
```

Passed on 20 Dec on the laptop (cargo 1.92, no upload). The same commands built the workspace without warnings from our crates.

Crates, **in this order** (each needs the ones before it on the index; `cargo publish` waits until a crate is there). All six names exist
on crates.io since 0.10.0:

```sh
cargo publish -p numerical-relativity
cargo publish -p numerical-relativity-gpu
cargo publish -p numerical-relativity-cluster
cargo publish -p roemer
```

PyPI, the core first (`roemer` 0.11.0 requires `numerical-relativity==0.11.0`):

```sh
twine upload target/wheels011/numerical_relativity-0.11.0*
twine upload target/wheels011/roemer-0.11.0*
```

A published version cannot be replaced, only yanked: a mistake after this point means 0.11.1.

Then merge into main: `git checkout main && git merge --no-ff release-0.11 && git push origin main`.

## 5. Guide and website

```sh
git -C ../tensor-guide status --short                      # must be clean
git -C ../tensor-guide reset --hard v0.11.0                # the worktree that has guide-release checked out
git push origin guide-release
```

In `/home/ncn/git/NumericalSolutionWWW` (never edit inside `<!-- gen:… -->`). Commit ca2e402 in the worktree `NumericalSolutionWWW-010`
holds Study 6's page for 0.11:

- [ ] Study 6's page (scalar-induced gravitational waves): merge it, with the result of the new criterion and the old miss. It has no film: cosmology
      writes no pictures before 0.12 (say so there, D40).
- [ ] `data/versions.json`: 0.11 "Released …", 0.12 "In progress"; its `adds` must say that excision is for holes at rest only.
- [ ] `data/news.json`: the release, **with the missed comparison** and a link to the guide's "Known limitations of release 0.11"
      (`docs/validation.html#known-limitations-of-release-011`).
- [ ] `data/capabilities.json` ("since" and "now"): generalized harmonic formulation, excision (holes at rest), scalar–Gauss–Bonnet, cosmology.
- [ ] `data/roadmap.json`: 7b, 2n, 5k, 7g done for 0.11; 2n-b (moving excision), cosmology's pictures and the boson-star head-on open for later versions.
- [ ] `data/verification.json`: the Gundlach et al. rates, East & Ripley Fig. 2, the cosmology comparison with its miss. `data/studies.json`: Study 6.
- [ ] `./deploy.sh --dry-run` (facts, build, guide, link check), then `./deploy.sh`.

## 6. After publishing

- [ ] `cargo search numerical-relativity` and each crate's page show 0.11.0; docs.rs has built all six.
- [ ] In an empty folder: `cargo install roemer --root /tmp/r011`, then `cargo install --list --root /tmp/r011` (0.11.0),
      `roemer extensions`, `roemer check` and `roemer run` of the README's `first.toml`.
- [ ] In a fresh virtual environment: `pip install roemer==0.11.0`, then `python -c "import roemer; print(roemer.version())"`.
- [ ] releases.html, roadmap.html, software.html and docs/validation.html look right; the CI run of the tag is green, **Clippy too** (it
      failed at v0.10.0 on one deny-level lint in a test, fixed here).
- [ ] `HANDOVER.md`: 0.11.0 published. The log in `roadmap_progress.md`. `[Unreleased]` stays empty for 0.12.
- [ ] GitHub release for the tag only if the Author asks for one.
- [ ] 0.12: merge `main` into its branches, and decide on the aliases that are still there (`z4c::Scheme`, `fluid::GammaLaw`, `is_format_2`, the fluids'
      `with_*` constructors) and on the checkpoints of 0.9 (identity version 1, which an older plan removes).
