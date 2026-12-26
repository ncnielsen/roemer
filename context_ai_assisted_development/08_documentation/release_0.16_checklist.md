# Release 0.16.0: the commands, one after another

One list, in order: what is executed, what it needs, and how to see that it worked. The numbers and their places are in [`release_0.16_test_record.md`](release_0.16_test_record.md). Set the variables of step 0 again in every new terminal.
**Stop at the first line that does not give what is written behind it.** Steps 1 to 9 can be undone; from step 10 on nothing can: a published version cannot be replaced, only yanked, and a mistake after that point means 0.16.1.

Prepared on 26 December 2026 on `release/0.16.0-core`, made from main (ffcb6435). Nothing has been tagged, pushed or uploaded, and no step below has been rehearsed for 0.16; the commands are those that published 0.15.0, with today's folders.
Never print a token or its file.

## Before the start: what must hold

It goes out on the day the tests have passed (D79). If anything fails, it waits and the Author is told.

| | Condition | Where to look |
|---|---|---|
| a | processor suite, emulated GPU suite and the Python tests beside them (last section): 0 failed, on the release commit | `~/runs/suite_release_0.16.0-core.status` on the 32-thread machine |
| b | RTX 4090: every part of [`card016.sh`](card016.sh) ends with "exit 0", the long tests of the processor included | `~/runs/card016/status` |
| c | the integration test: every quantity `ok` with the references of D128 | `~/runs/card016/integration.log` |
| d | one run on both computers: not possible without the AMD computer. The texts say so (step 4) | – |
| e | the lists of the interface agree (step 5) | here |
| f | the address checker on the kernels: 0 reports (last section). 21 kernel files have changed since 0.15.0 | the checker's `summary.log` |

**Decisions that this release rests on** ([distribution_plan.md](distribution_plan.md)):

| | |
|---|---|
| D110, D111, D113, D114 | new references for the repaired path of the holes; 48 rings for `waves` and `psi4`, for `cce_worldtube` and for `adm` |
| D120 | the regression test `bssn` starts from the spectral solver and has its new digest |
| D123 | the design of run-file format 4 is accepted; **it is not in 0.16**, it is built in 0.17 |
| D124 | 0.16 does not wait for the AMD card. Release notes, guide and website say that the tests on that card are those of 0.15; they follow at once when the card is free, and a fault found then is told and repaired in 0.16.1 |
| D125, D126 | the more accurate gravity in stars comes in 0.17; four cells at the faces are dropped |
| D127 | both nucleons slow the neutrinos' beta processes: in 0.17. In 0.16 a known limitation |
| D128 | twelve new reference values of the integration test, stored in `reference.toml` (run of 2b363c1f) |
| D129 | new records for the repaired start data: nine golden runs, 42 states of neutron stars, the digests of resumed runs. They come with the branch `diag/first-step-spike-0.16` |

## 0. Variables

```sh
export MAIN=/home/ncn/git/tensor.new GUIDE=/home/ncn/git/tensor-guide.new WWW=/home/ncn/git/live/NumericalSolutionWWW      # never /home/ncn/git/tensor: that is the old history
export REL=$(git -C $MAIN worktree list | awk '$3=="[release/0.16.0-core]"{print $1}'); echo $REL    # the folder that has the branch checked out
export DOC=context_ai_assisted_development/08_documentation R="python3 benchmarks/tools/release_record.py"
export SUITE=TO_FILL                # the commit of all suites, in full
export DAY=TO_FILL                  # the day of the release, YYYY-MM-DD
export THREADS=12                   # the two processor suites: RAYON_NUM_THREADS=12, NR_EMULATE_THREADS=12, cargo test -j 24, nice 19, on 32 threads
export LOGS=$REL/target/release-logs; mkdir -p $LOGS
```

## 1. The branch, complete; then the tests

```sh
cd $REL && git status --short && git fetch origin                # nothing
git merge --no-ff origin/diag/first-step-spike-0.16              # brings its own changelog entry and the records of D129
git merge --no-ff origin/main                                    # what main has got since
grep -c "^## \[Unreleased\]" CHANGELOG.md                        # 1
```

- Conflicts are most likely in `CHANGELOG.md` and `docs/guide/src/validation.md`. A branch made from main has version 0.15.0: afterwards `git grep -n 'version = "0.15.0"' -- '*.toml' Cargo.lock` must print nothing.
- Read the changelog once more against the merges after ffcb6435.
- **Date:** the heading `## [Unreleased]` stays until step 4; below it goes `## [0.16.0] — $DAY`.

Then push the branch, and on the 32-thread machine:

```sh
git push origin release/0.16.0-core
ssh gpu 'mkdir -p ~/runs' && scp $DOC/card016.sh gpu:runs/       # the script, from this folder
ssh gpu "nohup ~/runs/card016.sh $SUITE list > ~/runs/card016.lists 2>&1"        # builds; then read the lists: what runs at the same time, alone, and last
ssh gpu "nohup ~/runs/card016.sh $SUITE > ~/runs/card016.out 2>&1 &"             # everything; ~/runs/card016/status tells how far it is
ssh gpu 'nohup ~/runs/suite.sh release/0.16.0-core > /dev/null 2>&1 &'           # the two processor suites
```

The suites load the processor. The parts `timed` and `cost` of `card016.sh` wait for a load below 6, up to three hours; the suites and the address checker must have ended by then, or run after it. `cost_of_matter` missed its criterion under load in 0.15.
**If a fault is mended, `SUITE` is the new commit, and everything that ran on the old one runs again,** unless only texts changed.

## 2. The logs

```sh
rsync -a --exclude target --exclude target_emulated --exclude src gpu:runs/card016 $LOGS/
scp gpu:runs/suite_release_0.16.0-core_cpu.log $LOGS/cpu.log; scp gpu:runs/suite_release_0.16.0-core_gpu.log $LOGS/emulated.log
cat $LOGS/card016/status                                         # every part "exit 0"
grep "^test result" $LOGS/{cpu,emulated}.log $LOGS/card016/{new,golden,options,runfiles,integration}.log $LOGS/card016/{four,timed,cost}/*.log | grep -v " 0 failed"      # nothing, or only tests that passed when repeated
cat $LOGS/card016/again.list                                     # the tests that needed a repeat: each is named in step 4, with the reason
git diff $SUITE HEAD --stat -- '*.rs' '*.cu' '*.toml' '*.py' '*.sh' Cargo.lock      # nothing
```

## 3. The integration test

The references are those of D128 and are in the branch. **If a quantity fails, record nothing:** the release waits, and the Author is told. One reason is possible and must be looked at first: the repaired start data (D129) came after the run that gave the references.

```sh
scp "gpu:runs/card016/src/benchmarks/regression/logs/*_${SUITE:0:8}.log" benchmarks/regression/logs/release_0.16.0.log
tail -1 benchmarks/regression/logs/release_0.16.0.log            # "# exit status 0"
git add benchmarks/regression && git commit -m "Release integration test: the log of 0.16"
```

## 4. The record and the numbers

```sh
cd $REL; CPU='AMD Ryzen 9 7950X3D'; CARD='NVIDIA GeForce RTX 4090'; G="cargo test --release -p numerical-relativity-gpu"; L=$LOGS/card016
$R add 0.16.0 --name "Processor suite" --command "cargo test --release --workspace --exclude numerical-relativity-python" --processor "$CPU" --threads $THREADS --commit $SUITE --log $LOGS/cpu.log
$R add 0.16.0 --name "GPU suite, emulated" --command "$G --features emulate" --processor "$CPU" --threads $THREADS --commit $SUITE --log $LOGS/emulated.log
$R add 0.16.0 --name "GPU suite on the card" --command "$G --lib -- --include-ignored --test-threads 1" --card "$CARD" --commit $SUITE --log $L/four/*.log $L/timed/*.log $L/cost/*.log \
    --note "Each test in its own process: most of them four at a time, those that measure a time by themselves; the time is the sum over the tests."
#   for each test of again.list, and for cost_of_matter if it needed its repeat:  --repeat TEST LOG "why it failed at first"
$R add 0.16.0 --name "Golden runs on the card" --command "$G --test golden_gpu -- --test-threads 1" --card "$CARD" --commit $SUITE --log $L/golden.log
$R add 0.16.0 --name "Run files on both devices" --command "$G --test run_files_on_both_devices -- --test-threads 1" --card "$CARD" --commit $SUITE --log $L/runfiles.log
$R add 0.16.0 --name "Options on the card" --command "$G --test '*_on_the_card' -- --test-threads 1" --card "$CARD" --commit $SUITE --log $L/new.log $L/options.log
$R add 0.16.0 --name "Release integration test" --command "benchmarks/regression/run.sh" --log benchmarks/regression/logs/release_0.16.0.log
$R released 0.16.0 $DAY
$R show 0.16.0 | head -12                                        # every suite "passed"
```

There is no suite "GPU suite on an AMD card" in this record (D124); `check` does not ask for it. When it has run after the release it is added.
`release_0.15_fill.py` is for 0.15 only. In 0.16 three places are filled by hand:

1. `CHANGELOG.md`: a new line `## [0.16.0] — $DAY` below `## [Unreleased]`, with an empty line between them;
2. `CHANGELOG.md`, the last known limitation ("What ran on a real card with this version"): the numbers from the record;
3. `CITATION.cff`: `date-released`.

```sh
git grep -nE "TO FILL|20[0-9]{2}-[0-9]{2}-XX" -- . ':!context_ai_assisted_development'      # nothing
mdbook build -d "$PWD/target/guide" docs/guide                   # no warnings
```

Then the table of `release_0.16_test_record.md`; `code` and `as_of` in `scaling_matrix.json`, and there what ran on four A100 cards.

```sh
git add -A benchmarks CHANGELOG.md CITATION.cff docs context_ai_assisted_development && git status --short
git commit -m "Release 0.16.0: date, test record"
```

## 5. The last tests on the laptop

```sh
cd $REL; export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= TMPDIR=$REL/target/tmp; mkdir -p $TMPDIR
cargo build --release --locked --workspace --all-targets -j4     # no warnings from our crates
cargo test --workspace --release --doc -j4                       # 0 failed
python3 tools/stable-interface/inventory.py --check --rust       # exit 0: no line went or changed
```

## 6. The Python packages, built and tested

As in 0.15 the wheel is linked with `zig` against an older C library.

```sh
cd $REL; V=/home/ncn/rel010venv; Z=~/.cache/roemer-wheel; export PATH=$V/bin:$PATH TMPDIR=$REL/target/tmp; mkdir -p $TMPDIR
rm -rf target/wheels016 target/rel016 $Z
python3 -m venv --without-pip $Z/venv
/usr/bin/python3 -m pip --python $Z/venv/bin/python install maturin==1.17.0 ziglang==0.17.1 auditwheel==6.8.2
(cd python && maturin sdist --out ../target/wheels016)
(cd python && PATH=$Z/venv/bin:$PATH CARGO_TARGET_DIR=$Z/target ZIG_GLOBAL_CACHE_DIR=$Z/zig XDG_CACHE_HOME=$Z/xdg maturin build --release --zig --compatibility manylinux_2_28 --out ../target/wheels016)
python -m build --no-isolation --outdir target/wheels016 packaging/pypi-roemer; rm -rf packaging/pypi-roemer/*.egg-info
ls target/wheels016                                              # 2 wheels, 2 sdists, all 0.16.0; the wheel's tag: manylinux_2_28
$Z/venv/bin/auditwheel show target/wheels016/numerical_relativity-*.whl      # consistent with manylinux_2_28_x86_64
twine check target/wheels016/*                                   # PASSED, four times
python3 -m venv --without-pip target/rel016
/usr/bin/python3 -m pip --python target/rel016/bin/python install numpy pytest
/usr/bin/python3 -m pip --python target/rel016/bin/python install target/wheels016/numerical_relativity-0.16.0-*.whl
/usr/bin/python3 -m pip --python target/rel016/bin/python install --no-index --no-deps target/wheels016/roemer-0.16.0-py3-none-any.whl
cargo build --release -p roemer                                  # one test compares with this program and skips itself without it
target/rel016/bin/python -m pytest python/tests 2>&1 | tee $LOGS/python.log      # 0 failed
$R add 0.16.0 --name "Python packages" --command "python -m pytest python/tests" --processor "Intel Core i7-1185G7" --threads 4 --commit $(git rev-parse HEAD) --log $LOGS/python.log
$R check 0.16.0                                                  # complete, and every suite passed
git add benchmarks/release_records && git commit -m "Release 0.16.0: the Python packages in the test record" && git status --short    # nothing
```

## 7. The crates, without uploading

```sh
cd $REL && cargo publish --dry-run --target-dir target/dry-$(git rev-parse --short HEAD) -p numerical-relativity -p numerical-relativity-gpu \
    -p numerical-relativity-cluster -p roemer       # four times "aborting upload due to dry run"
rm -rf target/dry-*
```

The folder must be new for each commit: cargo keeps the unpacked crates of an earlier dry run and compiles against them.

## 8. The website, prepared

```sh
cd $WWW && git status --short && git branch --show-current       # nothing; main
CODE_REPO=$REL GUIDE_REPO=$REL ./deploy.sh --dry-run </dev/null  # "0 problems", "dry run: nothing uploaded"
```

By hand in the site's texts and `data/`: the release and its news (from [release_0.16_notes.md](release_0.16_notes.md)); the numbers of tests on the RTX 4090 and of the regression tests; the line of the AMD card stays at 0.15 with its number and says so (D124); places that call something of 0.16 "in the development version" or "not yet in the release"; `data/roadmap.json` and `data/capabilities.json` ("Direct copies between cards (0.16)").
Look at `index.html`, `verification.html`, `verification/releases/0.16.0.html`, `verification/open-problems.html`, `scalability/multi-gpu.html` and `docs/validation.html` in a browser. Do not commit yet: step 12 builds the pages again.

## 9. STOP: may it be published?

- [ ] Conditions a, b, c, e and f hold; d is told in the texts.
- [ ] `$R check 0.16.0` says "complete, and every suite passed".
- [ ] Step 4's search for open places printed nothing, and step 8 ended with "0 problems" and nothing waiting.
- [ ] `git diff v0.15.0 HEAD` names nobody who wrote to us privately, and nothing that belongs in the private repository.

**If one of them does not hold, nothing below is done, and the Author is told.**

## 10. The tag

```sh
cd $REL && git status --short                                    # nothing
export TITLE="Roemer 0.16.0: repairs of silent faults, waves read on enough points"      # the draft's title
git push origin release/0.16.0-core
git tag -a v0.16.0 -m "$TITLE"
git push origin v0.16.0                                          # starts the automatic checks
```

## 11. Publish, in this order

**a. The crates and the Python packages.** If a line fails, stop, mend, and go on from that line. The two Python packages have two different logins.

```sh
cd $REL
cargo publish -p numerical-relativity
cargo publish -p numerical-relativity-gpu
cargo publish -p numerical-relativity-cluster
cargo publish -p roemer
twine upload --non-interactive target/wheels016/numerical_relativity-0.16.0*       # before roemer, which requires this version; ~/.pypirc
TWINE_USERNAME=__token__ TWINE_PASSWORD="$(cat ~/.pypi-roemer-token)" twine upload --non-interactive target/wheels016/roemer-0.16.0* 2>&1 | grep -v pypi-     # its own token, never shown
```

**b. The release page on GitHub.**

```sh
gh release create v0.16.0 --verify-tag --title "$TITLE" --notes-file $LOGS/release_notes.md      # release_0.16_notes.md without its first paragraph; read it once more
gh release view v0.16.0 | head -5                                # the title, not a draft
```

## 12. Main, the guide, the website, in this order

The site reads the changelog, the record and the scaling matrix from main, and refuses a guide older than main's latest tag.

```sh
cd $MAIN && git status --short && git branch --show-current      # nothing; main
git pull --ff-only origin main && git merge --no-ff release/0.16.0-core -m "Merge release/0.16.0-core: Roemer 0.16.0"
git diff --stat v0.16.0 HEAD -- . ":!$DOC"                       # nothing: outside this folder main is the release
git push origin main
git describe --tags --abbrev=0 --match 'v*' main                 # v0.16.0
git log --oneline v0.16.0..guide-release                         # texts that are only on the guide's branch: is their content in the release's guide?
git -C $GUIDE status --short                                     # nothing
git -C $GUIDE merge --no-ff -s ours v0.16.0 -m "The guide of 0.16.0" && git -C $GUIDE read-tree -u --reset v0.16.0 && git -C $GUIDE commit --amend --no-edit
git -C $GUIDE diff --stat v0.16.0                                # nothing: the guide is the tag's
git push origin guide-release
cd $WWW && ./deploy.sh --dry-run </dev/null                      # now from main and the guide's worktree: "0 problems", nothing waits
git add -A && git status --short | head && git commit -m "Release 0.16.0"
./deploy.sh </dev/null                                           # uploads
git push origin main
```

## 13. After it

```sh
for c in numerical-relativity numerical-relativity-gpu numerical-relativity-cluster roemer; do cargo search $c --limit 1; done    # 0.16.0, four times
gh run list --limit 3                                            # the tag's run: green
mkdir -p $REL/target/after && cd $REL/target/after && export TMPDIR=$REL/target/tmp
cargo install roemer --version 0.16.0 --root . && bin/roemer --version && bin/roemer extensions
python3 -m venv --without-pip venv && /usr/bin/python3 -m pip --python venv/bin/python install roemer==0.16.0 && venv/bin/python -c "import roemer; print(roemer.version())"
for p in "" verification.html verification/release-test.html verification/releases/0.16.0.html docs/validation.html; do curl -s https://numericalsolution.com/$p | grep -c "0\.16"; done    # never 0
```

By hand:
- the README's `first.toml`: `roemer check` and `roemer run`; a run of 0.15 with waves resumed with 0.16 says in its log that it keeps its number of rings;
- docs.rs has built all four crates;
- **the live Verification pages (D51):** version and date, the record's page, the counts, nothing left that says "not yet in the release" about what is in it, the statuses, the links;
- on main: `HANDOVER.md`, `roadmap_progress.md`, the plan by version;
- **the AMD card (D124):** as soon as it is free, all GPU tests on v0.16.0; the result goes into the record, the guide and the website.

## For every version

**The Python package is imported and its tests run together with the processor suite,** on the same commit: commands in [release_0.15_checklist.md](release_0.15_checklist.md), last section.

**The emulated GPU tests once with an address checker in the kernels,** on the release commit (7066 s with four at a time for 0.15):

```sh
tools/memory-check.sh FOLDER $SUITE          # a new folder; JOBS, THREADS, BUILD_JOBS: see the head of the script
$R add 0.16.0 --name "GPU suite, emulated, with the address checker" --command "tools/memory-check.sh" --processor "$CPU" --threads N --commit $SUITE --log FOLDER/summary.log
```

Exit code 0 and "0 failed, 0 reports". Exit code 2 means that nothing was checked.
