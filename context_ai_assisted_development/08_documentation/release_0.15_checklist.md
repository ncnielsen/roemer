# Release 0.15.0: the commands, one after another

One list, in order: what is executed, what it needs, and how to see that it worked. The numbers and their places are in [`release_0.15_test_record.md`](release_0.15_test_record.md). Set the variables of step 0 again in every new terminal.
**Stop at the first line that does not give what is written behind it.** Steps 1 to 9 can be undone; from step 10 on nothing can: a published version cannot be replaced, only yanked, and a mistake after that point means 0.15.1.

Prepared on 24 December 2026, from the candidate 71238d3d (`integration/0.15-b`). Nothing has been tagged, pushed or uploaded. **Rehearsed** in copies of both repositories, with an invented record: steps 4 and 8.
Not rehearsed: everything from step 9 on; it follows what was done for 0.14.0, but for the release page on GitHub (step 11b), which 0.14.0 did not have.

Never print a token or its file. `cargo` reads its own (`~/.cargo/credentials.toml`), `twine` reads `~/.pypirc`, `gh`, `git` and `aws` use their own stored logins.

## Before the start: the Author's condition (D85)

0.15 is approved in advance and goes out without a further question **once every release test has passed on the RTX 4090 and on the RX 9070 XT.** If anything fails, it waits and the Author is told.

| | Condition | Where to look |
|---|---|---|
| a | processor suite, emulated GPU suite and the Python tests beside them (last section): 0 failed | the two suites: **met** on b13a2212 (1101 and 372 passed); the Python tests: 20 passed on 25 December with the packages built from this code. The logs on the 32-thread machine |
| b | RTX 4090: GPU suite with its ignored tests, regression tests ("golden" in the code and in the record), run files on both devices, options on the card: 0 failed | **met**, `cost_of_matter` in its one repeat (test record, section 1); `~/runs/card015_*.log` there |
| c | RTX 4090: the integration test with the three new references: 37 of 37 `ok`, which the Author has allowed (D102; step 3) | the run on `propose/references-0.15`, since 25 December, 03:18 |
| d | RX 9070 XT: **all** GPU tests passed; not a part, and none "without a result yet" | **met** on c144b06e: 377 passed, 343 in the suite and 34 by themselves (`~/.cache/roemer-release-015` on the laptop) |
| e | one run on both computers with this code against the RTX 4090 alone (file of N-r2): 0 values differ. Without it, say so in `TWO` below | the coordination file |
| f | the lists of the interface agree (step 5) | here |

**The tested commit calls itself 0.14.0.** The candidate has the old version number; this branch raises it. The number changes no result: the program writes it into outputs and checkpoints and prints it, and two computers in one run compare it. So the tests of 71238d3d count, if step 1 shows that nothing else changed.
Two consequences: a program built from the candidate refuses to work with one built from the release, so both computers need the same one; and the candidate's output files say 0.14.0.

If a fault is mended, `TESTED` is the new commit and a to e start again on it.
**Two commits, then:** the processor suite and the emulated GPU suite run on the release commit itself (`SUITE`). The candidate's processor suite had one failure: a test that did not skip itself on a computer without a card; it is repaired (2669d90d, only that test).
The suites on the cards ran on the candidate (`TESTED`). Only texts may change after `SUITE`.

## 0. Variables

```sh
export MAIN=/home/ncn/git/tensor GUIDE=/home/ncn/git/tensor-guide WWW=/home/ncn/git/NumericalSolutionWWW
export REL=$(git -C $MAIN worktree list | awk '$3=="[release/0.15.0-core]"{print $1}'); echo $REL    # the folder that has the branch checked out
export DOC=context_ai_assisted_development/08_documentation R="python3 benchmarks/tools/release_record.py"
export TESTED=71238d3d7af919552909a84e0bfa7c1ea80572e4          # the suites on the RTX 4090
export TESTED_AMD=c144b06e837b825447aece314cdd2fadc4c1a033      # the suite on the RX 9070 XT
export SUITE=b13a2212e242b573c77fa3f1717ecb560448aea1           # the two processor suites, 25 December: 1101 and 372 passed, 0 failed
export DAY=TO_FILL                  # the day of the release in December 2026, two digits
export THREADS=12                   # the two processor suites: RAYON_NUM_THREADS=12, NR_EMULATE_THREADS=12, cargo test -j 24, nice 19, on 32 threads
export HIP=7.1.52801-9999           # HIP's version on the AMD computer
export TWO="TO_FILL"                # condition e in words, e.g. "a black-hole run whose boxes move and merge (git …), 0 values differ from the RTX 4090 alone"
export LOGS=$REL/target/release-logs; mkdir -p $LOGS
```

## 1. The branch, up to date

```sh
cd $REL && git fetch origin && git status --short                # nothing
git log --oneline HEAD..origin/main                              # texts only; main is not merged into the release: step 12 joins them
git diff $TESTED HEAD -- '*.rs' '*.cu' '*.toml' '*.py' '*.sh' Cargo.lock | grep '^[-+]' | grep -v '^---\|^+++'
git diff $SUITE HEAD --stat -- '*.rs' '*.cu' '*.toml' '*.py' '*.sh' Cargo.lock            # nothing, but reference.toml after step 3
```

The command before the last is long, because two research crates and their features left the workspace. Without comments, and outside `research/`, it was read on 25 December for b13a2212: two repaired tests (`gpu/src/multi/stage.rs`, `gpu/tests/dissipation_weight_on_the_card.rs`), version numbers, the extensions and the message for old run files in `roemer/src/cli.rs` and `python/src/lib.rs`,
names in tests, a new example, new tools and judging programs. No line of `solver/src` or `gpu/src` that computes a result. The last command must show nothing but `release_0.15_fill.py`, and after step 3 `reference.toml`.

## 2. The logs

They are in `~/.cache/roemer-release-015` on the laptop, all but the integration test's second run.

```sh
A=~/.cache/roemer-release-015; N=$A/rtx4090; mkdir -p $LOGS/amd
cp $N/suite_release_0.15.0-core_cpu.log $LOGS/cpu.log; cp $N/suite_release_0.15.0-core_gpu.log $LOGS/emulated.log
cp $N/card015_golden.log $LOGS/golden.log; cp $N/card015_runfiles.log $LOGS/both.log; cp $N/card015_options.log $LOGS/options.log; cp $N/card015b_weight.log $LOGS/weight.log
cp -r $N/card015d $N/card015_gpu_part?.log $LOGS/; cp -r $A/suite_out.txt $A/left_out $LOGS/amd/
```

`card015_integration.log` is the first run, of 24 December, with the three values outside their predictions; it does not go into the record.
The GPU suite on the RTX 4090 ran in three parts, two of them stopped, and one test was repeated: step 4 names them, and `release_record.py` counts them so. No log is edited.

```sh
grep "^test result" $LOGS/{cpu,emulated,golden,both,options}.log $LOGS/card015d/*.log | grep -v " 0 failed"      # two lines: the first runs of cost_of_matter and of the dissipation's weight
cat $LOGS/amd/suite_out.txt $LOGS/amd/left_out/*.log | awk '/^test result/ {p += $4; f += $6} END {print p, f}'      # 377 0
```

## 3. The integration test: three references are new

**The Author has allowed this step (D102, 25 December), if the integration test passes with the new references.** On 24 December `r1` E_rad and J_z_rad and `headon` E_rad_r10 lay outside their predictions. D100 allowed the recording if the run with the metric on r = 10 explained `headon`. That check, fixed beforehand, missed (2.45 %, 1 % allowed).
A blind check with another collision then confirmed the cause (0.83 %, 1 % allowed); `r1` is explained within 0.2 %, not blind (test record, section 2).

- **A quantity fails:** record nothing. The release waits; steps 4 to the end are not begun, and the Author is told.
- **It passes:** the new references are those of `propose/references-0.15` (666e3fc9, on top of c2fc58e5; `reference.toml` without the keys `expected_0_15`). The integration test has run on that commit, so its log names it: join the branch, do not copy the change.

```sh
cd $REL && git diff c2fc58e5 origin/propose/references-0.15 --stat     # reference.toml, nothing else
git merge --no-ff origin/propose/references-0.15 -m "Release integration test: three references of 0.15, allowed by the Author"
git merge --no-ff origin/diag/head-on-energy-0.15                      # the folders headon_energy and r1_energy, which the changelog names; read its diff first
# the run's log, 37 of 37 ok and exit status 0, as benchmarks/regression/logs/release_0.15.0.log
CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= cargo test --release -p roemer --test release_regression -j 4     # 0 failed: the file is read
git add benchmarks/regression && git commit -m "Release integration test: the log of 0.15"
```

## 4. The record and the numbers *(rehearsed)*

```sh
cd $REL; CPU='AMD Ryzen 9 7950X3D'; CARD='NVIDIA GeForce RTX 4090'; G="cargo test --release -p numerical-relativity-gpu"
$R add 0.15.0 --name "Processor suite" --command "cargo test --release --workspace --exclude numerical-relativity-python" --processor "$CPU" --threads $THREADS --commit $SUITE --log $LOGS/cpu.log
$R add 0.15.0 --name "GPU suite, emulated" --command "$G --features emulate" --processor "$CPU" --threads $THREADS --commit $SUITE --log $LOGS/emulated.log
$R add 0.15.0 --name "GPU suite on the card" --command "$G --lib -- --include-ignored --test-threads 1" --card "$CARD" --commit $TESTED --log $LOGS/card015d/*.four.log $LOGS/card015d/*.alone.log \
    --stopped $LOGS/card015_gpu_part1.log "It went on with a larger cache for compiled programs" --stopped $LOGS/card015_gpu_part2.log "The rest ran four tests at a time" \
    --repeat multi::star::tests::cost::cost_of_matter $LOGS/card015d/cost_repeat.log "It measures speed and missed one criterion while our own processor suite overloaded the processor; the rule for one repeat on a quiet computer was written down before it" \
    --note "Run in three parts; in the third 146 tests ran four at a time and 43 by themselves, and the time is the sum over its tests. For five minutes another run was on the card beside one test, which passed."
$R add 0.15.0 --name "Golden runs on the card" --command "$G --test golden_gpu -- --test-threads 1" --card "$CARD" --commit $TESTED --log $LOGS/golden.log
$R add 0.15.0 --name "Run files on both devices" --command "$G --test run_files_on_both_devices -- --test-threads 1" --card "$CARD" --commit $TESTED --log $LOGS/both.log
OPT=(); for x in adaptive boson_star chains cosmology hole hole_with_the_metrics_gamma hole_with_the_shift_weight star_magnetised star_mc star_minmod; do
    OPT+=(--repeat "$x in tests/dissipation_weight_on_the_card.rs" $LOGS/weight.log "The test did not skip its part for two cards on a computer with one; the test was repaired (068228bf, the test file only) and run again"); done
$R add 0.15.0 --name "Options on the card" --command "$G --test algebraic_on_the_card --test chi_floor_on_the_card --test dissipation_weight_on_the_card -- --test-threads 1" --card "$CARD" --commit $TESTED --log $LOGS/options.log "${OPT[@]}"
$R add 0.15.0 --name "Release integration test" --command "benchmarks/regression/run.sh" --log benchmarks/regression/logs/release_0.15.0.log
$R add 0.15.0 --name "GPU suite on an AMD card" --command "$G -- --test-threads 1, then each ignored test by itself" --card "AMD Radeon RX 9070 XT" --commit $TESTED_AMD --log $LOGS/amd/suite_out.txt $LOGS/amd/left_out/*.log \
    --note "The 34 tests counted as ignored in the suite ran afterwards, one by one, and are among the 377 passed."
$R released 0.15.0 2026-12-$DAY
$R show 0.15.0 | head -12                                        # every suite "passed"; 37 quantities
```

The GPU suite's own lines above were tried on 25 December with the real logs: 265 passed, 0 failed, verdict "passed", and the note tells of the repeat and of the two stopped parts. Without `--repeat` the same logs give "failed". All suites of the RTX 4090 and the two processor suites were tried so on the same day: "Golden runs" 23, "Run files" 6, "Options" 32 passed, ten of them in the repeat, which the note tells.

If tests were left out of a suite (the measuring programs among the ignored ones), write the command as it was run.

The numbers, read from the record, into the changelog, `CITATION.cff` and the guide. The script writes nothing if a suite is missing or has failed, or a mark would be left:

```sh
python3 $DOC/release_0.15_fill.py texts --day $DAY --hip $HIP --two-computers "$TWO"
git diff CHANGELOG.md CITATION.cff docs                          # read it: every number against the logs
git grep -nE "TO FILL|20[0-9]{2}-[0-9]{2}-XX" -- . ':!context_ai_assisted_development'      # nothing
```

By hand: the table of `release_0.15_test_record.md`; `code` and `as_of` in `scaling_matrix.json` (`release/0.15.0` and the day).

```sh
mdbook build -d "$PWD/target/guide" docs/guide                   # no warnings
git add -A benchmarks CHANGELOG.md CITATION.cff docs context_ai_assisted_development && git status --short
git commit -m "Release 0.15.0: date, test record, results on both cards"
```

## 5. The last tests on the laptop

```sh
cd $REL; export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= TMPDIR=$REL/target/tmp; mkdir -p $TMPDIR
cargo build --release --locked --workspace --all-targets -j4     # no warnings from our crates
cargo test --workspace --release --doc -j4                       # 0 failed
python3 tools/stable-interface/inventory.py --check --rust       # exit 0: no line went or changed
```

## 6. The Python packages, built and tested

Needs the environment `/home/ncn/rel010venv` (maturin, build, twine). The wheel is linked with `zig` against an older C library: linked against the laptop's own it would need 2.35 (`hypot`, see the test record, section 1). Nothing is installed in the system.

```sh
cd $REL; V=/home/ncn/rel010venv; Z=~/.cache/roemer-wheel; export PATH=$V/bin:$PATH TMPDIR=$REL/target/tmp; mkdir -p $TMPDIR
rm -rf target/wheels015 target/rel015 $Z
python3 -m venv --without-pip $Z/venv
/usr/bin/python3 -m pip --python $Z/venv/bin/python install maturin==1.17.0 ziglang==0.17.1 auditwheel==6.8.2
(cd python && maturin sdist --out ../target/wheels015)
(cd python && PATH=$Z/venv/bin:$PATH CARGO_TARGET_DIR=$Z/target ZIG_GLOBAL_CACHE_DIR=$Z/zig XDG_CACHE_HOME=$Z/xdg maturin build --release --zig --compatibility manylinux_2_28 --out ../target/wheels015)
python -m build --no-isolation --outdir target/wheels015 packaging/pypi-roemer; rm -rf packaging/pypi-roemer/*.egg-info
ls target/wheels015                                              # 2 wheels, 2 sdists, all 0.15.0; the wheel's tag: manylinux_2_28
$Z/venv/bin/auditwheel show target/wheels015/numerical_relativity-*.whl      # consistent with manylinux_2_28_x86_64
twine check target/wheels015/*                                   # PASSED, four times
python3 -m venv --without-pip target/rel015
/usr/bin/python3 -m pip --python target/rel015/bin/python install numpy pytest
/usr/bin/python3 -m pip --python target/rel015/bin/python install target/wheels015/numerical_relativity-0.15.0-*.whl
/usr/bin/python3 -m pip --python target/rel015/bin/python install --no-index --no-deps target/wheels015/roemer-0.15.0-py3-none-any.whl
cargo build --release -p roemer                                  # one test compares with this program and skips itself without it
target/rel015/bin/python -m pytest python/tests 2>&1 | tee $LOGS/python.log      # 0 failed
$R add 0.15.0 --name "Python packages" --command "python -m pytest python/tests" --processor "Intel Core i7-1185G7" --threads 4 --commit $(git rev-parse HEAD) --log $LOGS/python.log
$R check 0.15.0                                                  # complete, and every suite passed
git add benchmarks/release_records && git commit -m "Release 0.15.0: the Python packages in the test record" && git status --short    # nothing
```

## 7. The crates, without uploading

```sh
cd $REL && cargo publish --dry-run --target-dir target/dry-$(git rev-parse --short HEAD) -p numerical-relativity -p numerical-relativity-gpu \
    -p numerical-relativity-cluster -p roemer       # four times "aborting upload due to dry run"
rm -rf target/dry-*
```

The folder must be new for each commit. Cargo keeps the unpacked 0.15.0 of an earlier dry run in `~/.cargo/registry/src` and compiles the next crate against that old copy (three false errors at 0.14.0). The real upload is not touched by it.

## 8. The website, prepared *(rehearsed)*

Needs the draft `site_015.md`, kept outside this repository; copy the newest to `$LOGS/site/`. On 25 December all its 171 edits found their places in the site at ff50213.
**First by hand in the draft:** Edit 114 (`TO FILL-8`: is the paragraph on moving excision still true, and does the Author agree to it?), Edits 28 and 30 (CHECK: the version of two older times), Edits 82, 108 and 109 (the magnetised star, if its new check has been judged).

```sh
cd $WWW && git status --short && git branch --show-current       # nothing; main
git log --oneline ff50213..HEAD                                  # nothing; else an edit may not find its place, and the script then writes nothing
python3 $REL/$DOC/release_0.15_fill.py site $LOGS/site/site_015.md $WWW --day $DAY --two-computers "$TWO" --notes $LOGS/release_notes.md
CODE_REPO=$REL GUIDE_REPO=$REL ./deploy.sh --dry-run             # "0 problems", no place waits for a value, "dry run: nothing uploaded"
```

The preview takes version, record, changelog and test counts from `$REL`; only the numbers of commits and releases come from main, and are right after step 12.
Look at `index.html`, `verification.html`, `verification/releases/0.15.0.html`, `verification/waves.html`, `scalability/multi-gpu.html` and `docs/validation.html` in a browser. Do not commit yet: step 12 builds the pages again.

## 9. STOP: may it be published?

- [ ] Conditions a to f hold, on both cards (D85).
- [ ] `$R check 0.15.0` says "complete, and every suite passed", with nine suites in the record.
- [ ] Step 4's search for marks printed nothing, and step 8 ended with "0 problems" and nothing waiting.

**If one of them does not hold, nothing below is done, and the Author is told.**

## 10. The tag

```sh
cd $REL && git status --short                                    # nothing
git push origin release/0.15.0-core
git tag -a v0.15.0 -m "Roemer 0.15.0: one black-hole run on two computers, and repairs"
git push origin v0.15.0                                          # starts the automatic checks (0.14.0: 26 minutes)
```

## 11. Publish, in this order

**a. The crates and the Python packages.** Each crate needs the ones before it on the index; `cargo` waits for that itself. If a line fails, stop, mend, and go on from that line.

```sh
cd $REL
cargo publish -p numerical-relativity
cargo publish -p numerical-relativity-gpu
cargo publish -p numerical-relativity-cluster
cargo publish -p roemer
twine upload target/wheels015/numerical_relativity-0.15.0*       # before roemer, which requires this version
twine upload target/wheels015/roemer-0.15.0*
```

**b. The release page on GitHub.** New: 0.14.0 and every version before it have a tag only (`gh release list` was empty on 24 December). The text is the draft's part "Release notes", written by step 8.

```sh
cat $LOGS/release_notes.md                                       # read it once more
gh release create v0.15.0 --verify-tag --title "Roemer 0.15.0: one black-hole run on two computers, and repairs" --notes-file $LOGS/release_notes.md
gh release view v0.15.0 | head -5                                # the title, not a draft
```

## 12. Main, the guide, the website, in this order

The site reads the changelog, the record and the scaling matrix from main, and refuses a guide older than main's latest tag.

```sh
cd $MAIN && git status --short && git branch --show-current      # nothing; main
git pull --ff-only origin main && git merge --no-ff prepare/main-0.15 -m "Merge the prepared join of main and 0.15"    # the five conflicts are solved there
git merge --no-ff release/0.15.0-core -m "Merge release/0.15.0-core: Roemer 0.15.0"
git diff --stat v0.15.0 HEAD -- . ":!$DOC"                       # nothing: outside this folder main is the release
git push origin main
git describe --tags --abbrev=0 --match 'v*' main                 # v0.15.0
git log --oneline v0.15.0..guide-release                         # texts for 0.14 whose content is in the release's guide
git -C $GUIDE status --short                                     # nothing
git -C $GUIDE merge --no-ff -s ours v0.15.0 -m "The guide of 0.15.0" && git -C $GUIDE read-tree -u --reset v0.15.0 && git -C $GUIDE commit --amend --no-edit
git -C $GUIDE diff --stat v0.15.0                                # nothing: the guide is the tag's
git push origin guide-release
cd $WWW && ./deploy.sh --dry-run                                 # now from main and the guide's worktree: "0 problems", nothing waits
git add -A && git status --short | head && git commit -m "Release 0.15.0"
./deploy.sh                                                      # uploads
git push origin main
```

## 13. After it

```sh
for c in numerical-relativity numerical-relativity-gpu numerical-relativity-cluster roemer; do cargo search $c --limit 1; done    # 0.15.0, four times
gh run list --limit 3                                            # the tag's run: green, Clippy and Interface too
mkdir -p $REL/target/after && cd $REL/target/after && export TMPDIR=$REL/target/tmp
cargo install roemer --version 0.15.0 --root . && bin/roemer --version && bin/roemer extensions
python3 -m venv --without-pip venv && /usr/bin/python3 -m pip --python venv/bin/python install roemer==0.15.0 && venv/bin/python -c "import roemer; print(roemer.version())"
for p in "" verification.html verification/release-test.html verification/releases/0.15.0.html docs/validation.html; do curl -s https://numericalsolution.com/$p | grep -c "0\.15"; done    # never 0
```

By hand:
- the README's `first.toml`: `roemer check` and `roemer run`; an unknown option is an error; `roemer waves` on an output of 0.14 says that it corrects Ψ₄;
- docs.rs has built all four crates;
- **the live Verification pages (D51):** version and date, the record's page with nine suites, the counts (29 comparisons with papers: 9 passed, 16 failed, 4 in progress; 50 exact solutions: 47 passed, 3 failed; 2 comparisons with other codes: 1 passed, 1 failed; 30 regression tests; 111 in all; unless a new check was judged), no "not yet in the release" left for what is now in it, the statuses, the links;
- on main: `HANDOVER.md`, `roadmap_progress.md`, `plan_verification_100.md`, the plan by version; the changelog has an empty `[Unreleased]` already;
- both computers get the published program before the next run on two.

## For every version

**The Python package is imported and its tests run together with the processor suite,** on the same commit, not only at the end when the packages are built. On 24 December 2026 the package of 0.15 could not even be imported, and the processor suite, which leaves the Python crate out, was green.

```sh
V=/home/ncn/rel010venv; rm -rf target/pysuite                    # an environment with maturin
(cd python && $V/bin/maturin build --release --out ../target/pysuite)
python3 -m venv --without-pip target/pysuite/venv
/usr/bin/python3 -m pip --python target/pysuite/venv/bin/python install numpy pytest target/pysuite/numerical_relativity-*.whl
target/pysuite/venv/bin/python -c "import numerical_relativity as nr; print(nr.version())"      # the version
cargo build --release -p roemer          # without it one test skips itself
CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= target/pysuite/venv/bin/python -m pytest python/tests      # 0 failed
```

A failure here counts like one in the processor suite: it is mended, and both run again. The packages that are uploaded are tested once more in step 6; that run goes into the record.

**The emulated GPU tests once with an address checker in the kernels** (D85), on the release commit, before the tests on the cards. It names every read or write outside a buffer, which a comparison of results does not see.

```sh
tools/memory-check.sh FOLDER COMMIT          # a new folder; JOBS, THREADS, BUILD_JOBS: see the head of the script
$R add VERSION --name "GPU suite, emulated, with the address checker" --command "tools/memory-check.sh" --processor "$CPU" --threads N --commit COMMIT --log FOLDER/summary.log
```

Exit code 0 and "0 failed, 0 reports". Exit code 2 means that nothing was checked. For 0.15 the check was made on 24 December by the script this one was made from, on 25378b9a with the repair of 0c467cbc: 363 passed, 0 failed. **It has not run on the release commit;** the kernels' code has changed a little since (`gpu/src/mhd.cu` and the blocks).
Running it once more on `SUITE` beside the other tests would close that; D85 does not ask for it by name.
