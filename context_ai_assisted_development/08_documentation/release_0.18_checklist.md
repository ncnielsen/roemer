# Release 0.18.0: the commands, one after another

One list, in order: what is executed, what it needs, and how to see that it worked. Set the variables of step 0 again in every new terminal.
**Stop at the first line that does not give what is written behind it.** Steps 1 to 9 can be undone; from step 10 on nothing can: a published version cannot be replaced, only yanked, and a mistake after that point means 0.17.1.

Prepared on 30 December 2026 on `release/0.18.0-core`, made from `try/step7-0.18` (08827da3). Nothing has been tagged or uploaded, and no step from 2 on has been rehearsed for 0.18; the commands are those that published 0.17.0.
Never print a token or its file.

## Before the start: what must hold

It goes out as soon as the tests have passed, at any hour, without asking again (D152). If anything fails, it waits and the Author is told. A stored reference value that would change needs the Author's yes.

| | Condition | Where to look |
|---|---|---|
| a | processor suite, emulated GPU suite and the Python tests beside them (last section): 0 failed, on the release commit | `~/runs/suite_release_0.18.0-core.status` on the 32-thread machine |
| b | RTX 4090: every part of [`card0180.sh`](card0180.sh) but `long` ends with "exit 0". `sets` is not a condition | `~/runs/card0180/status` |
| c | the integration test: every quantity `ok` with the stored references | `~/runs/card0180/integration.log` |
| d | the GPU suite on the RX 9070 XT (e7c50726), and stars, a universe and CCZ4 with `kappa3` on both computers: before 2 January, when that computer leaves. The changelog, the guide and the website say what has only run in emulation | `~/roemer018/day.log` there |
| e | the lists of the interface agree (step 5) | here |
| f | the address checker on the kernels: 0 reports (last section). on the laptop since 30 December, 07:25 | the checker's `summary.log` |
| g | less card memory for stars: criterion K7 missed in one of seven cases (1.0308, 1.03 allowed), told in the record (D157); A3, the uneven work inside a star, stays out | done |
| h | the saved speeds of the RTX 4090 are the new ones: **in d716b43e**; the planner's timing test passes in part `timed` | `~/runs/card0180/timed.results` |

**Decisions that this release rests on** ([distribution_plan.md](distribution_plan.md)):

| | |
|---|---|
| D125, D140 | the fourth-order metric in the fluid's cells: an option, off unless asked |
| D149 | the leakage's diffusion formula stays as it is |
| D156, D158 | an independent review of the guide and the website, High findings corrected; how public texts are written |
| D152, D157 | published as soon as the tests pass; decisions by the rules in force, told afterwards; rentals are asked for |
| D160, D162 | merging neutron stars and twelve small checks: 0.19 |

## 0. Variables

```sh
export MAIN=/home/ncn/git/tensor.new GUIDE=/home/ncn/git/tensor-guide.new WWW=/home/ncn/git/live/NumericalSolutionWWW      # never /home/ncn/git/tensor: that is the old history
export REL=$(git -C $MAIN worktree list | awk '$3=="[release/0.18.0-core]"{print $1}'); echo $REL    # the folder that has the branch checked out
export DOC=context_ai_assisted_development/08_documentation R="python3 benchmarks/tools/release_record.py"
export SUITE=$(git -C $REL rev-parse 15706b12)      # the tests on the card; the processor suites ran on 03d0b162 (PROC): between them only texts and the oldest Rust
export PROC=$(git -C $REL rev-parse 03d0b162)
export DAY=TO_FILL                  # the day of the release, YYYY-MM-DD
export THREADS=12                   # the two processor suites: RAYON_NUM_THREADS=12, NR_EMULATE_THREADS=12, cargo test -j 24, nice 19, on 32 threads
export LOGS=$REL/target/release-logs; mkdir -p $LOGS
```

## 1. The branch, complete; then the tests

```sh
cd $REL && git status --short && git fetch origin                # nothing
git merge --no-ff origin/main                                    # what main has got since
grep -c "^## \[Unreleased\]" CHANGELOG.md                        # 1
```

- Conflicts are most likely in `CHANGELOG.md` and `docs/guide/src/validation.md`. Afterwards the five `Cargo.toml` files and `Cargo.lock` still say 0.18.0 for our crates: `git diff 281681df HEAD -- '*.toml' Cargo.lock` shows only what was merged on purpose.
- Read the changelog once more against the merges after d7796f33. A new entry goes under `## [0.18.0]`; `## [Unreleased]` stays empty.

Then push the branch, and on the 32-thread machine:

```sh
git push origin release/0.18.0-core
ssh gpu 'mkdir -p ~/runs' && scp $DOC/card0180.sh gpu:runs/       # the script, from this folder
ssh gpu "nohup ~/runs/card0180.sh $SUITE list > ~/runs/card0180.lists 2>&1"        # builds; then read the lists: 304 tests, 254 of them four at a time, 48 timed, 1 cost, 1 sets; 28 long
ssh gpu "nohup ~/runs/card0180.sh $SUITE > ~/runs/card0180.out 2>&1 &"             # everything; ~/runs/card0180/status tells how far it is
ssh gpu 'nohup ~/runs/suite.sh release/0.18.0-core > /dev/null 2>&1 &'           # the two processor suites
```

The suites load the processor. The parts `timed` and `cost` of `card0180.sh` wait for a load below 6, up to three hours; the suites and the address checker must have ended by then, or run after it. `cost_of_matter` missed its criterion under load in 0.15.
The script waits as long as another program is on the card.
After `cost`, when the card has nothing else to do: `card0180.sh $SUITE sets` (all 960 sets of options, some hours). The release does not wait for it.
**If a fault is mended, `SUITE` is the new commit, and everything that ran on the old one runs again,** unless only texts changed.

**What ran at which commit.** On 15706b12, the final code: `new`, `options`, `golden`, `runfiles`, `gpu`, `integration`; `timed` and `cost` in the night to 1 January, when the processor is quiet. Both processor suites on 03d0b162. On 281681df, before the change for RTX 50 cards: all of these, `published` and the address checker.
The long tests of the processor ran at 797d55ef on two laptops; after it only three tests, messages, texts and the version changed. Two outdated tests are corrected and pass at 08827da3; one, `the_second_computer_keeps_no_universe`, misses its criterion as it has since it was written.
The last of them, `tov_fmode_coupled_converges`, passed on 31 December at 13:32 after 101857 s: 1.2316, 1.4186 and 1.4318 kHz at h = 1, 0.5 and 0.25 against 1.442 kHz (−14.59 %, −1.62 %, −0.71 %; orders 3.17 and 1.19).

## 2. The logs

```sh
rsync -a --exclude target --exclude target_emulated --exclude src gpu:runs/card0180 $LOGS/
scp gpu:runs/suite_release_0.18.0-core_cpu.log $LOGS/cpu.log; scp gpu:runs/suite_release_0.18.0-core_gpu.log $LOGS/emulated.log
cat $LOGS/card0180/status                                         # every part "exit 0"
grep "^test result" $LOGS/{cpu,emulated}.log $LOGS/card0180/{new,golden,options,runfiles,integration}.log $LOGS/card0180/{four,timed,cost}/*.log | grep -v " 0 failed"      # nothing, or only tests that passed when repeated
cat $LOGS/card0180/again.list                                     # the tests that needed a repeat: each is named in step 4, with the reason
git diff $SUITE HEAD --stat -- '*.rs' '*.cu' '*.toml' '*.py' '*.sh' Cargo.lock      # from 15706b12: only the oldest Rust (Cargo.toml) and a comment of one example
```

## 3. The integration test

The references are the stored ones. **If a quantity fails, record nothing:** the release waits, and the Author is told.

```sh
scp "gpu:runs/card0180/src/benchmarks/regression/logs/*_${SUITE:0:8}.log" benchmarks/regression/logs/release_0.18.0.log
tail -1 benchmarks/regression/logs/release_0.18.0.log            # "# exit status 0"
git add benchmarks/regression && git commit -m "Release integration test: the log of 0.18"
```

## 4. The record and the numbers

```sh
cd $REL; CPU='AMD Ryzen 9 7950X3D'; CARD='NVIDIA GeForce RTX 4090'; G="cargo test --release -p roemer-gpu"; L=$LOGS/card0180
$R add 0.18.0 --name "Processor suite" --command "cargo test --release --workspace --exclude roemer-python" --processor "$CPU" --threads $THREADS --commit $PROC --log $LOGS/cpu.log
$R add 0.18.0 --name "GPU suite, emulated" --command "$G --features emulate" --processor "$CPU" --threads $THREADS --commit $PROC --log $LOGS/emulated.log
$R add 0.18.0 --name "GPU suite on the card" --command "$G --lib -- --include-ignored --test-threads 1" --card "$CARD" --commit $SUITE --log $L/four/*.log $L/timed/*.log $L/cost/*.log \
    --note "Each test in its own process: most of them four at a time, those that measure a time by themselves; the time is the sum over the tests."
#   for each test of again.list, and for cost_of_matter if it needed its repeat:  --repeat TEST LOG "why it failed at first"
$R add 0.18.0 --name "Golden runs on the card" --command "$G --test golden_gpu -- --test-threads 1" --card "$CARD" --commit $SUITE --log $L/golden.log
$R add 0.18.0 --name "Run files on both devices" --command "$G --test run_files_on_both_devices -- --test-threads 1" --card "$CARD" --commit $SUITE --log $L/runfiles.log
$R add 0.18.0 --name "Options on the card" --command "$G --test '*_on_the_card' -- --test-threads 1; cargo test --release -p roemer --test scalar_field_extension -- --test-threads 1" --card "$CARD" --commit $SUITE --log $L/new.log $L/options.log
$R add 0.18.0 --name "Release integration test" --command "benchmarks/regression/run.sh" --log benchmarks/regression/logs/release_0.18.0.log
$R released 0.18.0 $DAY
$R show 0.18.0 | head -12                                        # every suite "passed"
```

The suite "GPU suite on the card" has 303 tests, that is all 304 without `sets`. If `sets` has run by then, add its logs to that line and say so in the note.
There is no suite "GPU suite on an AMD card" in this record; `check` does not ask for it. When it has run after the release it is added.
The date and all numbers are filled by a script that is not in the repository (`FILL`): changelog, `CITATION.cff`, notes, [test record](release_0.18_test_record.md), `scaling_matrix.json` and the website's branch. It reads the numbers from the record and writes nothing if a suite is missing or did not pass.

```sh
export FILL=/tmp/claude-1000/s/960162158906/scratchpad/release_0.18_fill.py SITE=/home/ncn/git/live/www-0.18
git -C $SITE status --short                                      # nothing
git -C $SITE reset --hard release/0.18~1 && git -C $SITE rebase main      # drops the commit of built pages, keeps the one of texts; conflicts only where main changed the same text
python3 $FILL $DAY --check-only                     # what would change
python3 $FILL $DAY                                  # "no place left"; the row of the Python package waits for step 6
git diff                                                         # read it
mdbook build -d "$PWD/target/guide" docs/guide                   # no warnings
```

```sh
git add -A benchmarks CHANGELOG.md CITATION.cff docs context_ai_assisted_development && git status --short
git commit -m "Release 0.18.0: date, test record"
```

## 5. The last tests on the laptop

```sh
cd $REL; export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= TMPDIR=$REL/target/tmp; mkdir -p $TMPDIR
cargo build --release --locked --workspace --all-targets -j4     # no warnings from our crates
cargo test --workspace --release --doc -j4                       # 0 failed
python3 tools/stable-interface/inventory.py --check --rust       # exit 0: no line went or changed
```

## 6. The Python package, built and tested

One package: the wheel and the source of `roemer`, both from `python/`. As in 0.15 the wheel is linked with `zig` against an older C library.

```sh
cd $REL; V=/home/ncn/rel010venv; Z=~/.cache/roemer-wheel018; export PATH=$V/bin:$PATH TMPDIR=$REL/target/tmp; mkdir -p $TMPDIR
rm -rf target/wheels018 target/rel018 $Z/venv                    # $Z/target stays: a trial build is in it, so only our crates compile again
python3 -m venv --without-pip $Z/venv
/usr/bin/python3 -m pip --python $Z/venv/bin/python install maturin==1.17.0 ziglang==0.17.1 auditwheel==6.8.2
(cd python && maturin sdist --out ../target/wheels018)
(cd python && PATH=$Z/venv/bin:$PATH CARGO_TARGET_DIR=$Z/target ZIG_GLOBAL_CACHE_DIR=$Z/zig XDG_CACHE_HOME=$Z/xdg maturin build --release --zig --compatibility manylinux_2_28 --out ../target/wheels018)
ls target/wheels018                                              # 1 wheel, 1 sdist, both roemer-0.18.0; the wheel's tag: manylinux_2_28
$Z/venv/bin/auditwheel show target/wheels018/roemer-*.whl      # consistent with manylinux_2_28_x86_64
twine check target/wheels018/*                                   # PASSED, twice
python3 -m venv --without-pip target/rel018
/usr/bin/python3 -m pip --python target/rel018/bin/python install numpy pytest
/usr/bin/python3 -m pip --python target/rel018/bin/python install target/wheels018/roemer-0.18.0-*.whl
target/rel018/bin/python -c "import roemer; print(roemer.version())"      # 0.18.0, no warning
cargo build --release -p roemer                                  # one test compares with this program and skips itself without it
target/rel018/bin/python -m pytest python/tests 2>&1 | tee $LOGS/python.log      # 0 failed
$R add 0.18.0 --name "Python packages" --command "python -m pytest python/tests" --processor "Intel Core i7-1185G7" --threads 4 --commit $(git rev-parse HEAD) --log $LOGS/python.log
$R check 0.18.0                                                  # complete, and every suite passed
python3 $FILL $DAY                                  # fills the last row of the test record
git add benchmarks/release_records $DOC && git commit -m "Release 0.18.0: the Python package in the test record" && git status --short    # nothing
```

## 7. The crates, without uploading

```sh
cd $REL && cargo publish --dry-run --target-dir target/dry-$(git rev-parse --short HEAD) -p roemer-core -p roemer-gpu -p roemer       # three times "aborting upload due to dry run"
rm -rf target/dry-*
```

The folder must be new for each commit: cargo keeps the unpacked crates of an earlier dry run and compiles against them.

## 8. The website, prepared

```sh
cd $SITE && CODE_REPO=$REL GUIDE_REPO=$REL ./deploy.sh --dry-run </dev/null      # "0 problems", nothing waits, "dry run: nothing uploaded"
git add -A && git commit -m "Release 0.18.0: the pages, built"
```

The texts are on the local branch `release-0.18` of the website (worktree `$SITE`), and the numbers came with step 4.
Look at `index.html`, `verification.html`, `verification/releases/0.18.0.html`, `verification/open-problems.html`, `scalability/multi-gpu.html` and `docs/validation.html` in a browser. Step 12 builds the pages again.

## 9. STOP: may it be published?

- [ ] Conditions a, b, c, e, f, g and h hold; d is told in the texts.
- [ ] `$R check 0.18.0` says "complete, and every suite passed".
- [ ] Step 4's search for open places printed nothing, and step 8 ended with "0 problems" and nothing waiting.
- [ ] `git diff v0.17.1 HEAD` names nobody who wrote to us privately, and nothing that belongs in the private repository.

**If one of them does not hold, nothing below is done, and the Author is told.**

## 10. The tag

```sh
cd $REL && git status --short                                    # nothing
export TITLE="Roemer 0.18.0: neutron stars and cosmology on two computers"      # the title in the notes
git push origin release/0.18.0-core
git tag -a v0.18.0 -m "$TITLE"
git push origin v0.18.0                                          # starts the automatic checks
```

## 11. Publish, in this order

**a. The crates and the Python package.** If a line fails, stop, mend, and go on from that line. `~/.pypirc` belongs to the old project and is not used.

```sh
cd $REL; set -o pipefail
cargo publish -p roemer-core
cargo publish -p roemer-gpu
cargo publish -p roemer
TWINE_USERNAME=__token__ TWINE_PASSWORD="$(cat ~/.pypi-roemer-token)" twine upload --non-interactive target/wheels018/roemer-0.18.0* 2>&1 | grep -v pypi-     # the token of the project roemer, never shown
```

**b. The release page on GitHub.**

```sh
sed '1,/^---$/d' $DOC/release_0.18_notes.md | tail -n +4 > $LOGS/release_notes.md; head -1 $LOGS/release_notes.md      # "The inside of the program is rebuilt. ..."
gh release create v0.18.0 --verify-tag --title "$TITLE" --notes-file $LOGS/release_notes.md      # read it once more
gh release view v0.18.0 | head -5                                # the title, not a draft
```

## 12. Main, the guide, the website, in this order

The site reads the changelog, the record and the scaling matrix from main, and refuses a guide older than main's latest tag.

```sh
cd $MAIN && git status --short && git branch --show-current      # nothing; main
git pull --ff-only origin main && git merge --no-ff release/0.18.0-core -m "Merge release/0.18.0-core: Roemer 0.18.0"
git diff --stat v0.18.0 HEAD -- . ":!$DOC"                       # nothing: outside this folder main is the release
git push origin main
git describe --tags --abbrev=0 --match 'v*' main                 # v0.18.0
git log --oneline v0.18.0..guide-release                         # texts that are only on the guide's branch: is their content in the release's guide?
git -C $GUIDE status --short                                     # nothing
git -C $GUIDE merge --no-ff -s ours v0.18.0 -m "The guide of 0.18.0" && git -C $GUIDE read-tree -u --reset v0.18.0 && git -C $GUIDE commit --amend --no-edit
git -C $GUIDE diff --stat v0.18.0                                # nothing: the guide is the tag's
git push origin guide-release
cd $WWW && git status --short && git merge --ff-only release/0.18      # nothing; if main has moved again: git -C $SITE rebase main first
./deploy.sh --dry-run </dev/null                                 # now from main and the guide's worktree: "0 problems", nothing waits
git add -A && git status --short | head && git commit -m "Release 0.18.0"
./deploy.sh </dev/null                                           # uploads
git push origin main
```

## 13. After it

```sh
for c in roemer-core roemer-gpu roemer; do cargo search $c --limit 1; done    # 0.18.0, three times
gh run list --limit 3                                            # the tag's run: green
mkdir -p $REL/target/after && cd $REL/target/after && export TMPDIR=$REL/target/tmp
cargo install roemer --version 0.18.0 --root . && bin/roemer --version && bin/roemer extensions
python3 -m venv --without-pip venv && /usr/bin/python3 -m pip --python venv/bin/python install roemer==0.18.0 && venv/bin/python -c "import roemer; print(roemer.version())"
O=old/bin/python; python3 -m venv --without-pip old && /usr/bin/python3 -m pip --python $O install roemer==0.16.1 && /usr/bin/python3 -m pip --python $O uninstall -y numerical-relativity roemer
/usr/bin/python3 -m pip --python $O install roemer==0.18.0 && $O -c "import roemer; print(roemer.version())"      # the changelog's way to upgrade: 0.18.0, no warning
for p in "" verification.html verification/release-test.html verification/releases/0.18.0.html docs/validation.html; do curl -s https://numericalsolution.com/$p | grep -c "0\.17"; done    # never 0
```

By hand:
- the guide's `first.toml` (page "Your first run"): `roemer check` and `roemer run`; a run file of format 3 is refused with a message that names 0.16; a checkpoint of 0.16 is refused with a message;
- docs.rs has built all three crates;
- **the live Verification pages (D51):** version and date, the record's page, the counts, nothing left that says "not yet in the release" about what is in it, the statuses, the links;
- on main: `HANDOVER.md`, `roadmap_progress.md`, the plan by version;
- the tests on six rented cards and the short H100 run, if the Author has said yes to that day's price;
- **the AMD card:** as soon as it is free, all GPU tests on v0.18.0, then one run on both computers; the results go into the record, the guide and the website;
- `card0180.sh $SUITE sets`, if it has not run;

## For every version

- **The website (D156).** Before step 9: `./deploy.sh --dry-run` against the new version, the guide's run files and commands tried with it, the build's list of ageing sentences read. New and changed texts, also in the guide, are read against D158 (whole sentences, links on the words that name the thing). For a larger release also a review of the whole website and guide by a reader who did not write them; it starts when the
- **Information out of place (D167).** Read every page of the site and every chapter of the guide: does each text stand where a reader looks for it, and only there? Give the Author the list, each place with a suggestion; move what is agreed, keep old links working.
  release's texts are ready, and its High findings are corrected before the release. After step 12: the live pages.

**The Python package is imported and its tests run together with the processor suite,** on the same commit:

```sh
V=/home/ncn/rel010venv; rm -rf target/pysuite                    # an environment with maturin
(cd python && $V/bin/maturin build --release --out ../target/pysuite)
python3 -m venv --without-pip target/pysuite/venv
/usr/bin/python3 -m pip --python target/pysuite/venv/bin/python install numpy pytest target/pysuite/roemer-*.whl
target/pysuite/venv/bin/python -c "import roemer; print(roemer.version())"      # 0.18.0
cargo build --release -p roemer          # without it one test skips itself
CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= target/pysuite/venv/bin/python -m pytest python/tests      # 0 failed
```

**The emulated GPU tests once with an address checker in the kernels,** on the release commit (3218 s for 0.16.0):

```sh
tools/memory-check.sh FOLDER $SUITE          # a new folder; JOBS, THREADS, BUILD_JOBS: see the head of the script
$R add 0.18.0 --name "GPU suite, emulated, with the address checker" --command "tools/memory-check.sh" --processor "$CPU" --threads N --commit $SUITE --log FOLDER/summary.log
```

Exit code 0 and "0 failed, 0 reports". In 0.18 one test fails there for the checker's sake: `a_star_on_two_computers_takes_the_memory_that_check_says` counts the memory of the process, and the checker holds back up to 256 MB of
freed memory (`quarantine_size_mb`). With 1 MB held back, and the checker still on, it passes with no report (30 December, `~/scratch/memcheck018-again/q1.log` on the laptop): give that log as its `--repeat`. Exit code 2 means that nothing was checked.
