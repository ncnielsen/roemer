# Release 0.14.0: the run list, line by line

One list, in order. The reasons are in `release_0.14_checklist.md`; this file is what is executed. Every block is started from any folder; the variables of step 0 must be set in the same
terminal (set them again in a new one). **Stop at the first line that does not give what is written behind it.** Steps 1 to 9 can be undone; from step 10 on nothing can.

Blocks marked *(rehearsed)* were run on 23 December in copies of both repositories, with an invented record. The others are checked by reading only.

## Before the start

| | Condition | Where to look |
|---|---|---|
| a | processor suite and emulated GPU suite of 3dbdbdc8: 0 failed | **met**, 23 December, 11:27: 810 and 157 passed |
| b | the four card tests of 3dbdbdc8: 0 failed, 37 of 37 quantities `ok` | golden 22 of 22, run files 6 of 6, integration 37 of 37: **met**, and in the record. Open: the GPU suite, `~/runs/card014_gpu.log` on the GPU machine |
| c | no code has changed since; only doc comments (`//!`) at the head of `solver/src/run/runfile.rs` may differ: the check at the end of step 1 prints nothing | here |
| d | the AMD tests: **passed** (all) or **not run**; after Thursday 24 December, afternoon, "not run". If only a part has passed, neither wording fits: write which tests passed and which failed | `~/roemer-amd/` of that computer |

If a fault was mended, a to c start again on the new commit, and `TESTED` below is that commit.

## 0. Variables

```sh
export REL=/home/ncn/git/tensor/.claude/worktrees/release-014   # release/0.14 is checked out here, so not in the main folder
export MAIN=/home/ncn/git/tensor GUIDE=/home/ncn/git/tensor-guide WWW=/home/ncn/git/NumericalSolutionWWW
export DOC=context_ai_assisted_development/08_documentation R="python3 benchmarks/tools/release_record.py"
export TESTED=3dbdbdc8f843209fa17ec623503a8a0f81531a91
export DAY=24                       # the day of the release in December 2026, two digits
export THREADS=12                   # the threads of the two processor suites, as they were run
export AMD=no                       # yes only if ALL tests passed on the RX 9070 XT
export AMD_TESTS=0 ROCM=0           # with AMD=yes: the number of tests and ROCm's version, from the summary
export LOGS=$REL/target/release-logs; mkdir -p $LOGS
```

## 1. The branch, up to date

```sh
cd $REL && git fetch origin && git status --short               # nothing
git log --oneline HEAD..origin/main                              # what is new on main; texts only
git merge --no-ff origin/main -m "Merge main into release/0.14"  # only if the line above showed something
git diff $TESTED HEAD -- '*.rs' '*.cu' '*.toml' '*.py' '*.sh' Cargo.lock | grep '^[-+]' | grep -v '^---\|^+++\|^[-+]//!'    # nothing
```

## 2. The logs

Five suites are in the record already (23 December), and the integration log is committed. Left is the GPU suite on the card:

```sh
scp gpu:runs/card014_gpu.log $LOGS/gpu.log && grep "^test result" $LOGS/gpu.log        # 0 failed
```

The other logs are in `/home/ncn/release014logs` (copies under step 4's names in `$LOGS`).

With `AMD=yes` also the folder `~/roemer-amd/<commit>_<card>_<rocm>/` of the AMD computer, to `$LOGS/amd/`.

## 3. The AMD wording *(rehearsed)*

**First of all text changes:** the patch no longer fits once step 4 has filled the line beside it.

```sh
cd $REL
if [ $AMD = yes ]; then
  git apply $DOC/release_0.14_amd_passed.patch
  sed -i "s/ROCm TO FILL/ROCm $ROCM/; s/all TO FILL GPU tests/all $AMD_TESTS GPU tests/" CHANGELOG.md docs/guide/src/validation.md
  sed -i "s/TO FILL: on a Radeon/On a Radeon/; s/TO FILL December 2026/$DAY December 2026/" $DOC/scaling_matrix.json
fi
```

With `AMD=no` nothing: the texts as they stand say that the code compiles and has not run on a card.

## 4. The record and the numbers *(rehearsed)*

```sh
cd $REL
# the lines that are done may be run again: each replaces its own entry
CPU='AMD Ryzen 9 7950X3D'; CARD='NVIDIA GeForce RTX 4090'; G="cargo test --release -p numerical-relativity-gpu"
$R add 0.14.0 --name "Processor suite" --command "cargo test --release --workspace --exclude numerical-relativity-python" --processor "$CPU" --threads $THREADS --commit $TESTED --log $LOGS/cpu.log
$R add 0.14.0 --name "GPU suite, emulated" --command "$G --features emulate" --processor "$CPU" --threads $THREADS --commit $TESTED --log $LOGS/emulated.log
$R add 0.14.0 --name "GPU suite on the card" --command "$G --lib -- --include-ignored --test-threads 1" --card "$CARD" --commit $TESTED --log $LOGS/gpu.log
$R add 0.14.0 --name "Golden runs on the card" --command "$G --test golden_gpu -- --test-threads 1" --card "$CARD" --commit $TESTED --log $LOGS/golden.log
$R add 0.14.0 --name "Run files on both devices" --command "$G --test run_files_on_both_devices -- --test-threads 1" --card "$CARD" --commit $TESTED --log $LOGS/both.log
$R add 0.14.0 --name "Release integration test" --command "benchmarks/regression/run.sh" --log benchmarks/regression/logs/release_0.14.0.log
[ $AMD = yes ] && $R add 0.14.0 --name "GPU suite on an AMD card" --command "gpu/amd/test_day.sh" --card "AMD Radeon RX 9070 XT" --commit $TESTED --log $(ls $LOGS/amd/logs/*.log | grep -v build.log)
$R released 0.14.0 2026-12-$DAY
$R show 0.14.0 | head -12           # every suite "passed"; 37 quantities in the integration test
```

Then the numbers, read from the record, into the changelog, and the date into the two places that carry it:

```sh
cd $REL
cat > $LOGS/numbers.py <<'P'
import json
s = {x["name"]: x for x in json.load(open("benchmarks/release_records/0.14.0.json"))["suites"]}
n = lambda k: (s[k]["passed"], s[k]["passed"] + s[k]["failed"])
q = s["Release integration test"]["quantities"]
print("export GPU_OK=%d GPU_ALL=%d GOLDEN_OK=%d GOLDEN_ALL=%d BOTH_OK=%d BOTH_ALL=%d" % (n("GPU suite on the card") + n("Golden runs on the card") + n("Run files on both devices")))
print("export INT_OK=%d INT_ALL=%d" % (sum(x["verdict"] == "passed" for x in q), len(q)))
P
python3 $LOGS/numbers.py; eval "$(python3 $LOGS/numbers.py)"      # OK = ALL everywhere, 37 quantities
python3 - <<'P'
import os
e = os.environ; p = "CHANGELOG.md"; t = open(p, encoding="utf-8").read()
a = "TO FILL (GPU suite with the ignored tests, golden runs, run files on both devices, release integration test; RTX 4090)."
b = ("on an RTX 4090, at git {T}: the GPU suite with its ignored tests ({GPU_OK} of {GPU_ALL} passed), the golden runs ({GOLDEN_OK} of {GOLDEN_ALL}), whole run files on both devices ({BOTH_OK} of {BOTH_ALL})\n"
     "  and the release integration test ({INT_OK} of {INT_ALL} quantities within tolerance; log `benchmarks/regression/logs/release_0.14.0.log`). Only texts and comments have changed since.").format(T=e["TESTED"][:8], **e)
assert t.count(a) == 1; open(p, "w", encoding="utf-8").write(t.replace(a, b))
P
sed -i "s/^## \[0.14.0\] — 2026-12-XX/## [0.14.0] — 2026-12-$DAY/" CHANGELOG.md
sed -i "s/2026-12-XX/2026-12-$DAY/" CITATION.cff
git grep -nE "TO FILL|20[0-9]{2}-[0-9]{2}-XX" -- . ':!context_ai_assisted_development'      # nothing
git grep -n "TO FILL" -- $DOC/scaling_matrix.json                                            # nothing
```

By hand: the results into `$DOC/release_gate_0.14.md`, the ticks into the checklist.

```sh
cd $REL && mdbook build -d "$PWD/target/guide" docs/guide        # no warnings
git add -A benchmarks CHANGELOG.md CITATION.cff README.md roemer docs paper context_ai_assisted_development && git status --short
git commit -m "Release 0.14.0: date, test record, results on the card"
```

## 5. The last tests on the laptop

```sh
cd $REL; export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= TMPDIR=$REL/target/tmp; mkdir -p $TMPDIR
cargo build --release --workspace --all-targets -j4              # no warnings from our crates
cargo test --workspace --release --doc -j4                       # 0 failed
```

`cargo test --workspace --release` as a whole is the processor suite of condition a.

## 6. The Python packages, built and tested

```sh
cd $REL; V=/home/ncn/rel010venv; export PATH=$V/bin:$PATH TMPDIR=$REL/target/tmp
rm -rf target/wheels014 target/rel014
(cd python && maturin sdist --out ../target/wheels014 && maturin build --release --out ../target/wheels014)
python -m build --no-isolation --outdir target/wheels014 packaging/pypi-roemer; rm -rf packaging/pypi-roemer/*.egg-info
ls target/wheels014                                              # 2 wheels, 2 sdists, all 0.14.0; the wheel's tag as before: manylinux_2_34
twine check target/wheels014/*                                   # PASSED, four times
python3 -m venv --without-pip target/rel014
/usr/bin/python3 -m pip --python target/rel014/bin/python install numpy pytest
/usr/bin/python3 -m pip --python target/rel014/bin/python install target/wheels014/numerical_relativity-0.14.0-*.whl
/usr/bin/python3 -m pip --python target/rel014/bin/python install --no-index --no-deps target/wheels014/roemer-0.14.0-py3-none-any.whl
target/rel014/bin/python -m pytest python/tests 2>&1 | tee $LOGS/python.log      # 0 failed (17 passed in 0.13)
$R add 0.14.0 --name "Python packages" --command "python -m pytest python/tests" --processor "Intel Core i7-1185G7" --threads 4 --commit $(git rev-parse HEAD) --log $LOGS/python.log
$R check 0.14.0                                                  # complete, and every suite passed
git add benchmarks/release_records && git commit -m "Release 0.14.0: the Python packages in the test record" && git status --short    # nothing
```

## 7. The crates, without uploading

```sh
cd $REL && cargo publish --dry-run --target-dir target/dry-$(git rev-parse --short HEAD) -p numerical-relativity -p numerical-relativity-gpu \
    -p numerical-relativity-cluster -p roemer       # four times "aborting upload due to dry run"
```

The folder must be new for each commit. Cargo keeps the unpacked 0.14.0 of an earlier dry run in `~/.cargo/registry/src` and compiles the next crate against that old copy: on 23 December this gave three false errors in the GPU crate
(`fell_back`, `parents_value`, `counts_fall_back`). The real upload is not touched by it. Delete `target/dry-*` afterwards.

## 8. The website, prepared *(rehearsed)*

The order matters: the AMD patch goes in before the marks are filled. `fix_scaling_matrix.py` of the website's notes is **already applied** in this repository (it refuses a second run).

```sh
cd $WWW && git status --short && git branch --show-current       # nothing; main
git merge --no-ff site/release-0.14 -m "Merge site/release-0.14: the site for release 0.14"
if [ $AMD = yes ]; then
  git apply notes/release-0.14/amd_passed.patch
  grep -rl "TO FILL" data build *.html scalability verification --include=*.json --include=*.html --include=*.py | grep -v build/check | xargs sed -i "s/TO FILL Dec 2026/$DAY Dec 2026/g; s/all TO FILL GPU tests/all $AMD_TESTS GPU tests/g; s/\"tests\": \"TO FILL\"/\"tests\": \"$AMD_TESTS\"/"
fi
F="data/measurements.json data/news.json data/roadmap.json data/versions.json verification/computational-equivalence.html"
sed -i "s/RELEASE-FILL-GPU-PASSED/$GPU_OK/g; s/RELEASE-FILL-GPU-TESTS/$GPU_ALL/g; s/RELEASE-FILL-INTEGRATION/$INT_OK/g; s/RELEASE-FILL-DAY/$DAY/g; s/RELEASE-FILL-GOLDEN of RELEASE-FILL-GOLDEN/$GOLDEN_OK of $GOLDEN_ALL/g; s/RELEASE-FILL-GOLDEN/$GOLDEN_ALL/g" $F
sed -i "s/\"date\": \"2026-12-24\"/\"date\": \"2026-12-$DAY\"/" data/news.json     # only if DAY is not 24; then look at the result
CODE_REPO=$REL GUIDE_REPO=$REL ./deploy.sh --dry-run             # "0 problems", no place waits for a value, "dry run: nothing uploaded"
git diff --stat | tail -3
```

Look at `index.html`, `verification/neutron-stars.html`, `scalability.html` and `docs/validation.html` in a browser. Do not commit yet: step 12 builds the pages again.

## 9. STOP: may it be published?

D69 (`distribution_plan.md`, 23 December): 0.14.0 is published on Thursday 24 December without asking again, **if every test on the processor and on the RTX 4090 has passed**; AMD is waited for until that afternoon.

- [ ] It is that day, and `$R check 0.14.0` says "complete, and every suite passed".
- [ ] Step 8 ended with "0 problems" and nothing waits for a value.

If one of them does not hold, or only a part of the AMD tests has passed, **nothing below is done, and the Author is asked.** A published version can't be replaced, only yanked: a mistake after this point means 0.14.1.

## 10. The tag

```sh
cd $REL && git status --short                                    # nothing
git push origin release/0.14
git tag -a v0.14.0 -m "Roemer 0.14.0: comparisons judged again, silent keys refused, RAM expansion"
git push origin v0.14.0                                          # starts the CI run (about 2 h)
```

## 11. Publish, in this order

Each crate needs the ones before it on the index. If a line fails, stop, mend, and go on from that line.

```sh
cd $REL
cargo publish -p numerical-relativity
cargo publish -p numerical-relativity-gpu
cargo publish -p numerical-relativity-cluster
cargo publish -p roemer
twine upload target/wheels014/numerical_relativity-0.14.0*
twine upload target/wheels014/roemer-0.14.0*
```

## 12. Main, the guide, the website, in this order

The site reads the changelog, the record and the scaling matrix from main, and refuses a guide older than main's latest tag.

```sh
cd $MAIN && git status --short && git branch --show-current      # nothing; main
git pull --ff-only origin main && git merge --no-ff release/0.14 -m "Merge release/0.14: Roemer 0.14.0" && git push origin main
git describe --tags --abbrev=0 --match 'v*' main                 # v0.14.0
git log --oneline v0.14.0..guide-release                         # nothing: every fix of the guide is in the release
git -C $GUIDE status --short                                     # nothing
git -C $GUIDE merge --ff-only v0.14.0                            # guide-release moves to the tag
git push origin guide-release
cd $WWW && ./deploy.sh --dry-run                                 # now from main and the guide's worktree: "0 problems", nothing waits
git add -A && git status --short | head && git commit -m "Release 0.14.0"
./deploy.sh                                                      # uploads
git push origin main
```

## 13. After it

```sh
for c in numerical-relativity numerical-relativity-gpu numerical-relativity-cluster roemer; do cargo search $c --limit 1; done    # 0.14.0, four times
gh run list --limit 3                                            # the tag's run: green, Clippy too
mkdir -p $REL/target/after && cd $REL/target/after && export TMPDIR=$REL/target/tmp
cargo install roemer --version 0.14.0 --root . && bin/roemer --version && bin/roemer extensions
python3 -m venv --without-pip venv && /usr/bin/python3 -m pip --python venv/bin/python install roemer==0.14.0 && venv/bin/python -c "import roemer; print(roemer.version())"
```

By hand:
- the README's `first.toml`: `roemer check` and `roemer run`; a copy with `[device] out_of_core = false` is refused with the new name, and `roemer upgrade` repairs it;
- docs.rs has built all four crates;
- the live Verification pages (D51): version, the record's page, no "in 0.14" left, counts, statuses, links;
- `HANDOVER.md`, `roadmap_progress.md`, `plan_verification_100.md`, on main; `## [Unreleased]` again at the top of the changelog there;
- with `AMD=no`: 0.14.1 is next, as soon as the AMD tests have run.
