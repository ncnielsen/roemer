# The tools (command line, cluster tool, Python module, packaging, workflow, scripts)

> **Nothing here is approved.** Ask the Author before you change anything because of this page (rule zero, `../00_START_HERE.md`).
> This is the full report of one review pass. Where it differs from `../02_findings.md`, that file is right: it holds the state after the second look.
> Paths: `<REPO>` = a checkout of 0.15.0 (tag `v0.15.0`; the review was made on the commit before it, with the same program code). "Main" in this report means 0.14.0.
> `evidence/` = the folder beside `subsystems/`. Severities here are the reviewer's own.
>
> **Later note of the lead reviewer:** TLS-16 is withdrawn: in the public history the release records name commits that exist there, and 0.15.0 has a record on `main`. The four findings called high here are
> medium in `../02_findings.md`, because no computed number is wrong.

Paths are relative to the review target (343083a0, published as 0.15.0). Probes and logs: `evidence/tools/`, beside the folder of this report (`cl/p1.sh` to `p3.sh` with logs: the cluster tool with local
workers and a stand-in for `ssh` that runs the commands on this computer; `rr.sh`: release record and card scripts; `p4.sh`, `cli/`: program and module). The probes used the real program, `roemer 0.15.0 (git commit da0f3d72b4c7)`.
No real host, no card, no crates.io and no PyPI. "0.14.0: yes" means that 517c66a6 has the same lines.
No proposal changes a computed number or a golden digest, and none makes a run slower. TLS-4 changes the text of one attribute, TLS-12 adds one.

## Read

| Part | Program lines | Test lines | What it is |
|---|---|---|---|
| `roemer/` | 1319 | 2105 (530 of them for the cluster) | the command line |
| `cluster/` | 1308, and `vpn/` 235 | (in roemer/tests) | jobs on several computers over ssh |
| `python/` | 993 | 362 | the Python module |
| `packaging/` | 3 files | 0 | a second name on PyPI |
| `.github/workflows/` | 154 | | the only workflow |
| `tools/` (without the LORENE and FUKA exports) | 629, and 2650 lines of recorded lists | 0 | address checker, list of the stable interface |
| `benchmarks/` | 3548 in 43 scripts; 392 files, 7.6 MB in all | 300 (counted in the 3548) | regression runner, release records, single studies |
| `gpu/` scripts | 580 in five files | | tests on cards |
| `docs/`, `context_ai_assisted_development/` scripts | 240 and 406 | 0 | the guide in the website's design; planning helpers |

In full: roemer/, cluster/, python/, packaging/, .github/, tools/memory-check.sh, tools/stable-interface/, gpu/test_on_{cuda,amd}.sh, gpu/amd/*.sh, benchmarks/regression/{run.sh,headon_energy/*}, benchmarks/tools/{release_record.py,
test_release_record.py,memory_gate.py,collect_cluster.sh}, benchmarks/runs/{multi_gpu,films}/*.sh, benchmarks/runs/testbeds/{run_all,run_paper_settings}.sh, docs/guide/site_build.py, the guide's cluster chapter. What was not read stands at the end.

## Findings

### TLS-1. Cluster: a result is not tied to its code; two jobs on one worker can run each other's program
- Severity: high (wrong in a supported case: `slots = 2` stands in the guide's own example, docs/guide/src/cluster.md:42)
- Evidence: RUN (`cl/p3.sh` 13, with a small crate that has the project's build.rs)
- What happens: one worker, two slots. A job of commit ac0f3d314b3c builds, waits 6 s, starts its program; a job of commit c9414b635477 builds meanwhile. Expected in the first log: "program one". Actual: "program two, label unknown" in both.
- Where: cluster/src/lib.rs:480 (one `CARGO_TARGET_DIR` per worker for all commits); :416 (`git archive` has no `.git`, and run.sh does not export `ROEMER_GIT_COMMIT`, which roemer/build.rs:8 waits for).
- Why it matters: a command that starts the program more than once (run, then `cce`, then `waves`) is open to this for as long as the first call runs. Every output made through the cluster says `git_commit = "unknown"`, so it cannot be seen
  later. The guide promises "every result belongs to known code" (cluster.md:27).
- Proposed change: export the commit in run.sh (one line); hold a lock on the build folder during the build and copy the built programs to `$JOB/bin`, first in PATH. Effort S. 0.14.0: yes.

### TLS-2. Cluster: "check again" computes nothing, and a job added again returns the old commit's result
- Severity: high (the check for faulty computers gives a verdict about an old file)
- Evidence: RUN (`cl/p3.sh` 10, 11); the last point READ
- What happens: a job with `verify = true`: "identical". Then one number of the duplicate's file on its worker was changed (a fault of that computer) and `roemer cluster retry n.verify` given, which "checks again, also after it is done" (cluster.md:114).
  Expected: computed again, "identical". Actual: the log says "completed ... with this run file: skipped", the verdict is "differs", from the old file. It is the same the other way round: after a repair there is never a second calculation.
  - A job of the same name added again with a program of another commit: "done", status 0; the collected output has the old program's commit.
  - A duplicate that began from a checkpoint loses its mark at `retry` ("now runs from the start", says the comment), but its folder stays, so rows that were copied count as computed.
- Where: cluster/src/lib.rs:785 (only the coordinator's copy is removed; the start removes only the files `exit` and `segment-end` on the worker); the skip is right in itself (roemer/src/cli.rs:339-359).
- Proposed change: a start that is not a continuation gets a new folder on the worker (`jobs/NAME/2`); `migrate` and `retry` after a failure keep theirs. Effort S. 0.14.0: yes.

### TLS-3. Python: `run(text=...)` keeps only the last result, without a word; a completed run is computed again
- Severity: high (results lost in a natural use, a scan in a notebook)
- Evidence: RUN (`p4.sh`)
- What happens: `p1 = nr.run(text=A, out="t")`, then `p2 = nr.run(text=B, out="t")`: both return `t/run.h5`; the file had 3 rows and now has 5, those of B. A loop over a parameter returns one path n times and every `nr.load` gives the last run. The program
  tells when it replaces an output and refuses two files of one name in one command. A completed run is computed again and its file replaced, where the program skips it; the guide says "as `roemer run` does" (python.md:48).
- Where: python/python/numerical_relativity/__init__.py:168; python/src/lib.rs:341 (no question whether an output is there).
- Proposed change: move the program's two questions (is it completed? does it replace another run?) from cli.rs into the library and ask them here too; with `text=` and an output of another run file, refuse and name `name=`. Effort S to M. 0.14.0: yes.

### TLS-4. The commit in the outputs is wrong after an edit without `git add`, and in a home folder under git
- Severity: high (a wrong record in the usual way of working: edit, build, run). Adds a reproduction and a second case to BUG-5
- Evidence: RUN (`cl/p3.sh` 14, 15, the project's build.rs in a small crate)
- What happens: built at c9414b635477; source changed; built again: the new program prints its new text and the label `c9414b635477`, without "-modified", also after `git status`. Built in a folder below a home folder that is a git repository
  itself (settings files): the label is the home folder's commit. By reading, `cargo install` meets the same, and else gives "unknown" with a warning at every run.
- Where: roemer/build.rs:6 and the next line (only these two files make the label again), :12-19.
- Proposed change: ask git at every build (a changed source is linked again anyway); accept its answer only if `git rev-parse --show-toplevel` is this workspace; in a published crate read `.cargo_vcs_info.json`, which cargo puts there. Effort S. 0.14.0: yes.

### TLS-5. The release record says "complete and every suite passed" for a part of the tests
- Severity: medium (needs a slip of the person who makes the record, but the tool exists to find it)
- Evidence: RUN (`rr.sh`); the last point READ
- What happens: a copy of the 0.14.0 record; the integration log cut to what `NR_REGRESSION_CASES=star` writes ("# cases: star", one case of five), and for the processor suite a log with one test and "809 filtered out". Expected: refused.
  Actual: `the record is complete and every suite passed`, status 0.
  - The suites of one record were run at different commits (0.12.0 and 0.13.0: three each, 0.14.0: two). `check` does not say so.
  - With `NR_REGRESSION_OUTPUTS` the test measures old outputs without a new run. The log tells it, in lines that the tool does not read.
- Where: benchmarks/tools/release_record.py:45 ("filtered out" is not read), :146 (nor "# cases:"), :330.
- Proposed change: want "# cases: all"; record the filtered tests; fewer tests than in the last release need a reason; `check` names differing commits and wants a reason. Effort S. 0.14.0: yes.

### TLS-6. Cluster: one lost connection ends the queue; a killed job runs for ever
- Severity: medium (the night is lost, no result is wrong)
- Evidence: RUN (`cl/p1.sh` 2 to 4); the last point READ

  | what happens | what the tool does | where (cluster/src/lib.rs) |
  |---|---|---|
  | the connection breaks while the first of three results is copied | `cluster run` ends, status 1, "s: Connection reset by peer" without the job's name; the other two never start | :624, :891 |
  | the job is killed, or its computer restarts | "running" for ever; `cluster run` never ends and says nothing | :621 |
  | a worker is renamed in workers.toml | its running jobs are passed over without a word | :607 |
  | a state file is cut short (it is written in place) | the job does not exist for `cluster run`, status 0; only `status` tells | :204 |
  | a connection hangs | copying has no time limit; everything waits | :250, :291 |
- Proposed change: after a failed copy go on and try again in the next round; ask the worker whether the job's process lives and call it "lost" if not; write state files under a temporary name and rename; `ServerAliveInterval`. Effort M. 0.14.0: yes.

### TLS-7. Cluster: a job can be started twice, and a cancel can be overwritten (no lock)
- Severity: medium. Relates to BUG-9 and RUNL-4
- Evidence: RUN (`cl/p1.sh` 5, 6); the last point READ
- What happens: the connection is lost after the start script has run: "not started", the job stays queued, the next round starts it again: two processes in one folder at the same time. `cancel c2` while another process is still starting c1:
  "c2 cancelled", then c2 is started and its state overwritten. `cancel` and `migrate` send one signal, wait 1 s and do not look whether the program ended, so a migrated job may run on two computers.
- Where: cluster/src/lib.rs:562 (the list is read once), :586 (the state is written after the start), :735.
- Proposed change: one lock for all writing commands; state "starting" before the start; on the worker the start script takes a lock in the job's folder and refuses if it is held. Effort M. 0.14.0: yes.

### TLS-8. Cluster: the example job of the guide cannot run
- Severity: medium (a new user's first job, copied from the guide, fails after a full build)
- Evidence: RUN (`cl/p3.sh` 12): `./target/release/roemer: No such file or directory`, status 127
- Where: docs/guide/src/cluster.md:70 and :100, cluster/src/lib.rs:32 (the head comment); run.sh sets `CARGO_TARGET_DIR` to a folder outside the source.
- Proposed change: with TLS-1 the command is `roemer run ...`; until then write `$CARGO_TARGET_DIR/release/roemer`. One test takes the job from the guide's text and runs it. Effort S. 0.14.0: yes.

### TLS-9. Cluster: status 0 for "differs", for folders that do not exist and for failed jobs
- Severity: medium (a script that uses the comparison as a check always goes on)
- Evidence: RUN (`cl/p1.sh` 1, 3): `compare A B`: "verdict: differs", status 0; `compare no-such-1 no-such-2`: "inconclusive", status 0; `cluster run` after a job that failed with 3: status 0.
- Where: cluster/src/lib.rs:882 and :887; cluster/src/verify.rs:63 (a folder that cannot be read counts as empty).
- Proposed change: 0 identical or round-off, 1 differs, 2 nothing compared; `run`: 1 if a job failed. A change of the interface, so a line in the changelog. Effort S. 0.14.0: yes.

### TLS-10. Cluster: `$` in `build` and `env` is replaced while the script is written
- Severity: medium. BUG-4, now reproduced
- Evidence: RUN (`cl/p2.sh` 9): `n=5; echo n is $n` prints "n is"; `for f in *.txt; do echo found $f` prints "found"; `$JOB` is empty, so `$JOB/x` in a build line means `/x`; `env = ['GREETING="cost $5"']` arrives as "cost ". No message.
- Where: cluster/src/lib.rs:466 and :480 (a here-document without quotes; `command` has its own file with quotes and is right).
- Proposed change: a fixed script in a quoted here-document, and the values in a second file, quoted by one function. Effort S. 0.14.0: yes.

### TLS-11. Commands that write over files, their own input among them
- Severity: medium (one wrong word destroys the output of a long run)
- Evidence: RUN (`p4.sh`, `cli/`); the last point READ
  - `roemer waves in.h5 --mass 1 --out in.h5`: the run's output (HDF5, 187,519 bytes) is replaced by a table of text, status 0; after that "HDF5 signature not found".
  - `roemer testbed linear-wave --ko 0 --out tb`, then `--ko 0.3`: one file name for both, the first table is gone, no message.
  - `roemer upgrade two.toml`, stopped while writing (a limit on the file size stands for a full disk): 2696 bytes before, 1024 after.
  - The same way of writing: `cce --out`, `cce memory --out`, `lorene-points --out`; `roemer check --measure star.toml` takes star.toml as the file to write.
- Where: roemer/src/cli.rs:1092, :404, :428, :258; solver/src/cce/cli.rs:218, :385.
- Proposed change: one function for every file that a command writes: refuse an input of the same command, say what is replaced, write under a temporary name and rename. Effort S. 0.14.0: yes (`--measure` is new).

### TLS-12. No output says on which device it was computed; the Python module changes the device quietly
- Severity: medium. Adds to BUG-6
- Evidence: RUN (`p4.sh`), a run file with `kind = "gpu"` on a computer without a card: the program refuses with a clear message and status 3. `nr.run` returns as if nothing were amiss and shows nothing; the output's attributes are format, git_commit, result,
  run_file, timing and version, and the run file in it says "gpu".
- Where: python/src/lib.rs:208; roemer/src/cli.rs:176 (the program does not record the device, the threads, `--gpus` or `--computers` either). The guide documents the change of device (python.md:93-95), but "a progress line says so" goes to a logger level that Python hides.
- Why it matters: the numbers are the same by the project's rule; lost are the time and, if a fault of one device is found later, the list of the runs it touches.
- Proposed change: an attribute `device` (name, cards, threads, options of the command line), written by the library for both; `warnings.warn` in the module. Effort S. 0.14.0: yes.

### TLS-13. Scripts for tests on cards that end well without a test
- Severity: medium for the first, low for the others
- Evidence: RUN for the first (`rr.sh`, with a stand-in for cargo), READ for the others
  - gpu/amd/test_day.sh:73: with uncommitted changes the results lie in `<commit>-changed`, whatever the changes are. A test passed; then the kernel was broken; the same command: not run again, "1 passed, 0 failed", status 0.
  - gpu/test_on_amd.sh:52: puts the user into two groups and ends with status 0 before any test.
  - gpu/test_on_windows.ps1:68: expects the folder `tensor-main`; the archive of a repository named roemer unpacks as `roemer-main` (not downloaded here). It then stops with an error, so nobody has used it since the renaming. test_on_cuda.sh:6 also says `cd tensor`.
  - benchmarks/runs/testbeds/run_all.sh:29: `roemer ... | grep` hides the status of each run; "all testbeds finished" is printed in every case.
- Proposed change: a checksum of `git diff HEAD` in the folder's name; status 3 for "nothing was tested"; repair or delete the Windows script. Effort S. 0.14.0: yes.

### TLS-14. The workflow does not run the tests that guard the main claim
- Severity: medium
- Evidence: READ (.github/workflows/ci.yml)
  - Not run: the emulated card (`--features emulate`, 157 tests in the 0.14.0 record, the only check without a card that GPU and processor agree), the Python module (17 tests, 7 s), the tests of the release record (12 tests, 0.1 s), the oldest Rust version promised (1.88), the build for AMD.
    Without a card the GPU tests return at once and count as passed.
  - No `--locked`; actions by names that move (`@v4`, `@v2`, `@stable`), first at :75; no `permissions:` block, so the repository's setting decides (not visible here).
  - :4 says that packaging/ tests the Python module. There are three files and no test.
  - Crates and wheels are made by hand; nothing ties a published file to a tag.
- Proposed change: "The smallest workflow" below. Effort S to M. 0.14.0: yes, with fewer jobs.

### TLS-15. `cluster add` accepts what cannot work
- Severity: low
- Evidence: RUN (`cl/p2.sh` 7 to 9)
  - An input is missing: refused. After it was put there: "job half exists", while `status` says "no jobs"; no command removes it.
  - `inputs = ["a/run.toml", "b/run.toml"]`: only the second is kept, no message.
  - Names: "my job" never starts and is tried in every round; "x/y" is queued and never seen again; "../../../outside" makes a folder outside the state folder; "n; touch PWNED" is run as a command on the worker. The user writes the job file, so this is no way in for others.
  - `commit = "HEAD"` with uncommitted changes: the committed text is used, no message.
- Where: cluster/src/lib.rs:350, :358.
- Proposed change: look at everything before the folder is made; allow letters, digits, `.`, `_` and `-` in names; refuse equal input names; a command `remove`. Effort S. 0.14.0: yes.

### TLS-16. Release records, logs and results name commits of a history that was replaced
- Severity: low
- Evidence: READ (the records of 0.9.0 to 0.14.0 name commits; that the public history was replaced is what I was told, the remote was not asked; in this clone the three commits I looked up exist)
- Proposed change: record the checksum of the content as well (`git rev-parse HEAD^{tree}`), which stays the same when only the history changes, and add a table from old commits to it. Effort S. 0.14.0: yes.

### TLS-17. Small ones
- Severity: low. Evidence: RUN for the first, READ for the others. 0.14.0: yes, except the second (the recorded lists are new)
- A file name that is not UTF-8: panic, status 101 (roemer/src/main.rs:3).
- tools/stable-interface/inventory.py:136 finds variables only as Rust text; `NR_EMULATE_THREADS`, read by the C++ text at gpu/src/emulate.rs:277, is not in the recorded list.
- cluster/vpn/join.sh:56 says so also when the new settings were refused, and passwords are turned off even if no public key was given (one can lock oneself out).
- Five tests marked "ignored" (four with `NR_EOS_TABLE`, one with `NR_LORENE_RUNS`) return and count as passed when they are asked for without their table.
- benchmarks/regression/headon_energy/judge_first.py:4-5 and a default in solver/src/cce/tests.rs:822 are absolute paths on the Author's computer.

## Checked and found right
- RUN: one run file (a small flat box) through the program and through the module gives the same output bit for bit; `nr.waves` gives the program's numbers (E_rad 2.947068e-3, J_z 6.742240e-5 for head_on_waves.h5).
- RUN: `command` reaches the worker as written, `$` included; a failed job is "failed" with its status; a duplicate runs on another worker and the comparison finds one changed number, with row, time and column.
- RUN: the release record's own 12 tests pass; its rules for repeated and stopped tests are strict and tell what was done.
- READ: 3-D field files keep their data in groups, so the comparison sees them; attributes are left out, as the guide says. pack_tests.sh refuses uncommitted changes. night1.sh passes on every failure.
- READ: memory-check.sh has a control program that must be caught, and a status of its own for "could not be checked". The guide is built in the workflow with a fixed mdbook (0.5.4). The run-time compiler that the card scripts fetch has a fixed version and its checksum
  is compared (with the one from the same server: this finds damage, not a changed file). No secret stands in a file of the repository that I read; the VPN server's credentials get mode 600.

## Tests: what they would not catch
**Which layer would have found the "Fixed" entries of the changelog** (45 entries, 0.2.0 to 0.15.0; my judgement from the first sentences of each):

| Layer | All 45 | 0.14 and 0.15 (16) | Examples |
|---|---|---|---|
| exact answers, orders, properties on small grids | 10 | 3 | energy of a model wave, growth beyond 1000, sign of the harmonics, size of merged boxes |
| one result everywhere: processor = card, resumed = straight, 1 = n threads | 8 | 7 | periodic grid on the GPU, six-field matter, stale centres in checkpoints, last bits of XCTS |
| the program's contract: faults injected, messages, reading back | 9 | 5 | solve that did not converge, run that ends without output, NaN over a good checkpoint |
| long runs against a paper, another code or a finer grid | 7 | 0 | collapse on levels, strain drift of `cce`, superradiance |
| a real card | 4 | 1 | AMD stack overflow, ROCm 10, new NVIDIA cards |
| real files of other programs | 2 | 0 | FUKA tables |
| packaging | 2 | 0 | lock file, links on crates.io |
| none: a reference or a text was wrong | 3 | 0 | F-mode reference |

12 of the last 16 belong to the second and third layer, which need no card and little time. Today's workflow has neither as a layer.

**The smallest workflow.**
1. *One result* (pull requests): the small run files, each on the processor and on the emulated card, straight and stopped once, with 1 and 4 threads; outputs and the kept checkpoint compared bit for bit. A run of 13 points takes less than a second.
2. *Contract* (pull requests): each kind of run with a state that is not finite, a full disk, a missing input, a solver that does not converge, a kill: status, message and the output's `result` are compared with a table.
3. *Small print* (pull requests, minutes): `--locked`, Rust 1.88, Python tests, script tests, actions fixed by checksum, `permissions: contents: read`.
4. Weekly and for tags: today's seven jobs and the whole emulated suite (2072 s on 12 threads of a desktop, by the 0.14.0 record).

**In this area**: the cluster tests use local workers and the good path only; the stand-in `cl/fake/ssh` (14 lines) reproduces TLS-6 and TLS-7 in seconds and can become a test. Nothing tests the statuses of `compare` and `run`, the guide's job, a second `text=` run, a commit label after an edit, or a record with a part of the cases.

**Environment variables.** None changes the physics of a normal build, and none is in the output's record.

| Variable | Effect |
|---|---|
| `RAYON_NUM_THREADS` | speed only (the results do not depend on it, by the project's rule) |
| `ROCM_PATH`, `ROEMER_HIP_ARCH` | which AMD library, which card type to compile for |
| `ROEMER_GIT_COMMIT` (when built) | the commit label itself |
| `ROEMER_HORIZON_DEBUG` | prints more |
| `ROEMER_CLUSTER_DIR`, `HOME` | where the cluster's state lies |
| `NR_REQUIRE_GPU` | tests: no card is an error |
| `NR_EMULATE_DEVICES`, `_GPU_MEMORY_GB`, `_THREADS`, `_FLAGS`, `CXX` | emulated card and tests only; `_FLAGS` are compiler flags and could change digits |

About 100 others are read by tests, examples and research programs only.

**Interface.** The recorded list of public Rust items has 1787 lines; in the core crate 402 functions, 98 structures, 412 public fields, 106 variants. Every new field or variant can break a user's program. For 1.0 I would promise the run file, the program, the output format and about 100 library items; the rest stays behind the feature `internals`.

## Rewrite notes
Line counts for the rewrite are my estimates.

| Part | Today | Rewrite | How |
|---|---|---|---|
| command line | 1319 | 550 | one table of commands: options, files read, files written, statuses. Parsing, help for each command, the question "may I write this file?" and the interface list come from it |
| comparison | 383 | 250 | `roemer compare A B` in the main program with statuses 0, 1, 2; used by the workflow, the cluster and users |
| cluster | 925 and vpn 235 | 700, a repository of its own | nothing in the solver needs it, and it has its own pace. One folder for each attempt, a lock, states written by renaming, one script file for the worker in place of texts put together. vpn/ goes: a page that names existing guides is enough. Windows workers only if somebody uses them |
| Python module | 993 | 450 | the program and the module call one function `run(file, options) -> outcome` in the library, which skips, replaces, chooses the device and writes the record; TLS-3 and TLS-12 cannot come back |
| release record | 383 and 33 | 250 | each suite writes its result as data (commit, checksum of the content, tests chosen and left out, hardware); the record joins these files. Today it reads logs made for people |
| interface list, address check | 629 | 500 | keep |
| card test scripts | 580 in three languages | 200 | one runner; the logic of test_day.sh (goes on after a stop, watches memory and time) is the best of the five |
| benchmark scripts | 3548 in 43 files | 1200 | keep the regression runner, the comparison with catalogues and the pictures; single studies and their judges move beside their results |
| release | by hand | 1 workflow | a tag builds crates and wheels, runs the suites that need no card, and publishes only what it built |

**Delete now:** collect_cluster.sh, run_paper_settings*.sh and judge_first.py (each served one study); the Windows card script, unless it is repaired.
**Order:** TLS-3, TLS-4 and TLS-5 first (small, and they protect the record of every result), then TLS-1, 2, 8 and 10 in one change of run.sh, then the workflow.

## Performance
Nothing here costs time in a run. Cargo.toml:31-32 sets `lto = "fat"` for the development profile too, and gives no reason: every build during development is linked like a release (READ, not measured). Not measured either: the time of a full build, which every new commit costs on each worker.

## Not checked, open questions
- Not run: a real ssh connection, Windows workers, a card, `check --measure`, the VPN scripts, site_build.py, `cargo install`, the published crates and wheels.
- Not read: cce_*.py, compare_catalogue.py, decomposition and domain models, bl_common_horizon.py, plot_*, render_*, srhd_*, tov_*, reweight.py, growth_rate.py, make_logo.py, the helpers in context_ai_assisted_development/, the last part of the guide's Python chapter.
- Licences and unmaintained crates among the 74 packages of Cargo.lock.
- There is no release record for 0.15.0 at this commit, although it was published from this code. Is it kept elsewhere?
