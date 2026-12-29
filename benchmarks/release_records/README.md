# The test records of the releases

One file for each release, `<version>.json`: what was tested, on what hardware, how long it took and what came out. The
website shows them, one page for each release. `benchmarks/tools/release_record.py` builds a record from the suites' logs. The only
date in a record is the release's. The commit numbers are those of the public history as it stands since 25 December 2026; the logs
keep the numbers that the programs printed.

## Making a record

```sh
R=benchmarks/tools/release_record.py
python3 $R add 0.13.0 --name "Processor suite" --command "cargo test --workspace --release" \
    --processor "PROCESSOR" --threads 32 --commit COMMIT --log suite_cpu.log
python3 $R add 0.13.0 --name "Release integration test" --command "benchmarks/regression/run.sh" \
    --log benchmarks/regression/logs/release_0.13.0.log       # card, driver and commit are in the log
python3 $R released 0.13.0 YYYY-MM-DD
python3 $R show 0.13.0
python3 $R check 0.13.0                                       # complete, and every suite passed?
```

`add` puts one suite into the record and replaces a suite of the same name. It reads the output of `cargo test` and of pytest, and
the logs of `benchmarks/regression/run.sh`. `--log` takes several files when a suite was run in parts. For a log without a `# git`
or `# GPU:` line, give `--commit` and `--card`. `check` wants six suites, by these names: Processor suite; GPU suite, emulated; GPU
suite on the card; Golden runs on the card; Release integration test; Python packages. Others may be added. "Golden runs" is the name of the
regression tests in the records and the code; the website shows it as "Regression tests on the card".

**A test that failed and was repeated, and a part that was stopped,** count only when they are named; no log is edited:

```sh
python3 $R add 0.15.0 --name "GPU suite on the card" --command "COMMAND" --card "CARD" --commit COMMIT --log part3/*.log \
    --stopped part1.log "Why it was stopped" --repeat module::test repeat.log "Why it failed at first"
```

- `--repeat TEST LOG WHY`: the test must have failed exactly once in the suite's logs and have no other result there. If it passed in `LOG`, it counts as passed; its first result and the reason stay
  in the record (`repeated`) and in the note. If it failed again, or something else in `LOG` failed, the suite has failed. There is one repeat for each test. If several test programs of the suite have a test of that
  name, write `"TEST in tests/x.rs"`.
- `--stopped LOG WHY`: a log of one test program without its last line. Its tests are counted from their single lines, each test once in the suite. A test without a result there needs one in another
  log, and all tests that the part announced must have a result somewhere; otherwise the suite has failed. Its time is not known and not counted.

The tool writes the sentences into the note itself, and `check` fails if they are taken out.

For an earlier release whose logs were not all kept, say so for each missing suite:

```sh
python3 $R not-recorded 0.11.0 --name "GPU suite on the card" --why "The log was not kept."
```

Such a record is partial: `check` lists the suite as not recorded and fails, so a new release cannot pass this way. `add` for the same
name removes the entry.

A suite counts as failed when a test failed, when a test program started and gave no result (a crash or a cut log), when the log
says so (a nonzero exit status, a tree with uncommitted changes), or when a quantity of the integration test did not pass.

## The format

| Key | Meaning |
|---|---|
| `format` | 1 |
| `version` | the release, `X.Y.Z` |
| `released` | the release date, `YYYY-MM-DD`; `null` before the release |
| `suites` | the list of suites |
| `not_recorded` | only in a partial record: the suites without a log, each with `name` and `why` |

Each suite:

| Key | Meaning |
|---|---|
| `name`, `command` | what ran |
| `commit` | the tested commit; `null` if it is not known |
| `hardware` | `processor` and `threads`, or `card` (and `driver`); what is not known is left out |
| `passed`, `failed`, `ignored` | the numbers of tests |
| `wall_time_s` | the test programs' running time in seconds, without compilation |
| `verdict` | `passed` or `failed` |
| `problems` | only if there are any: why it failed, beyond failed tests |
| `note` | only if given (`--note`): what a reader must know, for example that the log does not name the commit |
| `repeated` | only if there are any: the tests that failed at first and were repeated, each with `test`, `first` (`failed`), `repeat` (`passed` or `failed`), `wall_time_s` of the repeat (not in the suite's time) and `why`. One that passed counts in `passed` |
| `stopped` | only if there are any: the parts that were stopped, each with `passed`, `failed` and `ignored` (what it adds to the suite's numbers), `without_result` (tests that were cut off there) and `why` |
| `cases` | integration test only: each simulation's `name` and `wall_time_s` |
| `quantities` | integration test only: the list of measured quantities |

Each quantity:

| Key | Meaning |
|---|---|
| `case`, `name` | the simulation and the quantity, as in `benchmarks/regression/reference.toml` |
| `reference`, `value` | numbers; `reference` is `null` if none is recorded, `value` is `null` if it could not be measured (`error` says why) |
| `tolerance`, `tolerance_kind` | the largest difference allowed, `relative` or `absolute` |
| `verdict` | `passed`, `failed` or `no reference` |
| `paper` | only for a comparison with a paper: which number of which paper the reference is |

The log's table rounds the tolerance to one digit; the exact one and `paper` come from `reference.toml` (`--reference`: the file at the
tested commit, for a record of an earlier release).

The tool's own tests: `python -m pytest benchmarks/tools/test_release_record.py`.

## Which tests a small release needs

The choice (decision D154) follows from the changed files and from whether a program for graphics cards has changed. This command gives both, for two commits:

```sh
python3 benchmarks/tools/compare_card_programs.py v0.17.0 HEAD     # neither a card nor its compiler is needed; about four minutes on a laptop
```

It names the programs that are changed, new or gone, for NVIDIA and AMD cards, and the changed source files, and keeps the texts and their differences. Exit code 0: every program and the
compiler settings are the same; 1: they are not; 2: the two commits could not be compared. It does not choose the tests. Its own tests:
`python -m pytest benchmarks/tools/test_compare_card_programs.py`.
