# Run-file format 4 in 0.17: plan and criteria

27 December 2026, branch `rebuild/run-file-format-4-0.17` from `try/step3-0.17` (d8e32dba). Written before any code.
The design is `design_run_file_format_4.md`, accepted by the Author (D123, D133). This file holds the order of work, the criteria, and the choices where the design is silent.

## 1. What is there

| Where | Count |
|---|---|
| Run files in the repository (`*.toml` with `format = 3`) | 216: verification 155, benchmarks 29, research 4, `every_key/` 27, `solver/tests` 1 |
| Rust files with run files in their text | 78, a part of them still in format 2 |
| Pages in Markdown that users read | 14 (guide 9 pages, READMEs 3, changelog and design notes not converted) |
| Python files | 5 (3 of the module, 2 tools that write run files) |

Two design counts differ (177 and 28): files were added by 0.16 after the design was written.

## 2. Order

1. **The reference.** The program of d8e32dba writes every setting it reads from every file, with defaults filled in. It is kept outside the repository.
2. **The table of keys** gets the new names, places, types and required keys; versions of defaults; systems; paths; names with a prefix for extensions. One reader for all systems. The readers of formats 2 and 3 and the upgrade 2 → 3 go in the same step.
3. **The files.** A script converts them; it is used once and is not kept in the repository.
4. **The proof** (criteria 1 to 3).
5. **Texts in tests, examples, guide, READMEs, help, Python; the recorded interface lists.**
6. **Output and checkpoints:** full text and checksums of inputs in the output; a finished run is skipped only with the same values and inputs, for every system (RUNL-3, RUNL-12); the identity holds values after defaults and inputs by content;
   refusals name the key and the command that works (RUNL-13); `[checkpoint] minutes`; times of output from the start and not from a sum (RUNL-5).
   Readers of checkpoints of 0.16 and older go, since none of those can be continued (design 4.10).
7. **Two changed defaults for `"0.17"`**, one commit each: `[gauge] initial = "pre_collapsed"` for holes, `gamma0 = 1/mass` with `formulation = "gh"`. No others.

## 3. Criteria

1. **Same settings.** Every one of the 216 files gives, converted, the same settings as its format-3 file, bit for bit and key by key, defaults included. The names in the comparison are translated by a table; the values are not.
   Files whose data are not here are compared without the data, and are counted separately.
2. **Nothing dropped.** For every key that stood in an old file: changing its value changes the converted file, or the removal is listed with its reason. Every default that a converted file now writes out has the value the old program used.
3. **The full file.** `roemer check --full` of every file is itself a run file that gives the same settings and the same identity, with no default left out except those computed from the data, which stand there as comments.
4. **Refusals.** Each kind of refusal of design 4.7 has a test that finds the name of the key in the message. A file with three errors names all three. A file of format 3 or 2 is refused and the message names release 0.16. An unknown key in any table of any file of `every_key/` is refused by name.
5. **Defaults have versions.** A test with an invented later default: an old file keeps the old one, `roemer check` tells of the new one, a `defaults` newer than the program is refused.
6. **Runs.** The short regression runs (`golden_runs`, 22 on the processor) give the recorded digests. If a digest covers text of the run file, the comparison is made without that text and this is said. No digest is recorded anew before the coordinator has the list.
   Old and new program give the same outputs, to the last bit, for one small run of every system.
7. **Checkpoints.** For every system: stop, continue, same output as without the stop. A run goes on when only comments, order, written-out defaults, `[device]`, `[checkpoint]` or the place of an input file differ. With a changed value the refusal names the key and a command; with a changed input file it names the file.
8. **Finished runs** of every system are not computed again, and are when an input file has changed.
9. **Paths** count from the run file's folder; `roemer check` works for a file whose data are not there and says what was not checked; `roemer run` refuses it before anything is computed.
10. **No old names** left: `inventory.py --record --rust` run and its lists read through; the guide's page of keys is written from the table; a search for the old names in guide, READMEs, help, Python and examples finds none.
11. **All tests** that ran before run now, on the processor; the whole workspace compiles with all targets without a warning. What was not run is listed.

If criterion 1, 2 or 6 fails for a reason that is not a mistake of the conversion, work stops and the coordinator is asked.

## 4. Choices where the design is silent or two texts disagree

| # | Point | Choice |
|---|---|---|
| 1 | Sections 6 and 7 speak of `roemer upgrade` | A script, used once (section 8, D65). `roemer upgrade` goes. The refusal names release 0.16 |
| 2 | 4.5 calls `"sommerfeld"` the default of `gh`; the program of 0.16 takes `"fixed"` for a hole at rest | As the program does (the repair the design waited for is in 0.16) |
| 3 | `r0` of the horizon search is required "for a hole"; stars that collapse are not named | Required for both: it is a length |
| 4 | `eta` and `kappa1` are required (question 2) | Where they act. With `cowling`, a shift without `eta`, or a formulation without damping they are refused as keys without effect, as now |
| 5 | Defaults computed from the data, in the full file | A comment with the rule, not a key |
| 6 | Where the table of an extension stands | `[extension.NAME]`; further tables of the same extension inside it |
| 7 | How an extension names the files it reads | By the type of the key (`File`): the reader finds the file from the run file's folder and its content is part of the identity |
| 8 | Oldest version in `defaults` | `"0.16"` |
| 9 | Names inside the library (`PunctureSpec::mass` and others) | Stay. The format changes, not the library |
| 10 | Branching of universes, `gh` and `sgb` | Decided in step 6: with a test if it is natural and cheap, else a refusal that names the system |
| 11 | RUNL-4, RUNL-14, RUNL-15 | Not in the design: listed in the report, not changed |

## 5. Outcome (27 December 2026)

| Criterion | Result |
|---|---|
| 1 Same settings | 216 files read. 203 give the same settings. 11 differ only in `k` and `gamma` of stars with a table or a piecewise polytrope, which nothing reads (old defaults 100 and 2, now 0). In 1 `points = 4` of tracers is `[4, 4, 4]`. 1 (`every_key/star_leakage.toml`) was refused by the old reader |
| 2 Nothing dropped | 5266 values changed one at a time; all show but 24 without effect: `mhd = true` (now the table itself), `exterior`, `placement`, `boundary` with words that did not exist, `radii` and `n_theta` with leakage |
| 3 The full file | passes for every run file of the repository |
| 4 Refusals, 5 versions of defaults | pass |
| 6 Runs | 17 of 18 regression runs give the recorded digest. `branch_courant` differs by the attribute that holds the run file's text and by nothing else; not recorded. Old and new program: every file of `every_key/` that both run gives the same bits. `stars_piecewise` stops in both alike; the files that need data or a card were not run |
| 7 Checkpoints, 8 finished runs | pass for every system |
| 9 Paths and absent files | pass, after a repair: `roemer check` stopped with a panic at a table that was not there |
| 10 No old names | pass, but for five comments in `solver/src/mesh`, left to the work on the step |
| 11 All tests | the workspace compiles without a warning of the compiler. Here only the tests that read run files were run, on the processor and with the emulated card, the long ones up to a time limit; the whole suite runs on the large computer |

An example is a program of its own: `gpu/examples/stationary_trumpet.rs` compiled and could not read its files, until its name followed format 4. The search for old names does not find that; running each program that reads run files does.
