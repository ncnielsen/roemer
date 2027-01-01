# Handover

State of 1 January 2027. Where this file and the code disagree, the code wins. The earlier text, with the notes on every release up to 0.13, is in the history of this file (`git log -p HANDOVER.md`).

## Where things stand

- **Published: 0.18.0**, 1 January 2027, 00:34 (tag `v0.18.0`): crates.io `roemer`, `roemer-core`, `roemer-gpu`; PyPI `roemer`. One missed criterion is on record, the cost of matter. What was tested: `benchmarks/release_records/0.18.0.json` and `release_0.18_test_record.md` in `context_ai_assisted_development/08_documentation/`.
- **Under way: 0.19**, the mergers of neutron stars and twelve small checks (D155, D160, D162), branch `next/0.19`. The guide on `main` was regrouped after that branch left it (D171).
- **Beside it: the failed checks**, all at once (D165), each on its own branch `verify/…-other-code-0.19` with a `PLAN.md` under `verification/side-by-side/`.
- **After it: 0.20**, the comparisons that still fail (D159). Then 1.0.
- **Repairs of 0.18** go out as 0.18.1; what such a small release tests is D154.

## Read first

All in `context_ai_assisted_development/08_documentation/`:

1. `distribution_plan.md`: every decision of the Author, D1 to today. A decision there goes before any older text.
2. `coordination.md`: the log of the two sessions (laptop and GPU computer), newest line first. Read it before starting anything on a shared card, and write there what you start.
3. The plan of the version under way.
4. `release_0.18_checklist.md`: the steps of a release, in order, with the commands. The next release starts from a copy of it.
5. `design_run_file_format_4.md` for run files, `plan_multi_gpu.md` and `plan_stars_many_gpus.md` for several cards.

The website's data say what passed and what failed against papers and other codes; the page "Verification" is made from them.

## Repositories

| What | Where |
|---|---|
| The code | this repository; work happens on branches in worktrees, `main` holds plans, decisions and released code |
| The user guide | `docs/guide`; the website shows the branch `guide-release`, moved at every release |
| The website | its own repository; texts in the pages and `data/`, never inside `<!-- gen:… -->`; `./deploy.sh` checks and uploads |

## Rules that hold always

- **Failed checks and faults come before new features** (D70, D71).
- **Criteria are committed before the run they judge.** A miss stays on record; no criterion is loosened after it.
- **A failed or puzzling physics result is first run in another code, on two spacings** (D121); something that passed once is compared with the last version of Roemer that passed (D138).
- **Nothing is copied from other codes.** Who has read a part of one does not write ours (D101).
- Processor and card give the same bits; new code for cards comes with a test that compares every value.
- New stored reference values need the Author's yes.
- A branch is merged when its whole suite has passed (D34).
- One job on a card at a time. Stop only your own processes, by their number.
- Ask the Author before renting anything, posting anything in public, or changing the principles on the website.
- A release goes out as soon as it is approved and its tests have passed; it never waits for a date (D79).
- After a release: read the live Verification pages (D51), add the test record (D54).

## The layout of the code

`solver/` is `roemer-core`, `gpu/` is `roemer-gpu`, `roemer/` the program, `python/` the Python package. The layers inside `roemer-core` and the test that guards them: `docs/guide/src/design.md`. The equations for cards are written once in Rust and printed as programs: `solver/src/spacetime/card.rs`, `gpu/src/stages.rs`.
