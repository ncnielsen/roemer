# Brief: independent review of Roemer before release 0.9 (16–17 Dec 2026)

You're reviewing **Roemer**, open-source numerical-relativity software in Rust (Z4c/CCZ4/BSSN spacetime,
GRHD fluids, mesh refinement, CUDA/HIP GPU kernels that must match the processor bit for bit). The repository is
`/home/ncn/git/tensor` (GitHub ncnielsen/roemer). The owner is the sole author; another Claude session wrote
most of the recent code. You're the second pair of eyes: read the code and the results yourself, and don't
trust the commit messages, changelog or logs as evidence that something is correct.

## Rules
- **Read-only.** Don't edit, commit, push, publish or create branches. The one exception is writing your review
  file (below).
- **No ssh, no network jobs, no GPU.** Don't touch the machines `gpu`/iconia or any rented card; production runs
  there must not be disturbed. Running `cargo test` or `cargo clippy` locally on the laptop is fine (at most 4
  threads; set `CARGO_TARGET_DIR` to a directory under `/tmp`, and use `git worktree add /tmp/review-09
  origin/release-0.9-rc` to check out the code without touching the main checkout).
- **Budget:** the owner's weekly budget resets at 09:00 on 17 Dec. Work in priority order, and write findings to
  the file as you go, so that the file is useful at whatever point you stop.

## What to review, in priority order
1. **The 0.9 release candidate**, branch `origin/release-0.9-rc` (compare with tag `v0.8.2`):
   - fluids on refined grids: `solver/src/runner/refined_fluid*.rs`, `solver/src/fluid*`, refinement-tree code;
     the matching GPU code in `gpu/src/fluid_tree*` and the CUDA source strings;
   - the remnant's collapse to a black hole: covered-cell resets, strong-field resets, excision of the fluid
     inside the horizon, the horizon search that follows the hole, the zeroed non-finite fluxes, the cold
     recovery's Lorentz-factor cap, the failure snapshot (latest commit on the branch). Are these physically
     sound and cited correctly, or do they hide real errors?
   - branching from a checkpoint (`solver/src/runner/branch.rs`) and the checkpoint identity: can a run resume
     or branch under a configuration it shouldn't?
   - the interface after the cleanup: the program `roemer` (`roemer/src/cli.rs`), run files
     (`solver/src/runfile.rs`), the `[fluid]` tables, extensions. Consistency, misleading names, errors that
     should be refused but aren't.
2. **Claims against evidence.** The website's text lives in `/home/ncn/git/NumericalSolutionWWW` (read only):
   `verification.html`, `studies/*/`, `features.html`, `index.html`. Check that every number and claim there is
   backed by a test, a log or a result file in the repository, and that nothing says more than the data show.
   Study 4 (`studies/neutron-star-merger/README.md` and the site's page) is the most recent and most at risk.
3. **0.10 branches before they are merged** (only if time allows): `origin/feat/grmhd-tables` (GRMHD with
   constrained transport), `origin/feat/m1` (M1 neutrino transport), `origin/feat/leakage`,
   `origin/feat/tabulated-eos`. Physics and numerics errors first.

## What you may want to know (facts, not conclusions)
- The benchmark (Study 4) is the binary of Cook et al. 2023 (LORENE, Γ = 2, 45 km). At three resolutions the runs
  went through the merger and the remnant collapsed (coarse t = 4806, medium t = 3424); a few hundred M later the
  runs stopped with non-finite values next to the black hole. The latest commit is a fix for that; it hasn't yet
  been run on the benchmark.
- The previous independent review (10 Dec) is in `REVIEW_fable.md` and `REVIEW_project_fable.md` at the repo
  root; the interface review is `context_ai_assisted_development/08_documentation/api_review_2026-12-16.md`.
  Don't repeat their findings unless they're still unfixed.
- The working notes, roadmap and decision log are in `context_ai_assisted_development/08_documentation/`
  (`roadmap_progress.md`, `distribution_plan.md`). `HANDOVER.md` describes how work is done.

## Output
Write one file: `context_ai_assisted_development/08_documentation/reviews/fable_review_2026-12-16.md`.
For each finding:
- **severity**: `bug` (wrong results, crash, data loss), `claim` (text says more than the evidence),
  `risk` (likely to break, untested path), `nit`;
- **where**: `path:line` (and the branch);
- **what** is wrong, with the **evidence** (code quoted, a test you ran, a failing input);
- **suggested fix**, briefly.

Order the findings by severity, then priority area. End with a short list of what you checked and found sound,
and what you didn't get to. Write in plain British English; name other codes only as sources (papers), never as
targets.
