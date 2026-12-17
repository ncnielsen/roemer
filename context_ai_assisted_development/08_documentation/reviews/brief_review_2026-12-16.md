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
- **Pace:** keep each piece of reasoning short (a few minutes at most) and write a finding to the file as soon as
  it is supported, rather than thinking long before writing.
- **Budget:** the owner's weekly budget resets at 09:00 on 17 Dec. Write findings to the file as you go, so that
  the file is useful at whatever point you stop.

## One item at a time, with approval
Review **one numbered item at a time**, in the order below. When an item is done:
1. write its findings to the review file (its own section, headed with the item's number and name);
2. stop and report in a few lines: what you found (the most serious points first) and that the section is written;
3. **ask the owner for approval before starting the next item**, naming it. Don't start it until the owner says
   so. The owner checks the tokens spent between items and may stop, skip or reorder.

Start with item 1 only.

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
2. **The pump study: can the tornado appear at all?** (Give this its own section in the review.) The owner's
   original question, in `/home/ncn/git/tornado/template_Article.tex` (read only), is whether a ring of light
   sources fired in a rotating sequence can pump rotation into spacetime and make it accumulate, as a laser builds
   up light: a "spacetime tornado". The study is `studies/spacetime-pumping/` (README, `docs/`, `results/`,
   especially `results/phase_d/`, the run files in `runs/`, the analysis tools in `tools/`) and its pages on the
   website (`studies/spacetime-pumping/` in the site's folder). Its result so far: while the light passes,
   spacetime is dragged round with it, but nothing is kept once the pumping stops; at a faster pumping rate a
   transient grew from turn to turn, and whether that is physics or numerical error was left open when the study
   was paused (14 Dec). Evaluate independently:
   - **the physics:** from general relativity itself (frame dragging, the conservation of angular momentum,
     gravitational radiation, the order in ε at which any lasting effect could appear, energy conditions,
     known no-go results), can a lasting or growing rotation of spacetime arise from such a source at all? If
     yes, under what conditions (amplitudes, rates, geometry, a trapping or resonant mechanism) and at what
     order; if no, why not. Cite the literature you rely on.
   - **the method:** do the study's set-up (linear gravity and Z4c, the source model, the constraint-solved data,
     the measures J_z, L_z and the "storage" ν, the reference-run subtraction, resolutions and box sizes)
     actually test the question? Could the design miss the effect, or manufacture one?
   - **the results:** are the conclusions drawn so far supported, including the open transient-growth question
     (is the growth at the faster rate distinguishable from numerical error with the runs that exist)?
   - **the verdict and the next step:** your assessment of whether the tornado can appear, and the most decisive
     experiment or calculation, if any, that would settle it.
3. **Claims against evidence.** The website's text lives in `/home/ncn/git/NumericalSolutionWWW` (read only):
   `verification.html`, `studies/*/`, `features.html`, `index.html`. Check that every number and claim there is
   backed by a test, a log or a result file in the repository, and that nothing says more than the data show.
   Study 4 (`studies/neutron-star-merger/README.md` and the site's page) is the most recent and most at risk.
4. **0.10 branches before they are merged** (only if time allows): `origin/feat/grmhd-tables` (GRMHD with
   constrained transport), `origin/feat/m1` (M1 neutrino transport), `origin/feat/leakage`,
   `origin/feat/tabulated-eos`. Physics and numerics errors first.

## What you may want to know (facts, not conclusions)
- The benchmark (Study 4) is the binary of Cook et al. 2023 (LORENE, Γ = 2, 45 km). At three resolutions the runs
  went through the merger and the remnant collapsed (coarse t = 4806, medium t = 3424); a few hundred M later the
  runs stopped with non-finite values next to the black hole. The latest commit is a fix for that; it hasn't yet
  been run on the benchmark.
- The previous independent review (10 Dec) is in `REVIEW_analysis_2026-12-10.md` and `REVIEW_project_2026-12-10.md` at the repo
  root; the interface review is `context_ai_assisted_development/08_documentation/api_review_2026-12-16.md`.
  Don't repeat their findings unless they're still unfixed.
- The working notes, roadmap and decision log are in `context_ai_assisted_development/08_documentation/`
  (`roadmap_progress.md`, `distribution_plan.md`). `HANDOVER.md` describes how work is done.

## Output
Write one file: `context_ai_assisted_development/08_documentation/reviews/review_2026-12-16.md`.
For each finding:
- **severity**: `bug` (wrong results, crash, data loss), `claim` (text says more than the evidence),
  `risk` (likely to break, untested path), `nit`;
- **where**: `path:line` (and the branch);
- **what** is wrong, with the **evidence** (code quoted, a test you ran, a failing input);
- **suggested fix**, briefly.

Order the findings by severity, then priority area. End with a short list of what you checked and found sound,
and what you didn't get to. Write in plain British English; name other codes only as sources (papers), never as
targets.
