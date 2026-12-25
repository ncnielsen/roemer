# Handover

**Verification, state of 23 Dec 2026 (for 0.14.0): 65 checks, 47 passed, 16 failed, 2 not tested.** The failures listed under each release below are those known at that release. Failed checks and known faults come before new features (D70, D71; decisions in `context_ai_assisted_development/08_documentation/distribution_plan.md`).

**0.13.0 published 22 Dec 2026, 21:47** (six crates, PyPI both, tag v0.13.0 = ebc8f5e, guide-release moved, website live with a test record for every release). Gate: processor 758, emulated GPU 139, card 113/113, golden 22/22, integration 37/37 (2 h 58 min), Python 17. Memory validated at r = 30 only; superradiance validated narrowly (−4.73 % against 5 %); the magnetised merger still fails G2 and G4; the boson-star head-on not compared. The card needs about 5.5 h for one round of tests plus 3 h if new references are recorded. Next: 0.14 (verification, AMD, silent refusals: fix/silent-refusals-0.14) and 0.15 (one run on several GPUs: feat/multi-gpu, S1 to S6 done in emulation).

**0.12.0 published 21 Dec 2026, about 19:50** (six crates, PyPI both, tag v0.12.0 = 955035e, guide-release moved, website live: Verification by physics area, Scalability and performance, Studies by name). Gate: GPU suite 113/113, golden 19/19, integration 17/17, release suite 740+136. CCE validated; memory, superradiance, hyperboloidal experimental; boson-star collision not run. 0.13 in progress on branches (D44); merge them now (D29).

**0.11.0 published 20 Dec 2026, 21:38** (six crates, PyPI both, tag v0.11.0 = 5384f1f, guide-release moved, website live with all 8 studies). Gate: GH, excision (holes at rest), sGB and cosmology D30/D33 met (cosmology by the new criterion, the old miss stated); processor 702 + 134, card 111/111 + golden 19/19 + GF34, integration 17/17. Next: 0.12 (CCE vs SXS, superradiance, hyperboloidal experimental, cosmology fields ec395da, boson-star head-on at M/23).

**0.10.0 published 20 Dec 2026, 15:30** (PyPI both; tag v0.10.0 = 5893f6c; guide-release moved; website live with Studies 5, 7, 8 and the merger film). Tests: processor 654, emulated GPU 125, card 100 of 101 plus the fix's 1 + 40 + 19, integration test 17/17. **Known failures stated in the release: the magnetised merger's G2 and G4.** A rerun with p_cut = 0.04 runs on a rented H100 (log in roadmap_progress.md). Next: 0.11 (branch release-0.11-rc with fix/gh-three-resolutions and fix/mc-fall-back-last-step; two cosmology runs decide D33), website commit ca2e402 in the worktree NumericalSolutionWWW-010 holds Study 6's page for 0.11.

**0.9.3 published 17 Dec 2026, ~16:05** (keep_density option; five crates, PyPI both, tag v0.9.3, guide-release at v0.9.3, integration test 17/17). **0.9.0 published 16 Dec 2026, evening** (crates: numerical-relativity-tensor, numerical-relativity, -gpu,
-cluster, roemer; PyPI numerical-relativity and roemer; nr-run and nr-farm yanked; tag v0.9.0; guide-release at v0.9.0;
integration test 17/17). Next: 0.9.1 starts with a clean resolution series for Study 4 (then the rest-mass
investigation, review list B); 0.10 (merge the branches, review list C first: one run loop, one checkpoint format,
the extension registry, the neutrino-rate error 4.1 on feat/leakage and feat/m1).

**D38 (19 Dec 2026): iconia also hosts coding — a second session there runs the heavy coding helpers by `context_ai_assisted_development/08_documentation/handover_iconia_session.md`; coordination in `coordination.md`; the laptop session coordinates.** **D37 (19 Dec 2026): usage limit above 95 % while rented compute runs → alert the Author (what, price, stop time, checkpoint); the Author decides.** **D35 (19 Dec 2026): every long run has a watchdog (restart from checkpoint after a failure, log the cause, stop after repeats); nothing else on a GPU beside a running job; check running jobs regularly.** **D34 (19 Dec 2026): helpers' full test suites run on iconia via ~/runs/suite.sh BRANCH (main session); helpers run fast checks and push their own branch.** **D33 (19 Dec 2026): every new physics element is validated against a published paper by default; no paper → the Author decides about the element.** **Decisions D28–D32 (19 Dec 2026):** gate runs rented on community cards in parallel; the next version on branches while the current one is released; convergence tests on known problems for new modules gate each release; Study 2's resolution run replaced by TOV/fluid convergence tests; estimates in agent time. **Rentals (D27, 19 Dec 2026):** RunPod community cards by default (secure only when nothing fits, approved per run); balance $896.47, no top-up; beyond it Nebius spot. **Goal (D26, 19 Dec 2026): verify the code, not prove the papers right** — convergence on cheap problems with known answers for every module; paper reproductions are integration tests at coarse resolution, medium only when coarse misses, fine never by default. **Resolutions (D25, 19 Dec 2026):** coarse + medium by default; a fine run only when needed (convergence is the question, coarse and medium disagree more than expected, something unexpected, or a measured convergence order is required), each decided by the Author.

State of 13 December 2026, afternoon, written by the AI assistant before the user switched to a second account
(same laptop). Where this file and the code disagree, the code wins; say so to the user.

Renamed since (user decision D19, 15 Dec, release 0.9): the program `nr-run` is now `roemer` (crate `roemer/`,
`cargo build --release -p roemer`, binary `target/release/roemer`, same subcommands and flags) and `nr-farm` is
now the subcommand `roemer cluster …` (same commands; library crate `numerical-relativity-cluster` in `cluster/`,
state in `~/.roemer-cluster`); the older names below refer to them.

## Start here

**Performance numbers due January 2027 (check at every session start):** once several GPUs work, measure black holes at a finest
spacing of about 0.004 M (D56). Background in the private notes (roemer-private/correspondence). Remind the Author in the first
week of January if it isn't done.

1. Read the memory index (`~/.claude/projects/-home-ncn-git-tensor/memory/MEMORY.md`, loaded automatically in this
   project directory): machines, the user's decisions, strategy, study ideas, website structure. Private machine
   details live only there, never in this public repository. (If the new account uses its own config directory,
   the memory is not there: copy or link `~/.claude/projects/-home-ncn-git-tensor/`.)
2. Read `context_ai_assisted_development/08_documentation/roadmap_progress.md`: rules at the top, every item, the
   preliminary version plan (section "Version plan"), and the dated log at the bottom (newest first). The "roadmap
   loop" prompt continues from the first open item of the current version.
3. Literature watch: `context_ai_assisted_development/09_literature/` (weekly digest from the user's crontab,
   Mondays 07:13); triage new digests (adopt / watch / skip) and propose adopt items to the user.

## Working rules (the user's)

- After each step: tick it, log line, commit and push **both** repositories (this one and the website,
  `/home/ncn/git/NumericalSolutionWWW`, deployed only with `./deploy.sh`, which runs a link check; never edit inside
  `<!-- gen:… -->`, change the data or `build/build.py` instead).
- Ask before publishing to crates.io, before renting cloud GPUs (state card and price), before posting publicly
  under the user's name, before changing the user's stated principles or texts about them.
- GPU results must equal the processor's bit for bit; new GPU code comes with a test comparing every value.
- Public texts never name other codes as targets (parity is pursued through individual roadmap items).
- Never stop or touch production on iconia; stop only your own processes, by PID.
- Keep status messages short; the user often reads on a phone.

## Releases

**Packages at every release (from 0.9, D18):** publish the facade crate `roemer` and the facade PyPI package `roemer` with the same version as `numerical-relativity`, after it. **Website at 0.9 (D19, D20):** replace `nr-run` with `roemer` and "study plugin" with "extension" in features.html, get-started.html, index.html and data/capabilities.json and data/roadmap.json (the Study plugins milestone), and "run farm"/`nr-farm` with "cluster"/`roemer cluster` (crate `numerical-relativity-cluster`) in software.html, studies.html, features.html, data/roadmap.json, data/facts.json and the guide's farm chapter (docs/farm.html comes from the guide at the release tag), now that the program and the trait carry the new names. **At 0.9 only (D19):** after `roemer` is published, yank every version of `nr-run` and `nr-farm` (`cargo yank --version X nr-run`, same for nr-farm); no signpost versions.

**Website at every release (14 Dec 2026, after the milestone table was forgotten twice):** data/versions.json (status), data/news.json, data/capabilities.json ("since" and "now"), **data/roadmap.json (the milestones: their statuses, and each milestone's `versions` list, which fills the Milestones column of the versions table on roadmap.html; since 15 Dec there is no separate milestone table)**, build/facts.py (statistics), then deploy and check releases.html, roadmap.html and software.html.

**Release checklist addition (user decision 13 Dec 2026, roadmap 6r):** before publishing any release, run the
integration test on the RTX 4090 (`benchmarks/regression/run.sh`, about 3 h: R1 binary, star collapse, head-on) and
put its table (from the log in `benchmarks/regression/logs/`) into the release notes. Any deviation goes back to the
user unless it is an intended change; then record the new references (`NR_REGRESSION_RECORD=1`), check them, run once
more without recording, and say in the release notes what changed and why. The star and head-on references are still
to be recorded on the GPU (first run: `NR_REGRESSION_CASES=star,headon NR_REGRESSION_RECORD=1 benchmarks/regression/run.sh`,
compare with the `proposed` values from the older outputs, then rerun without recording).

**0.8.0 published 14 Dec, 19:40** (six crates, PyPI 0.8.0, tag v0.8.0, guide at v0.8.0, integration test 17/17). 0.8.1 = BSSN (branch feat/bssn-081); 0.9 in progress (5f, 5g on helpers; benchmark A, LORENE G2_I14vs14_D4R33_45km). Study 3 to move to studies/orbiting-binary/.

**0.7.0 published 14 Dec, 17:40** (six crates, tag v0.7.0, guide-release at v0.7.0, integration test 17/17 on the RTX 4090, log in benchmarks/regression/logs/). 0.8 in progress; branches to merge for 0.8: feat/adaptive-3d (3d+7f), feat/gpu-ctt-3w-b, feat/xcts-7d, feat/fields-output-7h (merged into 0.7 already), feat/farm-verify-3y-5, the B-form gauge helper (2g-b). Production GPU queue paused since 14 Dec 07:51 (decision D14, parity first); eight OOM-failed points rerun when it resumes.

**0.6.0 published 13 Dec, 22:00** (six crates, tag v0.6.0, guide-release moved to it, website deployed with Study 3). 0.7 in
progress: done on branches, to merge first: feat/spectral-id-2l (2l), perf/multigrid-3v-b (3v-b), perf/gpu-follow-3v-e
(3v-e, GPU tests passed on the 4090); helpers were working on 3v-f, 7c (0.7) and 7h, 3y-5, 7i (0.8) in worktrees under
.claude/worktrees/. 2g-b closed 17 Dec 2026: the R1 merger agrees with the paper to 0.4 M at r = 30 (its text says 40; review review_study3_2026-12-17.md).
PyPI: `numerical-relativity` 0.8.0a1 published 13 Dec, 23:45. ~/.pypirc holds the only PyPI key, scoped to the
project (the account-wide one is deleted, 13 Dec, 23:35); uploads still need the user's go.

(Older notes:)

0.5.0 published 13 Dec (six crates incl. nr-farm). **0.6 in progress on main** (preliminary scope: 2g, 2i, 2j, 2k,
3w-a, 7k, 7l). Done for 0.6: 2i (chains of refinement boxes per black hole, CPU+GPU, `[grid] chains_from`), 2j
(waveforms: `waves` observer, extrapolation, strain, `nr-run waves`), 2k spin part (`horizon_spin`, horizon columns
J_x..chi), 7k (study tags), 7l. The CHANGELOG's "Unreleased"
section lists everything. Before releasing 0.6: finish 2g (below), update the website's `data/capabilities.json`,
run all tests (workspace on the laptop, GPU crate on iconia), then ask the user. **At every release** (since 13 Dec):
the website's guide is built from branch `guide-release` (worktree `../tensor-guide`): merge any fixes on it into
main, then `git branch -f guide-release vX.Y.Z`; set the version's status in the website's `data/versions.json`
("Released …", the next one "In progress"); deploy refuses a guide branch older than the latest tag.

## Where things stand

**2g, the binary** (`studies/orbiting-binary/results/binary_p13808.md`, not R1 after all: see 2g): the first equal-mass binary merged on the GPU
(R1 Bowen–York data, chains of boxes, 1 h 55 min): remnant χ = 0.6875 (Scheel et al. 2009: 0.68646), mass 0.8%
high, E_rad 3.4%, mass balance 0.999. Left: a resolution series; the (2,2) waveform against a catalogue waveform;
check R1's parameters against Brügmann et al. 2008; in the next run search the individual horizons one level
coarser (`level = 6`, they outgrow the finest box) and put the constraint observer in a shell outside the holes.

**2k, rest:** approximate Killing vector for distorted horizons, multipoles, balance against the radiation.

**3w-a:** overlap the next point's initial-data solve with the current GPU evolution.

**Study 2, unstable neutron star** (`studies/unstable-star-collapse/`, website studies/unstable-star-collapse/):
migration (period ≈ 130) and collapse (kick threshold 0.003–0.006, horizon mass 0.6% above the star's) done at one
resolution. The finer collapse run (193³, `runs/collapse_vm001_h0125_box12.toml`) and the RTX 4090 speed
measurement (GP4) are **queued on iconia** behind production: waiter process 83184 there waits for production's
GPU queue (PID 11289) to end, then for no nr-run, then runs GP4 (log `~/runs/gp4_rtx4090.log`) and the collapse run
(`~/runs/collapse_vm001_h0125_box12/`). When they finish: put the 4090's ns per point into `gpu/devices.json`, add
the collapse convergence to the study.

**GPU survey:** 30 models tested bit for bit (RTX A6000 added 13 Dec; $0.27 on RunPod). Still untested and out of
stock on RunPod today: RTX PRO 5000 Blackwell, 3090 Ti, 4080, 3080 Ti, 4070 Ti; the B300 could not be created all
day (community cloud, approved at $6.94/h; the retry job was stopped at the switch). RunPod: no pods, balance $7.15.

**Website (restructured 13 Dec, all user-approved):** menu "Software" (was Package) with six tabs: Overview, Get
started, Features (`data/capabilities.json`), Comparison (`data/comparison.json`), Supported GPUs
(`gpu/devices.json`), Releases and citing. Studies overview generated from `data/studies.json` with a faceted tag
filter (any within a group, all across groups). Stylesheet links carry a content fingerprint (cache busting).
Privacy policy and terms cover only the websites (the user's Google-sign-in app is personal: no mention). About:
the AI's share updated (390 of 438 commits); "Digital sovereignty" reworded by the user's choice (free software
wherever we can, proprietary services named).

## Open questions for the user

None pending. Possible next proposals: the 2g resolution series (two more runs, a few hours each on the 4090 next
to production), then release 0.6.
