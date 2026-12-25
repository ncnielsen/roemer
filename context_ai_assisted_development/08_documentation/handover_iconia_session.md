# Handover for the coding session on iconia (19 Dec 2026)

Written by the main session (on the laptop) for a second AI session that the Author starts on iconia, the 32-thread
machine with the RTX 4090. Read this file first, then `HANDOVER.md` and the decision log in
`distribution_plan.md` (D1–D37). The software is **Roemer** (repo github.com/ncnielsen/roemer, checkout at
`~/git/tensor` on the laptop; on iconia make your own clone, e.g. `~/git/tensor-ic`). The Author is
Niels Christian Nielsen, the sole author; call him "the Author" in study texts.

## 1. Why this session exists, and the roles
- The laptop has 8 threads; helpers there wait on compiling and testing. iconia has 32 threads and 122 GB.
- **This (iconia) session hosts the heavy coding helpers**: physics modules, ports, convergence tests — work whose
  time goes to `cargo build` and tests.
- **Every study has its own website page, and every study and benchmark at least one film where it makes sense** (D39,
  D40): give their run files a `fields` observer before the first run. The laptop session renders films and writes pages.
- **Documentation describes the present** (D41): no old names or version history in the guide, READMEs or crate docs; changes go in
  the changelog, with exact old-to-new lists.
- **Questions to the Author go through the main session** (the Author, 20 Dec 2026). Do not ask the Author in your own
  session, and do not wait there for a yes. Post the question in `coordination.md` with "QUESTION FOR THE AUTHOR", the
  options, your recommendation, and what is blocked until the answer; go on with other work. The main session asks and
  posts the answer. Where it can decide itself (order of work, use of the card, how to test), it just answers. Only
  if the Author writes to you first do you answer directly; then post any decision made there in `coordination.md`.
- **The main session (laptop) coordinates**: the Author's decisions, rentals (RunPod/Nebius), merges into main,
  releases (crates.io, PyPI, the website), and the plan. It can see iconia by ssh; you cannot see the laptop.
- **Merges into main and releases are the main session's.** You commit on your branches and push them
  (`git push origin <branch>`, never main, never force-push someone else's branch). Then write a line in the
  coordination file (section 3).

## 2. Rules that apply to everything (decided by the Author; do not change them)
- **Naming (public text):** no company or AI model names anywhere in the repository, website, papers or studies
  ("an AI assistant"). A review is "by the Author with the assistance of an AI". Git commit trailers are separate:
  end every commit message with
  `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` and
  `Claude-Session: https://claude.ai/code/session_01GNHhqbvMUTpcp5zYxjAyW9`
  (or your own session's link if the harness gives you one).
- British spelling; "software", not "package"; never name other codes as targets (only as sources).
- **Never print or commit tokens or keys** (~/.pypirc, ~/.pypi-roemer-token, ~/.ssh/*, ~/.nebius). Ask the Author
  before publishing (crates.io, PyPI), renting GPUs, posting publicly, or any outreach.
- **iconia rules:**
  - **Nothing may use the GPU beside a running GPU job.** Before any GPU use check `nvidia-smi`; run CPU test suites
    with `CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES=` (the GPU crate's tests use the card when one is visible).
    A test suite beside a run crashed a production run twice before (12–13 Dec; and it was blamed wrongly on 19 Dec).
  - CPU jobs at `nice -n 19`; stop only your own processes, by PID. **Never `pgrep -f` / `pkill -f`** (they match
    their own command line and have killed shells here).
  - Long runs (D35) get a watchdog: restart from the latest checkpoint after a failure, log the cause, stop after
    repeats. Example: `~/runs/fr_watch.sh`.
  - Keep logs and scripts under `~/runs/`; job scripts started with `setsid nohup ... &`.
  - Real time from `date`, never estimated.
- **Decisions that shape the work** (all in `distribution_plan.md`):
  - D23/D25/D26: the primary goal is to **verify the code**. Convergence at the expected order on cheap problems with
    known answers, for every module (D30: part of each release's gate). Paper reproductions are integration tests at
    coarse resolution; medium only when coarse misses; fine never by default.
  - **D33: every new physics element is validated against a published paper's results** (numbers looked up in the
    paper, never from memory). No paper found → stop and report it; the Author decides.
  - D29: the next version's code goes on branches with **new code in new files**, merged only after the current
    version is published.
  - D32/D36: estimates in agent time; status as three tables (coding, computing, releases).
  - D34: full test suites on iconia via `~/runs/suite.sh BRANCH` (CPU workspace suite minus the Python crate, and the
    emulated GPU suite `-p numerical-relativity-gpu --features emulate`; GPU hidden; status in
    `~/runs/suite_<branch>.status`). You may run it yourself for your branches now that you are on iconia.
  - Golden set must stay unchanged unless the Author accepts a change: `solver/tests/golden_runs.rs` (20),
    `gpu/tests/golden_gpu.rs` (19, emulated), `run_loop`, `legacy_fixtures`, `identity_v1_golden`,
    `identity_v2_golden`, `fluid_options_golden`, registry tests.
- Helpers you start: brief them with the goal, these rules, the branch, and "at most N threads" (iconia: 6–8 each,
  so 3–4 helpers fit beside a GPU run's needs), `CARGO_TARGET_DIR` inside their worktree.

## 3. Coordination with the main session
- File: `context_ai_assisted_development/08_documentation/coordination.md` in the repo (create it if missing).
  Append one line per event, newest first: `YYYY-MM-DD HH:MM  iconia|laptop  <branch>  <what>` — started, pushed,
  suite green/red, blocked, needs the Author. Commit and push it to main **only this file** (small commits; pull
  before push). The main session reads it at every check.
- Before starting work, check the file and the branch list (`git ls-remote --heads origin`) so the two sessions
  never work on the same thing.

## 4. State on 19 Dec 2026, ~06:30 (Saturday)
**Releases:** 0.9.3 published (17 Dec). **0.10** in its last steps: published target Sunday 20 Dec evening.
0.11 target Mon 21–Tue 22 Dec; 0.12 Wed 23–Thu 24 Dec.

**0.10 (on main or about to be merged; handled by the main session):** run loop, registry, all physics ports,
keep_density default, B6–B8 and B11 cleanup, FUKA 3.0 adoption, frontier study (Wen et al. 2026) coarse run
— now on a rented L40S (the merged common box needs more than the 4090's 24 GB). Still running on the laptop:
B5 (error enum) → B9 (module groups, last), the fluid prolongation fix (WENO-Z order at refinement boundaries),
the out-of-core trees port. D30 convergence tests: second set merged; first set (branch
`worktree-agent-a7c38f0c84cfbbfdb`) waiting for its suite.

**0.11 and 0.12 — the work this session is best placed to take over or continue:**

| Branch | Item | State 06:30 | Next |
|---|---|---|---|
| `feat/gh-excision` | 7b generalized harmonic (chosen to extend to scalar–Gauss–Bonnet in modified harmonic gauge) + 2n excision | a laptop helper is working on it, not yet pushed | when pushed: suites here; then **5k scalar–Gauss–Bonnet** on top (East & Ripley arXiv:2011.03547; Kovács & Reall arXiv:2003.08398), convergence tests + a paper reproduction (D33) |
| `feat/cosmology` | 7g FLRW, tensor modes (orders 3.9–4.0), FLRW exterior (experimental) | done, pushed (e82dc0d), suite queued | **D33: the papers' spectra at 256³ on the 4090** (arXiv 2612.13329 / 2612.13345, Fig. 1) when the GPU is free |
| `feat/cce` | 2m Cauchy-characteristic extraction (0.12) | a laptop helper is working on it; pushed at 69239fa | suites here; then superradiance and hyperboloidal (experimental) after 0.11's excision |

Ask the main session (via the coordination file) before taking over a branch a laptop helper is still writing.

**Rented compute right now:** RunPod community L40S pod `403ihxlrb18zph` ($0.79/h, stops at 20 Dec 12:16 UTC) —
the main session owns it. Do not touch rentals.

## 5. Practical
- Rust toolchain: `. ~/.cargo/env`; cmake 3.31 at `~/opt/cmake-3.31.6-linux-x86_64/bin`; spack in `~/opt/spack`
  (MUMPS for FUKA 3.0, env `~/opt/fuka3-env`); FUKA 3.0 at `~/fuka/fuka3`, FUKA 2.4.5 + patch at `~/fuka/fuka-apr`;
  APRLDP table at `~/frontier-bns/tables/`; GRHayL at `~/fuka/grhayl-install`.
- Existing clones: `~/git/tensor` (old, has local changes — don't use), `~/git/tensor-c4` (release tests),
  `~/git/tensor-suites` (suite runner). Make your own.
- Website repo is on the laptop only; you don't deploy.
