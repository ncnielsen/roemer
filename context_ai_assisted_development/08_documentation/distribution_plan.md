# Distribution plan: packaging, documentation and versioning of the Rust code

**Status:** planning only, nothing implemented yet. Living document: update the decisions
log (section 1) whenever the user supplies a decision. Created 10 Dec 2026; last updated
10 Dec 2026 (D3 leaning, related crates).

---

## 1. Decisions log

Fill these in as the user decides; each one unblocks the steps that name it.

| # | Decision | Status | Value | Date |
|---|---|---|---|---|
| D1 | Licence (dual MIT/Apache-2.0, the Rust default, or GPL for copyleft) | **decided** | `MIT OR Apache-2.0` for the code (LICENSE, LICENSE-MIT, LICENSE-APACHE; `license` in every Cargo.toml) and for the website source (relicensed from GPL-3.0; footer and terms updated) | 10 Dec 2026 |
| D2 | Make the code repo public again (needed for crates.io and docs.rs) | **decided** (user, 10 Dec): make the code and website repos public. Before that, private details (a third person's name and schedule, home Wi-Fi name, LAN addresses, sudo rule) were removed from current files; their removal from git history awaits the user's choice | | 10 Dec 2026 |
| D3 | Crate name family | **decided** | `numerical-relativity` (core, was `solver`), `numerical-relativity-gpu` (was `gpu`), `numerical-relativity-tensor` (was `tensor-core`); `legacy` stays unpublished | 10 Dec 2026 |
| D4 | Name of the installable program | **decided** | `nr-run`, in its own crate `nr-run` (free on crates.io) | 10 Dec 2026 |
| D5 | Publish on crates.io, or GitHub releases only | **done** | Published 11 Dec 2026, 00:34 UTC: `numerical-relativity`, `numerical-relativity-gpu`, `numerical-relativity-tensor`, `nr-run`, all 0.1.0, from commit 77788db (tag v0.1.0, branch api-0.1) | 11 Dec 2026 |
| D6 | API docs on docs.rs, or self-hosted under `/docs/api/` | **docs.rs** (built automatically on publication) | | 11 Dec 2026 |
| D7 | Citation: Zenodo DOI per release | open | | |
| D8 | Keep the autodiff (Enzyme) path, isolate it, or drop it | **decided** | Publish `numerical-relativity-tensor` in the first release: finite-difference or analytic derivatives by default (stable), Enzyme as an optional `autodiff` feature (nightly) | 10 Dec 2026 |
| D10 | Run-file formats: decommission format 1, and how future formats change | **decided** (user, 13 Dec) | Format 1 **frozen**: unchanged, read only with `nr-run`, no new features. Policy for future formats: one runner for the newest format, an upgrade step N−1→N per format bump applied in memory on read, `nr-run convert` writes upgraded files, the repository's own run files converted in the release that introduces N (test: every repository run file parses), run-file copies in results never rewritten. Roadmap 6x-f; guide, run-file reference, "Format versions" | 13 Dec 2026 |
| D12 | Python interface | **decided** (user, 13 Dec) | PyPI package `numerical-relativity` (import `numerical_relativity as nr`), PyO3 + maturin wheels; 0.8: layer 1 (run files, results as NumPy, waveform analysis); layer 2 (simulations from Python) later. Roadmap 7i | 13 Dec 2026 |
| D13 | Announcing the software | **decided** (user, 13 Dec) | Staged: passive until 2g-b is resolved; at 0.7 a soft launch in the Rust community; at 0.8 JOSS and an arXiv code paper; after the paper the NR community (Einstein Toolkit list; no talks, owner 17 Dec, unless invited). Honest framing, limitations named, AI assistance stated; every post approved by the user | 13 Dec 2026 | Restated 17 Dec 2026: every piece of outreach is approved by the owner by hand, one by one. 17 Dec 2026: the arXiv code paper comes first, after 0.10 (tied to one version); JOSS in the summer of 2027 (JOSS needs > 6 months of public, active development); in JOSS's mandatory AI-usage disclosure the tools and versions are named (a required statement of method), nowhere else.
| D15 | Pace and credibility | **decided** (user, 14 Dec) | No artificial release rhythm: releases come when the work is ready, at the pace AI-assisted development allows. Credibility comes from results: reproducing published studies, and especially frontier papers, with the comparisons published on the study pages. |
| D16 | Reproductions offered to the authors | **decided** (user, 14 Dec) | After reproducing a paper, we contact its authors and offer the results freely, to use as they please, with no strings attached, and a way to reproduce them on their own hardware (run files, exact version, commands, expected numbers). We take no credit for their work: the science is theirs; our study page credits the paper and states only what we reproduced and how. Each message is drafted by Claude and approved and sent by the user. Scope (user, 14 Dec): benchmarks (established papers such as R1) validate the software and show anyone considering it that it can be trusted, published on the study pages without contacting anyone; frontier papers (recent, not yet independently reproduced) are for outreach and are the ones offered to their authors. |
| D17 | Product name | **decided** (user, 15 Dec) | The software is called **Roemer** (Danish text: Rømer), after Ole Rømer, who showed in 1676 that light takes time to travel (1676). ASCII form "Roemer" everywhere a name must be typed (not "Romer": a retired measuring-arm brand). The name is for prose, the site, the guide and descriptions; the crate and PyPI names (`numerical-relativity…`) stay, so nothing breaks for users. Checked 15 Dec: crates.io `roemer` free; TMview live marks (EU, DK, DE, UK, US): no ROEMER for software in classes 9/42 (only other goods, compound names or other words; "Roemer DE" class 9 = diving goggles, cables, phone holders). Alternatives considered: Lorenz (Lorentz confusion), Grossmann, Lucerne; rejected: Bohr, Maxwell. |
| D18 | The name on crates.io and PyPI | **decided** (user, 15 Dec) | From 0.9: a facade crate `roemer` (re-exports `numerical-relativity`, same version) and a facade PyPI package `roemer` (depends on `numerical-relativity`, re-exports it), published in lockstep at every release; the wheel of `numerical-relativity` also provides `import roemer`; the guide shows Cargo's renaming (`roemer = { package = "numerical-relativity" }`). Descriptions on crates.io/PyPI/docs.rs start with "Roemer", keyword `roemer`. Both names were free on 15 Dec. |
| D19 | The program's name | **decided** (user, 15 Dec) | From 0.9 the command-line program is `roemer` (`cargo install roemer`; `roemer run`, `roemer check`, …), shipped in the crate `roemer`. `nr-run` is renamed outright, a one-time break (no alias): its last release is 0.8.2. At the 0.9 release all published versions of `nr-run` and `nr-farm` are yanked (user, 16 Dec: yanking is allowed until 1.0), with no signpost versions (user); the crates leave the repository. Also from 0.9 (user, 16 Dec): the farm is a subcommand named for where it is going (distributed computing, roadmap 4a/4b): `roemer cluster …` (one program, one name; its code in the library crate `numerical-relativity-cluster`, consistent with the other library crates, a default feature of `roemer`; user, 16 Dec). Until 1.0, breaking changes are allowed when they make the software cleaner (user). |
| D20 | Study plugins → extensions | **decided** (user, 16 Dec) | "Study plugins" are called **extensions** from 0.9: they extend Roemer without changing it (a study's experiment, new physics, initial-data importers, observers, private research code), and they are compiled in (Cargo features), not loaded at run time, which "extension" says honestly. Trait `Extension`, command `roemer extensions`, metadata key `extensions`, Python `extensions()`; 1.0's step: extensions that add pieces to run files. |
| D21 | Dynamic loading of extensions | **decided** (user, 16 Dec) | Extensions stay compiled in (Cargo features) until 1.0. 1.0's extension pieces (an initial-data kind, a source, an observer) are designed so they can later be exported over a C ABI: plain `#[repr(C)]`-style data at the boundary and a narrow surface, no Rust-only types (String, Vec, trait objects, RunFile) crossing it. Dynamic loading (`.so`/`.dll` via a C ABI and a loader such as `libloading`, with safe wrappers on both sides; GPU kernels supplied as source text, which NVRTC/hipRTC compile at run time) is a 1.x addition, not a rewrite. Reason: Rust has no stable ABI; `extern "Rust"` is not expected to become stable, and the proposed crABI is experimental and not among the 2026 project goals (checked 16 Dec). Switch the boundary to crABI if it is stabilised. Rejected for this purpose: abi_stable/stabby (a third-party dependency at a central interface), WebAssembly components (no GPU), Python (too slow inside the time step; fine for analysis). |
| D22 | Where data lives | **decided** (user, 16 Dec) | Git holds code, run files and small results (time series); films and images live on the website (S3/CloudFront); large data (initial-data values, checkpoints, 3D output) stay out of git (.gitignore). Study data that should be reproducible and citable go to **Zenodo** (free, a DOI per dataset), linked from the study pages. Git history is not rewritten for the ~40 MB of old Python packages in it (harmless; GitHub's limits: 100 MB per file, ~1 GB recommended per repository; the repository is ~63 MB). |
| D23 | Release gate: coarse runs | **decided** (user, 16 Dec; refined 16 Dec evening) | A release goes out once the coarse runs of its studies and benchmarks work; the coarse run is the release gate, so the launch isn't postponed. Coarse runs may use rented cards as well as the home RTX 4090. Medium and fine runs come only after the coarse run has shown the paper's results (we then believe the method works), and are not run in parallel with the coarse runs; rented capacity is fine for them too, each rental with a price and cost cap approved by the user. |
| D25 | Resolutions: fine only if needed | **decided** (user, 19 Dec) | From 19 Dec 2026 a study runs coarse and medium by default; the fine run is dropped whenever possible. It is made only when (a) the study's question is convergence itself (e.g. Study 4's collapse time), (b) coarse and medium disagree more than expected (more than the reference's own resolutions, or than the assumed convergence order allows), (c) the gate or the medium run shows something unexpected, or (d) a new result's error bar needs a measured convergence order (three grids) and cannot rest on an assumed one. The Author decides each fine run. Refines D23. |
| D26 | The primary goal is to verify the code | **decided** (user, 19 Dec) | Convergence at the expected order is shown on cheap problems with known answers (exact solutions or high-precision references), for every physics module. Paper reproductions are integration tests of the whole chain: coarse by default, passed when coarse agrees within the reference's own spread (its resolutions, or the spread between codes). Medium only when coarse misses by more than expected (to see whether the result moves towards the reference); fine never by default. Rentals only for runs that test the code. Refines D23 and D25. |
| D27 | Community cards by default | **decided** (user, 19 Dec) | RunPod rentals use the community cloud wherever possible by default; secure only when no community card fits (memory, stock) and the Author approves it for that run. The RunPod balance ($896.47 on 19 Dec) is not topped up: rentals stay within it; what doesn't fit goes to Nebius spot. Every rental still needs card, price and a cost cap approved. |
| D28 | Gate runs rented in parallel | **decided** (user, 19 Dec) | A release's coarse gate runs (integration tests) are rented on community cards in parallel by default when that saves GPU waiting time; each rental with card, price and cap approved by the Author. |
| D29 | Next version on branches in parallel | **decided** (user, 19 Dec) | The next version's code starts on branches while the current release is finished; new code in new files; merged into main only after the current version is published. |
| D30 | Convergence tests in the release gate | **decided** (user, 19 Dec) | Convergence tests on problems with known answers for a version's new modules are part of its release gate (0.10: GRMHD, M1, tables; 0.11: generalized harmonic, excision, scalar–Gauss–Bonnet, cosmology). Makes D26 binding per release. |
| D31 | Study 2's resolution run replaced | **decided** (user, 19 Dec) | Study 2's resolution run is replaced by convergence tests of a stable TOV star (known oscillation frequencies) and of the fluid on known problems (D26). |
| D32 | Estimates in agent time | **decided** (user, 19 Dec) | Estimates are given in agent time, calibrated from measured helper times (run loop ~9 h, B6–B8 2–3.5 h, registry 1.5 h), with GPU time, the usage limit and the Author's approvals named as separate bottlenecks. |
| D33 | Every new physics element validated against a paper | **decided** (user, 19 Dec) | Whenever new physics is added — matter models, equations of state, evolution methods, initial data, extraction methods or anything else — the default is to find a published paper whose results the code is validated against (numbers or figures reproduced, with the source named). If no such paper can be found, that is a decision for the Author about the physics element in question (e.g. validate otherwise, defer it, or drop it). Complements D26/D30 (convergence on known problems). Up to 1.0 the validation papers are already chosen (the versions' studies and benchmarks). |
| D34 | Heavy test suites on iconia | **decided** (user, 19 Dec) | Helpers write code and run the fast checks (golden set, their own tests) on the laptop, commit, and push their own branch (never main). The full test suites (workspace CPU suite, emulated GPU suite) run on iconia's 32 threads via `~/runs/suite.sh BRANCH`, started by the main session before merging; failures go back to the helper. CPU only beside a running GPU job; helpers still never ssh. |
| D35 | A watchdog on every long run | **decided** (user, 19 Dec) | Every long run (on iconia or a rented card) gets a watchdog: if the run stops with an error it is restarted automatically from its latest checkpoint, the cause and what was using the GPU are logged, and after repeated failures it stops and leaves a message for the main session. Nothing else may use a GPU beside a running job (test suites run with the GPU hidden). The main session checks running jobs regularly. Lesson of 19 Dec: a crash at 05:07 went unnoticed for 49 minutes. |
| D36 | ETA and status split by coding and computing | **decided** (user, 19 Dec) | Every ETA and status report is split into two categories: **coding** (helpers, in agent time per D32: what each is doing and when it finishes) and **computing** (GPU and CPU jobs on iconia, rented cards and the laptop: what runs where, progress, ETA). Releases are shown at the end, derived from both: **always as a releases table** (version, ETA, what it waits on) after the coding and computing tables (the Author, 19 Dec 2026, 06:25). |
| D37 | Usage limit above 95 % with rented compute: alert the Author | **decided** (user, 19 Dec) | When the AI assistant's usage limit is above 95 % and any rented compute is running, the Author is alerted at once with what is running, its hourly price, its stop time (cap) and its checkpoint state; the Author decides whether the rented compute continues or stops. Every rental keeps its automatic stop time, so a cap holds even if the session runs out. |
| D38 | iconia as a coding machine | **decided** (user, 19 Dec) | From 19 Dec 2026 iconia also hosts coding: a second AI session there runs the heavy coding helpers (physics modules, ports, convergence tests), under the rules of `handover_iconia_session.md`: nothing on the GPU beside a running GPU job (test suites with the GPU hidden), nice 19, stop only one's own processes by PID, watchdogs on long runs (D35), commit on branches and push them (never main), coordinate through `coordination.md`. The laptop session coordinates (decisions, rentals, merges, releases, website). |
| D39 | Every study has its own page | **decided** (user, 20 Dec) | Every study, whatever its kind (reproduction, original research, numerical methods) and status (running, paused, finished), has its own page on the website and an entry in the studies list, and a row in `studies/README.md`. Made when the study starts, updated at every gate and result, failures included. A release that contains a study's results isn't complete without its page. |
| D40 | Every study and every benchmark has a film | **decided** (user, 20 Dec) | Every study and every benchmark gets at least one film where it makes sense, a study's on its own page (D39), with a caption that says what the viewer sees and any known failure that affects the picture. The run files save the frames from the first run on (a `fields` observer), so films are planned before the runs, not after. Where a film makes no sense, its README (or the benchmark's run file) says why in one sentence. |
| D41 | Documentation describes the present | **decided** (user, 20 Dec) | The guide, the READMEs and the crate documentation describe what the software does now: no old names, no "until 0.9", "since 0.8" or "formerly". What changed, with exact old-to-new lists, belongs in the changelog only. This is about the software's documentation: science, studies, findings and learnings may look backward. Before 1.0, while there are no users, interfaces change whenever it makes Roemer easier to use; breaking changes are still weighed and listed as Breaking. Once the software is stable they are taken much more seriously. |
| D42 | Runs planned for the question, with stopping points | **decided** (user, 20 Dec) | Before every long or paid run, write down: which check is decided at which simulated time; what can be read earlier and which early reading answers the question (a stopping rule, numbers fixed beforehand); the cheapest physics that answers it (switch off what the check does not depend on); which part can run on our own card for free; the cost of each stage. During the run, compare with the plan at each stage and stop or re-plan as soon as the question is answered. Cause: the 20 Dec rerun's G2 answer was visible after 2.5 h (about $11), but the run went on to 7.3 h (about $32) because no stopping rule had been set. |
| D43 | Tidy the GPU crate's root in 0.13 | **decided** (user, 21 Dec) | numerical-relativity-gpu's root shows only the evolvers (GpuZ4c, GpuRefined, GpuRefinedTree, GpuFluid*, GpuLinear, OutOfCore*), Gpu/GpuBackend/Storage/TierStats, GpuMatter with builtin_gpu_matter/verify_matter, gpu_available/gpu_options; kernel sources, integrator constants, layout helpers and test types move to a `raw` module or become private. Breaking (allowed before 1.0); full old→new list in the changelog (D41). Built on a branch, merged after 0.12 is published (D29). |
| D44 | Order after 0.12: small 0.13, then multi-GPU, then moving excision | **decided** (user, 21 Dec) | 0.13 finishes the basics: D43 (GPU crate root), memory (the m = 0 drift and noisy high modes, judged again by plan_memory.md's marks), superradiance (growth near the excision surface, then the finer run against Dolan 2018), the Study 5 page with the rerun's results. Then several GPUs in one machine (1.0), for black holes at about 0.004 M with performance numbers (January 2027). Then moving excision (Study 8: comoving spherical shells). Per-level box sizes wait unless a rented boson-star run needs them. |
| D45 | Every passed comparison with a paper leaves an automated test | **decided** (user, 21 Dec) | Each passed D33 comparison leaves either a case in the release integration test (benchmarks/regression/reference.toml) or a short known-answer test that keeps its essence. The Verification page says which comparisons are covered. Today covered: the R1 binary (integration test); CCE partly (known-answer tests, not the SXS comparison). Not yet: scalar-Gauss-Bonnet (East & Ripley), cosmology (Ning et al.), CCE against SXS. |
| D46 | Website: Independent correctness verification; new menu item Scalability and performance | **decided** (user, 21 Dec) | The Verification page opens with how papers are reproduced (pass marks committed before the run, results published either way, changed criteria on record), how verified results become automated tests (D45), and bit-for-bit verification. New page and menu item "Scalability and performance": the GPU kernels (one thread per grid point, double precision, no fast-math; what runs on the processor only), roemer cluster for many runs, and one run across GPUs and machines by **domain decomposition** (the standard term; several GPUs in one machine for 1.0, several machines after, never across the internet). Drafts for the Author to read before they go live, after 0.12 is published. |
| D47 | Verification by paper, per piece of physics; several papers per piece later | **decided** (user, 21 Dec) | (1) The Verification page states exactly which paper(s) verify each piece of physics. (2) It has subsections like the docs (one page per piece of physics) with the detailed verification results against those papers. (3) Queued for much later, after January 2027: reproduce several papers for each piece of physics, not one. (4) The role of studies against verification is open (benchmark studies may belong under Verification); discussed with the Author 21 Dec. |
| D48 | Studies are open questions; reproductions belong to Verification; no study numbers | **decided** (user, 21 Dec) | The dividing line: a published answer to judge against → Verification (on the subpage of its piece of physics); an open question → Studies. The reproductions (the unstable-star collapse, the orbiting black-hole binary, the binary neutron-star merger, the magnetised merger, scalar-induced waves) move to Verification with their films and findings ('what we learned'); D39 and D40 apply to verification subpages too. Studies are not numbered anywhere: they have names only; old addresses redirect. Repository folders under studies/ stay. Done with the Verification drafts after 0.12, shown to the Author before going live. |
| D49 | Website menu | **decided** (user, 21 Dec) | Nine top items: Home · Software · Docs · Independent Verification · Scalability and performance · Studies · Roadmap · Community · About. Software: Overview, Get started, Features, Comparison, Releases, Licence and citing (Supported GPUs moves to Scalability). Independent Verification: Overview (how we verify, status table with each physics' papers, the register of comparisons), Spacetime benchmarks, Black holes and mesh refinement, Neutron stars and matter, Generalized harmonic and excision, Fundamental fields, Beyond general relativity, Cosmology, Waves and null infinity, GPUs bit for bit, Releases, Open problems. Scalability and performance: Overview, GPUs (with the Supported GPUs table), Many runs on many machines (roemer cluster), One run on many GPUs (domain decomposition), Measurements. Drafts after 0.12, shown before going live. |
| D50 | Scaling: three ways; domain decomposition with queues of blocks | **decided** (user, 21 Dec) | The three ways to scale are named Hardware acceleration (one run on one GPU), Distributed cluster (roemer cluster, many runs on many machines) and Distributed domain decomposition (one run on many GPUs). The design of the last (1.0 multi-GPU work): the grid is cut into N blocks, far more than there are GPUs, distributed over the GPUs with a queue of blocks for each card (load balancing, moving boxes change which blocks are busy); neighbouring blocks exchange their halos every step; results computationally equivalent (bit-identical) to one card however the blocks are distributed. Not one block per GPU. |
| D51 | Check the verification page after every release | **decided** (user, 21 Dec) | After every release the live Independent Verification overview and subpages are checked: version, no stale 'on the main branch' markers for the released version, the release's new results and limitations present, counts per area adding up, statuses matching the results, links working. A step in every release checklist's 'After publishing'. |
| D52 | "Studies" becomes "Research" | **decided** (user, 21 Dec) | The menu item and page are "Research"; its entries are research projects. Every user-facing mention on the website and on GitHub (READMEs, guide, crate and package descriptions, the repository's description) uses research / research project; reproductions are under Independent Verification. Amended the same day by the Author: the folders move too (studies/<research> → research/, studies/<reproductions> → verification/; the website's paths likewise) and every link everywhere follows; old website addresses redirect. Supersedes D48's 'folders stay'. |
| D53 | Verification to 100 % | **decided** (user, 22 Dec) | Every check decided with a known cause; every 'passed' judged against a mark fixed beforehand (the eight soft checks re-judged); failures fixed in the code, never by moving a mark. Plan: plan_verification_100.md. A roadmap entry on the website. |
| D54 | A test record for every release | **decided** (user, 22 Dec) | Every release keeps a record of its tests: each suite's results (passed / failed / ignored), runtime and hardware (processor, card, threads), the golden runs, the integration test's quantities. On the website: one subpage per release (Independent Verification → Releases) and an overview table of the releases with their dates linking to them. Release dates only, not the dates the tests were run. From 0.13 on for sure; the earlier releases (v0.1.0–v0.12.0, 19 tags) get the same record by checking each tag out into a temporary folder and running the tests that existed at that time Hardware (the Author, 22 Dec, revised): the history's card tests on a rented COMMUNITY RTX 4090 when one is available (never secure for this; limit $20; low priority, back burner); 0.13's card tests stay on our own card; the processor parts on iconia at nice 19 in gaps. Forward releases get their record with each release, since their tests run anyway. |
| D55 | 0.14: verification on iconia, several GPUs in parallel on the laptop | **decided** (user, 22 Dec) | Right after 0.13. The iconia session: the magnetised star at rest (why its field loss does not shrink with resolution), the eight soft checks re-judged with marks fixed beforehand (plan_verification_100.md), the boson-star head-on at M/11.5 with more dissipation, superradiance if its second run misses, counting the fluid fall-back in the log. The laptop session: several GPUs in one machine (design D50: many blocks, a queue per GPU, bit-identical to one card), for the performance numbers due in January. 0.14 ships what is ready first; several GPUs ship in a 0.x version, not only at 1.0. The order after it stays D44 (then moving excision). Rentals (a machine with two cards for the real test) are asked for with a price first. |
| D56 | Several GPUs: the plan accepted | **decided** (user, 22 Dec) | plan_multi_gpu.md (branch feat/multi-gpu). (1) The runs: a binary at M/32 plus 3 levels on our own card (0.004 M round each puncture), a binary at M/64 plus 2 levels on four cards for the scaling, an isolated hole with its horizon at 0.0039 M over a few M; not a binary with the horizons at that spacing (about $1,100). The message says which part of the grid has the spacing. (2) Blocks move with their refinement box (this refines D50's picture of blocks fixed in space; results identical). Blocks of about 48 points per side. (3) Vacuum black holes first; fluids on several cards refused with a message until they have their own plan. Lean memory in the same release. Amended by the Author the same day: the question is PERFORMANCE, not physics results, so two things suffice: (a) domain decomposition shown to work: tested, reproducible, released; (b) enough simulation at 0.004 M to extrapolate the measured speed to a full simulation, with an estimated time for different card set-ups. So no run goes to the end: short segments of each phase (separate boxes, merged boxes), the time per M and per point measured, and the method checked by predicting a full run whose time is known. Published with the release that brings several GPUs (the Author, 22 Dec): the measurements and time estimates on the website's Measurements page (Scalability and performance), a news item on the front page, and a worked example in the guide with the run file and the script, so that anyone can repeat it on their own cards. Measured numbers and extrapolated ones are kept apart and labelled. People outside the project who write to the Author are never named publicly, in the repository, on the website or anywhere, unless they ask for it themselves (the Author, 22 Dec); correspondence stays in the private notes. Each rental is asked for first. |
| D57 | Every evolver at every level of scaling | **decided** (user, 22 Dec) | Goal: every evolver supports every scaling strategy where it is useful; as much as possible on the roadmap; where the answer is uncertain, a test or research plan (D42). The Scalability page shows the table evolver × strategy (works today / planned / research / not useful), generated from one file (scaling_matrix.json), with each planned entry pointing to its version on the roadmap. 'Works today' only with a test that shows it. The Author's answers (22 Dec): vacuum black holes, boson and Proca stars on several cards in 0.15, earlier if ready; then neutron stars with magnetic fields and neutrinos before cosmology (1.0). The AMD suite (0.14) waits for access to the AMD card, which the Author asks for. Plan: plan_scaling_matrix.md. |
| D58 | The five levels of scaling and their names | **decided** (user, 22 Dec) | CPU compute; Hardware acceleration; Hardware acceleration with RAM expansion; Distributed cluster; Domain decomposition. Defined at the top of the Scalability page and used everywhere, no synonyms; NVIDIA and AMD are makers within level 2. The run-file setting is called RAM expansion too: `[device] ram_expansion` replaces `out_of_core`, and the Rust names follow (Breaking, 0.14). |
| D59 | Full GPU suite on rented cards | **decided** (user, 22 Dec) | Once, just before 1.0, on the final code with time left for fixes: one card of each NVIDIA generation, community prices, live price and cap asked first (estimate about $20 for four cards). Nothing rented for this before then. Until then the Supported GPUs page says "Basic tests passed, expected to work" for the other NVIDIA cards and "Basic tests passed, new test in 0.14" for AMD. |
| D60 | Domain decomposition: two computers first | **decided** (user, 22 Dec) | The first version, in 0.15, connects the GPUs of two computers over a network cable: the RTX 4090 machine and an RX 9070 XT machine (available to about 5 January). GPUs in one computer stay supported by the same code. Reason: these are the real cards we have; a machine with two cards would have to be rented. This changes R3 and M1 of plan_scaling_matrix.md: the network copy is built for correctness (every value identical, NVIDIA and AMD in one run) and for grids larger than one card, no longer only if two machines are 1.6 times as fast as one; the speed is measured and published as it is. Rentals (S8b, S9) only for the performance numbers, asked for with a live price. |
| D61 | Domain decomposition measures what it uses | **decided** (user, 23 Dec) | At the start, on every computer: free GPU memory, each card's speed, bandwidth and delay of every connection, free RAM, processor cores. From these the program chooses cuts, shares and levels left whole, and says what limits the run. Every value can be set by hand, also to plan for machines one does not have. The choice never changes results. The predicted time of a step is compared with the measured one (proposed mark 15 %). Measured at the start only in 0.15; adjusting during a run comes with neutron stars in 1.0. |
| D62 | No thicker borders (12 layers once per step) | **decided** (user, 23 Dec) | Not built and not planned: a complication scarcely ever needed. It sends the same amount of data in fewer messages and computes 9/n more per cut (5 % at 193³), so it pays only with delays of milliseconds. Borders stay 3 layers per stage. |
| D63 | A version 0.16 between 0.15 and 1.0; moving excision restarted | **decided** (user, 23 Dec) | 0.16: domain decomposition for neutron stars (magnetic fields, neutrinos) and cosmology, moved forward from 1.0, and moving excision if its research succeeds in time; if not, 0.16 ships without it. The research restarts now with the comoving spherical shells (branch research/moving-excision-shells): literature, a plan with marks and stopping rules, the model problem. 1.0 waits until the comparisons that fail are explained. |
| D64 | Ten more checks judged again with marks | **decided** (user, 23 Dec) | The eight gauge-wave and Gowdy rows, the constraint-damping rates, and the boson and Proca stars count as passed without a mark committed beforehand. Each gets a mark from its paper or from theory, committed before a new judgement; failures are published. For 0.15; 0.14 does not wait. |
| D9 | Retire the legacy ADM evolution and Newton code, or keep them behind a feature | done (isolated) | Moved to an unpublished workspace crate `legacy` (publish = false), with the Z4c-vs-ADM cross-check and the benchmark. `solver` no longer depends on `tensor-core` | 10 Dec 2026 |

---

## 2. Facts that shape the plan (checked 10 Dec 2026)

- **Workspace:** four crates, all `0.1.0`, edition 2024: `tensor-core`, `solver`, `simulation`, `gpu`.
  - The names are generic and most likely taken on crates.io (D3).
- **Missing files:** no `LICENSE` and no root `README` in the code repo.
- **Toolchain:** `rust-toolchain.toml` says `nightly` with no date (review H4). `.cargo/config.toml` sets `-Zautodiff=Enable` for the whole workspace.
- **Autodiff (Enzyme) is not needed for production.** It is used only in `tensor-core` (christoffel, curvature, covariant, deriv) and in the legacy `solver` ADM/Newton path (`residual.rs`, `newton.rs`).
  - So the default build can very likely run on stable Rust. To verify: build with autodiff gated off.
- **GPU:**
  - `cudarc` with `dynamic-loading` and runtime NVRTC compilation. Building needs no CUDA; running on a GPU needs the NVIDIA driver and the NVRTC library.
  - Without a GPU, `gpu = false` uses the CPU path.
- **Out-of-core:** pinned host RAM, about 770 bytes per grid point. Document the host-memory limit.
- **Legacy code:** ADM evolution (`grid.rs`, `adm.rs`), Newton and residual code, used only by a benchmark and one cross-check test (review B9).
- **Outputs:**
  - CSV columns are documented in the plan's notation table and the results README.
  - There is no format version in run files or CSVs, and no commit hash in outputs (review C6).

---

## 3. Packaging

1. **Crates.** Rename (D3) and publish separately:
   - tensor algebra;
   - solver (Z4c, Maxwell, linear code, initial data, measurements);
   - GPU backend;

   Use `version.workspace = true` so all crates share one version.
   - Usage: `cargo install <name>`, then `<name> run.run`, with `--check`, `--out <dir>`.
   - Replace the fixed results path with an option.
3. **Feature flags:**
   - `autodiff`: off by default. Needs the dated nightly plus Enzyme (D8).
   - `cuda`: on by default. dynamic-loading, so no CUDA is needed to build.
   - `legacy-adm`: off, or removed (D9).
4. **Toolchains:**
   - Declare `rust-version` (MSRV) for the stable default build.
   - Pin a dated nightly only for `autodiff`. Document the hand-added Enzyme library: where it comes from and how to install it.
   - Move `-Zautodiff=Enable` out of the global `.cargo/config.toml`, so stable builds work.
5. **Cargo metadata:** description, repository, homepage (numericalsolution.com), documentation URL, keywords, categories, `readme`, `license` (D1), and `[package.metadata.docs.rs]` naming the features that docs.rs should build.

---

## 4. Versioning and reproducibility

1. **SemVer 0.x** until the API settles. Breaking changes bump the minor version while below 1.0.
2. **CHANGELOG.md** ("Keep a Changelog" format); git tags `vX.Y.Z`; release automation with `release-plz` or `cargo-release`.
3. **Version the file formats, not only the code:**
   - run files get a `format = 1` key, with the parser refusing unknown future formats;
   - result CSVs get a schema version in the header;
   - checkpoints store the run-file text or a hash and refuse a mismatch (review C3).
4. **Provenance in every output** (review C6): crate version, git commit and the full run-file text, written next to each CSV.
5. **Determinism** (review B7): deterministic parallel sums, so the same run file gives the same CSV on any thread count. Plus atomic writes (C1, C2).
6. **Citation:** `CITATION.cff` in the repo and a Zenodo DOI per release (D7). The website and plan cite the exact version behind each published result.

---

## 5. Documentation: three layers, one source

1. **API reference (rustdoc).**
   - Crate-level overviews, examples as doctests, and `#![warn(missing_docs)]` on public items.
   - Built automatically on docs.rs for published crates (D6). This requires the default features to build on stable.
2. **User guide (mdBook)**, in the repo under `docs/`:
   - Installation (CPU; GPU requirements; host memory for out-of-core).
   - First run: a commented run file, step by step.
   - Run-file reference: every key, ideally generated from the parser so it cannot drift.
   - Output reference: every CSV column, with units (from the plan's notation table).
   - Analysis tools: `phase_d_ladder.py` and friends.
   - GPU and out-of-core: when to use them, memory, speed.
   - Reproducing the plan's results: run files for each published figure or table.
   - Validation: the test suite and what each test guarantees (bit-for-bit GPU tests, convergence tests, physics checks).
   - Extending: your own source configuration, new measurements.
3. **Background:** the research plan PDF and a short physics primer, linked rather than duplicated.

Example run files ship in the repo, including the exact files behind every published result.

---

## 6. Website integration

- **User guide:** built from `docs/` to static HTML and deployed to `numericalsolution.com/docs/` with the same S3 upload and CloudFront invalidation as the site (`HowToDeploy.txt`), styled with the site's CSS.
  - Versioned paths: `/docs/v0.1/` and so on, with `/docs/latest/` pointing to the newest release.
- **API reference:** on docs.rs, linked from the guide (D6). Otherwise self-hosted rustdoc under `/docs/api/`.
- **Done 10 Dec 2026:** the site was repositioned around the package. The home page has capabilities, an honest comparison with the Einstein Toolkit, SpECTRE and GRChombo, and the roadmap. The Package page has Get started. The repos are public, and the website source is MIT OR Apache-2.0.
- **`software.html`** becomes the landing page: what the code does, "Get started", links to the guide, the API, the crates and the citation.
- **Source of truth:** always the repo. The website only receives built output.

---

## 7. Quality gates before the first release

- **CI** (GitHub Actions): `cargo fmt --check`, `clippy -D warnings`, and tests on stable with default features.
  - The GPU tests (GP1–GP12 and the out-of-core runner test) need CUDA. Either run them on iconia as a self-hosted runner, or document them as a mandatory release-time check.
- **Fixes from the 10 Dec project review** that matter to outside users:
  - B7: deterministic sums.
  - C1–C3, C5, C6: provenance, atomic writes, checkpoint configuration, parse-before-run, commit hash.
  - D3, D5: correct analysis-tool output.
  - E5: tests that cannot fail.
  - H3: stale context docs.
  - H5: remove LAN addresses, the user name and the sudoers detail from tracked docs.
- A root `README.md` (what it is, install, first run, links), plus `LICENSE` and `CITATION.cff`.

---

## 8. Order of work and rough effort

| Step | Content | Needs | Effort |
|---|---|---|---|
| 1 | Decisions D1–D9 | user | — |
| 2 | Stable default build: gate autodiff, `cuda` feature, retire or isolate the legacy code | D8, D9 | 1–2 sessions |
| 3 | Installable binary, output-directory option, file-format versions, provenance, determinism, atomic writes | — | 1–2 sessions |
| 4 | README, mdBook user guide, rustdoc coverage, CI | D1 | the largest part, mostly writing |
| 5 | Release 0.1.0: crates.io, docs.rs, guide deployed to the website, Zenodo DOI | D2–D7 | a few hours |

---

## 9. Related crates (prior art)

- **`autograv` 0.1.2** (crates.io, Aug 2026; about 55 downloads): "a tensor calculus engine for numerical relativity", built on `diffable`'s forward-mode autodiff (Taylor jets), a port of a Python library.
  - It evaluates Christoffel symbols, torsion, Riemann, Ricci, the Ricci scalar, Kretschmann, Einstein and the stress-energy tensor of an analytic metric at a point. Generic dimension, `f64`.
  - It has no time evolution, no 3+1, no Maxwell coupling and no GPU.
  - It overlaps only with our `tensor-core`, which does the same with Enzyme. It does not overlap with our solver, GPU or simulation crates.
  - Consequence for D8: `tensor-core` is the least distinctive crate, and the only one that needs nightly plus Enzyme. Publishing it is optional; the evolution code is what is new.
- **`waveformrs` 0.2.0**: gravitational-wave waveform models (LALSimulation). Different field: no evolution.
- **"spacetime" search** (143 crates, 10 Dec 2026). Most belong to SpacetimeDB (a database: `spacetime`, `spacetimedb`, `spacetimedsl`, …) or to an unrelated "Spacetime" runtime framework (`spacetime-core`, `-crypto`, `-io`, … 2.0.0). The bare name `spacetime` is reserved by SpacetimeDB, so "spacetime-*" names would be confused with them. The physics crates:
  - `tensor-calc` 0.1.3 ("World's first Rust-based Einstein field equation solver"): **symbolic**. It finds exact solutions such as Schwarzschild and Reissner–Nordström from an ansatz. No numerical evolution.
  - `diffable` 0.5.1: differential-geometry framework with forward-mode autodiff (the base of `autograv`).
  - `nalgebra-spacetime` 0.5.0: special relativity only (boosts, four-momenta, light cones).
  - `nullgeo`/`nullgeo-cli` 0.2.0: null-geodesic ray tracing in given (analytic) spacetimes.
  - `sagittariusas` 0.0.3: Sgr A* engine on the Kerr metric (accretion, jets, lensing, shadow).
  - `hisab-mimamsa` 1.0.0: formulas (Schwarzschild radius, Hawking temperature, Lorentz factor, cosmology).
  - `gravitational` 0.2.6: gravitational-wave strain conventions and detector noise curves.
  - `amari-relativistic`: geometric-algebra charged-particle relativity.
  - `minkowski-space`: 2+1 special relativity.
  - `causal-triangulations`, `simplicial`: quantum-gravity and Regge discretisations.
  - `finite_light_bevy`: special-relativistic rendering.
- **Conclusion:** no crate on crates.io evolves Einstein's equations numerically: no 3+1, no BSSN/Z4c, no Einstein–Maxwell, no GPU. Searched 10 Dec 2026 for "numerical-relativity", "spacetime", "general relativity", "einstein equations" and "relativity". The bare name `relativity` is a placeholder crate (0.0.0).

## 10. Change log of this document

- 10 Dec 2026: created from the outline agreed in conversation. No decisions taken yet.
- 10 Dec 2026: D3: the user leans towards a `numerical-relativity` name family; names checked free on crates.io. Added section 9 (related crates: autograv, waveformrs).
- 11 Dec 2026: **0.1.0 published on crates.io** (five crates, tag v0.1.0). The branch is not yet merged into main (production on iconia still runs the old code).
- 10 Dec 2026: API review answered: TOML, HDF5 in 0.2, user physics on the GPU in 0.1, Rust names with an Einstein Toolkit table, `nr-run` crate.
- 11 Dec 2026: 0.2 scope: CCZ4 (and Z4cc) as options go into 0.2; the HIP/AMD backend stays out of 0.2 until tested on hardware; fluids in 0.3. Code of features not in a release sits behind non-default features.
- 12 Dec 2026: 0.3 scope: fluids on the CPU on uniform grids (TOV equilibrium and F-mode frequency validated, run files, guide); HIP if tested on the RX 9070 XT by then; the fluid GPU port in 0.4; fluids with mesh refinement later.
- 10 Dec 2026: D3, D4, D8 decided. **An API design pass comes before 0.1** (user decision): see `api_design.md`.
- 10 Dec 2026: publishing prep, step 2 done. Stable default build (94 tests on stable 1.92). `legacy` crate split off (nightly: tensor-core + legacy, 102 tests). Workspace metadata and path-dependency versions added; results excluded from the simulation package. `cargo publish --dry-run`: solver and gpu package and verify; simulation fails because `gpu` is an existing, unrelated crate on crates.io. **Blocked on D3 (names).**
- 10 Dec 2026: website repositioned; both repos made public (code history rewritten to remove private details first).
- 10 Dec 2026: D1 decided (MIT OR Apache-2.0, code and website); D2 decided (repos public), with a privacy scrub first.
- 10 Dec 2026: section 9 extended with the "spacetime" search (SpacetimeDB dominates; physics crates are symbolic, analytic-metric or special-relativity only).
