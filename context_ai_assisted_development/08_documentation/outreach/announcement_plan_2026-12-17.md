# Announcement plan (17 Dec 2026)

D13's condition ("passive until 2g-b is resolved") is met: Study 3's merger time agrees with the paper (17 Dec). The owner
asked for a plan. **Every piece of outreach is approved by the owner by hand, one by one** (posts, papers, messages to
authors); nothing goes out otherwise, and the owner posts or sends it under their own name.

## Stages (D13, updated)

| Stage | What | Venue | When (proposed) | Needs |
|---|---|---|---|---|
| 2 | Soft launch in the Rust community | r/rust (and through it This Week in Rust); users.rust-lang.org when the account's hold is lifted | **now, at 0.9.2/0.9.3** | the draft below, approved |
| 3 | Software paper | JOSS (paper.md + review on GitHub); arXiv code paper (validation: testbeds, Studies 2–4, the GPU survey) | after 0.10 step 1 (one run loop, stable checkpoints): about 2 weeks | the paper drafts; a Zenodo DOI for the release |
| 4 | Numerical-relativity community | the Einstein Toolkit users' mailing list (in writing; no talks planned, owner 17 Dec: only if an invitation comes); for **frontier studies only** (new research, not the benchmarks), the results offered to that paper's authors (D16) | after the arXiv paper | the paper |

**Why stage 2 now and not after 0.10:** the run-file format users write stays format 2 through 0.10; the changes in
0.10's step 1 are inside (the run loop, checkpoints), and 0.x allows breaking changes, which the post says plainly.
Waiting for format 3 (after the 0.10 branches) would push the launch into January without a gain for readers.

## Stage 2 draft (r/rust; the same text for users.rust-lang.org later)

**Title:** Roemer: Einstein's equations in Rust, on one consumer GPU, with every GPU result bit-for-bit equal to the CPU

Hi all,

I'd like to share **Roemer**, open-source software in Rust that simulates spacetime itself. It solves Einstein's
equations of general relativity to evolve black holes, neutron stars and the gravitational waves they send out, on the
processor or on an ordinary NVIDIA or AMD graphics card.

What might interest Rust people:

- **The GPU equals the processor, bit for bit.** Every GPU kernel (CUDA through NVRTC, HIP through hipRTC, compiled at
  start-up) does the same floating-point operations in the same order as the Rust code, with fused multiply-add off;
  reductions are summed in a fixed order on both sides. The test suite compares every value; it has run on 33 card
  models.
- **Automatic checkpoints.** A run saves its state every 15 minutes; stop it at any time, run the same command again,
  and it resumes, with results bit-for-bit equal to an uninterrupted run. Every output file carries its run file,
  version and commit.
- **One program, simple configuration.** `cargo install roemer`, then `roemer run my_run.toml`: a short TOML file
  describes the whole simulation. The library crates are
  there if you'd rather call it from code; matter plugs in through a trait, on the processor and the GPU. Python:
  `pip install roemer`.

What it does today: orbiting black-hole binaries through merger (a standard binary's final black hole matches the SXS
catalogue to 0.01 % in mass, and its merger time agrees with the published run to 0.4 M), neutron stars that
oscillate, migrate or collapse to black holes, and binary neutron-star mergers (merger time and frequency within a few
per cent of published runs; resolutions not yet converged, as the study says). What it can't do yet: one run across
several GPUs, magnetic fields and neutrinos (coming in the next release).

How it's made: I lead the project and make the decisions; most of the code was written with an AI assistant (Claude,
by Anthropic), every result checked by tests and against published work, and an independent AI review went through
the last release before it shipped. I'd rather say that plainly than leave you to guess.

Links: website with films of the mergers https://numericalsolution.com · guide https://numericalsolution.com/docs/ ·
code https://github.com/ncnielsen/roemer (MIT OR Apache-2.0) · https://crates.io/crates/roemer

Feedback on the Rust side is very welcome: the crate layout, the GPU interop (runtime-compiled kernels, emulated in
tests on machines without a card), the API.

— (the owner's own opening and closing words; r/rust restricts AI-written posts)

**Image for r/rust:** the neutron-star merger film's poster (studies/neutron-star-merger/img/merger_film_poster.webp).

## Notes
- Every number checked against the website at posting time (33 cards, 0.01 %, 0.4 M, "a few per cent").
- Names no other codes. States the AI assistance in full.
- users.rust-lang.org: the account is on hold (message to the moderators sent 16 Dec); post there when it's lifted.
