# Draft: Rust community soft launch (stage 2 of the staged plan, D13)

Status: posted 14 Dec 2026 (held for moderation), **deleted by the user 16 Dec 2026** after the renaming to Roemer. To be rewritten (name Roemer, `cargo install roemer`) and posted again after the interface cleanup at the start of 0.10. Originally APPROVED by the user 14 Dec 2026; the user posts it under their own name. Nothing is posted until the user approves; the user posts under their
own name. Venues: users.rust-lang.org (category "announcements"), r/rust, and a one-line submission to This Week in
Rust. Written 14 Dec 2026, for the state of release 0.8 (0.8.1 if published by then).

---

## 1. users.rust-lang.org — "announcements"

**Title:** numerical-relativity: Einstein's equations in Rust, on one GPU, bit for bit

Hi all,

I'd like to share a project I've been building: **numerical-relativity**, open-source software in Rust that
simulates spacetime itself. It solves Einstein's equations of general relativity to evolve black holes, neutron
stars and the gravitational waves they send out, on the processor or on an ordinary NVIDIA or AMD graphics card.

What might interest Rust people:

- **The GPU equals the processor, bit for bit.** Every GPU kernel (CUDA through NVRTC, HIP through hipRTC,
  compiled at start-up) does the same floating-point operations in the same order as the Rust code on the
  processor, with fused multiply-add off. Every GPU test compares every value with the processor's; reductions
  are summed in a fixed order on both sides. We've checked this on 33 card models, consumer to data centre.
- **A resumed run equals an uninterrupted one, bit for bit,** and every output file carries the run file, the
  version and the commit.
- **Small TOML run files and one program,** `cargo install roemer`, plus the library crates if you want to call it
  from your own code. Matter can be plugged in through a trait, on the processor and the GPU.
- **A Python interface** (`pip install numerical-relativity`) for running and analysing.

What it can do today: orbiting black-hole binaries through merger (one standard binary's final black hole matches
the SXS catalogue to 0.01% in mass, its waveform converges to the catalogue's), neutron stars that oscillate,
migrate or collapse to black holes, mesh refinement (fixed, moving and adaptive), and initial-data solvers.
What it can't do yet: runs across several GPUs or machines, magnetohydrodynamics, neutrinos; neutron-star mergers
are being built now.

How it's made: I lead the project and make the decisions; most of the code was written with an AI assistant
(Claude, by Anthropic), with every result checked by tests and against published work. I'd rather say that
plainly than leave it for you to guess.

Links:
- Website, with films of a black-hole merger: https://numericalsolution.com
- Guide: https://numericalsolution.com/docs/index.html
- Code: https://github.com/ncnielsen/roemer (MIT OR Apache-2.0)
- crates.io: https://crates.io/crates/numerical-relativity

I'd be glad of feedback on the Rust side: the crate structure, the GPU interop, the API. Questions are welcome
here or in the project's forum.

Niels Christian Nielsen

---

## 2. r/rust

**Title:** I simulate black-hole mergers in Rust on one GPU, with every GPU result bit-for-bit equal to the CPU

Body: the same text as above, shortened: the first paragraph, the four bullets, the "can / can't do yet"
paragraph, the AI-assistance paragraph, the links; plus one image: the 3D wave spiral poster
(https://numericalsolution.com/img/r1/r1_surface.webp) or the black-hole close-up.

---

## 3. This Week in Rust

No submission: since issue 664 (rust-lang/this-week-in-rust issue 8575) the Project/Tooling Updates section takes
links only from r/rust, at the editors' discretion. The r/rust post is the route. Read r/rust's community
guidelines before posting (AI-written posts may be restricted: put the opening and closing in your own words).

---

## Notes for the user

- Names no other codes (our rule).
- States the AI assistance plainly (authorship rule: Claude's role stated in full, not downplayed).
- Every number is from the website or the repository; check the "33 card models" and "0.01%" at posting time.
- Post on users.rust-lang.org first; r/rust the same or next day (which also puts it in front of This Week in Rust's editors).
