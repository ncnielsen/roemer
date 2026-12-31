# Introduction

<p align="center"><img src="https://numericalsolution.com/img/roemer/roemer-logo.svg" alt="Roemer" width="300"></p>

Welcome. This guide is for anyone who wants to simulate spacetime with **Roemer**, the numerical-relativity
software whose crates are `roemer`, `roemer-core` and `roemer-gpu`: black holes
that orbit and merge, neutron stars that oscillate or collapse, and the gravitational waves they send out. The
software is open source, written in Rust, and runs on the processor or on an ordinary graphics card, with
computationally equivalent results (identical to the last bit).

You don't need to know Rust to use it. A simulation is a short text file that says what to set up, how long to
run and what to measure. One command runs it and writes everything into a single file that Python, or any tool
that reads HDF5, can open.

**Where to begin.** Install it ([Installation](installation.md)), then follow [Your first run](first-run.md): a
neutron star on a laptop in a few minutes. Before you use it for science, read the
[Known limitations](known-limitations.md). After that, the [run-file reference](run-files.md) is the chapter you'll
come back to most. If you want to go further (use the software as a library in your own program, add your
own kind of matter, run on a graphics card or on several machines), the later chapters show how, and
[Design](design.md) explains how it is built inside.

**Elsewhere.** What the software can and can't do yet is on the
[Software](https://numericalsolution.com/software.html) pages, the evidence that it is right on
[Verification](https://numericalsolution.com/verification.html), and what comes next on the
[Roadmap](https://numericalsolution.com/roadmap.html). The API reference is on
[docs.rs](https://docs.rs/roemer-core). Questions and ideas are welcome by email (the address is at the bottom of every page of
[numericalsolution.com](https://numericalsolution.com/)); reports of anything that doesn't work go to the
[issues](https://github.com/ncnielsen/roemer/issues).
