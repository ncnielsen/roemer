# Research

A research project is a scientific question answered with Roemer, the numerical-relativity software: its own
code (usually a crate that depends on the software), run files, results, analysis tools and documents, kept apart
from the software and from the other projects. On the website: [Research](https://numericalsolution.com/research.html).

| Research project | Folder | Question | Status |
|---|---|---|---|
| Moving excision (methods, 2n-b) | [`moving-excision/`](moving-excision/) | Can moving black holes be excised on Cartesian grids stably and accurately through a binary's merger? (numerical methods) | Stages 0–2c done, 20 Dec 2026: gate 2c (the last round) gives the fallback, comoving spherical shells, now binding; every closure judged in it (null-direction copies, a quartic fill of uncovered points) blew up with the moving hole. Best Cartesian closure: E1c, stable, order 3.3–3.4 at rest but 2.5–2.9 moving. Next: draft 2 of the plan |
| Outer boundaries (methods, 7c) | [`outer-boundaries/`](outer-boundaries/) | Which outer condition absorbs waves and preserves the constraints on a cube? (a linear model) | 23 Dec 2026: every condition tried is unstable; today's boundary stays, further out (D66) |

Reproductions of published papers are not research projects: they are in [`../verification/`](../verification/).

## Layout of a research project

```
research/<name>/
  README.md        the question, where everything is, how to reproduce
  Cargo.toml src/ examples/   the project's crate, if it needs its own code (depends on the software's crates)
  runs/            run files and queue scripts
  results/         data and write-ups (README.md per phase)
  tools/           analysis scripts
  docs/            research plan and other documents
```

## Adding a research project

1. Create `research/<name>/` with the layout above; add the crate to the workspace members in the
   top-level `Cargo.toml` (it depends on `numerical-relativity` by path and version).
2. Put user-facing material on the website under Research (`research.html`), with its own tab strip: every
   research project has its own page and an entry in the list, from its start, whatever its kind or status
   (the Author, 20 Dec 2026, D39).
3. At least one visualisation per project where it makes sense (D40, the Author, 20 Dec 2026); if none does, say why in
   the project's README. Plan it before the first run: the runs include plane or 3D output for animations,
   rendered for the website with a caption that says what the viewer sees.
4. A research project never changes the software's behaviour: software changes go through the software's tests
   and the regression gate of computational equivalence.

Software-level benchmarks (standard testbeds, black-hole tests) are in [`../benchmarks/`](../benchmarks/).
