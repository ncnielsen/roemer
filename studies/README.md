# Studies

A study is a scientific question answered with the numerical-relativity software: its own
code (usually a crate that depends on the software), run files, results, analysis tools and
documents, kept apart from the software and from other studies.

| Study | Folder | Question | Status |
|---|---|---|---|
| 1. Spacetime pumping | [`spacetime-pumping/`](spacetime-pumping/) | Can a rotating pattern of light pump rotation into spacetime and make it accumulate? (original research) | Paused until the software is at par |
| 2. Unstable neutron star | [`unstable-star-collapse/`](unstable-star-collapse/) | How does an unstable star migrate or collapse to a black hole? (benchmark) | Under way |
| 3. Orbiting black-hole binary | [`orbiting-binary/`](orbiting-binary/) | Does the software reproduce an equal-mass binary's merger, remnant and waveform? (benchmark) | Under way |
| 4. Binary neutron-star merger | [`neutron-star-merger/`](neutron-star-merger/) | Does the software reproduce what established codes find for a standard equal-mass binary: merger time, waveform, the remnant's collapse? (benchmark) | Under way |
| 5. Frontier: a magnetised merger with neutrinos | [`frontier-bns/`](frontier-bns/) | Does the software reproduce Wen et al. 2026 (model 0000: APRLDP table, FUKA data, GRMHD, M1 neutrinos): merger time, f₂, field amplification, neutrino luminosities, outflow? (0.10's release gate) | Planned: inputs being made, run files written |
| Moving excision (methods, 2n-b) | [`moving-excision/`](moving-excision/) | Can moving black holes be excised on Cartesian grids stably and accurately through a binary's merger? (numerical methods) | Planned, 19 Dec 2026: stages 0–2 start on a processor |

## Layout of a study

```
studies/<name>/
  README.md        the question, where everything is, how to reproduce
  Cargo.toml src/ examples/   the study's crate, if it needs its own code (depends on the software's crates)
  runs/            run files and queue scripts
  results/         data and write-ups (README.md per phase)
  tools/           analysis scripts
  docs/            research plan and other documents
```

## Adding a study

1. Create `studies/<name>/` with the layout above; add the crate to the workspace members in the
   top-level `Cargo.toml` (it depends on `numerical-relativity` by path and version).
2. Put user-facing material on the website under Studies (`studies.html`), with its own tab strip.
3. Plan films: where it makes sense and is possible, a study's runs include plane or 3D output for animations, rendered
   for the website with a caption that says what the viewer sees (as Studies 2 and 3).
4. A study never changes the software's behaviour: software changes go through the software's tests
   and the bit-for-bit regression gate.

Software-level benchmarks (standard testbeds, black-hole tests) are not studies: see
[`../benchmarks/`](../benchmarks/).
