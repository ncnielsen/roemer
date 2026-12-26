# Characteristic extraction (CCE)

> **Nothing here is approved.** Ask the Author before you change anything because of this page (rule zero, `../00_START_HERE.md`).
> This is the full report of one review pass. Where it differs from `../02_findings.md`, that file is right: it holds the state after the second look.
> Paths: `<REPO>` = a checkout of 0.15.0 (tag `v0.15.0`; the review was made on the commit before it, with the same program code). "Main" in this report means 0.14.0.
> `evidence/` = the folder beside `subsystems/`. Severities here are the reviewer's own.
>
> **Later note of the lead reviewer:** The review was ended here. This is a first version from reading; the probes that it announces were not made.

(First version, from reading; the probes that decide severities follow and are added one by one.)

## Read
- In full: all of `solver/src/cce/` (15 files, 4,738 lines), `benchmarks/tools/cce_gate.py`, `cce_gate_b.py`, `cce_energy.py`, `cce_gate_diagnostics.py`,
  `cce_stage0.py`, the guide page `docs/guide/src/null-infinity.md`, `verification/orbiting-binary/results/cce/high_modes.md`, `cce/README.md`,
  `memory/README.md`, and the comparison with the other public code (`git show 8c298178:verification/side-by-side/waves-at-infinity/`: plan, read-me, results, tools).
- In part: the entries on CCE in `CHANGELOG.md`, `coordination.md` and the three earlier reviews.
- Not read: the other code's source. Its published papers and equations only.

## Findings

### CCE-1. `--radius R` silently replaces the recorded radius of the sphere
- Severity: medium (wrong waveform without a word, from one wrong option). Evidence: READ (a probe follows).
- Where: `solver/src/cce/cli.rs:327-330`, `pick_series` `:246-256`. On `main`: yes.
- With a single worldtube series, or with `--series NAME`, `--radius 50` is taken as the radius although the file says 30.
- Change: refuse a `--radius` that differs from the attribute `<series>.radius`; keep it for files without the attribute. No result of a correct call moves. S.

### CCE-2. A failure late in the evolution throws away everything computed before it
- Severity: medium. Evidence: READ. Where: `evolve.rs:616-623` (`run` returns the error, not the samples), `cli.rs:370`. On `main`: yes.
- The project met it: "not finite at u = 243.2" after 1,200 good hypersurfaces, nothing written.
- Change: return the samples with the error, write them with an attribute `ended`, exit code 1. No result moves. S.

### CCE-3. `--l-max 1`, `--radial 1`, `--l-out 0` and `--l-out 1` end in a panic, the last one after the whole evolution
- Severity: low. Evidence: READ (a probe follows). Where: asserts `swsh.rs:134`, `radial.rs:22`; `unwrap` `cli.rs:386`. On `main`: yes.

### CCE-4. The header of `equations.rs` states the wrong meaning of its inputs
- Severity: low today, high for whoever rewrites from it. Evidence: READ (a probe follows). Where: `equations.rs:3-4` against `evolve.rs:119-179, 317-327`.
- It says every angular derivative is taken at fixed y. The caller converts them all to constant Bondi radius first, and must.

### CCE-5. The record of short waves loses accuracy in time interpolation
- Severity: to be decided by a probe. Evidence: MEASURED for the interpolation alone (`evidence/cce/time_interp.py`).
- Where: `worldtube.rs:154-195` (8 points, the derivative of the same polynomial, which jumps where the stencil moves).
- Relative error of the time derivative at the default sampling of 0.5: 4e-7 at ω = 0.54 (the wave), 5e-5 at 1.1, 6e-4 at 1.6, 3e-3 at 2.0, 1.2e-2 at 2.5.

## Checked and found right (so far by derivation on paper)
- Boundary values: β = −½ ln ∂_λ r, U, W from the inverse metric in null coordinates, (∂_u J) at fixed Bondi radius, the coefficients of the inverse-cubic first hypersurface.
- At infinity: h = conj(J⁽¹⁾ + ððů) with ð on a cut of constant û, N = e^{−2β}(∂_û J̄⁽¹⁾ + ð̄ð̄ e^{2β}), E = ∫|N|²/16π, the factor of J_E.
- Ψ₄: B equals −N identically, so the series `psi4` is −∂N/∂ů exactly, also beyond the linear regime; it is no independent check of the news.
