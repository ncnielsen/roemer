# The first binary: an equal-mass black-hole binary through merger and ringdown (roadmap 2g, 13 Dec 2026)

> **Also affected by an initial-data error** (found 13 Dec, evening, fixed in 0.6): every refinement box solved the
> puncture equation with far-field boundary values of its own source, so the data near the black holes depended
> on the box sizes. These numbers are not final.

> **Not R1.** This run was meant as the R1 configuration of Brügmann et al. 2008, but Claude took its parameters
> from memory instead of the paper, and they were wrong. Checked against the paper the same day (Sec. VI.A): R1 has mass parameters 0.483 and momenta 0.133;
> this run had 0.4824 and 0.13808, about 4% more momentum (initial J 0.899 against 0.866), hence fewer orbits
> (about 1.5 against 1.8). It stays as the first binary through merger; the corrected R1 is `binary_r1.toml`
> (files renamed from binary_r1.* to binary_p13808.*).

Run file `verification/orbiting-binary/runs/binary_p13808.toml`: Bowen–York punctures with quasi-circular momenta (mass parameters
0.4824 at x = ±3.257, momenta ±0.13808; meant as the "R1" configuration of Brügmann et al. 2008 (parameters taken from memory, wrong), to be checked
against the paper), 7 levels (outer boundary 80, finest spacing 1/32), one chain of 45³ boxes per black hole from
level 5 on, on the RTX 4090 next to the production runs: 6918 s.

## Orbit and merger

- About 1.5 orbits (tracks: the punctures at (3.26, 0) at t = 0, (2.19, 2.31) at t = 20, (−2.81, 0.67) at t = 60, …).
- The chains merged level by level as the holes approached: level 5 at t = 13 (the boxes are wide), level 6 at
  t = 117.5, the finest at t = 147.5.
- **Common horizon** from t = 150 (M_irr 0.874), settling by t ≈ 170.

## The remnant (common horizon, t = 170–250)

| | this run | equal-mass non-spinning reference |
|---|---|---|
| dimensionless spin χ | 0.6875 (±0.0001 over t = 170–250) | 0.68646 ± 0.00004 (Scheel et al. 2009, arXiv:0810.1767) |
| Christodoulou mass M_H | 0.9649; per initial horizon masses (2 × 0.5028): 0.9596 | final/initial mass 0.95162 ± 0.00002 (same source) |
| irreducible mass | 0.8964 | |
| J_z | 0.6401 | |

The spin agrees to 0.15%; the mass ratio is 0.8% high (resolution: the finest spacing M/32 is coarse for this;
to be checked with a convergence series). The reference values are confirmed against the paper; R1's initial
parameters still have to be checked against Brügmann et al. 2008.

## Radiation (`nr-run waves binary_p13808.h5 --mass 1`, Ψ₄ modes l ≤ 4 at r = 30, 40, 50)

| r | E_rad | J_z,rad |
|---|---|---|
| 30 | 4.33·10⁻² | 0.282 |
| 40 | 4.04·10⁻² | 0.267 |
| 50 | 3.88·10⁻² | 0.259 |
| extrapolated (order 1) | 3.44·10⁻² | 0.243 |

**Balance:** M_H + E_rad = 0.965 + 0.034 = 0.999 against the initial total mass ≈ 1. J_final + J_rad = 0.640 + 0.243
= 0.883 against the initial 2 × 3.257 × 0.13808 = 0.899 (1.8% short; finite radii and resolution).
Waveforms at infinity: `binary_p13808_waves.csv` (u, R ψ_lm and R h_lm for every mode).

## Lessons for the next run

- The individual horizons are found only to t ≈ 20: in the moving-puncture gauge they grow in coordinate size and
  outgrow the finest chain box (half-width 0.69, minus the finder's margin). Search them one level coarser
  (`level = 6`).
- The constraint observer was placed on a box containing the punctures, where H is infinite: use a shell
  (`r_in`) outside the black holes.
- Still to do for 2g: the (2,2) waveform against a catalogue waveform, a resolution series, and checking R1's
  parameters and the reference values against their sources.
