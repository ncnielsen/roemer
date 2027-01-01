# Review of Study 3's open question: the merger time of R1 (an independent AI review, 17 Dec 2026)

Read-only; this is the only file written in the repository. No simulation was run. Marks: **[measured]** read from the vector figures in the papers'
own arXiv sources, or from our output files; **[read]** from a paper's text; **[inferred]** my explanation.

# Verdict: the question can be closed. There is no 7 M delay.

We compared our waves at r = 40 with a time that the paper almost certainly measured at r = 30. Its text says "extracted at 40M", but its own figure, its orbit and its
curve of the radiated angular momentum all say otherwise. Compared at r = 30, the two codes agree to 0.4 M:

| \|rΨ₄\| (2,2) at its largest, r = 30, in units of M = M₁ + M₂ = 1.010 | t |
|---|---|
| Brügmann et al. 2008, Fig. 7 (bottom), extrapolated at fourth order **[measured]** | 201.05 |
| ours, Z4c: coarse, 1.2×, 1.5×, wide boxes **[measured]** | 200.7, 200.3, 200.7, 200.6 |
| ours, BSSN 1.5× **[measured]** | 199.6 |

## The evidence

**1. The paper's text and its figure disagree.** The text (Sec. VI.B) gives t_max = 203.9 ± 0.2 M (fourth order) and 204.65 M (second order). Fig. 7, which shows the same two
extrapolations, has them at 201.05 and 201.8 M **[measured]**. In the arXiv source the figure's file is `tMaxRad_BAMchi2_r30_mainPsi4.eps`, and the panel above it is
`chi2-r30_4thorder.eps`: both r30.

**2. The two pairs of numbers are the same times in two units [inferred].** 201.05 × 1.010 / 0.996 = 203.88 and 201.8 × 1.010 / 0.996 = 204.64. So the figure divides by the
sum of the two masses (1.010) and the text, it seems, by the total energy (0.996). Both give 203.06 in code units; ours is 202.7.

**3. The orbits agree, without waves or any radius.** Time at which the punctures are at distance r from the centre, the paper's run with η = 2 (Fig. 15, dashed) against ours, in M **[measured]**:

| r / M | paper | ours, 1.5× | difference |
|---|---|---|---|
| 2.75 | 82.3 | 81.8 | −0.5 |
| 2.50 | 100.3 | 99.7 | −0.6 |
| 2.25 | 115.8 | 115.3 | −0.5 |
| 2.00 | 127.7 | 127.2 | −0.5 |
| 1.75 | 137.5 | 136.9 | −0.6 |
| 1.50 | 144.9 | 144.2 | −0.7 |

If anything, ours is slightly earlier. A merger 7 M late is excluded.

**4. The angular momentum at r = 30 falls fastest at the same time:** 195.0 M in the paper's figure (`J_et1_et2_r30`), 195.4 M in ours **[measured]**.

**5. Other codes, same binary [measured].** Highs and lows of Re Ψ₄ (2,2) around the merger, in each paper's own time units:

| | r | successive extrema |
|---|---|---|
| Baker et al. 2006, medium grid | 30 | 198.8, 205.3, 211.2, 217.1, 222.8 |
| Baker et al. 2006, fine grid | 30 | 200.2, 206.7, 212.7, 218.6, 224.3 |
| ours, 1.5× | 30 | 198.1, 204.5, 210.5, 216.3, 222.1 |
| LEAN, Sperhake 2007, finest grid | 60 | 228.3, 234.6, 240.6, 246.4, 252.2 |
| ours, 1.5×, r = 50 plus the 10 for the way to 60 | 60 | 229, 236, 242, 247, 253 |

All within about 2. At r = 40 a peak at 203.9 would put the paper's code some 7 M ahead of LEAN, with which the same paper reports "excellent agreement" (after a time shift).

**6. It couldn't be r = 40 anyway.** From r = 30 to 40 a wave needs 10.6 code units (our runs: 10.7 to 10.8). The paper's orbit and J curve fix the arrival at 30, so the arrival at 40 is near 211 M, where ours is
(211.0 to 211.3).

## What I couldn't settle
- Point 2 is an explanation that fits four numbers to 0.02, not something the paper says. The authors could confirm it and the radius in one line.
- The 2021 comparison of GR-Athena++ with the same BAM code (arXiv:2101.08289, Fig. 10) shows the strain's lows 5 to 6 later than ours from the first wave on (62.8 against 58.1, 167.6 against 161.2).
  A difference in the orbit would start at zero and grow, so most of it must be the zero of the plotted retarded time; about 1.5 of drift remains. **[inferred]**
- R1's momentum is known to three digits. Baker et al. give J = 0.868, which needs 0.1333, not 0.133 (J = 0.8664). With 0.133, as in Brügmann et al.'s text, we match them, so they most likely used it as printed.

## Why the search went round in circles
Every test changed something on our side (resolution, boxes, damping, data, gauge, formulation), and each left the peak where it was. That was the clue: the arrival of a wave far away doesn't depend on
coordinates or formulation, so seven tests without effect point to the number one compares with. Worth a rule: before a third test of our own, recompute the reference from the paper's figures. The BSSN work isn't lost;
it is an independent confirmation.

## What to change
1. `studies/orbiting-binary/README.md:13-16` and `results/README.md` (table row at `:18`, `:27`, the section at `:33-57`, `:118-120`): close the point, with the r = 30 comparison.
2. Roadmap 2g-b: done. `distribution_plan.md:30` (D13) says the announcement stays passive "until 2g-b is resolved", so that condition is now met; the owner decides.
3. `CHANGELOG.md:521, 620`: leave the history, add an entry that corrects it. The comments in `runs/binary_r1_bssn.toml:8`, `binary_r1_kappa0.toml` and `binary_r1_spectral.toml` can point to the new section.
4. Website: `data/facts.json` (`study3_merger_delay`), Study 3's pages (`results.html:79-87`, `index.html`, `progress.html`), `studies.html`, `verification.html`, and Study 3's status, "Completed, with open points".

Suggested wording: "The merger time agrees with the paper to 0.4 M when both are measured at the same radius (r = 30). The paper's text gives the radius as 40, but its figures show 30."

5. If the owner wishes, a short, friendly question to the authors: was t_max in Sec. VI.B measured at r = 30, and in units of E_ADM?

## Still open in Study 3 (smaller, not examined here)
- The angular-momentum balance is 2.8% over (0.890 against 0.866); the radiated part, extrapolated from r = 30 to 50, is suspect.
- The strain from double integration doesn't converge; the study says so openly.

## How the figures were read
arXiv e-print sources of gr-qc/0610128, gr-qc/0606079, gr-qc/0602026 and 2101.08289; EPS and PS converted to paths, axes calibrated on the tick marks (reading error about 0.1 M; the PNG of the last about 0.3).
Our side: `binary_r1*.h5` through the package's `h5dump` example; peaks by a parabola through five samples.
