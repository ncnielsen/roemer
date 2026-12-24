# A blind binary of black holes: mass ratio 2 (D84)

24 December 2026. Written and committed before any run of this binary by this software, coarse or fine. **Nothing is queued.**

**Why.** Checks 2 and 3 of `verification/soft-checks` (the equal-mass binary R1 against the catalogue and the paper) pass, but their marks were written when our numbers were known.
This is the same check 2, with the same marks, on a binary that nobody has computed with this software: two holes of masses 2 : 1, without spin.

## The reference

**SXS:BBH:2425** (catalogue v3.0; read from the catalogue's index file on 24 December 2026): mass ratio 1.9999, no spins, eccentricity 2.5·10⁻⁴, 15.4 orbits, remnant mass 0.9611887 and spin 0.6234113, masses 0.6666258 and 0.3333258.
In units of the sum of the masses the remnant has **0.96124**.
- Why this one: it replaces SXS:BBH:0169, which the catalogue marks as deprecated, and it is nearly circular, as ours is meant to be.
- The other nearly circular entries at this mass ratio (0169, 0184, 1166, 1222, 2497) have masses from 0.96116 to 0.96128 and spins from 0.62343 to 0.62345: the choice moves the mark by less than a tenth of its width.
- Why mass ratio 2: unequal enough that an error in the handling of two different holes shows (odd modes, a kick, boxes of two sizes), and the smaller hole still affordable.

## The binary

Punctures with Bowen–York data as in R1. Separation and angular momentum from **Berti et al. 2007** (arXiv:gr-qc/0703053), Table II, row q = 1.99: D = 7.040 M_ADM, J = 0.7870 M_ADM²; 1.93 orbits, common horizon at 217.5 M_ADM. No radial momentum, as there.
Solved here with the spectral solver so that the masses of the punctures' own ends are 2/3 and 1/3 (**M = 1**):

| | larger hole | smaller hole |
|---|---|---|
| mass parameter | 0.6492319 | 0.3147880 |
| x | 2.318188 | −4.636376 |
| momentum along y | 0.110433 | −0.110433 |

M_ADM = 0.9878642. The paper's row says 1.99 and we take 2.000, the catalogue's value; J has four digits.

## The runs

| | `runs/binary_q2.toml` (**judged**) | `runs/binary_q2_coarse.toml` (not judged) |
|---|---|---|
| grid | that of `binary_r1f.toml` with an eighth level: 121³, spacing 4/3 to 1/96, boxes 69³ | every spacing times 1.5 |
| points per mass of the smaller hole | 32 (R1's judged run: 24) | 21 |
| end | t = 310 | 310 |
| memory (`roemer check`) | 12.3 GB at the start, at most **31.9 GB** once the boxes merge | at most 8.8 GB |
| time, RTX 4090 | **about 11 h** (R1 at M/32 took 3320 s; × 5.06 for M/48 × 1.84 for the eighth level × 310/250) | about 2 h |

- The upper bound of the memory does not fit 24 GB. A card of 48 GB is safe. On the RTX 4090 only with `ram_expansion = "auto"`, slower by an amount nobody has measured for this run.
- The judged run comes first. The coarse one says afterwards how far the numbers move with the spacing, and does not enter the verdict.
- Program: the released 0.15, or a later one, named beside the result.

## Marks: those of check 2, unchanged

| | mark | from |
|---|---|---|
| a. mass of the final hole / M | **0.96124 ± 0.0007** | Brügmann et al. 2008, Sec. VI.B, as in `soft-checks/plan_marks.md` |
| b. its spin χ | **0.62341 ± 1 %** | the same |
| c. mismatch of Ψ₄ (2,2) over [−150, +30] M about its peak, against the catalogue | **≤ 10⁻³** | Hannam et al. 2009, abstract and Sec. IV |

**Passed only if all three are inside.** Measured by `tools/judge_q2.py`, committed with this plan and tried on the R1 run, where it gives check 2's numbers again (0.95128, 0.6875, 8.48·10⁻⁴).
- a and b: means of `M_H` and `chi` of the common horizon from 58 to 88 after its first appearance. That is R1's window (220 to 250; first horizon at 162).
- c: `roemer waves RUN.h5 --mass 1.0`, everything else at its default (as for R1, from r = 30, 40, 50) (*wrong, see the amendment: order 1*); the catalogue's highest level, extrapolated with N = 2. R1's own record ended 25.8 M after the peak; less than 25 M is not judged.

*Caveats, written now:* the marks come from papers on the **equal-mass** binary. The mass mark is 2 % of R1's radiated energy; here less is radiated, so the same ± 0.0007 is a little wider in proportion. c uses Ψ₄ with flat noise, not the detectors' curves of the paper.
The catalogue's binary has 15 orbits and ours 2, so what the start leaves over (eccentricity, first burst) is in our numbers.

## Predictions

| | prediction |
|---|---|
| a | 0.9609 (0.9604 to 0.9613): R1's judged run lies 0.0003 low. Inside |
| b | 0.6245 (0.622 to 0.627): R1 lies 0.0011 high; the paper of the initial data has 0.626. Inside |
| c | 1.0·10⁻³ (0.5 to 2·10⁻³). **Open**: R1 has 0.85·10⁻³, and modes of odd m can leak through the extrapolation |
| common horizon | at t = 215 ± 5 |

## Stopping rules

- The judged run is made once. If it stops with an error, or no common horizon is found by t = 252, it is reported as failed or not judged, as `judge_q2.py` says; the grid is not changed and tried again under this plan.
- Ended from outside: it goes on from its checkpoint, and that is said.
- No mark moves. If c alone misses, the check fails; the coarse run then says whether the miss shrinks with the spacing.
- Whatever comes out, checks 2 and 3 of R1 keep their verdicts and their caveat.

## Amendment, 24 December 2026, before any run: the waveform is extrapolated at order 1

The plan above said "`roemer waves` … everything else at its default (as for R1)". **That was wrong: the default is order 2, and R1's stored waveform is of order 1**, although `results/README.md` says order 2. Found while another judge was tried on R1. Shown by
fitting the recorded spheres again: order 1 in the areal radius gives the stored series with the factor 0.9997 and a difference of 0.08 %; order 2 differs by 14 %.

R1 at M/48, mismatch of Ψ₄ (2,2) with the catalogue, today's program (spheres at 30, 40, 50, one sample per M): **order 1: 7.8·10⁻⁴** (stored, before a correction of the length of the tetrad: 8.5·10⁻⁴); **order 2: 9.5·10⁻³**, nine times over the mark. The program itself warns that order 2 needs 20 samples per
period and spheres farther apart; here there are 13.

- **The mark stays 10⁻³. The method is `--order 1`, that of check 2**, whose marks this check takes over. The judge now makes the waveform itself, so that no other order can slip in; on R1 it gives 0.95128, 0.6875 and 7.84·10⁻⁴.
- Order 2 and the formula with ℓ (`--method formula`; R1: 4.7·10⁻⁴) are reported beside it, not judged.
- This is known from R1 only; no wave of this binary exists. The predictions stay as they are.
