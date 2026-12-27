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

## Second amendment, 24 December 2026, before any run (D89): the way to infinity, chosen without R1's result

By D89 check 2 counts as **not judged yet**, because its pass hangs on the order of the extrapolation, and **this binary decides it**. Order 1 was taken over from R1, whose mismatch was known; that is no reason. So the method is chosen again. This replaces the first amendment.

**The method: the published formula from one sphere** (Nakano et al. 2015, arXiv:1503.00718; `roemer waves --method formula`, order 2 in its own series), **from the outermost sphere, r = 50.**

*The reason.* On 108 waves with a known value at infinity, by a mark committed before that measurement (branch `plan/waves-default-0.16`, `verification/soft-checks/plan_waves_default.md`), it was in no case the worse choice than order 2, and better by a factor 1.5 in 99 of 324
comparisons; order 1 was worse in 196. No catalogue is in it. The polynomials have a reason against them here: the spheres (30, 40, 50) are less than a factor of two apart, so that order 2 multiplies their errors by about 5, −17 and 13, and order 1 leaves out the near zone's 1/R², which is large at these radii.
The formula has no order to choose and combines no spheres. Outermost, because its own error falls with R.
*What was known.* The formula's mismatch for R1 was seen before (4.7·10⁻⁴ at M/48, inside the mark), and one of the three kinds of test waves has R1's spectrum. The choice does not rest on either, but it was not made in ignorance of them. Of this binary nothing is known.

**What is judged and what is said beside it**

| the formula from r = 50 | the formula from 40 and 30 | verdict of c |
|---|---|---|
| ≤ 10⁻³ | both ≤ 10⁻³ | inside |
| > 10⁻³ | both > 10⁻³ | outside |
| either | at least one on the other side of the mark | **not judged**: the answer hangs on the sphere |

- The polynomials of order 1 and 2 are printed by the judge and stand beside the verdict in every text, **and do not change it**, whatever they give. Expected: order 2 misses the mark, order 1 may lie on either side. If they disagree with the formula, the text says so and by how much.
- c not judged, a and b inside: the check is not judged, and check 2 stays so. a or b outside: it fails.
- The check passes: check 2 is passed *by this binary*; R1's own row keeps its history. It fails: check 2 is failed.

**The run file** (changed before any run): Ψ₄ is recorded every coarse time step instead of once per M. It takes the number of samples out of the question for the polynomials too. The evolution is the same. The spheres stay: beyond 50 the coarsest grid damps the waves more, and the boundary is at 80.

**Prediction for c**, new: 0.7·10⁻³ (0.3 to 1.5·10⁻³), still open. a, b and the horizon as before.
**Caveat, new:** the formula is for a hole without spin; the final hole has 0.62. What that does to the shape is not known here; it is in the number and is not corrected.

*The judge tried on R1's runs, after this amendment was committed (0aeaebab):* M/48: 0.95128, 0.6875; formula from r = 50, 40, 30: 4.72, 4.69 and 4.27·10⁻⁴; order 1 7.8·10⁻⁴, order 2 9.5·10⁻³. M/32: a outside, as known, so the judge can fail; formula 7.2·10⁻⁴ from r = 50. Two faults
of the judge were mended by it: the trimmed copy of the output still listed the removed columns, and a polynomial that covers too little of the wave ended the judgement although it decides nothing. No rule of the table changed.

## Third amendment, 24 December 2026, before any run (D97, D98): the waveform at infinity, and the recoil

By D98 the comparison of our CCE waveform with the catalogue counts as **in progress**, because its criteria were changed after a first miss. **This binary decides it**, with the criteria below. **Checks a, b and c and their marks do not change.** The CCE check has a verdict of its own.

**Added to both run files:** two recording spheres for CCE, r = 30 and 50, l to 16, every coarse time step; and Ψ₄ to l = 6 instead of 4, for the recoil. Memory by `roemer check` unchanged (12.26 GB at the start, at most 31.89 GB). That recording changes no evolved number is tested on the coarse file; the result stands at the end of this section.
**What is run:** `roemer cce RUN.h5` for each sphere, everything at its default (l to 24, 12 radial points, start at t = 0). **Judged is r = 50**; a number for which r = 30 lies on the other side of its mark is *not judged*, as in c.

**The reference's own error**, measured on the catalogue alone (SXS:BBH:2425, highest level, N = 2, against the next level, N = 3 and N = 4): mismatch of the news at most 1.2·10⁻⁷, of the strain 1.7·10⁻⁷; peak of the news 0.007 %; ringdown frequency 0.002 %. It plays no part. These are extrapolated waves, not CCE: both must give the same (2,2) wave.

| | Judged, over [−150, +30] M about the peak of the news | Mark | Where the mark comes from |
|---|---|---|---|
| d | mismatch of the **news** (2,2) | ≤ 10⁻³ | Hannam et al. 2009, as for c |
| e | height of the news' peak against the catalogue's | ± 2 % | the scheme: the mismatch is blind to it. On the grid at r = 50 (spacing 4/3) a fourth-order radial derivative of a wave with ω = 0.55 errs by (ωh)⁴/30 = 1.0 %, the dissipation takes 0.2 %; doubled and rounded down |
| f | mismatch of the **strain** (2,2), a constant removed | ≤ 10⁻³ | as d |
| g | ringdown frequency, straight line through the news' phase, +10 to +40 M | ± 0.5 % | what marks a and b allow the final hole: 1 % in the spin moves it by about 0.4 % |
| h | ringdown damping, the same stretch | ± 5 % | half of the old gate's 10 %; no better source found |

**Passed only if all five are inside.** `tools/judge_q2_cce.py` and `tools/sxs_modes.py`, committed with this text.

*Why these measures.* The **news** has no free constant: a supertranslation, the freedom that two waveforms at infinity always have, adds constants to the strain's modes and leaves the news alone to first order. For the **strain** just that constant is fitted and removed, and nothing else: no drift, no filter. **The strain rebuilt from the news with a cut-off frequency, which R1 passed with after its first miss, is not used**: it hides a slow drift, and a drift would be our error. The strain as it is stands beside it.
*What was known.* R1's numbers: news 1.1 and 1.4·10⁻⁴ over a shorter window; its raw strain missed the first criterion badly (0.25 to 0.30), before three faults were repaired. How its strain does today by *this* measure was not looked up before this was written. Of this binary nothing is known.

**Predictions:** d 3·10⁻⁴ (1 to 8), inside; e −1 % (−2 to 0), inside; **f open, more likely outside** (a slow drift of h at r = 30 was seen on R1); g and h inside. So the check as a whole more likely ends *not judged* or failed than passed: about 40 % for passing.
*Beside it, not judged:* the modes (2,1), (3,3), (3,2), (4,4), of which the odd ones have never been compared with anything here, and the growth of h₂₀ (the memory has a row of its own).

**The recoil** is recorded for a check planned on `verify/new-checks-0.16`, with marks of its own, to be committed before the run. For that plan, from the catalogue alone: its metadata gives 152.4 km/s, from the final hole's motion; the momentum carried by its own waves, summed by us, is 146.5 km/s with all modes to l = 8 over the last 3000 M, 147.8 with l ≤ 4. So the reference itself is uncertain by 4 %, and modes to l = 4 or 6 are enough.

*The judge tried on R1 after this text was committed (46283208)*, at M/32, the only spacing with such spheres, against SXS:BBH:1132: d 2.7·10⁻³ at both spheres, outside; e −1.2 % and +0.3 %, inside; f 1.3 and 1.4·10⁻², outside; g and h inside; memory 0.057 against 0.061. So the judge can fail, and nothing in it was changed.
The strain's miss is not a constant: a slow part of h₂₂ remains. From M/32 to M/48 a fourth-order error falls by 5, which would bring d to about 5·10⁻⁴ and f to about 2.5·10⁻³. **Prediction for f, now: outside.** The marks stay.

**That recording changes no evolved number, tested** (24 December; the coarse file with and without this amendment, on the processor, to t = 2): the punctures' tracks, the three horizon records and the constraints are identical to the last bit. Ψ₄ differs by at most 1.1·10⁻¹⁰, for a (2,2) mode of 4·10⁻⁶ at r = 30: l to 6 is read off a finer grid on the sphere than l to 4. That is the measurement, not the evolution, and it is far below the marks of check c.

## Fourth amendment, 26 December 2026, before any run: the grid, the spheres, and what has to come first

No run of this binary exists. From the known binary read farther out (`../far-spheres/PLAN.md`, sections 8 and 9), whose rules said beforehand what each answer means here. **Criteria a to h and their marks do not change.**

**The judged file is `runs/binary_q2_far.toml`** in place of `binary_q2.toml`:

| | Before | Now | Why |
|---|---|---|---|
| grid | 8 levels, edge at 80 | **9 levels, edge at 160**; the finer levels are the same, 4/3 at the spheres, 1/96 at the holes | the edge touched the waves by the rule |
| Ψ₄ | r = 30, 40, 50 | **r = 40 to 70, every 5, 48 rings** | r = 70 costs no accuracy (1.03 and 1.14 times the mismatch of r = 50); 12 rings gave up to 14 % more mismatch |
| record for infinity | r = 30, 50, l to 16 | **r = 50, 70, l to 32** | 86 % of the noise in l = 5 to 8 was the reading |
| written | every 1/3 | every 2/3, the new coarsest step | |
| end | t = 310 | **t = 370** | the wave reaches r = 70 at about 300 |

**What is judged**
- **c:** the formula from **r = 70**. If the formula from 60 or 50 lies on the other side of the mark, c is *not judged*. The polynomials (over 50, 60, 70) stand beside it and decide nothing.
- **d to h:** the record at **r = 70**; a number for which r = 50 lies on the other side of its mark is *not judged*. l_max of `roemer cce` as the program chooses it, everything else at its default.
- **The energy** of the news, l = 2 to 4, stands beside the verdict, compared with 1 less the final hole's mass and the binding energy of the start (M_ADM = 0.98786). It no longer hangs on the sphere (0.06 %), so it may be used, but it was no criterion and becomes none.

**Program:** `main` at the time of the run, not 0.15, whose tracked path ran one coarsest step ahead; the commit stands beside the result. Memory by `roemer check` (0.15): 14.5 GB at the start, at most 34 GB. The known binary's fine run, of the same size, did not fit 24 GB in the program's own blocks and did with `block_points = 177`, more slowly. So: a card of 48 GB, or the RTX 4090 with smaller blocks from the start; the Author decides on a rental.

**What has to come first**
1. **The known binary with both conditions at the outer edge,** `../far-spheres/PLAN.md`, section 10.
2. **The outer edge has to be settled.** On 26 December a star at rest was found to be moved by either of our two conditions when the edge is near (`side-by-side/star-two-levels`, sections 9 and 10). The condition may change in 0.17. This run can be made only once, so it waits until it is decided which condition it gets, and that is written here before it starts.

**The judges** (`tools/judge_q2.py`, `tools/judge_q2_cce.py`) read these spheres now. Tried on the known binary: Ψ₄ gives its old numbers (4.72, 4.69, 4.27·10⁻⁴; orders 1 and 2: 7.8·10⁻⁴, 9.5·10⁻³). At infinity, `fine` of the far spheres at r = 70 and 50, against the catalogue's (2,2) mode alone:
**d 2.8·10⁻³ at both, outside** (mark 10⁻³); e +0.2 % and +0.4 %; **f 1.17 and 1.25·10⁻², outside, twelve times the mark**; g −0.1 % and +0.1 %; h −3.5 % and −2.9 %.
- **d and f missed at M/32, too, with 2.7·10⁻³ and 1.3 to 1.4·10⁻². So neither falls with the spacing,** and the third amendment's guesses for a finer grid (5·10⁻⁴ and 2.5·10⁻³) were wrong.
- **Where the miss of d sits** (looked at afterwards, r = 70): in the early part of the window. It is 2.8·10⁻³ from −150 M on, 4.8·10⁻⁴ from −100 and 1.1·10⁻⁴ from −50. Whether the early part is wrong in our way to infinity, or is a true difference of a binary that starts two orbits before the merger with a burst of its own, is not known. Ψ₄ by the formula has 4.7·10⁻⁴ over the whole window.
- **If nothing changes, the check at infinity will fail by d and f.** The window and the marks stay. The cause should be looked for on the known binary before the blind run, by D121 with another code first: SpECTRE's own extraction on our record of the same sphere.

**Predictions, new:** c 0.5·10⁻³ (0.3 to 1.0), inside; **d about 3·10⁻³, outside; f about 10⁻², outside**; common horizon at t = 215 ± 5; the others unchanged.

## Fifth amendment, 27 December, 03:45, before any run: the condition at the outer edge
Points 1 and 2 of *What has to come first* are answered by `../far-spheres/PLAN.md`, section 14: with the edge at 165 the known binary's wave is the same with either condition (mismatch 10⁻⁸, limit 10⁻⁴), and by the rule set beforehand either will do.
**The blind binary gets the program's default, `outer_edge = "interior-rate"`;** the file stays as it is. If the default of `main` changes before the run, the known binary's coarse grid runs with the new one first and is read by the same rule.
No criterion and no limit changes. **Still open before the run:** whether the misses of d and f belong to the binary (`side-by-side/orbiting-binary`, GR-Athena++ on the known binary), and the card.
