# The waveform at infinity: our extraction beside SpECTRE's, on the same recorded spheres

Written and committed on 24 December 2026, before the runs it judges. Item 4 of `plan_papers_own_codes.md`, by D93.

**1. Question.** Does `roemer cce` turn a recorded sphere into the same waveform at null infinity as the code whose method it follows? And a second one, about the method: our strain (2,2) has a slow part and misses the catalogue's (blind binary, plan, third amendment: 1.3·10⁻² where 10⁻³ is wanted). Does the other code give the same slow part from the same sphere? If it does, it comes from our record or from the first hypersurface, not from our extraction.

**2. The other code.** SpECTRE, `CharacteristicExtract` and `PreprocessCceWorldtube`, release v2026.11.17, the newest, as the project ships them ready-built (sha256 of the archive 474acf8f…218755). MIT licence; it asks to cite the release (doi 10.5281/zenodo.4290404) and two papers: Moxon et al., Phys. Rev. D 107, 064013 and 102, 044052. Its own example reproduced its expected output here.

**3. How independent.** *Not in method.* Ours was written from the same two papers and follows this code's choices (the first hypersurface, the filters, the conventions). So this tests that our program does what the method says. A fault of the method itself would be in both.

**4. The problem.** Spheres recorded by our run of the binary R1 (equal masses, M/32, 0.15's release test of 24 December), r = 50 and r = 30, l ≤ 16, every 0.5, t = 0 to 320. Later the same on the blind binary (mass ratio 2, odd modes) with the same marks, after its own verdict.

**5. Differences in set-up**

| | Ours | Theirs |
|---|---|---|
| Time derivatives of the record | derivative of an 8-point polynomial | central differences of eighth order, by our converter; then its own 10th-order interpolation |
| Angular modes, filter | 24, 22 | 20, 18 as shipped |
| Radial points | 12 | 15 |
| Time step | 0.2, Runge–Kutta | adaptive, at most 0.1, Adams–Bashforth of order 3 |
| First hypersurface | inverse cubic | **T1, T2: inverse cubic, chosen by us to match**; T3: its own newest choice, second order |

T3 needs its two tolerances loosened (to 10⁻⁷ and 10⁻⁹): at r = 50 it stops with 3.6·10⁻⁹ where it asks for 5·10⁻¹². Its guide allows this for small spheres. The guide also advises against spheres inside r = 100; ours lie at 30 and 50, for both codes alike.

**6. Runs.** At each sphere: ours (defaults), ours-fine (28 modes, 16 radial points, step 0.1), T1 (as shipped but for the first hypersurface), T2 (24 modes, filter 22, 18 radial points, step at most 0.05), T3.

**7. Marks.** Both start from the same data on the same hypersurface, so **nothing is aligned, shifted or filtered**. From t = 20 to the end, all modes of l = 2 to 4, m of both signs:

| | Mark |
|---|---|
| largest difference of the news, over the largest news (2,2) | ≤ 10⁻³ |
| largest difference of the strain, over the largest strain (2,2) | ≤ 10⁻³ |
| growth of h₂₀ | within 1 % |

*Where from:* a relative error of 10⁻³ is a mismatch below 10⁻⁶, a thousandth of what the blind binary is judged by; within it the extraction cannot decide that check either way. The 1 % is ours to choose: small beside the few per cent by which the memory is compared elsewhere.
**Passed** if *ours against T1* and *ours-fine against T2* are both inside at both spheres. **If a difference exceeds a mark but is smaller than the two codes' own errors together** (coarse against fine), the answer is "not judged: not resolved". Else failed.

**8. What was seen before.** The tools were tried on the first 40 time units at r = 50, which hold only the initial burst: the strain (2,2) equal to 3.5·10⁻⁷ of 0.039, the other modes looked at equal to 3·10⁻⁶, signs and order of modes the same. **So agreement was expected when these marks were written.** The merger and what follows was not run.

**9. Prediction.** Passed at both spheres (90 %), differences near 10⁻⁴, largest in l = 4. The slow part of the strain (2,2) is the same in both codes (90 %). With T3 it is smaller but not gone (55 %).
**If T3 removes it**, the second-order first hypersurface becomes a plan of its own, written from its paper.
