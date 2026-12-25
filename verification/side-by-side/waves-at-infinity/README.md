# The waveform at infinity, beside SpECTRE's: **failed** (r = 50 agrees, r = 30 does not)

25 December 2026. Plan and criteria, committed before the runs: [PLAN.md](PLAN.md). Program: a development build of 0.15 (a94cb007). The other code: SpECTRE, release v2026.11.17, unchanged. The same recorded spheres of the binary R1 (M/32) for both; nothing aligned, shifted or filtered.

**In short, for the Author.** From the sphere at r = 50 both programs make the same waveform, to about one part in two thousand. From the sphere at r = 30 they do not. There the other program does not agree with itself either: its finer run differs from its coarser one by as much as the wave is high. Ours stays much steadier there, but not steady enough to be called exact. The plan asked for both spheres, so the comparison counts as failed.

| Largest difference over the largest (2,2), l = 2 to 4, t = 20 to the end | allowed | r = 50 | r = 30 |
|---|---|---|---|
| **ours against theirs:** news | 10⁻³ | **1.3·10⁻⁴** | 3.8·10⁻² |
| strain | 10⁻³ | **5.4·10⁻⁴** | 0.35 |
| growth of h₂₀ | 1 % | **0.15 %** | 0.0108 and −0.0528 |
| | | **inside** | not resolved |
| **both finer:** news | 10⁻³ | 1.2·10⁻⁴ | 8.5·10⁻² |
| strain | 10⁻³ | 1.9·10⁻³ | 1.15 |
| growth of h₂₀ | 1 % | 0.59 % | 0.0063 and −0.337 |
| | | not resolved | **outside** |
| *our own error* (default and finer): news, strain | | 8·10⁻⁵, 1.4·10⁻³ | 2.1·10⁻³, 1.9·10⁻² |
| *the other code's own error:* news, strain | | 1.3·10⁻⁴, 1.4·10⁻³ | **8.4·10⁻²**, **1.0** |

*Not resolved:* the difference exceeds a criterion but is smaller than the two programs' own errors together (plan, section 7). For the first pair at r = 30 the judge prints "OUTSIDE A MARK", because it never lets h₂₀ count as unresolved; the plan's words do, and the table follows the plan. For the finer pair the strain (1.15) is above both own errors together (1.03): outside. This changes nothing in the verdict.

## What it says
- **At r = 50 our extraction does what the method says,** to 5·10⁻⁴ of the strain in the default settings. It does not say that the method is right: ours was written from the same papers.
- **At r = 30 neither program gives an answer good to 10⁻³.** The two of them agree to 10⁻³ in the news until t ≈ 120 to 150, then part (merger: news largest at t = 201). *Seen afterwards, not judged* ([results/when.txt](results/when.txt)): the finer run of the other code is the farthest from the rest.
- Mode by mode the largest differences are in l = 3 and 4. In (2,2) ours and theirs as shipped differ by 5·10⁻³ of the strain at t = 300.

## What it does not say
- **Why r = 30 goes wrong.** *Likely, not shown:* short waves that the grid does not resolve are strong in the record there (ω times the spacing about 1.1, [guide](../../../docs/guide/src/null-infinity.md)). The other code's guide advises against spheres inside r = 100 altogether.
- Anything about other binaries, or l above 4.

## The slow part of the strain (2,2), second question of the plan
With the same first hypersurface both programs give the same slow part at r = 50 (mean 0.03334 + 0.03597i and 0.03335 + 0.03597i): **it does not come from our program.** With the other code's own newest first hypersurface it is not smaller but larger (0.069 for 0.049 at r = 50). The prediction (smaller) was wrong; so that hypersurface is no plan for us.

## Predictions
"Passed at both spheres (90 %)" was **wrong**; "the same slow part in both (90 %)" held at r = 50; "smaller with T3 (55 %)" was wrong.

Output of the judge: [r50.txt](results/r50.txt), [r30.txt](results/r30.txt). To repeat: `tools/run.sh`, `tools/compare.py FOLDER`, `tools/when.py FOLDER`.
