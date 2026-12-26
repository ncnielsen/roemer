
### VRF-G. The memory at null infinity is called "passed" at r = 30, but its marks were chosen after a look at the outputs of the same run and ask for both worldtubes; no public page says the first, and the second is explained by a rule that the plan does not contain
- **Severity:** high (a published verdict; the same defect moved three other comparisons from "passed" to "in progress" on 24 December: D89, D90, D98)
- **Evidence:** READ (plan, pages, `git log`), MEASURED (`results/memory/memory_gate2.json`)
- **Where:** `context_ai_assisted_development/08_documentation/plan_memory.md:16` ("Pass marks (both worldtubes, r = 30 and 50 …)"), `:25-28` ("The marks were chosen after a read-only look at the stage A outputs (r = 50 meets them; r = 30 fails M0 by 10 % and M1)"), `:416-420`; `verification/orbiting-binary/results/memory/README.md:41`; `CHANGELOG.md:634-645`; `docs/guide/src/null-infinity.md:110-112, 189`; `docs/guide/src/validation.md:141-144`. On `main`: yes (guide, changelog and results page say the same).
- **What happens:**
  1. Marks committed 21 December 05:40 (827f2915), first judgement 08:05: both worldtubes miss. Second judgement 15:26 on the same record with a larger default l_max: r = 30 meets all (balance law 4.68 %, mark 5 %), r = 50 misses one (0.94974, mark 0.95). The numbers in the JSON agree with the page.
  2. The results page says "By the plan (one worldtube passing every mark carries the claim; fixed before the first judgement)". The plan of 05:40 asks for both and has one fallback, "claims memory from r = 50 only". The general rule was written at 14:09 (cc899c76), after the first and before the second judgement, with the words "Whether that reading stands is the Author's call".
  3. The changelog calls them "marks fixed before the code". True, but the look at the outputs is told in the internal plan only.
- **For fairness:** the plan states the look openly; the second judgement and its outcome were predicted in writing; the look favoured r = 50, which is the one that misses; at r = 30 the energy-flux memory is 0.994 of the reference.
- **Proposed change:** treat it like the other three ("in progress"), or say both facts beside the verdict. A new run with another binary would decide. Effort S for the text. No result changes; published statements change.

### VRF-H. Row 5 of the ten checks is called "passed" although its run in the puncture gauge does exactly what failed row 3
- **Severity:** medium
- **Evidence:** READ, with the stored numbers. Not on `main`.
- **Where:** `verification/ten-checks/results/judge.txt:149-157` (5c: variation of the lapse at T = 1000 over that at the start 1.3, 1.2, 1.4, printed without a mark), `:95-101` (3d: 1.34, 1.17, 1.37, mark 0.1, FAIL); `README.md:16, 18`
- **What happens:** row 3 fails because the lapse wave does not die out; row 6 was lowered by hand to "failed in substance"; row 5 shows the same number and the page does not mention it. The plan's "5c as 6c" and "6c as 4c: no crash to 1000" can be read either way.
- **Proposed change:** "passed in harmonic slicing; in the puncture gauge as row 3". Effort S. A published statement changes, no result.

### VRF-I. Most verdicts "passed" cannot be computed again from the repository: only the judge's text is stored
- **Severity:** medium
- **Evidence:** MEASURED (`git ls-files` per check; table below)
- **What happens:** the wave files of the ten checks (5 rows with a "passed"), all files of `new-checks-0.15`, the wave files of `blind-checks-0.15`, the merger with neutrinos (G1, G3, G5), both runs of the scalar-induced waves, the East & Ripley run and the record for the waves at infinity are not in the repository. So a fault in a judge found later (VRF-A, B) cannot be tested on the data that were judged. `new-checks-0.15/results/run.txt` and its sister keep sha256 sums, so copies can be verified there. On `main`: the same for the checks that are there.
- **Proposed change:** store the judged columns as small compressed files, or as files of the release with their sums in the repository. Effort S to M. No result changes.

### VRF-J. The release test skips values that are not finite, so a comparison "at 100M" can be one at another time
- **Severity:** low
- **Evidence:** READ. On `main`: yes.
- **Where:** `roemer/tests/release_regression.rs:342` (`mean_after`), `:353` (`last_finite`), `:355` (`max_value`); `benchmarks/regression/reference.toml:416-423` (`phi_vs_er2021`)
- **What happens:** if the horizon finder lost the hole at 60M, `last_finite` would compare the value at 60M with the paper's value at 100M (± 2 %) without a word. `run_ends_at` does not notice, it reads the time column. The pinned neighbour `phi_t100` (10⁻⁶) would fail, so a change is seen; a new reference recorded from such a run would not be.
- **Proposed change:** `value_at` with t = 99.2, and a count of the values left out. Effort S. No result changes.

## (a) Verdicts "passed" or "met", computed again from the stored files
All 458 verdict lines of the three stored judgements (ten checks 162, new checks 207, blind checks 89) agree with the number and the limit printed beside them; two star radii are "missed" by the second criterion, half the radial step, as they should (RUN, `recompute/parse2.py`).

| Verdict on the pages | Computed again from | Outcome |
|---|---|---|
| Collapse of the unstable star (soft check 6c, 6d) | stored HDF5 | meets: 1.00615; 1.13·10⁻⁵ |
| Binary: mass and spin (2a, 2b), merger time and angular momentum (3a, 3b) | `binary_r1f.h5` | meets: 0.95128; 0.68751; 200.71 M (0.35 early, 0.42 allowed); 0.6347 |
| Shock tube (4a to 4c) | `shock_tube_400.csv` | meets: 0.99993; 1.0068; 7 zones |
| Neutron-star merger, amplitude (7c) | stored files | meets: 0.2301 to 0.2334 |
| Superradiance against Dolan 2018 | `benchmarks/superradiance/v1…, v2….csv` | meets: −4.73 %, −4.65 % (mark 5 %); frequency +0.0016 % |
| Damping rates (ten checks, row 9) | `gh_damping.csv`, exact roots computed anew | meets: largest relative error 1.34·10⁻⁴ |
| Ultra-compact boson stars (blind check C3) | `results/stars/*.csv` | meets: at most 0.34 units |
| Magnetised star, both parts of the new check (the page still says failed, rightly: part 1 with the code of 0.15 is not run) | stored series | meets: orders 4.30 and 2.93 |
| Field loss with the smaller cut-off | `emag_pcut004/*.h5` | 6.5 % and 7.1 %, as printed |
| Waves at infinity, G1 to G4 | JSON only | numbers meet the plan's marks (news 9·10⁻⁵ and 1.4·10⁻⁴; ω −0.1 and −0.2 %; γ −5.2 and −3.8 %, mark 10 %; memory growth 0.988, 0.983); status "in progress" is right (D98) |
| Memory, r = 30 | JSON only | meets; see VRF-G |
| Scalar-induced waves, new criterion | page only; the paper's curves from `fig_s2.csv` | 2.539 / 2.591 and 2.209 / 2.316 inside; run files missing |
| Scalar gravity, East & Ripley 2021 | `reference.toml` only | 0.12986 against 0.1308 (−0.7 %, mark 2 %); run file missing |
| Merger with neutrinos, G1, G3, G5 | `gate.md` only | printed numbers inside; run file missing |
| **Ten checks: rows 4 and 6, CCZ4** | `judge.txt` only | **do not meet the plan's rule at ρ = 1 (VRF-C)** |
| Ten checks: rows 2, 5, 8 (CCZ4) and the replacements 4′, 6‴ | `judge.txt` only | printed numbers inside; wave files missing |
| Noise with the option; Gowdy against the exact solution | `judge.txt` only | printed numbers inside; wave files missing |

## (b) Reference values that differ from page to page
None that matters. 14 quantities searched in README, guide, `verification`, `benchmarks`, changelog and paper: the differences are rounding (0.9516 / 0.95161 / 0.95162; 201.05 / 201.06 M; 5.4 / 5.39·10⁻⁴; 1.4476 / 1.44759; 2.49 / 2.490) or another definition that is named (radiated energy 3.52 % of the ADM mass 0.996 against 3.59 % of 1.01; F-mode 2.686 kHz from the linear equation against 2.684 to 2.706 of nonlinear codes). One place could mislead: `verification/orbiting-binary/results/README.md:16` puts "3.59 %" (of 1.01) beside "≈ 3.5 % paper" (of 0.996). The search went by number patterns; a value written in an unusual way would be missed.

## (c) Marks and runs by date (from `git log`)
| Check | Mark committed | Run or judgement | |
|---|---|---|---|
| New checks 0.15 | 24 Dec 07:59:38 | started 08:00:27 | before |
| Blind checks 0.15 | 24 Dec 11:00:40 | started then, judged 14:29 | before; judge repaired after the runs, no criterion changed, said openly |
| Magnetised star, new check | 23 Dec 11:20 | results 24 Dec | before |
| Magnetised star, blind | 24 Dec 11:41 (86e57177) | judged 25 Dec 04:55 | before, but only on a side branch; on the release branch plan and result came in one commit (d46349c0). Keep the branch |
| Superradiance | 5 % on 19 Dec 19:11 | −7.3 % on 20 Dec, −4.7 % on 22 Dec | before; not widened |
| Scalar gravity | 2 % on 19 Dec 07:19 | first valid run 12:00 | before. Its growth test missed by 0.1 % and was accepted afterwards by the Author; no page calls it passed |
| Merger with neutrinos | 18 Dec 18:09 | run after | before |
| Ten checks | 23 Dec 05:18 | judged 06:23 | after the runs, before the files were opened; said openly |
| Soft checks | 23 Dec 00:17 | judged 00:24 on older data | older numbers known; said openly |
| Waves at infinity; scalar-induced waves; binary against the catalogue | changed or set with a result known | | "in progress" since 24 Dec: right |
| **Memory at infinity** | 21 Dec 05:40, after a look at the outputs | judged 08:05 and 15:26 | **VRF-G** |

No mark was found that was widened silently after a run.

## What is right and must be kept
- **Every constant and inequality** of rows 1–8 in `ten-checks/scripts/judge.py` agrees with `plan_marks.md`; the column order agrees with the judge's table; the theory of 2a/2b (ω error (kh)⁴/180, RK4 phase (ωΔt)⁴/120 and loss ω(ωΔt)⁵/144, dissipation σ(2 sin(kh/2))⁶/(64h)) is right (READ).
- **The soft checks' two judges** give every documented number and verdict of both judgements (RUN). The means for 2a, 2b, 3b leave out missing values, but all 16 outputs of the window are finite in all six stored binary runs (RUN).
- **`blind-checks-0.15`**: the state "undecided", the second criterion by half the step, and the self-test (4163 cases, 0 wrong, RUN) are the model for a common judge.
- **The magnetised star's judge** gives all stored judgements, returns the verdict as its code and treats short series, NaN and a negative remainder as failures (RUN).
- **`gate_check.py`**: formulas, units, windows and marks agree with the plan; f₂ is 2.828 kHz at every radius, so the choice of r = 100 did not matter (READ).
- The habit of writing predictions, keeping failed verdicts beside repaired ones, and stating what was known when a mark was set. It made this review possible.

## What the tests would not catch
- **A judged file that is missing, short, or not finite** (VRF-A, B, E, J).
- **A wrong result that is pinned.** 30 of 37 quantities of the release test are the code's own numbers (VER-9). The predictions for 0.15 in `reference.toml:41-49` come from the stored output divided by the factor that the code now uses, so they test the arithmetic of the change, not the factor; the factor has its own test on Schwarzschild.
- **Slow loss of accuracy in the news at infinity against the reference:** the mark is 10⁻², the code reaches 10⁻⁴; only the pinned peaks (10⁻⁵) would show it.
- **An order that is too good.** 46 criteria in 27 files ask only for "order > x", 20 have both sides (MEASURED by pattern). An order far above the scheme's points to errors that cancel. The magnetised star's 4.30, with only "≥ 1.5" asked, is of this kind.
- **The first run of the release test at this commit cannot pass:** three references are still the old values on purpose (`expected_0_15`), and it has not been run on the card. That is written in the file; it is open.

## Notes for a rewrite: one judge library
Marks are data, one file per check, read by one judge, which writes the table for all pages:

```toml
[[check]]
id        = "gauge-wave-0.1-ccz4"
reference = { source = "arXiv:1810.12346, Fig. 14", kind = "figure", reading_error = 0.02 }  # printed | figure | theory | limit (with its assumed order)
known     = "older numbers of ours"          # what was known when the mark was set
require   = "all"                            # all | any | a list of runs: which must pass, written before the run
[[check.run]]
id = "rho1"
file = "gauge_ccz4_rho1.csv.zst"
sha256 = "..."
must_reach = 1000.0
[[check.mark]]
id = "4a-crash"
run = "rho1"
column = "linf_gxx"
measure = "max"
window = [0.0, 1000.0]
below = 1.0
```

**Cases it must know, each with a self-test that must fail** (all seen in this review or in the project's own repairs):
1. no file, one file of several missing, an unfinished file; 2. a series that just stops, with and without a crash line; 3. NaN at the start, in the middle, at the end, and in only one column; 4. the error limit that counts as a crash, the same for every scheme; 5. a sign that is lost; 6. an end time of 1000.0000000000001; 7. a resumed run that writes a row twice; 8. an order from errors that are zero, have opposite signs, or lack one of the runs; 9. a mark that needs an option of the command: "not judged", never silence; 10. a number that is only reported, visible as such; 11. "undecided" when the error bar covers the mark; 12. units of the last printed digit; 13. all or one of several worldtubes, schemes, resolutions; 14. columns by name, never by position; 15. the exit code: 0 only if every expected mark is a pass; 16. the commit of the mark older than the start of the run (VER-18).

It would replace about 20 scripts: the ten checks' judge and its four diagnosis judges, `new-checks-0.15`, `blind-checks-0.15`, both soft-check judges, `published-ricci`, `judge_c16.py`, `judge_low.py`, `merger_marks.py`, `gate_check.py`, `judge_new_check.py`, two for the head-on energy, `cce_gate.py`, `cce_gate_b.py`, `memory_gate.py`. Keep as independent references: `tov_cowling_modes.py`, `srhd_riemann_exact.py`, `independent_stars.py`, `lapse_reference.py`.

## Findings by severity
| | Finding | On `main` | Results change | Published statement changes | Effort |
|---|---|---|---|---|---|
| high | VRF-A missing runs not counted | no | no | no | S |
| high | VRF-B short, NaN, 10⁶ pass | no | no | no | S |
| high | VRF-C rows 4 and 6 at ρ = 1 | no | no | yes | S |
| high | VRF-G memory "passed" | yes | no | yes | S |
| medium | VRF-D exit codes, silent marks | partly | no | no | M |
| medium | VRF-H row 5 | no | no | yes | S |
| medium | VRF-I raw data not stored | partly | no | no | S–M |
| low | VRF-E NaN fault left in a copy | no | no | no | S |
| low | VRF-F order in mark 7a | yes | no | no | S |
| low | VRF-J values left out silently | yes | no | no | S |

## Not checked, open questions
- Not read: `dissipation-weight/judge_c16.py`, `algebraic-constraints` in detail, `unstable-star-collapse` tools, `scalar-induced-gw` tools, `benchmarks/tools` except those run through the judges, the planning scripts for memory and time, `solver/tests/*.rs` beyond the survey by pattern, the golden digests' own code, most entries of the decision register.
- Not recomputed: the star's oscillation and ringdown frequencies, the published figures read by eye, the runs whose files are missing. The website's pages are not in the repository; whether the memory is one of its "passed" comparisons was not checked.
- For the Author: does "one worldtube is enough" stand (VRF-G)? Did "crash" in the plan of the ten checks mean "not finite" or "error above 1" (VRF-C)?
