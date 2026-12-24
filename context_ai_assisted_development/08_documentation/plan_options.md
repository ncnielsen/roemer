# Plan: which of the five options become the code (for 0.16, D86)

Written 24 December 2026 on 71238d3d. A plan: nothing has been run for it, and no code or default is changed. The rule and its numbers (section 2) are fixed before the first run of section 3 (D88).
**Amended 24 December, 12:35, before any run of section 3** (section 6 lists the changes). The judge of section 2: `verification/options-0.16/judge.py`.

## In short, for the Author

**The rule.** Every check runs with one option switched on at a time.
- It helps somewhere and makes nothing clearly worse: it becomes the code, and the switch goes.
- It helps some and hurts others: it stays an option, and the guide says what it costs.
- It helps nothing: it is removed.

"Clearly" means a factor of 1.5 (for checks with stars 1.25), or a mark lost. At the end all accepted ones run together.

**Your question: do we know, or have we not tested?** Partly known:

| | Option | Today | Still to run |
|---|---|---|---|
| 1 | algebraic constraints imposed | helps (noise 60 times smaller), hurts nowhere so far; tried almost only in empty space | a binary, stars, a collapse |
| 2 | damping divided by the lapse | **a real trade, not an improvement**: the expanding universe test lives twice as long, but its error is 2 to 6 times larger before that | nothing: it stays an option |
| 3 | published Ricci term | **hurts and helps nothing so far**: 6 to 7 times the error in the gauge wave | this evening's six runs; if they show no gain, it is removed |
| 4 | weaker dissipation inside holes | helps coarse holes much; a well resolved hole is the same to 4 % | a binary, waves, stars |
| 5 | outer boundary of the magnetic field | repairs a shown fault; one star only | a binary, a refined star |

So 1, 4 and 5 can become the code; none of them is proved yet.

**Changed since you read this (24 December):**
- **Hours: 43 of the card instead of 38.** I had left out that the default must run again once the star at rest is repaired: a pair counts only if both runs come from the same program.
- **Order: the runs with stars wait for that repair.** Until then their drift hides what an option does.
- **Clearly worse starts at 1.25 with stars** (your decision), and a merger has its own line: if the merger time moves by more than 0.26 ms, you decide.
- **Option 4 is not only about holes.** It also smooths less inside every star, so the merger is its real test there.

**Order and hours of the RTX 4090.**
1. This evening, on the other card: the six runs already planned.
2. On the code of 0.15: holes, density waves, the magnetic boundary. **About 7 hours.** An option that hurts stops here.
3. After the repair of the star at rest: stars and the merger, each with the default and with options 1 and 4. **About 11 hours.**
4. The accepted ones together: **about 13 hours.**
5. The paper checks judged again with the new code: **about 12 hours.**

About 2 of these hours are runs the repair needs anyway. The processor works about a day beside it. No rental is needed.

**What you decide, and when.**
1. Done (D88): the rule, its numbers, and that the long binary run waits.
2. **After this evening:** option 3, remove or keep.
3. **After steps 2 and 3:** which options go into the run together.
4. **After step 4:** the change itself, in 0.16. All reference values change once, together with the repair.

## 1. The five options: what is measured

"RMS" and "largest" are errors against an exact solution. Paths are from the root of the repository.

### 1. `impose_algebraic_constraints`
**It does:** after every step it restores two properties that the conformal metric and curvature have by definition (determinant 1, trace 0).
- **Helps** (`verification/algebraic-constraints/README.md`): noise on flat space, undamped, E(1000)/E(500) 1.99, 1.95, 0.78 at ρ = 1, 2, 4 instead of 10.7, 11.5, 10.6 (mark 3). The error at T = 1000 is 2.7·10⁻⁸ instead of 1.6·10⁻⁶. Three noise samples pass (`verification/new-checks-0.15/README.md`).
- **Hurts:** nowhere in those 66 runs; the other rows keep their verdicts and nearly their numbers. It does not hold a coarse hole in its place either (`verification/runaway-hole/README.md`, branch `diag/runaway-hole-0.15`: moved 0.320 instead of 0.328).
- **Cost:** 0.5 % a step on the processor (coordination log, 23 December, 18:29); not measured on a card.
- **Never tested:** a binary, waves, a star or a collapse over a long time, a cosmological run to its end. Short runs of these exist only for equality of processor and card.
- **Others do it always:** yes, with sources in `verification/algebraic-constraints/PLAN.md`, section 3: Alcubierre et al. 2000 (trace), Alic et al. 2012, Hilditch et al. 2013 (two codes: each step, each substep), Daszuta et al. 2021, and Cao & Hilditch 2012, who call it essential.
- **Verdict on what is known:** likely an improvement. The Author was told so rightly.

### 2. `[evolution.damping] divide_by_lapse`
**It does:** constraint errors are damped at the same rate everywhere, instead of more slowly inside a hole and faster where the lapse is large.
- **Helps:** the expanding Gowdy universe ends at t = 37, 37, 38 (Z4c) and 33, 30, 35 (CCZ4) instead of 14, 16, 17.
- **Hurts: this corrects what the Author was told.** In the same test, while both forms are alive, the error is larger with the option. Computed here from `verification/ten-checks/results/judge.txt` (rows 7a) and `verification/new-checks-0.15/results/judge.txt` (3a) or `verification/ten-checks/results/diagnosis/new_checks.txt` (3i):

| Largest error of g_xx, with / without | ρ = 2 | ρ = 4 |
|---|---|---|
| Z4c, t = 5 | 4.10·10⁻³ / 2.16·10⁻³ = **1.9** | 2.61·10⁻⁴ / 1.37·10⁻⁴ = **1.9** |
| Z4c, t = 10 | 1.05 / 0.331 = **3.2** | 0.0682 / 0.0209 = **3.3** |
| CCZ4, t = 5 | 9.72·10⁻³ / 4.51·10⁻³ = **2.2** | 6.23·10⁻⁴ / 2.87·10⁻⁴ = **2.2** |
| CCZ4, t = 10 | 4.33 / 0.721 = **6.0** | 0.295 / 0.046 = **6.4** |

  A likely reason: here the lapse grows, so the plain damping becomes stronger than the divided one, until it is too strong for the time step and ends the run.
- **Neither:** a hole of 8 cells per mass to t = 20: H_rms 0.94 to 1.10 times. **The warning about the star** (2.12 times at κ₁ = 0.02, `verification/ten-checks/README.md`) is the largest single output, at t = 130, on a coarse grid (spacing 0.8); at the end it is 1.08. By itself it decides nothing.
- **Never tested:** a binary, a hole for longer than t = 20, a resolved star, the gauge waves of the ten checks (their orders are in the tests).
- **Others do it always:** Alic, Kastaun & Rezzolla 2013 (arXiv:1307.7391) introduce it for the inside of holes. Our notes name no code that has it always on. No effect with BSSN or κ₁ = 0.
- **Verdict on what is known:** rule (b), it stays an option. It cannot become the code, whatever further runs give.

### 3. `ricci_gamma = "from-metric"` (Z4c only)
**It does:** one term of the curvature uses the connection computed from the metric instead of the one evolved beside it, as the published equations are printed.
- **Hurts** (`verification/published-ricci/README.md`): gauge wave of amplitude 0.1 with damping, T = 50. RMS error **5.9** times at ρ = 1 and 2; the largest error 7.4 times (1.76·10⁻² against 2.36·10⁻³) and 6.8 times (1.10·10⁻³ against 1.62·10⁻⁴).
- **Helps:** nothing by a factor of 1.5. With noise the error is 11 to 24 % smaller at T = 1000. In a system without damping of Γ̂, which no run file can choose, it lives longer in the gauge wave (T = 200 instead of 43 and 54); that is no gain for a user.
- **Neither:** the coarse pair of holes (H_rms 1.119·10⁻³ and 1.102·10⁻³; no reference for the final spin, 0.5456 and 0.5503); the coarse star (the same to 10⁻⁴); both Gowdy tests.
- **Never tested:** R1 and the resolved star. They run this evening.
- **Others do it always:** it is the printed form of Bernuzzi & Hilditch 2010, Cao & Hilditch 2012 and Hilditch et al. 2013 (`verification/published-ricci/PLAN.md`). Our BSSN does it always.
- **Verdict on what is known: "a real trade" is too kind.** So far it only hurts, so today it falls under (c), removal. A gain this evening makes it (b). It can no longer become (a).

### 4. `dissipation_weight = "sqrt-chi"`
**It does:** the smoothing of grid noise is multiplied by √χ, a number that is 1 far away and falls where gravity is strong. It fades out at the centre of a black hole, and it is weaker inside every star too: about 0.85 at the surface of the star at rest (1.40 solar masses, isotropic radius 8.13: (1 + M/2r)⁻²), less further in.
- **Helps** (`verification/dissipation-weight/README.md`): holes with too few cells stay in place: 0.006 instead of 1.78 at t = 40 (6.4 cells per mass, dissipation 0.5), 0.004 instead of 0.18 at t = 100 (8 cells, 0.1). Collapsing Gowdy: error 3 to 7 times smaller.
- **Hurts:** nowhere clearly. At 16 cells per mass the constraints are 0 to 4 % larger. In the collapsing Gowdy test the order falls by up to 0.46 (4.33 instead of 4.79), so the gain shrinks on finer grids: a factor of 3 would be used up only on a grid about eleven times finer (3^(1/0.46), if both orders held).
- **Never tested, and it matters:** the waves, a binary, the noise at the edges of refinement boxes, and any star beyond a few steps. Less smoothing could hurt just there. For matter the merger is the telling run, not the star at rest: its stars move across the grid and their dissipation is 0.5. The head-on collision of two boson stars stopped with dissipation 0.1 and ran on with 0.5, so it is sensitive. The ten checks have not been run with it either.
- **Others do it always:** Etienne 2024 (arXiv:2404.01137, Eq. 20), with other strengths and a higher order; our notes name one more code that weakens only a part of it (2014, arXiv:1404.6523). Not common practice, as far as our notes go (`verification/runaway-hole/LITERATURE.md`, branch `diag/runaway-hole-0.15`).
- **Verdict on what is known:** likely an improvement, but for a well resolved hole it is neutral, and the runs that could speak against it are missing.

### 5. `[fluid] a_outer = "gradient"` (magnetic fields only)
**It does:** waves of the potential leave the grid without producing a magnetic field that should not exist.
- **Helps** (`verification/frontier-bns/results/magnetised_star/README.md`): a star close to the boundary, spacing 0.5: runs to its end at t = 560 with 5·10⁻⁸ of the magnetic energy outside; with the default the run stopped at t = 306. In a small test the false field stays at 2·10⁻¹⁵.
- **Hurts:** nothing known.
- **Weight of the evidence:** one star with a fixed spacetime and one small test. In the magnetised binary the fault is there from t = 192 on, but everything beyond |x| = 800 holds at most 1.4·10⁻⁷ of the magnetic energy (`BINARY_EDGE.md`, same folder). So it repairs a fault that has not changed a published number of ours.
- **Never tested:** a run on a real card, refined grids over a long time, a binary.
- **Others do it always:** no. The default is what a published code does (Etienne et al. 2015, guide, `magnetic-fields.md`). Our notes name none with the repair.
- **Verdict on what is known:** likely an improvement, because it repairs a shown fault. If accepted, `"fixed"`, which has the same fault, goes too.

## 2. What "helps" and "clearly worse" mean

Fixed here, before the runs of section 3. x is the number with the option divided by the number of the default, on the same grid and by the same program.

| Kind | Helps | Clearly worse | Counts only if |
|---|---|---|---|
| **Error** against an exact solution, an independent solution, a catalogue or a paper | x ≤ 1/1.5 | x ≥ 1.5 | the two values differ by more than the scatter below; with two resolutions it holds at the finer one, and the coarser one does not say the opposite |
| **Order** of convergence | – | below the check's own mark while the default is above it; or lower by 0.5 **and** the error at the finest grid not smaller | a lower order with a smaller error is reported, with the spacing at which the errors would meet |
| **Constraint norm** (H, M) | mean over the check's window x ≤ 1/1.5 | mean x ≥ 1.5 | the largest ratio at one output is reported; from 2 on, the run is repeated once at a finer spacing and that mean decides |
| **End** of a run that does not reach its t_end | 10 % later | 10 % earlier | a run that completed and now stops is always clearly worse |
| **Conserved quantity** (rest mass, boson number, mass and angular momentum of the balance) | drift x ≤ 1/1.5 | drift x ≥ 1.5 | the larger drift is at least a tenth of the check's mark; without a mark, 10⁻⁴ of the quantity |
| **Waves** (R1) | mismatch x ≤ 1/1.5 | mismatch x ≥ 1.5; or the peak's distance from the reference 0.42 M larger | the mismatch changes by more than 10⁻⁴ |
| **Merger of neutron stars**, spacing 0.75 | – | the run stops by itself; or the drift of the rest mass or a mean constraint x ≥ 1.25 | the rows above hold for them. Merger time and peak have no reference at this spacing: reported. A time that moves by more than 0.26 ms goes to the Author (a choice of coordinates alone moves it by 0.257 ms); less says nothing |
| **Movement** of a hole at rest | below 0.05 where the default is above | above 0.05 where the default is below | – |
| **Mark of a check** | missed by the default, met with the option | met by the default, missed with the option | the values differ by more than the scatter; otherwise "near the mark" |
| **Cost** | – | none | more than 5 % in time or memory goes to the Author as a point of its own |

- **Scatter,** from R1 at M/32 against M/48 (`verification/published-ricci/PLAN.md`): mass of the final hole 0.0007, spin 0.00007, mismatch 10⁻⁴, time of the peak 0.4 M, J 0.001. Elsewhere: the default's own change between the two finest grids, if there are two.
- **Near the mark.** Such a case is not counted on that grid; the next resolution of the same check decides, and if there is none, it is listed as open. Known cases: R1's mass at M/32 (0.95058, the mark begins at 0.95091); R1's mismatch at M/48 (8.5·10⁻⁴, mark 10⁻³); the time of its peak (0.35 of 0.42 M); the gauge wave of 0.07 (1.62 %, mark 2 %).
- **Checks with stars: clearly worse from 1.25 on** (the Author, 24 December, before any run of section 3). It takes the place of 1.5 in the column "Clearly worse" for errors, constraint norms and conserved quantities of every run with a fluid; "helps" stays at 1/1.5. The factor 1.5 itself is a judgement taken over from the earlier plans, not derived. Its size can be read as computing time: at fourth order (empty space, holes) an error 1.5 times larger is won back with about 1.5 times the time, at second order (stars) with 2.25 times; 1.25 at second order costs 1.56 times. For stars a factor from 1.1 to 1.25 is listed as slightly worse. The conditions of the last column hold as before. For the two star pairs of this evening the committed rule of `verification/published-ricci/PLAN.md` gives their verdict; whether the option stays is decided with 1.25.
- **The path of lost rest mass is named beside the drift:** what the reset to the atmosphere took (`floor_mass`) and what left the box (`outflow`), from the series `fluid_interventions` of refined grids. The reset is the shown cause of the loss (`verification/soft-checks/lost_mass/README.md`, branch `diag/lost-mass-0.15`): each step brings a little matter into thin cells outside the star, and there it is deleted.
  If at least half of the difference between the two drifts is the floor's, the row is **open**: it is no merit or fault of the option by itself. A run on one level has no such series; its row says "path not known".
- **Slightly worse.** A factor from 1.2 to 1.5 at both resolutions blocks nothing, but it is listed and the Author sees it. Without this line, "not clearly worse" could hide a loss of 40 %.
- **One "clearly worse" is enough** for (b) or (c). There is no sum of points. A failure of the machine is repeated, a result is not.
- **This evening's six runs** keep the rule committed for them, which agrees with this one in the factor of 1.5. There a mark met by one form and missed by the other always counts; that stays so for them, and the margin is reported.

**The judge** is `verification/options-0.16/judge.py`; `test_judge.py` tests every row on invented data. It refuses a pair unless both runs name one known commit (not "unknown", not "-modified"), also after a resume, and their run files differ in the named keys only. A key written out at its default counts as absent.
What it adds to the table: "near the mark" wherever a mark is crossed within the scatter; without a mismatch R1 is not decided; a hole's movement is the largest distance from its start; "with a fluid" is every run but those of black holes, boson and Proca stars, so also the density waves.

**What is blind.** The defaults' numbers are known everywhere, and the thresholds were written knowing section 1. In particular the noise (1), the Gowdy tests (2), the gauge wave (3), the coarse holes (4) and the star at spacing 0.5 (5) are **not blind**: they show where an option helps or hurts and are not run again. No run of section 3 has been made with its option, so its outcome is blind.
**An option's gain is no pass of a check.** A check changes its verdict on the website only by D81: mark committed, then a new run with the code that is judged. A case held back only because its numbers were seen gets a blind one (D84; `verification/blind-checks-0.15/PLAN.md`, branch `verify/blind-0.15`).

## 3. The runs

### Which check can each option touch?
● can change it, · cannot, "known" = decided by section 1.

| Check | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| Noise, harmonic slicing (dissipation 0) | known | ● | known | · | · |
| Linear and gauge waves, harmonic slicing | known | ● | known in part | ● | · |
| Gauge waves, puncture gauge (κ₁ = 0) | known | · | ● | ● | · |
| Gowdy, both | known | known (expanding) | known | ● (order and error of the collapsing one known) | · |
| One hole at rest | ● | known to t = 20 | ● | known | · |
| Head-on collision, R1, characteristic extraction, memory | ● | ● | ● (R1 this evening) | ● | · |
| Star at rest, migration, collapse, neutron-star merger | ● | ● | ● (star this evening) | ● (√χ is below 1 in every star) | · |
| Boson stars head-on | ● | ● | ● | ● | · |
| Gravitational waves from density waves (BSSN, dissipation 0) | ● | · | · | · | · |
| Magnetised star, magnetised merger | ● | ● | ● | ● | ● |

**Left out for all five, because nothing they change is evolved there:** shock tube, exact Alfvén and density waves, tables, neutrino transport, fixed spacetimes, initial data, the horizon finder, boson and Proca stars as solutions, constraint damping rates and excision (generalized harmonic), scalar–Gauss–Bonnet, superradiance (fixed background), analytic characteristic tests. Checkpoints and equality of devices are covered by the test suites.
**Left out of the one-option runs, though they can change:** the migrating star (its heights differ by 0.031 to 0.049 between spacings 0.25 and 0.20, coordination log, 24 December, 11:51, so it cannot separate anything finer); the merger at N = 64 and above (4 h and more; the coarse merger asks the same question in 45 minutes); the magnetised merger past its merging (34 GB).

### Stage 0: already planned, this evening on the RX 9070 XT
`verification/published-ricci/runs/`: `star_h025_*`, `star_h0375_*`, `r1_*`, six runs, about 5 h. `r1_evolved` is the default's run for options 1 and 4 in stage 1a, **if its output names the commit of stage 1a**: 71238d3d, on which `roemer_015rc` is built. A build from a copy without git writes "unknown" unless `ROEMER_GIT_COMMIT` was set, and the judge refuses it.
The two star defaults serve option 3 only, because the stars of options 1 and 4 come after the repair. Cards agree in every value, so another card does not matter; before R1 with the weight the first 10 M of the default are repeated on the RTX 4090 and compared.

### Stage 1a: on the code of 0.15 (71238d3d)
One option at a time, most telling first; each option stops at its first "clearly worse". Hours are for the RTX 4090.

| Order | Run | Option | Hours | From | GB | Default's run |
|---|---|---|---|---|---|---|
| 1 | R1 at M/32 (`r1_evolved.toml` with the key) | 4, then 1 | 0.92 each | 3320 s (blind-q2 plan) | 4.2 | stage 0 |
| 2 | the ten checks, rows with dissipation | 4 | processor, about 14 core-hours with the default | the set of 24 December: 86 min × 5 processes | small | again: the old one is of another commit |
| 3 | head-on, `head_on_gpu.toml` | 1, 4 | 0.07 each | 268 s | – | release tests of 0.15 |
| 4 | magnetised binary to t = 500, `bns_apr_0000_coarse.toml` | 5 | 1.64 | 8.6 h to t = 2624 | 16.4 | none needed, see below |
| 5 | density waves, `sigw_n256_a1e-3_seed2.toml` | 1 | 1.41 | 5089 s | – | release tests of 0.15 |
| 6 | magnetised star, h = 0.15, weak field | 5 | 1.85 | 6658 s | 13.0 | the run queued for 0.15 (`magstar_015.sh`) |
| 7 | hole of 16 cells per mass, `C16.toml` | 1 | processor, two runs under 5 h, side by side | the pair of 23 December ran between 18:50 and 23:25 | – | again, as in 2 |

**Card: 6.9 h** (option 1 2.4, option 4 1.0, option 5 3.5). The defaults from the release tests count if those ran on 71238d3d; if not, they are made again: 1.5 h.
- **Run 4** has its own criterion: b² at the face |x| = 1024 is not above that at 600 to 900. With the default it is, from t = 192.
- **Run 6** should change nothing: light does not return from the boundary in the time judged. A change would be a warning.

### Stage 1b: stars, on the code with the repairs of the star at rest
Before the repairs the star's drift comes from the outer boundary and the entropy error, which options 1 and 4 do not touch, so "no change" there would say little.

| Order | Run | Hours, each | From | GB | Runs |
|---|---|---|---|---|---|
| 1 | coarse merger, spacing 0.75, `miss/runs/e3.toml` | 0.75 | 45 min | – | default, 4, 1 |
| 2 | star at rest, spacing 0.25 | 0.17 | about 10 min | 11.4 | default, 4, 1 |
| 3 | collapse, `collapse_vm001_h025_box12.toml` | 0.08 | 302 s | – | default, 4, 1 |
| 4 | boson stars head-on, `head_on_soli_adjusted_m11.toml` | 2.0 | about 2 h | 23.1 | default, 4 |
| 5 | star at rest, spacing 0.375 | 1.3 | about 1.3 h | 3.4 | default, 4, 1 |

**Card: 10.9 h** (default 4.3, option 4 4.3, option 1 2.3). The default's star, collapse and merger (2.3 h) are runs by which the repair itself is judged, so they cost nothing extra if its plan uses these files.
- **Run 1** is the telling one for matter: both options act on moving stars, and option 4 weakens the dissipation in them.
- **Run 4:** does the merged object stay finite as long as with the plain dissipation? It has no fluid but waits all the same, because its default is needed after the repair for stage 2: once instead of twice, 2.0 h saved.

If option 4 fails in R1, 4.4 h of 1a and 1b are saved; if option 1 does, 3.8 h.
**Options 2 and 3 have no run here.** Option 2 is decided as (b). Option 3 is decided by stage 0: at best (b).

### Stage 2: the accepted ones together
Why: each was measured alone, and two can disturb each other. Known pair: with the constraints imposed, option 3 grows more at ρ = 4 (1.72 against 0.78). Options 1 and 4 act on the same fields.

| Run, on the code with the repairs | Hours | Judged against |
|---|---|---|
| release integration test (R1 with characteristic extraction, collapse, head-on, sGB, density waves) | 4.1 (14 695 s) | the default below; the density waves against their paper, because only option 1 can touch them |
| star at rest, both spacings; coarse merger; boson stars | 1.47 + 0.75 + 2.0 | the default of stage 1b |
| magnetised star h = 0.15; magnetised binary to t = 500 | 1.85 + 1.64 | their own criteria |
| **the default:** R1 with extraction, head-on | 1.55 + 0.07 (5576 s, 268 s) | |
| **Card** | **13.4** | |
| processor: the ten checks and the noise samples, with the default about 14 core-hours; W64, W80 and C16 (under 5 h each, side by side) | | |

**Why the default again:** the repair of the outer boundary acts on holes on refined grids too, so the runs of stage 0 and 1a are of another code there.
**Rule:** judged against the default by section 2. Whether two options disturb each other is seen from the ratios: each option's ratio to its own default is known from stage 1, and the combined run's ratio must not be 1.5 times (with a fluid 1.25 times) worse than the better of them. If it is, the pair is looked into, starting with the check that shows it, and nothing is changed until that is known.

### Stage 3: paper checks judged again with the new code (D81)

| Check | Hours |
|---|---|
| R1 at M/48, `binary_r1f_cce.toml`: soft checks 2, 3 and 8, extraction at the finer grid | 7.5, 14.4 GB |
| density waves, amplitude 10⁻⁶ (only if option 1 is accepted) | 1.4 |
| magnetised star at h = 0.12 (0.15 is in stage 2) | 3.0, 18.8 GB |
| **Card** | **11.9** |
| processor: magnetised star, part 2 (option 5 through the test's own setting `EMS_OUTER`): 11 h on 4 threads and 12 h on 8, side by side; the blind set of Gowdy and gauge waves, about 8 core-hours | |

Checks that failed before and do not pass in stage 2 stay failed and are not run again for this: migration, merger at N = 64 to 128, magnetised merger.

### Totals

| | RTX 4090 | Processor | Before the amendment |
|---|---|---|---|
| Stage 0, already planned (other card) | 0 | 0 | 0 |
| Stage 1a, code of 0.15 | 6.9 h | about 14 core-hours, two runs under 5 h | } 14.2 h |
| Stage 1b, after the repairs | 10.9 h | 0 | } |
| Stage 2, together | 13.4 h | about 14 core-hours, three runs under 5 h | 11.8 h |
| Stage 3, judged again | 11.9 h | about 8 core-hours, and 12 h for the magnetised star | 11.9 h |
| **Sum** | **43.1 h** | **about 36 core-hours, and about a day beside it** | **37.9 h** |

**Which order costs least,** counted by the same rules (a default is of the same program as its option):

| Order | Card | Remark |
|---|---|---|
| everything on the code of 0.15, repairs afterwards | 44.0 h | 37.9, the boson stars' default 2.0, the references recorded a second time 4.1. The stars would say little, and every reference changes twice |
| **holes now, stars after the repairs (chosen)** | **43.1 h** | hurtful options are found early; everything changes once |
| everything after the repairs | 48.0 h | 37.9 and 10.1 h of defaults, none of which exists yet |

The orders lie close; what decides is that the stars can say something and that references change once.
The core-hours are estimates from the set of 24 December; the card's hours are recorded times or scaled from them. The integration test counts once here; its confirming run belongs to the release anyway.

**What a rented card would shorten.** Every run fits 24 GB, so nothing *needs* one. On an H100, R1 at M/48 took 10 124 s to t = 250, about 3.6 h to t = 320 if scaled, instead of 7.5: roughly half. Several cards side by side would bring stages 1a and 1b down to their longest run, 2 h each, and stage 3 to 7.5 h, but the paid hours stay the same.
At the one price in the decisions (1.39 dollars per card and hour, D87) 43 hours are about 60 dollars, if such a card were as fast as the RTX 4090, which is not measured. That is more than D87's limit of 30, which is for another purpose. **Recommendation: no rental.** The waiting time in the queue is the longer part, and moving stage 1a forward costs nothing.

## 4. What a changed default brings with it

**Recorded numbers.**
- *Regression tests* (recorded runs that must repeat digit for digit): 18 files of digests in `solver/tests/golden/digests`, for the processor and the cards. Option 1 or 4 changes nearly all of them, option 5 none (none of these runs has a magnetic field). They are recorded anew once, after the equality of processor, cards and blocks has been shown with the new code.
- *Release integration test* (37 quantities): option 1 can change 32 (all but sGB), option 4 26 (R1 16, star 7, head-on 3), option 5 none. Six of the 32 are comparisons with papers: their references stay, only the measured value moves.
- *Marks in tests* (orders, papers) are not touched. If one fails, that is a result.

**Checkpoints and identities.** The keys stand in a checkpoint's identity only when they are not at their default (`solver/src/run/checkpoint/identity.rs`, `identity_v1.rs`). So an old checkpoint carries no sign of the old behaviour, and a new program would continue it **silently** with other equations. The identity must therefore get a line for the new behaviour, so that old checkpoints are refused by name.
For `a_outer` the line exists always. The stored checkpoints in `solver/tests/fixtures` can no longer resume to their digest and are made again, or go with the old readers (`plan_stable_interface.md`, 2.2). Nobody outside has runs to continue (D65); our own long runs must be finished before.

**Checks and counts on the website.**
- Judged again by D81: every paper check that counts as passed and is touched: the linear wave, the shifted gauge wave of 0.01, R1 against catalogue and paper, extraction against the catalogue, memory, and the density waves (option 1 only). Until then each keeps its verdict with the version that earned it.
- "Noise on flat space: passed with this option" becomes "passed" only after the run of stage 2 with the new default.
- The count of comparisons passed (11 of 29 in `release_0.15_test_record.md`) changes only through these runs. It can also fall. The old failures stay beside the new verdicts.
- Pages and guide passages that name the options: rewritten for the present behaviour; the history goes into the changelog, marked "Breaking".

**How the switch goes out of the run files,** with format 4 (`plan_stable_interface.md`, 2.2, items 16, 16b, 20). The conversion must not change a run, so the order is:
1. Convert the repository's files to format 4 with today's defaults; proof: 0 differences. 148 `.toml` files at 71238d3d carry format 2 or 3 (that plan counted 81 run files; the count here includes the test texts and research files).
2. One commit for each accepted option: the new behaviour always, the identity's line, the digests, the references, the runs it changes named.
3. Then the key goes out of the reader, the registry, `roemer testbed`, the kernels' flags and the lists in `tools/stable-interface/recorded`. A file that still has it is refused, with the reason.
4. Options that stay keep their key with format 4's spelling (`divide_by_lapse`; `"from_metric"` if option 3 stays).

25 run files name one of the five keys; 21 of them are the records of these comparisons. They can run only with 0.15, so they are not converted; their header says which version runs them. 58 source files name the options, tests included.
Removing a switch loses the means to compare the two forms in one program: from then on 0.15 is the comparison.

**Work.** The code change is small, because each new behaviour exists and is tested. The larger parts are the identity, the texts and the new records. The tests cost machine time: both full suites once for each option (the time is in the release record), and the integration test twice (8.2 h of the card, one of them counted in stage 2, the other the release's own).

**Do it once.** The repair of the star at rest (outer boundary and entropy error, D86, item 1) and the other new defaults of 0.16 (item 20) change the same references. If they come at different times, everything above is paid for twice. Stage 1a can run before those repairs, because it compares two runs of the same code. Stages 1b, 2 and 3 come after them. The repair of the lost rest mass (a smaller `threshold` as the default, if the Author decides so) belongs to the same step.

## 5. What is queued already

| In the queue | Serves this plan? |
|---|---|
| Six runs of the published Ricci term, this evening | yes: decides option 3 and gives the default's R1 for options 1 and 4 |
| R1 with the dissipation's weight (`r1_sqrt_chi.toml`, at the end of `eta_runs.sh`) | run 1 of stage 1a. The one without is struck: it is `r1_evolved` |
| Release tests of 0.15 (on the card since 11:50) | yes: the default's head-on and density waves for stage 1a |
| Magnetised star, h = 0.15 and 0.12, and part 2 on the processor | **not a test of option 5.** Both keep `a_outer = "extrapolate"` (`PLAN_new_check.md`). The one at h = 0.15 is the default's run for run 6 of stage 1a |
| `gpu_magnetised_tov_matches_cpu` in the release tests | a little: the first real card for `"gradient"`, for equality only |
| Merger with the shift damping 0.05 and 0.25 (6 to 8 h) | no. Run 1 of stage 1b uses the coarser file of the same pair |
| R1 at M/48 with extraction (7.5 h) | waits until the options are decided (D88); then it is part of stage 3. Check 8 waits that long for its verdict |
| Blind binary with masses 2 : 1 (about 11 h, a 48 GB card) and the merger's third spacing (about 24 h), both not started | the same holds: a pass earned with the old default is a pass of the old code |
| Star at rest to t = 1000, lost rest mass | no; they lead to the repairs that come before stage 1b |
| Migrating star at 0.25 with `threshold` = 1 (1.6 h), the first run of the repair | no; it goes before stage 1b |

**Place in the card's queue:** stage 1a after the runs already queued; stage 1b when the repairs of the star at rest are in the code.
**Small preparation, no change of behaviour:** `solver/examples/ten_checks_testbeds.rs` knows options 1 and 3 (`IMPOSE`, `RICCI`) but not 4; `roemer testbed` has it. The judge exists; the testbeds' numbers go into it through `judge.py values`.

## 6. Amendments

**24 December 2026, 12:35, before any run of section 3.** From a second reading of the plan for the stars (coordination log, 12:06 and 12:14) and from writing the judge.
1. *Hours.* The default has to run again after the repairs; the first version left that out. 37.9 h become 43.1 h.
2. *Order.* Stage 1 is split: 1a on the code of 0.15, 1b (stars, merger, boson stars) after the repairs.
3. *One program for a pair.* The first version let older default runs count if their first digits repeat. That is withdrawn: the judge refuses two programs. It costs two processor runs and about 7 core-hours in stage 1a; on the card nothing, because the boson stars moved to 1b and the magnetised binary has its own criterion.
4. *A row for the merger,* with 1.25 for the rest mass and the constraints (it has a fluid), and 0.26 ms as the point from which the Author is asked.
5. *The path of lost rest mass* is named, and a difference made by the floor is open. The half as the limit is a choice made here.
6. *Option 4 acts inside stars too.* The first version spoke of holes only and took the star at rest for its telling run with matter.
7. *Combined runs* are compared by ratios, because the single runs of the holes are of an earlier code.
No threshold of section 2 was made milder. The 1.25 for stars is the Author's (D88) and stricter.

**24 December, 18:58, before any run of section 3: two further tries for option 2** (after the Author's remark that it is a trade between two properties). The trade may not be a necessary one: the likely reason is that the plain damping grows with the lapse, which keeps the error small at first and later is too strong for the time step. Two cheap tries on the expanding Gowdy test, processor only, ρ = 1, 2, 4, Z4c and CCZ4:
- **2a, a ceiling:** the plain damping, its strength κ₁α limited to a fixed fraction of 1/Δt. The fraction is worked out from the stability limit of the time integrator before the run, not fitted.
- **2b, shorter steps:** the plain damping with the time step shortened as the lapse grows, so that κ₁αΔt stays below the same limit.

Either replaces option 2 if both hold: the runs end no earlier than with the option (t = 37, 37, 38 and 33, 30, 35), and the largest error at t = 5 and 10 is at most 1.5 times that of the plain damping. A ceiling that acts elsewhere (holes, stars) needs the runs of section 3 like any other option. If neither holds, option 2 stays as it is.
