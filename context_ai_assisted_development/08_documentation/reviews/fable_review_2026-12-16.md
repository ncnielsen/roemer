# Independent review before release 0.9 (Claude Fable 5.2, 16 Dec 2026)

Brief: `brief_fable_2026-12-16.md`. Read-only; this is the only file written in the repository.
Evidence is marked **[ran]** (a test or program I ran), **[computed]** (worked out from the code's own formulas) or
**[read]** (from the code only, not run).

# For Opus: start here (16 Dec, 15:54)

The owner has asked you to carry on from items 1, 3, 4 and 5. This section gives the order; the evidence is under each finding. Line numbers are
those of `4800fca`, or of the branch named in item 4.

**Does the review affect 0.9? Yes.** I recommend doing list A before the release. The shrinking black hole (3.3) doesn't stop it: the owner chose
option A, so the texts only have to say it openly.

## A. Before the release
| | What | Finding |
|---|---|---|
| 1 | The changelog (line 11) and Study 4's README (line 21) say that all three resolutions formed a black hole. The fine run didn't. | 3.1 |
| 2 | Say that the collapse time doesn't converge (t = 4806, 3424, later than 3528), and that the coarse hole shrinks after it forms. | 3.2, 3.3 |
| 3 | Checkpoints of star runs: check that the state is finite before saving it, keep the previous checkpoint, store the largest excision radius, and record which version resumed the run. | 1.2, 1.3, 1.5 |
| 4 | Crashes: `roemer check` on a grid larger than the memory; `device = "gpu"` without a card; a hole very close to a grid point. | 5.1, 5.3, 5.2 |
| 5 | `roemer check` approves values that make no sense. | 5.4 |
| 6 | The collapse test that can't start: move its three keys to `[fluid]`, then run it. | 1.4 |
| 7 | A finished run is computed again and its output replaced, against the guide. Skip it, or correct the guide and the help text. | 1.6 |
| 8 | Texts that promise more than the code does, are out of date, or cite wrongly. | 1.8, 1.9, 1.11, 1.15, the citations, 3.6 to 3.12, 5.11 |
| 9 | Done: the GPU suite passed on the RTX 4090 (52 of 52, GF16 to GF18 among them, none skipped). | 3.11 |

For 1.8, 1.9, 1.11 and 1.15, correct only the text now. Changing the numerics would mean repeating the benchmark and the GPU tests, so that
is list B. Nothing in list A touches a GPU kernel, so the suite running now stays valid: its build is the reviewed code, file for file. Repeat the
integration test after 3.

## B. Before the medium and fine merger runs
- 1.1: when the horizon forms, the medium run needs 27.7 GB on a card with 25.8. A failed allocation should only switch the failure ring off.
- 1.9 (with 3.3 and 3.4): count every intervention and the mass it removes. Otherwise the new runs can't explain the mass loss either.
- 1.12: let the boxes follow the hole. 3.5: get the commit into the output.
- 1.7, 1.8, 1.10, 1.11, 1.15: the numerics, where you decide to change them.

## C. For 0.10
1. One run loop and one checkpoint format first (5.6, 5.7). 1.13 and 1.14 belong there.
2. A registry for extensions (5.10), with one branch moved to it as a test.
3. On the branches, before they are merged: **4.1, an error in the neutrino rates** (`feat/leakage`, `feat/m1` and whatever contains them), then 4.2, 4.3
   and 4.4.
4. Automatic checks on GitHub (5.8), any day.

Points 1 and 2 change the plan for 0.10, so ask the owner first.

## Cancelled: the pump study's remaining simulations (owner's decision, 16 Dec)
The two paused queues on iconia must not be resumed. Nothing in them can change the verdict: for weak pumps the answer follows from a theorem (item 2, "The
physics"), and the growth at the faster rate is settled as numerical (2.3). Still open in them, and cancelled:
- **GPU queue** (`queue_cycles.sh`, paused 14 Dec): `f75_eps1e-2`, `f75_eps3e-2`, `r05x_eps1e-6`, `r05x_eps1e-3`, `k6r05_eps5e-2`, `r2g_eps1e-2`, `r05f_eps1e-2`
  (stopped at a checkpoint), `r05f_eps1e-1`, and their linear partners where missing.
- **CPU queue** (`queue_rate2_cpu.sh`, paused 14 Dec): `r2c_eps2e-3` (stopped at step 978 of 1309) and `r2c_eps1e-1`.
- Also drop anything planned beyond them: rate 2 on finer grids, the larger box for the rate-1.5 runs, more turns.

Keep the results, run files and checkpoints as they are. What replaces these runs is one sentence in the text: at the strongest pumps (ε ≈ 0.27) the result holds for the
centre only, because some light was still inside the outer sphere when those runs ended. Please also note the cancellation in the plan, the log and HANDOVER.md, so
that nobody restarts the queues.

## A new study, planned but not started
`studies/rotating-light-collapse/docs/plan.md`: rotating light that collapses to a spinning black hole. The owner carries on with the software first and decides when it
starts. Please read its section 4 when you plan 0.10: the single run loop (5.6) and the registry (5.10) would serve it directly, and it would be their first test.

## How far to trust this review
I was wrong twice at first (1.7 and 5.2, both corrected). Check a finding yourself before you change code, above all those marked **[read]**. What
I didn't check is listed at the end of items 1 to 4. The review approves nothing: releasing, publishing, merging and the website stay the
owner's decisions.

## What remains
- **Item 2, the pump study, is finished** (16 Dec, 18:45). It needs no more simulations, only changes to the texts: 2.1, 2.2, 2.4 and 2.5, the wording "turned, but no longer
  turning", and the sentence on the strongest pumps. Whether the gyroscope and the collapse test go into the study's pages is the owner's choice.
- Six small runs of mine for the new study are still on iconia's processor, in `~/runs/review_gyro_collapse/light_scout`, until about 21:00. Please leave them running.
- **Item 6, the website,** is written. The owner decides what to take from it; the logos and the Rømer claim are already done.
- I may still add to the new study's plan. Keep your own status in the log, so that we don't overwrite each other.

# Item 1: the 0.9 release candidate

Branch `origin/release-0.9-rc` at `4800fca`, compared with `v0.8.2`. Paths are on that branch.

Status: findings 1.2, 1.5, 1.6, 1.7 and 1.8 have been checked by running (a small test program outside the repository, against
this commit). So has 1.4. 1.7 was wrong as first written and has been corrected and moved to the risks.

## Bugs

### 1.1 The failure ring can stop the medium benchmark with out-of-memory when the horizon forms
- **Where:** `gpu/src/fluid_tree.rs:571-597` and `:825-827`; switched on at `solver/src/runner/refined_fluid.rs:675-682`.
- **What:** once a horizon exists, the GPU keeps four device copies of every finest box (33 + 5 fields). Nothing
  counts them: not `refined_fluid::gpu_doubles` (`refined_fluid.rs:107`), not `roemer check`, not Study 4's memory table.
- **Evidence [computed]** from the code's own sizes, with the merged boxes the study's README gives:

  | run | without the ring | ring | total |
  |---|---|---|---|
  | coarse (113³) | 16.1 GB | 1.7 GB | 17.8 GB |
  | medium (161³) | 22.6 GB | 5.1 GB | **27.7 GB** |
  | fine (217³) | 54.6 GB | 12.4 GB | 67.0 GB |

  A 24 GiB card holds 25.8 GB. A failed allocation is returned with `?` from `keep_in_ring`, so it ends the step and
  the run. The README says the medium file fits the RTX 4090 with about 3 GB to spare, and D23 plans that run there.
- **Fix:** treat a failed allocation as "no ring" and log it; count the ring in `roemer check`; or keep the copies in
  host memory.

### 1.2 A refined fluid run keeps one checkpoint, and can overwrite it with a non-finite state
- **Where:** `solver/src/runner/refined_fluid.rs:213-215` (no `.prev`), `:564-566` (saved before the check at `:729-741`).
  The one-level star run has the same order and no `.prev` either (`solver/src/runner.rs:2292-2306`).
- **What:** the guide promises "the previous one kept" (`docs/guide/src/run-files.md:375-376`, again at `:422`), and so does
  `RunOptions::checkpoint_minutes` (`runner.rs:569-570`). Only the vacuum runner does that (`runner.rs:873-878`). Refined
  fluid runs are the only ones `--from` accepts, so they need it most.
- **Evidence [ran]:** after two checkpoints of a small refined star the folder holds `s.ckpt` only. **[read]:** the step's own check looks at √γ and the lapse only (`fluid_cells.rs:386-390`), so a NaN that so far
  sits only in K̂, Θ, Ã, Γ̃ or β gets through it. If a checkpoint falls due on that step, it replaces the last good one.
  The pump's runner refuses to write a non-finite state (`simulation.rs:568-590`).
- **Fix:** check before saving, and keep `.prev` in all three runners.

### 1.3 A resumed run can have a smaller excised region than an uninterrupted one
- **Where:** `solver/src/runner/refined_fluid.rs:530` against `:698`.
- **What:** while running, the excised radius is the largest horizon radius found so far (`r_new.max(r_exc)`). That maximum
  isn't in the checkpoint; only the last radius found is (`horizon_r`). After a resume the radius restarts from the last
  one. If the horizon's coordinate radius has shrunk since its maximum, the two runs differ, against the promise of
  "bit for bit" and the guide's "the largest horizon radius found so far" (`fluids.md`, "Following the hole").
- **Evidence:** the radius does shrink in the benchmark's own outputs **[computed]**: in the coarse run it is smaller than at the find
  before in 27 of 33 finds and ends 0.94 below its maximum (0.86 against 1.80); in the medium run 25 of 68, by up to 0.035. So a resume
  there would excise a smaller sphere. The difference between a resumed and a straight run has not been run.
- **Fix:** store `r_exc` as `horizon_centres` is stored.

### 1.4 The test cited as evidence for the covered-cell fix cannot start
- **Where:** `solver/src/runner/refined_fluid/tests.rs:302-307`, used by `a_collapse_with_coarse_levels_goes_through`.
- **What:** its run file has `fluid_reconstruction`, `fluid_riemann` and `fluid_positivity` under `[evolution]`. The move to
  `[fluid]` (874fa2d) made the reader refuse them (`runfile.rs:1217`). The test is `#[ignore]`d, so the suite stays green.
  Study 4's README and the guide's table both rest on this test.
- **Evidence [ran]:** `cargo test --lib a_collapse_with_coarse_levels_goes_through -- --ignored` fails after 0.00 s.
- **Fix:** move the keys to `[fluid]`, rerun the test, and add a quick test that parses every ignored test's run file.

### 1.5 After a resume the output names the wrong program version
- **Where:** `refined_fluid.rs:500` (`out = saved.out`), `runner.rs:1096`.
- **What:** the new program's `version` and `git_commit` are set first and then replaced by the checkpoint's. Because
  checkpoints are accepted across versions, a run whose numerics changed half-way (as the medium benchmark's did, resumed
  from t = 3944 with new resets) is recorded as made by the first program only.
- **Evidence [ran]:** a run stopped by version "OLD" and finished by version "NEW" ends with `version = OLD`, `git_commit = old`.
- **Fix:** on resume, append the version, commit and time to a `resumed_by` attribute.

### 1.6 Finished runs are not skipped: running the command again starts them over
- **Where:** `roemer/src/cli.rs:5-7` and `docs/guide/src/first-run.md:59-60` say they are skipped.
- **What:** no format-2 runner looks for a finished output, and the checkpoint is removed at the end. So `roemer run a.toml
  b.toml`, repeated after `a` has finished, computes `a` again and overwrites `a.h5`.
- **Evidence [ran]:** the same command on a finished run computed it again from t = 0 and replaced the output.
- **Fix:** skip when the output's `result` says "completed" and its run file is the same; add a flag to force a rerun.

### 1.8 Four cells do not isolate a covered reset
- **Where:** `solver/src/fluid_tree.rs:65-69`, `docs/guide/src/fluids.md:403-406`.
- **What:** the margin is justified for one stage, but a child reads its parent after three. A reset spreads by up to 2
  cells per stage with MC and 3 with the others, so by 6 to 9 cells in a step: out of the covered region, and into what
  the child's ghost cells read. The test puts its NaN in the central cell, about 15 cells from the edge, where this can't
  show; the guide states the result for any cell at least four cells inside.
- **Evidence [ran]:** the unstable star on two levels coupled to Z4c, one step, a NaN in a covered parent cell exactly at the edge of
  the mask: the child's cells change by up to 2.6e-5 of D with MC and 1.1e-5 with WENO-Z, HLLC and the limiter, the parent's by up to
  9.9e-5 and 2.7e-5. So the effect is small, but the run is not "the same bit for bit" for any cell at least four cells inside.
- **Fix:** a margin of about 10 cells for the higher-order schemes (7 with MC), or correct the claim.

## Risks

### 1.7 A cell with τ ≤ 0 is treated as atmosphere at any density, silently
- **Where:** `solver/src/fluid3d.rs:497`, `gpu/src/fluid.cu:118`.
- **What:** `tau <= 0.0` gives the atmosphere whatever the density, with no error and no count. The rule is older than 0.9, but
  0.9's text says "A failure anywhere else still stops the run" (`fluids.md`, "Cells under a finer box" and "Just outside the
  horizon").
- **Evidence [ran]:** τ = −10⁻¹² set in a star's central cell (D = 3.7e-3): the step succeeds, nothing is counted or logged, and the
  rest mass changes by 1e-6 only, because the neighbours' fluxes make τ positive again within the step. (I first wrote that the cell
  loses all its matter. That was wrong for this case.) **[read]:** if τ is still ≤ 0 at the end of the step, `update_primitives` does
  overwrite D with the atmosphere.
- **Fix:** let τ ≤ 0 go through the same rules by density as any failed recovery, and count it.

### 1.9 Most interventions in the fluid are neither counted nor logged
Only covered and strong-field resets are counted. Not counted: τ ≤ 0 (1.7); failures below `reset_below`; the cold recovery
(D below `cold_below`, 1e-4 or a tenth of ρ_max in the benchmark, **or any density where α < 0.2**); the cap on |S|; zeroed
face fluxes. They come back as `Recovered::Ok` (`fluid_cells.rs:395-396`). So the logs can't show that the remnant collapsed
without help. The α < 0.2 rule matters most: `fluid3d.rs:36-39` says only the inside of a black hole gets there, while
`:131-133` of the same file says the lapse falls below 0.2 long before a horizon exists (t ≈ 37 against 55). In between, a
failed recovery in the star's core loses nearly all its pressure, silently. **Fix:** one counter per path, with the rest
mass removed, in the log and the output.

### 1.10 Zeroed fluxes apply everywhere, not only next to a black hole
`solver/src/fluid_scheme.rs:439`. Any non-finite flux becomes zero, at any density and lapse, including a degenerate HLLC
state inside a star. Conservation holds, since both cells see the same zero, but the pressure on that face disappears, so
both cells feel a force of order p/Δx. Falling back to the first-order flux of the two cell states, and zero only if that
fails too, would be gentler. At the least, count them and log the first position.

### 1.11 Strong-field resets act without a horizon, and outside one
`fluid_cells.rs:367-376`. √γ > 30 is enough with the default `excision_lapse`, whether or not a horizon was found, yet the log
says "near the horizon (… or r < 0.000)" (`refined_fluid.rs:716`). Between 1 and 1.2 horizon radii the cells are outside the
horizon, so matter removed there changes the exterior and violates the constraints where the violation can escape. The
guide's "nothing outside the horizon changes, and a run in which no horizon is found is the same bit for bit"
(`fluids.md:385-386`) no longer holds on refined grids. **Fix:** log the rest mass removed, and correct the text.

### 1.12 After the collapse the boxes follow leftover matter, not the hole
`refined_fluid.rs:778-800`. The search and the excision follow the horizon's centroid, but the boxes still follow the
centre of mass of matter above 10⁻³ ρ_c, which by then is the debris. In a long run the hole can drift towards the edge of
the finest box. **Fix:** follow the horizon's centroid once there is one.

### 1.13 A branch that changes its horizon observer starts without excision
`refined_fluid.rs:444-461`. The horizon radius carries over only if the observer is unchanged. Change its `every` and the
radius is 0 until the next multiple of `every`, so a branch taken next to a black hole runs unprotected until then.
**Fix:** carry the radius and centre over by kind, or search at the branch time.

### 1.14 A resume doesn't notice that the LORENE data changed
`refined_fluid.rs:326-327`, `runfile.rs:396-405`. The identity holds the file's path, not its content, and Γ and K are read from
that file again at every resume or branch. Another data set at the same path continues the old state with a different
equation of state. **Fix:** put Γ, K and a checksum in the checkpoint.

## Claims

### 1.15 The positivity limiter does not guarantee D > 0 in three dimensions
`solver/src/fluid_scheme.rs:46-50`, `docs/guide/src/fluids.md:158-160`. The limiter lets each face take up to half of a cell's D.
In one dimension two faces take at most all of it; in three, six faces can take three times D. "D stays positive without
the floor having to act" is therefore true in one dimension only, which is also the only case tested. The cited paper makes no such
promise either: in three dimensions it reports that negative densities are prevented "to a reasonable extent". **Fix:** say so, or
use 6λ instead of 2λ.

## Nits
- `--from` is ignored when the output folder already has a checkpoint of that name **[ran]**. The guide says so, but the program
  should refuse when that checkpoint came from another source.
- `[[observe]] horizon`: `validate` checks the search region about the grid centre even when `centre` is given
  (`runner.rs:436-445`).
- `[fluid.atmosphere]`: `reset_below` above the *default* `cold_below` is accepted; the check needs both keys
  (`runfile.rs:797-801`).
- `Cargo.lock` still lists the workspace's crates at 0.8.2 **[ran]**: a build rewrites it, so `--locked` builds should fail.
- η·Δt > 2 is refused, but κ₁, whose damping is just as stiff (rate about 2κ₁), is not checked.

## The citations, checked against the papers
I compared the quotations, numbers and section numbers in the changelog, the guide, the merger study's README and the code with the
papers (arXiv versions) and with the public source of IllinoisGRMHD and GRHydro **[read]**.

**To correct:**
- `claim`: **IllinoisGRMHD's threshold is cited for something that code doesn't do** (`CHANGELOG.md:292`, `fluid_cells.rs:101-107`). The quoted
  text and the default are right, but above `Psi6threshold` it only changes its limits on momentum and pressure. A failed recovery gets a
  cold-pressure fix, and if that fails too, the run stops with an error, inside the horizon as well. It never turns such a cell into
  atmosphere. So the strong-field reset is this software's own idea, without a precedent, which makes 1.11 weigh more. Say so.
- `nit`: two different papers are both called "Thierfelder et al. 2011". The words "a small region well inside the apparent horizon"
  (`unstable-star-collapse/results/README.md:129`, also meant in `CHANGELOG.md:537`) come from Phys. Rev. D 83, 064022 (arXiv:1012.3703), not
  from the paper cited elsewhere under that name (arXiv:1104.4751). The guide has it right.
- `nit`: the dissipation 0.5 of Cook et al. 2023 is in the introduction to sec. 4 (valid for secs. 4–7), not in sec. 3.5
  (`neutron-star-merger/README.md:241`).

**Correct as cited:** Thierfelder, Bernuzzi & Brügmann 2011 (sec. IV.C threshold 100, sec. IV.D fluxes set to zero, eq. 15 η = 0.3);
arXiv:1012.3703 (the same star as Study 2; no difference with or without excision); Brügmann et al. 2008 (sec. II.C the floor on χ,
eqs. 62–63); Fields et al. 2025 (α < 0.20; they use the lapse because their code has no horizon finder); Cook et al. 2023 (atmosphere and
resets in sec. 3.5, the grid in 6.1, one global time step in 6.2); Daszuta et al. 2021 (eq. 22, η = 2/M; 0.5 in sec. 5); Hilditch et al. 2013
(app. A); Bernuzzi et al. 2014 (sec. II); Radice et al. 2014 (sec. 3.2.3); Kiuchi et al. 2022 (eq. 3.62); IllinoisGRMHD's speed limit of 10;
GRHydro's skipped points and its atmosphere's fall-off.

## Not yet done for item 1
- A resumed run compared with a straight one for 1.3.
- Citations outside the list above (the Riemann solver's and the reconstructions' equations, the CoRe data).

# Item 2: the pump study. Can the tornado appear at all?

Evidence marks as above, and **[derived]**: my own calculation from general relativity, not run. The numbers come from the
study's CSV files in `studies/spacetime-pumping/results/`.

## Verdict

**As rotation that empty spacetime keeps by itself: no.** For weak pumps this is a theorem, not only a numerical result. At any
strength, the only object that can keep rotation without matter is a rotating black hole.

**What does last is something else, and the study already has data on it.** A gyroscope at the centre of the ring is turned a little by
every pulse. The turning stops when the light has gone, but the angle stays, and the angles of successive turns add up.

| What could last | Can it? | Order | Builds up with pumping? |
|---|---|---|---|
| Rotation stored in empty spacetime | no | none, at any order, below collapse | no |
| The geometry's own share while light passes (S_V) | no, gone with the light | ε² | no |
| The angle a gyroscope at the centre has turned | **yes** | ε | **yes**, evenly with each turn |
| Permanent shifts far away ("memory") | yes | ε | yes |
| Counter-rotation of the machine itself (recoil) | yes, as long as it spins | ε | yes |
| A rotating black hole | yes | needs ε of about 0.3 to 0.5 or more here | yes: captured light adds spin |

## The physics

1. **Weak pumps: excluded by theorem.** The study's set-up (light pulses in otherwise empty space, no emitters) is the case Speck
   treats: small disturbances of flat space with an electromagnetic field spread out, and spacetime returns to flat (J. Speck,
   arXiv:1009.6038; N. Zipser did the Einstein–Maxwell case earlier, which I know only from surveys). The theorem doesn't say how
   small "small" is. The study adds that: nothing is left inside r = 2 up to ε = 0.27. The strongest runs do end with a third to a half
   of the light's angular momentum still inside the outer sphere (finding A2 of 10 December, not yet rerun), so there the result covers the
   centre only.
2. **No lasting structure without a horizon, at any strength.** A regular, stationary electromagnetic field in asymptotically flat
   spacetime must be trivial (Bokulić, Jurić & Smolić, arXiv:2111.10387; Herdeiro & Oliveira, arXiv:1902.07721, for related
   models; the known proofs assume simple topology). One that repeats for ever is excluded too: periodic solutions must be
   stationary (Bičák, Scholtz & Tod 2010, arXiv:1003.3402, analytic case with electromagnetism; Alexakis & Schlue 2018,
   arXiv:1504.04592, vacuum, near infinity). So self-held waves ("geons") can live for a while, but not for ever.
3. **The laser picture fails at the mirrors.** With no mirror, what is inside the ring is at most what arrived during one crossing
   time, so it levels off instead of building up. Where gravity does have a mirror, as in a spacetime with a negative
   cosmological constant, rotating geons do exist (Dias, Horowitz & Santos, arXiv:1109.1825). Our universe offers no such wall. Light,
   however, *can* be stored between mirrors, and the dragging then grows with the light stored. That is the laser's route, at order ε.
4. **Angular momentum has to be somewhere.** It is conserved, so when light carries +J away, what remains is −J in the emitters.
   In a real machine the lasting rotation is the ring's own recoil, in the opposite sense. The study's data contain no emitters, so
   they can't show this. **[derived]**
5. **The gyroscope's angle. [derived]** For one pulse of energy U passing at distance b the net angle is 4GU/(bc⁴), from the exact
   field of a light pulse in linear gravity. The field is zero before and after, so this angle, unlike J inside a sphere, doesn't
   depend on the coordinates. It is plain superposition: no gain, no threshold. It is also tiny: 1 GW for a year through a 1 m
   ring gives about 10⁻²⁷ radians. Far away the matching effects are called spin memory and gyroscopic memory (Pasterski, Strominger &
   Zhiboedov, arXiv:1502.06120; Seraj & Oblak, arXiv:2112.04535); light contributes to memory as gravitational waves do
   (Bieri, Chen & Yau, arXiv:1011.2267).
6. **The black-hole route. [derived]** A hole can hold at most J = M². This pump has J = 0.92·M·b (measured: J₀ = 1.52e-2 at
   M₀ = 1.65e-2, b = 1), so it needs M ≥ 0.92, i.e. ε ≥ 0.31 for R = 3, and the light must be packed into about its own Schwarzschild
   radius at one moment. The strongest run so far (ε = 0.27 to 0.29) is just below that. (That ratio is for weak light.
   In the strong data of 2.6 gravity's binding lowers M but not J, and J/M² comes out higher, so a hole can catch everything only above ε of about 0.45.)

## Findings

### 2.1 `claim`: "spacetime is dragged in the pump's direction" is an estimate, and the measured part has the opposite sign
- **Where:** website `results.html` (H2 "Confirmed in sign", and finding 5); `docs/paper/paper.tex` table 1, P4;
  `src/phase_b.rs:290-320`.
- **What:** the plan fixed the measure in advance: ω = −½(∇×h)_z at the centre, from the evolved field. Phase B evolves gravity
  only from the overlap of different pulses, and there that ω is **negative**. The verdict uses another number, `omega_qs`, worked out
  from the light's momentum with a formula that ignores travel time. Its sign follows from the light's angular momentum, so it
  hardly tests anything.
- **Evidence [computed]** from `results/phase_b/*.csv`, summed over time:

  | run | evolved field (overlap only) | estimate from the light |
  |---|---|---|
  | 1 turn | −0.233 | +2.951 |
  | 2 turns | −0.515 | +5.855 |
  | 3 turns | −0.796 | +8.759 |
  | 1 turn, slow (pulses don't overlap) | +0.001 | +3.155 |

  The website's Log tells this openly; the Results page and the paper don't. The physics is hardly in doubt, but it has not been
  measured. The paper's "predictions and decision rules were written down before the runs" needs this exception.
- **Fix:** say "expected, estimated, not yet measured", and measure it (next step 1).

### 2.2 `claim`: the study's own data show a lasting, accumulating effect that is not reported
- **Where:** `results/phase_b/`, the same two columns; nothing on it in the plan, the paper or the website.
- **What:** the estimated angle grows by 2.95, 2.90 and 2.90 per turn, i.e. evenly to 2%, while the rate returns to zero: about 2.9·ε
  radians per turn, with ε the strength of one turn. The overlap part takes off about 8 to 9%. "Spacetime keeps nothing" is right for stored
  rotation, but it reads as if nothing at all is left.
- **Measured since [ran]** (my own small program, linear gravity with each pulse's own field, coarse grid h = 0.25): one pulse turns the
  gyroscope by +1.38 rad at ε = 0.28, i.e. 4.98·ε, against 4.88·ε from the light's momentum; the control with b = 0 gives 0.0000; one full turn of
  four pulses gives +4.70·ε against 4.64·ε. The sign is that of the light's rotation and the angle stays. The value per turn is larger than my
  2.9·ε above, because here the pulses are focused at their emitters and followed over their whole path. Two full
  turns give +9.46 rad, 4.28·ε against 4.24·ε. In everyday terms: at a weak pump of ε = 0.1, one turn leaves the gyroscope turned by about 30°.
  Three turns: +13.12 rad, 3.96·ε against 3.93·ε. The control for a full turn (pulses aimed
  straight at the centre, b = 0) gives −0.14·ε, against −0.09·ε from the light. So the firing order alone does almost nothing, 3% and in the opposite
  direction: the twist comes from aiming the pulses past the centre. 
- **Finer grid [ran],** h = 0.1875: one pulse 5.50·ε (light 5.40), one full turn 5.31·ε (light 5.29). The value is 10 to 13% higher than at h = 0.25, because the
  light itself isn't resolved there, so quote "about 5 to 6·ε per turn" and no closer. What holds on both grids: the sign, that the angle stays, and
  the agreement with the light's momentum, to 2% or better. In my runs each later turn adds less (5.19, 4.27, 3.65 rad), and the light's own
  integral falls in step; probably the later pulses lose strength on their longer way over a coarse grid. I haven't checked that.
- **Also [computed]:** in the study's own runs the evolved overlap part agrees in sign and to 13% with what theory predicts from the light
  (−0.205, −0.455, −0.706 predicted; −0.233, −0.515, −0.796 evolved). So its negative sign is right: overlapping pulses drag less. 2.1
  is about what was claimed, not about an error in the code.
- **Fix:** report the net angle next to the negative result, as a first-order effect without gain. It answers the original
  question more fully: the twist adds up; the rotation does not.

### 2.3 The open question is settled: the growth at the faster rate is numerical
- **What:** J_K = L_z + S_V + (momentum-constraint error), an exact identity. So S_K − S_V is zero in exact general relativity,
  apart from the mismatch between sphere and grid cells. All the growth is in that part.
- **Evidence [computed],** r = 2, ε = 0.0055, RMS per window in units of J₀ε:

  | | grid | t 2–4 | t 4–6 | t 6–8 |
  |---|---|---|---|---|
  | S_K − S_V (ε part; must vanish) | 0.149 | 0.223 | 0.392 | 0.347 |
  | | 0.11 | 0.106 | 0.196 | **0.533** |
  | | 0.085 | 0.050 | 0.084 | 0.249 |
  | S_V (the geometry's share) | 0.085 | 0.022 | 0.009 | 0.005 |

  Between the two finer grids the error falls at order 2.9 to 3.3 in all three windows. The rule fixed in advance calls turn 3 of S
  "inconclusive", and that should stay on record, but the identity decides the matter without that rule.
- **Consequence:** no more runs are needed for this question (finer rate-1.5 runs, rate 2, the larger box).

### 2.4 `claim`: what is left after pumping is understated in one measure and could be stated much better in another
- **Where:** website `results.html`, the table and "hundreds of times smaller, at the level of the numerical floor".
- **What:** "≤ 0.003" is a signed average of an oscillation. This was finding A3 of the review of 10 December, and the page still has it.
  In the rate-1.5 runs the RMS of the error part at t = 20 to 26 is 0.038, 0.037 and 0.036 on the three grids. It doesn't shrink with
  the grid, so it isn't the resolution floor; something returning from the outer boundary is my guess, not checked.
- **Better:** S_V has neither problem. **[computed]** In the last 6 time units it is 0.1% of its peak on all three grids, and 0.03% in
  the equal-turn runs at three strengths. I would rest the negative result on S_V.

### 2.5 `nit`: the size of S_V is better resolved than the text says
Its peak is 2.34, 2.81 and 2.96 × 10⁻⁶ on the three grids **[computed]**: order about 3.4, extrapolated about 3.1 × 10⁻⁶, with the
finest grid 4% off. Only the small later turns are unresolved. "Needs h ≤ 0.07" applies to those.

### 2.6 The collapse test: strong enough light leaves a spinning black hole (ε = 0.7 confirmed on two grids)
- **Set-up [ran]:** four pulses fired together and focused where they pass the centre at b = 1; ring radius R = 3; the full Einstein–Maxwell
  equations from constraint-solved data; spacings 0.2 and 0.15, followed to t = 16. Here ε is the total mass over R. My own program, with the project's solver
  and horizon finder.

  | ε | J/M² of everything | Spacing 0.2 | Spacing 0.15 |
  |---|---|---|---|
  | 0.3 | 1.34 | no horizon; the light gathers and leaves | the same, but it leaves later |
  | 0.4 | 1.08 | a small horizon from t ≈ 15.5 | a small horizon from t ≈ 18: mass 0.82 (68% of the total), spin 0.4, 17% of the rotation |
  | 0.5 | 0.93 | a horizon from t ≈ 13, spin 0.90 | a horizon from t ≈ 17, followed to t = 26: mass 1.44 (96%), spin 0.94, 93% of the rotation |
  | 0.7 | 0.76 | a horizon from t ≈ 4.5: mass 2.057, spin 0.757 | the same: mass 2.056, spin 0.767 |

- **ε = 0.7 is confirmed.** The two grids agree to 0.1% in mass and about 1% in spin, the irreducible mass only grows, as it must, and the budget closes: the hole
  ends with 98% of the mass and 96% of the angular momentum.
- **ε = 0.5 is very likely a hole too:** found on both grids, in ten searches in a row on the finer one, and its spin accounts for the rotation left inside r = 2. But it is only 4 cells in radius, my
  direct test for trapped surfaces doesn't see it, and its irreducible mass falls by 0.8% at the end. (A first run to t = 16 found nothing; it had stopped too early.)
- **ε = 0.4 is a hint.** Both tests see the hole at the end, but it is under 4 cells in radius. The finer the grid, the later it appears, and the coarse grid loses 16% of the rotation where the finer one
  loses 4%. So the grid may be causing the collapse.
- **The threshold** lies between 0.3 and 0.5. Finding it properly is the subject of the new study (`studies/rotating-light-collapse/docs/plan.md`).
- **What it means:** rotation put in by light can stay for good, but only inside a horizon, as the theorems demand. It is a threshold, not a gain that
  builds up turn by turn. And it is far from any machine: for a ring of 1 m radius, ε = 0.7 is light weighing half as much as Jupiter.
- **Say this wherever the result is shown:** it is classical physics. Whether quantum effects in light's interaction with itself would prevent it is
  disputed (Page 2025, arXiv:2505.16202, against Álvarez-Domínguez, Garay, Martín-Martínez & Polo-Gómez 2024, "No black holes from light", Phys. Rev. Lett. 133, 041401,
  arXiv:2405.02389). More in "How much light would it take?" below.

## How much light would it take? (the owner's questions, 16 Dec)

After the collapse result the owner asked how powerful the lasers would have to be, and whether it would come within reach if they passed
much closer together, in a ring of nanometres or picometres. The numbers below are **[derived]** from the formulas given, with ε = 0.7, the case confirmed on
two grids.

**1. The energy falls in step with the size.** The light must weigh M = ε R c²/G, an energy of E = ε R c⁴/G.

| Ring radius R | Mass of the light | Energy | For comparison |
|---|---|---|---|
| 1 m | 9.4·10²⁶ kg | 8.5·10⁴³ J | half of Jupiter; all the Sun's light for 7 billion years |
| 1 nm | 9.4·10¹⁷ kg | 8.5·10³⁴ J | an asteroid 90 km across; all the Sun's light for 7 years |
| 1 pm | 9.4·10¹⁴ kg | 8.5·10³¹ J | an asteroid 9 km across; all the Sun's light for 2½ days |

**2. The power is the same for every size.** All the light has to be there together, so it must arrive within about the time light needs to cross the ring, R/c.
The size cancels: P = ε c⁵/G = 2.5·10⁵² W. That is 700 times the peak power of the black-hole merger GW150914 (3.6·10⁴⁹ W, arXiv:1602.03837). The strongest
laser pulses reach 10¹⁶ W (Radier et al. 2022, doi:10.1017/hpl.2022.11).

**3. Quantum physics makes it harder still, and perhaps impossible.** The field in the light grows as 1/R: it is 10⁹ times the Schwinger limit (1.3·10¹⁸ V/m, above which light
turns into particle pairs) at 1 m, 10¹⁸ times at 1 nm and 10²¹ times at 1 pm. Álvarez-Domínguez et al. (arXiv:2405.02389) conclude that this loss
alone prevents black holes made of light for radii from 10⁻²⁹ to 10⁸ m. With the loss counted, their estimate of the power needed is R × 10⁸⁴ W per metre (eq. 10):
10⁷⁵ W at 1 nm, far above the classical figure in point 2. Page (2025, "Light black holes from light", arXiv:2505.16202) disagrees in principle: colliding pulses
could form holes of any size with little loss. He agrees that it is "highly implausible" in our actual universe (both abstracts read). Besides, light can't be focused much tighter than its own wavelength, so 1 nm needs
X-rays and 1 pm gamma rays.

**4. A smaller ring does help the gyroscope.** Its angle, 4GU/(bc⁴) for light of energy U passing at distance b, grows as 1/b. For 1 GW during a whole year:

| Distance b | Angle |
|---|---|
| 1 m | 10⁻²⁷ rad |
| 1 nm | 10⁻¹⁸ rad |
| 1 pm | 10⁻¹⁵ rad |

This is still far from measurable: Gravity Probe B saw the Earth's own dragging as 37.2 ± 7.2 milliarcseconds a year, 1.8·10⁻⁷ rad (arXiv:1105.3456). The formula holds for
beams much thinner than b. In my runs the pulses are nearly as wide as b (0.8 against 1), and 46% of it came out on the finer grid. At 1 nm or
below the gyroscope would have to be a single atom or a nucleus; I haven't estimated what else would disturb it.

**5. Turned, not turning.** The owner's way of putting it is better than the study's: the gyroscope feels no twist, it is space at the centre that has been turned
against the distant stars. I suggest "space at the centre has been turned, but is no longer turning" wherever the texts now say that spacetime keeps nothing.

**6. What keeps it going.** Energy that is present and moving, not a supply of new energy: the Earth drags space without any. What stores the rotation is the moving
thing (a spinning mass, light between mirrors), never spacetime itself.

**7. Would another kind of energy do better, for example magnetic energy?** Every kind counts the same. What matters is how much there is in one place, and that it moves.
One cubic metre holds, expressed as mass (E/c²):

| | Mass of the energy in 1 m³ |
|---|---|
| strongest steady laboratory magnet, 45 T | 0.009 mg |
| strongest laser focus, 10²⁷ W/m² (for an instant) | 37 kg |
| gold | 19 300 kg |
| field of a magnetar, 10¹¹ T | 44 million tonnes |

Ordinary matter is the densest store we have. The energy in ITER's toroidal field magnets, 41 GJ, weighs 0.46 mg, the coils some 6000 tonnes. That isn't poor
engineering: a field pushes outwards, so a stronger one needs a heavier coil. A magnetic field alone drags nothing, because nothing in it moves. If
the magnet also carries an electric charge, the momentum of the fields goes round and it does drag, steadily and without any supply (Bonnor 1991, "Dragging of inertial
frames by a charged magnetic dipole", Phys. Lett. A 158, 23; I know the title and the textbook argument, not the paper). That rotation sits in the
magnet's fields, not in spacetime.

**8. Gravity made on purpose** is closer to being measurable than dragging. The gravity of a 90 mg gold sphere has been measured (arXiv:2009.09546); its energy is what
1 GW delivers in 2.2 hours. For beams, Spengler, Rätzel & Braun (arXiv:2104.09209) find a signal from the LHC's protons "achievable at least in principle",
neglecting all technical noise.

**9. Matter and antimatter.** Annihilation adds nothing to gravity: the energy is there before as mass and after as light, and the light leaves at once. It does turn energy
that rests into energy that moves at the speed of light, and dragging needs moving energy; the Earth's surface moves 650 000 times slower. Even so, to turn the
gyroscope as far as the Earth does in a year (1.8·10⁻⁷ rad) with light passing at 1 m takes 6·10¹⁹ kg of it, an asteroid 360 km across, half of it
antimatter **[derived]**. All antimatter made so far is about 18 nanograms (Symmetry magazine, April 2015); annihilated with as much matter it gives about 1 kWh.
Nature does reach these energies: GW150914 turned three solar masses into gravitational waves and left a hole spinning at 0.67 of the maximum
(arXiv:1602.03837). That is a rotation that lasts, and Study 3 simulates the same kind of event (spin 0.69).

Worth citing in the study's paper: Bičák & Ledvinka, "Dragging of inertial frames by matter and waves" (arXiv:2206.12397), which includes dragging by rotating
gravitational waves (abstract read).

**What this means for the study.** The two lasting effects scale differently. The black hole has a threshold that no ring size brings within reach. The gyroscope's angle has no threshold, adds up with every pulse, and grows as the beams pass closer. If the idea ever
leads to a real experiment, it is the second effect, with a small b and light that is used many times.

## Is any of it worth publishing? (the owner's question)

Answer: most of it confirms what is known; one part may be new. I searched arXiv and the web, and went through every paper that cites the two papers on collapsing light (29 and 17), mostly by title and abstract. "Not found" is still not proof.

| Part | Known already? | Worth |
|---|---|---|
| Can empty spacetime store rotation? No. | Yes: theorems (section "The physics") | a clean numerical illustration, not a paper of its own |
| Light turns a gyroscope at the centre | Yes: ring laser (Mallett 2000, Phys. Lett. A 269, 214), twisted beams (Strohaber, arXiv:1112.3414), a laser beam (Schneiter et al., arXiv:1804.08706); a net angle after gravitational waves (Seraj & Oblak, arXiv:2203.16216) | small: I didn't find the adding up from pulse to pulse, nor that the firing order hardly matters |
| Light that carries rotation collapses to a spinning hole | Not found. Light without rotation: Baumgarte, Gundlach & Hilditch (arXiv:1909.00850), Perez Mendoza & Baumgarte (arXiv:2104.03980), Reid & Choptuik (arXiv:2308.03943) and, closest, the single pulses and head-on collisions of Expósito Patiño, Cardoso & Rüter (July 2026, arXiv:2607.15761). All assume symmetry about an axis, and such light can't carry net rotation. With rotation: a gas of radiation (Baumgarte & Gundlach, arXiv:1603.04373) and, since October 2026, gravitational waves in five dimensions (Dias, Gundlach & Santos, arXiv:2610.22475) | **the best candidate** |
| A false growth, unmasked by an identity (2.3) | the identity is standard | a useful paragraph for others who simulate |

**Why the third part is interesting.** Below ε of about 0.45 this light carries more rotation than any black hole can hold (J > M²). How does it get rid of the excess, how much mass
and spin does the hole keep, and does the spin vanish at the threshold, as it does for the gas of radiation? **What it would take:** refinement around the centre, several resolutions,
many strengths close to the threshold, several values of b, and a comparison with the gas of radiation. My runs are only a hint: at ε = 0.4 the hole
appears at t ≈ 15.5 on the coarse grid and at 18 on the finer one, while the light in r < 2 loses 16% and 4% of its rotation between t = 6 and 16. So the grid
itself removes rotation, and may cause that collapse. A full plan is in
`studies/rotating-light-collapse/docs/plan.md`. (I first wrote that the software can't refine the grid for light. That was too strong: the refinement copies the
light's fields too, and a test pulse ran through three levels on the processor. What is missing is listed in the plan, section 4.)

## Does the method test the question?
- **Sound:** pulses without emitters avoid a source that breaks conservation; the linear partner and reference run remove shared
  errors; S_V separates geometry from constraint error; the outer boundary absorbs. These checks stopped a false positive.
- **What it can miss:** everything of first order is subtracted by definition, so 2.2 could never show up in ν. Storage is measured only
  inside r ≤ 2, not at the ring. No run reaches collapse, the one regime where the answer changes.
- **What it can manufacture:** S and S_K contain constraint errors and did fake a growth. S_V depends on the time slicing, so
  its size is not an invariant. "Nothing remains" doesn't depend on either.

## Are the study's conclusions supported?
| Conclusion | Supported? |
|---|---|
| H3, accumulation, refuted for the protocols tested | yes, and for weak pumps in general (theorem); at ε ≈ 0.27 only for the centre, until those runs are finished |
| The turn-by-turn growth is numerical | yes (2.3) |
| H4, no threshold up to ε = 0.27 | yes, but collapse lies just above, so "no threshold" holds only below it |
| H2, rotation, confirmed in sign | not as measured (2.1) |

## The next step
1. **Cheap, and it gives the study a positive result** (done since, apart from a finer grid: see 2.2): record the net angle of a gyroscope at the centre in the linear code with
   constraint-solved data, which contains each pulse's own field. Prediction to write down first: it is positive, proportional to ε, equal for
   every turn when all turns are equally focused, and it stays after the light has left.
2. **Decisive for the tornado** (first runs done, see 2.6; the proper study is planned): go through the collapse threshold. Fire the emitters together instead of in turn (b = 1, R = 3) at
   ε = 0.3, 0.4, 0.5 and 0.7, with a horizon search. Below threshold everything leaves. Above it a spinning hole stays, and a second
   burst should raise its spin. That would be the only lasting "tornado" general relativity allows, with the horizon in the place of the
   laser's mirrors.
3. **Stop the weak-field queue** (decided by the owner on 16 Dec; the list is at the top of this file). More turns, rates or boxes at small ε can't change the
   verdict.

## Not done for item 2
- The gyroscope formula and the collapse estimate have been tested since (2.2, 2.6), by small programs of my own; nobody else has checked those.
- I read the abstracts of the cited papers, not the proofs.
- The plan's code sections and the Phase C comparison were not re-examined.

# Item 3: claims against evidence

Website as of 16 Dec, 14:32 (`379a01a`). The merger numbers come from the runs' own HDF5 files on iconia, copied and read with the
project's reader.

## Study 4, the neutron-star merger

### 3.1 `claim`: the fine run has not formed a black hole
- **Where:** `CHANGELOG.md`, 0.9.0: "runs through the merger and the black hole's formation at three resolutions". The study's README
  opens with the same claim and then says the fine run had not collapsed.
- **Evidence [computed]:** the fine run's horizon search finds nothing up to its last search at t = 3528; its data end at t = 3534.
- **Fix:** "at two resolutions; the fine run was stopped at t = 3534, before any collapse".

### 3.2 `claim`: the collapse time doesn't converge, and no text says so
| | coarse | medium | fine | published (N = 64) |
|---|---|---|---|---|
| horizon found at t | 4806 | 3424 | later than 3528 | about 3860 |
| in ms | 23.7 | 16.9 | more than 17.4 | about 19 |

The order is medium, fine, coarse, so these runs don't yet give a collapse time, and the three were made by different builds. It may be
physics of a star near its limit, where small errors decide: the AthenaK paper (arXiv:2409.10384) finds no order in its collapse times
either and calls them "notoriously sensitive to perturbations". But the published runs of this binary lie within about 2.5 ms of each other
(Cook et al. 2023), ours 6.8 ms apart, and a reader must be told. `results/` is still "to come", so no comparison
with the papers exists yet, although the README speaks of it as covering the phases up to the black hole.

### 3.3 `risk`: the coarse run after the collapse is not usable
The horizon's irreducible mass rises from 2.168 to 2.496 and then falls to 2.048. A horizon's area can't shrink, so this is error. The
constraint violation peaks at 4·10⁻², a few hundred times its level before the collapse. Don't quote a black-hole mass from this run. The rerun with the
newest build (it says 0.9.0, finished 16 Dec 15:30) now reaches t = 5000 but gives the same: 2.168 falling to 2.048, the same peak in the
constraints **[read]**.

### 3.4 `risk`: the rest-mass loss doesn't shrink with resolution
Change to t ≈ 3400 **[computed]**: −1.0·10⁻³ (coarse), −1.0·10⁻³ (medium), −1.4·10⁻³ (fine). It may be matter leaving the grid, or the
uncounted resets of finding 1.9; the outputs can't tell. Separate the two before claiming conservation.

### 3.5 `claim`: the benchmark's files don't say which program made them
All carry `version` 0.7.0 or 0.8.1 and `git_commit` "unknown", though they come from several builds of the 0.9 candidate (the rerun of 16 Dec: 0.9.0,
also "unknown"). The home page
promises "one HDF5 file per run with the code version". See 1.5; the commit is lost when building from a copy without git. **Fix:** pass the commit
in at build time and refuse "unknown" for study runs.

### 3.6 `nit`: the website's page is out of date
The medium run was made on a rented A100, not the RTX 4090. Branching is in 0.9, not "coming in 0.10". The commands still use `nr-run`.
"Evolved to t = 5000" was only a plan when I looked; since 16 Dec 15:30 it is true for the coarse run. The README's table says about 2 hours for the coarse run, the page about 8.

## Verification and features pages

### 3.7 `claim`: a match the repository itself calls partly luck
`features.html`: the binary's strain "matches a catalogue waveform at its peak to 0.3%". `studies/orbiting-binary/results/README.md:88-95`
says the frequency at the peak is 6% low and the agreement of the peak is "partly luck". **Fix:** quote the Ψ₄ mismatch (8.5·10⁻⁴) instead.

### 3.8 `claim`: the BSSN paragraph borrows the Z4c result
`verification.html`: "with BSSN … the waveform converges to the SXS catalogue's (mismatch 8.5·10⁻⁴)". That mismatch is from the Z4c runs.
BSSN was run at two resolutions and only its peak times were compared, which is too few to show convergence.

### 3.9 `claim`: the head-on collision's energy
"9.1·10⁻⁴ M at R = 10 … within the published range", used also for the mass balance (0.9991). The repository's later analysis shows that
R = 10 is too close: 10.7·10⁻⁴ there falls to 5.6–5.9·10⁻⁴ at infinity. With that the balance is 0.9987 against 0.9994. It also calls the
comparison with the published 5.56·10⁻⁴ "a plausibility check, not a validation", because the starts differ; the page lists it as
verification.

### 3.10 `claim`: "a blown-up state is never written"
True for the pump's runner only. The run-file runners save before they check, in 0.8.2 too (`runner.rs:926` before `:1081`, and
`:2011` before `:2095`). See 1.2.

### 3.11 `claim`: "every GPU path equals the CPU code exactly, with zero differing values"
Several GPU tests accept small differences (10⁻¹⁰ to 10⁻¹⁴, e.g. `gpu/src/lib.rs:1989`, `:2376`, `:2479`, `:2932` at v0.8.2), so they would
pass with differing values. This was E4 of the 10 December review. The newest 0.9 tests (covered cells, strong field, zeroed
fluxes: GF16 to GF18) are marked emulated in the commits, and I found no log of them on a card; the GF16 and GF17 logged on 16 December
belong to another branch, which reuses the numbers. Emulation is not enough on its own: on 15 December two out-of-core tests (GR18,
GR19) passed there and failed on the card. **Fix:** assert
equality, and run the 0.9 suite on a card before release. (Done since: on 16 Dec all 52 GPU tests passed on the RTX 4090 with
exactly the code reviewed here, GF16 to GF18 among them and none skipped.)

### 3.12 `nit`
- "The merger comes 10 M later than in the paper" is out of date; Study 3 says about 7 M.
- "307 tests run with `cargo test --release`": the count comes from `--list`, which includes ignored tests (16 at v0.8.2).
- The horizon-mass error "near 4th order": 6.7·10⁻⁴ to 6·10⁻⁵ is order 3.5.

## Checked and sound
- The whole testbed table: every number agrees with the CSV files.
- Study 2's collapse and migration numbers, Study 3's final mass and spin, the 33 tested cards, the three release logs.
- Study 4: the first run's stop at t = 3540, and "a fifth" of the constraint violation (7.2·10⁻⁵ against 3.5·10⁻⁴ at t = 2592).
- Study 1's pages were covered in item 2 (2.1, 2.2, 2.4).

## Not done for item 3
The comparison, releases and roadmap pages, the guide's own numbers, and the stars' oscillation frequencies.

# Item 4: the 0.10 branches before they are merged

`feat/tabulated-eos` (42a6c40), `feat/leakage` (7d0bdd9, contains it), `feat/m1` (74d86b6, contains both) and `feat/grmhd-tables`
(1b2d97c, contains the tables). I checked the processor code's equations term by term. All four start from the candidate of 15 December,
before the collapse fixes of 16 December.

### 4.1 `bug`: the neutron and proton factors of the weak rates use the wrong chemical potential
- **Where:** `solver/src/neutrinos.rs:315-327` on `feat/leakage` (`:319-331` on `feat/m1`), `gpu/src/leakage.cu:96`; so both the leakage and the
  M1 opacities.
- **What:** Y_np = (2Y_e − 1)/(e^{−μ̂/T} − 1) (Ruffert et al. 1996, A13) needs the difference of the nucleons' chemical potentials
  **without** their rest masses. The tables' μ̂ = μ_n − μ_p contains Q = 1.2935 MeV, as the module's own notes say. For the neutrinos'
  degeneracy that is right, here it is not.
- **Evidence [computed]:** for dilute free nucleons Y_np must equal 1 − Y_e. With the code's formula and the branch's own
  `model_composition` the ratio to that is:

  | T (MeV) | Y_e = 0.1 | 0.3 | 0.4 | 0.48 |
  |---|---|---|---|---|
  | 2 | 0.94 | 0.74 | **0.51** | **0.15** |
  | 5 | 0.97 | 0.85 | 0.69 | 0.27 |
  | 10 | 0.99 | 0.92 | 0.80 | 0.41 |

  With μ̂ − Q it is exact everywhere.
- **Effect:** absorption of ν_e on neutrons and emission of ν̄_e are too weak, little in the neutron-rich stars, but up to several times
  in hot matter with Y_e of 0.3 to 0.5, i.e. the disc and the ejecta whose composition the study is after.
- **Why the test misses it:** `neutrinos/tests.rs:108` writes out the same formula. The notes say "equation for equation" as NRPyLeakage; its
  current version defines Q and takes these factors from the nucleon densities (`NRPyLeakage_nucleon_blocking.h`, changed in September and October 2026).
- **Fix:** use μ̂ − Q here only (η_p needs +Q as well), and test against 1 − Y_e in the dilute limit.

### 4.2 `risk`: the magnetic path has none of the collapse safeguards
`mhd/block.rs:200-262` computes its own face fluxes, so the candidate's "a flux that is not finite is zero" (`Valencia::face_flux`) never
sees them; the electric fields at the edges have no such check either. `mhd::to_prim_mhd_t` has its own cold fallback without the
non-finite check, and the branch's recovery has no covered-cell or strong-field reset. A merge can succeed without a conflict and still leave
magnetised collapses as fragile as the fluid was on 15 December. A NaN in the vector potential is worse than one in the fluid, because
nothing ever resets it. **Fix:** put the safeguards in one place both paths call, and repeat the collapse test with a weak field.

### 4.3 `risk`: M1 can skip the neutrino–matter exchange silently
`m1.rs:573-582`: if Newton's method fails with the Minerbo closure and again with χ = 1/3, the cell keeps its explicit state, i.e. no
interaction at all for that step. It is counted together with the harmless fallbacks. In opaque matter that lets radiation stream
through. **Fix:** count it separately, and use the fluid-frame estimate of `initial_guess` instead.

### 4.4 `risk`: a known gap in M1 matters for the planned study
The notes list as open the joint equilibrium of matter and trapped neutrinos (Radice et al. 2022, sec. 3.2.2). Without it temperature and Y_e
are held fixed during a step that can be much longer than the reaction time, so both can overshoot. The study to be reproduced uses
the full scheme, so this should be in before its results are compared.

### 4.5 `nit`
- With a field, τ contains the magnetic energy, so `tau <= 0.0` (`mhd.rs:550`) should be a test against B²/2.
- Test numbers are reused between branches (GF16 to GF18 mean different tests on the candidate, the leakage and the GRMHD branch).

## Checked and sound
- **GRMHD:** conserved variables, fluxes, total stress and its trace, sources, wave speeds, the Palenzuela recovery and its bracket, the signs
  of the HLL electric field, the curl, the gauge equation with its upwinding and damping, the field unit (8.352·10¹⁹ G).
- **M1:** Minerbo closure, thick and thin limits, fluid-frame J and H, number flux and Γ, collisional and metric sources, the
  asymptotic-preserving flux, Kirchhoff's law, the signs of the exchange with the fluid.
- **Leakage:** the other rates, the diffusion-time formula, units, optical-depth sweep, the sources' W and α factors.
- **Tables:** the primitive recovery (energy formula and bracket); temperature taken from the energy, not the pressure.

## Not done for item 4
The GPU copies of these files, moving the vector potential and the radiation between levels, the table reader's units, and any run.

# Item 5: the interface, the architecture and the extensions idea

Asked for by the owner during the review. I used a build of the release candidate (16 Dec, 13:28) in an empty folder, as a newcomer
would. **[ran]** marks what I saw.

## 5A. Is it user friendly?

**The run files are. The program around them is not yet.** What is good: TOML files that read like the physics, unknown keys refused with
the list of allowed ones, every file checked before any run starts, one result file per run that contains its own run file, and a guide
that explains its reasons. An expert who reads the guide will be fine. A newcomer meets these:

### 5.1 `bug`: `roemer check` sets up the whole problem in memory
`roemer/src/cli.rs:239` builds the initial data. For a grid too big for the machine it printed "about 38073 GB" and then aborted with a core
dump **[ran]**. So a file meant for a larger computer can't be checked on a laptop. **Fix:** check geometry and keys only; offer
`check --data` for the rest, and compare the estimate with the free memory first.

### 5.2 `bug`: a hole close to a grid point, with the default lapse, ends in a crash
One puncture of mass 1 at (0.03, 0.02, 0.01), three levels of 33 points, finest spacing 0.125, all other keys left at their defaults: `check`
approves it, and `run` stops with "panicked at refinement_tree.rs:288: puncture at [-12530, …] outside every box". No output file is
written, although the `results` folder is made **[ran]**. It takes both things at once: with `initial_lapse = "pre-collapsed"`, or with the hole half a
cell away from the points, the same file runs to the end **[ran]**. (I first blamed the default lapse alone. That was wrong.) A hole exactly on
a grid point, the likeliest first try, is refused with good advice: "move it by half a cell" **[ran]**. **Fix:** extend that refusal to holes
very close to a point, and end a blown-up run with a plain message and its output, as star runs do.

### 5.3 `bug`: asking for a GPU that isn't there
`check` approves `device = "gpu"` on a machine without a card; `run` panics with a list of twenty library names **[ran]**. **Fix:** "no usable
graphics card found; set device = \"cpu\"", already in `check`.

### 5.4 `risk`: `check` approves values that make no sense
`t_end = -5`, `every = -1`, `dissipation = 50` and a hole of mass 100 in a box of half-width 8 all pass **[ran]**.

### 5.5 `nit`: first contact
- `roemer`, `roemer --help` and `roemer help` all print one line of more than 600 characters. There is no `--version` and no help per command.
- `kind = "puncture"` (a typing error) is answered with "provided by a study's crate, not by the package", after a summary that looks like
  success. It should list the kinds and suggest "punctures".
- A missing `format = 2` is answered with advice about the pumping study.
- `roemer chek x.toml` complains about the file, not about the word.
- Results can only be printed with `cargo run --example h5dump`, which needs the source tree. Someone who installed `roemer` can't look at
  their own results.
- Ctrl-C loses up to 15 minutes, and format-2 files can't change that interval.

**What I would add first:** `roemer new star` (prints a ready run file), `roemer show FILE.h5`, real `--help` and `--version`, and a checkpoint on
Ctrl-C.

## 5B. Is the architecture sound?

**The foundations are. The layer that runs simulations is not, and it should be fixed before 0.10 grows on it.**

Sound: the physics crate knows nothing of GPUs or programs, which are handed in from outside; the program is a thin layer; pointwise
physics is shared between the one-level and the refined fluid; "equal to the last bit" is a strong rule and it finds real errors; testing
the GPU code on a machine without a card is clever.

### 5.6 `risk`: four copies of the run loop
There are four: `Simulation` (`simulation.rs:492`), vacuum runs (`runner.rs:1113`), one-level stars (`runner.rs:2279`) and refined stars
(`refined_fluid.rs:552`), each with its own checkpoint format. Good ideas reach some and not others:

| | `Simulation` | vacuum | star | refined star |
|---|---|---|---|---|
| refuses to save a non-finite state | yes | no | no | no |
| keeps the previous checkpoint | yes | yes | no | no |
| branching | no | no | no | yes |

That is where findings 1.2, 1.3, 1.5, 1.6 and 3.10 come from. The guide teaches `Simulation`, which the program itself never uses; only the
pump does. The interface review lists this as C1, "later". I would do it **first in 0.10**: one loop, one checkpoint format, and the
systems plugged into it. Magnetic fields, M1, boson stars and cosmology will otherwise each add their own branches to these copies.

### 5.7 `risk`: control state lives in places meant for people
- `failure.rs:133-147` finds the failing box by reading "box (l, i)" out of an error message. Change the wording and the snapshot breaks. This is
  the price of 314 functions that return their errors as text (B5 of the interface review).
- `branch_t0` and `horizon_centres` are kept as text attributes of the result file and parsed on resume. The excision radius was forgotten
  there (1.3).
- The identity of a checkpoint is Rust's debug print of the run file (B2).

### 5.8 `risk`: nothing checks the repository automatically
`.github` holds issue templates only. So an ignored test could rot (1.4) and `Cargo.lock` go stale without notice. For a public repository
the basic checks cost nothing: build with `--locked`, tests, clippy, and the long and emulated tests once a week.

### 5.9 `nit`
- Constants are typed twice, in Rust and in the kernels (`1e-6`, `1.2`, `0.2`, `10.0`). Let the host write them into the kernel source.
- `runner.rs`, `z4c_grid.rs` and the GPU crate's `lib.rs` have 2200 to 3100 lines each, and the solver has some 730 public items (B4, B9).

## 5C. The extensions idea

**The principle is right; the door is in the wrong place.** Compiled in, checked by the compiler, never needed by the core: all good, and the
guide explains well why.

### 5.10 `risk`: an extension can't extend a normal run
It can only claim whole run files in a format of its own and bring its own runner. It shares the command line with `roemer`, and not
much else: no refinement, horizons, stars or observers of normal runs. What people will want, "my initial data" or "my observer" in
an ordinary file, isn't possible. The guide says so, but only at the very end ("Not yet", planned for 1.0), after an opening that promises
"new physics, an importer of initial data, observers".

**The evidence is your own work.** In seven feature branches (boson stars, cosmology, M1, GRMHD, leakage, tables, FUKA import) the new code in
the core is 1300 to 5900 lines each. In extensions: **zero**. If the author doesn't use the door, others won't either.

**Suggestion:** turn it round. Let the core keep lists of initial data, observers, matter and equations of state, each with its name, its
keys and a function that builds it. The built-in ones register in the same way, and an extension simply adds entries:

```rust
fn register(&self, r: &mut Registry) {
    r.initial_data("boson-star", KEYS, build);
    r.observer("my-flux", KEYS, build);
}
```

`OBSERVER_KEYS` is already half of such a list. Moving one branch to it, boson stars or the FUKA import, would be an honest test. With that, do it
for 0.10 rather than 1.0, because every branch merged before makes it dearer.

### 5.11 `claim`: user matter in a normal run file
The guide's table (`extensions.md`) offers "a new kind of matter" through the `Matter` trait "from a format-2 run or from code". I found no key
or hook for it in `runfile.rs` or `runner.rs`; only code can use it.

### 5.12 `nit`
If two extensions claim a file, the first wins without a word. Python users have no way to extend anything; initial data are evaluated
only once, so a Python function would be fast enough there.

## The order I would do this in
1. 5.1 to 5.4 before 0.9 (small). 2. One run loop (5.6). 3. The registry (5.10). 4. Then merge the 0.10 branches. Automatic checks (5.8) any day.

# Item 6: the website, the logos, the colours and the Rømer idea

Asked for by the owner during the review. I looked at a local copy in a browser (desktop and phone width) and measured the text.
These are partly matters of taste; I say where something is a fact.

## 6A. Is it logically structured?

**Mostly yes.** Eight main tabs with clear jobs, numbered sub-tabs, "on this page" lists, and redirects that keep old addresses alive. What I
would change:

1. **The roadmap starts with the past.** "Where the software is going" opens with version 0.1, and a visitor scrolls past ten finished
   releases to reach 0.9. Put "in progress" and "planned" first and fold the history away.
2. **Getting started is hidden.** It is sub-tab 2 of Software. On the home page the bright button says "Roemer →"; make it "Get started".
3. **The filter on the Studies page is too big for four studies:** six groups and 18 tags, explained twice, before the first study
   appears. Bring it back when there are a dozen.
4. **Planned studies are out of date (fact):** the table plans five studies for versions 0.6, 0.7 and 0.8, which are all released.
5. "Questions answered with Roemer" stands above four studies of which one is paused and one in progress. "Questions we ask" would be true.

## 6B. Is the language reader friendly?

**For physicists, yes; for the curious visitor, only in places.** The sentences are short on most pages (mean 16 to 20 words), and the honest
tone, with failures named and the AI's share stated, is the site's best feature.

- **Verification is the hard one (fact):** 24 words per sentence on average, and 30% of the sentences have more than 30. It packs procedure, result
  and caveat into one breath. A table per area (test, our result, expected) would do most of it.
- The first card on the home page reads "Z4c, CCZ4 and Z4cc with the standard gauges". Say what it means first ("solves Einstein's
  equations in four standard forms") and give the names after.
- The first paragraph on the home page is 80 words of features. One sentence on what it is and one on why it matters would do.
- About says "we" on one screen and "the author" on the next. Choose one voice.

## 6C. Does it repeat itself?

**Hardly any sentences, but many facts (fact).** Only four sentences occur on several pages, all of them standard lines. But "bit for
bit" or "to the last bit" occurs 75 times on 13 pages, and the list of what the software can do is told four times: home, Software, Features and
Verification.

The cost is not boredom but mistakes: the merger delay was corrected to 7 M in Study 3 and still says 10 M on the Studies and Verification
pages. Most figures already come from data files, so let the repeated results come from there too, and let each page have one job: Home
says why, Features what, Verification how we know.

## 6D. The logos

**Roemer's mark is good: keep it.** An R whose leg is a ray of light, above a bent grid: light and curved spacetime in one picture. It has its
own simple version for small sizes, and that one is clear even at 16 pixels.

**Two things should change:**
1. **The word beside it reads "Romer".** The orange ray is meant as the stroke of the ø, but it is thin and a different colour, so anyone who doesn't
   know Danish reads an o. That is the very spelling decision D17 wants to avoid. On the Software page the visitor then meets three forms
   at once: Rømer, "Romer" and Roemer. Write **Roemer** in the logo, or a true Ø-stroke in the letter's own colour, and explain "Rømer" once.
2. **The company's mark reads "IS".** The N has no right-hand stroke, so it looks like an I with a slash, and this is the first thing on every
   page. Give the N its second stroke, or use the plain name.

Smaller: the light version of Roemer's logo is too pale on white; use the simple mark there. And of 42 logo files 21 are not used by any page,
including the retired NR set. Delete them.

## 6E. The colours

**Sound: keep them.** Dark blue with orange is distinctive, serious, and safe for colour-blind readers. Text contrast is excellent (15 to 1). One
fault (fact): links in the dark page headers are the darker orange, 3.6 to 1 on the blue, where 4.5 is the accepted minimum
(Software and Roadmap). The lighter orange gives 6.2. The two films on the home page begin with nearly black or plain grey pictures; choose a still from
the merger itself, because it is the first picture anyone sees.

On a phone the menu ends in the middle of "Studies" with no sign that more follows, and the company's name disappears.

## 6F. The Rømer idea

**It is a very good name.** Short, sayable, tied to relativity through the speed of light, to careful measurement, and to Copenhagen, where the
work is done. The plaque gives it a place. I would build on it more, with three remarks:

1. **Make the claim exact.** "The first to measure the speed of light" invites a correction from physicists. In 1676 Rømer showed from the
   eclipses of Io that light takes time, and estimated how long it needs to cross the Earth's orbit; he gave a time, about 22 minutes, and
   no speed. Huygens calculated the first number from it in 1678 (Physics Today 57, December 2004, p. 16; Wikipedia, "Rømer's
   determination of the speed of light"). "The first to show that light takes time, by measuring it" is just as good a story, and safe.
2. **Too many names at the door.** A visitor meets Numerical Solution (the company), Roemer (the software), `numerical-relativity` (the crates and
   the Python package) and `nr-run` (the program). Release 0.9 removes the last one. Go all the way: one name in every instruction,
   `cargo install roemer` and `pip install roemer`, with the longer name only where a programmer needs it.
3. **The front door should carry the product's name.** The page title and the header say "Numerical Solution", and the headline doesn't
   mention Roemer. People will search for "Roemer". Try "Roemer: numerical relativity on hardware anyone can buy", with the R beside it and
   the company in the footer.

## If you do only five things
1. Write "Roemer" legibly in the logo. 2. Put Roemer's name and mark at the top of the home page. 3. Start the roadmap with what is coming.
4. Correct the stale facts (10 M, the planned studies, Study 4) and take them from one file. 5. Brighten the links in the dark headers.
