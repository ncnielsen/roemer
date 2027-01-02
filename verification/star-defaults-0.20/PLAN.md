# Two settings as the default for stars in 0.20: four tests (decision D180)

Written 1 January 2027, 23:50, before any of these runs. Nothing below has been run with the candidate. To try the two shock studies, the defaults were run at 100 and 200 cells, after the criteria had been written. No criterion is changed after its run.

## 1. In short

- **The question.** May `[fluid] reconstruction = "wenoz"` together with `[fluid.atmosphere] rho_atm = 1e-13`, `threshold = 1.0` replace today's `"mc"`, `1e-10` and `100`? (Today's values: `docs/guide/src/run-file-keys.md`, `fluids.md`. `rho_atm` has no default today, it is required; 1e-10 is what the guide's first star and nearly every run file say.)
- **Four tests**, each the candidate against the defaults in the same run file: a merger, a collapse to a black hole, shocks, a magnetised star at rest. All four must pass.
- **Cost:** 1 to 2.5 hours of an RTX 4090 for the cheap stage, 13 to 15 hours for everything. No run needs more than 11 GB, so an RTX 5080 (16 GB) can take each, 1.3 to 1.5 times slower.
- **A difficulty found while planning.** With the two settings alone the merger will most likely stop (section 2). So two forms are run, and **one question goes to the Author** (section 12).

## 2. The candidate, and its two forms

A failed recovery of a cell is mended in two ways, below two densities: under `reset_below` the cell is reset or corrected, under `cold_below` it gets a cold pressure. Above `cold_below` the run stops. Without keys of their own these are 10⁴ and 10⁶ times `rho_atm`. So a thinner atmosphere moves both down a thousandfold, which nobody asked for:

| Form | `rho_atm` | `threshold` | `reset_below` | `cold_below` |
|---|---|---|---|---|
| `default` | 1e-10 | 100 | 1e-6 (follows) | 1e-4 (follows) |
| `bare`: the words of D180 | 1e-13 | 1 | 1e-9 (follows) | **1e-7** (follows) |
| `kept` | 1e-13 | 1 | 1e-6 (written) | 1e-4 (written) |

- The guide already says: "with `rho_atm` below 1e-10, set `reset_below = 1e-6` and `cold_below = 1e-4` too" (`neutron-star-matter.md`, Atmosphere). `kept` follows it. These are today's effective values, and nothing was tuned.
- **Why `bare` will probably stop in the merger.** In the stored run S48 (`../neutron-star-merger/plan_0.19.md`) (read at commit eb99d8b5; the file is not on this branch) the cold recovery acted 46 078 times, from t = 96 on, in cells with D between 1e-6 and 1e-4. All of them lie above the 1e-7 of `bare`. That run had HLLC and the positivity limiter, which make such cells rarer.
- **Both forms are judged by the same criteria. Only `bare` is D180 as it was decided.** If `bare` misses and `kept` passes, D180 as worded is missed, and the Author decides about `kept`.
- All else is the default in all forms: HLLE, no positivity limiter, `pressure_floor` 1e-16. At `rho_atm` 1e-13 the atmosphere's own pressure is 1e-19, below that floor, so a cell just above the atmosphere may be reset where it could have been recovered. The guide advises the atmosphere's own pressure (1e-19 here) for that reason; D180 does not name this key, so it is watched, not changed.

## 3. What is already known (D163)

| | Known before this plan | From |
|---|---|---|
| Star at rest, one level, 0.375, 4.9 ms, no field | late change of the central density +0.59 % with the candidate (and another outer edge and dissipation 0.5), −3.14 % with the defaults; 3.0 % and 0.77 % are allowed | D180 and the task for this plan. The study itself was not opened |
| The same, rest mass | `wenoz` with the default atmosphere loses 1.1 %, with the thin one 1.1·10⁻⁷ | the same |
| Star at rest, two levels, 0.375, t = 50 | central density −2.0 % with `mc`, −1.8 % with `wenoz` + HLLC + limiter, both at 1e-10; rest mass −1.0 and −5.2·10⁻⁴ | `../star-balance/fourth-order-metric/0.16/results/` |
| Collapse, 0.25, defaults but for `failed_recovery` | horizon at t = 55, mass +0.6 % at t = 61 to 62; rest mass changed by 1.1·10⁻⁵ | `../unstable-star-collapse/results/`, `../soft-checks/` |
| Merger, `wenoz`, HLLC, limiter, 1e-16, threshold 100 | 8.189 ms at 0.5, 8.004 at 0.375; rest mass −3·10⁻⁶ | `../neutron-star-merger/plan_0.19.md`; the last read with this judge |
| Shocks | "MC can even be a little better than WENO-Z or MP5 next to two colliding shocks"; rate of the error with two shocks 0.51 with `wenoz` + HLLC, 0.71 with `mc` | `fluids.md`; `solver/src/hydro/fluid_scheme/tests/rates.rs` |

**Never run here:** the candidate in a collapse, a merger, a magnetised star, or a shock tube with HLLE; and the defaults in this merger. The limits below are from papers, exact solutions or older checks of the project. Where the limit is a margin of ours, the quantity has not been seen for the candidate.

**"No worse" needs a margin**, because two runs never agree exactly. Each margin is an uncertainty known beforehand. If the run with the defaults stops, nothing counts as worse.

## 4. Test 1: the merger of two neutron stars

LORENE's binary G2_I14vs14_D4R33_45km on the grids S48 (0.5 on the stars) and S64 (0.375) of `../neutron-star-merger/plan_0.19.md`, to t = 2808. **No stored run has the defaults,** so both sides run. The stored S48 and S64 stand beside them as a third set.

| | Criterion | Reason |
|---|---|---|
| a | both runs reach the end | |
| b | S64: merger time within **0.545 ms** of 7.83 ms | the published GR-Athena++ run at the same spacing (7.285 ms) is that far off (Cook et al. 2023, arXiv:2311.04989, Fig. 19). 7.83 is the reference of plan_0.19 |
| c | S64: peak amplitude **0.221 to 0.236** | the same figure, three codes |
| d | S64: the time moves by at most **0.05 ms** between records that end at 2600, 2700, 2800 | plan_0.19, section 3 |
| e | S64: rest mass changes by at most **6.1·10⁻⁴** by t = 1600 | what the start data itself misses on this grid (`../neutron-star-merger/miss/README.md`) |
| f | the error of the time is smaller on S64 than on S48, or at most 0.10 ms on both | convergence; plan_0.19 |
| g | no worse, both grids: error of the time at most the defaults' + **0.05 ms**, for each reference 7.78, 7.83, 7.88 | 0.05 is the movement allowed in d |
| h | no worse, S64: error of the frequency against 1340 Hz at most the defaults' + **20 Hz** | the published spread between schemes (`../soft-checks/plan_marks.md`, 7b) |
| i | no worse, both grids: change of the rest mass at most the defaults' + **6·10⁻⁵** | a tenth of e |
| j | no worse, both grids: mean Hamiltonian constraint, t = 48 to 1600, at most **1.05** times the defaults' | the project's "within 5 % is a tie" (`../star-balance/fourth-order-metric/PLAN_0.18.md`) |

- Rest mass is divided by the two stars' 3.24663 (S48) and 3.24801 (S64), not by what is on the grid: at 1e-10 the atmosphere alone holds 0.95, at 1e-13 about 0.001.
- **Not asked:** 1340 ± 20 Hz itself. The defaults' scheme class is known to miss it at 0.375, and check 7 stays failed whatever happens here.
- **A miss means:** b, c, f: the candidate is not fit for mergers on coarse grids. g to j: mergers keep settings of their own, or the defaults stay. a: see the forms above.
- **Film:** yes, density and lapse in the orbital plane every 24 (`kind = "fields"`), the two side by side.

## 5. Test 2: the collapse to a black hole

The unstable star (ρ_c = 7.993·10⁻³, pushed inwards by 0.01 r/R) of check 6 in `../soft-checks/`, half-width 12, spacings 0.25 and 0.125, to t = 80. The criteria are that check's (Thierfelder et al. 2011, arXiv:1104.4751, Fig. 8 and Sec. V.B; Font et al. 2002, Fig. 12). Its stored run has `failed_recovery = "atmosphere"`, which is not today's default, so the defaults run again.

| | Criterion | Reason |
|---|---|---|
| a | both runs reach t = 80 with a horizon | |
| b | 0.125: horizon mass within **1.7 %** of 1.4476 at every output once less than 1 % of the rest mass is outside | check 6c. The finer spacing decides, by the rules of that plan |
| c | both spacings: rest mass changes by at most **0.05 %** until the horizon | check 6d |
| d | no worse, 0.125: the largest deviation of b at most the defaults' + **0.5 %** | the published curve varies by that much where it levels off (1.012 to 1.017, Font et al.) |
| e | no worse, both: change of the rest mass at most the defaults' + **5·10⁻⁵** | a tenth of c |
| f | `kept` only, 0.25, with the atmosphere relative to this star (section 9): c, and the horizon mass at most 0.5 % farther off than with `kept` | this star is six times denser than the star at rest, so here the two meanings differ most |

- **At 0.25 the horizon's mass is told, not judged:** it is 3.5 cells in radius when found, and the program warns below 5. At 0.125 it has about 7.
- Told: when the horizon appears, at both spacings. It depends on the push, and the papers' pushes differ. The threshold of the push lies between 0.003 and 0.006 at 0.25, so a smaller error of the scheme may bring the collapse earlier.
- On one level a run writes no budget of its rest mass; only the total is known.
- **A miss means:** b or d: the hole forms from matter that is handled worse, and the defaults stay. c or e: the thin atmosphere does not hold rest mass in a star that moves. f: the relative form needs its own study.
- **Film:** yes, density and lapse every 1.

## 6. Test 3: shocks

Shock tubes with HLLE and Δt = 0.25 Δx at 200, 400 and 800 cells to t = 0.4, in two studies added to the existing tests (`solver/src/hydro/fluid_scheme/tests/star_defaults.rs`, `solver/src/hydro/mhd/tests/star_defaults.rs`). **The repository has no blast wave in two or three dimensions;** the strong shocks are blast wave 2 (pressure ratio 10⁵) and Balsara's test 3 (10⁴).
**This tests the reconstruction only.** Nothing in a tube comes near an atmosphere of 10⁻¹⁰ or 10⁻¹³, and the tubes have no reset. So both forms share this test.

| | Problem | Criterion | Reason |
|---|---|---|---|
| a | blast wave 1, 400 cells | velocity and pressure of the constant state within **0.1 %**, shell density within **5 %**, contact at most **14 cells** | Martí & Müller, arXiv:astro-ph/9906333, Sec. 6.2.1 and Table 7; check 4 |
| b | two shocks, two rarefactions, blast waves 1 and 2, 400 cells | no worse: L1 error of the density against the exact solution at most **1.10** times that of `mc` | the project's test of the limiter takes 10 % as the same error |
| c | the same four | the error falls from 200 to 400 to 800 cells | convergence |
| d | Balsara's tests 1 and 2, 800 cells | at the contact: total pressure within **3 %**, v^x and B^y within **5 %**; density right of it within **5 %** | limits of the existing test of problem 1; exact values from Giacomazzo & Rezzolla 2006, arXiv:gr-qc/0507102 |
| e | Balsara's test 3, 800 cells | no worse: total pressure, v^x and the shell's density at most **1.10** times as far off as with `mc`, or within 5 % | its shell is 9 cells wide, so no scheme is asked to resolve it |
| f | the three with a field | the divergence times the spacing, over the largest field, at most **10⁻¹²** | the existing test |
| g | all seven | none stops | |

- The positivity limiter is run beside it and told.
- **A miss means:** b for the two shocks alone: a known weakness of fifth-order schemes behind colliding shocks, which matters where two stars collide. By the rule it is a miss; its size is told. a, d or g: not fit as a default.
- **Film:** no. A figure of the profiles is enough.

## 7. Test 4: a magnetised star at rest

The star of ρ_c = 1.28·10⁻³ on two levels, half-widths 24 and 12, 0.375 and 0.25 on the star, spacetime evolving, to t = 561 (2.76 ms). The field's largest value is 3·10⁻⁵ (2.5·10¹⁵ G); its pressure is about 3·10⁻⁶ of the star's, so it does no work that counts, and a field that keeps its energy is the right answer. At the field strength of the older check that was not so (`../frontier-bns/results/magnetised_star/README.md`). `outer_boundary = "gradient"` in all runs, because the default makes a false field at the edge.

| | Criterion | Reason |
|---|---|---|
| a | all runs reach the end | |
| b | the loss of magnetic energy, mean over t = 507 ± 51, falls with order at least **1.5** from 0.375 to 0.25 | the check of D68 |
| c | the divergence times the spacing, over the largest field, at most **10⁻¹²** at all times | the scheme's own test |
| d | at most **10⁻⁴** of the magnetic energy outside 1.2 radii at the end | the blind check of D84 |
| e | rest mass changes by at most **0.05 %** | as in test 2 |
| f | the central density changes less at 0.25 than at 0.375 | convergence to the exact answer, a star at rest |
| g | no worse, both spacings: change of the magnetic energy, and largest change of the central density, at most **1.05** times the defaults' | 5 % is a tie (PLAN_0.18, P4) |
| h | no worse, both: change of the rest mass at most the defaults' + **5·10⁻⁵** | a tenth of e |

- **The limits for a star without a field (3.0 % and 0.77 %) are not asked here.** They belong to a star on one level. On boxes the way the metric is carried from points to cells dominates: −2.0 and −1.8 % after only t = 50 (section 3). Both sides would miss them for a reason that is not under test. The late change is told.
- **The positivity limiter.** With a field the limiter is allowed, and the older magnetised runs with `wenoz` had it. The candidate leaves it off. One run at 0.375, `kept` with the limiter, answers whether it is needed. *Rule:* if `kept` passes without it, the default stays off. If `kept` misses a criterion at 0.375 that the run with the limiter meets, the test is missed all the same, and the limiter is proposed to the Author as a third setting, to be judged by a new plan.
- With a field a failed recovery below `reset_below` becomes atmosphere and its rest mass is gone (`"keep_density"` is refused). `kept` can lose matter that way up to 1e-6, `bare` only up to 1e-9; e and h see it.
- **A miss means:** b, c or d: the candidate harms the field. g or h: magnetised stars keep the defaults, and D180 is missed.
- **Film:** no, the star is at rest. The plane every 51 is for criterion d.

## 8. Order, cost and stopping

Times from recorded runs: collapse 277 s at 0.25 with 0.18 (`benchmarks/regression/logs/release_0.18.0.log`); at 0.125 the same times 16 is 1.2 h, and 1.0 h from the 23 432 s of the older run on 193³ points. S48 about 1.25 h and S64 10 252 s (the logs of step 1 of plan_0.19). Magnetised star: 45 s for 53 steps of 4.3 million points without a field (PLAN_0.18, C10) gives 0.1 and 0.45 h; no time with a field is recorded for this grid, so **twice that is taken, an estimate**. Memory: `roemer check`, the same for all forms.

| Stage | Runs | RTX 4090, hours | Largest memory |
|---|---|---|---|
| shocks | 9 commands on a processor | none; about one processor hour in all (49 s measured at 200 cells on a busy laptop, times the square of the cells) | – |
| 1 | collapse 0.25 × 4; magnetised 0.375 × 4; S48 `bare` | 0.3 + 0.8 + (0.05 to 1.25) | 4.1 GB |
| 2 | magnetised 0.25 × 2; S48, the defaults and the form; collapse 0.125 × 2 | 1.8 + 2.5 + 2.4 | 10.6 GB |
| 3 | S64 × 2 | 5.7 | 8.4 GB |
| **All** | | **about 13.5 to 14.7** (the lower if S48 `bare` stops early, or is the form and is not run twice) | |

On an RTX 5080 1.34 times as long by a step on refined levels, 1.47 by a step on one level (`benchmarks/results/gpu_devices/survey_0.17.1_20261229/`). Every run fits its 16 GB.

**Rules**
1. After each stage the judge is read. **Stages 2 and 3 run one form:** `bare` if it has missed nothing so far, else `kept`, and `kept` only if the Author has said yes to section 12.
2. If the form that runs has missed a criterion after a stage, D180 cannot pass in it, and the next stage does not start without the Author's word.
3. Each run is made once. A run that stops with an error is a miss and is not repeated with other settings. Only a failure of the computer allows going on from a saved state (written every 15 minutes); the time in the log then counts the last part only.
4. Two runs that are compared use the same program (commit noted) and the same card.
5. Nothing is tuned. Another value of the atmosphere needs a new plan.

## 9. The atmosphere relative to the star

1e-13 does not mean the same for every star:

| Star | Largest density | 1e-13 of it | 1e-10 × largest density |
|---|---|---|---|
| at rest (test 4) | 1.28·10⁻³ | 7.8·10⁻¹¹ | 1.28·10⁻¹³ |
| the binary (test 1) | 9.55·10⁻⁴ | 1.05·10⁻¹⁰ | 0.96·10⁻¹³ |
| unstable (test 2) | 7.99·10⁻³ | 1.25·10⁻¹¹ | 8.0·10⁻¹³ |

**Proposal for 0.20:** a key `rho_atm_relative`, default **1e-10**, in units of the largest rest-mass density of the start data over all stars. A file gives `rho_atm` or `rho_atm_relative`, not both, and `rho_atm` keeps its meaning. The number is fixed once, at the start, and written in code units into the output and the saved states, so a resumed run does not compute it again. It does not follow the star: a collapse would otherwise raise its own atmosphere.
GR-Athena++ gives its atmosphere the same way, 10⁻¹³ to 10⁻¹⁸ of the largest density (Cook et al. 2023, sec. 3.5).
If `kept` is chosen, the two limits become relative too: 1e-3 and 0.1 of the largest density, which are 1e-6 and 1e-4 for the binary. Test 2f runs the unstable star in just this form. `pressure_floor` should then follow the atmosphere's own pressure, as the guide advises; if the watch of section 11 shows resets that this would avoid, it needs a short test of its own first. For a table the atmosphere must not fall below the table's lowest density, and the program must say so.

## 10. What would break

- **Run files.** A file names the version whose defaults it keeps (`defaults = "0.18"`), so old files change nothing. 97 of the repository's 157 files with `system = "fluid"` name a reconstruction and 60 do not. With `defaults = "0.20"` the 60 would change. Nearly every file writes `rho_atm`, and a file that writes 1e-10 but takes `wenoz` and threshold 1 from the new defaults would mix the two. **So the new `threshold` holds only where the atmosphere is not given,** or `roemer check` warns.
- **Stored regression values.** Those from run files (`solver/tests/golden/`, `benchmarks/regression/reference.toml`) name 0.16 to 0.18 and stay. Those made through the library (`FluidScheme::default()`, `Atmosphere::default()`) stay if the library's defaults stay and only the run file's move; this is proposed, for it leaves every stored value alone. New ones are needed for a file with `defaults = "0.20"`.
- **Refined grids.** `wenoz` needs four layers of ghost cells, `mc` two, so the active part of each box is smaller, and a box must start on a parent cell's edge. Some old grids may be refused with the new defaults. All 60 files go through `roemer check` before the change.
- **Several cards.** A block stores four points of its neighbour in place of three: more memory and more to copy, more so for small blocks. To be measured.
- **Other places that count in `rho_atm`:** the tracers' lowest density, the search for the stars' centres, the limits of the pressure with a field (all 100 × `rho_atm`, whatever the threshold), and the warning of `roemer check` about lost rest mass.
- **Texts:** `fluids.md`, `neutron-star-matter.md`, `run-file-keys.md`, `magnetic-fields.md`, and the changelog under Breaking, with the old values named.

## 11. The watch: told, not judged

The judge prints these for every run from its log and output. A count is not a fault by itself, but each of these is looked at before the default changes:
- rest mass: every path of `fluid_interventions` on refined levels (read from the output);
- failed recoveries that were reset, and ghost cells that fell back to a lower order: more than twice the defaults';
- time per run: more than 1.25 times the defaults' (the limit of PLAN_0.18, C8 and C10);
- memory: `roemer check` gives the same number for all forms on one card, as the boxes keep their size.

## 12. One question for the Author

**May the new default keep `reset_below` and `cold_below` where they are today (form `kept`), if the two settings alone stop the merger?** *Recommended: yes.* The guide asks for it already, and it leaves two values as they are rather than changing them unseen. With a no, `bare` alone is judged, and D180 most likely ends at stage 1.

**Answered, 2 January 2027, while stage 1 was running and before any of its runs was judged: yes** (D181). If `bare` misses a criterion, stages 2 and 3 run `kept`.

## 13. Predictions

The chance of a pass, written before any run.

| Test | `bare` | `kept` | The likeliest miss |
|---|---|---|---|
| 1 merger | 5 % | 65 % | `bare` stops in S48 before t = 200 (85 %). `kept`: 8.0 to 8.3 ms at S48, 7.9 to 8.1 at S64 |
| 2 collapse | 65 % | 75 % | a recovery that fails close to the young hole; horizon 0 to 3 earlier than with the defaults |
| 3 shocks | 45 % | 45 % | b for the two shocks (40 % that it is more than 1.10) |
| 4 magnetised star | 50 % | 60 % | rest mass with `kept`, or the order of the loss. Central density 0.85 to 1.0 times the defaults' change, loss of field less than half |
| all four | 2 % | 20 % | |

The rest mass: a change below 10⁻⁵ in tests 2 and 4 with `bare` (80 %).

## 14. The generalized harmonic formulation (D166)

**Not yet.** Roemer's generalized harmonic system has no fluid, so condition 1 of D166 is not met. It goes on the list for the day it has one. The shocks are in flat space, where the question does not arise.

## 15. How to run and judge

```sh
OUT=~/runs/stardefaults ./run.sh shocks
ROEMER=path/to/roemer OUT=~/runs/stardefaults ./run.sh 1           # then 2 and 3 with the form: ./run.sh 2 kept
python3 tools/judge.py ~/runs/stardefaults
```

- The binary's start values must lie in `../neutron-star-merger/data/` (`bns_g2_45km_n48.values`, `bns_g2_45km_n64.values`, those of step 1 of plan_0.19; a link will do).
- `tools/make_runs.py` writes the run files. `tools/test_judge.py` tries the judge on made-up outputs: a set that passes, and 15 with one fault each, every one of which it must miss for that fault. Both tools need `h5py`.
- The judge was also tried on the stored S48 and S64, whose numbers are known: it gives their 8.189 and 8.004 ms.
- Results go into this folder (small series) and on the website's page of neutron stars, misses included.

**Note, 2 January 2027, 06:00, before stage 1: another card.** Stage 1 runs on a rented RTX 5080 that is free hours before the RTX 4090. Program 5b2b5cd5, built there; the merger's starting data are the same file by checksum. By rule 4 the merger of the default settings, which `bare` would be compared with in stage 2, then runs on the RTX 5080 too. Criteria, runs and order are unchanged.


## 16. Stage 1, read 2 January 2027, 08:29: `bare` is out, `kept` has missed nothing
All in `results/stage1.txt`. Nine runs on an RTX 5080, program 5b2b5cd5.

| | defaults | `bare` | `kept` |
|---|---|---|---|
| collapse at 0.25: change of the rest mass until the horizon | 9.2e-6 | 1.1e-10 | 1.1e-10 |
| magnetised star at 0.375: magnetic energy lost | 44 % | 4.9 % | 4.9 % |
| the same: largest change of the central density | 8.0 % | 6.3 % | 6.3 % |
| the same: change of the rest mass | 5.2e-4 | 1.0e-6 | 1.0e-6 |
| merger S48 | stage 2 | **stops at t = 24** | stage 2 |

- **`bare` misses test 1** as predicted (85 %): the recovery fails in very thin matter beside a star, density 3e-7. By rule 1 and the Author's answer (section 12), stages 2 and 3 run `kept`.
- **The positivity limiter is not needed** in the magnetised star: with it every number is the same to three digits.
- **Cost, told:** at 0.375 the candidate takes 802 s against 450 s of the defaults, the collapse 417 s against 301 s.
- **Stage 2 with `kept`** began at 08:29 on the same card.

## 17. The magnetised star at 0.25, read 2 January 2027, 10:35: `kept` misses criterion b
All in `results/magnetised.txt`. Same card and program. **Test 4 is missed: 15 of its 16 lines are met, the order of the field's loss is not.**

| At 0.25 | defaults | `kept` | asked |
|---|---|---|---|
| magnetic energy lost | 7.2 % | 3.3 % | at most 7.5 % |
| **order of that loss, 0.375 to 0.25** | | **1.00** | **at least 1.5** |
| change of the rest mass | 4.9e-4 | 2.3e-7 | at most 5e-4 |
| largest change of the central density | 3.6 % | 3.5 % | at most 3.8 % |

- The loss is smaller than the defaults' on both grids (4.9 and 3.3 % against 44 and 7.2 %), but it falls more slowly on the finer one than was asked. The defaults' loss falls fast from a far larger value.
- **By section 7 a miss of b means that the candidate harms the field, and D180 is missed in this form.** That the numbers themselves are better than the defaults' does not change the verdict.
- **By rule 2 of section 8** the stage that runs is finished (merger S48, collapse at 0.125) and stage 3 does not start without the Author's word.
- Nothing is said here about the cause of the slow fall.

## 18. The magnetised star on a third grid. Written 2 January 2027, before the runs
**Question (the Author, 2 January: "if the setting is better in all scenarios and worse in none, why does it matter that it doesn't shrink as fast as it should?").** It matters if the defaults overtake on a finer grid. From two grids the defaults' loss falls with order 4.5 and that of `kept` with 1.0. If both went on so, they would meet at a spacing of about 0.20, and at 0.1875 the defaults would lose 2.0 % and `kept` 2.5 %. So this is measured and not argued about. The Author said yes to the two runs.

**Runs:** the star of test 4 at **0.1875**, the defaults and `kept`, nothing else changed (`runs/magnetised_h01875_*.toml`), to t = 561. Both on one RTX 4090, program 5b2b5cd5, one after the other, each once; about 5 hours. The runs at 0.375 and 0.25 were made on an RTX 5080: the two at 0.1875 are compared with each other, and only B crosses the cards.

| | Criterion at 0.1875, all asked | Reason |
|---|---|---|
| **A** | `kept` loses no more magnetic energy than the defaults (size of the loss, mean over t = 507 ± 51), with no margin | the question itself |
| B | `kept` loses less than at 0.25 | its error still falls |
| C | c, d, e, g for the central density, and h of section 7 | nothing else gets worse |

- **Rule.** All met: on the grids tried the new settings are never the worse ones for the magnetised star. That does not undo the miss of section 17, which stays on record. The Author then decides about the default, with the merger and the collapse at hand, and the miss is told wherever the decision is. **A missed:** magnetised stars keep today's defaults. B or C missed: the same, and it is told which.
- **What it cannot show:** grids finer than 0.1875. The orders between all three grids are told, so that one sees where the two would meet.
- **Stopping:** none early; the program stops by itself at a failed recovery, and that is a miss of the run that stopped. If the defaults stop, A is not decided.
- **A second run in the generalized harmonic formulation (D166)?** No: the question is about the gas and its field.
- **Film:** no, the star is at rest.
- **Judge:** `tools/third_grid.py`, tried on made-up outputs before the runs.
- **Prediction:** A met 50 %. B met 85 %.

## 19. The merger at S48 read, 2 January 2027, 12:58: five of six lines met, the constraint missed
[merger_s48.txt](results/merger_s48.txt). The coarse half of test 1, both sides on the rented RTX 5080:

| S48 | Defaults | `kept` | |
|---|---|---|---|
| Merger time (ms); 7.83 in the papers | 5.71 | **8.19** | met: 0.36 off, not 2.12 |
| Change of the rest mass to t = 1600 | 5.4·10⁻³ | **8.6·10⁻⁷** | met |
| H, mean to t = 1600 | 1.163·10⁻⁴ | 1.302·10⁻⁴ | **missed**: 12 % larger, 5 % allowed |
| Frequency (Hz), told; 1340 in the papers | 1136 | 1248 | |
| Peak amplitude, told; 0.221 to 0.236 in the papers | 0.206 | 0.220 | |

- **Test 1 is missed by its coarse half.** The line on H stands as it was written. Told beside it, and no excuse: with the defaults the stars merge at about t = 1160, with `kept` at about 1660, so the mean to 1600 is taken over different parts of the two mergers.
- It is the first time the defaults are seen in this merger: they merge 2.1 ms too early.
- S64 (stage 3) waits for the Author's word, as section 8 says.

## 20. The collapse read on both grids, 2 January 2027, 15:02: passed
[judge_stage2.txt](results/judge_stage2.txt). Test 2 with `kept`: all 11 lines met.

| | Defaults, 0.25 | `kept`, 0.25 | Defaults, 0.125 | `kept`, 0.125 | Limit |
|---|---|---|---|---|---|
| Change of the rest mass until the horizon | 9.2·10⁻⁶ | 1.1·10⁻¹⁰ | 4.7·10⁻⁶ | 1.3·10⁻¹⁰ | 5·10⁻⁴ |
| Horizon mass against the star's, farthest | 0.62 % | 0.66 % | 0.27 % | 0.44 % | 1.7 %, and 0.5 points above the defaults |

- Told beside it: the horizon's mass is a little farther off with `kept` than with the defaults, on both grids, inside the margin that was set before the runs.
- At 0.125 the run took 4509 s with `kept` and 2558 s with the defaults on one RTX 5080, 1.8 times as long.
- **The four tests so far:** shocks passed, collapse passed, the magnetised star missed in one line of 16, the merger missed in one line of six on its coarse grid. By section 7's rule D180 as a whole is missed.

## 21. The magnetised star on the third grid read, 2 January 2027, 16:32: A missed
[third_grid.txt](results/third_grid.txt). Five of six lines met; the one about the question itself is missed.

| Loss of magnetic energy, t = 507 ± 51 | 0.375 | 0.25 | 0.1875 | Order, first and second pair |
|---|---|---|---|---|
| Defaults | 43.9 % | 7.18 % | **0.61 %** | 4.5, 8.6 |
| `kept` | 4.9 % | 3.30 % | **2.56 %** | 1.0, 0.9 |

- **The defaults overtake on the finest grid:** they lose a quarter of what `kept` loses. Section 18 expected 2.0 and 2.5 %; `kept` came where it was expected, the defaults much lower.
- An order of 8.6 is more than the scheme has, so the defaults' 0.61 % may hold a cancellation. That does not change the verdict, and nothing more is concluded from it.
- **By section 18's rule magnetised stars keep today's defaults.**
- Met: the loss of `kept` still falls, the divergence, the energy outside the star, the rest mass (1.3·10⁻⁷ against 4.5·10⁻⁴) and the central density (2.3 % against 2.5 %).
- **The four tests:** shocks and collapse passed, the magnetised star missed (order on two grids, and A on the third), the merger missed in one line of six on its coarse grid. What becomes the default is the Author's decision.

## 22. Stage 3, allowed by the Author, 2 January 2027, 16:33
**The merger at S64 runs, defaults and `kept`, each once.** Criteria, run files and program are those of sections 4 and 8, unchanged; `kept` is the form that runs. By rule 4 both run on an RTX 5080. The defaults start on the rented card of stages 1 and 2. That machine ends at 21:00, before a second run of about 4 hours could finish there, so `kept` waits for another RTX 5080; at 16:37 none could be rented.
