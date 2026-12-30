# Where the two codes part at r = 30: plan, before any run

30 December 2026 (decisions D109 and D121). It follows [the first comparison](README.md): from the sphere at r = 50 our waveform at infinity and SpECTRE's agree, from r = 30 they do not. The program parts it needs are not all built (section 7).

**1. Question.** At which step of the work, at what time and in which mode do the two codes *first* differ at r = 30? This plan measures that and names no cause.

**2. The other code.** As before: SpECTRE, release v2026.11.17, MIT licence, `PreprocessCceWorldtube` and `CharacteristicExtract` as shipped ready-built.

**3. The common problem.** The recorded sphere r = 30 of the binary R1 (M/32), the same file as before; and r = 50 as the control. The first hypersurface is "inverse cubic" in both.

**4. Every difference that remains.** Now with *equal settings*: angular modes to 24, filter at 22, 15 radial points, step 0.1. In the first comparison ours had 24, 12 and 0.2 and theirs 20, 15 and an adaptive step.

| | Ours | Theirs | What it can do |
|---|---|---|---|
| time derivatives of the record | derivative of an 8-point polynomial | central differences of eighth order by our converter, then its own interpolation | shows at stage 1 |
| stepper | Runge–Kutta of order 4 | Adams–Bashforth of order 3, fixed step | the finer step shows it |

**5. What has been seen.** Everything in the [README](README.md) and [when.txt](results/when.txt): at r = 30 the news agree to 10⁻³ until t ≈ 118 to 151; theirs differs from its own finer run by 8·10⁻² of the news, ours from its own by 2·10⁻³. No field between the sphere and infinity has been looked at in either code.

**6. The gate: r = 50 first.** There the results agree, so every stage should. If `where.py` finds a stage at r = 50 where the codes differ by more than 10⁻³ although the end agrees, then a convention differs (a sign, a frame, a factor). It is settled from the two documentations and written down here *before* r = 30 is looked at.

**7. The runs** (`tools/r30_run.sh`). Four in each code at each sphere: the base, and one setting made finer at a time: angular (28, filter 26), radial (20 points), step (0.05).

*Must be built first, in our program:* an option `roemer cce --stages FILE` that writes, every 2M, the fields J, β, Q, U, W, H on every radial point, the inertial time, and every 0.5M the values on the sphere; the layout is at the top of `tools/where.py`. It only writes what the program has already. It must be written by someone who is not in the [register of readers](../CLEAN_ROOM.md) for the extraction. SpECTRE writes the same by a setting (`ObserveFields`).

**8. What is compared** (`tools/where.py`, tested by `test_where.py` on made-up files with a known difference put in). Five stages, modes to l = 8:

| Stage | Compared |
|---|---|
| 1 boundary | β, R, ∂ᵤR, W, J, ∂ᵣJ, H, Q, U on the sphere |
| 2 first hypersurface | J at the start |
| 3 fields | J, β, Q, U, W, H at every radius and time |
| 4 at infinity, grid time | the same at the outermost point; the inertial time |
| 5 at infinity, inertial time | news and strain, as written |

A difference is the largest over modes and radii, divided by the largest value of ours at any time. *Two codes part* in a stage when it exceeds **10⁻³** (the first plan's criterion) **and** three times what either code has differed from its own finer runs up to that time. **The answer** is the earliest stage among those that part within 2M of the first one, with its time and l.
The same is printed for each code against itself.
- *No parting beyond their own errors:* the answer is "not resolved", and the lines of each code against itself say which code moves, at which stage, from when, and which of the three settings moves it. That is an answer to the question too.

*What comes after,* in a plan of its own: at stage 1, the values on the sphere are exchanged between the codes; at any other stage, both codes get the same values on the sphere and the one term or step is isolated on a small exact problem.
*Not concluded:* why they part, or which of the two is right. The exact wave of the [Robinson–Trautman comparison](../robinson-trautman/PLAN.md) can say that, not this.
**The row stays failed whatever comes out:** its criteria are those of the first plan.

**9. Stopping rules, time, prediction.** The gate. Six hours a run at most. No number of section 8 moves after the first run.
*Time and memory:* 8 runs a sphere, 16 in all, of 3200 or 6400 steps each. **About 10 core-hours in all, below 4 GB, and about 5 GB of disk.** A guess, from the 3 core-hours that were estimated for the first comparison's ten runs; no measured time was written down there. Machine: the one that holds the records and the release's folder.
*Prediction:* not resolved, because theirs moves against itself first (55 %); they part in stage 3 (30 %); in stage 1 or 2 (10 %); only in 4 or 5 (5 %).
