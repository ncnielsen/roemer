# Stage S3, second part: one moving black hole with Einstein's equations on shell and box

Plan, criteria, stopping rules, predictions: [`docs/plan_shells_s3_motion.md`](../../docs/plan_shells_s3_motion.md). Code: `src/exact.rs` (the exact holes), `src/gh_shell.rs`, `src/gh_motion.rs`, runner
`examples/shells_gh_motion.rs`. Judge: `tools/shell_s3_motion_judge.py`. Start script: `run_motion.sh`.

**No judged run has been started.** They wait for the Author's decision on W2 (note 1 of the plan).

## Trials, announced before they run (1 January 2027)

The following runs on the laptop (2 threads, at most about 10 minutes each) are **trials**: they only show that the program runs, how long it takes, and whether the one-dimensional model's
warning about W1 is right. Nothing is judged by them, no number of the plan is changed after them, and their files are not kept among the judged runs.

| Trial | Variant, speed, grid, end |
|---|---|
| F2, shell alone | W1, 0.5, M/12, 10M (expected to blow up within 5M); W2, 0.5, M/12, 15M; W1, 0.1, M/12, 10M |
| F4, the harmonic hole | W2, 0.1, M/8, 6M |
| F5, shell and box | W2, 0.5, M/12, 1M; W2, 0.3, M/8, 5M |
| controls and the long box | F3b at 0.5, M/12, 5M; F3a at 0.5, M/12, 10M; F3c at 0.3, M/8, 5M; F6 at 0.3, M/8, 2M |

## Tests F0 and F1 (1 January 2027)

| Test | Result |
|---|---|
| F0, one dimension | **W1, the shift term, is missed**: at speed 0.5 growth of up to 1.06 per step behind the hole. W2, the variable P, has none (at most 0.99997). Note 1 of the plan |
| F1a, formulas | agree with the solver's data to 10⁻⁹; Γ_a = 0 for the harmonic hole |
| F1b, speed 0 | every bit equal: with the work of the motion and without it (M/8, 6 steps, both variants); the new program against the one that ran E6 (M/8, shell and box, W1 to 3M and W2 to 1M; M/12, shell alone with a kick, to 2M), every printed digit |
| F1c, right-hand side on the exact moving solution, M/12, 16, 20 | criteria met (table) |
| F1d, released points | equal to the shell's value at the new time, bit for bit (723 points, both holes) |
| F1e, resume | every bit equal; also a run killed from outside and started again with the same command gives the same file |

Order of the root mean square, M/12 to M/20 (criterion 3.5; beside ghosts 3.0):

| W2 | shell | box | box, within three cells of a ghost |
|---|---|---|---|
| Kerr–Schild, spin 0.7, v = 0.5 | 3.96 | 3.99 | 3.72 |
| Kerr–Schild, spin 0.7, v = 0.1 | 3.95 | 3.99 | 3.74 |
| harmonic, v = 0.1 | 3.98 | 4.07 | 3.70 |
| harmonic, v = 0.5 | 4.00 | 4.04 | 3.69 |

## What the trials showed. Nothing is judged by them

| Trial | End | Seen |
|---|---|---|
| F2, W1, 0.5, M/12 | **broke off at 4.7M** | as the model in one dimension predicted (within 5M); the error grows from the inner edge, the constraint by 1.04 per step |
| F2, W2, 0.5, M/12 | 15.1M | smooth; metric error 1.56×10⁻⁴ and falling slowly, constraint 2.18×10⁻⁴ and level since 10M |
| F2, W1, 0.1, M/12 | 10.4M | smooth; 1.2×10⁻⁴ |
| F4, harmonic, W2, 0.1, M/8 | 6.4M | runs; 928 points released; place within 8×10⁻⁵M; mass 0.47 % too large and still rising slowly; ring's metric error 3.1×10⁻⁴, rising |
| F5, W2, 0.5, M/12 | 1.0M | runs; 4.2×10⁻⁶ |
| F5, W2, 0.3, M/8 | 5.3M | runs; 7.1×10⁻⁵, rising; mass right to 0.011 % |
| F6, the long box, 0.3, M/8 | 2.1M | same errors as with the moving window to five digits |
| F3a, advection 1 % slow, 0.5, M/12 | 10.4M | metric error 1.7×10⁻², 100 times that without the fault |
| F3b, signals enter, 0.5, M/12 | 5.2M | error and kick grow |
| F3c, late release, 0.3, M/8 | 5.3M | constraint 3.3×10⁻³, 19 times that without the fault |

**Time.** On the laptop (M/8, two threads, one after the other) a moving hole with W2 takes about 15 % longer per M than E6 did with W1. So the plan's estimate stands: about 65 to 70 hours on 32 threads, and 3.5 for W2 at rest.

**What may go wrong.** The trials are much too short to show slow growth. On M/8 the harmonic hole's mass and error were still rising at 6M; point 4 of its criteria (at most 3 times the error of 15–25M) is the likeliest to be missed. W2 has never run for 100M, not even at rest: that run comes first.

## The film (an illustration, not judged; note 3 of the plan)

`examples/shells_gh_film.rs` makes F5's run at speed 0.5 on M/12 once more and writes 201 slices, 28 MB in one file; the same command goes on after an interruption. `tools/film_shells_s3_motion.py` draws them.
Tried on M/8 at 0.3 to 2.3M, killed and resumed twice. From the repository's root:

```
RAYON_NUM_THREADS=16 CUDA_VISIBLE_DEVICES= nice -n 19 cargo run --release -p moving-excision --example shells_gh_film -- 0.5 12 100 film
python3 research/moving-excision/tools/film_shells_s3_motion.py film/film_v0.5_n12.f32 film/moving_hole
```

## Judged so far, 2 January 2027, 01:36
Program of commit 06960da0, variant W2 at every speed (D175). All tables are in `runs/`, the judge's words in [`judged_until_0135.txt`](judged_until_0135.txt).

**F4, the harmonic hole at 0.1 of the speed of light to 50M: all five criteria are met, on all three grids.** They are the criteria of the failed check of Roemer, unchanged.

| Cells per M | Mass off by (1 % allowed) | Place off by (0.1M allowed) | Error 40–50M over 15–25M, constraint and metric (3 allowed) | Metric error, 40–50M |
|---|---|---|---|---|
| 12 | 0.045 % | 1.5·10⁻⁴M | 0.75, 0.69 | 2.7·10⁻⁴ |
| 16 | 0.030 % | 1.1·10⁻⁴M | 1.03, 1.54 | 2.1·10⁻⁴ |
| 24 | 0.004 % | 1.5·10⁻⁵M | 0.88, 1.19 | 2.7·10⁻⁵ |

The fifth: from 12 to 24 cells per M the late metric error falls **10.1 times**, where at least 4 is asked. It falls unevenly, as at rest: 1.3 times from 12 to 16 and 7.5 times from 16 to 24.
This is the method's result in the research crate. Roemer itself still cuts only holes at rest, so its check stays failed.

**F2, controls a to c, F5 on 12 and 16 cells per M, and the kick:** met, or failing as they must. **F5 on 24 cells per M and the long box (F6) are running;** C1 is not judged before them.
**Order of the last runs, changed at 01:35 on 2 January before any of them had a result:** 0.5 first, then 0.1 and 0.3, because C1 is decided by 0.5 and the rented machine ends at 21:00 (`run_motion_b.sh` there; nothing else differs). Half an hour of the run at 0.1 was given up for it.

## Judged 2 January 2027, 16:32: speed 0.1 on 24 cells per M
[`judged_0201_1632.txt`](judged_0201_1632.txt). **At 0.1 of the speed of light F5 meets its criteria on all three grids, to 100M.**

| Cells per M | Metric error | Largest constraint over 50–100M, over its value at 50M |
|---|---|---|
| 12 | 7.2·10⁻⁵ | 1.03 |
| 16 | 2.2·10⁻⁵ | 1.02 |
| 24 | 4.4·10⁻⁶ | 1.04 |

The metric error falls with order 4.0 (at least 3 asked). **At 0.5 on 24 cells per M the constraint grows to 4.1 times its value at 50M, so C1 stays missed.** Speed 0.3 on 24 cells per M is running.
