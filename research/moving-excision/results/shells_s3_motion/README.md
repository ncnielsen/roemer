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
