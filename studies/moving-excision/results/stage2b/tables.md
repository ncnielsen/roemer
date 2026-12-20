## Stability (stationary)

| closure | v | n | status | T | E(T/2) | E(T) | ratio | max e_psi out (T/2) | (T) | ratio | uncovered | fill short |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| e1c | 0 | M/12 | stable | 200 | 5.55e-08 | 5.55e-08 | 1.00 | 1.49e-05 | 1.49e-05 | 1.00 | 0 | 0 |
| e1c | 0 | M/16 | stable | 100 | 8.35e-09 | 8.35e-09 | 1.00 | 5.44e-06 | 5.47e-06 | 1.01 | 0 | 0 |
| e1c | 0 | M/24 | stable | 30 | 5.37e-10 | 5.35e-10 | 1.00 | 1.19e-06 | 1.10e-06 | 0.92 | 0 | 0 |
| e1c | 0.3 | M/12 | stable | 200 | 4.60e-08 | 5.82e-08 | 1.27 | 1.64e-05 | 2.09e-05 | 1.27 | 182030 | 0 |
| e1c | 0.3 | M/16 | stable | 200 | 7.35e-09 | 1.01e-08 | 1.37 | 8.99e-06 | 1.03e-05 | 1.14 | 427146 | 0 |
| e1c | 0.3 | M/24 | stable | 30 | 6.87e-10 | 1.33e-09 | 1.93 | 2.63e-06 | 2.95e-06 | 1.12 | 209463 | 0 |
| e4 | 0 | M/12 | **stopped: error above 1e3 or not finite at t = 4.00, wall 63.6 s** (E = 2.21e+15) | | | | | | | | | |
| e4 | 0 | M/16 | **stopped: error above 1e3 or not finite at t = 3.00, wall 133.4 s** (E = 4.79e+14) | | | | | | | | | |
| e4 | 0 | M/24 | **stopped: error above 1e3 or not finite at t = 2.00, wall 454.8 s** (E = 6.30e+11) | | | | | | | | | |
| e4 | 0.3 | M/12 | **stopped: error above 1e3 or not finite at t = 2.00, wall 46.6 s** (E = 6.04e+11) | | | | | | | | | |
| e4 | 0.3 | M/16 | **stopped: error above 1e3 or not finite at t = 2.00, wall 156.4 s** (E = 2.47e+19) | | | | | | | | | |
| e4 | 0.3 | M/24 | **stopped: error above 1e3 or not finite at t = 1.00, wall 389.5 s** (E = 1.54e+09) | | | | | | | | | |

## Stability (shell)

| closure | v | n | status | T | E(T/2) | E(T) | ratio | max e_psi out (T/2) | (T) | ratio | uncovered | fill short |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| e1c | 0 | M/12 | stable | 50 | 1.85e-01 | 1.45e-02 | 0.08 | 4.96e-02 | 1.32e-02 | 0.27 | 0 | 0 |
| e1c | 0 | M/16 | stable | 50 | 1.85e-01 | 1.46e-02 | 0.08 | 4.97e-02 | 1.33e-02 | 0.27 | 0 | 0 |
| e1c | 0 | M/24 | not run | | | | | | | | | |
| e1c | 0.3 | M/12 | stable | 50 | 4.15e-01 | 4.08e-02 | 0.10 | 6.19e-02 | 1.54e-02 | 0.25 | 44432 | 0 |
| e1c | 0.3 | M/16 | stable | 50 | 4.16e-01 | 4.08e-02 | 0.10 | 6.22e-02 | 1.54e-02 | 0.25 | 104219 | 0 |
| e1c | 0.3 | M/24 | not run | | | | | | | | | |
| e4 | 0 | M/12 | **stopped: error above 1e3 or not finite at t = 3.00, wall 44.8 s** (E = 1.35e+09) | | | | | | | | | |
| e4 | 0 | M/16 | **stopped: error above 1e3 or not finite at t = 3.00, wall 151.1 s** (E = 1.94e+14) | | | | | | | | | |
| e4 | 0 | M/24 | not run | | | | | | | | | |
| e4 | 0.3 | M/12 | **stopped: error above 1e3 or not finite at t = 2.00, wall 51.7 s** (E = 2.76e+12) | | | | | | | | | |
| e4 | 0.3 | M/16 | **stopped: error above 1e3 or not finite at t = 2.00, wall 144.6 s** (E = 4.97e+19) | | | | | | | | | |
| e4 | 0.3 | M/24 | not run | | | | | | | | | |

## Error against the exact field outside 2.5M (L2), stationary field, and its order

| closure | v | t | M/12 | M/16 | M/24 | p (12-16) | p (16-24) | p (LSQ) |
|---|---|---|---|---|---|---|---|---|
| e1c | 0 | 25 | 5.82e-07 | 8.24e-08 | 3.78e-08 | 6.80 | 1.92 | 3.81 |
| e1c | 0 | 30 | 9.34e-07 | 1.97e-07 | 1.15e-08 | 5.42 | 7.01 | 6.39 |
| e1c | 0 | 50 | 5.47e-07 | 1.11e-07 | – | 5.56 | – | – |
| e1c | 0 | 100 | 5.51e-07 | 1.11e-07 | – | 5.56 | – | – |
| e1c | 0.3 | 25 | 9.38e-07 | 2.52e-07 | 5.02e-08 | 4.56 | 3.98 | 4.21 |
| e1c | 0.3 | 30 | 9.48e-07 | 3.54e-07 | 6.05e-08 | 3.43 | 4.36 | 4.00 |
| e1c | 0.3 | 50 | 7.30e-07 | 3.01e-07 | – | 3.08 | – | – |
| e1c | 0.3 | 100 | 1.02e-06 | 2.58e-07 | – | 4.80 | – | – |
| e1c | 0.3 | 200 | 8.34e-07 | 2.53e-07 | – | 4.15 | – | – |

## Energy-like norm of the error outside the horizon, sqrt(E), stationary field, and its order

| closure | v | t | M/12 | M/16 | M/24 | p (12-16) | p (16-24) | p (LSQ) |
|---|---|---|---|---|---|---|---|---|
| e1c | 0 | 25 | 2.40e-04 | 9.20e-05 | 2.31e-05 | 3.34 | 3.41 | 3.38 |
| e1c | 0 | 30 | 2.38e-04 | 9.19e-05 | 2.31e-05 | 3.31 | 3.40 | 3.37 |
| e1c | 0 | 50 | 2.36e-04 | 9.14e-05 | – | 3.29 | – | – |
| e1c | 0 | 100 | 2.35e-04 | 9.14e-05 | – | 3.29 | – | – |
| e1c | 0.3 | 25 | 2.33e-04 | 9.60e-05 | 3.01e-05 | 3.08 | 2.86 | 2.94 |
| e1c | 0.3 | 30 | 2.40e-04 | 9.99e-05 | 3.64e-05 | 3.04 | 2.49 | 2.70 |
| e1c | 0.3 | 50 | 2.26e-04 | 9.14e-05 | – | 3.14 | – | – |
| e1c | 0.3 | 100 | 2.14e-04 | 8.57e-05 | – | 3.19 | – | – |
| e1c | 0.3 | 200 | 2.41e-04 | 1.00e-04 | – | 3.05 | – | – |

## Three-grid self-convergence of the shell runs on the shared points (psi, outside 2.5M and the sponge)

| closure | v | t | \|u12 - u16\| | \|u16 - u24\| | p |
|---|---|---|---|---|---|
