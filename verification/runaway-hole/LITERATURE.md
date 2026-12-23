# What the literature says about dissipation inside the horizon

Looked up on 23 December 2026, after the study's runs; no run is judged by this file.

| Source | What it does or says | Where |
|---|---|---|
| Etienne 2024, arXiv:2404.01137v2 | "Curvature-adjusted" dissipation: the strength is multiplied by the conformal factor, ε(W) = W ε with W = e^(−2φ), which goes to zero at the puncture; ε = 0.99 for the gauge and 0.3 for all other fields. Reason given: the sharp fields inside and around the holes are natural and should not be smoothed. 42 cells per M on the finest level | Eq. 20 and Sec. III.1; the introduction writes the weight as e^(−4φ), so the two places differ |
| the same | after the merger this change is the one that lowers the violation of the momentum constraint most | Secs. V.2, V.3 |
| Etienne et al. 2014, arXiv:1404.6523 | "care must be taken to avoid very strong, mixed-order KO dissipation at the puncture"; found empirically, no mechanism given. Weight e^(−10 φ/0.3) for φ > 0.3 on a part of the lapse's dissipation | Sec. II.B.3, Eqs. 14 to 16 |
| Off-centre runs in spherical coordinates, arXiv:1501.05259 | a hole off the grid's centre drifts slowly towards the origin, because its numerical error is not symmetric about it; the drift converges away. (Read as a search extract only, not in the paper) | – |

**Not found:** a hole at rest that runs away because of dissipation, a number of cells per mass below which it happens, or a reason why the metric's dissipation feeds a velocity. (Three searches and two papers; not a complete search.)

**What it means here.** Others lower the dissipation inside the hole, for accuracy. Our runs give a reason to do so: with 0.5 only outside r = 0.5 the hole rests, with 0.5 only inside it runs away (6.4 cells per mass).
The solver's variable is χ = W², so W = √χ is at hand at every point.

**A candidate repair, not tested:** ε √χ in place of ε, as an option (off by default).
Predictions to be committed with its plan: at 6.4 cells and ε = 0.5 the hole stays within 0.05 to t = 40 (now 1.78); at 5.7 cells and ε = 0.1 it rests or drifts no faster than with 0; at 4 cells it does *not* help, because that hole starts without any dissipation.
