#!/usr/bin/env python3
"""Check 7 of PLAN.md: python3 short_runs.py FOLDER, the folder in which short_runs.sh ran."""
import os
import sys

import numpy as np

print("The star at rest, one octant, half-width 12, to t = 50. The change of the central density: its mean over t = 25 to 50 and its value at 50; the speed at r < 6.5: largest, root mean square, mean of t = 25, 30 ... 50")
for mode in ("cowling", "coupled"):
    for h in ("0.5", "0.25"):
        print(f"\n{'fixed' if mode == 'cowling' else 'evolving'} spacetime, h = {h}")
        for rec, face, k in (("mc", "mean", "0"), ("mc", "four_point", "0"), ("mc", "mean", "100"), ("mc", "four_point", "100"), ("wenoz", "mean", "0"), ("wenoz", "four_point", "0")):
            f = f"{sys.argv[1]}/{mode}_{h}_{rec}_{face}_{k}"
            if not os.path.exists(f + ".done"):
                continue
            t = np.loadtxt(f + ".txt")
            c = t[:, 1] / t[0, 1] - 1
            m = round(12 / float(h))
            s = np.fromfile(f + ".snap", "<f8").reshape(-1, 1 + 8 * m**3)
            x = (np.arange(m) + 0.5) * float(h)
            r = np.sqrt(sum(a**2 for a in np.meshgrid(x, x, x, indexing="ij"))).ravel()
            v = [np.sqrt((q[1:].reshape(-1, 8)[r < 6.5, 2:5] ** 2).sum(1)) for q in s if q[0] >= 25]
            mass = t[-1, 7] / t[0, 7] - 1
            print(f"  {rec:6}{face:11} cold_k {k:>4}   rho_c {c[t[:, 0] >= 25].mean():+.3e} {c[-1]:+.3e}   speed {np.mean([q.max() for q in v]):.3e} {np.mean([np.sqrt((q**2).mean()) for q in v]):.3e}   rest mass {mass:+.1e}")
