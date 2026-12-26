"""../FIRST_STEP.md: gt_xx minus the exact slice at the points 20 to 32 of every box, unsmoothed, in one output file of a run of first-step.toml.
From verification/stationary-trumpet:  python3 -I search/first_step_ends.py FOLDER/first-step_fields/000001.h5"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import h5py
import numpy as np
from judge import exact_metric, exact_slice

HOLE = 0.046875
print("      h " + "".join(f"{p:8d}" for p in range(20, 33)))
with h5py.File(sys.argv[1], "r") as f:
    for g in sorted((f[k] for k in f if k.startswith("level")), key=lambda g: g.attrs["spacing"]):
        h, a = float(g.attrs["spacing"]), g["gt_xx"][0]
        n = a.shape[-1]
        x = g.attrs["origin_xyz"][0] + h * np.arange(n)
        r = np.sqrt((x - HOLE) ** 2 + 2 * HOLE**2)
        e = 1e6 * (a[n // 2] - exact_metric(np.array(exact_slice.exact(r)["q"]), (x - HOLE) / r))
        print(f"{h:7.4f} " + "".join(f"{v:8.2f}" for v in e[n // 2 + 20 :]))
