"""../FIRST_STEP.md: the smooth error of gt_xx on the axis after every coarsest step, of runs of first-step.toml.
From verification/stationary-trumpet:  python3 -I search/compare_first_step.py FOLDER_BEFORE FOLDER_AFTER   (each holds first-step_fields)
Read as in compare.py: the finest box that has the point, without the three points next to its faces; short waves averaged out."""
import glob
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import h5py
import numpy as np
from judge import exact_metric, exact_slice

HOLE = 0.046875
BINS = [(1.13, 2), (2, 6), (6, 12), (12, 24), (24, 48), (48, 96), (2, 24)]


def load(path):
    r_all, e_all, inner = [], [], 0.0
    with h5py.File(path, "r") as f:
        boxes = []
        for k in (k for k in f if k.startswith("level")):
            g = f[k]
            o, h, a = g.attrs["origin_xyz"], float(g.attrs["spacing"]), g["gt_xx"][0]
            x = o[0] + h * np.arange(a.shape[-1])
            boxes.append((h, x, a[int(np.argmin(abs(o[1] + h * np.arange(a.shape[-1]))))]))
        for h, x, v in sorted(boxes, key=lambda b: b[0]):
            r = np.sqrt((x - HOLE) ** 2 + 2 * HOLE**2)
            e = v - exact_metric(np.array(exact_slice.exact(r)["q"]), (x - HOLE) / r)
            s = np.convolve(e, np.array([-1, 4, 10, 4, -1]) / 16, "same")
            s[:3] = s[-3:] = np.nan
            m = (x > inner) & (r > BINS[0][0]) & np.isfinite(s)
            inner = x[-1] - 3 * h
            r_all += list(r[m])
            e_all += list(s[m])
    return np.array(r_all), np.array(e_all)


files = [sorted(glob.glob(os.path.join(d, "first-step_fields", "*.h5"))) for d in sys.argv[1:]]
print("rms of the smooth error of gt_xx, 1e-6, by distance from the hole: before, after")
print("     t " + "".join(f"{f'{a}-{b}M':>16}" for a, b in BINS))
for n, pair in enumerate(zip(*files)):
    data = [load(p) for p in pair]
    print(f"{1.5 * n:6.1f} " + "".join("  " + "".join(f"{1e6 * np.sqrt(np.mean(e[(r >= a) & (r < b)] ** 2)):7.2f}" for r, e in data) for a, b in BINS))
