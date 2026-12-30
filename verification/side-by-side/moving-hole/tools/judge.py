"""The other code's moving excised hole by ../PLAN.md, section 8: judge.py FOLDER [T_END]     (needs h5py)

FOLDER holds <gauge>_<speed>_<grid>/Reductions.h5. Ends with 0 if both gauges have an answer, 2 if a run is missing."""
import os
import sys

import numpy as np

GAUGES, SPEEDS, GRIDS = ("damped", "harmonic"), {"rest": 0.0, "v02": 0.02, "v05": 0.05, "v1": 0.1}, ("coarse", "fine")
QUIET, MASS = 2.0, 0.01


def table(f, name):
    d = f[name + ".dat"]
    legend = [n.decode() if isinstance(n, bytes) else str(n) for n in d.attrs["Legend"]]
    y = d[()]
    return legend, y[np.argsort(y[:, 0], kind="stable")]


def load(path):
    """(t, gauge constraint near the hole, times of the horizon, its mass)"""
    import h5py
    with h5py.File(path) as f:
        L, y = table(f, "Near")
        c = y[:, next(i for i, n in enumerate(L) if "GaugeConstraint" in n)]
        L, h = table(f, "ApparentHorizon")
        return y[:, 0], c, h[:, 0], h[:, next(i for i, n in enumerate(L) if "ChristodoulouMass" in n)]


def mean(t, c, a, b):
    w = (t >= a) & (t <= b)
    return c[w].mean() if w.any() else np.nan


def look(run, end):
    """(last finite time, reached the end, growth of the constraint from the second fifth to the last, late level, largest change of the mass)"""
    t, c, th, m = run
    good = np.isfinite(c)
    last = t[good][-1] if good.all() else t[np.argmin(good)]
    full = bool(good.all() and last >= end - 1e-6)
    late = mean(t, c, 0.8 * end, end)
    w = th >= 0.2 * end
    return last, full, late / mean(t, c, 0.2 * end, 0.4 * end), late, abs(m[w] - 1).max() if w.any() else np.inf


def word(looks):
    """The answer for one gauge; looks[speed, grid] = look(...)."""
    if not all(looks["rest", g][1] for g in GRIDS):
        return "no answer: the hole at rest does not stand either"
    moving = [s for s in SPEEDS if s != "rest"]
    stopped = [(s, g) for s in moving for g in GRIDS if not looks[s, g][1]]
    if any(g == "fine" for _, g in stopped):
        return "alike: a moving hole stops on the finer grid, the hole at rest does not"
    if stopped:
        return "not resolved: a moving hole stops on the coarse grid only"
    if any(looks[s, g][2] > QUIET or looks[s, g][4] > MASS for s in moving for g in GRIDS) or any(looks[s, "fine"][3] >= looks[s, "coarse"][3] for s in moving):
        return "unclear: every run reaches the end, but not quietly, or no better on the finer grid"
    return "ours alone: every moving hole stands, quietly, and better on the finer grid"


def main(folder, end=50.0):
    missing = []
    for gauge in GAUGES:
        looks = {}
        for s in SPEEDS:
            for g in GRIDS:
                p = f"{folder}/{gauge}_{s}_{g}/Reductions.h5"
                if not os.path.exists(p):
                    missing.append(p)
                    continue
                q = looks[s, g] = look(load(p), end)
                print(f"{gauge} {s} {g}: {'met    a stable run to' if q[1] else 'MISSED stops at'} {q[0]:.1f}M; constraint near the hole, late over early {q[2]:.2f}, late {q[3]:.2e}; mass of the horizon off by {q[4]:.1e}")
        if len(looks) == len(SPEEDS) * len(GRIDS):
            print(f"ANSWER, {gauge} gauge: {word(looks)}")
    for p in missing:
        print("not there:", p)
    return 2 if missing else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], *map(float, sys.argv[2:3])))
