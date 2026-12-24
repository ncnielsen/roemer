#!/usr/bin/env python3
"""The table of PLAN.md: python3 judge.py FOLDER"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
F = sys.argv[1]
SYSTEMS, POINTS = ("z4c", "bssn"), (100, 200)
d = {(s, n, i): np.genfromtxt(f"{F}/{s}_{n}_{i}.csv", delimiter=",", names=True) for s in SYSTEMS for n in POINTS for i in (0, 1)}
span = {k: v["alpha_max"] - v["alpha_min"] for k, v in d.items()}

stored = np.genfromtxt(os.path.join(HERE, "../results/lapse_range_A0.1.csv"), delimiter=",", names=True)
for n in POINTS:
    x = d["z4c", n, 0]
    ours = np.array([span["z4c", n, 0][np.argmin(abs(x["t"] - t))] for t in stored["t"]])
    same = all(f"{a:.10e}" == f"{b:.10e}" for a, b in zip(ours, stored[f"ours_{n}"]))
    print(f"off, Z4c, {n} points against the stored run to t = 60: " + ("equal in all printed digits" if same else f"DIFFERENT, by at most {abs(ours - stored[f'ours_{n}']).max():.1e}: the runs are not used"))


def collapse(x):
    low = np.nonzero(~(x["alpha_max"] >= 0.5))[0]
    return (x["t"][low[0]], "" if np.isfinite(x["alpha_max"][low[0]]) else " (not finite)") if len(low) else (np.inf, "")


def window(x, a, b):
    m = (x["t"] >= a) & (x["t"] <= b)
    return x["t"][m], np.log(x["H_l2"][m])


for s in SYSTEMS:
    print(f"\n{s}")
    t = {(n, i): collapse(d[s, n, i]) for n in POINTS for i in (0, 1)}
    size = {(n, i): window(d[s, n, i], 20, 60)[1].mean() for n in POINTS for i in (0, 1)}
    rate = {(n, i): np.polyfit(*window(d[s, n, i], 60, 100), 1)[0] for n in POINTS for i in (0, 1)}
    for n in POINTS:
        for i in (0, 1):
            x = d[s, n, i]
            early = x["t"] <= 60
            print(f"  {n} points, {'on ' if i else 'off'}: collapse {t[n, i][0]:.2f}{t[n, i][1]}; H 20 to 60: {np.exp(size[n, i]):.3e}; growth 60 to 100: {rate[n, i]:.4f}; to t = 60 at most det - 1 {x['det'][early].max():.1e}, trace {x['trace'][early].max():.1e}; ends {x['t'][-1]:g}")

    def verdict(q, least):
        by = [q[n, 1] - q[n, 0] for n in POINTS]
        grid = abs(q[100, 0] - q[200, 0])
        return by, grid, min(map(abs, by)) > max(grid, least) and by[0] * by[1] > 0

    by, grid, yes = verdict({k: v[0] for k, v in t.items()}, 1.0)
    print(f"  collapse: on - off {by[0]:+.2f}, {by[1]:+.2f}; between the grids {grid:.2f}: {'EFFECT' if yes else 'no effect'}")
    by, grid, large = verdict(size, np.log(1.1))
    small = min(map(abs, by)) > np.log(1.1) and by[0] * by[1] > 0
    print(f"  size of the error: on/off {np.exp(by[0]):.3f}, {np.exp(by[1]):.3f}; between the grids a factor {np.exp(grid):.1f}: {'LARGE EFFECT' if large else 'small effect' if small else 'no effect'}")
    by, grid, yes = verdict(rate, 0.1 * abs(rate[200, 0]))
    print(f"  growth of the error: on - off {by[0]:+.4f}, {by[1]:+.4f}; between the grids {grid:.4f}: {'EFFECT' if yes else 'no effect'}")
    early = {k: span[(s, *k)][d[(s, *k)]["t"] <= 60] for k in ((200, 1), (200, 0), (100, 0))}          # the runs end at different times
    on, off = abs(early[200, 1] - early[200, 0]).max(), abs(early[100, 0] - early[200, 0]).max()
    print(f"  range of the lapse to t = 60: on - off at most {on:.2e}; between the grids {off:.2e}: {'EFFECT' if on > off else 'no effect'}")
