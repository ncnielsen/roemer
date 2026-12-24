#!/usr/bin/env python3
"""The range of the lapse (largest less smallest value) in both codes, by ../PLAN.md: compare.py FOLDER"""
import sys

import numpy as np

F = sys.argv[1]


def ours(a, r):
    d = np.genfromtxt(f"{F}/ours/gauge-wave-{a}_puncture-ch_rho{r}.csv", delimiter=",", names=True)
    return np.round(d["t"]).astype(int), d["alpha_max"] - d["alpha_min"]


def theirs(a, r):
    lo, hi = (np.loadtxt(f"{F}/w_{a}_{r}/alp.{k}imum.asc") for k in ("min", "max"))
    return np.round(lo[:, 1]).astype(int), hi[:, 2] - lo[:, 2]


worst = []
for a, times in (("0.01", (14, 50, 100)), ("0.1", (14, 30, 60))):
    o, w = {r: ours(a, r) for r in (1, 2, 4)}, {r: theirs(a, r) for r in (1, 2, 4)}
    start = o[4][1][0]
    print(f"amplitude {a}: range of the lapse at the start {start:.6f}; below in units of it")
    for t in times:
        A, B = ([x[r][1][x[r][0] == t][0] / start for r in (1, 2, 4)] for x in (o, w))
        d, own = abs(A[2] - B[2]), (abs(A[2] - A[1]) + abs(B[2] - B[1])) / 15
        ok = d <= 0.01
        keep = min(A[2], B[2]) >= 0.5
        print(f"  t = {t:3d}: ours " + " ".join(f"{x:.5f}" for x in A) + "   theirs " + " ".join(f"{x:.5f}" for x in B) + f"   difference at the finest {d:.1e} (own errors by order 4: {own:.1e}) "
              + ("inside" if ok else "NOT RESOLVED" if d <= own else "OUTSIDE") + ("; the wave is kept" if t == 14 and keep else "; THE WAVE IS LOST" if t == 14 else ""))
        worst.append(d)
    k = min(len(o[4][1]), len(w[4][1]))
    print(f"  largest difference over all whole crossings at the finest spacing: {abs(o[4][1][:k] - w[4][1][:k]).max() / start:.1e}")
