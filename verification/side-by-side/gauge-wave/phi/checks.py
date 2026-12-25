#!/usr/bin/env python3
"""Part 1 of PLAN.md and the lapse against the other code: python3 checks.py FOLDER"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
F = sys.argv[1]
text = lambda p: open(p).read()
rows = lambda p: np.genfromtxt(p, delimiter=",", names=True)
for s in ("z4c", "bssn"):
    print(f"{s}: with chi the solver's table, 3 crossings: {'the same' if text(f'{F}/solver_{s}.csv') == text(f'{F}/short_{s}.csv') else 'DIFFERENT'}")
    for n in (100, 200):
        print(f"{s}, {n} points: with chi the stored run to its end: {'the same' if text(f'{F}/{s}_{n}_0.csv') == text(f'{HERE}/../algebraic/results/{s}_{n}_0.csv') else 'DIFFERENT'}")
    a, b = (rows(f"{F}/order_{s}_{n}.csv")["H_l2"][-1] for n in (200, 400))
    print(f"{s}: with phi, H at t = 1: {a:.3e} (200), {b:.3e} (400): order {np.log2(a / b):.2f}: {'passed' if np.log2(a / b) >= 3.5 else 'NOT passed'} (limit 3.5)")
stored = rows(f"{HERE}/../results/lapse_range_A0.1.csv")
print("\nBSSN, range of the lapse to t = 60 against the other code, largest difference; time at which the largest lapse is below 0.5")
far = {}
for n in (100, 200):
    for name, case in (("chi", "0"), ("phi", "1"), ("phi, trace out", "trace")):
        x = rows(f"{F}/bssn_{n}_{case}.csv")
        at = [np.argmin(abs(x["t"] - t)) for t in stored["t"]]
        far[n, case] = abs((x["alpha_max"] - x["alpha_min"])[at] - stored[f"theirs_{n}"]).max()
        low = np.nonzero(~(x["alpha_max"] >= 0.5))[0]
        print(f"  {n} points, {name:15}: {far[n, case]:.2e}; {x['t'][low[0]] if len(low) else 'none'}; ends {x['t'][-1]:g}")
print(f"  phi, trace out, 200 points: {far[200, 'trace'] / far[200, '0']:.2f} of chi: {'NEARER' if far[200, 'trace'] <= far[200, '0'] / 2 else 'not nearer'} (limit 0.5)")
