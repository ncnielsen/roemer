#!/usr/bin/env python3
"""Amendment 3 of PLAN.md: the check's two runs with the field 100 times weaker (card/*.h5), judged by the order of
their loss; and what the strength of the field adds, loss(1 B) − loss(B/100). Needs h5py, numpy.

The 1 B runs' files are not in the repository: their losses are the numbers of ../emag_diagnosis/README.md (t ≤ 211) and of
the check itself (../../README.md, t = 507)."""
import math
import os

import h5py
import numpy as np

CARD = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "card")
ONE_B = {0.25: {96: 0.0668, 192: 0.1168, 211: 0.1260, 507: 0.242}, 0.15: {96: 0.0256, 192: 0.0704, 211: 0.0804, 507: 0.215}}
HALF = 0.25 / 4.92549e-3  # the check's averaging window, ± 0.25 ms


def main():
    run = {}
    for name, h in (("coarse", 0.25), ("medium", 0.15)):
        with h5py.File(os.path.join(CARD, f"emag_star_{name}_weak.h5")) as f:
            t, e = f["magnetic/t"][:], f["magnetic/E_mag"][:]
        run[h] = t, 1 - e / e[0]
    order = lambda a, b: math.log(a / b) / math.log(0.25 / 0.15)
    print("| t | h = 0.25 | h = 0.15 | order | order of the means over ± 0.25 ms | 1 B − B/100, 0.25 | 0.15 |\n|---|---|---|---|---|---|---|")
    for t0 in (48, 96, 192, 211, 300, 400, 507):
        a, b = (float(np.interp(t0, *run[h])) for h in (0.25, 0.15))
        m = [run[h][1][abs(run[h][0] - t0) <= HALF].mean() for h in (0.25, 0.15)]
        d = [f"{ONE_B[h][t0] - x:.3f}" if t0 in ONE_B[h] else "" for h, x in ((0.25, a), (0.15, b))]
        print(f"| {t0} | {a:.4f} | {b:.4f} | {order(a, b):.2f} | {order(*m) if t0 >= 96 else float('nan'):.2f} | {d[0]} | {d[1]} |")


if __name__ == "__main__":
    main()
