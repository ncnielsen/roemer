#!/usr/bin/env python3
"""The plots of README.md from series/*.csv (the one-level runs) and the two GPU runs' files:
plot.py emag_star_coarse.h5 emag_star_medium.h5"""
import os
import sys

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def rd(f):
    rows = [l.split(",") for l in open(os.path.join(HERE, "series", f)) if l[:1].isdigit()]
    return np.array(rows, dtype=float)


fig, ax = plt.subplots(1, 3, figsize=(16, 4.4))
ser = []
for p, h, c in zip(sys.argv[1:3], (0.25, 0.15), ("tab:orange", "tab:blue")):
    with h5py.File(p) as f:
        t, e = f["magnetic/t"][:], f["magnetic/E_mag"][:]
    ser.append((h, t, 1 - e / e[0]))
    ax[0].plot(t, 1 - e / e[0], color=c, label=f"h = {h} ({h * 1476.6:.0f} m)")
t = ser[1][1]
r3 = (0.25 / 0.15) ** 3
lim = (r3 * ser[1][2] - np.interp(t, ser[0][1], ser[0][2])) / (r3 - 1)
ax[0].plot(t, lim, "k-", label="extrapolated to h = 0 (order 3)")
ax[0].plot(t, (t / 796) ** 2, "k:", label="(t/796)²")
ax[0].set(xlim=(0, 220), ylim=(-0.005, 0.14), xlabel="t", ylabel="loss of E_mag", title="the two GPU runs")
for k, (s, w, h) in enumerate((("pcut0.4_B4_h0.35.csv", "pcut0.4_B0.1_h0.35.csv", 0.35), ("pcut0.04_B4_h0.35.csv", "pcut0.04_B0.1_h0.35.csv", 0.35))):
    a, b = rd(s), rd(w)
    x = ax[1 + k]
    x.plot(a[:, 0], 1 - a[:, 3] / a[0, 3], "tab:red", label="4 B: loss of E_α")
    x.plot(b[:, 0], 1 - b[:, 3] / b[0, 3], "tab:blue", label="B/10: loss of E_α (numerical)")
    x.plot(a[:, 0], -a[:, 4] / a[0, 3], "k-", label="4 B: work on the fluid")
    x.plot(a[:, 0], 1 - a[:, 3] / a[0, 3] + a[:, 4] / a[0, 3], "r:", lw=2.5, label="4 B: loss − work")
    x.set(xlabel="t", ylim=(-0.005, 0.17), title=("P_cut = 0.4" if k == 0 else "P_cut = 0.04") + f" max P, h = {h}, one level")
for x in ax:
    x.legend(fontsize=8)
    x.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "emag_diagnosis.png"), dpi=110)
