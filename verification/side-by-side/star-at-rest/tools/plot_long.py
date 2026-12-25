#!/usr/bin/env python3
"""plot_long.py C1: results/C1.csv and C1-four.csv against time, to results/C1.png. For the fixed spacetime (F1 to F3) radius and rest mass take the place of the lapse."""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

run, here = sys.argv[1], Path(__file__).resolve().parent.parent / "results"
a, b = (np.genfromtxt(here / f"{run}{s}.csv", delimiter=",", names=True) for s in ("", "-four"))
panels = [("rho_c", "density at the centre"), ("alpha_c", "lapse at the centre"), ("alpha_edge", "lapse near the edge, r = 22"), ("entropy_c", "p/(Kρ²) at the centre")]
if run[0] == "F":
    panels[1:3] = [("areal", "radius where ρ is a tenth of its first central value"), ("mass", "rest mass")]
fig, axes = plt.subplots(2, 2, figsize=(9, 6), sharex=True)
for ax, (k, title) in zip(axes.flat, panels):
    for d, w, colour, style, what in ((a, "ours", "#c2410c", "-", "Roemer, two cells"), (b, "ours", "#f59e0b", "--", "Roemer, four cells"), (a, "theirs", "#1d4ed8", "-", "GR-Athena++")):
        y = d[f"{k}_{w}"]
        ax.plot(d["t"], 100 * (y / y[0] - 1), style, color=colour, label=what)
    ax.set_title(title, fontsize=10)
    ax.axhline(0, color="0.8", lw=0.8, zorder=0)
    ax.spines[["top", "right"]].set_visible(False)
for ax in axes[:, 0]:
    ax.set_ylabel("change since t = 0 [%]")
for ax in axes[1]:
    ax.set_xlabel("t [M☉]")
axes[0, 0].legend(frameon=False, fontsize=9)
fig.tight_layout()
fig.savefig(here / f"{run}.png", dpi=140)
