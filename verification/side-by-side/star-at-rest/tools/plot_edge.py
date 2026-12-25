#!/usr/bin/env python3
"""plot_edge.py: results/E1.csv (ours without the interior's rate at the edge) beside results/C1.csv, to results/E1.png."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

here = Path(__file__).resolve().parent.parent / "results"
c, e = (np.genfromtxt(here / f"{n}.csv", delimiter=",", names=True) for n in ("C1", "E1"))
fig, axes = plt.subplots(1, 3, figsize=(11, 3.6))
for ax, (k, title) in zip(axes, (("alpha_edge", "lapse near the edge, r = 22"), ("alpha_c", "lapse at the centre"), ("rho_c", "density at the centre"))):
    for d, w, colour, style, what in ((c, "ours", "#c2410c", "-", "Roemer, as it is (C1)"), (e, "ours", "#f59e0b", "--", "Roemer, plain Sommerfeld (E1)"), (c, "theirs", "#1d4ed8", "-", "GR-Athena++")):
        y = d[f"{k}_{w}"]
        ax.plot(d["t"], 100 * (y / y[0] - 1), style, color=colour, label=what)
    ax.set_title(title, fontsize=10)
    ax.set_xlabel("t [M☉]")
    ax.axhline(0, color="0.8", lw=0.8, zorder=0)
    ax.spines[["top", "right"]].set_visible(False)
axes[0].set_ylabel("change since t = 0 [%]")
axes[0].legend(frameon=False, fontsize=9)
fig.tight_layout()
fig.savefig(here / "E1.png", dpi=140)
