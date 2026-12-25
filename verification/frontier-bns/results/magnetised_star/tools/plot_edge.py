#!/usr/bin/env python3
"""The magnetic energy outside the blind star with the two outer edges of A (../series, ../blind_edge.png)."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

here = Path(__file__).resolve().parent.parent
fig, ax = plt.subplots(figsize=(7.2, 4.2))
for name, colour, what in (("blind", "#c2410c", "extrapolate (default)"), ("blind_gradient", "#1d4ed8", "gradient")):
    for h, style in (("0.25", "-"), ("0.20", "--")):
        d = np.genfromtxt(here / "series" / f"{name}_h{h}.csv", delimiter=",", names=True, skip_header=1)
        y = d["E_alpha_outside"] / d["E_alpha"][0]
        s = y > 0
        ax.semilogy(d["t"][s], y[s], style, color=colour, label=f"{what}, h = {h}")
        w = abs(d["t"] - 507) <= 0.25 / 4.92549e-3
        print(f"{name} h = {h}: at most {y.max():.2e}; in the loss's window at most {y[w].max():.2e}")
ax.axhline(1e-4, color="0.4", lw=1)
ax.text(5, 1.6e-4, "allowed", color="0.3", fontsize=9)
ax.set(xlabel="t [M☉]", ylabel="magnetic energy outside the star / total at t = 0", ylim=(1e-24, 1), xlim=(0, 560))
ax.legend(frameon=False, fontsize=9, loc="upper left", bbox_to_anchor=(0.02, 0.8))
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(here / "blind_edge.png", dpi=150)
