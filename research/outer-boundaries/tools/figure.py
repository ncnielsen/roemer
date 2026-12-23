"""The website's figure: the largest value of any field against time, from noise. Usage: figure.py OUT.svg (reads results/noise_series.json)."""
import json
import os
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE, ORANGE, INK, SOFT, GRID = "#257de0", "#f47230", "#1b2733", "#4a5866", "#d9e1e8"   # the colours of the site's other figures
d = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../results/noise_series.json")))
plt.rcParams.update({"font.family": "DejaVu Sans", "svg.hashsalt": "outer-boundaries", "svg.fonttype": "path"})
fig, ax = plt.subplots(figsize=(7.2, 4.0))
for key, colour, dash in (("today e1 biased 12", BLUE, "--"), ("today e1 biased 16", BLUE, "-"), ("C3 e5 sbp 12", ORANGE, "--"), ("C3 e5 sbp 16", ORANGE, "-")):
    ax.semilogy(d[key]["t_over_L"], d[key]["largest"], color=colour, linestyle=dash, linewidth=2)
ax.axhline(1e8, color=SOFT, linewidth=0.8, linestyle=":")
ax.text(40, 1.5e8, "run stopped here", color=SOFT, fontsize=9, ha="right", va="bottom")
ax.text(39.8, 1.6e2, "today's condition, both grids", color=INK, fontsize=9.5, ha="right", va="bottom")
ax.text(11.6, 3e6, "constraint-preserving,\nfiner grid", color=INK, fontsize=9.5, ha="right", va="center")
ax.text(23.6, 5e4, "constraint-preserving,\ncoarser grid", color=INK, fontsize=9.5, ha="left", va="center")
ax.set_xlim(0, 40)
ax.set_ylim(0.8, 1e9)
ax.set_xlabel("time (crossing times: centre to face at the speed of light)", color=INK, fontsize=10)
ax.set_ylabel("largest value of any field", color=INK, fontsize=10)
ax.grid(True, color=GRID, linewidth=0.6)
ax.tick_params(colors=SOFT, labelsize=9)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
for s in ("left", "bottom"):
    ax.spines[s].set_color(SOFT)
fig.tight_layout()
fig.savefig(sys.argv[1], facecolor="white", metadata={"Date": None})
if len(sys.argv) > 2:
    fig.savefig(sys.argv[2], dpi=110, facecolor="white")
