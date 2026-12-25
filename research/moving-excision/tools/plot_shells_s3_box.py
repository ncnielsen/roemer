#!/usr/bin/env python3
"""The error of the metric against time: shell and box together (E6) on four grids, and the control (E5). Reads results/shells_s3/runs.
    python3 tools/plot_shells_s3_box.py OUT.svg"""
import csv, os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RUNS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "shells_s3", "runs")
INK, SOFT = "#1b2733", "#4a5866"
LINES = [("e5_w1_n16", "#eb6834", "control: the cut where\nsignals can enter", 1.0), ("e6k_w1_n12", "#9ec3ef", "12 points per M", 1.0), ("e6_w1_n16", "#5b9be3", "16", 1.0),
         ("e6_w1_n20", "#2a78d6", "20", 1.32), ("e6_w1_n24", "#123f73", "24", 0.74)]


def rows(name):
    with open(os.path.join(RUNS, name + ".csv")) as f:
        r = [x for x in csv.DictReader(l for l in f if not l.startswith("#")) if float(x["t"]) > 0]
    return [float(x["t"]) for x in r], [float(x["metric"]) for x in r]


plt.rcParams.update({"svg.fonttype": "none", "font.family": "sans-serif", "font.size": 13, "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT})
fig, ax = plt.subplots(figsize=(8.6, 5.2))
for name, colour, label, shift in LINES:
    t, e = rows(name)
    ax.plot(t, e, color=colour, lw=2, ls="--" if name[:2] == "e5" else "-")
    ax.annotate(label, (100, e[-1] * shift), xytext=(7, 0), textcoords="offset points", va="center", color=INK, fontsize=12)
ax.set(yscale="log", xlim=(0, 100), xlabel="time (M)")
ax.set_title("Error of the metric", loc="left", fontsize=13, color=SOFT)
ax.grid(axis="y", color="#d9e1e8", lw=0.8)
ax.spines[["top", "right"]].set_visible(False)
fig.subplots_adjust(left=0.1, right=0.77, top=0.92, bottom=0.12)
fig.savefig(sys.argv[1]); fig.savefig(sys.argv[1][:-4] + ".png", dpi=90)
