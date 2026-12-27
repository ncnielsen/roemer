"""figure.py DATA_FOLDER OUT.png: error of the conformal metric by radius in both codes on both grids (../PLAN.md, sections 8 to 12)."""
import os, sys
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
here = os.path.dirname(os.path.abspath(__file__)); data, out = sys.argv[1:3]
EDGES = np.geomspace(1.13, 48, 25)


def curve(path, c):
    sys.argv = ["", data, str(c)]
    import compare
    compare.C = c
    full = os.path.join(data, path)
    T = dict(compare.roemer(full) if path.endswith("_fields") else compare.toolkit(full))
    A = [compare.errors(T[round(t, 6)]) for t in compare.TIMES]
    r, s = np.concatenate([a[0] for a in A]), np.concatenate([a[2] for a in A])
    x, y = [], []
    for a, b in zip(EDGES, EDGES[1:]):
        m = (r >= a) & (r < b)
        if m.any():
            x.append(np.sqrt(a * b)); y.append(1e6 * np.sqrt(np.mean(s[m] ** 2)))
    return x, y


sys.path.insert(0, here)
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#898781", "text.color": "#0b0b0b", "axes.labelcolor": "#52514e", "xtick.color": "#52514e", "ytick.color": "#52514e"})
fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.6), sharey=True)
fig.patch.set_facecolor("#fcfcfb")
STYLE = {"Roemer 0.16.1": ("#2a78d6", "-"), "Roemer before the repair of its start": ("#2a78d6", "--"), "Einstein Toolkit, joined as in Roemer (cubic)": ("#eb6834", "-"), "Einstein Toolkit, 5th order at the joins": ("#1baf7a", "-")}
for ax, title, c, h, paths in ((axes[0], "Seven boxes, finest spacing M/10.7", 0.046875, 6 / 64, ("again0161/roemer_coarse_fields", "roemer_coarse_fields", "T1c", "T1")),
                               (axes[1], "Eight boxes, finest spacing M/21.3", 0.0234375, 6 / 128, ("again0161/roemer_low_fields", "roemer_low_fields", "T2c", "T2"))):
    ax.set_facecolor("#fcfcfb")
    for (name, (col, ls)), p in zip(STYLE.items(), paths):
        ax.loglog(*curve(p, c), color=col, ls=ls, lw=2, marker="o", ms=4, label=name)
    ax.set_title(title, loc="left", fontsize=11); ax.set_xlabel("distance from the hole (M)")
    ax.grid(True, which="major", color="#e1e0d9", lw=0.8); ax.set_axisbelow(True)
    ax.axvspan(4, 20, color="#0b0b0b", alpha=0.04, lw=0); ax.text(9, 0.62, "judged", ha="center", color="#52514e", fontsize=9)
    ax.set_xticks([2, 5, 10, 20, 40], ["2", "5", "10", "20", "40"]); ax.minorticks_off(); ax.set_ylim(0.5, 100)
axes[0].set_yticks([1, 10, 100], ["1", "10", "100"]); axes[0].set_ylabel("error of the metric γ̃xx (millionths), mean over 9M to 21M")
axes[0].legend(frameon=False, loc="lower left", bbox_to_anchor=(0, 0.08), fontsize=9)
fig.suptitle("A hole at rest: how far each code moves away from the exact solution", x=0.01, ha="left", fontsize=12.5)
fig.tight_layout(); fig.savefig(out, dpi=140)
