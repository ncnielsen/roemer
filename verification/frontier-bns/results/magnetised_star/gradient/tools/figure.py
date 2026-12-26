"""figure.py RUNS_FOLDER OUT.png: the field left outside the star, and the difference of the two binary runs (../PLAN.md, Results)"""
import os, re, sys
import h5py, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
R, out = sys.argv[1:3]
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#898781", "text.color": "#0b0b0b", "axes.labelcolor": "#52514e", "xtick.color": "#52514e", "ytick.color": "#52514e"})
fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.6)); fig.patch.set_facecolor("#fcfcfb")
BLUE, ORANGE = "#2a78d6", "#eb6834"
for line in open(os.path.join(R, "card.txt")):
    m = re.match(r"(one level|two levels), (\w+): energy outside / E_mag\(0\): (.*)", line)
    if m:
        t, e = np.array([[float(v) for v in p.split(":")] for p in m[3].split(",")]).T
        a.semilogy(t[1:], e[1:], color=BLUE if m[2] == "gradient" else ORANGE, ls="-" if m[1] == "one level" else (0, (4, 2)), lw=2, marker="o", ms=4,
                   label=("new edge" if m[2] == "gradient" else "today's edge") + f", {m[1]}")
a.axhline(1e-6, color="#898781", lw=1); a.text(90, 1.8e-6, "criterion", color="#52514e", fontsize=9)
a.set_title("Star at rest: magnetic energy outside it", loc="left", fontsize=11); a.set_ylabel("share of the energy at the start"); a.set_ylim(1e-24, 1e2)
a.legend(frameon=False, fontsize=9, loc="lower right", bbox_to_anchor=(1, 0.325))
with h5py.File(os.path.join(R, "binary_gradient.h5")) as g, h5py.File(os.path.join(R, "binary_extrapolate.h5")) as h:
    for c, col, name, limit in (("E_mag", BLUE, "magnetic energy", 1e-4), ("B_max", ORANGE, "strongest field", 1e-3)):
        t, x, y = g["magnetic/t"][:], g["magnetic"][c][:], h["magnetic"][c][:]
        d = abs(x - y) / abs(x); m = d > 0
        b.semilogy(t[m], np.maximum.accumulate(d)[m], color=col, lw=2, label=f"{name} (allowed, dotted: {limit:g})"); b.axhline(limit, color=col, lw=1, ls=":")
b.set_xlim(0, 1600); b.set_title("Binary: how far the runs with the two edges differ inside", loc="left", fontsize=11); b.set_ylabel("largest relative difference so far", labelpad=2)
b.legend(frameon=False, fontsize=9, loc="lower right"); b.text(255, 1e-13, "the same to the last bit until t = 200", color="#52514e", fontsize=9)
for q in (a, b):
    q.set_facecolor("#fcfcfb"); q.set_xlabel("time"); q.grid(True, which="major", color="#e1e0d9", lw=0.8); q.set_axisbelow(True); q.minorticks_off()
fig.tight_layout(); fig.savefig(out, dpi=140)
