"""figure.py results/waves.txt results/infinity.txt OUT.png (../PLAN.md, section 9)"""
import re, sys
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#898781", "text.color": "#0b0b0b", "axes.labelcolor": "#52514e", "xtick.color": "#52514e", "ytick.color": "#52514e"})
fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.5), layout="constrained"); fig.patch.set_facecolor("#fcfcfb")
RUN = {"coarse": ("#eb6834", "coarse (1/34), edge 165"), "coarse_near_edge": ("#1baf7a", "coarse (1/34), edge 82.5"), "fine": ("#2a78d6", "fine (1/51), edge 165")}
for line in open(sys.argv[1]):
    if m := re.match(r"(\w+)\.h5 48 rings: (.*)", line):
        r, v = np.array([[float(x) for x in q] for q in re.findall(r"r = (\d+): ([\d.e+-]+)", m[2])]).T
        a.plot(r, 1e4 * v, color=RUN[m[1]][0], label=RUN[m[1]][1], lw=2, marker="o", ms=6)
a.set_ylim(0, 10); a.set_xlabel("radius of the sphere where the wave is read"); a.set_ylabel("mismatch with the catalogue, 10⁻⁴"); a.set_title("(2,2) wave against SXS:BBH:1132", loc="left", fontsize=11); a.legend(frameon=False, loc="lower left")
E = {}
for line in open(sys.argv[2]):
    if m := re.match(r"cce_(\w+)_(\d)\.h5, whole record: (.*)", line): E[m[1], int(m[2])] = [float(x) for x in re.findall(r"l\d ([\d.e+-]+)", m[3])]
for (r, n), ls, what in ((("coarse", 7), "-", "read with l to 32"), (("fine", 7), "-", "read with l to 32"), (("fine", 9), (0, (4, 2)), "read with l to 16")):
    b.semilogy(range(2, 9), E[r, n], color=RUN[r][0], ls=ls, lw=2, marker="o", ms=6, label=f"{RUN[r][1].split(',')[0]}, {what}")
b.set_xlabel("l"); b.set_ylabel("radiated energy, whole record"); b.set_title("Energy at infinity by mode, from r = 50", loc="left", fontsize=11); b.legend(frameon=False)
for q in (a, b): q.set_facecolor("#fcfcfb"); q.grid(True, color="#e1e0d9", lw=0.8); q.set_axisbelow(True); q.minorticks_off()
fig.savefig(sys.argv[3], dpi=130)
