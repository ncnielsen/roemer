"""figure.py OURS_FOLDER THEIRS.npz OUT.png: the central density of both codes over time, and when they part.
OURS_FOLDER holds the rest_*.txt of verification/star-balance/fourth-order-metric/results (plan/metric-fourth-order-0.16)"""
import sys
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
O, T, out = sys.argv[1], np.load(sys.argv[2]), sys.argv[3]
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#898781", "text.color": "#0b0b0b", "axes.labelcolor": "#52514e", "xtick.color": "#52514e", "ytick.color": "#52514e"})
ours = lambda s, h, w: np.loadtxt(f"{O}/rest_{s}_{h}_{w}.txt", comments=["#", "RESULT"], usecols=(0, 1)).T
STYLE = {"0.75": dict(lw=1.2, ls=":"), "0.5": dict(lw=1.6, ls=(0, (4, 2))), "0.375": dict(lw=2.2, ls="-")}
fig, ax = plt.subplots(1, 2, figsize=(11, 4.6), sharey=True); fig.patch.set_facecolor("#fcfcfb")
print("scheme, spacing: ours (new way) minus theirs; first above 0.1 % in size, largest and when")
for a, s, name in zip(ax, ("wenoz", "mc"), ("WENO-Z", "MC")):
    for h in ("0.75", "0.5", "0.375"):
        t, y = ours(s, h, "from_points"); u, z = T[f"{s}_{h}"]
        a.plot(t, 100 * y, color="#eb6834", label=f"Roemer, new way, {h}", **STYLE[h]); a.plot(u, 100 * z, color="#2a78d6", label=f"GR-Athena++, {h}", **STYLE[h])
        d = y - np.interp(t, u, z); i = np.argmax(abs(d) > 1e-3); k = np.argmax(abs(d))
        print(f"{s:6} {h:5}: t = {t[i]:.2f}, {100 * d[k]:+.2f} % at t = {t[k]:.2f}; largest before t = 14: {100 * abs(d[t < 14]).max():.3f} %; first above +0.5 %: t = {t[np.argmax(d > 5e-3)] if (d > 5e-3).any() else None}")
    a.set_title(f"Star at rest, density at the centre, {name}", loc="left", fontsize=11); a.set_xlabel("time"); a.set_xlim(0, 50)
    a.set_facecolor("#fcfcfb"); a.grid(True, color="#e1e0d9", lw=0.8); a.set_axisbelow(True); a.axhline(0, color="#898781", lw=1)
ax[0].set_ylabel("change since the start, %"); h, l = ax[0].get_legend_handles_labels()
ax[1].legend(h[::2] + h[1::2], l[::2] + l[1::2], frameon=False, fontsize=8.5, ncol=2, loc="lower left", bbox_to_anchor=(0, 0)); ax[0].set_ylim(-4, 2.2)
fig.tight_layout(); fig.savefig(out, dpi=140)
