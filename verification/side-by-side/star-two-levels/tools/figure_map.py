"""figure_map.py OURS_AXIS_FOLDER THEIR_RUNS_FOLDER OUT.png: where and when the two codes part (../PLAN.md, section 9)"""
import os, sys
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, SymLogNorm
import fronts as F
O, R, out = sys.argv[1:4]
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#898781", "text.color": "#0b0b0b", "axes.labelcolor": "#52514e", "xtick.color": "#52514e", "ytick.color": "#52514e"})
cm = LinearSegmentedColormap.from_list("d", ["#104281", "#2a78d6", "#9ec5f4", "#f0efec", "#f3b39a", "#e34948", "#8f1f1f"])
fig, ax = plt.subplots(1, 3, figsize=(14, 4.9), gridspec_kw=dict(width_ratios=(1, 1, 1.05)), layout="constrained"); fig.patch.set_facecolor("#fcfcfb")
for a, h, edge in ((ax[0], 0.75, 21), (ax[1], 0.5, 22)):
    o, th = F.ours(f"{O}/rest_wenoz_{h:g}_from_points.axis", h), F.theirs(f"{R}/map_wenoz_{h:g}", h); t, x, d = F.differ(o, th, "chi")
    p = a.pcolormesh(x, t, 1e4 * d, cmap=cm, norm=SymLogNorm(1, vmin=-80, vmax=80), shading="nearest", rasterized=True)
    X, _, al = o[1]["lapse"]; _, _, ch = o[1]["chi"]; light = al * np.sqrt(ch)
    g = np.linspace(0, edge, 200); T = [np.trapezoid(1 / np.interp(s := np.linspace(q, edge, 300), X, light), s) for q in g]
    a.plot(g, T, color="#0b0b0b", lw=1.6); a.annotate("light from the outer edge", (g[60], T[60]), (6.5, 34), fontsize=9, arrowprops=dict(arrowstyle="-", color="#52514e", lw=0.8))
    a.set_title(f"$\\chi$, Roemer minus GR-Athena++, spacing {h:g}", loc="left", fontsize=11); a.set_xlabel("distance from the centre"); a.set_ylabel("time"); a.set_ylim(0, 40); a.set_xlim(0, edge)
    for (tt, Q), col, name in ((o, "#eb6834", "Roemer"), (th, "#2a78d6", "GR-Athena++")):
        Z, D, _ = Q["chi"]; k = int(np.argmin(abs(Z - 20)))
        ax[2].plot(tt, 1e4 * D[:, k], color=col, lw=2, ls="-" if h == 0.5 else (0, (4, 2)), label=f"{name}, {h:g}")
c = fig.colorbar(p, ax=ax[1], ticks=[-50, -10, -1, 0, 1, 10, 50], label="10⁻⁴"); c.ax.set_yticklabels(["−50", "−10", "−1", "0", "1", "10", "50"]); c.outline.set_visible(False)
ax[2].set_title("Change of $\\chi$ near the outer edge (distance 20)", loc="left", fontsize=11); ax[2].set_xlabel("time"); ax[2].set_ylabel("change since the start, 10⁻⁴"); ax[2].set_xlim(0, 40); ax[2].legend(frameon=False); ax[2].grid(True, color="#e1e0d9", lw=0.8); ax[2].set_axisbelow(True)
for a in ax: a.set_facecolor("#fcfcfb")
fig.savefig(out, dpi=130)
