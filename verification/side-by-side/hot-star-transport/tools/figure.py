"""figure.py OUT.png: the light of the hot star by the two leakages and the two transports (../PLAN.md, section 7)."""
import sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False, "axes.edgecolor": "#898781", "text.color": "#0b0b0b", "axes.labelcolor": "#52514e", "xtick.color": "#52514e", "ytick.color": "#0b0b0b"})
D = {"electron neutrinos": (4.746, 4.561, 11.64, 26.33, 7.47), "electron antineutrinos": (5.627, 3.734, 8.88, 13.91, 5.98), "the four heavy neutrinos": (2.964, 3.044, 2.20, 6.37, 1.15)}
fig, ax = plt.subplots(figsize=(9.6, 3.9)); fig.patch.set_facecolor("#fcfcfb"); ax.set_facecolor("#fcfcfb")
S = (("Roemer's leakage", 2, "#2a78d6", "o"), ("GR1D's leakage", 3, "#eb6834", "s"), ("Roemer's with Ruffert's formula as printed", 4, "#2a78d6", "D"))
for i, (n, v) in enumerate(D.items()):
    y = 2 - i; ax.plot(v[:2], (y, y), color="#1baf7a", lw=12, alpha=.55, solid_capstyle="butt", label="between the two transports" if i == 0 else None, zorder=2)
    for name, k, c, m in S:
        ax.plot(v[k], y, m, ms=9, color=c if k != 4 else "#fcfcfb", mec=c, mew=1.8, label=name if i == 0 else None, zorder=3)
        if k < 4: ax.text(v[k], y + .2, f"{v[k]:.1f}", ha="center", color="#52514e", fontsize=9)
ax.set_yticks((2, 1, 0), list(D)); ax.tick_params(axis="y", length=0); ax.set_ylim(-.5, 2.6); ax.set_xscale("log"); ax.set_xlim(.9, 40); ax.set_xticks((1, 2, 5, 10, 20), ("1", "2", "5", "10", "20")); ax.minorticks_off(); ax.grid(axis="x", color="#e1e0d9", lw=.8); ax.set_axisbelow(True)
ax.set_xlabel("neutrino light at infinity (10⁵² erg/s)"); ax.set_title("A hot star's neutrino light: two estimates against transport", loc="left", fontsize=12, pad=38)
fig.legend(loc="upper left", bbox_to_anchor=(.02, .885), ncol=4, frameon=False, fontsize=8.8, handletextpad=.4, columnspacing=1.2); fig.tight_layout(rect=(0, 0, 1, .97)); fig.savefig(sys.argv[1], dpi=150)
