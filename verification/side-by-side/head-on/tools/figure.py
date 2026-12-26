"""The figure of the comparison (../PLAN.md, section 14, D40): figure.py FOLDER_OF_RUNS OUT.png"""
import os, sys
import h5py, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "soft-checks", "tools"))
from headon_energy import energy

BLUE, ORANGE, INK, SOFT = "#257de0", "#f47230", "#191919", "#666666"
plt.rcParams.update({"font.size": 10, "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT, "axes.edgecolor": "#cccccc", "axes.spines.top": False, "axes.spines.right": False})
D = sys.argv[1] + "/"
RUNS = (("Roemer", "coarse", D + "coarse_horizon/w1.h5", BLUE), ("Roemer", "medium", D + "medium_rings/w1.h5", BLUE), ("GR-Athena++", "coarse", D + "coarse/theirs_waves.h5", ORANGE), ("GR-Athena++", "medium", D + "medium/theirs_waves.h5", ORANGE))
fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.6))
r = np.array([25, 30, 35, 40, 45])
x = 1 / (r * (1 + 0.5 / r) ** 2)
a.axhspan(0.97, 1.03, color="#eeeeee", lw=0)
a.axhline(1, color=SOFT, lw=0.8)
a.text(0.0405, 0.972, "published, ± 3 %", ha="right", color=SOFT, fontsize=9)
for name, grid, path, c in RUNS:
    q = energy(path)
    e = [v / 5.39e-4 for v in (q["E_inf"], *q["E_at_radii"])]
    m = "o" if grid == "medium" else "s"
    face = c if grid == "medium" else "white"
    a.plot(x, e[1:], m, color=c, mfc=face, ms=7, label=f"{name}, {grid} grid: {e[0]:.3f}")
    a.plot([0], e[:1], m, color=c, mfc=face, ms=9, clip_on=False, zorder=5)
a.set(title="Energy over the published energy\non five spheres, and carried to infinity (at the left)", xlabel="1 / distance (0 = infinity)", ylabel="share", xlim=(0, 0.041), ylim=(0.965, 1.11))
a.legend(frameon=False, fontsize=9, loc="upper left")
b.axhline(0.99946, color=SOFT, lw=0.8)
b.text(181, 0.99960, "expected", ha="right", color=SOFT, fontsize=9)
for name, grid, path, c in RUNS:
    if name == "Roemer":
        f = h5py.File(D + ("coarse_horizon/ours/coarse_horizon.h5" if grid == "coarse" else "medium/ours/medium.h5"))
        h = f[sorted(k for k in f if k.startswith("horizon"))[-1]]
    else:
        h = h5py.File(path)["horizon"]
    t, m = h["t"][:], h["M_irr"][:]
    s = (t >= 100) & np.isfinite(m) & (m > 0)
    b.plot(t[s], m[s], "-" if grid == "medium" else "--", color=c, lw=2, label=f"{name}, {grid} grid")
b.set(title="Mass of the final hole\n(irreducible)", xlabel="time, in M", xlim=(100, 181), ylim=(0.984, 1.001))
b.legend(frameon=False, fontsize=9, loc="lower left")
fig.tight_layout()
fig.savefig(sys.argv[2], dpi=130)
