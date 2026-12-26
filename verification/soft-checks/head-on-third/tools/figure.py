"""The figure of the third plan (../PLAN.md, section 4, D40): figure.py FOLDER_OF_RUNS OUT.png"""
import sys
import h5py, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from judge import ALL, FAR, PUBLISHED, energies, record

BLUE, ORANGE, INK, SOFT = "#257de0", "#f47230", "#191919", "#666666"
plt.rcParams.update({"font.size": 10, "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT, "axes.edgecolor": "#cccccc", "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(2, 2, figsize=(10.5, 7.4))
for j, (case, name) in enumerate((("equal", "Equal holes"), ("half", "Mass ratio 1/2, blind"))):
    fine, coarse = (f"{sys.argv[1]}/{case}_{g}.h5" for g in ("fine", "coarse"))
    a = ax[0, j]
    for p, c, lw, lab in ((coarse, ORANGE, 3.5, "coarse grid"), (fine, BLUE, 1.6, "fine grid")):
        with h5py.File(p) as f:
            s = record(f, 96)
            a.plot(s["t"][:], 60 * 1.0083**2 * s["r60_l2m0_re"][:] * 1e3, color=c, lw=lw, label=lab)
    a.set(title=f"{name}\nThe wave at r = 60, l = 2", xlabel="time, in M", xlim=(60, 200))
    a.legend(frameon=False, loc="upper left")
    b, P = ax[1, j], PUBLISHED[case]
    b.axhspan(0.97, 1.03, color="#eeeeee", lw=0)
    b.axhline(1, color=SOFT, lw=0.8)
    b.text(0.0405, 1.0, "published, ± 3 %", va="bottom", ha="right", color=SOFT, fontsize=9)
    x = np.array([1 / (r * (1 + 0.5 / r) ** 2) for r in ALL])
    b.plot(x, [energies(fine, (r,), 0).sum() / P for r in ALL], "o", color=BLUE, ms=7, label="read on one sphere")
    ends = ((FAR, 1, "D", BLUE, "line, r = 40 to 60 (judged)"), (ALL[:5], 1, "s", ORANGE, "line, r = 25 to 45"), (ALL, 2, "^", "#00b894", "parabola, all spheres"))
    for radii, order, m, c, lab in ends:
        e = energies(fine, radii, order).sum() / P
        b.plot([0], [e], m, color=c, ms=8, mec="white", mew=1, clip_on=False, zorder=5, label=f"{lab}: {e:.3f}")
    b.set(title="Energy over the published energy, fine grid", xlabel="1 / distance (0 = infinity)", xlim=(0, 0.041), ylim=(0.96, 1.105))
    b.legend(frameon=False, fontsize=9, loc="best")
ax[0, 0].set_ylabel("distance × Ψ₄ (× 10³)")
ax[1, 0].set_ylabel("share")
fig.tight_layout()
fig.savefig(sys.argv[2], dpi=130)
