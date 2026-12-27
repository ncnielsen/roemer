"""results/growth.png and results/maps.png: figures.py SPECTRE_RUNS OUR_MAPS      (folders with A_coarse.. B_third, and with low and medium)
growth: the gauge constraint against time. maps: the same on the plane y = 0 at 200, 500 and 1000M, SpECTRE's run B with 11 points and our middle grid."""
import os, sys
import h5py, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from scipy.interpolate import LinearNDInterpolator
from scipy.spatial import Delaunay
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import begins
W, O = sys.argv[1:3]
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
mean = lambda t, y: (np.arange(10, 1000, 20), [y[(t >= a) & (t < a + 20)].mean() for a in np.arange(0, 1000, 20)])
tidy = lambda a: (a.spines[["top", "right"]].set_visible(False), a.grid(axis="y", color="#e1e0d9", lw=.6))

fig, ax = plt.subplots(1, 3, figsize=(12, 4), sharex=True, constrained_layout=True)
for a, run, title in ((ax[0], "A", "SpECTRE A: exact edge, our damping"), (ax[1], "B", "SpECTRE B: exact edge, its own damping")):
    for g, c in (("coarse", "#1baf7a"), ("fine", "#eb6834"), ("third", "#2a78d6")):
        p = os.path.join(W, f"{run}_{g}")
        if not os.path.exists(p + "/Reductions.h5") or (S := begins.spectre(p)["shells", "Outside"])[0][-1] < 999: continue
        x, y = mean(*S[:2]); a.semilogy(x, y / np.mean(y[5:10]), color=c, lw=2, label=dict(coarse="coarse", fine="fine", third="finest, 11 points")[g])
    a.set_title(title, fontsize=10)
for f, c, n in (("low", "#1baf7a", "coarse"), ("medium", "#eb6834", "middle")):
    S = begins.ours(os.path.join(O, f)); k = [("shells", q) for q in ("2.1-4.2", "4.2-8.4", "8.4-16", "16-32")]
    t = S[k[0]][0]; x, y = mean(t, np.sqrt(sum(S[q][1] ** 2 for q in k))); ax[2].semilogy(x, y / np.mean(y[5:10]), color=c, lw=2, label=n)
ax[2].set_title("Roemer", fontsize=10)
for a in ax: a.set_xlabel("t (M)"); a.set_ylim(.7, 8); a.axhline(1.5, color="#52514e", lw=1, ls=":"); a.legend(frameon=False, loc="upper left"); tidy(a); a.set_yticks([1, 2, 5], ["1", "2", "5"]); a.minorticks_off()
ax[0].text(10, 1.53, "grows, from here", ha="left", fontsize=8, color="#52514e"); ax[0].set_ylabel("constraint from 2.1M to 32M,\nover its mean of 100M to 200M")
fig.savefig(out + "/growth.png", dpi=140); plt.close(fig)

times = (200, 500, 1000); fig, ax = plt.subplots(2, 3, figsize=(11, 6.8), constrained_layout=True)
q = np.linspace(-24, 24, 481); X, Z = np.meshgrid(q, q); R = np.hypot(X, Z)
with h5py.File(os.path.join(W, "B_third", "Volume0.h5")) as f:
    g = f["VolumeData.vol"]; at = {float(g[i].attrs["observation_value"]): i for i in g if i.startswith("Obs")}
    for a, t in zip(ax[0], times):
        o = g[at[t]]; P = np.stack([o[f"InertialCoordinates_{c}"][:] for c in "xyz"], 1)
        near = abs(P[:, 1]) < .35 * np.linalg.norm(P, axis=1); P = P[near]; _, one = np.unique(np.round(P, 6), axis=0, return_index=True); tri = Delaunay(P[one])      # the file's order of the points changes with time
        v = np.log10(np.maximum(o["PointwiseL2Norm(GaugeConstraint)"][:][near][one], 1e-30)); V = 10 ** LinearNDInterpolator(tri, v)(X, 0 * X, Z); V[R < 2.1] = np.nan
        i0 = a.pcolormesh(X, Z, V, norm=LogNorm(1e-13, 1e-8), cmap="Blues", shading="auto", rasterized=True); a.set_title(f"SpECTRE B, finest, {t}M", fontsize=10)
for a, t in zip(ax[1], times):
    for l, (x0, h) in enumerate(((-32, 16 / 15), (-16, 8 / 15), (-8, 4 / 15), (-4, 2 / 15))):
        u = np.load(os.path.join(O, "medium", f"fields_{l}_{t:04d}.npy"), mmap_mode="r")[:, 30, :, 10:]; x = x0 + h * np.arange(61)
        V = np.sqrt((np.asarray(u) ** 2).sum(-1)); A, B = np.meshgrid(x, x, indexing="ij"); V[np.hypot(A, B) < 2.1] = np.nan
        w = x[np.isfinite(V[:, 5:-5]).any(1)]
        if l: a.fill_between([w[0], w[-1]], w[0], w[-1], color="white", lw=0)
        a.pcolormesh(x, x, V.T, norm=LogNorm(1e-8, 1e-3), cmap="Blues", shading="nearest", rasterized=True)
    a.set_title(f"Roemer, middle grid, {t}M", fontsize=10); i1 = a.collections[-1]
for a in ax.flat: a.set_aspect("equal"); a.set_xlim(-24, 24); a.set_ylim(-24, 24); a.set_xlabel("x (M)"); a.set_ylabel("z (M)")
for r, i in ((0, i0), (1, i1)): fig.colorbar(i, ax=ax[r], label="gauge constraint", extend="both")
fig.savefig(out + "/maps.png", dpi=130)
