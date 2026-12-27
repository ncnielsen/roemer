#!/usr/bin/env python3
"""results/outer_edge.png and the numbers beside section 14: figure_edge.py RATE.h5 SOMMERFELD.h5"""
import os, sys
import h5py, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
a, b = (h5py.File(p) for p in sys.argv[1:3])
for n, f in (("rate", a), ("sommerfeld", b)):
    for k in ("horizon_2", "horizon_3"):
        h = f[k]; w = h["t"][:] >= 250; print(f"{n} {k}: mass {np.nanmin(h['M_H'][w]):.5f} to {np.nanmax(h['M_H'][w]):.5f}, spin {np.nanmin(h['chi'][w]):.5f} to {np.nanmax(h['chi'][w]):.5f}")
    s = f["track"]; d = np.sqrt(sum((s[q + "1"][:] - s[q + "2"][:]) ** 2 for q in "xyz")); i = np.argmax(d < .5)
    print(f"{n}: the holes are 0.5 apart at t = {np.interp(-.5, -d[:i + 1], s['t'][:i + 1]):.4f}")
for q in ("H_rms", "M_rms"):
    x, y = a["constraints"][q][:], b["constraints"][q][:]; print(f"constraint {q}: largest relative difference {abs(y / x - 1).max():.1e}")
fig, ax = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True)
x, y = a["waves_4"], b["waves_4"]; t = x["t"][:]
for r, c in ((50, "#2a78d6"), (70, "#eb6834")):
    g = lambda s: s[f"r{r}_l2m2_re"][:] + 1j * s[f"r{r}_l2m2_im"][:]
    top = abs(g(x)).max(); d = abs(g(x) - g(y)) / top
    ax[0].semilogy(t, np.maximum(abs(g(x)) / top, 1e-9), color=c, lw=1, alpha=.45); ax[0].semilogy(t, np.maximum(d, 1e-9), color=c, lw=2, label=f"r = {r}: difference (pale: the wave)")
    print(f"r = {r}: difference largest {d.max():.1e} at t = {t[np.argmax(d)]:g}")
ax[0].set_ylim(1e-9, 400); ax[0].set_ylabel("Ψ₄ (2,2) over its peak"); ax[0].legend(frameon=False, loc="upper left"); ax[0].set_title("The wave", fontsize=10)
s, z = a["track"], b["track"]; T = s["t"][:]; e = np.sqrt(sum((s[q + "1"][:] - z[q + "1"][:]) ** 2 for q in "xyz")); w = T <= 165
for q in (50, 100, 125, 150, 165): print(f"path of hole 1, t = {q}: {e[np.searchsorted(T, q)]:.1e} apart")
ax[1].semilogy(T[w], np.maximum(e[w], 1e-17), color="#1baf7a", lw=2); ax[1].set_ylabel("distance between the two runs"); ax[1].set_title("The path of one hole, until the merger", fontsize=10)
for q in ax: q.set_xlabel("t"); q.spines[["top", "right"]].set_visible(False); q.grid(axis="y", color="#e1e0d9", lw=.6)
fig.suptitle("The known binary with either condition at the outer edge (165): the two runs differ by 4·10⁻⁴ of the peak at most", fontsize=11)
fig.savefig(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "outer_edge.png"), dpi=140)
