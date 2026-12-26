"""results/infinity_other_code.png: the (2,2) news of `fine` against the catalogue, from Roemer, from the other code and straight from the sphere (section 12). figure_infinity.py"""
import contextlib, io, os, runpy, sys
import h5py, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
here = os.path.dirname(os.path.abspath(__file__))
with contextlib.redirect_stdout(io.StringIO()):
    w = runpy.run_path(os.path.join(here, "where_infinity.py"))
W, M, tr, nr, tr0, pk, cmpf, rd = (w[k] for k in ("W", "M", "tr", "nr", "tr0", "pk", "cmpf", "rd"))
cmpf.__globals__["LO"] = -50
lin = lambda x, t, y: np.interp(x, t, y.real) + 1j * np.interp(x, t, y.imag)
g = np.arange(-150, 30, .1)
curves = [("Roemer, r = 70", "#2a78d6", "-", 2.6, *rd(W + "other_way/r70/ours.h5", "news", 2, 2)), ("SpECTRE's extraction, same sphere", "#eb6834", "--", 1.6, *rd(W + "other_way/r70/T1.h5", "news", 2, 2))]
curves = [(n, c, s, lw, t / M, y) for n, c, s, lw, t, y in curves] + [("Ψ₄ on the sphere r = 70, integrated once", "#1baf7a", "-", 1.6, w["tt"], w["N"])]
fig, ax = plt.subplots(2, 1, figsize=(8, 6), sharex=True, height_ratios=(1, 1.6), constrained_layout=True)
ax[0].plot(g, abs(lin(tr0 + g, tr, nr[2, 2])), color="#52514e", lw=1.6); ax[0].set_ylabel("|news (2,2)|, catalogue")
for n, c, s, lw, t, y in curves:
    t0 = pk(t, y)[0]; m, sh, ph = cmpf(t, y, t0, tr, nr[2, 2], tr0)
    a, b = lin(t0 + g, t, y), lin(tr0 + g + sh, tr, nr[2, 2])
    ax[1].plot(g, np.angle(a * np.conj(b) * np.exp(-1j * ph)), color=c, ls=s, lw=lw, label=n)
ax[1].axhline(0, color="#c3c2b7", lw=1); ax[1].set_ylabel("phase less the catalogue's (rad)"); ax[1].set_xlabel("time from the peak of the news (M)"); ax[1].legend(frameon=False, loc="best")
for q in ax:
    q.spines[["top", "right"]].set_visible(False); q.grid(axis="y", color="#e1e0d9", lw=.6)
fig.suptitle("The miss against the catalogue lies in the early part, whichever way the wave is read", fontsize=11)
fig.savefig(os.path.join(here, "..", "results", "infinity_other_code.png"), dpi=140)
