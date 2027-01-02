#!/usr/bin/env python3
"""Two ways of calculating gravity inside the stars, side by side: the density in the orbital plane. merger_pair_film.py LEFT_fields RIGHT_fields OUTDIR (one PNG a frame)"""
import glob, os, sys
import h5py, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from multiprocessing import Pool
L, R, OUT = sys.argv[1:4]; os.makedirs(OUT, exist_ok=True)
MS = 4.925491e-3; KM = 1.476625; RHO = 6.1758e17     # solar mass in ms, km and g/cm^3
HALF = 30.0                                           # half-width shown, solar masses
def image(path):
    f = h5py.File(path); g = np.linspace(-HALF, HALF, 480); img = np.zeros((480, 480)); t = float(f.attrs["time"])
    for k in sorted(f):                               # coarse first, finer boxes over it
        if not isinstance(f[k], h5py.Group) or "rho" not in f[k]: continue
        b = f[k]; rho = b["rho"][0]; x0, y0, d = meta(f, b, k)
        ix = (g - x0) / d; iy = (g - y0) / d; ok = lambda i, n: (i >= 0) & (i <= n - 1)
        mx, my = ok(ix, rho.shape[1]), ok(iy, rho.shape[0])
        if mx.any() and my.any():
            jx, jy = np.rint(ix[mx]).astype(int), np.rint(iy[my]).astype(int)
            img[np.ix_(my, mx)] = rho[np.ix_(jy, jx)]
    return t, img
def meta(f, b, k):
    a = dict(b.attrs)
    o, s = a["origin_xyz"], a["spacing"]
    return float(o[0]), float(o[1]), float(np.atleast_1d(s)[0])
def frame(i):
    fig = plt.figure(figsize=(12.8, 7.2), dpi=100, facecolor="#0e1116"); last = None
    for n, (d, title) in enumerate(((L, "usual gravity inside the stars"), (R, "more accurate gravity inside the stars"))):
        t, img = image(f"{d}/{i:06d}.h5"); ax = fig.add_axes([0.05 + 0.44 * n, 0.12, 0.42, 0.7466]); e = HALF * KM
        last = ax.imshow(np.log10(np.maximum(img * RHO, 1e9)), origin="lower", extent=(-e, e, -e, e), cmap="inferno", vmin=10.5, vmax=15.2, interpolation="bilinear")
        ax.set_title(title, color="white", fontsize=15, pad=8); ax.tick_params(colors="#b8c0cc", labelsize=10); ax.set_xlabel("km", color="#b8c0cc")
        if n: ax.set_yticklabels([])
        for s in ax.spines.values(): s.set_color("#3a414d")
    c = fig.colorbar(last, cax=fig.add_axes([0.925, 0.12, 0.014, 0.7466])); c.ax.tick_params(colors="#b8c0cc", labelsize=10); c.set_ticks([11, 12, 13, 14, 15]); c.set_ticklabels(["10$^{11}$", "10$^{12}$", "10$^{13}$", "10$^{14}$", "10$^{15}$"]); c.set_label("density, g/cm³", color="#b8c0cc")
    fig.text(0.05, 0.945, f"{t * MS:5.2f} ms", color="white", fontsize=17); fig.savefig(f"{OUT}/{i:04d}.png", facecolor=fig.get_facecolor()); plt.close(fig)
if __name__ == "__main__":
    n = min(len(glob.glob(f"{d}/*.h5")) for d in (L, R))
    which = [int(a) for a in sys.argv[4:]] or range(n)
    with Pool(10) as p: p.map(frame, which)
    print(n, "frames")
