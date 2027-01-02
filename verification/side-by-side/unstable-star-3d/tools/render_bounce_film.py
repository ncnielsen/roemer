#!/usr/bin/env python3
"""An unstable star swells and swings: the density in a plane and at the centre. render_bounce_film.py RUN.h5 FIELDS OUTDIR [frame ...]"""
import glob, os, sys
import h5py, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from multiprocessing import Pool
RUN, F, OUT = sys.argv[1:4]; os.makedirs(OUT, exist_ok=True)
MS = 4.925491e-3; KM = 1.476625; RHO = 6.1758e17      # solar mass in ms, km and g/cm^3
HALF = 30.0                                            # half-width shown, solar masses
g = h5py.File(RUN)["fluid"]; T, C = g["t"][:] * MS, g["rho_c"][:] / g["rho_c"][0]
LOW, HIGH = [0.39065, 0.2824, 0.226, 0.2028], [0.45065, 0.3424, 0.286, 0.2628]   # the criteria of the check
i0 = [i for i in range(1, len(T) - 1) if T[i] > 0.6 and C[i] == C[abs(T - T[i]) < 0.3].max()][:4]
def image(path):
    f = h5py.File(path); x = np.linspace(-HALF, HALF, 640); img = np.zeros((640, 640))
    for k in sorted(k for k in f if isinstance(f[k], h5py.Group) and "rho" in f[k]):   # finer boxes over coarser ones
        b = f[k]; rho = b["rho"][0]; o, d = b.attrs["origin_xyz"], float(b.attrs["spacing"])
        ix, iy = np.rint((x - o[0]) / d).astype(int), np.rint((x - o[1]) / d).astype(int)
        mx, my = (ix >= 0) & (ix < rho.shape[1]), (iy >= 0) & (iy < rho.shape[0])
        img[np.ix_(my, mx)] = rho[np.ix_(iy[my], ix[mx])]
    return float(f.attrs["time"]) * MS, img
def frame(i):
    t, img = image(f"{F}/{i:06d}.h5"); e = HALF * KM; grey = "#b8c0cc"
    fig = plt.figure(figsize=(12.8, 7.2), dpi=100, facecolor="#0e1116")
    a = fig.add_axes([0.05, 0.12, 0.42, 0.7466]); m = a.imshow(np.log10(np.maximum(img * RHO, 1e5)), origin="lower", extent=(-e, e, -e, e), cmap="inferno", vmin=9, vmax=15.7, interpolation="bilinear")
    a.set_title("density in a plane through the centre", color="white", fontsize=14, pad=8); a.set_xlabel("km", color=grey)
    c = fig.colorbar(m, cax=fig.add_axes([0.48, 0.12, 0.012, 0.7466])); c.set_ticks([9, 11, 13, 15]); c.set_ticklabels(["10$^{9}$", "10$^{11}$", "10$^{13}$", "10$^{15}$"]); c.set_label("g/cm³", color=grey); c.ax.tick_params(colors=grey)
    b = fig.add_axes([0.61, 0.12, 0.36, 0.7466], facecolor="#0e1116"); k = T <= t
    b.plot(T, C, color="#3a414d", lw=1); b.plot(T[k], C[k], color="#ffb347", lw=2)
    for n, j in enumerate(i0): b.fill_between([T[j] - 0.12, T[j] + 0.12], LOW[n], HIGH[n], color="#5aa9e6", alpha=0.45, lw=0, label="height allowed by the papers" if n == 0 else None)
    b.set_xlim(0, T[-1]); b.set_ylim(0, 1.05); b.set_xlabel("time, ms", color=grey); b.set_title("density at the centre, compared with the start", color="white", fontsize=14, pad=8); b.grid(color="#232a35", lw=0.6)
    b.legend(facecolor="#0e1116", edgecolor="#3a414d", labelcolor=grey, loc="upper right", fontsize=11)
    for x in (a, b):
        x.tick_params(colors=grey, labelsize=10)
        for s in x.spines.values(): s.set_color("#3a414d")
    fig.text(0.05, 0.945, f"{t:4.2f} ms", color="white", fontsize=17); fig.savefig(f"{OUT}/{i:04d}.png", facecolor=fig.get_facecolor()); plt.close(fig)
if __name__ == "__main__":
    n = len(glob.glob(F + "/*.h5")); which = [int(a) for a in sys.argv[4:]] or range(n)
    with Pool(10) as p: p.map(frame, which)
    print(n, "frames")
