"""Roemer's start fields into a file of start data of the Einstein Toolkit: fill.py ROEMER_FIELDS.h5 GRID_FOLDER OUT.h5
ROEMER_FIELDS: the output at t = 0 of start.toml, whose boxes have the Toolkit's points and more. GRID_FOLDER/*.h5: any start data on the wanted grid, written by the Toolkit. gamma = gt / chi, K_ij = (At + gt K / 3) / chi."""
import glob, os, sys
import h5py, numpy as np

src, grid, out = sys.argv[1:4]; f = h5py.File(src); B = {round(float(g.attrs["spacing"]), 9): g for g in f.values() if hasattr(g, "attrs") and "spacing" in g.attrs}
assert float(f.attrs["time"]) == 0; worst = 0.0


def take(name, o, h, n):
    g = B[round(h, 9)]; s = (np.asarray(o) - g.attrs["origin_xyz"]) / h; i = np.rint(s).astype(int); assert abs(s - i).max() < 1e-6 and i.min() >= 0
    comp = name.startswith("beta_"); a = g["beta" if comp else name]
    v = a[i[2]:i[2] + n[2], i[1]:i[1] + n[1], i[0]:i[0] + n[0]]; v = v[..., "xyz".index(name[-1])] if comp else v; assert v.shape == tuple(n[::-1]); return v


with h5py.File(out, "w") as w:
    for p in sorted(glob.glob(grid + "/*.h5")):
        v = os.path.basename(p)[:-3]
        with h5py.File(p) as q:
            for d in q:
                if d.startswith("Parameters"):
                    if d not in w: q.copy(d, w)
                    continue
                q.copy(d, w); D = w[d]; o, h, n = D.attrs["origin"], float(D.attrs["delta"][0]), D.shape[::-1]; T = lambda k: take(k, o, h, n)
                if v == "alp": x = T("alpha")
                elif v.startswith("beta"): x = T("beta_" + v[4])
                else:
                    ij = v[1:]; x = (T("gt_" + ij) if v[0] == "g" else T("At_" + ij) + T("gt_" + ij) * T("K") / 3) / T("chi")
                assert np.isfinite(x).all(); D[...] = x
print("written", out)
