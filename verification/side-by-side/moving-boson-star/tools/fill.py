"""The star of star.py into a file of start data of the Einstein Toolkit: fill.py moving|rest GRID_FOLDER OUT.h5
GRID_FOLDER/*.h5: empty space on the wanted grid, written by the Toolkit with write_*.par. Its field is Roemer's over sqrt 2, its Kphi is -Pi/2 of its own field (its documentation, ScalarEvolve)."""
import glob, os, sys
import h5py, numpy as np
from star import Star, moving

START = (-16.0, -12.0, 0.0); VELOCITY = (0.08, 0.06, 0.0)
kind, grid, out = sys.argv[1:4]; assert kind in ("moving", "rest")
star = Star(0.05); where = START if kind == "moving" else (0.0, 0.0, 0.0); v = VELOCITY if kind == "moving" else (0.0, 0.0, 0.0); cache = {}


def fields(o, h, n):
    key = (tuple(np.round(o, 9)), tuple(np.round(h, 9)), n)
    if key not in cache:
        cache.clear(); D = {k: np.empty(n) for k in ("gxx gxy gxz gyy gyz gzz kxx kxy kxz kyy kyz kzz alp betax betay betaz phi1 phi2 Kphi1 Kphi2").split()}
        y, x = np.meshgrid(o[1] + h[1] * np.arange(n[1]), o[0] + h[0] * np.arange(n[2]), indexing="ij")
        for k in range(n[0]):
            g, K, al, be, phi, Pi = moving(star, np.stack([x, y, np.full_like(x, o[2] + h[2] * k)]), v, where)
            for a in range(3):
                D["beta" + "xyz"[a]][k] = be[a]
                for b in range(a, 3): D["g" + "xyz"[a] + "xyz"[b]][k] = g[a, b]; D["k" + "xyz"[a] + "xyz"[b]][k] = K[a, b]
            D["alp"][k] = al; D["phi1"][k], D["phi2"][k] = phi.real / 2**0.5, phi.imag / 2**0.5; D["Kphi1"][k], D["Kphi2"][k] = -Pi.real / 8**0.5, -Pi.imag / 8**0.5
        cache[key] = D
    return cache[key]


paths = {os.path.basename(p)[:-3]: h5py.File(p) for p in sorted(glob.glob(grid + "/*.h5")) if "checkpoint" not in p}
with h5py.File(out, "w") as w:
    names = [d for d in next(iter(paths.values())) if not d.startswith("Parameters")]
    for q in paths.values():
        for d in q:
            if d.startswith("Parameters"):
                if d not in w: q.copy(d, w)
    for tail in [d.split(" ", 1)[1] for d in names]:                    # one box at a time, all variables
        for var, q in paths.items():
            d = next(k for k in q if k.endswith(" " + tail)); q.copy(d, w); D = w[d]; F = fields(D.attrs["origin"], D.attrs["delta"], D.shape)
            assert var in F and np.isfinite(F[var]).all(), var
            D[...] = F[var]
print("written", out, "with", len(paths), "fields on", len(names), "boxes")
