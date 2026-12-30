"""The central density from GR-Athena++'s slices next to z = 0: centre(FOLDER, H, TAG) -> t, rho.
FOLDER/star.TAG.*.athdf (hydro.prim, density first), H the finest spacing. The star's centre lies between eight points: the mean of
the four nearest cells of the finest level in the plane z = H/2, as in star-two-levels/tools/judge.py. A time written twice counts once."""
import glob, os
import h5py, numpy as np


def centre(folder, h, tag="out2"):
    d = {}
    for f in sorted(glob.glob(os.path.join(folder, f"star.{tag}.*.athdf"))):
        with h5py.File(f) as q:
            rho, x, y, z, lev = q["hydro"][0, :, 0], q["x1v"][()], q["x2v"][()], q["x3v"][()], q["Levels"][()]
            v = []
            for b in np.where(lev == lev.max())[0]:
                i, j = (abs(abs(a) - h / 2) < 1e-6 for a in (x[b], y[b]))
                if i.any() and j.any():
                    assert abs(z[b] - h / 2).max() < 1e-6, f"{f}: the slice is not at z = {h / 2}"
                    v += list(rho[b][np.ix_(j, i)].ravel())
            assert len(v) >= 4 and np.isfinite(v).all(), f"{f}: no finite cells next to the centre at spacing {h}"
            d[float(q.attrs["Time"])] = float(np.mean(v))
    assert d, f"no star.{tag}.*.athdf in {folder}"
    t = np.array(sorted(d))
    return t, np.array([d[k] for k in t])
