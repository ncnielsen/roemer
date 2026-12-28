"""saved.py CHECKPOINT: are all values of a saved state finite?"""
import sys
import h5py, numpy as np

bad = n = 0
with h5py.File(sys.argv[1], "r") as f:
    for k, d in f.items():
        if isinstance(d, h5py.Dataset) and d.dtype.kind == "f": n += 1; bad += not np.isfinite(d[()]).all()
print(sys.argv[1], f"{n} fields,", f"{bad} NOT FINITE" if bad or not n else "all finite", flush=True)
