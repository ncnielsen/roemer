"""saved.py CHECKPOINT: are all values of a saved state finite?
Counted apart, because the program itself fills them with not-finite values at the start and never uses them here: the unused centres 1 to 9 of the regridding, their radii (of centre 0 the unused levels), and the surfaces' two estimates."""
import re, sys
import h5py, numpy as np

unused = re.compile(r"(CARPETREGRID2::(old_)?(position_[xyz]|radius(_[xyz])?)\[\d+\]|SPHERICALSURFACE::sf_delta_(phi|theta)_estimate\[0\])")
bad = []; n = book = 0
with h5py.File(sys.argv[1], "r") as f:
    for k, d in f.items():
        if isinstance(d, h5py.Dataset) and d.dtype.kind == "f":
            n += 1
            if not np.isfinite(d[()]).all():
                if unused.match(k): book += 1
                else: bad.append(k)
print(sys.argv[1], f"{n} fields, {book} unused book-keeping entries not finite,", f"{len(bad)} OTHERS NOT FINITE, first {bad[0]}" if bad or not n else "all others finite", flush=True)
