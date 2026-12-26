"""Our own Psi4 (l = 2, m = 0 and l = 4, m = 0, 4 of the series) beside psi4.py on our saved whole states: check_our_psi4.py STATES_FOLDER RUN.h5 LEVEL_SPACING"""
import glob, os, re, sys
import h5py, numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from psi4 import FIELDS, psi4_modes, sample_from_blocks

OURS = [n if n in ("chi", "K") else ("gt_" if n[0] == "g" else "At_") + n[1:] for n in FIELDS]
w = h5py.File(sys.argv[2], "r")["waves"] if os.path.exists(sys.argv[2]) else None
for p in sorted(glob.glob(os.path.join(sys.argv[1], "*.h5"))):
    with h5py.File(p) as f:
        t = float(f.attrs["time"])
        if t == 0:
            continue
        B = [(g.attrs["origin_xyz"], float(g.attrs["spacing"]), np.stack([g[n][:] for n in OURS])) for g in f.values() if "chi" in g]
    s = sample_from_blocks([b for b in B if b[1] > 0.6 * float(sys.argv[3])])  # the level that holds the spheres, not the finer one
    for r in (25, 30, 35, 40):
        m = psi4_modes(s, r, (0, 0, 0), float(sys.argv[3]), lmax=4)
        line = f"t = {t:g}, r = {r}:"
        for l, k in ((2, 0), (4, 0), (4, 4)):
            line += f"  l={l} m={k}: psi4.py {-m[l, k].real:+.3e}"
            if w is not None:
                i = np.argmin(abs(w["t"][:] - t))
                line += f" own {w[f'r{r}_l{l}m{k}_re'][i]:+.3e}"
        print(line, flush=True)
