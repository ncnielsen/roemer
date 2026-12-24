"""The catalogue's modes for judge_q2_cce.py: sxs_modes.py OUT.npz [SXS:BBH:2425/Lev3] (needs the `sxs` package)."""
import sys

import numpy as np
import sxs

h = sxs.load(sys.argv[2] if len(sys.argv) > 2 else "SXS:BBH:2425/Lev3", extrapolation="N2").h
y = np.asarray(h.data)
np.savez(sys.argv[1], t=np.asarray(h.t), **{f"h_{l}_{m}": y[:, h.index(l, m)] for l, m in ((2, 2), (2, 1), (3, 3), (3, 2), (4, 4), (2, 0))})
