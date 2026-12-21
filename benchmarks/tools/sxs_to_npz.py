"""Convert one SXS waveform file (RPDMB or RPXMB, read with the sxs package) to .npz: t and the modes l = 2..4.
usage: sxs_to_npz.py FILE.h5 OUT.npz (one file per process: the sxs reader failed on a second file in one process)."""
import sys, numpy as np, sxs
p, out = sys.argv[1], sys.argv[2]
try: w = sxs.rpdmb.load(p)
except ValueError: w = sxs.rpxmb.load(p)
d = np.asarray(w.data); np.savez(out, t=np.asarray(w.t), **{f"l{l}m{m}": d[:, w.index(l, m)] for l in range(2, 5) for m in range(-l, l + 1)})
