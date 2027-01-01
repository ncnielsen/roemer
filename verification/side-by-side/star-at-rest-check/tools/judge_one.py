"""judge_one.py FOLDER: the word for each setting turned back alone (../PLAN.md, section 13). FOLDER holds r0375.h5 and the runs' files; needs h5py. judge_one.py test: on made-up numbers."""
import os, sys
import numpy as np
MS = 4.925490947e-3
def mean(path):
    import h5py
    with h5py.File(path) as f: g = f["fluid"]; t, r = g["t"][:] * MS, g["rho_c"][:]
    assert t[-1] >= 4.9, path
    return float((r / r[0] - 1)[(t >= 3.5) & (t <= 4.9)].mean())
def word(m, passing, default):
    x = (m - passing) / (default - passing); return x, "carries it" if x >= 0.6 else "does not" if x <= 0.2 else "takes part"
if sys.argv[1] == "test":
    assert word(-0.03, 0.006, -0.03)[1] == "carries it" and word(0.005, 0.006, -0.03)[1] == "does not" and word(-0.01, 0.006, -0.03)[1] == "takes part"; print("ok"); sys.exit()
F = sys.argv[1]; p, d = mean(F + "/r0375.h5"), mean(F + "/default.h5"); print(f"mean density, 3.5 to 4.9 ms: passing {p:+.3%}, default {d:+.3%}")
for n in ("limiter", "edge", "dissipation", "floor"):
    if os.path.exists(f"{F}/{n}.h5"): m = mean(f"{F}/{n}.h5"); print(f"{n}: {m:+.3%}, {word(m, p, d)[0]:.2f} of the way back: {word(m, p, d)[1]}")
