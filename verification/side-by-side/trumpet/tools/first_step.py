"""Error of the conformal metric at the outer points of every box after the first coarsest step, t = 1.5M: first_step.py FOLDER_OF_exact_slice C NAME=PATH..."""
import glob, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import compare, exact_slice
C = float(sys.argv[2]); print("gt_xx minus the exact slice at t = 1.5M, in 1e-6, by the point's number counted from the middle of its box; Roemer's box ends at 32")
for a in sys.argv[3:]:
    n, p = a.split("=", 1); L = dict(compare.toolkit(p) if glob.glob(p + "/*.x.asc") else compare.roemer(p))[1.5]
    print(n + "\n    h  " + "".join(f"{i:8d}" for i in range(20, 33)))
    for h in sorted(L):
        x, v = L[h]; r = np.sqrt((x - C) ** 2 + 2 * C**2); q, m = np.asarray(exact_slice.exact(np.maximum(r, 1e-3))["q"]), (x - C) / r
        e = {int(round(k)): 1e6 * w for k, w in zip(x / h, v - (q ** (-2 / 3) + (q ** (4 / 3) - q ** (-2 / 3)) * m**2))}
        print(f"{h:7.4f}" + "".join(f"{e.get(i, np.nan):8.2f}" for i in range(20, 33)))
