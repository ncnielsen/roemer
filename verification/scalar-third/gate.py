"""Does a candidate meet the criterion?  Exit code 0 if it does.

    python3 gate.py FOLDER CANDIDATE coarse|all
coarse: the six runs at h = 0.1.  all: ten runs, and case A to 300 M.
"""
import os
import sys
import numpy as np
from exact import quadrature

LIMIT = 0.3
COARSE = ["A", "C", "E", "F", "A_half", "F_half"]
FINE = ["B", "D", "B_half", "F_fine_half"]


def read(path):
    with open(path) as fh:
        head = dict(w.split("=") for w in fh.readline()[1:].split())
    return float(head["a"]), np.loadtxt(path, delimiter=",", skiprows=2, ndmin=2)


folder, name, what = sys.argv[1:4]
ok = True
worst = 0.0
for case in COARSE + (FINE if what == "all" else []):
    f = os.path.join(folder, f"{name}_{case}.csv")
    if not os.path.exists(f) or not os.path.exists(f + ".done"):
        print(f"{name}_{case:<14} not there")
        ok = False
        continue
    a, d = read(f)
    if d[-1, 0] < 100:
        print(f"{name}_{case:<14} stopped at {d[-1, 0]:g} M")
        ok = False
        continue
    diff = 100 * (np.interp(100.0, d[:, 0], d[:, 1]) / quadrature(a) - 1)
    worst = max(worst, abs(diff))
    good = abs(diff) <= LIMIT
    ok &= bool(good)
    print(f"{name}_{case:<14} {diff:+8.4f} %  {'' if good else 'over the limit'}")
if what == "all":
    f = os.path.join(folder, f"{name}_A_long.csv")
    if os.path.exists(f) and os.path.exists(f + ".done"):
        a, d = read(f)
        long = d[-1, 0] >= 300
        late = d[(d[:, 0] > 100)]
        off = 100 * abs(late[:, 1] / quadrature(a) - 1).max() if len(late) else np.inf
        last = d[d[:, 0] > 199]
        move = max(100 * np.ptp(last[:, c]) / abs(last[:, c]).max() for c in (1, 2, 3)) \
            if len(last) else np.inf
        good = long and off <= LIMIT and move <= 0.1
        ok &= bool(good)
        print(f"{name}_A_long to {d[-1, 0]:g} M: largest difference after 100 M {off:.4f} %, "
              f"largest movement after 200 M {move:.4f} %  {'' if good else 'over the limit'}")
    else:
        print(f"{name}_A_long not there")
        ok = False
print(f"{name} ({what}): largest {worst:.4f} %, {'PASSED' if ok else 'FAILED'}")
sys.exit(0 if ok else 1)
