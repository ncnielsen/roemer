"""Per case: average/lambda at 100 M, difference from the exact value, change from 80 to 100 M.

    python3 judge.py [FOLDER]
A table with no row at 100 M is read by a straight line between its rows at 99.2
and 100.8 M.  A table that ends earlier is judged at its last row and says so.
"""
import glob
import os
import sys
import numpy as np
from exact import modes, quadrature

folder = sys.argv[1] if len(sys.argv) > 1 else "results"
order = {n: i for i, n in enumerate("ABCDEF")}
files = sorted(glob.glob(os.path.join(folder, "*.csv")),
               key=lambda f: (order.get(os.path.basename(f)[:-4], 9), f))
known = {}
print(f"{'case':<20}{'spin':>5}{'time':>7}{'average':>12}{'exact':>12}{'diff %':>9}"
      f"{'80-100M %':>11}")
for f in files:
    with open(f) as fh:
        head = dict(w.split("=") for w in fh.readline()[1:].split())
    d = np.loadtxt(f, delimiter=",", skiprows=2, ndmin=2)
    a = float(head["a"])
    if a not in known:
        known[a] = quadrature(a)
        assert abs(known[a] - modes(a)[0]) < 1e-10
    ex = known[a]
    t = min(100.0, d[-1, 0])
    end = np.interp(t, d[:, 0], d[:, 1])
    change = f"{100 * (end / np.interp(80.0, d[:, 0], d[:, 1]) - 1):11.4f}" if t == 100 \
        else "  not there"
    done = f + ".done"
    note = ""
    if not os.path.exists(done):
        note = "  not finished"
    elif "blew" in open(done).read():
        note = "  blew up"
    print(f"{os.path.basename(f)[:-4]:<20}{a:5.2f}{t:7.1f}{end:12.7f}{ex:12.7f}"
          f"{100 * (end / ex - 1):9.4f}{change}{note}")
