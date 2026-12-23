"""Stage S2 analysis (docs/plan_shells.md, Section 6): python3 tools/shell_orders.py [n1,n2,n3 ...] (default 8,12,16 12,16,24)

Reads results/shells/runs/<test>_<variant>_n<n>.csv and prints markdown tables:
stability: the largest energy error in the last 21M over the largest in the 21M that end at half time (mark: at most 2; the
earlier rounds' 1.41 is shown by a star); orders: root mean square in time over the second half of the common run time, per
pair and least squares, for the energy error and the far error, and the range of the finest pair's instantaneous order.
"""
import glob
import os
import re
import sys

import numpy as np

R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "shells", "runs")
SWING = 21.0


def load(p):
    rows, status = [], ""
    for line in open(p):
        if line.startswith("#"):
            status = line[2:].strip()
        elif not line.startswith("t,"):
            rows.append([float(x) for x in line.split(",")])
    return np.array(rows), status


def ratio(d):
    t, e = d[:, 0], d[:, 1]
    T = t[-1]
    if T < 2 * SWING:
        return np.nan
    a = e[(t > T / 2 - SWING) & (t <= T / 2)].max()
    return e[t > T - SWING].max() / a


runs = {}
for f in glob.glob(os.path.join(R, "*.csv")):
    m = re.match(r"(t\w+)_(v\d)_n(\d+)\.csv", os.path.basename(f))
    if m:
        runs[(m[1], m[2], int(m[3]))] = load(f)

print("| test | variant | grid | end | energy error at half time, end | ratio | largest error on the shell at the end | stable |\n|---|---|---|---|---|---|---|---|")
for k in sorted(runs):
    d, s = runs[k]
    r = ratio(d)
    half = d[np.argmin(abs(d[:, 0] - d[-1, 0] / 2)), 1]
    ok = "**no**, " + s if "stopped" in s else ("too short" if np.isnan(r) else ("yes" if r <= 1.41 else "yes*" if r <= 2 else "**no**"))
    print(f"| {k[0]} | {k[1]} | M/{k[2]} | {d[-1, 0]:.0f}M | {half:.2e}, {d[-1, 1]:.2e} | {r:.2f} | {d[-1, 3]:.2e} | {ok} |")

for trio in [tuple(map(int, a.split(","))) for a in sys.argv[1:]] or [(8, 12, 16), (12, 16, 24)]:
    print(f"\nOrders on M/{trio[0]}, M/{trio[1]}, M/{trio[2]}\n\n| test | variant | second half of | measure | errors | order, coarse pair | order, fine pair | least squares | fine pair at single times |\n|---|---|---|---|---|---|---|---|---|")
    for t, v in sorted({k[:2] for k in runs}):
        if not all((t, v, n) in runs for n in trio):
            continue
        ds = [runs[(t, v, n)][0] for n in trio]
        T = min(d[-1, 0] for d in ds)
        for c, name in ((1, "energy"), (2, "far")):
            e = [np.sqrt(np.mean(d[(d[:, 0] >= T / 2) & (d[:, 0] <= T), c] ** 2)) for d in ds]
            o = [np.log(e[i] / e[i + 1]) / np.log(trio[i + 1] / trio[i]) for i in (0, 1)]
            ls = -np.polyfit(np.log(trio), np.log(e), 1)[0]
            i = [d[(d[:, 0] >= T / 2) & (d[:, 0] <= T), c] for d in ds[1:]]
            inst = np.log(i[0] / i[1]) / np.log(trio[2] / trio[1])
            print(f"| {t} | {v} | {T:.0f}M | {name} | {', '.join(f'{x:.2e}' for x in e)} | {o[0]:.2f} | {o[1]:.2f} | {ls:.2f} | {inst.min():.2f} to {inst.max():.2f} |")
