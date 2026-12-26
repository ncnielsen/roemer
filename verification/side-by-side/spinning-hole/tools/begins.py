"""Where and when the errors begin to grow, by ../PLAN.md section 5.
begins.py ours FOLDER...      folders with shells.csv and places.csv
begins.py spectre RUN...      folders with Reductions.h5"""
import csv, os, sys
import numpy as np


def ours(folder):
    S = {}
    for f in ("shells", "places"):
        for q in csv.DictReader(open(os.path.join(folder, f + ".csv"))):
            if int(q["points"]):
                S.setdefault((f, q["group"]), []).append((float(q["t"]), float(q["constraint2"]) ** 0.5, float(q["metric_error2"]) ** 0.5))
    return {k: np.array(v).T for k, v in S.items()}


def spectre(folder):
    import h5py
    S = {}
    with h5py.File(os.path.join(folder, "Reductions.h5")) as f:
        for k in ["Outside"] + [f"Shell{i}" for i in range(5)]:
            d, L = f[k + ".dat"][()], [str(x) for x in f[k + ".dat"].attrs["Legend"]]
            col = lambda n: d[:, next(i for i, x in enumerate(L) if n in x)]
            o = np.argsort(d[:, 0]); S[("shells", k)] = np.array([col("Time"), col("GaugeConstraint"), col("Error(SpacetimeMetric)"), col("ThreeIndex"), col("FourIndex")])[:, o]
    return S


def begin(t, y, end):
    """start of the first window of 20M from which on every window's mean stays above 1.5 times the mean over 100M to 200M"""
    base = y[(t >= 100) & (t <= 200)].mean()
    starts = np.arange(100, end - 19, 20)
    above = [y[(t >= a) & (t < a + 20 + (a + 20 >= end))].mean() > 1.5 * base for a in starts]
    n = len(above)
    while n and above[n - 1]: n -= 1
    return starts[n] if n < len(starts) else None


if __name__ == "__main__":
    for p in sys.argv[2:]:
        S = dict(ours=ours, spectre=spectre)[sys.argv[1]](p); end = max(v[0][-1] for v in S.values()); print(f"\n{os.path.basename(os.path.normpath(p))}, to t = {end:g}: mean from 100M to 200M, growth to the last 100M in %, begins at")
        for k, v in S.items():
            line = f"  {k[1]:12}"
            for name, y in zip(("constraint", "metric", "three-index", "four-index"), v[1:]):
                a, b = y[(v[0] >= 100) & (v[0] <= 200)].mean(), y[v[0] >= end - 100].mean()
                line += f" | {name} {a:.2e} {100 * (b / a - 1):+8.1f}  {begin(v[0], y, end)}"
            print(line)
