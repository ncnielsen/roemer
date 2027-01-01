"""The growth of the gauge wave's scale (PLAN.md, next plan): growth.py TABLE.csv AMPLITUDE ..., pairs of a table of `new_checks gauge` and its amplitude.

If the error is a common factor of the whole wave, g_xx = s(t) (1 - H), then the largest error is (s - 1)(1 + A) and rms/largest = sqrt(1 + A^2/2)/(1 + A)."""
import csv
import math
import sys


def growth(rows, amplitude, t):
    r = next(r for r in rows if abs(float(r["t"]) - t) < 1e-6)
    largest, rms = float(r["linf_gxx"]), float(r["l2_gxx"])
    shape = rms / largest / (math.sqrt(1 + amplitude**2 / 2) / (1 + amplitude))
    return math.log(1 + largest / (1 + amplitude)) / t**2, shape


if __name__ == "__main__":
    for path, a in zip(sys.argv[1::2], sys.argv[2::2]):
        rows = list(csv.DictReader(l for l in open(path) if not l.startswith("#")))
        times = [t for t in (50, 100, 200, 500, 1000) if t <= float(rows[-1]["t"])]
        print(path, *(f"t={t}: ln s/t^2 = {g:.3e}, shape {q:.4f}" for t in times for g, q in [growth(rows, float(a), t)]), sep="\n   ")
