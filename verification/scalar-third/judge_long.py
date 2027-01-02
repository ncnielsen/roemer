"""The long test of K2.  Criteria stand in README.md.    python3 judge_long.py FOLDER [7-BOX TABLE]"""
import os
import sys
import numpy as np
from exact import quadrature

EX = quadrature(0.6)
folder = sys.argv[1]


def read(name):
    f = name if name.endswith(".csv") else os.path.join(folder, name + ".csv")
    if not os.path.exists(f) or not os.path.exists(f + ".done"):
        return None
    return np.loadtxt(f, delimiter=",", skiprows=2)


def move(d, since):
    d = d[d[:, 0] >= since - 1e-6]
    return [100 * np.ptp(d[:, c]) / abs(d[:, c]).max() for c in (1, 2, 3)]


def long_test(d):
    """The five conditions, each as (text, met)."""
    t, v = d[:, 0], d[:, 1]
    out = [(f"reaches 600 M: {t[-1]:g}", bool(t[-1] >= 600 - 1e-6 and np.isfinite(d).all()))]
    if not out[0][1]:
        return out
    off = 100 * abs(v[t >= 100] / EX - 1).max()
    out.append((f"difference from 100 M on {off:.4f} % (0.3)", off <= 0.3))
    m = move(d, 200)
    out.append(("movement from 200 M on, average, smallest, largest "
                + ", ".join(f"{x:.5f}" for x in m) + " % (0.1)", max(m) <= 0.1))
    drift = 100 * abs(v[t >= 400].mean() - v[(t >= 200) & (t < 400)].mean()) / EX
    out.append((f"mean of 400-600 M against 200-400 M {drift:.5f} % (0.02)", drift <= 0.02))
    early, late = d[(t >= 200) & (t < 300), 4].max(), d[t >= 500, 4].max()
    out.append((f"largest change in 1.6 M at any point, 200-300 M {early:.2e}, 500-600 M {late:.2e} "
                "(not larger, or below 1e-6)", late <= max(early, 1e-6)))
    return out


for name in ("L_settled", "G_control"):
    d = read(name)
    if d is None:
        print(f"{name}: not there")
        continue
    res = long_test(d)
    for text, ok in res:
        print(f"  {name}: {text}{'' if ok else '  NOT MET'}")
    print(f"{name}: {'PASSED' if all(ok for _, ok in res) else 'FAILED'}"
          + ("  (expected to fail)" if name == "G_control" else ""))
for name in ("O_8boxes", "O_wide"):
    d = read(name)
    if d is not None:
        print(f"{name}: movement after 200 M " + ", ".join(f"{x:.4f}" for x in move(d, 200.1)) + " %")
if len(sys.argv) > 2 and read("O_8boxes") is not None:
    a, b = read(sys.argv[2]), read("O_8boxes")
    t = b[b[:, 0] <= 300.8 + 1e-6, 0]
    d = 100 * abs(np.interp(t, b[:, 0], b[:, 1]) - np.interp(t, a[:, 0], a[:, 1])) / EX
    print(f"O_8boxes against 7 boxes: largest difference of the average {d.max():.5f} %")
