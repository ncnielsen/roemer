#!/usr/bin/env python3
"""The Einstein Toolkit's one-dimensional ASCII output of ML_BSSN as trace-state files (README.md, "The file"):

    python3 -I read_einstein_toolkit.py OUT FOLDER [--dissipation VALUE]

OUT holds FIELD.x.asc for every field, written with all 17 digits. For a grid that is periodic along x with three copies at each end and nothing
that depends on y or z. chi = exp(-4 phi); K_hat = trK; there is no Theta, and none is written. The settings in the header are those of the gauge
wave in ../gauge-wave; the dissipation is written only if it is given."""
import os
import re
import sys

import numpy as np

FIELDS = {"chi": "phi", "gt_xx": "gt11", "gt_xy": "gt12", "gt_xz": "gt13", "gt_yy": "gt22", "gt_yz": "gt23", "gt_zz": "gt33", "K_hat": "trK", "At_xx": "At11", "At_xy": "At12",
          "At_xz": "At13", "At_yy": "At22", "At_yz": "At23", "At_zz": "At33", "Gamt_x": "Xt1", "Gamt_y": "Xt2", "Gamt_z": "Xt3", "alpha": "alpha", "beta_x": "beta1",
          "beta_y": "beta2", "beta_z": "beta3"}
COPIES = 3
SETTINGS = {"formulation": "bssn", "kappa1": "0", "kappa2": "0", "lapse": "1+log", "shift": "gamma-driver", "shift_coefficient": "1", "eta": "2"}


def table(path):
    """time[step], x[point], value[step, point] of one file, without the copies, which must be equal to the last bit."""
    rows = np.array([line.split() for line in open(path) if line.strip() and not line.startswith("#")], dtype=float)
    if rows.shape[1] != 9:
        raise SystemExit(f"{path}: {rows.shape[1]} columns, 9 expected")
    steps, points = np.unique(rows[:, 0]), np.unique(rows[:, 1])
    if len(rows) != len(steps) * len(points) or not (points == np.arange(len(points))).all() or len(np.unique(rows[:, 2:4], axis=0)) != 1:
        raise SystemExit(f"{path}: not one line of points for each step")
    rows = rows[np.lexsort((rows[:, 1], rows[:, 0]))].reshape(len(steps), len(points), 9)
    v, c = rows[:, :, 8], COPIES
    n = len(points) - 2 * c
    if not (np.array_equal(v[:, :c], v[:, n:n + c]) and np.array_equal(v[:, n + c:], v[:, c:2 * c])):
        raise SystemExit(f"{path}: the copies at the ends are not the points they stand for")
    if not np.isfinite(v).all():
        raise SystemExit(f"{path}: values that are not finite")
    return rows[:, 0, 4], rows[0, c:-c, 5], v[:, c:-c]


def write(path, time, first, h, names, values, settings, kind="state", term=None):
    """values[point, field] of a line of points along x, periodic."""
    head = {"kind": kind, "code": "Einstein Toolkit, ML_BSSN", "time": float(time), "units": "G = c = 1", "points": [len(values), 1, 1], "spacing": [h] * 3, "first": first, "boundary": "periodic",
            "boundary_layers": 0, "fields": list(names)}
    if term:
        head["term"] = term
    text = "".join(f"{k} = {v!r}\n" for k, v in head.items()) + "[settings]\n" + "".join(f"{k} = {v!r}\n" for k, v in settings.items())
    text = re.sub("'", '"', text).encode()
    with open(path, "wb") as f:
        f.write(b"trace-state 1\n%d\n" % len(text) + text + np.ascontiguousarray(values).astype("<f8").tobytes())


def main(out, folder, dissipation=None):
    os.makedirs(folder, exist_ok=True)
    data = {name: table(os.path.join(out, f"{theirs}.x.asc")) for name, theirs in FIELDS.items()}
    t, x, _ = data["chi"]
    if any(not (np.array_equal(t, d[0]) and np.array_equal(x, d[1])) for d in data.values()):
        raise SystemExit("the files do not belong to the same times and points")
    h = round(float(x[-1] - x[0]) / (len(x) - 1), 12)
    settings = {**SETTINGS, **({"dissipation": dissipation} if dissipation else {})}
    for k in range(len(t)):
        values = np.stack([np.exp(-4 * d[2][k]) if name == "chi" else d[2][k] for name, d in data.items()], 1)
        write(os.path.join(folder, f"{k:06}.state"), t[k], [float(x[0]), 0.0, 0.0], h, data, values, settings)
    print(f"{len(t)} states of {len(x)} points, t = {t[0]:g} to {t[-1]:g}")


if __name__ == "__main__":
    a = sys.argv[1:]
    d = None
    if "--dissipation" in a:
        i = a.index("--dissipation")
        d = a[i + 1]
        a = a[:i] + a[i + 2:]
    if len(a) != 2:
        raise SystemExit(__doc__)
    main(*a, d)
