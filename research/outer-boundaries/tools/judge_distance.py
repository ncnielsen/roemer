"""D1 to D4 of the plan's section 11: how the disturbance that the outer boundary makes at a star's centre falls with the half-width.

    judge_distance.py --kick HALF FILE [HALF FILE ...]        only the numbers (FILE: a run's .h5, or a text table "t, rho_c, ...")
    judge_distance.py --judge BOX12 BOX24 BOX48 BOX48_LEVEL   the marks

Kick: the largest |rho_c - level| / rho_c(0) for 1.3 L < t <= 2.2 L, where level is the mean of rho_c over 1.15 L <= t <= 1.3 L, before the disturbance comes.
Arrival: the first output after 1.3 L with |rho_c - level| > 1e-4 rho_c(0)."""
import json
import os
import sys
import numpy as np


def series(path):
    if path.endswith(".h5"):
        import h5py
        with h5py.File(path, "r") as h:
            return h["fluid/t"][:], h["fluid/rho_c"][:] / h["fluid/rho_c"][0]
    d = np.genfromtxt(path, delimiter=",")
    return d[:, 0], d[:, 1] / d[0, 1]


def kick(half, path):
    t, r = series(path)
    if t[-1] < 2.2 * half - 1:
        raise SystemExit(f"{path} ends at t = {t[-1]}: too early for half-width {half}")
    level = r[(t >= 1.15 * half) & (t <= 1.3 * half)].mean()
    s = (t > 1.3 * half) & (t <= 2.2 * half)
    d = np.abs(r[s] - level)
    return float(d.max()), float(t[s][d > 1e-4][0]) if (d > 1e-4).any() else None


if __name__ == "__main__":
    a = sys.argv[2:]
    if sys.argv[1] == "--kick":
        for half, path in zip(a[::2], a[1::2]):
            k, t = kick(float(half), path)
            print(f"half-width {half}: kick {k:.4%}, arrival {t} ({t / float(half) if t else float('nan'):.2f} half-widths)")
    else:
        k12, k24, k48, tree = (kick(h, p) for h, p in zip((12, 24, 48, 48), a))
        u, v = series(a[2]), series(a[3])
        s = u[0] <= 55
        apart = float(np.abs(u[1][s] - np.interp(u[0][s], *v)).max())
        marks = {"D1 kick(12)/kick(24) >= 4": k12[0] / k24[0] >= 4, "D2 kick(24)/kick(48) >= 4": k24[0] / k48[0] >= 4,
                 "D3 arrival at 48 not before 1.3 half-widths": k48[1] is None or k48[1] >= 1.3 * 48,
                 "D4 coarse level: kick <= max(1.5 kick(48), 0.05 %), and within 0.05 % of the one grid to t = 55": tree[0] <= max(1.5 * k48[0], 5e-4) and apart <= 5e-4}
        res = dict(kick12=k12, kick24=k24, kick48=k48, kick48_level=tree, apart_before=apart, marks={k: bool(v) for k, v in marks.items()})
        print(json.dumps(res, indent=1))
        json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../results/distance.json"), "w"), indent=1)
