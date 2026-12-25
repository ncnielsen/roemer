"""Where the holes are by the fields themselves, and what is left of the difference relative to each hole.

    shifted.py OURS_FIELDS THEIR_FOLDER --h 2.4 [--every 5]

Added after the first look at the coarse pair (PLAN.md, section 7): the paths come from two different trackers. Here no tracker enters.
Along the first line of points next to the line of the holes (the same line in both), the centre of the dip of chi is found in both by the
same reading: the middle between the two places where chi (cubic spline) passes 0.03, 0.05 and 0.1. Then our fields are moved by the
difference and compared again on the finest level, chi > 0.05, in the plane.
"""
import argparse, glob, os, sys
import h5py, numpy as np
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.optimize import brentq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare import finest, ours, theirs


def middle(z, c, level):
    s = CubicSpline(z, c)
    k = int(np.argmin(c))
    out = []
    for d in (-1, 1):
        i = k
        while 0 < i < len(c) - 1 and c[i] < level:
            i += d
        if c[i] < level:
            return np.nan
        out.append(brentq(lambda x: s(x) - level, *sorted((z[i], z[i - d]))))
    return sum(out) / 2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ours")
    ap.add_argument("theirs")
    ap.add_argument("--h", type=float, required=True)
    ap.add_argument("--every", type=int, default=5)
    a = ap.parse_args()
    s = a.h / 64
    T = {}
    for p in sorted(glob.glob(os.path.join(a.theirs, "ho.out2.*.athdf"))):
        with h5py.File(p) as f:
            T[round(float(f.attrs["Time"]), 3)] = p
    tr = np.loadtxt(os.path.join(a.theirs, "ho.puncture_0.txt"))
    print("upper hole. centre of the dip of chi (levels 0.03, 0.05, 0.1): ours - theirs | theirs - their tracker || largest difference lapse, chi, K: as it is | ours moved")
    for p in sorted(glob.glob(os.path.join(a.ours, "*.h5")))[:: a.every]:
        t, lv = ours(p)
        if round(t, 3) not in T:
            continue
        _, lev, x, y, d = theirs(T[round(t, 3)])
        F, h = finest(lev, x, y, d, a.h)
        n = F.shape[1]
        oz, ox, _, q = max(lv[max(lv)], key=lambda b: b[0])
        zo, xo = oz - s + h * np.arange(q.shape[1]), ox - s + h * np.arange(q.shape[2])
        q, zo, xo = q[:, 3:-3, 3:-3], zo[3:-3], xo[3:-3]
        i, j = int(round(zo[0] / h + n / 2 - 0.5)), int(round(xo[0] / h + n / 4 - 0.5))
        w = F[:, i : i + len(zo), j : j + len(xo)]
        c = int(np.argmin(np.abs(xo - h / 2)))
        mo = np.array([middle(zo, q[1, :, c], l) for l in (0.03, 0.05, 0.1)])
        mt = np.array([middle(zo, w[1, :, c], l) for l in (0.03, 0.05, 0.1)])
        dz = np.nanmean(mo - mt)
        pos = np.interp(t, tr[:, 1], tr[:, 2])
        plain, moved = [], []
        good = (w[1] > 0.05) & np.isfinite(w[0])
        good[:2] = good[-2:] = False
        for v in range(3):
            plain.append(np.abs(q[v] - w[v])[good].max())
            moved.append(np.abs(RectBivariateSpline(zo, xo, q[v])(zo + dz, xo) - w[v])[good].max())
        print(f"{t:6.2f}  {' '.join(f'{x:+.5f}' for x in mo - mt)} | {np.nanmean(mt) - pos:+.5f} || {' '.join(f'{x:.1e}' for x in plain)} | {' '.join(f'{x:.1e}' for x in moved)}")


if __name__ == "__main__":
    main()
