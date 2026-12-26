"""Judges the head-on collision a third time, and one of unequal holes, by ../PLAN.md. Committed before any of its runs.

    judge.py equal FINE.h5 COARSE.h5      judge.py half FINE.h5 COARSE.h5      judge.py --test
"""
import os, sys, tempfile
import h5py, numpy as np
from scipy.interpolate import CubicSpline

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
from headon_energy import integral

PUBLISHED = {"equal": 5.39e-4, "half": 4.33e-4}
SHARE3 = {"equal": 0.0, "half": 1.28}  # per cent in l = 3, reported
FAR, ALL = (40, 45, 50, 55, 60), (25, 30, 35, 40, 45, 50, 55, 60)
ramp = lambda x: 0.5 * (1 - np.cos(np.pi * np.clip(x / 10.0, 0, 1)))


def record(f, rings):
    """the waves series read with so many rings: the first is 96, the second 48 (make_runs.py)"""
    names = sorted((k for k in f if k.startswith("waves")), key=lambda k: int(k.split("_")[1]) if "_" in k else 0)
    return f[names[0 if rings == 96 else 1]]


def energies(path, radii, order, rings=96):
    """energy at infinity in l = 2, 3, 4 (m = 0): a polynomial of this order in 1/R through the spheres; u from 20 to 50 after the peak"""
    with h5py.File(path, "r") as f:
        s = record(f, rings)
        t, r = s["t"][:], np.array(radii, float)
        R = r * (1 + 0.5 / r) ** 2
        rs = R + 2 * np.log(R / 2 - 1)
        last = s[f"r{r[-1]:g}_l2m0_re"][:]
        sel = t - rs[-1] > 30
        end = (t - rs[-1])[sel][np.argmax(np.abs(last[sel]))] + 50
        if end > t[-1] - rs[-1]:
            sys.exit("the record ends before 50 after the peak")
        u = np.arange(20.0, end, 0.1)
        win, out = ramp(u - u[0]) * ramp(u[-1] - u), []
        for l in (2, 3, 4):
            p = np.array([CubicSpline(t - x, a * s[f"r{q:g}_l{l}m0_re"][:])(u) for q, a, x in zip(r, R, rs)])
            y = np.linalg.lstsq(np.vander(1 / R, order + 1, increasing=True), p, rcond=None)[0][0]
            out.append(float(np.sum(integral(y * win, 0.1, 0.1) ** 2) * 0.1 / (16 * np.pi)))
    return np.array(out)


def hole(path, which):
    with h5py.File(path, "r") as f:
        names = sorted((k for k in f if k.startswith("horizon")), key=lambda k: int(k.split("_")[1]) if "_" in k else 0)
        h = f[names[which]]
        t, m = h["t"][:], h["M_irr"][:]
    k = (t >= 100) & (t <= 180)
    return m[k]


def judge(case, fine, coarse):
    P = PUBLISHED[case]
    e = energies(fine, FAR, 1)
    a = e.sum() / P
    own = {
        "the other spacing": energies(coarse, FAR, 1).sum() / P / a - 1,
        "a parabola through all eight spheres": energies(fine, ALL, 2).sum() / P / a - 1,
        "48 rings instead of 96": energies(fine, FAR, 1, 48).sum() / P / a - 1,
    }
    good_a = abs(a - 1) <= 0.03
    m, want = hole(fine, 1), 1 - P
    good_b = bool(len(m) and np.all(np.isfinite(m)) and np.all(np.abs(m - want) <= 0.003))
    print(f"a energy over the published one: {a:.4f} {'inside' if good_a else 'OUTSIDE'} 3 %")
    print(f"b mass of the final hole, t = 100 to 180: " + (f"{np.nanmin(m):.5f} to {np.nanmax(m):.5f}" if np.isfinite(m).any() else "none found") + f", {want:.5f} +- 0.003: {'inside' if good_b else 'OUTSIDE'}; {int(np.isnan(m).sum())} of {len(m)} outputs without a horizon")
    for k, v in own.items():
        print(f"  own error, {k}: {v:+.2%}", "" if abs(v) <= 0.03 else "TOO LARGE")
    solved = all(abs(v) <= 0.03 for v in own.values())
    print(f"  reported: l = 3 has {100 * e[1] / e.sum():.2f} % (paper {SHARE3[case]}), l = 4 {100 * e[2] / e.sum():.2f} %; line through r = 25 to 45: {energies(fine, ALL[:5], 1).sum() / P:.4f}; final mass one level coarser: {np.nanmean(hole(fine, 0)):.5f}")
    print("VERDICT:", "not resolved" if not solved else "passed" if good_a and good_b else "failed")


def test():
    """a made-up wave of known energy, falling off as 1/R with a correction in 1/R^2"""
    with tempfile.TemporaryDirectory() as d:
        amp, w = 3e-2, 0.37
        x = np.arange(0, 400, 0.01)
        news = lambda u: amp * np.exp(-(((u - 76) / 9) ** 2)) * np.cos(w * (u - 76))
        E = np.sum(news(x) ** 2) * 0.01 / (16 * np.pi)
        psi = lambda u: (news(u + 1e-3) - news(u - 1e-3)) / 2e-3
        paths = []
        for n, dt in (("f", 1.0), ("c", 1.25)):
            paths.append(os.path.join(d, n + ".h5"))
            with h5py.File(paths[-1], "w") as f:
                t = np.arange(0, 201, dt)
                for k in ("waves_4", "waves_5"):
                    f[k + "/t"] = t
                    for r in ALL:
                        R = r * (1 + 0.5 / r) ** 2
                        for l, c in ((2, 1.0), (3, 0.0), (4, 0.02)):
                            f[f"{k}/r{r}_l{l}m0_re"] = c * psi(t - R - 2 * np.log(R / 2 - 1)) / R * (1 + 2 / R)
                for k in ("horizon_2", "horizon_3"):
                    f[k + "/t"], f[k + "/M_irr"] = np.arange(0, 196, 4.0), np.full(49, 0.9994)
        got = energies(paths[0], FAR, 1).sum() / E / (1 + 0.02**2)
        print(f"energy of the made-up wave over the exact one: {got:.4f}")
        PUBLISHED["equal"] = E
        judge("equal", *paths)
        assert abs(got - 1) < 0.015


if __name__ == "__main__":
    test() if sys.argv[1] == "--test" else judge(*sys.argv[1:4])
