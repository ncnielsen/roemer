"""Judges the head-on collision a second time by ../PLAN.md. Committed before any of its runs.
    judge.py --causes A.h5 B.h5 C.h5                                   section 2: which change moves the first judgement's number
    judge.py --judge FINE.h5 COARSE.h5 FINE_CCE40.h5 FINE_CCE60.h5 COARSE_CCE40.h5 COARSE_CCE60.h5     section 3
    judge.py --test                                                    the news' energy on a wave whose energy is known
The CCE files: `roemer cce RUN.h5 --series cce_worldtube` and `cce_worldtube_2` (the names the run gives), all else at its default. Needs numpy, scipy, h5py."""
import os, sys
import h5py, numpy as np
from scipy.interpolate import CubicSpline
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
from headon_energy import energy, integral
PUBLISHED, MARK = 5.39e-4, 0.03
ramp = lambda x: 0.5 * (1 - np.cos(np.pi * np.clip(x / 10.0, 0, 1)))

def at_infinity(path, radii):
    """the paper's way: straight line in 1/R through the radii; and with the quadratic term, whose difference is the paper's error estimate"""
    f = h5py.File(path, "r"); s = f["waves"]; t = s["t"][:]; r = np.array(radii, float)
    R = r * (1 + 0.5 / r) ** 2; rs = R + 2 * np.log(R / 2 - 1); dt = 0.1; u = np.arange(20.0, 127.0, dt); win = ramp(u - u[0]) * ramp(u[-1] - u); e = [0.0, 0.0]
    for l in (2, 4):
        p = np.array([CubicSpline(t - x, a * s[f"r{q:g}_l{l}m0_re"][:])(u) for q, a, x in zip(r, R, rs)])
        for k in (1, 2):
            y = np.linalg.lstsq(np.vander(1 / R, k + 1, increasing=True), p, rcond=None)[0][0]
            e[k - 1] += float(np.sum(integral(y * win, dt, 0.1) ** 2) * dt / (16 * np.pi))
    return e

def news_energy(u, modes):
    """E = sum over the modes of the integral of |N|^2 du / 16 pi, from 57 before the peak of |N20| to 50 after it (u = 20 to 127 of the first judgement), ends tapered over 10"""
    pk = u[np.argmax(np.where(u > 40, np.abs(modes[(2, 0)]), 0))]; x = np.arange(pk - 57, pk + 50, 0.1); win = ramp(x - x[0]) * ramp(x[-1] - x)
    if x[0] < u[0] or x[-1] > u[-1]: sys.exit("the record does not cover the window")
    return sum(float(np.sum((CubicSpline(u, n.real)(x) ** 2 + CubicSpline(u, n.imag)(x) ** 2) * win ** 2) * 0.1 / (16 * np.pi)) for n in modes.values())

def cce(path):
    g = h5py.File(path, "r")["news"]; u = g["u" if "u" in g else "t"][:]
    return news_energy(u, {(l, m): g[f"l{l}m{m}_re"][:] + 1j * g[f"l{l}m{m}_im"][:] for l in range(2, 5) for m in range(-l, l + 1)})

def hole(path):
    f = h5py.File(path, "r"); h = f[next(k for k in f if k.startswith("horizon"))]; t, m = h["t"][:], h["M_irr"][:]; k = (t >= 100) & (t <= 180)
    return t[k], m[k]

def causes(a, b, c):
    old = energy(a)["E_inf"] / PUBLISHED; e = {n: at_infinity(p, (25, 30, 35, 40, 45))[0] / PUBLISHED for n, p in zip("ABC", (a, b, c))}; print("over the published energy, r = 25 to 45, splines:", {k: round(v, 4) for k, v in e.items()})
    print("A repeats 1.082 within 0.005:", abs(old - 1.0821) <= 0.005, round(old, 4))
    for n, what in (("B", "boundary"), ("C", "holes")): print(f"{what}: {e[n] - e['A']:+.4f}", "counts" if abs(e[n] - e["A"]) >= 0.02 else "does not count")

def judge(fine, coarse, f40, f60, c40, c60):
    far = (40, 45, 50, 55, 60); ok = []
    def line(key, what, good, text): ok.append(good); print(f"{key} {'inside ' if good else 'OUTSIDE'} {what}: {text}")
    (p1, p2), (q1, q2) = at_infinity(fine, far), at_infinity(coarse, far); n40, n60, m60 = cce(f40), cce(f60), cce(c60)
    own = max(abs(p2 / p1 - 1), abs(q1 / p1 - 1)); told = f"{p1 / PUBLISHED:.4f}, its own error {own:.1%}"
    if own <= MARK: line("a", "energy, the paper's way", abs(p1 / PUBLISHED - 1) <= MARK, told)
    else: print("a  not judged (its own error is larger than the mark): energy, the paper's way:", told)
    line("b", "energy from the news, worldtube 60", abs(n60 / PUBLISHED - 1) <= MARK, f"{n60 / PUBLISHED:.4f}")
    t, m = hole(fine); good = len(m) and np.all(np.isfinite(m)) and np.all(np.abs(m - 0.99946) <= 0.003)
    line("c", "mass of the final hole, t = 100 to 180, within 0.003 of 0.99946", bool(good), f"{np.nanmin(m):.5f} to {np.nanmax(m):.5f}, {int(np.isnan(m).sum())} outputs without a horizon")
    r = {"news, spacings": m60 / n60 - 1, "news, worldtubes": n40 / n60 - 1}
    for k, v in r.items(): print(f"  resolved? {k}: {v:+.2%}", "yes" if abs(v) <= MARK else "NO")
    print("  reported: coarse, worldtube 40:", cce(c40) / PUBLISHED, "; radii 25 to 45 in the fine run:", [x / PUBLISHED for x in at_infinity(fine, (25, 30, 35, 40, 45))])
    print("VERDICT:", "not resolved" if any(abs(v) > MARK for v in r.values()) else "passed" if all(ok) else "failed")

if __name__ == "__main__":
    if sys.argv[1] == "--causes": causes(*sys.argv[2:5])
    elif sys.argv[1] == "--judge": judge(*sys.argv[2:8])
    else:
        u = np.arange(0, 200, 1.0); n = 0.02 * np.exp(-((u - 90) / 8) ** 2) * np.cos(0.37 * (u - 90)); x = np.arange(0, 200, 0.001)
        exact = np.sum((0.02 * np.exp(-((x - 90) / 8) ** 2) * np.cos(0.37 * (x - 90))) ** 2) * 0.001 / (16 * np.pi); print("news' energy over the exact one, sampled once per M:", news_energy(u, {(2, 0): n + 0j}) / exact)
