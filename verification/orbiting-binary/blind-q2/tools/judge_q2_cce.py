#!/usr/bin/env python3
"""The waveform at null infinity of the blind binary, judged by the marks of ../PLAN.md, third amendment. Committed before its run.

    judge_q2_cce.py CCE_R70.h5 CCE_R50.h5 SXS_MODES.npz [--mass 1.0]      (needs h5py)

CCE_*.h5: outputs of `roemer cce RUN.h5 --series ...`, everything else at its default. SXS_MODES.npz: written by sxs_modes.py from the
catalogue entry's highest level, extrapolated with N = 2: t and h_l_m. Judged is the worldtube r = 70 (fourth amendment); where r = 50 lies on the other side
of a mark, that number is not judged."""
import argparse

import h5py
import numpy as np

p = argparse.ArgumentParser()
p.add_argument("far"), p.add_argument("near"), p.add_argument("sxs"), p.add_argument("--mass", type=float, default=1.0)
a = p.parse_args()
LO, HI, STEP = -150.0, 30.0, 0.1


def d_dt(t, y):
    """The derivative of a parabola through each three neighbouring samples (the catalogue's are unevenly spaced)."""
    return np.gradient(y, t, edge_order=2)


def lin(x, t, y):
    return np.interp(x, t, y.real) + 1j * np.interp(x, t, y.imag)


def ours(path):
    with h5py.File(path) as f:
        g = {k: f[k] for k in ("strain", "news")}
        c = lambda q, l, m: q[f"l{l}m{m}_re"][:] + 1j * q[f"l{l}m{m}_im"][:]
        u = g["news"]["u" if "u" in g["news"] else "t"][:] / a.mass
        modes = [(2, 2), (2, 1), (3, 3), (3, 2), (4, 4), (2, 0)]
        return u, {k: c(g["news"], *k) for k in modes}, {k: c(g["strain"], *k) / a.mass for k in modes}


def catalogue():
    z = np.load(a.sxs)
    t = z["t"]
    keep = t > t[-1] - 900
    t = t[keep]
    even = np.arange(t[0], t[-1], STEP)
    h = {tuple(int(x) for x in k.split("_")[1:]): lin(even, t, z[k][keep]) for k in z.files if k != "t"}
    n = {}
    for k in h:      # the derivative on the catalogue's own samples, then to the even ones
        n[k] = lin(even, t, d_dt(t, z["h_%d_%d" % k][keep]))
    return even, n, h


def peak(t, y):
    m = abs(y)
    m[t < t[0] + 100] = 0      # not the first burst
    i = int(m.argmax())
    s = abs(t - t[i]) <= 4
    c = np.polyfit(t[s] - t[i], m[s], 2)
    return t[i] - c[1] / (2 * c[0]), c[2] - c[1] ** 2 / (4 * c[0])


def compare(t, y, t0, tr, yr, tr0, constant=False):
    """(mismatch, shift, phase) over [LO, HI] M about the news peaks; `constant`: the best complex constant is taken from ours first."""
    g = np.arange(LO, HI + STEP / 2, STEP)
    A, best = lin(t0 + g, t, y), (9, 0, 0)
    for s in np.arange(-5, 5.001, 0.025):
        B = lin(tr0 + g + s, tr, yr)
        X = A
        if constant:
            X = A - np.linalg.lstsq(np.c_[B, np.ones_like(B)], A, rcond=None)[0][1]
        z = np.vdot(B, X) / np.linalg.norm(X) / np.linalg.norm(B)
        best = min(best, (1 - abs(z), s, np.angle(z)))
    return best


def ringdown(t, y, t0):
    s = (t >= t0 + 10) & (t <= t0 + 40)
    return -np.polyfit(t[s], np.unwrap(np.angle(y[s])), 1)[0], -np.polyfit(t[s], np.log(abs(y[s])), 1)[0]


tr, nr, hr = catalogue()
tr0, ar = peak(tr, nr[2, 2])
wr, gr = ringdown(tr, nr[2, 2], tr0)
got = {}
for r, path in ((70, a.far), (50, a.near)):
    u, n, h = ours(path)
    t0, amp = peak(u, n[2, 2])
    if u[-1] < t0 + 40 or u[0] > t0 + LO:
        raise SystemExit(f"NOT JUDGED: the record at r = {r} does not cover [{LO:g}, +40] M about the peak of the news (peak at {t0:.1f}, end {u[-1]:.1f})")
    m, s, phi = compare(u, n[2, 2], t0, tr, nr[2, 2], tr0)
    w, g = ringdown(u, n[2, 2], t0)
    got[r] = {"d news (2,2), mismatch": m, "e height of the news' peak, ratio - 1": amp / ar - 1, "f strain (2,2) less a constant, mismatch": compare(u, h[2, 2], t0, tr, hr[2, 2], tr0, True)[0],
              "g ringdown frequency, ratio - 1": w / wr - 1, "h ringdown damping, ratio - 1": g / gr - 1}
    print(f"r = {r}: news peak at {t0:.2f}, {amp:.5f}; shift {s:.2f} M. Beside it, not judged:")
    print(f"   strain (2,2) as it is: mismatch {compare(u, h[2, 2], t0, tr, hr[2, 2], tr0)[0]:.3g}")
    x = np.arange(LO, HI, STEP)
    for l, mm in ((2, 1), (3, 3), (3, 2), (4, 4)):
        A, B = lin(t0 + x, u, n[l, mm]), lin(tr0 + s + x, tr, nr[l, mm])
        own = 1 - abs(np.vdot(B, A)) / np.linalg.norm(A) / np.linalg.norm(B) if np.linalg.norm(A) > 0 else 1.0
        print(f"   news ({l},{mm}): mismatch {own:.3g} at the shift of (2,2), its own phase; largest value {abs(A).max():.3g}, catalogue {abs(B).max():.3g}")
    late = min(80.0, u[-1] - t0)
    gain = lambda t, y, c: lin(np.arange(c + late - 10, c + late, STEP), t, y).real.mean() - lin(np.arange(c - 50, c - 40, STEP), t, y).real.mean()
    print(f"   memory: growth of h20 to +{late:.0f} M: {gain(u, h[2, 0], t0):.4f}, catalogue {gain(tr, hr[2, 0], tr0):.4f}")

MARK = {"d": (0, 1e-3), "e": (-0.02, 0.02), "f": (0, 1e-3), "g": (-0.005, 0.005), "h": (-0.05, 0.05)}
verdict = []
for k, v in got[70].items():
    lo, hi = MARK[k[0]]
    ifar, inear = lo <= v <= hi, lo <= got[50][k] <= hi
    word = "NOT JUDGED (hangs on the worldtube)" if ifar != inear else "inside " if ifar else "OUTSIDE"
    verdict.append(word)
    print(f"{k}: r = 70: {v:.4g}, r = 50: {got[50][k]:.4g} (mark {lo:g} .. {hi:g}) {word}")
print("THE CCE CHECK", "FAILS" if "OUTSIDE" in verdict else "PASSES" if all(w == "inside " for w in verdict) else "IS NOT JUDGED")
