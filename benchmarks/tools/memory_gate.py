"""The memory marks of plan_memory.md (fixed 2026-12-21, commit 568abf3), judged on two `roemer cce` outputs (worldtubes
r = 30 and r = 50) and the reference SXS:BBH_ExtCCE:0001 (Lev5, R0292).

usage: memory_gate.py SXS_NPZ_DIR CCE_R30.h5 CCE_R50.h5 [--mass 1.010] [--json OUT.json]

SXS_NPZ_DIR holds Lev5_rhOverM_BondiCce_R0292.npz converted with modes up to l = 8:
    sxs_to_npz.py Lev5_rhOverM_BondiCce_R0292.h5 SXS_NPZ_DIR/Lev5_rhOverM_BondiCce_R0292.npz 8

Definitions (the plan's, unchanged): window [-50, +80] M about the peak of |N22| (quadratic fit within +-4 M of the
largest sample); Delta X = mean of X over [+70, +80] minus mean over [-50, -40] (window means of the linear interpolant);
modes l <= 8 for J_E (l <= 4 reported).
- M0: |Delta h20 - Delta int N20 du| / Delta h20 <= 1 %
- M1: |Delta h20 - Delta J_E,20| / Delta J_E,20 <= 5 %
- M2: Delta J_E,20 (ours) / Delta J_E,20 (reference) in [0.95, 1.05]
- G4 of the CCE gate unchanged: Delta h20 (ours) / Delta h20 (reference), each about its own raw |h22| peak, in [0.8, 1.2]
  (cce_gate_b.py's definition).
J_E,lm(u) = (1/sqrt((l-1) l (l+1) (l+2))) int du  oint |N|^2 conj(Y_lm) dOmega  (Mitman et al. 2021, arXiv:2011.01309,
eqs. 13-15a, in the normalisation in which it reproduces the reference's h20 growth within 1.1 %). Computed here from the
news independently of `roemer cce`; if the output carries the series `memory` (J_E from roemer cce), the two are
compared and reported. Reported, not judged: J_E's convergence with l, the (2,0) news ringdown frequency against
Pollney & Reisswig 2011 (arXiv:1004.4209) 0.3940, the absolute h20 after the ringdown. Units: ours in M = 1.010.
"""
import sys, json, argparse
from math import factorial, comb, pi, sqrt
import numpy as np
import h5py

W_LO, W_HI = (-50.0, -40.0), (70.0, 80.0)
PR2011_OMEGA20 = 0.3940


def sylm(s, l, m, th, ph):
    pre = (-1) ** m * sqrt(factorial(l + m) * factorial(l - m) * (2 * l + 1) / (4 * pi * factorial(l + s) * factorial(l - s)))
    tot = 0
    for r in range(0, l - s + 1):
        k = r + s - m
        if k < 0 or k > l + s:
            continue
        tot = tot + comb(l - s, r) * comb(l + s, k) * (-1) ** (l - r - s) * (1 / np.tan(th / 2)) ** (2 * r + s - m)
    return pre * np.sin(th / 2) ** (2 * l) * tot * np.exp(1j * m * ph)


def peak(t, x, half=4.0):
    a = np.abs(x); k = np.argmax(a); s = np.abs(t - t[k]) <= half
    c = np.polyfit(t[s] - t[k], a[s], 2); dt = -c[1] / (2 * c[0])
    return t[k] + dt


def cumint(t, y):
    return np.concatenate([[0], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(t))])


def wmean(t, y, a, b):
    g = np.linspace(a, b, 2001)
    return np.trapezoid(np.interp(g, t, y), g) / (b - a)


def delta(t, y, p):
    return wmean(t, y, p + W_HI[0], p + W_HI[1]) - wmean(t, y, p + W_LO[0], p + W_LO[1])


def energy_flux_memory_20(t, news, lmax):
    """J_E,20(t) from the news modes {(l, m): N(t)} with l <= lmax."""
    modes = [k for k in news if k[0] <= lmax]
    n = 2 * lmax + 4
    x, w = np.polynomial.legendre.leggauss(n); th = np.arccos(x); ph = np.arange(2 * n) * 2 * pi / (2 * n)
    TH, PH = np.meshgrid(th, ph, indexing="ij"); W = np.outer(w, np.ones(2 * n) * 2 * pi / (2 * n))
    Y = np.array([sylm(-2, l, m, TH, PH) for l, m in modes]); Y20 = sylm(0, 2, 0, TH, PH)
    proj = np.empty(len(t))
    for i0 in range(0, len(t), 512):
        f = np.einsum("at,aij->tij", np.array([news[k][i0:i0 + 512] for k in modes]), Y)
        proj[i0:i0 + 512] = ((np.abs(f) ** 2) * Y20.conj() * W).sum(axis=(1, 2)).real
    return cumint(t, proj) / sqrt(24.0)


def load_ours(path, mass):
    with h5py.File(path, "r") as f:
        def series(name):
            g = f[name]; u = g["u"][:] / mass
            return u, {(l, m): (g[f"l{l}m{m}_re"][:] + 1j * g[f"l{l}m{m}_im"][:]) / mass
                       for l in range(2, 9) for m in range(-l, l + 1) if f"l{l}m{m}_re" in g}
        u, h = series("strain"); un, n = series("news")
        assert np.allclose(u, un)
        n = {k: v * mass for k, v in n.items()}  # the news is dimensionless
        mem = None
        if "memory" in f:
            um, mm = series("memory")
            mem = (um, mm)
    return u, h, n, mem


def load_ref(d):
    z = np.load(f"{d}/Lev5_rhOverM_BondiCce_R0292.npz")
    t = z["t"]
    modes = {(l, m): z[f"l{l}m{m}"] for l in range(2, 9) for m in range(-l, l + 1) if f"l{l}m{m}" in z}
    if (8, 0) not in modes:
        sys.exit(f"{d}: the reference has modes only up to l = 4; convert it with sxs_to_npz.py ... 8")
    t0 = t[np.argmax(np.abs(modes[(2, 2)]))]
    tt = np.arange(t0 - 400, t0 + 100, 0.05)
    h = {k: np.interp(tt, t, v.real) + 1j * np.interp(tt, t, v.imag) for k, v in modes.items()}
    n = {k: np.gradient(v, tt) for k, v in h.items()}
    return tt, h, n


def ringdown_real(t, y, lo, hi):
    """Frequency and damping of the (2,0) news ringdown: a least-squares fit on [lo, hi] of a damped sinusoid plus a
    decaying non-oscillatory part (the memory's share of N20, which follows |N22|^2): the amplitudes linear, (omega,
    gamma, kappa) on a grid refined twice."""
    s = (t >= lo) & (t <= hi); x, yy = t[s] - lo, y[s]

    def resid(w, g, k):
        A = np.stack([np.exp(-g * x) * np.cos(w * x), np.exp(-g * x) * np.sin(w * x), np.exp(-k * x)], axis=1)
        c = np.linalg.lstsq(A, yy, rcond=None)[0]
        return np.sum((A @ c - yy) ** 2)

    centre, span = np.array([0.45, 0.11, 0.25]), np.array([0.35, 0.10, 0.24])
    for _ in range(3):
        grids = [np.linspace(c - d, c + d, 25) for c, d in zip(centre, span)]
        best = min(((resid(w, g, k), w, g, k) for w in grids[0] for g in grids[1] if g > 0 for k in grids[2] if k > 0))
        centre, span = np.array(best[1:]), span / 8
    return float(centre[0]), float(centre[1])


def measures(t, h, n, lmax_list=(4, 6, 8)):
    pn = peak(t, n[(2, 2)]); ph = peak(t, h[(2, 2)])
    out = {"news_peak": pn, "strain_peak": ph, "record_after_news_peak": t[-1] - pn,
           "complete": bool(t[0] <= pn + W_LO[0] and t[-1] >= pn + W_HI[1])}
    h20 = h[(2, 0)].real; in20 = cumint(t, n[(2, 0)].real)
    out["dh20"] = delta(t, h20, pn); out["dintN20"] = delta(t, in20, pn)
    out["dJE20"] = {}
    for L in lmax_list:
        out["dJE20"][str(L)] = delta(t, energy_flux_memory_20(t, n, L), pn)
    out["dh20_about_strain_peak"] = delta(t, h20, ph)
    out["h20_after_ringdown"] = wmean(t, h20, pn + W_HI[0], pn + W_HI[1])
    w, g = ringdown_real(t, n[(2, 0)].real, pn + 10, pn + 40) if t[-1] >= pn + 40 else (None, None)
    out["news20_ringdown"] = {"omega": w, "gamma": g, "d_omega_vs_PR2011": (w / PR2011_OMEGA20 - 1) if w else None}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("sxs_dir"); ap.add_argument("r30"); ap.add_argument("r50")
    ap.add_argument("--mass", type=float, default=1.010); ap.add_argument("--json")
    a = ap.parse_args()
    rt, rh, rn = load_ref(a.sxs_dir)
    ref = measures(rt, rh, rn)
    res = {"reference": ref, "marks": {}}
    ok_all = True
    for r, path in [(30, a.r30), (50, a.r50)]:
        u, h, n, mem = load_ours(path, a.mass)
        m = measures(u, h, n)
        if mem is not None:
            um, mm = mem  # J_E carries the units of h: divided by the mass on loading
            m["dJE20_roemer_cce"] = delta(um, mm[(2, 0)].real, m["news_peak"])
        dje = m["dJE20"]["8"]
        M0 = abs(m["dh20"] - m["dintN20"]) / abs(m["dh20"])
        M1 = abs(m["dh20"] - dje) / abs(dje)
        M2 = dje / ref["dJE20"]["8"]
        G4 = m["dh20_about_strain_peak"] / ref["dh20_about_strain_peak"]
        marks = {"M0": {"value": M0, "pass": bool(M0 <= 0.01)}, "M1": {"value": M1, "pass": bool(M1 <= 0.05)},
                 "M2": {"value": M2, "pass": bool(0.95 <= M2 <= 1.05)}, "G4": {"value": G4, "pass": bool(0.8 <= G4 <= 1.2)},
                 "l<=4 (reported)": {"M1": abs(m["dh20"] - m["dJE20"]["4"]) / abs(m["dJE20"]["4"]),
                                     "M2": m["dJE20"]["4"] / ref["dJE20"]["4"]}}
        if not m["complete"]:
            marks["note"] = "the record does not cover [-50, +80] M about the news peak: not judged"
            ok = False
        else:
            ok = all(marks[k]["pass"] for k in ("M0", "M1", "M2", "G4"))
        marks["verdict"] = "pass" if ok else "fail"
        ok_all &= ok
        res[str(r)] = m; res["marks"][str(r)] = marks
    res["verdict"] = "pass at both worldtubes" if ok_all else "fail (see marks per worldtube)"
    text = json.dumps(res, indent=1, default=float)
    print(text)
    if a.json:
        open(a.json, "w").write(text)


if __name__ == "__main__":
    main()
