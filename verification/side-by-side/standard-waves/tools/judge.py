#!/usr/bin/env python3
"""The numbers of PLAN.md from the Toolkit's output: judge.py FOLDER   (runs CASE_RHO inside)"""
import math, os, sys

root = sys.argv[1]


def lines(path):
    """[(time, [(x, value), ...])] of a 1D output file, ghost points left out."""
    out = []
    for l in open(path):
        w = l.split()
        if not w or l[0] == "#":
            continue
        t, x, v = float(w[8]), float(w[9]), float(w[12])
        if not out or out[-1][0] != t:
            out.append((t, {}))
        if -0.5 - 1e-9 <= x < 0.5 - 1e-9:
            out[-1][1][round(x, 9)] = v
    return out


def scalar(folder, name):
    rows = {}
    for q in ("minimum", "maximum"):
        for l in open(f"{folder}/{name}.{q}.asc"):
            w = l.split()
            if w and l[0] != "#":
                rows.setdefault(round(float(w[1]), 6), {})[q] = float(w[2])
    return rows


def get(case, rho):
    f = f"{root}/{case}_{rho}"
    return f if os.path.isdir(f) else None


def show(*a):
    print(*a, sep=" | ")


# waves that return to their start after every crossing time: the largest error of g_xx is the change since t = 0
for case, ours in (("strong", {1: 677, 2: None}), ("shifted", {1: 463, 2: None})):
    for rho in (1, 2):
        f = get(case, rho)
        if not f:
            continue
        r = lines(f"{f}/gxx.x.asc")
        start, err, end = r[0][1], {}, None
        for t, v in r:
            e = max((abs(v[x] - start[x]) if math.isfinite(v[x]) else math.inf) for x in start if x in v)
            err[round(t)] = e
            if end is None and not e <= 1:
                end = t
        show(case, f"rho {rho}", f"error passes 1 at T = {end} (Roemer {ours[rho]}), last T = {r[-1][0]:g}", *[f"T {t}: {err[t]:.4g}" for t in (10, 100, 300, 463, 677, 1000) if t in err])

# noise: the largest of the six |g_ij - delta_ij|
for case, a, b, lim in (("noise", 500, 1000, 3.0), ("noise_short", 1.0, 10.0, 1.5)):
    for rho in (1, 2):
        f = get(case, rho)
        if not f:
            continue
        e = {}
        for c in ("gxx", "gxy", "gxz", "gyy", "gyz", "gzz"):
            for t, q in scalar(f, c).items():
                d = 1.0 if c[1] == c[2] else 0.0
                e[t] = max(e.get(t, 0.0), abs(q["minimum"] - d), abs(q["maximum"] - d))
        late, early = [min(e, key=lambda t: abs(t - s)) for s in (b, a)]
        ratio = e[late] / e[early]
        show(case, f"rho {rho}", f"E({late:g}) = {e[late]:.3e}", f"E({late:g})/E({early:g}) = {ratio:.3g}", "within the criterion" if ratio <= lim else "outside the criterion", f"allowed {lim}")

# puncture gauge: the range of the lapse, and when the lapse has fallen everywhere
for case in ("weak_punct", "shift_punct"):
    for rho in (1, 2):
        f = get(case, rho)
        if not f:
            continue
        s = scalar(f, "alp")
        ts = sorted(s)
        first = s[ts[0]]["maximum"] - s[ts[0]]["minimum"]
        fall = next((t for t in ts if not s[t]["maximum"] >= 0.5), None)
        end = s[ts[-1]]
        show(case, f"rho {rho}", f"range of the lapse at T = {ts[-1]:g}: {(end['maximum'] - end['minimum']) / first:.4g} times the first", f"largest lapse below 0.5 at T = {fall}")

# the diagonal wave: root mean square of g_xx against the exact wave, over the line y = z = 0
for rho in (1, 2, 3):
    f = get("diagonal", rho)
    if not f:
        continue
    r0 = lines(f"{f}/gxx.x.asc")
    if len(r0) < 2:
        continue
    t, v = r0[-1]
    k = 2 * math.pi
    best = None
    for sx in (1, -1):          # which way it runs is read from the start data, not assumed
        for sa in (1, -1):
            fun = lambda x, t, sx=sx, sa=sa: 1 + 0.05 * sa * math.sin(k * (sx * x - math.sqrt(2) * t))
            d0 = max(abs(fun(x, 0) - g) for x, g in r0[0][1].items())
            d1 = max(abs(fun(x, r0[1][0]) - g) for x, g in r0[1][1].items())
            if best is None or d0 + d1 < best[0]:
                best = (d0 + d1, d0, fun)
    rms = math.sqrt(sum((g - best[2](x, t)) ** 2 for x, g in v.items()) / len(v))
    show("diagonal", f"rho {rho}", f"T = {t:g}: rms error {rms:.4g} = {100 * rms / 0.05:.3g} % of the wave (start data off by {best[1]:.1e})")
