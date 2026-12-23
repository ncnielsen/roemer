#!/usr/bin/env python3
"""The second judgement of checks 5 and 6 by the unchanged marks, as the amendment to ../plan_marks.md prescribes.

    python3 judge_second.py --star H025.h5 H0375.h5 [--migration H020.h5 H025.h5] [--out FILE.json]

--star: outputs of runs/star_box24_h025.toml and _h0375.toml. --migration: outputs of runs/migration_refined_h020.toml (judged) and _h025.toml (not
judged; if the two differ by more than a mark's tolerance in a judged quantity, the result is "not resolved" and does not pass). Needs numpy and h5py."""
import argparse, json, os
import h5py, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); MS = 4.925490947e-3
res = {}
def mark(key, what, value, lo, hi):
    ok = bool(lo <= value <= hi); res[key] = {"what": what, "value": float(value), "mark": [float(lo), float(hi)], "inside": ok}
    print(f"{key:4s} {'inside ' if ok else 'OUTSIDE'} {what}: {value:.5g} (mark {lo:.5g} .. {hi:.5g})"); return ok
def series(path):
    g = h5py.File(path, "r")["fluid"]; return g["t"][:], g["rho_c"][:] / g["rho_c"][0]
def star(a, b):
    t, r = series(a); assert t[-1] >= 20; x = [mark("5a", "largest |rho_c/rho_c(0) - 1| to t = 20, h = 0.25", abs(r[t <= 20] - 1).max(), 0, 0.0041)]
    t, r = series(b); u = t * MS; assert u[-1] >= 4.9; k = u <= 4.9; j = k & (u >= 3.5)
    x += [mark("5b", "largest deviation to 4.9 ms, h = 0.375", abs(r[k] - 1).max(), 0, 0.030), mark("5c", "|mean deviation| over 3.5-4.9 ms, h = 0.375", abs(r[j].mean() - 1), 0, 0.0077)]
    half = lambda lo, hi: float(np.ptp(r[(u >= lo) & (u <= hi)]) / 2); res["5_oscillation"] = {"half range 0.5-1.9 ms": half(0.5, 1.9), "half range 3.5-4.9 ms": half(3.5, 4.9)}; print("reported", res["5_oscillation"])
    res["check 5"] = "passed" if all(x) else "failed"; print("check 5, second judgement:", res["check 5"])
def maxima(path):
    t, r = series(path); t = t * MS; mx = []
    for i in range(1, len(t) - 1):
        w = abs(t - t[i]) < 0.3
        if t[i] > 0.6 and r[i] == r[w].max(): c = np.polyfit(t[i-1:i+2] - t[i], r[i-1:i+2], 2); mx.append((t[i] - c[1] / (2 * c[0]), r[i] - c[1] ** 2 / (4 * c[0])))
    if len(mx) < 4: raise SystemExit(f"{path}: only {len(mx)} maxima")
    m = np.array(mx[:4]); return np.r_[np.diff(m[:, 0]), m[:, 1]]
def migration(fine, coarse):
    P = json.load(open(HERE + "/../paper_numbers.json")); F, T = (np.array(P[k]["maxima"][:4]) for k in ("font_migration", "thierfelder_migration"))
    pub = [np.r_[np.diff(a[:, 0]), a[:, 1]] for a in (F, T)]; tol = np.r_[[0.035] * 3, [0.030] * 4]; o, c = maxima(fine), maxima(coarse)
    names = [f"6a{i} interval {i} (ms)" for i in (1, 2, 3)] + [f"6b{i} height of maximum {i}" for i in (1, 2, 3, 4)]
    ok = [mark(n.split()[0], n[4:], o[i], (pub[0][i] + pub[1][i]) / 2 - tol[i], (pub[0][i] + pub[1][i]) / 2 + tol[i]) for i, n in enumerate(names)]
    d = abs(o - c); res["6_h025_not_judged"] = [float(x) for x in c]; res["6_difference"] = [float(x) for x in d]; print("the run at 0.25 (not judged):", c.round(4), " differences:", d.round(4))
    res["check 6"] = "not resolved (not passed)" if (d > tol).any() else "passed (with 6c, 6d of the first judgement)" if all(ok) else "failed"; print("check 6, second judgement:", res["check 6"])
if __name__ == "__main__":
    p = argparse.ArgumentParser(); p.add_argument("--star", nargs=2); p.add_argument("--migration", nargs=2); p.add_argument("--out"); a = p.parse_args()
    if a.star: star(*a.star)
    if a.migration: migration(*a.migration)
    if a.out: json.dump(res, open(a.out, "w"), indent=1)
