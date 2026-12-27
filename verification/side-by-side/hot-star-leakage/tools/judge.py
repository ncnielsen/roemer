#!/usr/bin/env python3
"""The rules of ../PLAN.md, section 6: judge.py FOLDER, with FOLDER/star, FOLDER/roemer and FOLDER/gr1d."""
import glob, os, sys
import numpy as np

F, MEV, UNIT = sys.argv[1], 1.602176634e-6, 147662.5
names = ("nu_e", "anti-nu_e", "nu_x (four)")


def read(code, f):
    s = np.loadtxt(f"{F}/star/{f}", skiprows=1); s = s[s[:, 3] > 1e6]; d = np.loadtxt(f"{F}/{code}/{f}")[:len(s)]
    assert len(d) == len(s) and np.allclose(d[:, 2], s[:, 2], rtol=1e-6) and np.isfinite(d).all(), f
    vol = 4 * np.pi / 3 * (s[:, 1] ** 3 - s[:, 0] ** 3) * UNIT ** 3 * s[:, 7]
    q, n = d[:, 4:7], d[:, 7:10]
    if code == "gr1d":      # its F_0 with the natural logarithm
        rl, rd = d[:, 16:19], d[:, 19:22] * np.log(10); n2 = rl / (1 + rl / rd)
    else:
        n2 = n
    a = s[:, 6]
    L = lambda y, p: ((a ** p * vol)[:, None] * y).sum(0)
    if code == "gr1d":
        assert np.allclose(L(q, 2) * MEV, d[-1, 25:28], rtol=2e-4), (L(q, 2) * MEV, d[-1, 25:28])
    free = d[:, 10:13]
    return dict(L2=L(q, 2) * MEV, L1=L(q, 1) * MEV, E=L(q, 1) / L(n, 1), E_corrected=L(q, 1) / L(n2, 1), free=L(free, 2) * MEV, tau=d[0, 22:25] if code == "gr1d" else d[0, 16:19])


hs = sorted({os.path.basename(p).split("_")[0] for p in glob.glob(F + "/gr1d/*.txt")}, key=float, reverse=True)
M = {}
for code in ("roemer", "gr1d"):
    print(f"\n== {code}: L with alpha^2 in 1e52 erg/s, mean of eight places of the edge (least, largest); with alpha^1; mean energy in MeV (GR1D: with its F_0 corrected); optical depth at the centre")
    M[code] = {}
    for h in hs:
        r = [read(code, f"{h}_{q}.txt") for q in range(8)]; m = {k: np.mean([x[k] for x in r], 0) for k in r[0]}
        m["spread"] = (np.max([x["L2"] for x in r], 0) - np.min([x["L2"] for x in r], 0)) / m["L2"]; M[code][h] = m
        lo, hi = np.min([x["L2"] for x in r], 0) / 1e52, np.max([x["L2"] for x in r], 0) / 1e52
        print(f"h = {h}: " + " | ".join(f"{m['L2'][k] / 1e52:.3f} ({lo[k]:.3f}, {hi[k]:.3f})" for k in range(3)) + " || " + " ".join(f"{x / 1e52:.3f}" for x in m["L1"]) + " || E " + " ".join(f"{x:.1f}" for x in m["E"]) + (" (" + " ".join(f"{x:.1f}" for x in m["E_corrected"]) + ")" if code == "gr1d" else "") + " || tau " + " ".join(f"{x:.0f}" for x in m["tau"]))
print()
good = True
for code in M:
    a, b = M[code][hs[-2]], M[code][hs[-1]]; d, s = abs(a["L2"] / b["L2"] - 1), b["spread"]; ok = (d <= .02).all() and (s <= .02).all(); good &= ok
    print(f"1 {code}: finest against the one before " + " ".join(f"{100 * x:.1f} %" for x in d) + ", spread " + " ".join(f"{100 * x:.1f} %" for x in s) + ": " + ("converged" if ok else "NOT CONVERGED"))
off = {code: max(abs(M[code][h]["L2"][0] / M[code][hs[-1]]["L2"][0] - 1) for h in hs[:2]) for code in M}
print("2 miss of nu_e at 0.6 or 0.3: " + ", ".join(f"{c} {100 * x:.0f} %" for c, x in off.items()) + " -> " + ("THE STAR'S" if min(off.values()) > .25 else "OURS" if off["roemer"] > .25 else "NEITHER"))
for k in range(3):
    q = M["roemer"][hs[-1]]["L2"][k] / M["gr1d"][hs[-1]]["L2"][k]; w = max(q, 1 / q)
    print(f"3 {names[k]}: Roemer / GR1D at the limit {q:.3f}: " + ("agree" if w <= 1.25 else "DIFFER" if w > 1.5 else "unclear"))
for code in M:
    need = []
    for k in range(3):
        ok = [abs(M[code][h]["L2"][k] / M[code][hs[-1]]["L2"][k] - 1) <= .1 for h in hs]; i = len(ok)
        while i and ok[i - 1]: i -= 1
        need.append(hs[i])
    print(f"4 {code}: within 10 % of the limit from h = " + ", ".join(need) + (" (limit not reached, so this is no answer)" if not good else ""))
