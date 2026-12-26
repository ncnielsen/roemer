"""The records of worldtube_rings.toml against each other (../PLAN.md, section 6): worldtube_rings.py RUN.h5 [R17.cce.h5 R33.cce.h5 R49.cce.h5]"""
import sys
import h5py, numpy as np

f = h5py.File(sys.argv[1], "r")
S = [f[f"cce_worldtube_{i}"] for i in (2, 3, 4)]
t = S[0]["t"][:]
late = t > 45
print("rms over t > 45 and m of the coefficients of g_xx and dr_g_xx, by l: record of 49 rings; how far 17 and 33 rings are from it")
for name in ("gxx", "dr_gxx"):
    for l in range(0, 17, 2):
        v = [np.array([s[f"{name}_l{l}m{m}_{p}"][:][late] for m in range(0, l + 1) for p in ("re", "im")]) for s in S]
        v = [x - x.mean(1, keepdims=True) for x in v]
        r = lambda x: np.sqrt((x**2).sum(0).mean())
        print(f"  {name:7} l = {l:2}: {r(v[2]):.2e}   17: {r(v[0] - v[2]):.1e} ({r(v[0] - v[2]) / r(v[2]):7.1%})   33: {r(v[1] - v[2]):.1e} ({r(v[1] - v[2]) / r(v[2]):7.1%})")
if len(sys.argv) > 2:
    P, rows = 5.39e-4, []
    for p in sys.argv[2:]:
        g = h5py.File(p, "r")["news"]
        u = g["u" if "u" in g else "t"][:]
        h = np.abs(g["l2m0_re"][:] + 1j * g["l2m0_im"][:])
        pk = u[np.argmax(np.where(u > 40, h, 0))]
        w = (u >= pk - 57) & (u <= pk + 50)
        x = u[w]
        win = 0.5 * (1 - np.cos(np.pi * np.clip(np.minimum(x - x[0], x[-1] - x) / 10, 0, 1)))
        rows.append([sum(np.sum((g[f"l{l}m{m}_re"][:][w] ** 2 + g[f"l{l}m{m}_im"][:][w] ** 2) * win**2) for m in range(-l, l + 1)) * (x[1] - x[0]) / (16 * np.pi) / P for l in range(2, 9)])
    print("energy of the news over the published energy, by l; 17, 33, 49 rings")
    for l, r in zip(range(2, 9), zip(*rows)):
        print(f"  l = {l}: " + "  ".join(f"{x:.5f}" for x in r))
    for a, b, what in ((0, 2, "17 rings against 49"), (1, 2, "33 against 49")):
        hi = [sum(r[2:]) for r in rows]
        print(f"{what}: l = 2 moves by {rows[b][0] / rows[a][0] - 1:+.2%}; l = 4 to 8 falls to {hi[b] / hi[a]:.2f} of it")
