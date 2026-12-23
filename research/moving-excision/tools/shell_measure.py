"""On paper, no run: how much the energy measure itself depends on the grid.
`diag` counts a shell point fully if it lies outside the horizon and not at all if inside, and weights the layers near the cut
by the part of their cell inside 2.0M. Here the same sum is taken over smooth profiles f = R^-p, times nothing that depends on h,
and compared with a fine sum. Ratio of the square roots: 1 = the measure is neutral. Run: python3 tools/shell_measure.py"""
import numpy as np

A, RP, RIN, RCUT = 0.7, 1 + np.sqrt(1 - 0.49), 1.3, 2.0

def kerr_r(R, cz):
    b = R * R - A * A
    return np.sqrt((b + np.sqrt(b * b + 4 * A * A * (R * cz) ** 2)) / 2)

def measure(n, p, na=None):
    h, na = 1 / n, na or 2 * n
    ang = -np.pi / 4 + (np.arange(na) + 0.5) * np.pi / 2 / na
    x, y = np.meshgrid(np.tan(ang), np.tan(ang), indexing="ij")
    s = 1 / np.sqrt(1 + x * x + y * y)
    dom = (1 + x * x) * (1 + y * y) * s ** 3 * (np.pi / 2 / na) ** 2
    tot = 0.0
    for i in range(int(round(1.25 * n)) + 1):
        R = RIN + i * h
        w = max(min(RCUT, R + h / 2) - (R - h / 2), 0)
        for cz, k in ((s, 2), (s * x, 4)):  # polar patches; equatorial ones
            tot += k * (dom * (kerr_r(R, cz) > RP)).sum() * R * R * w * R ** -p
    return np.sqrt(tot)

P = (0, 8, 16, 32)
ref = {p: measure(960, p, 96) for p in P}
E = {8: 1.7104798e-4, 12: 2.031766e-5, 16: 9.659558e-6, 24: 1.936574e-6}
print("grid | first layer wholly/partly outside | measure / exact for R^-p, p =", P)
R = {}
for n in (8, 12, 16, 20, 24):
    R[n] = [measure(n, p) / ref[p] for p in P]
    print(f"M/{n}", " ".join(f"{v:.3f}" for v in R[n]))
g = sorted(E)
print("orders as measured:", [round(np.log(E[a] / E[b]) / np.log(b / a), 2) for a, b in zip(g, g[1:])])
for j, p in enumerate(P):
    c = {n: E[n] / R[n][j] for n in g}
    print(f"orders with the measure's own factor taken out, p={p}:", [round(np.log(c[a] / c[b]) / np.log(b / a), 2) for a, b in zip(g, g[1:])])
S = {8: 4.149965e-5, 12: 7.898698e-6, 16: 5.145157e-6, 24: 8.256796e-7}
print("orders of the largest error on the shell (no horizon in it):", [round(np.log(S[a] / S[b]) / np.log(b / a), 2) for a, b in zip(g, g[1:])])
