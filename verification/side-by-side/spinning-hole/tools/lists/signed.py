"""The signed error of g_tt by shell and shape, every 50M, by ../../PEAKS.md, section 1: signed.py FOLDER (a run of ours with fields_LEVEL_T.npy)"""
import csv, glob, os, re, sys
import numpy as np
A = np.array([.1, .2, .3]); F = (1.5, 2.1, 4.2, 8.4, 16., 32.)
d = sys.argv[1]; G = {int(q["level"]): (int(q["n"]), float(q["first"]), float(q["spacing"])) for q in csv.DictReader(open(os.path.join(d, "grids.csv")))}


def gtt(x):
    b = (x * x).sum(-1) - A @ A; ax = x @ A; r2 = .5 * b + np.sqrt(.25 * b * b + ax * ax)
    return -1 + 2 * r2 ** 1.5 / (r2 * r2 + ax * ax)


P = {}
for l, (n, f, h) in G.items():
    c = f + h * np.arange(n); X = np.stack(np.meshgrid(c, c, c, indexing="ij"), -1); r = np.sqrt((X ** 2).sum(-1)); far = np.abs(X).max(-1)
    inner = 0 if l + 1 not in G else -G[l + 1][1] - 4 * G[l + 1][2]
    k = (r >= 1.5) & (far > inner + 1e-9) & (far <= -f - 4 * h + 1e-9) & (r < 32); P[l] = (k, X[k], r[k], h ** 3)
x = np.concatenate([P[l][1] for l in P]); r = np.concatenate([P[l][2] for l in P]); w = np.concatenate([np.full(len(P[l][2]), P[l][3]) for l in P]); ex = gtt(x); u = x / r[:, None]
Y = [np.ones(len(r))] + [np.sqrt(3) * u[:, i] for i in range(3)] + [np.sqrt(15) * u[:, 0] * u[:, 1], np.sqrt(15) * u[:, 1] * u[:, 2], np.sqrt(15) * u[:, 0] * u[:, 2], np.sqrt(15) / 2 * (u[:, 0] ** 2 - u[:, 1] ** 2), np.sqrt(5) / 2 * (3 * u[:, 2] ** 2 - 1)]
T = sorted({int(round(float(re.search(r"fields_\d+_([\d.]+)\.npy", p)[1]))) for p in glob.glob(os.path.join(d, "fields_*.npy"))})
name = {(int(m[1]), int(round(float(m[2])))): p for p in glob.glob(os.path.join(d, "fields_*.npy")) for m in [re.search(r"fields_(\d+)_([\d.]+)\.npy", p)]}
out = np.zeros((len(T), 4, 9)); tot = np.zeros((len(T), 4))
for i, t in enumerate(T):
    e = np.concatenate([np.load(name[l, t], mmap_mode="r")[..., 0][P[l][0]] for l in P]) - ex
    for s in range(4):
        k = (r >= F[s + 1]) & (r < F[s + 2]); W = w[k] / w[k].sum(); tot[i, s] = np.sqrt((W * e[k] ** 2).sum())
        out[i, s] = [(W * e[k] * y[k]).sum() for y in Y]
T = np.array(T, float); j = T >= 100
for s in range(4):
    a = out[:, s]; L = np.stack([np.abs(a[:, 0]), np.linalg.norm(a[:, 1:4], axis=1), np.linalg.norm(a[:, 4:], axis=1)], 1)
    print(f"\nS{s + 1}: part of the squared error of g_tt in l = 0, 1, 2, mean over time from 100M: {np.round((L[j] ** 2 / tot[j, s][:, None] ** 2).mean(0), 2)}")
    print("   l=0 signed, 1e-5:", np.round(a[:, 0] * 1e5, 1).tolist())
    b2 = np.linalg.svd(a[j, 4:] - a[j, 4:].mean(0), full_matrices=False)[2][0]; b1 = np.linalg.svd(a[j, 1:4] - a[j, 1:4].mean(0), full_matrices=False)[2][0]
    for what, y in (("l=0", a[j, 0]), ("l=1", a[j, 1:4] @ b1), ("l=2", a[j, 4:] @ b2)):
        t = T[j] / 1000; z = y; best = (9e9, 0); B = np.stack([t * 0 + 1, t, t * t], 1); q0 = z - B @ np.linalg.lstsq(B, z, rcond=None)[0]
        for p in np.arange(105, 601, 5.):
            C = np.c_[B, np.sin(2e3 * np.pi * t / p), np.cos(2e3 * np.pi * t / p)]; q = z - C @ np.linalg.lstsq(C, z, rcond=None)[0]; best = min(best, (q @ q, p))
        print(f"   {what}: best period {best[1]:.0f}M, explains {1 - best[0] / (q0 @ q0):.2f} of what the parabola leaves; signs {''.join('+' if v > 0 else '-' for v in y)}")
# one growing swing beside a constant, in l = 0
for s in range(4):
    t, y = T[j] / 1000, out[j, s, 0]; best = (9e9,)
    for p in np.arange(250, 451, 5.):
        for g in np.arange(-1, 6, .1):
            q = np.exp(g * t); C = np.stack([t * 0 + 1, q * np.sin(2e3 * np.pi * t / p), q * np.cos(2e3 * np.pi * t / p)], 1); e = y - C @ np.linalg.lstsq(C, y, rcond=None)[0]; best = min(best, (e @ e, p, g))
    print(f"S{s + 1}, l=0, growing swing: period {best[1]:.0f}M, growth {best[2] / 1000:+.4f} (e in {1000 / best[2]:.0f}M), explains {1 - best[0] / ((y - y.mean()) @ (y - y.mean())):.3f}")
