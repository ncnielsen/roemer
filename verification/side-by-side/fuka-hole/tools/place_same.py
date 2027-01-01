#!/usr/bin/env python3
"""Where and when the constraint H of the two programs parts (../PLAN.md, section 6): place_same.py N R_FIELDS OUT.txt FOLDER [FOLDER...] (PLAN.md, section 21)
As place.py, but with the same points in both programs: on each level from N cells of the next finer box to N - 4 cells of its own; N is 32 in the coarse runs and 48 in the fine ones
Both programs' own H in the plane y = 0, on each level only outside the next finer box; rms over shells of r and, in 1.5 < r < 2.4, over three sectors of the angle from the axis; then geometric means over spans of 50."""
import glob, re, sys
import h5py, numpy as np

N, R, OUT, FS = int(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4:]
SH = [(0.9, 1.5), (1.5, 2.4), (2.4, 4), (4, 6), (6, 12), (12, 24), (24, 48), (48, 96), (96, 190)]; SEC = [(0, 30), (30, 60), (60, 90)]


def measure(levels):
    """levels: finest first, (H[z, x], origin z, origin x, h)"""
    r_, a_, H_ = [], [], []; inner = 0.0; count = []
    for H, oz, ox, h in levels:
        z, x = np.meshgrid(oz + h * np.arange(H.shape[0]), ox + h * np.arange(H.shape[1]), indexing="ij"); m = np.maximum(abs(x), abs(z))
        assert min(-ox, ox + h * (H.shape[1] - 1)) >= N * h - 1e-6
        k = (m > inner + 1e-9) & (m <= (N - 4) * h + 1e-9) & np.isfinite(H); inner = N * h; count.append(int(k.sum()))
        r_.append(np.hypot(x, z)[k]); a_.append(np.degrees(np.arctan2(abs(x), abs(z)))[k]); H_.append(H[k])
    COUNTS.add(tuple(count))
    r, a, H = map(np.concatenate, (r_, a_, H_)); q = lambda k: np.sqrt(np.mean(H[k] ** 2)) if k.any() else np.nan
    return [q((r > lo) & (r <= hi)) for lo, hi in SH] + [q((r > 1.5) & (r <= 2.4) & (a >= lo) & (a <= hi)) for lo, hi in SEC]


COUNTS = set()
ours, theirs = {}, {}
for p in sorted(glob.glob(R + "/*.h5")):
    with h5py.File(p) as f:
        L = [f[k] for k in sorted((k for k in f if k.startswith("level")), key=lambda k: -int(re.search(r"\d+", k)[0]))]
        ours[round(float(f.attrs["time"]), 3)] = measure([(g["H"][:, 0, :], g.attrs["origin_xyz"][2], g.attrs["origin_xyz"][0], float(g.attrs["spacing"])) for g in L])
for F in FS:
    with h5py.File(F + "/H.h5") as f:
        D = {}
        for k in f:
            m = re.search(r"it=(\d+) tl=0(?: m=0)? rl=(\d+)", k)
            if m: D.setdefault(int(m[1]), {})[int(m[2])] = k
        for it, by in D.items():
            L = []
            for rl in sorted(by, reverse=True):
                d = f[by[rl]]; o, h = d.attrs["origin"], d.attrs["delta"][0]; j = int(round(-o[1] / h)); L.append((d[:, j, :], o[2], o[0], h)); t = round(float(d.attrs["time"]), 3)
            theirs[t] = measure(L)
T = sorted(set(ours) & set(theirs)); A, B = (np.array([d[t] for t in T]) for d in (ours, theirs)); T = np.array(T)
names = [f"{lo:g}-{hi:g}" for lo, hi in SH] + [f"{lo}-{hi}deg" for lo, hi in SEC]
with open(OUT, "w") as o:
    say = lambda *a: print(*a, file=o)
    say("# H in the plane y = 0, each program's own, 1e-6: ours / Toolkit = ratio; rows spans of t, columns shells of r, then sectors from the axis in 1.5 < r < 2.4"); say("# t", *names)
    for lo in range(0, 400, 50):
        k = (T >= lo) & (T <= lo + 50); e = lambda M: np.exp(np.log(M[k]).mean(0)) * 1e6; x, y = e(A), e(B)
        say(f"{lo}-{lo + 50}", *[f"{p:.3g}/{q:.3g}={p / q:.2f}" for p, q in zip(x, y)])
    say("# first time from which ours is more than twice the Toolkit's at three outputs running (after t = 50)")
    for i, n in enumerate(names):
        b = (A[:, i] > 2 * B[:, i]) & (T > 50); w = [T[j] for j in range(len(T) - 2) if b[j:j + 3].all()]; say(n, w[0] if w else "never")
print(open(OUT).read()); print("points on each level, finest first:", sorted(COUNTS))
