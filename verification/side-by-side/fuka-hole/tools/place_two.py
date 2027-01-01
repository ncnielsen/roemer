#!/usr/bin/env python3
"""Two runs of the Toolkit against each other (../PLAN.md, section 22, T4): place_two.py N OUT.txt FOLDER_A FOLDER_B [FOLDER_B2], the ratio A / B (B in two parts if it was restarted)
As place_same.py, with the same points in both, z >= 0 alone because one of them has the mirror symmetry: on each level from N cells of the next finer box to N - 4 cells of its own; N is 32 in the coarse runs and 48 in the fine ones
Both programs' own H in the plane y = 0, on each level only outside the next finer box; rms over shells of r and, in 1.5 < r < 2.4, over three sectors of the angle from the axis; then geometric means over spans of 50."""
import glob, re, sys
import h5py, numpy as np

N, OUT, FS = int(sys.argv[1]), sys.argv[2], sys.argv[3:]
SH = [(0.9, 1.5), (1.5, 2.4), (2.4, 4), (4, 6), (6, 12), (12, 24), (24, 48), (48, 96), (96, 190)]; SEC = [(0, 30), (30, 60), (60, 90)]


def measure(levels):
    """levels: finest first, (H[z, x], origin z, origin x, h)"""
    r_, a_, H_ = [], [], []; inner = 0.0; count = []
    for H, oz, ox, h in levels:
        z, x = np.meshgrid(oz + h * np.arange(H.shape[0]), ox + h * np.arange(H.shape[1]), indexing="ij"); m = np.maximum(abs(x), abs(z))
        assert min(-ox, ox + h * (H.shape[1] - 1)) >= N * h - 1e-6
        k = (m > inner + 1e-9) & (m <= (N - 4) * h + 1e-9) & (z >= -1e-9) & np.isfinite(H); inner = N * h; count.append(int(k.sum()))
        r_.append(np.hypot(x, z)[k]); a_.append(np.degrees(np.arctan2(abs(x), abs(z)))[k]); H_.append(H[k])
    COUNTS.add(tuple(count))
    r, a, H = map(np.concatenate, (r_, a_, H_)); q = lambda k: np.sqrt(np.mean(H[k] ** 2)) if k.any() else np.nan
    return [q((r > lo) & (r <= hi)) for lo, hi in SH] + [q((r > 1.5) & (r <= 2.4) & (a >= lo) & (a <= hi)) for lo, hi in SEC]


COUNTS = set()


def read(folder):
    out = {}
    with h5py.File(folder + "/H.h5") as f:
        D = {}
        for k in f:
            m = re.search(r"it=(\d+) tl=0(?: m=0)? rl=(\d+)", k)
            if m: D.setdefault(int(m[1]), {})[int(m[2])] = k
        for it, by in D.items():
            L = []
            for rl in sorted(by, reverse=True):
                d = f[by[rl]]; o, h = d.attrs["origin"], d.attrs["delta"][0]; j = int(round(-o[1] / h)); L.append((d[:, j, :], o[2], o[0], h)); t = round(float(d.attrs["time"]), 3)
            if t <= 151: out[t] = measure(L)
    return out


a, b = read(FS[0]), {t: v for F in FS[1:] for t, v in read(F).items()}; T = sorted(set(a) & set(b)); A, B = (np.array([d[t] for t in T]) for d in (a, b)); T = np.array(T)
names = [f"{lo:g}-{hi:g}" for lo, hi in SH] + [f"{lo}-{hi}deg" for lo, hi in SEC]
with open(OUT, "w") as o:
    say = lambda *x: print(*x, file=o)
    say(f"# H in the plane y = 0, z >= 0, 1e-6: {FS[0]} / {FS[1]} = ratio; {len(T)} common times to {T[-1]}"); say("# t", *names)
    for lo in range(0, 150, 50):
        k = (T >= lo) & (T <= lo + 50); e = lambda M: np.exp(np.log(M[k]).mean(0)) * 1e6; x, y = e(A), e(B)
        say(f"{lo}-{lo + 50}", *[f"{p:.3g}/{q:.3g}={p / q:.2f}" for p, q in zip(x, y)])
    g = float(np.sqrt(np.prod((x / y)[4:6]))); say(f"T4: {g:.2f} over r = 6 to 24 at t = 100 to 150: {'carries it' if g >= 1.6 else 'does not' if g <= 1.2 else 'takes part'}")
    say("points on each level, finest first:", *sorted(COUNTS))
print(open(OUT).read())
