#!/usr/bin/env python3
"""Where and when the fields of two runs part (../PLAN.md, section 13): apart.py OUT.txt R_FIELDS T_FOLDER[,T_FOLDER] R_FIELDS_2 T_FOLDER_2[,...] T_END
Lapse and chi = det(gamma)^(-1/3) in the plane y = 0, on the levels of spacing 0.048 and 0.192: rms over shells of r of (ours - Toolkit), first for the pair in question, then for the second pair, the control."""
import glob, re, sys
import h5py, numpy as np

OUT, R1, T1, R2, T2, END = sys.argv[1:7]; END = float(END)
SH = [(7, 0, 0.15), (7, 0.15, 0.3), (7, 0.3, 0.5), (7, 0.55, 0.8), (7, 0.8, 1.3), (5, 1.5, 2.4), (5, 2.4, 4), (5, 4, 5.4)]


def theirs(F):
    D = {}
    for folder in F.split(","):
        V = {v: h5py.File(f"{folder}/{v}.h5", "r") for v in ("alp", "gxx", "gxy", "gxz", "gyy", "gyz", "gzz")}
        for k in V["alp"]:
            m = re.search(r"it=(\d+) tl=0(?: m=0)? rl=(\d+)", k)
            if not m or int(m[2]) not in (5, 7): continue
            t = round(float(V["alp"][k].attrs["time"]), 3)
            if t > END + 1e-6: continue
            n = lambda v: next(q for q in (k.replace("ADMBASE::alp", f"ADMBASE::{v}"),) if q in V[v]); d = V["alp"][k]; o, h = d.attrs["origin"], d.attrs["delta"][0]; j = int(round(-o[1] / h)); g = {v: V[v][n(v)][:, j, :] for v in V}
            det = g["gxx"] * (g["gyy"] * g["gzz"] - g["gyz"] ** 2) - g["gxy"] * (g["gxy"] * g["gzz"] - g["gyz"] * g["gxz"]) + g["gxz"] * (g["gxy"] * g["gyz"] - g["gyy"] * g["gxz"])
            D[t, int(m[2])] = (g["alp"], det ** (-1 / 3), o[2], o[0], h)
    return D


def ours(R):
    D = {}
    for p in sorted(glob.glob(R + "/*.h5")):
        with h5py.File(p) as f:
            t = round(float(f.attrs["time"]), 3)
            if t > END + 1e-6: break
            for rl in (5, 7): g = f[f"level{rl + 1}_box1"]; o = g.attrs["origin_xyz"]; D[t, rl] = (g["alpha"][:, 0, :], g["chi"][:, 0, :], o[2], o[0], float(g.attrs["spacing"]))
    return D


def apart(A, B):
    T = sorted({t for t, _ in A} & {t for t, _ in B}); M = np.full((len(T), len(SH), 2), np.nan)
    for i, t in enumerate(T):
        for rl in (5, 7):
            a, b = A[t, rl], B[t, rl]; h = a[4]; assert abs(h - b[4]) < 1e-9; n = int(round(min(-a[3], -b[3]) / h)); c = lambda q, k: q[k][int(round(-q[2] / h)) - n:int(round(-q[2] / h)) + n + 1, int(round(-q[3] / h)) - n:int(round(-q[3] / h)) + n + 1]
            z, x = np.meshgrid(h * np.arange(-n, n + 1), h * np.arange(-n, n + 1), indexing="ij"); r = np.hypot(x, z)
            for s, (l, lo, hi) in enumerate(SH):
                if l == rl: k = (r >= lo) & (r <= hi); M[i, s] = [np.sqrt(np.mean((c(a, q) - c(b, q))[k] ** 2)) for q in (0, 1)]
    return np.array(T), M


t, X = apart(ours(R1), theirs(T1)); u, Y = apart(ours(R2), theirs(T2)); assert np.allclose(t, u)
with open(OUT, "w") as o:
    print("# rms of ours - Toolkit, 1e-5: the pair in question / the control pair; shells of r. The horizon lies near r = 0.55 to 0.6.", file=o)
    for q, name in enumerate(("lapse", "chi")):
        print(f"# {name}\n# t", *(f"{lo:g}-{hi:g}" for _, lo, hi in SH), file=o)
        for i in range(len(t)): print(f"{t[i]:.2f}", *(f"{1e5 * a:.3g}/{1e5 * b:.3g}" for a, b in zip(X[i, :, q], Y[i, :, q])), file=o)
print(open(OUT).read())
