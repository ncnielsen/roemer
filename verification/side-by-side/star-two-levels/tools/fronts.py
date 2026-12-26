"""fronts.py OURS_AXIS_FOLDER THEIR_RUNS_FOLDER [OUT.png]: where and when the two codes part on the x axis (../PLAN.md, section 8)"""
import glob, os, sys
import h5py, numpy as np

NAMES = ("density", "lapse", "chi")


def ours(path, h):
    """t, |x|, change since the start of (rho, lapse, chi) on |x| (mean of both sides; fine box where it is)"""
    d = np.loadtxt(path); ts = np.unique(d[:, 0]); out = {}
    for q, (cx, cv) in enumerate(((2, 3), (4, 5), (4, 6))):
        fine = abs(d[d[:, 1] == 1, cx]).max(); X = None
        for t in ts:
            m = (d[:, 0] == t) & ((d[:, 1] == 1) | (abs(d[:, cx]) > fine + 1e-9))
            x = np.unique(np.round(abs(d[m, cx]), 6)); v = np.array([d[m, cv][abs(abs(d[m, cx]) - a) < 1e-5].mean() for a in x])
            if X is None: X, A = x, []
            A.append(v)
        A = np.array(A); out[NAMES[q]] = (X, A - A[0], A[0])
    return ts, out


def theirs(folder, h):
    T, R, G = [], [], []
    for f in sorted(glob.glob(os.path.join(folder, "star.out2.*.athdf"))):
        with h5py.File(f) as a, h5py.File(f.replace("out2", "out4")) as b:
            assert a.attrs["Time"] == b.attrs["Time"]
            n = [s.decode().split(".")[-1] for s in b.attrs["VariableNames"]]; T.append(float(a.attrs["Time"]))
            for q, idx, store in ((a, [0], R), (b, [n.index("alpha"), n.index("chi")], G)):
                x, y, L, v = q["x1v"][()], q["x2v"][()], q["Levels"][()], q["hydro"]; line = {}
                fine_edge = 12.0
                for k in range(len(L)):
                    g = h * (2 - L[k]); j = np.where(abs(abs(y[k]) - g / 2) < 1e-6)[0]
                    if len(j) == 0: continue
                    w = v[:, k, 0][idx][:, j, :].mean(1)
                    for i, c in enumerate(x[k]):
                        if (abs(c) < fine_edge) == (L[k] == 1) and abs(c) < 24: line.setdefault(round(abs(float(c)), 6), []).append(w[:, i])
                xs = sorted(line); store.append(np.array([np.mean(line[c], 0) for c in xs]).T); (x_r := np.array(xs))
            X = x_r
    R, G = np.array(R), np.array(G)
    return np.array(T), {"density": (X, R[:, 0] - R[0, 0], R[0, 0]), "lapse": (X, G[:, 0] - G[0, 0], G[0, 0]), "chi": (X, G[:, 1] - G[0, 1], G[0, 1])}


def differ(a, b, name):
    (t, A), (u, B) = a, b; x, da, _ = A[name]; z, db, _ = B[name]
    on = np.array([np.interp(x, z, r) for r in db]); k = np.array([np.interp(t, u, on[:, i]) for i in range(len(x))]).T
    return t, x, da - k


def front(t, d, lo, hi, base):
    """first time for each x at which the difference (base: less its value at the start of the window) exceeds a tenth of its largest size at the centre in the window"""
    e = d - d[np.argmin(abs(t - lo))] if base else d
    w = (t >= lo) & (t <= hi); limit = 0.1 * abs(e[w, 0]).max(); s = w if base else t >= 0
    return [t[s][np.argmax(c)] if (c := abs(e[s, i]) > limit).any() else np.nan for i in range(d.shape[1])], limit


if __name__ == "__main__":
    keep = {}
    for h in (0.75, 0.5):
        b = theirs(os.path.join(sys.argv[2], f"map_wenoz_{h:g}"), h)
        for way in ("from_points", "mean"):
            a = ours(os.path.join(sys.argv[1], f"rest_wenoz_{h:g}_{way}.axis"), h)
            for name in NAMES:
                t, x, d = differ(a, b, name); keep[h, way, name] = t, x, d
                x0, z0 = a[1][name], b[1][name]; start = abs(x0[2] - np.interp(x0[0], z0[0], z0[2])).max()
                print(f"\n{name}, {h:g}, {way}: start values differ by at most {start:.1e}")
                pick = [int(np.argmin(abs(x - c))) for c in (0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22)]; pick = sorted(set(pick))
                print("  |x|          " + " ".join(f"{x[i]:6.2f}" for i in pick))
                for title, lo, hi in (("first  ", 10, 20), ("second ", 24, 36)):
                    for base in (False, True):
                        f, lim = front(t, d, lo, hi, base); print(f"  {title}{'since start of window' if base else 'as written           '} " + " ".join(f"{f[i]:6.2f}" for i in pick) + f"   limit {lim:.1e}")
    if len(sys.argv) > 3: np.save(sys.argv[3], keep, allow_pickle=True)
